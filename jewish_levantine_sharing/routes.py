"""Summarize opportunities and run measured traversals on separate panel projections."""
from collections import defaultdict
from itertools import combinations
from types import SimpleNamespace
import json
import shutil

import numpy as np
from search import ROOT, READY, SCAN
from register import CAT, GRAPHS, OUT, read, save, table
from profile_inputs import verify
from profile_routes import routes, PATH
from genetic_network.model import Panel


def arms():
    modern = {r["id"]: r for r in read(OUT/"modern.tsv")}
    hist = {r["genetic_id"]: r["group"] for r in read(OUT/"strata.tsv")}
    hits = [r for r in read(OUT/"entries.tsv") if int(r["kept"])]
    starts = {r["seed"]: r for r in read(ROOT/"all_starts.tsv")}
    windows = {r["window"]: r for r in read(READY/"windows.tsv")}
    def group(s):
        return "+".join(sorted([modern[s[k]]["group"] for k in ("partner", "profile")]))
    def count(rows):
        return dict(starts=len({r["seed"] for r in rows}), pairs=len({(r["profile"], r["partner"]) for r in rows}),
                    people=len({r[k] for r in rows for k in ("profile", "partner")}),
                    windows=len({r["window"] for r in rows}))
    pairs = read(ROOT/"pairs.tsv")
    classes, results = [], []
    for q in pairs:
        rows = [s for s in starts.values() if s["grid"] == q["grid"] and group(s) == q["group"]]
        classes.append(dict(q, **count(rows)))
        for side in sorted(set(hist.values())):
            match = [r for r in hits if r["grid"] == q["grid"] and group(r) == q["group"] and hist[r["person"]] == side]
            results.append(dict(grid=q["grid"], group=q["group"], side=side, entries=len(match),
                                reached=len({r["person"] for r in match}), **count(match)))
    save(OUT/"denominators.tsv", classes)
    save(OUT/"reach.tsv", results)
    save(OUT/"grids.tsv", [dict(grid=grid, **count([r for r in starts.values() if r["grid"] == grid]),
                                entering_starts=len({r["seed"] for r in hits if r["grid"] == grid}),
                                entries=sum(r["grid"] == grid for r in hits))
                           for grid in ("AA", "BB", "DG")])
    save(OUT/"historical_reach.tsv", [dict(person=k, side=v, **count([r for r in hits if r["person"] == k]))
                                      for k, v in hist.items()])
    lead_checks = []
    intervals = {r["test"]: r for r in read(OUT/"intervals.tsv")}
    seen = set()
    for c in read(OUT/"candidates.tsv")+read(OUT/"bray_leads.tsv"):
        key = c["test"], c["person"]
        if key in seen:
            continue
        seen.add(key)
        t = intervals[c["test"]]
        if t["set"] == "nested" or (t["test"] in ("T15", "T16", "T17") and int(c["strict"])):
            who = c["person"]
            nominees = [s for s in starts.values() if who in (s["profile"], s["partner"])]
            overlaps = {s["seed"] for s in nominees if (w := windows[s["window"]])["chrom"] == t["chrom"]
                        and int(w["start_bp"]) <= int(t["end_bp"]) and int(w["end_bp"]) >= int(t["start_bp"])}
            lead_checks.append(dict(test=c["test"], person=who, starts=len(nominees), overlapping=len(overlaps),
                                    hits=sum(r["seed"] in overlaps for r in hits)))
    save(OUT/"start_checks.tsv", lead_checks)
    previous = {r["id"] for r in modern.values() if r["previous"] != "-"}
    pilot = [r for r in hits if r["profile"] in previous and r["partner"] in previous]
    save(OUT/"prior_305.tsv", [dict(person=k, side=v, **count([r for r in pilot if r["person"] == k]))
                               for k, v in hist.items()])
    print("starts", len(starts), "hits", len(hits))


def traverse():
    ref = verify(READY, "reference")
    verify(SCAN, "scan", ["entries.tsv"])
    rows = read(READY/"panel.tsv")
    paths, summary = [], []
    for graph in GRAPHS:
        panel = CAT/graph.split("/")[-1]
        scope = Panel.read(panel)
        folder = ROOT/panel.stem
        folder.mkdir(exist_ok=True)
        members = [r for r in rows if r["genetic_id"] in scope.people]
        assert len(members) == (10 if panel.stem == "levant_modern" else 31)
        save(folder/"panel.tsv", members)
        shutil.copyfile(READY/"coordinates.npz", folder/"coordinates.npz")
        opts = SimpleNamespace(panel=panel, evidence=None, prepared=folder, scan=SCAN,
                               validation=None, min_validation=None, dates=None)
        active = [r for r in read(SCAN/"entries.tsv") if int(r["kept"]) and r["person"] in scope.people]
        routes(opts, ref, active, folder/"routes")
        mapped = read(folder/"routes/paths.tsv")
        paths.extend(dict(network=panel.stem, **r) for r in mapped)
        for rule in ("mean", "calendar"):
            found = [r for r in mapped if r["rule"] == rule]
            summary.append(dict(network=panel.stem, rule=rule, historical=len(members),
                                entries=len(active), paths=len(found), starts=len({r["seed"] for r in found}),
                                endpoints=len({r["target"] for r in found}),
                                also_direct=sum(int(r["both"]) for r in found),
                                multi=sum(int(r["multi"]) for r in found)))
        print(panel.stem, len(mapped), flush=True)
    save(OUT/"paths.tsv", paths, ["network", *PATH])
    save(OUT/"routes.tsv", summary)


def duplicates():
    # All grids retain related people as separate samples. Check identity across platforms.
    modern = {r["id"]: r for r in read(OUT/"modern.tsv")}
    keys = json.loads((READY/"manifest.json").read_text())["grids"]
    from profile_scores import Grid
    grids = {tag: Grid(READY, key, {}) for tag, key in keys.items()}
    pairs, counts = [], []
    for ga, gb in combinations(sorted(grids), 2):
        a, b = grids[ga], grids[gb]
        loc, i, j = np.intersect1d(a.loc, b.loc, return_indices=True, assume_unique=True)
        # Exact: any pair with <=2% mismatches has at most .02*len(loc) in a prefix.
        width = min(10000, len(loc))
        x, y = a.g[:, i], b.g[:, j]
        n = 0
        for u, first in enumerate(x):
            mismatch = (y[:, :width] != first[:width]) & (y[:, :width] < 3) & (first[:width] < 3)
            for v in np.flatnonzero(mismatch.sum(1) <= .02*len(loc)):
                both = (first < 3) & (y[v] < 3)
                differences = (both & (first != y[v])).sum()
                if both.sum() > 2000 and differences <= .02*both.sum():
                    pairs.append(dict(a=a.ids[u], b=b.ids[v], n=both.sum(), differences=differences))
                    n += 1
        counts.append(dict(first=ga, second=gb, tested=len(x)*len(y), sites=len(loc), flagged=n))
    save(OUT/"overlap.tsv", counts)
    save(OUT/"duplicates.tsv", pairs, ["a", "b", "n", "differences"])
    assert all(r["a"] in modern and r["b"] in modern for r in pairs)


if __name__ == "__main__":
    arms()
    traverse()
    duplicates()
