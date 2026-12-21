"""Explain the frozen pair recoveries, including evidence available when a round finished."""
from collections import Counter
from itertools import product

from inputs import BUDGETS, GRAPHS, read, require, save


def details(panels, folder):
    from genetic_network.reconsider import pair, signals
    from genetic_network.workflow import coords
    timing = {(x["a"], x["b"]): x for x in read(folder/"timing.tsv")}
    folds = read(folder/"folds.tsv")
    evidence, changes = [], []
    for r in folds:
        graph = r["graph"]
        panel = panels[graph]
        p = r["a"], r["b"]
        for budget in BUDGETS:
            direct, mixed = (int(r[k]) <= budget for k in ("direct", "mixed"))
            if direct != mixed:
                changes.append(dict(graph=graph, budget=budget, a=p[0], b=p[1], site=r["site"],
                                    change="gain" if mixed else "loss", direct=r["direct"], mixed=r["mixed"],
                                    overlap=r["overlap"], shared=r["shared"], matched_cm=r["matched_cm"]))
        if not int(r["shared"]):
            continue
        held = [e for e in panel.links if pair(e.a, e.b) == p]
        contacts = signals(panel.links, panel.minimum, hidden=p)[p]
        for c in contacts:
            if not c.best:
                continue
            # The matching locus can come from any intersection. Keep both supporting references.
            paths = [[e for e in panel.links if pair(e.a, e.b) == pair(k, c.person)] for k in p]
            for x, y in product(*paths):
                common = x.span.intersect(y.span, panel.minimum)
                if not common:
                    continue
                matches = [(m.length, e.ref, m) for e in held if (m := e.span.intersect(common, panel.minimum))]
                length, ref, match = max(matches, default=(0, "none", None))
                evidence.append(dict(graph=graph, a=p[0], b=p[1], contact=c.person, left=x.ref, right=y.ref,
                                     **coords(common), held=ref, matched_cm=length,
                                     matched_start_bp=match.start_bp if match else "none",
                                     matched_end_bp=match.end_bp if match else "none"))
    save(folder/"intersections.tsv", evidence)
    save(folder/"changes.tsv", changes)
    totals = []
    for test, status in product(("contact", "overlap"), ("pass", "fail", "no_tract", "sparse", "unreviewed")):
        subset = [r for r in timing.values() if r["outcome"] == status]
        counts = Counter(r[test+"_timing"] for r in subset)
        require(sum(counts.values()) == len(subset), "Timing totals")
        totals.append(dict(signal=test, outcome=status, pairs=len(subset), earlier=counts["advance"],
                           same=counts["same"], later=counts["later"], unreviewed=counts["unreviewed"],
                           absent=counts["absent"]))
    save(folder/"rounds.tsv", totals)
    coverage = []
    for g, site in product(GRAPHS, ("all", "within", "cross")):
        rows = [r for r in folds if r["graph"] == g and site in ("all", r["site"])]
        coverage.append(dict(graph=g, site=site, hidden=len(rows),
                             contact=sum(int(r["n_contacts"]) > 0 for r in rows),
                             interval=sum(int(r["shared"]) > 0 for r in rows),
                             same_locus=sum(float(r["matched_cm"]) > 0 for r in rows),
                             latest_within_six=sum(0 < int(r["overlap_max"]) <= 6 for r in rows),
                             earliest_within_six=sum(0 < int(r["overlap_min"]) <= 6 for r in rows)))
    save(folder/"coverage.tsv", coverage)
