"""Reconcile scanner outputs with the complete roster, including people without starts."""
from collections import defaultdict
import json

import numpy as np
from backward import ROOT, READY, PANEL, windows
from register import OUT, read, save
from profile_inputs import unpack
from profile_scores import Grid


def coverage():
    grids = json.loads((READY/"manifest.json").read_text())["grids"]
    hist = read(PANEL)
    entries = read(OUT/"entries.tsv")
    starts = read(ROOT/"all_starts.tsv")
    w = windows()
    model = np.load(READY/"model.npz")
    tv, q = model["tv"], model["q"]
    packed = np.load(READY/"packed.npy")
    groups = {r["id"]: r["group"] for r in read(OUT/"modern.tsv")}
    ids = {r["b"]: r["a"] for r in read(OUT/"duplicates.tsv")}
    def label(r):
        return "+".join(sorted(groups[r[k]] for k in ("profile", "partner")))
    def key(r):
        return (*sorted(ids.get(r[k], r[k]) for k in ("profile", "partner")), r["window"])
    seen = defaultdict(set)
    for r in entries:
        seen[r["seed"]].add(r["person"])
    rows = []
    for grid, name in grids.items():
        obj = Grid(READY, name, w)
        by = defaultdict(list)
        for r in starts:
            if r["grid"] == grid:
                by[label(r), r["window"]].append(r)
        tests = defaultdict(lambda: np.zeros((3, len(hist)), dtype=int))
        for (group, window), records in by.items():
            lo, mid, hi = obj.bounds[window]
            loc = obj.loc[lo:hi]
            raw = unpack(packed, loc)
            eligible = ((q[loc] >= .05) & (q[loc] <= .95) & (raw < 3))
            a, b = [obj.g[[obj.index[r[k]] for r in records], lo:hi] for k in ("profile", "partner")]
            joint = (a < 3) & (b < 3) & (a+b != 2)
            passed = np.ones((len(records), len(hist)), bool)
            for sl in (slice(None, mid-lo), slice(mid-lo, None)):
                calls = joint[:, sl].astype(float)
                mask = eligible[:, sl].astype(float)
                passed &= (calls @ mask.T >= 25) & (calls @ (mask*tv[loc[sl]]).T >= 5)
            observed = np.array([[h["genetic_id"] in seen.get(r["seed"], ()) for h in hist] for r in records])
            assert np.all(~observed | passed)
            tests[group][0] += len(records)
            tests[group][1] += passed.sum(0)
            tests[group][2] += observed.sum(0)
        for group, values in sorted(tests.items()):
            for h, (all_n, ok, hits) in zip(hist, values.T):
                rows.append(dict(grid=grid, group=group, person=h["genetic_id"], side=h["group"],
                                 starts=all_n, callable=ok, entries=hits))
    save(OUT/"callable.tsv", rows)
    save(OUT/"deduplicated.tsv", [dict(
        starts=len(starts), distinct_starts=len({key(r) for r in starts}),
        with_hit=len(seen), distinct_with_hit=len({key(r) for r in entries}),
        entries=len(entries), distinct_entries=len({(key(r), r["person"]) for r in entries}))])


def compact():
    # A diploid scan produces empty fields reserved for other modes.
    for name in ("entries", "control"):
        path = OUT/(name+".tsv")
        data = read(path)
        fields = [k for k in data[0] if any(r[k] for r in data)]
        save(path, data, fields)
    for file in ("peer_inputs.tsv", "backward_inputs.tsv"):
        assert {r["sha256"] for r in read(OUT/file)} <= {r["sha256"] for r in read(OUT/"inputs.tsv")}


if __name__ == "__main__":
    coverage()
    compact()
