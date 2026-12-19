"""Precompute an interval update for each possible checked neighbor.

A replay can retrieve a row only after its associated check has passed.
All direct targets keep their original genome score and segment flags.
"""
from collections import defaultdict
from pathlib import Path
import numpy as np

from study import OUT, groups, key, locked, rank_score, read, require, save, freeze
from checks import measure


def scoring(rows):
    idx = {}
    for i, r in enumerate(rows):
        a, b, d = r["origin"], r["target"], int(r["retained"])
        idx[a, b, d] = i
        if d == 100:
            idx[b, a, d] = i
    return idx


def updates(out):
    locked(out, "screen_lock")
    med, old = groups(read(out/"people.tsv"))
    rows = read(out/"direct.tsv")
    by = scoring(rows)
    wins = read(out/"windows.tsv")
    chrom = np.array([int(w["chrom"]) for w in wins])
    left = np.array([float(w["start_cm"]) for w in wins])
    with np.load(out.parent/"work/scores.npz") as z:
        v, flags = z["local"], z["flags"]
    require(v.shape == flags.shape == (len(rows), len(wins)), "score grid")
    for r, x, f in zip(rows, v, flags, strict=True):
        if r["score"] != "NA":
            i = int(r["window"])
            require(np.argmax(x) == i and round(float(x[i]), 8) == float(r["local"]) and
                    float(f[i]) == float(r["bonus"]), "winning window")
    overlap = defaultdict(set)
    for r in read(out/"check.tsv"):
        if r["result"] != "pass":
            continue
        mask = (chrom == int(r["chrom"])) & (np.minimum(left+8, float(r["end_cm"])) -
                                             np.maximum(left, float(r["start_cm"])) >= 4)
        overlap[r["a"], r["b"]].update(np.flatnonzero(mask).tolist())
    improved = []
    for (first, second), valid in sorted(overlap.items()):
        windows = np.array(sorted(valid), dtype=int)
        if not windows.size:
            continue
        for a, b in ((first, second), (second, first)):
            for c in med+old:
                if c in (a, b):
                    continue
                for da, db in [(100, 100), (25, 100), (10, 100), (100, 25), (100, 10)]:
                    if c in old and min(da, db) < 100:
                        continue
                    i, j = by[a, c, da], by[b, c, db]
                    r = rows[i]
                    if r["score"] == "NA":
                        continue
                    candidate = (v[i, windows]+v[j, windows])/np.sqrt(2)
                    k = int(np.argmax(candidate))
                    w, best = int(windows[k]), int(r["window"])
                    if candidate[k] < v[i, best] or (candidate[k] == v[i, best] and w >= best):
                        continue
                    local = round(float(candidate[k]), 8)
                    score = rank_score(local, r["all_z"], r["tv_z"], flags[i, w])
                    improved.append(dict(origin=a, partner=b, target=c, depth_a=da, depth_b=db,
                                         window=w, local=local, bonus=float(flags[i, w]), score=score))
    save(out, "updates", improved, ["origin", "partner", "target", "depth_a", "depth_b",
                                    "window", "local", "bonus", "score"])
    print("Changed winning windows", len(improved), flush=True)


if __name__ == "__main__":
    measure(OUT, "check")
    updates(OUT)
