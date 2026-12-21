"""Measure raw support on the same positions after replacing one partner."""
from collections import defaultdict
import numpy as np

from audit import authenticate
from checks import decide
from study import OUT, groups, key, read, require, save


def run(out=OUT):
    authenticate(out)
    people = read(out/"people.tsv")
    med, _ = groups(people)
    category = {r["person"]: (r["site"], r["direct_assay"]) for r in people}
    checked = read(out/"check.tsv")
    audited = read(out/"audit.tsv")
    peers = defaultdict(list)
    records = []
    for a, b in sorted({(r["a"], r["b"]) for r in checked}):
        peers[a, b].append((a, b))
        for k in med:
            if k in (a, b):
                continue
            if category[a] == category[k]:
                peers[a, b].append((k, b))
            if category[b] == category[k]:
                peers[a, b].append((a, k))
    with np.load(out.parent/"work/reserved.npz") as z:
        ch, bp, tv, part = [z[k] for k in ("ch", "bp", "tv", "part")]
        g = dict(zip(med, z["g"], strict=True))
    by = defaultdict(list)
    for i, r in enumerate(checked):
        ix = np.flatnonzero((ch == int(r["chrom"])) & (bp >= int(r["start_bp"])) & (bp <= int(r["end_bp"])))
        by[r["a"], r["b"]].append((i, ix))
    masks = np.array([v for p in (1, 2) for v in (part == p, (part == p) & tv)])
    totals = {}

    def counts(x, y, ix=None):
        if ix is None:
            h = masks
        else:
            h, x, y = masks[:, ix], x[ix], y[ix]
        mask = h & (x < 3) & (y < 3)
        d = 1-(x.astype("i2")-1)*(y.astype("i2")-1)
        return np.stack([mask.sum(1), (mask*d).sum(1)*.5]).reshape(2, 2, 2)

    def stats(mat, p, prefix):
        n, diff = mat[:, p, :]
        return {prefix+"_n": int(n[0]), prefix+"_tv": int(n[1]),
                prefix+"_diff": float(diff[0]), prefix+"_diff_tv": float(diff[1])}

    for (a, b), alternatives in peers.items():
        spans = by[a, b]
        union = np.unique(np.concatenate([ix for _, ix in spans]))
        for u, v in alternatives:
            x, y = g[u], g[v]
            if key(u, v) not in totals:
                totals[key(u, v)] = counts(x, y)
            outside = totals[key(u, v)]-counts(x, y, union)
            eligible, repeated = 0, 0
            for i, ix in spans:
                inside = counts(x, y, ix)
                decisions = []
                for part_index, raw in enumerate((checked[i], audited[i])):
                    obs = {**stats(inside, part_index, "in"), **stats(outside, part_index, "out")}
                    result = decide(obs)
                    if (a, b) == (u, v):
                        require(result == raw["result"] and
                                all(float(raw[k]) == value for k, value in obs.items()), "raw arithmetic")
                    decisions.append(result)
                eligible += int("sparse" not in decisions)
                repeated += int(decisions == ["pass", "pass"])
            records.append(dict(a=a, b=b, first=u, second=v, original=int((u, v) == (a, b)),
                                intervals=len(spans), measured=eligible, repeated=repeated))
    save(out, "exchange", records)
    print(len(records), "original and reassigned pairs checked")


if __name__ == "__main__":
    run()
