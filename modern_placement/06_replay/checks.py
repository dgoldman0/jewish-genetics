"""Expose one set of raw observations at a time on archived shared intervals."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np

from study import OUT, groups, key, locked, read, require, save, sources


def intervals(med, data):
    wanted = set(combinations(med, 2))
    table = {key(r["iid1"], r["iid2"]): r for r in data["pair_table"]}
    require(wanted <= table.keys(), "archived pairs")
    counts = Counter()
    eligible = defaultdict(list)
    for i, r in enumerate(data["segments"], 2):
        ab = key(r["iid1"], r["iid2"])
        if ab not in wanted or r["ibd_type"] != "IBD1" or float(r["length_cm"]) < 12:
            continue
        counts[ab] += 1
        c, x, y = (int(r[k]) for k in ("ch", "start_bp", "end_bp"))
        require(1 <= c <= 22 and x < y, i)
        if any(c == k and x <= b and y >= a for k, a, b in
               [(6, 25000000, 35000000), (8, 7000000, 13000000)]):
            continue
        eligible[ab].append(dict(a=ab[0], b=ab[1], source_row=i, chrom=c, start_bp=x, end_bp=y,
                                 start_cm=r["start_cm"], end_cm=r["end_cm"], length=r["length_cm"]))
    for ab in wanted:
        require(counts[ab] == int(table[ab]["n_ibd1_ge12"]), ("archive counts", ab, counts[ab]))
    return eligible


def decide(r):
    if any(int(r[k]) < n for k, n in [("in_n", 30), ("in_tv", 6), ("out_n", 300), ("out_tv", 60)]):
        return "sparse"
    if min(float(r["out_diff"]), float(r["out_diff_tv"])) == 0:
        return "sparse"
    # Compare products to avoid threshold artifacts from rounded displayed ratios.
    def passes(num, den, count, floor, pct):
        return 100*float(r[num])*int(r[floor]) < pct*float(r[den])*int(r[count])
    ok = (passes("in_diff", "out_diff", "in_n", "out_n", 90) and
          passes("in_diff_tv", "out_diff_tv", "in_tv", "out_tv", 100))
    return "pass" if ok else "fail"


def measure(out, role):
    require(role in ("check", "audit"), role)
    locked(out, "screen_lock")
    med, _ = groups(read(out/"people.tsv"))
    data, _ = sources("reveal")
    intervals_by_pair = intervals(med, data)
    with np.load(out.parent/"work/reserved.npz") as z:
        mask = z["part"] == (1 if role == "check" else 2)
        chrom, bp, tv = [z[k][mask] for k in ("ch", "bp", "tv")]
        genotypes = dict(zip(med, z["g"][:, mask], strict=True))
    rows = []
    for (a, b), spans in sorted(intervals_by_pair.items()):
        x, y = genotypes[a], genotypes[b]
        valid = (x < 3) & (y < 3)
        diff = .5*(1-(x.astype("f")-1)*(y.astype("f")-1))
        inside = []
        for r in spans:
            inside.append(valid & (chrom == r["chrom"]) & (bp >= r["start_bp"]) & (bp <= r["end_bp"]))
        outside = valid & ~np.logical_or.reduce(inside)
        for span, keep in zip(spans, inside, strict=True):
            row = span.copy()
            for name, idx in (("in", keep), ("out", outside)):
                row[name+"_n"] = int(idx.sum())
                row[name+"_tv"] = int((idx & tv).sum())
                row[name+"_diff"] = float(diff[idx].sum())
                row[name+"_diff_tv"] = float(diff[idx & tv].sum())
            row["result"] = decide(row)
            rows.append(row)
    save(out, role, rows)
    print(role, len(rows), Counter(r["result"] for r in rows), flush=True)
    return rows


if __name__ == "__main__":
    measure(OUT, "check")
