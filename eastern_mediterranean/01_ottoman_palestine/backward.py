"""Recompute the 27 archived starts from the pair that reached Tell el-Hesi."""
from collections import Counter
import csv

import numpy as np

from prepare import HERE, HESI, OLD, OUT, check, read, save

import historical_screen as screen
from arrays import calls, freq, match


def modern(paths, tables, packed, ch, bp, cm, tv, bases):
    names = [s.split()[1] for s in paths["fam"].read_text().splitlines()]
    with paths["tsv"].open() as f:
        labels = {r["orig_id"]: (r["broad_group"], r["fine_pop"]) for r in csv.DictReader(f, delimiter="\t")}
    keep = np.setdiff1d(np.arange(len(names)), [int(r["row"]) for r in tables["people"]])
    check(len(keep) == 1449 and [labels[names[i]] for i in keep] ==
          [(r["broad"], r["population"]) for r in tables["labels"]], "Public array order")
    loc, index, flip = match(paths["bim"], ch.astype("i8")*10**9 + bp, bases)
    g = calls(paths["bed"], len(names), index, flip, keep)
    p = freq(g)
    use = ((p >= .1) & (p <= .9) &
           ~(((ch[loc] == 6) & (bp[loc] >= 25000000) & (bp[loc] <= 35000000)) |
             ((ch[loc] == 8) & (bp[loc] >= 7000000) & (bp[loc] <= 13000000))))
    check(len(loc) == 155282 and use.sum() == 125222 and tv[loc[use]].sum() == 21895, "Grid")
    loc, g, p = loc[use], g[:, use], p[use]
    grids = {"AA": (loc, g, p)}
    folder = HERE/OLD/"outputs"
    seeds = read(folder/"seeds.tsv")
    focus = [r for r in seeds if (r["a"], r["b"]) == ("A0006", "A0454")]
    check(len(focus) == 27 and len(seeds) == 5120, "Start count")
    windows = screen.groups()
    sites = np.unique(np.concatenate([np.arange(*np.searchsorted(loc, windows[r["window"]][::2]))
                                      for r in focus]))
    people = [r for r in read(folder/"quality.tsv") if r["exclude"] == "none"]
    lookup = {r["id"]: i for i, r in enumerate(people)}
    idx = np.array([int(r["idx"]) for r in people])
    ref = np.array([int(r["idx"]) for r in people if r["role"] == "BG_HISTORICAL"])
    q = np.full(len(ch), np.nan)
    for k in range(0, len(sites), 512):
        part = loc[sites[k:k+512]]
        q[part] = freq(screen.raw(packed, ref, part))
    archive = read(folder/"hits.tsv")
    expected = {(r["seed"], r["id"]): r for r in archive}
    check(len(expected) == len(archive), "Duplicate archived match")
    chosen = {r["seed"] for r in focus}
    results, counts, sisters, matched = [], [], [], set()
    for row in focus:
        key = row["seed"]
        pos, mid, a, f = screen.template(row, grids, windows, q)
        check(np.isfinite(q[pos]).all() and (ch[pos] == int(row["chrom"])).all(), "Marker map")
        y = screen.fraction(screen.raw(packed, idx, pos))
        v = screen.both(a, y, f, q[pos], tv[pos], mid)
        enough, passed = screen.assess(v)
        ids = np.flatnonzero(passed.all(1))
        counts.append(dict(seed=key, chrom=row["chrom"], start_bp=row["start_bp"], end_bp=row["end_bp"],
                           testable=int(enough.all(1).sum()), matches=len(ids),
                           other_matches=sum(people[i]["id"] not in HESI for i in ids)))
        for i in sorted(set(ids) | {lookup[name] for name in HESI}):
            who = people[i]["id"]
            rec = screen.detail(row, who, v[i], a, y[i], q[pos], tv[pos], cm[pos], mid)
            if who in HESI:
                sisters.append(dict(chrom=row["chrom"], testable=int(enough[i].all()),
                                    passed=int(passed[i].all()), **rec))
            if passed[i].all():
                reference = expected[key, who]
                check(all(abs(float(rec[k])-float(reference[k])) <= 1e-7
                          for k in rec if k not in ("seed", "id")), (key, who, "Score mismatch"))
                matched.add((key, who))
                results.append(dict(seed=key, id=who, priority=rec["priority"], balanced=rec["balanced"]))
    check(matched == {k for k in expected if k[0] in chosen}, "Mismatch with archived starts")
    save(OUT/"sisters.tsv", sisters)
    save(OUT/"modern.tsv", counts)
    save(OUT/"matches.tsv", results)
    by_pair = Counter((r["a"], r["b"]) for r in seeds)
    n = Counter(by_pair.values())
    save(OUT/"opportunities.tsv", [dict(starts=k, pairs=n[k]) for k in sorted(n)])
    print(len(people), "historical rows,", len(matched), "documented matches reproduced", flush=True)
