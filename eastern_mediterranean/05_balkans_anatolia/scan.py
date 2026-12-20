"""Reproduce the western searches, then test all Balkan–Anatolian combinations."""
import argparse
import multiprocessing as mp
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from cohort import ARMS, ids, key, references, roster, windows
from prepare import STAGE, WORK, OUT, PRIOR, WEST, bindings, rows, save, check, sha

sys.path.insert(0, str(STAGE))
import short

CONTEXT = None


def counts(group, alleles, family):
    members = {family[k]: k for k in group}
    check(len(members) == len(group), "Repeated reference family")
    freq = tuple(sum((alleles[name] == i for name in group),
                     np.zeros(len(next(iter(alleles.values()))), "i2")) for i in (1, 0))
    return members, freq


def fixed(info, g, p, obs, window):
    c, start, end = window
    lo, hi = (g.edges[c-1] + int(2*t) - g.first[c-1] for t in (start, end))
    mask = (obs.bins >= lo) & (obs.bins < hi)
    first = mask & (p.cm[obs.idx] < (start+end)/2)
    second = mask & ~first
    row = dict(**info, chrom=c, start=start, end=end, empty_bins=int((obs.counts[lo:hi] == 0).sum()))
    for name, part in (("first", first), ("second", second), ("total", mask)):
        n = int(part.sum())
        row[name+"_sites"] = n
        row[name+"_loglr"] = round(float(obs.loglr[part].sum()), 6) if n else "NA"
    return row


def score(task):
    a, b, arm, reverse = task
    lib, p, g, alleles, family, pools, targets = CONTEXT
    group, freq = pools["mixed" if arm == "tv" else arm]
    remove = [group[f] for f in sorted({family[a], family[b]}) if f in group]
    for k in remove:
        freq = tuple(v-(alleles[k] == i) for v, i in zip(freq, (1, 0), strict=True))
    info = dict(id1=a, id2=b, arm=arm, refs=len(group)-len(remove))
    x, y = (b, a) if reverse else (a, b)
    try:
        obs = short.observation(lib, p, g, freq, alleles[x], alleles[y], tv=arm == "tv")
    except ValueError as exc:
        if str(exc) != "No markers":
            raise
        return dict(**info, sites=0, bins=0, total8="NA", total12="NA", n12="NA",
                    longest="NA", intervals="untested"), None
    path, summary = short.infer(lib, g, obs.score)
    calls = ",".join(f"{c}:{s}:{e}" for c, s, e, _, _ in short.segments(g, path))
    row = dict(**info, sites=len(obs.idx), bins=int((obs.counts > 0).sum()),
               **summary, intervals=calls or "none")
    window = targets.get((a, b))
    return row, fixed(info, g, p, obs, window) if window else None


def reproduce(workers, lib, p, g, alleles, family, meta, refs, links, controls):
    pools = {}
    for r in refs:
        pools.setdefault((r["region"], r["kind"]), []).append(r["id"])
    pools = {k: counts(group, alleles, family) for k, group in pools.items()}
    short.CONTEXT = (lib, p, g, alleles, meta, family, pools)
    required = {key(e, w) for e in links for w, _ in links[e]} | {key(*k) for k in controls}
    expected = [r for file in ("short", "short_checks") for r in rows(WEST/(file+".tsv"))
                if key(*ids(r)) in required]
    tasks = [(*ids(r), r["arm"]) for r in expected]
    check(len(tasks) == 177 and {(key(a, b), t) for a,b,t in tasks} ==
          {(k, t) for k in required for t in ("mixed", "tv", "regional")}, "Historical replay scope")
    with mp.get_context("fork").Pool(workers) as pool:
        actual = pool.map(short.score, tasks, chunksize=4)
    save(WORK/"previous.tsv", expected)
    save(WORK/"reproduced.tsv", actual)
    check(rows(WORK/"reproduced.tsv") == expected, "Historical replay")
    print("Reproduced", len(tasks), "western and control results", flush=True)
    short.CONTEXT = None
    return dict(file="western_subset", forward=sha(WORK/"previous.tsv"), reverse=sha(WORK/"reproduced.tsv"))


def run(old, workers):
    global CONTEXT
    bindings()
    pairs, controls, links, family, meta = roster(PRIOR, WEST)
    p, alleles, damage = short.dataset(old)
    check(set(alleles) == set(family) and damage == {"I20322_d.AG"}, "Panel or damage")
    refs = list(short.references(meta, family, damage))
    check(refs == rows(WEST/"short_references.tsv"), "Original reference groups")
    groups = references(WEST)
    save(OUT/"references.tsv", (dict(pool=k, id=name, region=meta[name]["region"], family=family[name])
                                for k, group in groups.items() for name in group))
    tasks = [(a, b, arm) for a, b in [*pairs, *controls] for arm in ARMS]
    with TemporaryDirectory(dir=WORK) as d:
        short.probabilities()
        lib, g = short.engine(d), short.grid(p)
        audit = [reproduce(workers, lib, p, g, alleles, family, meta, refs, links, controls)]
        pools = {k: counts(group, alleles, family) for k, group in groups.items()}
        CONTEXT = (lib, p, g, alleles, family, pools, windows(pairs, links))
        with mp.get_context("fork").Pool(workers) as pool:
            for rev, dest in ((False, OUT), (True, WORK/"reverse")):
                start = monotonic()
                order = tasks[::-1] if rev else tasks
                data = pool.map(score, [(*t, rev) for t in order], chunksize=4)
                if rev:
                    data.reverse()
                save(dest/"short.tsv", (r for r, _ in data))
                save(dest/"windows.tsv", (w for _, w in data if w))
                print("Reversed" if rev else "Forward", len(data), "tests in",
                      round(monotonic()-start, 3), "seconds", flush=True)
    for name in ("short.tsv", "windows.tsv"):
        audit.append(dict(file=name, forward=sha(OUT/name), reverse=sha(WORK/"reverse"/name)))
    check(all(r["forward"] == r["reverse"] for r in audit), "Order dependence")
    save(OUT/"replay.tsv", audit)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical", type=Path)
    ap.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = ap.parse_args()
    run(args.historical, args.workers)
