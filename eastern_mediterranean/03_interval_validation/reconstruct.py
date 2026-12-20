"""Freeze the comparison people and calibrate the read reconstruction against pedigrees."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace
import sys
import numpy as np

from counts import PRIOR, OUT, WORK, IDS, Path, read, save, check, sha, panels, archive_calls, mapping, load_sample
from adaptive import cross_fit
from background_peers import profiles
from pedigree_model import grid, engine, observation, infer, segments, CONDITIONS
from pedigree_scan import frequencies
from pedigree import experiments, summarize
from pedigree_checks import second_copy

FOCAL = [v+".TW" for v in IDS[:2]]


def base_grid():
    p = mapping()
    return SimpleNamespace(**{k: getattr(p, k)[p.take] for k in ("chrom", "cm", "bp", "tv")})


def choose(old):
    d = old/"work/wide"
    panel = panels.load_panel(d/"panel.tsv", d/"panel.npz", old/"work/pilot.snp")
    fitted = cross_fit(panels.moments(panel))
    families, _, _ = profiles(fitted)
    group = {r["genetic_id"]: int(f) for r, f in zip(panel.rows, families, strict=True)}
    for r in read(PRIOR/"review.tsv"):
        if r["fit"] != "wide" or r["archive_degree"] == "-":
            continue
        lo, hi = sorted([group[r[k]] for k in ("a","b")])
        group = {k: lo if v == hi else v for k, v in group.items()}
    meta = {r["id"]: r for r in read(PRIOR/"people.tsv") if r["id"] in group}
    sv = sorted(k for k, r in meta.items() if r["site"].startswith("Sveta-Ana"))
    check(len(sv) == 6 and set(FOCAL) <= set(sv), "Cemetery")
    def choose_refs(alt):
        keep, used = [], {group[k] for k in sv}
        for k in sorted(meta, key=lambda x: (abs(float(meta[x]["mean_ce"])-1125),
                                             -int(meta[x]["snps1240k"]), x)):
            r = meta[k]
            if group[k] in used or r["region"] != "Balkans" or (not alt and r["country"] != "Croatia"):
                continue
            if "_d." in k or "_pmd." in k:
                continue
            keep.append(k)
            used.add(group[k])
            if len(keep) == 45:
                break
        check(len(keep) == 45, "Insufficient references")
        return keep
    cro, balk = choose_refs(False), choose_refs(True)
    save(OUT/"references.tsv", [dict(id=k, family=group[k], country=meta[k]["country"], site=meta[k]["site"],
         mean_ce=meta[k]["mean_ce"], snps=meta[k]["snps1240k"], croatian=int(k in cro), balkan=int(k in balk),
         cemetery=int(k in sv), focal=int(k in FOCAL)) for k in sorted(set(cro+balk+sv))])
    return sv, cro, balk, group


def references(old, lib):
    p = base_grid()
    g = grid(p)
    sv, cro, balk, family = choose(old)
    names, one = archive_calls(old)
    data = {name: one(name) for name in sorted(set(sv+cro+balk))}
    freq, alternate = frequencies(data, cro), frequencies(data, balk)
    known = {frozenset([r["a"], r["b"]]): r["read_class"] for r in read(PRIOR/"sveta_ana.tsv")}
    def process(pair):
        a, b = pair
        test = a in sv
        ref = freq if test else tuple(v-(data[a] == i)-(data[b] == i) for v, i in zip(freq, (1,0)))
        obs = observation(lib, p, g, ref, data[a], data[b])
        path, s = infer(lib, g, obs.score)
        label = known[frozenset(pair)] if test else "reference"
        return dict(a=a, b=b, group=label, markers=len(obs.idx), **s), obs.score, path
    pairs = list(combinations(cro, 2))+list(combinations(sv, 2))
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(process, pairs))
    save(OUT/"single.tsv", [r[0] for r in rows])
    # Include any background path in the simulation only from unrelated reference families.
    bg = [r for r in rows if r[0]["group"] == "reference"]
    np.savez(WORK/"reference.npz", freq=np.asarray(freq), alt=np.asarray(alternate),
             background=np.stack([r[1] for r in bg]), proxy=np.stack([r[2] for r in bg]),
             focal=np.stack([data[k] for k in FOCAL]))
    print("Reference and site pairs", len(bg), len(rows)-len(bg), flush=True)


def reconstruct(lib, simulate):
    g0 = mapping()
    p = base_grid()
    g = grid(p)
    samples = [load_sample(name, g0) for name in IDS[:2]]
    x, y = [SimpleNamespace(**{k: v[g0.take] for k, v in vars(s).items()}) for s in samples]
    with np.load(WORK/"reference.npz") as f:
        freq, alt, background, proxy, focal = [f[k] for k in ("freq", "alt", "background", "proxy", "focal")]
    main = observation(lib, p, g, freq, x, y)
    tv = observation(lib, p, g, freq, x, y, tv=True)
    single = observation(lib, p, g, freq, *focal)
    scans = {"reads": (main, 10), "tv": (tv, 10), "cost8": (main, 8), "cost12": (main, 12),
             "single": (single, 10), "sparse": (observation(lib, p, g, freq, x, y, gap=.04), 10),
             "balkan": (observation(lib, p, g, alt, x, y), 10),
             "two_copy": (second_copy(main, (x, y)), 10)}
    summaries, tracts = [], []
    eligible = (x.g >= 0) & (y.g >= 0)
    conflict = eligible & (abs(x.g-y.g) == 2)
    for arm, (obs, cost) in scans.items():
        path, summary = infer(lib, g, obs.score, cost)
        pieces = list(segments(g, path))
        totals = dict(core_cm=0., baseline_cm=0.)
        for c, a, b, lo, hi in pieces:
            mask = (g.bins >= lo) & (g.bins < hi)
            for name, start, end in (("core_cm", 80.22, 92.22), ("baseline_cm", 70.72, 125.84)):
                if c == 4:
                    totals[name] += max(0, min(end, b)-max(start, a))
            tracts.append(dict(arm=arm, chrom=c, start=a, end=b, length=b-a, sites=int(eligible[mask].sum()),
                               conflicts=int(conflict[mask].sum()), tv_sites=int((eligible & p.tv & mask).sum()),
                               tv_conflicts=int((conflict & p.tv & mask).sum())))
        summaries.append(dict(arm=arm, cost=cost, markers=len(obs.idx), bins=int((obs.counts>0).sum()),
                         segments=len(pieces), **summary, **{k: round(v, 3) for k, v in totals.items()}))
    save(OUT/"scans.tsv", summaries)
    save(OUT/"tracts.tsv", tracts, ["arm","chrom","start","end","length","sites","conflicts","tv_sites","tv_conflicts"])
    print("Read reconstruction", summaries[0], flush=True)
    if not simulate:
        return
    start = monotonic()
    local = [dict(id1=r["a"], id2=r["b"], group="parent", **{k:r[k] for k in
             ("total8", "total12", "n12", "longest")}) for r in read(OUT/"single.tsv") if r["group"]=="First Degree"]
    tables = dict(scans=summaries, local=local)
    with ThreadPoolExecutor(max_workers=6) as pool:
        trials, tables["transmission"], tables["banks"] = experiments(pool, lib, g,
                 (main, tv, single), background, proxy, start)
        summarize(pool, tables, trials)
    for k in ("transmission", "banks", "fits", "confusion", "controls"):
        save(OUT/(k+".tsv"), tables[k])
    print("Compatible", [r["model"] for r in tables["fits"] if r["arm"]=="reads" and r["compatible"]])


if __name__ == "__main__":
    with TemporaryDirectory(dir=WORK) as folder:
        lib = engine(folder)
        if sys.argv[1] == "reference":
            references(Path(sys.argv[2]), lib)
        else:
            reconstruct(lib, sys.argv[1] == "simulate")
