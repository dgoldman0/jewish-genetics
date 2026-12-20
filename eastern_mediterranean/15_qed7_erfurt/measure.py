"""Replay the original short scan and evaluate recovery at the registered spans."""
from pathlib import Path
from types import SimpleNamespace
from tempfile import TemporaryDirectory
from time import monotonic
import argparse
import sys

import numpy as np

from audit import A, B, ARMS, SPANS, OLD, OUT, ROOT, HERE, RUNS, SNP, rows, write, check, digest, pair


def inputs(args):
    files = {}
    for r in rows(OUT / "inputs.tsv"):
        group, name = r["scope"], r["file"]
        if group == "repo":
            p = ROOT / name
        elif group == "wide" and name == "panel.npz":
            p = args.wide / "wide" / name
        else:
            p = getattr(args, group) / name
        check(p.stat().st_size == int(r["size_bytes"]) and digest(p) == r["sha256"], name)
        files[name] = p
    return files


def read_map(path):
    with path.open() as fp:
        def fields():
            for line in fp:
                _, c, m, pos, a, b = line.split()
                yield int(c), int(pos), 100*float(m), a+b
        data = np.fromiter(fields(), dtype=[("chrom", "i4"), ("bp", "i4"), ("cm", "f8"),
                                           ("ab", "U2")]).view(np.recarray)
    key = data.chrom.astype("i8")*10**9 + data.bp
    check(np.all(np.diff(key) > 0), "Positions must be unique and sorted")
    return data, key


def panels(files):
    p, pk = read_map(files["pilot.snp"])
    full, fk = read_map(files[SNP])
    keep = np.searchsorted(fk, pk)
    check(len(keep) == 1145078 and np.array_equal(fk[keep], pk), "Map positions")
    check(np.array_equal(full.ab[keep], p.ab), "Allele ordering")
    extra = np.setdiff1d(np.arange(len(fk)), keep, assume_unique=True)
    check(len(extra) == 98453 and np.isin(full.ab[extra], ["AT", "TA", "CG", "GC"]).all(),
          "Additional transversions")
    # Keep the original cM scale. The two source files use different maps.
    for c in range(1, 23):
        i, j = np.flatnonzero(p.chrom == c), np.flatnonzero(full.chrom == c)
        full.cm[j] = np.interp(full.bp[j], p.bp[i], p.cm[i])
    check(np.array_equal(full.cm[keep], p.cm), "Genetic coordinates")
    return p, full[extra], keep, extra


def marker_data(z, ids, n):
    keys = z["genetic_id"].astype(str).tolist()
    check(len(keys) == len(set(keys)) and ids <= set(keys), "Panel ids")
    raw = z["packed_mat"]
    for k in sorted(ids):
        r = raw[keys.index(k)]
        gt = ((r[:, None] >> np.array([6, 4, 2, 0], dtype="u1")) & 3).ravel()[:n]
        check(not (gt == 1).any(), k)
        yield k, np.where(gt < 3, gt // 2, 2).astype("u1")


def load(files):
    p, more, common, extra = panels(files)
    families = {r["id"]: r["family"] for r in rows(OLD+"outputs/families.tsv")}
    refs = rows(OLD+"outputs/short_references.tsv")
    pools = {arm: [r["id"] for r in refs if r["region"] == "Levant" and r["kind"] == arm
                   and r["family"] not in (families[A], families[B])] for arm in ("mixed", "regional")}
    check([len(v) for v in pools.values()] == [42, 21] and all(
        len(v) == len({families[k] for k in v}) for v in pools.values()), "Reference families")
    ids = set([A, B] + pools["mixed"] + pools["regional"])
    with np.load(files["panel.npz"]) as z:
        old = dict(marker_data(z, ids, len(p)))
    new = {}
    with np.load(files["all.npz"]) as z:
        for k, gt in marker_data(z, ids, len(p)+len(extra)):
            check(np.array_equal(old[k], gt[common]), f"Panel disagreement for {k}")
            new[k] = gt[extra]
    with np.load(files["map.npz"]) as z:
        q, tv, cm = z["q"], z["tv"], z["cm"]
        check(np.allclose(p.cm, cm, rtol=0, atol=1e-9) and
              np.array_equal(tv, np.isin(p.ab, ["AC", "CA", "GT", "TG"])), "Prepared map")
    original = (q >= .05) & (q <= .95) & (old[A] < 2) & (old[B] < 2)
    original[np.load(files["both_arrays.npy"])] = False
    return pools, (p, old, original), (more, new, np.zeros(len(extra), bool))


def prepare(mod, lib, sites, alleles, refs, tv):
    ch, cm, bp = sites.chrom.copy(), sites.cm.copy(), sites.bp
    ban = ((ch == 6) & (bp >= 25000000) & (bp <= 35000000)) | (
        (ch == 8) & (bp >= 7000000) & (bp <= 13000000))
    pair_calls = [np.where(ban, 2, alleles[k]).astype("u1") for k in (A, B)]
    data = SimpleNamespace(chrom=ch, cm=cm, tv=~np.isin(sites.ab, ["AG", "GA", "TC", "CT"]))
    g = mod.grid(data)
    counts = tuple(sum((alleles[k] == v for k in refs), np.zeros(len(cm), "i2")) for v in (1, 0))
    obs = mod.observation(lib, data, g, counts, *pair_calls, tv=tv)
    return data, g, obs


def coverage(arm, key, data, calls, orig, obs):
    lo, hi = SPANS[key]
    within = (data.chrom == 3) & (data.cm >= lo) & (data.cm < hi)
    have = within & (calls[A] < 2) & (calls[B] < 2)
    retained = obs.idx[within[obs.idx]]
    return dict(arm=arm, span=key, start_cm=lo, end_cm=hi, joint=int(have.sum()),
                joint_tv=int((have & data.tv).sum()), original=int((orig & within).sum()),
                original_tv=int((orig & within & data.tv).sum()), retained=len(retained),
                retained_tv=int(data.tv[retained].sum()), reused=int(orig[retained].sum()),
                genome=len(obs.idx))


def decompose(arm, key, data, orig, aligned, obs):
    lo, hi = SPANS[key]
    idx = obs.idx
    within = (data.chrom[idx] == 3) & (data.cm[idx] >= lo) & (data.cm[idx] < hi)
    for group, use in (("historical", orig[idx]), ("array", aligned[idx]),
                       ("outside_frequency", ~(orig[idx] | aligned[idx]))):
        sub = use & within
        yield dict(arm=arm, span=key, group=group, sites=int(sub.sum()),
                   transversions=int(data.tv[idx[sub]].sum()), score=round(float(obs.loglr[sub].sum()), 10))


def overlap(mod, lib, g, obs, block, sims):
    # The original engine keeps only calls of 16 half-cM bins or more.
    # Two such calls cannot each overlap at least half of one contiguous span.
    track = obs.score.copy()
    width = block.stop - block.start
    lengths = np.zeros(len(sims), int)
    for i, bins in enumerate(sims):
        track[block] = bins
        path, _ = mod.infer(lib, g, track)
        hits = path[block]
        if hits.any():
            cuts = np.flatnonzero(np.diff(np.r_[0, hits, 0])).reshape(-1, 2)
            lengths[i] = max(y-x for x, y in cuts)
    return dict(any=int((lengths > 0).sum()), half=int((2*lengths >= width).sum()),
                full=int((lengths == width).sum()))


def evaluate(mod, lib, arm, key, g, obs):
    lo, hi = SPANS[key]
    start = int(g.edges[2]) + lo*2 - g.first[2]
    width = (hi-lo)*2
    block = slice(start, start+width)
    m = (obs.bins >= start) & (obs.bins < start+width)
    sub = SimpleNamespace(a=obs.a[m], b=obs.b[m], bins=obs.bins[m]-start,
                          counts=obs.counts[block], matrix=obs.matrix[:, :, m], single=True)
    check(m.any() and np.array_equal(sub.counts, np.bincount(sub.bins, minlength=width)), "Bins")
    actual = float(obs.loglr[m].sum())
    for state in (0, 1):
        seed = 2026122000 + 10*ARMS.index(arm) + 2*list(SPANS).index(key) + state
        scores = mod.profiles(sub, state, 0., seed, size=RUNS)
        sums = scores[:, sub.counts > 0].sum(axis=1, dtype=float)
        if not state:
            cutoff = np.quantile(sums, .95)
        summary = (dict(any="NA", half="NA", full="NA") if arm.startswith("extra_")
                   else overlap(mod, lib, g, obs, block, scores))
        yield dict(arm=arm, span=key, copies=state, seed=seed, trials=RUNS,
                   sites=int(m.sum()), empty_bins=int((sub.counts == 0).sum()), **summary,
                   observed=round(actual, 8), at_or_below=int((sums <= actual).sum()),
                   at_or_above=int((sums >= actual).sum()), above_null95=int((sums > cutoff).sum()),
                   **{k: round(float(np.quantile(sums, q)), 8) for k, q in
                      [("q025", .025), ("median", .5), ("q95", .95), ("q975", .975)]})


def background(arm, sites, obs, minimum):
    chrom, cm = sites.chrom[obs.idx], sites.cm[obs.idx]
    for c in range(1, 23):
        if c == 3:
            continue
        times = sites.cm[sites.chrom == c]
        for start in range(0, int(times.max()) - 7, 8):
            if start < times.min():
                continue
            use = (chrom == c) & (cm >= start) & (cm < start+8)
            if use.sum() >= minimum:
                yield dict(arm=arm, chrom=c, start_cm=start, end_cm=start+8,
                           sites=int(use.sum()), score=round(float(obs.loglr[use].sum()), 8),
                           mean=round(float(obs.loglr[use].mean()), 10))


def run(args):
    t = monotonic()
    files = inputs(args)
    sys.path.insert(0, str(args.method.resolve()))
    import pedigree_model as mod
    check(Path(mod.__file__).resolve() == files["pedigree_model.py"].resolve(), "Method source")
    pools, old, more = load(files)
    print("Public panels aligned", round(monotonic()-t, 2), flush=True)
    prior = {r["arm"]: r for name in ("short", "short_checks")
             for r in pair(OLD+"outputs/"+name+".tsv", ("id1", "id2"))}
    sites, trials, controls, contributions = [], [], [], []
    aligned = np.zeros(len(old[0]), bool)
    aligned[np.load(files["both_arrays.npy"])] = True
    check(not (aligned & old[2]).any(), "Discovery marker separation")
    work = HERE / "work"
    work.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=work) as tmp:
        lib = mod.engine(tmp)
        for arm in ARMS:
            auxiliary = arm.startswith("extra_")
            snps, gt, orig = more if auxiliary else old
            refs = pools["regional" if arm.endswith("regional") else "mixed"]
            data, g, obs = prepare(mod, lib, snps, gt, refs, arm == "tv")
            if not auxiliary:
                earlier = prior[arm]
                path, _ = mod.infer(lib, g, obs.score)
                check(not path.any() and earlier["intervals"] == "none"
                      and len(obs.idx) == int(earlier["sites"])
                      and int((obs.counts > 0).sum()) == int(earlier["bins"]), "Replay "+arm)
            for key in SPANS:
                row = coverage(arm, key, data, gt, orig, obs)
                sites.append(row)
                if not args.count_only:
                    if not auxiliary:
                        contributions.extend(decompose(arm, key, data, orig, aligned, obs))
                    elif key == "core":
                        controls.extend(background(arm, snps, obs, row["retained"]))
                    results = list(evaluate(mod, lib, arm, key, g, obs))
                    check(row["retained"] == results[0]["sites"], "Position count")
                    trials.extend(results)
            print(arm, sites[-3], round(monotonic()-t, 2), flush=True)
    write(args.out / "coverage.tsv", sites)
    if not args.count_only:
        write(args.out / "recovery.tsv", trials)
        write(args.out / "background.tsv", controls)
        write(args.out / "contributions.tsv", contributions)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for flag in ("method", "wide", "archive", "survey", "prepared", "out"):
        ap.add_argument("--"+flag, type=Path, required=True)
    ap.add_argument("--count-only", action="store_true")
    run(ap.parse_args())
