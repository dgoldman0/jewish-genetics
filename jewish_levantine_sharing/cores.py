"""Fixed-locus replication and bidirectional toolkit phase challenge."""
from collections import defaultdict
from pathlib import Path
import subprocess

import h5py
import numpy as np
from prepare import old, HIST, MODERN, h5_map, GRIDS, PREFIX
from register import OUT, WORK, save, read
from scan_consensus import build_consensus_template, eval_template_scores
from genetic_kinship.phase_review import (
    PhasedDiploid, SingleAllele, UnphasedDiploid, review_phase, study40_replay_config,
)


def reference(ch, lo, hi, pos, ref, alt, flip):
    """Count alleles in 1000 Genomes excluding CEU, present among controls."""
    dst = WORK / f"af_{ch}_{lo}_{hi}.npy"
    if not dst.exists():
        panel = WORK / "non_ceu.txt"
        ids = [r["sample"] for r in read(old.KG_PANEL_FILE) if r["pop"] != "CEU"]
        assert len(ids) == 2405
        panel.write_text("\n".join(ids)+"\n")
        bcf = old.KG_REF_DIR / f"ALL.chr{ch}.biallelic_snps.bcf"
        with subprocess.Popen([old.BCFTOOLS, "view", "-S", panel, "-r", f"{ch}:{lo}-{hi}",
                               "-m2", "-M2", "-v", "snps", "-Ou", bcf],
                              stdout=subprocess.PIPE) as stream:
            lines = subprocess.check_output([old.BCFTOOLS, "query", "-f",
                                             "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n"],
                                            stdin=stream.stdout).splitlines()
            assert stream.wait() == 0
        idx = {int(k): j for j, k in enumerate(pos)}
        counts = np.zeros((len(idx), 2), "i4")
        seen = set()
        for line in lines:
            bp, r, a, ac, an = line.split()
            i = idx.get(int(bp))
            if i is None:
                continue
            if i in seen or (ref[i], alt[i]) != (r, a):
                counts[i] = 0
            else:
                counts[i] = [int(ac), int(an)-int(ac)]
            seen.add(i)
        counts[flip] = counts[flip, ::-1]
        np.save(dst, counts)
    return np.load(dst)


def slab(d, r):
    ch, lo, hi = [int(r[x]) for x in ("chrom", "start_bp", "end_bp")]
    with h5py.File(old.H5_35_DIR / f"ch{ch}.h5") as h, h5py.File(old.S52_H5_DIR / f"ch{ch}.h5") as e:
        for field in ("POS", "REF", "ALT", "MAP"):
            assert np.array_equal(h["variants/"+field][:], e["variants/"+field][:])
        a, b, flip = h5_map(h, d, ch)
        cm = h["variants/MAP"][:][b].astype(float)*100
        ok = (d["bp"][a] >= lo) & (d["bp"][a] <= hi)
        if r["locus"] == "opposite":
            ok &= (cm >= 27.042) & (cm <= 33)
        a, b, flip, cm = (x[ok] for x in (a, b, flip, cm))
        calls = {}
        for panel in (h, e):
            names = panel["samples"][:].astype(str).tolist()
            sl = slice(b[0], b[-1]+1)
            # HDF5 is chunked by marker. Read the complete interval once.
            gt = panel["calldata/GT"][sl][b-b[0]].astype("i1")
            prob = panel["calldata/GP"][sl][b-b[0]]
            valid = (prob.max(2) >= .99) & (gt.min(2) >= 0) & (gt.max(2) <= 1)
            gt[flip] = 1-gt[flip]
            gt[~valid] = -1
            for j, name in enumerate(names):
                if name in d["ids"]:
                    calls[name] = gt[:, j]
        ref, alt = [h["variants/"+k][:][b] for k in ("REF", "ALT")]
        # The opposite-copy control uses a subinterval of the positive.
        counts = reference(ch, int(d["bp"][a[0]]), int(d["bp"][a[-1]]),
                           d["bp"][a], ref, alt, flip)
    return a, cm, counts, calls


def dosage(gt):
    return np.where(gt[:, 0] >= 0, gt.sum(1), 3).astype("u1")


def project(loc, matrix, a):
    _, i, j = np.intersect1d(loc, a, assume_unique=True, return_indices=True)
    g = np.full((len(matrix), len(a)), 3, "u1")
    g[:, j] = matrix[:, i]
    return g, np.isin(a, loc, assume_unique=True)


def screen(g, mask, f, q, tv, halves, tpl_ok):
    common = (q >= .05) & (q <= .95)
    fixed = mask & ((f == 2) | (f == 0))
    mismatch = fixed & (g < 3) & (g != f) & (g != 1)
    n, oh, oh_tv = (fixed & (g < 3)).sum(1), mismatch.sum(1), (mismatch & tv).sum(1)
    results = dict(available=np.full(len(g), fixed.sum()), called=n, conflicts=oh, tv_conflicts=oh_tv)
    eligible = np.full(len(g), tpl_ok)
    both = eligible.copy()
    for i, half in enumerate(halves):
        use = common & fixed & half
        exp = np.where(f[use] == 2, q[use], 1-q[use])
        nn, z, tn, zt, enough, _, passes = eval_template_scores(
            g[:, use], f[use], exp, tv[use], min_n=25, min_tv=5, min_z=2.5, min_ztv=0.)
        eligible &= enough & (tn >= 5)
        both &= passes
        for key, arr in (("n", nn), ("tv", tn), ("z", z.round(5)), ("ztv", zt.round(5))):
            results[key+str(i+1)] = arr
    low = (10*n >= 9*fixed.sum()) & (oh <= 1) & (oh_tv == 0)
    results.update(eligible=eligible.astype(int), split=both.astype(int), low=low.astype(int),
                   strict=(both & low).astype(int))
    return results


def review(r, person, x, cm, counts, calls, raw, d, a):
    """The focal historical person is phased. The other contributes one raw allele."""
    for focal, other in ((r["first"], r["second"]), (r["second"], r["first"])):
        y = raw[other][a]
        use = ((counts.sum(1) > 0) & (x < 3) & (calls[focal][:, 0] >= 0)
               & ((y == 0) | (y == 2)))
        opposite = (x != 1) & (x != y)
        tv = d["is_tv"][a]
        available = (x < 3) & ((y == 0) | (y == 2))
        rec = dict(test=r["test"], person=person, focal=focal, raw=other,
                   raw_n=available.sum(), raw_opposed=(opposite & available).sum(),
                   raw_tv=(available & tv).sum(), raw_opposed_tv=(opposite & available & tv).sum(),
                   joint=use.sum(), joint_tv=(use & tv).sum())
        ch = int(r["chrom"])
        data = dict(people=[focal, person, other], marker_stage="unspaced",
                    chrom=d["chrom"][a][use], bp=d["bp"][a][use], cm=cm[use],
                    tv=tv[use], ones=counts[use, 0], zeros=counts[use, 1],
                    observations=[PhasedDiploid(calls[focal][use]), UnphasedDiploid(x[use]),
                                  SingleAllele(y[use]//2)])
        res = review_phase(data, "PDS", (ch, float(cm.min()), float(cm.max())),
                           config=study40_replay_config("PDS", mode="challenge", run_sensitivity=False))
        sp, st = res.sumprod_pooled, res.sumprod_tv
        rec.update(status=res.status, eligible=int(res.coverage.eligible), ts_used=res.coverage.used_ts,
                   tv_used=res.coverage.used_tv, event=res.event_label, flags=",".join(res.flags) or "-",
                   pooled=sp.map_class if sp else "-", tv=st.map_class if st else "-",
                   p_cont=round(sp.post["continuous"], 6) if sp else "-",
                   tv_cont=round(st.post["continuous"], 6) if st else "-",
                   p_opposite=round(sp.nonshared_opposite_bridge_prob, 6)
                   if sp and sp.nonshared_opposite_bridge_prob is not None else "-")
        yield rec


def main():
    d, modern = (dict(np.load(p)) for p in (HIST, MODERN))
    raw = dict(zip(d["ids"], d["g"]))
    participants = {r["id"]: r for r in read(OUT/"modern.tsv")}
    sets = defaultdict(list)
    for r in read(OUT/"intervals.tsv"):
        sets[r["chrom"], r["start_bp"], r["end_bp"], r["locus"] == "opposite"].append(r)
    templates, scores, phase, calibration, quality = [], [], [], [], []
    summary = defaultdict(lambda: defaultdict(set))
    by_group = defaultdict(lambda: defaultdict(set))
    for items in sets.values():
        a, cm, counts, calls = slab(d, items[0])
        q = np.divide(counts[:, 0], counts.sum(1), out=np.full(len(a), np.nan),
                      where=counts.sum(1) > 0)
        tv = d["is_tv"][a]
        projected = {k: project(modern[k+"_loc"], modern[k], a) for k in GRIDS}
        projected["thin"] = projected["DG"][0], projected["DG"][1] & projected["AA"][1]
        for r in items:
            test, locus = r["test"], r["locus"]
            gt = np.stack([dosage(calls[r[k]]) for k in ("first", "second")])
            f, joint, bad = build_consensus_template(gt)
            disc = ((d["bp"][a]-int(r["start_bp"]))//250000) % 2 == 0
            halves = [disc, ~disc]
            tpl = dict(test=test, sites=len(a), cm_start=round(cm.min(), 5), cm_end=round(cm.max(), 5),
                       frequency_sites=np.isfinite(q).sum())
            valid = True
            for i, half in enumerate(halves, 1):
                n, errors = (joint & half).sum(), (bad & half).sum()
                forced = (((f == 0) | (f == 2)) & half).sum()
                tpl.update({f"joint{i}": n, f"bad{i}": errors, f"forced{i}": forced})
                valid &= bool(forced >= 32 and errors <= .025*n)
            templates.append(dict(tpl, template_ok=int(valid)))
            for k, g in zip(("first", "second"), gt):
                y = raw[r[k]][a]
                good = ((g == 0) | (g == 2)) & ((y == 0) | (y == 2))
                quality.append(dict(test=test, sample=r[k], called_homo=good.sum(),
                                    discordant=((y != g) & good).sum(), tv=(good & tv).sum(),
                                    tv_discordant=((y != g) & good & tv).sum()))
            grids = dict(projected)
            person = r["nominee"]
            if person in calls:
                grids = {"internal": (dosage(calls[person])[None, :], np.ones(len(a), bool))}
            elif r["set"] != "core":
                grid = participants[person]["grid"]
                grids = {grid: projected[grid]}
            results = {}
            for grid, (g, mask) in grids.items():
                s = screen(g, mask, f, q, tv, halves, valid)
                results[grid] = s
                for j in range(len(g)):
                    who = person if grid == "internal" else f"{PREFIX.get(grid, 'D')}{j:04}"
                    if r["set"] != "core" and person != who:
                        continue
                    if r["set"] == "core":
                        p = participants[who]
                        for agg in (summary[locus, grid], by_group[locus, grid, p["group"], p["panel"], p["population"]]):
                            agg["total"].add(who)
                            for flag in ("eligible", "split", "strict"):
                                if s[flag][j]:
                                    agg[flag].add(who)
                        if not s["split"][j]:
                            continue
                    scores.append(dict(test=test, grid=grid, person=who, **{k: v[j] for k, v in s.items()}))
                    if grid != "thin" and (r["set"] != "core" or s["strict"][j]):
                        phase.extend(review(r, who, g[j], cm, counts, calls, raw, d, a))
            if r["set"] == "core":
                thin, full = results["thin"], results["DG"]
                subset = thin["strict"] == 1
                worse = (full["conflicts"] > 1) | (full["tv_conflicts"] > 0)
                calibration.append(dict(test=test, thin_tested=thin["eligible"].sum(),
                                        thin_strict=subset.sum(), contradicted=(subset & worse).sum(),
                                        confirmed=(subset & (full["strict"] == 1)).sum(),
                                        dense_strict=full["strict"].sum()))
            print(test, locus, valid, "reviews", len(phase), flush=True)
    def totals(agg):
        return {k: len(agg[k]) for k in ("total", "eligible", "split", "strict")}
    save(OUT/"templates.tsv", templates)
    save(OUT/"polarity.tsv", quality)
    save(OUT/"candidates.tsv", scores)
    save(OUT/"phase.tsv", phase)
    save(OUT/"calibration.tsv", calibration)
    save(OUT/"core_summary.tsv", [dict(locus=l, grid=g, **totals(v))
                                 for (l, g), v in sorted(summary.items())])
    save(OUT/"populations.tsv", [dict(locus=l, grid=g, group=k, panel=p, population=f, **totals(v))
                                for (l, g, k, p, f), v in sorted(by_group.items())])


if __name__ == "__main__":
    main()
