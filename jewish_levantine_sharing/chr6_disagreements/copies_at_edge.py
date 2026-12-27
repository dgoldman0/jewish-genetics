"""Check fixed, previously phased copies on pre-defined parts of the interval."""
from itertools import product
from math import comb, prod
from collections import Counter

from locus import (CORE, BLOCK, START, END, SIX, FOCAL, OTHER, OUT, PANEL, ORIG, SEQ, load_runs, save,
                   read, np, verify_prior)
from genetic_kinship.phase_review import (PhasedDiploid, SingleAllele, review_phase, study40_replay_config)


def choices(d, runs):
    bp = d["bp"]
    typed = (d["modern"] < 3).all(0)
    training = typed & d["discovery"] & (bp >= BLOCK)
    old = [r for r in read(ORIG/"outputs/orientations.tsv") if r["chrom"] == "6" and r["sites"] == "original"]
    h = np.full((2, len(bp)), 3, "u1")
    _, i, j = np.intersect1d(bp, d["hbp"], return_indices=True)
    h[:, i] = d["hist"][:2, j]
    r, t = h
    joint = (h < 3).all(0) & typed
    assert np.array_equal(bp[joint], [int(row["bp"]) for row in SEQ])
    assert ((d["modern"][:, np.isin(bp, SIX)] == 1).all() and
            (t[np.isin(bp, SIX)] == 1).all() and (r[np.isin(bp, SIX)] != 1).all())
    masks = dict(left_flank=bp < CORE[0], first_to_last=(bp >= START) & (bp <= END),
                 prefix=(bp >= CORE[0]) & (bp <= END), first_250kb=d["valid"] & (bp < BLOCK),
                 rest=d["valid"] & (bp >= BLOCK), right_flank=bp > CORE[1],
                 six=np.isin(bp, SIX), remaining=d["valid"] & (bp > END))
    test, limits = [], []
    orient = list(product((0, 1), repeat=2))
    for k, (x, y) in enumerate(runs, 1):
        counts = np.array([((x[0, u] != y[0, v]) & training).sum() for u, v in orient])
        assert (counts == counts.min()).sum() == 1
        a, b = orient[counts.argmin()]
        assert f"{a}{b}" == old[k-1]["choice"]
        for index, name in enumerate(("selected", "right_swap", "left_swap", "both_swap")):
            u, v = a ^ (index//2), b ^ (index%2)
            xx, yy = x[0, u], y[0, v]
            mm = xx != yy
            bad_r = ~mm & (r < 3) & (r != 1) & (r != 2*xx)
            bad_t = ~mm & (t < 3) & (t != 1) & (t != 2*xx)
            bad = mm | bad_r | bad_t
            for part, mask in masks.items():
                sel = mask & typed
                known = sel & joint
                test.append(dict(run=k, choice=name, copies=f"{u}{v}", part=part,
                                 train_n=training.sum(), train_bad=counts[2*u+v], typed=sel.sum(),
                                 single_het=(sel & ((d["modern"] == 1).sum(0) == 1)).sum(),
                                 double_het=(sel & (d["modern"] == 1).all(0)).sum(),
                                 modern_bad=(mm & sel).sum(), both_agree=(sel & ~mm).sum(),
                                 r_test=(sel & ~mm & (r < 3)).sum(), r_bad=(sel & bad_r).sum(),
                                 t_test=(sel & ~mm & (t < 3)).sum(), t_bad=(sel & bad_t).sum(),
                                 any_bad=(bad & sel).sum(), joint=known.sum(), joint_bad=(known & bad).sum(),
                                 joint_tv=(known & d["trans"]).sum(), joint_tv_bad=(known & bad & d["trans"]).sum()))
            if name in ("selected", "both_swap"):
                for label, mask in [("modern", mm), ("any", bad), ("joint", bad & joint),
                                    ("R3359_exclusion", bad_r), ("ROQ4_exclusion", bad_t)]:
                    hit = bp[typed & mask & d["valid"]]
                    p, post = hit[hit <= END], hit[hit > END]
                    limits.append(dict(run=k, choice=name, evidence=label, n=len(hit),
                                       first=int(hit.min()) if len(hit) else ".",
                                       last_in_prefix=int(p.max()) if len(p) else ".",
                                       first_after=int(post.min()) if len(post) else ".",
                                       last=int(hit.max()) if len(hit) else "."))
    save(OUT/"copy_counts.tsv", test)
    save(OUT/"limits.tsv", limits)
    return h, joint


def location(d, h, joint):
    # Three heterozygotes and one R3359 homozygote define a comparable opportunity.
    p = d["bp"]
    test = joint & (d["modern"] == 1).all(0) & (h != 1).any(0)
    assert np.array_equal(p[test], [int(r["bp"]) for r in SEQ if r["decides"] == "historical"])
    rows, opportunities = [], []
    for i in np.flatnonzero(test):
        name = "both" if (h[:, i] != 1).all() else FOCAL if h[0, i] != 1 else OTHER
        opportunities.append(dict(bp=p[i], cm=round(d["cm"][i], 6), fixes=name,
                                  grid="original" if d["discovery"][i] else "other",
                                  tv=int(d["trans"][i]), disagrees=int(p[i] in SIX)))
    save(OUT/"opportunities.tsv", opportunities)
    for cohort in ("all", FOCAL):
        subset = [r for r in opportunities if cohort == "all" or r["fixes"] == cohort]
        observed = [r for r in subset if r["disagrees"]]
        assert [r["bp"] for r in observed] == SIX
        n, k = len(subset), len(SIX)
        for split in ("pooled", "grid"):
            def group(records):
                return Counter(r["grid"] if split == "grid" else "*" for r in records)
            inventory, needed = group(subset), group(observed)
            denom = prod(comb(inventory[s], c) for s, c in needed.items())
            runs = [i for i in range(n-k+1) if group(subset[i:i+k]) == needed]
            for event, starts in (("start", [0]), ("either_end", [0, n-k]), ("any_run", range(n-k+1))):
                num = len(set(starts) & set(runs))
                rows.append(dict(cohort=cohort, split=split, event=event, sites=n, discrepancies=k,
                                 original=sum(r["grid"] == "original" for r in subset),
                                 first_k=int(subset[:k] == observed), favorable=num, total=denom,
                                 fraction=f"{num/denom:.9g}"))
    save(OUT/"exchangeable.tsv", rows)


def toolkit(d, runs):
    cfg = study40_replay_config("PPS", mode="challenge", run_sensitivity=False)
    cm = d["hcm"]
    interval = (6, float(cm[d["b"]].min()), float(cm[d["b"]].max()))
    _, ix, j = np.intersect1d(d["bp"], d["hbp"], return_indices=True)
    names = ["B0418", "B0462"]
    rows = []
    for k, name in enumerate((FOCAL, OTHER)):
        raw = d["raw"][k, j]
        use = (d["modern"][:, ix] < 3).all(0) & np.isin(raw, [0, 2])
        i = ix[use]
        for run, pair in enumerate(runs, 1):
            for s in (0, 1):
                data = dict(people=[names[s], names[1-s], name], marker_stage="unspaced",
                            chrom=np.full(len(i), 6), bp=d["bp"][i], cm=cm[j[use]], tv=d["trans"][i],
                            ones=d["counts"][i, 0], zeros=d["counts"][i, 1],
                            observations=[PhasedDiploid(pair[s][0][:, i].T),
                                          PhasedDiploid(pair[1-s][0][:, i].T), SingleAllele(raw[use]//2)])
                res = review_phase(data, "PPS", interval, config=cfg)
                for view in ("pooled", "tv", "ts"):
                    for method in ("sumprod", "fhmm"):
                        fit = getattr(res, method+"_"+view)
                        row = dict(run=run, focal=names[s], historical=name, markers=len(i),
                                   six=int(np.isin(d["bp"][i], SIX).sum()), tv=d["trans"][i].sum(),
                                   eligible=int(res.coverage.eligible), event=res.event_label,
                                   flags=",".join(res.flags) or "-", method=method, view=view,
                                   preferred=fit.map_class if fit else "-")
                        if fit:
                            row.update({key: round(value, 7) for key, value in fit.post.items()})
                        rows.append(row)
    save(OUT/"toolkit.tsv", rows)


if __name__ == "__main__":
    verify_prior()
    d = dict(np.load(PANEL))
    runs = load_runs(6)
    h, joint = choices(d, runs)
    location(d, h, joint)
    toolkit(d, runs)
