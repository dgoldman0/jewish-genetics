"""Reconstruct conditional alleles, with pair-only and phase estimates kept apart."""
import numpy as np

from panel import CASES, ERFURT, OUT, WORK, PRIOR, save, read
from compare import predictions, load_runs
from scan_consensus import build_consensus_template


def aligned(d):
    """Align the complete union. A missing dosage stays 3, even after Beagle."""
    keep = d["valid"]
    bp = np.union1d(d["bp"][keep], d["hbp"])
    a, b = np.searchsorted(bp, d["hbp"]), np.searchsorted(bp, d["bp"][keep])
    ab = np.empty(len(bp), "U2")
    ab[a] = d["hab"]
    ab[b] = d["ab"][keep]
    assert np.array_equal(ab[a], d["hab"])
    rs = np.full(len(bp), ".", dtype=d["rs"].dtype)
    rs[b] = d["rs"][keep]
    tv = ~np.isin(ab, ["TC", "CT", "AG", "GA"])
    assert np.array_equal(tv[b], d["trans"][keep])
    hist = np.full((2, len(bp)), 3, "u1")
    hist[:, a] = d["hist"][:2]
    modern, raw = np.full_like(hist, 3), np.full_like(hist, 3)
    modern[:, b], raw[:, a] = d["modern"][:, keep], d["raw"]
    strict = np.zeros(len(bp), bool)
    strict[a] = (d["gp"][:2] >= .999).all(0)
    grid = np.full(len(bp), "other", "U12")
    grid[b[d["on2m"][keep]]] = "array_2M"
    grid[a[d["b"]]] = "original"
    assert np.array_equal(grid[b] == "original", d["discovery"][keep])
    return bp, ab, rs, tv, grid, hist, modern, raw, strict, a, b


def extract(ch, d, pred):
    bp, ab, rs, tv, grid, h, m, raw, strict, a, b = aligned(d)
    g = np.vstack([h, m])
    all4, joint, conflict = build_consensus_template(g)
    historic, called_h, bad_h = build_consensus_template(h)
    present, called_m, bad_m = build_consensus_template(m)
    hf, mf = (np.isin(x, [0, 2]) for x in (historic, present))
    fixed = np.isin(all4, [0, 2])
    assert np.array_equal(fixed, joint & ~conflict & (hf | mf))
    assert np.array_equal(all4[fixed & hf], historic[fixed & hf])
    assert np.array_equal(all4[fixed & mf], present[fixed & mf])
    proposed = np.full(len(bp), 3, "i1")
    proposed[b] = np.where(pred[d["valid"]] < 0, 3, 2*pred[d["valid"]])
    offered = proposed < 3
    assert (present[offered] == 1).all()
    observed = (raw < 3).sum(0)
    agreeing = ((raw < 3) & (raw == all4)).sum(0)
    # Do not infer a shared allele from a single observation of either homolog.
    statuses = np.select([fixed, all4 == 1, conflict], ["forced", "all_het", "conflict"], "incomplete")
    support = np.select([fixed & hf & mf, fixed & hf, fixed & mf],
                        ["both", "historical", "modern"], ".")
    coverage = np.ones(len(bp), bool)
    summaries = []
    for subset, use in (("original", grid == "original"), ("other", grid == "other"),
                        ("array_2M", grid == "array_2M"), ("all", coverage),
                        ("tv", tv), ("gp999", strict), ("two_raw", observed == 2),
                        ("two_raw_tv", (observed == 2) & tv)):
        known = fixed & (present == 1) & offered & use
        both = fixed & (observed == 2) & use
        summaries.append(dict(chrom=ch, sites=subset, union=use.sum(),
                              historical=(called_h & use).sum(), hist_bad=(bad_h & use).sum(),
                              hist_forced=(hf & use).sum(), modern=(called_m & use).sum(),
                              modern_bad=(bad_m & use).sum(), modern_forced=(mf & use).sum(),
                              joint=(joint & use).sum(), conflict=(conflict & use).sum(),
                              forced=(fixed & use).sum(), all_het=((all4 == 1) & use).sum(),
                              both=(fixed & hf & mf & use).sum(),
                              historical_decides=(fixed & hf & ~mf & use).sum(),
                              modern_decides=(fixed & mf & ~hf & use).sum(),
                              phase_test=known.sum(), phase_agree=(known & (all4 == proposed)).sum(),
                              phase_at_all_het=((all4 == 1) & offered & use).sum(),
                              raw_both=(both & (agreeing == 2)).sum(),
                              raw_one=(both & (agreeing == 1)).sum(), raw_neither=(both & (agreeing == 0)).sum()))
    code, left, right = CASES[ch]
    key = f"B{left:04},B{right:04}"
    for label, metrics in (("copy_counts", ("modern", "modern_oh", "joint", "conflicts", "tv", "tv_bad")),
                            ("withheld", ("called", "conflict", "with_history", "conflicts_with_history",
                                          "history_tv", "conflicts_with_history_tv"))):
        ref, = [r for r in read(PRIOR/(label+".tsv")) if r["test"] == code and
                (r.get("people") or r["first"]+","+r["second"]) == key]
        use = grid == ("original" if label == "copy_counts" else "other")
        for metric, mask in zip(metrics, [called_m, bad_m, joint, conflict, joint & tv, conflict & tv]):
            assert int(ref[metric]) == (use & mask).sum(), (code, metric)
    records = []
    for i, p in enumerate(bp):
        def base(x):
            return ab[i][1-int(x[i])//2] if x[i] in (0, 2) else "."

        def pair(x, bad):
            return "!" if bad[i] else "?" if x[i] == 1 else base(x)

        records.append(dict(chrom=ch, bp=p, rsid=rs[i], ref=ab[i][1], alt=ab[i][0], grid=grid[i],
                            tv=int(tv[i]), status=statuses[i], conditional_base=base(all4), decides=support[i],
                            historical_pair=pair(historic, bad_h), modern_pair=pair(present, bad_m),
                            modern_phase_only=base(proposed), both_gp999=int(strict[i]),
                            raw_observations=observed[i], raw_matches=agreeing[i] if fixed[i] else "."))
    checks = []
    if ch == 6:
        for name, at, x in [("B0324", b, d["bray_check"][d["valid"]]),
                            ("A0072", a, d["behar_check"]), ("I13865.AG", a, d["hist"][2])]:
            z = np.full(len(bp), 3, "u1")
            z[at] = x
            slices = [("whole", coverage)]
            if name == "I13865.AG":
                slices.append(("earlier_overlap", (bp >= ERFURT[0]) & (bp <= ERFURT[1])))
            for label, region in slices:
                for target, template in (("four", all4), ("historical", historic), ("modern", present)):
                    test = region & (z < 3) & np.isin(template, [0, 2])
                    wrong = test & (z != 1) & (z != template)
                    checks.append(dict(person=name, segment=label, template=target,
                                       called=test.sum(), conflicts=wrong.sum(),
                                       tv=(test & tv).sum(), tv_conflicts=(wrong & tv).sum()))
    return records, summaries, checks


def main():
    results, checks = [], []
    for ch in CASES:
        d = dict(np.load(WORK/f"chr{ch}.npz"))
        _, _, pred = predictions(ch, d, load_runs(ch))
        records, stats, comparisons = extract(ch, d, pred)
        save(OUT/("haplotype.tsv" if ch == 6 else "chr4_control.tsv"), records)
        results.extend(stats)
        checks.extend(comparisons)
        print(stats[3])
    save(OUT/"summary.tsv", results)
    save(OUT/"comparators.tsv", checks)


if __name__ == "__main__":
    main()
