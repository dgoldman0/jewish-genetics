"""Post-reconstruction checks in CHECKS.md. Do not alter the primary sequence."""
import numpy as np

from panel import OUT, WORK, TESTS, CASES, ERFURT, REPS, save, read
from compare import predictions, load_runs
from reconstruct import aligned
from scan_consensus import build_consensus_template as consensus


def known_phase(ch, d, runs):
    """Check counting against the input haplotypes, with independently reversed labels."""
    exact = []
    rng = np.random.default_rng(6384+ch)
    for pair in runs:
        trial = []
        for side, gt in enumerate(pair):
            s = d["truth"][:, [0, 1+side]].copy()
            flip = rng.integers(2, size=REPS).astype(bool)
            s[flip] = s[flip, ::-1]
            trial.append(np.concatenate([gt[:1], s]))
        exact.append(trial)
    _, cal, _ = predictions(ch, d, exact)
    r = cal[0]
    assert r["shared_pass"] == REPS and r["simulated_proposed"] == r["simulated_correct"]
    return {k: v for k, v in r.items() if not k.startswith("actual")}


def check(ch, d, runs):
    code = CASES[ch][0]
    case = TESTS[code]
    bp, ab, rs, tv, grid, h, m, raw, strict, a, b = aligned(d)
    g = np.vstack([h, m])
    forced, joint, _ = consensus(g)
    fixed = np.isin(forced, [0, 2])
    historical = consensus(h)[0]
    modern = consensus(m)[0]
    union = np.isin(historical, [0, 2]) | np.isin(modern, [0, 2])
    contrary = (g == 0).any(0) & (g == 2).any(0)
    comparisons, single = [], []
    expected = read(OUT/("haplotype.tsv" if ch == 6 else "chr4_control.tsv"))
    orientation = [r for r in read(OUT/"orientations.tsv") if int(r["chrom"]) == ch and r["sites"] == "original"]
    assert len(orientation) == len(runs) == 3
    calls = []
    for t, (r, (x, y)) in enumerate(zip(orientation, runs), 1):
        i, j = map(int, r["choice"])
        assert r["unique"] == "1" and int(r["run"]) == t
        l, z = x[0, i], y[0, j]
        use = (l == z) & (d["modern"] < 3).all(0)
        alleles = np.full(len(bp), 3, "i1")
        alleles[b] = np.where(use, 2*l, 3)[d["valid"]]
        calls.append(alleles)
    stable = np.where((calls[0] == calls[1]) & (calls[0] == calls[2]), calls[0], 3)
    first = bp < int(case["start_bp"])+250_000
    for name, mask in [("all", bp > 0), ("first_250kb", first), ("remainder", ~first), ("tv", tv)]:
        for k, key in enumerate(("first", "second")):
            for group, sites in (("any", mask), ("joint", mask & joint)):
                test = sites & (stable < 3) & (h[k] < 3)
                rejected = test & (stable != h[k]) & (h[k] != 1)
                observed = test & (raw[k] < 3)
                single.append(dict(chrom=ch, segment=name, coverage=group, person=case[key],
                                   tested=test.sum(), homozygous=(test & (h[k] != 1)).sum(),
                                   excluded=rejected.sum(), excluded_tv=(rejected & tv).sum(),
                                   raw_at_exclusions=(rejected & observed).sum(),
                                   raw_confirms_exclusion=(rejected & observed & (raw[k] != stable)).sum(),
                                   raw_tested=observed.sum(), raw_agree=(observed & (raw[k] == stable)).sum()))
        for label, z in [("1", calls[0]), ("2", calls[1]), ("3", calls[2]), ("stable", stable)]:
            use = mask & fixed & (z != 3)
            different = use & (forced != z)
            informative = use & (modern == 1)
            comparisons.append(dict(chrom=ch, segment=name, run=label, joint=(joint & mask).sum(),
                                    fixed=(fixed & mask).sum(), compared=use.sum(), disagree=different.sum(),
                                    constrained_double_het=informative.sum(),
                                    double_het_errors=(different & informative).sum(),
                                    pair_union=(union & mask).sum(), partial_conflicts=(contrary & ~joint & mask).sum(),
                                    union_conflicts=(contrary & union & mask).sum()))
    if ch != 6:
        return comparisons, single
    erfurt = np.full(len(bp), 3, "u1")
    erfurt[a] = d["hist"][2]
    records = []
    for i in np.flatnonzero(joint):
        base = expected[i]
        assert int(base["bp"]) == bp[i]
        modern_call = ab[i][1-stable[i]//2] if stable[i] < 3 else "."
        if modern[i] == 1:
            assert modern_call == base["modern_phase_only"]
        rejected = []
        if stable[i] < 3:
            for k, key in enumerate(("first", "second")):
                if h[k, i] in (0, 2) and h[k, i] != stable[i]:
                    rejected.append(case[key])
        overlap = ERFURT[0] <= bp[i] <= ERFURT[1]
        diagnostic = "."
        if forced[i] == 1:
            if erfurt[i] == 3:
                diagnostic = "missing"
            elif erfurt[i] == 1:
                diagnostic = "both"
            elif stable[i] != 3:
                diagnostic = "agrees" if erfurt[i] == stable[i] else "differs"
        record = {k: base[k] for k in ("chrom", "bp", "rsid", "ref", "alt", "grid", "tv",
                                       "conditional_base", "decides", "both_gp999",
                                       "raw_observations", "raw_matches")}
        record.update(modern_phase=modern_call, excludes_modern_phase=",".join(rejected) or ".",
                      erfurt_overlap=int(overlap), erfurt_open_check=diagnostic)
        records.append(record)
    save(OUT/"sequence.tsv", records)
    return comparisons, single


if __name__ == "__main__":
    oracle, results, individuals = [], [], []
    for ch in CASES:
        data = dict(np.load(WORK/f"chr{ch}.npz"))
        runs = load_runs(ch)
        oracle.append(known_phase(ch, data, runs))
        by_region, by_person = check(ch, data, runs)
        results.extend(by_region)
        individuals.extend(by_person)
    save(OUT/"known_phase.tsv", oracle)
    save(OUT/"local_checks.tsv", results)
    save(OUT/"historical_checks.tsv", individuals)
