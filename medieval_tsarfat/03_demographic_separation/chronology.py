"""Conditional length spectra for dated samples under isolation and recent contact."""
from itertools import product
import numpy as np
from records import OUT, read, write

AGES = np.array([5, 15, 25])
LIMITS = (8, 12, 16, 20)
REFERENCE = (2000, 0, 0, 0, "full")
DRAWS = 2000
SEED = 314159


def histories(spans, size, contact, gap, extra, recovery, depth=250):
    """Rows are split generations, columns are expected segments per diploid pair."""
    g = np.arange(1, depth+1)
    split = np.arange(51)[:,None]
    early = 1/(2*951)
    p = 1/(2*size)
    # Only the fraction with contact is eligible in generations 3 through G.
    early_mass = np.where((g >= 3) & (g <= split), contact*early*(1-early)**(g-3), 0.)
    survivors = 1 - early_mass.sum(axis=1, keepdims=True)
    mass = early_mass + survivors*np.where(g > split, p*(1-p)**(g-split-1), 0.)
    k = (2*g + gap + extra)[:,None]
    x = np.array(LIMITS)/100
    # An intact left end plus internal starts at rate k up to L-x.
    assert min(spans) > max(x)
    tails = (len(spans) + k*(sum(spans)-len(spans)*x))*np.exp(-k*x)
    bins = -np.diff(tails, axis=1, append=0)
    expected = 4*(mass @ bins)
    if recovery == "partial":
        expected *= [0.5, 0.8, 1, 1]
    assert np.all(expected > 0)
    return expected


def normalized(values):
    return values/values.sum(axis=1, keepdims=True)


def ranges(ages):
    groups = np.split(ages, np.flatnonzero(np.diff(ages) != 1)+1)
    return ",".join(str(a[0]) if len(a)==1 else f"{a[0]}-{a[-1]}" for a in groups)


def fit(row, minimum, predicted):
    first = LIMITS.index(minimum)
    counts = -np.diff([int(row["n"+str(x)]) for x in LIMITS[first:]], append=0)
    assert counts.sum() > 0 and min(counts) >= 0
    expected = predicted[:, first:]
    lp = np.log(normalized(expected))
    scores = lp @ counts
    best = scores.argmax()
    loss = 2*(scores.max()-scores)
    support = np.flatnonzero(loss <= 3.84)
    nonzero = counts[counts>0]
    saturated = nonzero @ np.log(nonzero/counts.sum())
    info = dict(sample=row["sample"], omit_chr=row["omit_chr"], min_cm=minimum,
                segments=counts.sum(), best_G=best, support=ranges(support),
                earliest_G=support.min(), latest_G=support.max(),
                deviance=2*(saturated-scores.max()), predicted_n=int(row["pairs"])*expected[best].sum())
    return info, loss


def analyze():
    spans = [(float(r["end_cm"])-float(r["start_cm"]))/100 for r in read(OUT/"map.tsv")]
    samples = [r for r in read(OUT/"sharing.tsv") if r["group"]=="WE"]
    primary, = (r for r in samples if r["sample"]=="primary" and r["omit_chr"]=="0")
    baseline = histories(spans, *REFERENCE)
    reference_log = np.log(normalized(baseline[AGES]))
    rng = np.random.default_rng(SEED)
    fits, profiles, trials = [], [], []
    grid = product((2000,500,8000), (0,.05,.20), (0,3), (0,10), ("full","partial"))
    for i, params in enumerate(grid):
        meta = dict(scenario=i, ancestral_N=params[0], contact=params[1], gap=params[2],
                    extra_breaks=params[3], recovery=params[4])
        expected = histories(spans, *params)
        check = histories(spans, *params, depth=500)
        assert np.allclose(expected, check, rtol=1e-10, atol=0.)
        for minimum in (8,12):
            info, loss = fit(primary, minimum, expected)
            fits.append({**meta, **info})
            if minimum == 8:
                for age in range(51):
                    v = int(primary["pairs"])*expected[age]
                    profiles.append(dict(scenario=i,G=age,loss=round(loss[age],8),
                                         **{f"pred_{k}":round(x,9) for k,x in zip(LIMITS,v)}))
        for age, prob in zip(AGES, normalized(expected[AGES])):
            draws = rng.multinomial(int(primary["n8"]), prob, size=DRAWS)
            classes = np.bincount((draws @ reference_log.T).argmax(axis=1), minlength=3)
            trials.append(dict(scenario=i, true_G=age, trials=DRAWS,
                               **{f"called_{g}":v for g,v in zip(AGES,classes)},
                               correct=classes[list(AGES).index(age)]/DRAWS))
    sensitivity = []
    for r in samples:
        c = int(r["omit_chr"])
        pred = baseline if not c else histories(spans[:c-1]+spans[c:], *REFERENCE)
        for minimum in (8,12):
            info, loss = fit(r, minimum, pred)
            sensitivity.append({**info, "closest_class":AGES[loss[AGES].argmin()]})
    write("history_fits", fits)
    write("profiles", profiles)
    write("recovery", trials)
    write("sensitivity", sensitivity)
    print(f"{len(fits)//2} scenarios, {len(trials)*DRAWS:,} simulated classifications, {len(sensitivity)} sample fits.")


if __name__ == "__main__":
    analyze()
