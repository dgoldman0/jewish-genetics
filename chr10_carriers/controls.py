"""Secondary checks of coverage and coincidental high rankings."""
import h5py
import numpy as np

from matching import neighbors
from registry import TRIO, check, read, write
from scoring import Scores, decimal, QUARTERS


def reference_copies(region, ref):
    meta = read(ref / "meta_df_all.csv")
    with h5py.File(ref / "chr10.hdf5") as h:
        check(h["samples"][:].astype(str).tolist() == [r["sample"] for r in meta], "donor order")
        index = np.searchsorted(h["variants/POS"][:], region.pos)
        check(np.array_equal(h["variants/POS"][:][index], region.pos), "reference map")
        check(np.array_equal(h["variants/REF"][:].astype(str)[index], region.ref), "reference REF")
        alt = h["variants/ALT"][:].astype(str)
        if alt.ndim > 1:
            alt = alt[:, 0]
        check(np.array_equal(alt[index], region.alt), "reference ALT")
        span = h["calldata/GT"][index.min():index.max()+1]
        calls = span[index-index.min()]
    check(np.allclose(calls.mean(axis=(1, 2)), region.freq, atol=1e-7), "frequency source")
    ids = [i for i, r in enumerate(meta) if r["super_pop"] == "EUR"]
    rng = np.random.default_rng(101641)
    donors = rng.choice(ids, size=(100, 4), replace=False)
    copies = rng.integers(2, size=(100, 4))
    for group, side in zip(donors, copies):
        yield calls[:, group, side]


def comparisons(region, ref, people, roots, out):
    cols = [region.ids.index(x) for x in TRIO]
    confident = region.sure[:, cols].all(axis=1) & (region.freq >= .05) & (region.freq <= .95)
    check(confident.sum() == 4242, "confidence mask")
    extra = np.array([p["group"] == "additional" for p in people])
    rows = []
    for n, g in enumerate(reference_copies(region, ref), 1):
        check(np.isin(g, [0, 1]).all(), "phased reference")
        # The shared copy is fixed iff at least one second copy agrees.
        fixed = confident & (g[:, 1:] == g[:, [0]]).any(axis=1)
        score = Scores(region, people, roots, fixed, g[:, 0])
        eligible = extra & score.eligible
        left, right = score.half["left"], score.half["right"]
        rows.append(dict(search=n, fixed=fixed.sum(), projected=(fixed & region.projected).sum(),
                         eligible=eligible.sum(), discovery=(eligible & score.discover).sum(),
                         whole=(eligible & score.whole).sum(),
                         left=(eligible & left).sum(), right=(eligible & right).sum(),
                         either=(eligible & (left | right)).sum(),
                         best=decimal(np.max(score.scaled["all"][eligible])),
                         low_n=(extra & score.low).sum(), low_signal=(extra & score.low_signal).sum()))
        del score
        if n % 20 == 0:
            print(n, "of 100 reference searches")
    write(out, "reference", rows)


def thin(scores, roots, i, rng):
    called = np.flatnonzero(scores.called[i])
    rows = []
    for depth in (250, 500, 1000, 1500):
        check(depth <= len(called), "thinning depth")
        n = scores.size["all"].copy()
        n[i] = depth
        pool, = neighbors(scores.people, roots, n, scores.covered, [i])
        cutoff = scores.scaled["ts"][pool].max()
        q0 = .01 + .98 * (scores.hit[pool].sum(axis=0) + 10*scores.prior) / (
            scores.called[pool].sum(axis=0) + 10)
        q1 = (.99+q0)/2
        ratio = np.log(q1/q0)
        misses = np.log((1-q1)/(1-q0))
        ll = np.where(scores.hit[i], ratio, misses)
        expected = misses + q0*(ratio-misses)
        gap = (q1-q0)*(ratio-misses)
        covered = passes = 0
        for _ in range(100):
            take = rng.choice(called, size=depth, replace=False)
            mask = {k: take[cols[take]] for k, cols in scores.masks.items()}
            if len(mask["tv"]) < 40 or min(len(mask[q]) for q in QUARTERS) < 20:
                continue
            covered += 1
            ts = mask["ts"]
            if (ll[ts].sum() > expected[ts].sum()+cutoff*gap[ts].sum() and
                    all(ll[mask[k]].sum() > 0 for k in ("ts", "tv", "left", "right", "all"))):
                passes += 1
        rows.append(dict(person=scores.people[i]["master_id"], depth=depth, trials=100,
                         peers=len(pool), eligible=covered, recovered=passes))
    return rows
