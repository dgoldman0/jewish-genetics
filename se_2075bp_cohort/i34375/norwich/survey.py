"""Blind discovery blocks, family-held reference frequencies and repeated searches."""

import hashlib

import numpy as np
from common import read, write

from prepare import OUT, SOURCE, SURVEY, WORK, N, inside


def frequencies(rows, g):
    # Hold each family and its complete fold out of both frequency estimates.
    group = np.unique([r["pool"] for r in rows], return_inverse=True)[1]
    fold = np.array(
        [int(hashlib.sha256(r["family"].encode()).hexdigest()[:8], 16) % 5 for r in rows]
    )
    s = np.array([r["status"] == "search" for r in rows])
    result = np.empty(g.shape, np.float64)
    for k in range(5):
        ref = (fold != k) & s
        draws = g[ref]
        global_f = ((draws == 2).sum(0) + 0.5) / ((draws < 3).sum(0) + 1)
        for p in np.unique(group[fold == k]):
            donors = g[ref & (group == p)]
            result[(group == p) & (fold == k)] = ((donors == 2).sum(0) + 50 * global_f) / (
                (donors < 3).sum(0) + 50
            )
    return result


def matrix(x, f, t):
    # A single allele sampled from a carrier is equally likely to come
    # from the other copy. Use a frequency floor to limit single-site leverage.
    n = (x < 3).sum(1)
    p = np.clip(f, 0.03, 0.97)
    one = np.where(x == 2, np.log1p(1 / p), 0.0)
    zero = np.where(x == 0, np.log1p(1 / (1 - p)), 0.0)
    return ((one - zero) @ t + (zero.sum(1) - n * np.log(2))[:, None]), n


def scalar(x, f, t):
    same = x == t * 2
    p = np.where(t == 1, f, 1.0 - f).clip(0.03, 0.97)
    return np.where(x == 3, 0, np.log(0.5 + 0.5 * same / p)).sum(1)


def selftest():
    rng = np.random.default_rng(13)
    g = rng.choice([0, 2, 3], size=(15, 20))
    f = rng.uniform(0.001, 0.999, g.shape)
    t = rng.integers(2, size=(20, 4))
    v, n = matrix(g, f, t)
    for i in range(4):
        assert np.allclose(v[:, i], scalar(g, f, t[:, i]))
    assert np.allclose(v, matrix(np.where(g == 3, 3, 2 - g), 1 - f, 1 - t)[0])
    assert np.all(n == (g != 3).sum(1))


def rank(scores, ok, ids):
    j = np.flatnonzero(ok)
    return j[np.lexsort((ids[j], -scores[j]))[:25]]


def simulate(x, f, t, even, tv, rng, eligible):
    sel = rng.choice(np.flatnonzero(eligible), size=2000, replace=True)
    missing = x[sel] == 3
    p = f[sel]
    bg = (rng.random(p.shape) < p) * 2
    donor = rng.random(p.shape) < 0.5
    test = (~even) & tv
    for key, mask in [
        ("background", np.zeros(len(t), bool)),
        ("half", np.arange(len(t)) < len(t) // 2),
        ("full", np.ones(len(t), bool)),
    ]:
        calls = np.where(missing, 3, np.where(donor & mask, 2 * t, bg))
        scores = [scalar(calls[:, m], p[:, m], t[m]) for m in [even, ~even, test]]
        yield dict(
            truth=key,
            n=len(sel),
            positive=((scores[0] > 0) & (scores[1] > 0) & (scores[2] > 0)).sum(),
            median_even=round(float(np.median(scores[0])), 3),
            median_odd=round(float(np.median(scores[1])), 3),
            median_tv=round(float(np.median(scores[2])), 3),
        )


def main():
    selftest()
    rng = np.random.default_rng(405676)
    panel = read(WORK / "people.tsv")
    ids = np.array([r["id"] for r in panel])
    study = read(SOURCE / "people.tsv")
    d = dict(np.load(WORK / "interval.npz"))
    anchor = np.load(WORK / "reconstruction.npz")
    screen = np.array([r["status"] == "search" for r in panel])
    original = np.array([r["status"] != "search" for r in panel])
    raw = np.load(WORK / "calls.npy", mmap_mode="r")
    imputed = d["gt"]
    who = [
        i
        for i, r in enumerate(study)
        if float(r["gp99"]) >= 0.7 and r["person"] not in ["I34375", "SB676"]
    ]
    labels = ["focal"] + [study[i]["person"] + "_" + str(k) for i in who for k in [0, 1]]
    print("Number of competing copies", len(labels) - 1, flush=True)
    scored = []
    trials = []
    reference = []
    overview = []
    sims = []
    rare = []
    for mode, key in [("combined", "allele"), ("ancient", "base")]:
        template = anchor[key]
        use = inside(d, N) & (template >= 0) & (raw < 3).any(0)
        positions = d["bp"][use]
        calls = np.asarray(raw[:, use], order="C")
        freq = frequencies(panel, calls)
        tests = np.column_stack(
            (template[use], imputed[use][:, who, :].reshape(len(positions), -1))
        ).astype(float)
        assert np.isin(tests, [0, 1]).all()
        for window, (lo, hi) in SURVEY.items():
            select = (positions >= lo) & (positions <= hi)
            bp = positions[select]
            x = calls[:, select]
            f = freq[:, select]
            t = tests[select]
            blocks = (bp.astype(np.int64) - lo) * 10 // (hi - lo + 1)
            even = blocks % 2 == 0
            tv = d["tv"][use][select]
            (discovery, n0), (hidden, n1), (trans, n2) = [
                matrix(x[:, m], f[:, m], t[m]) for m in [even, ~even, (~even) & tv]
            ]
            ok = (n0 >= 50) & (n1 >= 50) & (n2 >= 12)
            main = ok & screen
            stats = dict(template=mode, window=window)
            for source in ["registry", "capture"]:
                is_source = np.array([r["source"] == source for r in panel])
                on = screen & is_source
                overview.append(
                    dict(
                        **stats,
                        source=source,
                        sites=len(bp),
                        discovery=even.sum(),
                        hidden=(~even).sum(),
                        tv_hidden=(~even & tv).sum(),
                        total=is_source.sum(),
                        prior=(is_source & original).sum(),
                        search=on.sum(),
                        measured=(on & ok).sum(),
                        sparse=(on & ~ok).sum(),
                    )
                )
            # These scores are recorded for context only, never as independent recoveries.
            for j in np.flatnonzero(original):
                reference.append(
                    dict(
                        **stats,
                        id=ids[j],
                        role=panel[j]["status"],
                        measured=int(ok[j]),
                        n0=n0[j],
                        n1=n1[j],
                        n2=n2[j],
                        discovery=round(discovery[j, 0], 4),
                        hidden=round(hidden[j, 0], 4),
                        tv=round(trans[j, 0], 4),
                    )
                )
            for copy, label in enumerate(labels):
                ordered = rank(discovery[:, copy], main, ids)
                assert len(ordered) == 25
                first = discovery[ordered, copy]
                second = hidden[ordered, copy]
                last = trans[ordered, copy]
                minimum = np.minimum(first, second)
                good = (minimum > 0) & (last > 0)
                best = np.where(good, minimum, 0).argmax()
                trials.append(
                    dict(
                        **stats,
                        copy=label,
                        nominees=len(ordered),
                        positive=good.sum(),
                        best=ids[ordered[best]] if good.any() else "none",
                        max_min=round(float(minimum[good].max(initial=0)), 4),
                        top_discovery=round(float(first[0]), 4),
                        top_hidden=round(float(second.max()), 4),
                    )
                )
                if copy:
                    continue
                for i, j in enumerate(ordered):
                    ask = t[:, 0].astype(int)
                    called = x[j] != 3
                    pred = np.where(ask == 1, f[j], 1 - f[j])
                    hit = x[j] == ask * 2
                    unusual = (pred <= 0.05) & called
                    for k in np.flatnonzero(unusual & hit):
                        rare.append(
                            dict(
                                **stats,
                                id=ids[j],
                                bp=bp[k],
                                tv=int(tv[k]),
                                frequency=round(float(pred[k]), 6),
                                block=blocks[k],
                            )
                        )
                    scored.append(
                        dict(
                            **stats,
                            rank=i + 1,
                            **panel[j],
                            n0=n0[j],
                            n1=n1[j],
                            n2=n2[j],
                            discovery=round(float(first[i]), 4),
                            hidden=round(float(second[i]), 4),
                            tv=round(float(last[i]), 4),
                            positive=int(good[i]),
                            minimum=round(float(minimum[i]), 4),
                            rare_sites=unusual.sum(),
                            rare_matches=(unusual & hit).sum(),
                            rare_tv=(unusual & hit & tv).sum(),
                        )
                    )
            for s in simulate(x, f, t[:, 0], even, tv, rng, main):
                sims.append(dict(**stats, **s))
            print(mode, window, main.sum(), len(bp), trials[-len(labels)], flush=True)
    limits = []
    for mode in ["combined", "ancient"]:
        for w in [*SURVEY, "any"]:
            maxima = []
            for label in labels:
                values = [
                    r["max_min"]
                    for r in trials
                    if r["template"] == mode
                    and r["copy"] == label
                    and (w == "any" or w == r["window"])
                ]
                maxima.append(max(values))
            rivals = np.array(maxima[1:])
            limits.append(
                dict(
                    template=mode,
                    window=w,
                    controls=len(rivals),
                    focal=maxima[0],
                    equal_or_better=(rivals >= maxima[0]).sum(),
                    median=round(float(np.median(rivals)), 4),
                    p95=round(float(np.quantile(rivals, 0.95)), 4),
                    maximum=max(rivals),
                )
            )
    for r in scored:
        subset = [
            v["p95"]
            for v in limits
            if v["template"] == r["template"] and v["window"] in (r["window"], "any")
        ]
        r["over_limit"] = int(r["positive"] and r["minimum"] > max(subset))
    stable = {
        (r["window"], r["id"]) for r in scored if r["template"] == "ancient" and r["over_limit"]
    }
    for r in scored:
        r["advance"] = int(
            r["template"] == "combined" and r["over_limit"] and (r["window"], r["id"]) in stable
        )
    write(OUT / "survey.tsv", overview)
    write(OUT / "candidates.tsv", scored)
    write(OUT / "prior_scores.tsv", reference)
    write(OUT / "competing_copies.tsv", trials)
    write(OUT / "limits.tsv", limits)
    write(OUT / "simulation.tsv", sims)
    write(
        OUT / "rare_matches.tsv",
        rare,
        ["template", "window", "id", "bp", "tv", "frequency", "block"],
    )
    print("Advanced", [(r["id"], r["window"]) for r in scored if r["advance"]])


if __name__ == "__main__":
    main()
