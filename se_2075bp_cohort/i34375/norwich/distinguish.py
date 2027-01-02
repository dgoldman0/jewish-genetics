"""Describe existing conflicts and the two Tàrrega comparisons at informative sites.

These post-screen measurements neither alter the search nor move its cutoffs.
"""

import numpy as np
from common import read, write
from copies import hard

from prepare import OUT, REGIONS, SOURCE, WORK, inside
from survey import frequencies, scalar


def distinguish(d, x):
    people = read(SOURCE / "people.tsv")
    names = [r["person"] for r in people]
    g = hard(d["gp"]).T
    t, o, e = [g[names.index(n)] for n in ("ROQ2", "ROQ7", "I14903")]
    informative = ((t == 0) & (o == 2) | (t == 2) & (o == 0)) & (e == 1)
    stats = []
    detail = []
    for label in ["opposite", "intersect", "right", "left"]:
        m = inside(d, REGIONS[label])
        # Require the two Tàrrega people to fix opposing alleles,
        # and the Erfurt person to carry one copy of each.
        for group, v in [(s, g[names.index(s)]) for s in ("I34375", "SB676", "I13861")] + [
            ("pair_only", np.where(x["base"] >= 0, x["base"] * 2, 3)),
            ("with_modern", np.where(x["allele"] >= 0, x["allele"] * 2, 3)),
        ]:
            if group in ("pair_only", "with_modern") and label not in ("intersect", "left"):
                continue
            for marker, subset in [("all", m), ("tv", m & d["tv"])]:
                ok = subset & informative
                stats.append(
                    dict(
                        region=label,
                        markers=marker,
                        person=group,
                        distinguish=ok.sum(),
                        match_roq2=(ok & (v == t)).sum(),
                        match_roq7=(ok & (v == o)).sum(),
                        either=(ok & (v == 1)).sum(),
                        uncertain=(ok & (v == 3)).sum(),
                    )
                )
        if label != "intersect":
            continue
        for i in np.flatnonzero(m & informative):
            a = x["counts"][1, i]
            detail.append(
                dict(
                    bp=d["bp"][i],
                    tv=int(d["tv"][i]),
                    roq2_alt=int(t[i] // 2),
                    i34375=g[0, i],
                    sb676=g[names.index("SB676"), i],
                    match_reads=a[t[i] // 2],
                    opposing_reads=a[o[i] // 2],
                )
            )
    write(OUT / "distinguishing.tsv", stats)
    write(
        OUT / "distinguishing_sites.tsv",
        detail,
        ["bp", "tv", "roq2_alt", "i34375", "sb676", "match_reads", "opposing_reads"],
    )
    print("Distinguishing positions", len(detail))
    # These boundaries are descriptive and selected using all the sites.
    rows = []
    for other in ("I13861", "I14903", "ROQ2", "ROQ7"):
        sub = g[[names.index(n) for n in ("I34375", "SB676", other)]]
        for marker, eligible in [("all", np.ones(len(t), bool)), ("tv", d["tv"])]:
            called = (sub != 3).all(0) & eligible
            bad = ((sub == 0).any(0) & (sub == 2).any(0)) & called
            w = inside(d, REGIONS["intersect"])
            left = np.flatnonzero(bad & (d["bp"] < REGIONS["intersect"][0]))
            right = np.flatnonzero(bad & (d["bp"] > REGIONS["intersect"][1]))
            start = int(left[-1] + 1) if left.size else 0
            stop = int(right[0]) if right.size else len(w)
            span = np.flatnonzero(
                called & (np.arange(len(w)) >= start) & (np.arange(len(w)) < stop)
            )
            clash = int((bad & w).sum())
            rows.append(
                dict(
                    other=other,
                    markers=marker,
                    n_intersect=(called & w).sum(),
                    opposite=clash,
                    upstream_conflict=d["bp"][start - 1] if left.size else "NA",
                    downstream_conflict=d["bp"][stop] if right.size else "NA",
                    first=d["bp"][span[0]] if not clash else "NA",
                    last=d["bp"][span[-1]] if not clash else "NA",
                    cm=round(float(np.ptp(d["cm"][span])), 4) if not clash else "NA",
                    sites=len(span) if not clash else "NA",
                )
            )
    write(OUT / "flanks.tsv", rows)


def characterize(d, x):
    roster = read(WORK / "people.tsv")
    lookup = {r["id"]: i for i, r in enumerate(roster)}
    raw = np.load(WORK / "calls.npy", mmap_mode="r")
    selected = [r for r in read(OUT / "candidates.tsv") if r["positive"] == "1"]
    windows = sorted({r["id"] for r in selected})
    idx = np.array([lookup[t] for t in windows])
    summary = []
    for rule, key in [("combined", "allele"), ("ancient", "base")]:
        w = inside(d, REGIONS["norwich"]) & (x[key] >= 0) & (raw < 3).any(0)
        vals = np.asarray(raw[:, w], order="C")
        f = frequencies(roster, vals)[idx]
        t = x[key][w]
        from prepare import N

        block = (d["bp"][w].astype(np.int64) - N[0]) * 10 // (N[1] - N[0] + 1)
        for k in range(10):
            ok = block == k
            a = vals[idx][:, ok]
            score = scalar(a, f[:, ok], t[ok])
            for i, person in enumerate(windows):
                summary.append(
                    dict(
                        template=rule,
                        id=person,
                        block=k,
                        role="hidden" if k % 2 else "search",
                        first=d["bp"][w][ok][0] if ok.any() else "NA",
                        last=d["bp"][w][ok][-1] if ok.any() else "NA",
                        n=(a[i] < 3).sum(),
                        hits=(a[i] == 2 * t[ok]).sum(),
                        score=round(float(score[i]), 5),
                    )
                )
    write(OUT / "blocks.tsv", summary)
    for who in ["I34375", "SB676", "I14903", "ROQ2", "I13861", "ROQ7"]:
        i = [r["person"] for r in read(SOURCE / "people.tsv")].index(who)
        assert (d["raw"][:, i] < 3).any()


if __name__ == "__main__":
    d = dict(np.load(WORK / "interval.npz"))
    x = np.load(WORK / "reconstruction.npz")
    distinguish(d, x)
    characterize(d, x)
