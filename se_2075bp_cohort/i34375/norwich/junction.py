"""Competing copies, genotype conflicts and the extent of the overlap."""

import itertools

import numpy as np
from common import read, versions, write
from copies import assess, hard, scores, views
from diploid import thin
from genetic_kinship import copies as kin

from prepare import OUT, REGIONS, SOURCE, WORK, inside

A, S, E, T, F, O = "I34375", "SB676", "I14903", "ROQ2", "I13861", "ROQ7"
CASES = [
    (A, S, E),
    (A, S, T),
    (A, S, F),
    (A, S, O),
    (S, E, T),
    (A, E, T),
    (A, F, T),
    (S, F, T),
    (A, E, F),
    (S, E, F),
    (E, T, F),
    (E, O, T),
]
PEOPLE = [A, S, E, T, F, O]


def main():
    versions()
    d = dict(np.load(WORK / "interval.npz"))
    x = np.load(WORK / "reconstruction.npz")
    names = [r["person"] for r in read(SOURCE / "people.tsv")]
    g = hard(d["gp"])
    raw = d["raw"].copy()
    participants = read(WORK / "people.tsv")
    observed = np.load(WORK / "calls.npy", mmap_mode="r")
    outside = np.array([r["status"] == "search" for r in participants])
    counts = [(observed[outside] == k).sum(0) for k in [0, 2]]
    gp99 = []
    details = []
    for a, b in itertools.combinations(PEOPLE, 2):
        sub = g[:, [names.index(a), names.index(b)]]
        ok = (sub < 3).all(1)
        bad = assess(sub)
        windows = dict(REGIONS)
        windows.update({str(bp): (bp, bp + 499999) for bp in range(6000000, 18000000, 500000)})
        for label, edges in windows.items():
            w = inside(d, edges) & ok
            conflicts = np.flatnonzero(w & bad)
            gp99.append(
                dict(
                    a=a,
                    b=b,
                    region=label,
                    sites=w.sum(),
                    opposite=len(conflicts),
                    tv=(w & d["tv"]).sum(),
                    opposite_tv=(w & bad & d["tv"]).sum(),
                    first=d["bp"][conflicts[0]] if len(conflicts) else "NA",
                    last=d["bp"][conflicts[-1]] if len(conflicts) else "NA",
                )
            )
        if (a, b) == (A, E):
            c = x["counts"][1]
            e = x["erfurt"][1]
            for i in np.flatnonzero(inside(d, REGIONS["union"]) & ok & bad):
                details.append(
                    dict(
                        bp=d["bp"][i],
                        tv=int(d["tv"][i]),
                        g1=sub[i, 0],
                        g2=sub[i, 1],
                        reads1="/".join(map(str, c[i])),
                        reads2="/".join(map(str, e[i])),
                    )
                )
    write(OUT / "pairwise.tsv", gp99)
    write(OUT / "opposing_calls.tsv", details, ["bp", "tv", "g1", "g2", "reads1", "reads2"])
    checks = []
    for people in CASES:
        cols = [names.index(t) for t in people]
        others = [i for i, s in enumerate(names) if s not in PEOPLE]
        draws = raw[:, others]
        for label, span in REGIONS.items():
            ok = inside(d, span)
            bp = d["bp"][ok]
            cm = d["cm"][ok].astype(float)
            common = dict(people=",".join(people), region=label)
            for ref, (zeros, ones) in [
                ("survey", counts),
                ("medieval", [(draws == k).sum(1) for k in [0, 2]]),
            ]:
                data = dict(
                    chrom=np.full(len(cm), 4),
                    bp=bp,
                    cm=cm,
                    tv=d["tv"][ok],
                    calls=(raw[ok][:, cols] // 2).astype("int8"),
                    ones=ones[ok],
                    zeros=zeros[ok],
                )
                # Missing pseudo-haploid sites use code 2 in Genetic Kinship.
                data["calls"][raw[ok][:, cols] == 3] = 2
                result = kin.compare(data, [(4, float(cm[0]), float(cm[-1]) + 1e-6)], bounds=span)
                for r in result["checks"][0]:
                    if r["comparison"] == "triple":
                        checks.append(
                            dict(
                                **common,
                                method="observed",
                                reference=ref,
                                markers=r["markers"],
                                omit=r["omit"],
                                sites=r["observed"],
                                alternative=r["alternative"],
                                margin=r["difference"],
                            )
                        )
            z = g[:, cols]
            valid = ok & (z < 3).all(1)
            f = d["af"]
            for marker, subset in [
                ("all", valid),
                ("ts", valid & ~d["tv"]),
                ("tv", valid & d["tv"]),
            ]:
                ix = thin(d["cm"], subset & (f >= 0.05) & (f <= 0.95))
                if not len(ix):
                    continue
                labels, model = scores(f[ix], np.eye(3)[z[ix]])
                for part, mask in views(d["bp"][ix], *span, True):
                    if part != "whole" and not part.startswith("omit"):
                        continue
                    ll = model[mask].sum(0)
                    best = ll[:-1].argmax()
                    checks.append(
                        dict(
                            **common,
                            method="diploid",
                            reference="imputation",
                            markers=marker,
                            omit=0 if part == "whole" else part[-1],
                            sites=mask.sum(),
                            alternative=labels[best],
                            margin=round(ll[-1] - ll[best], 5),
                        )
                    )
    write(OUT / "copy_tests.tsv", checks)
    read_checks = []
    for label, span in REGIONS.items():
        for trim in [0, 1]:
            c = x["counts"][trim]
            e = x["erfurt"][trim]
            for depth in [1, 3, 5, 8]:
                both = inside(d, span) & (c.sum(1) >= depth) & (e.sum(1) >= depth)
                clash = (c.min(1) == 0) & (e.min(1) == 0) & (c.argmax(1) != e.argmax(1))
                read_checks.append(
                    dict(
                        region=label,
                        trim=[2, 5][trim],
                        depth=depth,
                        joint=both.sum(),
                        opposite=(both & clash).sum(),
                        tv=(both & d["tv"]).sum(),
                        tv_opposite=(both & clash & d["tv"]).sum(),
                    )
                )
    write(OUT / "paired_reads.tsv", read_checks)
    print("Copy tests", len(checks))


if __name__ == "__main__":
    main()
