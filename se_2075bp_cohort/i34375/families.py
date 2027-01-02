"""Summarize paired unphased scans and the stricter existing focal calls separately."""

import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from common import AK, GROUPS, PC, digest, read, write


def run(out):
    people = {r["person"]: r for r in read(out / "people.tsv")}
    rows = read(out / "diploid_pairs.tsv")
    q = {s: float(r["gp99"]) for s, r in people.items()}
    group = {s: r["group"].removeprefix("MJ_") for s, r in people.items()}

    def by_quality(s):
        return -q[s], s

    pairs = {frozenset((r["a"], r["b"])): r for r in rows}
    sensitive = {frozenset(g) for g in GROUPS}
    high = {s for s in q if q[s] >= 0.7}

    def drop(groups):
        return {max(g, key=by_quality) for g in groups}

    subsets = {
        "all": set(q),
        "quality": high,
        "family": set(q) - drop(PC),
        "quality_family": high - drop(PC),
        "conservative": high - drop(GROUPS),
        "quality80": {s for s in q if q[s] >= 0.8} - drop(PC),
    }

    def stats(a, b):
        return pairs[frozenset((a, b))]

    def val(a, b, field="total"):
        r = stats(a, b)
        if field == "omit_longest":
            return float(r["total"]) - float(r["longest"])
        return float(r[field])

    strict = [r for r in read(out / "prior.tsv") if int(r["strict"])]
    results, refs, blocks, detail = [], [], [], []
    for name, subset in subsets.items():
        for field in ["total", "outside22", "omit_longest"]:
            for s in sorted(subset):
                pool = sorted(u for u in subset - {s} if frozenset((s, u)) not in sensitive)
                scores = [val(s, u, field) for u in pool]
                best = max(pool, key=lambda u: val(s, u, field))
                results.append(
                    dict(
                        selection=name,
                        measure=field,
                        person=s,
                        partners=len(pool),
                        positive=sum(x > 0 for x in scores),
                        median=round(np.median(scores), 3),
                        best=best,
                        highest=round(max(scores), 3),
                        next=round(sorted(scores)[-2], 3),
                    )
                )
        for s in sorted(subset - {AK}):
            others = sorted(u for u in subset - {s, AK} if frozenset((s, u)) not in sensitive)
            for filter_name, pool in [
                ("all", others),
                ("Erfurt", [u for u in others if group[u].startswith("Erfurt")]),
                ("same_stratum", [u for u in others if group[u] == group[s]]),
                ("high_gp99", [u for u in others if q[u] >= 0.9]),
            ]:
                if not pool:
                    continue
                for field in ["total", "outside22", "omit_longest", "longest", "chromosomes"]:
                    test = val(AK, s, field)
                    sample = np.array([val(u, s, field) for u in pool])
                    refs.append(
                        dict(
                            selection=name,
                            person=s,
                            group=group[s],
                            reference=filter_name,
                            measure=field,
                            value=round(test, 3),
                            n=len(pool),
                            median=round(np.median(sample), 3),
                            p95=round(np.quantile(sample, 0.95), 3),
                            at_least=int((sample >= test).sum()),
                        )
                    )
        bucket = defaultdict(list)
        for a, b in combinations(sorted(subset), 2):
            if frozenset((a, b)) in sensitive:
                continue
            bucket[tuple(sorted((group[a], group[b])))].append((a, b))
        for (a, b), pool in sorted(bucket.items()):
            x = [val(u, v) for u, v in pool]
            blocks.append(
                dict(
                    selection=name,
                    group1=a,
                    group2=b,
                    pairs=len(x),
                    median=round(np.median(x), 3),
                    p95=round(np.quantile(x, 0.95), 3),
                    mean=round(np.mean(x), 3),
                    mean_outside22=round(np.mean([val(u, v, "outside22") for u, v in pool]), 3),
                )
            )
        keep = [r for r in strict if r["person"] in subset]
        for mode in ["base", "omit_ch22", "omit_strongest"]:
            best = max(subset - {AK}, key=lambda s: (val(AK, s), s))
            use = [
                r
                for r in keep
                if not (mode == "omit_ch22" and r["ch"] == "22")
                and not (mode == "omit_strongest" and r["person"] == best)
            ]
            for a, b in combinations(use, 2):
                assert a["ch"] != b["ch"] or max(int(a["start"]), int(b["start"])) > min(
                    int(a["end"]), int(b["end"])
                )
            detail.append(
                dict(
                    selection=name,
                    mode=mode,
                    pool=len(subset) - 1 - int(mode == "omit_strongest"),
                    omitted=best if mode == "omit_strongest" else "",
                    people=len({r["person"] for r in use}),
                    segments=len(use),
                    chromosomes=len({r["ch"] for r in use}),
                    total_cm=round(sum(float(r["cm"]) for r in use), 2),
                    carriers=",".join(sorted({r["person"] for r in use})),
                )
            )
    write(out / "rank.tsv", results)
    write(out / "background.tsv", refs)
    write(out / "groups.tsv", blocks)
    write(out / "family_sensitivity.tsv", detail)
    tracts = read(out / "diploid_segments.tsv")
    match = []
    for win in read(out / "windows.tsv"):
        if win["locus"] in ["control10", "core22"]:
            continue
        a, b = win["people"].split(",")
        lo, hi = int(win["start"]), int(win["end"])
        ov = 0
        for r in tracts:
            if r["a"] == a and r["b"] == b and win["ch"] == r["ch"]:
                ov += max(0, min(int(r["end"]), hi) - max(int(r["start"]), lo) + 1)
        match.append(
            dict(
                locus=win["locus"],
                start=lo,
                end=hi,
                overlap_bp=ov,
                fraction=round(ov / (hi - lo + 1), 4),
            )
        )
    write(out / "recovery.tsv", match)
    write(
        out / "checksums.tsv",
        [
            dict(file=p.name, sha256=digest(p))
            for p in sorted(out.glob("*.tsv"))
            if p.name != "checksums.tsv"
        ],
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
