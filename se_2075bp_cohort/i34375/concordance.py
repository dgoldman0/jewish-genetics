"""Can independently selected modern profiles carry a common allele at each typed site?"""

from itertools import combinations

import numpy as np

from common import OUT, WORK, read, write
from copies import assess, hard, pileup
from modern import aligned, get_arrays, slice_map

KEYS = ("SB676_4", "I14903_5")


def main():
    candidates = read(OUT / "modern_candidates.tsv")
    names = [r["person"] for r in read(OUT / "people.tsv")]
    wins = {r["locus"]: r for r in read(OUT / "windows.tsv")}
    matrices = {k: {} for k in KEYS}
    data = {k: dict(np.load(WORK / (k + ".npz"))) for k in KEYS}
    for panel, groups, markers, calls, strand, _ in get_arrays():
        lookup = slice_map(markers)
        for key in KEYS:
            d = data[key]
            hi, g = aligned(int(wins[key]["ch"]), d, lookup, calls, strand)
            for row in candidates:
                if row["panel"] != panel or row["locus"] != key or row["compatible"] != "1":
                    continue
                j = int(row["row"]) - 1
                x = np.full(len(d["bp"]), 3, dtype="int8")
                x[hi] = g[:, j]
                matrices[key][f"{panel}_{j + 1}"] = x
    details, summaries, direct = [], [], []
    for key in KEYS:
        d = data[key]
        ix = [names.index(s) for s in wins[key]["people"].split(",")]
        ancient = hard(d["gp"][:, ix])
        eligible = (ancient < 3).all(1)
        profiles = matrices[key]
        modern = np.column_stack(list(profiles.values()))
        all_conflicts = assess(modern)
        # Where a typed modern homozygote pins one allele, ask whether reads
        # from I34375 contain that allele. The clean single calls for SB676
        # cannot rule out a second allele.
        for trim, count in zip([2, 5], pileup("I34375", int(wins[key]["ch"]), d)):
            fixed0 = (modern == 0).any(1)
            fixed1 = (modern == 2).any(1)
            pin = (fixed0 ^ fixed1) & ((modern < 3).sum(1) >= 2)
            for label, mask in [("all", pin), ("tv", pin & d["tv"])]:
                high = mask & (count.sum(1) >= 8)
                absent = high & (count[np.arange(len(count)), fixed1.astype(int)] == 0)
                direct.append(
                    dict(
                        locus=key,
                        trim=trim,
                        markers=label,
                        modern_pinned=mask.sum(),
                        depth8=high.sum(),
                        absent=absent.sum(),
                        depth15=(high & (count.sum(1) >= 15)).sum(),
                        absent15=(absent & (count.sum(1) >= 15)).sum(),
                    )
                )
        for a, b in combinations(profiles, 2):
            x, y = profiles[a], profiles[b]
            valid = (x < 3) & (y < 3)
            conflict = (x != y) & (x + y == 2)
            details.append(
                dict(
                    locus=key,
                    a=a,
                    b=b,
                    joint=valid.sum(),
                    opposite=(valid & conflict).sum(),
                    ancient_joint=(valid & eligible).sum(),
                    opposite_on_ancient=(valid & eligible & conflict).sum(),
                )
            )
        # The all-heterozygous subset was unconstrained by either ancient person's homozygotes.
        for label, mask in [
            ("both_ancient_het", (ancient == 1).all(1)),
            ("gp99", eligible),
            ("any_site", np.ones(len(eligible), bool)),
        ]:
            for quorum in [2, 4, len(profiles)]:
                good = mask & ((modern < 3).sum(1) >= quorum)
                summaries.append(
                    dict(
                        locus=key,
                        markers=label,
                        profiles=len(profiles),
                        minimum=quorum,
                        sites=good.sum(),
                        opposite=(good & all_conflicts).sum(),
                        opposite_tv=(good & all_conflicts & d["tv"]).sum(),
                    )
                )
    write(OUT / "modern_joint.tsv", summaries)
    write(OUT / "modern_pairs.tsv", details)
    write(OUT / "modern_reads.tsv", direct)


if __name__ == "__main__":
    main()
