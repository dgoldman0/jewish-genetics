"""Conditional alleles, both trimming rules and modern leave-one-out checks."""

import copies
import numpy as np
from common import WORK as OLD
from common import read, record, write
from copies import assess, hard, pileup
from modern import aligned, get_arrays, slice_map

from prepare import OUT, REGIONS, SOURCE, WORK, N, inside

PAIR = ["I34375", "SB676"]
TRIO = ["I14903", "ROQ2", "I13861"]


def pin(g, min_calls=1):
    x = (g == 0).any(1)
    y = (g == 2).any(1)
    return np.where((x ^ y) & ((g < 3).sum(1) >= min_calls), y.astype(int), -1)


def validate_pins():
    x = np.array([[0, 1], [1, 1], [0, 2], [2, 1], [3, 0], [2, 2], [3, 3]])
    assert pin(x, 2).tolist() == [0, -1, -1, 1, -1, 1, -1]
    assert assess(x).tolist() == [False, False, True, False, False, False, False]


def main():
    validate_pins()
    d = dict(np.load(WORK / "interval.npz"))
    names = [p["person"] for p in read(SOURCE / "people.tsv")]
    g = hard(d["gp"])
    shared = inside(d, N)
    pair = g[:, [names.index(t) for t in PAIR]]
    tri = g[:, [names.index(t) for t in TRIO]]
    people = read(SOURCE / "modern_candidates.tsv")
    who = lambda key: [
        (r["panel"], int(r["row"])) for r in people if r["locus"] == key and r["compatible"] == "1"
    ]
    winners = who("SB676_4")
    bridge = set(winners) & set(who("control4"))
    assert len(winners) == len(set(winners)) == 8 and bridge == {("GH", 142)}
    assert any(
        r["sample_id"] == "GH_141" and r["hub_id"] == "H_chr4p_B" and r["hit_class"] == "full_core"
        for r in read(SOURCE / "stage4f_modern_carriers_detail.tsv")
    )
    cohort = np.full((len(g), 8), 3, dtype=np.uint8)
    # get_arrays writes its four public-array digests on exhaustion. Keep them here.
    import modern

    modern.WORK = WORK
    inputs = {r["input"]: r["sha256"] for r in read(SOURCE / "inputs.tsv")}
    for item in [
        modern.BEHAR_META,
        *[modern.BEHAR.parent / (modern.BEHAR.name + "." + ext) for ext in ["fam", "bim", "bed"]],
        modern.BRAY,
        modern.MAP,
        modern.STAGE,
    ]:
        (key,) = [k for k in inputs if k.endswith("/" + item.name)]
        assert record(item, key)["sha256"] == inputs[key]
    for panel, groups, markers, calls, strand, _ in get_arrays():
        print("Modern comparison", panel, flush=True)
        ix, m = aligned(4, d, slice_map(markers), calls, strand)
        for j, (pan, row) in enumerate(winners):
            if panel == pan:
                assert groups[row - 1] == "Ashkenazi"
                cohort[ix, j] = m[:, row - 1]
    assert all(r["sha256"] == inputs[r["input"]] for r in read(WORK / "gh_inputs.tsv"))
    base = pin(pair, 2)
    add = pin(cohort, 2)
    both = (pair == 1).all(1)
    allele = np.where(both, add, base)
    anchor = shared & (allele >= 0)
    assert not (shared & assess(pair)).any() and not (shared & assess(cohort)).any()
    assert (shared & ((cohort < 3).sum(1) >= 2)).sum() == 513
    assert (shared & (base >= 0) & (add >= 0) & (base != add)).sum() == 0
    source = np.where(base >= 0, "ancient", np.where(both & (add >= 0), "modern", "unresolved"))
    raw_bam = OLD / "reads/I34375.TW.bam"
    if not raw_bam.exists():
        raw_bam = copies.FOCAL / "bams/I34375.TW.bam"
    assert record(raw_bam, "bam")["sha256"] == inputs["PRJEB106907/ERR16127932.bam"]
    counts = pileup("I34375", 4, d)
    copies.WORK = WORK
    erfurt = pileup("I14903", 4, d)
    rows = []
    for i in np.flatnonzero(shared):
        s = int(allele[i])
        rows.append(
            dict(
                bp=d["bp"][i],
                cm=round(float(d["cm"][i]), 6),
                reference=d["ref"][i],
                alternate=d["alt"][i],
                tv=int(d["tv"][i]),
                both_confident=int((pair[i] != 3).all()),
                allele=["REF", "ALT", "NA"][s],
                source=source[i],
                modern_called=(cohort[i] < 3).sum(),
                trim5_depth=counts[1, i].sum(),
                trim5_support=counts[1, i, s] if s >= 0 else "NA",
            )
        )
    write(OUT / "reconstruction.tsv", rows)
    checks = []
    for subject, c in [("I34375", counts), ("I14903", erfurt)]:
        for trim, ct in zip((2, 5), c):
            for lab, mask in [
                ("all", anchor),
                ("ancient", anchor & (base >= 0)),
                ("modern", anchor & (base < 0)),
                ("intersection", anchor & inside(d, REGIONS["intersect"])),
            ]:
                for marker, eligible in [("all", mask), ("tv", mask & d["tv"])]:
                    for dep in [1, 5, 8, 15]:
                        hit = eligible & (ct.sum(1) >= dep)
                        absent = hit & (ct[np.arange(len(g)), allele] == 0)
                        checks.append(
                            dict(
                                person=subject,
                                trim=trim,
                                source=lab,
                                markers=marker,
                                min_depth=dep,
                                informative=eligible.sum(),
                                covered=hit.sum(),
                                absent=absent.sum(),
                            )
                        )
    write(OUT / "read_checks.tsv", checks)
    checks = []
    for j, (panel, row) in enumerate(winners):
        test = cohort[:, j]
        others = np.delete(cohort, j, axis=1)
        extra = pin(others, 2)
        ext = np.where(both, extra, base)
        for lab, a in [
            ("ancient", base),
            ("modern_only", np.where(both, extra, -1)),
            ("both", ext),
        ]:
            ok = shared & (a >= 0) & (test < 3)
            bad = ok & (test == 2 * (1 - a))
            checks.append(
                dict(
                    panel=panel,
                    row=row,
                    source=lab,
                    compared=ok.sum(),
                    heterozygous=(ok & (test == 1)).sum(),
                    opposite=bad.sum(),
                    opposite_tv=(bad & d["tv"]).sum(),
                )
            )
    write(OUT / "leave_one_out.tsv", checks)
    # A single modern profile met both previous tests. Keep each ancient
    # set separate before testing for a common allele across the union.
    modern_row = cohort[:, winners.index(next(iter(bridge)))]
    groups = {
        "pair": pair,
        "trio": tri,
        "four": np.column_stack((tri[:, :2], pair)),
        "five": np.column_stack((tri, pair)),
    }
    checks = []
    for key, group in groups.items():
        for side, span in REGIONS.items():
            w = inside(d, span)
            known = (group < 3).all(1) & w
            bad = assess(group) & known
            jointly = known & (modern_row < 3)
            test = np.column_stack((group, modern_row))
            for m, x in [("all", np.ones(len(w), bool)), ("tv", d["tv"])]:
                joint = jointly & x
                checks.append(
                    dict(
                        group=key,
                        region=side,
                        markers=m,
                        sites=(known & x).sum(),
                        conflicts=(bad & x).sum(),
                        typed_modern=joint.sum(),
                        with_modern=(assess(test) & joint).sum(),
                        heterozygous_modern=(joint & (modern_row == 1)).sum(),
                    )
                )
    write(OUT / "joint.tsv", checks)
    # Left, common and right pieces use their own valid people.
    pieces = []
    for label, span in REGIONS.items():
        mask = inside(d, span)
        pieces.append(
            dict(
                region=label,
                first=span[0],
                last=span[1],
                sites=mask.sum(),
                cm=round(float(np.ptp(d["cm"][mask])), 4),
            )
        )
    write(OUT / "intervals.tsv", pieces)
    np.savez(WORK / "reconstruction.npz", base=base, allele=allele, counts=counts, erfurt=erfurt)
    print(
        "Norwich sites, pair, modern, unknown",
        shared.sum(),
        (shared & (base >= 0)).sum(),
        (anchor & (base < 0)).sum(),
        (shared & ~anchor).sum(),
        flush=True,
    )


if __name__ == "__main__":
    main()
