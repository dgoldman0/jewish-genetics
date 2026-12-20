"""Inspect the imputation reference and phase-independent predictions on extra array sites."""
import sys
import numpy as np
import pysam

from stage import (HERE, WORK, BOY, MOM, FIRST, SECOND, QUARTET, BOUNDS, require, sha, save)
from prepare import validate, orient

PLAN = "84703a34cb674c5817ecd3437f2f9ae7a024b93456a62ec57f64a87413232e6a"


def anchored(d, dest):
    q = d["bray"][list(QUARTET)]
    extra = d["bfocus"] & d["extra"] & (q < 3).all(0)
    fixed_zero, fixed_one = (q == 0).any(0), (q == 2).any(0)
    require(extra.sum() == 795 and not (extra & fixed_zero & fixed_one).any(), "quartet")
    anchored_sites = extra & (fixed_one | fixed_zero)
    modern = fixed_one.astype("i1")
    _, a, b = np.intersect1d(d["hbp"], d["bp"], return_indices=True)
    require(np.array_equal(d["ab"][a], d["alleles"][b]), "historical crosswalk")
    rows = []
    for col, person in enumerate((BOY, MOM, FIRST, SECOND)):
        g = d["g"][a, col]
        for group, eligible in (("resolved", d["ok"][a]), ("unresolved", ~d["ok"][a])):
            for span, region in (("full", True), ("left", d["left"][b]), ("right", ~d["left"][b])):
                use = eligible & region & anchored_sites[b]
                mask = use & (g < 3)
                tv = d["tv"][a]
                bad = mask & (g == 2 * (1 - modern[b]))
                rows.append(dict(person=person, transmission=group, span=span, available=int(use.sum()),
                                 n=int(mask.sum()), tv_n=int((mask & tv).sum()),
                                 heterozygotes=int((mask & (g == 1)).sum()),
                                 tv_heterozygotes=int((mask & tv & (g == 1)).sum()),
                                 conflicts=int(bad.sum()), tv_conflicts=int((bad & tv).sum())))
    save(dest / "unresolved.tsv", rows)
    return (d["bp"][anchored_sites], d["alleles"][anchored_sites], modern[anchored_sites],
            d["btv"][anchored_sites])


def panel(files, c, queries):
    lo, hi, _ = BOUNDS[c]
    requested = set(int(p) for bp, *_ in queries.values() for p in bp)
    records = {}
    with pysam.VariantFile(str(files[f"ALL.chr{c}.biallelic_snps.bcf"])) as f:
        require(len(f.header.samples) == 2504, "reference roster")
        for rec in f.fetch(str(c), lo-1, hi):
            if rec.pos not in requested:
                continue
            if rec.pos in records or len(rec.alleles) != 2:
                records[rec.pos] = None
                continue
            gt = np.array([s["GT"] if s.phased else (-1, -1) for s in rec.samples.values()], "i1")
            require(gt.shape == (2504, 2) and np.isin(gt, [0, 1]).all(), "complete phase")
            records[rec.pos] = (rec.alts[0]+rec.ref, gt.ravel())
    rows = []
    for name, (bp, ab, alleles, tv) in queries.items():
        mismatch = []
        classes = []
        for p, pair, allele, transversion in zip(bp, ab, alleles, tv, strict=True):
            rec = records.get(int(p))
            if rec is None:
                continue
            # Both archives have explicit REF and ALT in GRCh37 orientation.
            # Raw modern crosswalks additionally allow a strand complement.
            flip = orient(rec[0], pair) if name == "quartet" else (
                0 if rec[0] == pair else 1 if rec[0] == pair[::-1] else None)
            if flip is None:
                continue
            mismatch.append(rec[1] != (allele ^ flip))
            classes.append(transversion)
        mismatch = np.stack(mismatch)
        for kind, use in (("all", np.ones(len(classes), bool)), ("tv", np.array(classes))):
            errors = mismatch[use].sum(0)
            rows.append(dict(chrom=c, query=name, markers=kind, requested=int(len(bp) if kind=="all" else tv.sum()),
                             aligned=int(use.sum()), copies=len(errors), exact=int((errors==0).sum()),
                             minimum=int(errors.min()), median=float(np.median(errors))))
    return rows


def main(src, dest):
    require(sha(HERE / "PLAN.md") == PLAN, "additional checks")
    files = validate()
    dest.mkdir()
    rows = []
    for c in BOUNDS:
        with np.load(src / f"aligned{c}.npz") as z:
            d = dict(z)
        i = d["ok"] & d["focus"]
        j = d["a"][(d["bray"][list(QUARTET) if c == 6 else [272]][:, d["b"]] < 3).all(0)]
        queries = {grid: tuple(d[k][idx] for k in ("hbp", "ab", "f", "tv"))
                   for grid, idx in (("all_resolved", i), ("typed_resolved", j))}
        if c == 6:
            queries["quartet"] = anchored(d, dest)
        rows.extend(panel(files, c, queries))
    save(dest / "donors.tsv", rows)


if __name__ == "__main__":
    main(WORK / sys.argv[1], WORK / sys.argv[2])
