"""Within- and between-person differences across the fixed Syrian window and flanks."""
import ctypes as ct
from collections import defaultdict
from tempfile import TemporaryDirectory
import subprocess
import sys

import numpy as np
import pysam

from counts import ROOT, OUT, WORK, IDS, Path, check, save, read, sha, mapping, archive_calls
from regions import START, STOP, WINDOWS, prefix

FIRST = START-1
REGIONS = ("left", "core", "right")
LABELS = ("sites", "between", "within", "between_tv", "within_tv")


def count_reads(person, old, area=""):
    tag = prefix(area)
    sample = tag+person
    _, _, begin, end_bp, checkpoints = WINDOWS[area]
    first = begin-1
    bam = WORK/(sample+".region.bam")
    source, = read(OUT/(sample+"_region.tsv"))
    check(sha(bam) == source["bam_sha256"] and sha(str(bam)+".bai") == source["index_sha256"], "Regional input")
    info, = (r for r in read(OUT/(tag+"ranges.tsv")) if r["person"] == person)
    depth = np.zeros((end_bp-first, 4), dtype=np.uint16)
    stats = np.zeros(4, dtype=np.uint64)
    with TemporaryDirectory(dir=WORK) as tmp:
        so = str(Path(tmp)/"sequence.so")
        ct.CDLL(pysam.libchtslib.__file__, mode=ct.RTLD_GLOBAL)
        subprocess.run(["g++", "-std=c++17", "-O3", "-fPIC", "-Wall", "-shared",
                        "-I"+pysam.get_include()[1], "sequence.cpp", "-o", so], check=True)
        lib = ct.CDLL(so)
        lib.region.argtypes = [ct.c_char_p, ct.c_int, ct.c_int,
            np.ctypeslib.ndpointer(dtype=np.uint16, flags="C_CONTIGUOUS"),
            np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")]
        check(lib.region(bytes(bam), first, end_bp, depth, stats) == 0, "Read counter")
    check(stats[0] == int(source["records"]) and stats[2] == depth.sum() and
          int(info["first_bp"]) < begin and end_bp < stats[3] <= int(info["boundary_bp"]), "Range coverage")
    checks = []
    with pysam.AlignmentFile(str(bam), "rb") as reader:
        for start in checkpoints:
            end = start+50000
            other = np.zeros((end-start, 4), dtype=np.uint16)
            for r in reader.fetch("9", start, end):
                if r.flag & (4 | 256 | 512 | 1024 | 2048) or not 30 <= r.mapping_quality < 255:
                    continue
                seq, qual = r.query_sequence, r.query_qualities
                if qual is None:
                    continue
                for q, pos in r.get_aligned_pairs(matches_only=True):
                    if (start <= pos < end and 5 <= q < len(seq)-5 and 30 <= qual[q] < 255 and
                            seq[q] in "ACGT"):
                        other[pos-start, "ACGT".index(seq[q])] += 1
            check(np.array_equal(other, depth[start-first:end-first]), ("Recount", person, start))
            checks.append(dict(person=person, start_bp=start+1, end_bp=end, called_bases=int(other.sum())))
    save(OUT/(sample+"_checks.tsv"), checks)
    p = mapping()
    selected = (p.chrom[p.take] == 9) & (p.bp[p.take] >= begin) & (p.bp[p.take] <= end_bp)
    at = p.take[selected]
    geno = archive_calls(old)[1](person+".SG")[selected]
    bases = np.where(geno == 1, p.first[at], p.second[at])
    pos = p.bp[at]-begin
    a = depth[pos]
    d = a.sum(axis=1)
    same = (geno < 2) & (d >= 1) & (a.max(axis=1) == d)
    matches = np.frombuffer(b"ACGT", dtype="u1")[a.argmax(axis=1)] == bases
    n, correct = int(same.sum()), int((same & matches).sum())
    check(n >= 100 and correct/n > .85, ("Source concordance", person, n, correct))
    path = WORK/(sample+".depth.npy")
    np.save(path, depth)
    qc = dict(person=person, records=int(stats[0]), alignments=int(stats[1]), bases=int(stats[2]),
              first_bp=info["first_bp"], last_bp=int(stats[3]), same_sites=n, match=correct, sha256=sha(path))
    print(qc, flush=True)
    save(OUT/(sample+"_qc.tsv"), [qc])
    # The complete regional block ranges remain resumable. Drop only regenerated BAMs.
    bam.unlink()
    Path(str(bam)+".bai").unlink()


def observations(a, b):
    # Distinct pairs of reads in syr013. Use the same outer positions for both statistics.
    x, y = a.sum(1), b.sum(1)
    cross = 1.-(a*b).sum(1)/(x*y)
    internal = 1.-(b*(b-1)).sum(1)/(y*(y-1))
    pur_a, pur_b = a[:,0]+a[:,2], b[:,0]+b[:,2]
    tv = (pur_a*(y-pur_b)+pur_b*(x-pur_a))/(x*y)
    tv_internal = 2*pur_b*(y-pur_b)/(y*(y-1))
    return np.array([np.ones(len(a)), cross, internal, tv, tv_internal]).T


def aggregate():
    paths = [WORK/(k+".depth.npy") for k in IDS[2:]]
    for path, k in zip(paths, IDS[2:]):
        check(sha(path) == read(OUT/(k+"_qc.tsv"))[0]["sha256"], "Depth checkpoint")
    a, b = [np.load(path, mmap_mode="r") for path in paths]
    p = mapping()
    chrom = p.chrom[p.take] == 9
    bp9, cm9 = p.bp[p.take][chrom], p.cm[p.take][chrom]
    region = (cm9 >= 64.05) & (cm9 < 100.05)
    check((bp9[region][0], bp9[region][-1]) == (START, STOP), "Flanking bounds")
    sites = p.bp[p.chrom == 9]
    grid = np.zeros(len(a), bool)
    grid[sites[(sites >= START) & (sites <= STOP)]-START] = True
    counts = defaultdict(lambda: np.zeros(5))
    for start in range(0, len(a), 500000):
        left, right = (v[start:start+500000] for v in (a,b))
        keep = np.flatnonzero((left.sum(1) > 0) & (right.sum(1) >= 2))
        if not len(keep):
            continue
        raw = keep+start
        block = np.floor((np.interp(raw+START, bp9, cm9)-64.05)/3).astype(int)
        check(block.min() >= 0 and block.max() < 12, "Bins")
        aa, bb = left[keep].astype(float), right[keep].astype(float)
        subset = grid[raw].astype(int)
        v = observations(aa, bb)
        for depth, mask in (("all", np.ones(len(v), bool)), ("high", bb.sum(1) >= 6)):
            keys = 2*block+subset
            for k in np.unique(keys[mask]):
                counts[int(k//2), int(k%2), depth] += v[mask & (keys == k)].sum(0)
    details, totals = [], []
    for i in range(12):
        for grid_id, markers in enumerate(("outside", "panel")):
            for depth in ("all", "high"):
                v = counts[i, grid_id, depth]
                details.append(dict(region=REGIONS[i//4], bin=i+1, start_cm=round(64.05+3*i, 2),
                                    end_cm=round(67.05+3*i, 2), markers=markers, depth=depth,
                                    **{k:round(float(n), 9) for k,n in zip(LABELS,v)}))
    for name, ix in [("left",range(4)), ("core",range(4,8)), ("right",range(8,12)),
                     ("flanks",[0,1,2,3,8,9,10,11])]:
        for grid_id, markers in enumerate(("outside", "panel")):
            for depth in ("all", "high"):
                v = sum(counts[i, grid_id, depth] for i in ix)
                ratio = lambda x,y: round(x/y,7) if y else "NA"
                totals.append(dict(region=name, markers=markers, depth=depth,
                                   **{k:round(float(n),9) for k,n in zip(LABELS,v)},
                                   ratio=ratio(v[1],v[2]), ratio_tv=ratio(v[3],v[4])))
    save(OUT/"syria_bins.tsv", details)
    save(OUT/"syria.tsv", totals)
    save(OUT/"syria_sources.tsv", [read(OUT/(k+"_region.tsv"))[0] for k in IDS[2:]])


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        aggregate()
    else:
        check(sys.argv[1] in IDS[2:], "Expected Syrian sample")
        count_reads(sys.argv[1], Path(sys.argv[2]), sys.argv[3] if len(sys.argv)>3 else "")
