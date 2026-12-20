"""Count filtered genome-wide markers and chromosome 19 bases, then release the verified downloads."""
import argparse
import ctypes as ct
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pysam

from prepare import ALL, CODES, stem, PRIOR, STAGE, WORK, OUT, C, check, rows, save, setup, sha, completed

setup()
import counts
from counts import align, stats

WINDOWS = ((19, 35000000), (19, 44000000))
BASES = np.frombuffer(b"ACGT",np.uint8)


def groups(bam, person):
    align.check_build(bam)
    h = bam.header.to_dict()
    code = CODES[ALL.index(person)]
    r, = [r for r in rows(PRIOR/"history.tsv") if r["id"]==code]
    check(r["build"]=="GRCh37" and r["review"]=="none" and r["release"]=="Pass", r)
    rg = h["RG"]
    check(h["HD"]["SO"]=="coordinate" and bam.lengths[18]==59128983,"Sort or reference")
    check(all(g["LB"].startswith("S"+person[1:]+".") for g in rg), rg[:2])
    if person=="I14820":
        source, = [v for v in rows(PRIOR/"people.tsv") if v["id"]==code]
        check(set(source["libraries"].split(",")) == {g["LB"] for g in rg}, rg[:2])
    sample = "I14741_v56.0" if person=="I14741" else person
    check({g["SM"] for g in rg}=={sample},rg[:2])
    if person=="I14741":
        check({g["LB"] for g in rg}=={f"S14741.Y1.E{i}.L1" for i in range(1,5)},"AADR library list")
    labels = {g["ID"]:0 for g in rg}
    check(len(labels)==len(rg), "Duplicate read group")
    save(OUT/(person+"_groups.tsv"), (dict(id=g["ID"], library=g["LB"],sample=g["SM"],
                                        group=labels[g["ID"]], assay=r["assay"]) for g in rg))
    return labels


def all_bases(bam, folder, p, combined):
    so = Path(folder)/"bases.so"
    subprocess.run(["g++","-std=c++17","-Wall","-O3","-shared","-fPIC","-I"+pysam.get_include()[1],
                    str(STAGE/"bases.cpp"),"-o",str(so)], check=True)
    fun = ct.CDLL(str(so)).bases
    fun.argtypes = [ct.c_char_p,ct.c_int,ct.c_int,
                    np.ctypeslib.ndpointer(np.uint16,flags="C_CONTIGUOUS"),
                    np.ctypeslib.ndpointer(np.uint64,flags="C_CONTIGUOUS")]
    fun.restype = ct.c_int
    with pysam.AlignmentFile(str(bam),"rb") as f:
        length = f.lengths[C-1]
        mapped = f.get_index_statistics()[C-1].mapped
        depth = np.zeros((length,4),np.uint16)
        totals = np.zeros(3,np.uint64)
        rc = fun(bytes(bam),C-1,length,depth,totals)
        check(rc==0 and mapped==int(totals[0]) and totals[2]==depth.sum(),(rc,mapped,totals))
        for _,start in WINDOWS:
            expected = np.zeros((250000,4),np.uint16)
            end = start+len(expected)
            for rec in f.fetch(str(C),start,end):
                if rec.flag & (4|256|512|1024|2048) or not 30<=rec.mapping_quality<255:
                    continue
                seq, qual = rec.query_sequence, rec.query_qualities
                if qual is None:
                    continue
                for q,bp in rec.get_aligned_pairs(matches_only=True):
                    if start<=bp<end and 5<=q<len(seq)-5 and 30<=qual[q]<255 and seq[q] in "ACGT":
                        expected[bp-start,"ACGT".index(seq[q])] += 1
            check(expected.sum()>0 and np.array_equal(expected,depth[start:end]), "All-base recount")
    ii = np.flatnonzero(p.chrom==C)
    for j,base in enumerate((p.first,p.second)):
        check(np.array_equal(combined[ii,j],depth[p.bp[ii]-1,np.searchsorted(BASES,base[ii])]),"Counts disagree")
    return depth, totals


def run(person, old):
    pins = rows(OUT/(person+"_files.tsv"))
    files = [WORK/Path(r["url"]).name for r in pins]
    check([f.name for f in files]==[stem(person)+".bam",stem(person)+".bam.bai"],"File identity")
    for f, pin in zip(files, pins, strict=True):
        counts.verify(f,pin)
    if person != "I14820":
        original, = [r for r in rows(PRIOR/"erfurt_inputs.tsv") if pins[0]["run"] in r["public_dataset"]]
        check(pins[0]["sha256"]==original["sha256"], "Erfurt archive changed")
    p = counts.mapping()
    with TemporaryDirectory(dir=WORK) as d:
        record = align.stream(person, files[0], align.compile_counter(d), p,
                              read_groups=groups, extra_windows=WINDOWS)
        nlib = max(record.groups.values())+1
        check(nlib==1,"Library sets")
        mat = record.counts[:,:nlib,:].copy()
        depth, totals = all_bases(files[0],d,p,mat.sum(axis=1))
    x = stats.profile(mat, np.zeros(len(p.bp), bool))
    called = counts.archive_calls(old)[1](CODES[ALL.index(person)])
    checks = []
    for minimum in (3,6,10):
        keep = (x.depth>=minimum) & (x.other==0) & ((x.a==0)|(x.b==0))
        valid = (called<2) & keep[p.take]
        n = int(valid.sum())
        errors = int((((x.a[p.take]>0)!=called)&valid).sum())
        checks.append(dict(min_depth=minimum,sites=n,disagreed=errors))
    # A sparse library can have too few sites at depth ten for a robust concordance test.
    check(checks[0]["sites"]>=1000 and checks[0]["disagreed"]<.025*checks[0]["sites"],checks)
    path, chrom = WORK/(person+".npy"), WORK/(person+"_chr19.npy")
    np.save(path,mat)
    np.save(chrom,depth)
    for f, data in ((path,mat),(chrom,depth)):
        check(np.array_equal(data,np.load(f,mmap_mode="r")),f.name)
    save(OUT/(person+"_checks.tsv"), record.checks)
    save(OUT/(person+"_agreement.tsv"), checks)
    qc = dict(person=person,groups=len(record.groups),primary=record.stats[0],passing=record.stats[1],
              grid=len(p.take),additional=len(p.bp)-len(p.take),covered=int((x.depth>0).sum()),
              confident=int((x.g>=0).sum()),high=int(x.high.sum()),chr19_mapped=totals[0],
              chr19_pass=totals[1],chr19_bases=totals[2],counts_sha256=sha(path),chr19_sha256=sha(chrom))
    save(OUT/(person+"_qc.tsv"),[qc])
    print(person,checks, "Covered",qc["covered"],"confident",qc["confident"],flush=True)
    for f in files:
        f.unlink()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("task",choices=["map",*ALL])
    ap.add_argument("historical",type=Path)
    ap.add_argument("--full-snp",type=Path)
    args = ap.parse_args()
    if args.task=="map":
        counts.snp_map(args.historical,args.full_snp)
    elif not completed(args.task):
        run(args.task,args.historical)
