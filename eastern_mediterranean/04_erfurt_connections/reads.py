"""Read bounded alignments using their original index and verify base counts independently."""
import ctypes as ct
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pysam

from prepare import ROOT, WORK, OUT, FOCAL, LATER, check, rows, save, sha
from alignments import fetch

LENGTHS = {3:198022430, 4:191154276, 10:135534747}


def compile_counts(folder):
    ct.CDLL(pysam.libchtslib.__file__, mode=ct.RTLD_GLOBAL)
    so = folder/"bases.so"
    subprocess.run(["g++","-std=c++17","-Wall","-O3","-shared","-fPIC","-I"+pysam.get_include()[1],
                    str(ROOT/"bases.cpp"),"-o",str(so)], check=True)
    fun = ct.CDLL(str(so)).bases
    fun.argtypes = [ct.c_char_p,ct.c_int,ct.c_int,
                    np.ctypeslib.ndpointer(np.uint16,flags="C_CONTIGUOUS"),
                    np.ctypeslib.ndpointer(np.uint64,flags="C_CONTIGUOUS")]
    fun.restype = ct.c_int
    return fun


def audit(bam, chrom, start, depth):
    observed = np.zeros((250000,4),np.uint16)
    end = start+len(observed)
    for rec in bam.fetch(str(chrom),start,end):
        if rec.flag & (4|256|512|1024|2048) or not 30<=rec.mapping_quality<255:
            continue
        seq, qual = rec.query_sequence, rec.query_qualities
        if qual is None:
            continue
        for q,bp in rec.get_aligned_pairs(matches_only=True):
            if (start<=bp<end and 5<=q<len(seq)-5 and 30<=qual[q]<255 and seq[q] in "ACGT"):
                observed[bp-start,"ACGT".index(seq[q])] += 1
    check(observed.sum()>0 and np.array_equal(observed,depth[start:end]), "Python read check")
    return int(observed.sum())


def person_counts(code, chrom, folder, fun):
    person = code.split(".")[0]
    index, files, spans, mapped = fetch(person,chrom)
    bam = folder/(person+".bam")
    # A temporary sparse file preserves virtual offsets. Read only the requested chromosome.
    with bam.open("wb") as f:
        for (offset,n),path in zip(spans,files,strict=True):
            check(path.stat().st_size==n,"Span")
            f.seek(offset)
            f.write(path.read_bytes())
    os.utime(bam, ns=(index.stat().st_atime_ns,index.stat().st_mtime_ns))
    os.link(index, str(bam)+".bai")
    length = LENGTHS[chrom]
    with pysam.AlignmentFile(str(bam),"rb") as b:
        check(b.check_index() and b.references[:22]==tuple(map(str,range(1,23))) and
              b.lengths[0]==249250621 and b.lengths[chrom-1]==length,"GRCh37 autosomes")
        h = b.header.to_dict()
        groups = h["RG"]
        lib = "S"+person[1:]+".Y1.E1.L1"
        check(h["HD"]["SO"]=="coordinate" and all(r["LB"]==lib and r["SM"].split(".")[0]==person
              for r in groups) and len(groups)>0, (person,groups[:1]))
        labels = sorted(set("twist" if "twist" in r["ID"].lower() else
                            "1240k" if "1240" in r["ID"].lower() else "unknown" for r in groups))
        check(labels==(["twist"] if code.endswith("TW") else ["1240k"]), (person,labels,groups[:1]))
        depth = np.zeros((length,4),np.uint16)
        totals = np.zeros(3,np.uint64)
        rc = fun(bytes(bam),chrom-1,length,depth,totals)
        check(rc==0 and mapped==int(totals[0]) and totals[2]==depth.sum(), (rc,mapped,totals))
        a,z = {3:(80000000,105000000),4:(20500000,26000000),10:(90000000,110000000)}[chrom]
        n1,n2 = audit(b,chrom,a,depth), audit(b,chrom,z,depth)
    if code in LATER.get(chrom,())[:2]:
        dest = WORK/(person+".npz")
        np.savez_compressed(dest,depth=depth)
        with np.load(dest) as z:
            check(np.array_equal(depth,z["depth"]),"Saved depth")
    else:
        dest = WORK/(person+".npy")
        np.save(dest,depth)
        check(np.array_equal(depth,np.load(dest,mmap_mode="r")),"Saved depth")
    info = dict(id=code,chrom=chrom,library=lib,groups=len(groups),capture=labels[0],mapped=mapped,
                passed=int(totals[1]),bases=int(totals[2]),audit1=n1,audit2=n2,counts_sha256=sha(dest))
    save(OUT/(person+"_qc.tsv"), [info])
    print(info,flush=True)


if __name__=="__main__":
    for c,pair in list(FOCAL.items())+list(LATER.items()):
        for code in pair[:2]:
            if len(sys.argv)==1 or code.split(".")[0] in sys.argv[1:]:
                with TemporaryDirectory(dir=WORK) as d:
                    person_counts(code,c,Path(d),compile_counts(Path(d)))
