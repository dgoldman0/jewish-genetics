"""Count chromosome 18 under three filters and preserve a molecule audit for the known disagreements."""
import argparse
import ctypes as ct
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pysam

from fetch import OUT, ROOT, WORK, SOURCE, PEOPLE
from materials import check, inputs, verify, rows, save, sha

BASES = "ACGT"
LENGTH = 78077248
FOCAL = 28748936
WINDOWS = (15000000,28625000,33750000)
LABELS = ("primary","strict","separate")


def full_panel(path,pins):
    verify(path,pins[path.name])
    positions = []
    with path.open() as f:
        for line in f:
            _,c,_,bp,_,_ = line.split()
            if c=="18":
                positions.append(int(bp)-1)
    panel = np.zeros(LENGTH,np.uint8)
    panel[positions] = 1
    check(len(positions)>10000 and panel[FOCAL-1],"Chromosome 18 panel")
    return panel


def library(bam,person):
    hdr = bam.header.to_dict()
    check(hdr["HD"]["SO"]=="coordinate" and bam.references[17]=="18" and bam.lengths[17]==LENGTH
          and bam.lengths[0]==249250621 and bam.lengths[18]==59128983,"Human reference")
    groups = rows(SOURCE/(person+"_groups.tsv"))
    check({(r["ID"],r["LB"],r["SM"]) for r in hdr["RG"]}==
          {(r["id"],r["library"],person) for r in groups} and len(hdr["RG"])==len(groups),"Read groups")
    return {r["id"]:i+1 for i,r in enumerate(groups)}


def count(path,panel):
    ct.CDLL(pysam.libchtslib.__file__,mode=ct.RTLD_GLOBAL)
    with TemporaryDirectory(dir=WORK) as tmp:
        so = Path(tmp)/"counter.so"
        subprocess.run(["g++","-std=c++17","-Wall","-Wextra","-O3","-fPIC","-shared",
                        "-I"+pysam.get_include()[1],str(ROOT/"counter.cpp"),"-o",str(so)],check=True)
        lib = ct.CDLL(str(so))
        run = lib.count18
        run.argtypes = [ct.c_char_p,ct.c_int,ct.c_int,
                        *(np.ctypeslib.ndpointer(dtype=v,flags="C_CONTIGUOUS")
                          for v in (np.uint8,np.uint16,np.uint64))]
        run.restype = ct.c_int
        mat = np.zeros((LENGTH,3,4),np.uint16)
        stats = np.zeros(7,np.uint64)
        rc = run(bytes(path),17,LENGTH,panel,mat,stats)
        check(rc==0,("Read counter",rc))
    return mat,stats


def clean(rec):
    return not rec.flag & (4|256|512|1024|2048) and 30<=rec.mapping_quality<255


def simple(rec):
    return rec.mapping_quality>=35 and all(op in (0,7,8) for op,_ in rec.cigartuples)


def recount(bam,panel,mat,start):
    stop = start+250000
    ref = np.zeros_like(mat[start:stop])
    for rec in bam.fetch("18",start,stop):
        if not clean(rec) or rec.query_qualities is None:
            continue
        bare = not panel[rec.reference_start:rec.reference_end].any()
        strict = simple(rec)
        seq,qual = rec.query_sequence,rec.query_qualities
        for q,pos in rec.get_aligned_pairs(matches_only=True):
            if not start<=pos<stop or not 30<=qual[q]<255 or seq[q] not in BASES:
                continue
            gap = min(q,len(seq)-1-q)
            if gap<5:
                continue
            ix = BASES.index(seq[q])
            ref[pos-start,0,ix] += 1
            ref[pos-start,1,ix] += int(strict and gap>=10 and qual[q]>=35)
            ref[pos-start,2,ix] += int(bare)
    check(ref.sum()>0 and np.array_equal(mat[start:stop],ref),("Independent recount",start))
    return dict(start_bp=start+1,end_bp=stop,**dict(zip(LABELS,map(int,ref.sum((0,2))),strict=True)))


def trace(bam,bp,groups):
    for r in bam.fetch("18",bp-1,bp):
        q = next((q for q,t in r.get_aligned_pairs(matches_only=True) if t==bp-1),None)
        if q is None:
            continue
        base = r.query_sequence[q]
        score = int(r.query_qualities[q]) if r.query_qualities is not None else 255
        left,right = q,r.query_length-1-q
        primary = clean(r) and base in BASES and 30<=score<255 and min(left,right)>=5
        strict = primary and score>=35 and simple(r) and min(left,right)>=10
        yield dict(bp=bp,base=base,first_bp=r.reference_start+1,last_bp=r.reference_end,
                   strand="-" if r.is_reverse else "+",group=groups[r.get_tag("RG")],flag=r.flag,
                   mapq=r.mapping_quality,baseq=score,from5=right if r.is_reverse else left,
                   from3=left if r.is_reverse else right,length=r.query_length,cigar=r.cigarstring,
                   edit_distance=r.get_tag("NM") if r.has_tag("NM") else "NA",
                   primary=int(primary),strict=int(strict))


def evidence(bam,groups,person,mat):
    conflicts = rows(SOURCE/"conflicts.tsv")
    detail = []
    for r in conflicts:
        bp = int(r["bp37"])
        reads = list(trace(bam,bp,groups))
        for i,key in enumerate(("primary","strict")):
            obs = [sum(v["base"]==base and v[key] for v in reads) for base in BASES]
            check(np.array_equal(obs,mat[bp-1,i]),("Trace",bp,key))
        for key in ("first","second"):
            check(mat[bp-1,0,BASES.index(r[key])]==int(r[person+"_"+key]),(bp,key))
        detail.extend(reads)
    return detail


def panel_check(old,map_path,person,mat,panel,pins):
    verify(map_path,pins["map.npz"])
    f = old/(person+".npy")
    verify(f,pins[f.name])
    with np.load(map_path) as m:
        ii = np.flatnonzero(m["chrom"]==18)
        pos = m["bp"][ii]-1
        check(panel[pos].all(),"Panel coverage")
        counts = np.load(f,mmap_mode="r")[ii,0].astype(np.int64)
        all4 = mat[pos,0]
        for j,k in enumerate(("first","second")):
            which = np.searchsorted(np.frombuffer(b"ACGT",dtype="u1"),m[k][ii])
            check(np.array_equal(counts[:,j],all4[np.arange(len(pos)),which]),"Archive allele counts")
        check(np.array_equal(counts.sum(1),all4.sum(1)),"All alleles")
        return len(ii)


def compress(mat,stats):
    positions = [np.flatnonzero(mat[i:i+1000000,0].any(1)).astype("i4")+i for i in range(0,LENGTH,1000000)]
    idx = np.concatenate(positions)
    values = mat[idx]
    check(np.array_equal(stats[4:],values.sum((0,2))) and
          (values[:,1]<=values[:,0]).all() and (values[:,2]<=values[:,0]).all(),"Base subsets")
    return idx,values


def run(person,old,map_path,snp):
    pins = inputs()
    f = WORK/(person+".bam")
    idx = WORK/(person+".bam.bai")
    out = WORK/(person+"_18.npz")
    qc = OUT/(person+"_qc.tsv")
    if not f.exists() and not idx.exists() and qc.exists() and out.exists():
        check(rows(qc)[0]["sha256"]==sha(out),"Cached counts")
        print("Verified saved chromosome 18",person)
        return
    check(rows(OUT/(person+"_files.tsv"))==rows(SOURCE/(person+"_files.tsv")),"Transfer record")
    for file in (f,idx):
        verify(file,pins[file.name])
    panel = full_panel(snp,pins)
    with pysam.AlignmentFile(str(f),"rb") as bam:
        groups = library(bam,person)
        mat,stats = count(f,panel)
        check(stats[0]==bam.get_index_statistics()[17].mapped,"Index count")
        windows = [recount(bam,panel,mat,w) for w in WINDOWS]
        markers = panel_check(old,map_path,person,mat,panel,pins)
        detail = evidence(bam,groups,person,mat)
    positions,values = compress(mat,stats)
    np.savez(out,pos=positions,bases=values)
    with np.load(out) as z:
        check(np.array_equal(positions,z["pos"]) and np.array_equal(values,z["bases"]),out)
    save(OUT/(person+"_trace.tsv"),detail)
    save(OUT/(person+"_windows.tsv"),windows)
    result = dict(person=person,groups=len(groups),mapped=int(stats[0]),passing=int(stats[1]),
                  strict_reads=int(stats[2]),separate_reads=int(stats[3]),panel=int(panel.sum()),
                  markers=markers,covered=len(positions),primary=int(stats[4]),strict=int(stats[5]),
                  separate=int(stats[6]),size_bytes=out.stat().st_size,sha256=sha(out))
    save(qc,[result])
    print(result,flush=True)
    check(len(rows(OUT/(person+"_trace.tsv")))==len(detail) and sha(out)==rows(qc)[0]["sha256"],"Audit")
    for file in (f,idx):
        file.unlink()


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("person",choices=PEOPLE)
    ap.add_argument("old",type=Path)
    ap.add_argument("map",type=Path)
    ap.add_argument("snp",type=Path)
    args = ap.parse_args()
    run(args.person,args.old,args.map,args.snp)
