"""Reproduce the original segments and compare the results with short-block permutations."""
from argparse import ArgumentParser
from collections import Counter
import ctypes
import subprocess
from time import monotonic
import numpy as np
from common import ALL, CALLS, HERE, OTHER, SETS, TARGET, WORK, read, rows, write
from extract import pinned


def build(data):
    subprocess.run(["g++","-std=c++17","-O3","-Wall","-Wextra","-fPIC","-fopenmp","-shared",
                    str(HERE/"scan.cpp"),"-o",str(WORK/"scan.so")],check=True)
    lib=ctypes.CDLL(str(WORK/"scan.so"))
    num=ctypes.c_int
    def vec(t):
        return np.ctypeslib.ndpointer(dtype=t,flags="C_CONTIGUOUS")
    scanner=lib.scan
    scanner.argtypes=[num,num,num,vec(np.int32),vec(np.float64),vec(np.uint8),vec(np.uint8),vec(np.float64),
                      num,num,ctypes.c_uint32,num,num,vec(np.int32)]
    scanner.restype=num
    people=rows("people")
    groups=sorted({r["group"] for r in people})
    chrom=data["chrom"].astype(np.int32)
    cm,bp,med,modern,af=(np.ascontiguousarray(data[k]) for k in ("cm","bp","med","modern","af"))
    def call(idx,width=0,reps=1,seed=0,threads=1):
        group,={people[i]["group"] for i in idx}
        hits=np.empty((100000,5),np.int32)
        size=scanner(len(chrom),len(med),len(idx),chrom,cm,med,modern[idx],af[groups.index(group)],
                     width,reps,seed,threads,len(hits),hits)
        assert size>=0
        for trial,a,b,i,j in hits[:size]:
            assert chrom[i]==chrom[j]
            length=round(float(cm[j]-cm[i]),3)
            if length<8:
                continue
            person=idx[b]
            yield dict(replicate=int(trial),person=ALL[a],index=person,chrom=int(chrom[i]),
                       start_bp=int(bp[i]),end_bp=int(bp[j]),cm=length,
                       markers=int(j-i+1))
    return people,groups,call


def replay(people,groups,call):
    hits=[]
    for group in groups:
        selected=[i for i,r in enumerate(people) if r["group"]==group]
        hits.extend(call(selected))
    orig=[r for r in read(pinned(CALLS)) if r["med_id"] in ALL]
    # Match by public sample ID only during reconciliation. The published output uses row numbers.
    fam=next((HERE.parents[1]/"shared_public").glob("khazar3*.fam"))
    all_ids=[r.split()[1] for r in fam.read_text().splitlines()]
    ids=[all_ids[int(r["row"])] for r in people]
    known=Counter((r["med_id"],ids.index(r["mod_iid"]),int(r["ch"]),int(r["start_bp"]),int(r["end_bp"]),
                   float(r["len_cm"]),int(r["n_snps"])) for r in orig)
    observed=Counter(tuple(r.values())[1:] for r in hits)
    print("Original calls",len(orig),"replayed",len(hits),"unmatched",sum((known-observed).values()),flush=True)
    assert observed==known, (list((known-observed).items())[:3],list((observed-known).items())[:3])
    write("replay",hits)


def shuffle(people,call,reps,threads):
    result=[]
    for number,panel in enumerate(TARGET):
        selected=[i for i,r in enumerate(people) if r["panel"]==panel]
        parts=[selected] if panel!="Other_Maghreb" else [
            [i for i in selected if people[i]["fine"]==label] for label in OTHER]
        assert sum(map(len,parts))==len(selected) and all(parts)
        t=monotonic()
        for width in (1,2):
            counts=np.zeros((reps,len(ALL),2,2),np.int64)
            for batch,idx in enumerate(parts):
                seed=190318+number*100000+width*10000+batch*1000
                for hit in call(idx,width,reps,seed,threads):
                    k=hit["replicate"]
                    a=ALL.index(hit["person"])
                    counts[k,a,:1+int(hit["cm"]>=12)] += [1,round(hit["cm"]*1000)]
            for i in range(reps):
                r=dict(panel=panel,block_cm=width,replicate=i)
                for name,persons in SETS.items():
                    z=counts[i,[ALL.index(k) for k in persons]].sum(axis=0)
                    for j,threshold in enumerate((8,12)):
                        r[f"{name}_n{threshold}"]=z[j,0]
                        r[f"{name}_cm{threshold}"]=z[j,1]/1000
                result.append(r)
        print(panel,reps,"replicates per width",round(monotonic()-t,2),"s",flush=True)
    if reps==399:
        write("mosaics",result)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--pilot",action="store_true",help="Check all calls and time five replicates per width.")
    p.add_argument("--threads",type=int,default=10,choices=range(1,17))
    a=p.parse_args()
    with np.load(WORK/"discovery.npz") as d:
        people,groups,call=build(d)
    replay(people,groups,call)
    shuffle(people,call,5 if a.pilot else 399,a.threads)
