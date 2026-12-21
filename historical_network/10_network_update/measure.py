"""Repeat the archived marker split using only the public historical matrix on GEEKOM."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from common import MATRIX, OUT, WORK, FIELDS, read, save, vote, digest, masked, key, require


def grid(matrix, people):
    require(digest(matrix)==MATRIX,"public matrix digest")
    roster=read(WORK/"roster.tsv")
    with np.load(matrix,allow_pickle=False) as z:
        require(list(z["genetic_id"])==[r["genetic_id"] for r in roster],"row order")
        chrom,bp,tv,cm=[z[k] for k in ("chrom","bp37","is_tv","cm")]
        packed=z["packed_mat"]
    for a,r in zip((chrom,bp,tv,cm),read(WORK/"map.tsv"),strict=True):
        require(sha256(a.tobytes()).hexdigest()==r["sha256"],r["source"])
    bg=np.array([i for i,r in enumerate(roster) if r["role"]=="BG_HISTORICAL"])
    require(len(bg)==5876,"frequency panel")
    calls=np.zeros((packed.shape[1],4),dtype="i4")
    alt=np.zeros_like(calls)
    for i in range(0,len(bg),64):
        chunk=packed[bg[i:i+64]]
        for j in range(4):
            v=(chunk>>(6-2*j))&3
            calls[:,j]+=(v!=3).sum(0,dtype="i4")
            v[v==3]=0
            alt[:,j]+=v.sum(0,dtype="i4")
    n=calls.ravel()[:len(bp)]
    freq=alt.ravel()[:len(bp)]/(2*np.maximum(1,n))
    keep=(n>=50)&(2*freq*(1-freq)>=.02)
    for c,x,y in ((6,25000000,35000000),(8,7000000,13000000)):
        keep &= ~((chrom==c)&(bp>=x)&(bp<=y))
    u=np.random.default_rng(1348).random(keep.sum())
    part=np.select([u<.6,u<.8],[0,1],default=2)
    for i,r in enumerate(read(WORK/"partition.tsv")):
        require(int(r["sites"])==(part==i).sum() and int(r["tv"])==tv[keep][part==i].sum(),"partition")
    idx=np.flatnonzero(keep)[part>0]
    g={}
    for r in people:
        i=int(r["idx"])
        require(roster[i]["genetic_id"]==r["direct"],r["person"])
        g[r["person"]]=(packed[i,idx//4]>>(6-2*(idx%4)).astype("u1"))&3
    maps={c:(bp[chrom==c],cm[chrom==c]) for c in range(1,23)}
    return chrom[idx],bp[idx],tv[idx],part[part>0],g,maps


def counts_for(data, a, b, rows):
    chrom,bp,tv,part,g,_=data
    x,y=g[a],g[b]
    use=(x<3)&(y<3)
    mismatch=np.where((x==1)|(y==1),.5,(x!=y).astype(float))
    inside=[use&(chrom==int(r["chrom"]))&(bp>=int(r["start_bp"]))&(bp<=int(r["end_bp"])) for r in rows]
    outside=use&~np.logical_or.reduce(inside)
    def count(mask, prefix):
        subset=tv[mask]
        loss=mismatch[mask]
        return {prefix+"n":int(mask.sum()),prefix+"diff":float(loss.sum()),
                prefix+"tv":int(subset.sum()),prefix+"diff_tv":float(loss[subset].sum())}
    blocks={}
    for i,label in ((1,"check"),(2,"audit")):
        out=count(outside&(part==i),"out_")
        blocks[label]=[]
        for mask in inside:
            values=dict(**count(mask&(part==i),"in_"),**out)
            blocks[label].append(dict(**values,result=vote(values)))
    return blocks


def replicate(data):
    pair=defaultdict(list)
    for r in read(WORK/"check.tsv"):
        pair[r["a"],r["b"]].append(r)
    audit={x["source_row"]:x for x in read(WORK/"audit.tsv")}
    total=supported=0
    pairs=set()
    for (a,b), rows in pair.items():
        fresh=counts_for(data,a,b,rows)
        for i,r in enumerate(rows):
            for label,old in (("check",r),("audit",audit[r["source_row"]])):
                check=fresh[label][i]
                require(all(r[k]==old[k] for k in ("a","b","chrom","start_bp","end_bp")) and
                        all(float(old[k])==check[k] for k in FIELDS) and check["result"]==old["result"],
                        ("replay discrepancy",a,b,r["source_row"],label))
            total+=1
            if fresh["check"][i]["result"]==fresh["audit"][i]["result"]=="pass":
                pairs.add(key(a,b))
                supported+=1
    require((total,supported,len(pairs))==(320,122,69),"archived control")
    print("Reproduced",total,"in both partitions,",supported,"passing on",len(pairs),"pairs",flush=True)
    return dict(segments=total,fields=total*2*len(FIELDS),votes=total*2,passing=supported,pairs=len(pairs))


def run(matrix):
    data=grid(matrix,read(OUT/"people.tsv"))
    control=replicate(data)
    tracts=read(OUT/"tracts.tsv")
    results=[]
    for minimum in (12,6):
        groups=defaultdict(list)
        for r in tracts:
            c,x,y=[int(r[k]) for k in ("chrom","start_bp","end_bp")]
            if float(r["end_cm"])-float(r["start_cm"])>=minimum and not masked(c,x,y):
                groups[key(r["left"],r["right"])].append(r)
        for (a,b),spans in sorted(groups.items()):
            counts=counts_for(data,a,b,spans)
            for i,r in enumerate(spans):
                # Each length regime excludes its full same-pair union from background.
                if minimum==6 and float(r["end_cm"])-float(r["start_cm"])>=12:
                    continue
                pos,cm=data[-1][int(r["chrom"])]
                p=np.interp([int(r["start_bp"]),int(r["end_bp"])],pos,cm)
                err=max(abs(float(r["start_cm"])-p[0]),abs(float(r["end_cm"])-p[1]))
                for role in ("check","audit"):
                    values=counts[role][i]
                    results.append(dict(ref=r["ref"],minimum=minimum,partition=role,
                                  map_error_cm=f"{err:.6f}", **{k:values[k] for k in FIELDS},
                                  result=values["result"]))
    save(OUT/"counts.tsv",results)
    save(OUT/"control.tsv",[dict(**control,numpy=np.__version__,matrix=MATRIX)])
    print("Partition rows",len(results),"map differences >0.5 cM",sum(float(r["map_error_cm"])>.5 for r in results))
    print("Votes",dict(Counter(r["result"] for r in results)))


if __name__=="__main__":
    run(Path(sys.argv[1]))
