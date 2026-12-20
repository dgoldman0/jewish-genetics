"""Test all three pairs on one reference set and the same off-panel positions."""
import argparse
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from prepare import ALL, CODES, C, LO, HI, INNER, OUT, WORK, check, rows, save
from copy_test import panels
from fixed import load, counts
from model import base_grid, engine, frequencies, grid, observation, record

PAIRS = list(combinations(range(3),2))
MID = sum(INNER)/2


def reconstruction(old):
    _,ref,_ = panels()
    p,take = base_grid()
    g = grid(p)
    one = counts.archive_calls(old)[1]
    def call(k):
        data = one(k)
        data[((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
             ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000))] = 2
        return data
    freq = frequencies({k:call(k) for k in ref},ref)
    raw = [counts.stats.profile(load(k)[take],np.zeros(len(take),bool)) for k in ALL]
    calls = [call(k) for k in CODES]
    lo,hi = INNER
    with TemporaryDirectory(dir=WORK) as d:
        lib = engine(d)
        for i,j in PAIRS:
            for source,data in (("reads",raw),("single",calls)):
                for tv in (False,True):
                    obs = observation(lib,p,g,freq,data[i],data[j],tv=tv)
                    _,parts,s = record(lib,g,obs)
                    overlap = sum(max(0,min(b,hi)-max(a,lo)) for c,a,b,_,_ in parts if c==C)
                    r = dict(id1=CODES[i],id2=CODES[j],source=source,tv=int(tv),refs=len(ref),**s,
                             inner_overlap_cm=round(float(overlap),4))
                    cm = p.cm[obs.idx]
                    for k,a,b in (("outer",LO,HI),("inner",lo,hi),("left",lo,MID),("right",MID,hi)):
                        keep = (p.chrom[obs.idx]==C)&(cm>=a)&(cm<b)
                        r[k+"_sites"] = int(keep.sum())
                        r[k+"_ll"] = round(float(obs.loglr[keep].sum()),6)
                    yield r


def comparisons(full):
    pin, = [r for r in rows(OUT/"inputs.tsv") if r["file"]==full.name]
    counts.verify(full,pin)
    p,_ = base_grid()
    fixed = np.flatnonzero(p.chrom==C)
    data = [load(k,True) for k in ALL]
    removed = np.zeros(len(data[0]),bool)
    with full.open() as f:
        for line in f:
            _,c,_,bp,_,_ = line.split()
            if c==str(C):
                removed[int(bp)-1] = True
    totals = np.zeros((3,4,3))
    for start in range(0,len(removed),500000):
        reads = [v[start:start+500000] for v in data]
        keep = ~removed[start:start+len(reads[0])]
        for r in reads:
            keep &= r.any(axis=1)
        pos = np.flatnonzero(keep)
        if not len(pos):
            continue
        cm = np.interp(start+pos+1,p.bp[fixed],p.cm[fixed])
        outside = (cm<2*LO-HI)|(cm>=2*HI-LO)
        loc = np.select([outside,(cm>=INNER[0])&(cm<MID),(cm>=MID)&(cm<INNER[1])],[0,1,2],default=3)
        obs = [v[pos].astype(float) for v in reads]
        for u,(i,j) in enumerate(PAIRS):
            a,b = obs[i],obs[j]
            x,y = a.sum(1),b.sum(1)
            pur,pyr = a[:,0]+a[:,2],b[:,1]+b[:,3]
            diff = 1-(a*b).sum(1)/(x*y)
            tv = (pur*pyr+(x-pur)*(y-pyr))/(x*y)
            for v,arr in enumerate((np.ones_like(x),diff,tv)):
                totals[u,:,v] += np.bincount(loc,weights=arr,minlength=4)
    for (i,j),v in zip(PAIRS,totals,strict=True):
        for label,values in zip(("exterior","left","right","inner"),(*v[:3],v[1]+v[2]),strict=True):
            n,d,t = values
            check(n>0 and 0<=t<=d<=n, label)
            yield dict(id1=CODES[i],id2=CODES[j],region=label,sites=int(n),excluded=int(removed.sum()),
                       differences=round(d,9),tv=round(t,9),per_million=round(1e6*d/n,2),
                       tv_per_million=round(1e6*t/n,2))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("full_snp",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    save(args.out/"edges.tsv",reconstruction(args.historical))
    save(args.out/"joint_bases.tsv",comparisons(args.full_snp))
