"""Conditional checks on primary calls outside the nominated regions."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from prepare import OUT, WORK, check, rows, save
from study import CASES, panel, loader
from pair import base_grid, counts, engine, grid, observation, frequencies, fixed, checks
from epi_reads import genotype


def calls(case,dest):
    _,_,c,lo,hi = CASES[case]
    for r in rows(dest/case/"tracts.tsv"):
        ch,x,y = int(r["chrom"]),float(r["start"]),float(r["end"])
        if r["arm"]=="reads" and (ch!=c or x>=hi or y<=lo):
            yield ch,x,y


def experiment(x,y,idx,left,right,cuts,seed):
    # Preserve marker depth even at sites without an observed diploid call.
    dx,dy = x.depth[idx],y.depth[idx]
    rows_out = []
    for state in (0,1):
        for k,error in enumerate((.01,.02)):
            key = seed+10*state+k
            rng = np.random.default_rng(key)
            stats = {tag:[] for tag in cuts}
            for _ in range(32):
                f = rng.beta(left[idx]+.5,right[idx]+.5,size=(64,len(idx)))
                u,v,w,z = (rng.random((4,64,len(idx)))<f).astype(np.int8)
                if state:
                    w = u
                def draw(depth,dose):
                    n = np.broadcast_to(depth,dose.shape)
                    a = rng.binomial(n,error+(.5-error)*dose)
                    return genotype(a.ravel(),(n-a).ravel()).reshape(n.shape)
                gx,gy = draw(dx,u+v),draw(dy,w+z)
                opposite = (gx>=0)&(gy>=0)&(abs(gx-gy)==2)
                for tag,keep in cuts.items():
                    stats[tag].extend(opposite[:,keep].sum(1))
            for tag,keep in cuts.items():
                obs = (x.g[idx]>=0)&(y.g[idx]>=0)
                opposite = obs & (abs(x.g[idx]-y.g[idx])==2)
                actual = int((keep&opposite).sum())
                values = np.asarray(stats[tag])
                rows_out.append(dict(copies=state,error=error,seed=key,part=tag,sites=int(keep.sum()),
                                     called=int((obs&keep).sum()),opposite=actual,runs=len(values),
                                     at_least=int((values>=actual).sum()),at_most=int((values<=actual).sum()),
                                     mean=round(float(values.mean()),5),q025=float(np.quantile(values,.025)),
                                     q975=float(np.quantile(values,.975))))
    return rows_out


def test(old,previous,case,ch,lo,hi,seed,dest):
    a,b,*_ = CASES[case]
    ids = tuple(k.split(".")[0] for k in (a,b))
    load = loader(previous,ch)
    for module in (fixed,checks):
        module.IDS,module.load = ids,load
        module.C,module.LO,module.HI = ch,lo,hi
    mid = (lo+hi)/2
    fixed.MID = mid
    fixed.CUTS = [2*lo-hi,lo,mid,hi,2*hi-lo]
    save(dest/"markers.tsv",fixed.markers(counts.mapping()))
    checks.conflicts(dest)
    p,take = base_grid()
    g = grid(p)
    x,y = (counts.stats.profile(load(k)[take],np.zeros(len(take),bool)) for k in ids)
    names = panel(case)[0]["mixed"]
    one = counts.archive_calls(old)[1]
    ref = frequencies({k:one(k) for k in names},names)
    site = (p.chrom==ch)&(p.cm>=lo)&(p.cm<hi)
    with TemporaryDirectory(dir=WORK) as tmp:
        lib = engine(tmp)
        original = observation(lib,p,g,ref,x,y)
        all_sites = observation(lib,p,g,ref,x,y,gap=0.)
    ii = all_sites.idx
    used = np.isin(ii,original.idx)
    scores = []
    for tag,flag in (("included",used),("unused",~used)):
        for label,mask in (("all",site),("tv",site&p.tv),("left",site&(p.cm<mid)),("right",site&(p.cm>=mid))):
            ok = flag & mask[ii]
            ix = ii[ok]
            confident = (x.g[ix]>=0)&(y.g[ix]>=0)
            scores.append(dict(selection=tag,part=label,sites=len(ix),called=int(confident.sum()),
                               conflicts=int((confident&(abs(x.g[ix]-y.g[ix])==2)).sum()),
                               ll=round(float(all_sites.loglr[ok].sum()),6)))
    save(dest/"selection.tsv",scores)
    idx = ii[site[ii]&(x.depth[ii]>=6)&(y.depth[ii]>=6)]
    check(len(idx)>0,"No positions with adequate depth in the additional interval")
    cuts = dict(all=np.ones(len(idx),bool),tv=p.tv[idx],left=p.cm[idx]<mid,right=p.cm[idx]>=mid,
                depth10=(x.depth[idx]>=10)&(y.depth[idx]>=10),unused=~np.isin(idx,original.idx))
    save(dest/"simulation.tsv",experiment(x,y,idx,*ref,cuts,seed))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("previous",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    index = []
    for case in CASES:
        for chrom,lo,hi in calls(case,args.out):
            key = case+"_"+str(chrom)+"_"+str(lo)+"_"+str(hi)
            seed = 1859000+100*len(index)
            test(args.historical,args.previous,case,chrom,lo,hi,seed,args.out/key)
            index.append(dict(case=case,chrom=chrom,start=lo,end=hi,folder=key,seed=seed))
    save(args.out/"additional.tsv",index,"case chrom start end folder seed".split())
