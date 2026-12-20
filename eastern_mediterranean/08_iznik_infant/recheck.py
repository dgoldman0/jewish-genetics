"""Check a second, disjoint set at the same spacing and identical positions in the copy test."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import numpy as np

from prepare import OUT, WORK, INNER, check, rows, save
from study import BABY, CASES, loader, panel
from pair import base_grid, counts, engine, frequencies, grid, observation
from copy_test import evaluate, panels


def rescore(case,old,prev,p,take,g,lib,dest):
    a,b,c,lo,hi = CASES[case]
    names = panel(case)[0]["mixed"]
    one = counts.archive_calls(old)[1]
    ref = frequencies({k:one(k) for k in names},names)
    for v in ref:
        v[((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
          ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000))] = 0
    load = loader(prev,c)
    xy = [counts.stats.profile(load(k.split(".")[0])[take],np.zeros(len(take),bool)) for k in (a,b)]
    first = observation(lib,p,g,ref,*xy)
    rest = tuple(v.copy() for v in ref)
    for v in rest:
        v[first.idx] = 0
    second = observation(lib,p,g,rest,*xy)
    full = observation(lib,p,g,rest,*xy,gap=0.)
    check(not np.intersect1d(first.idx,full.idx).size and np.isin(second.idx,full.idx).all(),"Marker split")
    original, = [r for r in rows(dest/case/"scans.tsv") if r["arm"]=="reads"]
    regions = [(case,c,*(INNER if c==19 else (lo,hi)))]
    regions.extend((r["folder"],int(r["chrom"]),float(r["start"]),float(r["end"]))
                   for r in rows(dest/"additional.tsv") if r["case"]==case)
    for label,ch,u,v in regions:
        for branch,obs in (("primary",first),("second",second),("all_unused",full)):
            i = obs.idx
            inside = (p.chrom[i]==ch)&(p.cm[i]>=u)&(p.cm[i]<v)
            for tag,side in (("all",inside),("left",inside&(p.cm[i]<(u+v)/2)),("right",inside&(p.cm[i]>=(u+v)/2))):
                for tv in (0,1):
                    mask = side&p.tv[i] if tv else side
                    n = int(mask.sum())
                    ll = round(float(obs.loglr[mask].sum()),6)
                    if branch=="primary" and label==case and not tv and tag=="all":
                        check((n,ll)==(int(original["target_sites"]),float(original["target_ll"])),case)
                    yield dict(interval=label,selection=branch,part=tag,tv=tv,sites=n,ll=ll)


def common(old,prev):
    family,refs,_ = panels()
    pool = [k for k in refs if family[k]!=family[BABY]]
    with np.load(WORK/"template.npz") as z:
        t = SimpleNamespace(**dict(z))
    p = counts.mapping()
    ix = p.take[t.index]
    one = counts.archive_calls(old)[1]
    data = np.array([one(k)[t.index] for k in pool])
    q = .01+.98*((data==t.first).sum(0)+10*t.freq)/((data<2).sum(0)+10)
    calls = one(BABY)[t.index]
    n = counts.stats.profile(loader(prev,19)("I14844")[ix],np.zeros(len(ix),bool))
    valid = (n.depth>0)&(calls<2)
    rates = np.where(t.first,n.a,n.b)/np.maximum(1,n.depth)
    for name,value in (("archive",calls==t.first),("reads",rates)):
        yield evaluate(t,valid,value,q,valid,"same_positions",BABY,name,len(pool))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("previous",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    p,take = base_grid()
    g = grid(p)
    with TemporaryDirectory(dir=WORK) as d:
        lib = engine(d)
        save(args.out/"reserved.tsv",(r for k in CASES for r in
             rescore(k,args.historical,args.previous,p,take,g,lib,args.out)))
    save(args.out/"same_positions.tsv",common(args.historical,args.previous))
