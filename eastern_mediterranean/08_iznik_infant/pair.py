"""Reconstruct and calibrate a single comparison on the fixed marker and reference panels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from prepare import INNER, OUT, PRIOR, WORK, check, rows, save, setup
from study import CASES, panel, loader

setup()
import fixed
import model
import checks
from fixed import counts
from model import base_grid, engine, grid, observation, record, frequencies, second_copy
from pedigree import experiments, summarize, features, vector, distances, tail, CONDITIONS, RUNS
from pedigree_checks import matched_controls

LABELS = {"Erfurt_first":"parent","Erfurt_second":"parent","Hesi_sisters":"siblings",
          "Hvar":"degree2or3","Hvar_second_degree":"degree2or3"}


def intervals(case,load,full,dest):
    """Set parameters of the frozen two-person functions once per process."""
    a,b,c,lo,hi = CASES[case]
    ids = tuple(k.split(".")[0] for k in (a,b))
    for module in (fixed,checks):
        module.IDS, module.load = ids,load
        module.C, module.LO, module.HI = c,lo,hi
    fixed.MID = (lo+hi)/2
    fixed.CUTS = [2*lo-hi,lo,fixed.MID,hi,2*hi-lo]
    model.C,model.LO,model.HI = c,lo,hi
    p = counts.mapping()
    save(dest/"markers.tsv",fixed.markers(p))
    checks.conflicts(dest)
    key = dict(zip(("both","I13870_depth2","I14820_depth2"),("both",*(k+"_depth2" for k in ids)),strict=True))
    save(dest/"off_panel.tsv",(dict(r,group=key[r["group"]]) for r in fixed.exterior(p,full)))


def reference(case,old,p,g,lib,pool,dest):
    a,b,*_ = CASES[case]
    refs,family,background,controls = panel(case)
    names,one = counts.archive_calls(old)
    check(names==list(family),"Original roster")
    mask = (((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
            ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000)))
    data = {}
    for k in {a,b}.union(*refs.values(),*(r[:2] for r in controls)):
        data[k] = one(k)
        data[k][mask] = 2
    freq = {k:frequencies(data,v) for k,v in refs.items()}
    save(dest/"references.tsv",(dict(kind=k,id=i,family=family[i]) for k in refs for i in refs[k]))

    def measure(task):
        x,y,label = task
        omit = {family[x],family[y]}
        keep = [i for i in refs["mixed"] if family[i] not in omit]
        if label=="background":
            check(len(keep)==len(refs["mixed"])-2,"Background families")
            ref = tuple(v-(data[x]==i)-(data[y]==i) for v,i in zip(freq["mixed"],(1,0),strict=True))
        else:
            ref = frequencies(data,keep)
        obs = observation(lib,p,g,ref,data[x],data[y])
        path,_,s = record(lib,g,obs)
        r = dict(id1=x,id2=y,group=label,refs=len(keep),**s)
        return r,obs.score,path,obs if label in LABELS else None
    results = list(pool.map(measure,[(x,y,"background") for x,y in background]+controls))
    local = [r[0] for r in results]
    save(dest/"single.tsv",local)
    bg = results[:len(background)]
    targets = [(dict(r,group=LABELS[r["group"]]),obs) for r,_,_,obs in results if obs is not None]
    check(len(targets)==5,"Documented families")
    return freq,(data[a],data[b]),local,np.stack([v[1] for v in bg]),np.stack([v[2] for v in bg]),targets


def scan(case,load,lib,p,g,take,freq,focal,dest):
    a,b,c,lo,hi = CASES[case]
    x,y = (counts.stats.profile(load(k.split(".")[0])[take],np.zeros(len(take),bool)) for k in (a,b))
    def read(ref="mixed",**kwargs):
        return observation(lib,p,g,freq[ref],x,y,**kwargs)
    main,tv = read(),read(tv=True)
    single = observation(lib,p,g,freq["mixed"],*focal)
    arms = {"reads":main,"tv":tv,"cost8":main,"cost12":main,"sparse":read(gap=.04),
            "two_copy":second_copy(main,(x,y)),"single":single,
            "single_tv":observation(lib,p,g,freq["mixed"],*focal,tv=True)}
    for ref in ("regional","four"):
        arms[ref] = read(ref)
        arms[ref+"_tv"] = read(ref,tv=True)
        arms["single_"+ref] = observation(lib,p,g,freq[ref],*focal)
    original = {r["arm"]:r for f in ("east_short","east_short_checks")
                for r in rows(PRIOR/(f+".tsv")) if (r["id1"],r["id2"])==(a,b)}
    check(len(original)=={"grave5":1,"erfurt_young":1,"zeytinliada":0,"grave7":3}[case],"Archived calls")
    called = (x.g>=0)&(y.g>=0)
    opposite = abs(x.g-y.g)==2
    left,right = INNER if c==19 else (lo,hi)
    mid = (left+right)/2
    result,tracts = [],[]
    for arm,obs in arms.items():
        cost = {"cost8":8,"cost12":12}.get(arm,10)
        _,parts,s = record(lib,g,obs,cost)
        key = {"single":"mixed","single_tv":"tv","single_regional":"regional"}.get(arm)
        if key in original:
            check(all(str(v)==original[key][k] for k,v in s.items()),(arm,s,original[key]))
        for ch,start,end,i,j in parts:
            keep = called & (g.bins>=i)&(g.bins<j)
            tracts.append(dict(arm=arm,chrom=ch,start=start,end=end,cm=end-start,sites=int(keep.sum()),
                               conflicts=int((keep&opposite).sum()),tv_sites=int((keep&p.tv).sum()),
                               tv_conflicts=int((keep&p.tv&opposite).sum())))
        def overlap(u,v):
            return round(float(sum(max(0,min(v,t)-max(u,s0)) for ch,s0,t,_,_ in parts if ch==c)),6)
        r = dict(arm=arm,cost=cost,**s,overlap_cm=overlap(left,right),
                 erfurt_overlap_cm=overlap(51.5,76.5) if c==19 else "NA")
        cm = p.cm[obs.idx]
        for name,u,v in (("grid",lo,hi),("target",left,right),("first",left,mid),("second",mid,right)):
            keep = (p.chrom[obs.idx]==c)&(cm>=u)&(cm<v)
            r[name+"_sites"] = int(keep.sum())
            r[name+"_ll"] = round(float(obs.loglr[keep].sum()),6)
        result.append(r)
    save(dest/"scans.tsv",result)
    save(dest/"tracts.tsv",tracts,"arm chrom start end cm sites conflicts tv_sites tv_conflicts".split())
    print(case,result[0],flush=True)
    tests = []
    for j,k in enumerate(freq,1):
        for arm in ("reads","tv"):
            obs = read(k,tv=arm=="tv")
            tests.extend(model.power(lib,g,obs,k,arm,j*100+1000*list(CASES).index(case)))
    save(dest/"power.tsv",tests)
    return result,(main,tv,single)


def run(case,old,previous,full,dest,workers):
    load = loader(previous,CASES[case][2])
    intervals(case,load,full,dest)
    p,take = base_grid()
    g = grid(p)
    with TemporaryDirectory(dir=WORK) as folder, ThreadPoolExecutor(max_workers=workers) as pool:
        lib = engine(folder)
        freq,focal,local,bg,proxy,targets = reference(case,old,p,g,lib,pool,dest)
        scans,obs = scan(case,load,lib,p,g,take,freq,focal,dest)
        tables = dict(scans=scans,local=local)
        trials,tables["transmission"],tables["banks"] = experiments(pool,lib,g,obs,bg,proxy,monotonic())
        summarize(pool,tables,trials)
        matched_controls(pool,lib,g,targets,bg,proxy,tables,(features,vector,distances,tail))
        for k in ("transmission","banks","fits","confusion","controls","matched"):
            save(dest/(k+".tsv"),tables[k])
        save(dest/"recovery.tsv",(dict(model=m,arm=arm,runs=RUNS,zero=int((t[:,i,0]==0).sum()),
             at_least_12=int((t[:,i,1]>0).sum()),multiple_12=int((t[:,i,2]>1).sum()))
             for m,t in trials.items() for i,arm in enumerate(CONDITIONS)))
        print(case,"compatible",[r["model"] for r in tables["fits"] if r["arm"]=="reads" and r["compatible"]])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case",choices=CASES)
    ap.add_argument("historical",type=Path)
    ap.add_argument("previous",type=Path)
    ap.add_argument("full_snp",type=Path)
    ap.add_argument("--workers",type=int,default=4,choices=range(1,5))
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    run(args.case,args.historical,args.previous,args.full_snp,args.out/args.case,args.workers)
