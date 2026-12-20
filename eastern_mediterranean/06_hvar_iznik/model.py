"""Reconstruct genome-wide sharing and fit the fixed simulation panel."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np

from prepare import IDS, PAIR, C, LO, HI, PRIOR, OUT, WORK, check, rows, save
from fixed import load, counts, MID
from pedigree_model import engine, grid, observation, infer, segments, profiles, CONDITIONS, RUNS
from pedigree_scan import frequencies
from pedigree_checks import second_copy
from pedigree import experiments, summarize


def base_grid():
    full = counts.mapping()
    return SimpleNamespace(**{k:getattr(full,k)[full.take] for k in ("chrom","cm","bp","tv")}), full.take


def record(lib, g, obs, cost=10):
    path, summary = infer(lib,g,obs.score,cost)
    parts = list(segments(g,path))
    intervals = ",".join(f"{c}:{a}:{b}" for c,a,b,_,_ in parts) or "none"
    return path, parts, dict(sites=len(obs.idx),bins=int((obs.counts>0).sum()),**summary,intervals=intervals)


def prepare_panel(old, lib, p, g, workers, dest):
    names, one = counts.archive_calls(old)
    family = {r["id"]:r["family"] for r in rows(PRIOR/"families.tsv")}
    check(names==list(family),"Archive order")
    members = rows(PRIOR/"references.tsv")
    refs = {kind:[r["id"] for r in members if r["pool"]==kind] for kind in ("mixed","Balkans","Anatolia")}
    refs["restricted"] = [i for i in refs["mixed"] if i not in {"I34299.TW","I19561.AG"}]
    controls = [(r["id1"],r["id2"],r["control"]) for r in rows(PRIOR/"controls.tsv") if r["group"]=="original"]
    controls.append(("I33810.TW","I33886.TW","Hvar_second_degree"))
    data = {}
    mask = (((p.chrom==6)&(p.bp>=25000000)&(p.bp<=35000000)) |
            ((p.chrom==8)&(p.bp>=7000000)&(p.bp<=13000000)))
    for name in set(PAIR).union(*refs.values(), *(v[:2] for v in controls)):
        data[name] = one(name)
        data[name][mask] = 2
    def eligible(pool, pair):
        ban = {family[k] for k in pair}
        return [k for k in refs[pool] if family[k] not in ban]
    focal = {pool:eligible(pool,PAIR) for pool in refs}
    check([len(v) for v in focal.values()]==[44,44,44,43],"Panel counts")
    freq = {k:frequencies(data,v) for k,v in focal.items()}
    mixed = focal["mixed"]
    check(len({family[k] for k in mixed})==44,"Reference families")
    bal,ana = ([r["id"] for r in members if r["id"] in mixed and r["pool"]=="mixed" and r["region"]==region]
               for region in ("Balkans","Anatolia"))
    check(len(bal)==len(ana)==22,"Reference regions")
    def evaluate(task):
        a,b,group = task
        keep = eligible("mixed",(a,b))
        if group=="background":
            ref = tuple(v-(data[a]==i)-(data[b]==i) for v,i in zip(freq["mixed"],(1,0),strict=True))
        else:
            ref = frequencies(data,keep)
        obs = observation(lib,p,g,ref,data[a],data[b])
        path,_,s = record(lib,g,obs)
        return dict(id1=a,id2=b,group=group,refs=len(keep),**s), obs.score, path
    tasks = [(a,b,"background") for a,b in product(bal,ana)] + controls
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(evaluate,tasks))
    local = [r[0] for r in results]
    save(dest/"single.tsv",local)
    bg = [r for r in results if r[0]["group"]=="background"]
    print("Background paths",len(bg),"nonzero",sum(v[0]["total8"]>0 for v in bg),flush=True)
    return freq, [data[k] for k in PAIR], local, np.stack([r[1] for r in bg]),np.stack([r[2] for r in bg])


def power(lib,g,obs,group,arm,offset):
    start = g.edges[C-1]+int(LO*2)-g.first[C-1]
    width = int((HI-LO)*2)
    inside = (obs.bins>=start)&(obs.bins<start+width)
    block = slice(start,start+width)
    cropped = SimpleNamespace(a=obs.a[inside],b=obs.b[inside],dx=obs.dx[inside],dy=obs.dy[inside],
                              matrix=obs.matrix[:,:,:,inside],single=False,bins=obs.bins[inside]-start,
                              counts=obs.counts[block])
    check(np.array_equal(cropped.counts,np.bincount(cropped.bins,minlength=width)), "Marker bins")
    observed = float(obs.loglr[inside].sum())
    for state in (0,1):
        seed = 20261219+1000*C+offset+10*(arm=="tv")+state
        scores = profiles(cropped,state,.01,seed,size=2048)
        sums = scores[:,cropped.counts>0].sum(1,dtype=float)
        track = obs.score.copy()
        lengths = []
        for trial in scores:
            track[block] = trial
            path,_ = infer(lib,g,track)
            lengths.append(int(path[block].sum()))
        n = np.asarray(lengths)
        yield dict(group=group,arm=arm,inserted=state,seed=seed,runs=len(n),sites=int(inside.sum()),
                   empty_bins=int((cropped.counts==0).sum()),any=int((n>0).sum()),
                   at_least_half=int((2*n>=width).sum()),at_least_8=int((n>=16).sum()),
                   full=int((n==width).sum()),observed=round(observed,6),
                   at_or_below=int((sums<=observed).sum()),q025=round(float(np.quantile(sums,.025)),6),
                   median=round(float(np.median(sums)),6),q975=round(float(np.quantile(sums,.975)),6))


def scan(lib,p,g,take,freq,focal,dest):
    matrices = [load(i)[take] for i in IDS]
    def profile(m):
        return counts.stats.profile(m,np.zeros(len(take),bool))
    x,y = map(profile,matrices)
    def read(arm="mixed", **options):
        return observation(lib,p,g,freq[arm],x,y,**options)
    main,tv = read(),read(tv=True)
    single = observation(lib,p,g,freq["mixed"],*focal)
    arms = {"reads":main,"tv":tv,"cost8":main,"cost12":main,"sparse":read(gap=.04),
            "two_copy":second_copy(main,(x,y)), "single":single,
            "single_tv":observation(lib,p,g,freq["mixed"],*focal,tv=True)}
    for pool in ("Balkans","Anatolia","restricted"):
        arms[pool] = read(pool)
        arms["single_"+pool] = observation(lib,p,g,freq[pool],*focal)
    for i,name in enumerate(("S33811","S35031")):
        arms[name] = observation(lib,p,g,freq["mixed"],profile(matrices[0][:,i:i+1,:]),y)
    controls = {r["arm"]:r for r in rows(PRIOR/"short.tsv") if (r["id1"],r["id2"])==PAIR}
    scans, tracts = [], []
    called = (x.g>=0)&(y.g>=0)
    opposite = abs(x.g-y.g)==2
    for arm,obs in arms.items():
        cost = {"cost8":8,"cost12":12}.get(arm,10)
        path,parts,s = record(lib,g,obs,cost)
        if arm in ("single","single_tv","single_Balkans","single_Anatolia"):
            expected = controls["mixed" if arm=="single" else arm.split("_")[1]]
            check(all(str(v)==expected[k] for k,v in s.items()), (arm,s,expected))
        overlap = 0.
        for c,lo,hi,a,b in parts:
            valid = called & (g.bins>=a)&(g.bins<b)
            if c==C:
                overlap += max(0,min(hi,HI)-max(lo,LO))
            tracts.append(dict(arm=arm,chrom=c,start=lo,end=hi,cm=hi-lo,sites=int(valid.sum()),
                               conflicts=int((valid&opposite).sum()),tv_sites=int((valid&p.tv).sum()),
                               tv_conflicts=int((valid&p.tv&opposite).sum())))
        row = dict(arm=arm,cost=cost,**s,overlap_cm=overlap)
        cm = p.cm[obs.idx]
        for name,a,b in (("first",LO,MID),("second",MID,HI),("core",LO,HI)):
            valid = (p.chrom[obs.idx]==C)&(cm>=a)&(cm<b)
            row[name+"_sites"] = int(valid.sum())
            row[name+"_loglr"] = round(float(obs.loglr[valid].sum()),6)
        scans.append(row)
    save(dest/"scans.tsv",scans)
    save(dest/"tracts.tsv",tracts,"arm chrom start end cm sites conflicts tv_sites tv_conflicts".split())
    print("Read reconstruction",scans[0],flush=True)
    tests = []
    for j,pool in enumerate(("mixed","Balkans","Anatolia"),1):
        for arm in ("reads","tv"):
            o = read(pool,tv=arm=="tv")
            tests.extend(power(lib,g,o,pool,arm,j*100))
    save(dest/"power.tsv",tests)
    return scans,(main,tv,single)


def run(old, workers, dest):
    p,take = base_grid()
    g = grid(p)
    with TemporaryDirectory(dir=WORK) as folder:
        lib = engine(folder)
        freq,focal,local,bg,proxy = prepare_panel(old,lib,p,g,workers,dest)
        scans, obs = scan(lib,p,g,take,freq,focal,dest)
        tables = dict(scans=scans,local=local)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            trials,tables["transmission"],tables["banks"] = experiments(pool,lib,g,obs,bg,proxy,monotonic())
            summarize(pool,tables,trials)
        for k in ("transmission","banks","fits","confusion","controls"):
            save(dest/(k+".tsv"),tables[k])
        save(dest/"recovery.tsv",(dict(model=m,arm=arm,runs=RUNS,
             zero=int((t[:,i,0]==0).sum()),at_least_12=int((t[:,i,1]>0).sum()),
             multiple_12=int((t[:,i,2]>1).sum()))
             for m,t in trials.items() for i,arm in enumerate(CONDITIONS)))
        print("Compatible", [r["model"] for r in tables["fits"] if r["arm"]=="reads" and r["compatible"]])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical",type=Path)
    ap.add_argument("--workers",type=int,default=4,choices=range(1,7))
    ap.add_argument("--out",type=Path,default=OUT)
    args = ap.parse_args()
    run(args.historical,args.workers,args.out)
