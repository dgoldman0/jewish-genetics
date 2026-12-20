"""Post-registration diagnostics for the two fixed intervals."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from prepare import FOCAL, LATER, OUT, WORK, bindings, check, rows, save
from compare import chromosome, depth_table, engine, infer, later_refs, materials, observation, off_panel
from pedigree_model import profiles

RUNS = 2048


def tiled(c, p, positions, a, b):
    anchor = FOCAL[c][2]
    first = int(np.ceil((p.cm.min()-anchor)/12))
    end = int(np.floor((p.cm.max()-anchor)/12))
    n = end-first
    sums = np.zeros((3,n))
    omit = np.zeros(len(a),bool)
    omit[positions-1] = True
    for start in range(0,len(a),500000):
        x,y = a[start:start+500000], b[start:start+500000]
        pos = np.flatnonzero(x.any(1)&y.any(1)&~omit[start:start+len(x)])
        bins = np.floor((np.interp(start+pos+1,p.bp,p.cm)-anchor)/12).astype(int)-first
        valid = (bins>=0)&(bins<n)
        if not valid.any():
            continue
        pos,bins = pos[valid],bins[valid]
        x,y = x[pos].astype(float),y[pos].astype(float)
        u,v = x.sum(1),y.sum(1)
        same = (x*y).sum(1)/(u*v)
        # A/G and C/T form the two classes.
        r,s = (x[:,0]+x[:,2])/u,(y[:,0]+y[:,2])/v
        tv = r*(1-s)+s*(1-r)
        for j,values in enumerate((np.ones_like(u),1-same,tv)):
            sums[j] += np.bincount(bins,weights=values,minlength=n)
    for k,(sites,all_diff,tv_diff) in zip(range(first,end),sums.T,strict=True):
        check(sites>0, "Uncovered interval")
        yield dict(chrom=c,offset=k,start_cm=anchor+12*k,end_cm=anchor+12*(k+1),sites=int(sites),
                   between=round(all_diff,9),between_tv=round(tv_diff,9),
                   per_million=round(1e6*all_diff/sites,3),tv_per_million=round(1e6*tv_diff/sites,3))


def centered(c, p, tv, data, x, y):
    lo = FOCAL[c][2]
    valid = (x.depth>0)&(y.depth>0)
    a,b = x.a/np.maximum(x.depth,1),y.a/np.maximum(y.depth,1)
    means = []
    for names in ("erfurt","croatia"):
        left,right = data[names]
        valid &= (left+right>=5)
        means.append(left/np.maximum(left+right,1))
    u,v = means
    def difference(i,j):
        return i*(1-j)+(1-i)*j
    methods = dict(focal=difference(a,b),erfurt_sub=difference(u,b),croatia_sub=difference(a,v),
                   reference=difference(u,v),excess=(a-u)*(b-v))
    masks = {"outside":(p.cm<lo-12)|(p.cm>=lo+24),"left":(p.cm>=lo-12)&(p.cm<lo),
             "first":(p.cm>=lo)&(p.cm<lo+6),"second":(p.cm>=lo+6)&(p.cm<lo+12),
             "core":(p.cm>=lo)&(p.cm<lo+12),"right":(p.cm>=lo+12)&(p.cm<lo+24)}
    for region,m in masks.items():
        for arm,mask in (("all",m&valid),("tv",m&valid&tv)):
            check(mask.any(), "No jointly measured positions")
            yield dict(chrom=c,region=region,arm=arm,sites=int(mask.sum()),
                       **{k:round(float(v[mask].mean()),9) for k,v in methods.items()})


def simulate(c, lib, g, obs, cm, group, arm, state, lo, hi, later):
    start = g.edges[c-1]+int(lo*2)-g.first[c-1]
    width = int((hi-lo)*2)
    sub = (cm[obs.idx]>=lo)&(cm[obs.idx]<hi)
    block = slice(start,start+width)
    cropped = SimpleNamespace(a=obs.a[sub],b=obs.b[sub],dx=obs.dx[sub],dy=obs.dy[sub],
                              matrix=obs.matrix[:,:,:,sub],single=False,bins=obs.bins[sub]-start,
                              counts=obs.counts[block])
    check(np.array_equal(cropped.counts,np.bincount(cropped.bins,minlength=width)), "Half-centimorgan bins")
    seed = 20261219+100000*later+1000*c+100*(group=="mixed")+10*(arm=="tv")+state
    scores = profiles(cropped,state,.01,seed,size=RUNS)
    observed = float(obs.loglr[sub].sum())
    sums = scores[:,cropped.counts>0].sum(1,dtype=float)
    track = obs.score.copy()
    lengths = []
    for trial in scores:
        track[block] = trial
        path,_ = infer(lib,g,track)
        lengths.append(int(path[block].sum()))
    lengths = np.asarray(lengths)
    return dict(chrom=c,group=group,arm=arm,inserted=state,seed=seed,runs=RUNS,sites=int(sub.sum()),
                empty_bins=int((cropped.counts==0).sum()),any=int((lengths>0).sum()),
                at_least_half=int((2*lengths>=width).sum()),full=int((lengths==width).sum()),
                observed=round(observed,6),at_or_below=int((sums<=observed).sum()),
                **{label:round(float(np.quantile(sums,q)),6)
                   for label,q in (("q025",.025),("median",.5),("q975",.975))})


def fragment(p, positions, raw):
    prior = {(r["group"],r["region"]):r for r in rows(OUT/"anatolia_outside.tsv") if r["chrom"]=="10"}
    for r in off_panel(10,p,positions,*raw,138.,149.5,"anatolia"):
        if r["region"]!="core":
            continue
        t = prior[r["group"],"core"]
        yield {**r,"region":"fragment"}
        other = dict(r,region="remainder",sites=int(t["sites"])-r["sites"])
        for k in ("between","between_tv","within","within_tv"):
            if r[k]!="NA":
                other[k] = round(float(t[k])-r[k],9)
        yield other
        yield prior[r["group"],"outside"]


def run(old, full, later):
    bindings()
    pilot,archive,g,ids,matrix = materials(old,full)
    g.original = g.bins
    ref = rows(OUT/"references.tsv")
    cro = [r["id"] for r in ref if r["group"]=="croatia"]
    mixed = [r["id"] for r in ref if r["group"]=="mixed"]
    erf = [k for k in mixed if k not in cro]
    check((len(cro),len(mixed),len(erf))==(43,44,22), "Reference counts")
    tiles,controls,sim = [],[],[]
    with TemporaryDirectory(dir=WORK) as d:
        lib = engine(d)
        targets = LATER if later else {c:(a,b,lo,lo+12) for c,(a,b,lo) in FOCAL.items()}
        for c,(a,b,lo,hi) in targets.items():
            p,fixed,positions,tv,allele = chromosome(c,pilot,archive,g,ids,matrix)
            raw,samples,_ = zip(*(depth_table(k,p,fixed,allele(k)) for k in (a,b)),strict=True)
            if not later:
                tiles.extend(tiled(c,p,positions,*raw))
            elif c==10:
                save(OUT/"fragment.tsv",fragment(p,positions,raw))
            model = SimpleNamespace(chrom=p.chrom[fixed],cm=p.cm[fixed],tv=tv[fixed])
            pair = [SimpleNamespace(a=s.a[fixed],depth=s.depth[fixed]) for s in samples]
            freq = {}
            pools = later_refs(a,b) if later else {"croatia":cro,"mixed":mixed,"erfurt":erf}
            for group,names in pools.items():
                data = np.stack([allele(k) for k in names])
                freq[group] = tuple((data==i).sum(0,dtype=np.int16) for i in (1,0))
                if group=="erfurt":
                    continue
                for arm in ("reads","tv"):
                    obs = observation(lib,model,g,freq[group],*pair,tv=arm=="tv")
                    sim.extend(simulate(c,lib,g,obs,model.cm,group,arm,state,lo,hi,later) for state in (0,1))
            if not later:
                controls.extend(centered(c,model,model.tv,freq,*pair))
            del raw
            print("Completed controls on chromosome",c,flush=True)
    if later:
        save(OUT/"anatolia_recovery.tsv",sim)
        return
    for name,table in (("tiles",tiles),("substitutions",controls),("recovery",sim)):
        save(OUT/(name+".tsv"),table)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:]==["anatolia"])
