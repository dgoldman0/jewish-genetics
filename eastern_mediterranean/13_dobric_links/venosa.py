"""Check the candidate in the Terme di Venosa graves with direct counts and external windows."""
import sys

import h5py
import numpy as np

from register import SRC, WORK, OUT, rows, save, verify, check
from evidence import (interval_counts, readings, usable, likelihood, posterior, draw, fmt, stats, inputs)
from panel import build
from choices import evaluate

sys.path.append(str(SRC/"ten"))
from differences import rates, totals, compare, controls

REGIONS = dict(right=(52.75,54.25),q3=(52.75,53.5),q4=(53.5,54.25))
FILE = WORK/"VEN015_18.npz"


def direct(h,groups,grid,dest):
    t = groups["extra"]
    m = h.selected
    dose = np.full(len(h.bp),3)
    dose[t.ix] = t.g[t.ids.index("VEN015.AG")]
    v = interval_counts(h.bp,h.ref,h.alt,FILE,18)
    evaluate(h,groups,v,dest)
    ok = usable(v[:,0])
    clear = m&ok
    observed,conflicts = [],[]
    simq = None
    for j,arm in enumerate(("primary","strict")):
        a = v[:,j]
        raw = h.obs[:,:,j]
        base = h.strict if j else m
        allsites = base&usable(a)
        gt = readings(a)
        same = (a[:,:2].min(1)==0)&(a[:,:2].sum(1)>=3)&usable(a)&((dose==0)|(dose==2))
        wrong = same & ((a[:,1]>0)!=(dose==2))
        check(same.sum()>80 and wrong.sum()<=same.sum()*.03,"Venosa orientation")
        pred = h.sure[j]
        dg = readings(raw[2])
        hard = (pred>=0)&(dg>=0)&(dg!=2*(1-pred))
        q = posterior(raw[:,:,0],raw[:,:,1],h.freq)
        if j==0:
            simq = q[clear]
        score = likelihood(a[:,0],a[:,1],h.freq,q)
        for k in np.where(hard&allsites)[0]:
            conflicts.append(dict(arm=arm,bp=h.bp[k],cm=fmt(h.cm[k]),tv=int(h.tv[k]),
                                  ref=h.ref[k],alt=h.alt[k],predicted=int(pred[k]),n_ref=a[k,0],n_alt=a[k,1],
                                  venosa=int(gt[k]),contrary=int(gt[k]==2*(1-pred[k])),
                                  imputed=int(dose[k]) if dose[k]<3 else "NA"))
        for key,(lo,hi) in REGIONS.items():
            sel = allsites&(h.cm>=lo)&(h.cm<hi)
            for label,u in (("all",sel),("outside",sel&~h.panel&~np.isin(h.bp,grid)),("grid",sel&(dose<3))):
                resolved = u&hard&(gt>=0)
                observed.append(dict(arm=arm,region=key,subset=label,n=int(u.sum()),reads=int(a[u,:2].sum()),
                                     tv_n=int((u&h.tv).sum()),score=fmt(score[u].sum()),tv=fmt(score[u&h.tv].sum()),
                                     hard=int((u&hard).sum()),resolved=int(resolved.sum()),
                                     conflicts=int((resolved&(gt==2*(1-pred))).sum()),
                                     orientation=int(same.sum()),wrong=int(wrong.sum())))
    save(dest/"venosa_reads.tsv",observed)
    save(dest/"venosa_sites.tsv",conflicts)
    depth = v[clear,0,:2].sum(1)
    p = h.freq[clear]
    rng = np.random.default_rng(1813015)
    trials = []
    for _ in range(32):
        a,b = draw(rng,h.haps[:,clear],128,2)
        alt = rng.binomial(depth,.01+.49*(a+b))
        trials.append(likelihood(depth-alt,alt,p,simq))
    scores = np.vstack(trials)
    groups = {name:scores[:,(h.cm[clear]>=lo)&(h.cm[clear]<hi)].sum(1) for name,(lo,hi) in REGIONS.items()}
    save(dest/"venosa_trials.tsv",(dict(trial=i,**{k:fmt(v[i]) for k,v in groups.items()}) for i in range(len(scores))))
    save(dest/"venosa_control.tsv",[dict(region=r["region"],**stats(groups[r["region"]],float(r["score"])))
                                    for r in observed if r["arm"]=="primary" and r["subset"]=="all"])


def outside(paths,grid,dest):
    with np.load(paths["map.npz"]) as m:
        t = m["take"]
        sel = t[m["chrom"][t]==18]
        axis,cm = m["bp"][sel],m["cm"][sel]
        excluded = np.union1d(grid,m["bp"][m["chrom"]==18])
    result,windows = [],[]
    with np.load(FILE) as f:
        bp,counts = f["pos"]+1,f["bases"]
    for person,k in (("I26709","dob18"),("I14820","I14820_18"),("I14844","I14844_18")):
        with np.load(paths[k]) as f:
            pos,i,j = np.intersect1d(bp,f["pos"]+1,assume_unique=True,return_indices=True)
            good = (pos>=axis[0])&(pos<=axis[-1])&~np.isin(pos,excluded)
            x,y = counts[i[good]],f["bases"][j[good]]
        pos = pos[good]
        coord = np.interp(pos,axis,cm)
        ix = np.searchsorted(excluded,pos)
        check((ix>0).all() and (ix<len(excluded)).all(),"Inside map")
        dist = np.minimum(excluded[ix]-pos,pos-excluded[ix-1])
        for j,arm in enumerate(("primary","strict","separate")):
            u = (x[:,j].sum(1)>=2)&(y[:,j].sum(1)>=2)
            profile = rates(x[u,j],y[u,j],dist[u])
            z = coord[u]
            bg = totals(profile,(z<38.5)|(z>=70))
            def measure(lo,hi,region,control=False):
                seg = totals(profile,slice(*np.searchsorted(z,[lo,hi])))
                fields = dict(partner=person,arm=arm,region=region,lo=lo,hi=hi)
                for row in compare(seg,bg-seg if control else bg,fields):
                    yield {k.replace("woman","venosa").replace("infant","partner_rate"):v for k,v in row.items()}
            for label,(lo,hi) in REGIONS.items():
                compare_to = []
                for start,stop in controls(lo,hi,(cm[0],cm[-1])):
                    for r in measure(start,stop,label,True):
                        compare_to.append({k:r[k] for k in ("partner","arm","region","lo","hi","kind","matched","delta")})
                windows.extend(compare_to)
                for r in measure(lo,hi,label):
                    bgset = [v for v in compare_to if v["kind"]==r["kind"] and v["matched"]>=1000]
                    rank = sum(float(v["delta"])<=float(r["delta"]) for v in bgset)
                    result.append(dict(**r,controls=len(bgset),as_close=rank))
        print("Outside both marker sets",person,len(pos),flush=True)
        del x,y
    save(dest/"venosa_pairs.tsv",result)
    save(dest/"venosa_background.tsv",windows)


def run(paths,dest):
    verify(FILE,rows(OUT/"VEN015_counts.tsv")[0])
    with h5py.File(paths["grid_18"]) as f:
        grid = f["variants/POS"][:]
    h,groups,_ = build(paths,dest)
    direct(h,groups,grid,dest)
    outside(paths,grid,dest)


if __name__=="__main__":
    run(*inputs(medieval=False))
