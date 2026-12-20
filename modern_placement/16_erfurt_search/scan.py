"""Whole-genome and local tests. Scan without looking up the original hit boundaries."""
import time
import numpy as np
from scores import (grouped, score, local_rules, genomic_rules, details, window_indices,
                    fmt, role, implant)
from stage import GRAVE, MODES, require, save

SIDES = ("father","mother")
DRAWS = 199


def controls(u,chrom,z,passed,rng):
    """One set of paired maximal statistics per stratum, excluding family and control."""
    idx = np.array([i for i,p in enumerate(u.names) if role(p)=="search"])
    n = len(idx)
    require(n>=2, ("exchange",u.group))
    local = np.where(passed,z[:,:,0],-np.inf)[:,:,idx,:]
    # Only qualifying left halves can produce a joint pass.
    side,left,w = np.where(np.isfinite(local[0]))
    baseline = local[0,side,left,w]
    genomes = chrom[:,:,idx,:]
    cols = np.arange(22)
    candidate = np.arange(n)
    out = []
    for k in range(DRAWS+1):
        if k:
            order = np.argsort(rng.random((n,22)),axis=0)
            # A random cycle has no fixed points and preserves the right-half roster.
            cycle = rng.permutation(n)
            perm = np.empty(n,int)
            perm[cycle] = np.roll(cycle,1)
            background = genomes[:,:,order,cols].sum(-1)
        else:
            perm = candidate
            background = genomes.sum(-1)
        pair = np.minimum(baseline,local[1,side,perm[left],w])
        _,s = genomic_rules(background)
        good = np.isfinite(pair)
        joint = len(np.unique(left[good]*len(u.win)+w[good]))
        out.append([np.max(s),np.max(pair,initial=0.),joint,int(good.sum())])
    return np.array(out)


def genome(u,chrom):
    total = chrom.sum(-1)
    z,s = genomic_rules(total)
    _,omit = genomic_rules(total[...,None]-chrom)
    out = []
    for j,p in enumerate(u.names):
        d = details(u,j,genome=True)
        for side,label in enumerate(SIDES):
            agree = (1 if side==0 else -1)
            out.append(dict(mode=u.mode,id=p,role=role(p),group=u.group,side=label,
                            peers=int(u.ref.sum()-u.ref[j]),n=int(total[0,0,j]),
                            tv=int(total[1,0,j]),z=fmt(z[side,0,j]),ztv=fmt(z[side,1,j]),
                            score=fmt(s[side,j]),min_omit=fmt(omit[side,j].min()),
                            direction_n=d["n"],direction_tv=d["tv_n"],excess=d["excess"],
                            tv_excess=d["tv_excess"],agrees=int(min(float(d[k])*agree for k in
                            ("excess","tv_excess"))>1.e-8 and d["n"]>=30 and d["tv_n"]>=6)))
    return out


def windows(x,u,halves,z,ok,passing,records):
    good = ok.all(0)
    hits = passing.all(0)
    # Both halves must be positive on transversions to enter the local competition.
    scores = np.where(good,z[:,:,0].min(0),-np.inf)
    for j,p in enumerate(u.names):
        for side,label in enumerate(SIDES):
            best = int(np.argmax(scores[side,j]))
            n = int(good[side,j].sum())
            base = dict(mode=u.mode,id=p,role=role(p),side=label,group=u.group)
            records["opportunities"].append(dict(**base,evaluable=n,
                passing=int(hits[side,j].sum()),best=x.windows[best]["window"] if n else "NA",
                score=fmt(scores[side,j,best])))
            for w in np.flatnonzero(hits[side,j]):
                r = x.windows[w]
                a,b,c = window_indices(u,w)
                item = dict(**base,**{k:r[k] for k in ("window","chrom","start_cm","end_cm","start_bp","end_bp")},
                            score=fmt(scores[side,j,w]))
                for half,tag in enumerate(("left","right")):
                    item.update({tag+"_n":int(halves[half,0,0,j,w]),
                                 tag+"_tv":int(halves[half,1,0,j,w]),
                                 tag+"_z":fmt(z[half,side,0,j,w]),
                                 tag+"_ztv":fmt(z[half,side,1,j,w])})
                item.update(details(u,j,a,c,b))
                records["passes"].append(item)
            if p==GRAVE:
                for w,r in enumerate(x.windows):
                    if r["chrom"]=="11":
                        records["control_grid"].append(dict(**base,window=r["window"],
                            start_cm=r["start_cm"],end_cm=r["end_cm"],eligible=int(good[side,j,w]),
                            left=fmt(z[0,side,0,j,w]),right=fmt(z[1,side,0,j,w]),
                            left_tv=fmt(z[0,side,1,j,w]),right_tv=fmt(z[1,side,1,j,w]),
                            passed=int(hits[side,j,w])))


def simulations(u,choose,rng):
    for j,p in enumerate(u.names):
        if p not in choose:
            continue
        for side,label in enumerate(SIDES):
            g = implant(u,j,side,rng)
            h,_ = score(u,np.array([j]),g[None,:])
            _,ok,passes = local_rules(h)
            passed = passes.all(0)[:,0]
            same,other = passed[side],passed[1-side]
            assigned = 0
            wrong = 0
            for w in np.flatnonzero(same|other):
                a,b,c = window_indices(u,w)
                d = details(u,j,a,c,b,custom=g[a:c])
                assigned += int(same[w] and d["direction"]==label)
                wrong += int(d["direction"]==SIDES[1-side])
            yield dict(mode=u.mode,id=p,side=label,windows=len(u.win),
                       eligible=int(ok.all(0)[side,0].sum()),found=int(same.sum()),
                       both=int((same&other).sum()),only_other=int((other&~same).sum()),
                       recovered_direction=assigned,wrong_direction=wrong)


def search(x,out,shared=False):
    records = {key:[] for key in ("genome","opportunities","passes","control_grid","simulations",
                                 "draws","background")}
    controls_rng = np.random.default_rng(14853)
    sim_rng = np.random.default_rng(14850)
    for mode in MODES:
        t = time.monotonic()
        sets = list(grouped(x,mode))
        available = [p for u in sets for p in u.names if role(p)=="search"]
        choose = set(sim_rng.choice(sorted(available),size=8,replace=False))
        bygroup = []
        for u in sets:
            pieces = [score(u,idx,shared=shared) for idx in np.array_split(np.arange(len(u.names)),
                                                           (len(u.names)+7)//8)]
            h = np.concatenate([p[0] for p in pieces],axis=3)
            chrom = np.concatenate([p[1] for p in pieces],axis=2)
            del pieces
            z,ok,passing = local_rules(h)
            records["genome"].extend(genome(u,chrom))
            windows(x,u,h,z,ok,passing,records)
            bygroup.append(controls(u,chrom,z,passing,controls_rng))
            if not shared:
                records["simulations"].extend(simulations(u,choose,sim_rng))
        draws = np.hstack([np.max(bygroup,axis=0)[:,:2],np.sum(bygroup,axis=0)[:,2:]])
        for k,(g,l,n,m) in enumerate(draws):
            records["draws"].append(dict(mode=mode,draw=k,genome_max=fmt(g),local_max=fmt(l),
                                         windows=int(n),side_passes=int(m)))
        print(mode,len(available),"targets",f"{time.monotonic()-t:.2f} s",flush=True)
        for i,test in enumerate(("genome","local")):
            cutoff = np.sort(draws[1:,i])[189]
            data = records["genome" if i==0 else "passes"]
            for r in data:
                if r["mode"]==mode:
                    r["review"] = int(r["role"]=="search" and r["score"]!="NA" and
                                      float(r["score"])>float(fmt(cutoff)))
            keep = [r for r in data if r["mode"]==mode and r["review"]]
            records["background"].append(dict(mode=mode,test=test,targets=len(available),
                observed=fmt(draws[0,i]),cutoff=fmt(cutoff),exceedances=int(
                    (draws[1:,i]>=draws[0,i]-1e-10).sum()),draws=DRAWS,review_rows=len(keep),
                review_people=len({r["id"] for r in keep})))
        del sets
    if shared:
        return records
    for k,table in records.items():
        save(out/(k+".tsv"),table)
    from follow import follow
    follow(x,records,out)
