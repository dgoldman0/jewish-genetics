"""Replicate the interval, vary marker spacing choices and compare equivalent genome searches."""
from types import SimpleNamespace as NS

import numpy as np

from core import (C,START,MID,END,WIDTH,K,NAMES,SOURCE,BOUNDS,FIXED,TESTS,
                  candidate_windows,check,rows,save,indices,genotype_masks,rounded,percentile)


def thin(chrom,cm):
    keep = np.zeros(len(cm),bool)
    prev,where = -1,-1.
    for j,(c,g) in enumerate(zip(chrom,cm,strict=True)):
        if c!=prev or g-where>=.02:
            keep[j] = True
            prev,where = c,g
    return keep


def marker_scores(d,key):
    p = d.p
    a,b = d.freq[key]
    t = p.take
    ok = p.regular[t] & (a+b>=14)&(a>=2)&(b>=2)&(d.x.depth[t]>0)&(d.y.depth[t]>0)
    ii = t[ok]
    cm = p.cm[ii]
    first = thin(p.chrom[ii],cm)
    second = np.zeros_like(first)
    second[~first] = thin(p.chrom[ii[~first]],cm[~first])
    z = NS(idx=ii,ch=p.chrom[ii],cm=cm,tv=p.tv[ii],a=a[ok],b=b[ok],
           dx=d.x.depth[ii],dy=d.y.depth[ii],first=first,second=second)
    z.matrix = d.model.probabilities()[0][:,:,:,z.a,z.b]
    z.s = d.model.diploid(z,d.x.a[ii],d.y.a[ii])
    check(np.isfinite(z.s).all() and not (first&second).any(),key)
    return z


def original(z):
    values = [r for r in rows(SOURCE/"reserved.tsv") if r["interval"]=="zeytinliada_18_49.0_59.5"]
    result = []
    for r in values:
        scope = {"primary":z.first,"second":z.second,"all_unused":~z.first}[r["selection"]]
        lo,hi = {"all":(START,END),"left":(START,MID),"right":(MID,END)}[r["part"]]
        take = scope & (z.ch==C)&(z.cm>=lo)&(z.cm<hi)
        if r["tv"]=="1":
            take &= z.tv
        obs = round(float(z.s[take].sum()),6)
        check(int(take.sum())==int(r["sites"]) and obs==float(r["ll"]),r)
        result.append(dict(**r,repeated=obs))
    check(len(result)==18,"Earlier scores")
    return result


def interval_summary(z,ix):
    return int(ix.sum()),rounded(z.s[ix].sum())


def randomized(z,seed):
    # Two flanking bands let markers just outside the target compete at both boundaries.
    use = (z.ch==C)&(z.cm>=START-.02)&(z.cm<END+.02)
    pos,score,tv = z.cm[use],z.s[use],z.tv[use]
    lower = np.searchsorted(pos,pos-.02,side="right")
    upper = np.searchsorted(pos,pos+.02,side="left")
    rng = np.random.default_rng(seed)
    use = np.zeros((K,len(pos)),bool)
    for k,line in enumerate(use):
        available = np.ones(len(pos),bool)
        for i in rng.permutation(len(pos)):
            if available[i]:
                line[i] = True
                available[lower[i]:upper[i]] = False
        check(not available.any() and np.all(np.diff(pos[line])>=.02-1e-12),"Maximal spaced draw")
    return pos,score,tv,use


def rotation_summary(key,dist,parts):
    pos,score,tv,selected = dist
    for name,(lo,hi) in parts.items():
        for kind,mask in (("all",np.ones(len(pos),bool)),("tv",tv)):
            jj = (pos>=START+lo)&(pos<START+hi)&mask
            counts = selected[:,jj].sum(1)
            scores = (selected[:,jj]*score[jj]).sum(1)
            yield dict(reference=key,part=name,kind=kind,runs=K,positive=int((scores>0).sum()),
                       sites_min=int(counts.min()),sites_median=float(np.median(counts)),sites_max=int(counts.max()),
                       p05=rounded(np.quantile(scores,.05)),median=rounded(np.median(scores)),
                       p95=rounded(np.quantile(scores,.95)))


def search_arrays(z,ch,start):
    ii = np.flatnonzero((z.ch==ch)&(z.cm>=start)&(z.cm<start+WIDTH))
    sites = ii[z.first[ii]|z.second[ii]]
    loc = np.searchsorted(z.cm[sites],start+BOUNDS)
    return sites,loc


def lower_scores(values,first,loc):
    out = []
    for mask in (first,~first):
        acc = np.pad(np.cumsum(values*mask,axis=-1),[(0,0)]*(values.ndim-1)+[(1,0)])
        out.append(acc[...,loc[:,1]]-acc[...,loc[:,0]])
    return np.minimum(*out),out


def window(z,ch,start):
    ii,loc = search_arrays(z,ch,start)
    low,sums = lower_scores(z.s[ii],z.first[ii],loc)
    winner = int(low[:len(TESTS)].argmax())
    a,b = TESTS[winner]
    return dict(chrom=ch,start=start,sites=len(ii),best_start=start+a,best_end=start+b,
                best=rounded(low[winner]),**{k:rounded(v) for k,v in zip(FIXED,low[len(TESTS):],strict=True)})


def background(z,key,blocks):
    data = [window(z,ch,lo) for ch,lo in blocks]
    return [dict(reference=key,**r,matched=int(abs(r["sites"]-data[0]["sites"])<=data[0]["sites"]*.25))
            for r in data]


def evaluate_windows(z,key,parts,control):
    target = control[0]
    for name,(u,v) in parts.items():
        use = (z.ch==C)&(z.cm>=START+u)&(z.cm<START+v)
        one,two = use&z.first,use&z.second
        total = one|two
        n1,s1 = interval_summary(z,one)
        n2,s2 = interval_summary(z,two)
        nt,st = interval_summary(z,total&z.tv)
        nx,sx = interval_summary(z,use&~total)
        obs = min(s1,s2)
        ref = np.array([r[name] for r in control[1:]])
        match = np.array([r[name] for r in control[1:] if r["matched"]])
        check(len(match)>=20,"Too few empirical windows")
        # In the regional check, compare the fixed mixed winner to the best regional searches elsewhere.
        if name!="best" or key=="mixed":
            check(abs(obs-target[name])<2e-6,name)
        yield dict(reference=key,part=name,start=START+u,end=START+v,n1=n1,s1=s1,n2=n2,s2=s2,
                   tv_sites=nt,tv=st,other_sites=nx,other=sx,score=obs,windows=len(ref),
                   at_least=int((ref>=obs).sum()),matched=len(match),matched_at_least=int((match>=obs).sum()),
                   matched_p95=percentile(match))


def conflicts(d,g,parts):
    p = d.p
    for key,(u,v) in parts.items():
        i = indices(p,C,START+u,START+v)
        for kind,mask in (("grid",p.is_grid[i]),("extra",~p.is_grid[i])):
            j = i[mask]
            gt,bad,high = g.confident[j],g.conflicts[j],g.high[j]
            yield dict(part=key,markers=kind,sites=len(j),typed=int(gt.sum()),opposite=int(bad.sum()),
                       typed10=int((high & gt).sum()),opposite10=int((high & bad).sum()),
                       typed_tv=int((gt&p.tv[j]).sum()),opposite_tv=int((bad&p.tv[j]).sum()),
                       conflicting_bp=",".join(str(x) for x in p.bp[j[bad]]) or "none",
                       conflicting_cm=",".join(f"{x:.6f}" for x in p.cm[j[bad]]) or "none")


def test(d,dest):
    import sliding
    sweeps = {}
    blocks = list(candidate_windows(d.p))
    g = genotype_masks(d)
    parts = dict(FIXED)
    empirical,rot,scores = [],[],[]
    for j,key in enumerate(NAMES):
        z = marker_scores(d,key)
        ctrl = background(z,key,blocks)
        sweeps[key] = sliding.starts(z,d.p,ctrl)
        empirical.extend(ctrl)
        if key=="mixed":
            save(dest/"reproduction.tsv",original(z))
            parts["best"] = (ctrl[0]["best_start"]-START,ctrl[0]["best_end"]-START)
            winners = ctrl
            from insertions import simulate
            simulate(d,z,ctrl,dest)
        rot.extend(rotation_summary(key,randomized(z,198700+j),parts))
        scores.extend(evaluate_windows(z,key,parts,ctrl))
    for r in scores:
        alt, = [v for v in rot if v["part"]==r["part"] and v["reference"]==r["reference"] and v["kind"]=="all"]
        r["positive_draws"] = alt["positive"]
        r["pass_reference"] = int(r["score"]>max(0,r["matched_p95"]) and r["tv"]>0 and alt["positive"]>=.9*K)
        print(r["reference"],r["part"],r["start"],r["end"],r["score"],r["tv"],
              r["positive_draws"],r["matched_at_least"],r["matched"],r["pass_reference"],flush=True)
    sliding.compare(sweeps,dest)
    called = list(conflicts(d,g,parts))
    old = rows(SOURCE/"conflicts.tsv")
    check(called[4]["conflicting_bp"]==",".join(r["bp37"] for r in old) and len(old)==10,"Conflicts")
    for r in old:
        i, = np.flatnonzero((d.p.chrom==C)&(d.p.bp==int(r["bp37"])))
        check(abs(float(r["cm"])-d.p.cm[i])<1e-6 and
              (chr(d.p.first[i]),chr(d.p.second[i]))==(r["first"],r["second"]),r)
        for k,s in (("I14820",d.x),("I14844",d.y)):
            check((s.a[i],s.b[i],s.other[i])==tuple(int(r[k+"_"+m]) for m in ("first","second","other")),k)
    for key,data in (("spacing",rot),("windows",empirical),("read_scores",scores),("conflicts",called)):
        save(dest/(key+".tsv"),data)
    return winners,parts,g
