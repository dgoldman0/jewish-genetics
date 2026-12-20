"""Predict necessary alleles from the two read samples and test archived regional comparisons."""
from types import SimpleNamespace as NS

import numpy as np

from core import (BOY,C,N,START,FIXED,check,rounded,percentile,save,indices)

GROUPS = ("earlier","expanded")
LEADS = ("first","best")


def assignments(d,g,key):
    t = d.p.take
    a,b = d.freq[key]
    eligible = g.good[t] & d.p.regular[t] & (a+b>=14)&(a>=2)&(b>=2)
    i = t[eligible]
    predicted = g.first[i]
    k = np.where(predicted,a[eligible],b[eligible])
    freq = (k+.5)/(a[eligible]+b[eligible]+1.)
    q0 = .01+.98*freq
    q1 = (.99+q0)/2
    miss = np.log((1.-q1)/(1.-q0))
    slope = np.log(q1/q0)-miss
    calls = np.stack([d.allele(v)[eligible] for v in d.targets])
    present = calls<2
    hit = calls==predicted
    check(not (hit&~present).any(),"Missing allele")
    return NS(i=i,code=d.p.chrom[i].astype(float)*1000+d.p.cm[i],tv=d.p.tv[i],rare=freq<=.2,
              freq=freq,q0=q0,q1=q1,miss=miss,slope=slope,present=present,hit=hit,
              expected=miss+slope*q0,gain=slope*(q1-q0))


def measure(a,ch,lo,hi):
    mid = (lo+hi)*.5
    l,m,r = np.searchsorted(a.code,ch*1000+np.array([lo,mid,hi]))
    s = slice(l,r)
    hit,valid = a.hit[:,s],a.present[:,s]
    scores = np.where(valid,a.miss[s]+hit*a.slope[s],0.)
    base = (valid*a.expected[s]).sum(1)
    delta = (valid*a.gain[s]).sum(1)
    n = valid.sum(1)
    total = scores.sum(1)
    norm = np.divide(total-base,delta,out=np.zeros_like(total),where=delta>0)
    tv = a.tv[s]
    rare = a.rare[s]
    nt = valid[:,tv].sum(1)
    left = valid[:,:m-l].sum(1)
    ok = (n>=40)&(left>=10)&(n-left>=10)&(nt>=8)
    return NS(s=s,ll=total,n=n,nt=nt,ok=ok,scaled=norm,hit=hit.sum(1),base=base,delta=delta,
              left=left,left_ll=scores[:,:m-l].sum(1),right_ll=scores[:,m-l:].sum(1),
              tv=scores[:,tv].sum(1),rare=valid[:,rare].sum(1),rare_hit=hit[:,rare].sum(1),
              rare_ll=scores[:,rare].sum(1),is_left=np.arange(l,r)<m)


def simulate(a,obs,i,seed):
    rng = np.random.default_rng(seed)
    mask = a.present[i,obs.s]
    def keep(v):
        return v[obs.s][mask]
    left = obs.is_left[mask]
    tv = keep(a.tv)
    b,delta = keep(a.miss),keep(a.slope)
    totals = []
    for q in (a.q0,a.q1):
        ll = (rng.random((N,len(b)))<keep(q))*delta+b
        both = (ll[:,left].sum(1)>0)&(ll[:,~left].sum(1)>0)&(ll[:,tv].sum(1)>0)
        totals.append((ll.sum(1),int(both.sum())))
    (bg,bg_good),(carrier,yes) = totals
    cut = percentile(bg)
    return dict(seed=seed,runs=N,bg_at_least=int((bg>=obs.ll[i]-1e-9).sum()),
                carrier_at_least=int((carrier>=obs.ll[i]-1e-9).sum()),bg_p95=rounded(cut),
                power=int((carrier>cut).sum()),bg_positive_parts=bg_good,carrier_positive_parts=yes)


def rank(mask,x,j):
    return int(1+((x>x[j])&mask).sum()) if mask[j] else "NA"


def evaluated(d,obs,key,part,lo,hi):
    clear = np.array([d.people[i]["review"]=="none" for i in d.targets])&obs.ok
    for j,i in enumerate(d.targets):
        p = d.people[i]
        yield dict(id=i,reference=key,part=part,start=lo,end=hi,assay=p["assay"],review=p["review"],
                   sites=int(obs.n[j]),match=int(obs.hit[j]),tv_sites=int(obs.nt[j]),left_sites=int(obs.left[j]),
                   right_sites=int(obs.n[j]-obs.left[j]),ll=rounded(obs.ll[j]),left=rounded(obs.left_ll[j]),
                   right=rounded(obs.right_ll[j]),tv=rounded(obs.tv[j]),rare_sites=int(obs.rare[j]),
                   rare_match=int(obs.rare_hit[j]),rare_ll=rounded(obs.rare_ll[j]),
                   expected=rounded(obs.base[j]),gain=rounded(obs.delta[j]),
                   normalized=rounded(obs.scaled[j]) if obs.delta[j]>0 else "NA",covered=int(obs.ok[j]),
                   eligible=int(obs.ok.sum()),rank=rank(obs.ok,obs.scaled,j),clear_eligible=int(clear.sum()),
                   clear_rank=rank(clear,obs.scaled,j),ll_rank=rank(obs.ok,obs.ll,j))


def panel_controls(d,a,windows):
    samples = {}
    summary = []
    for key in LEADS:
        vals = []
        for w in windows[1:]:
            lo,hi = ((w["start"],w["start"]+5.25) if key=="first" else (w["best_start"],w["best_end"]))
            z = measure(a,w["chrom"],lo,hi)
            vals.append(np.where(z.ok,z.ll,np.nan))
            k = np.argmax(np.where(z.ok,z.ll,-np.inf))
            summary.append(dict(part=key,chrom=w["chrom"],start=lo,end=hi,eligible=int(z.ok.sum()),
                                maximum=rounded(z.ll[k]) if z.ok.any() else "NA",
                                best_id=d.targets[k] if z.ok.any() else "NA"))
        data = np.stack(vals)
        good = np.isfinite(data).any(1)
        samples[key] = (data,np.nanmax(data[good],axis=1))
    return samples,summary


def summarize(d,obs,other,controls,part):
    data,maximum = controls[part]
    for j,i in enumerate(d.targets):
        valid = data[:,j]
        valid = valid[np.isfinite(valid)]
        full = len(maximum)>=20
        comparison = percentile(maximum) if full else None
        clear = d.people[i]["review"]=="none"
        def supported(o):
            return o.ok[j] and min(o.ll[j],o.left_ll[j],o.right_ll[j],o.tv[j])>0
        positive = supported(obs) and supported(other)
        lead = clear and positive and full and obs.ll[j]>comparison
        yield dict(id=i,part=part,ll=rounded(obs.ll[j]),normalized_rank=rank(obs.ok,obs.scaled,j),
                   adequate=int(obs.ok[j] and other.ok[j]),clear=int(clear),positive_both=int(positive),
                   personal_windows=len(valid),personal_at_least=int((valid>=obs.ll[j]).sum()),
                   personal_p95=rounded(percentile(valid)) if len(valid)>=20 else "NA",
                   group_windows=len(maximum),group_at_least=int((maximum>=obs.ll[j]).sum()),
                   group_p95=rounded(comparison) if full else "NA",follow_up=int(lead))


def compare(d,windows,parts,g,dest):
    check(len(d.targets)==39 and set(parts)==set(FIXED)|{"best"},"Regional comparison")
    estimates,exps,reads,patterns = {},[],[],[]
    for b,key in enumerate(GROUPS):
        a = assignments(d,g,key)
        check(np.all(np.diff(a.code)>=0) and set(d.targets).isdisjoint(d.ids[key]),"Reference isolation")
        if key=="earlier":
            controls,summary = panel_controls(d,a,windows)
            save(dest/"panel_controls.tsv",summary)
        for j,(name,(u,v)) in enumerate(parts.items()):
            lo,hi = START+u,START+v
            s = measure(a,C,lo,hi)
            estimates[key,name] = s
            ids = a.i[s.s]
            all_sites = indices(d.p,C,lo,hi)
            ii = all_sites[d.p.is_grid[all_sites]]
            sure = int(g.confident[ii].sum())
            bad = int(g.conflicts[ii].sum())
            both_het = int(g.ambiguous[ii].sum())
            patterns.append(dict(reference=key,part=name,start=lo,end=hi,joint=sure,opposite=bad,
                                 ambiguous=both_het,third_base=sure-bad-both_het-int(g.good[ii].sum()),
                                 no_reference=int(g.good[ii].sum())-len(ids),assigned=len(ids),
                                 tv=int(a.tv[s.s].sum()),rare=int(a.rare[s.s].sum())))
            reads.extend(evaluated(d,s,key,name,lo,hi))
            for k,i in enumerate(d.targets):
                exps.append(dict(id=i,reference=key,part=name,**simulate(a,s,k,209800+b*1000+j*100+k)))
    final = []
    for name in LEADS:
        summary = list(summarize(d,estimates["earlier",name],estimates["expanded",name],controls,name))
        boy, = [r for r in summary if r["id"]==BOY]
        print("Boy",boy,flush=True)
        print("Follow-up",[r["id"] for r in summary if r["follow_up"]],flush=True)
        final.extend(summary)
    for name,data in (("regional",reads),("sampling",exps),("assignments",patterns),("priorities",final)):
        save(dest/(name+".tsv"),data)
