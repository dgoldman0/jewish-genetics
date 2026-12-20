"""Search the fixed 1.5 cM conditional on the three libraries carrying one shared allele."""
from types import SimpleNamespace as NS

import numpy as np

from register import D, SRC, check, rows, save
from evidence import fmt, draw, posterior, q95
from selection import batchscore
from quarters import diagnostic
from model import weights, observed, enough
from materials import source

ARMS = ("primary","strict","global")


def seed(h):
    m = h.selected
    obs = h.obs[:,m]
    p = dict(primary=h.freq[m],strict=h.freq[m],global_freq=h.world[m])
    p["global"] = p.pop("global_freq")
    q = {arm:posterior(obs[:,:,int(arm=="strict"),0],obs[:,:,int(arm=="strict"),1],p[arm]) for arm in ARMS}
    return NS(obs=obs,p=p,q=q,h=h.haps[:,m],left=h.cm[m]<53.5,tv=h.tv[m],strict=h.strict[m],
              idx=np.flatnonzero(m),panel=h.panel[m])


def convert(t,s):
    members = [i for i,name in enumerate(t.ids) if t.keep[i] and name!=D]
    ids = [t.ids[i] for i in members]
    check(not set(ids)&{D,"I14820.AG","I14844.AG","I14852.AG"},"Source or technical repeat")
    g = np.full((len(ids),len(s.idx)),3,"u1")
    _,j,k = np.intersect1d(s.idx,t.ix,assume_unique=True,return_indices=True)
    g[:,j] = t.g[members][:,k]
    return NS(g=g,ids=ids,single=t.single,review=[t.review[i] for i in members],clear=t.clear[members])


def evaluate(t,s):
    data = {}
    stable = np.ones(len(t.g),bool)
    for arm in ARMS:
        prefix = "" if arm=="primary" else arm+"_"
        g = np.where(s.strict,t.g,3) if arm=="strict" else t.g
        ll = observed(g,weights(s.q[arm],s.p[arm],t.single))
        n,left,tv = ((g[:,part]<3).sum(1) for part in (slice(None),s.left,s.tv))
        total,l,r,tr = (ll[:,part].sum(1) for part in (slice(None),s.left,~s.left,s.tv))
        ok = enough(n,left,tv)
        if arm=="primary":
            t.ok = ok
        good = ok & (total>0)&(l>0)&(r>0)&(tr>0)
        stable &= good
        v = dict(n=n,left_n=left,tv_n=tv,covered=ok,total=total,left=l,right=r,tv=tr,positive=good)
        if arm=="global":
            v = {k:v[k] for k in ("total","left","right","tv","positive")}
        data.update({prefix+k:z for k,z in v.items()})
    t.metrics = {**data,"stable":stable}
    return t


def simulate(s):
    rng = np.random.default_rng(1813005)
    u,v,w,x,y = draw(rng,s.h,1024,5)
    depth = s.obs[:,:,0,:2].sum(2)[:,None]
    a = rng.binomial(depth,.01+.49*(u+np.stack((v,w,x))))
    q = posterior(depth-a,a,s.p["primary"])
    single = np.where(rng.integers(2,size=u.shape),u,y)^(rng.random(u.shape)<.01)
    pair = (u^(rng.random(u.shape)<.01))+(y^(rng.random(u.shape)<.01))
    check(single.max()<=1 and pair.max()==2,"Carrier dosages")
    return q,single,pair


def controls(panels,s,dest):
    q,single,pair = simulate(s)
    peaks = {}
    for key,t in panels.items():
        if t.ok.any():
            g = t.g[t.ok]
            z = batchscore(g,s.p["primary"],q,t.single)
            for i in (0,1023):
                check(np.allclose(z[i],observed(g,weights(q[i],s.p["primary"],t.single)).sum(1),atol=1e-9,rtol=0),key)
            peaks[key] = z.max(1)
    peaks["joint"] = np.maximum.reduce(list(peaks.values()))
    save(dest/"outward_trials.tsv",(dict(trial=i,**{k:fmt(v[i]) for k,v in peaks.items()}) for i in range(len(q))))
    peaks = {k:np.round(v,7) for k,v in peaks.items()}
    cutoff = q95(peaks["joint"])
    power = []
    for key,t in panels.items():
        if key not in peaks:
            continue
        mask = (t.g<3)[t.ok]
        count = mask.sum(1)
        rank = np.argsort(count,kind="stable")
        u = single if t.single else pair
        vals = observed(u,weights(q,s.p["primary"],t.single))
        for label,j in zip(("min","middle","max"),rank[[0,len(rank)//2,-1]]):
            m = mask[j]
            z = vals[:,m].sum(1)
            good = np.logical_and.reduce([vals[:,a&m].sum(1)>0 for a in (s.left,~s.left,s.tv)])
            power.append(dict(cohort=key,mask=label,n=int(m.sum()),tv=int((m&s.tv).sum()),
                              id=np.array(t.ids)[t.ok][j],trials=len(q),median=fmt(np.median(z)),
                              cohort_hits=int((good&(z>q95(peaks[key]))).sum()),joint_hits=int((good&(z>cutoff)).sum())))
    save(dest/"outward_power.tsv",power)
    return peaks,q


def screen(h,groups,people,dest):
    s = seed(h)
    panels = {key:evaluate(convert(t,s),s) for key,t in groups.items()}
    peaks,q = controls(panels,s,dest)
    diagnostic(s,h,panels,groups["extra"],q,peaks,dest)
    info = {r["id"]:r for r in people}
    roles = {r["id"] for r in rows(SRC/"network.tsv")}
    mapping = {r["person"]:r["direct"] for r in source("network")}
    direct = panels["direct"]
    summary,table = [],[]
    for key,t in panels.items():
        current = []
        ll = np.round(t.metrics["total"],7)
        for i,name in enumerate(t.ids):
            raw = mapping.get(name,name)
            historical = raw in info
            a = info.get(raw,{})
            if historical:
                check(a["include"] and a["master"]!="I26709",name)
            meta = {k:a.get(k,"NA") for k in ("role","country","site","full_date","mean_ce","assay")}
            clear = t.clear[i] and (not historical or a["clear"])
            ok = t.ok[i]
            v = {k:fmt(x[i]) if x.dtype.kind=="f" else int(x[i]) for k,x in t.metrics.items()}
            flags = t.review[i]
            if historical and a["time"]=="unresolved" and "date" not in flags:
                flags += ",date"
            above = ok and ll[i]>q95(peaks[key])
            joint = ok and ll[i]>q95(peaks["joint"])
            r = dict(cohort=key,id=name,**meta,network=int(raw in roles),clear=int(clear),review=flags,**v,
                     cohort_ge=int((peaks[key]>=ll[i]).sum()) if ok else "NA",
                     joint_ge=int((peaks["joint"]>=ll[i]).sum()) if ok else "NA",
                     over_cohort=int(above),over_joint=int(joint),
                     follow=int(clear and v["stable"] and joint))
            if key in ("imputed","extra"):
                k = direct.ids.index(raw)
                r.update(direct_n=int(direct.metrics["n"][k]),direct_score=fmt(direct.metrics["total"][k]),
                         direct_tv=fmt(direct.metrics["tv"][k]))
            else:
                r.update(direct_n="NA",direct_score="NA",direct_tv="NA")
            current.append(r)
        table.extend(current)
        current.sort(key=lambda r:-float(r["total"]))
        valid = [r for r in current if r["covered"]]
        consistent = [r for r in valid if r["stable"]]
        clean = [r for r in consistent if r["clear"]]
        summary.append(dict(cohort=key,people=len(current),covered=len(valid),positive=sum(r["positive"] for r in valid),
                            stable=len(consistent),stable_clear=len(clean),best=valid[0]["id"] if valid else "NA",
                            score=valid[0]["total"] if valid else "NA",clear=clean[0]["id"] if clean else "NA",
                            clear_score=clean[0]["total"] if clean else "NA",
                            cutoff=fmt(q95(peaks[key])) if valid else "NA",joint=fmt(q95(peaks["joint"])),
                            above=sum(r["over_cohort"] for r in valid),over_joint=sum(r["over_joint"] for r in valid),
                            follow=sum(r["follow"] for r in valid)))
    save(dest/"outward.tsv",table)
    save(dest/"summary.tsv",summary)
    focus = [r for r in table if r["role"].startswith("FOCAL") or r["id"].startswith("VEN")
             or r["stable"] or r["over_cohort"] or r["cohort"] in ("imputed","extra")]
    save(dest/"review.tsv",sorted(focus,key=lambda r:(r["cohort"],-r["covered"],-float(r["total"]))))
    print("Outward results",summary,flush=True)
