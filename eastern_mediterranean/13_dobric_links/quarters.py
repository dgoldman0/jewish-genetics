"""Conditional post-screen checks of the two overlapping historical leads."""
import numpy as np

from register import save, check
from evidence import readings, fmt, q95
from selection import batchscore

LEADS = ("VEN015.AG","I26707.AG")


def diagnostic(s,h,panels,extra,q,peaks,dest):
    by_group = {}
    for key,t in panels.items():
        if not t.ok.any():
            continue
        g = t.g[t.ok]
        parts = [batchscore(g[:,u],s.p["primary"][u],q[:,u],t.single) for u in (s.left,~s.left)]
        check(np.allclose((parts[0]+parts[1]).max(1),peaks[key],atol=5.1e-8,rtol=0),key)
        by_group[key] = np.round(np.maximum(*(z.max(1) for z in parts)),7)
    by_group["joint"] = np.maximum.reduce(list(by_group.values()))
    by_group["expanded"] = np.maximum(by_group["joint"],peaks["joint"])
    save(dest/"quarter_trials.tsv",(dict(trial=i,**{k:fmt(v[i]) for k,v in by_group.items()})
                                     for i in range(len(q))))
    results,compat = [],[]
    for name in LEADS:
        for key in ("direct","extra"):
            t = panels[key]
            i = t.ids.index(name)
            check(t.ok[i],name)
            v = t.metrics
            best = max(round(float(v[k][i]),7) for k in ("left","right"))
            results.append(dict(person=name,cohort=key,primary=fmt(v["total"][i]),
                                q3=fmt(v["left"][i]),q4=fmt(v["right"][i]),
                                strict_q3=fmt(v["strict_left"][i]),strict_q4=fmt(v["strict_right"][i]),
                                tv=fmt(v["tv"][i]),strict_tv=fmt(v["strict_tv"][i]),
                                cohort_ge=int((by_group[key]>=best).sum()),
                                joint_ge=int((by_group["joint"]>=best).sum()),
                                expanded_ge=int((by_group["expanded"]>=best).sum()),
                                expanded95=fmt(q95(by_group["expanded"]))))
        phase = extra.phase[extra.ids.index(name)][:,s.idx]
        dose = panels["extra"].g[panels["extra"].ids.index(name)]
        check((phase.sum(0)[dose<3]==dose[dose<3]).all(),"Phase")
        for j,arm in enumerate(("primary","strict")):
            pred = h.sure[j][s.idx]
            dob = readings(s.obs[2,:,j])
            hard = (pred>=0)&(dose<3)&(s.strict if j else True)
            for k,u in enumerate((s.left,~s.left),3):
                for label,eligible in (("pair",hard),("three",hard&(dob>=0)&(dob!=2*(1-pred)))):
                    where = u&eligible
                    mismatch = (phase!=pred)&where
                    errors = mismatch.sum(1)
                    refs = (s.h[:,where]!=pred[where]).sum(1)
                    bad = where&(dose==2*(1-pred))
                    compat.append(dict(person=name,arm=arm,quarter=k,source=label,
                                       n=int(where.sum()),tv=int((where&s.tv).sum()),
                                       conflicts=int(bad.sum()),tv_conflicts=int((bad&s.tv).sum()),
                                       errors1=int(errors[0]),errors2=int(errors[1]),
                                       tv1=int(mismatch[0,s.tv].sum()),tv2=int(mismatch[1,s.tv].sum()),
                                       reference_n=len(refs),reference_le=int((refs<=errors.min()).sum())))
    save(dest/"quarters.tsv",results)
    save(dest/"compatibility.tsv",compat)
