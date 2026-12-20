"""Recover the original public search and align the Dobrić reads to the two Marmara libraries."""
from types import SimpleNamespace as NS

import numpy as np

from register import WORK, SRC, D, check, rows, save
from evidence import interval_counts, usable, likelihood, fmt
from materials import source, MID
from analysis import genotypes, panels, template
from groups import historical, modern
from supplement import coordinates
from model import group, score_rows


def extra(paths,g,d,h):
    x,y,size = coordinates(paths,d)
    calls,phases = [],[]
    for r in source("network"):
        if r["group"] not in ("4b","4d"):
            continue
        with np.load(paths["extra_"+r["person"]]) as z:
            gt = z["gt"][y]
            gp = z["gp"]
            check(gp.shape==(size,3) and abs((gp.max(1)>=.99).mean()-float(r["gp99"]))<=.00005001,r["person"])
            high = gp[y,gt.sum(1)]>=.99
            check(np.array_equal(high,gp[y].max(1)>=.99),r["person"])
        raw = d.raw[g.ids.index(r["direct"]),x]
        hom = (raw<2)&high&(gt.sum(1)!=1)
        check(hom.sum()>0 and (hom&(gt.sum(1)!=raw*2)).sum()<hom.sum()*.05,r["person"])
        imp = np.full(len(d.bp),3,"u1")
        imp[x[high]] = gt[high].sum(1)
        calls.append(imp[d.use])
        phase = np.full((2,len(d.bp)),3,"u1")
        phase[:,x] = gt.T
        phases.append(phase[:,d.use])
    prior = rows(SRC/"extra.tsv")
    t = group("imputed",[r["id"] for r in prior],np.array(calls),
              [int(r["representative"]) for r in prior],[int(r["clear"]) for r in prior],
              h.bp,h.cm,h.tv,[r["review"] for r in prior])
    state = NS(**{**vars(h),"phase":np.array(phases)})
    t.phase = state.phase
    return t,state


def build(paths,dest):
    tmp = WORK/"recovery"
    tmp.mkdir(exist_ok=True)
    people,arrays = historical(paths),modern(paths)
    g,d = genotypes(paths,people,arrays,tmp)
    h = template(d,tmp)
    groups = panels(g,d,h,people,arrays,tmp)
    groups["extra"],extra_state = extra(paths,g,d,h)
    report = []
    for key,t in groups.items():
        prior = SRC/(key+".tsv")
        out = tmp/prior.name
        seq = score_rows(t,extra_state if key=="extra" else h)
        save(out,({**r,"cohort":key} for r in seq))
        check(prior.read_bytes()==out.read_bytes(),"Scores changed for "+key)
        report.append(dict(cohort=key,records=len(t.ids),eligible=int((t.keep&t.ok).sum()),identical=1))
    save(dest/"reconstruction.tsv",report)
    dob = interval_counts(h.bp,d.ref[d.use],d.alt[d.use],paths["dob18"],18)
    h.ref,h.alt = d.ref[d.use],d.alt[d.use]
    h.obs = np.concatenate((h.reads,dob[None]))
    h.raw = usable(dob[:,0])
    h.right = h.cm>=MID
    h.selected = h.right & h.raw
    h.strict = h.selected & h.tight & usable(dob[:,1])
    h.dose = np.full(len(h.bp),3)
    t = groups["extra"]
    i = t.ids.index(D)
    h.dose[t.ix] = t.g[i]
    h.dphase = t.phase[i]
    for j,arm in enumerate(("primary","strict")):
        mask = h.strict if j else h.selected
        z = likelihood(dob[:,j,0],dob[:,j,1],h.freq,h.post[arm])
        for region,cut in (("right",mask),("quarter3",mask&(h.cm<53.5)),("quarter4",mask&(h.cm>=53.5))):
            r, = [a for a in rows(SRC/"dobric_direct.tsv") if (a["arm"],a["region"],a["subset"])==(arm,region,"all")]
            check(int(cut.sum())==int(r["n"]) and fmt(z[cut].sum())==r["score"] and
                  fmt(z[cut&h.tv].sum())==r["tv"],"Direct score")
    return h,groups,people
