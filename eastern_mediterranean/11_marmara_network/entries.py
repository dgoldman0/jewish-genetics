"""Ask whether each earlier modern/Erfurt entry is compatible at the same positions."""
import numpy as np

from materials import LO, MID, HI, save, rows, check
from model import weights, observed, fmt


def at(t,name,n):
    v = np.full(n,3,"u1")
    v[t.ix] = t.g[t.ids.index(name)]
    return v


def evaluate(groups,h,entries,dest):
    details,checks = [],[]
    for e in entries:
        members = (("direct",e["id"]),("imputed",e["id"]),("BB",e["a"]),("BB",e["b"]))
        data = np.array([at(groups[k],name,len(h.bp)) for k,name in members])
        for arm,j in (("primary",0),("strict",1)):
            pred = h.sure[j]
            weights_d = weights(h.post[arm],h.freq,False)
            weights_s = weights(h.post[arm],h.freq,True)
            for region,lo,hi in (("full",LO,HI),("intersection",float(e["lo"]),float(e["hi"]))):
                use = (h.cm>=lo)&(h.cm<hi)
                if j:
                    use &= h.tight
                meta = dict(seed=e["seed"],erfurt=e["id"],arm=arm,region=region,lo=lo,hi=hi)
                for i,(k,name) in enumerate(members):
                    valid = use&(data[i]<3)
                    values = observed(data[i],weights_s if i==0 else weights_d)
                    fixed = valid&(pred>=0)
                    bad = fixed&(data[i]!=pred) if i==0 else fixed&(data[i]==2*(1-pred))
                    details.append(dict(**meta,cohort=k,id=name,n=int(valid.sum()),tv_n=int((valid&h.tv).sum()),
                                        score=fmt(values[valid].sum()),tv=fmt(values[valid&h.tv].sum()),
                                        fixed=int(fixed.sum()),contrary=int(bad.sum()),contrary_tv=int((bad&h.tv).sum())))
                genos = data[1:]
                both_arrays = use&(data[2:]<3).all(0)
                joint = both_arrays&(data[1]<3)
                opposite = (genos==0).any(0)&(genos==2).any(0)&joint
                trio_fixed = joint&(pred>=0)
                wrong = trio_fixed&(genos==2*(1-pred)).any(0)
                direct = joint&(data[0]<3)
                checks.append(dict(**meta,modern=int(both_arrays.sum()),joint=int(joint.sum()),
                                   joint_tv=int((joint&h.tv).sum()),also_direct=int(direct.sum()),
                                   opposing=int(opposite.sum()),opposing_tv=int((opposite&h.tv).sum()),
                                   opposing_modern=int((both_arrays&(np.abs(data[2].astype(int)-data[3])==2)).sum()),
                                   fixed=int(trio_fixed.sum()),compatible=int((trio_fixed&~wrong).sum()),
                                   contrary=int(wrong.sum()),contrary_tv=int((wrong&h.tv).sum()),
                                   contrary_outside=int((wrong&~h.panel).sum()),
                                   overlap_contrary=int((wrong&opposite).sum())))
    save(dest/"members.tsv",details)
    save(dest/"joint.tsv",checks)


def families(groups,h,archived,dest):
    results = []
    for r in archived:
        a,b = [at(groups["imputed"],r[k],len(h.bp)) for k in ("a","b")]
        comparable = (a<3)&(b<3)
        incompatible = (np.abs(a.astype(int)-b)==2)
        unknown = (a==1)&(b==1)
        assigned = comparable&~incompatible&~unknown
        allele = np.where(a==1,b,a)//2
        check(np.array_equal(allele[assigned],((a==2)|(b==2))[assigned]),r["ref"])
        for j,arm in enumerate(("primary","strict")):
            pred = h.sure[j]
            available = h.tight if j else np.ones(len(a),bool)
            for subset,include in (("all",available),("left",h.cm<MID),("right",h.cm>=MID),
                                   ("tv",h.tv),("outside",~h.panel)):
                ok = comparable&available&include
                fixed = ok&assigned&(pred>=0)
                bad = fixed&(pred!=allele)
                results.append(dict(ref=r["ref"],arm=arm,subset=subset,joint=int(ok.sum()),
                                    opposing=int((ok&incompatible).sum()),both_het=int((ok&unknown).sum()),
                                    assigned=int((ok&assigned).sum()),fixed=int(fixed.sum()),
                                    compatible=int((fixed&~bad).sum()),contrary=int(bad.sum())))
    save(dest/"transmission.tsv",results)


def pending(groups,h,dest):
    results = []
    for r in rows(dest/"proposals.tsv"):
        for j,arm in enumerate(("primary","strict")):
            selected = (h.cm>=float(r["start_cm"]))&(h.cm<float(r["end_cm"]))
            check(np.array_equal(selected,(h.bp>=int(r["start_bp"]))&(h.bp<=int(r["end_bp"]))),
                  "Pending comparison geometry")
            if j:
                selected &= h.tight
            for k in ("origin","target"):
                a = at(groups["direct"],r[k],len(h.bp))
                v = observed(a,weights(h.post[arm],h.freq,True))
                ok = selected&(a<3)
                results.append(dict(origin=r["origin"],target=r["target"],id=r[k],arm=arm,
                                    n=int(ok.sum()),tv_n=int((ok&h.tv).sum()),
                                    score=fmt(v[ok].sum()),tv=fmt(v[ok&h.tv].sum())))
    save(dest/"pending.tsv",results)
