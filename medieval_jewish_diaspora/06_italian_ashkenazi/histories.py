"""Conditional distribution of lengths with chromosome ends and empirical capture rates."""
from itertools import product
import numpy as np
from scipy.stats import binom
from common import rows,save,LENGTHS,PANELS

T = np.arange(1,1501)
REPS = 10000
SPLITS = (35,32,45)
ANCESTRAL = (2000,1000,5000)
FOUNDER = (350,700)


def counts(chromosomes,rate):
    # Exact bin masses integrated from the expected numbers above each boundary.
    bins = np.r_[4,(np.array(LENGTHS[:-1])+LENGTHS[1:])/2]/100
    excess = np.maximum(0,chromosomes[:,None]-bins)
    lam = 2*T[:,None]
    above = np.exp(-lam*bins)*((excess>0).sum(0)+lam*excess.sum(0))
    masses = above-np.column_stack([above[:,1:],np.zeros(len(T))])
    assert masses.min()>-1e-12
    return masses@rate


def hazard(split,ancestral,founder,entry):
    shared = 1/(2*ancestral)
    earlier = np.where((T>=26)&(T<=30),.5/founder,.5/10000)
    q = np.where(T>=split,shared,np.where(T>=entry,earlier,0))
    return q*np.r_[1.,np.cumprod(1-q)[:-1]]


def measured():
    r = next(r for r in rows("totals") if r["method"]=="pool" and r["panel"]=="Italy" and r["side"]=="both")
    n,obs = int(r["n8"]),int(r["n12"])
    chrom = np.array([float(x["cm"])/100 for x in rows("map")])
    insert = {int(x["truth"]):x for x in rows("capture") if x["kind"]=="insert"}
    rates = np.array([[int(insert[c][k])/int(insert[c]["trials"]) for k in ("n8","n12")] for c in LENGTHS])
    return n,obs,chrom,rates


def simulate():
    n,obs,chrom,rates = measured()
    at_age = counts(chrom,rates)
    rng = np.random.default_rng(121206)
    for split,ancestral,founder in product(SPLITS,ANCESTRAL,FOUNDER):
        older = hazard(split,ancestral,founder,split)@at_age
        p0 = older[1]/older[0]
        cutoff = int(binom.ppf(.95,n,p0))+1
        scenarios = [(0,0.)]+list(product([12,20,26],[.05,.15,.30]))
        for entry,weight in scenarios:
            recent = hazard(split,ancestral,founder,entry)@at_age
            estimate = (1-weight)*older+weight*recent
            p = estimate[1]/estimate[0]
            x = rng.binomial(n,p,REPS)
            yield dict(split=split,ancestral=ancestral,founder=founder,entry=entry,weight=weight,
                       segments=n,observed=obs,expected_tail=p,cutoff=cutoff,trials=REPS,
                       equal=int((x==obs).sum()),at_least=int((x>=obs).sum()),
                       detected=int((x>=cutoff).sum()),power=(x>=cutoff).mean(),
                       exact_observed_or_more=binom.sf(obs-1,n,p),exact_power=binom.sf(cutoff-1,n,p))


def decisions(sims):
    cal = {int(r["truth"]):r for r in rows("capture") if r["kind"]=="insert"}
    checks = {}
    checks["recovery"] = int(cal[10]["n8"])>=700 and int(cal[16]["n12"])>=700
    checks["continuity"] = all(int(r["observed"])>int(r["maximum"]) for r in rows("continuity") if r["field"]=="n8")
    main = [r for r in rows("totals") if r["panel"] in PANELS and r["method"]=="pool" and r["side"]=="both"]
    checks["enough"] = all(int(r["n8"])>=10 for r in main)
    checks["regional"] = all(float(r["p"])<=.025 for r in rows("tests") if r["metric"]=="tail")
    checks["long_rate"] = all(float(r["difference"])>0 for r in rows("tests") if r["metric"]=="long_pair")
    sensitivity = rows("sensitivity")
    for method in ["regularized","keep","participant","chromosome","pair_limit"]:
        groups = {}
        for r in sensitivity:
            if r["test"]==method:
                groups.setdefault(r["value"],{})[r["panel"]]=r["tail"]
        checks[method] = bool(groups) and all("NA" not in v.values() and
                         float(v["Italy"])>max(float(v[k]) for k in PANELS[1:]) for v in groups.values())
    checks["older_tail"] = all(r["at_least"]<.05*REPS for r in sims if not r["entry"])
    checks["support_later"] = all(checks.values())
    checks["power_at_15pct_20_gen"] = all(r["power"]>=.8 for r in sims if r["weight"]==.15 and r["entry"]==20)
    return checks


if __name__=="__main__":
    sims = list(simulate())
    save("scenarios",sims)
    save("decisions",[decisions(sims)])
