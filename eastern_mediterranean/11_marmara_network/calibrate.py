"""Search-wide controls retaining the same variants, target masks and linked donor chromosomes."""
import numpy as np

from materials import MID, NAMES, check, save
from model import TRIALS, SEED, COHORTS, weights, posterior, observed, fmt


def draws(h):
    rng = np.random.default_rng(SEED)
    picks = np.array([2*rng.choice(len(h.haps)//2,4,replace=False)+rng.integers(2,size=4)
                      for _ in range(TRIALS)])
    a,b,c,d = h.haps[picks.T]
    depth = h.reads[:,:,0,:2].sum(2)[:,None,:]
    alt = rng.binomial(depth,.01+.49*(a[None]+np.stack((b,c))))
    q = posterior(depth-alt,alt,h.freq)
    single = np.where(rng.integers(2,size=a.shape),a,d) ^ (rng.random(a.shape)<.01)
    pair = (a^(rng.random(a.shape)<.01))+(d^(rng.random(d.shape)<.01))
    check(single.max()<=1 and pair.max()==2 and q.shape==a.shape,"Injected calls")
    return q,single,pair


def maxima(t,h,q):
    g = t.g[t.keep&t.ok]
    check(len(g)>0,("No assessable comparison",t.name))
    # Sum the score for each genotype class over its actual observed sites.
    v = weights(q[:,t.ix],h.freq[t.ix],t.single)
    out = np.zeros((TRIALS,len(g)))
    for i,terms in enumerate(v):
        out += terms@(g==i).astype(float).T
    for j in (0,TRIALS-1):
        single = observed(g,[k[j] for k in v]).sum(1)
        check(np.allclose(out[j],single,atol=1e-9,rtol=0),t.name)
    return out.max(1)


def threshold(z):
    return float(np.quantile(z,.95,method="higher"))


def power(t,h,targets,q,single,pair,own,global_max):
    ix = t.ix
    values = single if t.single else pair
    total = observed(values[:,ix],weights(q[:,ix],h.freq[ix],t.single))
    for name in targets:
        j = t.ids.index(name)
        keep = t.g[j]<3
        n = int(keep.sum())
        pieces = [h.cm[ix]<MID,h.cm[ix]>=MID,h.tv[ix]]
        positive = np.stack([total[:,keep&part].sum(1)>0 for part in pieces]).all(0)
        sums = total[:,keep].sum(1)
        real = observed(t.g[j],weights(h.post["primary"][ix],h.freq[ix],t.single)).sum()
        ok = t.ok[j]
        yield dict(cohort=t.name,id=name,trials=TRIALS,n=n,covered=int(ok),
                   observed=fmt(real),negative=int((sums<0).sum()),at_or_below=int((sums<=real).sum()),
                   positive_parts=int(positive.sum()),median=fmt(np.median(sums)),
                   over_cohort=int((sums>threshold(own)).sum()),
                   over_search=int((sums>threshold(global_max)).sum()),
                   recovered=int((ok&positive&(sums>threshold(global_max))).sum()))


def evaluate(groups,h,entries,dest):
    q,single,pair = draws(h)
    peak = {key:maxima(groups[key],h,q) for key in COHORTS}
    peak["search"] = np.maximum.reduce(list(peak.values()))
    save(dest/"maxima.tsv",(dict(trial=i,**{k:fmt(a[i]) for k,a in peak.items()}) for i in range(TRIALS)))
    subjects = {"direct":NAMES,"imputed":NAMES,"BB":[v[k] for v in entries for k in ("a","b")]}
    tests = [r for k,ids in subjects.items()
             for r in power(groups[k],h,ids,q,single,pair,peak[k],peak["search"])]
    save(dest/"power.tsv",tests)
    print("Maximum score cutoffs",{k:fmt(threshold(v)) for k,v in peak.items()},flush=True)
