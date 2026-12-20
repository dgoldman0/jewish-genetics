"""Direct, unphased target likelihoods with linked reference copies at the observed depths."""
import numpy as np
from registry import save, check
from sites import INTERVALS, QUARTERS
from model import posterior, fmt
from predictions import calls

SEED = 1826709
TRIALS = 4096
BATCH = 128


def ratio(ref,alt,p,q):
    # Sum over the proposed copy and its partner. Under background both copy frequencies are p.
    r = np.log(.99)
    e = np.log(.01)
    het = (ref+alt)*np.log(.5)
    when_ref = np.logaddexp(np.log1p(-p)+r*ref+e*alt,np.log(p)+het)
    when_alt = np.logaddexp(np.log(p)+r*alt+e*ref,np.log1p(-p)+het)
    def total(pr):
        with np.errstate(divide="ignore"):
            return np.logaddexp(np.log(pr)+when_alt,np.log1p(-pr)+when_ref)
    return total(q)-total(p)


def score(h,dest):
    scores = []
    for j,arm in enumerate(("primary","strict")):
        a = h.reads[2,:,j]
        clean = (a[:,2]==0)&(a[:,:2].sum(1)>0)
        if j:
            clean &= h.tight
        if not j:
            h.raw = clean
        val = ratio(a[:,0],a[:,1],h.freq,h.post[arm])
        gt = calls(a[:,[1,0,2]])
        pred = h.sure[j]
        for name,(lo,hi) in {**INTERVALS,**QUARTERS}.items():
            span = (h.cm>=lo)&(h.cm<hi)
            use = span&clean
            for subset,sites in (("all",use),("new",use&~(h.panel|h.ongrid)),
                                 ("earlier",use&(h.imp<3))):
                hard = sites&(pred>=0)
                opp = hard&(gt==2*(1-pred))
                scores.append(dict(arm=arm,region=name,subset=subset,n=int(sites.sum()),
                                   reads=int(a[sites,:2].sum()),tv_n=int((h.tv&sites).sum()),
                                   fixed=int(hard.sum()),resolved=int((hard&(gt>=0)).sum()),
                                   contrary=int(opp.sum()),contrary_tv=int((opp&h.tv).sum()),
                                   score=fmt(val[sites].sum()),tv=fmt(val[sites&h.tv].sum())))
    save(dest/"direct.tsv",scores)
    return {r["region"]:float(r["score"]) for r in scores if r["subset"]=="all" and r["arm"]=="primary"}


def simulations(h,dest,actual):
    use = h.raw
    p = h.freq[use]
    hap = h.haps[:,use]
    q0 = h.post["primary"][use]
    depth = h.reads[:,use,0,:2].sum(2)
    rng = np.random.default_rng(SEED)
    picks = np.array([2*rng.choice(503,5,replace=False)+rng.integers(2,size=5) for _ in range(TRIALS)])
    data = {k:[] for k in INTERVALS}
    for i in range(0,TRIALS,BATCH):
        a,b,c,d,e = hap[picks[i:i+BATCH].T]
        src = depth[:2,None]
        alt = rng.binomial(src,.01+.49*(a[None]+np.stack((b,c))))
        q = posterior(src-alt,alt,p)
        n = depth[2]
        off = rng.binomial(n,.01+.49*(d+e))
        on = rng.binomial(n,.01+.49*(a+e))
        vals = np.stack([ratio(n-off,off,p,q),ratio(n-off,off,p,q0),ratio(n-on,on,p,q)])
        for k,(lo,hi) in INTERVALS.items():
            data[k].append(vals[:,:,(h.cm[use]>=lo)&(h.cm[use]<hi)].sum(2))
    peaks,all_trials = [],[]
    for k in INTERVALS:
        all_scores = np.concatenate(data[k],axis=1)
        check(all_scores.shape==(3,TRIALS) and np.isfinite(all_scores).all(),"Controls")
        for i,(a,b,c) in enumerate(all_scores.T):
            all_trials.append(dict(region=k,trial=i,null=fmt(a),fixed=fmt(b),carrier=fmt(c)))
        sim,fixed,strong = np.round(all_scores,7)
        cut1,cut2 = np.quantile([sim,fixed],.95,axis=1,method="higher")
        peaks.append(dict(region=k,n=TRIALS,score=fmt(actual[k]),null_median=fmt(np.median(sim)),
                          null95=fmt(cut1),fixed95=fmt(cut2),null_ge=int((sim>=actual[k]).sum()),
                          fixed_ge=int((fixed>=actual[k]).sum()),carrier_median=fmt(np.median(strong)),
                          carrier_le=int((strong<=actual[k]).sum()),recovered=int((strong>cut1).sum()),
                          over_both=int(actual[k]>max(cut1,cut2))))
    save(dest/"simulations.tsv",all_trials)
    save(dest/"calibration.tsv",peaks)
    print("Conditional benchmarks",peaks,flush=True)
