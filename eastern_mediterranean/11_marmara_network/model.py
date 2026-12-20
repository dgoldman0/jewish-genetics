"""Conditional read probabilities for one shared chromosome, integrated over the other copies."""
from types import SimpleNamespace as NS
import numpy as np

from materials import MID, check

TRIALS = 1024
SEED = 1805125
ARMS = ("primary","strict","global")
COHORTS = ("direct","AA","BB","imputed")


def posterior(ref,alt,p):
    """The leading axis indexes the two sources. All trailing axes broadcast over sites."""
    a,b = np.log(.99),np.log(.01)
    het = (ref+alt)*np.log(.5)
    lp,lr = np.log(p),np.log1p(-p)
    yes = lp+np.logaddexp(lp+alt*a+ref*b,lr+het).sum(axis=0)
    no = lr+np.logaddexp(lr+ref*a+alt*b,lp+het).sum(axis=0)
    return np.exp(yes-np.logaddexp(no,yes))


def weights(q,p,single):
    """Per-observation log likelihood ratios after a symmetric 1% error channel."""
    q,p = .01+.98*q,.01+.98*p
    if single:
        return np.log((2-p-q)/(2*(1-p))),np.log((q+p)/(2*p))
    return np.log((1-q)/(1-p)),np.log((q*(1-p)+p*(1-q))/(2*p*(1-p))),np.log(q/p)


def observed(g,w):
    score = np.zeros(g.shape)
    for i,v in enumerate(w):
        score += (g==i)*v
    return score


def enough(n,left,tv):
    return (n>=40)&(left>=10)&(n-left>=10)&(tv>=8)


def fmt(x):
    return "%.7f"%float(x)


def group(name,ids,genotypes,include,clear,loci,cm,tv,review):
    single = name=="direct"
    use = np.any(genotypes<3,axis=0)
    ix = np.flatnonzero(use)
    g = np.ascontiguousarray(genotypes[:,ix])
    check(len(ids)==len(g)==len(set(ids)) and not (single and (g==2).any()),"Target axis")
    valid = g<3
    n = valid.sum(1)
    left = valid[:,cm[ix]<MID].sum(1)
    trans = valid[:,tv[ix]].sum(1)
    return NS(name=name,ids=ids,ix=ix,g=g,keep=np.asarray(include,bool),clear=np.asarray(clear,bool),
              single=single,loci=loci[ix],review=review,ok=enough(n,left,trans))


def measure(t,h,arm):
    ix = t.ix
    use = h.tight[ix] if arm=="strict" else np.ones(len(ix),bool)
    p = h.world if arm=="global" else h.freq
    p,q = p[ix],h.post[arm][ix]
    pred = h.sure[int(arm=="strict")][ix]
    g = np.where(use,t.g,3)
    valid = g<3
    left,tv,outside = h.cm[ix]<MID,h.tv[ix],~h.panel[ix]
    w = weights(q,p,t.single)
    vals = observed(g,w)
    n = valid.sum(1)
    ln = valid[:,left].sum(1)
    nt = valid[:,tv].sum(1)
    hard = valid & (pred>=0)
    bad = hard & ((g!=pred) if t.single else (g==2*(1-pred)))
    result = dict(n=n,left_n=ln,tv_n=nt,covered=enough(n,ln,nt).astype(int),fixed=hard.sum(1),
                  contrary=bad.sum(1),contrary_tv=bad[:,tv].sum(1),outside_n=valid[:,outside].sum(1),
                  total=vals.sum(1),left=vals[:,left].sum(1),right=vals[:,~left].sum(1),
                  tv=vals[:,tv].sum(1),outside=vals[:,outside].sum(1))
    if t.name=="imputed":
        phase = np.where(valid[:,None,:],h.phase[:,:,ix],3)
        check(np.array_equal(phase.sum(1)[valid],g[valid]),"Diploid calls and phase disagree")
        phased = observed(phase,(w[0],w[2]))
        result.update(copy1=phased[:,0].sum(1),copy2=phased[:,1].sum(1),
                      errors1=(hard&(phase[:,0]!=pred)).sum(1),errors2=(hard&(phase[:,1]!=pred)).sum(1))
        result["fixed_left"] = hard[:,left].sum(1)
        for j in (0,1):
            mismatch = hard&(phase[:,j]!=pred)
            result[f"errors{j+1}_left"] = mismatch[:,left].sum(1)
            result[f"errors{j+1}_tv"] = mismatch[:,tv].sum(1)
            result[f"copy{j+1}_left"] = phased[:,j,left].sum(1)
            result[f"copy{j+1}_right"] = phased[:,j,~left].sum(1)
    if arm=="primary":
        check(np.array_equal(t.ok,result["covered"]),"Coverage")
    return result


def positive(r,prefix=""):
    return bool(int(r[prefix+"covered"])) and all(float(r[prefix+k])>0 for k in ("total","left","right","tv"))


def score_rows(t,h):
    data = {arm:measure(t,h,arm) for arm in ARMS}
    for i,name in enumerate(t.ids):
        r = dict(cohort=t.name,id=name,representative=int(t.keep[i]),review=t.review[i],clear=int(t.clear[i]))
        for arm,v in data.items():
            prefix = "" if arm=="primary" else arm+"_"
            keys = (v if arm!="global" else ("covered","total","left","right","tv"))
            for key in keys:
                value = v[key][i]
                r[prefix+key] = int(value) if v[key].dtype.kind in "iu" else fmt(value)
        r["primary_positive"] = int(positive(r))
        r["stable"] = int(all(positive(r,u) for u in ("","strict_","global_")))
        yield r
