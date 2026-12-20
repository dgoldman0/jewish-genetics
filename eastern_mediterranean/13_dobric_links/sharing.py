"""Marginalize linked-copy hypotheses at each position. Benchmark the sums on intact donor copies."""
from itertools import product

import numpy as np

from register import check, save
from evidence import draw, fmt, stats

# Order is Zeytinliada, İznik, Dobrić. Repeated integers represent the same chromosome.
MODELS = {
    "common": ((0,1),(0,2),(0,3)),
    "independent": ((0,1),(2,3),(4,5)),
    "ZI": ((0,1),(0,2),(3,4)),
    "ZD": ((0,1),(3,4),(0,2)),
    "ID": ((3,4),(0,1),(0,2)),
    "Z_two": ((0,1),(0,2),(1,3)),
    "I_two": ((0,2),(0,1),(1,3)),
    "D_two": ((0,2),(1,3),(0,1)),
    "triangle": ((0,1),(0,2),(1,2)),
}


def joint(p,pattern):
    """Distribution of all 27 ordered genotype triples under the specified copy assignments."""
    n = np.max(pattern)+1
    bits = np.array(list(product((0,1),repeat=n)))
    index = bits[:,pattern].sum(2)@np.array([9,3,1])
    w = bits.sum(1)[:,None]
    prob = p**w*(1-p)**(n-w)
    out = np.zeros((27,len(p)))
    np.add.at(out,index,prob)
    check(np.allclose(out.sum(0),1),"Normalized genotype probabilities")
    return out.T


def genolik(ref,alt):
    lr,le,lh = np.log(.99),np.log(.01),np.log(.5)
    z = np.stack((lr*ref+le*alt,lh*(ref+alt),lr*alt+le*ref),axis=-1)
    return np.exp(z-z.max(-1,keepdims=True))


def marginal(ref,alt,priors):
    a,b,c = genolik(ref,alt)
    data = a[..., :,None,None]*b[...,None,:,None]*c[...,None,None,:]
    data = data.reshape(*a.shape[:-1],27)
    score = np.einsum("...ij,ijk->...ik",data,priors)
    check((score>0).all(),"Finite site likelihoods")
    return np.log(score)


def comparison(h,dest):
    m = h.selected
    p = h.freq[m]
    obs = h.obs[:,m]
    prior = np.stack([joint(p,v) for v in MODELS.values()],axis=-1)
    labels = list(MODELS)
    quarters,drawn = [],[]
    data,detail = [],[]
    for j,arm in enumerate(("primary","strict")):
        valid = h.strict[m] if j else np.ones(len(p),bool)
        z = marginal(obs[:,:,j,0],obs[:,:,j,1],prior)
        for scope,s in (("right",valid),("tv",valid&h.tv[m]),("quarter3",valid&(h.cm[m]<53.5)),
                        ("quarter4",valid&(h.cm[m]>=53.5))):
            sums = z[s].sum(0)
            if scope.startswith("quarter") and j==0:
                quarters.append(sums[0]-sums[labels.index("ZI")])
            if j==0 and scope=="right":
                actual = sums[0]-sums
            for name,x in zip(labels,sums):
                data.append(dict(arm=arm,region=scope,model=name,sites=int(s.sum()),
                                 vs_independent=fmt(x-sums[1]),common_minus=fmt(sums[0]-x)))
    save(dest/"sharing.tsv",data)
    rng = np.random.default_rng(1813004)
    depth = obs[:,:,0,:2].sum(2)[:,None]
    scores = {}
    for a,(label,pattern) in enumerate(MODELS.items()):
        draws = []
        for _ in range(8):
            hap = draw(rng,h.haps[:,m],128,np.max(pattern)+1)
            dose = hap[np.array(pattern)].sum(1)
            alt = rng.binomial(depth,.01+.49*dose)
            ll = marginal(depth-alt,alt,prior)
            if label=="common":
                delta = ll[:,:,0]-ll[:,:,labels.index("ZI")]
                drawn.append(np.stack([delta[:,s].sum(1) for s in (h.cm[m]<53.5,h.cm[m]>=53.5)],axis=1))
            ll = ll.sum(1)
            draws.append(ll)
        z = np.vstack(draws)
        scores[label] = z
        for i,x in enumerate(z):
            detail.append(dict(truth=label,trial=i,**{k:fmt(v) for k,v in zip(labels,x[0]-x)}))
    save(dest/"sharing_trials.tsv",detail)
    controls = []
    for i,name in enumerate(labels):
        z = scores[name]
        delta = z[:,0]-z[:,i]
        full = scores["common"]
        controls.append(dict(model=name,**stats(delta,actual[i]),best_common=int((z.argmax(1)==0).sum()),
                             best_true=int((z.argmax(1)==i).sum()),
                             common_median=fmt(np.median(full[:,0]-full[:,i])),
                             common_le=int(((full[:,0]-full[:,i])<=actual[i]).sum())))
    save(dest/"sharing_controls.tsv",controls)
    q3,q4 = np.vstack(drawn).T
    save(dest/"intact_trials.tsv",(dict(trial=i,quarter3=fmt(x),quarter4=fmt(y))
                                   for i,(x,y) in enumerate(zip(q3,q4))))
    save(dest/"intact.tsv",(dict(quarter=3+i,common_minus_pair=fmt(x),trials=len(q3),
                                 le=int((values<=x).sum()),either_le=int((np.minimum(q3,q4)<=x).sum()))
                             for i,(x,values) in enumerate(zip(quarters,(q3,q4)))))
    phase(h,dest)


def phase(h,dest):
    rows = []
    for j,arm in enumerate(("primary","strict")):
        exp = h.sure[j]
        for name,use in (("right",h.right),("quarter3",h.right&(h.cm<53.5)),("quarter4",h.cm>=53.5)):
            span = use&(h.dose<3)&(exp>=0)&(h.tight if j else True)
            for kind,m in (("all",span),("tv",span&h.tv)):
                bad = (h.dphase[:,m]!=exp[m]).astype(int)
                counts = bad.sum(1)
                prefix = np.pad(bad.cumsum(1),((0,0),(1,0)))
                change = prefix+(counts[:,None]-prefix)[::-1]
                rows.append(dict(arm=arm,region=name,kind=kind,n=int(m.sum()),copy1=int(counts[0]),
                                 copy2=int(counts[1]),one_switch=int(change.min()),
                                 either=int(bad.all(0).sum())))
    save(dest/"switch.tsv",rows)
