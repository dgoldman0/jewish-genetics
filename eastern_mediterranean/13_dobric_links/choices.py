"""Fixed-trio sensitivity to searching for a fourth person in the imputed panels."""
import numpy as np
from evidence import fmt, stats, likelihood, draw, readings, usable, posterior
from register import save, check
from model import weights
from outward import seed, convert


def evaluate(h,groups,views,dest):
    s = seed(h)
    p,q = s.p["primary"],s.q["primary"]
    extra,core = [convert(groups[k],s) for k in ("extra","imputed")]
    masks = np.vstack((extra.g,core.g))<3
    check(masks.shape==(48,334) and len(extra.ids)==22,"Fourth-person masks")
    rng = np.random.default_rng(1813021)
    v = views[s.idx,0]
    depth = np.where(usable(v),v[:,:2].sum(1),0)
    ref = likelihood(v[:,0],v[:,1],p,q)
    actual = ref[~s.left&usable(v)].sum()
    w = np.stack(weights(q,p,False))
    ix = np.arange(len(p))
    trials = []
    for _ in range(128):
        genotype = draw(rng,s.h,64*48,2).sum(0).reshape(64,48,-1)
        ll = w[genotype,ix]*masks
        scores = np.stack([ll[:,:,b].sum(2) for b in (s.left,~s.left)],axis=2)
        i = np.arange(64)
        choices = dict(fixed=(np.zeros(64,int),np.ones(64,int)))
        for n in (22,48):
            top = scores[:,:n]
            winner = top.sum(2).argmax(1)
            best = top.reshape(64,-1).argmax(1)
            choices["full_"+str(n)] = (winner,top[i,winner].argmax(1))
            choices["quarter_"+str(n)] = (best//2,best%2)
        index = np.stack([a for a,_ in choices.values()])
        alt = rng.binomial(depth,.01+.49*genotype[i,index])
        for j in range(len(index)):
            for k in range(j):
                same = index[j]==index[k]
                alt[j,same] = alt[k,same]
        values = likelihood(depth-alt,alt,p,q)
        z = {name:(values[j]*(~s.left==side[:,None])).sum(1)
             for j,(name,(_,side)) in enumerate(choices.items())}
        for j in i:
            trials.append(dict(trial=len(trials),**{k:fmt(u[j]) for k,u in z.items()}))
    save(dest/"fourth_trials.tsv",trials)
    save(dest/"fourth.tsv",[dict(strategy=key,**stats([float(r[key]) for r in trials],actual)) for key in z])
    results = []
    for j,arm in enumerate(("primary","strict")):
        pred = h.sure[j][s.idx]
        good = (pred>=0)&~s.left&(s.strict if j else True)
        for person,raw in (("dobric",s.obs[2,:,j]),("both",views[s.idx,j])):
            gt = readings(raw)
            good &= (gt>=0)&usable(raw)&(gt!=2*(1-pred))
            refs = (s.h[:,good]==pred[good]).all(1)
            results.append(dict(arm=arm,resolved=person,n=int(good.sum()),tv=int((good&s.tv).sum()),
                                reference_n=len(refs),compatible=int(refs.sum())))
    save(dest/"fourth_reference.tsv",results)
