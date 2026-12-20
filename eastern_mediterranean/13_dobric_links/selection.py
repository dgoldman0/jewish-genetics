"""Account for choosing a person and the stronger half after a longer search."""
import numpy as np

from register import SRC, D, rows, check, save
from evidence import draw, stats, fmt, likelihood
from calibrate import draws
from model import weights


def batchscore(g,p,q,single):
    out = np.zeros((len(q),len(g)))
    for i,w in enumerate(weights(q,p,single)):
        out += w@(g==i).astype(float).T
    return out


def prior(h,groups,dest):
    q = draws(h)[0]
    old = rows(SRC/"maxima.tsv")
    ex = rows(SRC/"extra_maxima.tsv")
    r, = [x for x in rows(SRC/"extra.tsv") if x["id"]==D]
    half,full = float(r["right"]),float(r["total"])
    scores = {}
    results,peaks = [],{}
    for key,t in groups.items():
        g = t.g[t.keep&t.ok]
        v = np.stack([batchscore(g[:,u],h.freq[t.ix[u]],q[:,t.ix[u]],t.single)
                      for u in (~h.right[t.ix],h.right[t.ix])],axis=2)
        observed = np.array([float(m[key]) for m in (ex if key=="extra" else old)])
        check(np.allclose(v.sum(2).max(1),observed,atol=5.1e-8,rtol=0),"Prior maxima "+key)
        scores[key] = v
    for scope,keys in (("extra",["extra"]),("imputed",["extra","imputed"]),("search",list(groups))):
        v = np.concatenate([scores[key] for key in keys],axis=1)
        total = v.sum(2)
        best = v[np.arange(len(q)),total.argmax(1)].max(1)
        for name,z in (("full",total.max(1)),("winner_half",best),("any_half",v.max((1,2)))):
            peaks[scope+"_"+name] = z
            results.append(dict(scope=scope,profiles=v.shape[1],choice=name,**stats(z,full if name=="full" else half)))
    save(dest/"selection.tsv",results)
    save(dest/"selection_trials.tsv",(dict(trial=i,**{k:fmt(v[i]) for k,v in peaks.items()}) for i in range(len(q))))


def retest(h,t,dest):
    # Each synthetic person's two masks use the same pair of linked haplotypes.
    # At every trial, follow both the top full score and the top half among all people.
    rng = np.random.default_rng(1801313)
    masks = np.zeros((23,len(h.bp)),bool)
    masks[:,t.ix] = t.g[t.keep&t.ok]<3
    w = np.stack(weights(h.post["primary"],h.freq,False))
    i = np.arange(len(h.bp))
    depth = h.obs[2,:,0,:2].sum(1)
    depth = np.where(h.raw,depth,0)
    trials = []
    choices = ("target","winner_half","any_half")
    for _ in range(64):
        people = draw(rng,h.haps,64*23,2).sum(0).reshape(64,23,-1)
        ll = w[people,i]*masks
        sides = np.stack([ll[:,:,part].sum(2) for part in (~h.right,h.right)],axis=2)
        full = sides.sum(2)
        first = full.argmax(1)
        m = np.arange(len(first))
        best = sides.reshape(len(m),-1).argmax(1)
        chosen = [(np.zeros(len(m),int),np.ones(len(m),int)),
                  (first,sides[m,first].argmax(1)),(best//2,best%2)]
        # Only simulate observations used by at least one strategy. Reuse when winners coincide.
        selected = np.stack([u for u,_ in chosen])
        alt = rng.binomial(depth,.01+.49*people[m,selected])
        for j in range(1,3):
            for k in range(j):
                same = selected[j]==selected[k]
                alt[j,same] = alt[k,same]
        direct = likelihood(depth-alt,alt,h.freq,h.post["primary"])
        vals = {}
        for j,(u,s) in enumerate(chosen):
            vals[choices[j]] = (direct[j]*(h.right[None,:]==s[:,None])).sum(1)
        for a in m:
            trials.append(dict(trial=len(trials),full=fmt(full[a,first[a]]),
                               chosen_half=fmt(sides[a,first[a]].max()),best_half=fmt(sides[a].max()),
                               **{k:fmt(v[a]) for k,v in vals.items()}))
    save(dest/"retest_trials.tsv",trials)
    result = []
    for key in choices:
        values = np.array([float(r[key]) for r in trials])
        result.append(dict(strategy=key,**stats(values,30.6990008)))
    save(dest/"retest.tsv",result)
