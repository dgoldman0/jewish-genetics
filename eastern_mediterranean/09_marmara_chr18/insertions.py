"""Recovery of embedded copies and false calls at the measured chromosome 18 depths."""
from types import SimpleNamespace as NS

import numpy as np

from core import C, START, WIDTH, BOUNDS, TESTS, N, LENGTHS, percentile, rounded, save, check
from signals import search_arrays, lower_scores


def cases():
    yield "background",0.,0.
    for length in LENGTHS:
        yield "left",0.,length
        lo = np.floor((WIDTH-length)*2)/4
        yield "central",lo,lo+length
    yield "full",0.,WIDTH


def dosage(obs,na,nb):
    # Vectorize the pinned diploid likelihood over observations, with the same 1% caller.
    def likelihood(n,k):
        return np.moveaxis(obs.model.likelihood(k,np.broadcast_to(n,k.shape)),0,1)
    x,y = likelihood(obs.dx,na),likelihood(obs.dy,nb)
    def marginal(matrix):
        return np.einsum("ijm,bim,bjm->bm",matrix,x,y)
    return np.log(marginal(obs.matrix[1])/marginal(obs.matrix[0])).clip(-3,3)


def trials(obs,loc,lo,hi,error,seed):
    rng = np.random.default_rng(seed)
    scores = []
    share = (obs.cm>=lo)&(obs.cm<hi)
    for _ in range(N//64):
        f = rng.beta(obs.a+.5,obs.b+.5,size=(64,len(obs.a)))
        u,v,w,r = (rng.random((4,*f.shape))<f).astype("i1")
        w[:,share] = u[:,share]
        x = rng.binomial(obs.dx,error+(.5-error)*(u+v))
        y = rng.binomial(obs.dy,error+(.5-error)*(w+r))
        values = dosage(obs,x,y)
        if not scores:
            check(np.allclose(values[0],obs.model.diploid(obs,x[0],y[0]),atol=1e-10,rtol=0),"Diploid model")
        scores.append(lower_scores(values,obs.first,loc)[0])
    return np.concatenate(scores)


def simulate(d,z,ctrl,dest):
    ii,loc = search_arrays(z,C,START)
    obs = NS(a=z.a[ii],b=z.b[ii],dx=z.dx[ii],dy=z.dy[ii],cm=z.cm[ii]-START,
             first=z.first[ii],matrix=z.matrix[:,:,:,ii],model=d.model)
    actual = ctrl[0]
    empirical = percentile([r["best"] for r in ctrl[1:] if r["matched"]])
    out = []
    for j,error in enumerate((.01,.02)):
        for h,(mode,lo,hi) in enumerate(cases()):
            seed = 199100+j*100+h
            vals = trials(obs,loc,lo,hi,error,seed)
            check(vals.shape==(N,len(BOUNDS)) and np.isfinite(vals).all(),"Recovery")
            s = vals[:,:len(TESTS)].max(1)
            if mode=="background":
                threshold = percentile(s[:N//2])
                vals,s = vals[N//2:],s[N//2:]
            test = vals[:,:len(TESTS)]
            where = BOUNDS[np.argmax(test,axis=1)]
            a,b = where.T
            overlap = np.maximum(0,np.minimum(b,hi)-np.maximum(a,lo))
            found = (2*overlap>=hi-lo)&(2*overlap>=b-a)
            out.append(dict(mode=mode,error=error,seed=seed,start=START+lo,end=START+hi,length=hi-lo,
                            runs=len(s),threshold=rounded(threshold),empirical=empirical,
                            median=rounded(np.median(s)),p05=rounded(np.quantile(s,.05)),
                            p95=rounded(np.quantile(s,.95)),above=int((s>threshold).sum()),
                            localized=int((found&(s>threshold)).sum()),above_empirical=int((s>empirical).sum()),
                            localized_empirical=int((found&(s>empirical)).sum()),median_length=float(np.median(b-a)),
                            at_least_best=int((s>=actual["best"]).sum()),
                            at_least_first=int((vals[:,len(TESTS)]>=actual["first"]).sum()),
                            at_least_full=int((vals[:,-1]>=actual["full"]).sum())))
    save(dest/"insertions.tsv",out)
