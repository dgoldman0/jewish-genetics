"""Block f4 sums, constrained projections and delete-block uncertainty."""
from panel import FIT, CHECK, TEST, np

N = len(FIT)
NAMES = FIT+CHECK+TEST


def probes(g):
    return [g[k]-g["Basque"] for k in FIT+CHECK]+[g["Han"]-g[t.split("_")[1]] for t in TEST]


class Sums:
    """Within each 5 cM interval store transition and transversion sums separately."""
    def __init__(self,p,axes,values):
        ok = np.ones(len(p.tv),bool)
        for x in [*axes,*values]:
            ok &= np.isfinite(x)
        i = np.flatnonzero(ok)
        key = 2*p.block[i]+p.tv[i]
        order = np.argsort(key,kind="stable")
        self.i = i[order]
        codes,self.start,self.n = np.unique(key[order],return_index=True,return_counts=True)
        self.labels,self.which = np.unique(codes//2,return_inverse=True)
        self.which = self.which*2+codes%2
        self.axes = np.stack([x[self.i] for x in axes])
        self.totals = np.zeros((2*len(self.labels),),int)
        self.totals[self.which]=self.n
        self.totals = self.totals.reshape(-1,2)

    def project(self,x):
        out = np.zeros((len(self.labels)*2,len(self.axes)))
        out[self.which] = np.add.reduceat(self.axes*x[self.i],self.start,axis=1).T
        return out.reshape(len(self.labels),2,-1)

    def samples(self,matrices):
        for mode in ("all","tv"):
            n = self.totals.sum(axis=1) if mode=="all" else self.totals[:,1]
            use = n>0
            draws = []
            for x in matrices:
                b = (x.sum(axis=1) if mode=="all" else x[:,1])[use]
                draws.append(replicates(n[use],b))
            yield mode,n[use],draws


def replicates(n,b):
    total = b.sum(axis=0)
    return np.vstack((total/n.sum(), (total-b)/(n.sum()-n[:,None])))


def influences(n,x):
    scale = np.sqrt((n.sum()/n-1)/len(n))
    return (x[1:]-x[0])*scale.reshape((-1,)+(1,)*(x.ndim-1))


def se(n,x):
    return np.linalg.norm(influences(n,x),axis=0)


def slope(y,d):
    return (y*d).sum(axis=-1)/(d*d).sum(axis=-1)


def mix(y,donors,fixed=None):
    """Two or three sources expressed as differences from the first source."""
    x = y[:,:N]
    a = donors[0][:,:N]
    w = np.clip(slope(x,a),0,1) if fixed is None else np.full(len(y),fixed)
    if len(donors)==1:
        return np.column_stack((1-w,w)), y-w[:,None]*donors[0]
    b = donors[1][:,:N]
    # The optimum lies inside the triangle or on one of the three edges.
    v = np.clip(slope(x,b),0,1)
    u = np.clip(slope(x-b,a-b),0,1)
    design = np.stack((a,b),axis=2)
    t = design.transpose(0,2,1)
    uncon = np.linalg.solve(t@design,t@x[:,:,None])[:,:,0]
    w1,w2 = uncon.T
    zero = np.zeros(len(w))
    w1,w2 = np.stack([w,zero,u,w1]),np.stack([zero,v,1-u,w2])
    loss = ((x-w1[:,:,None]*a-w2[:,:,None]*b)**2).sum(axis=-1)
    loss[(w1<0)|(w2<0)|(w1+w2>1+1.e-12)] = np.inf
    pick = (loss.argmin(axis=0),np.arange(len(w)))
    w1,w2 = w1[pick],w2[pick]
    return np.column_stack((1-w1-w2,w1,w2)), y-w1[:,None]*donors[0]-w2[:,None]*donors[1]


def summarize(n,mode,panel,target,model,variant,y,donors,fixed=None):
    w,r = mix(y,donors,fixed)
    sd = se(n,r)
    z = r[0]/sd
    err = np.sqrt(np.mean(r[:,N:N+len(CHECK)]**2,axis=1))
    info = dict(panel=panel,target=target,model=model,variant=variant,mode=mode,sites=n.sum(),
                blocks=len(n),weight1=w[0,0],weight2=w[0,1],se2=se(n,w[:,1]),
                weight3=w[0,2] if w.shape[1]==3 else "NA",
                se3=se(n,w[:,2]) if w.shape[1]==3 else "NA",validation_rms=err[0],
                max_validation_z=max(abs(z[N:N+len(CHECK)])))
    for j,key in enumerate(NAMES):
        if j>=N:
            info.update({key:r[0,j],key+"_se":sd[j],key+"_z":z[j]})
    return info,err
