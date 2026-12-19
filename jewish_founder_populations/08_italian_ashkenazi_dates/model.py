"""Two-population pair hazards and simulated panels with a time transect."""
import itertools
import numpy as np
from panel import OUT,EDGES,LENGTHS,GROUPS,N,KINDS,FAMILIES,read,pairs

TMAX=300
FEATURES=tuple(f'b{k}' for k in EDGES)+('matched','people','max_load')
W=len(FEATURES)
EXPANDED=dict(I=40,A=72,E=12)

def calibration():
    data=read(OUT/'calibration.tsv')
    for mask in KINDS:
        for label in ('background','implant'):
            for length in LENGTHS:
                rows=[r for r in data if (r['mask'],r['type'],int(r['truth']))==(mask,label,length)]
                assert sorted(int(r['chrom']) for r in rows)==[1,6,12,22]
                n=sum(int(r['trials']) for r in rows)
                vals=[sum(int(r['n'+str(k)]) for r in rows) for k in EDGES]
                assert n==500 and n>=vals[0] and vals==sorted(vals,reverse=True)
                yield dict(mask=mask,type=label,truth=length,trials=n,
                           **{'n'+str(k):v for k,v in zip(EDGES,vals)})

def kernel():
    # Expected tract counts above each true length, per chromosome copy pair.
    # Each chromosome contributes two end effects combined in the constant 1.
    size=np.array([float(r['cm'])/100 for r in read(OUT/'alignment.tsv')])
    l=np.array(LENGTHS)
    limits=np.r_[3,(l[1:]+l[:-1])/2]/100
    span=np.maximum(size[:,None]-limits,0)
    b=np.arange(2*TMAX+1)[:,None]
    tail=np.exp(-b*limits)*((span>0).sum(0)+b*span.sum(0))
    mass=tail-np.column_stack([tail[:,1:],np.zeros(len(b))])
    assert mass.min()>=-1e-13 and len(size)==22
    result=[]
    for mask in KINDS:
        rates=np.array([[q['n'+str(k)]/q['trials'] for k in EDGES] for q in calibration()
                        if q['mask']==mask and q['type']=='implant'])
        result.append(4*mass@(rates-np.column_stack([rates[:,1:],np.zeros(len(l))])))
    return np.stack(result)

def settings(rng,n,scenario):
    fixed=scenario=='known'
    def logrange(low,high):
        return np.exp(rng.uniform(np.log(low),np.log(high),n)) if not fixed else np.full(n,np.sqrt(low*high))
    def vary(low,high):
        return rng.uniform(low,high,n) if not fixed else np.full(n,(low+high)/2)
    years=vary(25,30)
    medieval=vary(1301,1389)
    old_n=logrange(100,5000)
    n0=np.stack([logrange(3000,50000),logrange(20000,200000)],axis=1)
    bottleneck=np.stack([logrange(200,3000),logrange(100,1000)],axis=1)
    deeper=np.stack([logrange(500,5000),logrange(500,5000)],axis=1)
    start=np.rint(vary(21,25)).astype(int)
    end=np.rint(vary(31,36)).astype(int)
    config=dict(years=years,age=np.rint((2000-medieval)/years).astype(int),ancestral=old_n,
                modern=n0,bottle=bottleneck,deep=deeper,start=start,end=end,
                individual=vary(.1,.85),pair=vary(.1,1.1))
    if scenario=='short':
        start=rng.integers(24,30,n)
        config.update(start=start,end=start+rng.integers(0,6,n),base=np.stack([
            logrange(700,3000),logrange(1500,10000)],axis=1))
    return config

def scenario_times(rng,family,par):
    years=par['years']
    n=len(years)
    era=((200,500),(500,900),(900,1200),(200,500),(200,500))[family]
    split=np.rint((2000-rng.uniform(*era,n))/years).astype(int)
    if family==4:
        pulse=np.rint((2000-rng.uniform(1450,1750,n))/years).astype(int)
        frac=rng.uniform(.005,.15,n)
        source=rng.integers(0,2,n)
    elif family==3:
        pulse=np.rint((2000-rng.uniform(900,1200,n))/years).astype(int)
        frac=rng.uniform(.05,.35,n)
        source=rng.integers(0,2,n)
    else:
        pulse=split.copy()
        frac=source=np.zeros(n)
    assert np.all(split>=pulse) and np.all((pulse>par['age'])==(family!=4))
    return split,pulse,frac,source

def expected(par,history,kernels):
    """Exact first-coalescence probabilities in the assumed pair model."""
    split,pulse,f,src=history
    age=par['age']
    n=len(age)
    t=np.arange(1,TMAX+1)[None,:]
    # At the pulse each ancestral lineage from src changes branch independently.
    pi=1-f*(src==0)
    pa=f*(src==1)
    to_i={'I':pi,'A':pa,'E':np.where(pulse>age,pa,0.)}
    # Precompute cumulative log survival in each isolated branch.
    survival=[]
    for i in (0,1):
        nb=par['bottle'][:,i,None]
        now=par['modern'][:,i,None]
        ne=np.where(t>par['end'][:,None],par['deep'][:,i,None],
                    nb*(now/nb)**np.maximum(0,1-t/par['start'][:,None]))
        if 'base' in par:
            base=par['base'][:,i,None]
            ne=np.where(t<par['start'][:,None],base*(now/base)**(1-t/par['start'][:,None]),ne)
        survival.append(np.column_stack([np.zeros(n),np.cumsum(np.log1p(-.5/ne),axis=1)]))
    a=np.arange(n)
    result=[]
    # Index t counts generations before modern sampling. Only the part
    # of the tree older than both samples can contain their common node.
    for group in GROUPS:
        i,j=group
        count=group.count('E')
        entry=age if count else np.zeros(n,int)
        before=(i=='I')==(j=='I')
        base=survival[int(i!='I')]
        first=base[a,entry]
        stop=np.maximum(entry,pulse-1)
        last=split-1
        p=np.exp(base[a,stop]-first) if before else np.ones(n)
        times=np.arange(0,TMAX+1)[None,:]
        remaining=np.ones((n,TMAX+1))
        if before:
            remaining=np.exp(np.minimum(base-first[:,None],0))
        if np.any(f):
            same_i=to_i[i]*to_i[j]
            same_a=(1-to_i[i])*(1-to_i[j])
            mixed=1-same_i-same_a
            interim=mixed[:,None]+sum(w[:,None]*np.exp(s-s[a,stop,None])
                                      for w,s in zip((same_i,same_a),survival))
            remaining=np.where(times>stop[:,None],p[:,None]*interim,remaining)
        deep=remaining[a,last,None]*np.exp((times-last[:,None])*np.log1p(-.5/par['ancestral'][:,None]))
        remaining=np.where(times>=split[:,None],deep,remaining)
        prob=remaining[:,:-1]-remaining[:,1:]
        assert prob.min()>-1e-12
        weights=np.zeros((n,len(EDGES)))
        for shift in np.unique(entry):
            ix=entry==shift
            path=2*np.arange(shift+1,TMAX+1)-count*shift
            weights[ix]=prob[ix,shift:]@kernels[count,path]
        result.append(weights)
    return np.stack(result,axis=1)

def indices(group,sizes):
    a,b=group
    return np.array(list(itertools.combinations(range(sizes[a]),2) if a==b else
                         itertools.product(range(sizes[a]),range(sizes[b])))).T

def shape_features(matrix,group,sizes):
    # Matrix axes are panel, pair and length bin.
    u,v=indices(group,sizes)
    a,b=group
    totals=matrix.sum(axis=2)
    counts=matrix.sum(axis=1)
    members=np.zeros((len(matrix),sizes[a]+(sizes[b] if a!=b else 0)),int)
    for ind in (u,v+(sizes[a] if a!=b else 0)):
        for k in np.unique(ind):
            members[:,k]+=totals[:,ind==k].sum(axis=1)
    return np.column_stack((counts,(totals>0).sum(axis=1),(members>0).sum(axis=1),members.max(axis=1)))

def draw(rng,rates,par,sizes):
    n=len(rates)
    def random_effect(cv,m):
        return rng.gamma(cv[:,None]**-2,cv[:,None]**2,size=(n,m))
    shared={g:random_effect(par['individual'],sizes[g]) for g in sizes}
    rows=[]
    for d,group in enumerate(GROUPS):
        i,j=group
        u,v=indices(group,sizes)
        multiplier=shared[i][:,u]*shared[j][:,v]*random_effect(par['pair'],len(u))
        matrix=rng.poisson(rates[:,d,None,:]*multiplier[:,:,None])
        rows.append(shape_features(matrix,group,sizes))
    return np.stack(rows,axis=1)

def simulate(seed,n,setting='primary',sizes=N):
    rng=np.random.default_rng(seed)
    k=kernel()
    panels=[]
    fixed=[]
    means=[]
    labels=np.arange(5 if setting=='short' else 4)
    for family in labels:
        for first in range(0,n,128):
            batch=min(128,n-first)
            par=settings(rng,batch,setting)
            rates=expected(par,scenario_times(rng,family,par),k)
            if setting=='loss':
                rates[:,3:5]*=.75
                rates[:,5]*=.75**2
            if setting=='long':
                rates[:,:,:2]=0
            means.append(rates*pairs(sizes)[None,:,None])
            q=rates[:,0]/rates[:,0].sum(axis=1,keepdims=True)
            fixed.append(rng.multinomial(56,q))
            panels.append(draw(rng,rates,par,sizes))
    return np.concatenate(panels),np.concatenate(fixed),np.repeat(labels,n),np.concatenate(means)
