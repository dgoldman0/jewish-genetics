"""Joint length ascertainment under a three-tip crossover model."""
import numpy as np
from study import CASES,NETWORK,OUT,DATES,PAIRS,read,dump

# Endpoint standard deviation, segment sampling, generation length and sample time.
SCENARIOS={'primary':(.25,'tract',28,0),'exact':(0,'tract',28,0),
           'wider':(.50,'tract',28,0),'locus':(.25,'locus',28,0),
           'short':(.25,'tract',25,0),'long':(.25,'tract',30,0),
           'early':(.25,'tract',28,1250),'late':(.25,'tract',28,1400),
           'exploratory':(1.,'tract',28,0)}
DRAWS=160000
BINS=np.array([.4,.9,1.8,3.5,7])
NCELLS=(len(BINS)+1)**3*4

def segments():
    tables={name:read(NETWORK/f'outputs/{name}.tsv') for name in ('modern','medieval','observed')}
    for c,(burial,_,_,lo,hi,key) in CASES.items():
        obj=next(r for r in tables['observed'] if int(r['segment'])==key)
        a,b=obj['profile_a'],obj['profile_b']
        assert obj['person']==burial
        def covers(r):
            return int(r['chrom'])==c and int(r['start_bp'])<=lo and int(r['end_bp'])>=hi
        modern,=[r for r in tables['modern'] if covers(r) and r['method']=='pool' and
                 r['passes']=='True' and (r['left'],r['right'])==(a,b)]
        rows=[modern]
        for sample in (a,b):
            match,=[r for r in tables['medieval'] if covers(r) and r['person']==burial and r['index']==sample]
            rows.append(match)
        assert max(int(r['start_bp']) for r in rows)==lo and min(int(r['end_bp']) for r in rows)==hi
        start,end=[np.array([float(q[field]) for q in rows]) for field in ('start_cm','end_cm')]
        lengths=end-start
        common=end.min()-start.max()
        assert lengths.min()>=8 and abs(common-float(obj['overlap']))<.002 and common>=4
        # A break on one edge ends two pairwise paths simultaneously.
        left=np.sort(start)[-1]-np.sort(start)[-2]
        right=np.sort(end)[1]-np.sort(end)[0]
        yield dict(chrom=c,modern_cm=lengths[0],italian_medieval_cm=lengths[1],ashkenazi_medieval_cm=lengths[2],
                   overlap_cm=common,shortest_excess_cm=lengths.min()-common,left_gap_cm=left,
                   right_gap_cm=right,minimum_endpoint_shift_cm=max(left,right)/2)

def sample(rng,year,n,sigma,method,gen,stamp):
    # w[i] is the sum of branch lengths isolating tip i. The path
    # joining the other two tips excludes precisely this set of branches.
    offset=(2000-(stamp if stamp else rng.uniform(1250,1400,n)))/gen
    t=(2000-year)/gen
    singleton=rng.integers(0,3,n)
    low=np.where(singleton==2,0,offset)
    s=low+rng.random(n)*(t-low)
    w=np.where(np.arange(3)==singleton[:,None],(2*t-s)[:,None],s[:,None])
    w[:,2]-=offset
    assert w.min()>0
    rate=w.sum(axis=1)/100
    assert np.allclose(rate*100,2*t+s-offset)
    # Importance sample long overlaps. Divide the desired density by
    # the exponential proposal density. A random locus length-biases L.
    common=rng.exponential(5,n)
    weight=5*rate*np.exp((.2-rate)*common)
    if method=='locus':
        weight*=rate*common
    def ends():
        u=rng.random(n)*rate*100
        tip=(u>w[:,0]).astype(int)+(u>w[:,:2].sum(axis=1))
        extra=rng.normal(0,sigma,(n,3))
        rows=np.arange(n)
        # In (01,02,12) order, the pair excluding i has index 2-i.
        extra[rows,2-tip]+=rng.exponential(1/(rate-w[rows,tip]/100))
        return extra
    left,right=ends(),ends()
    pairs=common[:,None]+left+right
    overlap=common+left.min(axis=1)+right.min(axis=1)
    select=(pairs.min(axis=1)>=8)&(overlap>=4)
    if sigma==0:
        assert np.allclose(overlap,pairs.min(axis=1))
    return np.column_stack((pairs[select],overlap[select])),weight[select],weight.mean()

def cell(x):
    # Retain partner order and distinguish a large discrepancy between
    # the shortest pair and the common interval.
    a,b,c=np.searchsorted(BINS,x[:,:3]-8).T
    gap=x[:,:3].min(axis=1)-x[:,3]
    return ((a*6+b)*6+c)*4+np.searchsorted([.15,.5,1.],gap)

def histogram(x,w):
    return np.bincount(cell(x),weights=w,minlength=NCELLS)/w.sum()

def experiment(name,i,targets,n=DRAWS):
    train,test,selection,fit=[],[],[],[]
    sigma,scheme,gen,stamp=SCENARIOS[name]
    for j,year in enumerate(DATES):
        rng=np.random.default_rng(710491+100*i+j)
        x,w,total=sample(rng,year,n,sigma,scheme,gen,stamp)
        train.append(histogram(x,w))
        x,w,check=sample(rng,year,n,sigma,scheme,gen,stamp)
        test.append(histogram(x,w))
        selection.append(dict(scenario=name,year_ce=year,draws=n,sd_cm=sigma,scheme=scheme,
                              generation_years=gen,burial_ce=stamp or 'uniform',normalization=check,
                              selection=w.sum()/n,effective_n=w.sum()**2/(w@w)))
        assert abs(total-1)<.035 and abs(check-1)<.035
        for r in targets:
            obs=np.array([r[k] for k in ('modern_cm','italian_medieval_cm','ashkenazi_medieval_cm','overlap_cm')])
            # Kernel score is a local resemblance measure, not a posterior.
            z=w*np.exp(-.5*np.square((x-obs)/.5).sum(axis=1))
            gap=x[:,:3].min(axis=1)-x[:,3]
            q=w[gap>=r['shortest_excess_cm']]
            fit.append(dict(scenario=name,year_ce=year,chrom=r['chrom'],kernel=z.sum()/w.sum(),
                            effective_n=z.sum()**2/(z@z),tail_overlap=w[x[:,3]>=obs[3]].sum()/w.sum(),
                            gap_tail=q.sum()/w.sum(),gap_hits=len(q),gap_effective_n=q.sum()**2/(q@q) if len(q) else 0.))
    # Use equal prior weights. Split ties, including unoccupied training cells.
    a=np.stack(train)
    best=(a==a.max(axis=0))
    probs=np.stack(test)@(best/best.sum(axis=0)).T
    broad=a.reshape(2,2,-1).mean(axis=1)
    top=(broad==broad.max(axis=0))
    binary=np.stack(test).reshape(2,2,-1).mean(axis=1)@(top/top.sum(axis=0)).T
    return selection,fit,probs,binary

def matrix(c,model,setting,probs,n):
    for i,year in enumerate(DATES):
        yield dict(chrom=c,method=model,setting=setting,year_ce=year,evaluated=n,
                   **{f'call_{k}':v for k,v in zip(DATES,probs[i])},correct=probs[i,i])

def run():
    targets=list(segments())
    dump(OUT/'lengths.tsv',targets)
    selection,fit,out,broad=[],[],[],[]
    for i,name in enumerate(SCENARIOS):
        part,local,probs,binary=experiment(name,i,targets)
        selection.extend(part)
        fit.extend(local)
        out.extend(matrix('both','length',name,probs,DRAWS))
        broad.append(dict(chrom='both',method='length',setting=name,earlier=binary[0,0],
                          later=binary[1,1],accuracy=binary.trace()/2))
        print(name,probs.diagonal().round(3),flush=True)
    dump(OUT/'selection.tsv',selection)
    dump(OUT/'fit.tsv',fit)
    dump(OUT/'length_recovery.tsv',out)
    dump(OUT/'length_binary.tsv',broad)

if __name__=='__main__':
    run()
