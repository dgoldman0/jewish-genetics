"""Search the remaining public arrays and check Bray agreement on an independent grid."""
from regions import *

def required(a,b):
    valid=(a<3)&(b<3)&(np.abs(a-b)!=2)&((a!=1)|(b!=1))
    return np.where(valid,((a==2)|(b==2)).astype('i1'),-1)

def windows(d,q):
    (left,right),core=local(d,q)
    yield 'full',left,right,core
    for a in [*np.arange(left,right-4,1.),right-4]:
        yield 'window',a,a+4,core&(d['cm']>=a-1e-7)&(d['cm']<=a+4+1e-7)

def screen(d,grid,req,g):
    possible=(req>=0)&grid
    called=possible&(g<3)
    miss=called&(g==2*(1-req))
    def count(m):
        return called[:,m].sum(1),miss[:,m].sum(1)
    def score(mask):
        n,bad=count(mask)
        t,b=count(mask&d['tv'])
        h,u=count(mask&~d['search'])
        den=np.broadcast_to(possible[...,mask].sum(-1),n.shape)
        adequate=(n*100>=95*den)&(n>=35)&(t>=5)&(h>=15)
        return adequate,adequate&(bad*100<=n)&(b<=1)&(100*u<=2*h),n,bad,t,b,h,u
    return score

def screen_call(d,q,src,idmap,groups):
    cid=int(q['calls'])
    original=CALLS[cid-1]
    i,j=decode(q['people'])
    pair=samples(d,q)
    req=required(*pair)
    platform=d['gt' if src=='Behar' else 'bg']
    grid=(platform<3).any(0)
    subset=np.arange(len(platform))
    if src=='Behar':
        subset=subset[~np.isin(subset,d['book'][[i,j]])]
    x=platform[subset]
    actual=screen(d,grid,req,x)
    reps=128
    rng=np.random.default_rng(58617+cid)
    h=d['truth']
    idx=rng.random((reps,len(h)//2)).argsort(1)[:,:6]*2+rng.integers(2,size=(reps,6))
    s,u,v,z,a,b=h[idx].transpose(1,0,2)
    known=required(np.where(pair[0]==3,3,s+u),np.where(pair[1]==3,3,s+v))
    mc=x[rng.choice(len(x),size=reps,replace=False)]==3
    pos=screen(d,grid,known,np.where(mc,3,s+z))
    neg=screen(d,grid,known,np.where(mc,3,a+b))
    matched=defaultdict(list)
    validations=[]
    sets=defaultdict(list)
    for scope,l,r,mask0 in windows(d,q):
        tested,passed,*stats=actual(mask0)
        sets[scope].append((tested,passed,pos(mask0)[1],neg(mask0)[1]))
        indices=np.flatnonzero(passed)
        for k in indices:
            idx=int(subset[k])
            track=idmap.get(idx,-1) if src=='Behar' else -1
            panel=groups[idx] if src=='Behar' else 'Ashkenazi'
            n,bad,t,b,h,u=[int(v[k]) for v in stats]
            matched[scope,idx].append(dict(call=cid,array=src,scope=scope,person=idx,panel=panel,roster=track,
                                           start_cm=l,end_cm=r,typed=n,bad=bad,tv=t,tv_bad=b,other=h,other_bad=u))
        if src!='Bray' or len(indices)<2:
            continue
        xp=d['extra_pos']
        left,right=np.interp([l,r],d['cm'],d['bp'])
        outside=(xp>=left-.1)&(xp<=right+.1)
        g=d['extra'][subset[indices]]
        valid=outside&(g<3).all(0)
        op=valid&(g==0).any(0)&(g==2).any(0)
        n,t=valid.sum(),(valid&d['extra_tv']).sum()
        bad,b=op.sum(),(op&d['extra_tv']).sum()
        validations.append(dict(call=cid,scope=scope,start_cm=l,end_cm=r,people=join(subset[indices]),
                              count=len(indices),n=n,bad=bad,tv=t,tv_bad=b,passes=n>=50 and t>=10 and bad*100<=n and b<=1))
    totals=[]
    for scope,records in sets.items():
        tested,passed,true,false=[np.stack(col).any(0).sum() for col in zip(*records)]
        totals.append(dict(call=cid,array=src,scope=scope,searched=len(x),tested=tested,candidates=passed,
                           trials=reps,true=true,false=false,calibrated=true>=.8*reps and false<=.01*reps))
    best=[dict(**min(v,key=lambda r:(r['bad']/r['typed'],-r['typed'],r['start_cm'])),hits=len(v)) for v in matched.values()]
    return totals,best,validations

def run():
    book=table('people',MED)
    names=read(SHARED/'khazar3_public_samples.tsv')
    groups=[r['fine_pop'] if r['broad_group'].endswith('_Jewish') else r['broad_group'] for r in names]
    idmap={}
    for k,r in enumerate(book):
        groups[int(r['row'])]=r['panel']
        idmap[int(r['row'])]=k
    totals=[]
    candidates=[]
    checks=[]
    for region in REGIONS:
        k=region['region']
        d=load(k)
        for q in [q for q in TESTS if q['n_calls']==1 and q['region']==k]:
            for src in ('Behar','Bray'):
                a,b,c=screen_call(d,q,src,idmap,groups)
                totals.extend(a)
                candidates.extend(b)
                checks.extend(c)
    save('carrier_search',totals)
    save('candidates',candidates)
    save('extra_markers',checks,['call','scope','start_cm','end_cm','people','count','n','bad','tv','tv_bad','passes'])
    for src,scope in itertools.product(['Behar','Bray'],['full','window']):
        z=[r for r in totals if r['array']==src and r['scope']==scope]
        print(src,scope,'calibrated',sum(r['calibrated'] for r in z),'of',len(z),
              'candidates',sum(r['candidates'] for r in z),'negatives',sum(r['false'] for r in z))
    print('additional checks',len(checks))

if __name__=='__main__':
    run()
