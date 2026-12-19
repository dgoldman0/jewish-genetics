"""Two lineage transitions and nested chromosome predictions with common participants."""
import numpy as np
from background import (OLD,OUT,WORK,BLOCKS,GROUPS,BACKGROUND,TARGET,EDGES,HIST,N,TMAX,
                        SPLIT,TRAIN,TEST,kernel,frozen,scenario_times,model,expected,batches)

def histories(rng,family,par):
    split,pulse,f,src=scenario_times(rng,min(family,4),par)
    events=[]
    if family>=3:
        events.append((pulse,f,src))
    if family==5:
        _,p,w,b=scenario_times(rng,3,par)
        assert (pulse<par['age']).all() and (p>par['age']).all() and (p<split).all()
        events.append((p,w,b))
    return split,events

def move(states,ix,frac,side,active):
    # Each uncoalesced lineage on a transferring branch moves independently.
    # State axes encode branch membership of the two labelled lineages.
    for branch in [0,1]:
        sel=ix[side[ix]==branch]
        if len(sel)==0:
            continue
        for j in (0,1):
            m=states if j==0 else states.swapaxes(-2,-1)
            change=m[sel,:,branch,:]*(frac[sel,None]*active[sel,:,j])[:,:,None]
            m[sel,:,branch,:]-=change
            m[sel,:,1-branch,:]+=change

def rates(par,split,events,response):
    age=par['age']
    n=len(age)
    u=np.array([[int(c!='I') for c in g] for g in GROUPS])
    ancient=np.array([[c=='E' for c in g] for g in GROUPS])
    entry=age[:,None]*ancient.any(1)
    states=np.zeros((n,len(GROUPS),2,2))
    states[:,np.arange(len(GROUPS)),u[:,0],u[:,1]]=1
    density=np.zeros((n,len(GROUPS),TMAX))
    ancestral=np.zeros((n,len(GROUPS)))
    t=np.arange(1,int(split.max())+1)[:,None,None]
    b=par['bottle'][None]
    modern=par['modern'][None]
    start=par['start'][None,:,None]
    base=par['base'][None]
    ne=np.where(t>par['end'][None,:,None],par['deep'][None],
                np.where(t<start,base*(modern/base)**(1-t/start),b))
    for gen in range(1,int(split.max())+1):
        for pulse,f,src in events:
            ix=np.flatnonzero(pulse==gen)
            if ix.size:
                move(states,ix,f,src,~ancient[None,:,:]|(gen>age[:,None,None]))
        joined=gen==split
        ancestral[joined]=states[joined].sum((2,3))
        states[joined]=0
        take=ancestral*(.5/par['ancestral'][:,None])
        ancestral-=take
        for i in [0,1]:
            hit=states[:,:,i,i]*(.5/ne[gen-1,:,i,None])*(gen>entry)
            states[:,:,i,i]-=hit
            take+=hit
        density[:,:,gen-1]=take
    assert states.sum()==0
    left=TMAX-int(split.max())
    h=.5/par['ancestral'][:,None,None]
    density[:,:,-left:]=ancestral[:,:,None]*h*(1-h)**np.arange(left)
    assert density.min()>=0 and (density.sum(2)<=1+1e-10).all()
    result=np.empty((n,len(GROUPS),response.shape[2]))
    for j,g in enumerate(GROUPS):
        count=g.count('E')
        for a in np.unique(entry[:,j]):
            ix=entry[:,j]==a
            path=2*np.arange(a+1,TMAX+1)-count*a
            result[ix,j]=density[ix,j,a:]@response[count,path]
    return result

def validate():
    par={k:v[:60] for k,v in frozen().items()}
    response=kernel(BLOCKS['all'])
    assert np.allclose(response,model.kernel(),rtol=1e-12,atol=1e-12)
    assert np.allclose(response,kernel(BLOCKS['odd'])+kernel(BLOCKS['even'])+kernel({4}))
    rng=np.random.default_rng(94511)
    diffs=[]
    for family in range(5):
        split,pulse,f,src=hist=scenario_times(rng,family,par)
        exact=expected(par,hist,response)
        test=rates(par,split,[(pulse,f,src)],response)
        diffs.append(np.max(abs(exact-test)))
    split,events=histories(rng,5,par)
    both=rates(par,split,events,response)
    for j in (0,1):
        p,f,src=events[j]
        null=list(events)
        k,w,b=null[1-j]
        null[1-j]=(k,w*0,b)
        diffs.append(np.max(abs(rates(par,split,null,response)-expected(par,(split,p,f,src),response))))
    # The recent pulse leaves medieval pairs unchanged, even with a medieval pulse.
    diffs.append(np.max(abs(both[:,5]-rates(par,split,events[1:],response)[:,5])))
    assert max(diffs)<1.e-10,diffs
    return max(diffs)

def sample(rng,pred,par):
    n=len(pred)
    def effect(cv,m):
        return rng.gamma(cv[:,None]**-2,cv[:,None]**2,size=(n,m))
    shared={k:effect(par['individual'],N[k]) for k in N}
    out={k:[] for k in ('even','main','all')}
    for j,g in enumerate(GROUPS):
        a,b=g
        u,v=model.indices(g,N)
        mult=shared[a][:,u]*shared[b][:,v]*effect(par['pair'],len(u))
        if j in BACKGROUND:
            x=rng.poisson(pred[:,j,None,:5]*mult[:,:,None])
            out['even'].append(model.shape_features(x,g,N))
        else:
            assert j in TARGET
            x=rng.poisson(pred[:,j,None,5:10]*mult[:,:,None])
            y=rng.poisson(pred[:,j,None,10:]*mult[:,:,None])
            out['main'].append(model.shape_features(x,g,N))
            out['all'].append(model.shape_features(x+y,g,N))
    return {k:np.stack(v,axis=1) for k,v in out.items()}

def run():
    print('maximum rate error',validate(),flush=True)
    bg=frozen()
    WORK.mkdir(exist_ok=True)
    response=np.concatenate([kernel(x) for x in (BLOCKS['even'],BLOCKS['main'],{4})],axis=2)
    for role,idx in [('train',np.tile(np.arange(SPLIT),TRAIN)),('test',np.tile(np.arange(SPLIT,2*SPLIT),TEST))]:
        result={k:[] for k in ('even','main','all')}
        for family,label in enumerate(HIST):
            rng=np.random.default_rng(304933+100*family+int(role=='test'))
            for start in range(0,len(idx),512):
                v={k:arr[idx[start:start+512]] for k,arr in bg.items()}
                hist=histories(rng,family,v)
                sim=sample(rng,rates(v,*hist,response),v)
                for k in result:
                    result[k].append(sim[k])
        np.savez(WORK/(role+'.npz'),**{k:np.concatenate(v).astype('i2') for k,v in result.items()})
        print(role,len(idx)*len(HIST),flush=True)

if __name__=='__main__':
    run()
