"""Score reserved chromosomes and cross-group data only after recovery tests."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from background import (OUT,WORK,HIST,GROUPS,BACKGROUND,TARGET,SPLIT,TRAIN,TEST,FEATURES,CONTROL,
                        frozen,observed,transform,reduce_control,read,dump)

def get_features(block,x):
    return reduce_control(x) if block=='even' else x

def table(block,y):
    groups=BACKGROUND if block=='even' else TARGET
    for n,g in enumerate(groups):
        for col,f in enumerate(CONTROL if block=='even' else FEATURES):
            yield GROUPS[g],f,y[...,n,col]
        yield GROUPS[g],'total',y[...,n,:2 if block=='even' else 5].sum(-1)

def score(block,a,b,raw=None):
    if raw is None:
        raw=observed(block,BACKGROUND if block=='even' else TARGET)
    real=get_features(block,raw[None])
    a=get_features(block,a)
    b=get_features(block,b)
    fits=[]
    forecasts=[]
    counts=[]
    for pool in ([False] if block=='even' else [False,True]):
        train=transform(a,pool)
        test=transform(b,pool)
        scale=np.maximum(.1,train.std(0))
        for j,family in enumerate(HIST):
            tree=cKDTree(train.reshape(len(HIST),-1,len(scale))[j]/scale)
            example=test.reshape(len(HIST),-1,len(scale))[j]
            ds=tree.query(example/scale,k=10)[0][:,-1]
            d=tree.query(transform(real,pool)/scale,k=10)[0][0,-1]
            lim=np.quantile(ds,.95)
            fits.append(dict(block=block,pooled=pool,history=family,distance=d,limit=lim,
                             at_least=(ds>=d).sum(),tests=len(ds),passes=d<=lim))
    for family,sim in zip(HIST,np.split(b,len(HIST))):
        for (group,f,x),(h,k,y) in zip(table(block,real),table(block,sim)):
            assert group==h and f==k
            q=np.quantile(y,[.025,.5,.975])
            forecasts.append(dict(block=block,history=family,group=group,feature=f,observed=x[0],
                                  low=q[0],median=q[1],high=q[2],inside=q[0]<=x[0]<=q[2]))
        if block=='even':
            continue
        modern,medieval=sim[:,:,:5].sum(2).T
        needed,other=raw[:,:5].sum(1)
        large=sim[:,0,4]>=1
        m=modern>=needed
        e=medieval>=other
        counts.append(dict(block=block,history=family,tests=len(sim),observed_IA=needed,
                           observed_IE=other,IA=m.sum(),IE=e.sum(),both=(m&e).sum(),
                           any20=large.sum(),IA_and_20=(m&large).sum(),both_and_20=(m&e&large).sum()))
    return fits,forecasts,counts

def run():
    frozen()
    assert len(read(OUT/'recovery.tsv'))==128
    a=dict(np.load(WORK/'train.npz'))
    b=dict(np.load(WORK/'test.npz'))
    for x,size in [(a,TRAIN),(b,TEST)]:
        assert (x['all']>=x['main']).all() and len(x['even'])==SPLIT*size*len(HIST)
    output=[score(k,a[k],b[k]) for k in ('even','main','all')]
    for name,col in zip(('fit','forecast','tails'),zip(*output)):
        dump(OUT/(name+'.tsv'),sum(col,[]))

if __name__=='__main__':
    run()
