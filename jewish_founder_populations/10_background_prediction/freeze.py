"""Calibrate on the four odd-chromosome backgrounds and freeze before forecasting."""
import numpy as np
from background import (OUT,HERE,OLD,BACKGROUND,CONTROL,BLOCKS,GROUPS,N,SOURCE,Evidence,digest,
                        kernel,draw,settings,expected,observed,transform,reduce_control,
                        reference,as_columns,batches)

def run():
    e=Evidence(HERE)
    for k in ('model','panel'):
        e.bind(OLD/(k+'.py'),'Population model and public comparison definitions')
    for k in ('alignment','calibration','quality','agreement','burials','people','segments'):
        e.table(OLD,k,SOURCE)
    seed=220911
    rng=np.random.default_rng(seed)
    target=reduce_control(observed('odd',BACKGROUND))
    k=kernel(BLOCKS['odd'])
    n=12000
    par=settings(rng,n,'short')
    prior=np.concatenate([draw(rng,expected(v,reference(v),k),v,N)[:,BACKGROUND] for v in batches(par,np.arange(n))])
    train=reduce_control(prior)
    features=transform(train)
    scale=np.maximum(.1,features.std(axis=0))
    delta=(features-transform(target[None]))/scale
    dist=np.linalg.norm(delta,axis=1)
    idx=dist.argsort()[:n//20]
    selected=rng.permutation(idx)
    names=as_columns(par)
    recs=[dict(rank=i+1,index=j,role='train' if i<300 else 'test',distance=dist[j],
               **{k:v[j] for k,v in names.items()}) for i,j in enumerate(selected)]
    e.save('frozen',recs)
    e.save('lock',[dict(seed=seed,draws=n,kept=len(idx),sha256=digest(OUT/'frozen.tsv'),
                        max_distance=dist[idx].max(),min_distance=dist[idx].min())])
    intervals=[]
    for k,v in names.items():
        for subset,data in [('prior',v),('frozen',v[idx])]:
            intervals.append(dict(parameter=k,sample=subset,low=np.quantile(data,.025),
                                  median=np.median(data),high=np.quantile(data,.975)))
    e.save('parameters',intervals)
    e.save('calibration',[dict(group=GROUPS[g],feature=f,observed=target[i,j],prior=np.median(train[:,i,j]),
                               retained=np.median(train[idx,i,j]),scale=scale[i*len(CONTROL)+j])
                          for i,g in enumerate(BACKGROUND) for j,f in enumerate(CONTROL)])
    e.close()
    print('frozen',digest(OUT/'frozen.tsv'))

if __name__=='__main__':
    run()
