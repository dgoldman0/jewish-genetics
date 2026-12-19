"""Cross-array duplicate and background comparisons on other chromosomes."""
from quartet import *
from held import FIVE
sys.path.append(str(TRACK/'01_founder_ancestry'))
from scan import grids,bed

def controls(d):
    ix=np.linspace(0,len(d['bp'])-1,1000,dtype=int)
    x=d['truth'].sum(1,dtype='i1')
    y=d['background']
    b=y[:,ix]
    assert np.min((b<3).sum(1))>=900
    rows=[]
    for i,a in enumerate(x):
        rate=((a[ix]!=b)&(b<3)).sum(1)/(b<3).sum(1)
        hit=np.flatnonzero(rate<.05)
        full=[(a[y[j]<3]!=y[j,y[j]<3]).mean() for j in hit]
        rows.append(dict(trial=i,compared=len(y),minimum=rate.min(),close=len(hit),
                         full_min=min(full,default='NA'),duplicate=any(r<.02 for r in full)))
    return rows

def run():
    e=resume()
    bind(e,TRACK/'01_founder_ancestry/scan.py')
    e.out=WORK
    ch,bp,cm,x,t,q,hcm,h,tv,_=grids(e)
    e.out=OUT
    assert (len(ch),len(t))==(55613,71223)
    af=freq(x)
    good=(ch!=7)&(af>=.05)&(af<=.95)&((x<3).mean(0)>=.98)
    a=x[:,good]
    p=af[good]
    z=np.where(a<3,a-2*p,0)/np.sqrt(2*p*(1-p))
    K=z@z.T/len(p)
    pairs=list(itertools.combinations(FIVE,2))
    save('similarity',[dict(i=i,j=j,score=K[i,j]) for i,j in pairs])
    rng=np.random.default_rng(820475)
    ids=np.array([rng.choice(467,5,replace=False) for _ in range(5000)])
    scores=np.array([K[ids[:,i],ids[:,j]] for i,j in itertools.combinations(range(5),2)])
    rows=[]
    for kind,function in [('mean',np.mean),('maximum',np.max)]:
        obs=function([K[i,j] for i,j in pairs])
        null=function(scores,axis=0)
        rows.append(dict(statistic=kind,markers=len(p),score=obs,draws=len(null),at_least=(null>=obs).sum(),
                         low=np.quantile(null,.025),median=np.median(null),high=np.quantile(null,.975)))
    save('relatedness',rows)
    book=people(e)
    loc={(int(c),int(v)):i for i,l in enumerate(next(SHARED.glob('khazar3*.bim')).open())
         for c,rs,_,v,u,w in [l.split()] if c.isdigit()}
    g=bed(next(SHARED.glob('khazar3*.bed')),[loc[key] for key in zip(t,q)],
          [int(book[i]['row']) for i in FOCUS],1774)
    cross=[]
    for j,i in enumerate(FOCUS):
        for k in FIVE:
            sel=(t!=7)&(g[j]<3)&(h[k]<3)
            bad=(sel&(g[j]!=h[k])).sum()
            cross.append(dict(index=i,bray=k,typed=sel.sum(),bad=bad,rate=bad/sel.sum(),
                              flag=sel.sum()<10000 or bad<.02*sel.sum()))
    save('discordance',cross)
    panel=controls(load())
    save('duplicates',panel)
    e.close()
    print('Cross-array flags',sum(r['flag'] for r in cross),'control flags',sum(r['duplicate'] for r in panel),rows)
if __name__=='__main__':
    run()
