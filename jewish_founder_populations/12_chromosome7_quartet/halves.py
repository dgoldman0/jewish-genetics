"""Compare the same two genetic halves within and across public arrays."""
from quartet import *
from signals import infer
MID=12.1676835

def checks(g,tv):
    full=(g<3).all(0)
    conflict=full&(g==0).any(0)&(g==2).any(0)
    n,b,t,v=full.sum(),conflict.sum(),(full&tv).sum(),(conflict&tv).sum()
    return dict(typed=n,bad=b,tv=t,tv_bad=v,passes=n>=50 and t>=10 and 100*b<=n and v<=1)

def run():
    from held import FIVE,extract
    e=resume()
    bp,cm,g,tv,meta=extract(e)
    with np.load(PREV/'work/r16.npz') as f:
        x=dict(f)
    p=x['extra_pos']
    m=core(p)
    a,_,b=np.loadtxt(REF/'gmaps/chr7.b37.gmap.gz',skiprows=1,unpack=True)
    t0=x['extra_tv'][m]
    cm0=np.interp(p[m],a,b)
    d0=x['extra'][:,m]
    assert len(cm0)==117 and len(cm)==385
    assert not set(p[m])&set(bp)
    total=np.hstack([d0,g])
    joint=core(x['bp'])&(x['bg']<3).any(0)
    orig=x['gt'][x['book'][list(FOCUS)]][:,joint]
    both=np.vstack([orig,x['bg'][list(FIVE)][:,joint]])
    required=infer(orig)>=0
    grids=[('earlier',cm0,t0,d0[list(FIVE)]),('withheld',cm,tv,g[list(FIVE)]),
           ('combined',np.r_[cm0,cm],np.r_[t0,tv],total[list(FIVE)]),
           ('all_nine',x['cm'][joint],x['tv'][joint],both)]
    rows=[]
    for name,c,t,z in grids:
        for side in ['left','right','all']:
            sl=c<MID if side=='left' else c>=MID if side=='right' else np.ones(len(c),bool)
            values=checks(z[:,sl],t[sl])
            count=(required&sl&(both<3).all(0)).sum() if name=='all_nine' else 'NA'
            rows.append(dict(grid=name,side=side,selection=count,**values))
    save('halves',rows)
    rng=np.random.default_rng(718251)
    ids=np.array([rng.choice(467,5,replace=False) for _ in range(5000)])
    y=total[ids]
    complete=(y<3).all(1)
    conflict=complete&(y==2).any(1)&(y==0).any(1)
    l=np.r_[cm0,cm]<MID
    rate=np.stack([conflict[:,s].sum(1)/complete[:,s].sum(1) for s in (l,~l)])
    z=[r for r in rows if r['grid']=='combined' and r['side']!='all']
    val=[r['bad']/r['typed'] for r in z]
    out=[]
    for side,null,m in zip(('left','right','either'),[rate[0],rate[1],rate.min(0)],[*val,min(val)]):
        out.append(dict(side=side,observed=m,n=len(null),at_most=(null<=m).sum(),zero=(null==0).sum(),
                        low=np.quantile(null,.025),median=np.median(null),high=np.quantile(null,.975)))
    save('random_halves',out)
    print(rows[7],rows[10])
if __name__=='__main__':
    run()
