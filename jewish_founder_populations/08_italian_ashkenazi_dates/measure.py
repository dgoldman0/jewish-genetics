"""Uniform segment calls, with direct single-allele checks for the medieval samples."""
import numpy as np
from panel import (OUT,WORK,GROUPS,N,ITA,BEHAR,read,resume,arrays,freq,checked)
from matches import Search

def run():
    assert (OUT/'confusion.tsv').exists()
    e=resume()
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    engine=Search(e)
    boundary=np.searchsorted(key,main)
    pool=np.clip(freq(x),.01,.99)
    ids={k:[r['id'] for r in read(OUT/'people.tsv') if r['group']==k] for k in N}
    z={k:x[np.array(ids[k],int)] for k in 'IA'}
    h={k:g[np.array(ids[k],int)] for k in 'IA'}
    with np.load(WORK/'erfurt.npz') as r:
        z['E']=r['main']
        h['E']=r['held']
        raw=r['observed']
    def adjusted(a):
        return np.clip((np.where(a<3,a,0).sum(0)+20*pool)/((a<3).sum(0)*2+20),.01,.99)
    alt={k:adjusted(q) for k,q in z.items()}
    rows=[]
    for group in GROUPS:
        a,b=group
        for method,f in [('pool',pool),('regularized',(alt[a]+alt[b])/2)]:
            for i,j,l,r,length in engine.calls(ch,cm,z[a],z[b],f):
                if a==b and i>=j:
                    continue
                sl=slice(boundary[l],boundary[r])
                left=h[a][i,sl]
                right=h[b][j,sl]
                n,op,passes=checked(left,right)
                obs=trans=adv=tadv=0
                if group in ('IE','AE'):
                    y=raw[j,sl]
                    others=h[a][np.arange(N[a])!=i,sl]
                    valid=(y<3)&(left<3)&(others<3).any(axis=0)
                    v=(left*.5-freq(others))*(y.astype(float)-1)
                    m=valid&tv[sl]
                    obs,trans=valid.sum(),m.sum()
                    adv,tadv=v[valid].sum(),v[m].sum()
                rows.append(dict(method=method,group=group,left=ids[a][i],right=ids[b][j],chrom=ch[l],
                                 start_bp=bp[l],end_bp=bp[r],cm=length,markers=r-l+1,unused=n,
                                 opposite=op,passes=passes,observed=obs,tv=trans,adv=adv,tv_adv=tadv))
    old=e.table(ITA,'segments',BEHAR)
    def signature(data):
        return sorted(tuple(str(r[k]) for k in ('left','right','chrom','start_bp','end_bp','cm','markers',
                                                 'unused','opposite','passes')) for r in data if r['method']=='pool')
    for group,name in [('IA','Italy'),('AA','Ashkenazi')]:
        assert signature([r for r in rows if r['group']==group])==signature([r for r in old if r['panel']==name])
    e.save('segments',rows)
    e.close()
    for group in GROUPS:
        v=[r for r in rows if r['group']==group and r['method']=='pool' and r['passes']]
        print(group,len(v),sum(r['cm']>=12 for r in v),len({(r['left'],r['right']) for r in v}))

if __name__=='__main__':
    run()
