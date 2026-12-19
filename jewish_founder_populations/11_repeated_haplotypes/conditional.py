"""Exploratory Erfurt core diagnostics conditional on actual missingness."""
import numpy as np
from regions import *
from history import direct
from context import trios,group_alleles

def metrics(d,genotypes,allele,sel):
    valid=sel&(allele>=0)
    observed=valid&(genotypes<3)
    op=observed&(genotypes==2*(1-allele))
    def counts(t):
        return (observed&t).sum(-1),(op&t).sum(-1)
    n,b=counts(sel)
    t,u=counts(d['tv'])
    h,w=counts(~d['search'])
    covered=(n*10>=7*valid.sum(-1))&(n>=75)&(t>=10)&(h>=25)
    return (n,b,t,u,h,w,covered,covered&(b*100<=n)&(u<=1)&(100*w<=2*h))

def run():
    e=Evidence(HERE)
    c,bp,cm,x,key,tv,g,main=arrays(e)
    meta=table('burials',E)
    with np.load(E/'work/erfurt.npz') as z:
        primary,held,raw=z['main'],z['held'],z['observed']
    rows=[]
    for q in trios():
        d=load(q['region'])
        sel=mask(d,q)&(d['search']|d['check'])
        keys=q['chrom']*10**9+d['bp']
        s1=np.searchsorted(main,keys[d['search']])
        s2=np.searchsorted(key,keys[d['check']])
        ids=list(decode(q['people']))
        a=np.full((3,len(keys)),3,'i1')
        a[:,d['search']]=x[ids][:,s1]
        a[:,d['check']]=g[ids][:,s2]
        imputed=np.full((len(meta),len(keys)),3,'i1')
        imputed[:,d['search']]=primary[:,s1]
        imputed[:,d['check']]=held[:,s2]
        allele=group_alleles(a)
        required=(sel&(allele>=0)).sum()
        rng=np.random.default_rng(64562+q['test'])
        for i,r in enumerate(meta):
            y=imputed[i]
            n,b,t,u,h,w,covered,compatible=metrics(d,y,allele,sel)
            evidence=direct(allele[d['check']],raw[:,s2],i,sel[d['check']],tv[s2])
            other=[j for j,t in enumerate(meta) if t['assay']==r['assay']]
            same=direct(allele[d['check']],raw[other][:,s2],other.index(i),sel[d['check']],tv[s2])
            evidence.update({'same_'+k:v for k,v in same.items()})
            true=d['truth']
            idx=rng.random((128,len(true)//2)).argsort(1)[:,:7]*2+rng.integers(2,size=(128,7))
            s,v1,v2,v3,p,m1,m2=true[idx].transpose(1,0,2)
            known=np.stack([s+v1,s+v2,s+v3],axis=0)
            forced=group_alleles(np.where(a[:,None,:]==3,3,known))
            scores={}
            for lab,source in [('carrier',s+p),('unrelated',m1+m2)]:
                z=np.where(y==3,3,source)
                scores[lab]=metrics(d,z,forced,sel)[-1].sum()
                flip=(rng.random(z.shape)<.01)&(z<3)
                z[flip]=(z[flip]+rng.integers(1,3,size=flip.sum()))%3
                scores[lab+'_error']=metrics(d,z,forced,sel)[-1].sum()
            rows.append(dict(test=q['test'],chrom=q['chrom'],id=r['id'],assay=r['assay'],forced=required,
                             typed=n,op=b,tv=t,tv_bad=u,check=h,check_bad=w,covered=covered,passes=compatible,
                             **scores,**evidence))
    save('conditioned',rows)

if __name__=='__main__':
    run()
