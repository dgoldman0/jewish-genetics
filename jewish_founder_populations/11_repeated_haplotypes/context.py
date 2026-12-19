"""Expanded local groups, distinct copy assignments and sensitivity to endpoints."""
import itertools
import numpy as np
from regions import *
from constraints import slots,admissible,partitions,inspect
from expand import screen

def trios():
    ass=table('assignments')
    for q in TESTS:
        z=[r for r in ass if int(r['test'])==q['test'] and r['passes']=='True']
        if len(z)==1 and z[0]['model']=='00' and z[0]['exact']=='True' and q['n_people']==3:
            yield q

def group_alleles(g):
    complete=(g<3).all(0)
    one=(g==2).any(0)
    zero=(g==0).any(0)
    return np.where(complete&(one!=zero),one.astype('i1'),-1)

def further(d,q,ids):
    allele=group_alleles(d['gt'][d['book'][list(ids)]])
    z=d['bg']
    _,yes,*rest=screen(d,(z<3).any(0),allele,z)(mask(d,q))
    take=np.flatnonzero(yes)
    side=(d['extra_pos']>=q['start'])&(d['extra_pos']<=q['end'])
    other=d['extra'][take]
    use=side&(other<3).all(0) if len(take)>=2 else np.zeros_like(side)
    op=use&(other==0).any(0)&(other==2).any(0)
    return dict(bray=len(take),members=join(take) or 'none',extra=use.sum(),bad_extra=op.sum(),
                tv_extra=(use&d['extra_tv']).sum(),bad_extra_tv=(op&d['extra_tv']).sum())

def group(d,q,ids,links):
    x=d['gt'][d['book'][list(ids)]]
    valid=mask(d,q)&(x<3).all(0)
    op=valid&(x==0).any(0)&(x==2).any(0)
    held=valid&~d['search']
    new=held&~d['check']
    return dict(test=q['test'],chrom=q['chrom'],indices=join(ids),n=len(ids),links=links,
                fully_typed=valid.sum(),op=op.sum(),held=held.sum(),bad=(op&held).sum(),
                new=new.sum(),new_bad=(op&new).sum(),tv=(held&d['tv']).sum(),tv_bad=(op&held&d['tv']).sum(),
                determined=(valid&(group_alleles(x)>=0)).sum(),**further(d,q,ids))

def quartet(d,q,ids):
    m=len(ids)
    assert m==4
    x=d['gt'][d['book'][list(ids)]]
    code=np.zeros(x.shape[1],'i2')
    for v in x:
        code=4*code+v
    valid=mask(d,q)&(x<3).all(0)
    held=valid&~d['search']
    new=held&~d['check']
    tv=held&d['tv']
    edges=list(itertools.combinations(range(m),2))
    for part in partitions(len(edges)):
        labels=slots(edges,m,part)
        if labels is None:
            continue
        shared=bool(set.intersection(*(set(a) for a in labels)))
        bad=~admissible(labels)[code]
        n,t,u=[(bad&v).sum() for v in (held,tv,new)]
        yield dict(indices=join(ids),model=''.join(map(str,part)),common=shared,held=held.sum(),
                   conflicts=n,tv_bad=t,new_bad=u,passes=n*100<=held.sum() and t<=1 and u*100<=2*new.sum())

def background(ids):
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in table('inputs')}
    c,_,_,x,*_=arrays(e)
    panel=table('people',MED)
    ref=[[i for i,r in enumerate(panel) if r['panel']==k] for k in ('Italy','Ashkenazi','France_Jew')]
    union=sum(ref,[])
    assert set(ids)<=set(union)
    z=x[union][:,c!=7]
    f=freq(z)
    keep=((z<3).mean(0)>=.98)&(f>=.05)&(f<=.95)
    f,z=f[keep],z[:,keep]
    a=np.where(z<3,z-2*f,0)/np.sqrt(2*f*(1-f))
    rel=a@a.T/len(f)
    rng=np.random.default_rng(55027)
    def measure(group):
        v=[rel[union.index(i),union.index(j)] for i,j in itertools.combinations(group,2)]
        return np.mean(v),max(v)
    null=np.array([measure([rng.choice(ref[0]),*rng.choice(ref[1],size=2,replace=False),rng.choice(ref[2])])
                   for _ in range(5000)])
    for name,val,y in zip(('mean','maximum'),measure(ids),null.T):
        yield dict(measure=name,markers=len(f),value=val,draws=len(y),at_least=(y>=val).sum(),
                   low=np.quantile(y,.025),median=np.median(y),high=np.quantile(y,.975))

def random_groups():
    rng=np.random.default_rng(155179)
    for row in table('extra_markers'):
        if row['scope']!='full' or int(row['n'])<50 or int(row['tv'])<10:
            continue
        q=CALLS[int(row['call'])-1]
        d=load(q['region'])
        cols=(d['extra_pos']>=q['start'])&(d['extra_pos']<=q['end'])
        x=d['extra'][:,cols]
        m=int(row['count'])
        ix=np.array([rng.choice(len(x),m,replace=False) for i in range(1000)])
        a=x[ix]
        good=(a<3).all(1)
        bad=good&(a==0).any(1)&(a==2).any(1)
        val=int(row['bad'])/int(row['n'])
        null=bad.sum(1)/np.maximum(1,good.sum(1))
        assert (good.sum(1)>0).all()
        yield dict(call=q['call'],group_size=m,observed=val,draws=len(null),at_most=(null<=val).sum(),
                   low=np.quantile(null,.025),median=np.median(null),high=np.quantile(null,.975))

def run():
    trimmed=[]
    for reg in REGIONS:
        d=load(reg['region'])
        for q in (r for r in TESTS if r['region']==reg['region']):
            (a,b),_=local(d,q)
            x=samples(d,q)[None]
            if b-a<=.5:
                continue
            l,h=np.interp([a+.25,b-.25],d['cm'],d['bp'])
            sub=dict(q,start=int(np.ceil(l)),end=int(np.floor(h)))
            for name,ok,exact,data in inspect(d,sub,x):
                trimmed.append(dict(test=q['test'],model=name,**data,exact=exact[0],passes=ok[0]))
    save('trimmed',trimmed)
    records=[]
    expanded=[]
    all_edges=table('edges',F)
    for q in trios():
        d=load(q['region'])
        ids=decode(q['people'])
        pairs={tuple(sorted((int(r['i']),int(r['j'])))) for r in all_edges
               if int(r['chrom'])==q['chrom'] and int(r['start_bp'])<=q['start'] and int(r['end_bp'])>=q['end']}
        records.append(group(d,q,ids,q['links']))
        extra=set.intersection(*[{b if a==i else a for a,b in pairs if i in (a,b)} for i in ids])
        for j in sorted(extra):
            full=ids+(j,)
            links=sum(tuple(sorted(t)) in pairs for t in itertools.combinations(full,2))
            records.append(group(d,q,full,links))
            if links==6:
                expanded.extend(quartet(d,q,full))
                save('background',background(full))
                rest=[r for r in all_edges if int(r['i']) in full and int(r['j']) in full and int(r['chrom'])!=q['chrom']]
                save('outside',rest,list(all_edges[0]))
    save('extensions',records)
    save('quartet',expanded)
    save('random_groups',random_groups())

if __name__=='__main__':
    run()
