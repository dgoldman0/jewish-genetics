"""Alleles required by a shared copy, blind reconstruction and known-copy tests."""
import numpy as np
from locus import OUT,WORK,SEEDS,LABELS,resume,dump,read,digest

def forced(a,b):
    both=(a<3)&(b<3)
    conflict=(abs(a.astype('i2')-b)==2)&both
    fixed=both&~conflict&((a!=1)|(b!=1))
    allele=np.where(fixed,((a==2)|(b==2)).astype('i1'),-1)
    return allele,both,conflict

def markers(d,e):
    x,y=d['gt'][d['ids']]
    allele,both,op=forced(x,y)
    bp,cm,valid=d['bp'],d['cm'],d['valid']
    kind=np.where(d['search'],'search',np.where(d['check'],'check','additional'))
    rows=[]
    for part in range(4):
        for k in ('search','check','additional'):
            sel=valid&(d['part']==part)&(kind==k)
            for typ,mask in (('all',sel),('tv',sel&d['tv'])):
                rows.append(dict(quarter=part+1,grid=k,sites=typ,n=mask.sum(),
                                 called=(mask&both).sum(),conflict=(op&mask).sum(),
                                 resolved=(mask&(allele>=0)).sum(),unknown=(mask&(x==1)&(y==1)).sum()))
    e.save('markers',rows)
    edges=[]
    for side,near,loc in [('left',-1,bp<min(bp[valid])),('right',0,bp>max(bp[valid]))]:
        ix=np.flatnonzero(op&loc)
        boundary=float(read(OUT/'grid.tsv')[0]['start_cm' if side=='left' else 'end_cm'])
        edges.append(dict(side=side,tested=(both&loc).sum(),conflicts=len(ix),
                          nearest_bp=bp[ix[near]] if len(ix) else 'NA',
                          distance_cm=abs(cm[ix[near]]-boundary) if len(ix) else 'NA'))
    e.save('flanks',edges)
    dump(WORK/'conditional.tsv',(dict(bp=bp[j],cm=cm[j],grid=kind[j],
         allele=d['ab'][j][1-allele[j]] if allele[j]>=0 else '.',conflict=int(op[j]))
         for j in np.flatnonzero(valid)))

def minimum(same,called):
    # Labels name the two statistically phased copies in each participant.
    # Ignore missing and impossible positions. A transition can change either or both labels.
    cost=np.array([[int(i^j).bit_count() for j in range(4)] for i in range(4)],'i2')
    best=np.zeros(same.shape[:2],'i2')
    for t in np.flatnonzero(called.any(0)):
        free=~called[:,t]|~same[:,:,t].any(1)
        best=(best[:,:,None]+cost).min(axis=1)
        best[~same[:,:,t]&~free[:,None]]=9999
    return best.min(axis=1)

def score(d,phased,rep):
    left,right=phased
    x,y=d['inputs']
    same=(left[:,:,None,:]==right[:,None,:,:]).reshape(len(x),4,-1)
    called=d['valid']&(x<3)&(y<3)
    discovery=called&d['search']
    check=called&~d['search']
    def rates(mask):
        return (same&mask[:,None,:]).sum(axis=2)/mask.sum(1)[:,None]
    choice=rates(discovery).argmax(axis=1)
    i=np.arange(len(x))
    agreement=rates(check)
    score=agreement[i,choice]
    margin=score-np.maximum(agreement[i,choice^1],agreement[i,choice^2])
    changes=minimum(same,called)
    quarters=np.stack([rates(check&(d['part']==p))[i,choice] for p in range(4)])
    add=rates(check&~d['check'])[i,choice]
    tv=rates(check&d['tv'])[i,choice]
    for j in i:
        yield dict(trial=j,kind=LABELS[j],rep=rep,choice=choice[j],
                   discovery=(same[j,choice[j]]&discovery[j]).sum()/discovery[j].sum(),
                   n=check[j].sum(),match=score[j],margin=margin[j],min_switch=changes[j],
                   **{f'q{p+1}':q[j] for p,q in enumerate(quarters)},additional=add[j],tv=tv[j],
                   passes=bool(score[j]>=.95 and quarters[:,j].min()>=.90 and margin[j]>0))

def run():
    e=resume()
    records=read(OUT/'phasing.tsv')
    d=dict(np.load(WORK/'data.npz'))
    markers(d,e)
    rows=[]
    for rep,seeds in enumerate(zip(*SEEDS)):
        phased=[]
        for side,seed in enumerate(seeds):
            r,=[r for r in records if int(r['side'])==side and int(r['seed'])==seed]
            path=WORK/f'run_{side}_{seed}.npy'
            assert digest(path)==r['calls_sha256']
            phased.append(np.load(path))
        rows.extend(score(d,phased,rep+1))
    e.save('copies',rows)
    print(*[r for r in rows if r['trial']==0],sep='\n')

if __name__=='__main__':
    run()
