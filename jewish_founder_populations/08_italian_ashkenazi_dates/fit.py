"""Predictive fit on a panel of the correct size for each omission."""
import numpy as np
from observations import observed
from panel import N,OUT,WORK,read,dump,pairs,FAMILIES
from model import simulate
from power import TEST,TRAIN,features,check_distance,scores

def run():
    variants,x,tables=observed()
    for k,v in tables.items():
        dump(OUT/(k+'.tsv'),v)
    ids={r['id']:r['group'] for r in read(OUT/'people.tsv')}
    def reference(key):
        kind,val=key
        return ids[val] if kind=='person' else kind if kind in ('single','long') else 'primary'
    result=[]
    notes=[]
    for k,regime in enumerate(('primary','single','long','I','A','E')):
        selected=[j for j,key in enumerate(variants) if reference(key)==regime]
        if regime=='primary':
            with np.load(WORK/'reference.npz') as f:
                a,y,b,t=(f[k] for k in ('train','y','val','t'))
        else:
            size=N.copy()
            if regime in N:
                size[regime]-=1
            if regime=='single':
                size['E']-=2
            mode='long' if regime=='long' else 'primary'
            a,_,y,_=simulate(65012+(3 if mode=='long' else 0)*233,TRAIN,mode,size)
            b,_,t,_=simulate(83012+(3 if mode=='long' else 0)*233,TEST,mode,size)
        # Chromosome omissions use the unchanged whole-genome forecast as a perturbation.
        for scope,n in ([('modern',3),('with_mixed',5),('full',6)] if regime=='primary' else [('full',6)]):
            train,test,data=[features(d,n) for d in (a,b,x[selected])]
            for tag,limit,distances in check_distance(train,y,test,data):
                for j,value in zip(selected,distances):
                    kind,omit=variants[j]
                    result.append(dict(check=kind,omit=omit,scope=scope,history=tag,
                                       distance=value,cutoff=limit,within=bool(value<=limit)))
            prob=scores(train,y,data,81003+(3 if regime=='primary' else k*80)+({'full':0,'modern':-2,'with_mixed':-1}[scope]))
            classes=prob.argmax(axis=1)
            if regime=='primary' and scope=='full':
                primary=classes[0]
            if scope=='full':
                for j,c in zip(selected,classes):
                    kind,omit=variants[j]
                    notes.append(dict(check=kind,omit=omit,agrees_with_full=bool(c==primary)))
    dump(OUT/'fit.tsv',result)
    dump(OUT/'stability.tsv',notes)
    for row in result[:4]+result[4*24:4*24+4]:
        print(row)

if __name__=='__main__':
    run()
