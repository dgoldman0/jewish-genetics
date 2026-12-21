"""Fit fixed, overlapping batches using the same family with two outsiders in every batch."""
import sys
from collections import defaultdict
import numpy as np
from stage import IDS,WORK,OUT,HERE,HOLD,TRAIN,check,save,read,digest
from families import ORDER,FAMILIES,BASELINE,catalogue,batches,decide
from genetic_kinship.experimental import Pedigree,Comparison
from genetic_kinship.markers import eligible

SCOPES = dict(other14=TRAIN,reserved8=HOLD,all22=tuple(range(1,23)))


def run(prep,out):
    check(digest(HERE/'HISTORIES.md')=='512299ab349c921226b9fbee0e86a6791dfd5da651c2fee70f135791cb62eee8'
          and digest(OUT/'histories.tsv')=='0e8bc540f676cfc6ba164212874ebc0b286f0d70a5c5014ba86a831847c13f00',
          'pre-fit choices')
    check(read(OUT/'histories.tsv')==[{k:str(v) for k,v in r.items()} for r in catalogue()],'definitions')
    out.mkdir()
    with np.load(prep/'data.npz',allow_pickle=False) as z:
        chrom,bp,cm,tv = (z[k] for k in ('ch','bp','cm','tv'))
        ids,refs = z['ids'].tolist(),z['refs'].tolist()
        x = z['calls']
    check(len(refs)==24 and not set(refs)&set(IDS),'reference population')
    calls = np.stack([x[ids.index(p)] for p in IDS],axis=1)
    calls = np.where(calls==3,2,calls//2).astype('u1')
    others = x[[ids.index(p) for p in refs]]
    ones,zeros = [(others==a).sum(axis=0,dtype='i2') for a in (2,0)]
    mask = eligible(ones,zeros,calls)&~(((chrom==6)&(bp>=25000000)&(bp<=35000000))|
                                       ((chrom==8)&(bp>=7000000)&(bp<=13000000)))
    d = dict(chrom=chrom[mask],cm=cm[mask].astype(float),bp=bp[mask],tv=tv[mask],calls=calls[mask],
             ones=ones[mask],zeros=zeros[mask],people=ORDER,marker_stage='unspaced')
    record,values = [],defaultdict(dict)
    previous = {}
    for n,names in enumerate(batches(),1):
        comp = Comparison(ORDER,[Pedigree(k,FAMILIES[k]) for k in names])
        fits,grid = comp.fit(d)
        check(not record or all(record[0][k]==v for k,v in grid.items()),'batch grids')
        record.append(dict(batch=n,models=','.join(names),states=comp.states,eligible=int(mask.sum()),**grid))
        for mode,f in fits.items():
            check(f.status=='review_only' and f.chromosomes==SCOPES['all22'],'all chromosomes')
            base = f.contributions[BASELINE]
            check(np.allclose(previous.setdefault(mode,base),base,rtol=0,atol=1.e-7),'batch origin')
            for name,v in f.contributions.items():
                values[mode][name] = v-base
        print('batch',n,comp.states,grid['all_sites'],grid['tv_sites'])
    save(out/'batches.tsv',record)
    details,summary,drops = [],[],[]
    for mode,models in values.items():
        check(set(models)==set(FAMILIES),'all models')
        for c in SCOPES['all22']:
            details.append(dict(markers=mode,chrom=c,**{k:round(float(v[c-1]),9) for k,v in models.items()}))
        for scope,chroms in SCOPES.items():
            s = {k:float(sum(v[c-1] for c in chroms)) for k,v in models.items()}
            summary.append(dict(markers=mode,scope=scope,**decide(s),**{k:round(v,9) for k,v in s.items()}))
            print(scope,mode,sorted(((round(v,3),k) for k,v in s.items()),reverse=True)[:3])
            for c in chroms:
                t = {k:float(s[k]-v[c-1]) for k,v in models.items()}
                drops.append(dict(markers=mode,scope=scope,omit=c,**decide(t),
                                  **{k:round(v,9) for k,v in t.items()}))
    save(out/'chromosomes.tsv',details)
    save(out/'fits.tsv',summary)
    save(out/'omissions.tsv',drops)


if __name__=='__main__':
    run(*(WORK/v for v in sys.argv[1:]))
