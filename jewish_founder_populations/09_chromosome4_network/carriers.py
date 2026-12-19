"""Compatibility search and control calibration on two public genotyping grids."""
from collections import Counter
import numpy as np
from locus import WORK,OUT,SHARED,read,resume,people
from markers import forced

def windows(d):
    row=read(OUT/'grid.tsv')[0]
    s,t=map(float,(row['start_cm'],row['end_cm']))
    v=d['valid']
    yield 'full',v
    yield 'left',v&(d['part']<2)
    yield 'right',v&(d['part']>=2)
    for a in [*np.arange(s,t-8,1.),t-8]:
        yield 'win%.6f'%a,v&(d['cm']>=a-1.e-8)&(d['cm']<=a+8+1.e-8)

def search(d,grid,required,gt):
    eligible=(required>=0)&grid
    typed=eligible&(gt<3)
    missing=typed&((gt==2*(1-required)))
    result=[]
    for key,mask in windows(d):
        def count(variant):
            return (typed&variant).sum(1),(missing&variant).sum(1)
        n,bad=count(mask)
        tv,bt=count(mask&d['tv'])
        check,bc=count(mask&~d['search'])
        den=np.broadcast_to((eligible&mask).sum(axis=-1),n.shape)
        covered=(100*n>=95*den)&(n>=80)&(tv>=10)&(check>=25)
        passed=covered&(100*bad<=n)&(bt<=1)&(100*bc<=2*check)
        result.append((key,den,n,bad,tv,bt,check,bc,covered,passed))
    for i in range(len(gt)):
        for scope,subset in [('full',result[:1]),('half',result[1:3]),('window',result[3:])]:
            best=min(subset,key=lambda r:(not r[-1][i],not r[-2][i],r[3][i]/max(1,r[2][i]),-r[2][i],r[0]))
            key=best[0]
            den,n,bad,tv,bt,check,bc,covered,passed=(r[i] for r in best[1:])
            yield dict(scope=scope,best=key,forced=den,typed=n,conflict=bad,tv=tv,tv_conflict=bt,
                       check=check,check_conflict=bc,covered=covered,passes=passed,
                       tested=sum(int(r[-2][i]) for r in subset),hits=sum(int(r[-1][i]) for r in subset))

def run():
    e=resume()
    labels=read(SHARED/'khazar3_public_samples.tsv')
    book=people(e)
    lookup={int(p['row']):p['panel'] for p in book}
    d=dict(np.load(WORK/'data.npz'))
    required=forced(*d['gt'][d['ids']])[0]
    s,x,y,z=d['truth'].transpose(1,0,2)
    # Reuse every set of four donor haplotypes to construct a true continuous pair.
    control=forced(np.where(d['inputs'][0,0]==3,3,s+x),np.where(d['inputs'][1,0]==3,3,s+y))[0]
    rows=[]
    trials=[]
    rng=np.random.default_rng(4502913)
    for source,gt in [('Behar',d['gt']),('Bray',d['bg'])]:
        ids=[i for i in range(len(gt)) if source=='Bray' or i not in d['ids']]
        grid=(gt<3).any(0)
        for k,row in enumerate(search(d,grid,required,gt[ids])):
            i=ids[k//3]
            if source=='Behar':
                broad=labels[i]['broad_group']
                panel=labels[i]['fine_pop'] if broad.endswith('_Jewish') else broad
                if panel in ('Sephardic_Jews','Ashkenazy_Jews'):
                    panel=lookup.get(i,panel)
            else:
                panel='Ashkenazi'
            rows.append(dict(array=source,index=i,panel=panel,**row))
        mask=gt[rng.choice(ids,size=len(s),replace=False)]==3
        for kind,c in [('carrier',s+z),('unrelated',np.roll(y+z,1,axis=0))]:
            for k,row in enumerate(search(d,grid,control,np.where(mask,3,c))):
                trials.append(dict(array=source,index=k//3,kind=kind,**row))
    e.save('carriers',rows)
    e.save('trials',trials)
    print('candidates',Counter((r['array'],r['panel'],r['scope']) for r in rows if r['passes']))
    print('passes',Counter((r['array'],r['kind'],r['scope']) for r in trials if r['passes']))

if __name__=='__main__':
    run()
