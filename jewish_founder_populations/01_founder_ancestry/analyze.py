from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from public import TS,COHORT,read,Evidence,at_least,standardized
OUT=HERE/'outputs'

def partial(x,y):
    x=x-x.mean()
    z=standardized(y)
    return standardized(x-z*(x@z))

def between():
    book=read(TS/'outputs/ashkenazi_cline_per_individual.tsv')
    rng=np.random.default_rng(8909)
    rows=[]
    for key,label,n in [('AJ272','Gladstein–Hammer',269),('GSE23636_unrel','Bray',467)]:
        sample=[r for r in book if r['cohort']==key and r['is_ancestry_outlier']=='False']
        assert len(sample)==n
        def array(k):
            return np.array([float(r[k]) for r in sample])
        parts=['odd','even']
        x=[array('alpha_slav_'+p) for p in parts]
        z=[partial(array('alpha_lev_'+p),x[i]) for i,p in enumerate(parts)]
        perms=rng.permuted(np.tile(np.arange(n,dtype='i4'),(9999,1)),axis=1)
        r=z[0]@z[1]
        tail=at_least(z[0][perms]@z[1],r)
        for a,b,tag in [('Ashkenaz_ErfME','Knaan_ErfEU','core_east'),('Tsarfat_4_ROQ','Ashkenaz_ErfME','west_core')]:
            for limit in [8,6]:
                ys=[]
                for i,p in enumerate(reversed(parts)):
                    field='_'+p+str(limit)
                    ys.append(partial(array(a+field)-array(b+field),x[i]))
                u,v=[l@m for l,m in zip(z,ys)]
                stat=(u+v)/2
                null=sum(l[perms]@m for l,m in zip(z,ys))/2
                rows.append(dict(cohort=label,n=n,comparison=tag,min_cm=limit,repeatability=r,
                                 p_repeat=tail,odd_even=u,even_odd=v,mean=stat,p=at_least(null,stat)))
    return rows

def local():
    chrom=read(OUT/'chromosomes.tsv')
    null=np.array([float(r['numerator']) for r in read(OUT/'permutations.tsv')])
    rng=np.random.default_rng(26481)
    draw=rng.integers(22,size=(10000,22))
    rows=[]
    for key in dict.fromkeys(r['test'] for r in chrom):
        group=[r for r in chrom if r['test']==key]
        x,y=[np.array([float(r[k]) for r in group]) for k in ['numerator','denominator']]
        assert len(x)==22 and y.min()>0
        lo,hi=np.quantile(x[draw].sum(1)/y[draw].sum(1),[.025,.975])
        drop=(x.sum()-x)/(y.sum()-y)
        rows.append(dict(test=key,n=sum(int(r['segments']) for r in group),estimate=x.sum()/y.sum(),
                         lower=lo,upper=hi,min_drop=drop.min(),max_drop=drop.max(),
                         p=at_least(null,x.sum()) if key=='primary' else 'NA'))
    return rows

def decisions(a,b):
    c=read(OUT/'continuity.tsv')
    freq=float(read(OUT/'alignment.tsv')[0]['r'])>.90
    continuity=int(c[0]['passed'])>max(int(r['passed']) for r in c[1:])
    primary=a[0]
    return [dict(alignment=freq,continuity=continuity,
                 local_supported=freq and continuity and primary['n']>=100 and primary['lower']>0
                 and primary['p']<=.025 and min(r['min_drop'] for r in a)>0,
                 replicated=all(r['repeatability']>0 and r['p_repeat']<=.025 and r['mean']>0 and
                                (r['min_cm']==6 or r['p']<=.025) for r in b if r['comparison']=='core_east'))]

def figure(a,b):
    from charts import panels,bars,finish,TEAL,STEEL,COPPER
    l,r=panels('Ancestry and sharing in Ashkenazi samples','Affinity on shared intervals','Prediction across chromosomes',
               'Left, Bray pairs compared with the cohort at the same sites. Right, Levantine affinity and the Erfurt core minus eastern difference.')
    for i,row in enumerate(a):
        l.plot([row['lower']*100,row['upper']*100],[i,i],color=TEAL,lw=2)
        l.scatter(row['estimate']*100,i,color=TEAL)
    l.axvline(0,color='gray',lw=1)
    l.set_yticks(range(5),['Primary','Spanish baseline','At least 12 cM','Transversions','Before filtering'])
    l.set_ylim(4.5,-.5)
    l.set_xlabel('Percent of reference separation with 95% intervals',labelpad=8)
    bars(r,['Gladstein–Hammer\n8 cM','6 cM','Bray\n8 cM','6 cM '],[v['mean'] for v in b if v['comparison']=='core_east'],
         'Partial correlation', [STEEL,STEEL,COPPER,COPPER])
    finish(HERE)

if __name__=='__main__':
    ev=Evidence(HERE)
    a,b=local(),between()
    ev.save('local',a)
    ev.save('between',b)
    ev.save('decisions',decisions(a,b))
    figure(a,b)
