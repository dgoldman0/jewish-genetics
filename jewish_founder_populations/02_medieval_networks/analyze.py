"""Compare three-way overlap counts with whole-profile permutations."""
import numpy as np
from itertools import combinations
from links import HERE,intersections
from medieval import CORE,CROSS,ASH
from public import MED,read,at_least,Evidence
OUT=HERE/'outputs'

def phase_examples():
    out=[]
    for label,seq in [('common',['000','000','000']),('different',['000','001','010'])]:
        copies=[{a,a.translate(str.maketrans('01','10'))} for a in seq]
        for i,pair in enumerate(copies):
            u,v=sorted(pair)
            dosage=''.join(str(int(a)+int(b)) for a,b in zip(u,v))
            out.append(dict(case=label,person=i+1,first=u,second=v,dosage=dosage,common=len(set.intersection(*copies))))
    return out

def omissions(modern,candidates,book):
    observed=read(OUT/'partners.tsv')
    individuals=sorted({int(r[k]) for r in observed for k in ('left','right')})
    result=[]
    for omit in [None]+individuals:
        rng=np.random.default_rng(66111)
        perm=np.tile(np.arange(len(book),dtype='i2'),(10000,1))
        for label in CROSS+['Western_Ashkenazi','Eastern_Ashkenazi']:
            idx=[i for i,r in enumerate(book) if i!=omit and label in (r['panel'],r['group'])]
            perm[1:,idx]=rng.permuted(perm[1:,idx],axis=1)
        hits={}
        pairs=set()
        keep=[]
        for h in candidates:
            key=h['segment']
            r=modern[key]
            i,j=int(r['left']),int(r['right'])
            if (r['method']!='pool' or r['panel'] not in CROSS or h['site']!='Erfurt'
                    or h['overlap']<4 or omit in (i,j,h['profile_a'],h['profile_b'])):
                continue
            valid=(perm[:,i]==h['profile_a'])&(perm[:,j]==h['profile_b'])
            hits[key]=hits.get(key,False)|valid
            if valid[0]:
                pairs.add((i,j))
                keep.append({i,j,h['person']})
        totals=sum(hits.values(),start=np.zeros(10000,int))
        disjoint=max(k for k in range(len(keep)+1)
                     if any(len(set().union(*s))==3*k for s in combinations(keep,k)))
        result.append(dict(omit='none' if omit is None else omit,count=totals[0],pairs=len(pairs),
                           disjoint=disjoint,expected=totals[1:].mean(),p=at_least(totals[1:],totals[0])))
    return result

def calculate():
    modern=read(OUT/'modern.tsv')
    ancient=read(OUT/'medieval.tsv')
    book=read(MED/'outputs/people.tsv')
    roster=read(OUT/'roster.tsv')
    observed=read(OUT/'observed.tsv')
    candidates=intersections(modern,ancient,book)
    rng=np.random.default_rng(87343)
    perm=np.tile(np.arange(len(book),dtype='i2'),(10000,1))
    for label in CROSS+['Western_Ashkenazi','Eastern_Ashkenazi']:
        sel=[i for i,r in enumerate(book) if label in (r['panel'],r['group'])]
        perm[1:,sel]=rng.permuted(perm[1:,sel],axis=1)
    matches=[]
    for h in candidates:
        r=modern[h['segment']]
        mask=(perm[:,int(r['left'])]==h['profile_a'])&(perm[:,int(r['right'])]==h['profile_b'])
        assert bool(mask[0])==h['observed']
        matches.append((h,mask))
    counts=[]
    support=[]
    decisions=[]
    for site in ['Erfurt','Tarrega']:
        names=[r['id'] for r in roster if (r['group']==CORE if site=='Erfurt' else r['group'].startswith('Tarrega'))]
        def test(panel='cross',method='pool',length=4,omit='none'):
            ids={i for i,r in enumerate(modern) if r['method']==method and
                 (r['panel'] in CROSS if panel=='cross' else r['panel']==panel)}
            z={}
            true=[]
            for h,m in matches:
                j=h['segment']
                if j in ids and h['site']==site and h['person']!=omit and h['overlap']>=length:
                    z[j]=z.get(j,False)|m
                    if m[0]:
                        true.append(h)
            n=sum(z.values(),start=np.zeros(10000,int))
            row=dict(site=site,panel=panel,model=method,min_cm=length,omit=omit,total=len(ids),
                     count=n[0],expected=n[1:].mean(),p=at_least(n[1:],n[0]),
                     burials=len({h['person'] for h in true}),pairs=len({(h['profile_a'],h['profile_b']) for h in true}),
                     chromosomes=len({h['chrom'] for h in true}))
            counts.append(row)
            return row
        def score(assay,omit='none'):
            rows=[r for r in observed if r['site']==site and r['person']!=omit and float(r['overlap'])>=4 and
                  modern[int(r['segment'])]['panel'] in CROSS and modern[int(r['segment'])]['method']=='pool' and
                  (r['assay']!='capture' if assay=='all' else r['assay']==assay)]
            row=dict(site=site,assay=assay,omit=omit)
            for tag in ('','tv_'):
                n=sum(int(r[tag+'n']) for r in rows)
                row[tag+'n']=n
                row[tag+'advantage']=sum(float(r[tag+'adv']) for r in rows)/n if n else 'NA'
            support.append(row)
            return row
        main=test()
        test(length=0)
        runs=[test(length=6),test(method='regularized')]+[test(omit=k) for k in names]
        for p in CROSS+[ASH]:
            test(panel=p)
        allsites=score('all')
        checks=[allsites,score('1240k' if site=='Erfurt' else 'capture')]
        if site=='Tarrega':
            checks.extend(score('all',k) for k in ['ROQ2','ROQ13'])
        count_pass=(main['p']<=.025 and min(main[k] for k in ['burials','pairs','chromosomes'])>=3
                    and all(x['count']>x['expected'] for x in runs))
        observed_pass=(allsites['n']>=100 and allsites['tv_n']>=20 and all(x['n'] and x['tv_n'] and
                       min(x['advantage'],x['tv_advantage'])>0 for x in checks))
        decisions.append(dict(site=site,count_pass=count_pass,observed_pass=observed_pass,
                              network=count_pass and observed_pass,copy_identified=False))
    return dict(intersections=candidates,counts=counts,support=support,decisions=decisions,phase_examples=phase_examples(),
                omissions=omissions(modern,candidates,book))

def figure(rows):
    from charts import panels,bars,finish,TEAL,STEEL
    axes=panels('Three people matching on the same stretch of DNA','Modern pairs from two communities','Within the Ashkenazi sample',
                'Each modern match counts once if both people also match the same medieval person across at least 4 cM.')
    for a,panel in zip(axes,['cross',ASH]):
        s=[r for r in rows if r['panel']==panel and r['omit']=='none' and r['min_cm']==4 and r['model']=='pool']
        labels=['Erfurt','Tàrrega']
        a.barh([1.17,.17],[r['count'] for r in s],height=.30,label='Observed',color=TEAL)
        a.barh([.83,-.17],[r['expected'] for r in s],height=.30,label='Shuffle mean',color=STEEL)
        a.set_yticks([1,0],labels)
        a.set_xlabel('Segments among '+str(s[0]['total'])+' matches',labelpad=8)
        a.legend(frameon=False,loc='lower right')
    finish(HERE)

if __name__=='__main__':
    e=Evidence(HERE)
    tables=calculate()
    for name,rows in tables.items():
        e.save(name,rows)
    figure(tables['counts'])
