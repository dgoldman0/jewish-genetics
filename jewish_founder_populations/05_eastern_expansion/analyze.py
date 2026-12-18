"""Eastern European sharing, exact regional comparisons and conditional sensitivity."""
from itertools import combinations
import numpy as np
from scan import HERE
from public import MED,Evidence,read,at_least,standardized
from comparisons import ASH,REGIONS,CORE,EASTERN,SIDES,NETWORK,sample,medieval_cases,agreement

OUT=HERE/'outputs'
FINE=['Lithuanians','Belorussian']
def allocations():
    labels=np.full((48620,18),-1/9)
    for j,row in enumerate(combinations(range(18),9)):
        labels[j,list(row)]=1/9
    assert j==48619
    return labels

def power(x,labels):
    rng=np.random.default_rng(469911)
    # Reuse a fixed random sample of label assignments across simulated data sets.
    random=labels[rng.choice(len(labels),1999,replace=False)]
    order=rng.permuted(np.tile(np.arange(18),(1000,1)),axis=1)
    rows=[]
    for rate in [0,.5,1,2]:
        simulated=x[order]
        simulated[:,:9]+=rng.poisson(rate,(1000,9))*(10/19)
        null=simulated@random.T
        obs=simulated@labels[0]
        p=(1+(null>=obs[:,None]-1e-12).sum(1))/2000
        hits=(p<=.025)&(obs>0)
        rows.append(dict(mean_added=rate,added_cm_pair=10*rate/19,trials=len(hits),detections=hits.sum(),rate=hits.mean()))
    return rows

def correlation(g,h,perm=None):
    # Pair modern odd with medieval even, then modern even with medieval odd.
    if np.any(np.ptp(g,axis=0)==0) or np.any(np.ptp(h,axis=0)==0):
        return 'NA','NA','NA','NA'
    x,y=map(standardized,g.T)
    u,v=map(standardized,h.T)
    a,b=x@v,y@u
    z=(a+b)/2
    if perm is None:
        return a,b,z,'NA'
    return a,b,z,at_least((x[perm]@v+y[perm]@u)/2,z)

def equivalence():
    rows=[]
    for case,source,contact in [('before','west',16),('after','west',5),('reverse','east',5)]:
        for length in (8,12,16):
            # Two sampled lineages, each 20 transmissions from the common ancestor.
            d=40
            rows.append(dict(history=case,direction_from=source,contact_generations=contact,
                             settlement_generations=10,total_meioses=d,min_cm=length,
                             survival=np.exp(-d*length/100)))
    return rows

def calculate():
    book=read(MED/'outputs/people.tsv')
    roster=read(NETWORK/'outputs/roster.tsv')
    ancient=read(NETWORK/'outputs/medieval.tsv')
    modern=read(OUT/'segments.tsv')
    people=sample(book,SIDES[1])+sample(book,SIDES[0])
    assert len(set(people))==18
    tags=REGIONS+FINE
    donors={p:sample(book,p) for p in tags}
    assert [len(donors[k]) for k in tags]==[19,27,19,24,10,9]
    groups={r['id']:r['group'] for r in roster}
    labels=allocations()
    rng=np.random.default_rng(4612)
    perm=np.column_stack([rng.permuted(np.tile(np.arange(k,k+9),(9999,1)),axis=1) for k in (0,9)])
    summary=[]
    tests=[]
    omitted=[]
    support=[]
    persons=[]
    internal=[]
    for method in ['pool','regularized']:
        for limit in [8,12]:
            tag=dict(method=method,minimum=limit)
            passing=[r for r in modern if r['method']==method and r['passes']=='True' and float(r['cm'])>=limit]
            within=[r for r in passing if r['panel']==ASH]
            internal.append(dict(**tag,pairs=153,segments=len(within),cm_per_pair=sum(float(r['cm']) for r in within)/153))
            cube=np.zeros((18,len(book),2))
            count=np.zeros_like(cube,dtype=int)
            for r in passing:
                if r['panel']==ASH:
                    continue
                k=(people.index(int(r['right'])),int(r['left']),(int(r['chrom'])-1)%2)
                cube[k]+=float(r['cm'])
                count[k]+=1
            for p,ids in donors.items():
                for start,side in zip([0,9],reversed(SIDES)):
                    x=cube[start:start+9,ids].sum(2)
                    summary.append(dict(**tag,panel=p,side=side,pairs=x.size,segments=count[start:start+9,ids].sum(),
                                      matched_pairs=(x>0).sum(),recipients=(x.sum(1)>0).sum(),donors=(x.sum(0)>0).sum(),
                                      cm_per_pair=x.mean()))
            def geography(drop=None):
                east=[i for i in donors[REGIONS[0]] if i!=drop]
                return cube[:,east].mean(1)-sum(cube[:,donors[t]].mean(1) for t in REGIONS[1:])/3
            g=geography()
            geo=g.sum(1)
            effect=labels@geo
            tail=(effect>=effect[0]-1e-12).mean()
            if method=='pool' and limit==8:
                recovery=power(geo,labels)
            for variant,keys in medieval_cases(roster).items():
                h=np.zeros((18,2))
                for group,sign in [(EASTERN,1),(CORE,-1)]:
                    names=[k for k in keys if groups[k]==group]
                    rows=[r for r in ancient if r['person'] in names and int(r['index']) in people and float(r['cm'])>=limit]
                    for r in rows:
                        idx=people.index(int(r['index']))
                        h[idx,(int(r['chrom'])-1)%2]+=sign*float(r['cm'])/len(names)
                    if method=='pool':
                        support.append(dict(minimum=limit,variant=variant,group=group,people=len(names),
                                            segments=len(rows),**agreement(rows)))
                a,b,z,p=correlation(g,h,perm)
                tests.append(dict(**tag,variant=variant,difference=effect[0],p_geo=tail,
                                  odd_even=a,even_odd=b,mean=z,p_correlation=p))
                if method=='pool' and limit==8 and variant=='primary':
                    for j,k in enumerate(people):
                        persons.append(dict(index=k,group=book[k]['group'],east_cm=cube[j,donors[REGIONS[0]]].sum(),
                                        geographic_odd=g[j,0],geographic_even=g[j,1],medieval_odd=h[j,0],medieval_even=h[j,1]))
                if variant=='primary':
                    for who in people+donors[REGIONS[0]]:
                        keep=np.array(people)!=who
                        u=geography(who)[keep]
                        v=h[keep]
                        east=(np.arange(18)<9)[keep]
                        delta=u[east].sum(1).mean()-u[~east].sum(1).mean()
                        omitted.append(dict(**tag,omit=who,role='Ashkenazi' if who in people else 'donor',
                                            difference=delta,mean=correlation(u,v)[2]))
    primary=tests[0]
    geographic=primary['difference']>0 and primary['p_geo']<=.025
    association=primary['mean']!='NA' and primary['mean']>0 and primary['p_correlation']<=.025
    stable=all(r['difference']>0 and r['mean']!='NA' and r['mean']>0 for r in tests+omitted)
    observed=all(r['tv_markers']>0 and min(r['tv_advantage'],r['advantage'])>0 for r in support)
    powered=recovery[0]['rate']<=.05 and recovery[2]['rate']>=.8
    verdict=dict(geography=geographic,association=association,stable=stable,observed=observed,geographic_power=powered,
                 joint_support=geographic and association and stable and observed,identified_date=False)
    return dict(sharing=summary,individuals=persons,within=internal,tests=tests,omissions=omitted,agreement=support,
                recovery=recovery,equivalence=equivalence(),decisions=[verdict])

def figure(t):
    from charts import panels,finish,TEAL,STEEL
    a,b=panels('Eastern European sharing and detection sensitivity','Observed sharing with living samples','Added 10 cM matches in simulation',
               'Nine eastern and nine western Ashkenazi participants. Simulations add detectable matches to the nine eastern participants.')
    for i,(side,col) in enumerate(zip(reversed(SIDES),[TEAL,STEEL])):
        rows=[r for r in t['sharing'] if r['side']==side and r['panel'] in REGIONS and r['method']=='pool' and r['minimum']==8]
        a.barh(np.arange(3,-1,-1)+.17-.34*i,[r['cm_per_pair'] for r in rows],height=.30,color=col,label=side.split('_')[0])
    a.set_yticks([3,2,1,0],['Lithuania and\nBelarus','France','N. and C. Italy','Southern Italy'])
    a.legend(frameon=False,loc='lower right')
    a.set_xlabel('Centimorgans per pair',labelpad=8)
    b.plot([r['mean_added'] for r in t['recovery']],[100*r['rate'] for r in t['recovery']],color=TEAL,marker='o')
    b.axhline(80,ls='--',lw=1,c='grey')
    b.set_ylim(-4,105)
    b.set_ylabel('Detection rate (%)')
    b.set_xlabel('Mean extra matches per eastern participant',labelpad=8)
    finish(HERE)

if __name__=='__main__':
    e=Evidence(HERE)
    tables=calculate()
    for k,r in tables.items():
        e.save(k,r)
    figure(tables)
