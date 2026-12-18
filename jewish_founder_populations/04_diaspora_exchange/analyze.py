"""All allocations of the two focal Jewish panels and omission checks."""
from itertools import combinations
import numpy as np
from scan import HERE
from public import MED,Evidence,read
from comparisons import JEWISH,ASH,CORE,EASTERN,SIDES,NETWORK,sample,medieval_cases,agreement

OUT=HERE/'outputs'
def balance(values):
    a,b=np.moveaxis(values,-1,0)
    return (a-b)/np.where(a+b>0,a+b,np.nan)

def calculate():
    book=read(MED/'outputs/people.tsv')
    roster=read(NETWORK/'outputs/roster.tsv')
    anc=read(NETWORK/'outputs/medieval.tsv')
    modern=read(OUT/'segments.tsv')
    groups={p:sample(book,p) for p in JEWISH}
    assert list(map(len,groups.values()))==[10,8,10]
    people=sum(groups.values(),[])
    panels=np.array([book[i]['panel'] for i in people])
    mapping={r['id']:r['group'] for r in roster}
    allocation=np.zeros((43758,18),float)
    for j,members in enumerate(combinations(range(18),10)):
        allocation[j,list(members)]=1
    assert j==43757
    rows=[]
    tests=[]
    drops=[]
    support=[]
    for era,variants,sides in [('modern',{'pool':sample(book,ASH),'regularized':sample(book,ASH)},SIDES),
                               ('Erfurt',medieval_cases(roster),[CORE,EASTERN])]:
        for variant,partners in variants.items():
            side=[sides.index(book[i]['group'] if era=='modern' else mapping[i]) for i in partners]
            size=np.bincount(side)
            for limit in [8,12]:
                tag=dict(era=era,variant=variant,minimum=limit)
                cube=np.zeros((len(people),len(partners),22))
                links=[]
                if era=='modern':
                    intervals=[(int(r['left']),int(r['right']),r) for r in modern if r['passes']=='True' and r['method']==variant]
                else:
                    intervals=[(int(r['index']),r['person'],r) for r in anc if r['person'] in partners and r['panel'] in groups]
                for i,k,r in intervals:
                    if float(r['cm'])>=limit:
                        cube[people.index(i),partners.index(k),int(r['chrom'])-1]+=float(r['cm'])
                        links.append((i,k,r))
                def values(arr,keep):
                    return np.column_stack([arr[:,keep&(np.array(side)==s)].sum(2).mean(1) for s in [0,1]])
                allp=np.ones(len(partners),bool)
                v=values(cube,allp)
                for panel,ids in groups.items():
                    means=v[panels==panel].mean(0)
                    records=[(k,r) for i,k,r in links if i in ids]
                    counts=[sum(side[partners.index(k)]==j for k,r in records) for j in (0,1)]
                    rows.append(dict(**tag,panel=panel,participants=len(ids),first_n=size[0],second_n=size[1],
                                first_segments=counts[0],second_segments=counts[1],first_cm=means[0],second_cm=means[1],
                                balance=balance(means),segments=len(records)))
                    if era=='Erfurt':
                        for s in sides:
                            rr=[r for k,r in records if mapping[k]==s]
                            support.append(dict(**tag,panel=panel,group=s,segments=len(rr),**agreement(rr)))
                effect=balance(allocation@v[:18])-balance((1-allocation)@v[:18])
                finite=np.isfinite(effect)
                assert finite[0]
                tail=(effect[finite]>=effect[0]-1e-12).mean()
                tests.append(dict(**tag,difference=effect[0],defined=finite.sum(),p=tail))
                def omit(what,who,u,keepers):
                    means=[u[(panels==k)&keepers].mean(0) for k in JEWISH]
                    vals=balance(np.array(means))
                    drops.append(dict(**tag,omit=what,identity=who,Italy=vals[0],Bulgaria=vals[1],
                                      Turkey=vals[2] if np.isfinite(vals[2]) else 'NA',
                                      difference=vals[0]-vals[1]))
                keep=np.ones(len(people),bool)
                for i in people:
                    omit('participant',i,v,np.array(people)!=i)
                for k in partners:
                    omit('partner',k,values(cube,np.array(partners)!=k),keep)
                for c in range(22):
                    omit('chromosome',c+1,values(cube[:,:,np.arange(22)!=c],allp),keep)
    main=[r for r in tests if r['variant'] in ('pool','primary') and r['minimum']==8]
    ppass=len(main)==2 and all(r['difference']>0 and r['p']<=.025 and r['defined']==43758 for r in main)
    enough=min(r['segments'] for r in rows if r['variant'] in ('pool','primary') and
               r['minimum']==8 and r['panel']!='Turkey')>=10
    stable=all(r['difference']>0 for r in drops+tests)
    tv=all(r['tv_markers'] and r['tv_advantage']>0 for r in support if r['panel']!='Turkey')
    verdict=dict(tails=ppass,segments=enough,omissions=stable,transversions=tv,supported=ppass and enough and stable and tv)
    return dict(sharing=rows,tests=tests,omissions=drops,agreement=support,decisions=[verdict])

def figure(t):
    from charts import panels,finish,TEAL,COPPER
    axes=panels('Sharing with living Ashkenazim and medieval Erfurt','Living comparison samples','Medieval Erfurt',
                'Mean total length per pair includes participants with no qualifying segment. Each match spans at least 8 cM.')
    for a,tag,labels in zip(axes,['pool','primary'],[['Western','Eastern'],['Core','Eastern']]):
        s=[r for r in t['sharing'] if r['variant']==tag and r['minimum']==8]
        for i,(col,key) in enumerate(zip([TEAL,COPPER],['first_cm','second_cm'])):
            a.barh(np.arange(2,-1,-1)+(.17-i*.34),[r[key] for r in s],height=.30,label=labels[i],color=col)
        a.set_yticks([2,1,0],['Italian Jews','Bulgarian Jews','Turkish Jews'])
        a.set_xlabel('Centimorgans per pair',labelpad=8)
        a.legend(frameon=False,loc='lower right')
    finish(HERE)

if __name__=='__main__':
    e=Evidence(HERE)
    tables=calculate()
    for name,rows in tables.items():
        e.save(name,rows)
    figure(tables)
