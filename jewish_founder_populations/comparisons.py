"""Use identical diploid searches across the public modern comparison groups."""
import numpy as np
from public import Evidence,BEHAR,ITA,SITES,freq,MED
from medieval import NETWORK,arrays,people,SIDES,ASH,CORE,EASTERN
from matches import Search
JEWISH=['Italy','Bulgaria','Turkey']
REGIONS=['CTRL_Lithuanian_Belo','CTRL_French','CTRL_Italian_NorthCent','CTRL_Italian_South']

def sample(book,tag):
    return [i for i,v in enumerate(book) if tag in (v['panel'],v['group'],v['fine'])]

def scan(here,panels):
    e=Evidence(here)
    book=people(e)
    engine=Search(e)
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    lo=np.searchsorted(key,main)
    pooled=np.clip(freq(x),.01,.99)
    def adjusted(ids):
        a=x[ids]
        counted=(a<3).sum(0)*2.
        alleles=np.where(a<3,a,0).sum(0).astype(float)
        return np.clip((alleles+20*pooled)/(counted+20),.01,.99)
    segments=[]
    for panel in panels:
        left=sample(book,panel)
        for model in ['pool','regularized']:
            for side in SIDES:
                right=sample(book,side)
                assert len(right)==9
                f=pooled if model=='pool' else (adjusted(left)+adjusted(right))*.5
                for a,b,l,r,length in engine.calls(ch,cm,x[left],x[right],f):
                    i,j=left[a],right[b]
                    if panel==ASH and i>=j:
                        continue
                    u,v=g[[i,j],lo[l]:lo[r]]
                    n=int(((u<3)&(v<3)).sum())
                    op=int((((u==0)&(v==2))|((u==2)&(v==0))).sum())
                    segments.append(dict(method=model,panel=panel,left=i,right=j,side=side,chrom=ch[l],
                                    start_bp=bp[l],end_bp=bp[r],cm=length,markers=r-l+1,unused=n,opposite=op,
                                    passes=bool(n>=75 and op*100<=n)))
    orig=e.table(ITA,'segments',BEHAR)
    overlap=set(panels)&{'Italy','Turkey','CTRL_Italian_NorthCent','CTRL_Italian_South',ASH}
    def series(rows):
        return sorted(tuple(str(r[k]) for k in orig[0]) for r in rows if r['panel'] in overlap)
    assert series(segments)==series(orig)
    e.save('segments',segments)
    if panels==JEWISH:
        e.table(MED,'labels','GEO GSE21478, '+BEHAR)
    e.table(NETWORK,'medieval',BEHAR+', '+SITES)
    e.table(NETWORK,'roster',SITES)
    e.close()
    print('Replayed',len(series(orig)),'archived candidates. Total candidates',len(segments))

def medieval_cases(roster):
    groups={r['id']:r for r in roster if r['group'] in (CORE,EASTERN)}
    return dict(primary=list(groups),
                unrelated=[k for k,v in groups.items() if v['kin']=='False'],
                single=[k for k,v in groups.items() if v['assay']=='1240k'],
                strict=[k for k,v in groups.items() if v['assay']=='1240k' and v['kin']=='False'])

def agreement(rows):
    z={}
    for prefix in ['','tv_']:
        n=sum(int(r[prefix+'n']) for r in rows)
        adv=sum(float(r[prefix+'adv']) for r in rows)
        z[prefix+'markers']=n
        z[prefix+'advantage']=adv/n if n else 'NA'
    return z
