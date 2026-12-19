"""Scan every pair involving either modern group with the unchanged pooled detector."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from locus import PAIR,BEHAR,PREV,TRACK,resume,people,arrays,freq
from matches import Search

def run():
    e=resume()
    for name in ('matches','medieval'):
        e.bind(TRACK/(name+'.py'),'Public grid and search functions')
    book=people(e)
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    engine=Search(e)
    boundary=np.searchsorted(key,main)
    pool=np.clip(freq(x),.01,.99)
    roster=[i for i,p in enumerate(book) if p['panel'] in ('Italy','Ashkenazi')]
    assert len(roster)==28
    def scan(i):
        rows=[]
        ids=[j for j in range(len(x)) if j not in roster or i<j]
        for _,k,l,r,length in engine.calls(ch,cm,x[[i]],x[ids],pool):
            j=ids[k]
            sl=slice(boundary[l],boundary[r])
            u,v=g[[i,j],sl]
            n=((u<3)&(v<3)).sum()
            op=(((u==0)&(v==2))|((u==2)&(v==0))).sum()
            if n>=75 and op*100<=n:
                rows.append(dict(i=i,j=j,panel_i=book[i]['panel'],panel_j=book[j]['panel'],
                                 chrom=ch[l],start_bp=bp[l],end_bp=bp[r],start_cm=cm[l],end_cm=cm[r],
                                 cm=length,unused=n,opposite=op))
        return rows
    with ThreadPoolExecutor(3) as jobs:
        hits=sum(jobs.map(scan,roster),[])
    def identity(i,j,r):
        return (*sorted([int(i),int(j)]),*[str(r[k]) for k in ('chrom','start_bp','end_bp','cm','unused','opposite')])
    prev=[identity(r['left'],r['right'],r) for r in e.table(PREV,'segments',BEHAR)
          if r['method']=='pool' and r['group'] in ('IA','II','AA') and r['passes']=='True']
    assert sorted(prev)==sorted(identity(r['i'],r['j'],r) for r in hits if r['j'] in roster)
    print(len(hits),'verified',len(prev))
    e.save('edges',hits)
    e.close()

if __name__=='__main__':
    run()
