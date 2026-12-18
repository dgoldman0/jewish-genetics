"""Enumerate every possible match when medieval profiles are reassigned."""
from collections import defaultdict
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from medieval import CORE,EASTERN,CROSS,ASH

def intersections(modern,ancient,book):
    def stratum(i):
        p=book[i]
        return p['group'] if p['panel']==ASH else p['panel']
    store=defaultdict(list)
    for r in ancient:
        if r['group']==EASTERN:
            continue
        store[int(r['chrom']),stratum(int(r['index']))].append(r)
    hits=[]
    for j,r in enumerate(modern):
        ch=int(r['chrom'])
        a,b=map(int,(r['left'],r['right']))
        for x in store[ch,stratum(a)]:
            for y in store[ch,stratum(b)]:
                if x['person']!=y['person'] or x['index']==y['index']:
                    continue
                v=(x,y,r)
                start=max(float(p['start_cm']) for p in v)
                end=min(float(p['end_cm']) for p in v)
                left=max(int(p['start_bp']) for p in v)
                right=min(int(p['end_bp']) for p in v)
                if end<=start or right<=left:
                    continue
                i,k=int(x['index']),int(y['index'])
                hits.append(dict(segment=j,site='Erfurt' if x['group']==CORE else 'Tarrega',
                                 person=x['person'],profile_a=i,profile_b=k,chrom=ch,start_bp=left,
                                 end_bp=right,overlap=round(end-start,6),observed=i==a and k==b))
    return hits
