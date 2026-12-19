"""Construct zero-inclusive pair data and comparable panel sizes after omissions."""
from collections import defaultdict
import numpy as np
from panel import OUT,EDGES,GROUPS,N,read,counts,pairs
from model import indices,FEATURES,shape_features

def observed():
    people=read(OUT/'people.tsv')
    names={k:[r['id'] for r in people if r['group']==k] for k in N}
    mixed={r['id'] for r in read(OUT/'burials.tsv') if r['assay']!='1240k'}
    events=[r for r in read(OUT/'segments.tsv') if r['passes']=='True']
    variants=[('primary','all'),('regularized','all'),('single','1240k'),('long','12')]
    variants.extend(('person',r['id']) for r in people)
    variants.extend(('chromosome',str(i)) for i in range(1,23))
    by_pair=[]
    tables=[]
    direct=[]
    vectors=[]
    for kind,value in variants:
        remove=mixed if kind=='single' else {value} if kind=='person' else set()
        ids={k:[q for q in people0 if q not in remove] for k,people0 in names.items()}
        sizes={k:len(v) for k,v in ids.items()}
        mode='regularized' if kind=='regularized' else 'pool'
        kept=defaultdict(list)
        for e in events:
            if e['method']!=mode or e['left'] in remove or e['right'] in remove:
                continue
            if (kind=='long' and float(e['cm'])<12) or (kind=='chromosome' and e['chrom']==value):
                continue
            kept[e['group'],e['left'],e['right']].append(e)
        one=[]
        for group in GROUPS:
            a,b=group
            rows=[]
            valid=[]
            for i,j in indices(group,sizes).T:
                key=group,ids[a][i],ids[b][j]
                hits=kept.get(key,[])
                valid.extend(hits)
                lengths=[float(q['cm']) for q in hits]
                values=counts(lengths) if hits else np.zeros(5,int)
                rows.append(values)
                if kind=='primary':
                    by_pair.append(dict(group=group,left=key[1],right=key[2],segments=len(hits),cm=sum(lengths),
                                        **dict(zip(FEATURES[:5],values))))
            array=np.array(rows)
            measurements=shape_features(array[None],group,sizes)[0]
            one.append(measurements)
            tables.append(dict(check=kind,omit=value,group=group,pairs=len(rows),total=len(valid),
                               long=measurements[2:5].sum(),cm=sum(float(q['cm']) for q in valid),
                               **dict(zip(FEATURES,measurements))))
            if group in ('IE','AE'):
                for label,prefix in [('all',''),('tv','tv_')]:
                    n=sum(int(q['observed' if label=='all' else 'tv']) for q in valid)
                    score=sum(float(q[prefix+'adv']) for q in valid)
                    direct.append(dict(check=kind,omit=value,group=group,sites=label,markers=n,
                                       sum_advantage=score,mean=score/n if n else 0.))
        vectors.append(one)
    return variants,np.array(vectors),dict(pairs=by_pair,observed=tables,agreement=direct)
