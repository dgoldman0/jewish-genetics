"""Test possible assignments of diploid genotypes to the shared copies of a set of calls."""
from functools import lru_cache
from regions import *

def partitions(n):
    if n==0:
        yield ()
    else:
        for p in partitions(n-1):
            for x in range(max(p,default=-1)+2):
                yield p+(x,)

def restrict(p,ids,subset):
    lookup={}
    return tuple(lookup.setdefault(p[ids.index(i)],len(lookup)) for i in subset)

def slots(edges,m,partition):
    assigned=[set() for _ in range(m)]
    for (u,v),tag in zip(edges,partition):
        assigned[u].add(tag)
        assigned[v].add(tag)
    free=max(partition)+1
    for q in assigned:
        if len(q)>2:
            return
        if len(q)==1:
            q.add(free)
            free+=1
    return np.array([sorted(q) for q in assigned])

def models(q):
    m=q['n_people']
    for z in partitions(q['n_calls']):
        labels=slots(compound(q),m,z)
        if labels is not None:
            yield ''.join(map(str,z)),labels
    if m==3:
        yield 'triangle',np.array([[0,1],[0,2],[1,2]])

def admissible(labels):
    # Each free allele can take either value independently at this marker.
    states=np.array(list(itertools.product(range(2),repeat=int(labels.max())+1)))
    possible=states[:,labels].sum(axis=2)
    values=np.array(list(itertools.product(range(4),repeat=len(labels))))
    return ((possible[None]==values[:,None])|(values[:,None]==3)).all(axis=2).any(axis=1)

def inspect(d,q,x):
    limits,window=local(d,q)
    full=(x<3).all(axis=1)&window
    discovery=full&d['search']
    held=full&~d['search']
    extra=held&~d['check']
    tv=held&d['tv']
    count=[z.sum(1) for z in (discovery,held,extra,tv)]
    n,h,u,t=count
    length=limits[1]-limits[0]
    enough=(length>=2)&(h>=50)&(u>=15)&(t>=8)
    code=np.zeros(full.shape,'i2')
    for j in range(x.shape[1]):
        code=4*code+x[:,j]
    for name,labels in models(q):
        bad=~admissible(labels)[code]
        b,f,g,v=[(z&bad).sum(1) for z in (discovery,held,extra,tv)]
        ok=enough&(100*f<=h)&(100*g<=2*u)&(v<=1)
        yield name,ok,((b+f)==0),dict(span=length,discovery=n[0],d_bad=b[0],held=h[0],bad=f[0],
             new=u[0],new_bad=g[0],tv=t[0],tv_bad=v[0],eligible=enough[0])

def run():
    rows=[]
    calibration=[]
    unique=[]
    for r in REGIONS:
        d=load(r['region'])
        for q in [x for x in TESTS if x['region']==r['region']]:
            index=q['test']
            for name,ok,exact,data in inspect(d,q,samples(d,q)[None]):
                rows.append(dict(test=index,model=name,**data,exact=exact[0],passes=ok[0]))
            if q['n_calls']==1:
                continue
            rng=np.random.default_rng(557723+index)
            for j,c in enumerate(['shared','separate','unrelated']+(['triangle'] if q['n_people']==3 else [])):
                x=controls(d,q,128,c,527063+index*13+j)
                for perturb in (False,True):
                    if perturb:
                        change=(rng.random(x.shape)<.001)&(x<3)
                        x[change]=(x[change]+rng.integers(1,3,change.sum()))%3
                    passed=[]
                    for name,ok,exact,info in inspect(d,q,x):
                        passed.append(ok)
                        calibration.append(dict(test=index,control=c,perturb=perturb,model=name,n=len(ok),
                                                passes=ok.sum(),exact=exact.sum()))
                    accepted=np.array(passed)
                    unique.append(dict(test=index,control=c,perturb=perturb,n=len(x),one=passed[0].sum(),
                                       only_one=(passed[0]&(accepted.sum(0)==1)).sum(),
                                       none=(accepted.sum(0)==0).sum(),ambiguous=(accepted.sum(0)>1).sum()))
    save('assignments',rows)
    save('assignment_controls',calibration)
    save('exclusive_controls',unique)
    for r in rows:
        if r['model'] in ('00','000'):
            print(r['test'],round(r['span'],3),r['held'],r['bad'],r['new_bad'],r['eligible'],r['passes'])

def bounds(rows,require_single=False):
    # A shared label must connect through overlapping calls. A gap cannot
    # join lineages by itself. Single edge quality is tabulated separately.
    for group in REGIONS:
        k=group['region']
        tests=[q for q in TESTS if q['region']==k]
        ids=decode(group['calls'])
        graph={tuple(decode(q['calls'])) for q in tests if q['n_calls']==2}
        def connected(idx):
            seen={idx[0]}
            for _ in idx:
                seen.update(j for j in idx if any(tuple(sorted((i,j))) in graph for i in list(seen)))
            return len(seen)==len(idx)
        options=[]
        excluded=0
        insufficient=0
        for q in tests:
            z=[r for r in rows if int(r['test'])==q['test']]
            if q['n_calls']==1:
                excluded+=z[0]['passes']!='True'
            else:
                insufficient+=z[0]['eligible']!='True'
        for part in partitions(len(ids)):
            if not all(connected([i for i,t in zip(ids,part) if t==tag]) for tag in set(part)):
                continue
            for q in tests:
                if q['n_calls']==1 and not require_single:
                    continue
                model=''.join(map(str,restrict(part,ids,decode(q['calls']))))
                found=[r for r in rows if int(r['test'])==q['test'] and r['model']==model]
                if not found or (found[0]['eligible']=='True' and found[0]['passes']!='True'):
                    break
            else:
                options.append(part)
        values=[len(set(p)) for p in options]
        yield dict(region=k,calls=len(ids),failed_singles=excluded,thin_intersections=insufficient,
                   min_classes=min(values,default='NA'),max_classes=max(values,default='NA'),
                   partitions=','.join(''.join(map(str,z)) for z in options) or 'none')

if __name__=='__main__':
    run()
