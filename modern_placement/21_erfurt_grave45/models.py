"""The same four observations are used once in each explicit pedigree."""
from collections import Counter
from stage import check

OBSERVED = ('son','mother','daughter','woman')
GROUPS = ('outside','paternal','maternal','both')
ORIGIN = 'outside_full'
TOL = 1.e-5
MARGIN = 2.


def families():
    mother = (('mother','son'),('mother','daughter'))
    full = mother+(('father','son'),('father','daughter'))
    def make(label,group,degree,edges):
        return dict(model=label,group=group,degree=str(degree),links=edges)
    yield make(ORIGIN,'outside',0,full)
    for group,p in [('paternal','father'),('maternal','mother')]:
        def add(label,degree,*arcs):
            return make(group+'_'+label,group,degree,full+arcs)
        yield add('grandmother',2,('woman',p))
        yield add('aunt',2,('x',p),('y',p),('x','woman'),('y','woman'))
        yield add('great_grandmother',3,('woman','a'),('a',p))
        shared = (('x','woman'),('x','a'),('a',p))
        yield add('great_aunt',3,*shared,('y','woman'),('y','a'))
        yield add('half_great_aunt',4,*shared)
        branches = (('x','a'),('x','b'),('a','woman'))
        yield add('parent_half_cousin',5,*branches,('b',p))
        yield add('grandparent_half_cousin',6,*branches,('b','c'),('c',p))
    yield make('both_great_grandmother','both','3+3',full+(
        ('woman','a'),('a','mother'),('woman','b'),('b','father')))
    separate = mother+(('f1','son'),('f2','daughter'))
    yield make('outside_half','outside',0,separate)
    yield make('outside_brothers','outside',0,separate+(
        ('x','f1'),('x','f2'),('y','f1'),('y','f2')))


HISTORIES = list(families())
MODELS = {r['model']:r for r in HISTORIES}
NAMES = list(MODELS)


def lineage(edges):
    parents = {k:[] for k in OBSERVED}
    for p,c in edges:
        parents.setdefault(p,[])
        parents.setdefault(c,[]).append(p)
    order = {}
    while parents:
        ready = sorted(k for k,v in parents.items() if set(v)<=order.keys())
        check(ready,'ancestral cycle')
        for k in ready:
            pp = sorted(parents.pop(k))
            check(len(set(pp))==len(pp)<=2,k)
            order[k] = pp
    return order


def coefficients(order):
    # Additive relationships among relatives under the specified founder assumptions.
    kin = {}
    for c,pp in order.items():
        for k in list(kin):
            if k[0]!=k[1]:
                continue
            b = k[0]
            kin[c,b] = kin[b,c] = sum(kin[a,b] for a in pp)/2
        kin[c,c] = 1+(kin[tuple(pp)]/2 if len(pp)==2 else 0.)
    check(kin['woman','son']==kin['woman','daughter'],'symmetric children')
    return (kin['woman','son'],kin['woman','mother'],kin['son','daughter'])


def possible(order,people):
    # (i,j,d) requires year(j) - year(i) <= d. Death is a separate variable.
    edges = []
    for name,r in zip(OBSERVED,people,strict=True):
        early,late = map(int,r['date'].split()[0].split('-'))
        lo,hi = (50,100) if r['age']=='50+' else map(int,r['age'].split('-'))
        death = 'end_'+name
        edges.extend([('zero',death,min(late,1349)),(death,'zero',-early),
                      (name,death,hi),(death,name,-lo)])
    for c,pp in order.items():
        for p in pp:
            edges.extend([(p,c,60),(c,p,-12)])
            if p in OBSERVED:
                edges.append(('end_'+p,c,0))
    dates = {s:0 for i,j,d in edges for s in (i,j)}
    for _ in range(len(dates)):
        for i,j,d in edges:
            dates[j] = min(dates[j],dates[i]+d)
    return all(dates[j]<=dates[i]+d for i,j,d in edges)


def catalogue(people):
    for r in HISTORIES:
        arcs = r['links']
        order = lineage(arcs)
        n = Counter(p for p,c in arcs)
        bits = sum(bool(order[p]) or n[p]>1 for p,c in arcs)
        child,mother,siblings = coefficients(order)
        expected = {'outside':0.,'both':.25}.get(r['group'])
        if expected is None:
            expected = 2.**(-int(r['degree']))
        check(child==expected and possible(order,people),r['model'])
        yield dict(model=r['model'],group=r['group'],degree=r['degree'],feasible=1,
                   states=2**bits,child=child,mother=mother,siblings=siblings,
                   edges=','.join(f'{p}>{c}' for p,c in arcs))


def best(scores,group=None):
    candidates = [m for m in NAMES if group is None or MODELS[m]['group']==group]
    return max(candidates,key=scores.get)


def decide(scores):
    lead = best(scores)
    retained = [k for k in NAMES if scores[lead]-scores[k]<=MARGIN]
    groups = sorted({MODELS[k]['group'] for k in retained})
    degrees = sorted({MODELS[k]['degree'] for k in retained})
    winners = [k for k in NAMES if scores[lead]-scores[k]<=TOL]
    return dict(lead=lead,top=','.join(winners),retained=','.join(retained),groups=','.join(groups),
                resolved=groups[0] if len(groups)==1 else 'open',
                degree=degrees[0] if len(degrees)==len(groups)==1 else 'open')


def contrasts(scores):
    base = scores[ORIGIN]
    return {g:round(scores[best(scores,g)]-base,7) for g in GROUPS}


def agreement(a,b):
    side = a['resolved'] if a['resolved']==b['resolved'] else 'open'
    degree = a['degree'] if side!='open' and a['degree']==b['degree'] else 'open'
    return side,degree
