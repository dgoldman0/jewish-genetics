"""Finite, sex-specific example histories for the five joint observations."""
from collections import Counter
from itertools import combinations
from stage import IDS,REF,read,check
import helper
from genetic_network.lineages.inheritance import founders

ORDER = helper.OBSERVED = ('son','mother','daughter','woman','man')
BASELINE = 'outside'
MARGIN = 2.
# All introduced people have a specified sex in these examples.
SEX = dict(son='M',mother='F',daughter='F',woman='F',man='M',father='M',
           x='M',y='F',u='M',v='M',a='M',b='M',c='M',z='M')


def histories():
    base = (('mother','son'),('mother','daughter'),('father','son'),('father','daughter'))
    def both(lhs,rhs):
        return (('x',lhs),('x',rhs),('y',lhs),('y',rhs))
    yield BASELINE,base,(0,0,0)
    yield 'paternal_half_brother',base+(('father','man'),),(.25,0,0)
    for label,p in [('paternal','father'),('maternal','mother')]:
        first = both(p,'u')+(('u','man'),)
        second = both('a','b')+(('a',p),('b','u'),('u','man'))
        yield label+'_uncle',base+both(p,'man'),(.25,0,0)
        yield label+'_cousin',base+first,(.125,0,0)
        yield label+'_second_cousin',base+second,(.03125,0,0)
        yield label+'_woman_grandmother',base+(('woman',p),),(0,.25,0)
        yield label+'_woman_great_aunt',base+both('woman','a')+(('a',p),),(0,.125,0)
        distant = (('z','a'),('z','b'),('a','woman'),('b','c'),('c',p))
        yield label+'_woman_distant',base+distant,(0,.015625,0)
        grandmother = (('woman',p),('woman','u'),('x',p),('x','u'),('u','man'))
        yield label+'_cousin_and_grandmother',base+grandmother,(.125,.25,.25)
        yield label+'_cousin_and_great_grandmother',base+first+(('woman','x'),),(.125,.125,.125)
        yield label+'_second_cousin_and_great_grandmother',base+tuple(
            ('woman' if q=='y' else q,r) for q,r in second),(.03125,.125,.125)
    yield 'man_grandmother',base+(('woman','u'),('u','man')),(0,0,.25)
    yield 'man_aunt',base+both('woman','u')+(('u','man'),),(0,0,.25)
    yield 'man_great_aunt',base+both('woman','a')+(('a','u'),('u','man')),(0,0,.125)
    yield 'man_half_great_aunt',base+(('z','woman'),('z','a'),('a','u'),('u','man')),(0,0,.0625)
    yield 'man_half_first_cousin_once_removed',base+(('z','a'),('z','b'),('a','woman'),
                                                      ('b','u'),('u','man')),(0,0,.03125)


FAMILIES = {name:edges for name,edges,_ in histories()}


def catalogue():
    by_id = {r['id']:r for r in read(REF/'people')}
    people = [by_id[k] for k in IDS]
    for name,edges,expected in histories():
        order = helper.lineage(edges)
        check(all(len(set(SEX[p] for p in pp))==len(pp) for pp in order.values()),name)
        check(helper.possible(order,people),name)
        k = {}
        for child,pp in order.items():
            for earlier in order:
                if earlier==child:
                    break
                k[child,earlier] = k[earlier,child] = sum(k[p,earlier] for p in pp)/2
            k[child,child] = 1+(k[tuple(pp)]/2 if len(pp)==2 else 0)
        actual = k['man','son'],k['woman','son'],k['man','woman']
        check(actual==expected and k['son','daughter']==.5 and k['woman','daughter']==actual[1]
              and k['man','daughter']==actual[0],name)
        donors = Counter(p for p,c in edges)
        states = 2**sum(bool(order[p]) or donors[p]>1 for p,c in edges)
        y,mt = (founders(order,SEX,t) for t in ('Y','mt'))
        yield dict(model=name,states=states,feasible=1,man_child=actual[0],woman_child=actual[1],
                   man_woman=actual[2],man_mother=k['man','mother'],woman_mother=k['woman','mother'],
                   same_y=int(y['son']==y['man']),woman_mother_mt=int(mt['woman']==mt['mother']),
                   man_mother_mt=int(mt['man']==mt['mother']),woman_man_mt=int(mt['woman']==mt['man']),
                   edges=','.join(p+'>'+c for p,c in edges))


def batches():
    names = [BASELINE]
    n = 16
    for r in list(catalogue())[1:]:
        if n+r['states']>4096:
            yield names
            names,n = [BASELINE],16
        check(n+r['states']<=4096,'state limit')
        names.append(r['model'])
        n += r['states']
    yield names


def decide(s):
    high = max(s.values())
    return dict(best=','.join(k for k in FAMILIES if high-s[k]<=1e-5),
                retained=','.join(k for k in FAMILIES if high-s[k]<=MARGIN),
                lead_log=round(high,8),outside_retained=int(high<=MARGIN))
