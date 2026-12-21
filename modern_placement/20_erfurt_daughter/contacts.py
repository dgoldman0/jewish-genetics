"""Test the earlier bounds, then search the earlier window grid with the daughter's alleles."""
from collections import defaultdict
import sys

import numpy as np
from stage import WORK, REF, TARGETS, TYPES, SIX, BRAY, check, read, save
from prepare import validate, classify
from regions import load

LO, HI = 16369767, 21971326


def targets(src):
    return [r for r in read(src/'people.tsv') if r['role']=='target']


def fixed():
    records = {r['source']:r for r in read(REF/'prior')}
    votes = read(REF/'bounds')
    for label,who in TARGETS.items():
        r = records[label]
        c,l,h = [int(r[k]) for k in ('chrom','start_bp','end_bp')]
        old, = [x for x in votes if x['source']==label and x['id']==who and
                x['mode']=='direct' and x['markers']=='all']
        check([int(old[k]) for k in ('chrom','start_bp','end_bp')]==[c,l,h],label)
        yield who,label,c,l,h
    for person in SIX:
        yield person,'six',6,LO,HI


def array_calls(z,path):
    with np.load(path,allow_pickle=False) as x:
        m = x['bfocus']
        check(np.array_equal(m,(x['bp']>=LO)&(x['bp']<=HI)) and x['bray'].shape==(467,2408),
              'array bounds')
        a,b = x['a'],x['b']
        check(np.array_equal(x['hbp'][a],x['bp'][b]) and np.array_equal(x['ab'][a],x['alleles'][b]),
              'historical and array grid')
        check(np.array_equal(x['hleft'][a],x['left'][b]),'array halves')
        people = x['bray'][list(BRAY)]
        for side,n,dist in [(True,115,29),(False,109,8)]:
            shared = x['left'][b]==side
            typed = (people[:,b]<3).all(0)&shared
            check(int(typed.sum())==n and int((typed&(x['f'][a]!=x['m'][a])).sum())==dist,
                  'previous typed positions')
            check(((people[:,b][:,typed]!=2*(1-x['f'][a][typed])).all()),'previous agreement')
        # Recover intersections even where the son had no high confidence genotype.
        index = np.flatnonzero((z['chrom']==6)&(z['bp']>=LO)&(z['bp']<=HI))
        _,i,j = np.intersect1d(z['bp'][index],x['bp'],return_indices=True)
        loc = index[i]
        ab = np.char.add(z['alt'][loc],z['ref'][loc]).astype('U2')
        check(np.array_equal(ab,x['alleles'][j]) and np.array_equal(x['left'][j],z['cm'][loc]<37),
              'daughter strand and midpoint')
        check(np.array_equal(z['tv'][loc],x['btv'][j]),'array transversions')
        g = np.full((len(z['bp']),4),3,'i1')
        g[loc] = people[:,j].T
        return g


def tests(x,col,c,l,h,source,person,remove):
    girl,peer = x['direct'][:,0],x['direct'][:,col+1]
    ok = (girl<3)&(peer<3)
    if remove:
        ok &= ~x['omit']
    where = (x['key']>=c*10**9+l)&(x['key']<=c*10**9+h)
    check(np.isin(girl[ok],[0,2]).all() and np.isin(peer[ok],[0,2]).all(),'direct dosage')
    def counts(mask):
        d = (girl!=peer)&mask
        return tuple(int(k.sum()) for k in (mask,mask&x['tv'],d,d&x['tv']))
    for i,partition in enumerate(('check','audit'),1):
        use = ok&(x['part']==i)
        n,t,m,d = counts(use&where)
        outside,tv,a,b = counts(use&~where)
        if n<30 or t<6 or outside<300 or tv<60 or min(a,b)==0:
            verdict = 'sparse'
        else:
            verdict = 'pass' if 100*m*outside<90*a*n and d*tv<b*t else 'fail'
        yield dict(id=person,source=source,chrom=c,start_bp=l,end_bp=h,exclude_assigned=int(remove),
                   partition=partition,in_n=n,in_tv=t,in_diff=m,in_diff_tv=d,out_n=outside,out_tv=tv,
                   out_diff=a,out_diff_tv=b,result=verdict)


def details(z,g,which):
    called = which&(g<3)
    opposite = called&(g==2-z['daughter'])
    matching = called&(g==z['daughter'])
    return dict(n=int(called.sum()),same=int(matching.sum()),opposite=int(opposite.sum()),
                either=int((called&(g==1)).sum()))


def prior(z,ids,modern):
    groups,assigned = classify(z)
    items = [(who,tag,c,lo,hi,'historical') for who,tag,c,lo,hi in fixed()]
    items += [(f'B{i:04}','six',6,LO,HI,'array') for i in BRAY]
    for who,tag,c,lo,hi,panel in items:
        here = (z['chrom']==c)&(z['bp']>=lo)&(z['bp']<=hi)
        if panel=='historical':
            k = ids.index(who)
            observations = {'direct':z['observed'][:,k],'imputed':z['imputed'][:,k]}
        else:
            observations = {'array':modern[:,BRAY.index(int(who[1:]))]}
        halves = [('whole',True)]
        if tag=='six':
            halves += [('left',z['cm']<37),('right',z['cm']>=37)]
        for span,part in halves:
            for markers,subset in [('all',True),('tv',z['tv'])]:
                for kind in TYPES[:3]:
                    which = here&part&subset&groups[kind]
                    for method,y in observations.items():
                        yield dict(id=who,source=tag,chrom=c,start_bp=lo,end_bp=hi,span=span,
                                   markers=markers,kind=kind,method=method,eligible=int(which.sum()),
                                   assigned=int((which&assigned).sum()),**details(z,y,which&assigned))


def halves(z,sites,windows):
    # Scores index participants and windows separately to preserve each observed half.
    g = z['imputed'][sites]
    called = g<3
    bad = (g==2-z['daughter'][sites,None])
    sufficient = called.sum(1)>=2
    called &= sufficient[:,None]
    bad &= called
    allowed = called&~bad
    weight = -np.log(np.maximum(1,allowed.sum(1))/np.maximum(1,called.sum(1)))
    left,mid,right = np.searchsorted(z['loc'][sites],windows).T
    def counts(values):
        cum = np.vstack([np.zeros(values.shape[1]),np.cumsum(values,axis=0)])
        return np.stack([cum[mid]-cum[left],cum[right]-cum[mid]])
    n,fail = counts(called),counts(bad)
    score = counts(allowed*weight[:,None])
    score[(n==0)|(fail>0)] = -np.inf
    return score,n.astype(int)


def discovery(z,x,people,out):
    windows = read(REF/'windows')
    endpoints = np.array([[int(r[k]) for k in ('left','mid','right')] for r in windows])
    check(len(windows)==813 and (np.diff(endpoints,axis=1)>=0).all() and
          [r['window'] for r in windows if r['left']==r['mid'] or r['mid']==r['right']]==['W0617'],
          'window grid including empty first half on chromosome 15')
    ids = [r['id'] for r in people]
    groups,assigned = classify(z)
    draws,report,ranked,follow = [],[],[],[]
    strata = defaultdict(list)
    for j,r in enumerate(people):
        strata[r['group']].append(j)
    check(sorted(map(len,strata.values()))==[6,9],'Erfurt comparison groups')
    permutations = []
    rng = np.random.default_rng(20261222)
    for _ in range(199):
        perm = np.arange(len(people))
        for peers in strata.values():
            perm[peers] = rng.permutation(peers)
        permutations.append(perm)
    for name,subset in [('additional',groups['different']|groups['new']),('repeat',groups['repeat'])]:
        use = subset&assigned
        s,n = halves(z,use&~z['tv'],endpoints)
        score = np.round(s[0]+s[1],9)
        candidates = np.argwhere(np.isfinite(score))
        order = sorted(candidates,key=lambda ij:(-score[tuple(ij)],*ij))
        check(order,'empty screen')
        maxima = []
        for i,p in enumerate(permutations):
            combined = np.round(s[0]+s[1][:,p],9)
            maxima.append(combined.max())
            draws.append(dict(query=name,draw=i,maximum=maxima[-1],compatible=int(np.isfinite(combined).sum())))
        maxima = np.asarray(maxima)
        passes = 0
        for rank,(w,j) in enumerate(order,1):
            row = windows[w]
            c,l,h = (int(row[k]) for k in ('chrom','start_bp','end_bp'))
            who = ids[j]
            inside = (z['chrom']==c)&(z['bp']>=l)&(z['bp']<=h)&use
            tv = details(z,z['imputed'][:,j],inside&z['tv'])
            direct = details(z,z['observed'][:,j],inside)
            direct_tv = details(z,z['observed'][:,j],inside&z['tv'])
            checks = list(tests(x,j,c,l,h,row['window'],who,True))
            tail = (1+int((maxima>=score[w,j]).sum()))/200
            ok = tail<=.05 and tv['n']>0 and tv['opposite']==0 and all(t['result']=='pass' for t in checks)
            passes += int(ok)
            ranked.append(dict(query=name,rank=rank,id=who,window=row['window'],chrom=c,
                               start_cm=row['start_cm'],end_cm=row['end_cm'],left=n[0,w,j],right=n[1,w,j],
                               score=score[w,j],tail=tail,tv_n=tv['n'],tv_opposite=tv['opposite'],
                               observed=direct['n'],observed_same=direct['same'],observed_tv=direct_tv['n'],
                               observed_tv_same=direct_tv['same'],first=checks[0]['result'],
                               second=checks[1]['result'],prioritize=int(ok)))
            follow.extend(dict(query=name,rank=rank,**t) for t in checks)
        first = order[0]
        report.append(dict(query=name,sites=int(use.sum()),train=int((use&~z['tv']).sum()),
                           people=len(ids),windows=len(windows),both_halves=int((n>0).all(0).sum()),
                           compatible=len(order),best=score[tuple(first)],
                           tail=(1+int((maxima>=score[tuple(first)]).sum()))/200,prioritize=passes))
    save(out/'screen.tsv',report)
    save(out/'ranked.tsv',ranked)
    save(out/'draws.tsv',draws)
    save(out/'window_checks.tsv',follow)
    print(report,flush=True)


def main(src,dest):
    files = validate()
    z = load(src)
    dest.mkdir()
    people = targets(src)
    ids = [r['id'] for r in people]
    modern = array_calls(z,files['archived6'])
    save(dest/'prior.tsv',prior(z,ids,modern))
    with np.load(src/'checks.npz',allow_pickle=False) as f:
        x = {k:f[k] for k in f.files}
    rows = []
    for who,tag,c,l,h in fixed():
        for remove in (False,True):
            rows.extend(tests(x,ids.index(who),c,l,h,tag,who,remove))
    save(dest/'fixed_checks.tsv',rows)
    discovery(z,x,people,dest)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
