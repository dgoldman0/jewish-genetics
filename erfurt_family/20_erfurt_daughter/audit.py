"""Examine all possible right halves in the original two Erfurt strata."""
from collections import defaultdict
import sys

import numpy as np
from stage import HERE, WORK, REF, check, save, read, digest
from contacts import targets, halves
from prepare import classify, validate
from regions import load
from counting import exact

PLAN = '74b5c7f1b24ac5697390031886ef22409db80f35b091bd7e379d65ef49c7f250'


def main(src,results,dest):
    validate()
    check(digest(HERE/'CONTROL.md')==PLAN and
          digest(results/'screen.tsv')=='eb84d0eacf44fe573f226253981098b1dad5c272d72925d6909a69e2f9bc6ddc',
          'audit and original results')
    z = load(src)
    people = targets(src)
    ids = [r['id'] for r in people]
    strata = defaultdict(list)
    for i,r in enumerate(people):
        strata[r['group']].append(i)
    windows = read(REF/'windows')
    bounds = np.array([[int(r[k]) for k in ('left','mid','right')] for r in windows])
    groups,assigned = classify(z)
    dest.mkdir()
    summary,pairs,randomized = [],[],[]
    for r in read(results/'screen.tsv'):
        name,best = r['query'],float(r['best'])
        mask = groups['repeat'] if name=='repeat' else groups['different']|groups['new']
        s,n = halves(z,assigned&~z['tv']&mask,bounds)
        rows = []
        win, = [v for v in read(results/'ranked.tsv') if v['query']==name and v['rank']=='1']
        k = ids.index(win['id'])
        rng = np.random.default_rng(20261222)
        for group,peers in strata.items():
            for i in peers:
                for j in peers:
                    combined = np.round(s[0,:,i]+s[1,:,j],9)
                    w = np.argmax(combined)
                    score = combined[w]
                    possible = int(np.isfinite(combined).sum())
                    rows.append(dict(query=name,group=group,left=ids[i],right=ids[j],compatible=possible,
                                     best=score if possible else 'NA',
                                     window=windows[w]['window'] if possible else 'NA'))
        pairs.extend(rows)
        counts = exact(rows,best)
        draws = [t for t in read(results/'draws.tsv') if t['query']==name]
        for t in draws:
            perm = np.arange(len(ids))
            for peers in strata.values():
                perm[peers] = rng.permutation(peers)
            current = np.round(s[0]+s[1][:,perm],9)
            check(current.max()==float(t['maximum']) and int(np.isfinite(current).sum())==int(t['compatible']),
                  'replay permutation')
            randomized.append(dict(**t,winner=win['id'],kept=int(perm[k]==k),tie=int(current.max()==best),
                                   above=int(current.max()>best)))
        other = [t for t in rows if t['left']!=t['right'] and t['best']!='NA']
        winner = max(other,key=lambda t:t['best'])
        summary.append(dict(query=name,maximum=best,distinct_best=winner['best'],
                            distinct_ties=sum(t['best']==best for t in other),
                            intact_ties=sum(t['best']==best and t['left']==t['right'] for t in rows),**counts))
    save(dest/'permutations.tsv',randomized)
    save(dest/'pairings.tsv',pairs)
    save(dest/'exact.tsv',summary)


if __name__=='__main__':
    main(*(WORK/x for x in sys.argv[1:]))
