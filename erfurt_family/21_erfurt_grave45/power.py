"""Summarize correct, incorrect and unresolved calls at the registered margin."""
from collections import Counter
from models import GROUPS, MODELS, NAMES, TOL, agreement
from stage import check

DRAWS = 32
SEED = 20261221


def trial(m,rep,mode,s,d):
    return dict(truth=m,draw=rep,markers=mode,
                rank=1+sum(v>s[m]+TOL for v in s.values()),
                kept=int(m in d['retained'].split(',')),**d,**s)


def summarize(rows):
    index = {(r['truth'],int(r['draw']),r['markers']):r for r in rows}
    check(len(index)==len(rows)==2*len(NAMES)*DRAWS,'simulated marker fits')
    for m in NAMES:
        target = MODELS[m]
        g = target['group']
        bins = Counter()
        for rep in range(DRAWS):
            a,b = pair = [index[m,rep,k] for k in ('all','tv')]
            for r in pair:
                mode = r['markers']
                bins[mode+'_best'] += int(r['rank'])==1
                bins[mode+'_kept'] += int(r['kept'])
                bins[mode+'_correct'] += r['resolved']==g
                bins[mode+'_wrong'] += r['resolved'] not in ('open',g)
            side,degree = agreement(a,b)
            bins[side] += 1
            bins['wrong'] += side not in ('open',g)
            bins['degree'] += side==g and degree==target['degree']
            bins['kept'] += int(a['kept']) and int(b['kept'])
        yield dict(truth=m,group=g,degree=target['degree'],families=DRAWS,
                   **{k:bins[k] for k in ('all_best','tv_best','all_kept','tv_kept','all_correct',
                                         'tv_correct','all_wrong','tv_wrong',*GROUPS,'open')},
                   joint_kept=bins['kept'],joint_correct=bins[g],joint_wrong=bins['wrong'],
                   joint_degree=bins['degree'] if g!='outside' else 'NA')
