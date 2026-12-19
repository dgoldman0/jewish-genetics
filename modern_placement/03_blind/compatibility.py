"""Inspect all modern matches together where they recur on the same span."""
from collections import defaultdict
from pathlib import Path
import sys
import numpy as np

from records import table, save, WORK, ARRAYS, roster, sources, require
from search import template, Panel
from reveal import locked


def summaries():
    groups = defaultdict(list)
    for r in table('compatibility'):
        groups[r['series'],r['kind']].append(r)
    save('compatibility_counts',[dict(series=label,kind=kind,repeated=len(rows),
        enough=sum(r['verdict']!='insufficient' for r in rows),
        compatible=sum(r['verdict']=='compatible' for r in rows),
        conflicting=sum(r['verdict']=='conflicting' for r in rows))
        for (label,kind),rows in sorted(groups.items())])


def check(g,tv,use,prefix):
    valid = use & (g<3).all(0)
    bad = valid & (g==0).any(0) & (g==2).any(0)
    return {prefix+k:int(v) for k,v in [('n',valid.sum()),('bad',bad.sum()),
                                       ('tv',(valid&tv).sum()),('tv_bad',(bad&tv).sum())]}


def run(cache):
    locked()
    t,_ = sources(cache)
    names = roster(t)
    with np.load(WORK/'ancient.npz') as z:
        keys,tv = z['keys'][z['covered']],z['tv'][z['covered']]
        imp = z['imp']
    forced = np.zeros(len(keys),bool)
    def positions(r):
        off = int(r['chrom'])*10**9
        return np.searchsorted(keys,[off+int(r['start_bp']),off+int(r['end_bp'])+1])
    for r in table('segments'):
        l,h = positions(r)
        people = [names.index(r[k]) for k in ('a','b')]
        forced[l:h] |= template(Panel(imp[:,l:h],None,None,None),people).use
    data = {}
    for label in ARRAYS:
        with np.load(WORK/(label+'.npz')) as z:
            data[label] = z['loc'],z['g']
    hits = defaultdict(list)
    for r in table('matches'):
        hits[r['test'],r['array']].append(int(r['row']))
    out = []
    for r in table('windows'):
        key = r['test']
        l,h = positions(r)
        samples = {}
        for label in ARRAYS:
            people = hits[key,label]
            if people:
                loc,g = data[label]
                i,j = np.searchsorted(loc,[l,h])
                samples[label] = loc[i:j],g[people,i:j]
        if len(samples)==2:
            (x,g),(y,q) = samples.values()
            common,a,b = np.intersect1d(x,y,return_indices=True,assume_unique=True)
            samples['both'] = common,np.vstack((g[:,a],q[:,b]))
        for label,(loc,g) in samples.items():
            if len(g)<2:
                continue
            counts = check(g,tv[loc],~forced[loc],'extra_')
            good = counts['extra_n']>=50 and counts['extra_tv']>=10
            ok = counts['extra_bad']*100<=counts['extra_n'] and counts['extra_tv_bad']<=1
            out.append(dict(test=key,region=r['region'],kind=r['kind'],series=label,people=len(g),
                            **check(g,tv[loc],np.ones(len(loc),bool),'all_'),**counts,
                            verdict=('compatible' if ok else 'conflicting') if good else 'insufficient'))
    save('compatibility',out)
    summaries()


if __name__=='__main__':
    run(Path(sys.argv[1]))
