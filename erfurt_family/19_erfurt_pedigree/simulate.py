"""Simulate both sibling histories on identical masks across maps."""
from tempfile import TemporaryDirectory
import sys
import time
import numpy as np
from stage import WORK, FULL, HALF, check, read, save
from prepare import validate
from compare import (CANDIDATES, load, selections, support, engine, probabilities,
                     transitions, emissions, fit)
from joint.model import simulate


def trials(fn,data,n,seed_base=190000):
    idx = selections(data)
    union = np.unique(np.concatenate(list(idx.values())))
    c,m,o,z,a = [data[k][union] for k in ('chrom','cm','ones','zeros','calls')]
    p = probabilities(o,z)
    jobs = {}
    for tag,ix in idx.items():
        s = np.searchsorted(union,ix)
        jobs[tag] = (s,p[s],transitions(c[s],m[s]))
    for model in CANDIDATES:
        truth = 'full' if model.name==FULL else 'half'
        for i in range(n):
            seed = seed_base+(1000 if truth=='full' else 0)+i
            draw = simulate(model,c,m,o,z,a<2,np.random.default_rng(seed))
            check(np.array_equal(draw==2,a==2),'call masks')
            row = dict(truth=truth,seed=seed)
            for tag,(s,mat,q) in jobs.items():
                scores = fit(fn,emissions(mat,draw[s]),q,CANDIDATES)
                row[tag] = round(scores[FULL]-scores[HALF],7)
            yield row


def accuracy(rows):
    for tag in ('all','legacy','revised'):
        for truth in ('full','half'):
            chosen = [r for r in rows if r['truth']==truth]
            results = [support(r[tag]) for r in chosen]
            hits = sum(r[tag]>.00001 if truth=='full' else r[tag]<-.00001 for r in chosen)
            yield dict(map=tag,truth=truth,n=len(results),first=hits,correct=results.count(truth),
                       ambiguous=results.count('both'),wrong=len(results)-results.count(truth)-results.count('both'))


if __name__=='__main__':
    src = WORK/sys.argv[1]
    validate()
    data = load(src,next(r for r in read(src/'maps.tsv') if r['panel']=='erfurt'))
    with TemporaryDirectory() as tmp:
        fn = engine(tmp)
        pilot = len(sys.argv)==2
        start = time.monotonic()
        rows = list(trials(fn,data,8 if pilot else 256))
        print(len(rows), 'families',round(time.monotonic()-start,2),'seconds',flush=True)
        if not pilot:
            dest = WORK/sys.argv[2]
            dest.mkdir()
            save(dest/'trials.tsv',rows)
            save(dest/'power.tsv',accuracy(rows))
