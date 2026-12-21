"""Gene drops on the union of both training maps with the original missing calls."""
from multiprocessing import get_context
import sys
import time
import numpy as np

from stage import WORK, check, save, read
from models import NAMES, MODELS, OBSERVED, lineage, decide
from prepare import subset, validate
from fit import load, comparison, score_selected, relative, compare, select
from power import DRAWS, SEED, trial, summarize


def generate(data,order,rng):
    n = len(data['cm'])
    start = np.r_[0,np.flatnonzero(np.diff(data['chrom']))+1]
    frequency = rng.beta(data['ones']+.5,data['zeros']+.5)
    def transmit(parent):
        # Each parental meiosis starts on a random chromosome copy.
        out = np.empty(n,bool)
        for i,j in zip(start,np.r_[start[1:],n]):
            pos = (data['cm'][i:j]-data['cm'][i])/100
            cross = np.sort(rng.uniform(0,pos[-1],rng.poisson(pos[-1])))
            pick = (rng.integers(2)+np.searchsorted(cross,pos))%2
            out[i:j] = np.where(pick,parent[1][i:j],parent[0][i:j])
        return out
    copies = {}
    for name,pp in order.items():
        gametes = [transmit(copies[p]) for p in pp]
        gametes.extend(rng.random(n)<frequency for _ in range(2-len(pp)))
        copies[name] = gametes
    x = np.column_stack([np.where(rng.integers(2,size=n),*copies[k]) for k in OBSERVED])
    calls = (x ^ (rng.random(x.shape)<.005)).astype('u1')
    calls[data['calls']==2] = 2
    return calls


def run(item):
    j,rep = item
    name = NAMES[j]
    rng = np.random.default_rng([SEED,j,rep])
    x = generate(DATA,lineage(MODELS[name]['links']),rng)
    check(np.array_equal(x==2,DATA['calls']==2),'coverage')
    rows = []
    for mode,i in MAPS.items():
        s = relative(score_selected(COMP,DATA,x,i))
        rows.append(trial(name,rep,mode,s,decide(s)))
    return rows


def main(prep,dest,mode):
    global COMP, DATA, MAPS
    validate()
    check(mode in ('pilot','series','replay'),'mode')
    dest.mkdir()
    COMP = comparison()
    d,maps = load(prep)
    idx = np.union1d(*maps.values())
    DATA = subset(d,idx)
    MAPS = select(DATA)
    check(all(np.array_equal(idx[i],maps[k]) for k,i in MAPS.items()),'union map')
    if mode=='pilot':
        for k,f in compare(COMP,d,maps).items():
            check(relative(f.scores())==relative(score_selected(COMP,DATA,DATA['calls'],MAPS[k])),'union fit')
    jobs = [(j,r) for j in range(len(NAMES)) for r in range(DRAWS if mode=='series' else 1)]
    if mode=='pilot':
        jobs = [(j,0) for j in (0,7,9,15,2,10,12,17)]
    rows = []
    t = time.monotonic()
    with get_context('fork').Pool(4) as pool:
        for n,result in enumerate(pool.imap(run,jobs),1):
            rows.extend(result)
            if n%64==0 or n==len(jobs):
                print(n,'families',round(time.monotonic()-t,3),'s')
    save(dest/'trials.tsv',rows)
    if mode=='series':
        save(dest/'power.tsv',summarize(rows))
    else:
        print('Fit rows',len(read(dest/'trials.tsv')))


if __name__=='__main__':
    main(WORK/sys.argv[1],WORK/sys.argv[2],sys.argv[3])
