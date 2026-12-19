"""Freeze the public calls and enumerate exact simultaneous intersections."""
from pathlib import Path
import sys,itertools
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent
TRACK=HERE.parent
A=TRACK/'01_founder_ancestry'
B=TRACK/'02_medieval_networks'
C=TRACK/'06_shared_copies'
D=TRACK/'07_dating_shared_copies'
E=TRACK/'08_italian_ashkenazi_dates'
F=TRACK/'09_chromosome4_network'
G=TRACK/'10_background_prediction'
WORK=HERE/'work'
OUT=HERE/'outputs'
sys.path[:0]=[str(HERE),str(TRACK),str(C)]
from public import (ROOT,SHARED,TS,MED,ITA,BEHAR,BRAY,AADR,SITES,COHORT,read,dump,
                    digest,Evidence,freq,corr)
from config import KG,REF
from medieval import people,arrays
JAR=C/'work/beagle.27Feb25.75f.jar'
RELATE=D/'work/relate/bin/Relate'

def save(k,rows,fields=None):
    dump(OUT/(k+'.tsv'),rows,fields)

def table(k,base=HERE):
    return read(base/'outputs'/(k+'.tsv'))

def decode(ids):
    return tuple(map(int,ids.split(',')))

def join(xs):
    return ','.join(map(str,xs))

def make():
    edges=table('edges',F)
    modern=table('segments',E)
    pool=[r for r in modern if r['group']=='IA' and r['chrom']!='4' and r['passes']=='True']
    rows=sorted((int(r['chrom']),int(r['start_bp']),int(r['end_bp']),int(r['left']),int(r['right']),float(r['cm']))
                for r in pool if r['method']=='pool')
    calls=[]
    groups=defaultdict(list)
    k=0
    for j,(ch,lo,hi,i,a,cm) in enumerate(rows,1):
        if not k or ch!=last or lo>stop:
            k+=1
            stop=0
        stop=max(stop,hi)
        last=ch
        overlap=max([0]+[min(hi,int(r['end_bp']))-max(lo,int(r['start_bp']))+1 for r in pool
                    if r['method']=='regularized' and (i,a,ch)==tuple(int(r[s]) for s in ('left','right','chrom'))])
        q=dict(call=j,region=k,chrom=ch,start=lo,end=hi,italian=i,ashkenazi=a,cm=cm,alt_fraction=overlap/(hi-lo+1))
        calls.append(q)
        groups[k].append(q)
    assert len(calls)==53 and len(groups)==41
    regions=[]
    tests=[]
    for k,g in groups.items():
        ch=g[0]['chrom']
        members=sorted({r[h] for r in g for h in ['italian','ashkenazi']})
        lo=min(r['start'] for r in g)
        hi=max(r['end'] for r in g)
        subsets=[z for n in range(1,len(g)+1) for z in itertools.combinations(g,n)
                 if max(r['start'] for r in z)<=min(r['end'] for r in z)]
        for subset in subsets:
            left=max(r['start'] for r in subset)
            right=min(r['end'] for r in subset)
            pair=[(r['italian'],r['ashkenazi']) for r in subset]
            ids=sorted({i for t in pair for i in t})
            links=[(u,v) for u,v in itertools.combinations(ids,2) if any(
                int(r['chrom'])==ch and {int(r['i']),int(r['j'])}=={u,v} and
                int(r['start_bp'])<=left and int(r['end_bp'])>=right for r in edges)]
            assert len(links)>=len(pair)
            maximal=not any(len(s)>len(subset) and all(r in s for r in subset) for s in subsets)
            tests.append(dict(test=len(tests)+1,region=k,chrom=ch,start=left,end=right,
                              calls=join(r['call'] for r in subset),n_calls=len(subset),maximal=int(maximal),
                              people=join(ids),n_people=len(ids),links=len(links),
                              complete=int(len(links)==len(ids)*(len(ids)-1)//2)))
        regions.append(dict(region=k,chrom=ch,start=lo,end=hi,calls=join(r['call'] for r in g),
                            n_calls=len(g),people=join(members),all_overlap=int(g in [list(s) for s in subsets])))
    return calls,regions,tests

CALLS,REGIONS,TESTS=make()

def load(k):
    with np.load(WORK/f'r{k}.npz') as f:
        return dict(f)

def mask(d,r):
    return (d['bp']>=r['start'])&(d['bp']<=r['end'])

def local(d,r):
    sel=mask(d,r)
    return np.interp([r['start'],r['end']],d['bp'],d['cm']),sel

def tier(r):
    return 'pair' if r['n_calls']==1 else 'overlap'

def compound(q):
    people=decode(q['people'])
    return [(people.index(r['italian']),people.index(r['ashkenazi'])) for r in
            [CALLS[i-1] for i in decode(q['calls'])]]

def samples(d,q):
    return d['gt'][d['book'][list(decode(q['people']))]]

def controls(d,q,n,kind,seed):
    """Diploid controls at all sites including the real missingness pattern."""
    rng=np.random.default_rng(seed)
    ids=decode(q['people'])
    m=len(ids)
    donors=d['truth']
    # Use distinct donor people within each trial.
    draw=rng.random((n,len(donors)//2)).argsort(1)[:,:2*m]*2+rng.integers(2,size=(n,2*m))
    h=donors[draw]
    y=h[:,1:m+1].copy()
    if kind=='shared':
        y+=h[:,0:1]
    elif kind=='separate':
        assigned=[[] for _ in ids]
        for i,(a,b) in enumerate(compound(q)):
            for j in (a,b):
                assigned[j].append(i)
        if max(map(len,assigned))>2:
            # Three matches to one person require at least one repeated copy.
            assigned=[[] for _ in ids]
            for i,(a,b) in enumerate(compound(q)):
                for j in (a,b):
                    if i%2 not in assigned[j]:
                        assigned[j].append(i%2)
        y=np.stack([h[:,ix].sum(1,dtype='i1') for ix in assigned],axis=1)
        free=max(max(ix) for ix in assigned)+1
        for j,ix in enumerate(assigned):
            if len(ix)==1:
                y[:,j]+=h[:,free]
                free+=1
    elif kind=='triangle':
        assert m==3
        y=h[:,:3]+h[:,[1,2,0]]
    else:
        assert kind=='unrelated'
        ix=rng.random((n,len(donors)//2)).argsort(1)[:,:m]
        y=donors[2*ix]+donors[2*ix+1]
    return np.where(samples(d,q)[None]==3,3,y).astype('i1')
