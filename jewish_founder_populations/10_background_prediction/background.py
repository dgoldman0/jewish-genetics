"""Frozen public comparisons, chromosome-specific length responses and parameters."""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'08_italian_ashkenazi_dates'
sys.path.insert(0,str(OLD))
import panel
import model
from panel import (GROUPS,KINDS,EDGES,LENGTHS,N,read,digest,dump,Evidence,SOURCE)
from model import FEATURES,TMAX,draw,expected,settings,scenario_times
sys.path.insert(0,str(HERE))
OUT=HERE/'outputs'
WORK=HERE/'work'
CHROMS=set(range(1,23))
BLOCKS={'odd':set(range(1,23,2)),'even':set(range(2,23,2))-{4},'main':CHROMS-{4},'all':CHROMS}
BACKGROUND=[1,2,4,5]
TARGET=[0,3]
CONTROL=('short','long','pairs','max_load')
HIST=('early','intermediate','late','medieval','recent','both')
WIDTHS={'modern':(0,),'joint':(0,1)}
SPLIT=300
TRAIN=8
TEST=6

def kernel(chroms):
    sizes=np.array([float(r['cm'])/100 for r in read(OLD/'outputs/alignment.tsv')
                    if int(r['chrom']) in chroms])
    assert len(sizes)==len(chroms)
    lo=np.r_[3,np.convolve(LENGTHS,[.5,.5],'valid')]/100
    path=np.arange(2*TMAX+1)[:,None]
    span=np.maximum(0,sizes[:,None]-lo)
    tail=np.exp(-path*lo)*((span>0).sum(0)+path*span.sum(0))
    mass=-np.diff(tail,axis=1,append=0)
    rates=list(model.calibration())
    responses=[]
    for kind in KINDS:
        r=np.array([[q['n'+str(k)]/q['trials'] for k in EDGES] for q in rates
                    if q['mask']==kind and q['type']=='implant'])
        responses.append(4*mass@(-np.diff(r,axis=1,append=0)))
    return np.stack(responses)

def observed(block,groups):
    """Aggregate only accepted segments in the specified comparisons and autosomes."""
    from collections import Counter
    out=[]
    rows=[r for r in read(OLD/'outputs/segments.tsv') if r['method']=='pool' and r['passes']=='True'
          and r['group'] in [GROUPS[g] for g in groups] and int(r['chrom']) in BLOCKS[block]]
    for g in groups:
        records=[r for r in rows if r['group']==GROUPS[g]]
        lengths=panel.counts([float(r['cm']) for r in records])
        pairs={(r['left'],r['right']) for r in records}
        people=Counter((pop,r[side]) for r in records for pop,side in zip(GROUPS[g],('left','right')))
        out.append([*lengths,len(pairs),len(people),max(people.values(),default=0)])
    return np.array(out)

def reduce_control(x):
    return np.stack((x[...,:2].sum(-1),x[...,2:5].sum(-1),x[...,5],x[...,7]),axis=-1)

def transform(x,pool=False):
    if pool:
        x=np.concatenate((x[...,:2],x[...,2:5].sum(-1,keepdims=True),x[...,5:]),axis=-1)
    return np.log1p(x.reshape(len(x),-1))

def as_columns(par):
    result={}
    for k,v in par.items():
        if v.ndim==1:
            result[k]=v
        else:
            result[k+'_I'],result[k+'_A']=v.T
    return result

def frozen():
    lock,=read(OUT/'lock.tsv')
    assert lock['sha256']==digest(OUT/'frozen.tsv')
    rows=read(OUT/'frozen.tsv')
    assert len(rows)==2*SPLIT
    result={}
    for k in rows[0]:
        if k in ('rank','index','role','distance') or k.endswith('_A'):
            continue
        if k.endswith('_I'):
            result[k[:-2]]=np.array([[float(r[k]),float(r[k[:-1]+'A'])] for r in rows])
        else:
            result[k]=np.array([r[k] for r in rows],dtype=int if k in ('age','start','end') else float)
    return result

def reference(par):
    size=len(par['age'])
    return tuple(np.full(size,k) for k in (70,70,0,0))

def batches(par,idx):
    for start in range(0,len(idx),128):
        yield {k:v[idx[start:start+128]] for k,v in par.items()}
