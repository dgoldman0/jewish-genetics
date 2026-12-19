"""Time the first common node on each tree, then score blinded benchmarks."""
from types import SimpleNamespace
import concurrent.futures
import re
import sys
import time
import numpy as np
from genealogy import (WORK,MODELS,CASES,PAIRS,OFFSET,inputs,data,examples,run_relate,tools,resume)
import torch
import yaml
from model import CnnNetwork

def ancestor(line,ages):
    edges=re.findall(r'(-?\d+):\(([\d.eE+-]+) ',line)
    assert len(edges)==2*len(ages)-1 and edges[-1][0]=='-1'
    paths=[]
    for j in (0,2,4):
        t=ages[j]
        chain={}
        while j!=-1:
            chain[j]=t
            parent,delta=edges[j]
            j=int(parent)
            t+=float(delta)
        paths.append(chain)
    node=next(j for j in paths[0] if j in paths[1] and j in paths[2])
    common=[p[node] for p in paths]
    assert np.ptp(common)<.01,(common,node)
    return np.mean(common)

def parse(path,x,poly):
    with (path/'local.anc').open() as f:
        header=next(f).split()
        n=int(header[1])
        ages=list(map(float,header[2:]))
        assert n==len(ages)==len(x[0]) and np.allclose(ages,np.loadtxt(path/'ages'))
        trees=int(next(f).split()[1])
        times=np.array([ancestor(line,ages) for line in f])
        assert len(times)==trees
    bp,ix=np.loadtxt(path/'local.mut',delimiter=';',skiprows=1,usecols=[1,4],dtype=int,unpack=True)
    assert np.array_equal(bp,x[1][poly])
    t=times[ix[x[3][poly]]]
    assert t.min()>=OFFSET-.01
    return len(t),np.median(t)

def model():
    cfg=yaml.safe_load((MODELS/'config.yml').read_text())
    assert all(cfg['feature_'+k] for k in ('bp','cm','maf','ibs')) and cfg['log_tmrca']
    assert cfg['context_size']==829 and cfg['focus_input_size']==2002
    cfg['model']=SimpleNamespace(**cfg['model'])
    net=CnnNetwork(2002,(64,6,3660),SimpleNamespace(**cfg))
    weights=torch.load(MODELS/'checkpoint',map_location='cpu',weights_only=True)
    net.load_state_dict(weights['model'],strict=True)
    net.eval()
    return net

def features(x):
    h,bp,cm,valid,maf=x
    rows=[]
    for a,b in PAIRS:
        g,k=h[2*a],h[2*b]
        xor=g^k
        lengths=np.diff(np.r_[0,np.flatnonzero(np.diff(xor))+1,len(xor)])
        ibs=np.repeat(lengths,lengths)*(1-xor)
        # A regional window has no measured step before its first site.
        rows.append([xor,g&k,np.diff(cm,prepend=cm[0]),np.diff(bp,prepend=bp[0]),maf,ibs])
    return np.pad(np.array(rows,dtype=np.float32),((0,0),(0,0),(829,829)))

def neural(net,xs):
    with torch.inference_mode():
        a=torch.from_numpy(np.vstack([features(x) for x in xs]))
        u=torch.exp(net({'input':a})['output']).numpy()
    u=u.reshape(len(xs),3,-1).astype(float)
    assert u.shape[-1]==len(xs[0][1]) and np.isfinite(u).all()
    u[:,1:]+=OFFSET/2
    t=u.max(axis=1)[:,xs[0][3]]
    return t.shape[1],np.median(t,axis=1)

def fit(job):
    c,i,x=job
    path=WORK/f'local{c}/r{i}'
    poly=run_relate(path,c,x,17004+c*400+i)
    return parse(path,x,poly)

def run(pilot):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    e=resume()
    tools(e)
    net=model()
    output=[]
    for c in CASES:
        d=data(c)
        rows=list(examples(c,d))
        if pilot:
            rows=rows[:5]
        xs=[inputs(c,d,r[-1]) for r in rows]
        start=time.monotonic()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            times=list(pool.map(fit,[(c,i,x) for i,x in enumerate(xs)]))
        print('Relate',c,len(rows),time.monotonic()-start,flush=True)
        start=time.monotonic()
        for j in range(0,len(xs),6):
            n,nn=neural(net,xs[j:j+6])
            for i,t in enumerate(nn,j):
                regime,year,rep,_=rows[i]
                m,value=times[i]
                output.append(dict(chrom=c,phase=regime,year_ce=year or 'unknown',replicate=rep,
                                   relate_markers=m,relate_gen=value,coalnn_markers=n,coalnn_gen=t))
        print('CoalNN',c,len(rows),time.monotonic()-start,flush=True)
        if pilot:
            print(output[-2:])
    if not pilot:
        e.save('genealogies',output)
        e.close()

if __name__=='__main__':
    run('--pilot' in sys.argv)
