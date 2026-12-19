"""Local dated trees and pair times on array data, including controls."""
from types import SimpleNamespace
import concurrent.futures
import re
import subprocess
import sys
import time
import numpy as np
from study import WORK,PRE,CASES,OUT,DATES,PAIRS,OFFSET,MU,SEEDS,load,read,resume,KG
from annotations import URL

N=16  # donors per date and chromosome
MODELS=WORK/'weights/CEU_hg19/array'
RELATE=WORK/'relate/bin/Relate'
sys.path[:0]=[str(WORK/'pythonlibs'),str(MODELS),str(WORK/'coalnn')]

def tools(e):
    spec=[('relate.tgz','Relate 1.2.4 static','9d6fe0f25846da9a846099b0d7c8d1f9f529aee0042e92803aef72b82e771438'),
          ('coalnn.tgz','PalamaraLab/coalNN 9260493e38018db142a09ff6801192ba54d7ba6d','fc45ca252a49f0c79d47264b9bd1254a46d1a4abbfd4eee037d7aaa516ec6b80'),
          ('ceu.zip','PalamaraLab/coalNN_data CEU_hg19 array','defe1505dea6539c8dbbe223507074de26e4273fa0f76720f2472efca704df44')]
    for name,label,expected in spec:
        e.bind(WORK/name,label,expected)
    e.bind(RELATE,spec[0][1])
    for file in ('checkpoint','config.yml','model.py'):
        e.bind(MODELS/file,spec[2][1])
    e.bind(WORK/'coalnn/layers/utils.py',spec[1][1])
    for c in CASES:
        for suffix in ('tbi','bgzf','aa.tsv'):
            e.bind(WORK/f'chr{c}.{suffix}',KG+', '+URL.format(c))

def data(c):
    d=load(c)
    with np.load(WORK/f'chr{c}.npz') as z:
        gt=z['gt']
        gp=z['gp']
    aa={(int(r['bp']),r['alt']+r['ref']):r['aa'].upper() for r in read(WORK/f'chr{c}.aa.tsv')}
    anc=[aa.get((pos,ab),'.') for pos,ab in zip(d['bp'],d['ab'])]
    flip=np.array([a==ab[0] for a,ab in zip(anc,d['ab'])])
    known=np.array([a in tuple(ab) for a,ab in zip(anc,d['ab'])])
    allfreq=d['truth'].reshape(-1,len(anc)).mean(0)
    keep=known&(gp>=.9)&(d['modern']<3).all(0)&(allfreq>0)&(allfreq<1)
    d.update(gt=gt,keep=keep,flip=flip,maf=np.minimum(allfreq,1-allfreq))
    d['phased']=[[np.load(PRE/f'work/run_{c}_{s}_{seed}.npy') for seed in seeds] for s,seeds in enumerate(SEEDS)]
    return d

def mosaic(d,row,t,rng):
    # At each boundary an event isolates one of three tips. The other
    # two remain identical until the next event along their pair path.
    z=d['truth']
    h=np.array([z[row,0],z[row,1],z[row,0],z[row,2],z[row,0],z[row,3]])
    a,b=PAIRS[rng.integers(3)]
    other=3-a-b
    tips=[0.,0.,OFFSET]
    s=rng.uniform(max(tips[a],tips[b]),t)
    w=np.zeros(3)
    w[a],w[b],w[other]=s-tips[a],s-tips[b],2*t-s-tips[other]
    cm=d['cm']
    valid=cm[d['valid']]
    for dist in (valid.min()-cm,cm-valid.max()):
        tip=rng.choice(3,p=w/w.sum())
        ext=rng.exponential(100/(w.sum()-w[tip]))
        for i in range(3):
            mask=dist>(0 if i==tip else ext)
            h[2*i,mask]=z[row+N*4,i,mask]
    return h

def errors(d,row,run,x):
    # Apply label switches learned from held-out Beagle recovery on the
    # identical donor pair. Resolve the global label on discovery sites.
    y=x.copy()
    for s in (0,1):
        calls=d['phased'][s][run][row+1]
        true=d['truth'][row,[0,s+1]]
        ok=(true[0]!=true[1])&(d['modern'][s]<3)
        assert np.array_equal(calls.sum(0)[ok],true.sum(0)[ok])
        label=(calls[0,ok]!=true[0,ok])
        tr=(d['valid']&d['discovery'])[ok]
        if label[tr].mean()>.5:
            label=~label
        ix=np.flatnonzero(ok)
        change=np.searchsorted((ix[1:]+ix[:-1])/2,np.arange(len(ok)))
        m=label[change]
        y[2*s:2*s+2,m]=x[2*s:2*s+2,m][::-1]
    return y

def examples(c,d):
    rows=[r for r in read(PRE/'outputs/fixed.tsv') if int(r['chrom'])==c and r['grid']=='test']
    bg=d['truth'][-4:].reshape(20,-1)
    for i,r in enumerate(rows):
        gt=[d['phased'][s][i][0] for s in (0,1)]+[d['gt']]
        h=np.vstack([g[::1-2*int(k)] for g,k in zip(gt,r['copies'])])
        yield 'observed',0,i+1,np.vstack([h,bg])
    rng=np.random.default_rng(80929+c)
    for rep in range(N):
        for j,year in enumerate(DATES):
            row=4*rep+j
            x=mosaic(d,row,(2000-year)/28,rng)
            yield 'ideal',year,rep+1,np.vstack([x,bg])
            yield 'switches',year,rep+1,np.vstack([errors(d,row,rep%3,x),bg])

def inputs(c,d,h):
    keep=d['keep']
    h=h[:,keep]^d['flip'][keep].astype('i1')
    assert np.isin(h,[0,1]).all()
    return (h,*(d[key][keep] for key in ('bp','cm','valid','maf')))

def write_input(path,c,h,bp,cm):
    path.mkdir(exist_ok=True,parents=True)
    with (path/'trial.haps').open('w') as out:
        for j,p in enumerate(bp):
            print(c,'m'+str(p),p,'A','G',*h[:,j].tolist(),file=out)
    with (path/'trial.sample').open('w') as out:
        print('ID_1 ID_2 missing\n0 0 0',file=out)
        for i in range(len(h)//2):
            print(f's{i} s{i} 0',file=out)
    np.savetxt(path/'ages',np.array([OFFSET if i in (4,5) else 0 for i in range(len(h))]),fmt='%.9f')
    rates=1e6*np.diff(cm)/np.diff(bp)
    np.savetxt(path/'map',np.column_stack([bp,np.r_[rates,rates[-1]],cm]),fmt=['%i','%.9f','%.9f'],
               header='Position.bp. Rate.cM.Mb. Map.cM.',comments='')

def run_relate(path,c,x,seed):
    h,bp,cm,valid,maf=x
    poly=(h.max(0)>h.min(0))
    write_input(path,c,h[:,poly],bp[poly],cm[poly])
    args=[RELATE,'--mode','All','-m',str(MU),'-N','20000','--haps','trial.haps',
          '--sample','trial.sample','--map','map','--sample_ages','ages','--seed',str(seed),'-o','local']
    with (path/'log').open('w') as f:
        subprocess.run(args,cwd=path,check=True,stdout=f,stderr=f,timeout=25)
    return poly

if __name__=='__main__' and '--pilot' in sys.argv:
    e=resume()
    tools(e)
    d=data(5)
    cases=list(examples(5,d))
    x=inputs(5,d,cases[3][-1])
    path=WORK/'pilot'
    start=time.monotonic()
    print(x[0].shape,flush=True)
    run_relate(path,5,x,169)
    print('Relate',time.monotonic()-start)
    print('\n'.join(z[:170] for z in (path/'local.anc').read_text().splitlines()[:4]))
    print('\n'.join(z[:170] for z in (path/'local.mut').read_text().splitlines()[:3]))
