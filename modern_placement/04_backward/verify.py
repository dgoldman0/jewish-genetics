"""Verify the evidence record. --cache regenerates the genotype-dependent outputs."""
import argparse
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np

import common
from common import HERE, OUT, WORK, PERIOD, SERIES, N, require, table, sources
sys.path.insert(0,str(HERE))
import history
import historical_screen as hs
import results
import sensitivity
import extend
import exchange
import modern
import catalog


def numerical():
    # Brute-force evaluation over all eight three-marker state paths.
    cm=np.array([1.,1.6,2.4])
    y=np.array([0.,1.,0.])
    f=np.array([.6,.3,.35])
    gain,post=hs.model(cm,y,f)
    total=0.
    joint=np.zeros(3)
    for state in product((0,1),repeat=3):
        mass=.015 if state[0] else .985
        for k,s in enumerate(state):
            if k:
                change=1-np.exp(-(.08 if state[k-1] else .004)*(cm[k]-cm[k-1]))
                mass*=change if state[k-1]!=s else 1-change
            if s:
                mass*=.75 if y[k] else (1-.75*f[k])/(1-f[k])
        total+=mass
        joint+=mass*np.array(state)
    require(abs(np.log(total)-gain)<1e-12 and np.allclose(post,joint/total,atol=1e-12,rtol=0),
            'Tract probabilities')
    # Missing genotypes must add no information. Reversing both allele codes changes no score.
    a=np.array([1.,0.,0.,1.])
    b=np.array([1.,0.,.5,np.nan])
    p=np.array([.25,.75,.7,.5])
    q=np.array([.4,.8,.35,.4])
    tv=np.array([True,False,True,True])
    u=hs.metrics(a,b,p,q,tv)
    flipped=hs.metrics(1-a,1-b,1-p,1-q,tv)
    require(np.allclose(u[:5],flipped[:5]) and np.allclose(u[-2:],flipped[-1:-3:-1]),'Orientation')
    require(np.allclose(u,hs.metrics(*(x[:-1] for x in (a,b,p,q,tv)))),'Missingness')
    lr=modern.likelihood(np.full(160,.5))
    x=np.zeros(160,'u1')
    z=x.copy()
    t=np.ones(160,bool)
    for k in range(3):
        z[:k]=2
        require(modern.passes(x,z,t,lr,80)[0]==int(k<=1),'Conflict tolerance')


def starts(t):
    history.lock()
    sensitivity.prior_check()
    windows={r['window']:r for r in table('windows')}
    selected=Counter()
    seen=defaultdict(list)
    def number(k):
        i=int(k[1:])
        require(0<=i<N[int(k[0]=='B')],'Index range')
        return i+(N[0] if k[0]=='B' else 0)
    seeds=table('seeds')
    for k,r in enumerate(seeds,1):
        i,j=number(r['a']),number(r['b'])
        tag=r['grid']
        require(i<j and r['a'][0]+r['b'][0]==tag and r['seed']==f'M{k:05d}','Pair order')
        require(min(float(r[z]) for z in ('left_lr','right_lr'))>=6,'Likelihood')
        w=windows[r['window']]
        require(all(r[z]==w[z] for z in ('start_bp','end_bp','chrom')),'Span')
        require(common.strata(t,i,j)==r['stratum'],'Starting stratum')
        selected[r['window'],tag,r['stratum']]+=1
        seen[i,j,r['chrom']].append(int(w['start_cm']))
    for values in seen.values():
        require(all(b-a>=12 for a,b in zip(sorted(values),sorted(values)[1:])),'Overlap')
    for r in table('sampling'):
        n=int(r['selected'])
        require(n==min(2,int(r['nonoverlapping']))==selected.pop((r['window'],r['grid'],r['stratum'])),'Sampling')
    require(not selected,'Sampling totals')
    for r in table('modern'):
        keep=[x for x in table('modern_windows') if x['grid']==r['grid']]
        require(len(keep)==int(r['windows']),'Opportunity')
        for v in ('passes','shift1','shift2','shift3'):
            require(sum(int(x[v]) for x in keep)==int(r[v]),v)
    require(sum(int(x['pairs']) for x in table('modern'))==sum(N)*(sum(N)-1)//2,'All modern pairs')
    require(len(seeds)==5120 and len(windows)==813,'Seed counts')


def checks():
    people=history.eligible()
    ids={r['id']:i for i,r in enumerate(people)}
    require(len(ids)==len(people)==5137 and 'ROQ12' not in ids,'Eligible roster')
    quality=table('quality')
    require(len(quality)==5922 and all(history.period(float(r['mean_ce']))==r['period'] and
        r['full_date'] and r['build']=='GRCh37' for r in quality),'Historical coverage')
    selected=defaultdict(list)
    exact=set()
    for r in table('hits'):
        key,j=r['seed'],ids[r['id']]
        exact.add((key,j))
        for side in ('left','right'):
            require(all(float(r[side+'_'+k])>=v for k,v in [('n',25),('tv',5),('z',2.5),('ztv',0)]),'Hit rule')
        if r['priority']=='1':
            require(min(float(r[k]) for k in ('gain','tv_gain'))>=0 and
                    min(float(r[k]) for k in ('post_left','post_right'))>=.5,'Tract threshold')
        if r['priority']==r['balanced']=='1':
            require(all(float(r['left_'+k])+float(r['right_'+k])>=-1e-8 for k in ('zero','one')),
                    'Allele symmetry')
            selected[key].append(j)
    paths=defaultdict(list)
    for r in table('paths'):
        paths[r['seed']].append(r)
    era=np.array([PERIOD.index(r['period']) for r in people])
    counts=defaultdict(Counter)
    for seed,r in zip(table('seeds'),table('masks'),strict=True):
        k=seed['seed']
        tag=seed['grid']
        weak=hs.decode(r['weaker_mask'],len(people))
        strong=hs.decode(r['left_mask'],len(people))&hs.decode(r['right_mask'],len(people))
        require(not (strong&~weak).any(),'Nested thresholds')
        for j in selected[k]:
            ix=weak&(era>era[j])
            for b in np.unique(era[ix]):
                sub=strong[ix&(era==b)]
                for old in (0,1):
                    counts[tag,PERIOD[era[j]],PERIOD[b],old]['tested']+=int((sub==old).sum())
        seen=set()
        for path in paths.pop(k,[]):
            a,b=ids[path['recent']],ids[path['earlier']]
            old=int(path['already'])
            require(a in selected[k] and weak[b] and old==int((k,b) in exact) and era[a]<era[b],'Path')
            require((a,b) not in seen,'Duplicate route')
            seen.add((a,b))
            n,nt,z,v=[float(path[x]) for x in ('n','tv','z','ztv')]
            require(n>=100 and nt>=20 and nt<=n and z>=3 and v>=2 and
                    min(float(path[x]) for x in ('left_z','right_z','gain','tv_gain'))>=0,'Additional sites')
            m,j=int(path['usable']),int(path['as_strong'])
            require(1<=j<=m<=int(path['peers']) and
                    (abs(j/m-float(path['tail']))<1e-8 if m>=5 else path['tail']=='NA'),'Donor rank')
            key=tag,PERIOD[era[a]],PERIOD[era[b]],old
            counts[key]['paths']+=1
            counts[key]['controlled']+=int(m>=5)
    require(not paths,'Unexpected start')
    for r in table('links'):
        key=r['grid'],r['recent'],r['earlier'],int(r['already'])
        numbers=[int(r[k]) for k in ('tested','enough','scores','halves','paths','controlled')]
        require(numbers==sorted(numbers,reverse=True),'Stage ordering')
        vals=counts.pop(key,Counter())
        require(all(vals[k]==int(r[k]) for k in ('tested','paths','controlled')),'Path totals')
    require(not counts,'Periods')


def replay(cache):
    modules=[common,history,hs,extend,exchange,sensitivity,modern]
    if cache:
        import prepare
        modules.append(prepare)
    saved=[(m,k,getattr(m,k)) for m in modules for k in ('OUT','WORK') if hasattr(m,k)]
    with tempfile.TemporaryDirectory() as dirname:
        folder=Path(dirname)
        out=folder/'outputs'
        out.mkdir()
        copy=['inputs','frozen','check_inputs']
        if not cache:
            copy+=['grids','windows','implants','modern','modern_windows','sampling','seeds','quality',
                   'hits','masks','power','links','paths','exchange','overlap']
        for key in copy:
            shutil.copyfile(OUT/(key+'.tsv'),out/(key+'.tsv'))
        try:
            for m,k,_ in saved:
                setattr(m,k,out if k=='OUT' else folder/'work')
            if cache:
                prepare.prepare(cache)
                modern.modern()
                for r in table('frozen'):
                    if r['path'].startswith('outputs/'):
                        require(common.digest(folder/r['path'])==r['sha256'],r['path'])
                history.prepare_history(cache)
                hs.screen(cache)
                extend.query(cache)
                exchange.experiment(cache)
            else:
                exchange.summarize()
            results.main()
            sensitivity.main(cache)
            catalog.main()
            require({p.name for p in out.glob('*.tsv')}=={p.name for p in OUT.glob('*.tsv')},'Output files')
            for p in out.glob('*.tsv'):
                require((OUT/p.name).read_bytes()==p.read_bytes(),p.name)
        finally:
            for m,k,value in saved:
                setattr(m,k,value)


def verify(cache):
    numerical()
    t,_=sources(cache)
    starts(t)
    checks()
    replay(cache)
    print('Verified modern selection, historical scores, route eligibility, controls and summary tables.')
    if cache:
        print('Reproduced all computed tables byte for byte from the registered public inputs.')


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--cache',type=Path)
    verify(arg.parse_args().cache)
