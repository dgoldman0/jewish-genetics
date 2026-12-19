"""Assess local Relate topology with two allele orientations. Ignore inferred branch ages."""
import gzip,re,subprocess,time,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from regions import *
from phase import panel,selections,classes

def reference(q,d):
    # Same ten non-focal Behar background people for every tree in this test.
    file=WORK/f"p{q['test']}/run0_0.vcf.gz"
    n=len(d['labels'])
    g=[]
    with gzip.open(file,'rt') as f:
        for line in f:
            if not line.startswith('#'):
                g.append(line.split('\t',19+n)[9+n:19+n])
    a=np.array(g,dtype='S3').view('u1').reshape(len(g),10,3)
    assert (a[:,:,1]==124).all()
    return (a[:,:,[0,2]].reshape(len(g),20).T-48).astype('i1')

def split(line,n,targets):
    # An edge either encloses this set of tips or its complement.
    parent=list(map(int,re.findall(r'(-?\d+):\(',line)))
    assert len(parent)==2*n-1 and parent[-1]==-1
    desc=[1<<i for i in range(n)]+[0]*(n-1)
    for j,p in enumerate(parent[:-1]):
        assert p>j
        desc[p]|=desc[j]
    assert desc[-1]==(1<<n)-1
    target=sum(1<<i for i in targets)
    return target in desc or (desc[-1]^target) in desc

def match(q,d,rec,reverse,ref):
    k=rec['run']
    trial=rec['trial']
    targets=[2*i+int(x) for i,x in enumerate(rec['choice'])]
    m=q['n_people']
    h=np.vstack([d['phases'][k,:,trial].reshape(2*m,-1),ref])
    assert np.isin(h,[0,1]).all()
    pos=(h.max(0)>h.min(0))&(d['gen'][trial]<3).all(axis=0)
    x=h[:,pos]^((d['af'][pos]>.5)^reverse).astype('i1')
    bp,cm=d['bp'][pos],d['cm'][pos]
    core=(bp>=q['start'])&(bp<=q['end'])
    result=dict(test=q['test'],trial=trial,kind=rec['kind'],run=k,reverse=reverse,
                markers=core.sum(),trees=0,split_sites=0,fraction=0.,passes=False)
    if core.sum()<10 or np.ptp(cm)<=0:
        return result
    path=WORK/f"family{q['test']}"
    path.mkdir(exist_ok=True)
    with (path/'data.haps').open('w') as f:
        for j,p in enumerate(bp):
            print(q['chrom'],'m'+str(p),p,'A','G',*x[:,j].tolist(),file=f)
    with (path/'data.sample').open('w') as f:
        print('ID_1 ID_2 missing\n0 0 0',file=f)
        for i in range(len(x)//2):
            print('p'+str(i),'p'+str(i),0,file=f)
    rates=np.diff(cm)*1e6/np.diff(bp)
    np.savetxt(path/'map',np.column_stack([bp,np.r_[rates,rates[-1]],cm]),fmt=['%d','%.8f','%.8f'],
               header='Position.bp. Rate.cM.Mb. Map.cM.',comments='')
    seed=11500+q['test']*700+3*trial+k
    command=[RELATE,'--mode','All','-m','1.25e-8','-N','20000','--haps','data.haps','--sample','data.sample',
             '--map','map','--seed',str(seed),'-o','local']
    with (path/'log').open('w') as log:
        subprocess.run(command,cwd=path,check=True,timeout=35,stdout=log,stderr=log)
    with (path/'local.anc').open() as f:
        assert int(next(f).split()[1])==len(x)
        n=int(next(f).split()[1])
        ok=np.array([split(line,len(x),targets) for line in f])
        assert len(ok)==n
    coords,index=np.loadtxt(path/'local.mut',delimiter=';',skiprows=1,usecols=[1,4],dtype=int,unpack=True)
    assert np.array_equal(coords,bp)
    hits=ok[index[core]]
    result.update(trees=len(set(index[core])),split_sites=hits.sum(),fraction=hits.mean(),passes=hits.mean()>=.8)
    return result

def series(q,pilot=False):
    d=panel(q)
    ref=reference(q,d)
    controls=32 if q['n_calls']>1 else 8
    result=[]
    for r in selections(q,d):
        j=r['trial']
        if j and ((j-1)%32>=controls or r['run']!=(j-1)%3):
            continue
        for reverse in ([False] if j else [False,True]):
            result.append(match(q,d,r,reverse,ref))
        if pilot and len(result)>=5:
            break
    if not pilot:
        dump(WORK/f"family{q['test']}/summary.tsv",result)
    return result

def run():
    t=time.monotonic()
    if '--pilot' in sys.argv:
        print(series(TESTS[25],True),time.monotonic()-t)
        return
    mode=sys.argv[1]
    tests=[q for q in TESTS if tier(q)==mode]
    jobs=int(sys.argv[2])
    rows=[]
    with ThreadPoolExecutor(jobs) as pool:
        for group in pool.map(series,tests):
            rows.extend(group)
            print(mode,group[0]['test'],len(rows),round(time.monotonic()-t,1),flush=True)
    save('trees_'+mode,rows)

if __name__=='__main__':
    run()
