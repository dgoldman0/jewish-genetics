"""Blind role-specific phasing and fixed-copy validation on withheld markers."""
import gzip,os,subprocess,time,itertools,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from regions import *

REPS=32
SEEDS=(17293,78467,65713)
def classes(q):
    return ['shared','unrelated'] if q['n_calls']==1 else ['shared','separate']+(
        ['triangle'] if q['n_people']==3 else [])

def layout(q,d):
    m=q['n_people']
    a,b=np.interp([q['start'],q['end']],d['bp'],d['cm'])
    keep=(d['cm']>=a-1)&(d['cm']<=b+1)
    core=mask(d,q)
    xs=[samples(d,q)[None]]
    labels=['observed']
    rng=np.random.default_rng(442152+q['test'])
    for j,c in enumerate(classes(q)):
        series=controls(d,q,REPS,c,95201+q['test']*11+j)
        # Unrelated flanking sequence maintains the same missingness.
        flank=controls(d,q,REPS,'unrelated',22499+q['test']*20+j)
        series[:,:,~core]=flank[:,:,~core]
        xs.append(series)
        labels.extend([c]*REPS)
    return keep,np.concatenate(xs)[:,:,keep],labels

def prep(q):
    d=load(q['region'])
    keep,gen,labels=layout(q,d)
    sub=WORK/f"p{q['test']}"
    sub.mkdir(exist_ok=True)
    bp,cm,ab=[d[k][keep] for k in ('bp','cm','ab')]
    c=q['chrom']
    background=d['gt'][d['book'][[p['panel'] not in ('Italy','Ashkenazi') for p in table('people',MED)]]][:,keep]
    assert len(background)==297 and len(bp)>=10
    mp=sub/'map'
    mp.write_text(''.join(f"{c} m{p} {x:.9f} {p}\n" for p,x in zip(bp,cm)))
    codes=np.array(['0/0','0/1','1/1','./.'])
    for i in range(q['n_people']):
        x=np.vstack([gen[:,i],background])
        with (sub/f'side{i}.vcf').open('w') as f:
            print('##fileformat=VCFv4.2',f'##contig=<ID={c}>',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep='\n',file=f)
            print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
                  *[f's{k}' for k in range(len(x))],sep='\t',file=f)
            for j,p in enumerate(bp):
                print(c,p,'m'+str(p),ab[j][1],ab[j][0],'.','PASS','.','GT',
                      '\t'.join(codes[x[:,j]].tolist()),sep='\t',file=f)
    np.savez(sub/'input.npz',bp=bp,cm=cm,ab=ab,gen=gen,labels=labels,
             search=d['search'][keep],tv=d['tv'][keep],af=d['truth'][:,keep].mean(0),
             background=d['truth'][-20:,keep])

def job(args):
    q,i,k=args
    sub=WORK/f"p{q['test']}"
    path=sub/f'side{i}.vcf'
    mp=sub/'map'
    seed=SEEDS[k]+i*13+q['test']*241
    prefix=sub/f'run{i}_{k}'
    gz=prefix.with_suffix('.vcf.gz')
    dest=prefix.with_suffix('.npy')
    with np.load(sub/'input.npz') as f:
        bp,ab,x=f['bp'],f['ab'],f['gen'][:,i]
    stamp=prefix.with_suffix('.sha256')
    keys=' '.join([digest(path),digest(mp),str(seed),digest(JAR)])
    if not (dest.exists() and stamp.exists() and stamp.read_text()==keys+' '+digest(dest)):
        with prefix.with_suffix('.txt').open('w') as f:
            subprocess.run(['java','-Xmx1024m','-XX:ActiveProcessorCount=1','-jar',str(JAR),
                            'gt='+str(path),'map='+str(mp),'out='+str(prefix),'nthreads=1',
                            'impute=false','seed='+str(seed)],stdout=f,stderr=f,check=True,timeout=300)
        calls=[]
        with gzip.open(gz,'rt') as f:
            for line in f:
                if line.startswith('#CHROM'):
                    assert line.split()[9:]==['s'+str(j) for j in range(len(x)+297)]
                if line.startswith('#'):
                    continue
                z=line.rstrip().split('\t',9+len(x))
                j=len(calls)
                assert int(z[1])==bp[j] and z[4]+z[3]==ab[j] and z[8]=='GT'
                calls.append(z[9:9+len(x)])
        a=np.array(calls,'S3').view('u1').reshape(len(bp),len(x),3)
        assert (a[:,:,1]==124).all()
        h=(a[:,:,[0,2]].transpose(1,2,0)-48).astype('i1')
        assert np.isin(h,[0,1]).all() and ((h.sum(1)==x)|(x==3)).all()
        np.save(dest,h)
        stamp.write_text(keys+' '+digest(dest))
    return dict(test=q['test'],slot=i,run=k,seed=seed,markers=len(bp),people=len(x)+297,
                genotype_sha256=digest(path),map_sha256=digest(mp),phased_sha256=digest(dest))

def panel(q):
    sub=WORK/f"p{q['test']}"
    with np.load(sub/'input.npz') as f:
        data=dict(f)
    data['phases']=np.array([[np.load(sub/f'run{i}_{k}.npy') for i in range(q['n_people'])] for k in range(3)])
    return data

def selections(q,data):
    m=q['n_people']
    inds=np.arange(m)
    gen=data['gen']
    bp=data['bp']
    core=(bp>=q['start'])&(bp<=q['end'])
    valid=core&(gen<3).all(1)
    first=valid&data['search']
    test=valid&~data['search']
    mid=np.interp([q['start'],q['end']],bp,data['cm']).mean()
    choices=np.array(list(itertools.product(range(2),repeat=m)))
    idx=np.arange(len(gen))
    def rates(same,t):
        return (same&t[:,None,:]).sum(2)/np.maximum(1,t.sum(1)[:,None])
    for k,h in enumerate(data['phases']):
        same=np.stack([(np.ptp(h[inds,:,v],axis=0)==0) for v in choices],axis=1)
        best=rates(same,first).argmax(1)
        score=rates(same,test)
        hits=score[idx,best]
        alternatives=np.stack([score[idx,best^(1<<j)] for j in range(m)])
        margin=hits-alternatives.max(0)
        halves=np.minimum(*[rates(same,test&z)[idx,best] for z in (data['cm']<mid,data['cm']>=mid)])
        tv=rates(same,test&data['tv'])[idx,best]
        for i,c in enumerate(data['labels']):
            yield dict(test=q['test'],run=k,trial=i,kind=c,choice=''.join(map(str,choices[best[i]])),
                       discovery=first[i].sum(),held=test[i].sum(),agreement=hits[i],half=halves[i],
                       margin=margin[i],tv=tv[i],passes=bool(first[i].any() and hits[i]>=.95 and halves[i]>=.90 and margin[i]>0))

def run():
    t=time.monotonic()
    if '--pilot' in sys.argv:
        q=TESTS[25]
        prep(q)
        print(job((q,0,0)),time.monotonic()-t,flush=True)
        return
    def jobs():
        for q in sorted(TESTS,key=lambda q:-q['n_calls']):
            prep(q)
            for j in range(q['n_people']):
                for k in range(3):
                    yield (q,j,k)
    rows=[]
    with ThreadPoolExecutor(12) as pool:
        for ith,row in enumerate(pool.map(job,jobs()),1):
            rows.append(row)
            if ith%25==0:
                print(ith,'jobs',round(time.monotonic()-t,1),'s',flush=True)
    save('phasing',rows)
    save('phase_scores',(r for q in TESTS for r in selections(q,panel(q))))
    print(len(rows),'jobs',time.monotonic()-t,flush=True)

if __name__=='__main__':
    run()
