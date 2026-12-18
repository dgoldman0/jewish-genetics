"""Compare blind copy choices on held-out markers and separately score direct observations."""
import numpy as np
from config import CASES,WORK,OUT,SEEDS,REPS,SCENARIOS,HERE,Evidence,read,digest
from public import dump

def maskset(d):
    good=d['valid']&(d['modern']<3).all(0)
    usable=good&(d['gp']>=.90)
    test=usable&~d['discovery']
    return dict(train=usable&d['discovery'],earlier=test&d['extra'],new=test&~d['extra'],
                test=test,tv=test&d['trans'],strict=test&(d['gp']>=.99))

def examples(d):
    s,x,y,z,w=np.moveaxis(d['truth'],1,0)
    u=np.where(d['part']<2,s,x)
    # Randomize the labels of the two historical copies, including in tie cases.
    rev=np.random.default_rng(16982).integers(2,size=len(s)).astype(bool)
    sets=[np.stack(v,axis=1) for v in [(s,z),(x,z),(y,z),(x,y),(z,w),(u,z)]]
    for group in sets:
        group[rev]=group[rev,::-1,:]
    return sets

def modern(d,runs):
    # Infer the forced allele and resolve two heterozygotes only by modern phase.
    a,b=(v.sum(1).astype('i1') for v in runs[0])
    called=d['valid']&(d['modern']<3).all(0)
    conflict=(np.abs(a-b)==2)&called
    ambiguous=(a==1)&(b==1)&called
    forced=called&~(conflict|ambiguous)
    fixed=np.where(forced,np.where(a==1,b//2,a//2),-1)
    pred=[]
    ids=np.arange(len(a))
    for i,j in runs:
        count=np.stack([((i[:,u]!=j[:,v])&called&d['discovery']).sum(1)
                        for u in (0,1) for v in (0,1)],axis=1)
        best=count.argmin(1)
        m,n=i[ids,best//2],j[ids,best%2]
        pred.append(np.where(m==n,m,-1))
    stable=(pred[0]>=0)&(pred[0]==pred[1])&(pred[0]==pred[2])
    inferred=ambiguous&stable
    proposal=np.where(inferred,pred[0],fixed)
    return dict(conflict=conflict,ambiguous=ambiguous,forced=forced,inferred=inferred,
                proposal=proposal,alternate_a=a-proposal,alternate_b=b-proposal)

def reconstruction(c,d,model,runs,selected,saved):
    correct=d['truth'][:,0]
    rows=[]
    for label,mask in [('all',d['valid']),('discovery',d['discovery']),('earlier',d['extra']),
                       ('new',~(d['extra']|d['discovery'])),('tv',d['trans'])]:
        groups={key:mask&v for key,v in model.items() if key in ('forced','ambiguous','inferred','conflict')}
        count={key:int(g[0].sum()) for key,g in groups.items()}
        counts={}
        for key in ('forced','ambiguous','inferred'):
            sel=groups[key][1:]
            counts['simulation_'+key]=int(sel.sum())
            if key!='ambiguous':
                counts[key+'_correct']=int(((model['proposal'][1:]==correct)&sel).sum())
        good=mask&d['valid']&(d['modern']<3).all(0)
        dosage=d['gt'].sum(0)
        # Opposite homozygotes across any pair prevent a perfect three-way copy
        # at this position, independently of statistical phase.
        dosages=np.vstack((d['modern'],dosage))
        incompatible=(np.ptp(dosages,axis=0)==2)&good
        rows.append(dict(chrom=c,grid=label,**count,**counts,
                         gp90=(good&(d['gp']>=.9)).sum(),gp90_conflicts=(incompatible&(d['gp']>=.9)).sum(),
                         gp99=(good&(d['gp']>=.99)).sum(),gp99_conflicts=(incompatible&(d['gp']>=.99)).sum()))
    items=[]
    for j in np.flatnonzero(d['valid']):
        alleles=d['ab'][j]
        def nuc(v):
            return alleles[1-int(v)] if v in (0,1) else '.'
        def diplotype(t):
            return '|'.join(nuc(v) for v in t)
        tag='missing'
        for key in ('forced','conflict','ambiguous','inferred'):
            if model[key][0,j]:
                tag=key
        candidate=nuc(model['proposal'][0,j])
        a=dict(chrom=c,bp=d['bp'][j],cm=d['cm'][j],ref=alleles[1],alt=alleles[0],
               grid='discovery' if d['discovery'][j] else 'earlier' if d['extra'][j] else 'new',
               status=tag,shared_candidate=candidate,italian_other='.',ashkenazi_other='.',
               erfurt=diplotype(d['gt'][:,j]),gp=d['gp'][j],observed=nuc(d['observed'][j]))
        if candidate!='.':
            a.update(italian_other=nuc(model['alternate_a'][0,j]),ashkenazi_other=nuc(model['alternate_b'][0,j]))
        for i,(l,r) in enumerate(runs):
            u=selected[i]
            a['italian_'+str(i+1)]=diplotype(l[0,:,j])
            a['ashkenazi_'+str(i+1)]=diplotype(r[0,:,j])
            a['triple_'+str(i+1)]=''.join(nuc(v) for v in [l[0,u//4,j],r[0,(u//2)%2,j],d['gt'][u%2,j]])
        items.append(a)
    path=WORK/f'chr{c}_reconstruction.tsv'
    dump(path,items)
    saved.append(dict(chrom=c,file=path.name,positions=len(items),sha256=digest(path)))
    return rows

def qualify(stats,thresholds):
    # Each array has one row per real or simulated trio.
    ok=(stats['train'][0]>=30)&(stats['test'][0]>=30)&(stats['new'][0]>=15)
    for name,cut in [('test',.95),('new',.90)]:
        n,m=stats[name]
        ok=ok&(m[:,0]>=n*cut)
    for name in (['test','tv','strict'] if thresholds else ['test']):
        n,m=stats[name]
        ok=ok&(m[:,0]>m[:,1:].max(1))
    return ok

def triples(c,d,runs,scenarios,rows,quarters):
    masks=maskset(d)
    choices=[]
    passes=[]
    for case,anc in enumerate(scenarios):
        h=np.concatenate((d['gt'][None],anc))
        passed=np.ones(len(h),bool)
        for seed,(x,y) in enumerate(runs):
            same=np.stack([(x[:,u]==y[:,v])&(x[:,u]==h[:,w])
                           for u in (0,1) for v in (0,1) for w in (0,1)],axis=1)
            idx=np.arange(len(h))
            train=same[:,:,masks['train']].sum(2)
            best=train.argmax(1)
            if case==0:
                choices.append(int(best[0]))
            stats={}
            for name,mask in masks.items():
                scores=same[:,:,mask].sum(2)
                picked=scores[idx[:,None],best[:,None]^np.array([0,4,2,1])]
                stats[name]=int(mask.sum()),picked
                if case==0:
                    for opt,score in enumerate(scores[0]):
                        rows.append(dict(chrom=c,run=seed+1,grid=name,copies=f'{opt:03b}',chosen=opt==best[0],
                                         markers=mask.sum(),identical=score))
            passed&=qualify(stats,seed==0)
            if case==0:
                for q in range(4):
                    inside=d['part']==q
                    tr=same[0][:,inside&masks['train']].sum(1)
                    te=same[0][:,inside&masks['test']].sum(1)
                    local=tr.argmax()
                    quarters.append(dict(chrom=c,run=seed+1,quarter=q+1,train=(inside&masks['train']).sum(),
                                     test=(inside&masks['test']).sum(),fixed=f'{best[0]:03b}',local=f'{local:03b}',
                                     fixed_identical=te[best[0]],local_identical=te[local]))
        passes.append(passed)
    return choices,passes

def direct(c,d,model,scenarios,rows):
    rng=np.random.default_rng(48219+c)
    err=np.where(d['trans'],.01,.03)
    draw=rng.random((REPS,len(err)))<.5
    flip=rng.random(draw.shape)<err
    # Same random sampling and errors across histories within a simulation.
    s=model['proposal']
    x=model['alternate_a']
    y=model['alternate_b']
    f=np.broadcast_to(d['freq'],s.shape)
    mask=model['forced']&(d['observed']>=0)
    checks={'earlier':mask&d['extra'],'earlier_tv':mask&d['extra']&d['trans'],
            'all':mask,'all_tv':mask&d['trans']}
    checks.update({'drop'+str(q+1):checks['earlier']&(d['part']!=q) for q in range(4)})
    names=['shared','italian_other','ashkenazi_other','triangle','unrelated']
    counts=[(s+f)/2,(x+f)/2,(y+f)/2,(x+y)/2,f]
    likelihood=[]
    for p in counts:
        mu=np.where(mask,err+(1-2*err)*p,.5)
        likelihood.append((np.log(mu),np.log1p(-mu)))
    result=[]
    for case,anc in enumerate(scenarios):
        bits=np.vstack((d['observed'],np.where(draw,anc[:,0],anc[:,1])^flip))
        ll=np.stack([np.where(bits==1,l,r) for l,r in likelihood],axis=1)
        ok=np.ones(len(bits),bool)
        for label,sel in checks.items():
            a=(ll*sel[:,None,:]).sum(2)
            n=sel.sum(1)
            if label not in ('all','all_tv'):
                ok&=(n>=dict(earlier=50,earlier_tv=10).get(label,1))&(a[:,0]>a[:,1:].max(1)+1e-9)
            if case==0:
                for j,name in enumerate(names):
                    rows.append(dict(chrom=c,grid=label,model=name,n=n[0],log_score=a[0,j],
                                     shared_minus_model=a[0,0]-a[0,j]))
        result.append(ok)
    return result

def main():
    e=Evidence(HERE)
    runs=read(OUT/'phasing.tsv')
    results={k:[] for k in ('copies','quarters','direct','reconstruction','files','recovery','controls')}
    for c in CASES:
        with np.load(WORK/f'chr{c}.npz') as f:
            d=dict(f)
        def get(side,seed):
            p=WORK/f'run_{c}_{side}_{seed}.npy'
            r=next(r for r in runs if int(r['chrom'])==c and int(r['seed'])==seed)
            assert digest(p)==r['calls_sha256']
            return np.load(p)
        phases=[(get(0,l),get(1,r)) for l,r in zip(*SEEDS)]
        known=examples(d)
        model=modern(d,phases)
        selected,post=triples(c,d,phases,known,results['copies'],results['quarters'])
        obs=direct(c,d,model,known,results['direct'])
        results['reconstruction'].extend(reconstruction(c,d,model,phases,selected,results['files']))
        for method,checks in [('copies',post),('observed',obs)]:
            assert all(v[0]==checks[0][0] for v in checks)
            for scenario,passed in zip(SCENARIOS,checks):
                results['recovery'].append(dict(chrom=c,method=method,scenario=scenario,total=REPS,
                                           accepted=passed[1:].sum(),observed_pass=passed[0]))
                for j,b in enumerate(passed[1:]):
                    results['controls'].append(dict(chrom=c,method=method,scenario=scenario,rep=j,passed=int(b)))
    for name,rows in results.items():
        e.save(name,rows)

if __name__=='__main__':
    main()
