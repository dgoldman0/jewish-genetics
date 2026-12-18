"""Exploratory genotype constraints and minimum label changes for one common copy."""
import numpy as np
from config import CASES,IMP,HERE,WORK,OUT,SEEDS,REPS,read,Evidence,digest
from public import dump,EAST
from medieval import CORE
from score import maskset,examples

def constraints(g):
    """People along the first axis. -1 means no solution, -2 means two possible alleles."""
    ref=(g==0).any(0)
    alt=(g==2).any(0)
    return np.where(ref&alt,-1,np.where(ref,0,np.where(alt,1,-2)))

def stats(g,take):
    u=g[:,take]
    fixed=constraints(u)
    n=(fixed>=0).sum()
    return dict(markers=len(fixed),fixed=n,ambiguous=(fixed==-2).sum(),conflict=(fixed==-1).sum(),
                resolved_by_medieval=((fixed>=0)&(u[:2]==1).all(0)).sum(),
                odd=(u.sum(0)%2).sum(),**{k:((u[i]==1)&((u==1).sum(0)==1)&(fixed>=0)).sum()
                for i,k in enumerate(['italian_only_het','ashkenazi_only_het','medieval_only_het'])})

def screens(d):
    good=d['valid']&(d['modern']<3).all(0)
    out={}
    for cutoff in (.90,.99):
        usable=good&(d['gp']>=cutoff)
        for label,sel in [('all',usable),('tv',usable&d['trans']),
                          ('new',usable&~d['extra']&~d['discovery']),
                          ('new_tv',usable&~d['extra']&~d['discovery']&d['trans'])]:
            out[label,cutoff]=sel
        for j in range(4):
            out['quarter'+str(j+1),cutoff]=usable&(d['part']==j)
    return out

def score_paths(haps,keep):
    # Boolean mask of legal assignments, with fixed bit order Italy, Ashkenazi, Erfurt.
    a,b,h=haps
    same=np.stack([(a[:,u]==b[:,v])&(a[:,u]==h[:,w])
                   for u in (0,1) for v in (0,1) for w in (0,1)],axis=1)
    cost=np.zeros(same.shape[:2],int)
    assert same[:,:,keep].any(axis=1).all()
    dist=np.array([i.bit_count() for i in range(8)])[np.arange(8)[:,None]^np.arange(8)]
    for j in np.flatnonzero(keep):
        cost=np.where(same[:,:,j],(cost[:,:,None]+dist).min(1),10**6)
    return cost.min(1),same

def switch_test(c,d):
    known=examples(d)[0]
    h=np.concatenate([d['gt'][None],known])
    masks=maskset(d)
    records=[]
    for run,(s,t) in enumerate(zip(*SEEDS),1):
        a=np.load(WORK/f'run_{c}_0_{s}.npy')
        b=np.load(WORK/f'run_{c}_1_{t}.npy')
        cost,same=score_paths((a,b,h),masks['train']|masks['test'])
        keep=masks['train']|masks['test']
        fixed=constraints(np.stack([p.sum(1) for p in (a,b,h)]))
        def label_changes(v):
            chosen=keep&(fixed>=0)&(v[:,0]!=v[:,1])
            return [np.count_nonzero(np.diff((x[m]==u[m]).astype(int)))
                    for x,m,u in zip(v[:,0],chosen,fixed)]
        low=[label_changes(p) for p in (a,b,h)]
        assert (np.sum(low,axis=0)<=cost).all()
        idx=same[:,:,masks['train']].sum(2).argmax(1)
        y=same[np.arange(len(h)),idx][:,masks['test']].mean(1)
        for j in range(REPS+1):
            records.append(dict(chrom=c,run=run,rep=j-1,changes=cost[j],fixed_rate=y[j],
                                italian_min=low[0][j],ashkenazi_min=low[1][j],erfurt_min=low[2][j]))
    return records

def substitutions(c,d):
    import pysam
    person,_,_,lo,hi,_=CASES[c]
    panel={r['id']:r['assay'] for r in read(EAST/'outputs/aadr.tsv')
           if r['group']==CORE and r['assessment']=='Pass' and r['family']=='..'}
    assert len(panel)==12 and all(s in ('1240k','1240k,Twist1.4M') for s in panel.values())
    inp=IMP/f'work/glimpse2/ligated/te32.chr{c}.bcf'
    hashes={r['source'].split('/')[-1]:r['sha256'] for r in read(OUT/'inputs.tsv')}
    assert digest(inp)==hashes[inp.name] and digest(inp.with_suffix('.bcf.csi'))==hashes[inp.name+'.csi']
    idx={p:j for j,p in enumerate(d['bp'])}
    gt=np.full((len(panel),len(idx)),-1,dtype=int)
    gp=np.zeros_like(gt,float)
    with pysam.VariantFile(inp) as file:
        for r in file.fetch(str(c),lo-1,hi):
            if r.pos not in idx or len(r.alleles)!=2:
                continue
            j=idx[r.pos]
            if r.alts[0]+r.ref!=d['ab'][j] or d['gp'][j]<.90:
                continue
            for i,k in enumerate(panel):
                v=r.samples[k]
                if v.phased and None not in v['GT'] and None not in v['GP']:
                    gt[i,j]=sum(v['GT'])
                    gp[i,j]=v['GP'][gt[i,j]]
    rows=[]
    for i,k in enumerate(panel):
        g=np.vstack((d['modern'],gt[i]))
        for (label,cut),sel in screens(d).items():
            if label.startswith('quarter'):
                continue
            take=sel&(gp[i]>=cut)
            if k==person:
                assert np.array_equal(take,sel) and np.array_equal(gt[i,take],d['gt'][:,take].sum(0))
            rows.append(dict(chrom=c,id=k,assay=panel[k],focal=k==person,grid=label,cutoff=cut,**stats(g,take)))
    return rows

def conditional(c,d):
    g=np.vstack((d['modern'],d['gt'].sum(0)))
    u=constraints(g)
    rows=[]
    def letter(a,v):
        return a[1-int(v)] if v in (0,1) else '.'
    for j in np.flatnonzero(d['valid']):
        a=d['ab'][j]
        flag='fixed'
        if (d['modern'][:,j]==3).any():
            flag='missing_modern'
        elif d['gp'][j]<.9:
            flag='low_or_missing_gp'
        elif u[j]<0:
            flag='conflict' if u[j]==-1 else 'ambiguous'
        value=int(u[j]) if flag=='fixed' else -1
        alt=[letter(a,v-value) if value>=0 else '.' for v in g[:,j]]
        rows.append(dict(chrom=c,bp=d['bp'][j],cm=d['cm'][j],quarter=d['part'][j]+1,
                         grid='discovery' if d['discovery'][j] else 'earlier' if d['extra'][j] else 'new',
                         tv=int(d['trans'][j]),status=flag,common_if_shared=letter(a,value),
                         italian_other=alt[0],ashkenazi_other=alt[1],erfurt_other=alt[2],
                         erfurt_gp=d['gp'][j],observed_erfurt=letter(a,d['observed'][j])))
    path=WORK/f'chr{c}_conditional.tsv'
    dump(path,rows)
    return dict(chrom=c,file=path.name,positions=len(rows),sha256=digest(path))

def run():
    e=Evidence(HERE)
    tables={k:[] for k in ('constraints','substitutions','switches','conditional_files')}
    for c in CASES:
        with np.load(WORK/f'chr{c}.npz') as f:
            d=dict(f)
        g=np.vstack((d['modern'],d['gt'].sum(0)))
        for (label,cut),take in screens(d).items():
            tables['constraints'].append(dict(chrom=c,grid=label,cutoff=cut,**stats(g,take)))
        tables['substitutions'].extend(substitutions(c,d))
        tables['switches'].extend(switch_test(c,d))
        tables['conditional_files'].append(conditional(c,d))
    for k,rows in tables.items():
        e.save(k,rows)

if __name__=='__main__':
    run()
