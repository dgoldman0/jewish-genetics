"""Reconstruct the public array grids, then measure association within matches."""
from pathlib import Path
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from public import ROOT,TS,MED,EAST,SHARED,BRAY,COHORT,BEHAR,AADR,Evidence,freq,corr,at_least
from matches import Search

COMP=str.maketrans('ACGT','TGCA')

def bed(p,cols,rows,n):
    raw=np.memmap(p,mode='r',dtype=np.uint8)
    assert list(raw[:3])==[108,27,1]
    data=raw[3:].reshape(-1,(n+3)//4)[cols]
    j=np.asarray(rows)
    idx=(data[:,j//4] >> (2*(j%4)).astype('u1'))&3
    return np.array([2,3,1,0],np.uint8)[idx.T]

def grids(e):
    meta={r['input_id']:r['sha256'] for r in e.table(TS,'inputs',COHORT+', '+BEHAR)}
    people=e.table(MED,'people',BEHAR)
    cline=e.table(TS,'ashkenazi_cline_per_individual',COHORT)
    win=TS/'work/gse23636'
    k=next(SHARED.glob('khazar3*.bed')).with_suffix('')
    for suff in ['bed','bim','fam']:
        e.bind(Path(str(k)+'.'+suff),BEHAR,meta['Behar2013_khazar3_plink_'+suff])
        e.bind(win/('gse23636.'+suff),BRAY)
    for ext in ['map','ped']:
        e.bind(win/('GSE23636_AJ_471_732k.'+ext+'.gz'),BRAY,meta['GEO_GSE23636_AJ471_'+ext+'_gz'])
    snp=e.bind(next(SHARED.glob('*2M*PUB.snp')),AADR,meta['AADR_v66p1_2M_snp_manifest'])
    fam=[l.split()[1] for l in (win/'gse23636.fam').open()]
    kept=[fam.index(r['ind_id']) for r in cline if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False']
    assert len(set(kept))==467
    rows=[int(t['row']) for t in people]
    number=sum(1 for _ in Path(str(k)+'.fam').open())
    assert number==1774
    def unique(bim):
        result={}
        for j,line in enumerate(bim.open()):
            c,rs,_,p,a,b=line.split()
            if not c.isdigit() or not 1<=int(c)<=22:
                continue
            r=(int(c),rs)
            result[r]=None if r in result else (j,int(p),a+b)
        return result
    bg=unique(win/'gse23636.bim')
    kh=unique(Path(str(k)+'.bim'))
    grid={}
    maps={c:[] for c in range(1,23)}
    for line in snp.open():
        rs,c,m,p,x,y=line.split()
        if c.isdigit() and 1<=int(c)<=22:
            c=int(c)
            maps[c].append((int(p),float(m)*100))
            if (c,rs) in bg:
                grid[c,rs]=None if (c,rs) in grid else (int(p),x+y)
    def align(x,y):
        if x not in ('AG','GA','CT','TC','AC','CA','GT','TG'):
            return
        if y in (x,x.translate(COMP)):
            return False
        if y in (x[::-1],x[::-1].translate(COMP)):
            return True
    check=[]
    search=[]
    exclude={(c,v[1]) for (c,rs),v in kh.items() if v}
    for key,v in bg.items():
        if v is None:
            continue
        j,_,ab=v
        c,rs=key
        if kh.get(key):
            l,p,pair=kh[key]
            flip=align(ab,pair)
            if flip is not None and (not grid.get(key) or grid[key][0]==p):
                check.append((c,p,j,l,flip,pair in ('AC','CA','TG','GT')))
        elif key not in kh and grid.get(key):
            p,pair=grid[key]
            if (c,p) not in exclude and align(ab,pair) is not None:
                search.append((c,p,j,rs))
    def dedup(entries):
        from collections import Counter
        cnt=Counter(r[:2] for r in entries)
        return sorted(r for r in entries if cnt[r[:2]]==1)
    check,search=map(dedup,(check,search))
    plink=e.bind(ROOT/'tools/mamba_bio/bin/plink','PLINK 1.9')
    out=e.work/'bray'
    wanted=e.work/'sites'
    wanted.write_text(''.join(r[-1]+'\n' for r in search))
    subprocess.run([str(plink),'--bfile',str(win/'gse23636'),'--extract',str(wanted),
                    '--indep-pairwise','50','5','0.2','--threads','1','--memory','1024',
                    '--out',str(out)],check=True,stdout=subprocess.DEVNULL)
    ids=set(out.with_suffix('.prune.in').read_text().split())
    c,p,j,_=zip(*(r for r in search if r[-1] in ids))
    t,q,i,l,flip,tv=map(np.array,zip(*check))
    c,p=np.array(c,np.int32),np.array(p)
    def distances(n,x):
        pos,m=map(np.array,zip(*maps[n]))
        assert (np.diff(pos)>=0).all()
        return np.maximum.accumulate(np.interp(x,pos,m))
    cm=np.concatenate([distances(n,p[c==n]) for n in maps])
    hcm=np.concatenate([distances(n,q[t==n]) for n in maps])
    x=bed(win/'gse23636.bed',list(j),kept,len(fam))
    h=bed(win/'gse23636.bed',i,kept,len(fam))
    h[:,flip]=np.array([2,1,0,3],np.uint8)[h[:,flip]]
    g=bed(Path(str(k)+'.bed'),l,rows,number)
    def panel(group):
        return g[[r['group']==group for r in people]]
    aj=g[[r['panel']=='Ashkenazi' for r in people]]
    assert len(aj)==18
    r=corr(freq(h),freq(aj))
    print('Discovery, check, frequency correlation',len(c),len(t),r,flush=True)
    wider=g[[r['panel'] in ('Ashkenazi','France_Jew','Romanian_Jew') for r in people]]
    assert len(wider)==27
    rng=np.random.default_rng(6518)
    diagnostics=[]
    def check_af(key,a,b):
        a,b=freq(a),freq(b)
        diagnostics.append(dict(test=key,r=corr(a,b),reversed=corr(a,1-b),
                                max_delta=np.max(abs(a-b)),over_40=(abs(a-b)>.4).sum()))
    check_af('18',h,aj)
    check_af('27',h,wider)
    for seed in range(100):
        subset=rng.permutation(len(h))
        check_af('split'+str(seed),h[subset[18:]],h[subset[:18]])
    print(diagnostics[:2],flush=True)
    e.save('alignment',diagnostics)
    assert len(c)>=30000 and len(t)>=20000
    assert diagnostics[1]['r']>.90 and diagnostics[1]['over_40']==0
    assert not set(zip(c,p))&set(zip(t,q))
    e.save('grid',[dict(chrom=n,search=sum(c==n),check=sum(t==n),transversions=sum(tv&(t==n)),
                        frequency_r=r) for n in maps])
    ref=panel('CTRL_Lebanese_Syrian')
    assert len(ref)==24
    diffs=[freq(ref)-freq(panel('CTRL_'+name)) for name in ('Italian_NorthCent','Spaniards')]
    return c,p,cm,x,t,q,hcm,h,tv,diffs

def run():
    e=Evidence(HERE)
    scan=Search(e)
    c,p,cm,x,t,q,hcm,h,tv,diffs=grids(e)
    f=np.clip(freq(x),.01,.99)
    m=len(h)
    edges=np.searchsorted(t*10**9+q,c.astype('i8')*10**9+p)
    def score(a,b,xx,hh):
        rows=[]
        for _,idx,left,right,cmatch in scan.calls(c,cm,xx[a:a+1],xx[b],f):
            j=b[idx]
            lo,hi=edges[left],edges[right]
            s=hh[a,lo:hi]
            r=hh[j,lo:hi]
            n=int(((s<3)&(r<3)).sum())
            opposite=int((((s==0)&(r==2))|((s==2)&(r==0))).sum())
            rows.append((int(c[left]),a,j,lo,hi,cmatch,n,opposite,n>=30 and opposite*100<=n))
        return rows
    def allpairs(xx,hh,limit):
        def one(a):
            return score(a,list(range(a+1,m)),xx,hh)
        with ThreadPoolExecutor(5) as pool:
            return [v for hits in pool.map(one,range(limit)) for v in hits]
    # One limited shuffling check per replicate, using identical pair sets.
    obs=allpairs(x,h,m-1)
    print('Observed calls',len(obs),flush=True)
    def counts(hits):
        return dict(pairs=10*m-55,raw=len(hits),passed=sum(int(a[-1]) for a in hits),
                    total_cm=sum(a[5] for a in hits if a[-1]))
    null=[dict(trial=0,**counts([a for a in obs if a[1]<10]))]
    rng=np.random.default_rng(41367)
    ids,ix=np.unique(np.r_[c*1000+np.floor(cm/2),t*1000+np.floor(hcm/2)],return_inverse=True)
    for k in range(1,11):
        perm=rng.permuted(np.tile(np.arange(m,dtype=np.int32),(len(ids),1)),axis=1)
        def mixed(g,idx):
            return np.ascontiguousarray(g[perm[idx],np.arange(len(idx))[:,None]].T)
        null.append(dict(trial=k,**counts(allpairs(mixed(x,ix[:len(c)]),mixed(h,ix[len(c):]),10))))
    e.save('continuity',null)
    print('Shuffles complete',flush=True)
    effect=np.where(h<3,h/2-freq(h),0.)
    metrics=[]
    # Weight a participant once for each pair in which the participant is matched.
    for name,cut,ref,use_tv in [('primary',8,0,False),('spanish',8,1,False),('long',12,0,False),
                                 ('tv',8,0,True),('unfiltered',8,0,False)]:
        d=diffs[ref]*(tv if use_tv else 1)
        delta=np.zeros((m,len(t)+1),dtype=np.int32)
        n=np.zeros(23,int)
        for ch,i,j,l,r,length,_,__,ok in obs:
            if (ok or name=='unfiltered') and length>=cut:
                n[ch]+=1
                delta[i,l]+=1
                delta[i,r]-=1
                delta[j,l]+=1
                delta[j,r]-=1
        wt=np.cumsum(delta[:,:-1],axis=1,dtype=np.int32)
        # Restrict the comparison to sites complete across the cohort for exchangeability.
        valid=(h<3).all(0)
        d=d*valid
        numerator=(wt*effect).sum(0)*d/2
        denominator=wt.sum(0)*d*d/2
        for ch in range(1,23):
            sel=t==ch
            metrics.append(dict(test=name,chrom=ch,segments=n[ch],sites=int((sel&valid&(tv if use_tv else True)).sum()),
                                numerator=numerator[sel].sum(),denominator=denominator[sel].sum()))
        if name=='primary':
            cross=wt.astype(float)@(effect*d).T*.5
            assert np.isclose(np.trace(cross),numerator.sum())
            ix=np.arange(m)
            trials=[dict(trial=k,numerator=cross[ix,rng.permutation(m)].sum()) for k in range(1,1000)]
            e.save('permutations',trials)
    e.save('chromosomes',metrics)
    e.save('counts',[dict(participants=m,pairs=m*(m-1)//2,candidates=len(obs),
                          passed=sum(int(row[-1]) for row in obs),complete=valid.sum())])
    e.close()

if __name__=='__main__':
    run()
