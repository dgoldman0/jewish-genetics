"""Align the public arrays, historical calls and calibration donors on GRCh37."""
import numpy as np
import pysam
from config import (CASES,WORK,HERE,IMP,BEHAR,SITES,TS,SHARED,AADR,KG,REF,JAR,REPS,NETWORK,Evidence)
from medieval import arrays,quality,people,extract,map37

COMP=str.maketrans('ACGT','TGCA')
PAIRS={'AG','GA','CT','TC','AC','CA','TG','GT'}

def orient(a,b):
    if a not in PAIRS or b not in PAIRS:
        return None
    if a in (b,b.translate(COMP)):
        return 0
    if a in (b[::-1],b[::-1].translate(COMP)):
        return 1
    return None

def variants(e,path,label,c,lo,hi,valid,k):
    e.bind(path,label)
    e.bind(path.with_suffix('.bcf.csi'),label)
    out={}
    with pysam.VariantFile(path) as file:
        ids=list(file.header.samples)
        for r in file.fetch(str(c),lo-1,hi):
            p=r.pos
            if p not in valid or len(r.alleles)!=2:
                continue
            a=r.alts[0]+r.ref
            if a not in PAIRS:
                continue
            if p in out:
                out[p]=None
                continue
            if k is None:
                out[p]=(a,r.copy())
            else:
                s=r.samples[k]
                if not s.phased or None in s['GT']:
                    continue
                gt=s['GT']
                gp=s['GP']
                if None not in gp:
                    assert abs(sum(gp)-1)<.02
                    out[p]=(a,gt,gp[sum(gt)])
    return ids,{p:r for p,r in out.items() if r}

def modern(e):
    hashes={r['input_id']:r['sha256'] for r in e.table(TS,'inputs',BEHAR+', '+SITES)}
    def file(ext):
        return e.bind(next(SHARED.glob('khazar3*.'+ext)),BEHAR,hashes['Behar2013_khazar3_plink_'+ext])
    fam=[l.split()[1] for l in file('fam').open()]
    assert len(fam)==1774
    rows={}
    for i,line in enumerate(file('bim').open()):
        c,rs,_,p,x,y=line.split()
        key=int(c),int(p)
        rows[key]=None if key in rows else (i,x+y)
    bed=np.memmap(file('bed'),dtype=np.uint8,mode='r')
    assert list(bed[:3])==[108,27,1]
    packed=bed[3:].reshape(-1,(len(fam)+3)//4)
    assert len(packed)==270898
    return fam,rows,packed

def donors(e):
    e.bind(JAR,'Beagle 5.5, 27Feb25.75f, doi:10.1016/j.ajhg.2021.08.005',
           '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70')
    panel=e.bind(WORK/'integrated_call_samples_v3.20130502.ALL.panel',KG,
                 'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    persons=[l.split()[0] for l in panel.open() if l.split()[1] in ('IBS','TSI','CEU','GBR')]
    assert len(set(persons))==404
    return persons

def prepare():
    e=Evidence(HERE)
    book=people(e)
    q=quality(e)
    targets=e.table(NETWORK,'observed',SITES+', '+BEHAR)
    prior=e.table(NETWORK,'partners',SITES+', '+BEHAR)
    fam,bim,bed=modern(e)
    panel=donors(e)
    ch,bp,tv,at=map37(e)
    direct=extract(e,'aadr.npy')
    *_,disc,check,is_tv,held,search=arrays(e)
    pos={}
    for j,line in enumerate((TS/'work/eig_mod2c/mod2c_all.snp').open()):
        if int(ch[j]) in CASES:
            _,c,_,p,x,y=line.split()
            assert int(c)==ch[j] and int(p)==bp[j]
            pos[int(c),int(p)]=(j,x+y)
    previous={r['public_dataset']:r['sha256'] for r in e.table(IMP,'inputs',KG+', '+SITES)}
    audit=[]
    coverage=[]
    for c,(k,ital,ash,lo,hi,seg) in CASES.items():
        r=next(z for z in targets if int(z['segment'])==seg)
        prev=next(z for z in prior if int(z['segment'])==seg)
        assert (r['person'],int(r['start_bp']),int(r['end_bp']))==(k,lo,hi)
        assert q[k]['assay']=='1240k' and not q[k]['kin'] and q[k]['group']=='Erfurt_ME'
        ind=[int(r[a]) for a in ('profile_a','profile_b')]
        cols=[int(book[i]['row']) for i in ind]
        assert [fam[i] for i in cols]==[ital,ash]
        assert [book[i]['panel'] for i in ind]==['Italy','Ashkenazi']
        start,end=lo-10**6,hi+10**6
        loc={p:v for (cc,p),v in bim.items() if c==cc and start<=p<=end and v and v[1] in PAIRS}
        source=e.bind(REF/f'ALL.chr{c}.provenance',KG)
        assert source.read_text().split()[2]==previous[f'1000G_Phase3_b37_chr{c}_vcf_gz']
        refids,ref=variants(e,REF/f'ALL.chr{c}.biallelic_snps.bcf',KG,c,start,end,loc,None)
        assert len(refids)==2504 and set(panel)<=set(refids)
        _,imputed=variants(e,IMP/f'work/glimpse2/ligated/te32.chr{c}.bcf',SITES+', GLIMPSE2',c,lo,hi,loc,k)
        sites=sorted(p for p in ref if orient(loc[p][1],ref[p][0]) is not None)
        assert len(sites)>200
        bp0=np.array(sites)
        ab=np.array([ref[p][0] for p in sites])
        indices=[loc[p][0] for p in sites]
        rev=np.array([orient(loc[p][1],ref[p][0]) for p in sites],bool)
        j=np.arange(len(fam))
        codes=(bed[indices][:,j//4]>>((2*(j%4)).astype('u1')))&3
        modern_gt=np.array([2,3,1,0],dtype='u1')[codes.T]
        modern_gt[:,rev]=np.array([2,1,0,3],dtype='u1')[modern_gt[:,rev]]
        valid=(bp0>=lo)&(bp0<=hi)
        order=np.flatnonzero(valid)
        # Keep absolute positions and both alleles to check every extract.
        key=bp0+c*10**9
        discovery=np.isin(key,search)
        extra=np.isin(key,check)
        assert not (extra&discovery).any()
        old_gt=held[np.ix_(ind,np.searchsorted(check,key[extra]))]
        flips=[]
        geno=np.full((2,len(sites)),-1,dtype='i1')
        prob=np.zeros(len(sites))
        observed=np.full(len(sites),-1,dtype='i1')
        trans=np.isin(ab,['AC','CA','GT','TG'])
        for t,p in enumerate(sites):
            if p in imputed:
                a,gt,gp=imputed[p]
                assert a==ab[t]
                geno[:,t]=gt
                prob[t]=gp
            if (c,p) in pos:
                ix,pair=pos[c,p]
                flip=orient(pair,ab[t])
                if flip is not None:
                    y=direct[q[k]['row'],ix]
                    assert y in (0,2,3) and tv[ix]==trans[t]
                    if y!=3:
                        observed[t]=int(y//2)^flip
            if extra[t]:
                assert (c,p) in pos and flip is not None
                flips.append(flip)
        old_gt=np.where(np.array(flips,bool)&(old_gt!=3),2-old_gt,old_gt)
        assert np.array_equal(old_gt,modern_gt[np.ix_(cols,extra)])
        orig=disc[np.ix_(ind,np.searchsorted(search,key[discovery]))]
        assert ((orig==3)|(orig==modern_gt[np.ix_(cols,discovery)])).all()
        u,v=modern_gt[cols]
        called=(u<3)&(v<3)
        inside=(check>=c*10**9+lo)&(check<=c*10**9+hi)
        old=check[inside]
        previously_called=(held[np.ix_(ind,inside)]<3).all(0)
        j=np.array([pos[c,int(p-c*10**9)][0] for p in old])
        covered=direct[q[k]['row'],j]<3
        missing=~np.isin(old,key)
        assert all(int(p-c*10**9) not in ref for p in old[missing])
        for label,take,now in [('modern_n',previously_called,called),
                               ('n',previously_called&covered,called&(observed>=0)),
                               ('tv_n',previously_called&covered&tv[j],called&(observed>=0)&trans)]:
            assert take.sum()==int(prev[label])
            retained=(valid&extra&now).sum()
            assert retained+(missing&take).sum()==take.sum()
            coverage.append(dict(chrom=c,comparison=label,earlier=take.sum(),retained=retained,
                                 absent_from_reference=(missing&take).sum()))
        bg=modern_gt[[int(v['row']) for i,v in enumerate(book) if i not in ind]]
        freq=(.5+np.where(bg<3,bg,0).sum(0))/(1+2*(bg<3).sum(0))
        mp=e.bind(REF/f'gmaps/chr{c}.b37.gmap.gz',KG+', genetic map')
        a,_,b=np.loadtxt(mp,skiprows=1,unpack=True)
        assert np.all(np.diff(a)>0) and np.all(np.diff(b)>=-1e-6)
        cm=np.interp(bp0,a,b)
        frac=(cm-np.interp(lo,a,b))/(np.interp(hi,a,b)-np.interp(lo,a,b))
        part=np.clip(np.floor(4*frac).astype(int),0,3)
        # Randomized five-copy sets without replacement. Keep all five donors distinct per set.
        rng=np.random.default_rng(82190+c)
        while True:
            draw=rng.permutation(2*len(panel))[:REPS*5].reshape(REPS,5)
            if all(len(set(row//2))==5 for row in draw):
                break
        g=np.empty((2*len(panel),len(sites)),dtype='i1')
        for t,p in enumerate(sites):
            var=ref[p][1]
            gt=[var.samples[i] for i in panel]
            assert all(z.phased and None not in z['GT'] for z in gt)
            g[:,t]=np.array([z['GT'] for z in gt]).reshape(-1)
        truth=g[draw]
        # Opposite modern partner absent from each Beagle input.
        prefix=WORK/f'chr{c}'
        with prefix.with_suffix('.map').open('w') as f:
            for p,m in zip(bp0,cm):
                print(c,'m'+str(p),'%.8f'%m,p,file=f)
        for side in (0,1):
            idx=[i for i in range(len(fam)) if i not in cols]
            sims=truth[:,0]+truth[:,1+side]
            sims[:,modern_gt[cols[side]]==3]=3
            gt=np.concatenate([modern_gt[cols[side]:cols[side]+1],sims,modern_gt[idx]],axis=0)
            with (WORK/f'chr{c}_{side}.vcf').open('w') as file:
                print('##fileformat=VCFv4.2',file=file)
                print('##contig=<ID='+str(c)+'>',file=file)
                print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',file=file)
                print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
                      *['s'+str(i) for i in range(len(gt))],sep='\t',file=file)
                labels=np.array(['0/0','0/1','1/1','./.'])
                for j,p in enumerate(sites):
                    print(c,p,'m'+str(p),ab[j][1],ab[j][0],'.','PASS','.','GT',
                          '\t'.join(labels[gt[:,j]].tolist()),sep='\t',file=file)
        np.savez(prefix.with_suffix('.npz'),bp=bp0,ab=ab,cm=cm,part=part,valid=valid,discovery=discovery,
                 extra=extra,trans=trans,truth=truth,modern=modern_gt[cols].astype('i1'),gt=geno,
                 gp=prob,observed=observed,freq=freq)
        record=dict(chrom=c,italian=ital,ashkenazi=ash,burial=k,lo=lo,hi=hi,span_cm=np.interp(hi,a,b)-np.interp(lo,a,b),
                    total=valid.sum(),called=(valid&called).sum(),discovery=(valid&called&discovery).sum(),
                    earlier=(valid&called&extra).sum(),new=(valid&called&~(extra|discovery)).sum(),
                    imputed=(valid&called&(prob>=.9)).sum(),observed=(valid&called&(observed>=0)).sum())
        print(record,flush=True)
        audit.append(record)
    e.save('alignment',audit)
    e.save('coverage',coverage)
    e.save('burials',[q[k] for k,*_ in CASES.values()])
    e.close()

if __name__=='__main__':
    prepare()
