"""Extract the local two-person comparison, reference haplotypes and validation data."""
import numpy as np
from locus import (PRE,PREV,WORK,HERE,PAIR,LO,HI,SHARED,TS,ROOT,JAR,IMP,KG,REF,
                   BEHAR,BRAY,AADR,COHORT,PER,LABELS,read,Evidence,people,arrays,freq,corr)
from prepare import modern,variants,orient,PAIRS

def bray(e,markers,ab):
    base=TS/'work/gse23636'
    targets=e.table(TS,'ashkenazi_cline_per_individual',COHORT)
    old={r['source']:r['sha256'] for r in e.table(HERE.parent/'01_founder_ancestry','inputs',BRAY)}
    def src(p):
        return e.bind(p,BRAY if p.parent==base else AADR,old[str(p.relative_to(ROOT))])
    fam=[l.split()[1] for l in src(base/'gse23636.fam').open()]
    rows=np.array([fam.index(r['ind_id']) for r in targets if r['cohort']=='GSE23636_unrel'
                   and r['is_ancestry_outlier']=='False'])
    assert len(set(rows))==467
    names={}
    for i,l in enumerate(next(SHARED.glob('khazar3*.bim')).open()):
        c,rs,_,p,_,_=l.split()
        if c=='4':
            names[i]=rs
    panel={}
    for i,line in enumerate(src(base/'gse23636.bim').open()):
        c,rs,_,p,a,b=line.split()
        if c=='4':
            panel[rs]=None if rs in panel else (i,a+b)
    locations={}
    for line in src(next(SHARED.glob('*2M*PUB.snp'))).open():
        rs,c,_,p,_,_=line.split()
        if c=='4' and rs in panel:
            locations[rs]=None if rs in locations else int(p)
    raw=np.memmap(src(base/'gse23636.bed'),dtype='u1',mode='r')[3:].reshape(-1,(len(fam)+3)//4)
    gt=np.full((len(rows),len(ab)),3,'i1')
    for j,(p,idx) in enumerate(markers):
        rs=names[idx]
        if not panel.get(rs) or locations.get(rs,p)!=p:
            continue
        i,pair=panel[rs]
        flip=orient(pair,ab[j])
        if flip is None:
            continue
        calls=(raw[i,rows//4]>>((rows%4)*2).astype('u1'))&3
        gt[:,j]=np.array([0,3,1,2] if flip else [2,3,1,0])[calls]
    return gt

def run():
    e=Evidence(HERE)
    e.bind(PRE/'prepare.py','Public allele alignment functions')
    book=people(e)
    e.table(PREV,'segments',BEHAR)
    focal,=[r for r in read(PREV/'outputs/segments.tsv') if r['method']=='pool' and r['group']=='IA'
            and r['passes']=='True' and float(r['cm'])>=20]
    assert (int(focal['left']),int(focal['right']),int(focal['chrom']),int(focal['start_bp']),
            int(focal['end_bp']))==(*PAIR,4,LO,HI)
    fam,bim,bed=modern(e)
    ids=[int(book[i]['row']) for i in PAIR]
    assert [fam[i] for i in ids]==['ItalyJew6','ashkenazy8w']
    assert len(set(ids))==2
    labels=read(e.bind(SHARED/'khazar3_public_samples.tsv',BEHAR))
    assert len(labels)==len(fam)==1774 and all(u==r['orig_id'] for u,r in zip(fam,labels))
    e.bind(JAR,'Beagle 5.5, 27Feb25.75f','7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70')
    panel=e.bind(PRE/'work/integrated_call_samples_v3.20130502.ALL.panel',KG,
                 'b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858')
    donors=[r['sample'] for r in read(panel) if r['pop'] in ('CEU','TSI','IBS','GBR')]
    assert len(donors)==404
    prior={r['public_dataset']:r['sha256'] for r in e.table(IMP,'inputs',KG)}
    assert e.bind(REF/'ALL.chr4.provenance',KG).read_text().split()[2]==prior['1000G_Phase3_b37_chr4_vcf_gz']
    low,high=LO-2_000_000,HI+2_000_000
    loc={p:v for (c,p),v in bim.items() if c==4 and low<=p<=high and v and v[1] in PAIRS}
    _,ref=variants(e,REF/'ALL.chr4.biallelic_snps.bcf',KG,4,low,high,loc,None)
    bp=np.array(sorted(p for p,v in ref.items() if orient(loc[p][1],v[0]) is not None))
    ab=np.array([ref[p][0] for p in bp])
    indices=[loc[p][0] for p in bp]
    rev=np.array([orient(loc[p][1],ref[p][0]) for p in bp],bool)
    k=np.arange(len(fam))
    codes=(bed[indices][:,k//4]>>((2*(k%4)).astype('u1')))&3
    gt=np.array([2,3,1,0],'i1')[codes.T]
    gt[:,rev]=np.array([2,1,0,3],'i1')[gt[:,rev]]
    bg=bray(e,list(zip(bp,indices)),ab)
    valid=(bp>=LO)&(bp<=HI)
    _,_,_,d,key,_,h,main=arrays(e)
    search=np.isin(4*10**9+bp,main)
    check=np.isin(4*10**9+bp,key)
    for grid,mask,x in ((main,search,d),(key,check,h)):
        # These grids can use different allele encodings. Verify identity
        # across the entire common panel, allowing a global reversal per site.
        xx=x[:,np.searchsorted(grid,4*10**9+bp[mask])].astype('i1')
        yy=gt[[int(r['row']) for r in book]][:,mask]
        same=(xx==yy)|(xx==3)
        reverse=(xx+yy==2)|(xx==3)
        assert (same.all(axis=0)|reverse.all(axis=0)).all()
    tv=np.isin(ab,['AC','CA','TG','GT'])
    mp=e.bind(REF/'gmaps/chr4.b37.gmap.gz',KG+', genetic map')
    a,_,b=np.loadtxt(mp,skiprows=1,unpack=True)
    cm=np.interp(bp,a,b)
    start,end=np.interp([LO,HI],a,b)
    part=np.clip(np.floor(4*(cm-start)/(end-start)).astype(int),0,3)
    assert abs(end-start-22.925)<.002
    truth=np.empty((808,len(bp)),'i1')
    for j,p in enumerate(bp):
        v=ref[p][1]
        cells=[v.samples[k] for k in donors]
        assert all(s.phased and None not in s['GT'] for s in cells)
        truth[:,j]=np.array([s['GT'] for s in cells]).reshape(-1)
    rng=np.random.default_rng(402607)
    while True:
        draw=rng.permutation(len(truth))[:PER*3*4].reshape(PER*3,4)
        if all(len(set(row//2))==4 for row in draw):
            break
    t=truth[draw]
    src=t[:,0].copy()
    src[PER:2*PER,part>=2]=t[PER:2*PER,1][:,part>=2]
    src[2*PER:]=t[2*PER:,3]
    src[:,~valid]=t[:,3][:,~valid]
    sims=[t[:,0]+t[:,1],src+t[:,2]]
    with (WORK/'local.map').open('w') as f:
        for p,m in zip(bp,cm):
            print(4,'m'+str(p),'%.8f'%m,p,file=f)
    inputs=[]
    for side in (0,1):
        focal=gt[ids[side]]
        sims[side][:,focal==3]=3
        inp=np.vstack([focal,sims[side]])
        inputs.append(inp)
        gs=np.vstack([inp,np.delete(gt,ids,axis=0)])
        with (WORK/f'side{side}.vcf').open('w') as f:
            print('##fileformat=VCFv4.2','##contig=<ID=4>',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',sep='\n',file=f)
            print('#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT',
                  *[f's{i}' for i in range(len(gs))],sep='\t',file=f)
            codes=np.array(['0/0','0/1','1/1','./.'])
            for j,p in enumerate(bp):
                print(4,p,'m'+str(p),ab[j][1],ab[j][0],'.','PASS','.','GT',
                      '\t'.join(codes[gs[:,j]].tolist()),sep='\t',file=f)
    overlap=(bg<3).any(0)
    aj=gt[[int(r['row']) for r in book if r['panel']=='Ashkenazi']]
    af=corr(freq(bg[:,overlap]),freq(aj[:,overlap]))
    print('markers, core, additional, Bray, r',len(bp),valid.sum(),(valid&~(search|check)).sum(),
          (valid&overlap).sum(),af,flush=True)
    e.save('grid',[dict(total=len(bp),core=valid.sum(),search=(search&valid).sum(),check=(check&valid).sum(),
                        extra=(valid&~(search|check)).sum(),bray=(overlap&valid).sum(),frequency_r=af,
                        cm=end-start,start_cm=start,end_cm=end)])
    np.savez(WORK/'data.npz',ids=ids,ab=ab,bp=bp,cm=cm,part=part,gt=gt,bg=bg,valid=valid,search=search,
             check=check,tv=tv,inputs=np.array(inputs),truth=t)
    e.bind(WORK/'data.npz',BEHAR+', '+BRAY+', '+KG)
    e.close()

if __name__=='__main__':
    run()
