"""Orient public arrays and independent donor haplotypes at all 41 regions."""
from concurrent.futures import ThreadPoolExecutor
import subprocess
import numpy as np
from regions import *
from prepare import modern,orient,PAIRS
from config import IMP
sys.path.append(str(A))
from scan import bed

def run():
    WORK.mkdir(exist_ok=True)
    e=Evidence(HERE)
    for name,label in [(C/'prepare.py','Behar reader'),(A/'scan.py','Diploid genotype reader'),
                       (TRACK/'medieval.py','Public marker grids'),(TRACK/'public.py','Manifest and frequency helpers')]:
        e.bind(name,label)
    for k,base in [('segments',E),('edges',F),('chromosomes',G)]:
        e.table(base,k,BEHAR+', '+SITES)
    for k,v in zip(('calls','regions','tests'),(CALLS,REGIONS,TESTS)):
        e.save(k,v)
    old={r['source']:r['sha256'] for r in e.table(F,'inputs',BEHAR+', '+BRAY)}
    def bind(p,label):
        return e.bind(p,label,old[str(p.relative_to(ROOT))])
    bind(JAR,'Beagle 5.5, 27Feb25.75f')
    source,=[r for r in e.table(D,'inputs','Genealogy resources') if r['source']==str(RELATE.relative_to(ROOT))]
    e.bind(RELATE,source['accession'],source['sha256'])
    names=read(bind(C/'work/integrated_call_samples_v3.20130502.ALL.panel',KG))
    donors=[r['sample'] for r in names if r['pop'] in ('CEU','TSI','GBR','IBS')]
    assert len(donors)==404
    roster=people(e)
    book=np.array([int(r['row']) for r in roster])
    metadata=read(bind(SHARED/'khazar3_public_samples.tsv',BEHAR))
    fam,bim,_=modern(e)
    assert [r['orig_id'] for r in metadata]==fam
    rsids=[l.split()[1] for l in next(SHARED.glob('khazar3*.bim')).open()]
    base=TS/'work/gse23636'
    bfam=[l.split()[1] for l in bind(base/'gse23636.fam',BRAY).open()]
    bray=bind(base/'gse23636.bed',BRAY)
    ind=[bfam.index(r['ind_id']) for r in e.table(TS,'ashkenazi_cline_per_individual',COHORT)
         if r['cohort']=='GSE23636_unrel' and r['is_ancestry_outlier']=='False']
    assert len(set(ind))==467
    cols={}
    for j,l in enumerate(bind(base/'gse23636.bim',BRAY).open()):
        c,rs,_,_,u,v=l.split()
        if c.isdigit():
            key=(int(c),rs)
            cols[key]=None if key in cols else (j,u+v)
    extra=defaultdict(dict)
    refpos={}
    for line in bind(next(SHARED.glob('*2M*PUB.snp')),AADR).open():
        rs,c,_,p,u,v=line.split()
        if not c.isdigit() or not cols.get((int(c),rs)):
            continue
        c,p=int(c),int(p)
        j,ab=cols[c,rs]
        refpos[c,rs]=None if (c,rs) in refpos else p
        if (c,p) not in bim and orient(ab,u+v) is not None:
            extra[c][p]=None if p in extra[c] else (j,rs,ab)
    main_c,mp,mc,x,held,tv,h,discovery=arrays(e)
    ref={r['source']:r['sha256'] for r in e.table(ITA,'reference_inputs',KG)}
    original={r['public_dataset']:r for r in e.table(IMP,'inputs',KG)}
    tool=e.bind(ROOT/'tools/mamba_bio/bin/bcftools','bcftools 1.25')
    tasks={}
    groups=defaultdict(list)
    for r in REGIONS:
        groups[r['chrom']].append(r)
    for c in groups:
        path=REF/f'ALL.chr{c}.biallelic_snps.bcf'
        tasks[c]=(path,e.bind(REF/f'gmaps/chr{c}.b37.gmap.gz',KG+', recombination map'))
    positions=defaultdict(list)
    for (c,p),v in bim.items():
        if c in groups and v and v[1] in PAIRS:
            positions[c].append(p)
    def scan(c):
        path,mpath=tasks[c]
        upstream=original[f'1000G_Phase3_b37_chr{c}_vcf_gz']
        n,md5,sha=e.bind(REF/f'ALL.chr{c}.provenance',KG).read_text().split()
        assert (n,sha)==(upstream['bytes'],upstream['sha256']) and md5 in upstream['note']
        for src in (path,path.with_suffix('.bcf.csi')):
            key=str(src.relative_to(ROOT))
            e.bind(src,KG,ref.get(src.name,old.get(key)))
        a,_,m=np.loadtxt(mpath,skiprows=1,unpack=True)
        p=np.array(sorted(positions[c]))
        loc=np.interp(p,a,m)
        masks={}
        for r in groups[c]:
            l,u=np.interp([r['start'],r['end']],a,m)
            masks[r['region']]=(loc>=l-1)&(loc<=u+1)
        want=p[np.any(list(masks.values()),axis=0)]
        regions=WORK/f'chr{c}.tsv'
        regions.write_text(''.join(f'{c}\t{pos}\n' for pos in want))
        cmd=[tool,'query','-R',regions,'-s',','.join(donors),'-f',r'%POS\t%ID\t%REF\t%ALT[\t%GT]\n',path]
        raw=subprocess.check_output(cmd)
        variants={}
        for line in raw.splitlines():
            pos,rs,u,v,seq=line.split(b'\t',4)
            pos=int(pos)
            j,alleles=bim[c,pos]
            pair=(v+u).decode()
            flip=orient(alleles,pair)
            if flip is None or rs.decode()!=rsids[j]:
                continue
            q=np.frombuffer(seq+b'\t','u1').reshape(-1,4)
            assert (q[:,1]==124).all() and len(q)==404
            variants[pos]=None if pos in variants else (j,pair,flip,rs.decode(),q[:,::2].flatten()-48)
        out=[]
        for r in groups[c]:
            k=r['region']
            bp=np.array([v for v in p[masks[k]] if variants.get(v)])
            idx,ab,flip,rs,background=zip(*(variants[v] for v in bp))
            ab=np.array(ab)
            true=np.array(background,'i1').T
            assert np.isin(true,[0,1]).all()
            gt=bed(next(SHARED.glob('khazar3*.bed')),list(idx),range(len(fam)),len(fam)).astype('i1')
            rev=np.array(flip,bool)
            gt[:,rev]=np.array([2,1,0,3],'i1')[gt[:,rev]]
            bg=np.full((467,len(bp)),3,'i1')
            shared=[]
            for j,id0 in enumerate(rs):
                pair=cols.get((c,id0))
                if pair and refpos.get((c,id0),bp[j])==bp[j]:
                    inv=orient(pair[1],ab[j])
                    if inv is not None:
                        shared.append((j,pair[0],inv))
            locs,idx2,flips=map(np.array,zip(*shared))
            g=bed(bray,idx2,ind,len(bfam))
            sel=flips==1
            g[:,sel]=np.array([2,1,0,3],'u1')[g[:,sel]]
            bg[:,locs]=g
            available=sorted(p0 for p0,v in extra[c].items() if v and r['start']<=p0<=r['end']
                             and refpos[c,v[1]]==p0)
            js,_,al=zip(*(extra[c][v] for v in available))
            independent=bed(bray,list(js),ind,len(bfam))
            af=freq(independent)
            retain=((independent<3).mean(0)>=.98)&(af>=.05)&(af<=.95)
            xp=np.array(available)[retain]
            assert not np.intersect1d(xp,bp).size
            snp=c*10**9+bp
            search=np.isin(snp,discovery)
            check=np.isin(snp,held)
            for grid,mask0,source in [(discovery,search,x),(held,check,h)]:
                u=source[:,np.searchsorted(grid,snp[mask0])]
                y=gt[book][:,mask0]
                assert (((u==y)|(u==3)).all(0)|((u+y==2)|(u==3)).all(0)).all()
            cm=np.interp(bp,a,m)
            core=(bp>=r['start'])&(bp<=r['end'])
            tv0=np.isin(ab,['AC','CA','GT','TG'])
            aj=gt[book[[z['panel']=='Ashkenazi' for z in roster]]]
            target=WORK/f'r{k}.npz'
            np.savez(target,ab=ab,bp=bp,cm=cm,book=book,gt=gt,bg=bg,truth=true,search=search,check=check,tv=tv0,
                     extra_pos=xp,extra=independent[:,retain],extra_tv=np.isin(al,['AC','CA','GT','TG'])[retain])
            e.bind(target,BEHAR+', '+BRAY+', '+KG+', '+AADR)
            out.append(dict(region=k,chrom=c,total=len(bp),core=core.sum(),search=(core&search).sum(),
                            check=(core&check).sum(),new=(core&~search&~check).sum(),
                            bray=core[locs].sum(),extra=len(xp),frequency_r=corr(freq(bg[:,locs]),freq(aj[:,locs]))))
        print('aligned',c,len(out),flush=True)
        return out
    with ThreadPoolExecutor(4) as pool:
        result=sum(pool.map(scan,groups),[])
    e.save('alignment',result)
    e.close()

if __name__=='__main__':
    run()
