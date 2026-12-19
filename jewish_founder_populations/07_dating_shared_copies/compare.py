"""Compare two Erfurt burials at discriminating markers and prepare local arrays."""
import numpy as np
import pysam
from study import (HERE,PRE,WORK,KG,REF,IMP,LAB,SITES,TS,AADR,EAST,ROOT,CASES,
                   NETWORK,SEEDS,Evidence,load,fixed,read)
from medieval import map37,extract
from prepare import orient

def imputed(e,prior,c,d,samples):
    path=IMP/f'work/glimpse2/ligated/te32.chr{c}.bcf'
    for file in (path,path.with_suffix('.bcf.csi')):
        e.bind(file,SITES+', GLIMPSE2',prior[str(file.relative_to(ROOT))])
    bp=d['bp']
    idx={p:i for i,p in enumerate(bp)}
    gt=np.full((len(samples),2,len(bp)),-1,'i1')
    gp=np.zeros((len(samples),len(bp)))
    with pysam.VariantFile(path) as f:
        for var in f.fetch(str(c),int(bp[0])-1,int(bp[-1])):
            j=idx.get(var.pos)
            if j is None or len(var.alleles)!=2 or var.alts[0]+var.ref!=d['ab'][j]:
                continue
            for i,k in enumerate(samples):
                s=var.samples[k]
                if s.phased and None not in s['GT'] and None not in s['GP']:
                    gt[i,:,j]=s['GT']
                    gp[i,j]=s['GP'][sum(s['GT'])]
    m=d['valid']&(d['gp']>0)
    assert np.array_equal(d['gt'][:,m],gt[0][:,m]) and np.allclose(gp[0,m],d['gp'][m])
    np.savez(WORK/f'chr{c}.npz',gt=gt[0],gp=gp[0])
    return gt,gp

def observations(e,d,people):
    ch,bp,tv,_=map37(e)
    raw=extract(e,'aadr.npy')
    ids=[i for i,r in enumerate(people) if r['person']=='I14738']
    assert [people[i]['id'] for i in ids]==['I14738.AG','I14738.SG']
    assert all((raw[i]<3).sum()==int(people[i]['sites']) for i in ids)
    out=np.full((2,len(d['bp'])),-1,'i1')
    pos={p:j for j,p in enumerate(d['bp'])}
    for t,line in enumerate((TS/'work/eig_mod2c/mod2c_all.snp').open()):
        if ch[t]!=5 or bp[t] not in pos:
            continue
        j=pos[bp[t]]
        flip=orient(''.join(line.split()[4:6]),d['ab'][j])
        if flip is not None:
            assert tv[t]==d['trans'][j]
            for i,k in enumerate(ids):
                call=raw[k,t]
                assert call in (0,2,3)
                if call!=3:
                    out[i,j]=int(call//2)^flip
    return out

def compare(d,gt,gp,calls):
    shared=fixed(d)
    het=(d['gt'].sum(0)==1)&(shared>=0)
    for cutoff in (.9,.99):
        base=het&(d['gp']>=cutoff)
        h=gt.sum(0)
        imputed=np.where((gp>=cutoff)&((h==0)|(h==2)),h//2,-1)
        masks={'all':base,'tv':base&d['trans'],'new':base&~d['discovery']&~d['extra']}
        masks['new_tv']=masks['new']&d['trans']
        for k in range(4):
            masks['quarter'+str(k+1)]=base&(d['part']==k)
        for grid,keep in masks.items():
            for assay,x in zip(('imputed_homozygote','capture','shotgun'),(imputed,*calls)):
                m=keep&(x>=0)
                n=int(m.sum())
                agree=int((x[m]==shared[m]).sum())
                yield dict(min_gp=cutoff,grid=grid,assay=assay,informative=keep.sum(),compared=n,
                           proposed=agree,opposite=n-agree)

def run():
    e=Evidence(HERE)
    people=e.table(EAST,'aadr',AADR)
    records=[r for r in people if r['id'] in ('I14738.AG','I14738.SG','I13864.AG','I13865.AG')]
    assert len(records)==4 and all(r['assessment']=='Pass' and r['date']=='1250-1400 CE' for r in records)
    assert [r['assay'] for r in records]==['1240k']*3+['Shotgun']
    e.save('assays',records)
    overlap=[r for r in e.table(IMP,'ancibd_segments',SITES+', ancIBD') if r['ch']=='5'
             and {r['iid1'],r['iid2']}=={'I13864.AG','I14738.AG'}
             and int(r['start_bp'])<=CASES[5][3] and int(r['end_bp'])>=CASES[5][4]]
    assert len(overlap)==1 and overlap[0]['ibd_type']=='IBD1'
    e.save('overlap',overlap)
    prior={r['source']:r['sha256'] for r in e.table(PRE,'inputs',LAB)}
    old=e.table(PRE,'conditional_files',LAB)
    runs=e.table(PRE,'phasing',LAB)
    for key in ('fixed','decisions','alignment'):
        e.table(PRE,key,LAB)
    for key in ('observed','modern','medieval'):
        e.table(NETWORK,key,LAB)
    for c,(target,*_) in CASES.items():
        d=load(c)
        e.bind(PRE/f'work/chr{c}.npz',LAB)
        seq=next(r for r in old if int(r['chrom'])==c)
        rows=read(e.bind(PRE/'work'/seq['file'],LAB,seq['sha256']))
        allele=fixed(d)
        for r,j in zip(rows,np.flatnonzero(d['valid']),strict=True):
            assert int(r['bp'])==d['bp'][j] and (r['status']=='fixed')==(allele[j]>=0)
            if allele[j]>=0:
                assert d['ab'][j][1-allele[j]]==r['common_if_shared']
        for rr in runs:
            if int(rr['chrom'])==c:
                e.bind(PRE/f"work/run_{c}_{rr['side']}_{rr['seed']}.npy",LAB,rr['calls_sha256'])
        gt,gp=imputed(e,prior,c,d,[target]+(['I14738.AG'] if c==5 else []))
        if c==5:
            stats=list(compare(d,gt[1],gp[1],observations(e,d,people)))
            e.save('comparison',stats)
            for row in stats[:6]:
                print(*row.values())
    e.close()

if __name__=='__main__':
    run()
