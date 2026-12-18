"""Reduce aligned public allele products to additive chromosome sums."""
import numpy as np
from sources import HERE,AXES,TARGETS,BACKGROUNDS,archive,Evidence,AADR,SITES
from public import TS,EAST,BEHAR
from medieval import map37,extract,quality,load_ancient,CORE,TAR

def af(g):
    n=(g<3).sum(0)
    return np.where(g<3,g,0).sum(0)*.5/np.where(n>0,n,np.nan)

def historical(e,at,a,q):
    base=TS/'work/eig_mod2c'
    ids=[l.split()[0] for l in e.bind(base/'ind_roq4.ind',AADR+', '+SITES).open()]
    f=e.bind(base/'mod2c_all.eigenstratgeno',AADR+', '+SITES)
    x=np.memmap(f,mode='r',dtype='u1').reshape(1145078,len(ids)+1)
    def calls(k):
        g=x[at,ids.index(k)]-48
        assert np.isin(g,[0,1,2,9]).all()
        return np.minimum(g,3)
    for k,r in q.items():
        if r['group']==CORE:
            assert np.array_equal(calls(k),a[k][at]),k
    roster=e.table(TS,'aadr_europe_source_roster',AADR)
    checks={r['source']:r['sha256'] for r in e.table(EAST,'inputs',AADR+', '+SITES+', '+BEHAR)}
    p=next((EAST/'work').glob('*PUB.anno'))
    ann=e.bind(p,AADR,checks[p.name])
    metadata={z[0]:z for line in ann.open() for z in [[s.strip('"') for s in line.rstrip('\n').split('\t')]]}
    qc=[]
    samples={'Guanche':[],'Neolithic':[],'combined':[]}
    for row in roster:
        if row['study2_group'] not in ('Morocco_EN','Canary_Guanche'):
            continue
        k=row['genetic_id']
        z=metadata[k]
        label='Guanche' if row['study2_group']=='Canary_Guanche' else 'Neolithic'
        assert z[47]==row['assessment']=='Pass' and z[12]!='..' and z[10]==row['date_bp']
        assert z[21] in ('Shotgun','Shotgun,WholeGenomeCapture')
        if label=='Neolithic':
            samples['combined'].append(calls(k))
        if z[21]=='Shotgun':
            samples[label].append(calls(k))
        qc.append(dict(id=k,group=label,date=z[12],bp=z[10],assay=z[21],assessment=z[47],
                       damage=z[40],mt=z[39],x=z[42],hapcon=z[43],warnings=z[48],doi=z[7]))
    assert [len(x) for x in samples.values()]==[3,2,3]
    e.save('validation_roster',qc)
    return {k:af(np.array(v)) for k,v in samples.items()}

def run():
    e=Evidence(HERE)
    e.save('archive',archive(e))
    q=quality(e)
    ch,bp,tv,at=map37(e)
    assert len(at)==155282
    a=load_ancient(e,q)
    f=historical(e,at,a,q)
    ref=e.table(EAST,'aadr',AADR)
    g=extract(e,'aadr.npy')
    for key in sorted(set('-'.join(AXES).split('-'))-set(f)):
        idx=[i for i,r in enumerate(ref) if r['group']==key]
        assert len(idx)>=10 and all(ref[i]['date']=='present' and ref[i]['assay']=='Shotgun.diploid' for i in idx)
        f[key]=af(g[np.ix_(idx,at)])
    modern=e.table(EAST,'modern',BEHAR)
    x=extract(e,'modern.npy')
    for tag in ['Levant','Morocco']+BACKGROUNDS:
        groups=['Lebanon','Syria'] if tag=='Levant' else [tag]
        sel=[i for i,r in enumerate(modern) if r['group'] in groups]
        assert len(sel)>=10
        f[tag]=af(x[sel])
    core=[k for k,r in q.items() if r['group']==CORE]
    groups={'Core':core,'Iberian':TAR[:3],'Western':TAR[3:]}
    sources=['Levant']+BACKGROUNDS+['Morocco']
    ch=ch[at]
    tv=tv[at]
    def target(keys):
        return af(np.stack([a[k][at] for k in keys]))
    common=np.isfinite(np.stack(list(f.values())+[target(v) for v in groups.values()])).all(0)
    stats=[]
    for name,keys in groups.items():
        variants={'primary':keys,'mixed_reference':keys}
        if name=='Core':
            variants['single']=[k for k in keys if q[k]['assay']=='1240k']
        else:
            variants['capture']=[k+'_capture' for k in keys]
            if name=='Western':
                variants['original_trio']=keys[1:]
            else:
                for v in ('ROQ2','ROQ13'):
                    variants['omit_'+v]=[k for k in keys if k!=v]
        for variant,keep in variants.items():
            vv=dict(f,Target=target(keep))
            if variant=='mixed_reference':
                vv['Neolithic']=f['combined']
            axes=np.array([vv[l]-vv[r] for l,r in (axis.split('-') for axis in AXES)])
            for markers,mask in [('all',common),('tv',common&tv)]:
                good=mask&np.isfinite(vv['Target'])
                for c in range(1,23):
                    ids=np.flatnonzero(good&(ch==c))
                    assert len(ids)>0
                    for tag in ['Target']+sources:
                        s=axes[:,ids]@vv[tag][ids]
                        stats.append(dict(target=name,variant=variant,markers=markers,chrom=c,n=len(ids),
                                          source=tag,**dict(zip(AXES,s))))
    e.save('roster',[r for r in q.values() if r['group']==CORE or r['id'] in TAR])
    e.save('products',stats)
    e.close()
    print('Common grid',common.sum(),'markers including',(common&tv).sum(),'transversions')
if __name__=='__main__':
    run()
