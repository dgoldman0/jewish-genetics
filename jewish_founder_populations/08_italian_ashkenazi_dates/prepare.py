"""Align medieval dosages and observed alleles to both public marker sets."""
import h5py
import numpy as np
from panel import (HERE,WORK,NETWORK,CORE,MED,ITA,TS,EAST,SITES,SOURCE,IMP,BEHAR,AADR,N,
                   arrays,people,map37,extract,Evidence,KG)
COMP=str.maketrans('ACGT','TGCA')

def flip(a,b):
    if a in (b,b.translate(COMP)):
        return 0
    if a in (b[::-1],b[::-1].translate(COMP)):
        return 1
    return -1

def prepare():
    e=Evidence(HERE)
    WORK.mkdir(exist_ok=True)
    book=people(e)
    roster=[r for r in e.table(NETWORK,'roster',SOURCE) if r['group']==CORE]
    ids=[r['id'] for r in roster]
    meta=e.table(EAST,'aadr',AADR)
    for r in roster:
        a=meta[int(r['row'])]
        assert a['id']==r['id'] and a['assessment']=='Pass' and a['date']==r['date']
        assert (a['assay'],a['damage'],a['mt_match'],a['warnings'])==(r['assay'],r['damage'],r['mt'],r['warning'])
        assert a['date'].endswith('CE') and r['kin']=='False'
    assert len(ids)==12 and sum(r['assay']=='1240k' for r in roster)==10
    e.save('burials',roster)
    names={'I':[r['index'] for r in book if r['panel']=='Italy'],
           'A':[r['index'] for r in book if r['panel']=='Ashkenazi'],'E':ids}
    assert {k:len(v) for k,v in names.items()}==N
    e.save('people',[dict(group=k,id=i) for k in N for i in names[k]])
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    grid,pos,tv0,_=map37(e)
    loc=grid*10**9+pos
    j=np.searchsorted(loc,key)
    assert np.array_equal(loc[j],key) and np.array_equal(tv0[j],tv)
    raw=extract(e,'aadr.npy')
    obs=raw[np.array([int(r['row']) for r in roster])[:,None],j]
    assert np.isin(obs,[0,2,3]).all()
    letters=np.empty(len(key),'U2')
    offset=0
    for t,line in enumerate((TS/'work/eig_mod2c/mod2c_all.snp').open()):
        if offset<len(j) and j[offset]==t:
            letters[offset]=''.join(line.split()[4:6])
            offset+=1
    assert offset==len(j)
    prior={r['source']:r['sha256'] for r in e.table(MED,'search_inputs',SOURCE)}
    maps=e.table(ITA,'map',BEHAR)
    e.table(ITA,'segments',BEHAR)
    e.table(ITA,'reference_inputs',KG)
    held=np.full((len(ids),len(key)),3,'u1')
    main_gt=np.full((len(ids),len(bp)),3,'u1')
    audit=[]
    for c in range(1,23):
        src=IMP/f'work/ancibd_h5/ch{c}.h5'
        change=e.bind(src,SITES+', GLIMPSE2, GRCh37',prior[src.name])
        with h5py.File(change) as f:
            samples=list(f['samples'][:].astype(str))
            ii=[samples.index(i) for i in ids]
            p=f['variants/POS'][:]
            assert (np.diff(p)>0).all()
            alt,ref=(f['variants/'+a][:].reshape(-1).astype(str) for a in ('ALT','REF'))
            gp=f['calldata/GP'][:][:,ii,:]
            geno=gp.argmax(axis=2).astype('u1')
            geno[~(gp.max(axis=2)>=.90)]=3
        take=ch==c
        ix=np.searchsorted(p,bp[take])
        assert np.array_equal(bp[take],p[ix])
        main_gt[:,take]=geno[ix].T
        sl=np.flatnonzero(key//10**9==c)
        found=np.searchsorted(p,pos[j[sl]])
        on=(found<len(p))&(p[found.clip(max=len(p)-1)]==pos[j[sl]])
        use=sl[on]
        found=found[on]
        orient=np.array([flip(a,alt[k]+ref[k]) for a,k in zip(letters[use],found)])
        take2=orient>=0
        data=geno[found[take2]]
        rev=orient[take2]==1
        data[rev]=np.array([2,1,0,3],'u1')[data[rev]]
        held[:,use[take2]]=data.T
        assert abs(float(maps[c-1]['cm'])-np.ptp(cm[take]))<1e-6
        audit.append(dict(chrom=c,search=take.sum(),check=len(sl),aligned=take2.sum(),reversed=rev.sum(),
                          cm=float(maps[c-1]['cm'])))
    e.save('alignment',audit)
    quality=[]
    for i,k in enumerate(ids):
        for label,sel in [('all',np.ones(len(tv),bool)),('tv',tv)]:
            t=sel&(obs[i]<3)&np.isin(held[i],[0,2])
            concordant=int((obs[i,t]==held[i,t]).sum())
            assert t.sum()>200 and concordant/t.sum()>.90
            quality.append(dict(id=k,markers=label,compared=t.sum(),agree=concordant,
                                proportion=concordant/t.sum()))
    e.save('orientation',quality)
    np.savez(WORK/'erfurt.npz',main=main_gt,held=held,observed=obs)
    e.bind(WORK/'erfurt.npz',SOURCE)
    e.close()
    print(len(roster),'Erfurt individuals. Lowest homozygote agreement',min(r['proportion'] for r in quality))

if __name__=='__main__':
    prepare()
