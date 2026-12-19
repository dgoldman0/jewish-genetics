"""Archived medieval overlaps, dosage compatibility and direct allele evidence."""
import numpy as np
from regions import *
from medieval import quality,medieval,load_ancient,map37,CORE,TAR,prior
from expand import required,screen,windows

def roster(e):
    q=quality(e)
    old=e.table(B,'roster',SITES+', '+AADR)
    for r in old:
        assert all(str(q[r['id']][k])==v for k,v in r.items())
    assert len(old)==len(q)==30 and all(z['date'] and z['damage'] and z['mt'] for z in old)
    a=medieval(e,people(e),q)
    def key(r):
        return tuple(str(r[t]) for t in ('person','index','chrom','start_bp','end_bp'))
    assert {key(r) for r in a}=={key(r) for r in e.table(B,'medieval',SITES+', '+BEHAR)}
    return q,a

def profile(d,q,calls):
    people0=decode(q['people'])
    (lo,hi),_=local(d,q)
    hits=[]
    for left in calls:
        for right in calls:
            if (left['index'],right['index'])!=people0:
                continue
            # Truncate physical coordinates first, then measure on the same map.
            low=max(q['start'],left['start_bp'],right['start_bp'])
            high=min(q['end'],left['end_bp'],right['end_bp'])
            if high>low:
                start,end=np.interp([low,high],d['bp'],d['cm'])
                hits.append((end-start,low,high))
    return max(hits,default=(0,q['start'],q['end']))

def direct(allele,matrix,idx,sel,tv):
    x=matrix[idx]
    rest=np.delete(matrix,idx,axis=0)
    valid=(allele>=0)&sel&(x<3)&(rest<3).any(0)
    y=2*allele
    averages=(rest==y).sum(0)/np.maximum(1,(rest<3).sum(0))
    same=(x==y)
    def score(mask,prefix):
        delta=(same.astype(float)-averages)[mask]
        return {prefix+'n':int(mask.sum()),prefix+'agree':int(same[mask].sum()),
                prefix+'adv':delta.mean() if len(delta) else 'NA'}
    return {**score(valid,''),**score(valid&tv,'tv_')}

def run():
    e=Evidence(HERE)
    e.manifest={r['source']:r for r in table('inputs')}
    roster0,archaic=roster(e)
    e.save('roster',roster0.values())
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    c,p,vt,_=map37(e)
    loc=c*10**9+p
    pos=np.searchsorted(loc,key)
    assert np.array_equal(loc[pos],key) and np.array_equal(vt[pos],tv)
    aa={k:v[pos] for k,v in load_ancient(e,roster0).items()}
    with np.load(prior(e,'observed.npz')) as old:
        for i,k in enumerate(TAR):
            assert (aa[k]==old['merged'][i]).all() and (aa[k+'_capture']==old['capture'][i]).all()
    panel=e.table(E,'burials',SITES+', '+AADR)
    ids=[r['id'] for r in panel]
    assert all(r['group']==CORE and r['kin']=='False' for r in panel) and len(ids)==12
    for r in panel:
        assert all(str(roster0[r['id']][k])==v for k,v in r.items())
    manifest={r['source']:r['sha256'] for r in e.table(E,'inputs',SITES+', '+AADR)}
    src=E/'work/erfurt.npz'
    with np.load(e.bind(src,SITES+', '+AADR,manifest[str(src.relative_to(ROOT))])) as f:
        h1,h2=f['main'].astype('i1'),f['held'].astype('i1')
        assert (np.vstack([aa[k] for k in ids])==f['observed']).all()
    orient=e.table(E,'orientation',SITES+', '+AADR)
    assert len(orient)==24 and all(float(r['proportion'])>.9 for r in orient)
    ref={}
    for k in roster0:
        site='Tarrega' if k in TAR else 'Erfurt'
        for assay in (['merged','capture'] if k in TAR else ['all']):
            tag=(site,assay)
            if tag not in ref:
                use=[z for z in roster0 if (z in TAR)==(site=='Tarrega')]
                ref[tag]=use,np.stack([aa[z+('_capture' if assay=='capture' else '')] for z in use])
    comparisons=[]
    subsets=[]
    dosages=[]
    checks=[]
    for region in REGIONS:
        d=load(region['region'])
        search,check=d['search'],d['check']
        grid=search|check
        keys=region['chrom']*10**9+d['bp']
        s1=np.searchsorted(main,keys[search])
        s2=np.searchsorted(key,keys[check])
        imp=np.full((12,len(grid)),3,'i1')
        imp[:,search]=h1[:,s1]
        imp[:,check]=h2[:,s2]
        for q in TESTS:
            if q['n_calls']!=1 or q['region']!=region['region']:
                continue
            call=int(q['calls'])
            i,j=decode(q['people'])
            genomes=np.full((2,len(grid)),3,'i1')
            genomes[:,search]=x[[i,j]][:,s1]
            genomes[:,check]=g[[i,j]][:,s2]
            req=required(*genomes)
            score=screen(d,grid,req,imp)
            rng=np.random.default_rng(197231+call)
            truth=d['truth']
            draw=rng.random((128,len(truth)//2)).argsort(1)[:,:6]*2+rng.integers(0,2,size=(128,6))
            s,u,v,z,a,b=truth[draw].transpose(1,0,2)
            expected=required(np.where(genomes[0]==3,3,s+u),np.where(genomes[1]==3,3,s+v))
            absent=imp[rng.integers(0,len(imp),size=128)]==3
            carrier=screen(d,grid,expected,np.where(absent,3,s+z))
            absent_copy=screen(d,grid,expected,np.where(absent,3,a+b))
            sets=defaultdict(list)
            for scope,l,r,sel in windows(d,q):
                enough,hits,*counts=score(sel)
                sets[scope].append((enough,hits,carrier(sel)[1],absent_copy(sel)[1]))
                for k in np.flatnonzero(hits):
                    n,bad,t,bt,u,bu=[v[k] for v in counts]
                    dosages.append(dict(call=call,id=ids[k],scope=scope,start_cm=l,end_cm=r,n=n,bad=bad,
                                         tv=t,tv_bad=bt,check=u,check_bad=bu))
            for scope,records in sets.items():
                n,hits,sens,false=[np.stack(z).any(0).sum() for z in zip(*records)]
                checks.append(dict(call=call,scope=scope,assessed=n,candidates=hits,n=128,
                                   detected=sens,false=false,calibrated=sens>=103 and false<=1))
            for (site,assay),(labels,matrix) in ref.items():
                mat=matrix[:,s2]
                for index,k in enumerate(labels):
                    overlaps=[r for r in archaic if r['person']==k and r['chrom']==q['chrom'] and r['index'] in (i,j)]
                    size,left,right=profile(d,q,overlaps)
                    name=assay if k in TAR else roster0[k]['assay']
                    for scope,lo,hi in [('full',q['start'],q['end'])]+([('overlap',left,right)] if size>0 else []):
                        sites=(d['bp'][check]>=lo)&(d['bp'][check]<=hi)
                        res=direct(req[check],mat,index,sites,tv[s2])
                        supported=(scope=='overlap' and size>=4 and res['n']>=20 and res['tv_n']>=5
                                   and min(res['adv'],res['tv_adv'])>0)
                        comparisons.append(dict(call=call,site=site,id=k,assay=name,scope=scope,
                                                overlap_cm=size,start_bp=lo,end_bp=hi,**res,supported=supported))
                        if scope=='overlap' and site=='Erfurt':
                            for control in ('same_assay','same_assay_unrelated'):
                                keep=[j for j,u in enumerate(labels) if j==index or
                                      (roster0[u]['assay']==name and
                                       (control=='same_assay' or not roster0[u]['kin']))]
                                stats=direct(req[check],mat[keep],keep.index(index),sites,tv[s2])
                                subsets.append(dict(call=call,id=k,assay=name,control=control,
                                                    kin=roster0[k]['kin'],peers=len(keep)-1,**stats))
    e.save('medieval',comparisons)
    e.save('assay_checks',subsets)
    e.save('ancient_search',checks)
    e.save('ancient_candidates',dosages,['call','id','scope','start_cm','end_cm','n','bad','tv','tv_bad','check','check_bad'])
    e.close()
    print('ancient full',sum(r['scope']=='full' for r in comparisons),len(dosages),'screen hits')
    for r in comparisons:
        if r['scope']=='overlap':
            print(r['call'],r['id'],r['assay'],r['overlap_cm'],r['n'],r['tv_n'],r['adv'],r['tv_adv'],r['supported'])

if __name__=='__main__':
    run()
