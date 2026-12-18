"""Validate modern and medieval intervals on additional, directly observed markers."""
import numpy as np
from links import HERE,intersections
from medieval import people,quality,arrays,medieval,map37,load_ancient,prior,TAR,CORE,CROSS,ASH
from public import Evidence,BEHAR,ITA

def measure():
    e=Evidence(HERE)
    book=people(e)
    q=quality(e)
    ancient=medieval(e,book,q)
    ch,bp,cm,_,key,tv,g,main=arrays(e)
    modern=[]
    for r in e.table(ITA,'segments',BEHAR):
        if r['panel'] not in CROSS+[ASH] or r['passes']!='True':
            continue
        for side in ['start','end']:
            z=int(r['chrom'])*10**9+int(r[side+'_bp'])
            j=np.searchsorted(main,z)
            assert main[j]==z
            r[side+'_cm']=round(float(cm[j]),6)
        assert abs(r['end_cm']-r['start_cm']-float(r['cm']))<.001
        modern.append(r)
    c,pos,vt,_=map37(e)
    grid=c*10**9+pos
    at=np.searchsorted(grid,key)
    assert np.array_equal(grid[at],key) and np.array_equal(tv,vt[at])
    a={k:row[at] for k,row in load_ancient(e,q).items()}
    with np.load(prior(e,'observed.npz')) as f:
        for i,k in enumerate(TAR):
            assert np.array_equal(a[k],f['merged'][i])
            assert np.array_equal(a[k+'_capture'],f['capture'][i])
    def label(r):
        return r['group'] if r['panel'] in ('Europe',ASH,'Levant') else r['panel']
    labels=np.array(list(map(label,book)))
    partners=[]
    def support(r,pair,capture=False):
        k=r['person']
        z=int(r['chrom'])*10**9
        sl=slice(*np.searchsorted(key,[z+int(r['start_bp']),z+int(r['end_bp'])]))
        y=a[k+('_capture' if capture and k in TAR else '')][sl]
        valid=y<3
        delta=[]
        for i in pair:
            x=g[i,sl]
            others=np.flatnonzero(labels==labels[i])
            donors=g[others[~np.isin(others,pair)],sl]
            n=(donors<3).sum(0)
            valid &= (x<3)&(n>0)
            f=np.where(donors<3,donors,0).sum(0)*.5/np.maximum(n,1)
            delta.append((x*.5-f)*(y.astype(float)-1))
        u=np.mean(delta,axis=0)
        mask=valid&tv[sl]
        if len(pair)==2 and r['site']=='Erfurt' and r['overlap']>=4:
            segment=modern[r['segment']]
            if segment['method']=='pool' and segment['panel'] in CROSS:
                x,z=g[pair,sl]
                both=(x<3)&(z<3)
                opposite=both&(((x==0)&(z==2))|((x==2)&(z==0)))
                partners.append(dict(segment=r['segment'],person=k,left=pair[0],right=pair[1],
                                modern_n=both.sum(),opposite=opposite.sum(),modern_tv=(both&tv[sl]).sum(),
                                opposite_tv=(opposite&tv[sl]).sum(),n=valid.sum(),tv_n=mask.sum(),
                                left_sum=delta[0][valid].sum(),right_sum=delta[1][valid].sum(),
                                left_tv=delta[0][mask].sum(),right_tv=delta[1][mask].sum()))
        return dict(n=valid.sum(),adv=u[valid].sum(),tv_n=mask.sum(),tv_adv=u[mask].sum())
    for r in ancient:
        r.update(support(r,[r['index']]))
    hits=intersections(modern,ancient,book)
    triples=[]
    for r in hits:
        if r['observed']:
            pair=[r['profile_a'],r['profile_b']]
            for assay in (['merged','capture'] if r['person'] in TAR else [q[r['person']]['assay']]):
                triples.append(dict(**r,assay=assay,**support(r,pair,assay=='capture')))
    e.save('partners',partners)
    e.save('roster',q.values())
    e.save('medieval',ancient)
    e.save('modern',modern)
    e.save('intersections',hits)
    e.save('observed',triples,list(hits[0])+['assay','n','adv','tv_n','tv_adv'])
    e.close()
    print(len(modern),'modern intervals,',len(ancient),'medieval comparisons,',len(hits),'potential overlaps,',len(triples),'observations')

if __name__=='__main__':
    measure()
