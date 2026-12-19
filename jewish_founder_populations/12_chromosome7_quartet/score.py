"""Score out-of-panel predictions at heterozygous positions on each inferred chromosome."""
import gzip
from quartet import *
from signals import infer

def pilot(e,d):
    log=(WORK/'call0_0.logrun').read_text()
    assert 'Window 1 [7:46239-22482415]' in log and 'Window 2 [' in log
    assert '2,837' in log
    x=[]
    with gzip.open(WORK/'call0_0.vcf.gz','rb') as f:
        for line in f:
            if line.startswith(b'#'):
                continue
            z=line.split(b'\t',9)
            p=int(z[1])
            if p>HI:
                break
            if p>=LO:
                assert p==d['bp'][core(d['bp'])][len(x)]
                calls=np.frombuffer(z[-1][:4*405],'u1').reshape(405,4)
                assert (calls[:,1]==124).all()
                x.append(calls[:,::2]-48)
    h=np.array(x,'i1').transpose(1,2,0)
    assert h.shape==(405,2,428)
    np.save(WORK/'pilot.npy',h)
    e.bind(WORK/'pilot.npy',BEHAR+', '+KG+' full-chromosome pilot, first window')
    return pilot_stats(h,np.load(WORK/'first0_0.npy'))

def pilot_stats(h,full):
    direct=(h==full).all(axis=(1,2))
    equivalent=direct|(h[:,::-1]==full).all(axis=(1,2))
    return [dict(people=len(h),sites=h.shape[-1],identical=direct.sum(),equivalent=equivalent.sum(),
                 focal_identical=direct[0],focal_equivalent=equivalent[0],differences=(h!=full).sum())]

def scores(d):
    keep=core(d['bp'])
    gt=d['gt'][:,keep]
    h=d['truth'][:,:,keep]
    n=len(h)
    disc,cm,tv=(d[k][keep] for k in ('disc','cm','tv'))
    mid=(cm[0]+cm[-1])/2
    assert gt.shape==(4,428) and n==404
    for j,participant in enumerate(FOCUS):
        phase=np.stack([np.load(WORK/f'first{j}_{k}.npy') for k in range(3)])
        y=np.vstack((gt[j],h.sum(1)))
        assert ((phase.sum(2)==y)|(y==3)).all()
        other=np.delete(gt,j,axis=0)
        rng=np.random.default_rng(715386+j)
        a=np.arange(n)
        s=rng.integers(0,2,n)
        common,reverse=h[a,s],h[a,1-s]
        order=rng.random((n,n))
        np.fill_diagonal(order,2.)
        index=order.argsort(1)[:,:4]
        assert (index!=a[:,None]).all()
        donor=h[index,rng.integers(0,2,index.shape)]
        cases={'shared':common,'unrelated':donor[:,3]}
        for t,name in [(1/3,'third'),(.5,'half'),(2/3,'two_thirds')]:
            cases[name]=np.where(cm<cm[0]+t*(cm[-1]-cm[0]),common,reverse)
        observed=infer(other)
        source={'observed':observed[None]}
        for kind,template in cases.items():
            companions=template[:,None,:]+donor[:,:3]
            prediction=infer(np.where(other[None]==3,3,companions))
            assert ((prediction==-1)|(prediction==template)).all()
            source[kind]=prediction
        for kind,req in source.items():
            sl=slice(0,1) if kind=='observed' else slice(1,None)
            target=y[sl]
            seen=(req>=0)&(target<3)
            bad=seen&(target==2*(1-req))
            het=seen&(target==1)
            sel=het&disc
            test=het&~disc
            masks=(sel,test,test&(cm<mid),test&(cm>=mid))
            n0,n1,left,right=[z.sum(1) for z in masks]
            supported=(n0>=10)&(n1>=20)&(left>=5)&(right>=5)
            compatible=(bad.sum(1)*100<=seen.sum(1))&((bad&tv).sum(1)<=1)
            matches=(phase[:,sl,0,:]==req)
            # At a heterozygous site the other haplotype necessarily has the opposite state.
            choose=((matches&sel).sum(2)*2<n0)
            agree=matches^choose[:,:,None]
            counts=[(agree&v).sum(2) for v in masks[1:]]
            full,first,last=counts
            ok=(full*100>=95*n1)&(10*first>=9*left)&(10*last>=9*right)
            for i in range(len(target)):
                row=dict(index=participant,kind=kind,trial=i,typed=seen[i].sum(),bad=bad[i].sum(),
                         tv_bad=(bad[i]&tv).sum(),discovery=n0[i],held=n1[i],left=left[i],right=right[i])
                for k in range(3):
                    row[f'hit{k}']=full[k,i]
                    row[f'left{k}']=first[k,i]
                    row[f'right{k}']=last[k,i]
                yield dict(**row,adequate=supported[i],compatible=compatible[i],passes=bool(
                      supported[i] and compatible[i] and ok[:,i].all()))

def calibration(rows):
    for j in FOCUS:
        selected=[r for r in rows if int(r['index'])==j]
        for kind in ['observed','shared','third','half','two_thirds','unrelated']:
            z=[r for r in selected if r['kind']==kind]
            rate=np.mean([r['passes']=='True' for r in z])
            v=np.array([[int(r[f'hit{k}'])/max(1,int(r['held'])) for k in range(3)] for r in z])
            yield dict(index=j,kind=kind,n=len(z),adequate=sum(r['adequate']=='True' for r in z),
                       passes=sum(r['passes']=='True' for r in z),rate=rate,
                       median_min=np.median(v.min(1)),median_max=np.median(v.max(1)),
                       meets_target='NA' if kind=='observed' else rate>=.80 if kind=='shared' else rate<=.05)

def run():
    d=load()
    e=resume()
    save('pilot',pilot(e,d))
    save('scores',scores(d))
    save('recovery',calibration(table('scores')))
    e.close()
    print(table('pilot'))
    for r in table('recovery'):
        print(r['index'],r['kind'],r['passes'],r['n'])

if __name__=='__main__':
    run()
