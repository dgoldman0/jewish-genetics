"""Describe the separate influence of the two cross-group chromosome 4 extremes."""
from collections import Counter
import numpy as np
from background import (OLD,WORK,OUT,EDGES,GROUPS,HIST,TARGET,BLOCKS,read,dump,observed)

TESTS={'omit_IA':(True,False),'omit_IE':(False,True),'omit_both':(True,True),
       'restore_IA':(False,True),'restore_IE':(True,False)}

def rows(method='pool'):
    return [r for r in read(OLD/'outputs/segments.tsv') if r['method']==method and r['passes']=='True'
            and r['group'] in ('IA','IE')]

def clusters(records):
    n=0
    end=-1
    for l,r in sorted((int(r['start_bp']),int(r['end_bp'])) for r in records):
        n+=l>end
        end=max(end,r)
    return n

def chromosomes():
    for method in ('pool','regularized'):
        records=rows(method)
        for group in ('IA','IE'):
            for c in range(1,23):
                z=[r for r in records if r['group']==group and int(r['chrom'])==c]
                yield dict(method=method,group=group,chrom=c,n=len(z),intervals=clusters(z),
                           left=len({r['left'] for r in z}),right=len({r['right'] for r in z}),
                           long=sum(float(r['cm'])>=20 for r in z),
                           longest=max((float(r['cm']) for r in z),default=0),
                           tv=sum(int(r['tv']) for r in z),adv=sum(float(r['tv_adv']) for r in z))

def changed(name):
    remove=TESTS[name]
    result=[]
    for i,g in enumerate(('IA','IE')):
        z=[r for r in rows() if r['group']==g and not (remove[i] and r['chrom']=='4'
             and (name.startswith('restore') or float(r['cm'])>=20))]
        p=Counter((k,r[k]) for r in z for k in ('left','right'))
        result.append([*np.histogram([float(r['cm']) for r in z],bins=[*EDGES,np.inf])[0],
                       len({(r['left'],r['right']) for r in z}),len(p),max(p.values())])
    return np.array(result)

def run():
    from predict import score
    dump(OUT/'chromosomes.tsv',chromosomes())
    tr,te=[dict(np.load(WORK/(k+'.npz'))) for k in ('train','test')]
    fits=[]
    for name,removed in TESTS.items():
        def sim(x):
            if name.startswith('omit'):
                return x['all']
            return np.stack([x['main' if rm else 'all'][:,i] for i,rm in enumerate(removed)],axis=1)
        results=score(name,sim(tr),sim(te),changed(name))[0]
        fits.extend(r for r in results if not r['pooled'])
    dump(OUT/'influence.tsv',fits)
    extremes=[]
    for label,x in zip(HIST,np.split(te['all'],len(HIST))):
        u,v=x[:,:,4].T>0
        a,b=x[:,:,:5].sum(2).T
        extremes.append(dict(history=label,tests=len(x),any_IA=u.sum(),any_IE=v.sum(),both=(u&v).sum(),
                             both_and_totals=(u&v&(a>=56)&(b>=57)).sum()))
    dump(OUT/'extremes.tsv',extremes)

if __name__=='__main__':
    run()
