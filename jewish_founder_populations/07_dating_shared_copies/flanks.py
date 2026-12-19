"""Locate the nearest incompatible positions around the three-way intersections."""
import numpy as np
from study import WORK,CASES,PAIRS,load,resume,LAB

def scan(c,d,anc,prob):
    mask=d['valid']
    bp,cm=d['bp'],d['cm']
    g=np.vstack((d['modern'],anc.sum(0)))
    for cut in (.90,.99):
        called=g<3
        called[2]=(prob>=cut)&(anc>=0).all(0)
        for tv in (False,True):
            take=d['trans'] if tv else np.ones(len(bp),bool)
            conflicts=np.stack([take&called[i]&called[j]&(abs(g[i]-g[j])==2) for i,j in PAIRS])
            hits=conflicts.any(axis=0)
            core=hits&mask
            prev=np.flatnonzero(hits&(bp<bp[mask].min()))
            after=np.flatnonzero(hits&(bp>bp[mask].max()))
            left=prev[-1] if len(prev) else 0
            right=after[0] if len(after) else len(bp)-1
            def label(i):
                return ','.join(k for k,x in zip(('IA','IE','AE'),conflicts[:,i]) if x) or 'censored'
            width=cm[right]-cm[left]
            yield dict(chrom=c,gp=cut,grid='tv' if tv else 'all',inside_conflicts=core.sum(),
                       left_bp=bp[left],left_cm=cm[left],left_pair=label(left),right_bp=bp[right],right_cm=cm[right],
                       right_pair=label(right),width_cm=width,bounded=bool(len(prev)*len(after)),
                       excludes_8cm=bool(core.any() or (len(prev) and len(after) and width<=8)))

def run():
    e=resume()
    rows=[]
    for c in CASES:
        with np.load(e.bind(WORK/f'chr{c}.npz',LAB+', GLIMPSE2')) as z:
            rows.extend(scan(c,load(c),z['gt'],z['gp']))
    e.save('flanks',rows)
    e.close()
    for r in rows:
        print(*r.values())

if __name__=='__main__':
    run()
