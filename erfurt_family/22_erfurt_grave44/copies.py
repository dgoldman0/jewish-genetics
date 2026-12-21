"""Compare the woman's copy assignments with the two known parent–child pairs."""
import sys
import numpy as np
from stage import HERE,WORK,S,M,G,H,W,save,digest,check
from interval import bounds


def run(prep,out):
    out.mkdir()
    check(digest(HERE/'HISTORIES.md')=='512299ab349c921226b9fbee0e86a6791dfd5da651c2fee70f135791cb62eee8',
          'diagnostic')
    with np.load(prep/'family.npz',allow_pickle=False) as z:
        ids = z['ids'].tolist()
        dose,prob,hap,obs = [dict(zip(ids,z[k],strict=True)) for k in ('dose','prob','hap','obs')]
        bp,tv,keep = (z[k] for k in ('bp','tv','keep'))
    a,b,_,_ = bounds()['overlap']
    rows = []
    for floor in (.99,.999):
        ok = {p:keep&(prob[p]>=floor)&(dose[p]==hap[p].sum(axis=1)) for p in ids}
        for tag,subset in [('all',True),('tv',tv)]:
            for parent,child,other in [(W,S,G),(M,S,None),(H,'I13869.AG',None)]:
                joint = (bp>=a)&(bp<=b)&ok[parent]&ok[child]&subset
                if other:
                    joint &= ok[other]
                clash = joint&(abs(dose[child]-dose[parent])==2)
                informative = joint&(dose[child]!=1)&(dose[parent]==1)
                if other:
                    conflict = joint&(abs(dose[child]-dose[other])==2)
                    check((dose[parent][conflict]==1).all(),'opposing alleles')
                    informative &= conflict
                chosen = hap[parent][informative,0]!=dose[child][informative]//2
                best = min(int((hap[child][joint,i]!=hap[parent][joint,j]).sum())
                           for i in (0,1) for j in (0,1))
                rows.append(dict(gp=floor,markers=tag,target=parent,query=child,opposite=other or 'NA',
                                 sites=int(joint.sum()),opposed=int(clash.sum()),min_fixed=best,
                                 informative=len(chosen),copy0=int((~chosen).sum()),copy1=int(chosen.sum()),
                                 changes=int(np.count_nonzero(np.diff(chosen))),
                                 direct_agrees_query=int((informative&(obs[parent]==dose[child])).sum()),
                                 direct_other_allele=int((informative&(obs[parent]<3)&(obs[parent]!=dose[child])).sum()),
                                 direct_missing=int((informative&(obs[parent]==3)).sum())))
    save(out/'copy_checks.tsv',rows)


if __name__=='__main__':
    run(*(WORK/v for v in sys.argv[1:]))
