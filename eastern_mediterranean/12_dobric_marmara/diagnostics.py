"""Additional prespecified summaries of genotype conflicts and reference-copy compatibility."""
from itertools import combinations,combinations_with_replacement
import numpy as np
from registry import WORK,OUT,PEOPLE,BAM,rows,save,check,source
from sites import INTERVALS,QUARTERS,LO,HI,at
from model import fmt

BASES = "ACGT"
BOUNDS = {**INTERVALS,**QUARTERS}
GT = np.array(list(combinations_with_replacement(range(4),2)))
CHANNEL = np.full((4,4),.01/3)
np.fill_diagonal(CHANNEL,.99)
LOGPROB = np.log(CHANNEL[GT].mean(1))
MASK = (1<<GT[:,0])|(1<<GT[:,1])


def infer(mat):
    gt = np.zeros(len(mat),"u1")
    ix = np.flatnonzero((mat.sum(1)>=6)&((mat>0).sum(1)<=2))
    log_l = mat[ix]@LOGPROB.T
    best = log_l.argmax(1)
    log_l.sort(axis=1)
    confident = log_l[:,-1]-log_l[:,-2]>=np.log(20)
    gt[ix[confident]] = MASK[best[confident]]
    return gt


def survey(g,dest):
    lo,hi = np.ceil(np.interp([LO,HI],g.cm,g.bp)).astype(int)
    pos = np.unique(np.concatenate([x[np.searchsorted(x,lo):np.searchsorted(x,hi)]
                                    for x,_ in g.data.values()]))
    cm = np.interp(pos,g.bp,g.cm)
    raw = np.array([at(pos,g.data[k]) for k in PEOPLE])
    counts,conflicts = [],[]
    panel,grid = np.isin(pos,g.panel),np.isin(pos,g.grid)
    check(any(r["bp"]=="30356647" and r["arm"]=="primary" for r in source("conflicts")),"Earlier conflict")
    for j,arm in enumerate(("primary","strict")):
        mat = raw[:,:,j]
        n = mat.sum(2)
        gt = np.array([infer(m) for m in mat])
        tri = (gt>0).all(0)
        same = (n>=6)&(mat.max(2)==n)
        letters = mat.argmax(2)
        observed = (mat.sum(0)>0).sum(1)
        incompatible = tri&(observed<=2)&(np.bitwise_and.reduce(gt)==0)
        subset = incompatible.copy()
        for a,b in combinations(range(3),2):
            subset |= same[a]&same[b]&(letters[a]!=letters[b])
        for i in np.flatnonzero(subset):
            item = dict(arm=arm,bp=pos[i],cm=fmt(cm[i]),panel=int(panel[i]),grid=int(grid[i]),
                        incompatible=int(incompatible[i]))
            for who,k in enumerate(PEOPLE):
                item[k+"_ACGT"] = ",".join(str(v) for v in mat[who,i])
                item[k+"_genotype"] = "".join(BASES[v] for v in range(4) if gt[who,i]&(1<<v)) or "NA"
            conflicts.append(item)
        for key,(lo,hi) in BOUNDS.items():
            within = (cm>=lo)&(cm<hi)
            for k,ids in (("Marmara",[0,1]),("woman",[0,2]),("infant",[1,2]),("trio",[0,1,2])):
                depth = within&(n[ids]>=6).all(0)
                unanimous = same[ids].all(0)&depth
                different = unanimous&(np.ptp(letters[ids],axis=0)>0)
                number = (mat[ids].sum(0)>0).sum(1)
                called = within&(gt[ids]>0).all(0)&(number<=2)
                varying = called&(number==2)
                union = np.bitwise_or.reduce(gt[ids])
                polymorphic = called&((union&(union-1))>0)
                bad = called&(np.bitwise_and.reduce(gt[ids])==0)
                check(np.all(~polymorphic|varying) and np.all(~bad|polymorphic),"Variable calls")
                counts.append(dict(arm=arm,region=key,comparison=k,depth6=int(depth.sum()),
                            unanimous=int(unanimous.sum()),opposing=int(different.sum()),
                            called=int(called.sum()),two_bases=int(varying.sum()),
                            variable=int(polymorphic.sum()),incompatible=int(bad.sum())))
    save(dest/"calls.tsv",counts)
    save(dest/"conflicts.tsv",conflicts)


def recurrence(h,dest):
    results = []
    for j,arm in enumerate(("primary","strict")):
        pred = h.sure[j]
        ok = (pred>=0)&(h.imp<3)
        if j:
            ok &= h.tight
        for name,(lo,hi) in BOUNDS.items():
            use = ok&(h.cm>=lo)&(h.cm<hi)
            a,b = (h.phase[0][:,use]!=pred[use]).sum(1)
            errors = (h.haps[:,use]!=pred[use]).sum(1)
            results.append(dict(arm=arm,region=name,sites=int(use.sum()),tv=int((use&h.tv).sum()),
                            errors1=a,errors2=b,references=len(errors),perfect=int((errors==0).sum()),
                            as_good=int((errors<=min(a,b)).sum()),best=errors.min(),
                            median=fmt(np.median(errors)),worst=errors.max()))
    save(dest/"reference.tsv",results)


def trace():
    """Run once with the verified alignment. The numerical replay uses only count arrays."""
    import pysam
    conflicts = rows(OUT/"conflicts.tsv")
    observations = []
    with pysam.AlignmentFile(str(WORK/BAM),"rb") as bam:
        for v in conflicts:
            p = int(v["bp"])-1
            strict = v["arm"]=="strict"
            endpoints,lanes,seq = set(),set(),[]
            directions = 0
            for r in bam.fetch("18",p,p+1):
                if r.flag&(4|256|512|1024|2048) or not 30<=r.mapping_quality<255:
                    continue
                if strict and (r.mapping_quality<35 or any(op not in (0,7,8) for op,_ in r.cigartuples)):
                    continue
                q = next((q for q,t in r.get_aligned_pairs(matches_only=True) if t==p),None)
                if q is None or min(q,r.query_length-1-q)<(10 if strict else 5):
                    continue
                if not (35 if strict else 30)<=r.query_qualities[q]<255 or r.query_sequence[q] not in BASES:
                    continue
                seq.append(r.query_sequence[q])
                directions += r.is_reverse
                endpoints.add((r.reference_start,r.reference_end))
                lanes.add(r.get_tag("RG"))
            check(v["I26709_ACGT"]==",".join(str(seq.count(a)) for a in BASES),"Dobrić trace")
            observations.append(dict(arm=v["arm"],bp=p+1,reads=len(seq),reverse=directions,
                                     forward=len(seq)-directions,lanes=len(lanes),endpoints=len(endpoints)))
    save(OUT/"molecules.tsv",observations)


if __name__=="__main__":
    trace()
