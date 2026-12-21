"""Phase, genotype compatibility, transmission and reserved direct calls at the archived bounds."""
import sys
from itertools import product,combinations
import numpy as np
from stage import S,M,D,W,G,REF,WORK,check,read,save

TRIPLE = S,W,G
LABELS = ('boy','woman','man')
PAIRS = tuple(combinations(TRIPLE,2))
BITS = tuple(product((0,1),repeat=3))


def bounds():
    segments = read(REF/'segments')
    def segment(a,b,c):
        r, = [x for x in segments if {x['iid1'],x['iid2']}=={a,b} and int(x['ch'])==c]
        return tuple(int(r[k]) for k in ('start_bp','end_bp'))+tuple(float(r[k]) for k in ('start_cm','end_cm'))
    a,b,t = segment(S,W,5),segment(W,G,5),segment(S,G,22)
    check(b[0]<a[0]<b[1]<a[1] and b[2]<a[2]<b[3]<a[3],'intersection')
    return dict(boy_woman=a,man_woman=b,overlap=(a[0],b[1],a[2],b[3]),
                left=(b[0],a[0]-1,b[2],a[2]),right=(b[1]+1,a[1],b[3],a[3]),old_1089=t)


def direct(prep,out):
    with np.load(prep/'data.npz',allow_pickle=False) as z:
        ids = z['ids'].tolist()
        calls = {p:z['calls'][ids.index(p)] for p in (*TRIPLE,M)}
        part,tv,ch,bp = (z[k] for k in ('part','tv','ch','bp'))
    rows = []
    for x,y in (*PAIRS,(M,W),(M,G)):
        for i,tag in enumerate(('check','audit'),1):
            idx = (part==i)&(calls[x]<3)&(calls[y]<3)
            diff = calls[x]!=calls[y]
            def counts(mask):
                return [int(np.count_nonzero(a)) for a in (mask,mask&tv,mask&diff,mask&tv&diff)]
            total = counts(idx)
            for region,(lo,hi,_,_) in bounds().items():
                if region=='old_1089' and (x,y) not in ((S,G),(M,G)):
                    continue
                c = 22 if region=='old_1089' else 5
                inside = counts(idx&(ch==c)&(bp>=lo)&(bp<=hi))
                outside = [a-b for a,b in zip(total,inside)]
                n,t,m,d = inside
                u,v,b,e = outside
                result = 'sparse' if n<30 or t<6 or u<300 or v<60 or min(b,e)==0 else (
                    'pass' if 100*m*u<90*b*n and d*v<e*t else 'fail')
                row = dict(a=x,b=y,region=region,partition=tag,result=result)
                for prefix,data in [('in',inside),('out',outside)]:
                    row.update({prefix+'_'+k:z for k,z in zip(('n','tv','diff','diff_tv'),data)})
                if (region=='old_1089' or region=='boy_woman' and x in (M,S) and y==W):
                    name = 'old_365' if y==W else region
                    old, = [r for r in read(REF/'earlier') if (r['source'],r['against'],r['id'],r['partition'])==
                            (name,x,y,tag)]
                    check(result==old['result'] and all(float(old[k])==v for k,v in row.items()
                          if k.startswith(('in_','out_'))),'archived direct replay')
                rows.append(row)
    save(out/'direct.tsv',rows)


def fixed(hap,idx,abc):
    a,b,c = [hap[p][idx] for p in abc]
    # Each row reports mismatching positions, counting a site once across the trio.
    diffs = {}
    for i,j,k in BITS:
        error = (a[:,i]!=b[:,j])|(b[:,j]!=c[:,k])
        diffs[f'copy_{i}{j}{k}'] = int(error.sum())
    separate = min(int(((a[:,i]!=b[:,j])|(b[:,1-j]!=c[:,k])).sum()) for i,j,k in BITS)
    return dict(same_min=min(diffs.values()),separate_min=separate,**diffs)


def analyze(prep,out):
    out.mkdir()
    direct(prep,out)
    with np.load(prep/'family.npz',allow_pickle=False) as z:
        ids = z['ids'].tolist()
        dose,prob,hap,obs = [dict(zip(ids,z[k],strict=True)) for k in ('dose','prob','hap','obs')]
        bp,cm,tv,keep,girl = [z[k] for k in ('bp','cm','tv','keep','girl')]
    spans = bounds()
    save(out/'intervals.tsv',(dict(region=k,chrom=22 if k=='old_1089' else 5,start_bp=a,end_bp=b,
                                   left_cm=m,right_cm=n,cm=round(n-m,4)) for k,(a,b,m,n) in spans.items()))
    pairs,triples,compares,votes,coverage,blocks = [],[],[],[],[],[]
    for floor in (.99,.999):
        ok = {p:keep&(prob[p]>=floor) for p in ids}
        for p in ids:
            check(np.isin(hap[p][ok[p]],(0,1)).all(),'phase codes')
            mismatch = (dose[p]!=hap[p].sum(axis=1))
            coverage.append(dict(id=p,gp=floor,positions=int(ok[p].sum()),gt_conflicts=int((ok[p]&mismatch).sum())))
            ok[p] &= ~mismatch
        def conflicts(idx,ids3):
            x = np.stack([dose[p][idx] for p in ids3])
            return (x.max(axis=0)-x.min(axis=0))==2
        for region,(a,b,left,right) in spans.items():
            if region=='old_1089':
                continue
            window = (bp>=a)&(bp<=b)
            for tag,subset in [('all',True),('tv',tv)]:
                mask = window&subset
                common = mask&ok[S]&ok[W]&ok[G]
                key = dict(region=region,gp=floor,markers=tag)
                bad = conflicts(common,TRIPLE)
                triple = dict(**key,sites=int(common.sum()),opposed=int(bad.sum()),**fixed(hap,common,TRIPLE))
                triples.append(triple)
                if region=='overlap':
                    print(key,triple['sites'],triple['opposed'],triple['same_min'],triple['separate_min'])
                    if tag=='all':
                        # Longest stretches without an opposing homozygote on the unphased grid.
                        pos = np.flatnonzero(common)
                        runs = np.split(pos[~bad],np.cumsum(~bad)[bad])
                        for seq in runs:
                            if len(seq):
                                blocks.append(dict(gp=floor,first=int(bp[seq[0]]),last=int(bp[seq[-1]]),
                                                   first_cm=round(float(cm[seq[0]]),6),last_cm=round(float(cm[seq[-1]]),6),
                                                   sites=len(seq),tv=int(tv[seq].sum())))
                    for peer in sorted(set(ids)-{S,M,W,G}):
                        idx = common&ok[peer]
                        r = dict(**key,peer=peer,sites=int(idx.sum()))
                        for label,p in [('man',G),('peer',peer)]:
                            trio = (S,W,p)
                            r[label+'_opposed'] = int(conflicts(idx,trio).sum())
                            r[label+'_phase'] = fixed(hap,idx,trio)['same_min']
                            r[label+'_boy_opposed'] = int(conflicts(idx,(S,p)).sum())
                        compares.append(r)
                for x,y in PAIRS:
                    idx = mask&ok[x]&ok[y]
                    clash = idx&(np.abs(dose[x]-dose[y])==2)
                    one = (obs[x]==dose[x])&(obs[x]<3)
                    two = (obs[y]==dose[y])&(obs[y]<3)
                    scores = {f'fixed_{i}{j}':int((hap[x][idx,i]!=hap[y][idx,j]).sum()) for i,j in product((0,1),repeat=2)}
                    pairs.append(dict(**key,a=x,b=y,sites=int(idx.sum()),opposed=int(clash.sum()),
                                      common_opposed=int((clash&common).sum()),direct_both=int((clash&one&two).sum()),
                                      direct_one=int((clash&(one|two)).sum()),direct_contradiction=int((clash&
                                      (((obs[x]<3)&~one)|((obs[y]<3)&~two))).sum()),best=min(scores.values()),**scores))
                # For the boy a homozygous child can resolve the paternal allele even with a
                # heterozygous mother. For his sister only an allele absent from the mother does.
                md,sd = dose[M],dose[S]
                valid = ok[M]&ok[S]&(np.abs(md-sd)<2)&~((md==1)&(sd==1))
                mat = np.where(sd==1,md//2,sd//2)
                pat = sd-mat
                for child,use,paternal,maternal in [(S,valid,pat,mat),(D,ok[M]&(md!=1)&(girl<3)&(girl!=md),girl//2,md//2)]:
                    for who in (G,W):
                        for method in ('imputed','direct'):
                            if method=='imputed':
                                target,called = dose[who],ok[who]
                            else:
                                target,called = obs[who],keep&(obs[who]<3)
                            sel = mask&use&called
                            disc = sel&(paternal!=maternal)&(target!=1)
                            votes.append(dict(**key,child=child,target=who,method=method,sites=int(sel.sum()),
                                              paternal_disagreements=int((sel&(np.abs(target-2*paternal)==2)).sum()),
                                              maternal_disagreements=int((sel&(np.abs(target-2*maternal)==2)).sum()),
                                              paternal_votes=int((disc&(target==2*paternal)).sum()),
                                              maternal_votes=int((disc&(target==2*maternal)).sum())))
    for name,rows in [('phase',triples),('pairs',pairs),('controls',compares),('votes',votes),
                      ('coverage',coverage),('runs',blocks)]:
        save(out/(name+'.tsv'),rows)


if __name__=='__main__':
    analyze(*(WORK/v for v in sys.argv[1:]))
