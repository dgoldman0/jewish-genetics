"""Predict one participant's alleles from the other three and audit the second array."""
from quartet import *

def infer(x):
    fixed=(x<3).all(axis=-2)
    zero=(x==0).any(axis=-2)
    two=(x==2).any(axis=-2)
    return np.where(fixed&(zero!=two),two.astype('i1'),-1)

def stats(required,gt,disc,check,tv):
    use=(required>=0)&(gt<3)
    bad=use&(gt==2*(1-required))
    return dict(forced=(required>=0).sum(),tested=use.sum(),bad=bad.sum(),tv=(use&tv).sum(),
                tv_bad=(bad&tv).sum(),outside=(use&~disc).sum(),outside_bad=(bad&~disc).sum(),
                new=(use&~(disc|check)).sum(),new_bad=(bad&~(disc|check)).sum(),
                informative=(use&(gt==1)).sum())

def signal(d):
    bp,cm,gt=(d[k] for k in ('bp','cm','gt'))
    sel=core(bp)
    flanks=[]
    for ids in list(itertools.combinations(range(4),2))+[tuple(range(4))]:
        x=gt[list(ids)]
        bad=(x<3).all(0)&(x==0).any(0)&(x==2).any(0)
        assert not bad[sel].any()
        for side in ('left','right'):
            left=side=='left'
            i=np.flatnonzero(bad&((bp<LO) if left else (bp>HI)))[-1 if left else 0]
            gap=abs(cm[i]-cm[sel][0 if left else -1])
            flanks.append(dict(indices=textids(FOCUS[u] for u in ids),side=side,bp=bp[i],cm=cm[i],
                               gap=gap,markers=np.count_nonzero((bp>bp[i])&(bp<LO) if left else (bp<bp[i])&(bp>HI))))
    disc,check,tv=(d[k][sel] for k in ('disc','check','tv'))
    rows=[]
    for j,k in enumerate(FOCUS):
        other=infer(np.delete(gt[:,sel],j,axis=0))
        rows.append(dict(index=k,**stats(other,gt[j,sel],disc,check,tv)))
    with np.load(PREV/'work/r16.npz') as record:
        x=dict(record)
    q,=[r for r in table('extensions',PREV) if int(r['n'])==4]
    cand=list(map(int,q['members'].split(',')))
    shared=core(x['bp'])&(x['bg']<3).any(0)
    assert np.array_equal(x['bp'][core(x['bp'])],bp[sel])
    req=infer(x['gt'][x['book'][list(FOCUS)]][:,shared])
    others=[]
    for i in cand:
        others.append(dict(index=i,**stats(req,x['bg'][i,shared],x['search'][shared],
                                            x['check'][shared],x['tv'][shared])))
    sub=[]
    for count in range(2,len(cand)+1):
        for people in itertools.combinations(cand,count):
            y=x['extra'][list(people)]
            use=core(x['extra_pos'])&(y<3).all(0)
            bad=use&(y==0).any(0)&(y==2).any(0)
            tv=x['extra_tv']
            n,b,t,v=use.sum(),bad.sum(),(use&tv).sum(),(bad&tv).sum()
            sub.append(dict(indices=textids(people),size=count,typed=n,bad=b,tv=t,tv_bad=v,
                       conflicts=textids(x['extra_pos'][bad]) or 'none',passes=n>=50 and t>=10 and b*100<=n and v<=1))
    return dict(flanks=flanks,predicted=rows,bray=others,subsets=sub)

if __name__=='__main__':
    for name,records in signal(load()).items():
        save(name,records)
