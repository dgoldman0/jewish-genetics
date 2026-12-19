"""Regenerate the entire 34-person network, including pairs within the French panel."""
from quartet import *
from matches import Search

def run():
    e=resume()
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    engine=Search(e)
    groups=roster()
    ids=sorted(groups)
    pool=np.clip(freq(x),.01,.99)
    boundary=np.searchsorted(key,main)
    def regular(labels):
        a=x[[i for i in ids if groups[i] in labels]]
        return np.clip((np.where(a<3,a,0).sum(0)+20*pool)/((a<3).sum(0)*2+20),.01,.99)
    adj={k:regular(k) for k in ('W','F','I','E','WF','WE')}
    def score(method,left,right,p):
        rows=[]
        for a,b,l,r,size in engine.calls(ch,cm,x[left],x[right],p):
            i,j=left[a],right[b]
            z=g[[i,j],boundary[l]:boundary[r]]
            n=(z<3).all(0).sum()
            bad=((z.min(0)==0)&(z.max(0)==2)).sum()
            if n>=75 and 100*bad<=n:
                u,v=sorted([i,j])
                rows.append(dict(method=method,i=u,j=v,chrom=ch[l],start=bp[l],end=bp[r],
                                 start_cm=cm[l],end_cm=cm[r],cm=size,typed=n,bad=bad))
        return rows
    rows=[]
    for k,i in enumerate(ids[:-1]):
        right=ids[k+1:]
        rows.extend(score('pool',[i],right,pool))
        for b in ('WF','E','I'):
            B=[j for j in right if groups[j] in b]
            if B:
                a='WF' if groups[i] in 'WF' else groups[i]
                rows.extend(score('regularized',[i],B,(adj[a]+adj[b])/2))
    for i,j in itertools.combinations(FOCUS,2):
        for model in ('separate','archived'):
            def choose(k):
                a=groups[k]
                return adj['WE' if model=='archived' and a in 'WE' else a]
            rows.extend(r for r in score(model,[i],[j],(choose(i)+choose(j))/2) if r['chrom']==7)
    old=[]
    for r in table('edges',NINE):
        i,j=sorted([int(r['i']),int(r['j'])])
        if i in groups and j in groups:
            old.append((i,j,int(r['chrom']),int(r['start_bp']),int(r['end_bp']),
                        float(r['cm']),int(r['unused']),int(r['opposite'])))
    now=[tuple(r[k] for k in ('i','j','chrom','start','end','cm','typed','bad')) for r in rows
         if r['method']=='pool' and {groups[r['i']],groups[r['j']]}!={'F'}]
    assert sorted(old)==sorted(now)
    save('segments',rows)
    e.close()
    print('Archived calls reproduced',len(now),'all rows',len(rows))
if __name__=='__main__':
    run()
