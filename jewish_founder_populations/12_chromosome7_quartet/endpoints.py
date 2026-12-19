"""Reconstruct the exact detector before its length filter for the six focal pairs."""
from quartet import *

def runs(x,y,cm,p):
    q=1-p
    lr=np.ones(len(x))
    u=(x<3)&(y<3)
    for s,v in [(0,1/q),(1,.5/q),(2,np.where(x==1,.25/(p*q),0)),(3,.5/p),(4,1/p)]:
        m=u&(x+y==s)
        lr[m]=.008+.992*v[m]
    gap=np.maximum(1.e-5,np.diff(cm))
    a=np.clip(1-np.exp(-.004*gap),1.e-12,.49)
    b=np.clip(1-np.exp(-.08*gap),1.e-12,.49)
    f=np.empty(len(x))
    f[0]=.015/.985*lr[0]
    for j in range(len(gap)):
        f[j+1]=lr[j+1]*(f[j]*(1-b[j])+a[j])/(f[j]*b[j]+1-a[j])
    v=1.
    for j in range(len(x)-1,-1,-1):
        f[j]*=v
        if j:
            w=v*lr[j]
            v=((1-b[j-1])*w+b[j-1])/(a[j-1]*w+1-a[j-1])
    change=np.flatnonzero(np.diff(np.r_[False,f>=4,False])).reshape(-1,2)
    return [(l,r-1) for l,r in change]

def run():
    e=resume()
    ch,bp,cm,x,key,tv,g,main=arrays(e)
    sel=ch==7
    boundary=np.searchsorted(key,main[sel])
    cm,bp,x=cm[sel],bp[sel],x[:,sel]
    group=roster()
    pool=np.clip(freq(x),.01,.99)
    def regular(labels):
        a=x[[i for i in group if group[i] in labels]]
        return np.clip((np.where(a<3,a,0).sum(0)+20*pool)/((a<3).sum(0)*2+20),.01,.99)
    rows=[]
    recorded=table('segments')
    for method in ('pool','separate','archived','regularized'):
        def adj(i):
            s=group[i]
            if method=='regularized' and s in 'WF':
                s='WF'
            if method=='archived' and s in 'WE':
                s='WE'
            return regular(s)
        for i,j in itertools.combinations(FOCUS,2):
            p=pool if method=='pool' else .5*(adj(i)+adj(j))
            hits=[]
            for l,r in runs(x[i],x[j],cm,p):
                span=min(HI,bp[r])-max(LO,bp[l])
                if span<=0:
                    continue
                z=g[[i,j],boundary[l]:boundary[r]]
                n=(z<3).all(0).sum()
                bad=((z.min(0)==0)&(z.max(0)==2)).sum()
                length=round(float(cm[r]-cm[l]),3)
                passes=length>=8 and n>=75 and 100*bad<=n
                prev=[v for v in recorded if v['method']==method and int(v['i'])==i and int(v['j'])==j
                      and v['chrom']=='7' and int(v['start'])==bp[l] and int(v['end'])==bp[r]]
                assert bool(prev)==passes
                if passes:
                    assert (length,n,bad)==(float(prev[0]['cm']),int(prev[0]['typed']),int(prev[0]['bad']))
                hits.append(dict(method=method,i=i,j=j,start=bp[l],end=bp[r],left=cm[l],right=cm[r],cm=length,
                                 overlap=span+1,typed=n,bad=bad,passes=passes))
            rows.append(max(hits,key=lambda r:r['overlap']))
    save('endpoints',rows)
    print([r for r in rows if not r['passes']])
if __name__=='__main__':
    run()
