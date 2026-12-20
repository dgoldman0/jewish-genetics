"""Compare raw differences off both grids, standardizing to each interval and excluding the control itself."""
import numpy as np
from registry import check, save, PEOPLE
from sites import INTERVALS,QUARTERS
from differences import rates, totals, compare, controls, fmt

ARMS = ("primary","strict","separate")
PAIRS = [("woman",2,0),("infant",2,1),("Marmara",0,1)]


def align(g,i,j):
    px,x = g.data[PEOPLE[i]]
    py,y = g.data[PEOPLE[j]]
    common,a,b = np.intersect1d(px,py,assume_unique=True,return_indices=True)
    excluded = np.union1d(g.panel,g.grid)
    keep = (common>=g.bp[0])&(common<=g.bp[-1])&~np.isin(common,excluded)
    bp = common[keep]
    cm = np.interp(bp,g.bp,g.cm)
    k = np.searchsorted(excluded,bp)
    check((k>0).all() and (k<len(excluded)).all(),"Interior coverage")
    dist = np.minimum(excluded[k]-bp,bp-excluded[k-1])
    check(dist.min()>0 and (np.diff(cm)>=0).all(),"Panel exclusion")
    return bp,cm,dist,x[a[keep]],y[b[keep]]


def measure(g,dest):
    results,windows,pools,conflicts,quarters = [],[],[],[],[]
    for label,i,j in PAIRS:
        pos,cm,dist,x,y = align(g,i,j)
        for arm_id,arm in enumerate(ARMS):
            a,b = x[:,arm_id],y[:,arm_id]
            n,m = a.sum(1),b.sum(1)
            usable = (n>=2)&(m>=2)
            z = cm[usable]
            profile = rates(a[usable],b[usable],dist[usable])
            ext = (z<38.5)|(z>=70.)
            background = totals(profile,ext)
            def span(lo,hi):
                return slice(*np.searchsorted(z,[lo,hi]))
            def record(lo,hi,name,control=False):
                focal = totals(profile,span(lo,hi))
                other = background-focal if control else background
                # The earlier helper labels its two within-individual columns by their original roles.
                rows = []
                for v in compare(focal,other,dict(pair=label,arm=arm,region=name,lo=lo,hi=hi)):
                    rows.append({k.replace("woman","first").replace("infant","second"):w for k,w in v.items()})
                return rows
            pools.append(dict(pair=label,first=PEOPLE[i],second=PEOPLE[j],arm=arm,joint=len(pos),
                              depth_two=len(z),exterior=int(ext.sum())))
            # Count contrary unanimous bases in the fixed interval. Single observations cannot establish them.
            low,high = np.searchsorted(cm,[51.25,54.25])
            sl = slice(low,high)
            opp = ((n[sl]>=6)&(m[sl]>=6)&(a[sl].max(1)==n[sl])&(b[sl].max(1)==m[sl])&
                   (a[sl].argmax(1)!=b[sl].argmax(1)))
            for t in np.flatnonzero(opp)+low:
                ca,cb = int(a[t].argmax()),int(b[t].argmax())
                conflicts.append(dict(pair=label,arm=arm,bp=pos[t],cm=fmt(cm[t]),first="ACGT"[ca],
                                      second="ACGT"[cb],depth1=n[t],depth2=m[t],tv=int(ca%2!=cb%2)))
            for region,(lo,hi) in QUARTERS.items():
                quarters.extend(record(lo,hi,region))
            for region,(lo,hi) in INTERVALS.items():
                focal = record(lo,hi,region)
                group = []
                for left,right in controls(lo,hi,(g.cm[0],g.cm[-1])):
                    group.extend(record(left,right,region,True))
                windows.extend(group)
                for v in focal:
                    eligible = [w for w in group if w["kind"]==v["kind"] and w["matched"]>=1000]
                    as_close = sum(float(w["delta"])<=float(v["delta"]) for w in eligible)
                    num = len(eligible)
                    results.append(dict(**v,controls=num,as_close=as_close,
                                        rank_fraction=fmt((1+as_close)/(1+num))))
        print("Off-grid",label,len(pos),"joint sites",flush=True)
        del x,y
    save(dest/"contrary.tsv",conflicts,["pair","arm","bp","cm","first","second","depth1","depth2","tv"])
    save(dest/"pairs.tsv",results)
    save(dest/"controls.tsv",windows)
    save(dest/"coverage.tsv",pools)
    save(dest/"quarters.tsv",quarters)
