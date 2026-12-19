"""A more recent burial contributes information beyond the two modern arrays."""
from collections import defaultdict,Counter
from pathlib import Path
import sys
import numpy as np
from common import PERIOD,WORK,save,table,require
from historical_screen import data,groups,decode,raw,fraction,metrics,fit
from history import eligible,stratum

LINK = ['seed','recent','earlier','already','n','tv','z','ztv','ratio','left_z','right_z',
        'gain','tv_gain','peers','usable','as_strong','tail','status']


def score(packed,rows,new,old,pos,f,v,mid):
    a = fraction(raw(packed,rows[new],pos))
    y = fraction(raw(packed,rows[old],pos))
    allsites = metrics(a,y,f,f,v)
    return a,y,allsites


def passes(x):
    return (x[:,0]>=100)&(x[:,1]>=20)


def trials(packed,rows,donors,target,pos,f,v,mid,obs):
    adequate = better = 0
    for k in range(0,len(donors),128):
        d = donors[k:k+128]
        _,_,c = score(packed,rows,d,np.array([target]),pos,f,v,mid)
        valid = passes(c)
        adequate += int(valid.sum())
        better += int((valid&(c[:,2]>=obs[2]-1e-9)&(c[:,3]>=obs[3]-1e-9)).sum())
    require(better>0 and better<=adequate,'Donor inclusion')
    return adequate,better


def query(cache,pilot=False):
    packed,q,tv,cm = data(cache)
    outside = (q>=.05)&(q<=.95)
    outside[np.load(WORK/'both_arrays.npy')] = False
    w = groups()
    people = eligible()
    rows = np.array([int(r['idx']) for r in people])
    by_name = {r['id']:i for i,r in enumerate(people)}
    era = np.array([PERIOD.index(r['period']) for r in people])
    source = defaultdict(list)
    for i,r in enumerate(people):
        source[stratum(r)].append(i)
    peers = {k:np.array(ix) for k,ix in source.items()}
    hits = defaultdict(list)
    for x in table('hits'):
        if x['priority']==x['balanced']=='1':
            hits[x['seed']].append(by_name[x['id']])
    totals = defaultdict(Counter)
    paths = []
    seeds = list(zip(table('seeds'),table('masks'),strict=True))
    if pilot:
        seeds = seeds[::50]
    for num,(s,r) in enumerate(seeds):
        key = s['seed']
        if key not in hits:
            continue
        require(key==r['seed'],'Seed mask')
        weak = np.flatnonzero(decode(r['weaker_mask'],len(people)))
        strong = decode(r['left_mask'],len(people))&decode(r['right_mask'],len(people))
        start,center,stop = w[s['window']]
        pos = np.flatnonzero(outside[start:stop])+start
        mid = np.searchsorted(pos,center)
        f,v,c = q[pos],tv[pos],cm[pos]
        recent,earlier = [],[]
        for j in hits[key]:
            old = weak[era[weak]>era[j]]
            recent.extend([j]*len(old))
            earlier.extend(old)
        for k in range(0,len(recent),128):
            newer,older = np.asarray(recent[k:k+128]),np.asarray(earlier[k:k+128])
            a,y,x = score(packed,rows,newer,older,pos,f,v,mid)
            valid = passes(x)
            for j,(n,o) in enumerate(zip(newer,older)):
                record = totals[s['grid'],PERIOD[era[n]],PERIOD[era[o]],int(strong[o])]
                record['tested']+=1
                if not valid[j]:
                    continue
                record['enough']+=1
                if x[j,2]<3 or x[j,3]<2:
                    continue
                record['scores']+=1
                half = [metrics(a[j,sl],y[j,sl],f[sl],f[sl],v[sl])[2] for sl in
                        (slice(None,mid),slice(mid,None))]
                if min(half)<=0:
                    continue
                record['halves']+=1
                gain,tg,_,_ = fit(a[j],y[j],f,v,c,mid)
                if min(gain,tg)<=0:
                    continue
                record['paths']+=1
                pool = peers[stratum(people[n])]
                count,better = trials(packed,rows,pool,o,pos,f,v,mid,x[j])
                good = count>=5
                record['controlled']+=int(good)
                vals = [key,people[n]['id'],people[o]['id'],int(strong[o]),int(x[j,0]),int(x[j,1]),
                        *[round(float(h),8) for h in (*x[j,2:5],*half,gain,tg)],len(pool),
                        count,better,round(better/count,8) if good else 'NA','compared' if good else 'few_peers']
                paths.append(dict(zip(LINK,vals,strict=True)))
        if (num+1)%1000==0:
            print('Starts',num+1,'paths',len(paths),flush=True)
    print(sum(r['tested'] for r in totals.values()),'opportunities',len(paths),'paths',flush=True)
    if not pilot:
        save('paths',paths,LINK)
        results = []
        for tag in ('AA','AB','BB'):
            for i,old in enumerate(PERIOD):
                for new in PERIOD[:i]:
                    for reuse in (0,1):
                        g = totals[tag,new,old,reuse]
                        results.append(dict(grid=tag,recent=new,earlier=old,already=reuse,
                              **{k:g[k] for k in ('tested','enough','scores','halves','paths','controlled')}))
        save('links',results)


if __name__=='__main__':
    query(Path(sys.argv[-1]),'--pilot' in sys.argv)
