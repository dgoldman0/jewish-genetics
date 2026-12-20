"""Agreement with one parental transmission and a separate parent-of-origin contrast."""
from collections import defaultdict
from types import SimpleNamespace

import numpy as np
from stage import SON, MOM, SIS, GRAVE, MODES, FAMILY, require


def fmt(x):
    return f"{float(x):.8f}" if np.isfinite(x) else "NA"


def role(p):
    return "family" if p in FAMILY else "positive" if p==GRAVE else "search"


def grouped(x,mode):
    if mode in MODES[:2]:
        names = x.direct if mode=="direct" else x.imputed
        names = [p for p in names if p not in (SON,MOM) and x.meta[p]["exclude"]=="none"]
        labels = [x.meta[p]["group"] for p in names]
        a = np.arange(len(x.loc))
    else:
        a, array, names, labels = x.arrays[mode]
    groups = defaultdict(list)
    for j,key in enumerate(labels):
        groups[key].append(j)
    loc = x.loc[a]
    bounds = np.array([[int(w[k]) for k in ("left","mid","right")] for w in x.windows])
    chrom = np.searchsorted(x.ch,np.arange(1,24))
    cuts = np.unique(np.searchsorted(loc,np.r_[bounds.ravel(),chrom]))
    require(cuts[0]==0 and cuts[-1]==len(loc),"endpoints")
    for key, js in sorted(groups.items()):
        people = [names[j] for j in js]
        if mode=="direct":
            g = np.stack([x.direct[p][loc] for p in people])
        elif mode=="imputed":
            g = np.stack([x.imputed[p] for p in people])
        else:
            g = array[js]
        ref = np.array([p not in FAMILY for p in people])
        require(ref.sum()>=3,("small group",key))
        rows = g[ref]
        total = np.where(rows<3,rows,0).sum(axis=0,dtype="i4")
        called = (rows<3).sum(axis=0,dtype="i4")
        het = (rows==1).sum(axis=0,dtype="i4")
        yield SimpleNamespace(mode=mode,group=key,names=people,ref=ref,g=g,loc=loc,
            tv=x.tv[loc],mask=x.mask[loc],p=x.p[loc],alleles=x.alleles[:,a],cuts=cuts,
            win=np.searchsorted(cuts,np.searchsorted(loc,bounds)),
            chrom=np.searchsorted(cuts,np.searchsorted(loc,chrom)),total=total,called=called,
            het=het,ploidy=1 if mode=="direct" else 2)


def score(u,idx,g=None,shared=False):
    """Accumulate additive numerator, variance and counts on physical marker slices."""
    actual = u.g[idx]
    if g is None:
        g = actual
    known = (g<3)
    require(np.array_equal(known,actual<3),"implant coverage")
    subtract = u.ref[idx,None] & known
    n = u.called-subtract
    q = (u.total-actual*subtract)/(2*np.maximum(1,n))
    screen = (u.total/(2*np.maximum(1,u.called))) if shared else q
    valid = (known & u.mask & (n>=2) & (u.p>=.05) & (u.p<=.95)
             & (screen>=.05) & (screen<=.95))
    delta = np.where(valid,g*.5-q,0.)
    var = np.where(valid,screen*(1-screen)/u.ploidy,0.)

    def combine(values):
        sums = np.add.reduceat(values,u.cuts[:-1],axis=1,dtype="d")
        cum = np.zeros((len(g),len(u.cuts)))
        np.cumsum(sums,axis=1,out=cum[:,1:])
        return cum

    # [marker set, statistic, person, endpoint] for counts and both parental scores
    totals = []
    for y in (valid,delta*(u.alleles[0]-u.p),var*(u.alleles[0]-u.p)**2,
              delta*(u.alleles[1]-u.p),var*(u.alleles[1]-u.p)**2):
        totals.append([combine(y),combine(y*u.tv)])
    acc = np.asarray(totals).transpose(1,0,2,3)
    a,b,c = u.win.T
    halves = np.stack([acc[...,b]-acc[...,a],acc[...,c]-acc[...,b]],axis=0)
    chrom = np.diff(acc[...,u.chrom],axis=-1)
    return halves,chrom


def standard(v):
    # v has shape [marker set, statistic, ...], output [parent, marker set, ...].
    return v[:,[1,3]].swapaxes(0,1)/np.sqrt(np.maximum(v[:,[2,4]].swapaxes(0,1),1.e-12))


def local_rules(halves):
    z = np.stack([standard(v) for v in halves])
    eligible = ((halves[:,0,0]>=25)&(halves[:,1,0]>=5))
    eligible = eligible[:,None,:,:] & (halves[:,0,[2,4]]>1.e-12) & (halves[:,1,[2,4]]>1.e-12)
    passed = eligible & (z[:,:,0]>=2.5) & (z[:,:,1]>0)
    return z,eligible,passed


def genomic_rules(totals):
    z = standard(totals)
    ok = ((totals[0,0]>=3000)&(totals[1,0]>=600)&
          (totals[0,[2,4]]>1.e-12)&(totals[1,[2,4]]>1.e-12))
    return z, np.where(ok,z.min(axis=1),-np.inf)


def direction(n,tv,d,dt,left,right):
    if n<30 or tv<6:
        return "sparse"
    if min(d,dt,left,right)>1.e-8:
        return "father"
    if max(d,dt,left,right)<-1.e-8:
        return "mother"
    return "mixed"


def details(u,j,start=0,stop=None,mid=None,genome=False,custom=None):
    """Contrast only distinct alleles where the target gives an unambiguous vote."""
    sl = slice(start,stop)
    row = u.g[j,sl]
    g = row if custom is None else custom
    f,m = u.alleles[:,sl]
    tv = u.tv[sl]
    if genome:
        left = (u.loc[sl]<u.loc[len(u.loc)//2])
    else:
        left = np.arange(len(row))+start<mid
    typed = (g<3)
    if genome:
        typed &= u.mask[sl]
    vote = typed & (g!=1)
    distinct = (f!=m)
    drop = (row<3) & (row!=1) & u.ref[j]
    peers = u.called[sl]-u.het[sl]-drop
    alt = (u.total[sl]-u.het[sl])//2-drop*(row==2)
    usable = vote & distinct & (peers>=2)
    hit = (g==f*2)
    e = np.where(f==1,alt,peers-alt)/np.maximum(peers,1)
    d = np.where(usable,hit-e,0.)
    n,nt = int(usable.sum()),int((usable&tv).sum())
    side = (d.sum(),d[tv].sum(),d[left].sum(),d[~left].sum())
    r = dict(typed=int(typed.sum()),typed_tv=int((typed&tv).sum()),
             both_conflict=int((vote&~distinct&~hit).sum()),
             permits_either=int((typed&distinct&(g==1)).sum()))
    for prefix,mask in (("",vote&distinct),("tv_",vote&distinct&tv)):
        keep = mask&usable
        r.update({prefix+"raw_f":int((mask&hit).sum()),prefix+"raw_m":int((mask&~hit).sum()),
                  prefix+"n":int(keep.sum()),prefix+"father":int((keep&hit).sum()),
                  prefix+"expected":fmt(e[keep].sum())})
    r.update(dict(zip(("excess","tv_excess","left_excess","right_excess"),map(fmt,side))))
    r["direction"] = direction(n,nt,*side)
    return r


def window_indices(u,w):
    return [int(u.cuts[k]) for k in u.win[w]]


def implant(u,j,side,rng):
    """Copy the designated allele into a simulated target with its original missingness."""
    g = u.g[j]
    a = u.alleles[side]
    coin = rng.integers(0,2,len(g),dtype="u1")
    if u.ploidy==1:
        paired = np.where(coin,a*2,g)
    else:
        paired = a+(g==2)+coin*(g==1)
    return np.where(g==3,3,paired).astype("u1")
