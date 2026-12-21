"""Post-selection test of compatible transmission along previous historical links."""
from collections import Counter
import h5py
import numpy as np
from stage import HERE, FAMILY, REF, read, save, sha, require
from data import index
from diagnostics import counts, FIRST, SECOND, FORTY_ONE, FORTY_FIVE, GRAVE


def eight(x,c,start):
    loc = x.loc
    return np.flatnonzero((x.ch[loc]==c)&(x.cm[loc]>=start)&(x.cm[loc]<start+8))


def array_calls(x,name,i):
    k,arr,people,_ = x.arrays["Bray" if name.startswith("B") else "Behar"]
    indices = np.searchsorted(k,i)
    good = k[np.minimum(len(k)-1,indices)]==i
    result = np.full(len(i),3,"u1")
    result[good] = arr[people.index(name),indices[good]]
    return result


def opportunities(x):
    people = set(x.med)-set(FAMILY)
    require(len(people)==24,"medieval reference")
    links = [r for r in x.panel if r["kind"]=="link" and {r["a"],r["b"]}<=people]
    for entry in x.panel:
        if entry["kind"]!="entry" or entry["origin"] not in people:
            continue
        c,_,_,low,high = entry["span"]
        require(int(high)-int(low)==12,"entry width")
        for r in links:
            if entry["origin"] not in (r["a"],r["b"]) or r["span"][0]!=c:
                continue
            for start in (int(low),int(low)+4):
                if start<float(r["span"][3]) or start+8>float(r["span"][4]):
                    continue
                i = eight(x,c,start)
                # Use the shared physical bounds as well as both genetic bounds.
                lo,hi = max(entry["span"][1],r["span"][1]),min(entry["span"][2],r["span"][2])
                i = i[(x.bp[x.loc[i]]>=lo)&(x.bp[x.loc[i]]<=hi)]
                f,m = x.alleles[:,i]
                hist = np.stack([x.imputed[p][i] for p in (r["a"],r["b"])])
                modern = np.stack([array_calls(x,p,i) for p in (entry["a"],entry["b"])])
                for tag,keep in (("all",np.ones(len(i),bool)),("tv",x.tv[x.loc[i]])):
                    d = dict(seed=entry["seed"],ref=r["ref"],origin=entry["origin"],
                             a=r["a"],b=r["b"],first=entry["a"],second=entry["b"],
                             chrom=c,start_cm=start,end_cm=start+8,markers=tag)
                    for mode,calls in (("historical",hist),("modern",modern),("joint",np.vstack([hist,modern]))):
                        d.update({mode+"_"+k:n for k,n in counts(calls,f,m,keep).items()})
                    yield d


def frequency(x):
    i = eight(x,6,33)
    f,m = x.alleles[:,i]
    for p in x.arrays["Bray"][2]:
        g = array_calls(x,p,i)
        for tag,keep in (("all",np.ones(len(i),bool)),("tv",x.tv[x.loc[i]])):
            yield dict(id=p,markers=tag,**counts(g[None,:],f,m,keep))


def strings(x,src,public):
    old = {r["source"]:r for r in read(src/"prior.tsv")}
    wins = {r["window"]:r for r in x.windows}
    prior = index("prior","key")
    for p,w in ((FIRST,"common"),(SECOND,"common"),(FIRST,"W0292"),(SECOND,"W0293"),
                (GRAVE,"old_678"),(FORTY_ONE,"W0391"),(FORTY_ONE,"old_525"),
                (FORTY_ONE,"old_366"),(FORTY_ONE,"W0263"),(FORTY_FIVE,"old_365"),
                (FORTY_FIVE,"W0259"),("ROQ2","old_569")):
        if w=="common":
            i = eight(x,6,33)
            c = 6
        else:
            r = (old|wins)[w]
            c = int(r["chrom"])
            i = np.flatnonzero((x.ch[x.loc]==c)&(x.bp[x.loc]>=int(r["start_bp"]))&
                               (x.bp[x.loc]<=int(r["end_bp"])))
        i = i[x.imputed[p][i]<3]
        loc = x.loc[i]
        with h5py.File(public/prior["h5_"+str(c)]["source"]) as h:
            j = np.searchsorted(h["variants/POS"][:],x.bp[loc])
            col = list(h["samples"].asstr()[:]).index(x.med[p]["person"])
            gt = h["calldata/GT"][:,col,:][j]
            flip = h["variants/REF"][:][j]==x.one[loc]
            require(np.isin(gt,[0,1]).all(),"haplotype calls")
            gt = gt^flip[:,None]
        match = gt.sum(1)==x.imputed[p][i]
        for tag,keep in (("all",np.ones(len(i),bool)),("tv",x.tv[loc])):
            use = match&keep
            for side,ref in zip(("father","mother"),x.alleles[:,i]):
                diff = gt[use]!=ref[use,None]
                d = diff.sum(axis=0)
                yield dict(id=p,source=w,chrom=c,markers=tag,side=side,n=int(use.sum()),
                           gt_gp_disagree=int((keep&~match).sum()),first=d[0],second=d[1],
                           best=min(d),both=int(diff.all(1).sum()))


def inspect(x,out,src,public):
    require(sha(HERE/"OVERLAPS.md")=="86cfdc0cdd8a65362f445fb0c2f4dc4d063c37be94c3d9d0a66cce7bfdb28df9",
            "overlap plan")
    save(out/"linked.tsv",opportunities(x))
    save(out/"bray.tsv",frequency(x))
    save(out/"strings.tsv",strings(x,src,public))
