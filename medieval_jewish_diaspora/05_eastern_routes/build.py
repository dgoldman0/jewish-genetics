"""Create matched public marker sets and compact jackknife inputs on GEEKOM."""
import re
from itertools import product
import numpy as np
from model import (HERE, PREV, PAIRS, LABELS, digest, read, save, evaluate, draws, jack)

Y,B,P,H,J = "Erfurt_EU","Erfurt_ME","Poland","Ivanovo","Jinan"
REFS = {k for pair in PAIRS for k in pair}
more = ["OldRus","Sargatka","Kazakhstan","Mongolia","Kola","paired_SG"]
keys = [Y,B,P,H,J]+more+sorted(REFS)


def prepare():
    inputs = []
    for f in ("inputs.tsv","aadr.tsv"):
        p = PREV/"outputs"/f
        inputs.append(dict(source="03_eastern_affinity/outputs/"+f,accession="AADR v66.p1, doi:10.7910/DVN/FFIDCW",
                           size_bytes=p.stat().st_size,sha256=digest(p)))
    old = {r["source"]:r for r in read(PREV/"outputs/inputs.tsv")}
    for f in ("aadr.npy","grid.npz"):
        p = PREV/"work"/f
        assert digest(p)==old[f]["sha256"]
        inputs.append(dict(source="03_eastern_affinity/work/"+f,accession="AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW",
                           size_bytes=p.stat().st_size,sha256=digest(p)))
    inputs.extend(r for f,r in old.items() if f.startswith("v66.p1") or f=="2M.geno.zst")
    save("inputs",inputs)
    with np.load(PREV/"work/grid.npz") as ag:
        block,tv = ag["block"],ag["tv"]
    assert len(block)==1145078 and tv.sum()==209767
    data = np.load(PREV/"work/aadr.npy",mmap_mode="r")
    roster = read(PREV/"outputs/aadr.tsv")
    assert len(roster)==len(data)
    ids = {k:[] for k in keys}
    book = []
    for i,r in enumerate(roster):
        g = r["group"]
        if g not in ids:
            continue
        assert r["assessment"]=="Pass" or (g in REFS and r["assessment"]=="PROVISIONAL_PASS")
        if g not in REFS:
            assert r["date"] not in ("","..","present")
            assert r["assay"] in ("Shotgun","1240k","1240k,Twist1.4M")
        ok = data[i]<3
        assert ok.sum()==int(r["sites"]) and (ok&tv).sum()==int(r["transversions"])
        keep = True
        if g in (H,P,"Kazakhstan"):
            years = re.findall(r'\d{3,4}',r["date"])
            keep = int(years[1])<1250
        book.append(dict(**r,selected=keep))
        if keep:
            ids[g].append(i)
    assert [len(ids[k]) for k in keys[:11]]==[11,12,29,5,12,6,7,3,5,6,3]
    assert {roster[i]["person"] for i in ids[H]}=={"SHE001","SHE004","SHE005","SHE007","SHK002"}
    assert all(roster[i]["person"]!="PCA0405" for i in ids[P])
    save("roster",book)
    def mean(ix):
        cnt = np.zeros(len(tv),np.int32)
        total = np.zeros_like(cnt)
        for i in ix:
            v = data[i]
            ok = v<3
            total += np.where(ok,v,0)
            cnt += ok
        return np.divide(total,2*cnt,out=np.full(len(cnt),np.nan),where=cnt>0)
    g = {k:mean(ix) for k,ix in ids.items()}
    axes = np.stack([g[a]-g[b] for a,b in PAIRS])
    return ids,g,roster,mean,axes,tv,block


def run():
    ids,g,roster,mean,axes,tv,block = prepare()
    valid = np.isfinite(axes).all(0)
    labels,idx = np.unique(block,return_inverse=True)
    def sums(fields):
        keep = valid.copy()
        for x in fields:
            keep &= np.isfinite(x)
        index = np.flatnonzero(keep)
        which = 2*idx[index]+tv[index]
        order = np.argsort(which,kind="stable")
        code,first,counts = np.unique(which[order],return_index=True,return_counts=True)
        index = index[order]
        n = np.zeros(2*len(labels),int)
        n[code] = counts
        arr = np.zeros((len(n),len(fields)-1,len(LABELS)))
        ax = np.ascontiguousarray(axes[:,index])
        for k,f in enumerate(fields[1:]):
            v = f[index]-fields[0][index]
            arr[code,k,:] = np.add.reduceat(ax*v,first,axis=1).T
        return n.reshape(-1,2),arr.reshape(len(labels),2,len(fields)-1,len(LABELS))
    def sets(n,arr):
        for mode in ("all","tv"):
            a,b = (n.sum(1),arr.sum(1)) if mode=="all" else (n[:,1],arr[:,1])
            ok = a>0
            yield mode,a[ok],b[ok],labels[ok]

    def omit(k,people):
        return mean([i for i in ids[k] if roster[i]["person"] not in people])
    def variants():
        yield "main",{}
        for pair in product(["I13869","I14904"],["I14850","I14853"]):
            yield "omit_"+"_".join(pair),{Y:omit(Y,pair)}
        yield "1240k",{k:mean([i for i in ids[k] if roster[i]["assay"]=="1240k"]) for k in (Y,B)}
        swaps = {roster[i]["person"]:i for i in ids["paired_SG"]}
        yield "shotgun",{Y:mean([swaps.get(roster[i]["person"],i) for i in ids[Y]])}
        yield "restricted",{P:mean([i for i in ids[P] if roster[i]["restricted"]=="True"])}
        yield "Gnezdovo",{P:g["OldRus"]}
        for k in ids[H]:
            yield "omit_"+roster[k]["person"],{H:omit(H,[roster[k]["person"]])}
        for k in ["Sargatka","Kazakhstan","Mongolia","Kola"]:
            yield k,{J:g[k]}

    scores,details,paired,profile,blocks = [],[],[],[],[]
    for name,v in variants():
        n,arr = sums([v.get(k,g[k]) for k in (B,Y,P,H,J)])
        if name=="main":
            for i,t in zip(*np.nonzero(n)):
                blocks.append(dict(block=labels[i],kind=["ti","tv"][t],sites=n[i,t],
                                   **{k+"_"+c:x for k,u in zip(["target","P","H","J"],arr[i,t])
                                      for c,x in zip(LABELS,u)}))
            save("blocks",blocks)
        for mode,a,b,q in sets(n,arr):
            for train in ([6,5] if name=="main" else [6]):
                R,D,C,F = evaluate(a,b,q,dict(variant=name,mode=mode),train,name=="main" and train==6)
                scores.extend(R)
                details.extend(D)
                paired.append(C)
                profile.extend(F)
        print(name,n.sum(),n[:,1].sum(),flush=True)
    save("fits",scores)
    save("contrasts",details)
    save("paired",paired)
    save("profile",profile)
    save("split",[dict(group=k,role=role,people=",".join(roster[i]["id"] for i in ids[k][s::2]))
                  for k in (H,J) for s,role in enumerate(("fit","generate"))])
    split = [mean(ids[k][s::2]) for s in (0,1) for k in (H,J)]
    calibration = []
    for mode,n,arr,labs in sets(*sums([g[B],g[Y],g[P],*split])):
        y,p,h,j,H2,J2 = draws(n,arr).transpose(1,0,2)
        influence = jack(n,y-.31*p)
        cov = influence.T@influence
        for i,label in enumerate(LABELS):
            calibration.append(dict(mode=mode,sites=n.sum(),contrast=label,P=p[0,i],H=h[0,i],J=j[0,i],
                                    H2=H2[0,i],J2=J2[0,i],**dict(zip(LABELS,cov[i]))))
    save("noise",calibration)


if __name__ == "__main__":
    run()
