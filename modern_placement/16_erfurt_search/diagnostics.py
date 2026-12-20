"""Exploratory checks after the primary screen. Never change an earlier decision."""
import csv
from itertools import combinations
import h5py
import numpy as np
from stage import (HERE, REF, MOM, SON, GRAVE, MODES, require, read, save, sha)
from scores import grouped, fmt, details
from follow import direct_counts
from scan import search, SIDES
from data import FLIP, unpack, index

FORTY_ONE, ALT, FORTY_FIVE = "I14852.AG.TW","I14852.AG","I13867.AG"
FIRST, SECOND = "I14741.AG.TW","I14851.AG"
TESTS = [(GRAVE,"W0508"),(FORTY_FIVE,"W0259"),(FORTY_ONE,"W0391"),
         (FIRST,"W0292"),(SECOND,"W0293"),("A0038","W0582"),("B0272","W0146")]


def compare(x,out,src):
    variant = search(x,out,shared=True)
    for table in ("background","draws","control_grid"):
        save(out/("common_"+table+".tsv"),variant[table])
    cross = []
    for table in ("genome","passes"):
        def lookup(rows):
            return {(r["mode"],r["id"],r["side"],r.get("window","genome")):r for r in rows}
        original = lookup(read(src/(table+".tsv")))
        new = lookup(variant[table])
        for key in sorted(original.keys()|new.keys()):
            m,p,s,w = key
            a,b = original.get(key,{}),new.get(key,{})
            if (int(a.get("review",0)) or int(b.get("review",0)) or
                (p,w) in TESTS or (w=="genome" and p.startswith("ROQ"))):
                cross.append(dict(mode=m,id=p,side=s,span=w,registered=a.get("score","no_pass"),
                                  common=b.get("score","no_pass"),review_before=a.get("review",0),
                                  review_after=b.get("review",0)))
    save(out/"sensitivity.tsv",cross)


def direct_sum(u,j,side,idx):
    """Independent score calculation, with an explicit table of other group members."""
    peers = [k for k,name in enumerate(u.names) if k!=j and u.ref[k]]
    g = u.g[j,idx]
    y = u.g[peers][:,idx].astype(float)/2
    y[y>1] = np.nan
    n = np.isfinite(y).sum(0)
    q = np.nansum(y,axis=0)/np.maximum(1,n)
    p = u.p[idx]
    ok = (g<3)&u.mask[idx]&(n>=2)&(q>=.05)&(q<=.95)&(p>=.05)&(p<=.95)
    a = u.alleles[side,idx]
    for subset in (ok,ok&u.tv[idx]):
        weights = (a-p)[subset]
        numerator = weights @ ((g*.5-q)[subset])
        var = (weights*weights) @ (q[subset]*(1-q[subset]))
        yield int(subset.sum()),numerator/np.sqrt(var/u.ploidy)


def audit(u,x,src,rows,primary):
    for p in u.names:
        if p not in {t[0] for t in TESTS}|{"ROQ4"}:
            continue
        for r in primary[u.mode,p]:
            j = u.names.index(p)
            side = SIDES.index(r["side"])
            if "window" in r:
                if (p,r["window"]) not in TESTS:
                    continue
                win = x.windows[int(r["window"][1:])-1]
                a,b,c = np.searchsorted(u.loc,[int(win[k]) for k in ("left","mid","right")])
                slices = [("left_",slice(a,b)),("right_",slice(b,c))]
            else:
                slices = [("",slice(None))]
            for tag,sl in slices:
                for (n,z),count,stat in zip(direct_sum(u,j,side,sl),("n","tv"),("z","ztv")):
                    require(n==int(r[tag+count]) and abs(float(r[tag+stat])-z)<1e-6,("score",p,tag,stat))
                    rows.append(dict(mode=u.mode,id=p,side=r["side"],span=r.get("window","genome"),
                                     test=tag+stat,n=n,stored=r[tag+stat],recounted=fmt(z)))


def counts(y,f,m,mask):
    valid = mask & np.all(y<3,axis=0)
    f_ok = np.all(y!=2*(1-f),axis=0)
    m_ok = np.all(y!=2*(1-m),axis=0)
    return dict(n=int(valid.sum()),distinct=int((valid&(f!=m)).sum()),
                allow_f_only=int((valid&f_ok&~m_ok).sum()),
                allow_m_only=int((valid&m_ok&~f_ok).sum()),
                either=int((valid&f_ok&m_ok).sum()),neither=int((valid&~f_ok&~m_ok).sum()),
                against_f=int((valid&~f_ok).sum()),against_m=int((valid&~m_ok).sum()))


def modern(u,x):
    for name,w in TESTS:
        if name not in u.names:
            continue
        j = u.names.index(name)
        window = x.windows[int(w[1:])-1]
        loc = (u.loc>=int(window["left"]))&(u.loc<int(window["right"]))
        base = (u.g[j]<3)&loc
        for tag,keep in (("all",base),("tv",base&u.tv)):
            f,m = u.alleles[:,keep]
            call = u.g[:,keep]
            comp = counts(call[[j]],f,m,np.ones(len(f),bool))
            # Count only equally well observed peers for an exact site comparison.
            complete = (call<3).all(1)
            complete[j] = False
            against = (call[complete]==2*(1-f)).sum(1)
            yield dict(id=name,window=w,markers=tag,**comp,peer_n=int(complete.sum()),
                       no_more_conflicts=int((against<=comp["against_f"]).sum()),
                       median=fmt(np.median(against)) if len(against) else "NA",
                       het=int((call[j]==1).sum()),het_genome=int((u.g[j]==1).sum()),
                       called_genome=int((u.g[j]<3).sum()))


def common(x,u):
    entry, = [r for r in x.panel if r.get("seed")=="S14879" and r.get("origin")==FIRST]
    require(entry["span"]==[6,13451188,21971326,"29","41"] and
            [entry["a"],entry["b"]]==["B0014","B0019"], "Bray pair")
    link, = [r for r in x.panel if r.get("ref")=="jewish/06/440"]
    require({link["a"],link["b"]}=={FIRST,SECOND} and
            link["span"]==[6,15490202,24582862,"32.0731","45.8145"],"recorded link")
    i = np.flatnonzero((x.ch[x.loc]==6)&(x.cm[x.loc]>=33)&(x.cm[x.loc]<41))
    loc = x.loc[i]
    require(x.bp[loc[0]]>=15490202 and x.bp[loc[-1]]<=21971326, "shared window")
    f,m = x.alleles[:,i]
    a,gg,people,_ = x.arrays["Bray"]
    calls = {p:x.imputed[p][i] for p in u.names}
    _,k,j = np.intersect1d(a,i,return_indices=True)
    for name in (entry["a"],entry["b"]):
        v = np.full(len(i),3,"u1")
        v[j] = gg[people.index(name),k]
        calls[name] = v
    targets = [(FIRST,), (SECOND,), (entry["a"],), (entry["b"],), (entry["a"],entry["b"]),
               (FIRST,SECOND,entry["a"],entry["b"]), *combinations(sorted(u.names),2)]
    for names in targets:
        y = np.stack([calls[p] for p in names])
        for tag,mask in (("all",np.ones(len(i),bool)),("tv",x.tv[loc])):
            yield dict(people=",".join(names),markers=tag,chrom=6,start_cm=33,end_cm=41,
                       start_bp=int(x.bp[loc[0]]),end_bp=int(x.bp[loc[-1]]),**counts(y,f,m,mask))


def assay_check(x,public,anno,out):
    with anno.open(encoding="utf-8-sig",errors="replace") as f:
        annotation = {r[0]:r for r in csv.reader(f,delimiter="\t") if r and r[0] in (ALT,FORTY_ONE)}
    records = []
    for name in (ALT,FORTY_ONE):
        a = annotation[name]
        require(a[2]=="I14852" and a[12]==x.meta[FORTY_ONE]["date"] and a[30]=="F"
                and a[47]=="Pass",("assay",name))
        records.append(dict(id=name,master=a[2],grave=a[3],date=a[12],sex=a[30],assay=a[21],
                            damage=a[40],mt=a[39],x=a[42],hapcon=a[43],libraries=a[45],
                            release=a[47],warning=a[48],gp99=index("imputation","sample_id")[name]["frac_gp99"]))
    save(out/"captures.tsv",records)
    prior = index("prior","key")
    with np.load(public/prior["matrix"]["source"]) as z:
        ids = list(z["genetic_id"])
        order = [ids.index(p) for p in (ALT,FORTY_ONE)]
        g = unpack(z["packed_mat"][order],np.arange(len(x.ch)))
        require(np.array_equal(g[1],x.direct[FORTY_ONE]), "assay alignment")
        x.direct[ALT] = g[0]
    outside = np.zeros(len(x.ch),bool)
    alt = np.full(len(x.loc),3,"u1")
    for c in (5,6,8,11):
        with h5py.File(public/prior["h5_"+str(c)]["source"]) as h:
            b = h["variants/POS"][:]
            outside[x.ch==c]=~np.isin(x.bp[x.ch==c],b)
            if c in (5,8):
                i = np.flatnonzero(x.ch[x.loc]==c)
                j = np.searchsorted(b,x.bp[x.loc[i]])
                gp = h["calldata/GP"][:,list(h["samples"].asstr()[:]).index(ALT)][j]
                dose = np.where(gp.max(1)>=.99,gp.argmax(1),3)
                flip = h["variants/REF"][:][j]==x.one[x.loc[i]]
                alt[i]=np.where(flip,FLIP[dose],dose)
    x.imputed[ALT] = alt
    return outside


def local_checks(x,out,src,outside):
    older = {r["source"]:r for r in read(src/"prior.tsv")}
    window = {r["window"]:r for r in x.windows}
    cases = {GRAVE:("W0508","old_678"), FORTY_FIVE:("W0259","old_365"),
             FORTY_ONE:("W0391","old_525","old_366"),ALT:("W0391","old_525","old_366"),
             FIRST:("W0292","common"), SECOND:("W0293","common")}
    window["common"] = dict(chrom=6,start_bp=x.bp[(x.ch==6)&(x.cm>=33)].min(),
                            end_bp=x.bp[(x.ch==6)&(x.cm<41)].max())
    spans = window|older
    pairs,rows,raw = [],[],[]
    for p,names in cases.items():
        pairs.extend(direct_counts(x,p,[spans[w]|{"source":w} for w in names]))
        for w in names:
            r = spans[w]
            a,b = int(r["start_bp"]),int(r["end_bp"])
            region = (x.ch==int(r["chrom"]))&(x.bp>=a)&(x.bp<=b)
            i = np.flatnonzero(region[x.loc])
            f,m = x.alleles[:,i]
            obs = x.direct[p][x.loc[i]]
            for mode,g in (("direct",obs),("imputed",x.imputed[p][i])):
                for label,mask in (("all",np.ones(len(i),bool)),("tv",x.tv[x.loc[i]])):
                    rows.append(dict(id=p,source=w,chrom=r["chrom"],start_bp=a,end_bp=b,
                                     mode=mode,markers=label,**counts(g[None,:],f,m,mask)))
            u,v,t = x.direct[SON],x.direct[MOM],x.direct[p]
            here = np.flatnonzero(region&(u<3)&(v<3)&(t<3)&(u!=v))
            for tag,keep in (("on_grid",~outside[here]),("off_grid",outside[here])):
                for marker,mask in (("all",keep),("tv",keep&x.tv[here])):
                    k = here[mask]
                    require(np.all((u[k]!=1)&(v[k]!=1)&(t[k]!=1)), "pseudo-haploid triples")
                    raw.append(dict(id=p,source=w,sites=tag,markers=marker,n=len(k),
                                    boy=int((t[k]==u[k]).sum()),mother=int((t[k]==v[k]).sum())))
    save(out/"boundary_pairs.tsv",pairs)
    save(out/"boundary_votes.tsv",rows)
    save(out/"unimputed.tsv",raw)


def inspect(x,out,src,public,anno):
    require(sha(HERE/"DIAGNOSTICS.md")=="07a1ab1331315ef6db7792ee7093ff7764cd4129d13852fe24c0ce76a2fc9a6b",
            "diagnostic design")
    from collections import defaultdict
    primary = defaultdict(list)
    for k in ("genome","passes"):
        for r in read(src/(k+".tsv")):
            primary[r["mode"],r["id"]].append(r)
    check,arrays = [],[]
    for mode in MODES:
        for u in grouped(x,mode):
            audit(u,x,src,check,primary)
            if mode=="imputed" and u.group=="Erfurt-ME":
                save(out/"common_span.tsv",common(x,u))
            if mode in MODES[2:]:
                arrays.extend(modern(u,x))
    save(out/"modern_qc.tsv",arrays)
    save(out/"score_check.tsv",check)
    outside = assay_check(x,public,anno,out)
    local_checks(x,out,src,outside)
    del x.imputed[ALT], x.direct[ALT]
    compare(x,out,src)
