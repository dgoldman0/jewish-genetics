"""Read the frozen public inputs in first-allele dosage on the Study 4 map."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np

from stage import (design_sha, HERE, REF, OUT, SON, MOM, SIS, FAMILY, GRAVE, MODES, require,
                   read, save, sha)

FLIP = np.array([2,1,0,3], "u1")
PLAN = "9dc879ae6fd69cacbf8386a9ea540d344a89e7c84812cff636589456a45772b6"
INPUTS = "fb9c70776a8a104002606207c52bdeae8ad52fbe548020ec9ed4b0d95acf6936"


def files(args):
    require(design_sha()==PLAN and sha(OUT/"inputs.tsv")==INPUTS, "registration")
    paths = {}
    for r in read(OUT/"inputs.tsv"):
        k = r["key"]
        if k=="annotation":
            p = args.annotation
        elif k=="reserved":
            p = args.reserved
        elif k=="pacific":
            p = args.pacific
        elif k.endswith(".npy"):
            p = args.products/k
        elif k.endswith(".npz"):
            p = args.modern/k
        elif k=="snp":
            p = args.public/"shared_public"/r["source"]
        elif k=="matrix" or k.startswith("h5_"):
            p = args.public/r["source"]
        else:
            p = REF/k
        require(k not in paths and p.stat().st_size==int(r["size_bytes"]) and sha(p)==r["sha256"], k)
        paths[k] = p
    return paths


def index(k, field):
    rows = read(REF/k)
    out = {r[field]:r for r in rows}
    require(len(out)==len(rows), k)
    return out


def unpack(packed, i):
    return (packed[:,i//4] >> (6-2*(i%4)).astype("u1")) & 3


def grid(paths, people):
    q = index("quality","id")
    order = [int(q[p]["idx"]) for p in people]
    with np.load(paths["matrix"]) as z:
        require(list(z["genetic_id"][order])==people, "historical identities")
        x = SimpleNamespace(ch=z["chrom"],bp=z["bp37"],tv=z["is_tv"],cm=z["cm"],
                            p=z["af_eur"].astype("d"))
        for a,r in zip((x.ch,x.bp,x.tv,x.cm),read(REF/"map"),strict=True):
            require(hashlib.sha256(a.tobytes()).hexdigest()==r["sha256"],"map")
        packed = z["packed_mat"][order]
    require(np.isfinite(x.p).all(), "reference allele frequencies")
    x.key = x.ch.astype("i8")*10**9+x.bp
    require((np.diff(x.key)>0).all(),"map ordering")
    # The Pacific matrix includes positions absent on the historical map.
    n = len(x.ch)
    x.one, x.two = (np.zeros(n,"S1") for _ in range(2))
    x.archive = np.zeros(n,"i8")
    j = 0
    with paths["snp"].open("rb") as f:
        for i,line in enumerate(f):
            _,c,_,b,a,d = line.split()
            if int(c)*10**9+int(b)!=x.key[j]:
                continue
            require(a!=d and (a+d not in (b"AG",b"GA",b"CT",b"TC"))==x.tv[j],"mutation class")
            x.one[j],x.two[j],x.archive[j] = a,d,i
            j += 1
            if j==n:
                break
    require(j==n and np.all(np.diff(x.archive)>0),"2M coordinates")
    x.mask = ~(((x.ch==6)&(x.bp>=25000000)&(x.bp<=35000000)) |
               ((x.ch==8)&(x.bp>=7000000)&(x.bp<=13000000)))
    direct = unpack(packed,np.arange(n))
    return x,direct


def island_data(paths, x, people):
    with np.load(paths["pacific"]) as z:
        require(z["snp_sha256"].item()==sha(paths["snp"]), "Pacific map")
        ids = list(z["genetic_id"])
        require(all(ids.count(p)==1 for p in people), "island identities")
        g = unpack(z["packed_mat"][[ids.index(p) for p in people]],x.archive)
    require(not np.any(g==1), "Pacific pseudo-haploid")
    mid = (x.p>=.4)&(x.p<=.6)&x.tv
    skews = []
    for a,b in ((b"C",b"A"),(b"G",b"T")):
        loc = mid&(((x.one==a)&(x.two==b))|((x.one==b)&(x.two==a)))
        expected = np.where(x.one[loc]==a,2,0)
        skews.append((g[:,loc]==expected).sum(1)/np.maximum(1,(g[:,loc]!=3).sum(1)))
    return g, dict(zip(people,np.mean(skews,axis=0),strict=True))


def limit(text,i,missing):
    return float(text.strip("[]").split(",")[i]) if text.startswith("[") else missing


def metadata(paths, h, skews):
    q,roster = index("quality","id"),index("roster","genetic_id")
    med = {r["direct"]:r for r in read(REF/"replay") if r["panel"]=="medieval"}
    sub = index("archaeology","sample_id")
    isl = index("islands","person")
    with paths["annotation"].open(encoding="utf-8-sig",errors="replace") as f:
        ann = {r[0].strip():[v.strip() for v in r] for r in csv.reader(f,delimiter="\t")
               if r and r[0].strip() in h}
    rows = {}
    for p, info in h.items():
        bad = []
        if p in isl:
            r = isl[p]
            a = ann[p]
            require(a[2]==r["master_id"] and a[12]==r["full_date"]==info["date"]
                    and a[21]=="1240k" and p.endswith(".AG") and a[47]==r["assessment"]
                    and a[15]==r["locality"], ("Pacific source",p))
            mt,damage,x,hap,warning = (a[i] for i in (39,40,42,43,48))
            if not .45<=skews[p]<.55:
                bad.append("GC")
            if limit(mt,0,1)<.90 or max(limit(x,1,0),limit(hap,1,0))>.05:
                bad.append("contamination")
            if r["assessment"].lower()!="pass":
                bad.append("release")
            d = dict(master=r["master_id"],site=r["locality"],country=r["island"],assay=a[21],
                     date=r["full_date"],damage=damage,mt=mt,x=x,hapcon=hap,warning=warning,
                     release=a[47],gc=f"{skews[p]:.6f}",review=info["review"],source=a[7])
            group = "Pacific."+r["island"]
        else:
            z = q[p]
            r = roster[p]
            require(z["release"].lower()=="pass" and z["exclude"]=="none" and
                    z["build"]=="GRCh37" and z["assay"]==info["assay"]==r["data_type"] and
                    z["full_date"]==info["date"]==r["full_date"] and r["idx"]==z["idx"],p)
            if p.startswith("ROQ"):
                require(z["source"]=="PRJEB107193" and z["assay"]=="TW_WGS",p)
                group = "Tarrega"
            else:
                a = ann[p]
                require(a[2]==r["master_id"] and a[12]==z["full_date"] and a[21]==z["assay"]
                        and a[47]==z["release"] and [a[i] for i in (39,40,42,43,48)]==
                        [z[k] for k in ("mt","damage","x","hapcon","warning")],("archive",p))
                group = z["country"]
                if z["role"]=="FOCAL_ERFURT":
                    label = sub[r["master_id"]]["subgroup"]
                    group = "Erfurt-ME" if label=="Erfurt-ME" else "Erfurt-other"
            d = dict(master=r["master_id"],site=z["site"],country=z["country"],assay=z["assay"],
                     date=z["full_date"],**{k:z[k] for k in ("damage","mt","x","hapcon","warning",
                                                           "release","gc","review","source")})
        im = med.get(p,{})
        rows[p] = dict(id=p,networks=",".join(info["networks"]),build="GRCh37",**d,
                       capture=im.get("person",""),gp99=im.get("gp99",""),group=group,
                       exclude=",".join(bad) or "none")
    ct = Counter(r["group"] for r in rows.values())
    for r in rows.values():
        if r["group"]==r["country"] and ct[r["country"]]<8:
            r["group"]="Other countries"
    require(len({r["master"] for r in rows.values()})==len(rows)==507, "unique historical people")
    require(len(med)==26 and set(med)<=set(h), "medieval list")
    return rows,med


def align(paths,x,med):
    rows,loc,calls,inventory = [],[],[],[]
    alias = [r["person"] for r in med.values()]
    require({(k,r["person"]) for k,r in med.items() if k!=r["person"]}==
            {(s+".SG",s+".AG") for s in ("I14738","I14740","I14847")},"alternative assays")
    qc = index("imputation","sample_id")
    require(all(float(qc[s]["frac_gp99"])>=.65 for s in alias),"genotype quality")
    for c in range(1,23):
        t = np.load(paths[f"A_{c:02}.npy"])
        i = np.searchsorted(x.key,10**9*c+t["bp37"].astype("i8"))
        require(np.all(x.ch[i]==c) and np.array_equal(x.bp[i],t["bp37"]) and
                np.max(abs(x.cm[i]-t["cm"]))<.01 and np.array_equal(t["tv"],x.tv[i]),"map alignment")
        flip = (x.one[i]==t["ref"])&(x.two[i]==t["alt"])
        same = (x.one[i]==t["alt"])&(x.two[i]==t["ref"])
        require(np.all(flip^same),"allele mismatch")
        with h5py.File(paths[f"h5_{c}"]) as h:
            names = list(h["samples"].asstr()[:])
            j = np.searchsorted(h["variants/POS"][:],x.bp[i])
            require(np.array_equal(h["variants/POS"][:][j],x.bp[i]) and
                    np.array_equal(h["variants/REF"][:][j],t["ref"]) and
                    np.array_equal(h["variants/ALT"][:][j],t["alt"]),"imputation grid")
            gp = h["calldata/GP"][:][j][:,[names.index(a) for a in alias],:]
        dose = gp.argmax(2).astype("u1").T
        dose[gp.max(2).T<.99] = 3
        child,parent = dose[alias.index(SON)],dose[alias.index(MOM)]
        require(np.array_equal(t["child_dose"],child) and np.array_equal(t["sampled_dose"],parent),
                "underlying genotypes")
        good = t["state"]>=2
        require(np.all(t["mother"][good]+t["father"][good]==child[good])
                and np.all((parent[good]-t["mother"][good]).astype("i1")<=1)
                and np.all(parent[good]>=t["mother"][good]), "inheritance")
        keep = i[good]
        d = dose[:,good]
        d[:,flip[good]] = FLIP[d[:,flip[good]]]
        calls.append(d)
        loc.append(keep)
        rows.append(np.array([t[k][good]^flip[good] for k in ("father","mother")],dtype="i1"))
        inventory.append(dict(chrom=c, resolved=len(keep), distinct=int((t["state"]==3).sum()),
                              unmasked=int(x.mask[keep].sum()),flipped=int(flip[good].sum())))
    x.loc,x.alleles = np.concatenate(loc),np.concatenate(rows,axis=1)
    require(len(x.loc)==432709 and (x.alleles[0]!=x.alleles[1]).sum()==39080, "transmissions")
    return np.concatenate(calls,axis=1),inventory


def prepare(args,out):
    paths = files(args)
    panel = [json.loads(line) for line in paths["panel"].read_text().splitlines()]
    h = {r["id"]:r for r in panel if r["kind"]=="person"}
    require(panel[0]["build"]=="GRCh37" and len(h)==507, "merged release")
    primary = [p for p in h if "pacific" not in h[p]["networks"]]
    islands = [p for p in h if p not in primary]
    x,raw = grid(paths,primary)
    pac,skews = island_data(paths,x,islands)
    meta,med = metadata(paths,h,skews)
    save(out/"historical.tsv", meta.values())
    g,records = align(paths,x,med)
    save(out/"alignment.tsv", records)
    x.panel,x.meta,x.med = panel,meta,med
    x.direct = {p:v for p,v in zip(primary+islands,[*raw,*pac],strict=True)}
    x.imputed = dict(zip(med,g,strict=True))
    x.part = np.zeros(len(x.ch),"u1")
    with np.load(paths["reserved"]) as z:
        key = z["ch"].astype("i8")*10**9+z["bp"]
        i = np.searchsorted(x.key,key)
        require(np.array_equal(x.key[i],key) and np.array_equal(x.tv[i],z["tv"]),"partition map")
        x.part[i]=z["part"]
        for p,y in zip(med,z["g"],strict=True):
            require(np.array_equal(y,x.direct[p][i]), ("direct row",p))
    checks = []
    for p in med:
        y = x.direct[p][x.loc]
        g = x.imputed[p]
        use = (y<3)&(g!=1)&(g<3)
        frac = np.mean(y[use]==g[use])
        require(frac>.975, ("genotype alignment", p, frac))
        checks.append(dict(source=p,other=med[p]["person"],positions=int(use.sum()),
                           check="homozygote_agreement",value=f"{frac:.8f}"))
    x.arrays = {}
    modern = [r["id"] for r in panel if r["kind"]=="participant"]
    require(not any(int(r["flagged"]) for r in read(REF/"dupes")), "modern duplicates")
    labels = read(REF/"labels")
    require([int(r["row"]) for r in labels]==list(range(1449)), "labels")
    count = Counter(r["broad"] for r in labels)
    ids = []
    for letter,mode in zip("AB",MODES[2:]):
        with np.load(paths[2*letter+".npz"]) as z:
            loc = z["loc"]
            gg = z["g"]
            expected = index("grids","grid")[letter*2]
            require(gg.shape==(int(expected["people"]),int(expected["kept"]))
                    and np.all(x.mask[loc]) and np.array_equal(z["tv"],x.tv[loc])
                    and np.array_equal(z["cm"],x.cm[loc]),"modern grid")
            corr = np.corrcoef(z["p"],x.p[loc])[0,1]
            require(corr>.90 and (gg<=3).all(),"array polarity")
            checks.append(dict(source=mode,other="European frequencies",positions=len(loc),
                               check="correlation",value=f"{corr:.8f}"))
            _,a,b = np.intersect1d(x.loc,loc,return_indices=True)
            names = [f"{letter}{i:04}" for i in range(len(gg))]
            ids.extend(names)
            groups = ["Bray"]*len(gg) if letter=="B" else [
                r["broad"] if count[r["broad"]]>=5 else "Other small groups" for r in labels]
            x.arrays[mode] = a, gg[:,b].copy(),names,groups
    require(ids==modern, "public participant order")
    save(out/"polarity.tsv",checks)
    x.windows = read(REF/"windows")
    require(len(x.windows)==813 and all(x.bp[int(w["left"])]==int(w["start_bp"]) and
            x.bp[int(w["right"])-1]==int(w["end_bp"]) for w in x.windows), "window map")
    print("Source checks",len(meta),"historical",len(med),"imputed",len(ids),"modern",
          "excluded",Counter(r["exclude"] for r in meta.values()),flush=True)
    return x
