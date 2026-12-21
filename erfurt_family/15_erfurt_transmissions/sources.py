"""Read only the public panel. Match the reference allele, map and individuals explicitly."""
import csv
import hashlib
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE/"work"
INV = HERE/"outputs/inputs.tsv"
MOM, SON, SIS = "I14850.AG", "I14853.AG", "I14898.AG"
DAD, GIRL = "I14904.AG", "I13869.AG"
TARGET = "I13863.AG.TW"
PEERS = ("I14741.AG.TW","I14852.AG.TW","I13864.AG","I13865.AG","I13867.AG",
         "I14736.AG","I14851.AG","I14903.AG")
PANEL = (TARGET, *PEERS)
PAIRS = (("A", SON, MOM, "mother"), ("B", GIRL, DAD, "father"))
IMPUTED = (SON, MOM, GIRL, DAD, *PANEL)
PEOPLE = (*IMPUTED, SIS)
BP = (93627639,110701645)
CM = (97.7396,114.024)
DESIGN_HASH = "2d891b34ee2a61c32056ad947bdefe3544c0b4459b9e67e4a19ee7f7b253de7c"
INV_HASH = "923934e898fbc2eb886cb084f2eb6b0893de2bc34596cf47c1f6280fbfdc9fbf"


def require(test, label):
    if not test:
        raise ValueError(label)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path, rows):
    rows = list(rows)
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_files(panel, replay):
    primary=b"".join(INV.read_bytes().splitlines(keepends=True)[:44])
    require(sha(HERE/"DESIGN.md")==DESIGN_HASH and hashlib.sha256(primary).hexdigest()==INV_HASH,
            "primary design and sources")
    require(sha(INV)=="be7f96a7ca0e6612245da02c35b01a77abba4c8db79628616c2f69024946b66a"
            and sha(HERE/"DIAGNOSTICS.md")=="b5020ba02660aa11f199fba679ab469daa693f3484070f61de1c1731f22310d5"
            and sha(HERE/"outputs/assays.tsv")=="cf8c442a39e72701b7761ce313549bd900af995c1d9f6d298e965c1bed8586fb",
            "diagnostic plan, sources and assay record")
    files, records = {}, {}
    for r in read(INV):
        name = r["key"]
        if name in ("annotation","supplement"):
            continue  # Checked by publication.py at staging.
        if name=="split":
            p = panel/"shared_public/aadr_cache"/r["source"]
        elif name=="reserved":
            p = replay
        elif name=="snp":
            p = panel/"shared_public"/r["source"]
        elif name=="matrix" or name.startswith("h5_"):
            p = panel/r["source"]
        else:
            p = WORK/"refs"/name
        require(p.stat().st_size==int(r["size_bytes"]) and sha(p)==r["sha256"], name)
        files[name] = p
        if p.parent==WORK/"refs" and name!="partition_code":
            records[name]=read(p)
    return files,records


def validate(t, out):
    def index(key, id_key):
        return {r[id_key]:r for r in t[key]}
    q = index("quality","id")
    ids = index("identity","id")
    meta = index("archaeology","sample_id")
    people = index("replay","person")
    runs = index("runs","sample_id")
    bam = index("bam","sample_id")
    imp = index("imputation","sample_id")
    require(len({n.split(".")[0] for n in PEOPLE})==len(PEOPLE),"duplicate person")
    rows=[]
    for sample in PEOPLE:
        r,h = ids[sample],q[sample]
        a = meta[r["master_id"]]
        require(r["master_id"]==sample.split(".")[0] and
                r["skeletal_code"].split(";")[0]=="grave "+a["grave"].split()[0] and
                r["sex"]==a["sex"] and r["site"]==h["site"] and "Erfurt" in r["site"] and
                r["date"]==h["full_date"] and "CE" in r["date"] and
                r["build"]==h["build"]=="GRCh37" and h["release"]=="Pass" and h["exclude"]=="none" and
                all(r[k]==h[k] for k in ("assay","warning","damage","mt","x","hapcon","review")) and
                r["assay"]==("1240k,Twist1.4M" if sample.endswith("TW") else "1240k"), sample)
        extra = dict(accession="AADR v66.p1",run="NA",coverage="NA",gp99="NA")
        if sample!=SIS:
            p = people[sample]
            require(p["direct"]==sample and p["panel"]=="medieval" and p["idx"]==h["idx"] and
                    p["date"]==r["date"] and p["direct_assay"]==r["assay"] and
                    bam[sample]["sex_call"]==r["sex"] and float(imp[sample]["frac_gp99"])>=.65 and
                    runs[sample]["study_accession"]==("PRJEB106907" if sample.endswith("TW")
                                                        else "PRJEB53475"), sample)
            extra=dict(accession=runs[sample]["study_accession"],run=runs[sample]["run_accession"],
                       coverage=bam[sample]["aut_cov_est"],gp99=imp[sample]["frac_gp99"])
        rows.append(dict(sample=sample,grave=a["grave"],age=a["estimated_age"],family=a["within_erfurt_family"],
                         stratum=a["subgroup"],**{k:r[k] for k in ("date","sex","build","assay","damage",
                         "mt","x","hapcon","review","warning")},**extra))
    eligible={p for p,r in people.items() if r["panel"]=="medieval" and "Erfurt" in r["site"]
              and meta[p.split(".")[0]]["subgroup"]=="Erfurt-ME"}
    require(eligible==set(PANEL),("comparison group",eligible))
    for _,child,parent,_ in PAIRS:
        require(any({r["a"],r["b"]}=={child,parent} and r["parent"]==parent
                    for r in t["families"]), "published parent")
    require(any({r["a"],r["b"]}=={SIS,SON} and "siblings" in r["family"] for r in t["families"]),
            "sibling")
    seg,=[r for r in t["network"] if {r["a"],r["b"]}=={SON,TARGET} and r["main"]=="1"]
    arc=t["intervals"][676]
    require(seg["ref"]=="06/678" and seg["chrom"]==arc["ch"]=="11" and
            {arc["iid1"],arc["iid2"]}=={SON,TARGET} and arc["ibd_type"]=="IBD1" and
            all(tuple(float(r[k]) for k in ("start_bp","end_bp","start_cm","end_cm"))==BP+CM
                for r in (seg,arc)),"fixed comparison")
    save(out/"identity.tsv",rows)
    return {p:int(q[p]["idx"]) for p in PEOPLE}


def load_panel(files,t,indices):
    with np.load(files["matrix"]) as z:
        ch,bp,tv,cm=(z[k] for k in ("chrom","bp37","is_tv","cm"))
        for a,r in zip((ch,bp,tv,cm),t["map"],strict=True):
            require(hashlib.sha256(a.tobytes()).hexdigest()==r["sha256"],"reference map")
        order=[indices[p] for p in PEOPLE]
        require(list(z["genetic_id"][order])==list(PEOPLE),"packed sample ids")
        small=z["packed_mat"][order]
    j=np.arange(len(ch))
    direct={p:((g[j//4]>>(6-2*(j%4)).astype("u1"))&3).astype("i1")
            for p,g in zip(PEOPLE,small,strict=True)}
    # The packed dosage counts copies of the first .snp allele.
    key=ch.astype("i8")*1_000_000_000+bp
    require(np.all(np.diff(key)>0),"canonical coordinates")
    part=np.zeros(len(key),"i1")
    with np.load(files["reserved"]) as z:
        loc=z["ch"].astype("i8")*1_000_000_000+z["bp"]
        idx=np.searchsorted(key,loc)
        require(np.all(np.diff(loc)>0) and np.array_equal(key[idx],loc) and
                np.array_equal(z["tv"],tv[idx]),"reserved coordinates")
        part[idx]=z["part"]
        people=[r["person"] for r in t["replay"] if r["panel"]=="medieval"]
        for p in IMPUTED:
            require(np.array_equal(z["g"][people.index(p)],direct[p][idx]),("reserved calls",p))
    for k,r in enumerate(t["partition"][1:],1):
        require((part==k).sum()==int(r["sites"]) and ((part==k)&tv).sum()==int(r["tv"]),"partitions")
    # Coordinate matching permits extra positions in the 2M source file.
    one,two = [np.zeros(len(ch),dtype="S1") for _ in range(2)]
    with files["snp"].open("rb") as f:
        for c in range(1,23):
            wanted = {int(bp[i]):i for i in np.flatnonzero(ch==c)}
            for line in f:
                _,chrom,_,base,a,b=line.split()
                if int(chrom)<c:
                    continue
                require(int(chrom)==c,"SNP order")
                i=wanted.pop(int(base),None)
                if i is not None:
                    require(a in (b"A",b"C",b"G",b"T") and b in (b"A",b"C",b"G",b"T")
                            and a!=b and ((a+b not in (b"AG",b"GA",b"CT",b"TC"))==tv[i]),
                            ("alleles",c,base,a,b))
                    one[i],two[i]=a,b
                if not wanted:
                    break
            require(not wanted,("SNP grid",c))
    return dict(ch=ch,bp=bp,cm=cm,tv=tv,direct=direct,part=part,first=one,second=two)


def align(c, path, x):
    pos_idx=np.flatnonzero(x["ch"]==c)
    with h5py.File(path) as h:
        names=list(h["samples"].asstr()[:])
        require(len(set(names))==len(names)==32 and set(IMPUTED)<=set(names),"HDF5 identities")
        b=h["variants/POS"][:]
        require(np.all(np.diff(b)>0),"HDF5 coordinates")
        _,m,j=np.intersect1d(x["bp"][pos_idx],b,return_indices=True)
        i=pos_idx[m]
        cm=h["variants/MAP"][:][j]*100
        # The very first point on 17 was extrapolated below zero in the HDF5 map.
        bad_map=(abs(x["cm"][i]-cm)>=.01)|(cm<0)
        expected=(b[j]==6689)&(c==17)
        require(np.array_equal(bad_map,expected) and
                np.all(x["cm"][i][bad_map]==0) and np.all(cm[bad_map]<0),"genetic map")
        r,a=h["variants/REF"][:][j],h["variants/ALT"][:][j]
        normal=(r==x["first"][i])&(a==x["second"][i])
        reverse=(a==x["first"][i])&(r==x["second"][i])
        keep=(normal^reverse)&~bad_map
        gp=h["calldata/GP"][:][j]
        require(np.isfinite(gp).all() and (gp>=0).all() and
                np.max(abs(gp.sum(axis=2)-1))<.01,"genotype probabilities")
        gt=h["calldata/GT"][:][j]
    dosage,prob,observed,hap={},{},{},{}
    for p in IMPUTED:
        g=gp[:,names.index(p)]
        dosage[p]=g.argmax(1).astype("i1")
        prob[p]=g.max(1)
        hap[p]=gt[:,names.index(p)]
    for p in PEOPLE:
        raw=x["direct"][p][i]
        observed[p]=np.where(normal&(raw<3),2-raw,raw)
    return dict(c=c,bp=b[j],cm=cm,tv=x["tv"][i],ref=r,alt=a,keep=keep,part=x["part"][i],
                dose=dosage,prob=prob,obs=observed,hap=hap,normal=normal,reverse=reverse,bad_map=bad_map)
