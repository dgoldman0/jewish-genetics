"""Rebuild compact study inputs from pinned public Git objects."""
import ast
import csv
from collections import Counter
from decimal import Decimal as D
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from subprocess import check_output

HERE = Path(__file__).resolve().parent
OUT, WORK = HERE/"outputs", HERE/"work"
REV = "bb19bd232d103fe3ea27745ee17fce090214945c"
PUBLIC = "AADR v66.p1 doi:10.7910/DVN/FFIDCW, PRJEB107193, PRJEB53475, PRJEB106907, PRJEB55223"
MED = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/"
NEW = "modern_placement/10_network_update/"
OLD = "modern_placement/06_replay/outputs/"
CONTROL = {("I13869.AG","I14904.AG"):"Erfurt",("I14852.AG.TW","ROQ7"):"Tarrega_Erfurt",
           ("I33809.TW","I33893.TW"):"Hvar"}
FIELDS = "in_n in_tv in_diff in_diff_tv out_n out_tv out_diff out_diff_tv".split()
VOTES = ("check","audit")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path,rows):
    rows=list(rows)
    with path.open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pair(a,b):
    return tuple(sorted((a,b)))


def masked(c,x,y):
    return (c==6 and x<=35000000 and y>=25000000) or (c==8 and x<=13000000 and y>=7000000)


def prepare(out=OUT,work=WORK):
    out.mkdir(parents=True,exist_ok=True)
    prior=work/"original"/"work"
    prior.mkdir(parents=True,exist_ok=True)
    sources=[]
    def take(name, path, label=PUBLIC):
        dest=work/name
        data=check_output(["git","-C",str(HERE),"show",REV+":"+path])
        dest.write_bytes(data)
        sources.append(dict(file=path,revision=REV,accession=label,size_bytes=len(data),sha256=digest(dest)))
        return read(dest) if dest.suffix==".tsv" else data.decode()
    base=take("prior.tsv",NEW+"outputs/inputs.tsv")
    pins={x["file"]:x for x in base}
    matrix,=[x for x in base if x["revision"]=="public_cache"]
    sources.append(matrix)
    for name in ("common.py","measure.py"):
        take("original/"+name,NEW+name)
    for k,p in (("roster","medieval_jewish_kinship/outputs/historical_roster.tsv"),
                ("map","medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv"),
                *((s,OLD+s+".tsv") for s in (*VOTES,"partition"))):
        take("original/work/"+k+".tsv",p)
        require(sources[-1]["sha256"]==pins[p]["sha256"],k)
    original={r["key"]:r for r in take("archive.tsv",OLD+"inputs.tsv")}
    strata={r["recipient"]:r for r in take("population.tsv","modern_placement/01_medieval/outputs/recipients.tsv")}
    density=take("cent.py","medieval_jewish_kinship/stage4b_density_audit_and_fig7.py")
    regions,=[ast.literal_eval(n.value) for n in ast.parse(density).body
              if isinstance(n,ast.Assign) and getattr(n.targets[0],"id",None)=="CENTROMERES_GRCH37"]
    require(len(regions)==22 and sources[-1]["sha256"]==pins[sources[-1]["file"]]["sha256"],"centromeres")
    people=take("people.tsv",NEW+"outputs/people.tsv")
    later=take("later.tsv",NEW+"outputs/tracts.tsv")
    take("later_counts.tsv",NEW+"outputs/counts.tsv")
    for k in ("admitted","intervals","comparison"):
        take(k+".tsv",NEW+"network/"+k+".tsv","Public network 6eb5d8e")
    take("entries.tsv","modern_placement/08_single_seed/outputs/entries.tsv","Behar 2013 khazar3, Bray GSE23636")
    take("register.tsv","modern_placement/08_single_seed/outputs/participants.tsv","Behar 2013 khazar3, Bray GSE23636")
    for k in ("segments","pair_table"):
        take(k+".tsv",original[k]["source"],original[k]["accession"])
        require(sources[-1]["sha256"]==original[k]["sha256"],k)
    roster={x["genetic_id"]:x for x in read(prior/"roster.tsv")}
    ids={r["person"]:r for r in people}
    require(len(ids)==len({r["direct"] for r in people})==55,"identities")
    for p,r in ids.items():
        q=roster[r["direct"]]
        require(r["idx"]==q["idx"] and r["build"]=="GRCh37" and r["release"].lower()=="pass"
                and r["assay"]==q["data_type"] and r["full_date"]==q["full_date"]
                and D(r["mean_ce"])==D(q["date_ce"]) and int(r["eligible"])==(D(r["gp99"])>=D(".65")),
                "Review "+p)
        r["stratum"]=strata[p]["stratum"] if p in strata else q["group_id"]
        r["locality"]=strata[p]["site"] if p in strata else r["site"]
        require((p in strata)==(r["group"]=="06") and r["stratum"],"population register")
    save(out/"people.tsv",people)
    med={p for p,r in ids.items() if r["role"]=="medieval"}
    inventory={pair(r["iid1"],r["iid2"]):r for r in read(work/"pair_table.tsv")
               if {r["iid1"],r["iid2"]}<=med}
    require(len(med)==26 and set(inventory)==set(combinations(sorted(med),2)),"complete medieval pair list")
    history=[]
    for i,r in enumerate(read(work/"segments.tsv"),2):
        a,b=r["iid1"],r["iid2"]
        if pair(a,b) not in inventory or r["ibd_type"]!="IBD1" or D(r["length_cm"])<8:
            continue
        history.append(dict(ref="06/"+str(i),stage="06",kind="MEDIEVAL",left=a,right=b,chrom=r["ch"],
                            **{k:r[k] for k in ("start_bp","end_bp","start_cm","end_cm","length_cm")},
                            markers=r["n_snps"],coverage="1"))
    for threshold in (8,12):
        n=Counter(pair(x["left"],x["right"]) for x in history if D(x["length_cm"])>=threshold)
        require(all(n[p]==int(r["n_ibd1_ge"+str(threshold)]) for p,r in inventory.items()),"pair counts")
    catalog=[]
    for x in history+later:
        a,b=x["left"],x["right"]
        c,l,h=(int(x[k]) for k in ("chrom","start_bp","end_bp"))
        length=D(x["end_cm"])-D(x["start_cm"])
        require(abs(length-D(x["length_cm"]))<D(".00051") and 0<l<h and length>=6, x["ref"])
        ca,cb=regions[c]
        hard=masked(c,l,h)
        blocked=hard or (l<=cb+2000000 and h>=ca-2000000)
        clean=(not blocked and int(x["markers"])>=220*length)
        if x["stage"]!="06":
            require(int(x["clean"])==clean and int(x["masked"])==blocked,"later filter")
        group="medieval" if x["stage"]=="06" else "cross" if x["kind"]=="CROSS_ERA" else "other"
        control=CONTROL.get(pair(a,b),"none")
        include=clean and x["coverage"]=="1" and (group!="other" or control!="none")
        catalog.append(dict(ref=x["ref"],series=group,left=a,right=b,chrom=c,start_bp=l,end_bp=h,
                            start_cm=x["start_cm"],end_cm=x["end_cm"],length_cm=str(length),markers=x["markers"],
                            coverage=x["coverage"],hard=int(hard),clean=int(clean),control=control,
                            include=int(include),minimum=12 if length>=12 else 8 if group=="medieval" else 6))
    save(out/"catalog.tsv",catalog)
    save(out/"inputs.tsv",sources)


if __name__=="__main__":
    prepare()
