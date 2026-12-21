"""Pin the prior searches, public genotype inputs, annotation review and named entries."""
import sys
from pathlib import Path
import csv
import hashlib
import subprocess

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent.parent), str(ROOT / "work/source/study_paths")]
from study_paths import stage_support, check_revision, current, registered_metadata

REPO = ROOT.parents[1]
OUT,WORK,SRC = ROOT/"outputs",ROOT/"work",ROOT/"work/source"
BASE = "f7cb9583013994a2686cc9d26ad0516e5e89cfc6"
PLAN = "aafea97c9102f1f2be8ecda684def95c2834d9a8"
SUPPLEMENT = "287c5d743c62e8e49fadaacbc35fb2ae358aa619"
FAMILIES = "57c6e7d1e27f0c2f5502d918becf12aa3720441d"
LO,MID,HI = 51.25,52.75,54.25
PAIR = ("I14820","I14844")
NAMES = ("I13869.AG","I14851.AG","I14904.AG")
B = "modern_placement/04_backward/outputs/"
P = "modern_placement/08_single_seed/outputs/"
E = "eastern_mediterranean/"
H = E+"09_marmara_chr18/outputs/"
F = E+"10_marmara_reads/outputs/"
D = "diaspora_survey/outputs/"
T = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/"
M = "modern_placement/06_replay/outputs/"
N = "modern_placement/10_network_update/network/"
INC = "modern_placement/07_incremental/outputs/"
FILES = dict(past=B+"inputs.tsv",quality=B+"quality.tsv",entries=P+"entries.tsv",participants=P+"participants.tsv",
             locks=P+"modern_lock.tsv",network="modern_placement/11_calibration/outputs/people.tsv",
             intervals="modern_placement/10_network_update/outputs/tracts.tsv",
             regional=H+"regional.tsv",known=H+"assignments.tsv",anatolia=H+"people.tsv",sources=H+"inputs.tsv",
             survey=D+"people.tsv",dates=D+"dates.tsv",aliases=D+"raw_identity.tsv",burial_ids=D+"burials.tsv",
             reads=F+"inputs.tsv",conflicts=F+"conflicts.tsv")
for person in PAIR:
    FILES[person] = F+person+"_qc.tsv"
FILES.update(catalog="modern_placement/11_calibration/outputs/catalog.tsv",
             raw_medieval=T+"outputs/ancibd_segments.tsv",base_people=M+"people.tsv",
             baseline_check=M+"check.tsv",baseline_audit=M+"audit.tsv",new_roots=INC+"additions.tsv",
             queue=INC+"queue.tsv",nominations=P+"review.tsv",windows=B+"windows.tsv",
             seeds=B+"seeds.tsv",paths=B+"paths.tsv",released=N+"comparison.tsv",new_links=N+"admitted.tsv",
             retired=N+"retired.tsv",routes=N+"intervals.tsv")
GENOMES = "1000 Genomes phase 3 GRCh37"
TE = "PRJEB107193 PRJEB53475 TE32 GLIMPSE2 GRCh37"
REF = "shared_public/refs/1000g_phase3_b37/ALL.chr18.biallelic_snps.bcf"
META = "shared_public/haproh_ref/1000g1240khdf5/all1240/meta_df_all.csv"
FIXED = [
    ("donors",GENOMES,REF,256493923,"33b144166f6729eda14beb1de184df44df6c3464f933333670a0c63e92e07cae"),
    ("donor_idx",GENOMES,REF+".csi",52899,"62d145e155afb1f2cdda243d56970cfcaa7d136be0caa568cd2f0b0b52193b37"),
    ("meta",GENOMES,META,40085,"e89714e21c788c22487982468fd5ed3ac19d38d40a8709be165436422f062a72"),
    ("diploid",TE,"te32.chr18.bcf",122962358,"b55efd39a5dfeb09c45e0c94ba0a4f45a5b64493a2de52a9e1a7039291fbbbb9"),
    ("diploid_idx",TE,"te32.chr18.bcf.csi",50095,"0f8a48638c098e73bf7bf52584c81e1f4aa0414be3b168682520c6e2319a40cf")]


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def source(k):
    return rows(SRC/(k+".tsv"))


def save(path,data,fields=None):
    data = list(data)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fields or list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify(path,r):
    check(registered_metadata(path)==(int(r["size_bytes"]), r["sha256"]),path)


def overlap(entries):
    matches = []
    for r in entries:
        if r["chrom"]!="18":
            continue
        lo,hi = max(LO,float(r["start_cm"])),min(HI,float(r["end_cm"]))
        if hi>lo:
            matches.append({**{k:r[k] for k in ("seed","window","a","b","id","start_cm","end_cm","start_bp","end_bp")},
                            "lo":lo,"hi":hi,"length":hi-lo})
    check(tuple(r["id"] for r in matches)==NAMES and
          [r["length"] for r in matches]==[1.75,3.,1.25],"Frozen overlapping entries")
    return matches


def stage(root):
    pins = []
    src = root/"work/source"
    stage_support(src, ROOT)
    out = root/"outputs"
    src.mkdir(parents=True,exist_ok=True)
    def add(k,kind,source,version,path,size,digest):
        pins.append(dict(key=k,kind=kind,source=source,revision=version,file=path,size_bytes=size,sha256=digest))
    def take(k,name,rev=BASE,copy=False):
        path = REPO/current(name)
        data = subprocess.check_output(["git","-C",str(REPO),"show",rev+":"+name])
        digest = check_revision(path, data)
        add(k,"repo","jewish-genetics",rev,name,len(data),digest)
        if copy:
            (src/(k+".tsv")).write_bytes(data)
    take("design",str((ROOT/"DESIGN.md").relative_to(REPO)),PLAN)
    take("supplement",str((ROOT/"SUPPLEMENT.md").relative_to(REPO)),SUPPLEMENT)
    take("families",str((ROOT/"FAMILIES.md").relative_to(REPO)),FAMILIES)
    take("pedigrees",T+"README.md")
    take("regions","medieval_jewish_kinship/stage4b_density_audit_and_fig7.py")
    take("catalog_code","modern_placement/11_calibration/inputs.py")
    for script in ("stage4b_roman_imputation_ancibd.py","stage4d_discovery_leads_imputation.py"):
        take(script,"medieval_jewish_kinship/"+script)
    for k,path in FILES.items():
        take(k,path,copy=True)
    for path in ("modern_placement/03_blind/arrays.py","modern_placement/04_backward/prepare.py",
                 "modern_placement/04_backward/history.py",E+"09_marmara_chr18/core.py",
                 E+"09_marmara_chr18/carriers.py",E+"10_marmara_reads/extract.py"):
        take(Path(path).stem+"_prior",path)
    def get(k):
        return rows(src/(k+".tsv"))
    for r in get("past"):
        k = r["key"]
        if r["location"]=="cache":
            add(k,"cache",r["accession"],"pinned",r["source"],r["size_bytes"],r["sha256"])
        elif k in ("roster","people","burials","retained","labels"):
            verify(REPO/current(r["source"]),r)
            take(k,r["source"],copy=True)
    for k,origin,name,n,h in FIXED:
        add(k,"cache" if k in ("donors","donor_idx","meta") else "imputed",origin,"pinned",name,n,h)
    for r in get("sources"):
        if r["file"] in ("map.npz","I14820.npy","I14844.npy"):
            add(r["file"],"earlier",r["source"],r["revision"],r["file"],r["size_bytes"],r["sha256"])
    for person in PAIR:
        r, = get(person)
        add(person+"_18","counts","PRJEB54831",BASE,person+"_18.npz",r["size_bytes"],r["sha256"])
    for r in get("locks"):
        if r["file"] in ("AA.npz","BB.npz"):
            name = r["file"]
            add(name[:2],"prepared","08_single_seed",BASE,name,
                {"AA.npz":184077540,"BB.npz":46843344}[name],r["sha256"])
    save(out/"entries.tsv",overlap(get("entries")))
    check(not any(r["chrom"]=="18" and float(r["start_cm"])<HI and float(r["end_cm"])>LO
                  for r in get("intervals")),"Overlap in previous historical tracts")
    for p in rows(ROOT/"extra_pins.tsv"):
        add(p["key"],"cache",p["source"],"pinned",p["file"],p["size_bytes"],p["sha256"])
    for f in [*sorted(ROOT.glob("*.py")),ROOT/"extra_pins.tsv",out/"entries.tsv"]:
        name = f.name if f.parent==ROOT else "outputs/entries.tsv"
        add(name,"local","jewish-genetics","deposited",name,*registered_metadata(f))
    check(len(pins)==len({p["key"] for p in pins}),"Manifest keys")
    save(out/"inputs.tsv",pins)


def files(args):
    paths = {}
    for r in rows(OUT/"inputs.tsv"):
        k,t = r["key"],r["kind"]
        if t=="local":
            p = ROOT/r["file"]
        elif t=="repo":
            if not r["file"].endswith(".tsv"):
                continue
            p = SRC/(k+".tsv")
        elif t=="earlier":
            p = (args.woman if k=="I14820.npy" else args.infant)/r["file"]
        else:
            p = getattr(args,t)/r["file"]
        verify(p,r)
        paths[k] = p
    return paths


if __name__=="__main__":
    stage(ROOT)
