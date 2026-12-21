"""Prepare frozen public inputs locally. Keep all large files on the worker."""
import csv
from hashlib import file_digest
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent.parent), str(ROOT / "work/source/study_paths")]
from study_paths import stage_support, check_revision, current, registered_metadata

OUT, WORK = ROOT/"outputs", ROOT/"work"
SRC = WORK/"source"
OLD = SRC/"eleven"
sys.path.insert(0, str(OLD))
BASE = "42af358b694498bae18650cb247dadc06c4c18f0"
PLAN = "675a2ab8e78dcd989bc5f69bc2e0261f3c47d1bd"
E = "eastern_mediterranean/"
T = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/"
A, B = E+"11_marmara_network/", E+"12_dobric_marmara/"
D = "I26709.AG"
R, F = "ROQ7", "I14852.AG.TW"


def check(v, msg):
    if not v:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as fp:
        return list(csv.DictReader(fp,delimiter="\t"))


def save(path,data,fields=None):
    x = list(data)
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("w",newline="",encoding="utf8") as fp:
        w = csv.DictWriter(fp,fields or list(x[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(x)


def digest(path,alg="sha256"):
    with path.open("rb") as f:
        return file_digest(f,alg).hexdigest()


def verify(path,r):
    check(registered_metadata(path)==(int(r["size_bytes"]), r["sha256"]),path)


def stage(dest=ROOT):
    repo = ROOT.parents[1]
    stage_support(dest/"work/source", ROOT)
    pins = []
    def pin(k,t,ref,ver,f,size,sha):
        pins.append(dict(key=k,kind=t,source=ref,revision=ver,file=f,size_bytes=size,sha256=sha))
    def emit(name,data):
        f = dest/name
        f.parent.mkdir(parents=True,exist_ok=True)
        f.write_bytes(data)
    def prior(k,name,local=None,rev=BASE):
        data = subprocess.check_output(["git","-C",str(repo),"show",rev+":"+name])
        f = repo/current(name)
        h = check_revision(f, data)
        pin(k,"repo","jewish-genetics",rev,name,len(data),h)
        if local:
            emit("work/source/"+local,data)
    prior("plan",E+"13_dobric_links/DESIGN.md",rev=PLAN)
    prior("diagnostics",E+"13_dobric_links/DIAGNOSTICS.md",rev="a0fa7af145521bf4be23bc47744125617cecbad2")
    rev = "aa98e17b6902655c77ea01612da5e41bef42733a"
    prior("read_plan",E+"13_dobric_links/READS.md",rev=rev)
    prior("read_archive",E+"13_dobric_links/venosa_archive.tsv",rev=rev)
    prior("venosa_qc","medieval_jewish_kinship/outputs/stage4b_imputation_qc.tsv","venosa_qc.tsv")
    prior("venosa_prev","medieval_jewish_kinship/outputs/stage4b_inputs.tsv","venosa_prev.tsv")
    for f in ("counter.cpp","extract.py","materials.py","fetch.py","differences.py"):
        prior("counter_"+f,E+"10_marmara_reads/"+f,"ten/"+f)
    prior("selection_plan",E+"13_dobric_links/SELECTION.md",rev="b4abeef78fafced08fb2c2fa4b21d21e3f7936b6")
    prior("original",A+"outputs/inputs.tsv","eleven/outputs/inputs.tsv")
    for r in rows(repo/A/"outputs/inputs.tsv"):
        k,t,f = r["key"],r["kind"],r["file"]
        if t=="repo":
            if f.endswith(".tsv"):
                verify(repo/current(f),r)
                prior("old_"+k,f,"eleven/work/source/"+k+".tsv")
        elif t=="local":
            verify(repo/A/f,r)
            prior("old_"+k,A+f,"eleven/"+f)
        else:
            pins.append(r)
    for key in ("maxima","extra_maxima","extra","direct","imputed","AA","BB","network"):
        prior("previous_"+key,A+"outputs/"+key+".tsv",key+".tsv")
    for key in ("files","people","counts","direct","inputs"):
        prior("dobric_"+key,B+"outputs/"+key+".tsv","dobric_"+key+".tsv")
    for key,f in dict(manifest=T+"ena_manifest.tsv",legacy=T+"outputs/inputs.tsv",
                      family=T+"outputs/roq7_i14852_verified_tracts.tsv",
                      early=T+"outputs/ancibd_segments.tsv",
                      quality=T+"outputs/bam_qc_damage.tsv",
                      first="medieval_jewish_kinship/outputs/stage4b_tracts_verified.tsv",
                      verdict="modern_placement/10_network_update/outputs/segments.tsv",
                      candidates="modern_placement/10_network_update/outputs/tracts.tsv").items():
        prior(key,f,key+".tsv")
    prior("archive",B+"archive.tsv","archive.tsv")
    prior("download",E+"08_iznik_infant/prepare.py","prepare.py")
    prior("acquisition",B+"acquire.py","acquire.py")
    def old(k):
        return rows(dest/"work/source"/(k+".tsv"))
    for r in rows(ROOT/"reference.tsv"):
        ref = ("PRJEB107193 PRJEB53475 TE32 GLIMPSE2" if r["key"].startswith("te") else
               "1000 Genomes phase 3" if r["key"].startswith("donor") else "1000 Genomes hs37d5")
        pin(r["key"],"cache",ref,"GRCh37",r["file"],r["size_bytes"],r["sha256"])
    c, = old("dobric_counts")
    pin("dob18","dobric","ERR12121239",BASE,"I26709_18.npz",c["size_bytes"],c["sha256"])
    transfers = old("dobric_files")
    for r in old("manifest"):
        if r["sample_id"]!=R:
            continue
        run = r["run_accession"]
        a, = [s for s in old("legacy") if run in s["public_dataset"]]
        check(r["bytes"]==a["bytes"] and r["md5"] in a["note"],run)
        transfers.append(dict(person=R,project=r["study_accession"],sample=r["indiv_id"],run=run,
                              library=r["library_name"],url=r["url"],size_bytes=r["bytes"],
                              md5=r["md5"],sha256=a["sha256"]))
    check(len(transfers)==4 and sum(int(r["size_bytes"]) for r in transfers)==1153142879,"Transfer total")
    for r in transfers:
        pin(Path(r["url"]).name,"transfer",r["project"],r["run"],r["url"],r["size_bytes"],r["sha256"])
    save(dest/"outputs/archive.tsv",transfers)
    for name,file,n,h in (("venosa.zip","sciadv.abi7673_tables_s1_to_s4.zip",660754,
                           "a031463b7951b8395f79b2d297e34f4d8a58bfe8fbc42db7d9c6164bf38554bb"),
                          ("venosa.pdf","sciadv.abi7673_sm.pdf",970232,
                           "2aed17f43e9c22c4095acfeda83b5ad7cb171ad2931332e33bc6d1582f06dd94")):
        verify(WORK/name,dict(size_bytes=n,sha256=h))
        pin(name,"publication","10.1126/sciadv.abi7673","PMC8462907.1",file,n,h)
    from publication import context
    context(dest/"work/source",ROOT,dest/"outputs")
    for name in ("I26709","ROQ7","VEN015"):
        f = OUT/(name+"_counts.tsv")
        if f.exists():
            rec, = rows(f)
            region = "chromosome 18" if name=="VEN015" else "chromosome 1 interval"
            ident = {"I26709":"ERR12121239","ROQ7":"ERR16914983 ERR16914984","VEN015":"ERR6437061"}[name]
            pin("counts_"+name,"derived",ident,region,name+("_18" if name=="VEN015" else "")+".npz",
                rec["size_bytes"],rec["sha256"])
    if (OUT/"venosa_files.tsv").exists():
        for r in rows(OUT/"venosa_files.tsv"):
            pin(Path(r["url"]).name,"transfer",r["project"],r["run"],r["url"],r["size_bytes"],r["sha256"])
    for f in [*sorted(ROOT.glob("*.py")),ROOT/"reference.tsv"]:
        pin(f.name,"local","jewish-genetics","deposited",f.name,*registered_metadata(f))
    check(len({p["key"] for p in pins})==len(pins),"Duplicate keys")
    save(dest/"outputs/inputs.tsv",pins)


if __name__=="__main__":
    stage()
