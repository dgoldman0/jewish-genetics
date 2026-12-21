"""Bind the source publications, public data, analysis versions and earlier result."""
import sys
import csv
from hashlib import file_digest
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent.parent), str(ROOT / "work/source/study_paths")]
from study_paths import stage_support, check_revision, current, registered_metadata

REPO = ROOT.parents[1]
OUT,WORK = ROOT/"outputs",ROOT/"work"
SRC = WORK/"source"
BASE = "06074ad973349bfe8a139ce8b3f0321e016ee713"
PLAN = "1c86308d8466ab74617ca41ac7aa352ce447ef71"
EXTRA = "29088b482d4b16150ead3617e15724ed2e5fe412"
E = "eastern_mediterranean/"
TEN = E+"10_marmara_reads/"
ELEVEN = E+"11_marmara_network/"
K = "medieval_jewish_kinship/outputs/"
BAM = "I26709.1240k.bam"
PEOPLE = ("I14820","I14844","I26709")
FILES = dict(prior=ELEVEN+"outputs/inputs.tsv",screen=ELEVEN+"outputs/extra.tsv",
             arm=ELEVEN+"outputs/template.tsv",regions=ELEVEN+"outputs/coordinates.tsv",
             samples=TEN+"outputs/people.tsv",archive=K+"stage4b_inputs.tsv",
             earlier_qc=K+"stage4b_imputation_qc.tsv",public="diaspora_survey/outputs/inputs.tsv",
             register="diaspora_survey/outputs/people.tsv",
             quality="modern_placement/11_calibration/outputs/people.tsv")
for key in ("fetch.py","extract.py","materials.py","counter.cpp","differences.py"):
    FILES["ten/"+key] = TEN+key
for key in ("model.py","predictions.py","materials.py","calibrate.py"):
    FILES["eleven/"+key] = ELEVEN+key
FILES["prepare.py"] = E+"08_iznik_infant/prepare.py"


def check(ok,key):
    if not ok:
        raise ValueError(key)


def sha(path,algorithm="sha256"):
    with path.open("rb") as fp:
        return file_digest(fp,algorithm).hexdigest()


def verify(path,r):
    check(registered_metadata(path)==(int(r["size_bytes"]), r["sha256"]),path)


def rows(f):
    with f.open(encoding="utf-8-sig",newline="") as fp:
        return list(csv.DictReader(fp,delimiter="\t"))


def save(path,data,fields=None):
    data = list(data)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf8",newline="") as fp:
        w = csv.DictWriter(fp,fields or list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def sample(path):
    with ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        table = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        result = {}
        for c in table.find(".//{*}row[@r='85']").findall("{*}c"):
            v = c.find("{*}v")
            if v is not None:
                result[c.get("r")[:-2]] = strings[int(v.text)] if c.get("t")=="s" else v.text
    return result


def filename(k):
    return k if "/" in k or k.endswith(".py") else k+".tsv"


def source(k):
    return rows(SRC/filename(k))


def metadata(records,x):
    dob, = [r for r in records("register") if r["master_id"]=="I26709"]
    check((x["A"],x["B"],x["E"],x["Q"],x["T"])==
          (dob["master_id"],"G 8",dob["full_date"],dob["sex"],dob["mt"]),"Data S2 row 85")
    check(dob["skeletal_code"]=="G 8 (P9163)" and x["H"]=="Fetus; 34-40 wks." and
          x["N"]=="1" and x["C"]=="petrous" and x["J"]=="Dobrić necropolis, Trogir","Specimen")
    prior, = [v for v in records("quality") if v["person"]=="I26709.AG"]
    check(all(prior[k]==dob[k] for k in ("full_date","sex","mt","assay","build","release","review")
              if k in prior) and prior["damage"]==dob["damage_estimate"],"Quality record")
    fields = ("master_id","full_date","sex","assay","library","build","release","mt","x","hapcon","review","source")
    data = [dict(**{k:r[k] for k in fields},site=r["site"],age=r["age"],row=r["row"],code=r["code"],
                 damage=r["damage"],basis=r["date_basis"]) for r in records("samples")]
    data.append(dict(**{k:dob[k] for k in fields},site=x["J"],age=x["H"],row=85,code=x["B"],
                     damage=dob["damage_estimate"],basis=dob["basis"]))
    check(tuple(r["master_id"] for r in data)==PEOPLE and all(
          (r["build"],r["release"],r["assay"],r["library"],r["review"])==
          ("GRCh37","Pass","1240k","ds.half","none") for r in data),"Three capture libraries")
    return data


def stage(root):
    src = root/"work/source"
    out = root/"outputs"
    stage_support(src, ROOT)
    pins = []
    def add(k,kind,reference,revision,path,n,digest):
        pins.append(dict(key=k,kind=kind,source=reference,revision=revision,file=path,size_bytes=n,sha256=digest))
    def frozen(k,path,rev=BASE,copy=True):
        f = REPO/current(path)
        data = subprocess.check_output(["git","-C",str(REPO),"show",rev+":"+path])
        digest = check_revision(f, data)
        add(k,"repo","jewish-genetics",rev,path,len(data),digest)
        if copy:
            target = src/filename(k)
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(data)
    frozen("plan",str((ROOT/"DESIGN.md").relative_to(REPO)),PLAN,False)
    frozen("diagnostics",str((ROOT/"DIAGNOSTICS.md").relative_to(REPO)),EXTRA,False)
    frozen("conflicts",TEN+"outputs/conflicts.tsv")
    for k,f in FILES.items():
        frozen(k,f)
    def get(k):
        return rows(src/filename(k))
    p, = [r for r in get("public") if r["file"]=="balkans.xlsx"]
    f = REPO/"diaspora_survey/work"/p["file"]
    verify(f,p)
    add("publication","publication",p["accession"],p["revision"],p["file"],p["size_bytes"],p["sha256"])
    save(out/"people.tsv",metadata(get,sample(f)))
    arc, = [r for r in get("archive") if r["genetic_id"]=="I26709.AG"]
    bam,idx = rows(ROOT/"archive.tsv")
    check((bam["project"],bam["run"],bam["size_bytes"],bam["md5"],bam["url"].split("://")[1])==
          (arc["study"],arc["run_accession"],arc["bytes"],arc["md5"],arc["url"].split("://")[1]),"Accession")
    check(idx["url"]==bam["url"]+".bai","Index")
    for r in get("prior"):
        k = r["key"]
        if k in ("snp","anno","grid_18","donors","donor_idx","meta","extra_I26709.AG",
                 "map.npz","I14820_18","I14844_18") or (k.startswith("grid_") and int(k[5:])<18):
            add(k,r["kind"],r["source"],r["revision"],r["file"],r["size_bytes"],r["sha256"])
    for r in rows(OUT/"files.tsv") if (OUT/"files.tsv").exists() else []:
        add(Path(r["url"]).name,"transfer",r["run"],r["project"],r["url"],r["size_bytes"],r["sha256"])
    if (OUT/"counts.tsv").exists():
        count, = rows(OUT/"counts.tsv")
        add("dobric_counts","derived","ERR12121239","chromosome 18","I26709_18.npz",
            count["size_bytes"],count["sha256"])
    for f in [*sorted(ROOT.glob("*.py")),ROOT/"archive.tsv",out/"people.tsv"]:
        name = "outputs/"+f.name if f==out/"people.tsv" else f.name
        add(name,"local","jewish-genetics","deposited",name,*registered_metadata(f))
    check(len({p["key"] for p in pins})==len(pins),"Identifiers")
    save(out/"inputs.tsv",pins)


def files(cache,infant,counts):
    paths = {}
    for r in rows(OUT/"inputs.tsv"):
        k,t = r["key"],r["kind"]
        if t=="local":
            f = ROOT/r["file"]
        elif t=="repo" and k not in ("plan","diagnostics"):
            f = SRC/filename(k)
        elif t in ("cache","earlier","counts"):
            f = {"cache":cache,"earlier":infant,"counts":counts}[t]/r["file"]
        else:
            continue
        verify(f,r)
        paths[k] = f
    return paths


if __name__=="__main__":
    stage(ROOT)
