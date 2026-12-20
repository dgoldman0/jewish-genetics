"""Stage immutable public inputs and check the three published Ottoman-period records."""
import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
OUT = ROOT/"outputs"
SOURCE = ROOT/"work"/"source"
EARLY = ROOT.parent/"02_historical_search"/"outputs"
LAST = ROOT.parent/"08_iznik_infant"/"outputs"
FIRST = ROOT.parent/"07_erfurt_zeytinliada"/"outputs"
PRIOR = "93734d221e301eb30699c6a702b13829db9297c5"
PLAN = "978906ad6b9555c01733ea8341d00fdb9b3dfff6"
SLIDING = "7bf47849a35415390078175f1f0a77c58695a0a3"
WOMAN, INFANT, BOY = TRIO = ("I14820.AG","I14844.AG","I14823.AG")
NAMES = ("mixed","regional")
MAP_SHA = "e686b86dbc25d98085f5db10b14ca08a4c272c2fa5901966a044e731d54da6af"


def check(ok, what):
    if not ok:
        raise ValueError(what)


def rows(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path, data):
    data = list(data)
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("w",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify(path, pin):
    check(path.stat().st_size==int(pin["size_bytes"]) and sha(path)==pin["sha256"],path)


def make_people():
    history = {r["id"]:r for r in rows(EARLY/"people.tsv")}
    survey = {r["genetic_id"]:r for r in rows(REPO/"diaspora_survey/outputs/people.tsv")}
    fam = {r["id"]:r["family"] for r in rows(ROOT.parent/"04_erfurt_connections/outputs/families.tsv")}
    late = {r["id"] for r in rows(EARLY/"late/status.tsv")}
    people = [i for i in fam if history[i]["region"]=="Anatolia"]
    check(len(people)==90 and len(set(people)&late)==41 and set(TRIO)<=late,"Anatolia")
    omit = {fam[i] for i in late}
    refs = {}
    for label,clean in (("earlier",True),("expanded",False)):
        chosen = {}
        for i in sorted(people,key=lambda i:(-int(history[i]["snps1240k"]),i)):
            if fam[i] not in omit and (not clean or history[i]["review"]=="none"):
                chosen.setdefault(fam[i],i)
        refs[label] = set(chosen.values())
    check([len(g) for g in refs.values()]==[31,46],"Reference families")
    result = []
    for i in people:
        h,s = history[i],survey[i]
        keys = "master_id full_date assay sex snps1240k review build release mt x hapcon source".split()
        check(all(h[k]==s[k] for k in keys) and h["damage"]==s["damage_estimate"],i)
        check(h["exclude"]=="none" and h["release"]=="Pass" and h["build"]=="GRCh37",i)
        check((i in late)==(1000<=float(h["mean_ce"])<=1850),i)
        check((i.endswith(".SG") and h["assay"]=="Shotgun") or
              (i.endswith(".AG") and h["assay"]=="1240k") or
              (i.endswith(".AG.TW") and h["assay"]=="1240k,Twist1.4M"),i)
        role = "earlier" if i not in late else "source" if i in TRIO[:2] else "boy" if i==BOY else "query"
        result.append(dict(id=i,role=role,family=fam[i],site=h["site"],date_basis=s["basis"],
                           lo=s["lo"],hi=s["hi"],**{k:h[k] for k in keys},damage=h["damage"],
                           library=h["library"],warning=h["warning"],accession=h["accession"],
                           **{k:int(i in group) for k,group in refs.items()}))
    return result


def workbook(path, people):
    with ZipFile(path) as z:
        s = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    for n,i in enumerate(TRIO,776):
        p, = [r for r in people if r["id"]==i]
        row, = [r for r in sheet.findall(".//{*}row") if r.attrib["r"]==str(n)]
        d = {}
        for c in row.findall("{*}c"):
            v = c.findtext("{*}v","")
            d[c.attrib["r"].rstrip("0123456789")] = s[int(v)] if v and c.get("t")=="s" else v
        check((d["A"],d["K"],d["U"],d["AG"])==(p["master_id"],p["full_date"],p["sex"],"PASS")
              and d["Q"].lower()==p["assay"] and p["date_basis"]=="direct" and p["review"]=="none",i)
        yield dict(id=i,row=n,code=d["C"],age=d["D"],date=d["K"],sex=d["U"],assessment=d["AG"],
                   study_kinship=d["V"],mt_lineage=d["Z"],source=p["source"])


def prepare(folder, kinship, arc):
    stage = folder/"work/source"
    dest = folder/"outputs"
    stage.mkdir(exist_ok=True,parents=True)
    pins = []
    def pin(source,rev,file,size,digest):
        pins.append(dict(source=source,revision=rev,file=str(file),size_bytes=size,sha256=digest))

    files = [(ROOT/"DESIGN.md",None),(ROOT/"SLIDING.md",None),
             (EARLY/"people.tsv",None),(EARLY/"late/status.tsv",None),
             (EARLY/"late/direct/pairs.tsv",None),(REPO/"diaspora_survey/outputs/people.tsv",None),
             (ROOT.parent/"04_erfurt_connections/outputs/families.tsv",None),
             (ROOT.parent/"03_interval_validation/counts.py",None),
             (FIRST/"I14820_qc.tsv",None),(LAST/"I14844_qc.tsv",None),
             (FIRST/"I14820_files.tsv",None),(LAST/"I14844_files.tsv",None),
             (LAST/"inputs.tsv",None),(LAST/"zeytinliada/references.tsv","references.tsv"),
             (LAST/"reserved.tsv","reserved.tsv"),
             (LAST/"zeytinliada_18_49.0_59.5/conflicts.tsv","conflicts.tsv")]
    for path,local in files:
        name = str(path.relative_to(REPO))
        rev = {"DESIGN.md":PLAN,"SLIDING.md":SLIDING}.get(path.name,PRIOR)
        data = subprocess.check_output(["git","-C",str(REPO),"show",rev+":"+name])
        check(data==path.read_bytes(),path)
        pin("jewish-genetics",rev,name,len(data),sha(path))
        if local:
            (stage/local).write_bytes(data)
    previous = rows(LAST/"inputs.tsv")
    for name in ("late/panel.npz","wide/panel.npz","wide/pilot.snp","v66.p1_2M_compatibility.aadr.patch.PUB.snp",
                 "v66.p1_1240K.aadr.PUB.anno","03_adaptive_kinship/pedigree_model.py",
                 "DataS1(individuals.with.newly.reported.data).xlsx"):
        p, = [r for r in previous if r["file"]==name]
        pins.append(p)
        if name.endswith(".py"):
            lib = stage/Path(name).name
            lib.write_bytes(subprocess.check_output(["git","-C",str(kinship),"show",p["revision"]+":"+name]))
            verify(lib,p)
        if name.endswith(".xlsx"):
            verify(arc,p)
    pin("08_iznik_infant",PRIOR,"map.npz",34033190,MAP_SHA)
    for i,place in ((WOMAN,FIRST),(INFANT,LAST)):
        k = i.split(".")[0]
        record, = rows(place/(k+"_qc.tsv"))
        pin(place.parent.name,PRIOR,k+".npy",14922500,record["counts_sha256"])
        bam, = [r for r in rows(place/(k+"_files.tsv")) if r["url"].endswith(".bam")]
        pin(bam["project"],bam["run"],Path(bam["url"]).name,bam["size_bytes"],bam["sha256"])
    for path in sorted(ROOT.glob("*.py")):
        pin("jewish-genetics","deposited",path.name,path.stat().st_size,sha(path))
    people = make_people()
    save(dest/"people.tsv",people)
    save(dest/"burials.tsv",workbook(arc,people))
    for file in ("people.tsv","burials.tsv"):
        path = dest/file
        pin("jewish-genetics","deposited","outputs/"+file,path.stat().st_size,sha(path))
    save(dest/"inputs.tsv",pins)
    print("Checked 90 Anatolian records and the three Southern Arc rows.")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kinship",type=Path)
    ap.add_argument("workbook",type=Path)
    a = ap.parse_args()
    prepare(ROOT,a.kinship,a.workbook)
