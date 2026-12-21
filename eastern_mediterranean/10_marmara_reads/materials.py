"""Identify the original nuclear captures, markers and exploratory follow-up decisions."""
import sys
import hashlib
import subprocess
import csv
from pathlib import Path

from fetch import ROOT, OUT, SOURCE, PEOPLE

sys.path[:0] = [str(ROOT.parent.parent), str(ROOT / "work/source/study_paths")]
from study_paths import stage_support, check_revision, registered_metadata

REPO = ROOT.parents[1]
BASE = "529c4b2f6449a0b02557f749d8ca76257e30916e"
DESIGN = "9eee919023ae0738551c4f3318171b157423d378"
GRID = "003616a78924a470514bb63a4c7296442edeb804"
STUDIES = [ROOT.parent/k/"outputs" for k in ("07_erfurt_zeytinliada","08_iznik_infant","09_marmara_chr18")]
CONFLICTS = STUDIES[1]/"zeytinliada_18_49.0_59.5/conflicts.tsv"
REGIONS = dict(first=(49.,54.25),best=(51.25,54.25),shoulder=(49.,51.25),second=(54.25,59.5),full=(49.,59.5))


def check(ok,what):
    if not ok:
        raise ValueError(what)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify(path,pin):
    check(registered_metadata(path)==(int(pin["size_bytes"]), pin["sha256"]),path)


def rows(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path,data,fields=None):
    data = list(data)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f,fields or list(data[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def stage(folder):
    dest = folder/"outputs"
    src = folder/"work/source"
    src.mkdir(exist_ok=True,parents=True)
    stage_support(src, ROOT)
    pins = []
    def take(path,local=False,revision=BASE):
        key = str(path.relative_to(REPO))
        data = subprocess.check_output(["git","-C",str(REPO),"show",revision+":"+key])
        digest = check_revision(path, data)
        pins.append(dict(source="jewish-genetics",revision=revision,file=key,size_bytes=len(data),sha256=digest))
        if local:
            (src/path.name).write_bytes(data)
    take(ROOT/"DESIGN.md",revision=DESIGN)
    take(ROOT/"CONTROL_GRID.md",revision=GRID)
    take(STUDIES[1].parent/"prepare.py",True)
    take(STUDIES[0].parent/"test_transfer.py",True)
    take(ROOT.parent/"04_erfurt_connections/bases.cpp")
    for k in ("inputs","people","burials","outcomes","read_scores"):
        take(STUDIES[2]/(k+".tsv"))
    take(CONFLICTS,True)
    prior = rows(STUDIES[2]/"inputs.tsv")
    pins.extend(v for v in prior if v["file"].endswith((".snp",".anno",".xlsx",".npy",".npz"))
                and not v["file"].endswith("panel.npz"))
    records = []
    for person,study in zip(PEOPLE,STUDIES[:2],strict=True):
        for key in ("files","groups","qc"):
            take(study/(person+"_"+key+".tsv"),True)
        for v in rows(study/(person+"_files.tsv")):
            pins.append(dict(source=v["project"],revision=v["run"],file=Path(v["url"]).name,
                             size_bytes=v["size_bytes"],sha256=v["sha256"]))
        meta, = [r for r in rows(STUDIES[2]/"people.tsv") if r["master_id"]==person]
        burial, = [r for r in rows(STUDIES[2]/"burials.tsv") if r["id"]==meta["id"]]
        check((meta["build"],meta["release"],meta["assay"],meta["library"],meta["review"])==
              ("GRCh37","Pass","1240k","ds.half","none") and meta["full_date"]==burial["date"]
              and meta["date_basis"]=="direct" and meta["accession"]=="ENA:PRJEB54831",person)
        records.append(dict(**meta,code=burial["code"],age=burial["age"],row=burial["row"]))
    save(dest/"people.tsv",records)
    for path in [*sorted(ROOT.glob("*.py")),ROOT/"counter.cpp",ROOT/"acquire.sh",dest/"people.tsv"]:
        name = "outputs/people.tsv" if path.name=="people.tsv" else path.name
        size, digest = registered_metadata(path)
        pins.append(dict(source="jewish-genetics",revision="deposited",file=name,
                         size_bytes=size,sha256=digest))
    save(dest/"inputs.tsv",pins)


def inputs():
    data = rows(OUT/"inputs.tsv")
    for r in data:
        if r["revision"]=="deposited":
            verify(ROOT/r["file"],r)
        elif r["source"]=="jewish-genetics" and (SOURCE/Path(r["file"]).name).exists():
            verify(SOURCE/Path(r["file"]).name,r)
    return {r["file"]:r for r in data}


if __name__=="__main__":
    stage(ROOT)
