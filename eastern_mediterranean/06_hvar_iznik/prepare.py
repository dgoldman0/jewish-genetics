"""Bind public inputs and stage the existing reconstruction and calibration software."""
import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
WORK, OUT = ROOT/"work", ROOT/"outputs"
STAGE = WORK/"stage"
PRIOR = STAGE/"prior"
BASE = "054d654204edddcbbdb8e492a65bff56a31b3628"
PLAN = "45ac9eb80155da3a479c07df026fa687ee66aaab"
POWER = "bb6095af80f5829232893632601ca6c6fd370878"
CHECKS = "f0a732f7f0b7072ecf78e3459c1553c71ab96a34"
METH = "a17edcfdd4a64b33bf849d6ce3001c61ebfd8793"
IDS = ("I33811", "I14839")
PAIR = ("I33811.TW", "I14839.AG")
C, LO, HI = 14, 71.5, 82.
RUNS = (("PRJEB78863","ERR15663635","SAMEA120296393"),("PRJEB54831","ERR10043332","SAMEA110396611"))
FIELDS = "run_accession,sample_accession,sample_alias,library_name,submitted_ftp,submitted_bytes,submitted_md5"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(path, records, fields=None):
    records = list(records)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields or list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def metadata():
    result = []
    WORK.mkdir(exist_ok=True)
    for person,(project,run,sample) in zip(IDS,RUNS,strict=True):
        f = WORK/(project+".tsv")
        if not f.exists():
            url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="+project+
                   "&result=read_run&fields="+FIELDS+"&format=tsv")
            subprocess.run(["curl","-fsSL",url,"-o",str(f)],check=True)
        r, = [r for r in rows(f) if r["run_accession"] == run]
        check(r["sample_accession"] == sample and r["sample_alias"] == person, run)
        for url,n,h in zip(*(r["submitted_"+k].split(";") for k in ("ftp","bytes","md5")),strict=True):
            check(url.startswith("ftp.sra.ebi.ac.uk/vol1/run/"+run[:6]+"/"+run+"/"+person+".bam"),url)
            result.append(dict(person=person,project=project,sample=sample,run=run,library=r["library_name"],
                               url="https://"+url,size_bytes=n,md5=h))
    check(len(result)==4, "Nuclear alignments and indexes")
    save(OUT/"archive.tsv", result)


def stage(repo, folder, manifest):
    pins = []
    def take(path, dest, rev=BASE, expected=None):
        own = rev != METH
        name = "eastern_mediterranean/"+path if own else path
        data = subprocess.check_output(["git","-C",str(ROOT if own else repo),"show",rev+":"+name])
        h = hashlib.sha256(data).hexdigest()
        check(h == (sha(ROOT.parent/path) if own else expected), name)
        target = folder/dest
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_bytes(data)
        pins.append(dict(source="jewish-genetics" if own else "adna-cross-site-kinship",
                         revision=rev,file=name,size_bytes=len(data),sha256=h,local=dest))

    take(ROOT.name+"/DESIGN.md","DESIGN.md",PLAN)
    take(ROOT.name+"/POWER.md","POWER.md",POWER)
    take(ROOT.name+"/CHECKS.md","CHECKS.md",CHECKS)
    take("02_historical_search/outputs/people.tsv","prior/history.tsv")
    for name in ("fetch.py","counts.py","outputs/inputs.tsv"):
        take("03_interval_validation/"+name, name if name.endswith(".py") else "previous.tsv")
    take("04_erfurt_connections/bases.cpp","bases.cpp")
    take("04_erfurt_connections/outputs/families.tsv","prior/families.tsv")
    for name in ("people","references","controls","short","focus","pairs","western","inputs"):
        take("05_balkans_anatolia/outputs/"+name+".tsv","prior/"+name+".tsv")
    for r in rows(folder/"previous.tsv"):
        if r["source"] == "adna-cross-site-kinship":
            check(r["revision"]==METH,r)
            take(r["file"],"lib/"+Path(r["file"]).name,METH,r["sha256"])
    save(folder/"pins.tsv",pins)
    records = [{k:v for k,v in r.items() if k!="local"} for r in pins]
    records += [r for r in rows(folder/"previous.tsv") if r["file"].startswith(("wide/","late/"))
                or r["file"].endswith(".snp")]
    records += [r for r in rows(folder/"prior/inputs.tsv") if
                r["source"].startswith(("doi:10.1007/s12520","doi:10.1126/science.abm4247")) or
                r["file"].endswith(".anno")]
    for path in [OUT/"archive.tsv", *sorted(ROOT.glob("*.py"))]:
        records.append(dict(source="jewish-genetics",revision="deposited",file=str(path.relative_to(ROOT)),
                            size_bytes=path.stat().st_size,sha256=sha(path)))
    for person in IDS:
        f = OUT/(person+"_files.tsv")
        if f.exists():
            for r in rows(f):
                records.append(dict(source=r["project"],revision=r["run"],file=Path(r["url"]).name,
                                    size_bytes=r["size_bytes"],sha256=r["sha256"]))
    save(manifest,records)


def setup():
    for pin in rows(STAGE/"pins.tsv"):
        check(sha(STAGE/pin["local"])==pin["sha256"],pin["file"])
    check(sha(OUT/"archive.tsv")==next(r["sha256"] for r in rows(OUT/"inputs.tsv")
                                      if r["file"]=="outputs/archive.tsv"), "Run register")
    sys.path.insert(0,str(STAGE))
    import fetch
    fetch.ROOT, fetch.OUT, fetch.WORK, fetch.IDS = ROOT, OUT, WORK, IDS
    return fetch


def download(person):
    fetch = setup()
    inputs = [r for r in rows(OUT/"archive.tsv") if r["person"]==person]
    check([Path(r["url"]).name for r in inputs]==[person+".bam",person+".bam.bai"],person)
    save(OUT/(person+"_files.tsv"), [fetch.download(r) for r in inputs])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    jobs = ap.add_mutually_exclusive_group(required=True)
    jobs.add_argument("--metadata",action="store_true")
    jobs.add_argument("--method",type=Path)
    jobs.add_argument("--download",choices=IDS)
    args = ap.parse_args()
    if args.metadata:
        metadata()
    elif args.method:
        stage(args.method,STAGE,OUT/"inputs.tsv")
    else:
        download(args.download)
