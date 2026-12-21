"""Bind public inputs and stage the existing reconstruction and calibration software."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent.parent), str(ROOT / "work/stage/study_paths")]
from study_paths import stage_support, current, registered_metadata

WORK, OUT = ROOT/"work", ROOT/"outputs"
STAGE = WORK/"stage"
PRIOR = STAGE/"prior"
BASE = "772743b094a76f5202d7e58e0ba4c0da50602943"
PLAN = "46424bfa494a2603008d7c3f34b6d02e1fe1d9e9"
FOLLOWUP = "cec5144b618e155dce08cd9414c5101c5bac24e7"
MARKERS = "f2379c23da1712d31bef8b5620c8f53a254a503a"
METH = "a17edcfdd4a64b33bf849d6ce3001c61ebfd8793"
IDS = ("I13870", "I14820")
PAIR = ("I13870.AG", "I14820.AG")
THIRD = "I14741"
ALL = (*IDS, THIRD)
CODES = (*PAIR, "I14741.AG.TW")
C, LO, HI = 19, 53.5, 83.5
INNER = (55.1921, 77.1936)
H5_SHA = "1552cc60548d56608809e88f96826bdc6bd042c9b48f2fa5c56afadcacbd26b5"
NEW = ("I14844","I13868")
CHROMS = {"I14844":(19,15), "I13868":(15,)}
RUNS = (("PRJEB54831","ERR10043389","SAMEA110396668"),
        ("PRJEB53475","ERR9842893","SAMEA110088120"))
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


def stem(person):
    return person if person != THIRD else "I14741.AG.TW"


def metadata():
    result = []
    WORK.mkdir(exist_ok=True)
    for person,(project,run,sample) in zip(NEW,RUNS,strict=True):
        f = WORK/(project+".tsv")
        if not f.exists():
            url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="+project+
                   "&result=read_run&fields="+FIELDS+"&format=tsv")
            subprocess.run(["curl","-fsSL",url,"-o",str(f)],check=True)
        r, = [r for r in rows(f) if r["run_accession"] == run]
        check(r["sample_accession"] == sample and r["sample_alias"] == stem(person), run)
        for url,n,h in zip(*(r["submitted_"+k].split(";") for k in ("ftp","bytes","md5")),strict=True):
            check(url.startswith("ftp.sra.ebi.ac.uk/vol1/run/"+run[:6]+"/"+run+"/"+stem(person)+".bam"),url)
            result.append(dict(person=person,project=project,sample=sample,run=run,library=r["library_name"],
                               url="https://"+url,size_bytes=n,md5=h))
    check(len(result)==4, "Nuclear alignments and indexes")
    save(OUT/"archive.tsv", result)


def stage(repo, folder, manifest):
    stage_support(folder, ROOT)
    pins = []
    def take(path, dest, rev=BASE, expected=None):
        own = rev != METH
        name = str((ROOT.parent/path).resolve().relative_to(ROOT.parents[1])) if own else path
        data = subprocess.check_output(["git","-C",str(ROOT if own else repo),"show",rev+":"+name])
        h = hashlib.sha256(data).hexdigest()
        check(h == (registered_metadata(ROOT.parents[1]/current(name))[1] if own else expected), name)
        target = folder/dest
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_bytes(data)
        pins.append(dict(source="jewish-genetics" if own else "adna-cross-site-kinship",
                         revision=rev,file=name,size_bytes=len(data),sha256=h,local=dest))

    take(ROOT.name+"/DESIGN.md","DESIGN.md",PLAN)
    take(ROOT.name+"/FOLLOWUP.md","FOLLOWUP.md",FOLLOWUP)
    take(ROOT.name+"/MARKERS.md","MARKERS.md",MARKERS)
    earlier = "07_erfurt_zeytinliada/"
    for name in ("fixed","model","template","copy_test","checks","context","test_transfer"):
        take(earlier+name+".py",name+".py")
    for name in ("template","copy_scores","first_peer","burials","edges","inputs",*(p+"_qc" for p in ALL)):
        take(earlier+"outputs/"+name+".tsv","prior/prev_"+name+".tsv")
    take("02_historical_search/outputs/late/direct/pairs.tsv","prior/late_pairs.tsv")
    take("02_historical_search/outputs/people.tsv","prior/history.tsv")
    for name in ("fetch.py","counts.py","outputs/inputs.tsv"):
        take("03_interval_validation/"+name, name if name.endswith(".py") else "previous.tsv")
    take("04_erfurt_connections/bases.cpp","bases.cpp")
    take("04_erfurt_connections/outputs/families.tsv","prior/families.tsv")
    for name in ("people","inputs"):
        take("05_balkans_anatolia/outputs/"+name+".tsv","prior/"+name+".tsv")
    for name in ("short_references","short","short_checks","intervals","controls","inputs"):
        take("04_erfurt_connections/outputs/"+name+".tsv","prior/east_"+name+".tsv")
    te = "../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/"
    for name in ("ancibd_segments","imputation_qc","bam_qc_damage","inputs"):
        take(te+name+".tsv","prior/erfurt_"+name+".tsv")
    take("../modern_placement/11_calibration/outputs/people.tsv","prior/quality.tsv")
    take("../chr10_carriers/DESIGN.md","prior/recognition.md")
    take("../tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs/inputs.tsv","prior/context_inputs.tsv")
    for name in ("people","evidence"):
        take("../diaspora_survey/outputs/"+name+".tsv","prior/survey_"+name+".tsv")
    for r in rows(folder/"previous.tsv"):
        if r["source"] == "adna-cross-site-kinship":
            check(r["revision"]==METH,r)
            take(r["file"],"lib/"+Path(r["file"]).name,METH,r["sha256"])
    save(folder/"pins.tsv",pins)
    records = [{k:v for k,v in r.items() if k!="local"} for r in pins]
    records += [r for r in rows(folder/"previous.tsv") if r["file"].startswith(("wide/","late/"))
                or r["file"].endswith(".snp")]
    records += [r for r in rows(folder/"prior/east_inputs.tsv") if
                r["file"].endswith((".anno","waldman2022_mmc2.xlsx")) or "DataS1(" in r["file"]]
    records += [r for r in rows(folder/"prior/inputs.tsv") if r["file"].endswith(".anno")]
    s1, = [r for r in rows(folder/"prior/context_inputs.tsv") if r["file_label"]=="waldman2022_mmc1.pdf"]
    records.append(dict(source="doi:10.1016/j.cell.2022.11.002",revision="Data S1",
                        file=s1["file_label"],size_bytes=s1["size_bytes"],sha256=s1["sha256"]))
    records.append(dict(source="tarrega_erfurt_kinship/03_diploid_imputation_ancibd",
                        revision="32-person imputation",file="ch19.h5",size_bytes=2089071,sha256=H5_SHA))
    for path in [OUT/"archive.tsv", *sorted(ROOT.glob("*.py"))]:
        size, digest = registered_metadata(path)
        records.append(dict(source="jewish-genetics",revision="deposited",file=str(path.relative_to(ROOT)),
                            size_bytes=size,sha256=digest))
    for person in ALL:
        qc, = rows(folder/("prior/prev_"+person+"_qc.tsv"))
        for suffix,key in (("","counts_sha256"),("_chr19","chr19_sha256")):
            records.append(dict(source="07_erfurt_zeytinliada",revision=BASE,file=person+suffix+".npy",
                                size_bytes=14922500 if not suffix else 473031992,sha256=qc[key]))
    for person in NEW:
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


def transfer(row):
    """Use a single aria2 job per file and keep the control file with its data."""
    path = WORK/Path(row["url"]).name
    part = path.with_name(path.name+".part")
    state = part.with_name(part.name+".aria2")
    check(row["url"].startswith("https://ftp.sra.ebi.ac.uk/vol1/run/"),row["url"])
    size = int(row["size_bytes"])
    check(not (state.exists() and not part.exists()),"Missing data for aria2 control file")
    check(not path.exists() or not (part.exists() or state.exists()),"Overlapping download states")
    if not path.exists():
        cmd = [os.environ.get("ARIA2C","aria2c"),"-x","4","-s","4","-k","10M","--file-allocation=none",
               "--max-tries=20","--retry-wait=8","--timeout=45","--connect-timeout=20",
               "--lowest-speed-limit=10K","--continue=true","--auto-file-renaming=false",
               "--auto-save-interval=5","--summary-interval=60","--console-log-level=warn",
               "-d",str(WORK),"-o",part.name,row["url"].replace("https://","http://")]
        start = time.monotonic()
        for attempt in range(12):
            rc = subprocess.run(cmd,check=False).returncode
            if rc==0 and part.is_file() and not state.exists():
                break
            if attempt<11:
                time.sleep(12)
        else:
            raise RuntimeError("Incomplete transfer, keep data and control file together: "+part.name)
        print(path.name,round(time.monotonic()-start,1),"seconds",flush=True)
    data = path if path.exists() else part
    check(not state.exists() and data.stat().st_size==size,path.name)
    with data.open("rb") as stream:
        check(hashlib.file_digest(stream,"md5").hexdigest()==row["md5"],"ENA MD5 "+data.name)
    digest = sha(data)
    if data==part:
        data.rename(path)
    return dict(**row,sha256=digest)


def completed(person):
    """Skip an extracted person only if the public sources and both arrays still agree."""
    qc = OUT/(person+"_qc.tsv")
    if not qc.exists() or any(WORK.glob(stem(person)+".bam*")):
        return False
    pins = rows(OUT/(person+"_files.tsv"))
    sources = [r for r in rows(OUT/"archive.tsv") if r["person"]==person]
    check(len(pins)==2 and [{k:v for k,v in r.items() if k!="sha256"} for r in pins]==sources,person)
    r, = rows(qc)
    check(r["person"]==person and len(rows(OUT/(person+"_groups.tsv")))==int(r["groups"]),person)
    check(len(rows(OUT/(person+"_checks.tsv")))==4+2*len(CHROMS[person]) and len(rows(OUT/(person+"_agreement.tsv")))==3,person)
    for suffix,key in [("","counts_sha256"),*((f"_chr{c}",f"chr{c}_sha256") for c in CHROMS[person])]:
        f = WORK/(person+suffix+".npy")
        if not f.is_file() or sha(f)!=r[key]:
            return False
    return True


def download(person):
    setup()
    if completed(person):
        print("Reusing verified counts for",person)
        return
    inputs = [r for r in rows(OUT/"archive.tsv") if r["person"]==person]
    check([Path(r["url"]).name for r in inputs]==[stem(person)+".bam",stem(person)+".bam.bai"],person)
    save(OUT/(person+"_files.tsv"), [transfer(r) for r in inputs])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    jobs = ap.add_mutually_exclusive_group(required=True)
    jobs.add_argument("--metadata",action="store_true")
    jobs.add_argument("--method",type=Path)
    jobs.add_argument("--download",choices=NEW)
    args = ap.parse_args()
    if args.metadata:
        metadata()
    elif args.method:
        stage(args.method,STAGE,OUT/"inputs.tsv")
    else:
        download(args.download)
