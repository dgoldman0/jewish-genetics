"""Recreate a compact, versioned public input bundle for the two analyses."""
import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT, WORK = ROOT/"outputs", ROOT/"work"
BASE = "7ccc03adbcd5c20d58b0d4dd5d3339169df1ca5b"
PLAN = "d3af6746f5f059b55d8025084768002c4ae87029"
EXTENSION = "43bc5de6f48d786fbcc5a18714d320c25110e83d"
SHORT = "cfd4d874ebd1ffb9bbfab41fcc4dfdfaeddb0459"
ANATOLIA = "c6907bd80ae4e82def7826108386d5549e411849"
RESOLUTION = "0f5298e506508a7da8334494cfb59f821487ce3f"
PAIRING = "cd4138426f4fad902a18bf0d1a5975dfbd1f2079"
HIST = "eastern_mediterranean/02_historical_search/outputs/"
READ = "eastern_mediterranean/03_interval_validation/outputs/"
BACK = "modern_placement/08_single_seed/outputs/"
HERE = "eastern_mediterranean/04_erfurt_connections/"
STAGE = WORK/"stage"
PRIOR = STAGE/"prior"
FOCAL = {3: ("I13867.AG", "I26766.AG", 105), 4: ("I14903.AG", "I35081.TW", 37)}
LATER = {3: ("I13866.AG","I20572.AG",85.5,117.), 10: ("I14737.AG","I20571.AG",111.5,150.)}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path, algo="sha256"):
    h = hashlib.new(algo)
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(4194304), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, records, fields=None):
    data = list(records)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields or list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def bindings(folder=STAGE):
    for r in rows(folder/"pins.tsv"):
        check(sha(folder/r["local"]) == r["sha256"], r["local"])


def stage(method, folder):
    pins = []
    def take(path, local, rev=BASE, digest=None):
        code = digest is not None
        repo = method if code else ROOT
        data = subprocess.check_output(["git", "-C", str(repo), "show", rev+":"+path])
        h = hashlib.sha256(data).hexdigest()
        if code:
            check(h == digest, path)
        else:
            check(data == (ROOT.parents[1]/path).read_bytes(), path)
        dest = folder/local
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        pins.append(dict(source="adna-cross-site-kinship" if code else "jewish-genetics",
                         revision=rev, file=path, size_bytes=len(data), sha256=h, local=local))

    take(HERE+"DESIGN.md", "prior/DESIGN.md", PLAN)
    take(HERE+"SENSITIVITY.md", "prior/SENSITIVITY.md", EXTENSION)
    take(HERE+"SHORT.md", "prior/SHORT.md", SHORT)
    take(HERE+"ANATOLIA.md", "prior/ANATOLIA.md", ANATOLIA)
    take(HERE+"RESOLUTION.md", "prior/RESOLUTION.md", RESOLUTION)
    take(HERE+"PAIRING.md", "prior/PAIRING.md", PAIRING)
    for name in ("inputs", "people", "review", "wide/inputs", "wide/status", "wide/pairs",
                 "wide/method", "wide/selected", "late/status"):
        take(HIST+name+".tsv", "prior/"+name+".tsv")
    for name in ("references", "inputs", "tracts"):
        take(READ+name+".tsv", "prior/reads/"+name+".tsv")
    take(BACK+"review.tsv", "prior/backward.tsv")
    take("tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs/inputs.tsv", "prior/erfurt.tsv")
    for r in rows(folder/"prior/inputs.tsv"):
        if r["repository"] == "adna-cross-site-kinship":
            take(r["file"], r["file"], r["revision"], r["sha256"])
    for r in rows(folder/"prior/reads/inputs.tsv"):
        if r["file"] in ("03_adaptive_kinship/pedigree_model.py", "03_adaptive_kinship/pedigree.cpp"):
            take(r["file"], r["file"], r["revision"], r["sha256"])
    save(folder/"pins.tsv", pins)
    bindings(folder)
    return pins


def manifest(folder, out):
    records = [{k:v for k,v in r.items() if k != "local"} for r in rows(folder/"pins.tsv")]
    def add(source, rev, name, r):
        records.append(dict(source=source, revision=rev, file=name,
                            size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for r in rows(folder/"prior/wide/inputs.tsv"):
        add("AADR v66.p1 GRCh37 and PRJEB107193", BASE, "wide/"+r["input_id"], r)
    for r in rows(folder/"prior/inputs.tsv"):
        if r["file"].endswith((".snp","Data_S2.xlsx")):
            add(r["accession"], r["revision"], r["file"], r)
    r, = [r for r in rows(folder/"prior/erfurt.tsv") if "waldman2022_mmc2.xlsx" in r.values()]
    add("doi:10.1016/j.cell.2022.11.002", "Data S2", "waldman2022_mmc2.xlsx", r)
    for name,n,h in (
        ("ChalcolithicBronzeAge_Supplement%20.zip",61533718,"94fd09590bfb5cdd9aa8ed54afa6a033bb84328dae40fa103da3c19a5ec7e8fa"),
        ("DataS1(individuals.with.newly.reported.data).xlsx",208839,"74e59fd0ae3290d480d19c67f53476f470de1e71a136d89c75f99aff8e5ef58d"),
        ("DataS2(libraries.from.individuals.with.newly.reported.data).xlsx",477498,"d78cdf13c19ebf1370d4d5f597c71016679081255e4dc51fb7281a6a112a29e7"),
        ("DataS3(newly.reported.C14.dates).xlsx",47950,"2805b4332d6c5304cbfc78b3bedd32bc762d24bbb9412761a71676f47c8a342d")):
        add("doi:10.1126/science.abm4247","Reich lab supplement",name,dict(size_bytes=n,sha256=h))
    if (OUT/"archive.tsv").is_file():
        add("European Nucleotide Archive", "public file metadata", "archive.tsv",
            dict(sha256=sha(OUT/"archive.tsv"), size_bytes=(OUT/"archive.tsv").stat().st_size))
    for file in sorted(OUT.glob("I*_ranges.tsv")):
        for r in rows(file):
            add(r["project"],r["run"],r["file"]+"@"+r["offset"],r)
    for path in sorted([*ROOT.glob("*.py"), ROOT/"bases.cpp"]):
        add("jewish-genetics","deposited code",HERE+path.name,dict(size_bytes=path.stat().st_size,sha256=sha(path)))
    save(out, records)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", type=Path, required=True)
    stage(ap.parse_args().method, STAGE)
    manifest(STAGE, OUT/"inputs.tsv")
