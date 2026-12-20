"""Bind the public study tables and both upstream method revisions."""
import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WORK, OUT = ROOT/"work", ROOT/"outputs"
STAGE = WORK/"stage"
PRIOR, WEST = STAGE/"prior", STAGE/"west"
HISTORY, PREVIOUS = (ROOT.parent/name/"outputs" for name in
                     ("02_historical_search", "04_erfurt_connections"))
BASE = "7e9ddb0f9bf385ac6e4acc5372389f68db0d666f"
DESIGN = "654363ad16a4e2aaa0149e2cf4a29cd53027f00f"
CONTEXT = "10192dc4ecad264073d5759cd0d35af2e0689503"
CEDIT = "1ddce333d561fe99fa35d65ea466f3725c8bb13c"
QUALITY = "3b8dd7bab527c84f458527a950f2ae77f929c2ad"
REPO = ROOT.parents[1]
METHOD = "adna-cross-site-kinship"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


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

    def take(path, local, rev=BASE, expected=None):
        root = method if expected else REPO
        name = str(path.relative_to(root))
        data = subprocess.check_output(["git", "-C", str(root), "show", rev+":"+name])
        digest = hashlib.sha256(data).hexdigest()
        check(digest == (expected or sha(path)), name)
        dest = folder/local
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        pins.append(dict(source=METHOD if expected else "jewish-genetics", revision=rev,
                         file=name, size_bytes=len(data), sha256=digest, local=local))

    take(ROOT/"DESIGN.md", "DESIGN.md", DESIGN)
    take(ROOT/"CONTEXT.md", "CONTEXT.md", CONTEXT)
    take(ROOT/"CEDIT.md", "CEDIT.md", CEDIT)
    take(ROOT/"QUALITY.md", "QUALITY.md", QUALITY)
    take(PREVIOUS.parent/"short.py", "short.py")
    for name in ("people", "inputs", "review", "wide/inputs", "wide/status", "wide/pairs", "wide/method",
                 "late/direct/pairs", "reference_pairs"):
        take(HISTORY/(name+".tsv"), "prior/"+name+".tsv")
    for name in ("inputs", "controls", "families", "short_references", "short", "short_checks",
                 "intervals", "read_review", "anatolia_scans"):
        take(PREVIOUS/(name+".tsv"), "west/"+name+".tsv")
    for r in rows(folder/"west/inputs.tsv"):
        if r["source"] == METHOD:
            take(method/r["file"], r["file"], r["revision"], r["sha256"])
    save(folder/"pins.tsv", pins)
    bindings(folder)
    return pins


def manifest(folder, dest):
    records = [{k:v for k,v in r.items() if k != "local"} for r in rows(folder/"pins.tsv")]
    for r in rows(folder/"prior/wide/inputs.tsv"):
        records.append(dict(source="AADR v66.p1 GRCh37 and PRJEB107193", revision=BASE,
                            file="wide/"+r["input_id"], size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for r in rows(folder/"prior/inputs.tsv"):
        if r["repository"] == "public":
            records.append(dict(source=r["accession"], **{k:r[k] for k in ("revision","file","size_bytes","sha256")}))
    for r in rows(folder/"west/inputs.tsv"):
        if r["file"].endswith(("Data_S2.xlsx", ".zip")) or r["file"].startswith(("DataS1(", "DataS3(")):
            records.append(r)
    for name, size, digest in (
        ("PMC11600397.1.xml", 173527, "fdd2ad0b7be19681aa9525451d666443c28ff43833a8b9e16205e07faf854aa8"),
        ("NIHMS2034174-supplement-Supplementary_Tables.xlsx", 234896,
         "caa5408291d100ee8a8a9e73842fc89f25370fa2222f7c918f94528e43d16a66")):
        records.append(dict(source="doi:10.1007/s12520-024-02050-0", revision="PMC11600397.1",
                            file=name, size_bytes=size, sha256=digest))
    records.append(dict(source="doi:10.7554/eLife.79714", revision="PMC10827293.1",
                        file="elife-79714-supp2.zip", size_bytes=7482,
                        sha256="2b45e6c7cccb26806a232fec812b5fb03ffe0c4189ff7fdbb00c64c64859a61d"))
    for f in sorted(ROOT.glob("*.py")):
        records.append(dict(source="jewish-genetics", revision="deposited code",
                            file=str(f.relative_to(REPO)), size_bytes=f.stat().st_size, sha256=sha(f)))
    save(dest, records)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--method", type=Path, required=True)
    stage(ap.parse_args().method.resolve(), STAGE)
    manifest(STAGE, OUT/"inputs.tsv")
