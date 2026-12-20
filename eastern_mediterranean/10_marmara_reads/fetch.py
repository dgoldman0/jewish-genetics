"""Download one pinned public nuclear alignment with its index, preserving resumable state."""
import argparse
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
WORK, OUT = ROOT/"work", ROOT/"outputs"
SOURCE = WORK/"source"
EXPECTED = {
    "prepare.py":"108890a2ff277a72f03518d9e517910a112bf8e15094069311d1b42192704255",
    "I14820_files.tsv":"89a340503aa6167c287d55ba320fc5b388e8de3659fd1dcb3f6259f52f74b8ff",
    "I14844_files.tsv":"ab760b4e23c887f186de10a9f301994b8760d1f0d94cc712bd79b8e55a1d1c52",
}
PEOPLE = ("I14820","I14844")


def register():
    for name,digest in EXPECTED.items():
        if hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    sys.path.insert(0,str(SOURCE))
    import prepare
    prepare.WORK,prepare.OUT = WORK,OUT
    return prepare


def download(person):
    p = register()
    records = p.rows(SOURCE/(person+"_files.tsv"))
    p.check(not any(any(WORK.glob(other+".bam*")) for other in PEOPLE if other!=person),
            "Finish the other sample before the next transfer")
    p.check([Path(r["url"]).name for r in records]==[person+".bam",person+".bam.bai"],"File names")
    verified = []
    for r in records:
        actual = p.transfer({k:v for k,v in r.items() if k!="sha256"})
        p.check(actual==r,"Earlier SHA-256 disagrees for "+person)
        verified.append(actual)
    p.save(OUT/(person+"_files.tsv"),verified)
    print("Verified alignment and index",person,flush=True)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("person",choices=PEOPLE)
    download(ap.parse_args().person)
