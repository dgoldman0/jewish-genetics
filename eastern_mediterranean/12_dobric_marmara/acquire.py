"""Restartable transfer of the single public alignment and index from ENA."""
from pathlib import Path
import fcntl
import hashlib
import sys

ROOT = Path(__file__).resolve().parent
WORK = ROOT/"work"
SRC = WORK/"source"


def acquire():
    for path,digest in [(SRC/"prepare.py","108890a2ff277a72f03518d9e517910a112bf8e15094069311d1b42192704255"),
                        (ROOT/"archive.tsv","4d15f97bd797dd3a7b3f5c9668c4ab4261dbf42a749269a87ad8cf4b022d61da")]:
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(path)
    sys.path.insert(0,str(SRC))
    import prepare
    prepare.WORK = WORK
    with (WORK/"transfer.lock").open("a") as fp:
        fcntl.flock(fp,fcntl.LOCK_EX|fcntl.LOCK_NB)
        rows = [prepare.transfer(r) for r in prepare.rows(ROOT/"archive.tsv")]
        prepare.check(rows[0]["sha256"]=="b6a3b98308280a6e651288aecb867a5252ecce3c8a810b46b08276679c7784da",
                      "Earlier BAM digest")
        prepare.save(ROOT/"outputs/files.tsv",rows)
        print("Both downloads verified",flush=True)


if __name__=="__main__":
    acquire()
