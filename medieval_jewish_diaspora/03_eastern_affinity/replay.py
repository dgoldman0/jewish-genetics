"""Recompute every test on the workstation without modifying a saved result."""
import hashlib
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from panel import HERE, OUT, WORK, read


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    for r in read(OUT/"inputs.tsv"):
        path = WORK/r["source"]
        if r["accession"]=="study extract":
            assert digest(path)==r["sha256"],path
    with TemporaryDirectory(dir=WORK) as d:
        root = type(HERE)(d)
        (root/"work").symlink_to(WORK,target_is_directory=True)
        (root/"outputs").mkdir()
        for script in ("panel","moments","europe","communities","geography","inheritance","windows","benchmark","source_check"):
            shutil.copy(HERE/(script+".py"),root)
        for table in ("aadr","modern","tarrega"):
            shutil.copy(OUT/(table+".tsv"),root/"outputs")
        for cmd in ["europe","benchmark","communities","geography","source_check","inheritance","windows","windows --broader"]:
            method,*args = cmd.split()
            subprocess.run([sys.executable,"-B",method+".py",*args],cwd=root,check=True)
        reproduced = 0
        for path in OUT.glob("*.tsv"):
            if path.stem not in ("inputs","alignment","aadr","modern","tarrega"):
                assert digest(root/"outputs"/path.name)==digest(path),path
                reproduced+=1
        print("Identical test tables:",reproduced)


if __name__=="__main__":
    main()
