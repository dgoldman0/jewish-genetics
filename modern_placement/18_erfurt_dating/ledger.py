"""Portable source inventory. Rebuild the earlier public tables from pinned Git objects."""
import csv
from hashlib import sha256
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK, OUT = HERE / "work", HERE / "outputs"
PRIOR = WORK / "study17"
CACHE = Path.home() / "jewish-genetics/erfurt_phase.7d4e7f3/work"
BASE = "0637a3af3df433636c6d9496f6901b282e500506"
PLAN = "77cb2d227988439945fe4d4d0ae0e021bdc7226c086bd098728a19a56215b458"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def read(file):
    with file.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(file, rows):
    rows = list(rows)
    with file.open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(file):
    return sha256(file.read_bytes()).hexdigest()


def recover(path, base=BASE, repo=ROOT):
    return subprocess.check_output(["git", "-C", repo, "show", base + ":" + path])


def archive():
    check(sha(HERE / "DESIGN.md") == PLAN, "design")
    paths = ["DESIGN.md", "phase.py", "stage.py", "prepare.py"] + [
        f"outputs/{k}.tsv" for k in ("inputs", "phasing", "identity", "modern_phase", "register")]
    files = {"study17/"+k: "modern_placement/17_erfurt_phase/"+k for k in paths}
    files.update({"windows.tsv":"modern_placement/04_backward/outputs/windows.tsv",
                  "modern.py":"modern_placement/04_backward/modern.py",
                  "clock.md":"jewish_founder_populations/07_dating_shared_copies/DESIGN.md",
                  "segments.tsv":"tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv"})
    inventory = []
    for name, path in files.items():
        data = recover(path)
        target = WORK / name
        target.parent.mkdir(exist_ok=True, parents=True)
        if not target.exists():
            target.write_bytes(data)
        check(target.read_bytes() == data, name)
        inventory.append(dict(key=name, source=path, accession=BASE, sha256=sha(target)))
    for row in read(PRIOR / "outputs/inputs.tsv"):
        # The other inputs are read and authenticated by the archived Study 17 reader.
        k, accession = row["key"], row["accession"]
        if accession.startswith(("jewish-genetics ", "adna-cross-site-kinship ")):
            repo, rev = accession.split()
            p = PRIOR / "work/refs" / k
            p.parent.mkdir(exist_ok=True, parents=True)
            if not p.exists():
                p.write_bytes(recover(row["source"], rev, ROOT if repo == "jewish-genetics" else ROOT.parent / repo))
            check(sha(p) == row["sha256"], k)
        inventory.append({**{s:row[s] for s in ("source", "accession", "sha256")}, "key":"public/"+k})
    inventory.append(dict(key="archived6", source="aligned6.npz", accession="Study 17 phased grid, GSE23636 and AADR v66.p1",
                          sha256="5054cd8ed03f4202058adddb45d9afa5f997df1b518cb79aa38b2e3a671eeeda"))
    for r in read(PRIOR / "outputs/phasing.tsv"):
        if r["chrom"] == "6":
            name = "c6_"+r["panel"]+"_"+r["seed"]
            inventory.append(dict(key=name, source="Study 17/"+name, accession="Bray GSE23636 phased calls, C-order int8",
                                  sha256=r["calls"]))
    return inventory


if __name__ == "__main__":
    archive_rows = archive()
    OUT.mkdir(exist_ok=True)
    p = OUT / "inputs.tsv"
    if p.exists():
        check(read(p)==archive_rows, "manifest")
    else:
        save(p, archive_rows)
    print(len(archive_rows), sha(p))
