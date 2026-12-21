"""Public inputs and tabular records shared by the engineering pilot."""
import csv
import hashlib
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
WORK = HERE / "work"
CACHE = Path(os.getenv("PUBLIC_CACHE", "~/jewish-genetics")).expanduser()
REPLAY = ROOT / "historical_network/06_replay"
HVAR = "I33893.TW"
BAM_SHA = "b262f78a762709945bd9b5e4622e5e49ee8c7c6924ff7b83c60a2cfe7492a289"
GATE = 5e-5


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as src:
        for b in iter(lambda: src.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, records, out=OUT):
    rows = list(records)
    out.mkdir(exist_ok=True)
    with (out / (name+".tsv")).open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def source(p, accession, origin="cache", label=None):
    return dict(origin=origin, source=label or str(p.relative_to(ROOT if origin == "repo" else CACHE)),
                accession=accession, bytes=p.stat().st_size, sha256=digest(p))


def metadata():
    people = REPLAY / "outputs/people.tsv"
    runs = REPLAY / "older.tsv"
    r, = [v for v in read(people) if v["person"] == HVAR]
    m, = [v for v in read(runs) if v["id"] == HVAR]
    require((r["date"], r["direct_assay"], r["build"], r["review"], r["damage"], r["mt"]) ==
            ("300-500 CE", "Twist1.4M", "GRCh37", "none", "0.092", "[0.988,1.000]"), "Hvar QC")
    require(m["run"] == "ERR15663923" and m["study"] == "PRJEB78863", "public run")
    return [source(p, "PRJEB78863, ERR15663923, replay at 37ec2e9", "repo") for p in [people, runs]]
