"""Shared names and manifests for the living-population comparison."""
from pathlib import Path
import csv
from hashlib import sha256

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
OLD = BASE/"04_sepharad_segments"
WORK,OUT = HERE/"work",HERE/"outputs"
PANELS = ("Italy","Morocco","Turkey")
CONTROL = ("CTRL_Italian_NorthCent","CTRL_Italian_South")
ASH = "Ashkenazi"
LENGTHS = (4,6,8,10,12,14,16,20,24,32,40)
PUBLIC = "Behar et al. 2013 khazar3, Estonian Biocentre"
GENOMES = "1000 Genomes Project, GRCh37, 20130502, 10.1038/nature15393"


def sha(path):
    h = sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(1<<20),b""):
            h.update(data)
    return h.hexdigest()


def record(path,source,name=None):
    return dict(source=name or str(path.relative_to(BASE)),accession=source,size_bytes=path.stat().st_size,
                sha256=sha(path))


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def rows(key):
    return read(OUT/(key+".tsv"))


def save(key,records):
    records = list(records)
    with (OUT/(key+".tsv")).open("w") as f:
        w = csv.DictWriter(f,fieldnames=records[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def people():
    groups = {}
    for r in read(OLD/"outputs/people.tsv"):
        if r["panel"] in PANELS+(ASH,):
            panel = r["panel"]
        elif r["group"] in CONTROL:
            panel = r["group"]
        else:
            continue
        groups[int(r["index"])] = (panel,r["group"])
    return groups


def prior():
    return [record(OLD/"outputs"/f,PUBLIC+", PRJEB107193, PRJEB53475, PRJEB106907")
            for f in ("erfurt.tsv","replay.tsv")]
