"""Stage the frozen public evidence and register the historical samples."""
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
SOURCE = WORK / "source"
OUT = HERE / "outputs"
CAT = WORK / "catalog"
GND = Path.home() / "genetic-network-discovery"
PREP = Path.home() / "jewish-genetics/historical_network/18_sb604_19panel_modern_snowball/work/prepared"
TABLES = {
    "cores": "historical_network/22*/outputs/stage1_multicarrier_clusters.tsv",
    "selection": "historical_network/22*/outputs/stage2_hgdp_core_mutations.tsv",
    "clean": "historical_network/22*/outputs/stage1_levant_mj35_segments.tsv",
    "qc": "historical_network/22*/outputs/stage1_sample_qc.tsv",
    "raw": "historical_network/23*/stage1a_trios_and_sidon_2m.py",
    "sidon": "historical_network/23*/outputs/stage3b_si45_mj35_segments.tsv",
    "register": "historical_network/24*/outputs/samples.tsv",
    "other": "eastern_mediterranean/02*/outputs/people.tsv",
    "people": "medieval_jewish_diaspora/04*/outputs/people.tsv",
    "labels": "modern_placement/03*/outputs/labels.tsv",
    "retained": "medieval_tsarfat/02*/outputs/ashkenazi_cline_per_individual.tsv",
    "tracts": "medieval_tsarfat/02*/outputs/diaspora_ibd_top_tracts.tsv",
    "panel": "eastern_mediterranean/01*/outputs/diaspora/panel.tsv",
    "starts": "eastern_mediterranean/01*/outputs/diaspora/starts.tsv",
}
GRAPHS = ("jewish.jsonl", "alternatives/levant_modern.jsonl", "alternatives/jewish-exploratory.jsonl")


def read(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for part in iter(lambda: f.read(2**22), b""):
            h.update(part)
        return h.hexdigest()


def record(path, name, source):
    return dict(input=name, source=source, bytes=path.stat().st_size, sha256=digest(path))


def table(key):
    return read(SOURCE / (key + ".tsv"))


def stage(anno, catalog):
    inputs = [record(anno, anno.name, "AADR v66.p1 doi:10.7910/DVN/FFIDCW")]
    SOURCE.mkdir(parents=True, exist_ok=True)
    CAT.mkdir(parents=True, exist_ok=True)
    for k, pat in TABLES.items():
        p, = HERE.parent.glob(pat)
        shutil.copyfile(p, SOURCE / (p.name if k == "raw" else k + ".tsv"))
        inputs.append(record(p, k, str(p.relative_to(HERE.parent))))
    for name in ("03_blind/arrays.py", "03_blind/records.py", "02_snowball/data.py", "02_snowball/study.py"):
        p = HERE.parent/"modern_placement"/name
        target = SOURCE/name
        target.parent.mkdir(exist_ok=True)
        shutil.copyfile(p, target)
        inputs.append(record(p, p.name, "modern_placement/"+name))
    for path in GRAPHS:
        p = catalog / path
        shutil.copyfile(p, CAT / p.name)
        inputs.append(record(p, p.name, "genetic-networks/current/" + path))
    linked = set()
    for path in ("merged.jsonl", "context/merged/pedigrees.jsonl"):
        p = catalog/path
        inputs.append(record(p, p.name, "genetic-networks/current/"+path))
        with p.open() as f:
            for obj in map(json.loads, f):
                if obj["kind"] in ("arm", "link"):
                    linked.update((obj["a"], obj["b"]))
    save(SOURCE / "sources.tsv", inputs)

    hist = {r["sample"]: r for r in table("register")}
    qc = {r["sample_id"]: r for r in table("qc")}
    people = {r["id"]: r for r in table("other")}
    roles = dict(zip(("I14851.AG", "I14898.AG", "I14901.AG", "ROQ7",
                      "I6326.AG", "I20703.AG", "I20705.AG"),
                     ["lower_west"]*4 + ["Nubia", "Soqotra", "Soqotra"]))
    peers = []
    with anno.open(encoding="utf-8-sig", errors="replace") as f:
        for a in csv.reader(f, delimiter="\t"):
            if len(a) >= 49 and a[31] == ".." and a[0] not in linked and a[47].lower() == "pass":
                peers.append(dict(id=a[0], individual=a[2]))
            if a and a[0] in ("I20703.AG", "I20705.AG"):
                people[a[0]] = dict(site=a[15], full_date=a[12], assay=a[21], release=a[47],
                                    damage=a[40], mt=a[39], x=a[42], hapcon=a[43], warning=a[48],
                                    review="none", exclude="none", family="..", accession=a[8],
                                    publication=a[6], build="GRCh37")
    save(SOURCE/"unlinked.tsv", peers)
    for k, role in roles.items():
        p = people[k]
        hist[k] = dict(p, sample=k, roster_id=k, role=role, public_series_or_run=p["accession"],
                       gp99=qc.get(k, {}).get("aut_gp99_frac", "NA"))
    for path in GRAPHS[:2]:
        for r in map(json.loads, (CAT / Path(path).name).read_text().splitlines()):
            if r["kind"] == "person" and r["root"] and r["id"] != "ROQ12":
                k, = [k for k, h in hist.items() if r["id"] in (k, h["roster_id"])]
                h = hist[k]
                assert h["full_date"].split(" ")[0] == r["date"].split(" ")[0], (h, r)
                h["graph_id"] = r["id"]
    for k, h in hist.items():
        if k == "SI-45.SG":
            h["graph_id"] = k
        assert h["graph_id"] and h["build"] == "GRCh37" and h["exclude"] == ("GC" if k.startswith("SB") else "none"), k
        assert h["release"].lower().startswith("pass"), (k, h["release"])
    assert len(hist) == len({r["graph_id"] for r in hist.values()}) == 42
    save(OUT / "samples.tsv", list(hist.values()), list(next(iter(hist.values()))))


if __name__ == "__main__":
    stage(Path(sys.argv[1]), Path(sys.argv[2]))
