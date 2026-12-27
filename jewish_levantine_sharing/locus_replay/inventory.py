"""Build pair queries exclusively from the main, imputed Jewish network."""
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
ROOT = HERE.parents[1]
GND = ROOT.parent / "genetic-network-discovery"
CAT = ROOT.parent / "genetic-networks/current"
sys.path.insert(0, str(GND))
from genetic_network import loci

MAIN = ("jewish.jsonl", "context/jewish/pedigrees.jsonl")
ALT = ("alternatives/jewish-exploratory.jsonl", "context/jewish/exploratory.jsonl")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, rows):
    with (OUT / (name+".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def record(path, name, source):
    return dict(input=name, source=source, bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def report(files):
    panel = loci.Panel.read(CAT / files[0])
    assert float(panel.minimum) == 4
    return loci.report(panel, records=loci._read(CAT / files[1]), independent=True)["loci"][0]


def networks(files):
    return [record(CAT / f, f, "genetic-networks release "+CAT.resolve().name) for f in files]


def inventory():
    OUT.mkdir(exist_ok=True)
    meta = HERE.parent / "outputs/samples.tsv"
    samples = {r["graph_id"]: r for r in read(meta)}
    pairs, groups = [], {}
    for r in report(MAIN):
        if r["size"] != 2 or r["basis"] != "measured":
            continue
        ids = json.loads(r["people"])
        for x, group in zip(ids, json.loads(r["families"]), strict=True):
            assert groups.setdefault(x, group) == group
        if r["chrom"] in (4, 6):
            continue
        (a, b, ref), = json.loads(r["references"])
        assert {a, b} == set(ids)
        pairs.append(dict(locus_id=f"P{len(pairs)+1:04d}", chrom=r["chrom"],
                          start_bp=r["start_bp"], end_bp=r["end_bp"], length_cm=r["length_cm"],
                          members=",".join(samples[x]["sample"] for x in ids),
                          graph_ids=",".join(ids), ref=ref, locus=r["locus"]))
    rows = [dict(**samples[x], block=groups[x]) for x in sorted(groups)]
    assert len({r["sample"] for r in rows}) == len(rows) == 29
    assert all(r["build"] == "GRCh37" and r["exclude"] in ("none", "GC") for r in rows)
    save("samples", rows)
    save("seeds", pairs)
    save("local_inputs", networks(MAIN)+[
        record(Path(loci.__file__), "genetic_network/loci.py", "genetic-network-discovery 34c6adaa"),
        record(meta, "jewish_levantine_sharing/outputs/samples.tsv", "Public roster at 1640572"),
        record(HERE / "DESIGN.md", "DESIGN.md", "Retrospective design at 4cae7e9")])
    print(len(pairs), "pairs", len(rows), "people", len(set(groups.values())), "groups")


if __name__ == "__main__":
    inventory()
