"""Verify the study's compact copy, original coordinates, dates and conditional counts."""
import sys
import argparse
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current

from snapshot import OUT, HERE, TOOL, STUDY, SNAPSHOT, materialize

PIN = "2e5e1dcab5ae2b4608327fb72740dd32d2a56aa7761c30b3ee31d33e13305975"


def require(ok, name):
    if not ok:
        raise ValueError(name)


def read(name, folder=OUT):
    with (folder/(name+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def files(tool):
    require(sha256((OUT/"inputs.tsv").read_bytes()).hexdigest() == PIN, "Manifest identity")
    for row in read("inputs")+read("sources"):
        if row["repository"] == "genetic-network-discovery":
            require(row["revision"]==TOOL, "Tool revision")
            if row["file"]=="reference":
                continue
            file = OUT/row["file"]
        else:
            require(row["revision"]==STUDY and row["repository"]=="jewish-genetics", "Study revision")
            file = HERE.parents[1]/current(row["file"])
        require(file.stat().st_size == int(row["size_bytes"]) and
                sha256(file.read_bytes()).hexdigest()==row["sha256"], file)
    if tool:
        with TemporaryDirectory() as tmp:
            materialize(tool, Path(tmp))
            for name in [*SNAPSHOT.values(), "inputs.tsv"]:
                require((Path(tmp)/name).read_bytes()==(OUT/name).read_bytes(), name)


def check():
    prior = HERE.parents[1]/"modern_placement/08_single_seed/outputs"
    back = HERE.parents[1]/"modern_placement/04_backward/outputs"
    embargo = {r[k] for r in read("people", HERE.parent/"06_replay/outputs")
               if r["panel"]=="older" for k in ("person", "direct")}
    original = {(r["recent"],r["earlier"],r["chrom"],r["start_bp"]):r for r in read("review", prior)}
    held = read("held")
    require(len(held)==4 and all({r["origin"],r["target"]} & embargo for r in held), "Forecast protection")
    require(sum(r["source"]=="08_single_seed" for r in held)==3, "First-interval holds")
    batch = read("batch")
    targets = {r["target"] for r in batch}
    require(len(batch)==len(targets)==len({r["origin"] for r in batch})==6, "Distinct checks")
    for r in batch:
        x = original[r["origin"],r["target"],r["chrom"],r["start_bp"]]
        require(all(x[k]==r[k] for k in ("start_cm", "end_cm", "end_bp")), "Nominated interval")
        for old, new in (("recent","origin"), ("earlier","target")):
            require(r[new] not in embargo and all(x[old+"_"+k] == r[new+"_"+k]
                    for k in ("date", "assay", "review")), "Review details")
        require(r["status"]=="issued" and x["review"]=="pending" and
                r["peers"]==x["usable"] and int(r["peers"])>=5, "Work status")
    windows = {r["seed"]:r["window"] for r in read("seeds",back)}
    later = {(r["recent"],r["earlier"],windows[r["seed"]]) for r in read("paths",back)
             if r["recent"] in targets and r["earlier"] not in embargo}
    count = read("opportunities")[0]
    require((len(later),len({(a,b) for a,b,_ in later}),len({b for _,b,_ in later}))==
            tuple(int(count[k]) for k in ("windows","pairs","destinations"))==(97,56,31),
            "Conditional opportunity count")
    for r in batch:
        require(len({b for a,b,_ in later if a==r["target"]})==int(r["onward"]), "Onward count")
    q = {r["id"]:r for r in read("quality",back) if r["exclude"]=="none"}
    require(Counter(q[b]["country"] for b in targets)=={"Hungary":5,"Austria":1}, "Locations")
    require(all(q[r["origin"]]["site"].startswith("Erfurt") for r in batch), "Origins")
    require([r["historical_people"] for r in read("handoff")] == ["1","2","3"], "Historical replay")
    require({r["participant"] for r in read("overlap")} == {r["person"] for r in read("trace",prior)},
            "Modern example")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, help="optional independent tool repository")
    args = parser.parse_args()
    files(args.tool)
    check()
    print("Verified 6 pending comparisons, 4 forecast exclusions and 97 conditional follow-ups.")
