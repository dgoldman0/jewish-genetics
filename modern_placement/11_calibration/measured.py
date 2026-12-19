"""Check a compact copy of the public worker results against both repositories."""
import json
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from inputs import FIELDS, HERE, VOTES, digest, pair, read, require, save

TOOL = "e0023a317cd165ab0ce781cb76e07283cd8b1724"
BASE = "applications/jewish/measurement/outputs/"
SAVED = HERE/"measurement"
TABLES = ("runs.tsv","elapsed.tsv","batches.tsv","main.tsv","exploratory.tsv","inputs.tsv")


def materialize(repo,dest):
    dest.mkdir()
    inventory=[]
    for name in (*TABLES,"sequence.tsv","measured.jsonl"):
        value=subprocess.check_output(["git","-C",str(repo),"show",TOOL+":"+BASE+name])
        local=("worker_inputs.tsv" if name=="inputs.tsv" else name) if name in TABLES else "reference"
        if local!="reference":
            (dest/local).write_bytes(value)
        inventory.append(dict(source=BASE+name,revision=TOOL,file=local,size_bytes=len(value),
                              sha256=sha256(value).hexdigest()))
    save(dest/"inputs.tsv",inventory)


def verify(work,tool=None):
    require(digest(SAVED/"inputs.tsv")=="bd4d5594cc264594e85990c0c73a2d288658b09e52d49f9497fc57b99e96c57c",
            "Worker snapshot")
    for r in read(SAVED/"inputs.tsv"):
        if r["file"]!="reference":
            require(digest(SAVED/r["file"])==r["sha256"],"Worker output")
    paths={r["file"]:r["sha256"] for r in read(SAVED/"worker_inputs.tsv")}
    for name in ("counts.py","worker.py","inputs.py"):
        require(digest(HERE/name)==paths[name],"Worker source changed "+name)
    overlap=read(HERE/"outputs"/"overlap.tsv")
    for name in ("main","exploratory"):
        require(read(SAVED/(name+".tsv"))==[{k:v for k,v in r.items() if k!="scenario"}
                for r in overlap if r["scenario"]==name],"Independent overlap calculation")
    runs=read(SAVED/"runs.tsv")
    require([(r["stop"],r["completed"],r["historical_people"]) for r in runs]==[
            ("pair_budget","12","3"),("exhausted","142","17"),("exhausted","325","26")],"Worker runs")
    if not tool:
        return
    with TemporaryDirectory() as temp:
        dest=Path(temp)/"measurement"
        materialize(tool,dest)
        require(digest(dest/"inputs.tsv")==digest(SAVED/"inputs.tsv"),"Pinned tool results")
    data=subprocess.check_output(["git","-C",str(tool),"show",TOOL+":"+BASE+"measured.jsonl"])
    people={r["person"]:r["direct"] for r in read(HERE/"outputs"/"people.tsv") if r["role"]=="medieval"}
    counts={role:{x["source_row"]:x for x in read(work/"original"/"work"/(role+".tsv"))}
            for role in VOTES}
    seen=set()
    for line in data.splitlines():
        r=json.loads(line)
        k=pair(r["a"],r["b"])
        require(k not in seen and r["complete"] and k[0]!=k[1] and set(k)<=set(people.values())
                and r["release"]==paths["panel.jsonl"],"Worker pair")
        seen.add(k)
        for t in r["tracts"]:
            for role in VOTES:
                x=counts[role].pop(t["segment"])
                require(k==pair(people[x["a"]],people[x["b"]]) and t[role]=={f:x[f] for f in FIELDS}
                        and t["span"]==[int(x[v]) for v in ("chrom","start_bp","end_bp")]+
                                       [x["start_cm"],x["end_cm"]],"Worker marker counts")
    require(len(seen)==325 and not any(counts.values()),"Incomplete marker comparison")
    print("Matched fresh measurements to all 325 medieval surveys, including all 5,120 count fields.")


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tool",type=Path)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    materialize(args.tool,args.out)
