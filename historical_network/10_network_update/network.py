"""Preserve the public discovery results and keep the separate carrier comparison identifiable."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

from common import HERE, OUT, SOURCE, digest, read, require, save

SNAP = HERE/"network"
TOOL = "6eb5d8e208995596ba245df4f7e71134ddcac420"
EVIDENCE = "84b17c9e727cbe067fb5edbe1e38a2ae18d186c8"
BASE = "applications/jewish/update/"
TABLES = ("comparison","admitted","retired","intersections","handoff","batch","preview","pairs","samples",
          "participants","intervals","reach","example","routes")
REFERENCES = ("build.py","evidence.py","handoff.py","replay.py","verify.py","evidence/manifest.tsv",
              "outputs/panel.jsonl","outputs/exploratory.jsonl")
PIN = "822f596e10945c24bded30a84c06427452ce1009fb8c05d063187cf69544ca2c"


def materials(tool, out):
    out.mkdir()
    inventory = []

    def take(repo, revision, path, file="reference"):
        data = check_output(["git","-C",str(repo),"show",f"{revision}:{path}"])
        inventory.append(dict(repository="jewish-genetics" if revision == SOURCE else "genetic-network-discovery",
                              revision=revision, source=path, file=file, bytes=len(data),
                              sha256=sha256(data).hexdigest()))
        if file != "reference":
            (out/file).write_bytes(data)
        return data

    for name in TABLES:
        take(tool, TOOL, BASE+"outputs/"+name+".tsv", name+".tsv")
    for path in REFERENCES:
        data = take(tool, TOOL, BASE+path)
        if path.endswith("manifest.tsv"):
            for r in csv.DictReader(StringIO(data.decode()),delimiter="\t"):
                require(r["revision"] == EVIDENCE and digest(OUT/Path(r["file"]).name)==r["sha256"],
                        "Public evidence revision")
    # The primary study had already counted incompatible markers for these panels.
    # Retain the reported counts separately from any search or graph admission.
    data = take(HERE, SOURCE, "medieval_jewish_kinship/outputs/stage4d_chr9_modern_carriers.tsv")
    rows = list(csv.DictReader(StringIO(data.decode()),delimiter="\t"))
    require(Counter(x["panel"] for x in rows)=={"Modern_AJ_GH272":272,"1000G_CEU":44,"1000G_TSI":56},
            "Separate modern comparison")
    context = []
    for panel in ("Modern_AJ_GH272","1000G_CEU","1000G_TSI"):
        group = [r for r in rows if r["panel"]==panel]
        low = [r for r in group if int(r["n_incomp"])*100 < int(r["n_called"])]
        nearest = sorted(group,key=lambda r:float(r["incomp_rate"]))[:len(low)+1]
        context.append(dict(panel=panel, n=len(group), below_one_percent=len(low),
                            closest_and_next=",".join(r["n_incomp"]+"/"+r["n_called"] for r in nearest),
                            use="external_comparison_only"))
    save(out/"chr9_context.tsv",context)
    save(out/"inputs.tsv",inventory)


def verify(tool=None):
    require(digest(SNAP/"inputs.tsv")==PIN, "Snapshot manifest")
    for r in read(SNAP/"inputs.tsv"):
        if r["file"]!="reference":
            require(digest(SNAP/r["file"])==r["sha256"], r["file"])
    if tool:
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"network"
            materials(tool,root)
            require({f.name for f in root.iterdir()}=={f.name for f in SNAP.iterdir()},"Snapshot inventory")
            for f in root.iterdir():
                require(f.read_bytes()==(SNAP/f.name).read_bytes(), f.name)
    by_tier = {x["scenario"]:x for x in read(SNAP/"comparison.tsv")}
    for key,file in (("main","panel.jsonl"),("exploratory","exploratory.jsonl")):
        release, = [r for r in read(SNAP/"inputs.tsv") if r["source"]==BASE+"outputs/"+file]
        require(release["sha256"]==by_tier[key]["release"], "Panel identity")
    expected = {"10/"+r["ref"]:r for r in read(OUT/"candidates.tsv") if r["status"] in ("main","exploratory")}
    links = read(SNAP/"admitted.tsv")
    require(len(expected)==len(links)==22 and set(expected)=={r["ref"] for r in links},"Added links")
    for row in links:
        r = expected[row["ref"]]
        require(row["tier"]==r["status"] and all(row[k]==r[k] for k in
                ("a","b","stage","chrom","start_bp","end_bp","start_cm","end_cm","check","audit")),
                "Historical interval")
    older = HERE.parent/"09_network_discovery"/"outputs"
    old = read(older/"batch.tsv")
    new = read(SNAP/"batch.tsv")
    handoff = read(SNAP/"handoff.tsv")
    require(len(old)==len(new)==len(handoff)==6, "Outstanding requests")
    for a,b,h in zip(old,new,handoff,strict=True):
        require(a["request"]==h["previous"] and b["request"]==h["current"] and
                b["status"]==h["status"]=="pending" and
                all(a[k]==b[k] for k in a if k not in ("request","status")), "Unchanged work")
    closed = read(SNAP/"retired.tsv")
    proposals = read(HERE.parents[1]/"modern_placement/08_single_seed"/"outputs"/"review.tsv")
    identity = ("chrom","start_bp","end_bp","start_cm","end_cm")
    prior_windows = {(r["recent"],r["earlier"],*(r[k] for k in identity)) for r in proposals}
    require(len(prior_windows)==287 and
            all((r["origin"],r["target"],*(r[k] for k in identity)) in prior_windows for r in closed),
            "Measured single-person nominations")
    require(len(closed)==9 and all(r["overlap_cm"]=="0" for r in closed) and
            {r["request"] for r in read(older/"directed.tsv")} <= {r["previous"] for r in closed} and
            not {r["request"] for r in old} & {r["previous"] for r in closed}, "Closed windows")
    people = read(SNAP/"participants.tsv")
    require(len(people)==len({x["participant"] for x in people})==1916, "Participant register")
    for name in ("original","main","exploratory"):
        result = by_tier[name]
        intervals = [r for r in read(SNAP/"intervals.tsv") if r["scenario"]==name]
        counts = Counter(i for r in intervals for i in (r["a"],r["b"]))
        require(all(int(r[name+"_intervals"])==counts[r["participant"]] for r in people),"Per-person routes")
        require(len(counts)==int(result["with_extension"]) and len(intervals)==int(result["intervals"]) and
                sum(int(r["entries"])>0 for r in people)==int(result["with_entry"])==619 and
                sum(int(r[name+"_eligible"])>0 for r in people)==int(result["with_lead"]),"Public starts")
        require({r["path"].split(">")[-1] for r in read(SNAP/"routes.tsv")
                 if r["scenario"]==name} == {p for r in read(SNAP/"reach.tsv")
                 if r["scenario"]==name for p in r["people"].split(",")},"Reach from each origin")
    gains=[x for x in read(SNAP/"intervals.tsv") if x["new"]=="1"]
    require(len(gains)==2 and all(r["scenario"]=="exploratory" and r["references"]=="10/4b/225"
                                  for r in gains), "Exploratory continuations")
    require([(r["below_one_percent"],r["closest_and_next"]) for r in read(SNAP/"chr9_context.tsv")] ==
            [("2","0/557,2/558,27/558"),("0","56/1615"),("0","72/1615")],"Separate carrier evidence")
    print("Verified the network release, 22 historical segments, six open requests and 1,916 public starts.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    materials(args.tool,args.out)
