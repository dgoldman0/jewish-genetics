"""Reconstruct the evidence offline. With --tool, replay against both source releases."""
import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
from subprocess import check_output
import sys

from build import current, BASE, CONTEXT, OUT, QED, ROOT, Sources, build, check, component, read, sha, unique

PROJECTIONS = {
    "members.tsv":"acb9718616fe14ca17961718d5d8408f5e6d4324edabb9ba425a2b864577a166",
    "measurements.tsv":"de2e59529495cf7beafa1e70c94527564389f31dde8a033a67cbcc888d7dcb62"
}


def audit(files):
    for name,digest in PROJECTIONS.items():
        check(sha(files[name]) == digest, name)
    for name,data in files.items():
        check(data == (OUT/name).read_bytes(), "rebuild "+name)
    rows = read(files["relationships.tsv"])
    check(len(rows) == len(unique(rows,"a","b")) == 123, "pair reconciliation")
    labels = Counter(r["evidence"] for r in rows)
    check(labels == dict(recorded=42,parent_child=4,screen_segment=8,lead=3,
                         measured_only=65,time_review=1), labels)
    leads = [r for r in rows if r["genome"]=="1"]
    check((len(leads),sum(int(r["replicated"]) for r in leads),
           sum(int(r["recurring_screen"]) for r in leads)) == (20,18,15), "genome calls")
    check(set((r["a"],r["b"]) for r in rows if r["main_segments"]=="0" and
              r["medieval_starts"]=="2" and r["evidence"]!="measured_only") ==
          {("I14736.AG","ROQ7"),("I14850.AG","I14898.AG"),("I14853.AG","I14898.AG")},
          "new medieval contacts")
    ledger = read(files["reviews.tsv"])
    check(Counter(r["proposal"] for r in ledger) == {"pending":28, "retired":3}, "retirements")
    check({r["window"] for r in ledger if r["follow_up"] == "six_runs"} == {"W0147","W0148"},
          "shared comparison")
    check(all((r["a"],r["b"]) != QED for r in rows), "unresolved proposal entered graph")
    core, = read(files["intersection.tsv"])
    check((core["start_cm"],core["end_cm"],core["sites"],core["stronger_by_null_rank"],
           core["as_dense"],core["outcome"]) == ("61","69","400","3","0","open"), "common window")
    check([(r["pairs"],r["within_starts"]) for r in read(files["comparison.tsv"])] ==
          [("70","69"),("118","72"),("74","69"),("122","72")], "network sizes")
    records = []
    for f in CONTEXT.values():
        layer = [json.loads(line) for line in files[f].splitlines()]
        check(len({r["release"] for r in layer}) == 1, f)
        for r in layer:
            del r["release"]
        records.append(layer)
    check(records[0] == records[1] and len(records[0]) == 85, "inconsistent supplementary context")
    print("Rebuilt both contexts, 46 archive comparisons, 20 genome-wide leads, "
          "18 with replicated support, and 31 eastern reviews.")


def source_check(files):
    for r in read(files["inputs.tsv"]):
        if r["repository"] == "jewish-genetics":
            data = check_output(["git","-C",ROOT,"show",r["revision"]+":"+r["file"]])
            check(sha(data) == r["sha256"],r["file"])


def replay(tool, files):
    sys.path.insert(0,str(tool.resolve()))
    from genetic_network.engine import routes
    from genetic_network.model import Panel,Span,decode
    from genetic_network.pedigrees.search import Layer
    from genetic_network.pedigrees.chains import report as chains

    src = Sources()
    panels = src.panels(tool)
    intervals = read((ROOT/current(BASE+"intervals.tsv")).read_bytes())
    for name, path in CONTEXT.items():
        panel = Panel(panels[name])
        records = [decode(line) for line in files[path].decode().splitlines()]
        check(len(panel.people)==379 and len(panel.modern)==1916 and len(panel.entries)==1566
              and len(panel.candidates)==912, name)
        try:
            Layer(Panel(panels["main" if name=="exploratory" else "exploratory"]), records)
        except ValueError as exc:
            check("Different evidence release" in str(exc),str(exc))
        else:
            raise ValueError("accepted evidence for a different release")
        for mode, context in (("segments", []),("families",records)):
            layer = Layer(panel, context)
            expected, = [r for r in read(files["comparison.tsv"]) if
                         r["mode"]==mode and r["panel"]==name]
            check(sum(map(len,layer.adj.values())) == 2*int(expected["pairs"]), mode)
            check(QED[1] not in component(layer.adj,[QED[0]]), "QED bridge")
            for r in read(files["hidden.tsv"]):
                if (r["panel"],r["mode"]) != (name,mode):
                    continue
                a,b = r["a"],r["b"]
                hidden = Layer(panel,context,hide=[(a,b)])
                check(b not in hidden.adj[a], "hidden evidence leaked")
                found = [t for t in hidden.rank(between=(a,b)) if t["known"] == 2]
                check((",".join(sorted(t["b"] for t in found)) or "none")==r["via"], r)
                span = max((Decimal(t["end_cm"])-Decimal(t["start_cm"]) for t in found
                            if t["chrom"]!="none"), default=0)
                check(span == Decimal(r["longest_common_cm"]), r)
        siblings = ("I14853.AG","I14898.AG")
        family = Layer(panel,records,hide=[siblings])
        trio = (siblings[0],"I14850.AG",siblings[1])
        feasible = {r["model"] for r in family.inspect(trio)[1] if r["feasible"]}
        check(feasible=={"branches_1_1","parent_siblings"},feasible)
        route, = chains(panel,records=records,hide=[siblings],endpoints=siblings)["paths"][0]
        check(json.loads(route["path"])==list(trio) and Decimal(route["continuous_cm"])==0,
              "mother and two children")
        observed = {(r.entry.seed,r.entry.a,r.entry.b,r.people,r.references,r.span)
                    for r in routes(panel,{},all_entries=True) if r.references}
        expected = {(r["seed"],r["a"],r["b"],tuple(r["path"].split(">")),
                     tuple(r["references"].split(">")),
                     Span.parse([int(r[k]) for k in ("chrom","start_bp","end_bp")]
                                                     + [r["start_cm"],r["end_cm"]]))
                    for r in intervals if r["scenario"]==name}
        check(observed==expected, (name,len(observed),len(expected)))
        n = len({p for r in observed for p in r[1:3]})
        check(n==int(src.comparison[name]["with_extension"]), "participant count")
        print(f"{name} matched all {len(observed)} extensions for {n} participants. "
              "Release mismatch rejected and four hidden controls replayed with and without context.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, help="Genetic Network Discovery checkout")
    args = parser.parse_args()
    outputs = build(args.tool)
    audit(outputs)
    if args.tool:
        source_check(outputs)
        replay(args.tool, outputs)
