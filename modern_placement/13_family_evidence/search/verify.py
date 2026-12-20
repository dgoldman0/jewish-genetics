"""Check saved groups, routes and scores. Optional replay reads pinned public Git trees."""
import argparse
from collections import defaultdict
from itertools import pairwise, product
from math import isclose
from statistics import mean

import json
from pathlib import Path
from run import OUT, HERE, run
from build import QED, ROOT, EAST, check, pair, read, sha, unique

PUBLIC = HERE.parent/"outputs"


def graph(mode):
    edges = defaultdict(set)
    for r in read((PUBLIC/"relationships.tsv").read_bytes()):
        if int(r["main_segments"]) or (mode=="families" and r["evidence"] not in
                                      {"measured_only","time_review"}):
            edges[r["a"]].add(r["b"])
            edges[r["b"]].add(r["a"])
    return edges


def folds(mode, adj):
    measured = defaultdict(list)
    for r in read((PUBLIC/"measurements.tsv").read_bytes()):
        if r["main"]=="1":
            measured[pair(r["a"],r["b"])].append(r)
    records = [r for r in read((OUT/"hidden.tsv").read_bytes()) if r["mode"]==mode]
    check(unique(records,"a","b").keys() == measured.keys(),"missing folds")
    for r in records:
        a,b = r["a"],r["b"]
        paths = {(a,x,b) for x in adj[a] & adj[b]}
        if not paths:
            paths = {(a,x,y,b) for x in adj[a]-{b} for y in adj[b]-{a} if y in adj[x]}
        check(paths == {tuple(p) for p in json.loads(r["via"])} and len(paths)==int(r["paths"]),r)
        matched = False
        for path in paths:
            spans = [measured.get(pair(x,y),[]) for x,y in pairwise((*path,a))]
            for choices in product(*spans):
                if len({s["chrom"] for s in choices}) != 1:
                    continue
                bp = min(int(s["end_bp"]) for s in choices) - max(int(s["start_bp"]) for s in choices)
                cm = min(float(s["end_cm"]) for s in choices) - max(float(s["start_cm"]) for s in choices)
                matched |= bp > 0 and cm >= 4
        check(int(r["localized"])==int(matched),r)
    for maximum in (1,2):
        missed = set()
        for a in adj:
            reach = set(adj[a])
            for _ in range(maximum):
                reach |= {v for u in reach for v in adj[u]}
            missed.update(pair(a,b) for b in reach-adj[a]-{a})
        row, = [r for r in read((OUT/"recovery.tsv").read_bytes())
                if r["mode"]==mode and int(r["maximum"])==maximum]
        found = [r for r in records if r["paths"]!="0" and int(r["intermediaries"])<=maximum]
        check(len(records)==int(row["tested"])==70 and len(found)==int(row["retrieved"]) and
              len(missed)==int(row["open_pairs"]) and
              sum(int(r["localized"]) for r in found)==int(row["localized"])==3, row)


def rectangles(mode, adj, direct):
    left = {QED[0]}
    while True:
        before = len(left)
        left |= {v for u in left for v in adj[u]}
        if len(left)==before:
            break
    right = {"QED-2.SG","QED-7.SG"}
    rows = [r for r in read((OUT/"scores.tsv").read_bytes()) if r["mode"]==mode]
    check(unique(rows,"a","b").keys()=={pair(a,b) for a,b in product(left,right)}, mode)
    for r in rows:
        p = r["a"],r["b"]
        data = direct[p]
        check(all(r[k]==data[k] for k in ("z","z_tv","trigger","joint")) and
              (r["n"],r["tv"])==(data["all_n"],data["tv_n"]),p)
        check(r["bridge"] == ("scored" if "QED-2.SG" in p else "absent"),p)
    for field in ("z","z_tv"):
        results, = [r for r in read((OUT/"groups.tsv").read_bytes())
                    if r["context"]==mode and r["score"]==field]
        values = {(r["a"],r["b"]):float(r[field]) for r in rows}
        top = max(values,key=values.get)
        check(len(values)==int(results["cells"]) and values[top]==float(results["maximum"])
              and values[QED]==float(results["focal"]) and top==pair(results["a"],results["b"])
              and int(results["other_fit_scored"])==len(left)
              and int(results["at_least_focal"])==sum(s>=values[QED] for s in values.values()),field)
        check(isclose(mean(s for p,s in values.items() if p!=top),float(results["mean_without_max"]))
              and isclose(mean(s for p,s in values.items() if not set(p)&set(top)),
                          float(results["mean_without_people"])),field)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent",type=Path,help="parent of all four public checkouts")
    args = parser.parse_args()
    path = EAST+"direct/pairs.tsv"
    content = (ROOT/path).read_bytes()
    inputs = read((OUT/"inputs.tsv").read_bytes())
    check([r["sha256"] for r in inputs if r["file"]==path] == [sha(content)],"regional source")
    direct = {pair(r["id1"],r["id2"]):r for r in read(content)}
    for mode in ("segments","families"):
        adj = graph(mode)
        folds(mode,adj)
        rectangles(mode,adj,direct)
    print("Checked 140 masked trials and both complete regional comparisons independently.")
    if args.parent:
        for name,data in run(args.parent).items():
            check(data==(OUT/name).read_bytes(),name)
        print("Reproduced all five tables from the four public workspaces.")
