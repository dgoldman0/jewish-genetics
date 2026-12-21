"""Exercise the public search interfaces with committed evidence and precomputed scores."""
import argparse
from itertools import pairwise, product
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from build import ROOT, QED, EAST, check, pair, read, sha, tsv

OUT = HERE / "outputs"
RELEASE = "releases/e4fd8a025aab71c722ca1e58b4da6250d72f65a3494a14ef84dd7a6750ca1045/"
VERSIONS = {
    "genetic-networks": "26a784840c04055c4836d506a939486fc81c4349",
    "genetic-network-discovery": "d34c1b7079682d06f93b3def3bf88d8aef1dd5ed",
    "adna-cross-site-kinship": "3b83d9f0553ec80bab714452480d220826fe3b8c",
    "jewish-genetics": "d93563417026dde62861464e348bf731515cee91"
}


def localized(layer, hidden, path):
    spans = [r.span for r in layer.links[hidden]]
    for a,b in pairwise(path):
        spans = [common for s in spans for r in layer.links.get(pair(a,b),())
                 if (common := s.intersect(r.span, layer.panel.minimum))]
    return bool(spans)


def replay(panel, records, previous):
    from genetic_network.pedigrees.search import Layer
    from genetic_network.pedigrees.chains import shortest

    old = {(r["a"],r["b"]):r for r in previous if r["source"]=="jewish"}
    original = Layer(panel)
    check(original.links.keys() == old.keys(), "different measured pairs")
    totals, folds = [], []
    for mode, context in (("segments",[]), ("families",records)):
        intact = Layer(panel,context)
        missing = {pair(p[0],p[-1]):len(p)-2 for p in shortest(intact,maximum=2)}
        for edge in sorted(old):
            trial = Layer(panel,context,hide=[edge])
            check(edge[1] not in trial.adj[edge[0]] and edge not in trial.evidence, edge)
            paths = list(shortest(trial, maximum=2, endpoints=edge))
            depth = len(paths[0])-2 if paths else 0
            match = int(any(localized(original,edge,p) for p in paths))
            if mode == "segments":
                check((old[edge]["minimum"],old[edge]["matches_hidden"]) ==
                      (str(depth or "NA"),str(match)), ("dated control",edge))
            folds.append(dict(mode=mode,a=edge[0],b=edge[1],intermediaries=depth or "NA",
                              paths=len(paths),localized=match,via=json.dumps(sorted(paths))))
        for k in (1,2):
            found = [r for r in folds if r["mode"] == mode and r["paths"] and r["intermediaries"]<=k]
            totals.append(dict(mode=mode,maximum=k,open_pairs=sum(d<=k for d in missing.values()),
                               tested=len(old),retrieved=len(found),localized=sum(r["localized"] for r in found)))
    return totals,folds


def group_check(panel, records, regional, bridge):
    from genetic_network.pedigrees.search import Layer
    from genetic_network.pedigrees.groups import split, report

    fits = {}
    for name, rows, a, b in (("regional",regional,"id1","id2"),("bridge",bridge,"a","b")):
        fits[name] = {pair(r[a],r[b]):r for r in rows}
        check(len(fits[name]) == len(rows), ("duplicate",name))
    results, cells = [], []
    for mode, context in (("segments",[]),("families",records)):
        left,right = split(Layer(panel,context),*QED)
        check(set(right)=={"QED-2.SG","QED-7.SG"} and set(left)<=panel.roots, "group membership")
        keys = [pair(a,b) for a,b in product(left,right)]
        available = sum(fits["bridge"].get(p,{}).get("status")=="scored" for p in keys)
        check(all(p in fits["regional"] for p in keys), "regional rectangle incomplete")
        measures = []
        for p in keys:
            r = fits["regional"][p]
            check(r["trigger"] == r["joint"] == "0" and r["original"]!="check_identity",p)
            cells.append(dict(mode=mode,a=p[0],b=p[1],n=r["all_n"],tv=r["tv_n"],z=r["z"],z_tv=r["z_tv"],
                              trigger=r["trigger"],joint=r["joint"],
                              bridge=fits["bridge"].get(p,{}).get("status","absent")))
            for field in ("z","z_tv"):
                measures.append(dict(release=panel.digest,a=p[0],b=p[1],mode=field,value=r[field]))
        with TemporaryDirectory() as folder:
            path = Path(folder)/"measurements.tsv"
            path.write_bytes(tsv(measures))
            tables = report(panel, groups=QED, records=context, measurements=path)
        for r in tables["groups"][0]:
            field = r["mode"]
            focal = float(fits["regional"][QED][field])
            rank = sum(float(fits["regional"][p][field]) >= focal for p in keys)
            results.append(dict(context=mode,score=field,other_fit_scored=available,
                                focal=focal,at_least_focal=rank,**{k:r[k] for k in
                                ("left","right","cells","a","b","maximum","mean_without_max",
                                 "mean_without_people","substitutes")}))
    return results,cells


def run(parent):
    # Read the exact engine revision used for the five registered tables.
    with TemporaryDirectory() as tmp:
        sys.path.insert(0, tmp)
        try:
            return reproduce(parent, Path(tmp))
        finally:
            sys.path.remove(tmp)


def reproduce(parent, folder):
    manifest = []
    def source(repo, path):
        rev = VERSIONS[repo]
        content = check_output(["git","-C",parent/repo,"show",rev+":"+path])
        manifest.append(dict(repository=repo,revision=rev,file=path,bytes=len(content),sha256=sha(content)))
        return content

    engine = "genetic-network-discovery"
    tool = parent/engine
    tree = check_output(["git","-C",tool,"ls-tree","-r","--name-only",VERSIONS[engine],
                         "--","genetic_network"]).decode().splitlines()
    for file in tree:
        if file.endswith(".py"):
            dest = folder/file
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(source(engine,file))
    from genetic_network.model import Panel,decode

    def load(path):
        data = source("genetic-networks",RELEASE+path)
        return [decode(line) for line in data.decode().splitlines()]

    adna = "adna-cross-site-kinship"
    hidden = read(source(adna,"10_dated_networks/outputs/hidden.tsv"))
    bridge = read(source(adna,"09_network_bridges/outputs/scores.tsv"))
    direct = read(source("jewish-genetics",EAST+"direct/pairs.tsv"))
    summary,folds = replay(Panel(load("jewish.jsonl")),load("context/jewish/pedigrees.jsonl"),hidden)
    results,cells = group_check(Panel(load("merged.jsonl")),load("context/merged/pedigrees.jsonl"),
                                direct,bridge)
    return {name+".tsv":tsv(rows) for name,rows in (("recovery",summary),("hidden",folds),
            ("groups",results),("scores",cells),("inputs",manifest))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent", type=Path, default=ROOT.parent)
    files = run(parser.parse_args().parent)
    OUT.mkdir(exist_ok=True)
    for name,data in files.items():
        (OUT/name).write_bytes(data)
    for name in ("recovery.tsv","groups.tsv"):
        print(files[name].decode(),end="")
