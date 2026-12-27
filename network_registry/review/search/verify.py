"""Replay the exact public before and after releases with the same Discovery checkout."""
import argparse
from collections import Counter, defaultdict
from copy import copy
import csv
from decimal import Decimal
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[3]
TOOL = PARENT / "genetic-network-discovery"
sys.path.insert(0, str(TOOL))
from genetic_network import loci
from genetic_network.chronology import calendar
from genetic_network.model import Panel, decode, require
from genetic_network.pedigrees import chains
from genetic_network.pedigrees.search import Layer
from genetic_network.pedigrees.validation import TIERS

BEFORE = "a3e4119d8f9a3b45fa038078666fffda24a2fa8be057bdf8be8577c805382657"
AFTER = "cdf547bc42e35c12c6c73db7c172854750ee4291c9e349a49b2ebdcac312e4c3"
FILES = ("merged.jsonl", "jewish.jsonl", "context/merged/pedigrees.jsonl", "context/merged/validation.jsonl")
NORWICH = HERE.parents[2]/"historical_network/17_sb604_19panel_screen"


def rows(path):
    return [decode(line) for line in path.read_text().splitlines()]


def compare(old, new):
    for path in ("membership.tsv", "maps.tsv", "identities.tsv", "jewish.jsonl",
                 "alternatives/jewish-exploratory.jsonl"):
        require((old/path).read_bytes() == (new/path).read_bytes(), path)
    first, second = rows(old/FILES[0]), rows(new/FILES[0])
    require(first[1:] == second[1:] and dict(first[0], sources=second[0]["sources"]) == second[0],
            "Measured panel changed beyond source revisions")
    panel = Panel.read(new/FILES[0])
    require([dict(r,release=panel.digest) for r in rows(old/FILES[2])] == rows(new/FILES[2]), "family records")
    for path in ("lineages.jsonl","regional_lineages.jsonl","projection.jsonl"):
        old_rows,new_rows=[rows(p/"context/merged"/path) for p in (old,new)]
        require([dict(r,release=panel.digest) if "release" in r else r for r in old_rows] == new_rows, path)
    print("Verified identical measured records, families, membership, maps, identities and lineage content.")


def components(adj):
    todo=set(adj)
    sizes=[]
    while todo:
        start=todo.pop()
        queue=[start]
        for who in queue:
            other=adj[who] & todo
            todo.difference_update(other)
            queue.extend(other)
        sizes.append(len(queue))
    return len(sizes), max(sizes)


def inspect_paths(folder, layer, paths, index, overlaps):
    """Report exact histories and the toolkit's longest interval through each shortest path."""
    def study_rows(name):
        with (folder/"context/jewish/review"/(name+".tsv")).open() as f:
            return list(csv.DictReader(f,delimiter="\t"))
    strict = {"jewish/"+r["ref"] for r in study_rows("reserved") if r["strict"]=="1"}
    sensitivity = copy(layer)
    sensitivity.links = {k:[link for link in links if link.ref in strict] for k,links in layer.links.items()}
    cases = study_rows("phase_review_primary")
    with (NORWICH/"outputs/sb604_3way_diploid_loci.tsv").open() as f:
        trios = list(enumerate(csv.DictReader(f,delimiter="\t"),2))
    backward = Counter(tuple(sorted((r["origin"],r["target"]))) for r in study_rows("backward"))
    routes = defaultdict(list)
    for path in paths:
        routes[path[0],path[-1]].append(path)
    for (a,b),options in sorted(routes.items()):
        prior=layer.validation.priors.get((a,b),[])
        tests=sorted({r["test"] for r in prior})
        label=("No linked prior" if not tests else
               "Exploratory only" if tests==["jewish-exploratory"] else "Other prior results")
        shared=[]
        for path in options:
            span,refs=chains.common(layer,path)
            if span is None:
                continue
            tight,_=chains.common(sensitivity,path)
            cases_here=[r["case_id"] for r in cases if set(r["people"].split(","))==set(path)
                        and int(r["chrom"])==span.chrom and float(r["win_start_cm"])<float(span.end_cm)
                        and float(span.start_cm)<float(r["win_end_cm"])]
            # A three-person test belongs to the entire ordered path, including the intermediary.
            (line,trio),=[(i,r) for i,r in trios if r["tier"]=="main_12cm" and
                          (r["person_a"],r["bridge_b"],r["person_c"]) in (path,path[::-1]) and
                          int(r["chrom"])==span.chrom and Decimal(r["start_cm"])==span.start_cm and
                          Decimal(r["end_cm"])==span.end_cm]
            expected=("jewish/"+trio["ref_ab"],"jewish/"+trio["ref_bc"])
            require(refs==(expected if trio["person_a"]==a else expected[::-1]), "Study 17 intervals")
            shared.append(span.length)
            overlaps.append(dict(a=a,b=b,via=" / ".join(path[1:-1]),chrom=span.chrom,
                overlap_cm=str(span.length),strict_cm=str(tight.length if tight else 0),
                joint_sites=trio["n99"],conflicts=trio["c3_all"],transversions=trio["tv_n99"],
                tv_conflicts=trio["c3_tv"],study17_line=line,
                start_bp=span.start_bp,end_bp=span.end_bp,start_cm=span.start_cm,end_cm=span.end_cm,
                copy_review=" / ".join(cases_here) or "None",references=" / ".join(refs)))
        index.append(dict(a=a,b=b,history=label,prior_records=len(prior),shortest_paths=len(options),
                          max_overlap_cm=str(max(shared,default=0)),backward_windows=backward[a,b],
                          tests=" / ".join(tests) or "None"))
    require(len(index)==287 and sum(r["shortest_paths"] for r in index)==775 and
            sum(r["prior_records"]>0 for r in index)==92, "Indirect pair coverage")
    require(len(overlaps)==4 and {r["chrom"] for r in overlaps}=={2,3,5,14} and
            [r["chrom"] for r in overlaps if r["strict_cm"]!="0"]==[14] and
            {r["copy_review"] for r in overlaps}=={"None","L2b_chr14_3site_drop","L3b_chr5_I14903_anc"},
            "Check continuous spans and previous copy reviews")
    require([(r["chrom"],r["joint_sites"],r["transversions"]) for r in overlaps if r["conflicts"]=="0"]
            ==[(14,"2129","470")], "Study 17 three-person compatibility")


def search(folder, summary, examples, region, index, overlaps):
    panel = Panel.read(folder/FILES[0])
    roots = Panel.read(folder/FILES[1]).roots
    records = rows(folder/FILES[2])
    require(len(roots)==32, "medieval starting people")
    current = folder.name == AFTER
    counts=[]
    for threshold in (None,*TIERS):
        layer = Layer(panel,records,validation=folder/FILES[3],min_validation=threshold)
        adj = {x:layer.adj[x] & roots for x in roots}
        require(all(layer.adj[x]==adj[x] for x in roots), "New contact beyond root set")
        pairs = sum(map(len,adj.values()))//2
        counts.append(pairs)
        paths=[p for p in chains.shortest(layer,maximum=2) if p[0] in roots and p[-1] in roots]
        missing=Counter((p[0],p[-1]) for p in paths)
        groups,largest=components(adj)
        summary.append(dict(release=folder.name[:8],minimum=threshold or "none",
                       all_eligible_pairs=sum(map(len,layer.adj.values()))//2,
                       medieval_pairs=pairs,medieval_isolates=sum(not adj[x] for x in roots),
                       components=groups,largest=largest,reachable_missing=len(missing),
                       shortest_paths=sum(missing.values()),with_prior=sum(k in layer.validation.priors for k in missing)))
        if threshold=="V1" and current:
            inspect_paths(folder,layer,paths,index,overlaps)
            times,_=calendar(panel.people,layer.births,[],panel.digest)
            for pair in [("I13863.AG.TW","I14736.AG"),("I14847.SG","I14897.AG.TW")]:
                matches,paths=chains.search(layer,times,endpoints=pair)
                hit,=matches
                history=json.loads(hit["prior_results"])
                require(any(r["test"]=="jewish-erfurt-extended" and "audit fail" in r["outcome"]
                            for r in history), "missing previous result")
                examples.append(dict(a=pair[0],b=pair[1],paths=len(paths),minimum=hit["weakest_validation"],
                           best_path=hit["best_path"],continuous_cm=hit["continuous_cm"],prior_results=hit["prior_results"]))
    require(counts==([97,96,93,0,0,0] if current else [97,0,0,0,0,0]), counts)
    if current:
        screens=rows(folder/"context/merged/jewish_screens.jsonl")
        report=loci.report(panel,records=records,screens=screens,region=(6,103486590,106350725))
        selected=[r for r in report["intervals"][0] if r["basis"]=="screen"]
        require(len(selected)==5 and len(screens)==297, "screen coverage")
        require(len({(r["a"],r["b"]) for r in selected if r["source"]=="jewish-chr6_unjoined"})==3,
                "three distinct unjoined calls")
        region.extend(selected)


def run(write):
    old,new=[PARENT/"genetic-networks/releases"/x for x in (BEFORE,AFTER)]
    compare(old,new)
    sources, summary, examples, region, index, overlaps = [], [], [], [], [], []
    for folder in (old,new):
        require(sha256((folder/"checksums.tsv").read_bytes()).hexdigest()==folder.name,"release identity")
        extra=("context/merged/jewish_screens.jsonl","context/jewish/review/reserved.tsv",
               "context/jewish/review/backward.tsv","context/jewish/review/phase_review_primary.tsv")
        for f in FILES + (extra if folder==new else ()):
            sources.append(dict(revision=folder.name,source=f,sha256=sha256((folder/f).read_bytes()).hexdigest()))
        search(folder,summary,examples,region,index,overlaps)
    for p in (NORWICH/"outputs/sb604_3way_diploid_loci.tsv",NORWICH/"stage1_sb604_validation.py"):
        sources.append(dict(revision="Study 17",source=str(p.relative_to(HERE.parents[2])),
                            sha256=sha256(p.read_bytes()).hexdigest()))
    for f in ("loci.py","model.py","chronology.py","pedigrees/chains.py","pedigrees/validation.py","pedigrees/search.py"):
        sources.append(dict(revision="Discovery 0.8.3",source=f,
                            sha256=sha256((TOOL/"genetic_network"/f).read_bytes()).hexdigest()))
    for name, data in (("inputs",sources),("thresholds",summary),("erfurt",examples),("chr6",region),
                       ("indirect",index),("overlaps",overlaps)):
        buf=io.StringIO()
        writer=csv.DictWriter(buf,fieldnames=list(data[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        path=HERE/"outputs"/(name+".tsv")
        if write:
            path.write_bytes(buf.getvalue().encode())
        require(path.read_bytes()==buf.getvalue().encode(),name)
    print("Replayed both releases at six thresholds, both Erfurt endpoint searches and the chromosome 6 interval.")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    run(parser.parse_args().write)
