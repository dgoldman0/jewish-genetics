"""Detect individual candidate stretches on the single-allele panel."""
import argparse
import multiprocessing as mp
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from types import SimpleNamespace

import numpy as np

from prepare import STAGE, WORK, OUT, PRIOR, bindings, rows, save, check, sha
sys.path.insert(0, str(STAGE/"03_adaptive_kinship"))
from pedigree_model import engine, grid, infer, observation, probabilities, segments

REGIONS = ("Levant","Anatolia","Balkans")
CONTEXT = None


def dataset(old):
    panel = old/"work/wide"
    snp = old/"work/pilot.snp"
    for r in rows(PRIOR/"wide/inputs.tsv"):
        check(sha(snp if r["input_id"]=="pilot.snp" else panel/r["input_id"])==r["sha256"],r)
    names = rows(panel/"panel.tsv")
    with np.load(panel/"panel.npz") as z:
        ids = z["genetic_id"].astype(str).tolist()
        check(ids==[r["genetic_id"] for r in names]==[r["id"] for r in rows(PRIOR/"wide/status.tsv")],"Panel order")
        packed = z["packed_mat"]
    def lines():
        with snp.open() as stream:
            for row in stream:
                _,c,m,bp,a,b = row.split()
                yield int(c),100*float(m),int(bp),a+b not in ("AG","GA","CT","TC")
    data = np.fromiter(lines(),dtype=[("c","i4"),("cm","f8"),("bp","i4"),("tv","?")]).view(np.recarray)
    check(len(data)==1145078,"Grid size")
    c,b = data.c,data.bp
    ban = ((c==6)&(b>=25000000)&(b<=35000000))|((c==8)&(b>=7000000)&(b<=13000000))
    lut = ((np.arange(256)[:,None] >> np.array([6,4,2,0])) & 3).astype("u1")
    alleles = {}
    for k,line in zip(ids,packed,strict=True):
        calls = lut[line].ravel()[:len(data)]
        check(not (calls==1).any(), k)
        alleles[k] = np.where((calls==3)|ban,2,calls//2).astype("u1")
    model = SimpleNamespace(chrom=c.copy(),cm=data.cm.copy(),tv=data.tv.copy())
    return model,alleles,{r["genetic_id"] for r in names if r["damage"]!="0"}


def references(meta, family, damage):
    def choose(region):
        used = set()
        for k in sorted(meta,key=lambda k:(-int(meta[k]["snps1240k"]),k)):
            if meta[k]["region"]!=region or k in damage or family[k] in used:
                continue
            used.add(family[k])
            yield k
    west = list(choose("West"))[:22]
    for region in REGIONS:
        east = list(choose(region))
        for kind,group in (("mixed",east[:22]+west),("regional",east[:45])):
            check(len({family[k] for k in group})==len(group),"Family overlap")
            for k in group:
                yield dict(region=region,kind=kind,id=k,family=family[k])


def score(task):
    a,b,arm = task
    lib,p,g,alleles,meta,family,pools = CONTEXT
    region = next((meta[k]["region"] for k in (a,b) if meta[k]["region"]!="West"),"Balkans")
    members,counts = pools[region,"regional" if arm=="regional" else "mixed"]
    remove = [members[f] for f in sorted({family[a],family[b]}) if f in members]
    for k in remove:
        counts = tuple(v-(alleles[k]==i) for v,i in zip(counts,(1,0)))
    info = dict(id1=a,id2=b,arm=arm,region=region,refs=len(members)-len(remove))
    try:
        obs = observation(lib,p,g,counts,alleles[a],alleles[b],tv=arm=="tv")
    except ValueError as e:
        if str(e)!="No markers":
            raise
        return dict(**info,sites=0,bins=0,total8="NA",total12="NA",n12="NA",longest="NA",intervals="untested")
    path,summary = infer(lib,g,obs.score)
    intervals = ",".join(f"{c}:{x}:{y}" for c,x,y,_,_ in segments(g,path))
    return dict(**info,sites=len(obs.idx),bins=int((obs.counts>0).sum()),**summary,intervals=intervals or "none")


def run(old, workers, pilot):
    global CONTEXT
    bindings()
    family = {r["id"]:r["family"] for r in rows(OUT/"families.tsv")}
    meta = {r["id"]:r for r in rows(PRIOR/"people.tsv") if r["id"] in family}
    p,alleles,damage = dataset(old)
    check(set(alleles)==set(family) and damage=={"I20322_d.AG"}, "Panel membership and damage")
    ref = list(references(meta,family,damage))
    pools = {}
    for r in ref:
        pools.setdefault((r["region"],r["kind"]),{})[r["family"]] = r["id"]
    for k,group in pools.items():
        freq = tuple(sum((alleles[name]==i for name in group.values()),np.zeros(len(p.cm),"i2")) for i in (1,0))
        pools[k] = group,freq
    tasks = [(r["id1"],r["id2"],"mixed") for r in rows(OUT/"direct/pairs.tsv")]
    candidates = {frozenset((r["recent"],r["earlier"])) for r in rows(PRIOR/"backward.tsv")}
    check(len(tasks)==13935,"Direct comparison set")
    if pilot:
        tasks = tasks[::40]
    with TemporaryDirectory(dir=WORK) as d:
        probabilities()
        CONTEXT = (engine(d),p,grid(p),alleles,meta,family,pools)
        with mp.get_context("fork").Pool(workers) as pool:
            start = monotonic()
            primary = pool.map(score,tasks,chunksize=8)
            print("Primary",len(tasks),round(monotonic()-start,3),"seconds",flush=True)
            if pilot:
                return
            save(OUT/"short_references.tsv",ref)
            save(OUT/"short.tsv",primary)
            extra = [(a,b,arm) for (a,b,_),r in zip(tasks,primary,strict=True)
                     if (r["intervals"] not in ("none","untested") or frozenset((a,b)) in candidates or
                         meta[a]["area"]==meta[b]["area"]) for arm in ("tv","regional")]
            tests = pool.map(score,extra,chunksize=4)
            save(OUT/"short_checks.tsv",tests)
            print("Additional",len(tests),"tests",round(monotonic()-start,3),"seconds elapsed",flush=True)
            rev = pool.map(score,tasks[::-1],chunksize=8)
            save(WORK/"short_reverse.tsv",rev[::-1])
            check(rev[::-1]==primary, "Reverse calculation")
            save(OUT/"short_replay.tsv",[dict(file="short.tsv",forward=sha(OUT/"short.tsv"),
                                               reverse=sha(WORK/"short_reverse.tsv"))])
            print("Reverse complete",round(monotonic()-start,3),"seconds elapsed",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical",type=Path)
    parser.add_argument("--workers",type=int,choices=range(1,9),default=6)
    parser.add_argument("--pilot",action="store_true")
    args = parser.parse_args()
    run(args.historical,args.workers,args.pilot)
