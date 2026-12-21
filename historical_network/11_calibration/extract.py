"""Reconstruct the two direct-call partitions on the public compute host."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

from inputs import FIELDS, VOTES, OUT, WORK, REV, digest, pair, read, require, save
from counts import Counter


def alternatives(a,b,ids):
    yield a,b,"original"
    for x,y in ((a,b),(b,a)):
        if ids[x]["role"]!="medieval":
            continue
        for z,r in sorted(ids.items()):
            if z in (a,b) or r["role"]!="medieval":
                continue
            if all(r[k]==ids[x][k] for k in ("assay","locality","stratum")):
                yield z,y,x


def run(matrix,out=OUT,work=WORK):
    sys.path.insert(0,str(work/"original"))
    from measure import grid, replicate
    from common import vote
    pins=read(out/"inputs.tsv")
    for f in ("common.py","measure.py"):
        require(digest(work/"original"/f)==next(r["sha256"] for r in pins if r["file"].endswith("/"+f)),f)
    ids={x["person"]:x for x in read(out/"people.tsv")}
    catalog=read(out/"catalog.tsv")
    data=grid(matrix,list(ids.values()))
    replicate(data)
    c,bp,tv,part,g,_=data
    counter=Counter(c,bp,tv,part,g)
    old={}
    for role in VOTES:
        for r in read(work/"original"/"work"/(role+".tsv")):
            old["06/"+r["source_row"],role]=r
    for r in read(work/"later_counts.tsv"):
        old[r["ref"],r["partition"]]=r
    tested=len(old)
    records=[]
    groups=defaultdict(list)
    for x in catalog:
        if x["hard"]=="0":
            groups[pair(x["left"],x["right"])].append(x)
    for (a,b),spans in sorted(groups.items()):
        for threshold in sorted({int(x["minimum"]) for x in spans}):
            outside=[r for r in spans if float(r["length_cm"])>=threshold]
            for u,v,sub in alternatives(a,b,ids):
                selected={r["ref"] for r in outside if int(r["minimum"])==threshold and
                          (r["include"]=="1" or (sub=="original" and (r["ref"],"check") in old))}
                if not selected:
                    continue
                for r,obs in counter.measure(u,v,outside,selected):
                    ref=r["ref"]
                    row=dict(ref=ref,first=u,second=v,replaced=sub)
                    for role,values in obs.items():
                        result=vote(values)
                        if sub=="original" and (ref,role) in old:
                            base=old.pop((ref,role))
                            require(base["result"]==result and all(float(base[f])==values[f] for f in FIELDS),
                                    "Prior count conflict "+ref)
                        row.update({role+"_"+k:v for k,v in values.items()})
                        row[role]=result
                    if r["include"]=="1":
                        records.append(row)
    require(tested==1936 and not old, "Incomplete replication")
    save(out/"observations.tsv",records)
    save(out/"control.tsv",[dict(revision=REV,partitions=tested,fields=tested*8,
                                 observations=len(records),original=sum(r["replaced"]=="original" for r in records),
                                 matrix=next(r["sha256"] for r in pins if r["revision"]=="public_cache"))])
    print("New observations and substitutions",len(records),"prior partition rows checked",tested)
    # The worker receives only the separate raw grid, coordinates and an inventory of covered people.
    med=sorted(r["person"] for r in ids.values() if r["role"]=="medieval")
    cache=work/"worker"
    cache.mkdir(exist_ok=True)
    np.savez(cache/"markers.npz",chrom=c,bp=bp,tv=tv,partition=part,
             ids=np.array(med),g=np.stack([g[k] for k in med]))
    save(cache/"samples.tsv",[dict(id=ids[p]["direct"],person=p,assay=ids[p]["assay"]) for p in med])
    save(cache/"spans.tsv",[{k:x[k] for k in ("ref","left","right","chrom","start_bp","end_bp","start_cm","end_cm")}
          for x in catalog if x["series"]=="medieval" and x["minimum"]=="12" and x["hard"]=="0"])
    require(len(read(cache/"spans.tsv"))==320, "Archived interval list")
    # A complete inventory distinguishes an empty survey from a missing pair.
    inventory=[]
    for x in read(work/"pair_table.tsv"):
        a,b=x["iid1"],x["iid2"]
        if a in med and b in med:
            inventory.append(dict(first=a,second=b,eligible=sum(pair(a,b)==pair(r["left"],r["right"])
                               and r["minimum"]=="12" and r["hard"]=="0" for r in catalog)))
    require(len(inventory)==325,"Worker inventory")
    save(cache/"pairs.tsv",inventory)
    save(cache/"manifest.tsv",[dict(file=k,sha256=digest(cache/k)) for k in
                              ("markers.npz","samples.tsv","spans.tsv","pairs.tsv")])
    print("Worker cache",digest(cache/"manifest.tsv"))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix",type=Path)
    run(parser.parse_args().matrix)
