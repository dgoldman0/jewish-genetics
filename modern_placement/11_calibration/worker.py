"""Calculate complete selected medieval surveys from archived coordinates and direct observations."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from counts import Counter
from inputs import digest, pair, read, require

RELEASE="09aa7b6400f4d38831ed2c9b681bfe64b7683706b6f0f4d744b67ee632ad187d"
CACHE="400bc9c228a575000a8c436989693a8b9741c7813aea8357d02eb0e3c115bd69"


def encode(data):
    return json.dumps(data,sort_keys=True,ensure_ascii=False,separators=(",",":"),allow_nan=False)


def measure(cache,job):
    require(digest(cache/"manifest.tsv")==CACHE, "Unrecognized input manifest")
    for r in read(cache/"manifest.tsv"):
        require(digest(cache/r["file"])==r["sha256"],r["file"])
    ids={r["id"]:r for r in read(cache/"samples.tsv")}
    eligible={pair(r["first"],r["second"]):int(r["eligible"]) for r in read(cache/"pairs.tsv")}
    spans=defaultdict(list)
    for r in read(cache/"spans.tsv"):
        spans[pair(r["left"],r["right"])].append(r)
    require(len(ids)==26 and len(eligible)==325 and all(len(spans[k])==v for k,v in eligible.items()),
            "Incomplete survey inventory")
    batch=read(job/"pairs.tsv")
    samples=read(job/"samples.tsv")
    names={x[k] for x in batch for k in ("a","b")}
    require(len(samples)==len(names) and {r["person"] for r in samples}==names,"Batch membership")
    for r in samples:
        k=r["person"]
        require(k in ids and r["assay"]==ids[k]["assay"] and r["build"]=="GRCh37"
                and int(r["pairs"])==sum(k in (x["a"],x["b"]) for x in batch), "Unsupported sample")
    with np.load(cache/"markers.npz",allow_pickle=False) as z:
        wanted={ids[k]["person"] for k in names}
        calls={k:g for k,g in zip(z["ids"].tolist(),z["g"],strict=True) if k in wanted}
        require(calls.keys()==wanted,"Direct observations")
        counter=Counter(z["chrom"],z["bp"],z["tv"],z["partition"],calls)
    for row in batch:
        record={k:row[k] for k in ("scope","release","protocol","build","a","a_assay","b","b_assay")}
        require(record["release"]==RELEASE and record["protocol"]=="reserved-autosomal-ibd1-v1" and
                record["build"]=="GRCh37" and record["scope"]=="whole_pair" and row["a"]<row["b"] and
                all(ids[row[k]]["assay"]==row[k+"_assay"] for k in ("a","b")), "Study identity")
        filename=sha256(encode(record).encode()).hexdigest()+".json"
        require(filename==row["file"], "Pair identity")
        a,b=pair(*(ids[row[k]]["person"] for k in ("a","b")))
        require((a,b) in eligible,"No completed imputation survey")
        tracts=[]
        for r,counts in counter.measure(a,b,spans[a,b]):
            tracts.append(dict(segment=r["ref"].split("/")[1],
                         span=[int(r["chrom"]),int(r["start_bp"]),int(r["end_bp"]),r["start_cm"],r["end_cm"]],
                         **{v:{k:str(x) for k,x in fields.items()} for v,fields in counts.items()}))
        require(len(tracts)==eligible[a,b], "Incomplete pair")
        record.update(complete=True,source="public_direct_counts/"+CACHE,tracts=tracts)
        with (job/"results"/filename).open("x",encoding="utf8") as f:
            f.write(encode(record)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    p.add_argument("job",type=Path)
    args=p.parse_args()
    measure(args.cache,args.job)
