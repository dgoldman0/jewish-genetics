"""Reconstruct the public tables. Optionally repeat raw measurement on a compute host."""
import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np

from counts import Counter
from inputs import OUT, digest, prepare, read, require
import diagnostic
import extract
import historical
import measured
import overlap
from worker import CACHE


def arithmetic():
    """Check missing calls, heterozygotes, inclusive endpoints and an overlapping union."""
    coords=np.arange(1,13)
    x=np.array([0,1,2,3,0,2]*2)
    y=np.array([0,0,0,2,1,2]*2)
    test=Counter(np.ones(12),coords,coords%2==1,np.repeat([1,2],6),{"a":x,"b":y})
    spans=[dict(ref=str(i),chrom=1,start_bp=i,end_bp=i+1) for i in (1,2,7,8)]
    data=list(test.measure("a","b",spans))
    require(len(data)==4,"coordinate count")
    for index,vote in ((0,"check"),(2,"audit")):
        require(list(data[index][1][vote].values())==[2,1,.5,0.,2,1,.5,.5],"count arithmetic")
        require(list(data[index+1][1][vote].values())==[2,1,1.5,1.,2,1,.5,.5],"overlap arithmetic")


def validation(out):
    data=read(out/"predictions.tsv")
    require(len(data)==len({r["ref"] for r in data})==406,"prediction register")
    keys={(r["a"],r["b"]) for r in data}
    for r in data:
        held={r["a"],r["b"]}
        remaining=[x for x in data if held.isdisjoint((x["a"],x["b"]))]
        require(len(remaining)==int(r["training_segments"]) and
                sum(held.isdisjoint(k) for k in keys)==int(r["training_pairs"]),"held-out people")
        require(all(0<=float(r[k])<=1 for k in historical.MODELS),"probability")
    require([(r["control"],r["repeated"]) for r in read(out/"positive.tsv")]==
            [("Erfurt","0"),("Tarrega_Erfurt","15"),("Hvar","18")],"positive controls")
    require([int(r["participants"]) for r in read(out/"overlap.tsv") if r["minimum_cm"]=="4"]==
            [122,125,108,3],"placement comparison")
    require([(r["medieval_links"],r["medieval_pairs"]) for r in read(out/"quality.tsv")]==
            [("122","69"),("122","69"),("95","56")],"quality sensitivity")
    all_votes=read(out/"observations.tsv")
    require(len(all_votes)==3717 and sum(r["replaced"]=="original" for r in all_votes)==494,
            "substitutions")


def verify(matrix=None,tool=None):
    arithmetic()
    expected={"observations.tsv":"84212ed1788e8b195a0f6e6e34a074c7a74a6a0874574a67e38f9d046754d373",
              "control.tsv":"6ef3e6d392d7b336352c20859a8e51ede0511b48eb1577ff8dd1d9bf3764b23f",
              "worker_manifest.tsv":CACHE}
    with TemporaryDirectory() as tmp:
        out,work=Path(tmp)/"outputs",Path(tmp)/"work"
        prepare(out,work)
        if matrix:
            extract.run(matrix,out,work)
            copyfile(work/"worker"/"manifest.tsv",out/"worker_manifest.tsv")
        for k,v in expected.items():
            if not matrix:
                copyfile(OUT/k,out/k)
            require(digest(out/k)==v,k)
        historical.run(out,work)
        diagnostic.run(out,work)
        overlap.report(out,work)
        validation(out)
        measured.verify(work,tool)
        require({p.name for p in out.iterdir()}=={p.name for p in OUT.iterdir()},"outputs")
        for p in out.iterdir():
            require(p.read_bytes()==(OUT/p.name).read_bytes(),p.name)
    print("Verified historical controls, disjoint training, 406 predictions, archived routes and 9,999 permutations.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix",type=Path)
    parser.add_argument("--tool",type=Path,help="compare all raw results against the pinned discovery tool")
    args=parser.parse_args()
    verify(args.matrix,args.tool)
