"""Offline evidence audit. The optional archive check requires the public matrix on GEEKOM."""
import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from common import MATRIX, OUT, digest, read, require, vote
from prepare import prepare
from results import run
from network import verify as verify_network


def verify(matrix=None):
    control,=read(OUT/"control.tsv")
    require(control["matrix"]==MATRIX and [int(control[k]) for k in
            ("segments","fields","votes","passing","pairs")]==[320,5120,640,122,69],"control")
    require(digest(OUT/"counts.tsv")=="fac58f5b580d7e35d675ecf3a2f6ecbce1528e7d1c4354560ff2e261876f7d8c",
            "partition evidence changed")
    with TemporaryDirectory() as directory:
        folder=Path(directory)
        prepare(folder,folder/"work")
        if matrix:
            import measure
            measure.OUT,measure.WORK=folder,folder/"work"
            measure.run(matrix)
        else:
            for f in ("control.tsv","counts.tsv"):
                copyfile(OUT/f,folder/f)
        run(folder,folder/"work")
        require({p.name for p in folder.glob("*.tsv")}=={p.name for p in OUT.glob("*.tsv")},"inventory")
        for p in folder.glob("*.tsv"):
            require(p.read_bytes()==(OUT/p.name).read_bytes(),p.name)
    cases=read(OUT/"six.tsv")
    require([(x["ref"],x["check"],x["audit"]) for x in cases]==[
        ("4d/53","pass","fail"),("4d/54","pass","pass"),("4d/55","fail","fail"),
        ("4d/58","sparse","sparse"),("4d/59","fail","pass"),("4d/60","sparse","sparse")],"new votes")
    require([x["ref"] for x in cases if x["status"]=="exploratory"]==["4d/54"],"new link")
    census=read(OUT/"review.tsv")
    require(len(census)==1020 and sum(int(r["coverage"]) for r in census)==851,"survey population")
    require([(x["a"],x["b"],x["primary"]) for x in census if int(x["primary"])]
            ==[("I33809.TW","I33893.TW","17")],"main release")
    short={r["ref"] for r in read(OUT/"segments.tsv") if r["status"]=="exploratory"}
    require(short=={"4b/225","4b/293","4b/363","4b/470","4d/54"},"short segments")
    # Exactly 90%, exactly equal transversion rates and inadequate observations must all stop a link.
    row=dict(in_n=100,in_tv=10,in_diff=8,in_diff_tv=0,out_n=1000,out_tv=100,out_diff=100,out_diff_tv=10)
    require([vote(dict(row,**edit)) for edit in ({},{"in_diff":9},{"in_diff_tv":1},{"in_tv":5})]
            ==["pass","fail","fail","sparse"],"strict boundaries")
    print("Verified the 1,020 surveys, duplicate exclusions, 11 windows, controls and both decisions per tract.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix",type=Path)
    parser.add_argument("--tool", type=Path, help="compare the saved releases with the pinned discovery repository")
    args=parser.parse_args()
    verify(args.matrix)
    verify_network(args.tool)
