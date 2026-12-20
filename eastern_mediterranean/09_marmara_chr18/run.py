"""Run the predeclared chromosome 18 comparisons from frozen public observations."""
import argparse
from pathlib import Path
from time import monotonic

from prepare import ROOT, OUT, save, verify, rows
from core import inputs
from signals import test


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("historical","woman","infant"):
        ap.add_argument(k,type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    ap.add_argument("--reads-only",action="store_true")
    args = ap.parse_args()
    for r in rows(OUT/"inputs.tsv"):
        if r["revision"]=="deposited":
            verify(ROOT/r["file"],r)
    start = monotonic()
    d = inputs(args.historical,args.woman,args.infant)
    save(args.out/"references.tsv",(dict(panel=k,id=i) for k,v in d.ids.items() for i in v))
    windows,parts,g = test(d,args.out)
    print("Read checks",round(monotonic()-start,2),"seconds",flush=True)
    if not args.reads_only:
        from carriers import compare
        from outcomes import build
        compare(d,windows,parts,g,args.out)
        build(args.out)
        print("Total",round(monotonic()-start,2),"seconds",flush=True)


if __name__=="__main__":
    run()
