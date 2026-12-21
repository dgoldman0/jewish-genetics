"""Search both transmissions using a fresh output directory."""
import argparse
from pathlib import Path
import resource
import time
from data import prepare
from stage import HERE

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial")
    for name in ("public","annotation","reserved","pacific","modern","products"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--prepare",action="store_true")
    parser.add_argument("--diagnostics",type=Path)
    parser.add_argument("--overlaps",type=Path)
    args = parser.parse_args()
    if not args.trial.isidentifier():
        parser.error("use a fresh trial name")
    dest = HERE/"work"/args.trial
    dest.mkdir()
    t = time.monotonic()
    data = prepare(args,dest)
    load = time.monotonic()-t
    if args.overlaps:
        from overlaps import inspect
        inspect(data,dest,args.overlaps,args.public)
    elif args.diagnostics:
        from diagnostics import inspect
        inspect(data,dest,args.diagnostics,args.public,args.annotation)
    elif not args.prepare:
        from scan import search
        search(data,dest)
    print(f"load_s {load:.3f} total_s {time.monotonic()-t:.3f} rss_KiB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}")
