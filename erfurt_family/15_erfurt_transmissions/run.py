"""Replay the registered comparisons from staged, public files only."""
import argparse
from collections import defaultdict
from pathlib import Path
import resource
import time

from sources import WORK, align, load_files, load_panel, require, save, validate


def run():
    p=argparse.ArgumentParser()
    p.add_argument("trial")
    p.add_argument("cache",type=Path)
    p.add_argument("reserved",type=Path)
    p.add_argument("--prepare",action="store_true")
    p.add_argument("--families",action="store_true")
    args=p.parse_args()
    require(args.trial.isidentifier(),"new trial name")
    dest=WORK/args.trial
    dest.mkdir()
    out=dest/"summary"
    out.mkdir()
    start=time.monotonic()
    files,t=load_files(args.cache,args.reserved)
    idx=validate(t,out)
    print("Public digests, relatives, cohort, assay and coordinates checked.")
    x=load_panel(files,t,idx)
    ready=time.monotonic()
    alignments=[]
    if not args.prepare:
        from transmissions import reconstruct, validate_totals
    tables=defaultdict(list)
    for c in range(1,23):
        d=align(c,files[f"h5_{c}"],x)
        alignments.append(dict(chrom=c,common=len(d["bp"]),direct_flip=d["normal"].sum(),
                               direct_same=d["reverse"].sum(),map_exclusions=d["bad_map"].sum(),excluded=(~d["keep"]).sum()))
        if c==11:
            focal=d
        if not args.prepare:
            reconstruct(d,tables,dest)
    save(out/"alignment.tsv",alignments)
    print("Common coordinates",sum(r["common"] for r in alignments),
          "allele exclusions",sum(r["excluded"] for r in alignments))
    if not args.prepare:
        validate_totals(tables)
        if not args.families:
            from comparison import compare
            compare(x,focal,t,tables,dest)
            from diagnostics import diagnostics
            diagnostics(x,focal,files["split"],tables)
            from audit import recount
            recount(focal,tables,dest)
        for name, rows in tables.items():
            save(out/(name+".tsv"), rows)
    elapsed=time.monotonic()
    print(f"input_s={ready-start:.3f} analysis_s={elapsed-ready:.3f} total_s={elapsed-start:.3f}",
          f"peak_kib={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}")


if __name__=="__main__":
    run()
