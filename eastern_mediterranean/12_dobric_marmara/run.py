"""Replay the earlier comparison, test the unphased reads and measure nonpanel agreement."""
import argparse
from pathlib import Path
from registry import files, OUT, save
import sites
import depth
import outside
import diagnostics
from decisions import decide


def run(cache,infant,counts,out):
    paths = files(cache,infant,counts)
    g = sites.load(paths)
    h = sites.reference(paths,g)
    sites.replay(h,g,out)
    sites.phase_check(h,out)
    diagnostics.survey(g,out)
    diagnostics.recurrence(h,out)
    actual = depth.score(h,out)
    print("Reproduced the earlier comparison. Direct scores",actual,flush=True)
    depth.simulations(h,out,actual)
    outside.measure(g,out)
    save(out/"decisions.tsv",decide(out))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("cache","infant","counts"):
        p.add_argument(k,type=Path)
    p.add_argument("--out",type=Path,default=OUT)
    run(**vars(p.parse_args()))
