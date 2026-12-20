"""Leave out the two records identified in the source audit."""
import argparse
import multiprocessing as mp
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort import ARMS, references, roster
from prepare import PRIOR, WEST, OUT, WORK, bindings, check, save, sha

EXCLUDE = {"I34299.TW", "I19561.AG"}


def run(old, workers):
    import scan
    from scan import short
    bindings()
    pairs, controls, _, family, _ = roster(PRIOR, WEST)
    keep = [k for k in [*pairs, *controls] if EXCLUDE.isdisjoint(k)]
    check(len(keep) == 375, "Sensitivity comparison count")
    p, alleles, _ = short.dataset(old)
    pools = {k:scan.counts([i for i in group if i not in EXCLUDE], alleles, family)
             for k, group in references(WEST).items()}
    tasks = [(*pair, arm) for pair in keep for arm in ARMS]
    with TemporaryDirectory(dir=WORK) as d:
        short.probabilities()
        scan.CONTEXT = (short.engine(d), p, short.grid(p), alleles, family, pools, {})
        with mp.get_context("fork").Pool(workers) as pool:
            for rev, dest in ((False, OUT), (True, WORK/"reverse")):
                order = tasks[::-1] if rev else tasks
                data = pool.map(scan.score, [(*t, rev) for t in order], chunksize=4)
                if rev:
                    data.reverse()
                save(dest/"restricted.tsv", (r for r, _ in data))
    digest = sha(OUT/"restricted.tsv")
    repeat = sha(WORK/"reverse/restricted.tsv")
    check(digest == repeat, "Sensitivity replay")
    save(OUT/"restricted_replay.tsv", [dict(file="restricted.tsv", forward=digest, reverse=repeat)])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical", type=Path)
    ap.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = ap.parse_args()
    run(args.historical, args.workers)
