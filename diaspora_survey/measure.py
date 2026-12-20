"""Time the original Americas scan, recording the learned trees and global identity review."""
import argparse
from functools import wraps
from pathlib import Path
from time import monotonic
import resource

import numpy as np
from survey import WORK, OUT, SNP, activate, check, table, sha, write, validate


def cpu():
    who = (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
    return sum(r.ru_utime+r.ru_stime for r in map(resource.getrusage, who))


def identity(scan, panel, fit):
    i, j = np.where(np.triu((fit.overlap[0] >= 3000) & (fit.overlap[1] >= 600) &
                            (fit.ratio[0] < .62), 1))
    records = []
    for a, b in zip(i, j):
        records.append(dict(a=panel.rows[a]["master_id"], b=panel.rows[b]["master_id"],
                            overlap=fit.overlap[0, a, b], tv=fit.overlap[1, a, b],
                            ratio=fit.ratio[0, a, b], ratio_tv=fit.ratio[1, a, b],
                            profile=",".join("NA" if x is None else "%.6f" % x
                                             for x in scan.profile(panel, fit, a, b))))
    write(OUT/"identity.tsv", records, ["a","b","overlap","tv","ratio","ratio_tv","profile"])
    write(OUT/"fit.tsv", fit.quality)
    write(OUT/"agreement.tsv", fit.agreement)
    print("Global identity review", len(records))


def main(archive, workers):
    activate()
    import scan
    validate(archive/SNP, SNP)
    check(sha(scan.PILOT_FILE) == scan.PILOT_HASH, "engine")
    audit, = table("alignment")
    check(sha(WORK/"all.npz") == audit["matrix_sha256"] and
          sha(WORK/"all.tsv") == audit["roster_sha256"], "assembly")
    times = []
    panel = None

    def timed(f):
        @wraps(f)
        def run(*args, **kwargs):
            nonlocal panel
            start, c = monotonic(), cpu()
            print("Starting", f.__name__)
            result = f(*args, **kwargs)
            times.append(dict(stage=f.__name__, seconds=round(monotonic()-start, 3),
                              cpu_seconds=round(cpu()-c, 3), workers=workers))
            print(times[-1])
            write(OUT/"duration.tsv", times)
            if f.__name__ == "load_panel":
                panel = result
            elif f.__name__ == "cross_fit":
                identity(scan, panel, result)
            elif f.__name__ == "regional_fit":
                write(OUT/"regional.tsv", result[1])
            return result
        return run

    for name in ("load_panel", "moments", "cross_fit", "regional_fit", "measure", "execute", "run"):
        setattr(scan, name, timed(getattr(scan, name)))
    scan.run("all", archive/SNP, workers, scan.PILOT_FILE, work=WORK)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("--workers", type=int, default=15, choices=range(1, 16))
    args = cli.parse_args()
    main(args.archive, args.workers)
