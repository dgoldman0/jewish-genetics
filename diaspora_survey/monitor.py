"""Schedule a lightweight minute check of the scan and its worker pool on Linux."""
import os
from pathlib import Path
import subprocess
import sys
import time

from survey import WORK, OUT, ROOT, write


def sample(pid):
    # Proportional set size apportions shared pages between the forked workers.
    process = Path("/proc")/str(pid)
    try:
        children = (process/f"task/{pid}/children").read_text().split()
        memory = next(int(x.split()[1]) for x in (process/"smaps_rollup").read_text().splitlines()
                      if x.startswith("Pss:"))
    except (StopIteration, OSError):
        return 0
    return memory + sum(sample(child) for child in children)


def main():
    os.chdir(ROOT)
    os.nice(15)
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                      NUMEXPR_NUM_THREADS="1", TMPDIR=str(WORK))
    log = WORK/"scan.log"
    start = time.monotonic()
    last = 0
    records = []
    alerts = set()
    with log.open("w") as f:
        p = subprocess.Popen([sys.executable, "-Bu", "measure.py", *sys.argv[1:]],
                             stdout=f, stderr=subprocess.STDOUT)
        while True:
            now = time.monotonic()-start
            current = log.stat()
            if current.st_size != last or not records:
                last = current.st_size
                progress = now
            state = p.poll()
            blocks = sum(1 for _ in (WORK/"blocks").glob("all/*/*/part-*.sha256"))
            records.append(dict(utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                seconds=round(now, 1), load_1min=os.getloadavg()[0],
                                pss_kib=sample(p.pid), blocks=blocks,
                                state="running" if state is None else str(state)))
            write(OUT/"monitor.tsv", records)
            for issue, flag in (("over 67 minutes", now > 4020), ("quiet for 10 minutes", now-progress > 600),
                                ("memory over 26 GiB", records[-1]["pss_kib"] > 26*1024**2),
                                ("scan failure", state not in (0, None))):
                if flag and issue not in alerts:
                    alerts.add(issue)
                    with (WORK/"alerts").open("a") as a:
                        print(records[-1]["utc"], issue, file=a)
            if state is not None:
                (WORK/"exit").write_text(str(state)+"\n")
                return state
            try:
                p.wait(timeout=60)
            except subprocess.TimeoutExpired:
                pass


if __name__ == "__main__":
    sys.exit(main())
