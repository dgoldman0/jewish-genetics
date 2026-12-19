"""Small, self-contained paths and process accounting for the two engineering trials."""
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/"01_pilot"
WORK, OUT = HERE/"work", HERE/"outputs"
sys.path.insert(0, str(PILOT))
from common import CACHE, ROOT, REPLAY, digest, read, require, source, write


def identity(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def threads():
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        require(os.getenv(name) == "1", name)
    require(os.getpriority(os.PRIO_PROCESS, 0) >= 15, "priority")
    for folder in (OUT, WORK):
        folder.mkdir(exist_ok=True)


def activity():
    n = 0
    for p in Path("/proc").glob("[0-9]*/comm"):
        try:
            if p.read_text().strip() == "GLIMPSE2_phase_":
                n += 1
        except (OSError, UnicodeError):
            pass
    with open("/proc/stat") as f:
        v = list(map(int, f.readline().split()[1:]))
    system = sum(v[k] for k in (0, 1, 2, 5, 6))/os.sysconf("SC_CLK_TCK")
    own = 0
    for group in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN):
        r = resource.getrusage(group)
        own += r.ru_utime+r.ru_stime
    return perf_counter(), n, system, own


def load(first):
    now, current, total, used = activity()
    t, n, system, own = first
    return dict(interval_s=round(now-t, 6), primary_start=n, primary_end=current,
                other_cpu=round((total-system-used+own)/(now-t), 3),
                process_s=round(used-own, 5))


def append(name, rows):
    path = OUT/(name+".tsv")
    write(name, (read(path) if path.exists() else [])+list(rows), OUT)
