"""The single-person study owns its outputs and uses authenticated public inputs."""
import csv
import hashlib
import os
from pathlib import Path
import resource
from time import perf_counter as now

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIOR = HERE.parent/"04_backward"
NETWORK = ROOT/"historical_network/06_replay"
WORK = HERE/"work"
OUT = HERE/"outputs"
TOTAL = 1916
BATCH = 1024


def require(ok, item):
    if not ok:
        raise ValueError(item)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, fields=None):
    rows = list(rows)
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix(".part")
    with tmp.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def sample():
    total = list(map(int, Path("/proc/stat").read_text().splitlines()[0].split()[1:]))
    busy = sum(total[k] for k in (0, 1, 2, 5, 6))/os.sysconf("SC_CLK_TCK")
    own = 0.
    for mode in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN):
        r = resource.getrusage(mode)
        own += r.ru_utime+r.ru_stime
    return now(), busy-own


def log(name, start):
    t, busy = sample()
    elapsed = t-start[0]
    row = dict(task=name, seconds=round(elapsed, 6), other_cpu=round((busy-start[1])/elapsed, 3),
               max_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(row, flush=True)
    save(WORK/"clock"/(name+".tsv"), [row])


def participant(i):
    return f"A{i:04}" if i < 1449 else f"B{i-1449:04}"
