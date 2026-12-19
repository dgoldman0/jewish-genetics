"""Build the population-blind interval register using the archived modern kernels."""
from collections import defaultdict
import os
from pathlib import Path
import shutil
import sys

import numpy as np

from fileset import PRIOR, WORK, OUT, save, read, digest, require, log, sample

sys.path.insert(0, str(PRIOR))
import common
BASE = WORK/"prepared"
common.WORK = BASE
common.OUT = BASE
import prepare
import modern
import history

CACHE = Path(os.environ.get("PUBLIC_CACHE", "~/jewish-genetics")).expanduser()
REGISTER = BASE/"all.tsv"
IDENTITY = OUT/"modern_lock.tsv"


def limits():
    require(os.getpriority(os.PRIO_PROCESS, 0) >= 15, "use nice -n 19")
    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        require(os.getenv(k) == "1", k)
    require(os.getenv("OMP_THREAD_LIMIT") in ("1", "2"), "set OMP_THREAD_LIMIT=2")


def freeze():
    BASE.mkdir(parents=True, exist_ok=True)
    for name in ("inputs", "frozen"):
        shutil.copyfile(PRIOR/"outputs"/(name+".tsv"), BASE/(name+".tsv"))
    history.lock()
    prepare.prepare(CACHE)
    tables, _ = common.sources()
    rng = np.random.default_rng(1349)
    lib = modern.kernel()
    rows, found, controls, totals = [], [], [], []
    for tag in common.SERIES:
        batch = modern.setup(lib, tables, tag, rng)
        wins, hits, tests = modern.collect(lib, tag, batch, False, rng)
        totals.append(batch[-1])
        controls.append(tests)
        rows.extend(wins)
        found.extend(hits)
        print(tag, len(hits), flush=True)
        del batch
    # Remove overlapping starts within one pair only. No sampling by population.
    windows = {r["window"]: r for r in common.table("windows")}
    seen = defaultdict(list)
    keep = []
    for i, j, key, l, r, tag in sorted(found, key=lambda x: (-min(x[3:5]), x[2], x[0], x[1])):
        win = windows[key]
        start = int(win["start_cm"])
        earlier = seen[i, j, win["chrom"]]
        if any(abs(start-k) < 12 for k in earlier):
            continue
        earlier.append(start)
        keep.append(dict(window=key, grid=tag, a=common.code(i), b=common.code(j),
                         left_lr=l, right_lr=r, **{k: win[k] for k in
                         ("chrom", "start_cm", "end_cm", "start_bp", "end_bp")}))
    keep.sort(key=lambda r: (r["window"], r["a"], r["b"]))
    final = [dict(seed=f"S{i:05}", **r) for i, r in enumerate(keep, 1)]
    require(len(final) == 41315, "unrestricted modern intervals")
    save(REGISTER, final)
    # Recreate the earlier sample independently after selecting the full panel.
    counts, starts = modern.select(tables, found, rng)
    for name, data in [("modern", totals), ("modern_windows", rows), ("implants", controls),
                       ("sampling", counts), ("seeds", starts)]:
        common.save(name, data)
    for r in common.table("frozen"):
        if r["path"].startswith("outputs/"):
            require(digest(BASE/Path(r["path"]).name) == r["sha256"], r["path"])
    keys = {(r["window"], r["a"], r["b"]): r["seed"] for r in final}
    old = [{"previous": r["seed"], "seed": keys[r["window"], r["a"], r["b"]]} for r in starts]
    require(len(set(keys.values())) == len(final) and len({r["seed"] for r in old}) == 5120, "mapping")
    save(BASE/"previous.tsv", old)
    save(IDENTITY, [dict(file=p.name, sha256=digest(p)) for p in
                    [REGISTER, BASE/"previous.tsv", BASE/"windows.tsv", BASE/"both_arrays.npy",
                     *(BASE/(tag+".npz") for tag in common.SERIES)]])
    print("Frozen", len(final), digest(REGISTER), flush=True)


def locked():
    history.lock()
    for r in read(IDENTITY):
        require(digest(BASE/r["file"]) == r["sha256"], r["file"])


def historical():
    locked()
    history.prepare_history(CACHE)
    require(digest(BASE/"quality.tsv") == digest(PRIOR/"outputs/quality.tsv"), "historical QC")
    save(OUT/"historical_lock.tsv", [dict(file=name, sha256=digest(BASE/name))
                                      for name in ("quality.tsv", "map.npz")])


if __name__ == "__main__":
    limits()
    name, = sys.argv[1:]
    start = sample()
    {"modern": freeze, "history": historical}[name]()
    log(name, start)
