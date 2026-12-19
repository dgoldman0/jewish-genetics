"""Compute one row against the remaining public participants without a pair atlas."""
from collections import defaultdict
from pathlib import Path
import sys
import numpy as np

from fileset import WORK, OUT, digest, log, participant, read, require, sample, save
from measurements import BASE, CACHE, REGISTER, common, limits, locked, modern
from scan import context, one
import historical_screen as screen
import extend
from unittest.mock import patch


def compare(person, grid, lib):
    # Put the focal row first. The remaining rows are possible partners.
    with np.load(BASE/(grid+".npz"), allow_pickle=False) as f:
        loc, g, p, tv = (f[k] for k in ("loc", "g", "p", "tv"))
    names = [participant(i+(1449 if grid == "BB" else 0)) for i in range(len(g))]
    focal = names.index(person)
    order = [focal]+[i for i, k in enumerate(names) if k != person and
                     ((person[0] != k[0]) == (grid == "AB"))]
    g = g[order]
    partners = len(g)-1
    kin = np.zeros((1, partners), "f4")
    packed = modern.pack(g, [0, 1, 2])
    lib.kin(1, partners, 1, packed.shape[-1], packed, kin)
    identity = np.tile(np.arange(len(g), dtype="i4"), (4, 1))
    buf = np.empty(partners, dtype=[("i","i4"), ("j","i4"), ("a","f8"), ("b","f8")])
    tv = tv.astype("u1")
    lr = modern.likelihood(p)
    hits = []
    for win, l, m, h in modern.spans(loc, tv):
        calls = np.ascontiguousarray(g[:, l:h])
        a, b = [modern.pack(x, [0, 2]) for x in (calls[:, :m-l], calls[:, m-l:])]
        counts = np.zeros(5, "i4")
        lib.scan(1, partners, 1, len(g), h-l, m-l, a.shape[-1], b.shape[-1], a, b, calls,
                 lr[l:h], tv[l:h], kin, identity, counts, buf.ctypes.data)
        require(counts[0] == counts[4] <= partners, "partner count")
        for i, j, x, y in buf[:counts[0]]:
            other = names[order[j]]
            passed, u, v = modern.passes(calls[i], calls[j], tv[l:h], lr[l:h], m-l)
            require(i == 0 and passed and person != other and abs(x-u)+abs(y-v)<1.e-8, "scalar check")
            hits.append((other, win["window"], round(float(x), 6), round(float(y), 6)))
    return partners, hits


def choose(person):
    require(person in {participant(i) for i in range(1916)}, "unknown public row")
    lib = modern.kernel()
    choices = [compare(person, grid, lib) for grid in (person[0]*2, "AB")]
    require(sum(n for n, _ in choices) == 1915, "complete partner panel")
    hits = [r for _, part in choices for r in part]
    windows = {r["window"]: r for r in common.table("windows")}
    selected, seen = [], defaultdict(list)
    for other, key, x, y in sorted(hits, key=lambda r: (-min(r[2:]), r[1], r[0])):
        win = windows[key]
        old = seen[other, win["chrom"]]
        start = int(win["start_cm"])
        if any(abs(start-here)<12 for here in old):
            continue
        old.append(start)
        a, b = sorted((person, other))
        selected.append((key, a, b, x, y))
    # The panel supplies identifiers only after this independent search.
    expected = [r for r in read(REGISTER) if person in (r["a"], r["b"])]
    require(sorted(selected) == [(r["window"], r["a"], r["b"], float(r["left_lr"]),
                                  float(r["right_lr"])) for r in expected], "partner selection")
    return expected


def run(names, folder=None):
    limits()
    t = sample()
    locked()
    for r in read(OUT/"historical_lock.tsv"):
        require(digest(BASE/r["file"]) == r["sha256"], "historical inputs")
    starts = {name: choose(name) for name in names}
    folder = folder or WORK/"focal"
    folder.mkdir(exist_ok=True)
    save(folder/"lock.tsv", [dict(person=n, starts=len(rows),
                                  ids=",".join(r["seed"] for r in rows) or "none") for n, rows in starts.items()])
    grid = screen.data(CACHE)
    arrays, fn = screen.modern_data(), screen.kernel()
    with (patch.object(screen, "data", lambda cache: grid),
          patch.object(extend, "data", lambda cache: grid),
          patch.object(screen, "modern_data", lambda: arrays),
          patch.object(screen, "kernel", lambda: fn)):
        for name, rows in starts.items():
            if rows:
                one(folder, name, rows, context())
            print(name, len(rows), "intervals", flush=True)
    if folder == WORK/"focal":
        log("focal", t)
    return starts


def rescan(name):
    """Rerun one full modern and historical search from the prepared grids."""
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=WORK) as tmp:
        folder = Path(tmp)
        chosen = run([name], folder)[name]
        if not chosen:
            return []
        def grouped(table):
            by_seed = defaultdict(list)
            for row in read(folder/name/(table+".tsv")):
                by_seed[row["seed"]].append(row)
            return by_seed
        prior = {r["seed"]: r["previous"] for r in read(BASE/"previous.tsv")}
        hits, older = grouped("hits"), grouped("paths")
        return [(dict(r, previous=prior.get(r["seed"], "none")), hits[r["seed"]], older[r["seed"]])
                for r in chosen]


if __name__ == "__main__":
    run(sys.argv[1:])
