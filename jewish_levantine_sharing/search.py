"""Nominate within-platform pairs and run the frozen full search."""
import json
import shutil
from collections import Counter, defaultdict
from multiprocessing import get_context
import sys

import numpy as np
from backward import ROOT, REF, READY, PROTOCOL, PILOT, Grid, GRIDS, windows, toolkit, queries
from register import PREP, OUT, read, save, table

ACTIVE = ROOT/"queries"
SCAN = ROOT/"screen"
EXT = ROOT/"extension"
EXCHANGE = ROOT/"exchange"


def task(t):
    tag, i = t
    obj = grids[tag]
    x = np.full(len(tv), 3, "u1")
    x[obj.loc] = obj.g[i]
    hits = list(obj.nominate(x, win, tv))
    who = obj.ids[i]
    found = [dict(profile=who, grid=tag, **r) for r in hits if who < r["partner"]]
    pairs = Counter()
    for j, ok in enumerate(obj.unrelated(obj.g[i])):
        if who < obj.ids[j]:
            group = "+".join(sorted([pop[who], pop[obj.ids[j]]]))
            pairs[tag, group, int(ok)] += 1
    return found, len(hits), pairs


def nominate():
    global grids, win, tv, pop
    win = windows()
    tv = np.load(REF/"map.npz")["tv"]
    pop = {r["id"]: r["group"] for r in read(OUT/"modern.tsv")}
    keys = json.loads((READY/"manifest.json").read_text())["grids"]
    grids = {tag: Grid(READY, keys[tag], win) for tag in GRIDS}
    jobs = [(tag, i) for tag in grids for i in range(len(grids[tag].ids))]
    hits, total, pairs = [], 0, Counter()
    with get_context("fork").Pool(10) as pool:
        for i, (rows, n, eligible) in enumerate(pool.imap(task, jobs), 1):
            total += n
            pairs.update(eligible)
            hits.extend(rows)
            if i % 100 == 0:
                print(i, len(hits), flush=True)
    assert total == 2*len(hits)
    save(ROOT/"pairs.tsv", [dict(grid=g, group=t, related=pairs[g, t, 0], eligible=pairs[g, t, 1])
                            for g, t in sorted({(g, t) for g, t, _ in pairs})])
    hits.sort(key=lambda r: (r["grid"], r["profile"], r["partner"], r["window"]))
    for i, r in enumerate(hits, 1):
        r["seed"] = f"M{i:05}"
    save(ROOT/"all_starts.tsv", hits)
    replay = []
    for tag, prior in [("AA", table("starts")), ("BB", read(PREP/"all.tsv"))]:
        known = {(r["a"], r["b"], r["window"]) for r in prior if r["grid"] == tag}
        test = {(r["profile"], r["partner"], r["window"]) for r in hits
                if r["grid"] == tag and (tag == "BB" or r["partner"] <= "A0304")}
        replay.append(dict(grid=tag, prior=len(known), current=len(test), identical=len(known & test),
                           missing=len(known - test), extra=len(test - known)))
    print("replay", replay, flush=True)
    save(OUT/"replay.tsv", replay)
    assert all(r["identical"] >= .99*r["prior"] for r in replay)
    assert any(all(r[k] == PILOT[k] for k in ("profile", "partner", "window")) for r in hits)
    queries(ACTIVE, hits)


def scan():
    toolkit("scan", SCAN, "--queries", ACTIVE, "--protocol", PROTOCOL)
    print("entries", len(read(SCAN/"entries.tsv")), flush=True)
    toolkit("extend", EXT, "--scan", SCAN)
    print("extension", read(EXT/"summary.tsv"), flush=True)
    toolkit("exchange", EXCHANGE, "--extension", EXT, "--test", "full", "--draws", "999", "--seed", "1347")
    for file, name in [(SCAN/"entries.tsv", "entries"), (EXT/"extensions.tsv", "extensions"),
                       (EXT/"opportunities.tsv", "opportunities"), (EXT/"summary.tsv", "backward_summary"),
                       (EXCHANGE/"summary.tsv", "exchange")]:
        shutil.copyfile(file, OUT/(name+".tsv"))
    man = json.loads((EXCHANGE/"manifest.json").read_text())
    save(OUT/"exchange_scope.tsv", [man], ["test", "draws", "seed", "eligible", "small_block",
                                           "incompatible", "protocol_sha256", "numpy"])
    print("exchange", read(EXCHANGE/"summary.tsv"), flush=True)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        {"nominate": nominate, "scan": scan}[arg]()
