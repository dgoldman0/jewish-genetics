"""Export the completed scan twice and compare the saved measurements with every checkpoint."""
import csv
from collections import Counter
import gc
import hashlib
from pathlib import Path
import platform
from time import monotonic

import numpy as np
import scipy

from survey import WORK, OUT, activate, check, table, write, sha

FILES = ("setup", "panels", "validation", "families", "status", "evidence", "profiles",
         "references", "starts")
RUN = WORK/"all"


def checkpoints(n):
    parts = sorted((WORK/"blocks"/"all").glob("*/*/part-*.tsv"),
                   key=lambda f: int(f.stem.removeprefix("part-")))
    check(len(parts) == (n+999)//1000, "block count")
    digest, stats = hashlib.sha256(), []
    for k, path in enumerate(parts):
        buf = path.read_bytes()
        h = hashlib.sha256(buf).hexdigest()
        start = 1000*k
        count = min(n-start, 1000)
        check(path.stem == f"part-{start:06}" and h == path.with_suffix(".sha256").read_text().strip()
              and buf.count(b"\n") == 1+count, path.name)
        digest.update(buf.partition(b"\n")[2] if k else buf)
        stats.append(dict(first=start, count=count, sha256=h))
    check(digest.hexdigest() == sha(RUN/"measures.tsv"), "checkpoint concatenation")
    write(OUT/"blocks.tsv", stats)
    return parts[0].parent


def spectrum():
    with np.load(RUN/"measurements.npz", allow_pickle=False) as d:
        eligible = np.where(np.triu(d["reason"] == 0, 1))
        i, j, ids = d["i"], d["j"], d["names"].tolist()
        check(np.array_equal(i, eligible[0]) and np.array_equal(j, eligible[1]), "measured order")
        n = len(i)
        trigger, wider, sample = d["trigger"], d["route"], d["sample"]
        random = np.random.Generator(np.random.PCG64(20261219))
        check(np.array_equal(np.sort(random.choice(n, 50000, replace=False)), np.flatnonzero(sample)),
              "reference draw")
        z = d["z"]
        check(np.array_equal(wider, (z[0] >= 1.5) & (z[1] >= .5)) and
              np.array_equal(trigger, (z[0] >= 4.43) & (z[1] >= 2.) & (d["ratio"][0] <= .95)),
              "entry tests")
        code = trigger.astype(int) + wider.astype(int)
        write(OUT/"routing.tsv", [dict(eligible=n, ordinary=int(trigger.sum()), wider=int(wider.sum()),
              reference=int(sample.sum()), overlap=int((sample & wider).sum()),
              union=int((sample | wider).sum()), additional=int((~(sample | wider)).sum()))])
        kind = np.array([int(r["anchor"] != "none") for r in table("people")])
        anchors = kind[i] + kind[j]
    counts = Counter()
    with (RUN/"measures.tsv").open() as f:
        for k, r in enumerate(csv.DictReader(f, delimiter="\t")):
            check(k == int(r["index"]), "measurement number")
            counts[anchors[k], code[k], r["original"], int(int(r["longest"]) >= 1200),
                   int(r["joint"]), int(int(r["votes"]) >= 11)] += 1
    check(k+1 == n and len(ids) == len(kind), "measurement count")
    write(OUT/"spectrum.tsv", (dict(anchors=a, route=("direct", "wider_only", "ordinary")[c],
          original=o, span=s, joint=j, recurrent=r, pairs=count)
          for (a,c,o,s,j,r), count in sorted(counts.items())))
    return n


def raw_identity():
    from assemble import unpack
    known = {(r["a"], r["b"]) for r in table("identity")}
    flagged = {(r["a"], r["b"]) for r in table("evidence") if r["original"] == "check_identity"}
    people = table("people")
    with np.load(WORK/"all.npz") as f:
        packed = f["packed_mat"]
    idx = {r["master_id"]: i for i, r in enumerate(people)}
    results = []
    for a, b in sorted(known | flagged):
        x, y = unpack(packed[idx[a]]), unpack(packed[idx[b]])
        both = (x != 3) & (y != 3)
        results.append(dict(a=a, b=b, global_flag=int((a,b) in known), segment_flag=int((a,b) in flagged),
                            whole_grid_overlap=both.sum(), differences=(both & (x != y)).sum(),
                            different_cells=(x != y).sum()))
    write(OUT/"raw_identity.tsv", results)


def main():
    start = monotonic()
    activate()
    from tabulate import export
    retain = {(r["a"], r["b"]) for t in ("previous", "identity", "earlier", "sint", "wide", "supplement")
              for r in table(t)
              if r.get("included", "1") == "1"}
    replay = WORK/"replay"
    check((WORK/"exit").read_text().strip() == "0", "unfinished scan")
    n = spectrum()
    folder = checkpoints(n)
    before_export = monotonic()
    for out in (OUT, replay):
        export(out, ["all"], source=OUT, work=WORK, retain=retain)
        gc.collect()
        if out == OUT:
            first = monotonic()
    second = monotonic()
    verification = []
    for name in FILES:
        f = name+".tsv"
        check((OUT/f).read_bytes() == (replay/f).read_bytes(), f)
        verification.append(dict(file=f, size_bytes=(OUT/f).stat().st_size, sha256=sha(OUT/f)))
    write(OUT/"replay.tsv", verification)
    raw_identity()
    write(OUT/"members.tsv", table("members", RUN))
    cpu = next(x.split(":")[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines()
               if x.startswith("model name"))
    size = sum(f.stat().st_size for f in WORK.rglob("*") if f.is_file())
    write(OUT/"export.tsv", [dict(check_seconds=round(before_export-start, 3),
          export_seconds=round(first-before_export, 3), replay_seconds=round(second-first, 3),
          overall_seconds=round(monotonic()-start, 3), retained_bytes=size,
          signature=folder.parent.name, schedule=folder.name, cpu=cpu, python=platform.python_version(),
          numpy=np.__version__, scipy=scipy.__version__)])
    print("Verified all checkpoints and replayed", len(verification), "tables")


if __name__ == "__main__":
    main()
