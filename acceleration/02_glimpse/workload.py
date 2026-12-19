"""Replicate the four-input study under the original one-thread, twelve-region schedule."""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import ExitStack
import hashlib
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np
import pysam

import pilot
from pilot import BCF, CACHE, HERE, OUT, PILOT, WORK, decoded, digest, read, reference, require, source, write
from batch import LABELS, N, decode

REGIONS = range(N)
METHODS = ("installed", "cpu", "packed", "direct")
ARCHIVE = PILOT/"outputs/batch_checks.tsv"


def prepare(tmp):
    # Use the exact filtered alignment already validated by pilot.setup.
    paths = [WORK/"chr22.bam"] + [tmp/f"{k}.bam" for k in LABELS[1:]]
    counts = [0]*4
    with ExitStack() as stack:
        f = stack.enter_context(pysam.AlignmentFile(paths[0], "rb"))
        sinks = [stack.enter_context(pysam.AlignmentFile(p, "wb", template=f)) for p in paths[1:]]
        for i, r in enumerate(f):
            counts[0] += 1
            for j in range(3-i%4):
                sinks[j].write(r)
                counts[j+1] += 1
    for p in paths[1:]:
        pysam.index(str(p))
    loads = PILOT/"outputs/loads.tsv"
    expected = read(loads)
    rows = read(OUT/"inputs.tsv")
    for old, n, path, label in zip(expected, counts, paths, LABELS, strict=True):
        item = source(path, "PRJEB78863, ERR15663923, technical input", "coverage", label+".bam")
        require((old["workload"], int(old["reads"]), old["sha256"]) == (label, n, item["sha256"]), label)
        rows.append(item)
    pilot.LIST = tmp/"four.txt"
    pilot.LIST.write_text("".join(f"{p}\t{k}\n" for p, k in zip(paths, LABELS)))
    ref = {r["source"]: r for r in read(PILOT/"outputs/regions_inputs.tsv")}
    have = {r["source"] for r in rows}
    for i in REGIONS:
        item = ref[str(reference(i).relative_to(CACHE))]
        require(digest(reference(i)) == item["sha256"], "reference identity")
        if item["source"] not in have:
            rows.append(item)
    rows.extend(source(p, "Fixed batch at 3171043", "repo") for p in (loads, ARCHIVE, PILOT/"batch.py"))
    rows.append(source(HERE/"workload.py", "Twelve-region workload", "repo"))
    write("inputs", {r["source"]: r for r in rows}.values(), OUT)


def one(args):
    tmp, i, tag, method, check = args
    path = tmp/f"{tag}_{i}.bcf"
    log = tmp/f"{tag}_{i}.log"
    pilot.run(method, i, path, log, paired=check)
    subprocess.run([BCF, "index", "-f", path], check=True)
    return i, path, log


def validate(log, i):
    lines = [s.split() for s in log.read_text().splitlines()]
    def get(name):
        return np.array([row[1:] for row in lines if row and row[0] == name], float)
    values, packs = get("MEASURE"), get("PACKED")
    require(values.shape == (168, 14) and packs.shape == (84, 2), "all copies and packing checks")
    require(np.all(values[::2, :3] == values[1::2, :3]), "identical copy inputs")
    require(np.all(packs[:, 1] == np.ceil(values[::2, 0]/8)), "packed row width")
    return dict(region=i, calls=len(values), probabilities=int(values[:, 2].sum()*2),
                variable=int(values[:, 1].sum()*2), changed=int(values[:, 10].sum()),
                nonfinite=int(values[:, 12].sum()), max_abs=float(values[:, 13].max()),
                packed_rows=int(packs[:, 0].sum()), packed_bytes=int(packs[:, 0] @ packs[:, 1]))


def inspect(item):
    i, path, _ = item
    order, tv, groups = decode(path, 4)
    require(tuple(groups) == LABELS, "batch order")
    hashes = []
    for key in LABELS:
        gt, gp = groups[key]
        require(np.isfinite(gp).all(), "valid probabilities")
        for label, use in (("all", slice(None)), ("tv", tv)):
            fp = hashlib.sha256(order+gt[use].tobytes()+gp[use].tobytes()).hexdigest()
            hashes.append(dict(region=i, workload=key, markers=label, sites=len(gt[use]), gt_gp=fp))
    return i, decoded(path), hashes


def execute(tmp):
    prepare(tmp)
    one((tmp, 0, "warm", "installed", False))
    print("Starting twelve-region paired check")
    with ThreadPoolExecutor(max_workers=N) as pool:
        jobs = list(pool.map(one, [(tmp, i, "paired", "direct", True) for i in REGIONS]))
    checks = [validate(log, i) for i, _, log in jobs]
    write("batch_intermediate", checks, OUT)
    require(all(r["max_abs"] == r["nonfinite"] == r["changed"] == 0 for r in checks), "paired batch output")
    print("Matched", sum(r["probabilities"] for r in checks), "probabilities")
    old = {(int(r["region"]), r["workload"], r["markers"], int(r["trial"])): r for r in read(ARCHIVE)}
    times, comparisons, base = [], [], {}
    for t, order in enumerate((METHODS, METHODS[::-1]), 1):
        for pos, mode in enumerate(order):
            tag = f"batch_{t}_{mode}"
            start = perf_counter()
            with ThreadPoolExecutor(max_workers=N) as pool:
                jobs = list(pool.map(one, [(tmp, i, tag, mode, False) for i in REGIONS]))
            seconds = perf_counter()-start
            times.append(dict(trial=t, position=pos, method=mode, workers=N, inputs=4, threads=1,
                              wall_s=round(seconds, 7)))
            print(tag, round(seconds, 3), "s")
            write("batch_timing", times, OUT)
            with ProcessPoolExecutor(max_workers=4) as pool:
                for i, h, hashes in pool.map(inspect, jobs):
                    if t == 1 and mode == "installed":
                        base[i] = h
                    require(h == base[i], f"regional record mismatch {tag} {i}")
                    for r in hashes:
                        for trial in (4, 5):
                            ref = old[i, r["workload"], r["markers"], trial]
                            require((r["sites"], r["gt_gp"]) == (int(ref["sites"]), ref["decoded"]),
                                    f"archive mismatch {tag} {i} {trial}")
                        comparisons.append(dict(trial=t, method=mode, **r, decoded=h))
            write("batch_agreement", comparisons, OUT)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        execute(Path(folder))
