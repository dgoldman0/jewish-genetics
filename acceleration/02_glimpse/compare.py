"""Verify the input identities, audit intermediate results and measure regional throughput."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
from cyvcf2 import VCF

from pilot import (HERE, PILOT, PROGRAM, BCF, CACHE, HVAR, LIST, OUT, REGIONS, REV,
                   WORK, decoded, digest, read, require, run, source, write)

MODES = ("installed", "cpu", "packed", "mixed", "combined", "direct", "gpu")
CHECKS = ("mixed", "combined", "direct", "gpu")
FIELDS = ("cpu_s", "candidate_s", "setup_s", "cpu_scan_s", "transfer_s", "gpu_scan_s", "blocks_s")
PRIOR = {int(r["region"]): r for r in read(PILOT/"outputs/chunks.tsv") if r["trial"] == "1"}


def manifest():
    rows = read(WORK/"data.tsv")
    require(digest(WORK/"chr22.bam") == rows[-1]["sha256"], "slice identity")
    for r in rows:
        if r["origin"] == "cache":
            require(digest(CACHE/r["source"]) == r["sha256"], r["source"])
    rows += [source(f, "Ubuntu resolute", "build", f.name) for f in sorted((WORK/"deps").glob("*.deb"))]
    tree = WORK/"source"
    for p in ("common.mk", "versions/versions.h", "phase/src/models/imputation_hmm.cpp",
              "phase/src/caller/caller_algorithm.cpp", "phase/src/containers/conditioning_set.cpp"):
        rows.append(source(tree/p, "odelaneau/GLIMPSE "+REV, "upstream", p))
    for p in ("build.sh", "integrate.py", "pack.hpp", "paired.inc", "adapter.inc", "compile.py",
              "blocks.hip", "pilot.py", "compare.py"):
        rows.append(source(HERE/p, "GLIMPSE2 engineering comparison", "repo"))
    for p in (PROGRAM, WORK/"blocks.hsaco", Path("/opt/rocm/lib/libhiprtc.so"),
              Path("/opt/rocm/lib/libamdhip64.so"), CACHE/"tools/mamba_bio/lib/libhts.so"):
        rows.append(source(p, "GEEKOM build and runtime", "binary", p.name))
    write("inputs", rows, OUT)


def read_log(path, lines):
    groups = [v.split() for v in path.read_text().splitlines()]
    people, packed = (np.array([v[1:] for v in groups if v and v[0] == s], float)
                      for s in ("PERSON", "PACKED"))
    require(len(people) == 21 and len(lines) == 42, "iteration coverage")
    arr = np.array([r[1:] for r in lines], float)
    require(arr.shape == (42, 14) and np.isfinite(arr).all(), "measurement fields")
    require(np.array_equal(arr[::2, :3], arr[1::2, :3]), "donor states within iteration")
    return arr, people, packed


def check(tmp):
    reports = []
    for i in REGIONS:
        for mode in CHECKS:
            if i and mode == "gpu":
                continue
            tag = f"paired_{i}_{mode}"
            path = WORK/(tag+".log")
            dest = tmp/(tag+".bcf")
            elapsed, lines = run(mode, i, dest, path, paired=True)
            arr, _, packs = read_log(path, lines)
            h = decoded(dest)
            require(h == PRIOR[i]["decoded"], "CPU sampling path")
            require(len(packs) == (21 if mode in ("combined", "direct") else 0), "packing audit")
            for j, row in enumerate(arr):
                a, b = packs[j//2] if len(packs) and j%2 == 0 else (0, 0)
                reports.append(dict(region=i, method=mode, iteration=j//2, copy=j%2,
                                    states=int(row[0]), variable=int(row[1]), total=int(row[2]),
                                    probabilities=2*int(row[2]), changed=int(row[10]),
                                    changed_fixed=int(row[11]), nonfinite=int(row[12]),
                                    max_abs=f"{row[13]:.9g}", packed_rows=int(a), packed_bytes=int(a*b)))
            print("paired", tag, round(elapsed, 2), "s", int(arr[:, 10].sum()), "different")
            write("intermediate", reports, OUT)
            require(not arr[:, 12].any(), "nonfinite probabilities")
            if mode != "gpu":
                require(not arr[:, 10].any(), "intermediate disagreement")


def records(p, i):
    n = int(PRIOR[i]["records"])
    v = VCF(str(p))
    require(v.samples == [HVAR], "public sample")
    gt, gp = np.empty((n, 3), np.int16), np.empty((n, 3), np.float32)
    tv, order = np.empty(n, bool), hashlib.sha256()
    length = 0
    changes = {"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"}
    for k, s in enumerate(v):
        order.update(f"{s.CHROM}:{s.POS}:{s.REF}:{','.join(s.ALT)}\n".encode())
        tv[k] = len(s.ALT) == 1 and s.REF+s.ALT[0] in changes
        gt[k] = s.genotype.array()[0]
        gp[k] = s.format("GP")[0]
        length += 1
    v.close()
    require(length == n and np.isfinite(gp).all() and tv.any(), "marker coverage")
    return gt, gp, tv, order.hexdigest()


def audit(files, i, rows):
    base, ref, mask, order = records(files[1, "installed"], i)
    for (trial, mode), p in files.items():
        gt, gp, tv, grid = records(p, i)
        require(grid == order and np.array_equal(tv, mask), "marker order")
        h = decoded(p)
        diff = dict(phased=(gt != base).any(1),
                    unordered=(np.sort(gt[:, :2], axis=1) != np.sort(base[:, :2], axis=1)).any(1),
                    probabilities=(gp != ref).any(1),
                    confidence=(gp.max(1) >= .99) != (ref.max(1) >= .99))
        for name, select in (("all", slice(None)), ("tv", tv)):
            q = hashlib.sha256(gt[select].tobytes()+gp[select].tobytes()).hexdigest()
            rows.append(dict(region=i, trial=trial, method=mode, markers=name, sites=len(gt[select]),
                             **{k: int(v[select].sum()) for k, v in diff.items()},
                             max_gp_abs=float(np.abs(gp[select]-ref[select]).max()),
                             gt_gp=q, variant_order=grid, decoded=h))
        write("agreement", rows, OUT)
        if mode != "gpu":
            require(h == PRIOR[i]["decoded"] and not any(v.any() for v in diff.values()),
                    f"unexpected difference {trial} {mode} {i}")


def timed(tmp):
    times, rows = [], []
    for i in REGIONS:
        files = {}
        methods = [m for m in MODES if m != "gpu" or i == 0]
        for trial, sequence in enumerate((methods, methods[::-1]), 1):
            for pos, mode in enumerate(sequence):
                tag = f"single_{i}_{trial}_{mode}"
                path = WORK/(tag+".log")
                dest = tmp/(tag+".bcf")
                elapsed, lines = run(mode, i, dest, path)
                files[trial, mode] = dest
                sums = {k: "" for k in ("person_s", "selection_s", "rephase_s", *FIELDS)}
                if mode != "installed":
                    arr, people, _ = read_log(path, lines)
                    totals = np.r_[people.sum(0), arr[:, 3:10].sum(0)]
                    sums = dict(zip(sums, np.round(totals, 8), strict=True))
                times.append(dict(region=i, trial=trial, position=pos, method=mode,
                                  elapsed_s=round(elapsed, 7), **sums))
                print("single", tag, round(elapsed, 3), "s")
                write("timing", times, OUT)
        audit(files, i, rows)
        print("audited region", i)


def parallel(tmp, best):
    require(best in ("combined", "direct"), "qualifying method")
    times = []
    methods = ["installed", "cpu", "packed", best]
    for trial, sequence in enumerate((methods, methods[::-1]), 1):
        for pos, mode in enumerate(sequence):
            tag = f"parallel_{trial}_{mode}"
            files = [tmp/f"{tag}_{i}.bcf" for i in REGIONS]

            def one(item):
                i, p = item
                return run(mode, i, p, WORK/f"{tag}_{i}.log")[0]

            t = perf_counter()
            with ThreadPoolExecutor(max_workers=len(REGIONS)) as pool:
                elapsed = list(pool.map(one, zip(REGIONS, files)))
            wall = perf_counter()-t
            for i, p, seconds in zip(REGIONS, files, elapsed):
                h = decoded(p)
                require(h == PRIOR[i]["decoded"], "parallel records")
                times.append(dict(trial=trial, position=pos, method=mode, wall_s=round(wall, 7),
                                  region=i, elapsed_s=round(seconds, 7), decoded=h))
            write("parallel", times, OUT)
            print("parallel", tag, round(wall, 3), "s")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        root = Path(folder)
        if sys.argv[1] == "single":
            manifest()
            check(root)
            timed(root)
        elif sys.argv[1] == "parallel":
            parallel(root, sys.argv[2])
        else:
            raise SystemExit("Expected single or parallel")
