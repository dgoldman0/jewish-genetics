"""Serial single-file checks. No invocation of the multi-region timing workload."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from cyvcf2 import VCF

from prepare import BASE, BINARY, BCF, CONTROL, HERE, LIST, OUT, PHASE, WORK, pilot
from common import digest, read, require, source, write

MODES = ("control", "vector", "radeon", "twin")
REGIONS = (0, 6)


def run(mode, i, folder, label, paired=False, combined=False):
    require(mode in (*MODES, "installed"), mode)
    require(not paired or mode in ("vector", "radeon", "twin"), "audit variant")
    dest = folder/f"{label}.bcf"
    log = WORK/f"{label}.log"
    env = dict(os.environ, PILOT_MODE="direct" if combined else "cpu",
               PILOT_CHECK="0", PILOT_PACK=str(int(combined)),
               PILOT_KERNEL=str(BASE/"work/blocks.hsaco"), BOUNDARY_KERNEL=str(WORK/"boundary.hsaco"),
               REPHASE=mode, REPHASE_CHECK=str(int(paired)))
    cmd = [PHASE if mode == "installed" else BINARY, "--bam-list", LIST,
           "--reference", pilot.reference(i), "--threads", "1", "--output", dest]
    with log.open("wb") as f:
        start = perf_counter()
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True, env=env)
        wall = perf_counter()-start
    data = [s.split() for s in log.read_text().splitlines()]
    def get(key):
        return np.array([v[1:] for v in data if v and v[0] == key], float)
    timing = dict(wall_s=round(wall, 7))
    items = []
    if mode != "installed":
        phase, person = get("REPHASE"), get("PERSON")
        require(phase.shape == (21, 11) and person.shape == (21, 3), "all iterations")
        require(np.isfinite(phase).all() and np.isfinite(person).all(), "numeric logs")
        twin = get("TWIN") if mode == "twin" else np.zeros((21, 2))
        require(twin.shape == (21, 2), "paired rows")
        for j, r in enumerate(phase):
            require(r[3] == (65*r[1]+8*r[2]+18*twin[j,0] if paired else 0), "entry count")
            items.append(dict(region=i, method=mode, iteration=j, states=int(r[0]), boundaries=int(r[1]),
                              flat_sites=int(r[2]), positions=int(twin[j,0]), central_flat=int(twin[j,1]), checked=int(r[3]), different=int(r[4]),
                              nonfinite=int(r[5]), max_abs=float(r[6])))
        times = np.r_[person[:, 2].sum(), phase[:, 7:].sum(0)]
        timing.update(dict(zip(("rephase_s", "setup_s", "flat_s", "matrix_s", "device_s"),
                               np.round(times, 8), strict=True)))
    return dest, timing, items


def dev(method, paired):
    with TemporaryDirectory(dir=WORK) as name:
        path, stats, rows = run(method, 0, Path(name), "dev_"+method, paired)
        print(method, stats, len(rows), "passes", pilot.decoded(path) == CONTROL[0]["decoded"])
        print("boundaries, sites, evaluated, changed, nonfinite, maximum error",
              *[sum(r[k] for r in rows) for k in ("boundaries", "flat_sites", "checked", "different", "nonfinite")],
              max(r["max_abs"] for r in rows))


def native(path):
    v = VCF(str(path))
    require(v.samples == [pilot.HVAR], "single target required")
    grid = hashlib.sha256()
    mask, gt, gp = [], [], []
    for s in v:
        grid.update(f"{s.CHROM}:{s.POS}:{s.REF}:{','.join(s.ALT)}\n".encode())
        mask.append(len(s.ALT) == 1 and s.REF+s.ALT[0] in {"AC", "CA", "AT", "TA", "CG", "GC", "GT", "TG"})
        gt.append(s.genotype.array()[0].copy())
        gp.append(s.format("GP")[0].copy())
    v.close()
    gt, gp = np.array(gt, np.int16), np.array(gp, np.float32)
    require(np.isfinite(gp).all() and gt.shape == gp.shape == (len(mask), 3), "genotype layout")
    return grid.hexdigest(), np.array(mask), gt, gp


def compare(path, i, original):
    key, mask, gt, gp = native(path)
    order, tv, a, b = original
    require(key == order and np.array_equal(mask, tv), "allele order")
    h = pilot.decoded(path)
    diffs = dict(phased=(gt != a).any(axis=1),
                 unordered=(np.sort(gt[:, :2], axis=1) != np.sort(a[:, :2], axis=1)).any(axis=1),
                 probability=(gp != b).any(axis=1), threshold=(gp.max(1) >= .99) != (b.max(1) >= .99))
    return [dict(markers=label, sites=len(gt[use]), **{k: int(v[use].sum()) for k,v in diffs.items()},
                 gt_gp=hashlib.sha256(gt[use].tobytes()+gp[use].tobytes()).hexdigest(), decoded=h)
            for label, use in (("all", slice(None)), ("tv", tv))]


def provenance():
    rows = [r for r in read(WORK/"data.tsv") if r["source"] != str(pilot.reference(14).relative_to(pilot.CACHE))]
    for r in rows:
        if r["origin"] == "cache":
            require(digest(pilot.CACHE/r["source"]) == r["sha256"], r["source"])
    require(digest(WORK/"chr22.bam") == rows[-1]["sha256"], "retained slice")
    prev = read(BASE/"outputs/inputs.tsv")
    reused = {"common.mk", "versions/versions.h", "libhiprtc.so", "libamdhip64.so", "libhts.so",
              "blocks.hsaco", "phase/src/models/imputation_hmm.cpp", "phase/src/caller/caller_algorithm.cpp",
              "phase/src/containers/conditioning_set.cpp"}
    rows.extend(r for r in prev if r["origin"] == "build" or r["source"] in reused or
                (r["origin"] == "repo" and r["source"].startswith("acceleration/02_glimpse/") and
                 Path(r["source"]).name in ("pilot.py", "build.sh", "integrate.py", "compile.py",
                                             "adapter.inc", "paired.inc", "blocks.hip", "pack.hpp")))
    require(digest(BASE/"work/blocks.hsaco") == next(r["sha256"] for r in rows
                                                     if r["source"] == "blocks.hsaco"), "imputation kernel")
    for name in ("phasing_hmm.cpp", "phasing_hmm.h"):
        p = "phase/src/models/"+name
        rows.append(source(BASE/"work/source"/p, "odelaneau/GLIMPSE "+pilot.REV, "upstream", p))
    for name in ("outputs/inputs.tsv", "outputs/schedule.tsv", "outputs/agreement.tsv"):
        rows.append(source(BASE/name, "GLIMPSE2 controls at 94a7ddf", "repo"))
    rows.append(source(pilot.PILOT/"outputs/batch_jobs.tsv", "Earlier scheduling reference at 3171043", "repo"))
    for name in ("build.sh", "instrument.py", "prepare.py", "bench.py", "rephase.inc", "twin.inc", "boundary.hip"):
        rows.append(source(HERE/name, "Isolated rephasing trial", "repo"))
    for p in (BINARY, WORK/"boundary.hsaco"):
        rows.append(source(p, "GEEKOM rephasing build", "binary", p.name))
    require(len(rows) == len({r["source"] for r in rows}), "duplicate manifest entries")
    write("inputs", rows, OUT)


def experiment(folder):
    provenance()
    checks, runs, audit = [], [], []
    for i in REGIONS:
        path, _, _ = run("installed", i, folder, f"installed_{i}")
        baseline = native(path)
        require(pilot.decoded(path) == CONTROL[i]["decoded"], "installed CPU changed")
        for m in MODES[1:]:
            path, _, items = run(m, i, folder, f"check_{i}_{m}", paired=True)
            checks.extend(items)
            write("paired", checks, OUT)
            require(len(items) == 21 and not any(r["different"] or r["nonfinite"] for r in items), m)
            require(pilot.decoded(path) == CONTROL[i]["decoded"], "audit draws")
            print("Verified", i, m, sum(r["checked"] for r in items), "values")
        methods = [(m, combo) for combo in (False, True) for m in MODES]
        files = []
        for trial, order in enumerate((methods, methods[::-1]), 1):
            for pos, (mode, combo) in enumerate(order):
                name = "shared" if combo else "original"
                tag = f"sample_{i}_{trial}_{name}_{mode}"
                info = dict(region=i, trial=trial, position=pos, imputation=name, method=mode)
                path, timing, _ = run(mode, i, folder, tag, combined=combo)
                runs.append(dict(**info, **timing))
                write("times", runs, OUT)
                require(pilot.decoded(path) == CONTROL[i]["decoded"], tag)
                print(tag, "rephase", round(timing["rephase_s"], 3), "wall", round(timing["wall_s"], 3))
                files.append((path, info))
        for path, info in files:
            diffs = compare(path, i, baseline)
            audit.extend(dict(**info, **r) for r in diffs)
            write("agreement", audit, OUT)
            require(not any(r[k] for r in diffs for k in ("phased","unordered","probability","threshold")),
                    f"native arrays differ {path.name}")
        print("Complete", i)


if __name__ == "__main__":
    with TemporaryDirectory(dir=WORK) as name:
        experiment(Path(name))
