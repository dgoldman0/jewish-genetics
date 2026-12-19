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

MODES = ("control", "vector", "radeon")
REGIONS = (0, 6)


def run(mode, i, folder, label, paired=False, combined=False):
    require(mode in (*MODES, "installed"), mode)
    require(not paired or mode in ("vector", "radeon"), "audit variant")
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
        for j, r in enumerate(phase):
            require(r[3] == (65*r[1]+8*r[2] if paired else 0), "entry count")
            items.append(dict(region=i, method=mode, iteration=j, states=int(r[0]), boundaries=int(r[1]),
                              flat_sites=int(r[2]), checked=int(r[3]), different=int(r[4]),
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
