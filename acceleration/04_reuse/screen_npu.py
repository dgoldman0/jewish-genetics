"""Single-stream chromosome 22 trials. Compare the same count arrays on three devices."""
from itertools import permutations
from time import perf_counter as clock
import platform
from pathlib import Path

import numpy as np

from shared_run import OUT, WORK, activity, load, require, threads, write
from integer import Neural, cpu, gpu, check, synthetic, validate
from radeon import Radeon
import screen

SIZES = (256, 32, 1024)
METHODS = ("cpu", "gpu", "npu")


def trial():
    # Keep the input ledger local to this experiment.
    screen.write = lambda name, records: write(name, records, WORK)
    start = clock()
    original, g, weights, tv, eligible, refs = screen.data()
    validate(g, tv)
    require((len(weights), int(tv.sum()), len(refs)) == (11276, 1645, 500), "same grid")
    read_s = clock()-start
    tick = clock()
    npu = Neural()
    compile_s = clock()-tick
    tick = clock()
    tests = list(synthetic(npu))
    control_s = clock()-tick
    print("Synthetic checks passed on", npu.backend)
    tick = clock()
    radeon = Radeon()
    init_s = clock()-tick
    hw = dict(npu=(Path("/sys/class/accel/accel0/device/vbnv").read_text().strip()),
              firmware=(Path("/sys/class/accel/accel0/device/fw_version").read_text().strip()),
              backend=npu.backend, gpu=radeon.device, kernel=platform.release(),
              numpy=np.__version__, python=platform.python_version(),
              read_s=round(read_s, 6), npu_setup_s=round(compile_s, 6),
              synthetic_s=round(control_s, 6), gpu_setup_s=round(init_s, 6))
    write("devices", [hw], OUT)
    write("accuracy", tests, OUT)
    rows, loads = [], []
    try:
        for size in SIZES:
            a = eligible[:size]
            ops = {"cpu": lambda: cpu(g, tv, a, refs),
                   "gpu": lambda: gpu(radeon, g, weights, tv, a, refs),
                   "npu": lambda: npu.count(g, tv, a, refs)}
            # The installed screen returns normalized mismatches. Recover half units
            # and compare all raw counts before any timings for this batch.
            want = tuple((v[0], 2*screen.half_counts(v)) for v in
                         screen.reference(original, g, weights, tv, a, refs))
            for name in METHODS:
                for record in check(want, ops[name]()):
                    require(not any(record[k] for k in record if k.endswith("errors")), (name, record))
                    tests.append(dict(dataset=str(size), method=name, **record))
            write("accuracy", tests, OUT)
            before = activity()
            for rep, order in enumerate(permutations(METHODS), 1):
                for pos, name in enumerate(order):
                    start = clock()
                    result = ops[name]()
                    elapsed = clock()-start
                    for r in check(want, result):
                        require(not any(r[k] for k in r if k.endswith("errors")), (name, rep, r))
                    del result
                    rows.append(dict(queries=size, references=len(refs), trial=rep, position=pos,
                                     method=name, elapsed_ms=round(elapsed*1000, 6)))
            loads.append(dict(queries=size, **load(before)))
            print(size, "queries, all six orders passed")
            write("counts", rows, OUT)
            write("activity", loads, OUT)
    finally:
        radeon.close()


if __name__ == "__main__":
    threads()
    trial()
