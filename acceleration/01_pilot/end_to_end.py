"""An isolated, opt-in test of the archived replay. Never replace a frozen measurement."""
from collections import defaultdict
import os
import subprocess
import sys
import tempfile
from threading import Lock
from time import perf_counter as clock

import numpy as np

from common import CACHE, OUT, REPLAY, ROOT, WORK, Path, digest, read, require, write
from radeon import Radeon

KIN = ROOT/"medieval_jewish_kinship"
DISCOVERY = REPLAY.parent/"05_discovery"
MODES = ("original", "gpu", "mixed")


def accelerated(device, mixed):
    # The four host threads share the device and its reusable buffers.
    lock = Lock()

    def pairwise(g, h, tv, slices, rows_a, rows_b, keep_chr=False):
        require(not keep_chr, "this adapter supplies calibration totals only")
        assert g.dtype == np.uint8
        total = np.zeros((2, 3, len(rows_a), len(rows_b)), dtype="f")
        for _, start, end in slices:
            weights, flags = h[start:end], tv[start:end]
            with lock:
                parts = device.compute(g[:, start:end], weights, flags, rows_a, rows_b, counts_only=mixed)
            if mixed:
                a = (g[rows_a, start:end] != 3).astype("f")
                b = (g[rows_b, start:end] != 3).astype("f")
                expected = ((a*weights) @ b.T, (a[:, flags]*weights[flags]) @ b[:, flags].T)
            for j, (ov, exp, _, mis) in enumerate(parts):
                total[j, 0] += ov
                total[j, 1] += expected[j] if mixed else exp
                total[j, 2] += mis
        results = []
        with np.errstate(divide="ignore", invalid="ignore"):
            for n, e, m in total:
                results.extend((n, e, np.where(e > 0, m/e, np.nan)))
        return (*results, None, None)

    return pairwise


def differences(tmp):
    report = {}
    for name, keys, labels in (("direct", ("origin", "target", "retained"), ("window", "score")),
                               ("forecast_fixed", ("older", "medieval"), ("rank", "window"))):
        def index(folder):
            return {tuple(r[k] for k in keys): r for r in read(folder/(name+".tsv"))}
        before, after = index(REPLAY/"outputs"), index(tmp)
        require(before.keys() == after.keys(), "grid changed")
        for col in labels:
            report[name+"_"+col] = sum(before[k][col] != after[k][col] for k in before)
        if name == "forecast_fixed":
            report["top3_replaced"] = sum(int(before[k]["rank"]) <= 3 < int(after[k]["rank"]) for k in before)
    return report


def one(mode):
    sys.path[:0] = list(map(str, (REPLAY, DISCOVERY, KIN)))
    import audit
    import checks
    import direct
    import exchange
    import measure
    import paths
    import replay
    import results
    import shared
    import stage2_jewish_and_historical_screen as primary
    import trios
    import update

    require(Path(primary.__file__) == KIN/"stage2_jewish_and_historical_screen.py", "source")
    audit.authenticate(REPLAY/"outputs")
    base = primary.pairwise_block_R
    reference = measure.calibrate
    timing = {}

    def timed(*args):
        t = clock()
        device = None
        try:
            if mode != "original":
                device = Radeon()
                primary.pairwise_block_R = accelerated(device, mode == "mixed")
            return reference(*args)
        finally:
            primary.pairwise_block_R = base
            if device:
                device.close()
            timing["calibration_s"] = round(clock()-t, 6)
            print("Calibration wall time", mode, timing["calibration_s"], flush=True)

    measure.calibrate = timed
    saved = REPLAY/"outputs"
    files = {p.name for p in saved.glob("*.tsv")} - {"inputs.tsv"}
    require(len(files) == 33, "reference inventory")
    with tempfile.TemporaryDirectory(dir=WORK) as d:
        tmp = Path(d)/"outputs"
        tmp.mkdir()
        start = clock()
        direct.run(CACHE.resolve(), tmp)
        timing["screen_s"] = round(clock()-start, 6)
        screen = digest(tmp/"screen_lock.tsv")
        history = "pending"
        if screen == audit.DIRECT:
            checks.measure(tmp, "check")
            update.updates(tmp)
            replay.run(tmp)
            history = digest(tmp/"replay_lock.tsv")
            if history == audit.REPLAY:
                audit.run(tmp)
                exchange.run(tmp)
                results.run(tmp)
                shared.run(tmp)
                paths.run(tmp)
                trios.run(tmp)
        timing["elapsed_s"] = round(clock()-start, 6)
        generated = {p.name for p in tmp.glob("*.tsv")}
        require(generated <= files, "unexpected table")
        same = sorted(p for p in generated if digest(tmp/p) == digest(saved/p))
        row = dict(method=mode, **timing, **differences(tmp), screen_lock=screen, replay_lock=history,
                   generated=len(generated), identical=len(same), passed=int(set(same) == files))
        print("Result", row, flush=True)
        write("replay_"+mode, [row], WORK)
        if mode == "original":
            require(row["passed"], "the original program must match before testing substitutes")


if __name__ == "__main__":
    WORK.mkdir(exist_ok=True)
    if len(sys.argv) == 2:
        require(sys.argv[1] in MODES, "unknown benchmark")
        one(sys.argv[1])
    else:
        rows = []
        for mode in MODES:
            subprocess.run([sys.executable, "-uB", __file__, mode], check=True)
            rows.extend(read(WORK/f"replay_{mode}.tsv"))
            write("reproduction", rows)
