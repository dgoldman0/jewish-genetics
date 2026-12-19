"""Keep the reference Python and BLAS for weighted arithmetic and all decisions."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter as clock
from unittest.mock import patch

import numpy as np

from reuse import Trial, measure
from shared_run import HERE, OUT, WORK, activity, load, read, require, threads, write
import stage2_jewish_and_historical_screen as primary


class CountsChecked(Exception):
    pass


class WholeTrial(Trial):
    def __init__(self, mode):
        super().__init__("fresh")
        self.mode = mode

    def calibrate(self, panel, reg, files, out):
        require(files["screen"].resolve() == Path(primary.__file__).resolve(), "historical screen")
        self.refs = measure.reference(reg, panel.bg)
        self.flags = panel.tv
        self.seen = []
        t = clock()
        np.savez(WORK/"grid.npz", tv=panel.tv, refs=self.refs, slices=panel.slices, shape=panel.g.shape)
        # Anonymous, read-only handoff for the NPU client. Avoid a second disk copy.
        dest = WORK/"counts.npy"
        with os.fdopen(os.memfd_create("public-grid"), "w+b") as f:
            require(panel.g.flags.c_contiguous and panel.g.dtype == np.uint8, "grid layout")
            f.write(memoryview(panel.g).cast("B"))
            f.flush()
            f.seek(0)
            self.metrics["stage_s"] = round(clock()-t, 6)
            start = clock()
            subprocess.run(["taskset", "-c", os.getenv("CPU_LIST", "14,15"), os.environ["NPU_PYTHON"],
                            "-uB", HERE/"all_counts.py", str(f.fileno()), dest, self.mode],
                           pass_fds=(f.fileno(),), check=True, env=dict(os.environ, NPU_RUNTIME="hrx"))
            self.metrics["client_s"] = round(clock()-start, 6)
        verified = read(WORK/"verify_counts.tsv")
        require(len(verified) == 22 and all(int(r["checked"]) == 2*5939*500 and r["errors"] == "0"
                                            for r in verified), "all chromosome checks")
        if self.mode == "audit":
            write("verify_counts", verified, OUT)
            raise CountsChecked
        observed = read(WORK/"timed_counts.tsv")
        for a, b in zip(verified, observed, strict=True):
            require(all(a[k] == b[k] for k in ("chrom", "sites", "tv", "tiles", "sha256")),
                    "timed counts differ from validated arrays")
        write("timed_counts", observed, OUT)
        self.counts = np.load(dest, allow_pickle=False)
        dest.unlink()
        require(self.counts.shape == (2, 2, len(reg.ids), 500), "calibration totals")
        tick = clock()
        with patch.object(primary, "pairwise_block_R", self.pairwise):
            result = super().calibrate(panel, reg, files, out)
        require(sorted(self.seen) == list(range(len(reg.ids))), "each calibration row once")
        self.metrics["weighted_and_fit_s"] = round(clock()-tick, 6)
        self.metrics["calibration_s"] = round(clock()-t, 6)
        del self.counts
        return result

    def pairwise(self, g, h, tv, slices, rows_a, rows_b, keep_chr=False):
        require(not keep_chr and np.array_equal(rows_b, self.refs) and
                np.array_equal(tv, self.flags), "same reference and transversions")
        self.seen.extend(rows_a.tolist())
        expected = np.zeros((2, len(rows_a), len(rows_b)), dtype="f")
        for _, start, end in slices:
            weights, flags = h[start:end], tv[start:end]
            a = (g[rows_a, start:end] != 3).astype("f")
            b = (g[rows_b, start:end] != 3).astype("f")
            expected[0] += (a*weights) @ b.T
            expected[1] += (a[:, flags]*weights[flags]) @ b[:, flags].T
        result = []
        with np.errstate(divide="ignore", invalid="ignore"):
            for i, e in enumerate(expected):
                ov = self.counts[i, 0, rows_a].astype("f")
                mis = self.counts[i, 1, rows_a].astype("f")*.5
                result.extend((ov, e, np.where(e > 0, mis/e, np.nan)))
        return (*result, None, None)


if __name__ == "__main__":
    threads()
    mode, = sys.argv[1:]
    require(mode in ("audit", "timed"), "mode")
    first = activity()
    trial = WholeTrial(mode)
    with TemporaryDirectory(dir=WORK) as tmp:
        out = Path(tmp)/"outputs"
        out.mkdir()
        try:
            trial.run(out)
        except CountsChecked:
            require(mode == "audit", "premature stop")
    record = trial.metrics
    record.update(run=mode, **load(first))
    print("Result", record)
    write("counts_check" if mode == "audit" else "full", [record], OUT)
