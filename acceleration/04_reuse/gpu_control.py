"""Repeat the previous mixed Radeon calculation under this study's worker limit."""
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter as clock
from unittest.mock import patch

from reuse import Trial
from shared_run import WORK, OUT, activity, load, threads, write
from end_to_end import Radeon, accelerated
import stage2_jewish_and_historical_screen as primary


class MixedTrial(Trial):
    def calibrate(self, panel, reg, files, out):
        start = clock()
        device = Radeon()
        try:
            with patch.object(primary, "pairwise_block_R", accelerated(device, True)):
                result = super().calibrate(panel, reg, files, out)
        finally:
            device.close()
        self.metrics["calibration_s"] = round(clock()-start, 6)
        return result


if __name__ == "__main__":
    threads()
    first = activity()
    trial = MixedTrial("fresh")
    with TemporaryDirectory(dir=WORK) as tmp:
        out = Path(tmp)/"outputs"
        out.mkdir()
        trial.run(out)
    record = trial.metrics
    record.update(run="gpu", **load(first))
    print("Result", record)
    write("gpu_control", [record], OUT)
