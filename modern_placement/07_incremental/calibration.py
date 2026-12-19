"""Fresh fits and calibration of additional rows against the same references."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
PILOT = HERE.parents[1]/"acceleration/04_reuse"
VERIFIED = "63a21b7796a6e33295b5b19f15edd10ba86480e4963097fe22875d53b8173412"
sys.path.insert(0, str(PILOT))


def child():
    # The SDK runs under a separate Python. Redirect all of its scratch files.
    import shared_run
    shared_run.WORK = shared_run.OUT = Path(sys.argv[1])
    import all_counts
    all_counts.run(int(sys.argv[2]), shared_run.WORK/"counts.npy", False)


if __name__ == "__main__":
    child()
    sys.exit(0)


from reuse import measure
from shared_run import digest, read, require
import stage2_jewish_and_historical_screen as primary


def npu_counts(p, reg, work):
    from full import WholeTrial
    reference = PILOT/"outputs/verify_counts.tsv"
    require(digest(reference) == VERIFIED, "NPU control identity")
    refs = measure.reference(reg, p.bg)
    np.savez(work/"grid.npz", tv=p.tv, refs=refs, slices=p.slices, shape=p.g.shape)
    with os.fdopen(os.memfd_create("search-grid"), "w+b") as f:
        require(p.g.flags.c_contiguous and p.g.dtype == np.uint8, "search grid layout")
        f.write(memoryview(p.g).cast("B"))
        f.flush()
        f.seek(0)
        subprocess.run(["taskset", "-c", os.getenv("CPU_LIST", "14,15"), os.environ["NPU_PYTHON"],
                        "-uB", Path(__file__).resolve(), work, str(f.fileno())],
                       pass_fds=(f.fileno(),), check=True, env=dict(os.environ, NPU_RUNTIME="hrx"))
    observed = read(work/"timed_counts.tsv")
    require(len(observed) == 22, "NPU coverage")
    for a, b in zip(read(reference), observed, strict=True):
        require(int(a["checked"]) == 2*5939*500 and a["errors"] == "0" and
                all(a[k] == b[k] for k in ("chrom", "sites", "tv", "tiles", "sha256")),
                "NPU counts differ from verified CPU")
    counts = np.load(work/"counts.npy", allow_pickle=False)
    require(counts.shape == (2, 2, len(reg.ids), 500), "NPU totals")

    class Weighted:
        pairwise = WholeTrial.pairwise

    fit = Weighted()
    fit.refs, fit.flags, fit.counts, fit.seen = refs, p.tv, counts, []
    return fit


def fresh(p, reg, files, out, backend):
    require(files["screen"] == Path(primary.__file__).resolve(), "screen import")
    with ExitStack() as stack:
        if backend == "npu":
            fit = npu_counts(p, reg, out.parent/"work")
            stack.enter_context(patch.object(primary, "pairwise_block_R", fit.pairwise))
        elif backend == "radeon":
            from end_to_end import Radeon, accelerated
            device = Radeon()
            stack.callback(device.close)
            stack.enter_context(patch.object(primary, "pairwise_block_R", accelerated(device, True)))
        else:
            require(backend == "cpu", backend)
        result = measure.calibrate(p, reg, files, out)
        if backend == "npu":
            require(sorted(fit.seen) == list(range(len(reg.ids))), "NPU fit coverage")
        return result


def two_workers():
    # Keep the reference implementation's twelve row blocks and change only concurrency.
    return patch.object(measure, "ThreadPoolExecutor", lambda n: ThreadPoolExecutor(2))


def coordinates(ch, bp):
    return ch.astype("int64")*1_000_000_000 + bp


def positions(p, path):
    with np.load(path, allow_pickle=False) as z:
        full = coordinates(z["chrom"], z["bp37"])
    selected = coordinates(p.ch, p.bp)
    pos = np.searchsorted(full, selected)
    require(np.all(np.diff(full) > 0) and np.array_equal(full[pos], selected), "unique marker map")
    return pos


def project(reg, files, grid, requested):
    """Decode just the needed rows. Pad unused query lanes to preserve BLAS arithmetic."""
    refs, pos = grid.refs, grid.pos
    with np.load(files["matrix"], allow_pickle=False) as z:
        require(list(z["genetic_id"]) == reg.ids, "row order")
        raw = z["packed_mat"]
    called = np.empty((len(refs)+len(requested), len(pos)), "u1")
    shift = (6-2*(pos % 4)).astype("u1")
    offsets = pos//4
    for j, i in enumerate([*refs, *requested]):
        called[j] = (raw[i, offsets] >> shift) & 3
    del raw
    result = {}
    location = np.array([r["locality"] for r in reg.rows])
    for block in np.array_split(np.arange(len(reg.ids)), 12):
        active = sorted(set(requested).intersection(block))
        if not active:
            continue
        # A row has no dependence on its fellow queries. Repeat the first query
        # in unused lanes and read only the results for the original positions.
        rows = np.full(len(block), len(refs), dtype=int)
        for i in active:
            rows[i-block[0]] = len(refs)+requested.index(i)
        stats = primary.pairwise_block_R(called, grid.h, grid.tv, grid.slices, rows, np.arange(len(refs)))
        for i in active:
            j = i-block[0]
            base = []
            for k, floor in enumerate((3000, 600)):
                overlap, ratio = stats[3*k][j], stats[3*k+2][j]
                ok = (location[refs] != location[i]) & (overlap >= floor) & np.isfinite(ratio)
                base.append(np.median(ratio[ok]) if ok.sum() >= 20 else grid.params[k, 0])
            result[i] = called[len(refs)+requested.index(i)], np.array(base, "d")
    return result
