"""Measure the original and centered chromosome mismatch screens, including transfers."""
import hashlib
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter as clock
from types import SimpleNamespace

import numpy as np

from common import CACHE, GATE, REPLAY, ROOT, digest, read, require, source, write
from radeon import Radeon, finish

SIZES = (32, 256, 1024)
METHODS = ("reference1", "reference4", "centered1", "centered4", "radeon")
REPS = 6


def data():
    index = REPLAY/"outputs/inputs.tsv"
    require(digest(index) == "a379f555369128483a93cf704d18e245a56cb38e603d4f4d1412b163a2fab9a8",
            "replay manifest")
    inputs = [source(index, "Replay at 37ec2e9", "repo")]
    files = {}
    for r in read(index):
        if r["key"] not in ("matrix", "roster", "quality", "map", "measure", "records", "screen"):
            continue
        file = (ROOT if r["location"] == "repo" else CACHE)/r["source"]
        item = source(file, r["accession"], r["location"])
        require(item["sha256"] == r["sha256"], file)
        inputs.append(item)
        files[r["key"]] = file
    write("screen_inputs", inputs)
    sys.path[:0] = [str(files[k].parent) for k in ("measure", "screen")]
    import measure
    import stage2_jewish_and_historical_screen as module
    require(module.__file__ == str(files["screen"]) and measure.__file__ == str(files["measure"]), "imports")
    rows = read(files["roster"])
    ids = [r["genetic_id"] for r in rows]
    bg = np.array([i for i, row in enumerate(rows) if row["role"] == "BG_HISTORICAL"])
    ref = measure.reference(SimpleNamespace(rows=rows, ids=ids), bg)
    eligible = sorted(int(r["idx"]) for r in read(files["quality"]) if r["exclude"] == "none")
    require(len(bg) == 5876 and len(ref) == 500 and len(eligible) == 5137, "panels")
    with np.load(files["matrix"]) as z:
        require(list(z["genetic_id"]) == ids, "sample order")
        chrom, bp, tv, cm = [z[k] for k in ("chrom", "bp37", "is_tv", "cm")]
        for arr, r in zip((chrom, bp, tv, cm), read(files["map"]), strict=True):
            require(hashlib.sha256(arr.tobytes()).hexdigest() == r["sha256"], r["source"])
        pos = np.flatnonzero(chrom == 22)
        raw = z["packed_mat"]
        packed = np.ascontiguousarray(raw[:, pos[0]//4:pos[-1]//4+1])
        del raw
    g = np.empty((len(rows), len(pos)), "u1")
    for i in range(4):
        ind = pos % 4 == i
        g[:, ind] = (packed[:, pos[ind]//4-pos[0]//4] >> (6-2*i)) & 3
    called = g[bg]
    n = (called < 3).sum(0)
    called[called == 3] = 0
    f = called.sum(0)/(2*np.maximum(n, 1))
    h = 2*f*(1-f)
    valid = (n >= 50) & (h >= .02)
    g = np.ascontiguousarray(g[:, valid])
    h = h[valid].astype("f")
    return module.pairwise_block_R, g, h, tv[pos[valid]], np.array(eligible), ref


def reference(func, g, h, tv, a, b):
    r = func(g, h, tv, [(22, 0, len(h))], a, b)
    # The original function reports ratios. Reconstruct exact half counts outside timing.
    return (r[:3], r[3:6])


def centered(g, h, tv, a, b):
    x, y = g[a], g[b]
    m, n = (x != 3).astype("f"), (y != 3).astype("f")
    u, v = (x.astype("f")-1)*m, (y.astype("f")-1)*n

    def block(m, n, u, v, w):
        return finish(m @ n.T, u @ v.T, (m*w) @ n.T)
    return block(m, n, u, v, h), block(m[:, tv], n[:, tv], u[:, tv], v[:, tv], h[tv])


def distribute(fn, pool, g, h, tv, a, b):
    jobs = [pool.submit(fn, g, h, tv, x, b) for x in np.array_split(a, 4)]
    parts = [job.result() for job in jobs]
    return tuple(tuple(np.concatenate(col) for col in zip(*chunk, strict=True))
                 for chunk in zip(*parts, strict=True))


def half_counts(r):
    if len(r) == 4:
        return r[3]
    exact = 2*np.nan_to_num(r[2])*r[1]
    require(np.max(np.abs(exact-np.rint(exact))) < .1, "ambiguous half-count")
    return np.rint(exact)*.5


def compare(expected, observed, tag, name):
    for x, y, mode in zip(expected, observed, ("all", "tv"), strict=True):
        ref_mask = np.isnan(x[2])
        same_missing = np.array_equal(ref_mask, np.isnan(y[2]))
        ratio = float(np.max(np.abs(np.nan_to_num(x[2])-np.nan_to_num(y[2]))))
        err = float(np.max(np.abs(x[1]-y[1])/np.maximum(1., x[1])))
        ov = int(np.count_nonzero(x[0] != y[0]))
        mis = int(np.count_nonzero(half_counts(x) != half_counts(y)))
        bad = sum(np.count_nonzero((x[1] >= t) != (y[1] >= t)) for t in (10, 30))
        good = same_missing and not (bad or ov or mis) and ratio <= GATE and err <= GATE
        require(np.isfinite(x[1]).all() and np.isfinite(y[1]).all(), "finite expectation")
        yield dict(panel=tag, method=name, markers=mode, pairs=x[0].size,
                   missing=int(ref_mask.sum()), same_missing=int(same_missing),
                   overlap_errors=ov, mismatch_errors=mis, threshold_errors=bad,
                   max_scaled_expected=err, max_abs_ratio=ratio, passed=int(good))


def controls(ref, methods):
    # Include every genotype combination, partially observed rows and a fully missing row.
    g = np.array([[v]*7 for v in range(4)] + [[3, 1, 3, 2, 3, 0, 3], [0, 3, 0, 1, 2, 3, 3]], "u1")
    h = np.array([.02, .05, .1, .125, .32, .48, .5], "f")
    ix = np.arange(len(g))
    for tag, tv in (("sparse", np.array([1, 0, 0, 0, 1, 1, 0], bool)), ("empty_tv", np.zeros(7, bool))):
        args = g, h, tv, ix, ix
        truth = ref(*args)
        require(truth[0][0][3].sum() == 0 and half_counts(truth[0])[1, 1] == 3.5, "synthetic controls")
        for name, fn in methods.items():
            yield from compare(truth, fn(*args), tag, name)


def main():
    require(all(os.getenv(k) == "1" for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")),
            "set math libraries to a single thread")
    t = clock()
    original, g, h, tv, eligible, b = data()
    print("Public chromosome data", g.shape, tv.sum(), "transversions, loaded in", clock()-t, "s")
    t = clock()
    device = Radeon()
    setup = clock()-t
    print("Device:", device.device, "setup", setup, "s")
    rows = []
    with ThreadPoolExecutor(4) as pool:
        ref = lambda *args: reference(original, *args)
        methods = dict(reference1=ref, reference4=lambda *args: distribute(ref, pool, *args),
                       centered1=centered, centered4=lambda *args: distribute(centered, pool, *args),
                       radeon=device.compute)
        t = clock()
        errors = list(controls(ref, methods))
        print("Controls", clock()-t, "s")
        for size in SIZES:
            a = eligible[:size]
            args = g, h, tv, a, b
            truth = ref(*args)
            for rep in range(REPS+1):
                order = METHODS if rep % 2 else METHODS[::-1]
                for seq, name in enumerate(order):
                    t = clock()
                    result = methods[name](*args)
                    elapsed = clock()-t
                    if rep == 0:
                        errors.extend(compare(truth, result, size, name))
                    else:
                        rows.append(dict(rows=size, references=len(b), trial=rep, position=seq+1,
                                         method=name, seconds=round(elapsed, 7)))
                    del result
                print(size, rep, "done", flush=True)
            write("accuracy", errors)
            write("timings", rows)
        write("hardware", [dict(device=device.device, workers=4, numpy=np.__version__,
                                sites=len(h), tv=int(tv.sum()), init_s=round(setup, 6),
                                buffers_bytes=sum(size for _, size in device.bufs.values()))])
        device.close()
    require(all(r["passed"] for r in errors), "numerical gates")


if __name__ == "__main__":
    main()
