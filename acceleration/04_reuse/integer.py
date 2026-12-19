"""Exact overlap and twice-mismatch counts with IRON on the AMD XDNA2.

The compiled operator is AMD's tiled matrix product. The input encoding, pair
layout, padding, aggregation and consistency tests belong to this screen.
"""
from time import perf_counter as clock

import numpy as np

from shared_run import require

M, N = 256, 512
# The public panel has 9,631 non-transversions and 1,645 transversions.
# Both dimensions below are padded multiples of 64. Sums never overflow int32.
K = (9664, 1664)


def validate(g, tv):
    require(g.ndim == 2 and g.dtype == np.uint8 and g.max() <= 3 and
            tv.dtype == np.bool_ and tv.shape == (g.shape[1],), "marker layout")
    require(tv.sum() <= K[1] and (~tv).sum() <= K[0], "padded width")


def cpu(g, tv, a, b):
    """Independent single-thread floating point control. All integer sums fit exactly."""
    x, y = g[a], g[b]
    u, v = (x != 3).astype("f"), (y != 3).astype("f")
    l, r = (x.astype("f")-1)*u, (y.astype("f")-1)*v

    def block(c, d, e, f):
        overlap = c @ d.T
        return overlap, overlap-e @ f.T

    return block(u, v, l, r), block(u[:, tv], v[:, tv], l[:, tv], r[:, tv])


def gpu(radeon, g, h, tv, a, b):
    raw = radeon.compute(g, h, tv, a, b, counts_only=True)
    return tuple((n, mis*2) for n, _, _, mis in raw)


def check(expected, observed):
    for panel, (n, m), (v, w) in zip(("all", "tv"), expected, observed, strict=True):
        require(n.shape == m.shape == v.shape == w.shape, "same pair grid")
        require(np.all(m >= 0) and np.all(m <= 2*n), "valid counts")
        yield dict(markers=panel, pairs=n.size, no_overlap=int((n == 0).sum()),
                   overlap_errors=int((n != v).sum()), twice_mismatch_errors=int((m != w).sum()),
                   missing_errors=int(((n == 0) != (v == 0)).sum()))


class Neural:
    def __init__(self):
        import aie.utils as utils
        from iron import Precision
        from iron.operators.gemm import GEMM

        self.tensor = utils.DEFAULT_TENSOR_CLASS
        self.backend = self.tensor.__module__+"."+self.tensor.__name__
        require("hrx" in self.backend.lower(), "HRX device tensor required, got "+self.backend)
        self.ops = {}
        self.times = {}
        for k in K:
            t = clock()
            op = GEMM(M=M, K=k, N=N, tile_m=32, tile_k=64, tile_n=64, num_aie_columns=8,
                      b_col_maj=True, input_dtype=np.int8, output_dtype=np.int32,
                      precision=Precision.HIGHEST)
            op.compile()
            self.ops[k] = op
            self.times[k] = clock()-t

    def product(self, a, b):
        rows, width = a.shape
        require(rows == M and b.shape == (N, width), "tile dimensions")
        left, right = self.tensor(a), self.tensor(b)
        result = self.tensor((M, N), dtype=np.int32)
        self.ops[width](left, right, result)
        return result.numpy().copy()

    def count(self, g, tv, a, b):
        require(0 < len(b) <= N and len(a) > 0, "request shape")
        slices = []
        for selector, k in zip((~tv, tv), K, strict=True):
            pieces = []
            refs = self.encode(g[b], selector, N, k)
            for off in range(0, len(a), M):
                rows = a[off:off+M]
                x = self.encode(g[rows], selector, M, k)
                mask = self.product(x[0], refs[0])[:len(rows), :len(b)]
                code = self.product(x[1], refs[1])[:len(rows), :len(b)]
                pieces.append((mask, mask-code))
            slices.append(tuple(np.concatenate(group) for group in zip(*pieces, strict=True)))
        other, part = slices
        return tuple(o+p for o, p in zip(other, part, strict=True)), part

    @staticmethod
    def encode(rows, selector, height, width):
        flat = np.ascontiguousarray(rows[:, selector])
        mask = np.zeros((height, width), "i1")
        code = np.zeros_like(mask)
        area = np.s_[:len(rows), :flat.shape[1]]
        mask[area] = flat != 3
        np.subtract(flat, np.int8(1), out=code[area], where=mask[area].view("?"), casting="unsafe")
        return mask, code


def synthetic(device):
    n = 4099
    # Mixed rows and sentinel columns exercise tile edges as well as long sums.
    a = np.arange(257)
    b = np.arange(500)
    g = np.random.default_rng(617).integers(0, 4, (len(b), n), dtype=np.uint8)
    g[:4] = np.arange(4, dtype="u1")[:, None]
    for name, flags in (("synthetic", np.arange(n)%3 == 0), ("empty_tv", np.zeros(n, bool))):
        validate(g, flags)
        want = cpu(g, flags, a, b)
        ov, mis = want[0]
        require(ov[0, 0] == n and mis[0, 0] == 0 and mis[0, 2] == 2*n and
                mis[1, 1] == n and not ov[3].any(), "control convention")
        for r in check(want, device.count(g, flags, a, b)):
            require(not any(r[k] for k in r if k.endswith("errors")), r)
            yield dict(dataset=name, method="npu", **r)


if __name__ == "__main__":
    import sys
    from shared_run import threads

    threads()
    print("Start NPU matrix control", sys.version.split()[0])
    device = Neural()
    print(device.backend, device.times)
    print(list(synthetic(device)))
