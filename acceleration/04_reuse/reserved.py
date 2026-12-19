"""Compare refreshing the 500 reference operands against retaining them across queries."""
import ctypes as C
from time import perf_counter as clock
import subprocess

import numpy as np

from shared_run import OUT, WORK, HERE, activity, load, require, threads, write
from integer import M, N, K, Neural, check, cpu, gpu, validate
from radeon import Int, Ptr, Radeon, Size, call, pointer, ref
import screen

METHODS = ("cpu", "gpu", "npu_refresh", "npu_fixed", "gpu_fixed", "cpu_fixed")


def native():
    library = WORK/"packing.so"
    subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3", "-march=native",
                    "-shared", "-fPIC", HERE/"pack.cpp", "-o", library], check=True)
    pack = C.CDLL(str(library)).pack_rows
    def array(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, flags="C_CONTIGUOUS")
    pack.argtypes = [array("u1"), array("i8"), array("i4"), *([Int]*5), array("i1"), array("i1")]
    pack.restype = None
    return pack


class Mapped:
    def __init__(self, op, pack, g, tv, refs):
        validate(g, tv)
        self.op, self.pack, self.g, self.refs = op, pack, g, refs
        self.layout = [np.flatnonzero(s).astype("i4") for s in (~tv, tv)]
        self.left = self.allocate(M)
        self.right = self.allocate(N)
        self.output = op.tensor((M, N), dtype=np.int32)

    def allocate(self, rows):
        return [[self.op.tensor((rows, width), dtype=np.int8, device="cpu")
                 for _ in range(2)] for width in K]

    def fill(self, target, indices):
        require(0 < len(indices) and indices.min() >= 0 and indices.max() < len(self.g), "row index")
        for (mask, code), sites in zip(target, self.layout, strict=True):
            rows, cols = mask.shape
            require(mask.shape == code.shape and len(indices) <= rows and len(sites) <= cols, "capacity")
            self.pack(self.g, indices, sites, self.g.shape[1], len(indices), len(sites),
                      rows, cols, mask.numpy_view(), code.numpy_view())
            mask.to("npu")
            code.to("npu")

    def prepare(self):
        self.fill(self.right, self.refs)

    def compute(self, a, refresh=False):
        start = clock()
        if refresh:
            self.prepare()
        packing, execution = clock()-start, 0.
        results = []
        for off in range(0, len(a), M):
            tick = clock()
            ix = a[off:off+M]
            self.fill(self.left, ix)
            packing += clock()-tick
            tick = clock()
            groups = []
            for j, k in enumerate(K):
                values = []
                for left, right in zip(self.left[j], self.right[j], strict=True):
                    self.op.ops[k](left, right, self.output)
                    values.append(self.output.numpy()[:len(ix), :len(self.refs)].copy())
                groups.append(values)
            execution += clock()-tick
            (x, u), (y, v) = groups
            results.append((x+y, x+y-u-v, y, y-v))
        n, d, nt, dt = [np.concatenate(blocks) for blocks in zip(*results, strict=True)]
        return ((n, d), (nt, dt)), (packing, execution)


class FixedRadeon:
    """Reuse the earlier Radeon packing kernel and keep separate reference buffers."""
    def __init__(self, dev, g, h, tv, refs):
        self.dev, self.g, self.refs = dev, g, refs
        indexes = np.flatnonzero(tv).astype("i4")
        self.sites, self.n = len(h), len(indexes)
        self.widths = [((x+31)//32)*32 for x in (self.sites, self.n)]
        self.meta = dev.send("fixed_h", h), dev.send("fixed_tv", indexes)
        self.right = self.fill("fixed_ref", refs)
        call(dev.rt.hipDeviceSynchronize)

    def fill(self, key, indices):
        d = self.dev
        cells = len(indices)*sum(self.widths)
        buffers = [d.allocate(key+s, cells*4) for s in ("mask", "code", "weight")]
        args = [d.send(key+"calls", self.g[indices]), *self.meta, *buffers,
                *map(Int, (len(indices), self.sites, self.n, *self.widths))]
        array = (Ptr*len(args))(*(C.addressof(v) for v in args))
        call(d.rt.hipModuleLaunchKernel, d.kernel, (cells+255)//256, 1, 1, 256, 1, 1, 0,
             None, array, None)
        return buffers[:2]

    def compute(self, a):
        d = self.dev
        left = self.fill("fixed_query", a)
        m, n = len(a), len(self.refs)
        host = np.empty((2, 2, m, n), "f")
        result = d.allocate("fixed_result", host.nbytes)
        alpha, beta = C.c_float(1.), C.c_float(0.)
        for j, width in enumerate(self.widths):
            stride = j*self.widths[0]
            for i, (u, v) in enumerate(zip(left, self.right, strict=True)):
                dest = Ptr(result.value+4*m*n*(j*2+i))
                call(d.blas.hipblasSgemm, d.handle, 112, 111, n, m, width, ref(alpha),
                     Ptr(v.value+4*n*stride), width, Ptr(u.value+4*m*stride), width, ref(beta), dest, n)
        call(d.rt.hipMemcpy, pointer(host), result, Size(host.nbytes), 2)
        return tuple((x, x-y) for x, y in host)


def floats(rows, tv):
    mask = (rows != 3).astype("f")
    code = (rows.astype("f")-1)*mask
    return ((mask, code), (mask[:, tv], code[:, tv]))


def fixed_cpu(rows, tv, fixed):
    out = []
    for (a, x), (b, y) in zip(floats(rows, tv), fixed, strict=True):
        overlap = a @ b.T
        out.append((overlap, overlap-x @ y.T))
    return out


def run():
    threads()
    screen.write = lambda name, records: write(name, records, WORK)
    original, g, h, tv, eligible, refs = screen.data()
    require(g.flags.c_contiguous and len(refs) == 500, "reference layout")
    op, pack, dev = Neural(), native(), Radeon()
    perf, samples = [], []
    try:
        t = clock()
        mapped = Mapped(op, pack, g, tv, refs)
        mapped.prepare()
        npu_s = clock()-t
        t = clock()
        fixed = FixedRadeon(dev, g, h, tv, refs)
        gpu_s = clock()-t
        t = clock()
        saved = floats(g[refs], tv)
        cpu_s = clock()-t
        write("preparation", [dict(cpu_ms=1e3*cpu_s, gpu_ms=1e3*gpu_s, npu_ms=1e3*npu_s)], OUT)
        for size in (256, 1024):
            before = activity()
            for rep in range(7):
                start = rep*257
                a = eligible[start:start+size]
                require(len(a) == size, "query count")
                want = tuple((v[0], 2*screen.half_counts(v)) for v in
                             screen.reference(original, g, h, tv, a, refs))
                for pos, method in enumerate(METHODS[rep:]+METHODS[:rep]):
                    parts = (0., 0.)
                    t = clock()
                    if method == "cpu":
                        result = cpu(g, tv, a, refs)
                    elif method == "gpu":
                        result = gpu(dev, g, h, tv, a, refs)
                    elif method == "gpu_fixed":
                        result = fixed.compute(a)
                    elif method == "cpu_fixed":
                        result = fixed_cpu(g[a], tv, saved)
                    else:
                        result, parts = mapped.compute(a, refresh=method == "npu_refresh")
                    elapsed = clock()-t
                    errors = [v for r in check(want, result) for k, v in r.items() if k.endswith("errors")]
                    require(len(errors) == 6 and not any(errors), (method, rep, errors))
                    if rep:
                        perf.append(dict(queries=size, references=len(refs), trial=rep, first=start,
                                         position=pos, method=method, errors=sum(errors),
                                         elapsed_ms=round(1000*elapsed, 6),
                                         pack_ms=round(1000*parts[0], 6), device_ms=round(1000*parts[1], 6)))
            samples.append(dict(queries=size, **load(before)))
            print("Passed for", size, "queries")
            write("fixed", perf, OUT)
            write("fixed_activity", samples, OUT)
    finally:
        dev.close()


if __name__ == "__main__":
    run()
