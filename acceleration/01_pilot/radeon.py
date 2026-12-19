"""A chromosome at a time, using the local HIP runtime compiler and hipBLAS."""
import ctypes as C
from pathlib import Path

import numpy as np

from common import HERE, require

Ptr, Int, Size = C.c_void_p, C.c_int, C.c_size_t
ref = C.byref


def call(fn, *args):
    status = fn(*args)
    if status:
        raise RuntimeError(f"{fn.__name__} failed with status {status}")


def pointer(a):
    require(a.flags.c_contiguous, "noncontiguous host matrix")
    return Ptr(a.ctypes.data)


def finish(overlap, signed, expected):
    mismatch = (overlap-signed)*np.float32(.5)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(expected > 0, mismatch/expected, np.nan)
    return overlap, expected, ratio, mismatch


class Radeon:
    """One reusable workspace. Input rows are uint8 calls in [0,3], with 3 missing."""

    def __init__(self, arch="gfx1151", root=Path("/opt/rocm/lib")):
        self.rt = C.CDLL(str(root/"libamdhip64.so"))
        rtc = C.CDLL(str(root/"libhiprtc.so"))
        self.blas = C.CDLL(str(root/"libhipblas.so"))
        self.module, self.kernel, self.handle = Ptr(), Ptr(), Ptr()
        self.bufs = {}
        call(self.rt.hipInit, 0)
        call(self.rt.hipSetDevice, 0)
        name = C.create_string_buffer(256)
        call(self.rt.hipDeviceGetName, name, len(name), 0)
        self.device = name.value.decode()
        call(self.blas.hipblasCreate, ref(self.handle))
        src = (HERE/"device.hip").read_bytes()
        prog = Ptr()
        call(rtc.hiprtcCreateProgram, ref(prog), src, b"device.hip", 0, None, None)
        try:
            flags = (C.c_char_p*2)(f"--gpu-architecture={arch}".encode(), b"-O3")
            rc = rtc.hiprtcCompileProgram(prog, len(flags), flags)
            size = Size()
            if rc:
                call(rtc.hiprtcGetProgramLogSize, prog, ref(size))
                msg = C.create_string_buffer(size.value)
                call(rtc.hiprtcGetProgramLog, prog, msg)
                raise RuntimeError(f"compilation status {rc}: {msg.value.decode()}")
            call(rtc.hiprtcGetCodeSize, prog, ref(size))
            program = C.create_string_buffer(size.value)
            call(rtc.hiprtcGetCode, prog, program)
            call(self.rt.hipModuleLoadData, ref(self.module), program)
        finally:
            call(rtc.hiprtcDestroyProgram, ref(prog))
        call(self.rt.hipModuleGetFunction, ref(self.kernel), self.module, b"pack")

    def allocate(self, key, nbytes):
        buf, cap = self.bufs.get(key, (Ptr(), 0))
        if nbytes > cap:
            if cap:
                call(self.rt.hipFree, buf)
                del self.bufs[key]
            buf = Ptr()
            call(self.rt.hipMalloc, ref(buf), Size(nbytes))
            self.bufs[key] = buf, nbytes
        return buf

    def send(self, key, a):
        buf = self.allocate(key, max(1, a.nbytes))
        if a.nbytes:
            call(self.rt.hipMemcpy, buf, pointer(a), Size(a.nbytes), 1)
        return buf

    def compute(self, g, h, tv, left, right, *, counts_only=False):
        a, b = len(left), len(right)
        rows, sites = a+b, len(h)
        require(g.dtype == np.uint8 and g.ndim == 2 and h.dtype == np.float32 and
                g.shape[1] == sites == len(tv) and min(a, b, sites) > 0 and
                tv.dtype == np.bool_, "matrix type or dimensions")
        host = np.ascontiguousarray(g[np.concatenate((left, right))])
        indexes = np.flatnonzero(tv).astype(np.int32)
        width, thin = [max(32, ((k+31)//32)*32) for k in (sites, len(indexes))]
        cells = rows*(width+thin)
        require(max(cells, 6*a*b) < 2**31, "submit a smaller batch")
        inp = [self.send("calls", host), self.send("h", h), self.send("tv", indexes)]
        mask, code, weighted = [self.allocate(k, cells*4) for k in ("mask", "code", "weight")]
        args = inp + [mask, code, weighted] + list(map(Int, (rows, sites, len(indexes), width, thin)))
        packed = (Ptr*len(args))(*(C.addressof(v) for v in args))
        call(self.rt.hipModuleLaunchKernel, self.kernel, (cells+255)//256, 1, 1, 256, 1, 1, 0,
             None, packed, None)
        products = [(mask, mask), (code, code)]
        if not counts_only:
            products.append((weighted, mask))
        host_result = np.empty((2, len(products), a, b), np.float32)
        result = self.allocate("results", host_result.nbytes)
        alpha, beta = C.c_float(1.), C.c_float(0.)
        for j, (offset, k) in enumerate(((0, width), (rows*width, thin))):
            # Column major: B transpose times A yields the row-major A times B transpose.
            for slot, (u, v) in enumerate(products):
                out = Ptr(result.value+4*a*b*(len(products)*j+slot))
                call(self.blas.hipblasSgemm, self.handle, 112, 111, b, a, k, ref(alpha),
                     Ptr(v.value+4*(offset+a*k)), k, Ptr(u.value+4*offset), k, ref(beta), out, b)
        call(self.rt.hipMemcpy, pointer(host_result), result, Size(host_result.nbytes), 2)
        if counts_only:
            return tuple((ov, None, None, (ov-signed)*np.float32(.5)) for ov, signed in host_result)
        return tuple(finish(*x) for x in host_result)

    def close(self):
        for buf, _ in self.bufs.values():
            call(self.rt.hipFree, buf)
        self.bufs.clear()
        call(self.rt.hipModuleUnload, self.module)
        call(self.blas.hipblasDestroy, self.handle)


if __name__ == "__main__":
    gpu = Radeon()
    g = np.array([[3, 3, 3], [0, 2, 1], [0, 0, 2]], dtype="u1")
    h = np.array([.25, .25, .5], "f")
    try:
        out = gpu.compute(g, h, np.array([True, False, True]), np.arange(3), np.arange(3))
        print(gpu.device, out)
        require(out[0][3][1, 2] == 1.5 and out[1][3][1, 2] == .5 and
                np.isnan(out[0][2][0]).all(), "device smoke test")
    finally:
        gpu.close()
