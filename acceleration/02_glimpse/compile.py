"""Compile the two kernels for the Radeon 8060S with the installed HIP runtime."""
import ctypes as c
from pathlib import Path

here = Path(__file__).resolve().parent
rtc = c.CDLL("/opt/rocm/lib/libhiprtc.so")
p = c.c_void_p()
ref = c.byref


def check(rc):
    if rc:
        raise RuntimeError(f"HIP runtime compiler error {rc}")


src = (here/"blocks.hip").read_bytes()
check(rtc.hiprtcCreateProgram(ref(p), src, b"blocks.hip", 0, None, None))
try:
    opts = (c.c_char_p*3)(b"--gpu-architecture=gfx1151", b"-O3", b"-ffp-contract=off")
    status = rtc.hiprtcCompileProgram(p, len(opts), opts)
    n = c.c_size_t()
    if status:
        check(rtc.hiprtcGetProgramLogSize(p, ref(n)))
        msg = c.create_string_buffer(n.value)
        check(rtc.hiprtcGetProgramLog(p, msg))
        raise RuntimeError(msg.value.decode())
    check(rtc.hiprtcGetCodeSize(p, ref(n)))
    data = c.create_string_buffer(n.value)
    check(rtc.hiprtcGetCode(p, data))
    (here/"work/blocks.hsaco").write_bytes(data.raw)
finally:
    check(rtc.hiprtcDestroyProgram(ref(p)))
