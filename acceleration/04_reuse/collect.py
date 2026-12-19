"""Build a compact computational record from completed runs in the isolated copy."""
import os
from pathlib import Path
import subprocess

from shared_run import HERE, PILOT, OUT, REPLAY, ROOT, WORK, read, write, digest, require, source

STEPS = ("seed", "grow", "fresh", "warm", "integer", "screen_npu", "compact-seed", "compact-grow",
         "compact-warm", "reserved", "repeat", "npu-audit", "npu-timed", "gpu_control")


def resources():
    for step in STEPS:
        lines = (WORK/(step+".time")).read_text().splitlines()

        def get(prefix):
            token, = [line.split(": ")[-1] for line in lines if line.strip().startswith(prefix)]
            return token.strip()

        wall = 0.
        for v in get("Elapsed (wall clock)").split(":"):
            wall = 60*wall+float(v)
        require(get("Exit status") == "0" and wall > 0, step)
        yield dict(step=step, wall_s=round(wall, 2), user_s=get("User time"), system_s=get("System time"),
                   peak_kib=get("Maximum resident set size"), exit_status=0)


def installed():
    root = Path(os.environ["NPU_PYTHON"]).parent.parent/"lib/python3.13/site-packages"
    for name in ("iron/operators/gemm.py", "aie/iron/kernels/linalg.py",
                 "fastflow_sdk_compiler/include/aie_kernels/linalg/mm_aie2p.h",
                 "fastflow_sdk_runtime/lib/libhrx.so.0"):
        yield source(root/name, "AMD FastFlow SDK 0.1.0", "runtime", name)
    for name in ("libamdhip64.so", "libhiprtc.so", "libhipblas.so"):
        yield source(Path("/opt/rocm/lib")/name, "AMD ROCm", "runtime", name)
    version = subprocess.check_output(["g++", "-dumpfullversion"], text=True).strip()
    yield source(WORK/"packing.so", "GCC "+version+" reference packing", "generated", "packing.so")


def manifest():
    rows = {}
    for r in read(REPLAY/"outputs/inputs.tsv"):
        rows[r["source"]] = dict(origin=r["location"], source=r["source"], accession=r["accession"],
                                 bytes=r["size_bytes"], sha256=r["sha256"])
    for path in [*REPLAY.glob("*.py"), *(REPLAY/"outputs").glob("*.tsv")]:
        r = source(path, "Frozen medieval replay at 37ec2e9", "repo")
        rows[r["source"]] = r
    for p in [PILOT/name for name in ("common.py", "screen.py", "radeon.py", "device.hip", "end_to_end.py")]:
        r = source(p, "Chromosome 22 pilot at 3171043", "repo")
        rows[r["source"]] = r
    for r in read(WORK/"screen_inputs.tsv"):
        require(rows[r["source"]]["sha256"] == r["sha256"], r["source"])
    for p in [*HERE.glob("*.py"), HERE/"pack.cpp", HERE/"run_device.sh"]:
        if p.name in ("verify.py", "figure.py", "test_reuse.py", "summary.py"):
            continue
        r = source(p, "Fixed-panel cache and XDNA2 study", "repo")
        rows[r["source"]] = r
    for r in installed():
        rows[r["source"]] = r
    for r in read(OUT/"packages.tsv"):
        item = dict(origin="wheel", source=r["file"], accession="PyPI "+r["package"]+" "+r["version"],
                    bytes=r["bytes"], sha256=r["sha256"])
        rows[item["source"]] = item
    for key in sorted(rows):
        r = rows[key]
        if r["origin"] == "repo":
            require(digest(ROOT/key) == r["sha256"], key)
        yield r


if __name__ == "__main__":
    write("resources", resources(), OUT)
    write("inputs", manifest(), OUT)
    print("Collected all completed commands and public inputs")
