#!/usr/bin/env bash
# For a fresh isolated copy with the previous studies intact. No installs or system changes.
set -euo pipefail
cd "$(dirname "$0")"
: "${REPLAY_PYTHON:?Set REPLAY_PYTHON to the absolute path of the original Python 3.11 interpreter}"
: "${NPU_ENV:?Set NPU_ENV to the separate Python 3.13 virtual environment}"
if [[ ${1:-} != --check && ( -e outputs/reuse.tsv || -e outputs/compact.tsv || -e work/seed.log ) ]]; then
    echo "Use an isolated study directory with fresh work and output folders, retaining outputs/packages.tsv." >&2
    exit 2
fi
mkdir -p work outputs
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export TMPDIR="$PWD/work" XDG_CACHE_HOME="$PWD/work/.cache"
export RAYON_NUM_THREADS=2 CMAKE_BUILD_PARALLEL_LEVEL=2 LLVM_PARALLEL_COMPILE_JOBS=2
export NPU_PYTHON="$NPU_ENV/bin/python"
source "$NPU_ENV/bin/activate"
fastflow doctor >work/doctor.log
"$NPU_PYTHON" -B - <<'PY'
from shared_run import HERE, OUT, read, require
from importlib.metadata import version
rows = read(OUT/"packages.tsv")
pins = (HERE/"requirements.txt").read_text().splitlines()
require(len(rows) == 4, "expected SDK and three pinned dependencies")
for r, pin in zip(rows, pins, strict=True):
    name, v = r["package"], r["version"]
    require(version(name) == v and pin == name+"=="+v+" --hash=sha256:"+r["sha256"], name)
PY
"$REPLAY_PYTHON" -B -c 'import sys, numpy; print(sys.version.split()[0], numpy.__version__)'
if [[ ${1:-} == --check ]]; then exit 0; fi
if [[ $# != 0 ]]; then echo "Expected --check or no arguments." >&2; exit 2; fi

function timed_replay {
    local tag=$1
    shift
    nice -n 19 ionice -c 3 /usr/bin/time -v -o "work/$tag.time" "$REPLAY_PYTHON" -uB "$@" \
        >"work/$tag.log" 2>&1 || { tail -20 "work/$tag.log"; return 1; }
    tail -1 "work/$tag.log"
}

for stage in seed grow fresh warm; do timed_replay "$stage" reuse.py "$stage"; done
for stage in test bench; do nice -n 19 ionice -c 3 bash run_device.sh "$stage"; done
for stage in seed grow warm; do timed_replay "compact-$stage" compact.py "$stage"; done
nice -n 19 ionice -c 3 bash run_device.sh fixed
timed_replay repeat reuse.py fresh
timed_replay npu-audit full.py audit
timed_replay npu-timed full.py timed
timed_replay gpu_control gpu_control.py
"$REPLAY_PYTHON" -B collect.py
"$REPLAY_PYTHON" -B tabulate_results.py
"$REPLAY_PYTHON" -B verify.py
"$REPLAY_PYTHON" -B figure.py
"$REPLAY_PYTHON" -B figure.py --check
