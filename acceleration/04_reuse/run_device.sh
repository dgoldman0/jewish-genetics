#!/usr/bin/env bash
# Run from the isolated study folder with the separate FastFlow environment active.
set -euo pipefail
export NPU_RUNTIME=hrx
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export RAYON_NUM_THREADS=2 CMAKE_BUILD_PARALLEL_LEVEL=2 LLVM_PARALLEL_COMPILE_JOBS=2
case "${1:-}" in
    test) name=integer ;;
    bench) name=screen_npu ;;
    fixed) name=reserved ;;
    *) echo "Specify test, bench or fixed" >&2; exit 2 ;;
esac
# Keep compiler helpers and driver support threads on two logical CPUs at most.
mkdir -p work outputs
/usr/bin/time -v -o "work/$name.time" taskset -c "${CPU_LIST:-14,15}" \
    python -uB "$name.py" >"work/$name.log" 2>&1 || { tail -24 "work/$name.log"; exit 1; }
tail -6 "work/$name.log"
