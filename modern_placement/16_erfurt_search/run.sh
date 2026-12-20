#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec nice -n 19 ionice -c 3 "$PYTHON" -B -u run.py "$@"
