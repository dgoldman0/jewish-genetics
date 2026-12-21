#!/usr/bin/env bash
set -euo pipefail
umask 077
ulimit -c 0
cd "$(dirname "$0")"
mkdir -p work/tmp
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
exec /usr/bin/time -f '%e seconds, %M KiB max RSS' nice -n 19 ionice -c 3 \
  "$HOME/jewish-genetics/.venv_study3/bin/python" -B -u "$@"
