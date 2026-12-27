#!/usr/bin/env bash
# Run inside the public GEEKOM project with the survey and reconstruction inputs staged.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run_study() {
    nice -n 15 ../../.venv_study3/bin/python -B -u "$@"
}
run_study prepare.py
run_study screen.py
run_study mutations.py
run_study lengths.py
run_study verify.py
