#!/usr/bin/env bash
# On the compute host, after the parent public study has prepared its inputs.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in panel blind compare reconstruct checks
do
    nice -n 15 ../../.venv_study3/bin/python -B -u "$script.py"
done
