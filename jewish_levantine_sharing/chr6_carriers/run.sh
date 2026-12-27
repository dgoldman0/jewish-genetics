#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
study_python() {
    nice -n 15 ../../.venv_study3/bin/python -B -u "$@"
}
study_python historical.py
study_python audit.py
study_python extensions.py
study_python followup.py
study_python sensitivity.py "$@"
# Retrieve compact tables and finish with local source checks and verification.
