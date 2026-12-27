#!/usr/bin/env bash
# Run in the staged public project on GEEKOM with the original evidence in place.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python_study() {
    nice -n 15 ../../.venv_study3/bin/python -B -u "$@"
}
python_study reference.py
python_study copies_at_edge.py
python_study flanks.py
python_study obtain.py
python_study observations.py
python_study perturb.py
python_study read_checks.py
python_study models.py
python_study archive.py
python_study verify.py
python_study archive.py --release
