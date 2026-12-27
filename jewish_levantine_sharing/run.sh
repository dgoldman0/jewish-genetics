#!/usr/bin/env bash
# Run from a fresh study directory on the compute host after staging public inputs.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py="$HOME/jewish-genetics/.venv_study3/bin/python"
test -f outputs/samples.tsv
test -f work/source/sources.tsv
test ! -e work/backward
run_study_step() {
    printf '%s  %s\n' "$(date -u +%FT%TZ)" "$*"
    nice -n 15 "$py" -B -u "$@"
}
run_study_step prepare.py
run_study_step intervals.py
run_study_step cores.py
run_study_step backward.py build pilot
run_study_step search.py nominate scan
run_study_step pairs.py
run_study_step diagnostics.py
run_study_step holdout.py
run_study_step copies.py
run_study_step routes.py
run_study_step account.py
date -u +%FT%TZ
