#!/usr/bin/env bash
# Recompute the four observed fits and a fresh series or one draw per history.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
run="${1:?supply a fresh work directory name}"
mode="${2:-replay}"
[[ "$run" =~ ^[a-zA-Z0-9_-]+$ && ( "$mode" = replay || "$mode" = series ) ]]
mkdir -p work
mkdir "work/$run"
bash run.sh prepare.py "$run/prep"
bash run.sh fit.py "$run/prep" "$run/fit"
bash run.sh predict.py "$run/prep" "$run/fit" "$run/predict"
bash run.sh controls.py "$run/prep" "$run/controls"
bash run.sh sensitivity.py "$run/prep" "$run/fit" "$run/extra"
bash run.sh simulate.py "$run/prep" "$run/sim" "$mode"
for file in "work/$run"/*/*.tsv; do
    name=$(basename "$file")
    if [[ "$name" = trials.tsv && "$mode" = replay ]]; then
        awk -F '\t' 'NR==1 || $2==0' outputs/trials.tsv | cmp - "$file"
    else
        cmp "outputs/$name" "$file"
    fi
    echo "Verified $name"
done
