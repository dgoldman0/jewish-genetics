#!/usr/bin/env bash
# Run after batch.sh has saved all five completed lane records.
set -euo pipefail
prior=$1
wide=$2
bcf=$3
pop=$4
echo 'Joint duplicate removal and counts' >work/step
date -u
/usr/bin/time -f "%e %M" -o work/count.time "$PY" -B combine.py "$prior" "$wide"
echo 'Scoring' >work/step
date -u
/usr/bin/time -f "%e %M" -o work/evaluate.time "$PY" -B evaluate.py "$prior" "$bcf" "$pop"
echo 'Replay' >work/step
date -u
/usr/bin/time -f "%e %M" -o work/replay.time "$PY" -B evaluate.py "$prior" "$bcf" "$pop" --out work/replay
for name in scores controls overlap additional additional_controls support background filters influence interpretation
do
    cmp "work/replay/$name.tsv" "outputs/$name.tsv"
done
"$PY" -B timing.py
echo 'Joint results reproduced' >work/step
date -u
