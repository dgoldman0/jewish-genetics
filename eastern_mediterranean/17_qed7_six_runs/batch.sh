#!/usr/bin/env bash
# The supervisor saves batch.rc outside the job so interrupted runs keep checkpoints.
set -euo pipefail
exec 9>work/lanes.lock
flock -n 9
for run in ERR3210471 ERR3210483 ERR3210489 ERR3210495 ERR3210501
do
    lane=work/$run
    mkdir -p "$lane"
    if test -s "$lane/complete.tsv"; then
        "$PY" -B lane.py "$run" verify
        continue
    fi
    echo "$run download" >work/step
    date -u
    /usr/bin/time -f "%e %M" -o "$lane/fetch.time" "$PY" -B fetch.py "$run" > "$lane/fetch.log" 2>&1
    echo "$run alignment" >work/step
    date -u
    "$PY" -B lane.py "$run" process > "$lane/process.log" 2>&1
    tail -2 "$lane/process.log"
done
echo 'Five alignments complete' >work/step
date -u
