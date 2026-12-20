#!/usr/bin/env bash
# Start or resume from the study directory. Keep each archive under one transfer process.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR="$PWD/work"
py=${PYTHON:-python3}
mkdir -p work
exec 9>work/acquire.lock
flock -n 9
for person in I14820 I14844
do
    prior=$WOMAN
    if [[ "$person" == I14844 ]]
    then
        prior=$INFANT
    fi
    if [[ ! -e "outputs/${person}_qc.tsv" || ! -e "work/${person}_18.npz" || -e "work/$person.bam" || -e "work/$person.bam.bai" ]]
    then
        nice -n 15 "$py" -Bu fetch.py "$person" >> "work/$person.log" 2>&1
    fi
    /usr/bin/time -f "%e seconds %M KiB" nice -n 15 "$py" -Bu extract.py "$person" "$prior" "$INFANT/map.npz" "$FULL_SNP"
done
