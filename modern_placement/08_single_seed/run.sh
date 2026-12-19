#!/bin/bash
# Run from this directory on GEEKOM. Keep each invocation below two numerical workers.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export OMP_THREAD_LIMIT=2 OMP_DYNAMIC=FALSE
mkdir -p outputs work
measure() {
    nice -n 19 ionice -c 3 "$STUDY_PYTHON" -uB "$@"
}
case "$1" in
    prepare)
        measure measurements.py modern
        measure measurements.py history
        measure scan.py pilot
        ;;
    scan)
        measure scan.py all
        ;;
    index)
        measure routes.py
        measure build.py
        ;;
    test)
        codes=(B0010 B0400 A0000 A1356 B0194 A0008)
        measure focal.py "${codes[@]}"
        for code in "${codes[@]}"; do
            measure seed.py "$code" --out "$code"
        done
        measure seed.py B0010 --out measured --rescan
        for file in work/queries/B0010/*.tsv; do
            cmp "$file" "work/queries/measured/$(basename "$file")"
        done
        for policy in fixed combined closed; do
            measure seed.py B0010 --policy "$policy" --out "$policy"
        done
        measure survey.py
        ;;
    trace)
        # Follow-up illustration selected after inspecting the network overlaps.
        for code in B0124 B0417; do
            measure seed.py "$code" --out "trace_$code" --rescan
            measure seed.py "$code" --out "indexed_$code"
            for file in "work/queries/trace_$code/"*.tsv; do
                cmp "$file" "work/queries/indexed_$code/$(basename "$file")"
            done
        done
        measure synthesis.py
        ;;
    *) exit 2 ;;
esac
