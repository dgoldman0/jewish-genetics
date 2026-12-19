#!/bin/bash
# Run from this directory on the workstation in an isolated repository copy.
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p work outputs
run() {
    local name=$1 db=$2
    shift 2
    echo "Beginning $name"
    test ! -e "work/$name"
    /usr/bin/time -f "$name\t%e\t%M\t%x" -o "work/$name.time" \
        nice -n 19 ionice -c 3 "$REPLAY_PYTHON" -uB discover.py --db "$db" --out "$name" "$@" \
        >"work/$name.log" 2>&1 || { tail -18 "work/$name.log"; exit 1; }
    tail -1 "work/$name.log"
}
a=I14898.AG
b=I14901.AG
case "$1" in
    base)
        run seed incremental --build cpu seed
        run grow incremental replay
        run warm incremental replay
        ;;
    add)
        run first incremental search --policy fixed --roots "$a"
        run second incremental search --policy fixed --roots "$b"
        run both incremental search --policy fixed --roots "$a" "$b"
        run reversed incremental search --policy fixed --roots "$b" "$a"
        run after incremental replay
        ;;
    control)
        run fresh control --build cpu replay
        run batch control search --policy fixed --roots "$a" "$b"
        ;;
    cpu|npu|radeon)
        run "$1" "$1" --build "$1" search --policy fixed --roots "$a" "$b"
        run "$1"_replay "$1" replay
        ;;
    routes)
        run fixed incremental search --policy fixed --roots all
        run expand incremental search --roots all
        run closed incremental search --roots all --checks none
        run mixed incremental search --roots ROQ4 "$a" "$b" --targets \
            $(awk -F '\t' '$4=="medieval" {print $1}' ../06_replay/outputs/people.tsv) "$a" "$b"
        run subset incremental search --roots ROQ4 --targets I13862.AG I14738.AG "$a" "$b"
        ;;
    *) exit 2 ;;
esac
