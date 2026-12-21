#!/usr/bin/env bash
# Workstation only. The public archive is transposed with one packed row per person.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
mkdir -p work
cd work
base=https://dataverse.harvard.edu/api/access/datafile
for info in 13994513:ind 13994514:snp; do
    kind=${info#*:}
    [[ -f public.$kind ]] || curl -fsSL --retry 2 --max-time 150 --max-filesize 78000000 "$base/${info%:*}" -o "public.$kind"
done
echo '19a434ac954bcd10dbb8dba1d1188a09  public.ind
50f66178fc81b8aa087cc4b135317e59  public.snp' | md5sum -c -
range() {
    local start=$1 size=$2 file=$3
    local end=$((start+size-1))
    curl -fsSL --retry 2 --max-time 55 --max-filesize "$size" --range "$start-$end" \
        --dump-header "$file.http" "$base/13994829" -o "$file"
    grep -iq "^content-range: bytes $start-$end/7117276654" "$file.http"
    test "$(stat -c%s "$file")" = "$size"
}
for copy in a b; do
    mkdir -p "$copy"
    range 0 48 "$copy/header"
    grep -aq '^TGENO   23089 1233013 5b63c3d2 5ccb0c38' "$copy/header"
    for k in I14853.AG I13865.AG I14904.AG; do
        i=$(awk -v id="$k" '$1==id && $2=="M" { print NR-1 }' public.ind)
        [[ $i =~ ^[0-9]+$ ]]
        range $((48+i*308254)) 308254 "$copy/$k"
    done
done
for k in header I14853.AG I13865.AG I14904.AG; do
    cmp "a/$k" "b/$k"
    sha256sum "a/$k"
done
if [[ ! -f new_positions.txt ]]; then
    curl -fsSL --max-time 90 --max-filesize 10000000 \
        https://raw.githubusercontent.com/genid/Yleaf/eaf7b30fd50ec015360f2e0d64b23be7e0929d2f/yleaf/data/hg19/new_positions.txt \
        -o new_positions.txt
fi
echo '1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0  new_positions.txt' | sha256sum -c -
for run in ERR9847107 ERR9837046; do
    curl -fsSL --retry 2 --max-time 30 \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,study_accession,submitted_bytes,submitted_md5,submitted_ftp" \
        -o "$run.tsv"
done
