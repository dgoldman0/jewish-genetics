#!/usr/bin/env bash
# Public normalized alignments, PRJEB53475 (NCBI SRA XML, 2027-01-02 UTC).
set -euo pipefail
mkdir -p "$1"
cd "$1"
while read -r id run bytes md5 chroms; do
    if [[ ! -e $run.sra ]]; then
        aria2c --allow-overwrite=false --auto-file-renaming=false --file-allocation=none \
            -x 4 -s 4 -k 10M --max-tries=15 --retry-wait=10 --continue=true \
            --console-log-level=warn --summary-interval=120 -o "$run.part" \
            "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
        test ! -e "$run.part.aria2"
        test "$(stat -c %s "$run.part")" = "$bytes"
        echo "$md5  $run.part" | md5sum -c -
        mv "$run.part" "$run.sra"
    fi
    echo "$md5  $run.sra" | md5sum -c -
    test "$(stat -c %s "$run.sra")" = "$bytes"
    sha256sum "$run.sra"
    for c in ${chroms//,/ }; do
        name="$id.$c.bam"
        if [[ ! -f $name.bai ]]; then
            sam-dump --header --aligned-region "$c:1-250000000" "./$run.sra" |
                samtools view -bh - | samtools sort -o "$name" -
            test "$(samtools view -c "$name")" -gt 0
            samtools index "$name"
        fi
    done
done <<'RUNS'
I13867 ERR9842892 157045165 1ad9fcea8563756a5c2139e3e38f9955 22
I13870 ERR9842991 40137515 1f7ffbb48217397f0d8792169fd06f9f 22
I13868 ERR9842893 68518459 5c522d42e367200ad0b07950e905ac6b 2,5
I14903 ERR9847115 54359769 5fbdd7324e7eedf0fdb3cce2d0b73234 2,5
RUNS
