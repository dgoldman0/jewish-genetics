#!/usr/bin/env bash
# Run in the study directory with CACHE, PY and PATH set as in REPRODUCTION.md.
set -euo pipefail
export LC_ALL=C
ref="$CACHE/shared_public/refs/hs37d5/hs37d5.fa"
mode="$1"
cd work
cram="24765_2%239.cram"
ar="./local/usr/bin/AdapterRemoval"
measure() {
    local log=$1
    shift
    /usr/bin/time -f '%e %M' -o "$log.time" "$@"
}
case "$mode" in
  merge)
    test -s ../outputs/ERR3210477_verified.tsv
    test ! -e merged.fq
    samtools view -H --no-PG "$cram" > source.sam
    samtools fastq -@ 2 -n -0 /dev/null -s /dev/null "$cram" \
      | "$ar" --file1 /dev/stdin --interleaved-input --basename lane --threads 1 --seed 3147 \
        --collapse --minalignmentlength 15 --mm 0.1 --minlength 30 --qualitymax 93 \
        --output1 /dev/null --output2 /dev/null --singleton /dev/null --discarded /dev/null \
        --outputcollapsed merged.tmp --outputcollapsedtruncated truncated.tmp
    cat truncated.tmp >> merged.tmp
    awk 'END{if (NR < 400000 || NR%4) exit 1; print NR/4}' merged.tmp > fragments.count
    mv merged.tmp merged.fq
    head -n 400000 merged.fq > prefix.fq
    wc -c merged.fq
    cat fragments.count
    ;;
  pilot|align)
    if [ "$mode" = pilot ]; then
      fq=prefix.fq
    else
      fq=merged.fq
      test -s pilot.count
    fi
    test ! -e "$mode.bam"
    measure "$mode.aln" bwa aln -l 1024 -n 0.04 -o 2 -t 12 "$ref" "$fq" > "$mode.sai"
    measure "$mode.samse" bwa samse -r '@RG\tID:ERR3210477\tSM:QED-7\tLB:NT1254809F' "$ref" "$mode.sai" "$fq" \
      | samtools view -u -q 30 -F 2820 -e 'rname == "3"' - \
      | samtools sort -m 256M -O bam -o "$mode.sorted.bam" -
    samtools markdup -s -r "$mode.sorted.bam" "$mode.partial.bam"
    samtools quickcheck "$mode.partial.bam"
    samtools index "$mode.partial.bam"
    samtools view -c "$mode.partial.bam" 3 > "$mode.count"
    test "$(cat "$mode.count")" -gt 0
    mv "$mode.partial.bam" "$mode.bam"
    mv "$mode.partial.bam.bai" "$mode.bam.bai"
    wc -c "$mode.sai" "$mode.sorted.bam" "$mode.bam"
    cat "$mode.aln.time" "$mode.samse.time" "$mode.count"
    ;;
  *) exit 2 ;;
esac
