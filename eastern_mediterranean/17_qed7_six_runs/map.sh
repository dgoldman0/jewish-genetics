#!/usr/bin/env bash
# Each approved file fits individually. Keep all read groups until joint duplicate removal.
set -euo pipefail
export LC_ALL=C
step=$1
run=$2
cram=$3
ref="$CACHE/shared_public/refs/hs37d5/hs37d5.fa"
case "$step" in
  merge)
    samtools fastq -@ 2 -n -0 /dev/null -s /dev/null "$cram" \
      | ../../../16_qed7_reads/work/local/usr/bin/AdapterRemoval \
        --file1 /dev/stdin --interleaved-input --basename lane --threads 1 --seed 3147 \
        --collapse --minalignmentlength 15 --mm 0.1 --minlength 30 --qualitymax 93 \
        --output1 /dev/null --output2 /dev/null --singleton /dev/null --discarded /dev/null \
        --outputcollapsed merged.tmp --outputcollapsedtruncated truncated.tmp
    cat truncated.tmp >> merged.tmp
    awk 'END{if (NR < 400000 || NR%4) exit 1; print NR/4}' merged.tmp > merged.count
    mv merged.tmp merged.fq
    ;;
  aln)
    bwa aln -l 1024 -n 0.04 -o 2 -t 12 "$ref" merged.fq > mapped.partial
    test -s mapped.partial
    mv mapped.partial mapped.sai
    ;;
  samse)
    bwa samse -r "@RG\\tID:$run\\tSM:QED-7\\tLB:NT1254809F" "$ref" mapped.sai merged.fq \
      | samtools view -u -q 30 -F 2820 -e 'rname == "3"' - \
      | samtools sort -m 256M -O bam -o sorted.partial.bam -
    samtools quickcheck sorted.partial.bam
    mv sorted.partial.bam sorted.bam
    ;;
  *) exit 2 ;;
esac
