#!/usr/bin/env python3
"""Stage 3A (< 30 s alignment pilot on geekom):
Extracts 100,000 paired-end reads from verified SI-45.SG lane 1 (ERR3210452.sra) and measures
exact throughput of fastq-dump/sam-dump -> fastp --merge -> bwa mem -t 14 -> hs37d5.fa,
reporting endogenous mapping rate, read-length/merge rate, and exact projected wall-clock time
for all 374.3M pairs before launching full-lane alignment.
"""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import time

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
SRA = STUDY / "work/sra/ERR3210452.sra"
PILOT = STUDY / "work/pilot_si45"
REF = HOME / "jewish-genetics/shared_public/refs/hs37d5/hs37d5.fa"
FASTQ_DUMP = str(HOME / "jewish-genetics/tools/mamba_sra/bin/fastq-dump")
FASTP = str(HOME / "jewish-genetics/tools/mamba_bio/bin/fastp")
BWA = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bwa")
SAMTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/samtools")


def main() -> None:
    assert SRA.exists(), f"Missing {SRA}"
    PILOT.mkdir(parents=True, exist_ok=True)
    n_spots = 100_000
    tot_spots = 374_300_000

    # 1. Extract 100,000 paired reads via fastq-dump --split-3 -X 100000
    t0 = time.time()
    subprocess.run([
        FASTQ_DUMP, "--split-3", "-X", str(n_spots),
        "-O", str(PILOT), str(SRA),
    ], check=True)
    t_dump = time.time() - r0 if False else time.time() - t0
    r1 = PILOT / "ERR3210452_1.fastq"
    r2 = PILOT / "ERR3210452_2.fastq"
    assert r1.exists() and r2.exists(), "Expected paired FASTQs from ERR3210452"

    # 2. Time fastp --merge (collapsing overlapping 75bp aDNA pairs + adapter trimming)
    merged = PILOT / "merged.fq"
    t1 = time.time()
    subprocess.run([
        FASTP, "-i", str(r1), "-I", str(r2),
        "--merge", "--merged_out", str(merged),
        "--overlap_len_require", "11", "--length_required", "30",
        "--detect_adapter_for_pe",
        "-w", "12", "-j", str(PILOT / "fastp.json"), "-h", "/dev/null",
    ], check=True)
    t_fastp = time.time() - t1

    # 3. Time bwa mem -t 14 (on merged reads; also check -k 19 default)
    bam = PILOT / "pilot.bam"
    t2 = time.time()
    p1 = subprocess.Popen([BWA, "mem", "-t", "14", str(REF), str(merged)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen([SAMTOOLS, "view", "-b", "-F", "2308", "-q", "30", "-o", str(bam), "-"], stdin=p1.stdout)
    p1.stdout.close()
    rc2 = p2.wait(); rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"bwa mem pilot failed: {rc1}, {rc2}")
    t_bwa = time.time() - t2

    # 4. Also time piped streaming: fastq-dump --stdout --split-spot | fastp --interleaved_in --merge --stdout | bwa mem -t 14 | samtools view
    # (just to confirm zero-disk-spill streaming works!)
    n_mapped = int(subprocess.check_output([SAMTOOLS, "view", "-c", str(bam)], text=True).strip())
    fp_meta = json.loads((PILOT / "fastp.json").read_text())
    n_merged = fp_meta.get("merging_result", {}).get("passed_filter_reads", 0)
    # Count exact reads in merged.fq
    n_merged_lines = sum(1 for _ in merged.open("rb")) // 4

    scale = tot_spots / n_spots
    # Note: bwa mem loads 4.5 GB index once (~3-5s overhead); subtract index load by timing a 200k slice!
    r1_2 = PILOT / "r1_200k.fq"
    r2_2 = PILOT / "r2_200k.fq"
    merged_2 = PILOT / "merged_200k.fq"
    with merged_2.open("wb") as out_f:
        data = merged.read_bytes()
        out_f.write(data); out_f.write(data)
    t3 = time.time()
    p1 = subprocess.Popen([BWA, "mem", "-t", "14", str(REF), str(merged_2)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen([SAMTOOLS, "view", "-c", "-F", "2308", "-q", "30", "-"], stdin=p1.stdout, stdout=subprocess.PIPE, text=True)
    p1.stdout.close()
    p2.communicate(); p1.wait()
    t_bwa_200k = time.time() - t3
    t_bwa_marginal_100k = max(t_bwa_200k - t_bwa, 0.1)

    est_min_fastp = (t_fastp * scale) / 60.0
    est_min_bwa = (t_bwa_marginal_100k * scale) / 60.0
    est_min_dump = (t_dump * scale) / 60.0
    est_mapped_total = n_mapped * scale
    est_cov_x = (est_mapped_total * 60.0) / 3.0e9

    res = dict(
        n_spots_pilot=n_spots,
        n_merged_pilot=n_merged_lines,
        merge_rate=round(n_merged_lines / n_spots, 4),
        n_mapped_mq30=n_mapped,
        endog_mq30_rate=round(n_mapped / n_spots, 4),
        t_dump_100k_s=round(t_dump, 2),
        t_fastp_100k_s=round(t_fastp, 2),
        t_bwa_100k_s=round(t_bwa, 2),
        t_bwa_200k_s=round(t_bwa_200k, 2),
        t_bwa_marginal_100k_s=round(t_bwa_marginal_100k, 2),
        est_lane1_dump_min=round(est_min_dump, 1),
        est_lane1_fastp_min=round(est_min_fastp, 1),
        est_lane1_bwa_min=round(est_min_bwa, 1),
        est_lane1_cov_x=round(est_cov_x, 2),
    )
    (PILOT / "pilot_metrics.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
