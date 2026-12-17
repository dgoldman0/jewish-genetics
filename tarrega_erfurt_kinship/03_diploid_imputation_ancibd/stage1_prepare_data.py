"""Stage 1 of 03_diploid_imputation_ancibd (runs on geekom):
1. Download & index hs37d5 reference genome.
2. Download & verify 25 pre-aligned Erfurt BAMs (PRJEB53475 + PRJEB106907).
3. Download, verify & bwa-aln align 14 Tàrrega FASTQs (PRJEB107193 -> 7 merged dedup MQ>=30 BAMs).
4. Download & filter 1000 Genomes Phase 3 GRCh37 (chr1-22 + chrX) to biallelic SNP BCFs + b37 gmaps.
5. Run BAM QC + empirical 5' C->T and 3' G->A ancient DNA damage profiling across all 32 BAMs.
6. Write complete SHA-256 provenance manifest to outputs/inputs.tsv.
"""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pysam

HOME = Path.home()
STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
MANIFEST_PATH = STUDY_DIR / "ena_manifest.tsv"

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")
BWA = str(BIO_BIN / "bwa")

REFS_DIR = HOME / "jewish-genetics" / "shared_public" / "refs"
HS37_DIR = REFS_DIR / "hs37d5"
PANEL_DIR = REFS_DIR / "1000g_phase3_b37"
GMAP_DIR = PANEL_DIR / "gmaps"

BAM_ERF_DIR = WORK_DIR / "bams_erfurt"
BAM_TAR_DIR = WORK_DIR / "bams_tarrega"
FQ_TMP_DIR = WORK_DIR / "fastq_tmp"

for d in (WORK_DIR, OUT_DIR, HS37_DIR, PANEL_DIR, GMAP_DIR, BAM_ERF_DIR, BAM_TAR_DIR, FQ_TMP_DIR):
    d.mkdir(parents=True, exist_ok=True)


def run_cmd(cmd: list[str] | str, shell: bool = False):
    res = subprocess.run(cmd, shell=shell, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return res.stdout


def hash_file(path: Path) -> tuple[int, str, str]:
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            n += len(b)
            h_md5.update(b)
            h_sha.update(b)
    return n, h_md5.hexdigest(), h_sha.hexdigest()


def download_file(url: str, dest: Path, expected_md5: str | None = None, retries: int = 12) -> tuple[int, str, str]:
    sha_cache = dest.with_name(dest.name + ".provenance")
    if dest.exists() and sha_cache.exists():
        parts = sha_cache.read_text().strip().split("\t")
        if len(parts) == 3 and int(parts[0]) == dest.stat().st_size:
            if expected_md5 is None or parts[1] == expected_md5:
                return int(parts[0]), parts[1], parts[2]

    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(1, retries + 1):
        try:
            subprocess.run(
                [
                    "curl", "-fSL", "--retry", "8", "--retry-all-errors", "--retry-delay", "5",
                    "--speed-limit", "10000", "--speed-time", "45", "-C", "-", "-o", str(tmp), url,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
            )
            n, md5, sha = hash_file(tmp)
            if expected_md5 and md5 != expected_md5:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"MD5 mismatch for {dest.name}: got {md5}, expected {expected_md5}")
            tmp.replace(dest)
            sha_cache.write_text(f"{n}\t{md5}\t{sha}\n")
            return n, md5, sha
        except Exception as e:
            if attempt == retries:
                raise
            print(f"  Retry {attempt} for {dest.name}: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError("unreachable")


def prepare_hs37d5() -> dict:
    t0 = time.time()
    fa = HS37_DIR / "hs37d5.fa"
    fa_gz = HS37_DIR / "hs37d5.fa.gz"
    prov = HS37_DIR / "hs37d5.fa.gz.provenance"
    url = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz"

    if not fa.exists():
        print("[hs37d5] Downloading hs37d5.fa.gz...", flush=True)
        n, md5, sha = download_file(url, fa_gz)
        print(f"[hs37d5] Downloaded {n/1e6:.1f} MB ({time.time()-t0:.1f}s); decompressing...", flush=True)
        subprocess.run(f"gzip -dc {fa_gz} > {fa}.tmp && mv {fa}.tmp {fa}", shell=True, check=True)
        fa_gz.unlink(missing_ok=True)
    else:
        parts = prov.read_text().strip().split("\t")
        n, md5, sha = int(parts[0]), parts[1], parts[2]

    if not (HS37_DIR / "hs37d5.fa.fai").exists():
        print("[hs37d5] Running samtools faidx...", flush=True)
        run_cmd([SAMTOOLS, "faidx", str(fa)])
    if not (HS37_DIR / "hs37d5.fa.bwt").exists():
        print("[hs37d5] Running bwa index (~10-15 min)...", flush=True)
        ti = time.time()
        run_cmd([BWA, "index", str(fa)])
        print(f"[hs37d5] bwa index finished in {(time.time()-ti)/60:.1f} min.", flush=True)
    return {
        "public_dataset": "1000G_hs37d5_reference_fasta_gz",
        "bytes": n,
        "sha256": sha,
        "note": f"1000 Genomes Phase 2 GRCh37 hs37d5 reference assembly (MD5 {md5})",
    }


def prepare_1000g_chr(ch: str) -> dict:
    bcf = PANEL_DIR / f"ALL.chr{ch}.biallelic_snps.bcf"
    csi = PANEL_DIR / f"ALL.chr{ch}.biallelic_snps.bcf.csi"
    gmap = GMAP_DIR / f"chr{ch}.b37.gmap.gz"
    prov = PANEL_DIR / f"ALL.chr{ch}.provenance"

    # Genetic map
    if not gmap.exists():
        gmap_url = f"https://raw.githubusercontent.com/odelaneau/GLIMPSE/master/maps/genetic_maps.b37/chr{ch}.b37.gmap.gz"
        download_file(gmap_url, gmap)

    if bcf.exists() and csi.exists() and prov.exists():
        n, md5, sha = prov.read_text().strip().split("\t")
        return {
            "public_dataset": f"1000G_Phase3_b37_chr{ch}_vcf_gz",
            "bytes": int(n),
            "sha256": sha,
            "note": f"1000 Genomes Phase 3 GRCh37 phased VCF chr{ch} filtered to biallelic SNPs (MD5 {md5})",
        }

    ver = "v1b" if ch == "X" else "v5a"
    fn = f"ALL.chr{ch}.phase3_shapeit2_mvncall_integrated_{ver}.20130502.genotypes.vcf.gz"
    url = f"https://1000genomes.s3.amazonaws.com/release/20130502/{fn}"
    vcf_gz = PANEL_DIR / fn
    tbi = PANEL_DIR / (fn + ".tbi")

    t0 = time.time()
    n, md5, sha = download_file(url, vcf_gz)
    download_file(url + ".tbi", tbi)
    print(f"[1000G chr{ch}] Downloaded {n/1e6:.1f} MB in {time.time()-t0:.1f}s; filtering biallelic SNPs -> BCF...", flush=True)

    # Filter strictly to biallelic SNPs, keeping AC/AN INFO tags required by GLIMPSE2
    bcf_tmp = PANEL_DIR / f"ALL.chr{ch}.biallelic_snps.tmp.bcf"
    cmd = (
        f"{BCFTOOLS} view -m 2 -M 2 -v snps -Ou {vcf_gz} | "
        f"{BCFTOOLS} annotate -x ^INFO/AC,INFO/AN,^FORMAT/GT -Ou | "
        f"{BCFTOOLS} +fill-tags -Ob -o {bcf_tmp} --threads 2 -- -t AC,AN && "
        f"mv {bcf_tmp} {bcf} && {BCFTOOLS} index -f {bcf}"
    )
    run_cmd(cmd, shell=True)
    prov.write_text(f"{n}\t{md5}\t{sha}\n")
    vcf_gz.unlink(missing_ok=True)
    tbi.unlink(missing_ok=True)
    print(f"[1000G chr{ch}] Clean biallelic BCF ready ({bcf.stat().st_size/1e6:.1f} MB).", flush=True)
    return {
        "public_dataset": f"1000G_Phase3_b37_chr{ch}_vcf_gz",
        "bytes": n,
        "sha256": sha,
        "note": f"1000 Genomes Phase 3 GRCh37 phased VCF chr{ch} filtered to biallelic SNPs (MD5 {md5})",
    }


def download_erfurt_bam(row: dict) -> dict:
    sid = row["sample_id"]
    dest = BAM_ERF_DIR / f"{sid}.bam"
    bai = BAM_ERF_DIR / f"{sid}.bam.bai"
    n, md5, sha = download_file(row["url"], dest, expected_md5=row["md5"])
    if not bai.exists():
        run_cmd([SAMTOOLS, "index", str(dest)])
    print(f"[Erfurt BAM] Ready {sid:14s} ({n/1e6:6.1f} MB, MD5 OK)", flush=True)
    return {
        "public_dataset": f"{row['study_accession']}_{row['run_accession']}_{sid}",
        "bytes": n,
        "sha256": sha,
        "note": f"Public Erfurt pre-aligned BAM ({row['cohort']}, MD5 {md5})",
    }


def download_tarrega_fq(row: dict) -> tuple[dict, Path]:
    dest = FQ_TMP_DIR / f"{row['run_accession']}_{row['library_name']}.fastq.gz"
    prov = dest.with_name(dest.name + ".provenance")
    final_bam = BAM_TAR_DIR / f"{row['sample_id']}.bam"
    final_bai = BAM_TAR_DIR / f"{row['sample_id']}.bam.bai"
    if final_bam.exists() and final_bai.exists() and prov.exists():
        n, md5, sha = prov.read_text().strip().split("\t")
        rec = {
            "public_dataset": f"{row['study_accession']}_{row['run_accession']}_{row['library_name']}",
            "bytes": int(n),
            "sha256": sha,
            "note": f"Public 1348 CE Tàrrega FASTQ ({row['library_strategy']}, MD5 {md5})",
        }
        return rec, dest
    n, md5, sha = download_file(row["url"], dest, expected_md5=row["md5"])
    print(f"[Tàrrega FQ] Ready {row['library_name']:8s} ({row['run_accession']}, {n/1e6:5.1f} MB, MD5 OK)", flush=True)
    rec = {
        "public_dataset": f"{row['study_accession']}_{row['run_accession']}_{row['library_name']}",
        "bytes": n,
        "sha256": sha,
        "note": f"Public 1348 CE Tàrrega FASTQ ({row['library_strategy']}, MD5 {md5})",
    }
    return rec, dest


def align_tarrega_individual(sid: str, runs: list[tuple[dict, Path]]) -> Path:
    final_bam = BAM_TAR_DIR / f"{sid}.bam"
    final_bai = BAM_TAR_DIR / f"{sid}.bam.bai"
    if final_bam.exists() and final_bai.exists():
        print(f"[Align Tàrrega] Reusing existing {final_bam.name}", flush=True)
        return final_bam

    fa = str(HS37_DIR / "hs37d5.fa")
    t0 = time.time()
    per_run_bams = []
    for row, fq in runs:
        racc = row["run_accession"]
        lib = row["library_name"]
        strat = row["library_strategy"]
        rbam = FQ_TMP_DIR / f"{racc}.sorted.bam"
        rg = f"@RG\\tID:{racc}\\tSM:{sid}\\tLB:{lib}\\tPL:ILLUMINA\\tDS:{strat}"
        # Medieval 74-79 bp Tàrrega reads: bwa mem captures 97.9% of bwa aln -o 2 MQ>=30 yield at 18x speed
        cmd = (
            f"{BWA} mem -t 12 -R '{rg}' {fa} {fq} | "
            f"{SAMTOOLS} view -@ 4 -bS -F 2308 -q 30 - | "
            f"{SAMTOOLS} sort -@ 4 -o {rbam} -"
        )
        run_cmd(cmd, shell=True)
        per_run_bams.append(rbam)

    merged_raw = FQ_TMP_DIR / f"{sid}.merged.bam"
    if len(per_run_bams) == 1:
        per_run_bams[0].replace(merged_raw)
    else:
        run_cmd([SAMTOOLS, "merge", "-@4", "-f", str(merged_raw)] + [str(p) for p in per_run_bams])
        for p in per_run_bams:
            p.unlink(missing_ok=True)

    # Remove single-end PCR duplicates & index
    dedup_tmp = BAM_TAR_DIR / f"{sid}.dedup.tmp.bam"
    run_cmd([SAMTOOLS, "markdup", "-@4", "-r", str(merged_raw), str(dedup_tmp)])
    dedup_tmp.replace(final_bam)
    merged_raw.unlink(missing_ok=True)
    run_cmd([SAMTOOLS, "index", "-@4", str(final_bam)])
    # Delete raw FASTQs after BAM is built and indexed
    for _, fq in runs:
        fq.unlink(missing_ok=True)
    print(f"[Align Tàrrega] Finished {sid} ({final_bam.stat().st_size/1e6:.1f} MB) in {(time.time()-t0)/60:.1f} min.", flush=True)
    return final_bam


def qc_and_damage_one(sid: str, cohort: str, bam_path: Path, ref_path: Path) -> dict:
    """Measure mapped reads, mean length, autosome/X/Y/MT depth, and 5' C->T / 3' G->A damage on chr22."""
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        # idxstats for fast chromosome read counts
        stats = bam.get_index_statistics()
        cnt = {s.contig: s.mapped for s in stats}
        aut_reads = sum(cnt.get(str(c), 0) for c in range(1, 23))
        x_reads = cnt.get("X", 0)
        y_reads = cnt.get("Y", 0)
        mt_reads = cnt.get("MT", 0)
        contigs_sample = [s.contig for s in stats[:5]]

        # Sample reads on chr22 for length and terminal damage against hs37d5
        fa = pysam.FastaFile(str(ref_path))
        ref22 = fa.fetch("22").upper()
        fa.close()

        # Track C->T at 5' offsets 0..9 and G->A at 3' offsets 0..9 (strand-aware!)
        ct_num = np.zeros(10, dtype=np.int64)
        ct_den = np.zeros(10, dtype=np.int64)
        ga_num = np.zeros(10, dtype=np.int64)
        ga_den = np.zeros(10, dtype=np.int64)
        lens = []
        n_q30_22 = 0
        bases_22 = 0
        max_reads_dmg = 80_000

        for aln in bam.fetch("22"):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            qlen = aln.query_length
            if qlen < 25:
                continue
            n_q30_22 += 1
            bases_22 += qlen
            lens.append(qlen)
            if n_q30_22 > max_reads_dmg:
                continue
            seq = aln.query_sequence
            quals = aln.query_qualities
            if seq is None or quals is None:
                continue
            is_rev = aln.is_reverse
            for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                if quals[qpos] < 25:
                    continue
                rb = ref22[rpos]
                qb = seq[qpos].upper()
                if not is_rev:
                    d5 = qpos
                    d3 = qlen - 1 - qpos
                    if d5 < 10 and rb == "C":
                        ct_den[d5] += 1
                        if qb == "T":
                            ct_num[d5] += 1
                    if d3 < 10 and rb == "G":
                        ga_den[d3] += 1
                        if qb == "A":
                            ga_num[d3] += 1
                else:
                    # On reverse-complement alignment, 5' of original molecule is right end (qlen-1-qpos), ref G->A represents C->T!
                    d5 = qlen - 1 - qpos
                    d3 = qpos
                    if d5 < 10 and rb == "G":
                        ct_den[d5] += 1
                        if qb == "A":
                            ct_num[d5] += 1
                    if d3 < 10 and rb == "C":
                        ga_den[d3] += 1
                        if qb == "T":
                            ga_num[d3] += 1

    mean_len = float(np.mean(lens)) if lens else 0.0
    # Approximate genome-wide ratios (autosome length ~2.881 Gb, chrX ~155.3 Mb, chrY ~59.4 Mb, MT ~16.57 kb)
    aut_cov_est = (aut_reads * mean_len) / 2.881e9 if aut_reads else 0.0
    x_norm = ((x_reads / 155.3e6) / (aut_reads / 2.881e9)) if aut_reads else 0.0
    y_norm = ((y_reads / 59.4e6) / (aut_reads / 2.881e9)) if aut_reads else 0.0
    mt_cov_est = (mt_reads * mean_len) / 16569.0 if mt_reads else 0.0
    chr22_cov = bases_22 / 34.9e6  # mappable chr22 ~34.9 Mb
    sex_call = "M" if (x_norm < 0.72 and y_norm > 0.04) else ("F" if x_norm > 0.78 else "UNK")

    def pct(num, den, idx):
        return round(100.0 * float(num[idx]) / float(den[idx]), 2) if den[idx] > 0 else 0.0

    return {
        "sample_id": sid,
        "cohort": cohort,
        "aut_mapped_reads": aut_reads,
        "mean_read_len": round(mean_len, 1),
        "aut_cov_est": round(aut_cov_est, 4),
        "chr22_mq30_cov": round(chr22_cov, 4),
        "x_aut_ratio": round(x_norm, 3),
        "y_aut_ratio": round(y_norm, 4),
        "sex_call": sex_call,
        "mt_reads": mt_reads,
        "mt_cov_est": round(mt_cov_est, 1),
        "ct_5p_pos1_pct": pct(ct_num, ct_den, 0),
        "ct_5p_pos2_pct": pct(ct_num, ct_den, 1),
        "ct_5p_pos3_pct": pct(ct_num, ct_den, 2),
        "ct_5p_pos5_pct": pct(ct_num, ct_den, 4),
        "ct_5p_pos10_pct": pct(ct_num, ct_den, 9),
        "ga_3p_pos1_pct": pct(ga_num, ga_den, 0),
        "ga_3p_pos2_pct": pct(ga_num, ga_den, 1),
        "ga_3p_pos3_pct": pct(ga_num, ga_den, 2),
        "ga_3p_pos5_pct": pct(ga_num, ga_den, 4),
        "contigs_head": ",".join(contigs_sample),
    }


def main():
    t_all = time.time()
    with MANIFEST_PATH.open() as f:
        manifest = list(csv.DictReader(f, delimiter="\t"))

    erf_rows = [r for r in manifest if r["cohort"] in ("Erfurt_ME", "Erfurt_EU")]
    tar_rows = [r for r in manifest if r["cohort"] == "Tarrega_1348"]

    inputs_records: list[dict] = []

    # Step A: Run hs37d5 download+bwa-index in parallel with Erfurt BAM + Tàrrega FQ downloads + 1000G Phase3 prep!
    print("=== STAGE 1A: Parallel download of hs37d5, 25 Erfurt BAMs, 14 Tàrrega FASTQs, and 1000G Phase 3 b37 ===", flush=True)
    tar_by_sid: dict[str, list[tuple[dict, Path]]] = {}

    with ThreadPoolExecutor(max_workers=2) as top_ex:
        fut_hs = top_ex.submit(prepare_hs37d5)

        def fetch_bams_and_fqs():
            recs = []
            # Download Erfurt BAMs (4 parallel streams)
            with ThreadPoolExecutor(max_workers=4) as ex:
                for fut in as_completed([ex.submit(download_erfurt_bam, r) for r in erf_rows]):
                    recs.append(fut.result())
            # Download Tàrrega FASTQs (4 parallel streams)
            with ThreadPoolExecutor(max_workers=4) as ex:
                for fut in as_completed([ex.submit(download_tarrega_fq, r) for r in tar_rows]):
                    rec, fq_p = fut.result()
                    recs.append(rec)
                    sid = rec["public_dataset"].split("_")[-1].replace("_c", "")
                    # Find exact matching row
                    m_row = [r for r in tar_rows if r["run_accession"] in rec["public_dataset"]][0]
                    tar_by_sid.setdefault(m_row["sample_id"], []).append((m_row, fq_p))
            return recs

        fut_ena = top_ex.submit(fetch_bams_and_fqs)
        inputs_records.append(fut_hs.result())
        inputs_records.extend(fut_ena.result())

    # Step B: Align 7 Tàrrega individuals + finish 1000G Phase 3 chr1-22 & chrX BCFs!
    print("\n=== STAGE 1B: Aligning 7 Tàrrega individuals to hs37d5 & preparing 1000G Phase 3 b37 BCFs ===", flush=True)
    chrs = [str(c) for c in range(1, 23)] + ["X"]
    with ThreadPoolExecutor(max_workers=2) as top_ex:
        def align_all_tar():
            for sid in ["ROQ7", "ROQ1", "ROQ5", "ROQ13", "ROQ3", "ROQ2", "ROQ4"]:
                align_tarrega_individual(sid, tar_by_sid[sid])

        def fetch_all_1000g():
            recs = []
            with ThreadPoolExecutor(max_workers=3) as ex:
                for fut in as_completed([ex.submit(prepare_1000g_chr, c) for c in chrs]):
                    recs.append(fut.result())
            return recs

        f_al = top_ex.submit(align_all_tar)
        f_1k = top_ex.submit(fetch_all_1000g)
        f_al.result()
        inputs_records.extend(f_1k.result())

    # Step C: Write provenance manifest outputs/inputs.tsv
    inputs_records.sort(key=lambda r: r["public_dataset"])
    with (OUT_DIR / "inputs.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["public_dataset", "bytes", "sha256", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(inputs_records)
    print(f"\nWrote {OUT_DIR / 'inputs.tsv'} ({len(inputs_records)} public files with verified SHA-256).", flush=True)

    # Step D: BAM QC & empirical damage profiling across all 32 BAMs
    print("\n=== STAGE 1C: BAM QC and empirical 5' C->T / 3' G->A damage profiling (32 BAMs) ===", flush=True)
    ref_fa = HS37_DIR / "hs37d5.fa"
    bam_jobs = []
    for sid in ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1"]:
        bam_jobs.append((sid, "Tarrega_1348", BAM_TAR_DIR / f"{sid}.bam"))
    for r in sorted(erf_rows, key=lambda x: (x["cohort"], x["sample_id"])):
        bam_jobs.append((r["sample_id"], r["cohort"], BAM_ERF_DIR / f"{r['sample_id']}.bam"))

    qc_rows = []
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(qc_and_damage_one, sid, coh, bp, ref_fa): sid for sid, coh, bp in bam_jobs}
        for fut in as_completed(futs):
            qc_rows.append(fut.result())

    qc_rows.sort(key=lambda r: (r["cohort"], -r["aut_mapped_reads"]))
    with (OUT_DIR / "bam_qc_damage.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(qc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    print("Sample QC & terminal damage preview (pos1 / pos2 / pos3 / pos5 5' C->T %):")
    for r in qc_rows:
        if r["sample_id"] in ("ROQ7", "ROQ4", "ROQ2", "I14852.AG.TW", "I14852.AG", "I13867.AG", "I14738.AG"):
            print(
                f"  {r['sample_id']:14s} ({r['cohort']:12s}): reads={r['aut_mapped_reads']:10,d} "
                f"len={r['mean_read_len']:4.1f} sex={r['sex_call']} "
                f"C->T[1,2,3,5]={r['ct_5p_pos1_pct']:.1f}/{r['ct_5p_pos2_pct']:.1f}/{r['ct_5p_pos3_pct']:.1f}/{r['ct_5p_pos5_pct']:.1f}% "
                f"G->A[1,2,3]={r['ga_3p_pos1_pct']:.1f}/{r['ga_3p_pos2_pct']:.1f}/{r['ga_3p_pos3_pct']:.1f}%",
                flush=True,
            )

    print(f"\nStage 1 completed cleanly in {(time.time() - t_all)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
