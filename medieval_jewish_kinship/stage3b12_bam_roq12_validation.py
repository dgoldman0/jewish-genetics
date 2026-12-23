#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 3b-1 & 3b-2 (on geekom):
Targeted Raw-BAM Validation, ROQ12 Diploid Imputation (chr1-22 + chrX), 3-Grave Tàrrega Pedigree,
Direct Read-Level Ancient-DNA Damage Stratification, Multi-Read IBS0, and Male chrX Contamination Audits.

Polite geekom sharing: caps concurrency at <=12 threads, stores durable ROQ12 ligated BCFs
under ~/jewish-genetics/shared_public/derived_calls/medieval_jewish_kinship_stage3b/
(symlinked into work/), retains raw FASTQs and BAMs by default (pass --release-bams to release
them only after durable outputs are verified and recorded), and never modifies shared Study 3
te32 H5/BCF caches.

Outputs:
  - outputs/stage3b_inputs.tsv
  - outputs/stage3b_bam_qc_and_chrx_contam.tsv
  - outputs/stage3b_roq12_imputation_qc.tsv
  - outputs/stage3b_roq12_te32_ibd_allpairs.tsv
  - outputs/stage3b_roq12_tracts.tsv
  - outputs/stage3b_roq2_roq12_pedigree.tsv
  - outputs/stage3b_tarrega_3grave_topology.tsv
  - outputs/stage3b_bam_damage_ibs0_audit.tsv
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF

HOME = Path.home()
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
for _p in (str(REPO_ROOT), str(HOME / "jewish-genetics")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from derived_cache import (
    bind_durable_dir,
    default_derived_root,
    release_inputs_if_verified,
    resolve_existing_path,
)

WORK = HERE / "work"
OUT = HERE / "outputs"
B3B_DIR = WORK / "stage3b"
FQ_DIR = B3B_DIR / "fq_tmp"
BAM_DIR = B3B_DIR / "bams_tmp"
MASK_DIR = B3B_DIR / "bams_masked"
G_DIR = B3B_DIR / "glimpse2"
DERIVED_ROOT = default_derived_root()
DERIVED_S3B = DERIVED_ROOT / "medieval_jewish_kinship_stage3b"
LIG_DIR = DERIVED_S3B / "roq12_ligated"
H5_33_DIR = B3B_DIR / "h5_te33"

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")
BWA = str(BIO_BIN / "bwa")
ARIA2C = str(BIO_BIN / "aria2c")

GLIMPSE_DIR = HOME / "jewish-genetics" / "tools" / "glimpse2"
G_PHASE = str(GLIMPSE_DIR / "GLIMPSE2_phase_static")
G_LIGATE = str(GLIMPSE_DIR / "GLIMPSE2_ligate_static")

REFS_DIR = HOME / "jewish-genetics" / "shared_public" / "refs"
HS37_FA = REFS_DIR / "hs37d5" / "hs37d5.fa"
PANEL_DIR = REFS_DIR / "1000g_phase3_b37"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
TE32_H5_DIR = resolve_existing_path(
    HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5",
    DERIVED_ROOT / "te32_glimpse2" / "ancibd_h5",
)
ROQ_NPZ = HOME / "jewish-genetics" / "shared_public" / "aadr_cache" / "roquetes_11_called.npz"
TIER1_NPZ = HOME / "jewish-genetics" / "shared_public" / "aadr_cache" / "tier1_full.npz"
AADR_2M_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

CHR_LEN_AVG = np.array([
    286.27, 268.84, 223.26, 214.54, 204.09, 192.04, 187.22, 168.00,
    166.36, 181.14, 158.22, 174.68, 125.71, 120.20, 141.86, 134.04,
    128.49, 117.71, 107.73, 108.27, 62.79, 74.11,
], dtype=np.float64)
MALE_XO_SCALE = 0.767
FEMALE_XO_SCALE = 1.233

# Verified ENA manifest for Stage 3b-1 & 3b-2 (strictly public accessions, 2.79 GB total)
TARREGA_RUNS = {
    "ROQ12": [
        ("PRJEB107193", "ERR16914990", "ROQ12", "WGS", "b771596b0c9462e2477f840aa95029d9",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/090/ERR16914990/ERR16914990.fastq.gz"),
        ("PRJEB107193", "ERR16914991", "ROQ12_c", "Targeted-Capture", "054cc3b9dcf5efda79d4c4b14433b560",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/091/ERR16914991/ERR16914991.fastq.gz"),
    ],
    "ROQ2": [
        ("PRJEB107193", "ERR16914975", "ROQ2", "WGS", "ca570b5776b089cec6c8cead3d9c125f",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/075/ERR16914975/ERR16914975.fastq.gz"),
        ("PRJEB107193", "ERR16914976", "ROQ2_c", "Targeted-Capture", "af687dd095f46033aba45c7b799e8098",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/076/ERR16914976/ERR16914976.fastq.gz"),
    ],
    "ROQ13": [
        ("PRJEB107193", "ERR16914992", "ROQ13", "WGS", "3899b312b5386ff6ac22794ee95bbe52",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/092/ERR16914992/ERR16914992.fastq.gz"),
        ("PRJEB107193", "ERR16914993", "ROQ13_c", "Targeted-Capture", "74b5addc6350e7c9cbca9b1b1608646a",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/093/ERR16914993/ERR16914993.fastq.gz"),
    ],
    "ROQ7": [
        ("PRJEB107193", "ERR16914983", "ROQ7", "WGS", "4e25edcd44380dee754ed2fe28115a6b",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/083/ERR16914983/ERR16914983.fastq.gz"),
        ("PRJEB107193", "ERR16914984", "ROQ7_c", "Targeted-Capture", "1acfe7c09e4705d4ce92935857b365a1",
         "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR169/084/ERR16914984/ERR16914984.fastq.gz"),
    ],
}

ERFURT_BAMS = [
    ("I13863.AG.TW", "PRJEB106907", "ERR16136672", "8602c11195ee8dbfa53ebaeda8d4567b",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR161/ERR16136672/I13863.AG.TW.bam"),
    ("I14741.AG.TW", "PRJEB106907", "ERR16136697", "59218d8efa62c9b293f835d47614886a",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR161/ERR16136697/I14741.AG.TW.bam"),
    ("I14851.AG", "PRJEB53475", "ERR9847105", "2776571ac462191d45c2c2e43df24870",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR984/ERR9847105/I14851.bam"),
    ("I14903.AG", "PRJEB53475", "ERR9847115", "064ac3cbbbc9a0e56b23a21feb340195",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR984/ERR9847115/I14903.bam"),
    ("I14736.AG", "PRJEB53475", "ERR9842992", "f7c4a2af31e6a9bfca6b0724d52c0408",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR984/ERR9842992/I14736.bam"),
]

SEX_KNOWN = {
    "ROQ1": "M", "ROQ2": "M", "ROQ3": "F", "ROQ4": "M", "ROQ5": "F", "ROQ7": "M",
    "ROQ12": "F", "ROQ13": "F",
    "I13863.AG.TW": "F", "I14851.AG": "F", "I14741.AG.TW": "F", "I14903.AG": "F", "I14736.AG": "F",
}


def run_cmd(cmd: list[str] | str, shell: bool = False) -> None:
    subprocess.run(cmd, shell=shell, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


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
    prov = dest.with_name(dest.name + ".provenance")
    if dest.exists() and prov.exists():
        p = prov.read_text().strip().split("\t")
        if len(p) == 3 and int(p[0]) == dest.stat().st_size and (expected_md5 is None or p[1] == expected_md5):
            return int(p[0]), p[1], p[2]
    tmp = dest.with_name(dest.name + ".part")
    http_url = url.replace("https://", "http://")
    ok = False
    for att in range(1, retries + 1):
        cmd = [
            ARIA2C, "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
            "--max-tries=20", "--retry-wait=8", "--timeout=45", "--connect-timeout=20",
            "--lowest-speed-limit=10K", "--continue=true",
            "--summary-interval=60", "--console-log-level=warn",
            "-d", str(tmp.parent), "-o", tmp.name, http_url,
        ]
        res = subprocess.run(cmd, check=False)
        if res.returncode == 0 and tmp.exists() and not tmp.with_name(tmp.name + ".aria2").exists():
            ok = True
            break
        print(f"  [retry {att}/{retries}] aria2c exited {res.returncode} for {dest.name}; sleeping 12s...", flush=True)
        time.sleep(12)
    if not ok:
        raise RuntimeError(f"aria2c failed after {retries} resume cycles for {dest.name}")
    n, md5, sha = hash_file(tmp)
    if expected_md5 and md5 != expected_md5:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"MD5 mismatch for {dest.name}: {md5} != {expected_md5}")
    tmp.replace(dest)
    prov.write_text(f"{n}\t{md5}\t{sha}\n")
    return n, md5, sha


def align_tarrega_bam(sid: str, runs: list[tuple], prov_rows: list[dict]) -> Path:
    final_bam = BAM_DIR / f"{sid}.bam"
    final_bai = BAM_DIR / f"{sid}.bam.bai"
    fqs = []
    for study, racc, lib, strat, md5, url in runs:
        fq = FQ_DIR / f"{racc}_{lib}.fastq.gz"
        if final_bam.exists() and final_bai.exists() and fq.with_name(fq.name + ".provenance").exists():
            n, m, s = fq.with_name(fq.name + ".provenance").read_text().strip().split("\t")
            prov_rows.append({"dataset_id": f"{study}_{racc}_{lib}", "bytes": int(n), "sha256": s, "note": f"Tàrrega FASTQ ({strat}, MD5 {m})"})
            fqs.append((racc, lib, strat, fq))
            continue
        n, m, s = download_file(url, fq, expected_md5=md5)
        prov_rows.append({"dataset_id": f"{study}_{racc}_{lib}", "bytes": n, "sha256": s, "note": f"Tàrrega FASTQ ({strat}, MD5 {m})"})
        fqs.append((racc, lib, strat, fq))

    if final_bam.exists() and final_bai.exists():
        print(f"[Tàrrega BAM] Reusing {final_bam.name}", flush=True)
        return final_bam

    t0 = time.time()
    per_run = []
    for racc, lib, strat, fq in fqs:
        rbam = FQ_DIR / f"{racc}.sorted.bam"
        rg = f"@RG\\tID:{racc}\\tSM:{sid}\\tLB:{lib}\\tPL:ILLUMINA\\tDS:{strat}"
        cmd = (
            f"{BWA} mem -t 10 -R '{rg}' {HS37_FA} {fq} | "
            f"{SAMTOOLS} view -@ 2 -bS -F 2308 -q 30 - | "
            f"{SAMTOOLS} sort -@ 2 -o {rbam} -"
        )
        run_cmd(cmd, shell=True)
        per_run.append(rbam)

    merged = FQ_DIR / f"{sid}.merged.bam"
    if len(per_run) == 1:
        per_run[0].replace(merged)
    else:
        run_cmd([SAMTOOLS, "merge", "-@4", "-f", str(merged)] + [str(p) for p in per_run])
        for p in per_run:
            p.unlink(missing_ok=True)
    dedup = BAM_DIR / f"{sid}.dedup.tmp.bam"
    run_cmd([SAMTOOLS, "markdup", "-@4", "-r", str(merged), str(dedup)])
    dedup.replace(final_bam)
    merged.unlink(missing_ok=True)
    run_cmd([SAMTOOLS, "index", "-@4", str(final_bam)])
    print(f"[Tàrrega BAM] Built {final_bam.name} ({final_bam.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s", flush=True)
    return final_bam


def resolve_contig(bam: pysam.AlignmentFile, ch: str) -> str | None:
    if ch in bam.references:
        return ch
    if f"chr{ch}" in bam.references:
        return f"chr{ch}"
    return None


def qc_damage_and_chrx_contam(sid: str, bam_path: Path, x_pos: np.ndarray, x_ref: np.ndarray, x_alt: np.ndarray, x_af: np.ndarray, x_tv: np.ndarray) -> dict:
    """BAM QC, chr22 5'/3' deamination, and direct male/female chrX multi-read contamination audit."""
    fa = pysam.FastaFile(str(HS37_FA))
    ref22 = fa.fetch("22").upper()
    refx = fa.fetch("X").upper()
    fa.close()

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        stats = bam.get_index_statistics()
        cnt = {s.contig.replace("chr", ""): s.mapped for s in stats}
        aut_reads = sum(cnt.get(str(c), 0) for c in range(1, 23))
        x_reads = cnt.get("X", 0)
        y_reads = cnt.get("Y", 0)
        mt_reads = cnt.get("MT", 0)

        ct_num = np.zeros(5, dtype=np.int64)
        ct_den = np.zeros(5, dtype=np.int64)
        ga_num = np.zeros(5, dtype=np.int64)
        ga_den = np.zeros(5, dtype=np.int64)
        lens = []
        n_dmg = 0
        c22 = resolve_contig(bam, "22")
        if c22:
            for aln in bam.fetch(c22):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                qlen = aln.query_length
                if qlen < 25:
                    continue
                lens.append(qlen)
                if n_dmg >= 60_000:
                    continue
                n_dmg += 1
                seq = aln.query_sequence
                quals = aln.query_qualities
                if seq is None or quals is None:
                    continue
                is_rev = aln.is_reverse
                for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                    if quals[qpos] < 25 or rpos >= len(ref22):
                        continue
                    rb = ref22[rpos]
                    qb = seq[qpos].upper()
                    if not is_rev:
                        d5, d3 = qpos, qlen - 1 - qpos
                        if d5 < 5 and rb == "C":
                            ct_den[d5] += 1
                            if qb == "T":
                                ct_num[d5] += 1
                        if d3 < 5 and rb == "G":
                            ga_den[d3] += 1
                            if qb == "A":
                                ga_num[d3] += 1
                    else:
                        d5, d3 = qlen - 1 - qpos, qpos
                        if d5 < 5 and rb == "G":
                            ct_den[d5] += 1
                            if qb == "A":
                                ct_num[d5] += 1
                        if d3 < 5 and rb == "C":
                            ga_den[d3] += 1
                            if qb == "T":
                                ga_num[d3] += 1

        # Direct chrX contamination audit (2bp trimmed, MQ>=30, BQ>=25, both all SNPs & TV-only + adjacent-base error!)
        nx = x_pos.size
        x_pos0 = x_pos - 1  # 0-based
        rc_ref = np.zeros(nx, dtype=np.uint16)
        rc_alt = np.zeros(nx, dtype=np.uint16)
        flank_tot = 0
        flank_err = 0
        cx = resolve_contig(bam, "X")
        if cx:
            for aln in bam.fetch(cx, 2_690_000, 155_000_000):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                rs, re_ = aln.reference_start, aln.reference_end
                if rs is None or re_ is None:
                    continue
                i0 = int(np.searchsorted(x_pos0, rs, side="left"))
                i1 = int(np.searchsorted(x_pos0, re_, side="left"))
                if i0 >= i1:
                    continue
                seq = aln.query_sequence
                quals = aln.query_qualities
                qlen = aln.query_length
                if seq is None or quals is None or qlen < 25:
                    continue
                # Map rpos -> qpos
                target_set = {int(x_pos0[k]): k for k in range(i0, i1)}
                flank_set = {int(x_pos0[k]) + ofs for k in range(i0, i1) for ofs in (-3, 3)}
                for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                    if qpos < 2 or qpos >= qlen - 2 or quals[qpos] < 25:
                        continue
                    if rpos in target_set:
                        k = target_set[rpos]
                        b = seq[qpos].upper()
                        if b == x_ref[k]:
                            if rc_ref[k] < 65000:
                                rc_ref[k] += 1
                        elif b == x_alt[k]:
                            if rc_alt[k] < 65000:
                                rc_alt[k] += 1
                    elif rpos in flank_set and rpos < len(refx):
                        rb = refx[rpos]
                        qb = seq[qpos].upper()
                        if rb in ("A", "C", "G", "T") and qb in ("A", "C", "G", "T"):
                            flank_tot += 1
                            if qb != rb:
                                flank_err += 1

    mean_len = float(np.mean(lens)) if lens else 0.0
    aut_cov = (aut_reads * mean_len) / 2.881e9 if aut_reads else 0.0
    x_norm = ((x_reads / 155.3e6) / (aut_reads / 2.881e9)) if aut_reads else 0.0
    y_norm = ((y_reads / 59.4e6) / (aut_reads / 2.881e9)) if aut_reads else 0.0
    mt_cov = (mt_reads * mean_len) / 16569.0 if mt_reads else 0.0
    sex_obs = "M" if (x_norm < 0.72 and y_norm > 0.04) else ("F" if x_norm > 0.78 else "UNK")

    dp = rc_ref.astype(np.int32) + rc_alt.astype(np.int32)
    m2 = dp >= 2
    # Pairwise read discordance probability at depth >= 2: 2*r*a / (dp*(dp-1))
    def calc_disc(mask: np.ndarray):
        idx = np.flatnonzero(mask)
        if idx.size == 0:
            return 0, 0, float("nan"), float("nan")
        r = rc_ref[idx].astype(np.float64)
        a = rc_alt[idx].astype(np.float64)
        d = r + a
        p_disc = (2.0 * r * a) / (d * (d - 1.0))
        n_disc_sites = int(((r > 0) & (a > 0)).sum())
        mean_disc = float(p_disc.mean())
        mean_2pq = float((2.0 * x_af[idx] * (1.0 - x_af[idx])).mean())
        return int(idx.size), n_disc_sites, mean_disc, mean_2pq

    n2_all, nd_all, disc_all, h_all = calc_disc(m2)
    n2_tv, nd_tv, disc_tv, h_tv = calc_disc(m2 & x_tv)
    err_rate = (flank_err / flank_tot) if flank_tot >= 200 else 0.002
    # Method-of-moments contamination for haploid male X:
    # E[p_disc] = c * (1 - c) * H_bar + 2*e*(1-e)  (~ c * H_bar + 2*e for small c; wait: for 2 reads from 1-c endogenous + c contam, P(different source) = 2*c*(1-c) -> P(disc) = 2*c*(1-c)*p*q = c*(1-c)*2pq = c*(1-c)*H_bar? No! Let's check!)
    # Exact: P(2 reads come from different sources) = 2*c*(1-c). Given 1 from male (allele prob p) and 1 from random pop (prob p), P(differ) = 2*p*q = H!
    # So E[p_disc | male] = 2*c*(1-c)*H_bar + 2*e*(1-e) -> c_hat ≈ max(0, (disc - 2*e) / (2 * H_bar))!
    # Check diploid female control: P(2 reads from different chr) = 0.5, P(chr differ) = H -> E[p_disc | female] = 0.5 * H_bar (~0.17)!
    c_mom_all = max(0.0, (disc_all - 2.0 * err_rate) / max(1e-6, 2.0 * h_all)) if np.isfinite(disc_all) else float("nan")
    c_mom_tv = max(0.0, (disc_tv - 2.0 * err_rate) / max(1e-6, 2.0 * h_tv)) if np.isfinite(disc_tv) else float("nan")

    pct = lambda num, den, k: round(100.0 * float(num[k]) / float(den[k]), 2) if den[k] > 0 else 0.0
    return {
        "sample_id": sid,
        "sex_obs": sex_obs,
        "aut_reads_q30": aut_reads,
        "mean_read_len": round(mean_len, 1),
        "aut_cov_est": round(aut_cov, 4),
        "x_norm": round(x_norm, 3),
        "y_norm": round(y_norm, 4),
        "mt_cov_est": round(mt_cov, 1),
        "ct_5p_pos1_pct": pct(ct_num, ct_den, 0),
        "ct_5p_pos2_pct": pct(ct_num, ct_den, 1),
        "ga_3p_pos1_pct": pct(ga_num, ga_den, 0),
        "ga_3p_pos2_pct": pct(ga_num, ga_den, 1),
        "chrx_dp2_sites_all": n2_all,
        "chrx_disc_sites_all": nd_all,
        "chrx_p_disc_all": round(disc_all, 5) if np.isfinite(disc_all) else np.nan,
        "chrx_dp2_sites_tv": n2_tv,
        "chrx_disc_sites_tv": nd_tv,
        "chrx_p_disc_tv": round(disc_tv, 5) if np.isfinite(disc_tv) else np.nan,
        "chrx_flank_err_rate": round(err_rate, 5),
        "male_chrx_contam_mom_all_pct": round(100.0 * c_mom_all, 2) if (sex_obs == "M" and np.isfinite(c_mom_all)) else np.nan,
        "male_chrx_contam_mom_tv_pct": round(100.0 * c_mom_tv, 2) if (sex_obs == "M" and np.isfinite(c_mom_tv)) else np.nan,
    }


def mask_bam_ends(src_bam: Path, dst_bam: Path, trim_bp: int) -> Path:
    dst_bai = dst_bam.with_name(dst_bam.name + ".bai")
    if dst_bam.exists() and dst_bai.exists():
        return dst_bam
    if trim_bp == 0:
        shutil.copy2(src_bam, dst_bam)
        run_cmd([SAMTOOLS, "index", str(dst_bam)])
        return dst_bam
    tmp = dst_bam.with_name(dst_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(src_bam), "rb") as fin, pysam.AlignmentFile(str(tmp), "wb", header=fin.header) as fout:
        for aln in fin.fetch(until_eof=True):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            quals = aln.query_qualities
            if quals is not None and len(quals) > 2 * trim_bp:
                qarr = bytearray(quals)
                for k in range(trim_bp):
                    qarr[k] = 2
                    qarr[-1 - k] = 2
                aln.query_qualities = qarr
            fout.write(aln)
    tmp.replace(dst_bam)
    run_cmd([SAMTOOLS, "index", str(dst_bam)])
    return dst_bam


def impute_roq12_glimpse2(roq12_masked_bam: Path) -> None:
    """Impute ROQ12 (female, diploid chrX) across chr1-22 + chrX using prebuilt GLIMPSE2 chunks (<=12 threads)."""
    bamlist = G_DIR / "roq12_bamlist.txt"
    bamlist.write_text(f"{roq12_masked_bam}\tROQ12\n")
    ploidy_x = G_DIR / "roq12_ploidy_x.txt"
    ploidy_x.write_text("ROQ12\t2\n")

    chrs = [str(c) for c in range(1, 23)] + ["X"]
    chunk_root = G_DIR / "chunks_roq12"
    chunk_root.mkdir(parents=True, exist_ok=True)
    jobs = []
    chr_bcfs: dict[str, list[Path]] = {}
    for ch in chrs:
        lig_bcf = LIG_DIR / f"roq12.chr{ch}.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        lines = [ln.strip().split("\t") for ln in (CHUNKS_DIR / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs_c = []
        for idx, parts in enumerate(lines):
            irg_clean = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg_clean}.bin"
            assert bin_ref.exists(), f"Missing ref chunk: {bin_ref}"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs_c.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_bcfs[ch] = bcfs_c

    if jobs:
        t0 = time.time()
        print(f"[GLIMPSE2 ROQ12] Running {len(jobs)} chunks across {len(chr_bcfs)} chrs (6 workers x 2 thr = 12 thr)...", flush=True)
        def run_one(job):
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [G_PHASE, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(tmp), "--threads", "2"]
            if ch == "X":
                cmd.extend(["--samples-file", str(ploidy_x)])
            run_cmd(cmd)
            tmp.replace(obcf)
            run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=6) as ex:
            for fut in as_completed([ex.submit(run_one, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 150 == 0 or done == len(jobs):
                    print(f"  [GLIMPSE2 ROQ12] {done}/{len(jobs)} chunks done ({time.time()-t0:.1f}s)", flush=True)

    for ch, bcfs_c in chr_bcfs.items():
        lig_bcf = LIG_DIR / f"roq12.chr{ch}.bcf"
        lst = chunk_root / f"ligate_chr{ch}.txt"
        lst.write_text("\n".join(str(p) for p in bcfs_c) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([G_LIGATE, "--input", str(lst), "--output", str(tmp), "--threads", "4"])
        tmp.replace(lig_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)
    print("[GLIMPSE2 ROQ12] Ligation complete across chr1-22 + chrX.", flush=True)


def build_te33_h5_one(ch: str) -> tuple[str, int, float, float]:
    """Append ROQ12 onto read-only copy of Study 3 te32 ch{ch}.h5 -> H5_33_DIR/ch{ch}.h5."""
    src_h5 = TE32_H5_DIR / f"ch{ch}.h5"
    dst_h5 = H5_33_DIR / f"ch{ch}.h5"
    if dst_h5.exists() and dst_h5.stat().st_size > 1_000_000:
        with h5py.File(str(dst_h5), "r") as df:
            gp_r = df["calldata/GP"][:, -1, :]
            return ch, int(gp_r.shape[0]), float((np.max(gp_r, axis=1) >= 0.99).mean()), float("nan")
    with h5py.File(str(src_h5), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
        pos = sf["variants/POS"][:]
        vmap = sf["variants/MAP"][:]
        af = sf["variants/AF_ALL"][:]
        ref = sf["variants/REF"][:].astype(str)
        alt = sf["variants/ALT"][:].astype(str)
        gt32 = sf["calldata/GT"][:]
        gp32 = sf["calldata/GP"][:]

    pos_map = {int(pos[i]): i for i in range(pos.size)}
    nvar = pos.size
    gt_r = np.zeros((nvar, 2), dtype=np.int8)
    gp_r = np.zeros((nvar, 3), dtype=np.float32)
    info_vals = []
    matched = 0

    vcf = VCF(str(LIG_DIR / f"roq12.chr{ch}.bcf"))
    for var in vcf:
        i = pos_map.get(var.POS)
        if i is None or len(var.ALT) != 1:
            continue
        if var.REF != ref[i] or var.ALT[0] != alt[i]:
            continue
        g = var.genotypes[0]
        gt_r[i, 0] = max(0, g[0])
        gt_r[i, 1] = max(0, g[1]) if g[1] >= 0 else max(0, g[0])
        gp_v = np.nan_to_num(var.format("GP")[0].astype(np.float32), nan=0.0)
        gp_r[i] = np.clip(gp_v[:3], 0.0, 1.0)
        iv = var.INFO.get("INFO")
        if iv is not None:
            info_vals.append(float(iv))
        matched += 1
    vcf.close()

    # Fill any unmatched site with neutral HWE prior
    missing = gp_r.sum(axis=1) < 0.5
    if np.any(missing):
        p = np.clip(af[missing], 0.01, 0.99)
        q = 1.0 - p
        gp_r[missing, 0] = q * q
        gp_r[missing, 1] = 2.0 * p * q
        gp_r[missing, 2] = p * p

    frac_gp99 = float((np.max(gp_r, axis=1) >= 0.99).mean())
    mean_info = float(np.mean(info_vals)) if info_vals else float("nan")

    gt33 = np.concatenate([gt32, gt_r[:, None, :]], axis=1)
    gp33 = np.concatenate([gp32, gp_r[:, None, :]], axis=1)
    s33 = s32 + ["ROQ12"]
    tmp = dst_h5.with_name(dst_h5.name + ".tmp.h5")
    with h5py.File(str(tmp), "w") as df:
        df.create_dataset("samples", data=np.array(s33, dtype="S64"))
        df.create_dataset("variants/POS", data=pos, compression="gzip")
        df.create_dataset("variants/MAP", data=vmap, compression="gzip")
        df.create_dataset("variants/AF_ALL", data=af, compression="gzip")
        df.create_dataset("variants/REF", data=ref.astype("S4"), compression="gzip")
        df.create_dataset("variants/ALT", data=alt.astype("S4"), compression="gzip")
        df.create_dataset("calldata/GT", data=gt33, compression="gzip")
        df.create_dataset("calldata/GP", data=gp33, compression="gzip")
    tmp.replace(dst_h5)
    return ch, matched, frac_gp99, mean_info


# --- uHMM functions (identical to Stage 3a) ---
def cotterman_loglik(gp1: np.ndarray, gp2: np.ndarray, f: np.ndarray, eps: float = 0.005) -> np.ndarray:
    p = np.clip(f, 0.02, 0.98)
    q = 1.0 - p
    g0, g1, g2 = q * q, 2.0 * p * q, p * p
    G = np.stack([g0, g1, g2], axis=1)
    P0 = G[:, :, None] * G[:, None, :]
    P1 = np.zeros_like(P0)
    P1[:, 0, 0] = q ** 3
    P1[:, 0, 1] = P1[:, 1, 0] = q * q * p
    P1[:, 1, 1] = p * q
    P1[:, 1, 2] = P1[:, 2, 1] = p * p * q
    P1[:, 2, 2] = p ** 3
    P2 = np.zeros_like(P0)
    P2[:, 0, 0], P2[:, 1, 1], P2[:, 2, 2] = g0, g1, g2
    P1 = (1.0 - eps) * P1 + eps * P0
    P2 = (1.0 - eps) * P2 + eps * P0
    R1 = P1 / np.maximum(P0, 1e-12)
    R2 = P2 / np.maximum(P0, 1e-12)
    W = gp1[:, :, None] * gp2[:, None, :]
    bf1 = np.maximum(np.sum(W * R1, axis=(1, 2)), 1e-12)
    bf2 = np.maximum(np.sum(W * R2, axis=(1, 2)), 1e-12)
    return np.stack([np.zeros(len(f), dtype=np.float64), np.log(bf1), np.log(bf2)], axis=1)


def cotterman_loglik_chrx(gp1: np.ndarray, gp2: np.ndarray, sex1: str, sex2: str, f: np.ndarray, eps: float = 0.005) -> np.ndarray:
    p = np.clip(f, 0.02, 0.98)
    q = 1.0 - p
    if sex1 == "M" and sex2 == "M":
        w00 = gp1[:, 0] * gp2[:, 0]
        w22 = gp1[:, 2] * gp2[:, 2]
        w02 = gp1[:, 0] * gp2[:, 2] + gp1[:, 2] * gp2[:, 0]
        r00 = ((1.0 - eps) * q + eps * q * q) / np.maximum(q * q, 1e-12)
        r22 = ((1.0 - eps) * p + eps * p * p) / np.maximum(p * p, 1e-12)
        bf1 = np.maximum(w00 * r00 + w22 * r22 + w02 * eps, 1e-12)
        return np.stack([np.zeros(len(f)), np.log(bf1)], axis=1)
    elif (sex1 == "M") != (sex2 == "M"):
        gpm, gpf = (gp1, gp2) if sex1 == "M" else (gp2, gp1)
        r = np.zeros((len(f), 3, 3), dtype=np.float64)
        r[:, 0, 0] = ((1.0 - eps) * (q ** 2) + eps * (q ** 3)) / np.maximum(q ** 3, 1e-12)
        r[:, 0, 1] = ((1.0 - eps) * (p * q) + eps * (2.0 * q * q * p)) / np.maximum(2.0 * q * q * p, 1e-12)
        r[:, 0, 2] = eps
        r[:, 2, 0] = eps
        r[:, 2, 1] = ((1.0 - eps) * (p * q) + eps * (2.0 * p * p * q)) / np.maximum(2.0 * p * p * q, 1e-12)
        r[:, 2, 2] = ((1.0 - eps) * (p ** 2) + eps * (p ** 3)) / np.maximum(p ** 3, 1e-12)
        r[:, 1, :] = 1.0
        W = gpm[:, :, None] * gpf[:, None, :]
        bf1 = np.maximum(np.sum(W * r, axis=(1, 2)), 1e-12)
        return np.stack([np.zeros(len(f)), np.log(bf1)], axis=1)
    else:
        return cotterman_loglik(gp1, gp2, f, eps=eps)[:, :2]


def forward_backward(ll: np.ndarray, d_m: np.ndarray, rate_out: float = 3.0) -> np.ndarray:
    M, K = ll.shape
    pi_arr = np.array([0.75, 0.24, 0.01] if K == 3 else [0.85, 0.15], dtype=np.float64)
    log_pi = np.log(pi_arr)
    stay = np.exp(-rate_out * np.maximum(d_m, 1e-7))
    T = np.empty((M - 1, K, K), dtype=np.float64)
    for i in range(K):
        for j in range(K):
            T[:, i, j] = (stay if i == j else 0.0) + (1.0 - stay) * pi_arr[j]
    logT = np.log(np.maximum(T, 1e-15))
    alpha = np.empty((M, K), dtype=np.float64)
    a = log_pi + ll[0]
    m0 = np.max(a)
    alpha[0] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    for t in range(1, M):
        prev = alpha[t - 1][:, None] + logT[t - 1]
        mx = np.max(prev, axis=0)
        a = mx + np.log(np.sum(np.exp(prev - mx[None, :]), axis=0)) + ll[t]
        m0 = np.max(a)
        alpha[t] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    beta = np.zeros((M, K), dtype=np.float64)
    for t in range(M - 2, -1, -1):
        nxt = logT[t] + ll[t + 1][None, :] + beta[t + 1][None, :]
        mx = np.max(nxt, axis=1)
        b = mx + np.log(np.sum(np.exp(nxt - mx[:, None]), axis=1))
        beta[t] = b - np.max(b)
    lp = alpha + beta
    lp -= np.max(lp, axis=1, keepdims=True)
    p = np.exp(lp)
    p /= np.sum(p, axis=1, keepdims=True)
    return p


def extract_tracts(cm: np.ndarray, pos: np.ndarray, prob: np.ndarray, thresh: float = 0.5, min_cm: float = 8.0):
    above = prob >= thresh
    tracts = []
    i, n = 0, len(above)
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            lcm = float(cm[j] - cm[i])
            if lcm >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), lcm))
            i = j + 1
        else:
            i += 1
    return tracts


def run_ancibd_roq12_one_chr(args: tuple[int, list[str], list[tuple[str, str]]]):
    ch, iids, pairs = args
    from ancIBD.run import hapBLOCK_chroms
    df = hapBLOCK_chroms(
        folder_in=str(H5_33_DIR / "ch"),
        iids=iids,
        run_iids=pairs,
        ch=ch,
        folder_out="",
        output=False,
        l_model="h5",
        e_model="haploid_gl2",
        h_model="FiveStateScaled",
        t_model="standard",
        p_model="hapROH",
        p_col="variants/AF_ALL",
        min_cm=6.0,
        IBD2=True,
    )
    return ch, df


def pileup_bam_on_grid(args: tuple[str, Path, dict]) -> tuple[str, dict]:
    """
    Single sequential pass per BAM across chr1..22 + chrX, accumulating allele counts stratified by:
      - trim2 (all MQ>=30 BQ>=25 reads, 2bp ends trimmed)
      - dmg   (authentic aDNA reads carrying >=1 5' C->T or 3' G->A mismatch within 5bp of ends at a NON-target site!)
      - undmg (reads with no 5'/3' deamination, 2bp ends trimmed at target)
    """
    sid, bam_path, grid = args
    fa = pysam.FastaFile(str(HS37_FA))
    out = {}
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for ch_key in [str(c) for c in range(1, 23)] + ["X"]:
            pos1, ref_a, alt_a = grid[ch_key]
            n = pos1.size
            pos0 = pos1 - 1
            # 6 uint16 columns: [ref_t2, alt_t2, ref_dmg, alt_dmg, ref_undmg, alt_undmg]
            cnts = np.zeros((n, 6), dtype=np.uint16)
            contig = resolve_contig(bam, ch_key)
            if contig is None or n == 0:
                out[ch_key] = cnts
                continue
            ref_seq = fa.fetch(ch_key).upper()
            rlen_chr = len(ref_seq)
            fetch_s = max(0, int(pos0[0]) - 200)
            fetch_e = int(pos0[-1]) + 200
            for aln in bam.fetch(contig, fetch_s, fetch_e):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                rs, re_ = aln.reference_start, aln.reference_end
                if rs is None or re_ is None:
                    continue
                i0 = int(np.searchsorted(pos0, rs, side="left"))
                i1 = int(np.searchsorted(pos0, re_, side="left"))
                if i0 >= i1:
                    continue
                seq = aln.query_sequence
                quals = aln.query_qualities
                qlen = aln.query_length
                if seq is None or quals is None or qlen < 25:
                    continue
                tset = {int(pos0[k]): k for k in range(i0, i1)}
                is_rev = aln.is_reverse
                pairs = aln.get_aligned_pairs(matches_only=True)
                # First detect read-level terminal deamination strictly at NON-target positions (unbiased!)
                has_dmg = False
                for qpos, rpos in pairs:
                    if rpos in tset or quals[qpos] < 20 or rpos >= rlen_chr:
                        continue
                    d5 = (qlen - 1 - qpos) if is_rev else qpos
                    d3 = qpos if is_rev else (qlen - 1 - qpos)
                    if d5 < 5:
                        rb = ref_seq[rpos]
                        qb = seq[qpos].upper()
                        if (not is_rev and rb == "C" and qb == "T") or (is_rev and rb == "G" and qb == "A"):
                            has_dmg = True
                            break
                    if d3 < 5:
                        rb = ref_seq[rpos]
                        qb = seq[qpos].upper()
                        if (not is_rev and rb == "G" and qb == "A") or (is_rev and rb == "C" and qb == "T"):
                            has_dmg = True
                            break

                # Record allele at each overlapped target SNP (2bp end-trimmed, BQ>=25)
                for qpos, rpos in pairs:
                    k = tset.get(rpos)
                    if k is None:
                        continue
                    if qpos < 2 or qpos >= qlen - 2 or quals[qpos] < 25:
                        continue
                    qb = seq[qpos].upper()
                    if qb == ref_a[k]:
                        if cnts[k, 0] < 65000:
                            cnts[k, 0] += 1
                        if has_dmg:
                            if cnts[k, 2] < 65000:
                                cnts[k, 2] += 1
                        else:
                            if cnts[k, 4] < 65000:
                                cnts[k, 4] += 1
                    elif qb == alt_a[k]:
                        if cnts[k, 1] < 65000:
                            cnts[k, 1] += 1
                        if has_dmg:
                            if cnts[k, 3] < 65000:
                                cnts[k, 3] += 1
                        else:
                            if cnts[k, 5] < 65000:
                                cnts[k, 5] += 1
            out[ch_key] = cnts
    fa.close()
    return sid, out


def block_jk_diff_z(m_in: np.ndarray, m_out: np.ndarray, diff_arr: np.ndarray, blk_arr: np.ndarray):
    n_in, n_out = int(m_in.sum()), int(m_out.sum())
    if n_in < 20 or n_out < 50:
        p_in = float(diff_arr[m_in].mean()) if n_in > 0 else float("nan")
        p_out = float(diff_arr[m_out].mean()) if n_out > 0 else float("nan")
        rat = p_in / p_out if (np.isfinite(p_in) and np.isfinite(p_out) and p_out > 0) else float("nan")
        return n_in, n_out, p_in, p_out, rat, float("nan")
    p_in = float(diff_arr[m_in].mean())
    p_out = float(diff_arr[m_out].mean())
    rat = p_in / p_out if p_out > 0 else float("nan")
    use = m_in | m_out
    blks = blk_arr[use]
    uniq, inv = np.unique(blks, return_inverse=True)
    nb = uniq.size
    in_u, out_u = m_in[use], m_out[use]
    d_u = diff_arr[use].astype(np.float64)
    in_n = np.bincount(inv, weights=in_u.astype(np.float64), minlength=nb)
    in_s = np.bincount(inv, weights=np.where(in_u, d_u, 0.0), minlength=nb)
    out_n = np.bincount(inv, weights=out_u.astype(np.float64), minlength=nb)
    out_s = np.bincount(inv, weights=np.where(out_u, d_u, 0.0), minlength=nb)
    tin, tis = float(in_n.sum()), float(in_s.sum())
    ton, tos = float(out_n.sum()), float(out_s.sum())
    est = (tos / ton) - (tis / tin)
    loo = []
    for k in range(nb):
        ni, no = tin - in_n[k], ton - out_n[k]
        if ni > 0 and no > 0:
            loo.append(((tos - out_s[k]) / no) - ((tis - in_s[k]) / ni))
    loo = np.array(loo, dtype=np.float64)
    if loo.size < 4:
        return n_in, n_out, p_in, p_out, rat, float("nan")
    var_jk = ((loo.size - 1.0) / loo.size) * float(np.sum((loo - np.mean(loo)) ** 2))
    return n_in, n_out, p_in, p_out, rat, est / math.sqrt(max(var_jk, 1e-12))


def simulate_pedigree_roq12(obs_tracts_uhmm: list[float], obs_tracts_anc: list[float], bg_uhmm: list[list[float]], bg_anc: list[list[float]], n_sim: int = 15_000) -> list[dict]:
    """Exact Stage 3a diploid sex-specific Mendelian gene-dropping posterior for ROQ2 x ROQ12."""
    rng = np.random.default_rng(20260312)
    aut_morgans = CHR_LEN_AVG / 100.0

    def drop_meiosis(h0, h1, L: float, xo_scale: float = 1.0):
        n_xo = int(rng.poisson(L * xo_scale))
        cuts = sorted(rng.uniform(0.0, L, size=n_xo).tolist()) if n_xo > 0 else []
        cur = int(rng.integers(0, 2))
        out = []
        a = 0.0
        for b in cuts + [L]:
            src = h0 if cur == 0 else h1
            for s, e, lab in src:
                if e <= a or s >= b:
                    continue
                ns, ne = max(s, a), min(e, b)
                if out and out[-1][2] == lab and abs(out[-1][1] - ns) < 1e-12:
                    out[-1] = (out[-1][0], ne, lab)
                else:
                    out.append((ns, ne, lab))
            a = b
            cur ^= 1
        return out

    def descend(hap, steps: int, L: float, fresh_start: int):
        h = hap
        for s in range(steps):
            h = drop_meiosis(h, [(0.0, L, fresh_start + s)], L, xo_scale=1.0)
        return h

    def ibd1_segs_cm(ha, hb) -> list[float]:
        i, j = 0, 0
        segs = []
        cur_s, cur_e = None, None
        while i < len(ha) and j < len(hb):
            sa, ea, la = ha[i]
            sb, eb, lb = hb[j]
            ov_s, ov_e = max(sa, sb), min(ea, eb)
            if ov_e > ov_s and la == lb and la >= 0:
                if cur_e is not None and abs(ov_s - cur_e) < 1e-12:
                    cur_e = ov_e
                else:
                    if cur_s is not None:
                        segs.append((cur_e - cur_s) * 100.0)
                    cur_s, cur_e = ov_s, ov_e
            if ea <= eb:
                i += 1
            else:
                j += 1
        if cur_s is not None:
            segs.append((cur_e - cur_s) * 100.0)
        return segs

    models = [
        ("Degree_2_Half", 2, False, 0, 0),
        ("Degree_3_Full", 3, True, 1, 1),
        ("Degree_3_Half", 3, False, 0, 1),
        ("Degree_4_Full", 4, True, 1, 2),
        ("Degree_4_Half", 4, False, 1, 1),
        ("Degree_5_Full", 5, True, 2, 2),
        ("Degree_5_Half", 5, False, 1, 2),
        ("Degree_6_Full", 6, True, 2, 3),
        ("Degree_6_Half", 6, False, 2, 2),
        ("Degree_7_Full", 7, True, 3, 3),
        ("Unrelated_Stratum_BG", 99, False, 0, 0),
    ]
    pure_sim = {}
    for mname, deg, is_full, stA, stB in models:
        if deg == 99:
            pure_sim[mname] = [[] for _ in range(n_sim)]
            continue
        rep_segs: list[list[float]] = [[] for _ in range(n_sim)]
        tot_cm = np.zeros(n_sim, dtype=np.float64)
        for cl in aut_morgans:
            f0, f1, m0, m1 = [(0.0, cl, 1)], [(0.0, cl, 2)], [(0.0, cl, 3)], [(0.0, cl, 4)]
            for si in range(n_sim):
                if is_full:
                    sibA_p = drop_meiosis(f0, f1, cl)
                    sibA_m = drop_meiosis(m0, m1, cl)
                    sibB_p = drop_meiosis(f0, f1, cl)
                    sibB_m = drop_meiosis(m0, m1, cl)
                    hA = descend(drop_meiosis(sibA_p, sibA_m, cl), stA - 1, cl, -100)
                    hB = descend(drop_meiosis(sibB_p, sibB_m, cl), stB - 1, cl, -200)
                else:
                    sibA_p = drop_meiosis(f0, f1, cl)
                    sibB_p = drop_meiosis(f0, f1, cl)
                    hA = sibA_p if stA == 0 else descend(drop_meiosis(sibA_p, [(0.0, cl, -10)], cl), stA - 1, cl, -100)
                    hB = sibB_p if stB == 0 else descend(drop_meiosis(sibB_p, [(0.0, cl, -20)], cl), stB - 1, cl, -200)
                for seg in ibd1_segs_cm(hA, hB):
                    tot_cm[si] += seg
                    if seg >= 8.0:
                        rep_segs[si].append(seg)
        exp_cm = float(CHR_LEN_AVG.sum()) * (2.0 ** (-(deg - 1)))
        assert abs(float(tot_cm.mean()) - exp_cm) / exp_cm < 0.03, f"Gene-drop calibration fail: {mname}"
        pure_sim[mname] = rep_segs

    bw4 = np.array([35.0, 28.0, 1.8, 10.0])
    bw1 = 35.0
    rows = []
    for label, obs_trs, bg_pool in [
        ("ROQ2 x ROQ12 (uHMM)", obs_tracts_uhmm, bg_uhmm),
        ("ROQ2 x ROQ12 (ancIBD)", obs_tracts_anc, bg_anc),
    ]:
        obs8 = sum(x for x in obs_trs if x >= 8.0)
        obs12 = sum(x for x in obs_trs if x >= 12.0)
        obsn12 = sum(1 for x in obs_trs if x >= 12.0)
        obsmx = max(obs_trs) if obs_trs else 0.0
        obs_v = np.array([obs8, obs12, float(obsn12), obsmx])

        lik1, lik4, tmp_r = [], [], []
        bg_draw = rng.integers(0, len(bg_pool), size=n_sim)
        for mname, deg, _, _, _ in models:
            rsegs = pure_sim[mname]
            s8 = np.empty(n_sim)
            s12 = np.empty(n_sim)
            n12 = np.empty(n_sim)
            mx = np.empty(n_sim)
            for si in range(n_sim):
                comb = rsegs[si] + bg_pool[bg_draw[si]]
                if comb:
                    a = np.array(comb, dtype=np.float64)
                    tot8 = min(float(CHR_LEN_AVG.sum()), float(a.sum()))
                    m12 = a >= 12.0
                    s8[si] = tot8
                    s12[si] = min(tot8, float(a[m12].sum()))
                    n12[si] = float(m12.sum())
                    mx[si] = float(a.max())
                else:
                    s8[si] = s12[si] = n12[si] = mx[si] = 0.0
            d1 = (s8 - obs8) / bw1
            l1 = float(np.mean(np.exp(-0.5 * d1 * d1))) + 1e-15
            mat4 = np.stack([s8, s12, n12, mx], axis=1)
            d4 = (mat4 - obs_v[None, :]) / bw4[None, :]
            l4 = float(np.mean(np.exp(-0.5 * np.sum(d4 * d4, axis=1)))) + 1e-15
            lik1.append(l1)
            lik4.append(l4)
            tmp_r.append({
                "target": label, "model": mname, "degree": deg,
                "obs_sum8": round(obs8, 2), "obs_sum12": round(obs12, 2), "obs_n12": obsn12, "obs_max": round(obsmx, 2),
                "sim_mean_sum8": round(float(s8.mean()), 1), "sim_sd_sum8": round(float(s8.std()), 1),
            })
        # Equal prior per degree (Degrees 2..7 + Unrelated_BG = 7 degree classes)
        deg_cnt = collections.Counter(r["degree"] for r in tmp_r)
        w_pri = np.array([1.0 / deg_cnt[r["degree"]] for r in tmp_r], dtype=np.float64)
        p1 = (np.array(lik1) * w_pri)
        p1 /= p1.sum()
        p4 = (np.array(lik4) * w_pri)
        p4 /= p4.sum()
        for r, v1, v4 in zip(tmp_r, p1, p4):
            r["post_1d_eqdeg"] = round(float(v1), 4)
            r["post_4d_eqdeg"] = round(float(v4), 4)
            rows.append(r)
    return rows


def configure_storage(derived_root_override: str | None = None) -> None:
    global DERIVED_ROOT, DERIVED_S3B, LIG_DIR, TE32_H5_DIR
    DERIVED_ROOT = default_derived_root(derived_root_override)
    DERIVED_S3B = DERIVED_ROOT / "medieval_jewish_kinship_stage3b"
    TE32_H5_DIR = resolve_existing_path(
        HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5",
        DERIVED_ROOT / "te32_glimpse2" / "ancibd_h5",
    )
    for d in (WORK, OUT, B3B_DIR, FQ_DIR, BAM_DIR, MASK_DIR, G_DIR, H5_33_DIR):
        d.mkdir(parents=True, exist_ok=True)
    LIG_DIR = bind_durable_dir(DERIVED_S3B / "roq12_ligated", G_DIR / "ligated")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Stage 3b-1 & 3b-2 raw-BAM validation and ROQ12 GLIMPSE2 imputation.")
    ap.add_argument(
        "--derived-dir",
        default=None,
        help="Override durable derived_calls root (default: $DERIVED_CALLS_DIR or ~/jewish-genetics/shared_public/derived_calls).",
    )
    ap.add_argument(
        "--release-bams",
        action="store_true",
        help="Delete raw FASTQs, raw/masked BAMs, and temporary te33 H5s ONLY after durable ROQ12 ligated BCFs are verified.",
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    configure_storage(args.derived_dir)
    t0 = time.time()
    print(
        f"=== Stage 3b-1 & 3b-2: Raw-BAM Validation, ROQ12 Imputation & 3-Grave Tàrrega Pedigree "
        f"(durable={DERIVED_S3B}; release_bams={args.release_bams}) ===",
        flush=True,
    )

    # 1. Download & align Tàrrega (4 individuals) + download Erfurt BAMs (5 individuals)
    prov_rows: list[dict] = []
    bam_paths: dict[str, Path] = {}
    for sid in ("ROQ12", "ROQ7", "ROQ13", "ROQ2"):
        bam_paths[sid] = align_tarrega_bam(sid, TARREGA_RUNS[sid], prov_rows)

    for sid, study, racc, md5, url in ERFURT_BAMS:
        dest = BAM_DIR / f"{sid}.bam"
        bai = BAM_DIR / f"{sid}.bam.bai"
        n, m, s = download_file(url, dest, expected_md5=md5)
        if not bai.exists():
            run_cmd([SAMTOOLS, "index", "-@4", str(dest)])
        bam_paths[sid] = dest
        prov_rows.append({"dataset_id": f"{study}_{racc}_{sid}", "bytes": n, "sha256": s, "note": f"Erfurt pre-aligned BAM (MD5 {m})"})
        print(f"[Erfurt BAM] Ready {sid:14s} ({n/1e6:6.1f} MB, MD5 OK)", flush=True)

    pd.DataFrame(prov_rows).to_csv(OUT / "stage3b_inputs.tsv", sep="\t", index=False)

    # 2. Load 1240k autosomal + chrX variant grids from Study 3 te32 H5s (read-only!)
    print("[Grid] Loading te32 autosomal 1240k + chrX SNP grids (read-only)...", flush=True)
    grid: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    grid_meta: dict[str, tuple[np.ndarray, np.ndarray]] = {}  # (is_tv, af)
    for ch_key in [str(c) for c in range(1, 23)] + ["X"]:
        with h5py.File(str(TE32_H5_DIR / f"ch{ch_key}.h5"), "r") as hf:
            pos = hf["variants/POS"][:].astype(np.int32)
            ref = hf["variants/REF"][:].astype(str)
            alt = hf["variants/ALT"][:].astype(str)
            af = hf["variants/AF_ALL"][:].astype(np.float32)
            is_tv = np.array([({r, a} not in ({"A", "G"}, {"C", "T"})) for r, a in zip(ref, alt)], dtype=bool)
            grid[ch_key] = (pos, ref, alt)
            grid_meta[ch_key] = (is_tv, af)

    # 3. BAM QC, empirical damage, & direct male/female chrX contamination audit across all 9 BAMs
    qc_tsv = OUT / "stage3b_bam_qc_and_chrx_contam.tsv"
    if qc_tsv.exists() and qc_tsv.stat().st_size > 200:
        print("[QC & chrX Contam] Reusing completed stage3b_bam_qc_and_chrx_contam.tsv...", flush=True)
        qc_rows = pd.read_csv(qc_tsv, sep="\t").to_dict(orient="records")
    else:
        print("[QC & chrX Contam] Profiling all 9 BAMs...", flush=True)
        x_pos, x_ref, x_alt = grid["X"]
        x_tv, x_af = grid_meta["X"]
        qc_rows = []
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(qc_damage_and_chrx_contam, sid, bp, x_pos, x_ref, x_alt, x_af, x_tv): sid for sid, bp in bam_paths.items()}
            for fut in as_completed(futs):
                row = fut.result()
                qc_rows.append(row)
                print(
                    f"  [QC] {row['sample_id']:14s} sex={row['sex_obs']} cov={row['aut_cov_est']:.3f}x "
                    f"5'CT={row['ct_5p_pos1_pct']:.1f}% 3'GA={row['ga_3p_pos1_pct']:.1f}% "
                    f"chrX_dp2={row['chrx_dp2_sites_all']} p_disc={row['chrx_p_disc_all']} "
                    f"male_contam_all={row['male_chrx_contam_mom_all_pct']}% tv={row['male_chrx_contam_mom_tv_pct']}%",
                    flush=True,
                )
        qc_rows.sort(key=lambda r: r["sample_id"])
        pd.DataFrame(qc_rows).to_csv(qc_tsv, sep="\t", index=False)
    qc_map = {r["sample_id"]: r for r in qc_rows}

    # 4. Stage 3b-1: Terminal-mask ROQ12.bam & run GLIMPSE2 imputation across chr1-22 + chrX
    r12_qc = qc_map["ROQ12"]
    c1, c2 = r12_qc["ct_5p_pos1_pct"], r12_qc["ct_5p_pos2_pct"]
    g1, g2 = r12_qc["ga_3p_pos1_pct"], r12_qc["ga_3p_pos2_pct"]
    trim_r12 = 0 if max(c1, g1) <= 1.5 else (2 if max(c2, g2) < 2.0 else 5)
    print(f"[ROQ12] Terminal masking trim_bp={trim_r12} (5'CT={c1}%/{c2}%, 3'GA={g1}%/{g2}%) -> GLIMPSE2...", flush=True)
    roq12_masked = mask_bam_ends(bam_paths["ROQ12"], MASK_DIR / "ROQ12.masked.bam", trim_r12)
    impute_roq12_glimpse2(roq12_masked)

    # Build temporary te33 H5s (ROQ12 appended onto read-only te32 H5)
    print("[ROQ12 H5] Building temporary te33 H5s (chr1-22 + chrX)...", flush=True)
    imp_qc_rows = []
    with ProcessPoolExecutor(max_workers=6) as ex:
        for ch_key, matched, f99, minfo in ex.map(build_te33_h5_one, [str(c) for c in range(1, 23)] + ["X"]):
            imp_qc_rows.append({"chrom": ch_key, "n_matched_snps": matched, "frac_gp99": round(f99, 4), "mean_info": round(minfo, 4)})
    # Validate ROQ12 imputed GT concordance against raw un-imputed AADR 2M calls (polarity-aligned via AADR_2M_SNP)
    with np.load(str(ROQ_NPZ), allow_pickle=True) as rz:
        r_ids = [str(x) for x in rz["individuals"]]
        r12_raw = rz["merged_geno"][r_ids.index("ROQ12")]
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        t1_ch = t1["chrom"].astype(np.int16)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_tv = t1["is_tv"].astype(bool)
        t1_ix = t1["ix"].astype(np.int64)

    need_ix = set(int(t1_ix[j]) for j in np.flatnonzero(r12_raw != 3))
    aadr_al = {}
    with AADR_2M_SNP.open("r", encoding="utf-8") as f:
        for sidx, line in enumerate(f):
            if sidx in need_ix:
                p = line.split()
                aadr_al[sidx] = (p[4], p[5])  # A1=2, A2=0 in EIGENSTRAT

    n_conc_all = n_hit_all = n_conc_tv = n_hit_tv = 0
    for ch in range(1, 23):
        m_c = np.flatnonzero((t1_ch == ch) & (r12_raw != 3))
        with h5py.File(str(H5_33_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            ref_h = hf["variants/REF"][:].astype(str)
            alt_h = hf["variants/ALT"][:].astype(str)
            gp = hf["calldata/GP"][:, -1, :]  # ROQ12 is last sample
        p2i = {int(pos[i]): i for i in range(pos.size)}
        for j in m_c.tolist():
            idx = p2i.get(int(t1_bp[j]))
            if idx is None:
                continue
            g_imp = gp[idx]
            if np.max(g_imp) < 0.99:
                continue
            a1, a2 = aadr_al[int(t1_ix[j])]
            obs_base = a1 if r12_raw[j] == 2 else a2
            if obs_base == ref_h[idx]:
                gv_vcf = 0
            elif obs_base == alt_h[idx]:
                gv_vcf = 2
            else:
                continue
            call_imp = int(np.argmax(g_imp))
            ok = (call_imp == 1) or (call_imp == gv_vcf)
            n_hit_all += 1
            if ok:
                n_conc_all += 1
            if t1_tv[j]:
                n_hit_tv += 1
                if ok:
                    n_conc_tv += 1
    aut_f99 = float(np.mean([r["frac_gp99"] for r in imp_qc_rows if r["chrom"] != "X"]))
    x_f99 = float([r["frac_gp99"] for r in imp_qc_rows if r["chrom"] == "X"][0])
    conc_all = n_conc_all / max(1, n_hit_all)
    conc_tv = n_conc_tv / max(1, n_hit_tv)
    imp_qc_rows.append({
        "chrom": "SUMMARY_AUT",
        "n_matched_snps": sum(r["n_matched_snps"] for r in imp_qc_rows if r["chrom"] != "X"),
        "frac_gp99": round(aut_f99, 4),
        "mean_info": round(float(np.nanmean([r["mean_info"] for r in imp_qc_rows if r["chrom"] != "X"])), 4),
    })
    imp_qc_rows.append({
        "chrom": "RAW_CONCORDANCE_GP99",
        "n_matched_snps": n_hit_all,
        "frac_gp99": round(conc_all, 5),
        "mean_info": round(conc_tv, 5),
    })
    pd.DataFrame(imp_qc_rows).to_csv(OUT / "stage3b_roq12_imputation_qc.tsv", sep="\t", index=False)
    print(
        f"[ROQ12 QC] aut GP>=0.99={aut_f99*100:.1f}%, chrX GP>=0.99={x_f99*100:.1f}%, "
        f"raw-call concordance={conc_all*100:.2f}% (n={n_hit_all:,}), TV={conc_tv*100:.2f}% (n={n_hit_tv:,})",
        flush=True,
    )

    # 5. Run official ancIBD + uHMM (autosomes + chrX) for ROQ12 x all 32 te32 genomes!
    with h5py.File(str(H5_33_DIR / "ch22.h5"), "r") as hf:
        s33 = [x.decode() if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
    s32 = [s for s in s33 if s != "ROQ12"]
    r12_pairs = [("ROQ12", s) for s in s32]

    print(f"[ancIBD] Running official ancIBD for ROQ12 x {len(s32)} te32 genomes across chr1-22...", flush=True)
    anc_segs_r12: dict[str, list[tuple]] = collections.defaultdict(list)
    with ProcessPoolExecutor(max_workers=6) as ex:
        for ch, df in ex.map(run_ancibd_roq12_one_chr, [(c, s33, r12_pairs) for c in range(1, 23)]):
            if df is not None and len(df) > 0:
                for _, r in df.iterrows():
                    other = str(r["iid2"]) if str(r["iid1"]) == "ROQ12" else str(r["iid1"])
                    anc_segs_r12[other].append((
                        ch, float(r["StartM"]) * 100.0, float(r["EndM"]) * 100.0,
                        int(r["StartBP"]), int(r["EndBP"]), float(r["lengthM"]) * 100.0,
                        float(r.get("lengthM_ibd2", 0.0)) * 100.0 if "lengthM_ibd2" in r else 0.0,
                    ))

    # uHMM (autosomes, LD-thinned >= 0.05 cM, 1000G MED AF -> exact Stage 3a setup!) + GP>=0.99 IBS0
    print("[uHMM] Running unphased GP-Cotterman uHMM (autosomes + chrX) for ROQ12 x all 32 te32...", flush=True)
    uhmm_tracts_r12: dict[str, list[tuple]] = collections.defaultdict(list)
    ibs0_in_r12 = {s: [0, 0] for s in s32}
    ibs0_out_r12 = {s: [0, 0] for s in s32}

    # Load sex map for te32 from roster
    ros_df = pd.read_csv(OUT / "historical_roster.tsv", sep="\t").set_index("genetic_id")
    sex_all = {}
    for s in s33:
        if s in SEX_KNOWN:
            sex_all[s] = SEX_KNOWN[s]
        elif s in ros_df.index:
            sex_all[s] = str(ros_df.loc[s, "sex"])
        else:
            sex_all[s] = "F"

    for ch in range(1, 23):
        with h5py.File(str(H5_33_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:].astype(np.float64) * 100.0
            af = hf["variants/AF_ALL"][:].astype(np.float64)
            gp = hf["calldata/GP"][:].astype(np.float64)
        # LD thin >= 0.05 cM
        keep = []
        last_cm = -1e9
        for i in range(cm.size):
            if 0.02 <= af[i] <= 0.98 and (cm[i] - last_cm) >= 0.05:
                keep.append(i)
                last_cm = cm[i]
        keep = np.array(keep, dtype=np.int64)
        cm_k, pos_k, af_k, gp_k = cm[keep], pos[keep], af[keep], gp[keep]
        d_m = np.diff(cm_k) / 100.0
        gp_r12_k = gp_k[:, -1, :]

        # Full-res GP>=0.99 for IBS0
        gp_r12_full = gp[:, -1, :]
        ok_r12 = np.max(gp_r12_full, axis=1) >= 0.99
        arg_r12 = np.argmax(gp_r12_full, axis=1)

        for idx_o, other in enumerate(s32):
            ll = cotterman_loglik(gp_r12_k, gp_k[:, idx_o, :], af_k, eps=0.005)
            post = forward_backward(ll, d_m, rate_out=3.0)
            trs = extract_tracts(cm_k, pos_k, post[:, 1] + post[:, 2], thresh=0.5, min_cm=8.0)
            in_m = np.zeros(pos.size, dtype=bool)
            for sc, ec, sbp, ebp, lcm in trs:
                uhmm_tracts_r12[other].append((ch, sc, ec, sbp, ebp, lcm))
                in_m |= (pos >= sbp) & (pos <= ebp)
            gp_o = gp[:, idx_o, :]
            ok_b = ok_r12 & (np.max(gp_o, axis=1) >= 0.99)
            arg_o = np.argmax(gp_o, axis=1)
            opp = ok_b & (((arg_r12 == 0) & (arg_o == 2)) | ((arg_r12 == 2) & (arg_o == 0)))
            ibs0_in_r12[other][0] += int((ok_b & in_m).sum())
            ibs0_in_r12[other][1] += int((opp & in_m).sum())
            ibs0_out_r12[other][0] += int((ok_b & (~in_m)).sum())
            ibs0_out_r12[other][1] += int((opp & (~in_m)).sum())

    # chrX uHMM + IBS0 for ROQ12 (F) x all 32 te32
    chrx_r12_res = {}
    with h5py.File(str(H5_33_DIR / "chX.h5"), "r") as hf:
        pos_x = hf["variants/POS"][:]
        cm_x = hf["variants/MAP"][:].astype(np.float64) * 100.0
        af_x = hf["variants/AF_ALL"][:].astype(np.float64)
        gp_x = hf["calldata/GP"][:].astype(np.float64)
    keep_x = []
    last_cm = -1e9
    for i in range(cm_x.size):
        if 0.02 <= af_x[i] <= 0.98 and (cm_x[i] - last_cm) >= 0.05:
            keep_x.append(i)
            last_cm = cm_x[i]
    keep_x = np.array(keep_x, dtype=np.int64)
    cmx_k, posx_k, afx_k, gpx_k = cm_x[keep_x], pos_x[keep_x], af_x[keep_x], gp_x[keep_x]
    dx_m = np.diff(cmx_k) / 100.0
    ok_r12_x = np.max(gp_x[:, -1, :], axis=1) >= 0.99
    arg_r12_x = np.argmax(gp_x[:, -1, :], axis=1)

    for idx_o, other in enumerate(s32):
        llx = cotterman_loglik_chrx(gpx_k[:, -1, :], gpx_k[:, idx_o, :], "F", sex_all[other], afx_k, eps=0.005)
        px = forward_backward(llx, dx_m, rate_out=3.0)
        trx = extract_tracts(cmx_k, posx_k, px[:, 1], thresh=0.5, min_cm=8.0)
        in_x = np.zeros(pos_x.size, dtype=bool)
        for _, _, sbp, ebp, _ in trx:
            in_x |= (pos_x >= sbp) & (pos_x <= ebp)
        ok_b = ok_r12_x & (np.max(gp_x[:, idx_o, :], axis=1) >= 0.99)
        arg_o = np.argmax(gp_x[:, idx_o, :], axis=1)
        opp = ok_b & (((arg_r12_x == 0) & (arg_o == 2)) | ((arg_r12_x == 2) & (arg_o == 0)))
        n_in, o_in = int((ok_b & in_x).sum()), int((opp & in_x).sum())
        n_out, o_out = int((ok_b & (~in_x)).sum()), int((opp & (~in_x)).sum())
        chrx_r12_res[other] = {
            "chrx_sum8": round(sum(t[4] for t in trx), 2),
            "chrx_max": round(max((t[4] for t in trx), default=0.0), 2),
            "chrx_n8": len(trx),
            "chrx_n_gp99_in": n_in,
            "chrx_ibs0_in": round(o_in / n_in, 5) if n_in > 0 else np.nan,
            "chrx_ibs0_out": round(o_out / n_out, 5) if n_out > 0 else np.nan,
            "chrx_tracts_list": trx,
            "chrx_tracts_str": ";".join(f"{t[2]/1e6:.1f}-{t[3]/1e6:.1f}Mb({t[4]:.1f}cM)" for t in trx),
        }

    # Save ROQ12 x te32 summary & detailed tracts
    r12_all_rows = []
    r12_tract_rows = []
    for other in s32:
        asegs = [t for t in anc_segs_r12[other] if t[5] >= 8.0]
        utrs = uhmm_tracts_r12[other]
        n_in, o_in = ibs0_in_r12[other]
        n_out, o_out = ibs0_out_r12[other]
        cx = chrx_r12_res[other]
        r12_all_rows.append({
            "iid1": "ROQ12", "iid2": other, "sex2": sex_all[other],
            "ancibd_sum8": round(sum(t[5] for t in asegs), 2),
            "ancibd_sum12": round(sum(t[5] for t in asegs if t[5] >= 12.0), 2),
            "ancibd_n8": len(asegs),
            "ancibd_max": round(max((t[5] for t in asegs), default=0.0), 2),
            "uhmm_sum8": round(sum(t[5] for t in utrs), 2),
            "uhmm_sum12": round(sum(t[5] for t in utrs if t[5] >= 12.0), 2),
            "uhmm_n8": len(utrs),
            "uhmm_max": round(max((t[5] for t in utrs), default=0.0), 2),
            "aut_gp99_in": n_in,
            "aut_ibs0_in": round(o_in / n_in, 5) if n_in > 0 else np.nan,
            "aut_ibs0_out": round(o_out / n_out, 5) if n_out > 0 else np.nan,
            "chrx_uhmm_sum8": cx["chrx_sum8"],
            "chrx_uhmm_max": cx["chrx_max"],
            "chrx_n_gp99_in": cx["chrx_n_gp99_in"],
            "chrx_ibs0_in": cx["chrx_ibs0_in"],
            "chrx_ibs0_out": cx["chrx_ibs0_out"],
            "chrx_tracts": cx["chrx_tracts_str"],
        })
        if other in ("ROQ2", "ROQ13", "ROQ3", "ROQ1", "ROQ4", "ROQ5", "ROQ7") or sum(t[5] for t in asegs) >= 20.0 or sum(t[5] for t in utrs) >= 40.0:
            for t in utrs:
                r12_tract_rows.append({"caller": "uHMM", "iid1": "ROQ12", "iid2": other, "chrom": str(t[0]), "start_cm": round(t[1], 2), "end_cm": round(t[2], 2), "start_bp": t[3], "end_bp": t[4], "len_cm": round(t[5], 2)})
            for t in asegs:
                r12_tract_rows.append({"caller": "ancIBD", "iid1": "ROQ12", "iid2": other, "chrom": str(t[0]), "start_cm": round(t[1], 2), "end_cm": round(t[2], 2), "start_bp": t[3], "end_bp": t[4], "len_cm": round(t[5], 2)})
            for t in cx["chrx_tracts_list"]:
                r12_tract_rows.append({"caller": "uHMM_chrX", "iid1": "ROQ12", "iid2": other, "chrom": "X", "start_cm": round(t[0], 2), "end_cm": round(t[1], 2), "start_bp": t[2], "end_bp": t[3], "len_cm": round(t[4], 2)})

    r12_all_rows.sort(key=lambda r: (-r["ancibd_sum8"], -r["uhmm_sum8"]))
    pd.DataFrame(r12_all_rows).to_csv(OUT / "stage3b_roq12_te32_ibd_allpairs.tsv", sep="\t", index=False)
    pd.DataFrame(r12_tract_rows).to_csv(OUT / "stage3b_roq12_tracts.tsv", sep="\t", index=False)
    print("Top ROQ12 x te32 imputed pairs:", flush=True)
    for r in r12_all_rows[:8]:
        print(
            f"  ROQ12 x {r['iid2']:13s}: ancIBD={r['ancibd_sum8']:6.1f} cM ({r['ancibd_n8']} tr, max {r['ancibd_max']:.1f}) | "
            f"uHMM={r['uhmm_sum8']:6.1f} cM (IBS0={r['aut_ibs0_in']}/{r['aut_ibs0_out']}) | chrX={r['chrx_uhmm_sum8']:.1f} cM (IBS0={r['chrx_ibs0_in']})",
            flush=True,
        )

    # 6. Empirical-background-calibrated pedigree posterior for ROQ2 x ROQ12 + 3-grave Tàrrega topology test!
    # Reconstruct exact unrelated Tarrega_All background lists from stage3a_te32_uhmm_allpairs.tsv + ancIBD Study 5
    df3a = pd.read_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t")
    tar_unrel = df3a[
        df3a["stratum_pair"].isin(["Tarrega_Iberian_x_Tarrega_Iberian", "Tarrega_Iberian_x_Tarrega_West", "Tarrega_West_x_Tarrega_West"])
        & (~((df3a["iid1"].isin(["ROQ2", "ROQ13"])) & (df3a["iid2"].isin(["ROQ2", "ROQ13"]))))
    ]
    # Approximate tract lists from sum8/n8 for background draw (exact match to Stage 3a distribution)
    bg_uhmm = []
    bg_anc = []
    for _, r in tar_unrel.iterrows():
        n_u = int(r["uhmm_n8"])
        bg_uhmm.append([float(r["uhmm_sum8"]) / n_u] * n_u if n_u > 0 else [])
        n_a = int(r["ancibd_n8"])
        bg_anc.append([float(r["ancibd_sum8"]) / n_a] * n_a if n_a > 0 else [])

    ped_r12_rows = simulate_pedigree_roq12(
        [t[5] for t in uhmm_tracts_r12["ROQ2"]],
        [t[5] for t in anc_segs_r12["ROQ2"] if t[5] >= 8.0],
        bg_uhmm, bg_anc, n_sim=15_000,
    )
    pd.DataFrame(ped_r12_rows).to_csv(OUT / "stage3b_roq2_roq12_pedigree.tsv", sep="\t", index=False)

    # 3-grave Tàrrega parental-side test on ROQ2 (ROQ2 x ROQ13 vs ROQ2 x ROQ12 tract overlap & allele phase!)
    df3a_tr = pd.read_csv(OUT / "stage3a_candidate_tracts_detail.tsv", sep="\t")
    r2_r13_trs = df3a_tr[((df3a_tr["iid1"] == "ROQ2") & (df3a_tr["iid2"] == "ROQ13")) | ((df3a_tr["iid1"] == "ROQ13") & (df3a_tr["iid2"] == "ROQ2"))]
    r2_r12_trs = uhmm_tracts_r12["ROQ2"]
    ov_intervals = []
    tot_ov_cm = 0.0
    for _, r in r2_r13_trs.iterrows():
        c13, s13, e13, bp13_s, bp13_e = int(r["ch"]), float(r["start_cm"]), float(r["end_cm"]), int(r["start_bp"]), int(r["end_bp"])
        for c12, s12, e12, bp12_s, bp12_e, _ in r2_r12_trs:
            if c12 == c13:
                os_cm, oe_cm = max(s13, s12), min(e13, e12)
                if oe_cm > os_cm:
                    tot_ov_cm += (oe_cm - os_cm)
                    ov_intervals.append((c13, max(bp13_s, bp12_s), min(bp13_e, bp12_e), oe_cm - os_cm))

    # At overlapping ROQ2-heterozygous SNPs (ROQ2 GP_het>=0.99 & ROQ12 hom GP>=0.95 & ROQ13 hom GP>=0.95),
    # test if ROQ12 and ROQ13 carry the SAME allele (same parental side of ROQ2) or OPPOSITE alleles (opposite parental sides!)
    n_ov_het = n_same_al = n_opp_al = 0
    for ch_o, b_s, b_e, _ in ov_intervals:
        with h5py.File(str(H5_33_DIR / f"ch{ch_o}.h5"), "r") as hf:
            s_here = [x.decode() if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
            i2, i13, i12 = s_here.index("ROQ2"), s_here.index("ROQ13"), s_here.index("ROQ12")
            pos = hf["variants/POS"][:]
            m = (pos >= b_s) & (pos <= b_e)
            gp = hf["calldata/GP"][m]
        het2 = gp[:, i2, 1] >= 0.99
        h13_0, h13_2 = gp[:, i13, 0] >= 0.95, gp[:, i13, 2] >= 0.95
        h12_0, h12_2 = gp[:, i12, 0] >= 0.95, gp[:, i12, 2] >= 0.95
        both_hom = het2 & (h13_0 | h13_2) & (h12_0 | h12_2)
        n_ov_het += int(both_hom.sum())
        n_same_al += int((both_hom & ((h13_0 & h12_0) | (h13_2 & h12_2))).sum())
        n_opp_al += int((both_hom & ((h13_0 & h12_2) | (h13_2 & h12_0))).sum())

    r12_r2_row = [r for r in r12_all_rows if r["iid2"] == "ROQ2"][0]
    r12_r13_row = [r for r in r12_all_rows if r["iid2"] == "ROQ13"][0]
    topo_rows = [
        {"metric": "ROQ2_x_ROQ13_aut_uHMM_cM", "value": "332.96", "note": "FS 166 (M, mt U4a2, Y E-CTS9507) x FS 54 (F, mt H1bo)"},
        {"metric": "ROQ2_x_ROQ13_chrX_uHMM_cM", "value": "29.85", "note": "IBS0=0.00052 (3/5,811) -> ROQ13 is on ROQ2's MATERNAL side"},
        {"metric": "ROQ2_x_ROQ12_aut_ancIBD_cM", "value": str(r12_r2_row["ancibd_sum8"]), "note": f"{r12_r2_row['ancibd_n8']} tracts, max {r12_r2_row['ancibd_max']} cM"},
        {"metric": "ROQ2_x_ROQ12_aut_uHMM_cM", "value": str(r12_r2_row["uhmm_sum8"]), "note": f"{r12_r2_row['uhmm_n8']} tracts, max {r12_r2_row['uhmm_max']} cM, IBS0={r12_r2_row['aut_ibs0_in']}/{r12_r2_row['aut_ibs0_out']}"},
        {"metric": "ROQ2_x_ROQ12_chrX_uHMM_cM", "value": str(r12_r2_row["chrx_uhmm_sum8"]), "note": f"IBS0={r12_r2_row['chrx_ibs0_in']}/{r12_r2_row['chrx_ibs0_out']}; tracts={r12_r2_row['chrx_tracts']}"},
        {"metric": "ROQ12_x_ROQ13_aut_ancIBD_cM", "value": str(r12_r13_row["ancibd_sum8"]), "note": f"FS 164 (F, mt K1a1b1a) x FS 54 (F, mt H1bo)"},
        {"metric": "ROQ12_x_ROQ13_aut_uHMM_cM", "value": str(r12_r13_row["uhmm_sum8"]), "note": f"IBS0={r12_r13_row['aut_ibs0_in']}/{r12_r13_row['aut_ibs0_out']}"},
        {"metric": "ROQ12_x_ROQ13_chrX_uHMM_cM", "value": str(r12_r13_row["chrx_uhmm_sum8"]), "note": f"IBS0={r12_r13_row['chrx_ibs0_in']}/{r12_r13_row['chrx_ibs0_out']}"},
        {"metric": "ROQ2_overlap_R12_and_R13_cM", "value": f"{tot_ov_cm:.2f}", "note": f"{len(ov_intervals)} overlapping autosomal intervals on ROQ2"},
        {"metric": "ROQ2_het_overlap_same_vs_opp_hom", "value": f"{n_same_al}/{n_opp_al} (n={n_ov_het})", "note": "At ROQ2-het sites inside overlap: high opp = opposite parental sides; high same = same side"},
    ]
    pd.DataFrame(topo_rows).to_csv(OUT / "stage3b_tarrega_3grave_topology.tsv", sep="\t", index=False)

    # 7. Direct Read-Level Ancient-DNA Damage Stratification & Multi-Read BAM IBS0 Audit across ALL 5 pairs!
    print("[BAM Pileup] Single-pass stratified pileups across all 9 unmasked BAMs (4 workers)...", flush=True)
    t_pil = time.time()
    bam_cnts: dict[str, dict[str, np.ndarray]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for sid, out_d in ex.map(pileup_bam_on_grid, [(sid, bp, grid) for sid, bp in bam_paths.items()]):
            bam_cnts[sid] = out_d
            tot_cov_snps = sum(int(((out_d[str(c)][:, 0] + out_d[str(c)][:, 1]) > 0).sum()) for c in range(1, 23))
            tot_dmg_snps = sum(int(((out_d[str(c)][:, 2] + out_d[str(c)][:, 3]) > 0).sum()) for c in range(1, 23))
            print(f"  [Pileup] {sid:14s}: {tot_cov_snps:7,} aut 1240k SNPs covered ({tot_dmg_snps:6,} with damaged reads)", flush=True)
    print(f"[BAM Pileup] Completed all 9 BAMs in {time.time()-t_pil:.1f}s", flush=True)

    # Assemble target tract intervals for the 5 Stage 3b pairs
    def get_stage3a_aut_tracts(a: str, b: str) -> dict[str, list[tuple[int, int]]]:
        sub = df3a_tr[((df3a_tr["iid1"] == a) & (df3a_tr["iid2"] == b)) | ((df3a_tr["iid1"] == b) & (df3a_tr["iid2"] == a))]
        d = collections.defaultdict(list)
        for _, r in sub.iterrows():
            d[str(int(r["ch"]))].append((int(r["start_bp"]), int(r["end_bp"])))
        return d

    r2_r12_aut_tr = collections.defaultdict(list)
    for c, _, _, sbp, ebp, _ in uhmm_tracts_r12["ROQ2"]:
        r2_r12_aut_tr[str(c)].append((sbp, ebp))

    audit_specs = [
        ("ROQ2_x_ROQ13_aut", "ROQ2", "ROQ13", "AUT", get_stage3a_aut_tracts("ROQ2", "ROQ13")),
        ("ROQ2_x_ROQ13_chrX", "ROQ2", "ROQ13", "X", {"X": [(106_900_000, 118_200_000), (123_600_000, 139_300_000)]}),
        ("ROQ2_x_ROQ12_aut_uHMM", "ROQ2", "ROQ12", "AUT", r2_r12_aut_tr),
        ("ROQ2_x_ROQ12_aut_pHMM3", "ROQ2", "ROQ12", "AUT", {"10": [(25_100_000, 99_100_000)], "15": [(27_800_000, 86_400_000)], "20": [(5_200_000, 55_700_000)]}),
        ("I13863_x_I14851_aut", "I13863.AG.TW", "I14851.AG", "AUT", get_stage3a_aut_tracts("I13863.AG.TW", "I14851.AG")),
        ("I14741_x_I14903_aut", "I14741.AG.TW", "I14903.AG", "AUT", get_stage3a_aut_tracts("I14741.AG.TW", "I14903.AG")),
        ("ROQ7_x_I14736_chrX", "ROQ7", "I14736.AG", "X", {"X": [(128_000_000, 142_500_000)]}),
        ("ROQ7_x_I14736_aut", "ROQ7", "I14736.AG", "AUT", get_stage3a_aut_tracts("ROQ7", "I14736.AG")),
    ]
    if chrx_r12_res["ROQ2"]["chrx_tracts_list"]:
        audit_specs.append(("ROQ2_x_ROQ12_chrX", "ROQ2", "ROQ12", "X", {"X": [(t[2], t[3]) for t in chrx_r12_res["ROQ2"]["chrx_tracts_list"]]}))

    bam_audit_rows = []
    for label, sa, sb, domain, tr_dict in audit_specs:
        ch_list = [str(c) for c in range(1, 23)] if domain == "AUT" else ["X"]
        ca_all, cb_all, tv_all, in_all, blk_all = [], [], [], [], []
        for ci, ck in enumerate(ch_list):
            pos, _, _ = grid[ck]
            tv, _ = grid_meta[ck]
            in_c = np.zeros(pos.size, dtype=bool)
            for sbp, ebp in tr_dict.get(ck, []):
                in_c |= (pos >= sbp) & (pos <= ebp)
            ca_all.append(bam_cnts[sa][ck])
            cb_all.append(bam_cnts[sb][ck])
            tv_all.append(tv)
            in_all.append(in_c)
            blk_all.append((ci + 1) * 1000 + (pos // 5_000_000))
        ca = np.concatenate(ca_all, axis=0)
        cb = np.concatenate(cb_all, axis=0)
        tv = np.concatenate(tv_all, axis=0)
        in_m = np.concatenate(in_all, axis=0)
        blk = np.concatenate(blk_all, axis=0)

        # Pairwise allele mismatch probability between read pools A and B:
        # E[mismatch of 1 random read from A vs 1 random read from B] = (rA*aB + aA*rB) / (dpA * dpB)
        # Deterministic, zero random-draw noise, exact expectation of pseudo-haploid mismatch!
        ra_t2, aa_t2, ra_dm, aa_dm, ra_un, aa_un = [ca[:, k].astype(np.float64) for k in range(6)]
        rb_t2, ab_t2, rb_dm, ab_dm, rb_un, ab_un = [cb[:, k].astype(np.float64) for k in range(6)]
        dpa_t2, dpb_t2 = ra_t2 + aa_t2, rb_t2 + ab_t2
        dpa_dm, dpb_dm = ra_dm + aa_dm, rb_dm + ab_dm
        dpa_un, dpb_un = ra_un + aa_un, rb_un + ab_un

        strata = [
            ("ALL_TRIM2", dpa_t2 > 0, dpb_t2 > 0, ra_t2, aa_t2, rb_t2, ab_t2, np.ones_like(tv)),
            ("ALL_TRIM2_TV", dpa_t2 > 0, dpb_t2 > 0, ra_t2, aa_t2, rb_t2, ab_t2, tv),
            ("DAMAGED_ANY", ((dpa_dm > 0) & (dpb_t2 > 0)) | ((dpa_t2 > 0) & (dpb_dm > 0)),
             np.ones_like(tv),
             np.where(dpa_dm > 0, ra_dm, ra_t2), np.where(dpa_dm > 0, aa_dm, aa_t2),
             np.where(dpb_dm > 0, rb_dm, rb_t2), np.where(dpb_dm > 0, ab_dm, ab_t2), np.ones_like(tv)),
            ("DAMAGED_ANY_TV", ((dpa_dm > 0) & (dpb_t2 > 0)) | ((dpa_t2 > 0) & (dpb_dm > 0)),
             np.ones_like(tv),
             np.where(dpa_dm > 0, ra_dm, ra_t2), np.where(dpa_dm > 0, aa_dm, aa_t2),
             np.where(dpb_dm > 0, rb_dm, rb_t2), np.where(dpb_dm > 0, ab_dm, ab_t2), tv),
            ("DAMAGED_BOTH", dpa_dm > 0, dpb_dm > 0, ra_dm, aa_dm, rb_dm, ab_dm, np.ones_like(tv)),
            ("UNDAMAGED_BOTH", dpa_un > 0, dpb_un > 0, ra_un, aa_un, rb_un, ab_un, np.ones_like(tv)),
        ]
        for st_name, ma, mb, r1, a1, r2, a2, fmask in strata:
            ok = ma & mb & fmask
            d1 = r1 + a1
            d2 = r2 + a2
            ok &= (d1 > 0) & (d2 > 0)
            idx = np.flatnonzero(ok)
            if idx.size < 20:
                continue
            p_mis = (r1[idx] * a2[idx] + a1[idx] * r2[idx]) / (d1[idx] * d2[idx])
            n_in, n_out, pin, pout, rat, z = block_jk_diff_z(in_m[idx], ~in_m[idx], p_mis, blk[idx])
            bam_audit_rows.append({
                "pair_audit": label, "iid1": sa, "iid2": sb, "domain": domain, "stratum": st_name,
                "metric_type": "READ_P0",
                "n_in": n_in, "n_out": n_out,
                "val_in": round(pin, 5) if np.isfinite(pin) else np.nan,
                "val_out": round(pout, 5) if np.isfinite(pout) else np.nan,
                "ratio_in_out": round(rat, 4) if np.isfinite(rat) else np.nan,
                "Z_jk_5Mb": round(z, 2) if np.isfinite(z) else np.nan,
            })

        # Direct Multi-Read BAM-Level Diploid/Haploid IBS0 (zero imputation!)
        # For autosomal or FxF: require dp>=2 unanimous reads in BOTH individuals
        # For MxF chrX (ROQ2/ROQ7 male, ROQ13/I14736/ROQ12 female): male dp>=1 (and dp>=2) unanimous vs female dp>=2 unanimous!
        min_dp_a = 1 if (domain == "X" and SEX_KNOWN.get(sa) == "M") else 2
        min_dp_b = 1 if (domain == "X" and SEX_KNOWN.get(sb) == "M") else 2
        for mname, tv_only, mda, mdb in [
            ("BAM_IBS0_ALL", False, min_dp_a, min_dp_b),
            ("BAM_IBS0_TV", True, min_dp_a, min_dp_b),
            ("BAM_IBS0_DP2_ALL", False, 2, 2),
        ]:
            hom_a_ref = (ra_t2 >= mda) & (aa_t2 == 0)
            hom_a_alt = (aa_t2 >= mda) & (ra_t2 == 0)
            hom_b_ref = (rb_t2 >= mdb) & (ab_t2 == 0)
            hom_b_alt = (ab_t2 >= mdb) & (rb_t2 == 0)
            ok_hom = (hom_a_ref | hom_a_alt) & (hom_b_ref | hom_b_alt)
            if tv_only:
                ok_hom &= tv
            # Note: evaluate IBS0 across ALL sites covered at depth >= (mda, mdb) (including hets in denominator!)
            ok_dp = (dpa_t2 >= mda) & (dpb_t2 >= mdb) & (tv if tv_only else np.ones_like(tv))
            opp = ok_hom & ((hom_a_ref & hom_b_alt) | (hom_a_alt & hom_b_ref))
            idx = np.flatnonzero(ok_dp)
            if idx.size < 20:
                continue
            opp_f = opp[idx].astype(np.float64)
            n_in, n_out, pin, pout, rat, z = block_jk_diff_z(in_m[idx], ~in_m[idx], opp_f, blk[idx])
            bam_audit_rows.append({
                "pair_audit": label, "iid1": sa, "iid2": sb, "domain": domain, "stratum": mname,
                "metric_type": f"IBS0_dp{mda}x{mdb}",
                "n_in": n_in, "n_out": n_out,
                "val_in": round(pin, 5) if np.isfinite(pin) else np.nan,
                "val_out": round(pout, 5) if np.isfinite(pout) else np.nan,
                "ratio_in_out": round(rat, 4) if np.isfinite(rat) else np.nan,
                "Z_jk_5Mb": round(z, 2) if np.isfinite(z) else np.nan,
            })

    pd.DataFrame(bam_audit_rows).to_csv(OUT / "stage3b_bam_damage_ibs0_audit.tsv", sep="\t", index=False)

    # 8. Verify durable ROQ12 ligated BCFs in derived_calls/ before optionally releasing temporary raw FASTQs/BAMs/te33 H5s
    roq12_bcfs = [LIG_DIR / f"roq12.chr{ch}.bcf" for ch in [str(c) for c in range(1, 23)] + ["X"]]
    release_inputs_if_verified(
        release_enabled=args.release_bams,
        raw_paths=[FQ_DIR, BAM_DIR, MASK_DIR, H5_33_DIR],
        durable_root=DERIVED_ROOT,
        cohort_dir=DERIVED_S3B,
        required_derived=roq12_bcfs,
        origin="medieval_jewish_kinship_stage3b",
        label="ROQ12",
    )
    print(f"=== Stage 3b-1 & 3b-2 DONE in {(time.time()-t0)/60:.1f} min ===", flush=True)


if __name__ == "__main__":
    main()
