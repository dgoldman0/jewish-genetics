#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4d (on geekom):
Diploid Imputation (GLIMPSE2 with Pre-Flight Bit-Exact Accelerated Audit), ancIBD (>= 6 cM),
SNP-Density Audit (>= 220 SNPs/cM), and Deep 1 cM Diploid Focal-Window Forensics for
Queue B (7 Untested 04_backward / 08_single_seed / 09_network_discovery Capture Leads):
  1. TAQ004.AG (Tarquinia Italy, 400-1 BCE, 1240k BAM, 356.6 MB)     -> ROQ2 chr1, ROQ4 chr5
  2. I33886.TW (Hvar Croatia, 300-500 CE -oAegean, Twist BAM, 496.9 MB) -> I14740 chr12
  3. I1639.AG  (Aghitu Armenia, 33 BCE-201 CE, 1240k BAM, 642.0 MB)  -> I13866 chr16
  4. I12991.AG (Nitrianska Slovakia, 709-880 calCE, 1240k BAM, 664.2 MB) -> I13866 chr13 (09 directed)
  5. I20571.AG (Capalibag Ottoman Turkey, 1444-1618 calCE, 1240k BAM, 1,020.1 MB) -> ROQ4 chr16
  6. MGS292.AG (Modling Austria Avar, 650-800 CE, 1240k FASTQ, 1,099.8 MB) -> I14737 chr6
  7. I26752.AG (Osijek Croatia Roman, 200-300 CE, 1240k BAM, 1,250.1 MB) -> I14736 chr1 (09 directed)

Also audits all 3 already-imputed Stage 4b focal-window overlaps (I33893.TW x I13863.AG.TW chr12,
R32.SG x I14738.AG chr10, IND009.AG x ROQ4 chr12) on the exact same 1 cM diploid IBS0,
longest 0-IBS0 run, and LD-thinned GP-Cotterman IBD1 LLR protocol (11 total focal windows),
and merges all 56 genomes (32 te32 + 17 Stage 4b + 7 Stage 4d) for cross-era & within-era ancIBD.

Outputs:
  - outputs/stage4d_glimpse_accel_audit.tsv
  - outputs/stage4d_inputs.tsv
  - outputs/stage4d_imputation_qc.tsv
  - outputs/stage4d_focal_windows_audit.tsv
  - outputs/stage4d_focal_subwindows_1cm.tsv
  - outputs/stage4d_tracts_verified.tsv
  - outputs/stage4d_cross_era_pairs.tsv
  - outputs/stage4d_within_era_pairs.tsv
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam
from cyvcf2 import VCF
from scipy import stats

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
    verify_and_record_derived,
)

WORK = HERE / "work"
OUT = HERE / "outputs"
S4D = WORK / "stage4d"
DL_DIR = S4D / "dl_tmp"
MASK_DIR = S4D / "masked_tmp"
G_DIR = S4D / "glimpse2_tmp"
DERIVED_ROOT = default_derived_root()
DERIVED_S4B = DERIVED_ROOT / "medieval_jewish_kinship_stage4b"
DERIVED_S4D = DERIVED_ROOT / "medieval_jewish_kinship_stage4d"
NPZ_DIR = DERIVED_S4D / "imputed_npz"
QC_DIR = DERIVED_S4D / "qc_json"
H5_DIR = S4D / "h5_56"
ACCEL_TMP = S4D / "accel_audit_tmp"

S4B_NPZ_DIR = resolve_existing_path(WORK / "stage4b" / "imputed_npz", DERIVED_S4B / "imputed_npz")
S4B_QC_DIR = resolve_existing_path(WORK / "stage4b" / "qc_json", DERIVED_S4B / "qc_json")

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")
BWA = str(BIO_BIN / "bwa")
ARIA2C = str(BIO_BIN / "aria2c")

GLIMPSE_DIR = HOME / "jewish-genetics" / "tools" / "glimpse2"
G_PHASE_STOCK = str(GLIMPSE_DIR / "GLIMPSE2_phase_static")
G_LIGATE = str(GLIMPSE_DIR / "GLIMPSE2_ligate_static")

# Compiled byte-compatible accelerated GLIMPSE2_phase (02_glimpse + 03_rephasing)
ACCEL_ROOT = HOME / "jewish-genetics" / "glimpse_acceleration.BCYJ53cl" / "acceleration"
G_PHASE_ACCEL = str(ACCEL_ROOT / "03_rephasing" / "work" / "build" / "phase" / "bin" / "GLIMPSE2_phase")
PILOT_KERNEL = str(ACCEL_ROOT / "02_glimpse" / "work" / "blocks.hsaco")
BOUNDARY_KERNEL = str(ACCEL_ROOT / "03_rephasing" / "work" / "boundary.hsaco")

REFS_DIR = HOME / "jewish-genetics" / "shared_public" / "refs"
HS37_FA = REFS_DIR / "hs37d5" / "hs37d5.fa"
PANEL_DIR = REFS_DIR / "1000g_phase3_b37"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
TE32_H5_DIR = resolve_existing_path(
    HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5",
    DERIVED_ROOT / "te32_glimpse2" / "ancibd_h5",
)
HIST_NPZ = WORK / "medieval_jewish_and_hist_2m.npz"
AADR_2M_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
ROSTER_TSV = OUT / "historical_roster.tsv"

GRCH37_CHR1_LEN = 249_250_621
COV_GATE_GP99 = 0.65

CENTROMERES_GRCH37 = {
    1: (121_535_434, 142_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 65_500_000),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 26_000_000),
    16: (35_335_801, 46_500_000), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 17_000_000),
    22: (13_000_000, 18_000_000),
}

# Verified ENA Queue B manifest (7 nuclear files, 5.53 GB exact; sorted ascending by bytes
# so TAQ004.AG arrives first for immediate <30s accelerated GLIMPSE2 pre-flight audit)
STAGE4D_MANIFEST = [
    # (genetic_id, study, run_acc, lead_group, assay, locality, date_ce, dist4d_medjew, expected_bytes, expected_md5, url)
    ("TAQ004.AG", "PRJEB42866", "ERR6437030",  "FOCAL_MED",     "CAP", "Italy_Tarquinia_-201CE",     -201, 1.78,  356585845, "7b30d0e23c7dac557f48be4d584a0c9e", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR643/ERR6437030/TAQ004.1240K.bam"),
    ("I33886.TW", "PRJEB78863", "ERR15663639", "FOCAL_MED",     "CAP", "Croatia_Hvar_400CE",          400, 0.43,  496913354, "99ea6775e5561e23ab7985b8a014f524", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR156/ERR15663639/I33886.bam"),
    ("I1639.AG",  "PRJEB54831", "ERR10043409", "FOCAL_EASTMED", "CAP", "Armenia_Aghitu_78CE",          78, 1.63,  641954926, "88aebb6c725d040156901e04dc457af6", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10043409/I1639.bam"),
    ("I12991.AG", "PRJEB66422", "ERR12121075", "DIRECTED_09",   "CAP", "Slovakia_Nitrianska_817CE",   817, -1.0,  664198378, "a3eb0b94985e05223ce828f47f3487ca", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12121075/I12991.1240k.bam"),
    ("I20571.AG", "PRJEB54831", "ERR10043383", "FOCAL_EASTMED", "CAP", "Turkey_Capalibag_1486CE",    1486, -1.0, 1020057983, "981450c62267228207838d18f02263cf", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10043383/I20571.bam"),
    ("MGS292.AG", "PRJEB76548", "ERR13760098", "FOCAL_AVAR",    "CAP", "Austria_Modling_725CE",       725, -1.0, 1099813102, "c5bc276e07eab7d7b2ff212ad7dca774", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR137/ERR13760098/MGS292.A0101.TF1.1_S0_L005_R1_001.fastq.gz"),
    ("I26752.AG", "PRJEB66422", "ERR12121261", "DIRECTED_09",   "CAP", "Croatia_Osijek_250CE",        250, 1.40, 1250143289, "b887790dff82cca8cd25a5dd5e7432e0", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12121261/I26752.1240k.bam"),
]

# All 11 nominated focal windows (8 new Queue B + 3 already-imputed Stage 4b overlaps)
# (source_tag, lead_id, med_h5_id, med_raw_alt_id, ch, start_bp, end_bp, screen_z, screen_ztv, screen_status)
FOCAL_WINDOWS = [
    ("04_08_09_direct", "I26752.AG", "I14736.AG",    "",          1,  90_299_193, 103_231_028, 3.21, 2.59, "compared"),
    ("08_09_direct",    "I12991.AG", "I13866.AG",    "",         13,  47_342_746,  65_178_560, 3.49, 2.05, "compared"),
    ("04_08_focal",     "I33886.TW", "I14740.AG",    "I14740.SG", 12,  73_901_348,  86_447_268, 3.24, 3.48, "few_peers"),
    ("04_08_focal",     "TAQ004.AG", "ROQ2",         "",          1,  82_884_979,  94_562_068, 3.12, 2.78, "few_peers"),
    ("08_review",       "TAQ004.AG", "ROQ4",         "",          5, 108_638_954, 120_978_913, 3.72, 3.16, "few_peers"),
    ("04_focal",        "MGS292.AG", "I14737.AG",    "",          6, 107_458_282, 123_958_493, 3.19, 3.77, "compared"),
    ("04_08_focal",     "I1639.AG",  "I13866.AG",    "",         16,  10_655_503,  17_564_311, 4.78, 2.03, "compared"),
    ("04_focal",        "I20571.AG", "ROQ4",         "",         16,  85_540_799,  88_987_391, 4.85, 3.16, "compared"),
    # Stage 4b already-imputed overlaps (from 08_single_seed/outputs/review.tsv) for unified 11-window calibration
    ("08_s4b_overlap",  "I33893.TW", "I13863.AG.TW", "",         12,  25_064_418,  42_119_127, 3.37, 2.12, "few_peers"),
    ("08_s4b_overlap",  "R32.SG",    "I14738.AG",    "I14738.SG", 10, 102_953_543, 116_100_977, 3.11, 2.39, "few_peers"),
    ("08_s4b_overlap",  "IND009.AG", "ROQ4",         "",         12,  47_633_081,  58_746_885, 3.03, 2.68, "few_peers"),
]


def spans_centro_mhc(ch: int, s: int, e: int) -> bool:
    cs, ce = CENTROMERES_GRCH37[ch]
    if not (e < cs - 2_000_000 or s > ce + 2_000_000):
        return True
    if ch == 6 and not (e < 25_000_000 or s > 35_000_000):
        return True
    if ch == 8 and not (e < 7_000_000 or s > 13_000_000):
        return True
    return False


def run_cmd(cmd: list[str] | str, shell: bool = False, env: dict | None = None) -> None:
    res = subprocess.run(cmd, shell=shell, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if res.returncode != 0:
        err = res.stderr.decode("utf-8", errors="replace")[-1500:]
        raise RuntimeError(f"Command failed (rc={res.returncode}): {cmd}\nSTDERR: {err}")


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


def bcf_decoded_sha256(bcf_path: Path) -> tuple[str, int]:
    """Exact SHA-256 of decoded BCF records (excluding headers), matching acceleration/02_glimpse."""
    p = subprocess.Popen([BCFTOOLS, "view", "-H", str(bcf_path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    h = hashlib.sha256()
    n_lines = 0
    assert p.stdout is not None
    for line in p.stdout:
        h.update(line)
        n_lines += 1
    _, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError(f"bcftools view -H failed: {err.decode(errors='replace')}")
    return h.hexdigest(), n_lines


def download_ena_aria2c(url: str, dest: Path, expected_md5: str, retries: int = 12) -> tuple[int, str, str]:
    """4-connection HTTP aria2c download with strict .aria2 check and MD5 + SHA-256 verification."""
    prov = dest.with_name(dest.name + ".provenance")
    if dest.exists() and prov.exists():
        p = prov.read_text().strip().split("\t")
        if len(p) == 3 and int(p[0]) == dest.stat().st_size and p[1] == expected_md5:
            return int(p[0]), p[1], p[2]
    tmp = dest.with_name(dest.name + ".part")
    http_url = url.replace("https://", "http://")
    t0 = time.time()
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
        print(f"  [aria2c retry {att}/{retries}] rc={res.returncode} for {dest.name}; sleeping 12s...", flush=True)
        time.sleep(12)
    if not ok:
        raise RuntimeError(f"aria2c failed after {retries} attempts for {dest.name}")
    n, md5, sha = hash_file(tmp)
    if md5 != expected_md5:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"MD5 mismatch for {dest.name}: {md5} != {expected_md5}")
    tmp.replace(dest)
    prov.write_text(f"{n}\t{md5}\t{sha}\n")
    dt = max(0.1, time.time() - t0)
    print(f"  [DL OK] {dest.name}: {n/1e6:.1f} MB in {dt:.1f}s ({(n/1e6)/dt:.2f} MB/s, MD5 verified)", flush=True)
    return n, md5, sha


def align_fastq_to_hs37(gid: str, racc: str, fq_path: Path, out_bam: Path) -> None:
    """Align ancient single-end FASTQ to hs37d5 using bwa mem -t 10."""
    t0 = time.time()
    rg = f"@RG\\tID:{racc}\\tSM:{gid}\\tLB:{gid}\\tPL:ILLUMINA"
    raw_sorted = out_bam.with_name(out_bam.name + ".sorted.bam")
    print(f"  [Align {gid}] running bwa mem -t 10 -> hs37d5", flush=True)
    run_cmd(
        f"{BWA} mem -t 10 -R '{rg}' {HS37_FA} {fq_path} | "
        f"{SAMTOOLS} view -@ 2 -bS -F 2308 -q 30 - | "
        f"{SAMTOOLS} sort -@ 2 -o {raw_sorted} -",
        shell=True,
    )
    dedup = out_bam.with_name(out_bam.name + ".dedup.bam")
    run_cmd([SAMTOOLS, "markdup", "-@4", "-r", str(raw_sorted), str(dedup)])
    raw_sorted.unlink(missing_ok=True)
    dedup.replace(out_bam)
    run_cmd([SAMTOOLS, "index", "-@4", str(out_bam)])
    print(f"  [Align {gid}] Built {out_bam.name} ({out_bam.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s", flush=True)


def qc_and_mask_bam(gid: str, src_bam: Path, dst_bam: Path, trim_bp: int = 2) -> dict:
    """Single-pass GRCh37 build check, autosomal QC, chr22 5'/3' deamination check, contig normalization, and 2bp masking."""
    t0 = time.time()
    fa = pysam.FastaFile(str(HS37_FA))
    ref22 = fa.fetch("22").upper()
    fa.close()
    rlen22 = len(ref22)

    with pysam.AlignmentFile(str(src_bam), "rb") as fin:
        hdr_dict = fin.header.to_dict()
        sq_list = hdr_dict.get("SQ", [])
        sq_map = {s["SN"]: int(s["LN"]) for s in sq_list}
        if "1" in sq_map:
            chr1_len = sq_map["1"]
            contig_style = "GRCh37_bare"
            strip_chr = False
        elif "chr1" in sq_map:
            chr1_len = sq_map["chr1"]
            contig_style = "GRCh37_chr_stripped"
            strip_chr = True
        else:
            raise RuntimeError(f"{gid}: neither '1' nor 'chr1' in BAM header!")
        if chr1_len != GRCH37_CHR1_LEN:
            raise RuntimeError(f"{gid}: unexpected chr1 length {chr1_len} != {GRCH37_CHR1_LEN}")

        out_hdr = dict(hdr_dict)
        if strip_chr:
            new_sq = []
            for s in sq_list:
                sn = s["SN"]
                if sn == "chrM":
                    sn2 = "MT"
                elif sn.startswith("chr") and (sn[3:] in {str(c) for c in range(1, 23)} | {"X", "Y"}):
                    sn2 = sn[3:]
                else:
                    sn2 = sn
                s2 = dict(s)
                s2["SN"] = sn2
                new_sq.append(s2)
            out_hdr["SQ"] = new_sq

        aut_tids = set()
        tid22 = None
        for idx, s in enumerate(out_hdr["SQ"]):
            if s["SN"] in {str(c) for c in range(1, 23)}:
                aut_tids.add(idx)
            if s["SN"] == "22":
                tid22 = idx

        n_aut = 0
        bp_aut = 0
        c5 = [0, 0]; ct5 = [0, 0]
        g3 = [0, 0]; ga3 = [0, 0]

        tmp_bam = dst_bam.with_name(dst_bam.name + ".tmp.bam")
        with pysam.AlignmentFile(str(tmp_bam), "wb", header=out_hdr) as fout:
            for aln in fin.fetch(until_eof=True):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                tid = aln.reference_id
                if tid not in aut_tids:
                    continue
                qlen = aln.query_length
                n_aut += 1
                bp_aut += qlen
                if tid == tid22 and (c5[0] + g3[0]) < 80_000 and qlen >= 25:
                    seq = aln.query_sequence
                    quals = aln.query_qualities
                    if seq is not None and quals is not None:
                        is_rev = aln.is_reverse
                        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                            if quals[qpos] < 20 or rpos >= rlen22:
                                continue
                            d5 = (qlen - 1 - qpos) if is_rev else qpos
                            d3 = qpos if is_rev else (qlen - 1 - qpos)
                            if d5 < 2:
                                rb = ref22[rpos]
                                qb = seq[qpos].upper()
                                if not is_rev and rb == "C":
                                    c5[d5] += 1
                                    if qb == "T": ct5[d5] += 1
                                elif is_rev and rb == "G":
                                    c5[d5] += 1
                                    if qb == "A": ct5[d5] += 1
                            if d3 < 2:
                                rb = ref22[rpos]
                                qb = seq[qpos].upper()
                                if not is_rev and rb == "G":
                                    g3[d3] += 1
                                    if qb == "A": ga3[d3] += 1
                                elif is_rev and rb == "C":
                                    g3[d3] += 1
                                    if qb == "T": ga3[d3] += 1
                quals = aln.query_qualities
                if quals is not None and len(quals) > 2 * trim_bp:
                    qarr = bytearray(quals)
                    for k in range(trim_bp):
                        qarr[k] = 2
                        qarr[-1 - k] = 2
                    aln.query_qualities = qarr
                fout.write(aln)

    if hdr_dict.get("HD", {}).get("SO") != "coordinate":
        run_cmd([SAMTOOLS, "sort", "-@4", "-o", str(dst_bam), str(tmp_bam)])
        tmp_bam.unlink(missing_ok=True)
    else:
        tmp_bam.replace(dst_bam)
    run_cmd([SAMTOOLS, "index", "-@4", str(dst_bam)])
    qc = {
        "build_chr1_len": chr1_len,
        "contig_style": contig_style,
        "aut_reads_q30": int(n_aut),
        "mean_read_len": round(bp_aut / max(1, n_aut), 1),
        "aut_cov_est": round(bp_aut / 2.88e9, 4),
        "ct_5p_pos1_pct": round(100.0 * ct5[0] / max(1, c5[0]), 2),
        "ct_5p_pos2_pct": round(100.0 * ct5[1] / max(1, c5[1]), 2),
        "ga_3p_pos1_pct": round(100.0 * ga3[0] / max(1, g3[0]), 2),
        "ga_3p_pos2_pct": round(100.0 * ga3[1] / max(1, g3[1]), 2),
        "mask_sec": round(time.time() - t0, 1),
    }
    print(
        f"  [QC/Mask {gid}] reads={n_aut:,}, len={qc['mean_read_len']}bp, cov={qc['aut_cov_est']:.3f}x, "
        f"5'CT={qc['ct_5p_pos1_pct']:.1f}%, 3'GA={qc['ga_3p_pos1_pct']:.1f}% ({qc['contig_style']}, {qc['mask_sec']}s)",
        flush=True,
    )
    return qc


def make_accel_env(use_gpu: bool) -> dict:
    return dict(
        os.environ,
        PILOT_MODE="direct" if use_gpu else "cpu",
        PILOT_CHECK="0",
        PILOT_PACK="1",
        PILOT_KERNEL=PILOT_KERNEL,
        BOUNDARY_KERNEL=BOUNDARY_KERNEL,
        REPHASE="vector",
        REPHASE_CHECK="0",
    )


def verify_accelerated_glimpse2(sample_gid: str, masked_bam: Path) -> bool:
    """
    Pre-flight <30s bit-for-bit verification of compiled acceleration/03_rephasing GLIMPSE2_phase
    against stock GLIMPSE2_phase_static across chr22 chunk 0, chr22 chunk 6, and chr1 chunk 0.
    Returns True ONLY if both GPU (direct+vector) and CPU (packed+vector) match stock bit-for-bit on all 3 chunks.
    """
    audit_tsv = OUT / "stage4d_glimpse_accel_audit.tsv"
    if not (Path(G_PHASE_ACCEL).exists() and Path(PILOT_KERNEL).exists() and Path(BOUNDARY_KERNEL).exists()):
        print("  [Accel Audit] Compiled binary/kernel not found; falling back to stock GLIMPSE2_phase_static.", flush=True)
        return False

    print(f"\n=== Pre-Flight Bit-Exact Audit: 03_rephasing GLIMPSE2_phase vs stock ({sample_gid}) ===", flush=True)
    bamlist = ACCEL_TMP / "audit_bamlist.txt"
    bamlist.write_text(f"{masked_bam}\t{sample_gid}\n")

    test_specs = [(22, 0), (22, 6), (1, 0)]
    rows = []
    all_exact = True

    for ch, cidx in test_specs:
        lines = [ln.strip().split("\t") for ln in (CHUNKS_DIR / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        irg_clean = lines[cidx][2].replace(":", "_").replace("-", "_")
        bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg_clean}.bin"

        # 1. Stock reference
        out_stock = ACCEL_TMP / f"chr{ch}_{cidx}_stock.bcf"
        t0 = time.perf_counter()
        run_cmd([G_PHASE_STOCK, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(out_stock), "--threads", "1"])
        dt_stock = time.perf_counter() - t0
        sha_stock, n_rec = bcf_decoded_sha256(out_stock)

        # 2. Accel CPU (packed + vector)
        out_cpu = ACCEL_TMP / f"chr{ch}_{cidx}_cpu.bcf"
        t0 = time.perf_counter()
        run_cmd([G_PHASE_ACCEL, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(out_cpu), "--threads", "1"], env=make_accel_env(False))
        dt_cpu = time.perf_counter() - t0
        sha_cpu, n_cpu = bcf_decoded_sha256(out_cpu)
        ok_cpu = (sha_cpu == sha_stock and n_cpu == n_rec)

        # 3. Accel GPU (direct + vector)
        out_gpu = ACCEL_TMP / f"chr{ch}_{cidx}_gpu.bcf"
        t0 = time.perf_counter()
        run_cmd([G_PHASE_ACCEL, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(out_gpu), "--threads", "1"], env=make_accel_env(True))
        dt_gpu = time.perf_counter() - t0
        sha_gpu, n_gpu = bcf_decoded_sha256(out_gpu)
        ok_gpu = (sha_gpu == sha_stock and n_gpu == n_rec)

        all_exact = all_exact and ok_cpu and ok_gpu
        pct_cpu = 100.0 * (dt_stock - dt_cpu) / dt_stock
        pct_gpu = 100.0 * (dt_stock - dt_gpu) / dt_stock
        print(
            f"  chr{ch:2d} chunk {cidx:2d} ({n_rec:,} sites): stock={dt_stock:.2f}s | "
            f"cpu_pv={dt_cpu:.2f}s ({pct_cpu:+.1f}%, exact={ok_cpu}) | "
            f"gpu_dv={dt_gpu:.2f}s ({pct_gpu:+.1f}%, exact={ok_gpu})",
            flush=True,
        )
        rows.append({
            "sample_gid": sample_gid, "chrom": ch, "chunk_idx": cidx,
            "ref_bin": bin_ref.name, "ref_bytes": bin_ref.stat().st_size, "n_records": n_rec,
            "stock_sec": round(dt_stock, 3), "cpu_packed_vec_sec": round(dt_cpu, 3), "gpu_direct_vec_sec": round(dt_gpu, 3),
            "cpu_saved_pct": round(pct_cpu, 2), "gpu_saved_pct": round(pct_gpu, 2),
            "stock_sha256": sha_stock, "cpu_exact_match": ok_cpu, "gpu_exact_match": ok_gpu,
        })

    pd.DataFrame(rows).to_csv(audit_tsv, sep="\t", index=False)
    shutil.rmtree(ACCEL_TMP, ignore_errors=True)
    print(f"=== Accel Pre-Flight Result: ALL_EXACT={all_exact} (saved {audit_tsv.name}) ===\n", flush=True)
    return all_exact


def call_diploid_roh(gp_by_ch: dict[int, np.ndarray], te32_meta: dict, eps_het: float = 0.008) -> tuple[float, float, int]:
    """2-state diploid ROH HMM on imputed GP (identical to Stage 4b)."""
    sum4, sum8, n4 = 0.0, 0.0, 0
    for ch in range(1, 23):
        gp = gp_by_ch[ch]
        af = te32_meta[ch]["af"]
        cm = te32_meta[ch]["cm"]
        keep = (af >= 0.05) & (af <= 0.95) & (np.max(gp, axis=1) >= 0.90)
        idx = np.flatnonzero(keep)
        if idx.size < 100:
            continue
        cm_k = cm[idx]
        sel = [0]
        last = cm_k[0]
        for k in range(1, cm_k.size):
            if cm_k[k] - last >= 0.02:
                sel.append(k)
                last = cm_k[k]
        idx = idx[np.array(sel, dtype=np.int64)]
        p = np.clip(af[idx].astype(np.float64), 0.05, 0.95)
        q = 1.0 - p
        gp_s = gp[idx].astype(np.float64)
        ll0 = np.log(np.maximum(gp_s[:, 0] * q * q + gp_s[:, 1] * 2.0 * p * q + gp_s[:, 2] * p * p, 1e-12))
        e1_0 = (1.0 - eps_het) * q + eps_het * q * q
        e1_1 = eps_het * 2.0 * p * q
        e1_2 = (1.0 - eps_het) * p + eps_het * p * p
        ll1 = np.log(np.maximum(gp_s[:, 0] * e1_0 + gp_s[:, 1] * e1_1 + gp_s[:, 2] * e1_2, 1e-12))
        d_m = np.maximum(np.diff(cm[idx]) * 0.01, 1e-6)
        M = idx.size
        pi0, pi1 = 0.97, 0.03
        t01 = 1.0 - np.exp(-0.5 * d_m)
        t10 = 1.0 - np.exp(-15.0 * d_m)
        t00 = np.maximum(1.0 - t01, 1e-12)
        t11 = np.maximum(1.0 - t10, 1e-12)
        t01 = np.maximum(t01, 1e-12)
        t10 = np.maximum(t10, 1e-12)

        a0 = np.empty(M); a1 = np.empty(M)
        x0 = math.log(pi0) + ll0[0]; x1 = math.log(pi1) + ll1[0]
        mx = max(x0, x1); z = math.exp(x0 - mx) + math.exp(x1 - mx)
        a0[0] = x0 - (mx + math.log(z)); a1[0] = x1 - (mx + math.log(z))
        for t in range(1, M):
            l00, l01 = math.log(t00[t - 1]), math.log(t01[t - 1])
            l10, l11 = math.log(t10[t - 1]), math.log(t11[t - 1])
            u0 = a0[t - 1] + l00; v0 = a1[t - 1] + l10
            m0 = max(u0, v0); f0 = m0 + math.log(math.exp(u0 - m0) + math.exp(v0 - m0)) + ll0[t]
            u1 = a0[t - 1] + l01; v1 = a1[t - 1] + l11
            m1 = max(u1, v1); f1 = m1 + math.log(math.exp(u1 - m1) + math.exp(v1 - m1)) + ll1[t]
            mf = max(f0, f1); z = math.exp(f0 - mf) + math.exp(f1 - mf)
            a0[t] = f0 - (mf + math.log(z)); a1[t] = f1 - (mf + math.log(z))
        b0 = np.zeros(M); b1 = np.zeros(M)
        for t in range(M - 2, -1, -1):
            l00, l01 = math.log(t00[t]), math.log(t01[t])
            l10, l11 = math.log(t10[t]), math.log(t11[t])
            u0 = l00 + ll0[t + 1] + b0[t + 1]; v0 = l01 + ll1[t + 1] + b1[t + 1]
            m0 = max(u0, v0); r0 = m0 + math.log(math.exp(u0 - m0) + math.exp(v0 - m0))
            u1 = l10 + ll0[t + 1] + b0[t + 1]; v1 = l11 + ll1[t + 1] + b1[t + 1]
            m1 = max(u1, v1); r1 = m1 + math.log(math.exp(u1 - m1) + math.exp(v1 - m1))
            mr = max(r0, r1)
            b0[t] = r0 - mr; b1[t] = r1 - mr
        lp0 = a0 + b0; lp1 = a1 + b1
        ml = np.maximum(lp0, lp1)
        post1 = np.exp(lp1 - ml) / (np.exp(lp0 - ml) + np.exp(lp1 - ml))
        cm_s = cm[idx]
        above = post1 >= 0.5
        i = 0
        while i < M:
            if above[i]:
                j = i
                while j + 1 < M and above[j + 1]:
                    j += 1
                L = float(cm_s[j] - cm_s[i])
                if L >= 4.0:
                    sum4 += L
                    n4 += 1
                    if L >= 8.0:
                        sum8 += L
                i = j + 1
            else:
                i += 1
    return sum4, sum8, n4


def extract_one_chr_from_bcf(args: tuple[int, str, str]) -> tuple[int, np.ndarray, np.ndarray, int, float]:
    ch, bcf_path, te32_h5_path = args
    with h5py.File(te32_h5_path, "r") as sf:
        pos = sf["variants/POS"][:]
        af = sf["variants/AF_ALL"][:]
        ref = sf["variants/REF"][:].astype(str)
        alt = sf["variants/ALT"][:].astype(str)

    pos_map = {int(pos[i]): i for i in range(pos.size)}
    nvar = pos.size
    gt = np.zeros((nvar, 2), dtype=np.int8)
    gp = np.zeros((nvar, 3), dtype=np.float32)
    info_sum = 0.0
    info_n = 0
    matched = 0

    vcf = VCF(bcf_path)
    for var in vcf:
        i = pos_map.get(var.POS)
        if i is None or len(var.ALT) != 1:
            continue
        if var.REF != ref[i] or var.ALT[0] != alt[i]:
            continue
        g = var.genotypes[0]
        gt[i, 0] = max(0, g[0])
        gt[i, 1] = max(0, g[1]) if g[1] >= 0 else max(0, g[0])
        gp_v = np.nan_to_num(var.format("GP")[0].astype(np.float32), nan=0.0)
        gp[i] = np.clip(gp_v[:3], 0.0, 1.0)
        iv = var.INFO.get("INFO")
        if iv is not None:
            info_sum += float(iv)
            info_n += 1
        matched += 1
    vcf.close()

    missing = gp.sum(axis=1) < 0.5
    if np.any(missing):
        p = np.clip(af[missing], 0.01, 0.99)
        q = 1.0 - p
        gp[missing, 0] = q * q
        gp[missing, 1] = 2.0 * p * q
        gp[missing, 2] = p * p

    mean_info = (info_sum / info_n) if info_n > 0 else float("nan")
    return ch, gt, gp, matched, mean_info


def impute_and_extract_genome(gid: str, masked_bam: Path, te32_meta: dict, use_accel: bool) -> dict:
    """
    Run 1-BAM x --threads 1 imputation across chr1..22 (12 workers).
    When use_accel=True, limits Radeon GPU direct+vector to strictly 3 concurrent slots
    (longest chunks first) while remaining 9 workers run CPU packed+vector, with automatic
    per-chunk fallback to stock GLIMPSE2_phase_static on any dimension/runtime error.
    """
    t0 = time.time()
    g_sub = G_DIR / gid
    g_sub.mkdir(parents=True, exist_ok=True)
    bamlist = g_sub / "bamlist.txt"
    bamlist.write_text(f"{masked_bam}\t{gid}\n")

    jobs = []
    chr_bcfs: dict[int, list[Path]] = {}
    for ch in range(1, 23):
        lines = [ln.strip().split("\t") for ln in (CHUNKS_DIR / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        cdir = g_sub / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs_c = []
        for idx, parts in enumerate(lines):
            irg_clean = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg_clean}.bin"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs_c.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((bin_ref.stat().st_size, ch, bin_ref, obcf))
        chr_bcfs[ch] = bcfs_c

    # Longest chunks first so GPU slots accelerate the heavy tail
    jobs.sort(key=lambda x: -x[0])
    gpu_sem = threading.Semaphore(3)
    counts = {"gpu": 0, "cpu_accel": 0, "stock_fallback": 0, "stock": 0}
    cnt_lock = threading.Lock()

    def run_phase(job):
        _, ch, bin_ref, obcf = job
        tmp = obcf.with_name(obcf.name + ".tmp.bcf")
        if use_accel:
            got_gpu = gpu_sem.acquire(blocking=False)
            try:
                env = make_accel_env(got_gpu)
                run_cmd([G_PHASE_ACCEL, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"], env=env)
                with cnt_lock:
                    counts["gpu" if got_gpu else "cpu_accel"] += 1
            except RuntimeError as exc:
                with cnt_lock:
                    counts["stock_fallback"] += 1
                    fb_n = counts["stock_fallback"]
                if fb_n <= 3:
                    print(f"    [Fallback #{fb_n} on {bin_ref.name} (gpu={got_gpu})]: {str(exc)[-220:]}", flush=True)
                run_cmd([G_PHASE_STOCK, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"])
            finally:
                if got_gpu:
                    gpu_sem.release()
        else:
            run_cmd([G_PHASE_STOCK, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"])
            with cnt_lock:
                counts["stock"] += 1
        tmp.replace(obcf)
        run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
        return ch

    if jobs:
        with ThreadPoolExecutor(max_workers=12) as ex:
            for fut in as_completed([ex.submit(run_phase, j) for j in jobs]):
                fut.result()
    t_phase = time.time() - t0

    lig_dir = g_sub / "ligated"
    lig_dir.mkdir(parents=True, exist_ok=True)
    def run_ligate(ch: int) -> tuple[int, Path]:
        lig_bcf = lig_dir / f"{gid}.chr{ch}.bcf"
        lst = g_sub / f"ligate_chr{ch}.txt"
        lst.write_text("\n".join(str(p) for p in chr_bcfs[ch]) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([G_LIGATE, "--input", str(lst), "--output", str(tmp), "--threads", "2"])
        tmp.replace(lig_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
        shutil.rmtree(g_sub / f"chr{ch}", ignore_errors=True)
        return ch, lig_bcf

    lig_paths: dict[int, Path] = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        for fut in as_completed([ex.submit(run_ligate, ch) for ch in range(1, 23)]):
            ch, lp = fut.result()
            lig_paths[ch] = lp
    t_lig = time.time() - t0 - t_phase

    ext_args = [(ch, str(lig_paths[ch]), str(TE32_H5_DIR / f"ch{ch}.h5")) for ch in range(1, 23)]
    gt_by_ch, gp_by_ch = {}, {}
    matched_tot = 0
    infos = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for ch, gt, gp, m, mi in ex.map(extract_one_chr_from_bcf, ext_args):
            gt_by_ch[ch] = gt
            gp_by_ch[ch] = gp
            matched_tot += m
            if np.isfinite(mi):
                infos.append(mi)

    gt_all = np.concatenate([gt_by_ch[ch] for ch in range(1, 23)], axis=0)
    gp_all = np.concatenate([gp_by_ch[ch] for ch in range(1, 23)], axis=0)
    max_gp = np.max(gp_all, axis=1)
    gp99_frac = float((max_gp >= 0.99).mean())
    gp95_frac = float((max_gp >= 0.95).mean())
    gp99_mask = max_gp >= 0.99
    het_gp99 = float((gp_all[gp99_mask, 1] >= 0.99).mean()) if gp99_mask.any() else float("nan")
    mean_info = float(np.mean(infos)) if infos else float("nan")

    roh4, roh8, n_roh4 = call_diploid_roh(gp_by_ch, te32_meta)

    npz_path = NPZ_DIR / f"{gid}.npz"
    tmp_npz = npz_path.with_name(npz_path.name + ".tmp.npz")
    np.savez_compressed(str(tmp_npz), gt=gt_all, gp=gp_all)
    tmp_npz.replace(npz_path)

    shutil.rmtree(g_sub, ignore_errors=True)
    t_tot = time.time() - t0
    print(
        f"  [GLIMPSE2 {gid}] done in {t_tot:.1f}s (phase={t_phase:.1f}s, lig={t_lig:.1f}s; "
        f"gpu={counts['gpu']}, cpu_acc={counts['cpu_accel']}, fb={counts['stock_fallback']}, stk={counts['stock']}) | "
        f"GP>=0.99={gp99_frac*100:.1f}%, INFO={mean_info:.3f}, het={het_gp99*100:.1f}%, "
        f"ROH>=4cM={roh4:.1f}cM (n={n_roh4}) | npz={npz_path.stat().st_size/1e6:.1f} MB",
        flush=True,
    )
    return {
        "n_sites_matched": int(matched_tot),
        "gp99_frac": round(gp99_frac, 4),
        "gp95_frac": round(gp95_frac, 4),
        "mean_info": round(mean_info, 4),
        "het_rate_gp99": round(het_gp99, 4),
        "roh_sum4_cm": round(roh4, 2),
        "roh_n4": int(n_roh4),
        "roh_sum8_cm": round(roh8, 2),
        "pass_cov_gate": bool(gp99_frac >= COV_GATE_GP99),
        "glimpse_sec": round(t_tot, 1),
        "phase_sec": round(t_phase, 1),
        "chunks_gpu": int(counts["gpu"]),
        "chunks_cpu_accel": int(counts["cpu_accel"]),
        "chunks_fallback": int(counts["stock_fallback"]),
    }


def load_te32_metadata() -> tuple[list[str], dict]:
    meta = {}
    s32 = None
    off = 0
    for ch in range(1, 23):
        with h5py.File(str(TE32_H5_DIR / f"ch{ch}.h5"), "r") as sf:
            if s32 is None:
                s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
            pos = sf["variants/POS"][:]
            vmap = sf["variants/MAP"][:]
            af = sf["variants/AF_ALL"][:]
            ref = sf["variants/REF"][:].astype(str)
            alt = sf["variants/ALT"][:].astype(str)
            cm = vmap.astype(np.float64) * 100.0
            if float(cm.max()) > 1000.0:
                cm = cm / 100.0
            meta[ch] = {
                "pos": pos, "cm": cm, "af": af, "ref": ref, "alt": alt,
                "offset": off, "n": int(pos.size),
            }
            off += int(pos.size)
    return s32, meta


def load_aadr_2m_alleles_and_rows(target_gids: list[str]) -> dict:
    with np.load(str(HIST_NPZ), allow_pickle=True) as z:
        gids_all = [str(x) for x in z["genetic_id"]]
        gid_to_idx = {g: i for i, g in enumerate(gids_all)}
        packed = z["packed_mat"]
        chrom = z["chrom"].astype(np.int16)
        bp37 = z["bp37"].astype(np.int32)
        cm = z["cm"].astype(np.float64) * 100.0
        if float(cm.max()) > 1000.0:
            cm = cm / 100.0
        is_tv = z["is_tv"].astype(bool)

        n_snp = chrom.size
        rlen = packed.shape[1]
        buf = np.empty(rlen * 4, dtype=np.uint8)
        rows = {}
        for g in sorted(set(target_gids)):
            idx = gid_to_idx.get(g)
            if idx is None:
                raise KeyError(f"{g} not found in {HIST_NPZ}")
            b = packed[idx]
            buf[0::4] = (b >> 6) & 3
            buf[1::4] = (b >> 4) & 3
            buf[2::4] = (b >> 2) & 3
            buf[3::4] = b & 3
            rows[g] = buf[:n_snp].copy()

    need_keys = {(int(chrom[i]), int(bp37[i])): i for i in range(n_snp)}
    a1 = np.full(n_snp, "N", dtype="U1")
    a2 = np.full(n_snp, "N", dtype="U1")
    with open(str(AADR_2M_SNP), "r") as f:
        for ln in f:
            parts = ln.split()
            if len(parts) < 6:
                continue
            try:
                c = int(parts[1])
                p = int(parts[3])
            except ValueError:
                continue
            idx = need_keys.get((c, p))
            if idx is not None:
                a1[idx] = parts[4].upper()
                a2[idx] = parts[5].upper()

    return {"chrom": chrom, "bp37": bp37, "cm": cm, "is_tv": is_tv, "a1": a1, "a2": a2, "rows": rows}


def compute_raw_aadr_concordance(gid: str, te32_meta: dict, aadr: dict) -> dict:
    with np.load(str(NPZ_DIR / f"{gid}.npz")) as z:
        gp_all = z["gp"]
    raw_g = aadr["rows"][gid]
    a_chr = aadr["chrom"]; a_bp = aadr["bp37"]; a_tv = aadr["is_tv"]
    a_a1 = aadr["a1"]; a_a2 = aadr["a2"]

    n_all = conc_all = n_tv = conc_tv = 0
    for ch in range(1, 23):
        m = te32_meta[ch]
        gp_c = gp_all[m["offset"] : m["offset"] + m["n"]]
        pos_c = m["pos"]; ref_c = m["ref"]; alt_c = m["alt"]
        pos_to_i = {int(pos_c[i]): i for i in range(pos_c.size)}

        sel = np.flatnonzero((a_chr == ch) & ((raw_g == 0) | (raw_g == 2)))
        for k in sel:
            i = pos_to_i.get(int(a_bp[k]))
            if i is None:
                continue
            g0, g2 = float(gp_c[i, 0]), float(gp_c[i, 2])
            if g0 < 0.99 and g2 < 0.99:
                continue
            imp_base = ref_c[i] if g0 >= 0.99 else alt_c[i]
            raw_base = a_a1[k] if raw_g[k] == 2 else a_a2[k]
            if raw_base == "N":
                continue
            ok = (imp_base == raw_base)
            n_all += 1
            if ok: conc_all += 1
            if a_tv[k]:
                n_tv += 1
                if ok: conc_tv += 1

    return {
        "raw_conc_n_all": int(n_all),
        "raw_conc_all": round(conc_all / max(1, n_all), 5),
        "raw_conc_n_tv": int(n_tv),
        "raw_conc_tv": round(conc_tv / max(1, n_tv), 5),
    }


def build_merged_h5_one_chr(args: tuple[int, list[tuple[str, str]], int, int]) -> int:
    """Merge 32 te32 + 17 Stage 4b + 7 Stage 4d -> 56-genome ch{ch}.h5."""
    ch, extra_entries, off, nvar = args
    src_h5 = TE32_H5_DIR / f"ch{ch}.h5"
    dst_h5 = H5_DIR / f"ch{ch}.h5"
    with h5py.File(str(src_h5), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
        pos = sf["variants/POS"][:]
        vmap = sf["variants/MAP"][:]
        af = sf["variants/AF_ALL"][:]
        ref = sf["variants/REF"][:]
        alt = sf["variants/ALT"][:]
        gt32 = sf["calldata/GT"][:]
        gp32 = sf["calldata/GP"][:]

    n_new = len(extra_entries)
    gt_new = np.empty((nvar, n_new, 2), dtype=np.int8)
    gp_new = np.empty((nvar, n_new, 3), dtype=np.float32)
    extra_ids = []
    for j, (gid, npz_str) in enumerate(extra_entries):
        extra_ids.append(gid)
        with np.load(npz_str) as z:
            gt_new[:, j, :] = z["gt"][off : off + nvar]
            gp_new[:, j, :] = z["gp"][off : off + nvar]

    gt56 = np.concatenate([gt32, gt_new], axis=1)
    gp56 = np.concatenate([gp32, gp_new], axis=1)
    s56 = s32 + extra_ids
    tmp = dst_h5.with_name(dst_h5.name + ".tmp.h5")
    with h5py.File(str(tmp), "w") as df:
        df.create_dataset("samples", data=np.array(s56, dtype="S64"))
        df.create_dataset("variants/POS", data=pos, compression="gzip")
        df.create_dataset("variants/MAP", data=vmap, compression="gzip")
        df.create_dataset("variants/AF_ALL", data=af, compression="gzip")
        df.create_dataset("variants/REF", data=ref, compression="gzip")
        df.create_dataset("variants/ALT", data=alt, compression="gzip")
        df.create_dataset("calldata/GT", data=gt56, compression="gzip")
        df.create_dataset("calldata/GP", data=gp56, compression="gzip")
    tmp.replace(dst_h5)
    return ch


def run_ancibd_one_chr(args: tuple[int, list[str], list[tuple[str, str]]]):
    ch, iids, pairs = args
    from ancIBD.run import hapBLOCK_chroms
    df = hapBLOCK_chroms(
        folder_in=str(H5_DIR / "ch"),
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


def verify_tracts_and_density(tracts_df: pd.DataFrame, s56_ids: list[str], aadr: dict) -> tuple[pd.DataFrame, dict]:
    if len(tracts_df) == 0:
        return tracts_df, {}
    sid_to_h5 = {s: i for i, s in enumerate(s56_ids)}
    unique_pairs = sorted({(str(r.iid1), str(r.iid2)) for r in tracts_df.itertuples(index=False)})

    tracts_by_ch = collections.defaultdict(list)
    for idx, r in tracts_df.iterrows():
        tracts_by_ch[int(r["ch"])].append((idx, str(r["iid1"]), str(r["iid2"]), int(r["StartBP"]), int(r["EndBP"])))

    pair_gw_n = collections.Counter()
    pair_gw_ibs0 = collections.Counter()
    tract_gp_n = {}
    tract_gp_ibs0 = {}

    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as sf:
            pos = sf["variants/POS"][:]
            gp = sf["calldata/GP"][:]
        hom0 = gp[:, :, 0] >= 0.99
        hom2 = gp[:, :, 2] >= 0.99
        called99 = np.max(gp, axis=2) >= 0.99

        for u, v in unique_pairs:
            iu, iv = sid_to_h5[u], sid_to_h5[v]
            both = called99[:, iu] & called99[:, iv]
            opp = (hom0[:, iu] & hom2[:, iv]) | (hom2[:, iu] & hom0[:, iv])
            pair_gw_n[(u, v)] += int(both.sum())
            pair_gw_ibs0[(u, v)] += int(opp.sum())

        for idx, u, v, sbp, ebp in tracts_by_ch[ch]:
            iu, iv = sid_to_h5[u], sid_to_h5[v]
            i0 = int(np.searchsorted(pos, sbp, side="left"))
            i1 = int(np.searchsorted(pos, ebp, side="right"))
            both = called99[i0:i1, iu] & called99[i0:i1, iv]
            opp = (hom0[i0:i1, iu] & hom2[i0:i1, iv]) | (hom2[i0:i1, iu] & hom0[i0:i1, iv])
            tract_gp_n[idx] = int(both.sum())
            tract_gp_ibs0[idx] = int(opp.sum())

    a_chr = aadr["chrom"]; a_bp = aadr["bp37"]; a_tv = aadr["is_tv"]; a_rows = aadr["rows"]
    clean_mask = ~(
        ((a_chr == 6) & (a_bp >= 25_000_000) & (a_bp <= 35_000_000))
        | ((a_chr == 8) & (a_bp >= 7_000_000) & (a_bp <= 13_000_000))
    )
    pair_tracts_map = collections.defaultdict(list)
    for idx, r in tracts_df.iterrows():
        pair_tracts_map[(str(r["iid1"]), str(r["iid2"]))].append(
            (idx, int(r["ch"]), int(r["StartBP"]), int(r["EndBP"]), float(r["lengthM"]) * 100.0)
        )

    col_names = [
        "gp99_n_in", "gp99_ibs0_in", "gp99_ibs0_out",
        "raw_n_in_all", "raw_p0_in_all", "raw_p0_out_all", "raw_rat_all", "raw_z_all",
        "raw_n_in_tv", "raw_p0_in_tv", "raw_p0_out_tv", "raw_rat_tv", "raw_z_tv",
        "raw_verified", "anc_snps_per_cm", "spans_centro_mhc", "clean_220",
    ]
    row_res = {}
    pair_pooled = {}

    for (u, v), tlist in pair_tracts_map.items():
        gu = a_rows[u]; gv = a_rows[v]
        valid = clean_mask & ((gu == 0) | (gu == 2)) & ((gv == 0) | (gv == 2))
        mm = (gu != gv)
        in_any6 = np.zeros(a_chr.size, dtype=bool)
        in_any8 = np.zeros(a_chr.size, dtype=bool)
        per_t_masks = []
        for idx, ch, sbp, ebp, lcm in tlist:
            tm = (a_chr == ch) & (a_bp >= sbp) & (a_bp <= ebp)
            in_any6 |= tm
            if lcm >= 8.0:
                in_any8 |= tm
            per_t_masks.append((idx, ch, sbp, ebp, lcm, tm))

        out_all = valid & (~in_any6)
        out_tv = out_all & a_tv
        p0_out_all = float(mm[out_all].mean()) if out_all.any() else float("nan")
        p0_out_tv = float(mm[out_tv].mean()) if out_tv.any() else float("nan")

        def pooled_stats(mask_in: np.ndarray):
            m_a = valid & mask_in
            m_t = m_a & a_tv
            na = int(m_a.sum()); nt = int(m_t.sum())
            pa = float(mm[m_a].mean()) if na > 0 else float("nan")
            pt = float(mm[m_t].mean()) if nt > 0 else float("nan")
            ra = pa / p0_out_all if (na > 0 and p0_out_all > 0) else float("nan")
            rt = pt / p0_out_tv if (nt > 0 and p0_out_tv > 0) else float("nan")
            za = (p0_out_all - pa) / math.sqrt(max(1e-12, p0_out_all * (1.0 - p0_out_all) / na)) if na >= 10 else float("nan")
            zt = (p0_out_tv - pt) / math.sqrt(max(1e-12, p0_out_tv * (1.0 - p0_out_tv) / nt)) if nt >= 5 else float("nan")
            return na, ra, za, nt, rt, zt

        pair_pooled[(u, v)] = {"pool6": pooled_stats(in_any6), "pool8": pooled_stats(in_any8)}
        gw_n = pair_gw_n[(u, v)]; gw_i0 = pair_gw_ibs0[(u, v)]

        for idx, ch, sbp, ebp, lcm, tm in per_t_masks:
            n_gp = tract_gp_n[idx]; i0_gp = tract_gp_ibs0[idx]
            ibs0_in = i0_gp / max(1, n_gp)
            ibs0_out = (gw_i0 - i0_gp) / max(1, gw_n - n_gp)
            ma = valid & tm; mt = ma & a_tv
            na = int(ma.sum()); nt = int(mt.sum())
            pa = float(mm[ma].mean()) if na > 0 else float("nan")
            pt = float(mm[mt].mean()) if nt > 0 else float("nan")
            ra = pa / p0_out_all if (na > 0 and p0_out_all > 0) else float("nan")
            rt = pt / p0_out_tv if (nt > 0 and p0_out_tv > 0) else float("nan")
            za = (p0_out_all - pa) / math.sqrt(max(1e-12, p0_out_all * (1.0 - p0_out_all) / na)) if na >= 10 else float("nan")
            zt = (p0_out_tv - pt) / math.sqrt(max(1e-12, p0_out_tv * (1.0 - p0_out_tv) / nt)) if nt >= 5 else float("nan")
            ver = bool(n_gp >= 100 and ibs0_in < 0.010 and na >= 30 and np.isfinite(ra) and ra < 0.88 and np.isfinite(za) and za >= 1.5)
            dens = float(tracts_df.loc[idx, "length"]) / max(1e-6, lcm)
            cen = spans_centro_mhc(ch, sbp, ebp)
            cln = (not cen) and (dens >= 220.0)
            row_res[idx] = (
                n_gp, round(ibs0_in, 5), round(ibs0_out, 5),
                na, round(pa, 5) if np.isfinite(pa) else np.nan, round(p0_out_all, 5),
                round(ra, 4) if np.isfinite(ra) else np.nan, round(za, 2) if np.isfinite(za) else np.nan,
                nt, round(pt, 5) if np.isfinite(pt) else np.nan, round(p0_out_tv, 5),
                round(rt, 4) if np.isfinite(rt) else np.nan, round(zt, 2) if np.isfinite(zt) else np.nan,
                ver, round(dens, 1), cen, cln,
            )

    out_df = tracts_df.copy()
    for ci, cname in enumerate(col_names):
        out_df[cname] = [row_res[idx][ci] for idx in out_df.index]
    return out_df, pair_pooled


def gp_cotterman_ibd1_llr(gp_u: np.ndarray, gp_v: np.ndarray, af: np.ndarray, cm: np.ndarray, eps: float = 0.005) -> tuple[int, float]:
    """
    Exact diploid GP-Cotterman log-likelihood ratio LLR(IBD1 vs Unrelated) on >=0.05 cM LD-thinned
    polymorphic sites (MAF >= 0.05, max(GP)>=0.90 in both) inside a focal window.
    """
    keep = (af >= 0.05) & (af <= 0.95) & (np.max(gp_u, axis=1) >= 0.90) & (np.max(gp_v, axis=1) >= 0.90)
    idx = np.flatnonzero(keep)
    if idx.size < 10:
        return int(idx.size), float("nan")
    sel = [0]
    last = float(cm[idx[0]])
    for k in range(1, idx.size):
        if float(cm[idx[k]]) - last >= 0.05:
            sel.append(k)
            last = float(cm[idx[k]])
    idx = idx[np.array(sel, dtype=np.int64)]

    p = np.clip(af[idx].astype(np.float64), 0.05, 0.95)
    q = 1.0 - p
    u = gp_u[idx].astype(np.float64)
    v = gp_v[idx].astype(np.float64)

    # Unrelated joint genotype priors P0(g1, g2) = P(g1)*P(g2)
    g0 = np.stack([q * q, 2.0 * p * q, p * p], axis=1)  # (M, 3)
    p0_u = np.sum(u * g0, axis=1)
    p0_v = np.sum(v * g0, axis=1)
    like0 = np.maximum(p0_u * p0_v, 1e-18)

    # IBD1 joint genotype matrix M1[i,j] (exact Cotterman k1=1, mixed with small error eps)
    M1 = np.zeros((idx.size, 3, 3), dtype=np.float64)
    M1[:, 0, 0] = q**3
    M1[:, 0, 1] = q**2 * p
    M1[:, 1, 0] = q**2 * p
    M1[:, 1, 1] = p * q * (p + q)  # = p*q
    M1[:, 1, 2] = p**2 * q
    M1[:, 2, 1] = p**2 * q
    M1[:, 2, 2] = p**3
    M0 = g0[:, :, None] * g0[:, None, :]
    M1_err = (1.0 - eps) * M1 + eps * M0
    like1 = np.maximum(np.einsum("mi,mij,mj->m", u, M1_err, v), 1e-18)
    llr = float(np.sum(np.log(like1) - np.log(like0)))
    return int(idx.size), llr


def audit_focal_windows(s56_ids: list[str], tracts_ver: pd.DataFrame, aadr: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Deep forensic audit of all 11 nominated focal windows (8 Queue B + 3 Stage 4b overlaps):
      - exact ancIBD >= 6 cM overlap
      - full-window diploid GP>=0.99 IBS0 vs genome-wide outside (binomial Z/p)
      - LD-thinned GP-Cotterman IBD1 LLR
      - longest contiguous 0-IBS0 diploid run inside window (detects sub-threshold 2-5.9 cM tracts!)
      - 1 cM tiled sub-window diploid IBS0 profile (+/- 4 cM flanks)
      - imputation-free raw AADR 2M mismatch inside vs outside (plus alt .SG if applicable)
    """
    sid_to_h5 = {s: i for i, s in enumerate(s56_ids)}

    # Genome-wide GP>=0.99 IBS0 baseline for the 11 focal pairs
    focal_pairs = sorted({(lead, med) for _, lead, med, _, _, _, _, _, _, _ in FOCAL_WINDOWS})
    gw_n = collections.Counter()
    gw_i0 = collections.Counter()
    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as sf:
            gp = sf["calldata/GP"][:]
        hom0 = gp[:, :, 0] >= 0.99
        hom2 = gp[:, :, 2] >= 0.99
        called99 = np.max(gp, axis=2) >= 0.99
        for u, v in focal_pairs:
            iu, iv = sid_to_h5[u], sid_to_h5[v]
            both = called99[:, iu] & called99[:, iv]
            opp = (hom0[:, iu] & hom2[:, iv]) | (hom2[:, iu] & hom0[:, iv])
            gw_n[(u, v)] += int(both.sum())
            gw_i0[(u, v)] += int(opp.sum())

    a_chr = aadr["chrom"]; a_bp = aadr["bp37"]; a_tv = aadr["is_tv"]; a_rows = aadr["rows"]
    clean_mask = ~(
        ((a_chr == 6) & (a_bp >= 25_000_000) & (a_bp <= 35_000_000))
        | ((a_chr == 8) & (a_bp >= 7_000_000) & (a_bp <= 13_000_000))
    )

    win_rows = []
    sub_rows = []

    for src_tag, lead, med, med_alt, ch, sbp, ebp, scr_z, scr_ztv, scr_stat in FOCAL_WINDOWS:
        iu, iv = sid_to_h5[lead], sid_to_h5[med]
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as sf:
            pos = sf["variants/POS"][:]
            vmap = sf["variants/MAP"][:]
            af = sf["variants/AF_ALL"][:]
            cm = vmap.astype(np.float64) * 100.0
            if float(cm.max()) > 1000.0:
                cm = cm / 100.0
            gp_u = sf["calldata/GP"][:, iu, :]
            gp_v = sf["calldata/GP"][:, iv, :]

        in_w = (pos >= sbp) & (pos <= ebp)
        idx_w = np.flatnonzero(in_w)
        win_cm = float(cm[idx_w[-1]] - cm[idx_w[0]]) if idx_w.size >= 2 else 0.0
        win_start_cm = float(cm[idx_w[0]]) if idx_w.size else 0.0
        win_end_cm = float(cm[idx_w[-1]]) if idx_w.size else 0.0
        win_snps_per_cm = float(idx_w.size) / max(0.1, win_cm)
        win_cen = spans_centro_mhc(ch, sbp, ebp)

        # Diploid GP>=0.99 IBS0 inside window
        hom0_u = gp_u[:, 0] >= 0.99; hom2_u = gp_u[:, 2] >= 0.99; c99_u = np.max(gp_u, axis=1) >= 0.99
        hom0_v = gp_v[:, 0] >= 0.99; hom2_v = gp_v[:, 2] >= 0.99; c99_v = np.max(gp_v, axis=1) >= 0.99
        both_all = c99_u & c99_v
        opp_all = (hom0_u & hom2_v) | (hom2_u & hom0_v)

        both_w = both_all & in_w
        opp_w = opp_all & in_w
        n_gp_in = int(both_w.sum())
        i0_gp_in = int(opp_w.sum())
        ibs0_in = i0_gp_in / max(1, n_gp_in)
        n_gp_out = max(1, gw_n[(lead, med)] - n_gp_in)
        i0_gp_out = max(0, gw_i0[(lead, med)] - i0_gp_in)
        ibs0_out = i0_gp_out / n_gp_out
        ibs0_rat = ibs0_in / max(1e-9, ibs0_out)
        # One-sided binomial p-value for lower-than-background IBS0
        p_ibs0 = float(stats.binomtest(i0_gp_in, max(1, n_gp_in), min(max(ibs0_out, 1e-6), 1.0 - 1e-6), alternative="less").pvalue) if n_gp_in >= 20 else float("nan")

        # LD-thinned GP-Cotterman IBD1 LLR inside window
        n_ld, llr_ibd1 = gp_cotterman_ibd1_llr(gp_u[idx_w], gp_v[idx_w], af[idx_w], cm[idx_w])

        # Longest contiguous 0-IBS0 diploid run inside padded window [start_cm - 3, end_cm + 3]
        pad_mask = (cm >= win_start_cm - 3.0) & (cm <= win_end_cm + 3.0) & both_all
        p_idx = np.flatnonzero(pad_mask)
        best_run_cm = 0.0
        best_run_n = 0
        best_run_sbp = 0
        best_run_ebp = 0
        if p_idx.size >= 2:
            opp_p = opp_all[p_idx]
            brk = np.concatenate([[-1], np.flatnonzero(opp_p), [p_idx.size]])
            for k in range(len(brk) - 1):
                a = int(brk[k]) + 1
                b = int(brk[k + 1]) - 1
                if b > a:
                    # Must overlap the nominated window at least partially
                    s_cm_r = float(cm[p_idx[a]]); e_cm_r = float(cm[p_idx[b]])
                    if e_cm_r < win_start_cm or s_cm_r > win_end_cm:
                        continue
                    L_r = e_cm_r - s_cm_r
                    if L_r > best_run_cm:
                        best_run_cm = L_r
                        best_run_n = b - a + 1
                        best_run_sbp = int(pos[p_idx[a]])
                        best_run_ebp = int(pos[p_idx[b]])

        # 1 cM tiled sub-windows across [start_cm - 4, end_cm + 4]
        c0 = math.floor(win_start_cm - 4.0)
        c1 = math.ceil(win_end_cm + 4.0)
        for cm_bin in range(c0, c1):
            bm = (cm >= cm_bin) & (cm < cm_bin + 1.0) & both_all
            nb = int(bm.sum())
            ib = int((bm & opp_all).sum())
            in_nom = (cm_bin + 1.0 > win_start_cm) and (cm_bin < win_end_cm)
            sub_rows.append({
                "source_tag": src_tag, "lead_id": lead, "med_id": med, "ch": ch,
                "cm_bin_start": cm_bin, "cm_bin_end": cm_bin + 1, "in_nominated_window": in_nom,
                "gp99_n": nb, "gp99_opp_hom": ib,
                "gp99_ibs0": round(ib / max(1, nb), 5) if nb > 0 else np.nan,
                "gw_ibs0": round(ibs0_out, 5),
            })

        # Check ancIBD >= 6 cM overlap on same chromosome (and genome-wide for this pair)
        anc_ov_cm = 0.0
        anc_ov_clean = False
        anc_gw_clean6 = 0.0
        anc_gw_unfilt6 = 0.0
        if len(tracts_ver):
            pt = tracts_ver[
                ((tracts_ver["iid1"] == lead) & (tracts_ver["iid2"] == med))
                | ((tracts_ver["iid1"] == med) & (tracts_ver["iid2"] == lead))
            ]
            anc_gw_unfilt6 = float(pt["length_cm"].sum())
            anc_gw_clean6 = float(pt[pt["clean_220"]]["length_cm"].sum())
            pt_ch = pt[pt["ch"] == ch]
            for tr in pt_ch.itertuples(index=False):
                ov_bp = min(ebp, int(tr.EndBP)) - max(sbp, int(tr.StartBP))
                if ov_bp > 0:
                    anc_ov_cm += float(tr.length_cm)
                    if bool(tr.clean_220):
                        anc_ov_clean = True

        # Imputation-free raw AADR 2M inside vs outside nominated window
        def raw_win_check(u_id: str, v_id: str):
            gu = a_rows[u_id]; gv = a_rows[v_id]
            val = clean_mask & ((gu == 0) | (gu == 2)) & ((gv == 0) | (gv == 2))
            mm = (gu != gv)
            tm = (a_chr == ch) & (a_bp >= sbp) & (a_bp <= ebp)
            ma = val & tm; oa = val & (~tm)
            mt = ma & a_tv; ot = oa & a_tv
            na = int(ma.sum()); nt = int(mt.sum())
            p_in_a = float(mm[ma].mean()) if na > 0 else float("nan")
            p_out_a = float(mm[oa].mean()) if oa.any() else float("nan")
            p_in_t = float(mm[mt].mean()) if nt > 0 else float("nan")
            p_out_t = float(mm[ot].mean()) if ot.any() else float("nan")
            ra = p_in_a / p_out_a if (na > 0 and p_out_a > 0) else float("nan")
            rt = p_in_t / p_out_t if (nt > 0 and p_out_t > 0) else float("nan")
            za = (p_out_a - p_in_a) / math.sqrt(max(1e-12, p_out_a * (1.0 - p_out_a) / na)) if na >= 10 else float("nan")
            zt = (p_out_t - p_in_t) / math.sqrt(max(1e-12, p_out_t * (1.0 - p_out_t) / nt)) if nt >= 5 else float("nan")
            return na, ra, za, nt, rt, zt

        rna, rra, rza, rnt, rrt, rzt = raw_win_check(lead, med)
        alt_summary = ""
        if med_alt and med_alt in a_rows:
            ana, ara, aza, ant, art, azt = raw_win_check(lead, med_alt)
            alt_summary = f"{med_alt}:all={ara:.3f}(Z={aza:+.2f},n={ana});tv={art:.3f}(Z={azt:+.2f},n={ant})"

        # Verdict classification
        if anc_ov_cm >= 6.0 and anc_ov_clean and ibs0_in < 0.01:
            verdict = "INTACT_CLEAN_IBD_GE6CM"
        elif anc_ov_cm >= 6.0 and (not anc_ov_clean):
            verdict = "SPARSE_OR_CENTRO_ANCIBD_CALL"
        elif best_run_cm >= 3.0 and llr_ibd1 >= 5.0 and ibs0_rat < 0.65:
            verdict = "SUBTHRESHOLD_MICRO_IBD_3_6CM"
        elif best_run_cm >= 2.0 and ibs0_rat < 0.80 and p_ibs0 < 0.001:
            verdict = "LOCAL_SHORT_SHARING_2_3CM"
        else:
            verdict = "NO_DIPLOID_IBD_TRACT"

        win_rows.append({
            "source_tag": src_tag, "lead_id": lead, "med_id": med, "ch": ch,
            "start_bp": sbp, "end_bp": ebp,
            "start_cm": round(win_start_cm, 2), "end_cm": round(win_end_cm, 2), "win_cm": round(win_cm, 2),
            "win_snps_per_cm": round(win_snps_per_cm, 1), "win_spans_centro_mhc": win_cen,
            "screen_z": scr_z, "screen_ztv": scr_ztv, "screen_status": scr_stat,
            "anc_ov_cm": round(anc_ov_cm, 2), "anc_ov_clean220": anc_ov_clean,
            "anc_gw_clean6_cm": round(anc_gw_clean6, 2), "anc_gw_unfilt6_cm": round(anc_gw_unfilt6, 2),
            "gp99_n_in": n_gp_in, "gp99_opp_hom_in": i0_gp_in,
            "gp99_ibs0_in": round(ibs0_in, 5), "gp99_ibs0_out": round(ibs0_out, 5),
            "gp99_ibs0_ratio": round(ibs0_rat, 3), "gp99_ibs0_binom_p": float(f"{p_ibs0:.3e}") if np.isfinite(p_ibs0) else np.nan,
            "ld_n_sites": n_ld, "gp_cotterman_ibd1_llr": round(llr_ibd1, 2) if np.isfinite(llr_ibd1) else np.nan,
            "max_zero_ibs0_run_cm": round(best_run_cm, 2), "max_zero_ibs0_run_n": best_run_n,
            "max_zero_ibs0_run_bp": f"{best_run_sbp}-{best_run_ebp}" if best_run_n else "",
            "raw_n_all": rna, "raw_rat_all": round(rra, 4) if np.isfinite(rra) else np.nan, "raw_z_all": round(rza, 2) if np.isfinite(rza) else np.nan,
            "raw_n_tv": rnt, "raw_rat_tv": round(rrt, 4) if np.isfinite(rrt) else np.nan, "raw_z_tv": round(rzt, 2) if np.isfinite(rzt) else np.nan,
            "raw_alt_assay": alt_summary, "verdict": verdict,
        })

    return pd.DataFrame(win_rows), pd.DataFrame(sub_rows)


def configure_storage(derived_root_override: str | None = None) -> None:
    global DERIVED_ROOT, DERIVED_S4B, DERIVED_S4D, NPZ_DIR, QC_DIR, S4B_NPZ_DIR, S4B_QC_DIR, TE32_H5_DIR
    DERIVED_ROOT = default_derived_root(derived_root_override)
    DERIVED_S4B = DERIVED_ROOT / "medieval_jewish_kinship_stage4b"
    DERIVED_S4D = DERIVED_ROOT / "medieval_jewish_kinship_stage4d"
    S4B_NPZ_DIR = resolve_existing_path(WORK / "stage4b" / "imputed_npz", DERIVED_S4B / "imputed_npz")
    S4B_QC_DIR = resolve_existing_path(WORK / "stage4b" / "qc_json", DERIVED_S4B / "qc_json")
    TE32_H5_DIR = resolve_existing_path(
        HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5",
        DERIVED_ROOT / "te32_glimpse2" / "ancibd_h5",
    )
    for d in (WORK, OUT, S4D, DL_DIR, MASK_DIR, G_DIR, H5_DIR, ACCEL_TMP):
        d.mkdir(parents=True, exist_ok=True)
    NPZ_DIR = bind_durable_dir(DERIVED_S4D / "imputed_npz", S4D / "imputed_npz")
    QC_DIR = bind_durable_dir(DERIVED_S4D / "qc_json", S4D / "qc_json")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Stage 4d Queue B GLIMPSE2 imputation with durable derived_calls archival.")
    ap.add_argument(
        "--derived-dir",
        default=None,
        help="Override durable derived_calls root (default: $DERIVED_CALLS_DIR or ~/jewish-genetics/shared_public/derived_calls).",
    )
    ap.add_argument(
        "--release-bams",
        action="store_true",
        help="Delete raw downloads and masked BAMs per sample ONLY after durable imputed_npz and qc_json are verified.",
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    configure_storage(args.derived_dir)
    t_start = time.time()
    print(
        f"=== Stage 4d: Queue B (7 Capture Leads) Diploid Imputation, ancIBD, & 11-Window Forensic Audit "
        f"(durable={DERIVED_S4D}; release_bams={args.release_bams}) ===",
        flush=True,
    )
    s32_ids, te32_meta = load_te32_metadata()
    s4d_ids = [r[0] for r in STAGE4D_MANIFEST]

    # Collect existing 17 Stage 4b checkpoints
    s4b_qc_files = sorted(S4B_QC_DIR.glob("*.json"))
    s4b_meta = {}
    s4b_ids = []
    for qf in s4b_qc_files:
        rec = json.loads(qf.read_text())
        gid = rec["genetic_id"]
        if (S4B_NPZ_DIR / f"{gid}.npz").exists():
            s4b_ids.append(gid)
            s4b_meta[gid] = rec
    print(f"Found {len(s4b_ids)} existing Stage 4b checkpoints on disk; combining with {len(s32_ids)} te32 + {len(s4d_ids)} Stage 4d = {len(s32_ids)+len(s4b_ids)+len(s4d_ids)} genomes.", flush=True)

    # Load raw AADR 2M genotypes + A1/A2 polarity for all genomes + alt .SG rows
    alt_ids = [alt for _, _, _, alt, _, _, _, _, _, _ in FOCAL_WINDOWS if alt]
    print("Loading raw AADR 2M genotypes + A1/A2 polarity...", flush=True)
    aadr = load_aadr_2m_alleles_and_rows(s32_ids + s4b_ids + s4d_ids + alt_ids)
    print(f"Raw AADR 2M loaded ({aadr['chrom'].size:,} SNPs).", flush=True)

    todo_idx = [
        i for i, row in enumerate(STAGE4D_MANIFEST)
        if not ((NPZ_DIR / f"{row[0]}.npz").exists() and (QC_DIR / f"{row[0]}.json").exists())
    ]
    print(f"Stage 4d checkpoints present: {len(STAGE4D_MANIFEST) - len(todo_idx)} / {len(STAGE4D_MANIFEST)}; remaining: {len(todo_idx)}", flush=True)

    def fetch_one(row: tuple) -> tuple[Path, int, str, str]:
        gid, study, racc, grp, assay, loc, date_ce, d4d, exp_b, exp_md5, url = row
        fname = url.split("/")[-1]
        dest = DL_DIR / f"{gid}_{fname}"
        n, md5, sha = download_ena_aria2c(url, dest, expected_md5=exp_md5)
        return dest, n, md5, sha

    dl_exec = ThreadPoolExecutor(max_workers=1)
    pending_fut = dl_exec.submit(fetch_one, STAGE4D_MANIFEST[todo_idx[0]]) if todo_idx else None

    use_accel: bool | None = None
    audit_tsv = OUT / "stage4d_glimpse_accel_audit.tsv"
    if audit_tsv.exists():
        adf = pd.read_csv(audit_tsv, sep="\t")
        use_accel = bool(len(adf) >= 3 and adf["cpu_exact_match"].all() and adf["gpu_exact_match"].all())
        print(f"Reusing existing pre-flight accel audit: use_accel={use_accel}", flush=True)

    for pos_k, idx in enumerate(todo_idx):
        row = STAGE4D_MANIFEST[idx]
        gid, study, racc, grp, assay, loc, date_ce, d4d, exp_b, exp_md5, url = row
        print(f"\n--- [{pos_k+1}/{len(todo_idx)}] Processing {gid} ({grp}, {loc}, {exp_b/1e6:.1f} MB) ---", flush=True)
        dl_path, n_bytes, md5, sha = pending_fut.result()

        if pos_k + 1 < len(todo_idx):
            nxt_row = STAGE4D_MANIFEST[todo_idx[pos_k + 1]]
            print(f"  [Prefetch -> {nxt_row[0]} ({nxt_row[8]/1e6:.1f} MB) via 4-conn HTTP aria2c]", flush=True)
            pending_fut = dl_exec.submit(fetch_one, nxt_row)
        else:
            pending_fut = None

        raw_release_paths: list[Path] = []
        if str(dl_path).endswith(".fastq.gz"):
            raw_bam = MASK_DIR / f"{gid}.aligned.bam"
            align_fastq_to_hs37(gid, racc, dl_path, raw_bam)
            raw_release_paths.extend([dl_path, dl_path.with_name(dl_path.name + ".provenance")])
        else:
            raw_bam = dl_path

        masked_bam = MASK_DIR / f"{gid}.masked.bam"
        bam_qc = qc_and_mask_bam(gid, raw_bam, masked_bam, trim_bp=2)
        raw_release_paths.extend([
            raw_bam,
            raw_bam.with_name(raw_bam.name + ".bai"),
            raw_bam.with_name(raw_bam.name + ".provenance"),
            masked_bam,
            masked_bam.with_name(masked_bam.name + ".bai"),
        ])

        # Pre-flight bit-exact audit of accelerated GLIMPSE2 on very first masked genome
        if use_accel is None:
            use_accel = verify_accelerated_glimpse2(gid, masked_bam)

        imp_qc = impute_and_extract_genome(gid, masked_bam, te32_meta, use_accel=bool(use_accel))

        conc_qc = compute_raw_aadr_concordance(gid, te32_meta, aadr)
        print(
            f"  [Raw AADR Concordance {gid}] all={conc_qc['raw_conc_all']*100:.2f}% ({conc_qc['raw_conc_n_all']:,}), "
            f"TV={conc_qc['raw_conc_tv']*100:.2f}% ({conc_qc['raw_conc_n_tv']:,})",
            flush=True,
        )

        rec = {
            "genetic_id": gid, "study": study, "run_accession": racc, "lead_group": grp,
            "assay": assay, "locality": loc, "date_ce": date_ce, "dist4d_medjew": d4d,
            "bytes": n_bytes, "md5": md5, "sha256": sha, "url": url,
            "used_accel_glimpse2": bool(use_accel),
            **bam_qc, **imp_qc, **conc_qc,
        }
        qc_path = QC_DIR / f"{gid}.json"
        qc_path.write_text(json.dumps(rec, indent=2))
        release_inputs_if_verified(
            release_enabled=args.release_bams,
            raw_paths=raw_release_paths,
            durable_root=DERIVED_ROOT,
            cohort_dir=DERIVED_S4D,
            required_derived=[NPZ_DIR / f"{gid}.npz", qc_path],
            origin="medieval_jewish_kinship_stage4d",
            label=gid,
        )

    dl_exec.shutdown(wait=True)

    # Collate inputs & QC tables
    qc_rows = [json.loads((QC_DIR / f"{r[0]}.json").read_text()) for r in STAGE4D_MANIFEST]
    qc_df = pd.DataFrame(qc_rows)
    inp_cols = ["genetic_id", "study", "run_accession", "lead_group", "assay", "locality", "date_ce", "bytes", "md5", "sha256", "build_chr1_len", "contig_style", "url"]
    qc_df[inp_cols].to_csv(OUT / "stage4d_inputs.tsv", sep="\t", index=False)
    qc_out_cols = [
        "genetic_id", "lead_group", "assay", "locality", "date_ce", "dist4d_medjew",
        "aut_reads_q30", "mean_read_len", "aut_cov_est", "ct_5p_pos1_pct", "ga_3p_pos1_pct",
        "n_sites_matched", "gp99_frac", "gp95_frac", "mean_info", "het_rate_gp99",
        "raw_conc_n_all", "raw_conc_all", "raw_conc_n_tv", "raw_conc_tv",
        "roh_sum4_cm", "roh_n4", "roh_sum8_cm", "pass_cov_gate",
        "used_accel_glimpse2", "phase_sec", "glimpse_sec", "chunks_gpu", "chunks_cpu_accel", "chunks_fallback",
    ]
    qc_df[qc_out_cols].to_csv(OUT / "stage4d_imputation_qc.tsv", sep="\t", index=False)

    # Build temporary merged 56-genome HDF5s (32 te32 + 17 Stage 4b + 7 Stage 4d)
    t_h5 = time.time()
    extra_entries = [(g, str(S4B_NPZ_DIR / f"{g}.npz")) for g in s4b_ids] + [(g, str(NPZ_DIR / f"{g}.npz")) for g in s4d_ids]
    s56_ids = s32_ids + s4b_ids + s4d_ids
    print(f"\nBuilding temporary merged {len(s56_ids)}-genome HDF5s across chr1..22...", flush=True)
    h5_args = [(ch, extra_entries, te32_meta[ch]["offset"], te32_meta[ch]["n"]) for ch in range(1, 23)]
    with ProcessPoolExecutor(max_workers=8) as ex:
        list(ex.map(build_merged_h5_one_chr, h5_args))
    print(f"Merged H5 build finished in {time.time()-t_h5:.1f}s.", flush=True)

    # Run ancIBD >= 6.0 cM across all 7 Stage 4d genomes vs (te32 + Stage 4b + Stage 4d)
    cross_med_pairs = [(g4d, g32) for g4d in s4d_ids for g32 in s32_ids]
    within_4d_pairs = [(s4d_ids[i], s4d_ids[j]) for i in range(len(s4d_ids)) for j in range(i + 1, len(s4d_ids))]
    cross_4b_pairs = [(g4d, g4b) for g4d in s4d_ids for g4b in s4b_ids]
    # Also include the 3 Stage 4b overlap pairs for completeness in focal audit
    s4b_ov_pairs = [("I33893.TW", "I13863.AG.TW"), ("R32.SG", "I14738.AG"), ("IND009.AG", "ROQ4")]
    all_pairs = cross_med_pairs + within_4d_pairs + cross_4b_pairs + s4b_ov_pairs

    print(f"Running ancIBD (min_cm=6.0) on {len(all_pairs)} pairs ({len(cross_med_pairs)} cross-era + {len(within_4d_pairs)} within-4d + {len(cross_4b_pairs)} 4d-vs-4b + 3 s4b-ov)...", flush=True)
    t_ibd = time.time()
    dfs = []
    with ProcessPoolExecutor(max_workers=10) as ex:
        for ch, df in ex.map(run_ancibd_one_chr, [(ch, s56_ids, all_pairs) for ch in range(1, 23)]):
            if df is not None and len(df) > 0:
                df = df.copy()
                df["ch"] = ch
                dfs.append(df)
    tracts_df = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame(columns=["Start", "End", "StartM", "EndM", "length", "lengthM", "ch", "iid1", "iid2", "StartBP", "EndBP"])
    print(f"ancIBD finished in {time.time()-t_ibd:.1f}s: {len(tracts_df):,} raw tracts >= 6.0 cM.", flush=True)

    pair_set = set(all_pairs)
    if len(tracts_df):
        c1, c2 = [], []
        for u, v in zip(tracts_df["iid1"].astype(str), tracts_df["iid2"].astype(str)):
            if (u, v) in pair_set:
                c1.append(u); c2.append(v)
            else:
                c1.append(v); c2.append(u)
        tracts_df["iid1"] = c1
        tracts_df["iid2"] = c2
        tracts_df["length_cm"] = (tracts_df["lengthM"].astype(float) * 100.0).round(3)

    print("Verifying all >=6.0 cM tracts on GP>=0.99 IBS0, raw AADR 2M, & Ringbauer >=220 SNPs/cM...", flush=True)
    tracts_ver, pair_pooled = verify_tracts_and_density(tracts_df, s56_ids, aadr)

    roster = pd.read_csv(ROSTER_TSV, sep="\t")
    gid_to_grp = dict(zip(roster["genetic_id"], roster["group_id"]))
    s4d_meta = {r["genetic_id"]: r for r in qc_rows}

    def med_stratum(g32: str) -> str:
        if g32.startswith("ROQ"):
            return "Tarrega_West" if "West" in gid_to_grp.get(g32, "") else "Tarrega_Iberian"
        return "Erfurt_ME" if "lowEastEU" in gid_to_grp.get(g32, "") else "Erfurt_EU"

    def label_node(x: str) -> str:
        if x in s4d_meta:
            return s4d_meta[x]["lead_group"]
        if x in s4b_meta:
            return f"S4B_{s4b_meta[x]['cohort']}"
        return med_stratum(x)

    if len(tracts_ver):
        ptypes = []
        for u, v in zip(tracts_ver["iid1"], tracts_ver["iid2"]):
            if u in s4d_meta and v in s4d_meta:
                ptypes.append("WITHIN_4D")
            elif u in s4d_meta and v in s4b_meta:
                ptypes.append("4D_VS_4B")
            elif u in s4b_meta:
                ptypes.append("S4B_OVERLAP")
            else:
                ptypes.append("CROSS_ERA")
        tracts_ver["pair_type"] = ptypes
        tracts_ver["group1"] = [label_node(u) for u in tracts_ver["iid1"]]
        tracts_ver["group2"] = [label_node(v) for v in tracts_ver["iid2"]]
        tracts_ver = tracts_ver.sort_values(["pair_type", "clean_220", "length_cm"], ascending=[True, False, False]).reset_index(drop=True)
    tracts_ver.to_csv(OUT / "stage4d_tracts_verified.tsv", sep="\t", index=False)

    # Summarize cross-era and within/4b pair tables
    tr_by_pair = collections.defaultdict(list)
    if len(tracts_ver):
        for r in tracts_ver.itertuples(index=False):
            tr_by_pair[(r.iid1, r.iid2)].append(r)

    def summarize_pair(u: str, v: str, is_cross: bool) -> dict:
        tl = tr_by_pair.get((u, v), [])
        lens = [float(x.length_cm) for x in tl]
        cln_lens = [float(x.length_cm) for x in tl if bool(x.clean_220)]
        clv_lens = [float(x.length_cm) for x in tl if bool(x.clean_220) and bool(x.raw_verified)]
        pp = pair_pooled.get((u, v))
        if pp:
            na6, ra6, za6, nt6, rt6, zt6 = pp["pool6"]
        else:
            na6 = nt6 = 0; ra6 = za6 = rt6 = zt6 = float("nan")
        return {
            "iid1": u, "iid2": v, "group1": label_node(u), "group2": label_node(v),
            "is_dup_i14852": bool(is_cross and v == "I14852.AG"),
            "n_tr6": len(lens), "sum_cm6": round(sum(lens), 3),
            "n_tr8": sum(1 for x in lens if x >= 8.0), "sum_cm8": round(sum(x for x in lens if x >= 8.0), 3),
            "max_cm": round(max(lens), 3) if lens else 0.0,
            "clean_n6": len(cln_lens), "clean_cm6": round(sum(cln_lens), 3),
            "clean_n8": sum(1 for x in cln_lens if x >= 8.0), "clean_cm8": round(sum(x for x in cln_lens if x >= 8.0), 3),
            "clean_ver6_n": len(clv_lens), "clean_ver6_cm": round(sum(clv_lens), 3),
            "raw_n6_all": na6, "raw_rat6_all": round(ra6, 4) if np.isfinite(ra6) else np.nan, "raw_z6_all": round(za6, 2) if np.isfinite(za6) else np.nan,
            "raw_n6_tv": nt6, "raw_rat6_tv": round(rt6, 4) if np.isfinite(rt6) else np.nan, "raw_z6_tv": round(zt6, 2) if np.isfinite(zt6) else np.nan,
        }

    cross_df = pd.DataFrame([summarize_pair(u, v, True) for u, v in cross_med_pairs]).sort_values(["clean_cm8", "clean_cm6", "sum_cm6"], ascending=False)
    within_df = pd.DataFrame([summarize_pair(u, v, False) for u, v in within_4d_pairs + cross_4b_pairs]).sort_values(["clean_cm8", "clean_cm6", "sum_cm6"], ascending=False)
    cross_df.to_csv(OUT / "stage4d_cross_era_pairs.tsv", sep="\t", index=False)
    within_df.to_csv(OUT / "stage4d_within_era_pairs.tsv", sep="\t", index=False)

    # Deep 11-window focal forensic audit (while merged H5s are still live!)
    print("\nRunning deep 1 cM diploid IBS0, 0-IBS0 run, GP-Cotterman LLR, & raw AADR audit across all 11 focal windows...", flush=True)
    win_df, sub_df = audit_focal_windows(s56_ids, tracts_ver, aadr)
    win_df.to_csv(OUT / "stage4d_focal_windows_audit.tsv", sep="\t", index=False)
    sub_df.to_csv(OUT / "stage4d_focal_subwindows_1cm.tsv", sep="\t", index=False)

    # Verify all durable Stage 4d imputed_npz + qc_json checkpoints before removing temporary merged H5s
    verify_and_record_derived(
        DERIVED_ROOT,
        DERIVED_S4D,
        [p for r in STAGE4D_MANIFEST for p in (NPZ_DIR / f"{r[0]}.npz", QC_DIR / f"{r[0]}.json")],
        origin="medieval_jewish_kinship_stage4d",
    )
    shutil.rmtree(H5_DIR, ignore_errors=True)

    # Console summary
    print("\n================ STAGE 4d SUMMARY ================", flush=True)
    print(qc_df[["genetic_id", "locality", "date_ce", "gp99_frac", "raw_conc_tv", "roh_sum4_cm", "phase_sec", "used_accel_glimpse2"]].to_string(index=False), flush=True)
    print("\n--- 11 Nominated Focal Windows Forensic Audit ---", flush=True)
    print(win_df[["source_tag", "lead_id", "med_id", "ch", "win_cm", "anc_ov_cm", "gp99_ibs0_in", "gp99_ibs0_out", "gp99_ibs0_ratio", "gp_cotterman_ibd1_llr", "max_zero_ibs0_run_cm", "raw_rat_all", "raw_z_all", "verdict"]].to_string(index=False), flush=True)
    print("\n--- Clean (>=220 SNPs/cM) Cross-Era Tracts >= 6 cM (Stage 4d x unique 31 te32) ---", flush=True)
    ce_cln = tracts_ver[(tracts_ver["pair_type"] == "CROSS_ERA") & (tracts_ver["iid2"] != "I14852.AG") & (tracts_ver["clean_220"])]
    print(f"Total clean cross-era >=6 cM: {len(ce_cln)} (raw-verified: {int(ce_cln['raw_verified'].sum()) if len(ce_cln) else 0}; clean >=8 cM: {int((ce_cln['length_cm']>=8).sum()) if len(ce_cln) else 0})", flush=True)
    if len(ce_cln):
        print(ce_cln[["iid1", "iid2", "ch", "StartBP", "EndBP", "length_cm", "anc_snps_per_cm", "gp99_ibs0_in", "raw_rat_all", "raw_z_all", "raw_verified"]].head(15).to_string(index=False), flush=True)
    print("\n--- Top Within-Era / 4d-vs-4b Clean Pairs ---", flush=True)
    w_cln = within_df[within_df["clean_cm6"] > 0]
    if len(w_cln):
        print(w_cln.head(10)[["iid1", "iid2", "group1", "group2", "clean_n6", "clean_cm6", "clean_n8", "clean_cm8", "raw_rat6_all", "raw_z6_all"]].to_string(index=False), flush=True)
    else:
        print("Zero clean >=6 cM within-4d or 4d-vs-4b pairs.", flush=True)
    print(f"\nStage 4d COMPLETE in {(time.time()-t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
