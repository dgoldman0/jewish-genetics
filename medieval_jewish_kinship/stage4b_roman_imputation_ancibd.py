#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4b (on geekom):
Gated Diploid Imputation (GLIMPSE2) & Short-IBD (6-12+ cM ancIBD) Cross-Era Bridge Test
across 17 High-Coverage Roman, Late Antique, & Early Medieval Genomes:
  - 8 European -oLevant outliers (6 capture .AG/.TW + 2 shotgun .SG: R1550, R11550)
  - 2 Venosa 700 CE capture genomes (VEN015, VEN013)
  - 7 Ancestry- & coverage-matched Roman/Punic null controls (5 capture + 2 .SG: R32, R51)

Enforces the ROQ12 Stage 3b coverage-floor lesson (GP>=0.99 >= 65% gate), uses 4-connection
HTTP aria2c with strict ENA MD5/SHA-256 verification, pipelines 1-ahead download alongside
GLIMPSE2 imputation (<=12 threads, <6.5 GB peak temp disk), verifies every >=6 cM tract
directly against imputation-free raw AADR 2M genotypes and GP>=0.99 IBS0, and evaluates
cohort differences with sample-level permutation tests.

Outputs:
  - outputs/stage4b_inputs.tsv
  - outputs/stage4b_imputation_qc.tsv
  - outputs/stage4b_within_era_pairs.tsv
  - outputs/stage4b_cross_era_pairs.tsv
  - outputs/stage4b_tracts_verified.tsv
  - outputs/stage4b_cohort_tests.tsv
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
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
S4B = WORK / "stage4b"
DL_DIR = S4B / "dl_tmp"
MASK_DIR = S4B / "masked_tmp"
G_DIR = S4B / "glimpse2_tmp"
DERIVED_ROOT = default_derived_root()
DERIVED_S4B = DERIVED_ROOT / "medieval_jewish_kinship_stage4b"
NPZ_DIR = DERIVED_S4B / "imputed_npz"
QC_DIR = DERIVED_S4B / "qc_json"
H5_DIR = S4B / "h5_49"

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
HIST_NPZ = WORK / "medieval_jewish_and_hist_2m.npz"
AADR_2M_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
ROSTER_TSV = OUT / "historical_roster.tsv"

GRCH37_CHR1_LEN = 249_250_621
COV_GATE_GP99 = 0.65

# Verified ENA Option B manifest (17 nuclear files, 20.19 GB exact; sorted ascending by bytes
# so smallest genomes act as an immediate <3 min end-to-end smoke test)
STAGE4B_MANIFEST = [
    # (genetic_id, study, run_acc, cohort, assay, locality, date_ce, dist4d_medjew, expected_bytes, expected_md5, url)
    ("VEN013.AG", "PRJEB42866", "ERR6437059", "VENOSA",      "CAP", "Italy_Venosa_700CE",        700,  1.54,  116539816, "8075b004370c2fed16b1e4e2213a8a43", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR643/ERR6437059/VEN013.1240K.bam"),
    ("I35287.TW", "PRJEB86313", "ERR14666809", "CTRL_CAP",   "CAP", "Tunisia_Carthage_-325CE",  -325,  0.30,  378758422, "2844c021661138b1f9c2672a10f4e2bd", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR146/ERR14666809/I35287.bam"),
    ("VEN015.AG", "PRJEB42866", "ERR6437061", "VENOSA",      "CAP", "Italy_Venosa_700CE",        700,  1.20,  408122806, "47890a7f76a63d51684bbe30596147c0", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR643/ERR6437061/VEN015.1240K.bam"),
    ("I33809.TW", "PRJEB78863", "ERR15663634", "EUR_OLEVANT","CAP", "Croatia_Hvar_400CE",        400,  1.45,  504782668, "9791939d7730f9b27df57ceba6a3261c", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR156/ERR15663634/I33809.bam"),
    ("IND009.AG", "PRJEB54899", "ERR10036303", "EUR_OLEVANT","CAP", "Germany_AltInden_600CE",    600,  0.42,  534781169, "b69ff91654e070efcd319c6cb0953986", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10036303/IND009.A0101.TF1.1.fastq.gz"),
    ("I33893.TW", "PRJEB78863", "ERR15663923", "EUR_OLEVANT","CAP", "Croatia_Hvar_400CE",        400,  0.97,  713074206, "9c42066ac6eb0564e7b95e1c49bf8fd4", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR156/ERR15663923/I33893.bam"),
    ("I28504.AG", "PRJEB86313", "ERR14666790", "CTRL_CAP",   "CAP", "Tunisia_Carthage_-387CE",  -387,  0.16,  781761784, "515fe72b3b715836cf01ded4046f5a49", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR146/ERR14666790/I28504.bam"),
    ("I7833.AG",  "PRJEB54831", "ERR10043446", "CTRL_CAP",   "CAP", "Greece_Marathon_340CE",     340,  0.30,  785834543, "1b5614609bac3b6cafd4aa89363a4d78", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10043446/I7833.bam"),
    ("I22119.AG", "PRJEB86313", "ERR14666647", "EUR_OLEVANT","CAP", "Italy_Sardinia_-275CE",    -275,  1.71,  811680620, "dca047d6c6560aacdbf258e92ec789a2", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR146/ERR14666647/I22119.bam"),
    ("I26707.AG", "PRJEB66422", "ERR12121235", "CTRL_CAP",   "CAP", "Croatia_Trogir_100CE",      100,  0.41,  829800609, "b0779d59e4f9b87c6a73849342b4d238", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12121235/I26707.1240k.bam"),
    ("I26709.AG", "PRJEB66422", "ERR12121239", "EUR_OLEVANT","CAP", "Croatia_Trogir_450CE",      450,  0.88, 1005084084, "9cd3cf47a5ebae1ac70a853581e7bc71", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12121239/I26709.1240k.bam"),
    ("I26932.AG", "PRJEB86313", "ERR14666738", "CTRL_CAP",   "CAP", "Spain_Malaga_-280CE",      -280,  0.42, 1114011082, "06c1224558c3075b83d97c4602868739", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR146/ERR14666738/I26932.bam"),
    ("I26753.AG", "PRJEB66422", "ERR12121263", "EUR_OLEVANT","CAP", "Croatia_Osijek_250CE",      250,  0.45, 1433688568, "3ce36b8320ec8a41eb00632535c11318", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR121/ERR12121263/I26753.1240k.bam"),
    ("R32.SG",    "PRJEB32566", "ERR3555256",  "CTRL_SG",    "SG",  "Italy_Rome_500CE",          500,  0.18, 2100241337, "eaae705ce083c8333315a89cc6e4a072", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR355/ERR3555256/R32.bam"),
    ("R1550.SG",  "PRJEB32566", "ERR3555248",  "EUR_OLEVANT","SG",  "Italy_Rome_136CE",          136,  0.67, 2619524947, "9be0d896694596f7ede2fee6dd7c0966", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR355/ERR3555248/R1550.bam"),
    ("R11550.SG", "PRJEB53564", "ERR9856871",  "EUR_OLEVANT","SG",  "France_Moselle_341CE",      341,  0.76, 3009100751, "b692a540f80708b203add3ca48a38e0b", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR985/ERR9856871/11550.bam"),
    ("R51.SG",    "PRJEB32566", "ERR3556046",  "CTRL_SG",    "SG",  "Italy_Rome_200CE",          200,  0.24, 3047057032, "dfdc55718d7bf030bda2ca7e2c0fb2c7", "http://ftp.sra.ebi.ac.uk/vol1/run/ERR355/ERR3556046/R51.bam"),
]


def run_cmd(cmd: list[str] | str, shell: bool = False) -> None:
    res = subprocess.run(cmd, shell=shell, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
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
    """Align ancient single-end FASTQ to hs37d5 using bwa mem -t 10 (~1-2 min vs 35+ min for bwa aln)."""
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
    """
    Single-pass BAM build check, autosomal QC, chr22 5'/3' deamination check,
    contig normalization ('chr1' -> '1' if needed), MQ>=30 dedup filtering, and 2bp end-masking.
    """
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
            raise RuntimeError(f"{gid}: unexpected chr1 length {chr1_len} != {GRCH37_CHR1_LEN} (not GRCh37/hs37d5!)")

        # Build clean normalized header (1..22, X, Y, MT, ...)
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
                # chr22 damage audit on first 80k chr22 reads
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
                # Mask 2bp terminal base qualities for GLIMPSE2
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


def extract_one_chr_from_bcf(args: tuple[int, str, str]) -> tuple[int, np.ndarray, np.ndarray, int, float]:
    """Extract GT (int8, N x 2) and GP (float32, N x 3) at exact te32 ch{ch}.h5 sites."""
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


def impute_and_extract_genome(gid: str, masked_bam: Path, te32_meta: dict) -> dict:
    """Run GLIMPSE2 across chr1..22 (12 workers x 1 thr = 12 thr, bit-for-bit identical & 42% faster), extract compact .npz, and clean BCFs."""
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
                jobs.append((ch, bin_ref, obcf))
        chr_bcfs[ch] = bcfs_c

    def run_phase(job):
        ch, bin_ref, obcf = job
        tmp = obcf.with_name(obcf.name + ".tmp.bcf")
        run_cmd([G_PHASE, "--bam-list", str(bamlist), "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"])
        tmp.replace(obcf)
        run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
        return ch

    if jobs:
        with ThreadPoolExecutor(max_workers=12) as ex:
            for fut in as_completed([ex.submit(run_phase, j) for j in jobs]):
                fut.result()
    t_phase = time.time() - t0

    # Ligate all 22 chromosomes in parallel (6 workers x 2 threads)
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

    # Extract GT & GP at exact te32 sites across chr1..22 in parallel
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

    # Concatenate in chr1..22 order matching te32 offsets
    gt_all = np.concatenate([gt_by_ch[ch] for ch in range(1, 23)], axis=0)
    gp_all = np.concatenate([gp_by_ch[ch] for ch in range(1, 23)], axis=0)
    max_gp = np.max(gp_all, axis=1)
    gp99_frac = float((max_gp >= 0.99).mean())
    gp95_frac = float((max_gp >= 0.95).mean())
    gp99_mask = max_gp >= 0.99
    het_gp99 = float((gp_all[gp99_mask, 1] >= 0.99).mean()) if gp99_mask.any() else float("nan")
    mean_info = float(np.mean(infos)) if infos else float("nan")

    # Quick diploid ROH screen on GP (4 cM & 8 cM thresholds via 2-state HMM on P(hom))
    roh4, roh8, n_roh4 = call_diploid_roh(gp_by_ch, te32_meta)

    npz_path = NPZ_DIR / f"{gid}.npz"
    tmp_npz = npz_path.with_name(npz_path.name + ".tmp.npz")
    np.savez_compressed(str(tmp_npz), gt=gt_all, gp=gp_all)
    tmp_npz.replace(npz_path)

    # Immediately clean up all temporary GLIMPSE2 chunks & ligated BCFs (~1.5 GB freed!)
    shutil.rmtree(g_sub, ignore_errors=True)
    t_tot = time.time() - t0
    print(
        f"  [GLIMPSE2 {gid}] done in {t_tot:.1f}s (phase={t_phase:.1f}s, lig={t_lig:.1f}s) | "
        f"GP>=0.99={gp99_frac*100:.1f}%, INFO={mean_info:.3f}, het={het_gp99*100:.1f}%, "
        f"ROH>=4cM={roh4:.1f}cM (n={n_roh4}), ROH>=8cM={roh8:.1f}cM | npz={npz_path.stat().st_size/1e6:.1f} MB",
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
    }


def call_diploid_roh(gp_by_ch: dict[int, np.ndarray], te32_meta: dict, eps_het: float = 0.008) -> tuple[float, float, int]:
    """Simple 2-state diploid ROH HMM on imputed GP (state 0 = outbred, state 1 = ROH) across chr1..22."""
    sum4, sum8, n4 = 0.0, 0.0, 0
    for ch in range(1, 23):
        gp = gp_by_ch[ch]
        af = te32_meta[ch]["af"]
        cm = te32_meta[ch]["cm"]
        # Use informative polymorphic sites (MAF >= 0.05) thinned at >= 0.02 cM to curb LD
        keep = (af >= 0.05) & (af <= 0.95) & (np.max(gp, axis=1) >= 0.90)
        idx = np.flatnonzero(keep)
        if idx.size < 100:
            continue
        # Greedy 0.02 cM thinning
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
        # Emission likelihoods: outbred HWE vs ROH (only homozygotes + small error eps_het)
        ll0 = np.log(np.maximum(gp_s[:, 0] * q * q + gp_s[:, 1] * 2.0 * p * q + gp_s[:, 2] * p * p, 1e-12))
        e1_0 = (1.0 - eps_het) * q + eps_het * q * q
        e1_1 = eps_het * 2.0 * p * q
        e1_2 = (1.0 - eps_het) * p + eps_het * p * p
        ll1 = np.log(np.maximum(gp_s[:, 0] * e1_0 + gp_s[:, 1] * e1_1 + gp_s[:, 2] * e1_2, 1e-12))
        d_m = np.maximum(np.diff(cm[idx]) * 0.01, 1e-6)
        M = idx.size
        pi0, pi1 = 0.97, 0.03
        # Stay probabilities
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
        # Extract ROH segments >= 4 cM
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
    """
    Load unpacked raw AADR 2M pseudo-haploid genotypes (0=A2/A2, 1=het, 2=A1/A1, 3=missing)
    strictly for target_gids, alongside A1/A2 alleles from the official AADR .snp file so
    imputation polarity concordance is exact.
    """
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
        for g in target_gids:
            idx = gid_to_idx.get(g)
            if idx is None:
                raise KeyError(f"{g} not found in {HIST_NPZ}")
            b = packed[idx]
            buf[0::4] = (b >> 6) & 3
            buf[1::4] = (b >> 4) & 3
            buf[2::4] = (b >> 2) & 3
            buf[3::4] = b & 3
            rows[g] = buf[:n_snp].copy()

    # Read A1/A2 bases from official AADR 2M .snp file mapped by (chr, bp37)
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

    return {
        "chrom": chrom, "bp37": bp37, "cm": cm, "is_tv": is_tv,
        "a1": a1, "a2": a2, "rows": rows,
    }


def compute_raw_aadr_concordance(gid: str, te32_meta: dict, aadr: dict) -> dict:
    """Compare GLIMPSE2 GP>=0.99 homozygous calls directly against polarity-aligned raw AADR 2M calls."""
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
            # Imputed allele: REF if g0>=0.99 else ALT
            imp_base = ref_c[i] if g0 >= 0.99 else alt_c[i]
            # Raw AADR allele: A1 if raw_g==2 else A2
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


def build_merged_h5_one_chr(args: tuple[int, list[str], int, int]) -> int:
    """Append all 17 Stage 4b genomes onto read-only te32 ch{ch}.h5 -> H5_DIR/ch{ch}.h5."""
    ch, s4b_ids, off, nvar = args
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

    n_new = len(s4b_ids)
    gt_new = np.empty((nvar, n_new, 2), dtype=np.int8)
    gp_new = np.empty((nvar, n_new, 3), dtype=np.float32)
    for j, gid in enumerate(s4b_ids):
        with np.load(str(NPZ_DIR / f"{gid}.npz")) as z:
            gt_new[:, j, :] = z["gt"][off : off + nvar]
            gp_new[:, j, :] = z["gp"][off : off + nvar]

    gt49 = np.concatenate([gt32, gt_new], axis=1)
    gp49 = np.concatenate([gp32, gp_new], axis=1)
    s49 = s32 + s4b_ids
    tmp = dst_h5.with_name(dst_h5.name + ".tmp.h5")
    with h5py.File(str(tmp), "w") as df:
        df.create_dataset("samples", data=np.array(s49, dtype="S64"))
        df.create_dataset("variants/POS", data=pos, compression="gzip")
        df.create_dataset("variants/MAP", data=vmap, compression="gzip")
        df.create_dataset("variants/AF_ALL", data=af, compression="gzip")
        df.create_dataset("variants/REF", data=ref, compression="gzip")
        df.create_dataset("variants/ALT", data=alt, compression="gzip")
        df.create_dataset("calldata/GT", data=gt49, compression="gzip")
        df.create_dataset("calldata/GP", data=gp49, compression="gzip")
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


def verify_tracts_gp_ibs0_and_raw_aadr(
    tracts_df: pd.DataFrame,
    s49_ids: list[str],
    aadr: dict,
) -> tuple[pd.DataFrame, dict]:
    """
    For EVERY >=6 cM ancIBD tract, compute:
      1) Imputed GP>=0.99 opposite-homozygote IBS0 inside the tract vs genome-wide outside
      2) Imputation-free raw AADR 2M mismatch p0 inside the tract vs genome-wide outside
         (all SNPs + transversions, exact binomial Z against pair's own genome-wide p0_out).
    Also returns pair-level pooled raw AADR verification across >=6 cM and >=8 cM tracts.
    """
    if len(tracts_df) == 0:
        return tracts_df, {}

    sid_to_h5 = {s: i for i, s in enumerate(s49_ids)}
    unique_pairs = sorted({(str(r.iid1), str(r.iid2)) for r in tracts_df.itertuples(index=False)})

    # 1. Precompute genome-wide GP>=0.99 IBS0 + per-tract GP>=0.99 IBS0 chromosome by chromosome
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
            gp = sf["calldata/GP"][:]  # (N, 49, 3)
        hom0 = gp[:, :, 0] >= 0.99
        hom2 = gp[:, :, 2] >= 0.99
        called99 = np.max(gp, axis=2) >= 0.99

        # Genome-wide IBS0 for every pair that has >=1 tract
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

    # 2. Imputation-free raw AADR 2M mismatch inside vs outside each tract & pooled per pair
    a_chr = aadr["chrom"]
    a_bp = aadr["bp37"]
    a_tv = aadr["is_tv"]
    a_rows = aadr["rows"]
    # Mask MHC & chr8p23 for clean raw AADR baseline
    clean_mask = ~(
        ((a_chr == 6) & (a_bp >= 25_000_000) & (a_bp <= 35_000_000))
        | ((a_chr == 8) & (a_bp >= 7_000_000) & (a_bp <= 13_000_000))
    )

    pair_tracts_map = collections.defaultdict(list)
    for idx, r in tracts_df.iterrows():
        pair_tracts_map[(str(r["iid1"]), str(r["iid2"]))].append(
            (idx, int(r["ch"]), int(r["StartBP"]), int(r["EndBP"]), float(r["lengthM"]) * 100.0)
        )

    t_cols = {
        "gp99_n_in": [], "gp99_ibs0_in": [], "gp99_ibs0_out": [],
        "raw_n_in_all": [], "raw_p0_in_all": [], "raw_p0_out_all": [], "raw_rat_all": [], "raw_z_all": [],
        "raw_n_in_tv": [], "raw_p0_in_tv": [], "raw_p0_out_tv": [], "raw_rat_tv": [], "raw_z_tv": [],
        "raw_verified": [],
    }
    row_res = {}
    pair_pooled = {}

    for (u, v), tlist in pair_tracts_map.items():
        gu = a_rows[u]
        gv = a_rows[v]
        valid = clean_mask & ((gu == 0) | (gu == 2)) & ((gv == 0) | (gv == 2))
        mm = (gu != gv)
        # Union mask of all >=6 cM tracts for clean genome-wide outside baseline
        in_any6 = np.zeros(a_chr.size, dtype=bool)
        in_any8 = np.zeros(a_chr.size, dtype=bool)
        per_t_masks = []
        for idx, ch, sbp, ebp, lcm in tlist:
            tm = (a_chr == ch) & (a_bp >= sbp) & (a_bp <= ebp)
            in_any6 |= tm
            if lcm >= 8.0:
                in_any8 |= tm
            per_t_masks.append((idx, tm))

        out_all = valid & (~in_any6)
        out_tv = out_all & a_tv
        p0_out_all = float(mm[out_all].mean()) if out_all.any() else float("nan")
        p0_out_tv = float(mm[out_tv].mean()) if out_tv.any() else float("nan")

        # Pair-level pooled stats (>=6 cM and >=8 cM)
        def pooled_stats(mask_in: np.ndarray) -> tuple:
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

        pair_pooled[(u, v)] = {
            "p0_out_all": round(p0_out_all, 5),
            "p0_out_tv": round(p0_out_tv, 5),
            "pool6": pooled_stats(in_any6),
            "pool8": pooled_stats(in_any8),
        }

        gw_n = pair_gw_n[(u, v)]
        gw_i0 = pair_gw_ibs0[(u, v)]
        for idx, tm in per_t_masks:
            n_gp = tract_gp_n[idx]
            i0_gp = tract_gp_ibs0[idx]
            ibs0_in = i0_gp / max(1, n_gp)
            ibs0_out = (gw_i0 - i0_gp) / max(1, gw_n - n_gp)

            ma = valid & tm
            mt = ma & a_tv
            na = int(ma.sum()); nt = int(mt.sum())
            pa = float(mm[ma].mean()) if na > 0 else float("nan")
            pt = float(mm[mt].mean()) if nt > 0 else float("nan")
            ra = pa / p0_out_all if (na > 0 and p0_out_all > 0) else float("nan")
            rt = pt / p0_out_tv if (nt > 0 and p0_out_tv > 0) else float("nan")
            za = (p0_out_all - pa) / math.sqrt(max(1e-12, p0_out_all * (1.0 - p0_out_all) / na)) if na >= 10 else float("nan")
            zt = (p0_out_tv - pt) / math.sqrt(max(1e-12, p0_out_tv * (1.0 - p0_out_tv) / nt)) if nt >= 5 else float("nan")
            # Tract considered raw-AADR supported if GP>=0.99 IBS0 < 0.01 AND raw AADR mismatch ratio < 0.88 (Z >= +1.5)
            ver = bool(
                n_gp >= 100 and ibs0_in < 0.010
                and na >= 30 and np.isfinite(ra) and ra < 0.88 and np.isfinite(za) and za >= 1.5
            )
            row_res[idx] = (
                n_gp, round(ibs0_in, 5), round(ibs0_out, 5),
                na, round(pa, 5) if np.isfinite(pa) else np.nan, round(p0_out_all, 5),
                round(ra, 4) if np.isfinite(ra) else np.nan, round(za, 2) if np.isfinite(za) else np.nan,
                nt, round(pt, 5) if np.isfinite(pt) else np.nan, round(p0_out_tv, 5),
                round(rt, 4) if np.isfinite(rt) else np.nan, round(zt, 2) if np.isfinite(zt) else np.nan,
                ver,
            )

    out_df = tracts_df.copy()
    col_names = list(t_cols.keys())
    for ci, cname in enumerate(col_names):
        out_df[cname] = [row_res[idx][ci] for idx in out_df.index]
    return out_df, pair_pooled


def perm_test_two_groups(vals_a: np.ndarray, vals_b: np.ndarray, n_perm: int = 20_000, seed: int = 42) -> tuple[float, float, float]:
    """One-sided (A > B) exact/MC sample-level permutation p-value + Mann-Whitney U p-value."""
    if len(vals_a) == 0 or len(vals_b) == 0:
        return float("nan"), float("nan"), float("nan")
    obs_diff = float(np.mean(vals_a) - np.mean(vals_b))
    comb = np.concatenate([vals_a, vals_b])
    na = len(vals_a)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(comb)
        if float(np.mean(perm[:na]) - np.mean(perm[na:])) >= obs_diff - 1e-12:
            ge += 1
    p_perm = (ge + 1.0) / (n_perm + 1.0)
    try:
        _, p_mw = stats.mannwhitneyu(vals_a, vals_b, alternative="greater")
        p_mw = float(p_mw)
    except ValueError:
        p_mw = float("nan")
    return obs_diff, p_perm, p_mw


def configure_storage(derived_root_override: str | None = None) -> None:
    global DERIVED_ROOT, DERIVED_S4B, NPZ_DIR, QC_DIR, TE32_H5_DIR
    DERIVED_ROOT = default_derived_root(derived_root_override)
    DERIVED_S4B = DERIVED_ROOT / "medieval_jewish_kinship_stage4b"
    TE32_H5_DIR = resolve_existing_path(
        HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5",
        DERIVED_ROOT / "te32_glimpse2" / "ancibd_h5",
    )
    for d in (WORK, OUT, S4B, DL_DIR, MASK_DIR, G_DIR, H5_DIR):
        d.mkdir(parents=True, exist_ok=True)
    NPZ_DIR = bind_durable_dir(DERIVED_S4B / "imputed_npz", S4B / "imputed_npz")
    QC_DIR = bind_durable_dir(DERIVED_S4B / "qc_json", S4B / "qc_json")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Stage 4b 17-genome Roman/LA/EM GLIMPSE2 imputation with durable derived_calls archival.")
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
        f"=== Stage 4b: 17-Genome Roman/LA/EM Diploid Imputation & Short-IBD Cross-Era Test "
        f"(durable={DERIVED_S4B}; release_bams={args.release_bams}) ===",
        flush=True,
    )
    s32_ids, te32_meta = load_te32_metadata()
    s4b_ids = [r[0] for r in STAGE4B_MANIFEST]
    print(f"Loaded te32 metadata ({len(s32_ids)} genomes, {sum(m['n'] for m in te32_meta.values()):,} autosomal SNPs).", flush=True)

    print("Loading raw AADR 2M genotypes + A1/A2 polarity for 49 genomes...", flush=True)
    aadr = load_aadr_2m_alleles_and_rows(s32_ids + s4b_ids)
    print(f"Raw AADR 2M loaded ({aadr['chrom'].size:,} SNPs).", flush=True)

    # Identify genomes still needing download + imputation
    todo_idx = [
        i for i, row in enumerate(STAGE4B_MANIFEST)
        if not ((NPZ_DIR / f"{row[0]}.npz").exists() and (QC_DIR / f"{row[0]}.json").exists())
    ]
    print(f"Checkpoints present: {len(STAGE4B_MANIFEST) - len(todo_idx)} / {len(STAGE4B_MANIFEST)}; remaining: {len(todo_idx)}", flush=True)

    def fetch_one(row: tuple) -> tuple[Path, int, str, str]:
        gid, study, racc, cohort, assay, loc, date_ce, d4d, exp_b, exp_md5, url = row
        fname = url.split("/")[-1]
        dest = DL_DIR / f"{gid}_{fname}"
        n, md5, sha = download_ena_aria2c(url, dest, expected_md5=exp_md5)
        return dest, n, md5, sha

    # Pipelined 1-ahead download + sequential GLIMPSE2 (strictly 1 aria2c -x 4 -s 4 at a time!)
    dl_exec = ThreadPoolExecutor(max_workers=1)
    pending_fut = None
    if todo_idx:
        pending_fut = dl_exec.submit(fetch_one, STAGE4B_MANIFEST[todo_idx[0]])

    for pos_k, idx in enumerate(todo_idx):
        row = STAGE4B_MANIFEST[idx]
        gid, study, racc, cohort, assay, loc, date_ce, d4d, exp_b, exp_md5, url = row
        print(f"\n--- [{pos_k+1}/{len(todo_idx)}] Processing {gid} ({cohort}, {loc}, {exp_b/1e6:.1f} MB) ---", flush=True)
        dl_path, n_bytes, md5, sha = pending_fut.result()

        # Immediately kick off next genome's 4-connection download while GLIMPSE2 runs on current genome
        if pos_k + 1 < len(todo_idx):
            nxt_row = STAGE4B_MANIFEST[todo_idx[pos_k + 1]]
            print(f"  [Prefetch -> {nxt_row[0]} ({nxt_row[8]/1e6:.1f} MB) in background via 4-conn HTTP aria2c]", flush=True)
            pending_fut = dl_exec.submit(fetch_one, nxt_row)
        else:
            pending_fut = None

        # Prepare BAM (align if FASTQ, else use BAM directly)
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

        # GLIMPSE2 imputation + compact extraction directly into durable NPZ_DIR
        imp_qc = impute_and_extract_genome(gid, masked_bam, te32_meta)

        # Polarity-aligned raw AADR 2M concordance
        conc_qc = compute_raw_aadr_concordance(gid, te32_meta, aadr)
        print(
            f"  [Raw AADR Concordance {gid}] all={conc_qc['raw_conc_all']*100:.2f}% ({conc_qc['raw_conc_n_all']:,}), "
            f"TV={conc_qc['raw_conc_tv']*100:.2f}% ({conc_qc['raw_conc_n_tv']:,})",
            flush=True,
        )

        rec = {
            "genetic_id": gid, "study": study, "run_accession": racc, "cohort": cohort,
            "assay": assay, "locality": loc, "date_ce": date_ce, "dist4d_medjew": d4d,
            "bytes": n_bytes, "md5": md5, "sha256": sha, "url": url,
            **bam_qc, **imp_qc, **conc_qc,
        }
        qc_path = QC_DIR / f"{gid}.json"
        qc_path.write_text(json.dumps(rec, indent=2))
        release_inputs_if_verified(
            release_enabled=args.release_bams,
            raw_paths=raw_release_paths,
            durable_root=DERIVED_ROOT,
            cohort_dir=DERIVED_S4B,
            required_derived=[NPZ_DIR / f"{gid}.npz", qc_path],
            origin="medieval_jewish_kinship_stage4b",
            label=gid,
        )

    dl_exec.shutdown(wait=True)

    # Collate inputs & QC tables across all 17 genomes
    qc_rows = [json.loads((QC_DIR / f"{r[0]}.json").read_text()) for r in STAGE4B_MANIFEST]
    qc_df = pd.DataFrame(qc_rows)
    inp_cols = ["genetic_id", "study", "run_accession", "cohort", "assay", "locality", "date_ce", "bytes", "md5", "sha256", "build_chr1_len", "contig_style", "url"]
    qc_df[inp_cols].to_csv(OUT / "stage4b_inputs.tsv", sep="\t", index=False)
    qc_out_cols = [
        "genetic_id", "cohort", "assay", "locality", "date_ce", "dist4d_medjew",
        "aut_reads_q30", "mean_read_len", "aut_cov_est", "ct_5p_pos1_pct", "ga_3p_pos1_pct",
        "n_sites_matched", "gp99_frac", "gp95_frac", "mean_info", "het_rate_gp99",
        "raw_conc_n_all", "raw_conc_all", "raw_conc_n_tv", "raw_conc_tv",
        "roh_sum4_cm", "roh_n4", "roh_sum8_cm", "pass_cov_gate",
    ]
    qc_df[qc_out_cols].to_csv(OUT / "stage4b_imputation_qc.tsv", sep="\t", index=False)
    n_pass = int(qc_df["pass_cov_gate"].sum())
    print(f"\n[QC Summary] {n_pass} / {len(qc_df)} Stage 4b genomes pass GP>=0.99 >= {COV_GATE_GP99*100:.0f}% gate.", flush=True)

    # Build temporary merged 49-sample HDF5s (chr1..22)
    t_h5 = time.time()
    print("\nBuilding temporary merged 49-genome HDF5s (32 te32 + 17 Stage 4b) across chr1..22...", flush=True)
    h5_args = [(ch, s4b_ids, te32_meta[ch]["offset"], te32_meta[ch]["n"]) for ch in range(1, 23)]
    with ProcessPoolExecutor(max_workers=8) as ex:
        list(ex.map(build_merged_h5_one_chr, h5_args))
    print(f"Merged H5 build finished in {time.time()-t_h5:.1f}s.", flush=True)

    # Run ancIBD (min_cm=6.0) on all 136 within-Stage-4b + 544 cross-era pairs = 680 pairs
    s49_ids = s32_ids + s4b_ids
    within_pairs = [(s4b_ids[i], s4b_ids[j]) for i in range(len(s4b_ids)) for j in range(i + 1, len(s4b_ids))]
    cross_pairs = [(g4, g32) for g4 in s4b_ids for g32 in s32_ids]
    all_pairs = within_pairs + cross_pairs
    print(f"Running ancIBD (min_cm=6.0) on {len(all_pairs)} pairs ({len(within_pairs)} within-era + {len(cross_pairs)} cross-era)...", flush=True)
    t_ibd = time.time()
    dfs = []
    with ProcessPoolExecutor(max_workers=10) as ex:
        for ch, df in ex.map(run_ancibd_one_chr, [(ch, s49_ids, all_pairs) for ch in range(1, 23)]):
            if df is not None and len(df) > 0:
                df = df.copy()
                df["ch"] = ch
                dfs.append(df)
    tracts_df = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame(columns=["Start", "End", "StartM", "EndM", "length", "lengthM", "ch", "iid1", "iid2", "StartBP", "EndBP"])
    print(f"ancIBD finished in {time.time()-t_ibd:.1f}s: {len(tracts_df):,} raw tracts >= 6.0 cM.", flush=True)

    # Canonicalize tract pair order to match all_pairs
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

    # Verify every >=6 cM tract against GP>=0.99 IBS0 and imputation-free raw AADR 2M
    print("Verifying all >=6.0 cM tracts on GP>=0.99 IBS0 & imputation-free raw AADR 2M...", flush=True)
    t_ver = time.time()
    tracts_ver, pair_pooled = verify_tracts_gp_ibs0_and_raw_aadr(tracts_df, s49_ids, aadr)
    print(f"Tract verification finished in {time.time()-t_ver:.1f}s.", flush=True)

    # Attach metadata to tracts and write stage4b_tracts_verified.tsv
    roster = pd.read_csv(ROSTER_TSV, sep="\t")
    gid_to_grp = dict(zip(roster["genetic_id"], roster["group_id"]))
    s4b_meta = {r["genetic_id"]: r for r in qc_rows}

    def med_stratum(g32: str) -> str:
        if g32.startswith("ROQ"):
            return "Tarrega_West" if "West" in gid_to_grp.get(g32, "") else "Tarrega_Iberian"
        return "Erfurt_ME" if "lowEastEU" in gid_to_grp.get(g32, "") else "Erfurt_EU"

    if len(tracts_ver):
        tracts_ver["pair_type"] = ["WITHIN_4B" if (u in s4b_meta and v in s4b_meta) else "CROSS_ERA" for u, v in zip(tracts_ver["iid1"], tracts_ver["iid2"])]
        tracts_ver["cohort1"] = [s4b_meta[u]["cohort"] for u in tracts_ver["iid1"]]
        tracts_ver["cohort2"] = [s4b_meta[v]["cohort"] if v in s4b_meta else med_stratum(v) for v in tracts_ver["iid2"]]
        tracts_ver = tracts_ver.sort_values(["pair_type", "length_cm"], ascending=[True, False]).reset_index(drop=True)
    tracts_ver.to_csv(OUT / "stage4b_tracts_verified.tsv", sep="\t", index=False)

    # Aggregate pair tables (within-era & cross-era)
    tr_by_pair = collections.defaultdict(list)
    if len(tracts_ver):
        for r in tracts_ver.itertuples(index=False):
            tr_by_pair[(r.iid1, r.iid2)].append(r)

    def summarize_pair(u: str, v: str, is_cross: bool) -> dict:
        tl = tr_by_pair.get((u, v), [])
        lens = [float(x.length_cm) for x in tl]
        ver_lens = [float(x.length_cm) for x in tl if bool(x.raw_verified)]
        pp = pair_pooled.get((u, v))
        if pp:
            na6, ra6, za6, nt6, rt6, zt6 = pp["pool6"]
            na8, ra8, za8, nt8, rt8, zt8 = pp["pool8"]
        else:
            na6 = nt6 = na8 = nt8 = 0
            ra6 = za6 = rt6 = zt6 = ra8 = za8 = rt8 = zt8 = float("nan")
        rec = {
            "iid1": u, "iid2": v,
            "cohort1": s4b_meta[u]["cohort"],
            "assay1": s4b_meta[u]["assay"],
            "gp99_1": s4b_meta[u]["gp99_frac"],
            "cohort2": med_stratum(v) if is_cross else s4b_meta[v]["cohort"],
            "is_dup_i14852": bool(is_cross and v == "I14852.AG"),
            "n_tr6": sum(1 for x in lens if x >= 6.0),
            "sum_cm6": round(sum(x for x in lens if x >= 6.0), 3),
            "n_tr8": sum(1 for x in lens if x >= 8.0),
            "sum_cm8": round(sum(x for x in lens if x >= 8.0), 3),
            "n_tr10": sum(1 for x in lens if x >= 10.0),
            "sum_cm10": round(sum(x for x in lens if x >= 10.0), 3),
            "n_tr12": sum(1 for x in lens if x >= 12.0),
            "sum_cm12": round(sum(x for x in lens if x >= 12.0), 3),
            "max_cm": round(max(lens), 3) if lens else 0.0,
            "n_ver6": sum(1 for x in ver_lens if x >= 6.0),
            "sum_ver6": round(sum(x for x in ver_lens if x >= 6.0), 3),
            "n_ver8": sum(1 for x in ver_lens if x >= 8.0),
            "sum_ver8": round(sum(x for x in ver_lens if x >= 8.0), 3),
            "raw_n6_all": na6, "raw_rat6_all": round(ra6, 4) if np.isfinite(ra6) else np.nan, "raw_z6_all": round(za6, 2) if np.isfinite(za6) else np.nan,
            "raw_n6_tv": nt6, "raw_rat6_tv": round(rt6, 4) if np.isfinite(rt6) else np.nan, "raw_z6_tv": round(zt6, 2) if np.isfinite(zt6) else np.nan,
            "raw_n8_all": na8, "raw_rat8_all": round(ra8, 4) if np.isfinite(ra8) else np.nan, "raw_z8_all": round(za8, 2) if np.isfinite(za8) else np.nan,
        }
        return rec

    within_df = pd.DataFrame([summarize_pair(u, v, False) for u, v in within_pairs]).sort_values(["sum_cm8", "sum_cm6"], ascending=False)
    cross_df = pd.DataFrame([summarize_pair(u, v, True) for u, v in cross_pairs]).sort_values(["sum_cm8", "sum_cm6"], ascending=False)
    within_df.to_csv(OUT / "stage4b_within_era_pairs.tsv", sep="\t", index=False)
    cross_df.to_csv(OUT / "stage4b_cross_era_pairs.tsv", sep="\t", index=False)

    # Cohort-level sample-permuted statistical tests (unique 31 medieval targets, excluding duplicate I14852.AG)
    cu = cross_df[~cross_df["is_dup_i14852"]].copy()
    pass_ids = set(qc_df.loc[qc_df["pass_cov_gate"], "genetic_id"])
    cu_pass = cu[cu["iid1"].isin(pass_ids)].copy()

    # Per-Stage-4b-genome cross-era rates
    def per_genome_rates(df_sub: pd.DataFrame, med_filter: str) -> pd.DataFrame:
        if med_filter == "ALL_31":
            d = df_sub
        elif med_filter == "TARREGA_7":
            d = df_sub[df_sub["cohort2"].str.startswith("Tarrega")]
        elif med_filter == "ERFURT_ME_13":
            d = df_sub[df_sub["cohort2"] == "Erfurt_ME"]
        elif med_filter == "ERFURT_EU_11":
            d = df_sub[df_sub["cohort2"] == "Erfurt_EU"]
        else:
            raise ValueError(med_filter)
        g = d.groupby("iid1", as_index=False).agg(
            n_pairs=("iid2", "count"),
            mean_cm6=("sum_cm6", "mean"),
            mean_tr6=("n_tr6", "mean"),
            frac_any6=("n_tr6", lambda s: float((s > 0).mean())),
            mean_cm8=("sum_cm8", "mean"),
            mean_tr8=("n_tr8", "mean"),
            frac_any8=("n_tr8", lambda s: float((s > 0).mean())),
            mean_cm10=("sum_cm10", "mean"),
            mean_cm12=("sum_cm12", "mean"),
            mean_ver6=("sum_ver6", "mean"),
            mean_ver8=("sum_ver8", "mean"),
        )
        g["cohort"] = [s4b_meta[x]["cohort"] for x in g["iid1"]]
        g["assay"] = [s4b_meta[x]["assay"] for x in g["iid1"]]
        g["dist4d"] = [s4b_meta[x]["dist4d_medjew"] for x in g["iid1"]]
        g["gp99"] = [s4b_meta[x]["gp99_frac"] for x in g["iid1"]]
        return g

    test_rows = []
    comparisons = [
        ("EUR_OLEVANT_ALL_vs_CTRL_ALL",       lambda d: d["cohort"] == "EUR_OLEVANT",                             lambda d: d["cohort"].isin(["CTRL_CAP", "CTRL_SG"])),
        ("EUR_OLEVANT_D4Dlt1_vs_CTRL_ALL",    lambda d: (d["cohort"] == "EUR_OLEVANT") & (d["dist4d"] < 1.0),     lambda d: d["cohort"].isin(["CTRL_CAP", "CTRL_SG"])),
        ("EUR_OLEVANT_CAP_vs_CTRL_CAP",       lambda d: (d["cohort"] == "EUR_OLEVANT") & (d["assay"] == "CAP"),   lambda d: d["cohort"] == "CTRL_CAP"),
        ("EUR_OLEVANT_SG_vs_CTRL_SG",         lambda d: (d["cohort"] == "EUR_OLEVANT") & (d["assay"] == "SG"),    lambda d: d["cohort"] == "CTRL_SG"),
        ("VENOSA_vs_CTRL_CAP",                lambda d: d["cohort"] == "VENOSA",                                  lambda d: d["cohort"] == "CTRL_CAP"),
        ("OLEVANT_PLUS_VENOSA_vs_CTRL_ALL",   lambda d: d["cohort"].isin(["EUR_OLEVANT", "VENOSA"]),              lambda d: d["cohort"].isin(["CTRL_CAP", "CTRL_SG"])),
    ]
    metrics = ["mean_cm6", "mean_tr6", "mean_cm8", "mean_tr8", "mean_cm10", "mean_cm12", "mean_ver6", "mean_ver8"]

    for target_grp in ["ALL_31", "TARREGA_7", "ERFURT_ME_13", "ERFURT_EU_11"]:
        pg = per_genome_rates(cu_pass, target_grp)
        # Coverage/GP99 artifact check on ALL_31
        if target_grp == "ALL_31" and len(pg) >= 5:
            for met in ["mean_cm6", "mean_cm8", "mean_ver6"]:
                rho, p_sp = stats.spearmanr(pg["gp99"], pg[met])
                test_rows.append({
                    "target_medieval": target_grp,
                    "comparison": "COVERAGE_AUDIT_Spearman_gp99",
                    "metric": met,
                    "n_a": len(pg), "n_b": 0,
                    "mean_a": round(float(rho), 4) if np.isfinite(rho) else np.nan,
                    "mean_b": np.nan, "diff_a_minus_b": np.nan,
                    "p_perm_onesided": round(float(p_sp), 4) if np.isfinite(p_sp) else np.nan,
                    "p_mw_onesided": np.nan,
                })
        for cname, fa, fb in comparisons:
            ga = pg[fa(pg)]
            gb = pg[fb(pg)]
            for met in metrics:
                va = ga[met].to_numpy(dtype=np.float64)
                vb = gb[met].to_numpy(dtype=np.float64)
                diff, p_perm, p_mw = perm_test_two_groups(va, vb, n_perm=20_000, seed=42)
                test_rows.append({
                    "target_medieval": target_grp,
                    "comparison": cname,
                    "metric": met,
                    "n_a": int(len(va)), "n_b": int(len(vb)),
                    "mean_a": round(float(np.mean(va)), 4) if len(va) else np.nan,
                    "mean_b": round(float(np.mean(vb)), 4) if len(vb) else np.nan,
                    "diff_a_minus_b": round(diff, 4) if np.isfinite(diff) else np.nan,
                    "p_perm_onesided": round(p_perm, 4) if np.isfinite(p_perm) else np.nan,
                    "p_mw_onesided": round(p_mw, 4) if np.isfinite(p_mw) else np.nan,
                })

    pd.DataFrame(test_rows).to_csv(OUT / "stage4b_cohort_tests.tsv", sep="\t", index=False)

    # Verify all 17 durable imputed_npz + qc_json checkpoints before removing temporary merged H5s
    verify_and_record_derived(
        DERIVED_ROOT,
        DERIVED_S4B,
        [p for r in STAGE4B_MANIFEST for p in (NPZ_DIR / f"{r[0]}.npz", QC_DIR / f"{r[0]}.json")],
        origin="medieval_jewish_kinship_stage4b",
    )
    shutil.rmtree(H5_DIR, ignore_errors=True)

    # Print crisp console summary
    print("\n================ STAGE 4b SUMMARY ================", flush=True)
    pos_ctrl = within_df[((within_df["iid1"] == "I33809.TW") & (within_df["iid2"] == "I33893.TW")) | ((within_df["iid1"] == "I33893.TW") & (within_df["iid2"] == "I33809.TW"))]
    if len(pos_ctrl):
        r = pos_ctrl.iloc[0]
        print(f"Positive control I33809.TW x I33893.TW: ancIBD sum>=8cM={r['sum_cm8']:.1f} cM (n={r['n_tr8']}), sum>=6cM={r['sum_cm6']:.1f} cM, max={r['max_cm']:.1f} cM, raw_rat8={r['raw_rat8_all']}", flush=True)
    print("\nTop 10 within-Stage-4b pairs:", flush=True)
    print(within_df.head(10)[["iid1", "iid2", "cohort1", "cohort2", "n_tr6", "sum_cm6", "n_tr8", "sum_cm8", "max_cm", "n_ver6", "raw_rat6_all"]].to_string(index=False), flush=True)
    print("\nTop 15 cross-era pairs (Stage 4b x te32):", flush=True)
    print(cross_df.head(15)[["iid1", "iid2", "cohort1", "cohort2", "n_tr6", "sum_cm6", "n_tr8", "sum_cm8", "max_cm", "n_ver6", "raw_rat6_all", "raw_z6_all"]].to_string(index=False), flush=True)
    tdf = pd.DataFrame(test_rows)
    print("\nKey ALL_31 Cohort Tests (mean_cm6, mean_cm8, mean_ver6):", flush=True)
    print(tdf[(tdf["target_medieval"] == "ALL_31") & (tdf["metric"].isin(["mean_cm6", "mean_cm8", "mean_ver6"]))].to_string(index=False), flush=True)
    print(f"\nStage 4b COMPLETE in {(time.time()-t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
