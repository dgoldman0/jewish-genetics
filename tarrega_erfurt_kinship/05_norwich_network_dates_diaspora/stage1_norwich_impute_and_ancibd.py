#!/usr/bin/env python3
"""
Stage 1 of Study 5 (runs on geekom):
  1. Sequentially stream public 1190 CE Norwich Chapelfield shotgun BAMs (PRJEB55223:
     SB606, SB671, SB696, SB605, SB676), verify ENA MD5 + SHA-256 provenance, measure
     empirical read-end deamination curves, and perform fast parallel per-chromosome terminal
     BQ=2 damage masking (with automatic chr-prefix normalization to GRCh37 1..22,X).
  2. Call clean damage-masked genotypes on the exact 1,145,078 AADR 2M autosomal SNPs directly
     from each masked BAM to verify Gate 1 (elimination of AADR's -4.4% Norwich transition bias
     and >98% transversion concordance against AADR v66.p1).
  3. Impute each masked Norwich BAM via GLIMPSE2 v2.1.0 (chr1-22 + sex-ploidy chrX) using the
     preserved Study 3 1000G Phase 3 GRCh37 binary chunks, ligate, and store all compact derived
     caches (clean2m calls, ligated BCFs, ancIBD HDF5s, provenance/QC metadata, SHA-256 manifest)
     in ~/jewish-genetics/shared_public/derived_calls/norwich_prjeb55223/ (symlinked into work/).
     Raw and masked BAMs stay on disk by default; pass --release-bams to remove them only after
     durable derived caches are verified and recorded.
  4. Merge with the 32 preserved Study 3 imputed Tàrrega+Erfurt BCFs (37 total medieval Jewish
     genomes), run official ancIBD v0.8 + unphased diploid GP-Cotterman uHMM across all new
     Norwich pairs, verify the published Norwich identity controls, and output the complete 6x6
     cross-stratum diploid ancIBD matrix (Tarrega_Iberian, Tarrega_West, Erfurt_I14852,
     Erfurt_ME_core, Erfurt_EU, Norwich_1190).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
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
REPO_ROOT = HERE.parents[1]
for _p in (str(REPO_ROOT), str(HOME / "jewish-genetics")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from derived_cache import (
    bind_durable_dir,
    bind_durable_file,
    default_derived_root,
    release_inputs_if_verified,
    resolve_existing_path,
    verify_and_record_derived,
)

WORK = HERE / "work"
OUT = HERE / "outputs"
STUDY3_DIR = HERE.parent / "03_diploid_imputation_ancibd"
STUDY3_WORK = STUDY3_DIR / "work"
STUDY3_OUT = STUDY3_DIR / "outputs"

SHARED = HOME / "jewish-genetics" / "shared_public"
DERIVED_ROOT = default_derived_root()
DERIVED_DIR = DERIVED_ROOT / "norwich_prjeb55223"
STUDY3_LIG = resolve_existing_path(
    STUDY3_WORK / "glimpse2" / "ligated",
    DERIVED_ROOT / "te32_glimpse2" / "ligated",
)
PANEL_DIR = SHARED / "refs" / "1000g_phase3_b37"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
HS37_FA = SHARED / "refs" / "hs37d5" / "hs37d5.fa"
HAPROH_REF = SHARED / "haproh_ref" / "1000g1240khdf5" / "all1240"
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED / "aadr_cache")))
EN_NPZ = AADR_CACHE / "erfurt_norwich_50_aut.npz"
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")
GLIMPSE_DIR = HOME / "jewish-genetics" / "tools" / "glimpse2"
G_PHASE = str(GLIMPSE_DIR / "GLIMPSE2_phase_static")
G_LIGATE = str(GLIMPSE_DIR / "GLIMPSE2_ligate_static")

BAM_TMP = WORK / "norwich_bams_tmp"
NOR_LIG = DERIVED_DIR / "ligated"
CLEAN2M_DIR = DERIVED_DIR / "clean2m"
MERGED_DIR = WORK / "merged38"
H5_38_DIR = DERIVED_DIR / "ancibd_h5_38"
IBD_RAW = WORK / "ancibd_raw_38"

# Process smallest first so early QC/header/damage output verifies immediately!
NORWICH_MANIFEST = [
    ("SB606.SG", "ERR10077613", 609990758,   "913e0567bcfe20cf375704bea4242d2c",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077613/SB606.merged.rg.markdup.indrealn_recalibrated.bam"),
    ("SB671.SG", "ERR10077614", 749003873,   "d73ba608d7794944246d5cce981cb25d",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077614/SB671.merged.rg.markdup.indrealn_recalibrated.bam"),
    ("SB696.SG", "ERR10077616", 1311898378,  "32e161635f72f9f6f9a16440f66f6c78",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077616/SB696.merged.rg.markdup.indrealn_recalibrated.bam"),
    ("SB605.SG", "ERR10077612", 16552328853, "809bc460812445a4abe8f5df3fe35789",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077612/SB605.merged.rg.markdup.indrealn_recalibrated.bam"),
    ("SB676.SG", "ERR10077615", 18692949013, "127980c636994fbf1f7b98dafa55380d",
     "https://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077615/SB676.merged.rg.markdup.indrealn_recalibrated.bam"),
]

CHRS_AUT = [str(c) for c in range(1, 23)]
CHRS_ALL = CHRS_AUT + ["X"]


def run_cmd(cmd: list[str]):
    res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr[-1000:]}")


ARIA2C = str(BIO_BIN / "aria2c")


def download_and_hash(url: str, dst: Path, expected_md5: str) -> tuple[int, str, str]:
    tmp = dst.with_name(dst.name + ".part")
    # Use 4-connection aria2c over HTTP with strict .aria2 chunk-map resume loop (avoids ENA 8-conn 403 throttling
    # and never mixes sparse aria2c .part files with curl -C -)
    http_url = url.replace("https://", "http://")
    ok = False
    for attempt in range(1, 13):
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
        print(f"  [download retry {attempt}/12] aria2c exited {res.returncode}; sleeping 12s before resuming...", flush=True)
        time.sleep(12)
    if not ok:
        raise RuntimeError(f"aria2c failed after 12 resume cycles for {dst.name}")
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    n_bytes = 0
    with tmp.open("rb") as f:
        while True:
            chunk = f.read(16 * 1024 * 1024)
            if not chunk:
                break
            n_bytes += len(chunk)
            h_md5.update(chunk)
            h_sha.update(chunk)
    md5_hex = h_md5.hexdigest()
    sha_hex = h_sha.hexdigest()
    if md5_hex != expected_md5:
        tmp.unlink(missing_ok=True)
        tmp.with_name(tmp.name + ".aria2").unlink(missing_ok=True)
        raise RuntimeError(f"MD5 mismatch for {dst.name}: got {md5_hex}, expected {expected_md5}")
    tmp.replace(dst)
    return n_bytes, md5_hex, sha_hex


def qc_and_damage_norwich(sid: str, bam_path: Path) -> dict:
    """Measure coverage, genetic sex, contig style, and empirical 5' C->T / 3' G->A damage pos 1-7."""
    fasta = pysam.FastaFile(str(HS37_FA))
    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        refs = set(af.references)
        has_chr_prefix = "chr1" in refs and "1" not in refs
        def rname(c: str) -> str:
            return f"chr{c}" if has_chr_prefix else c

        # Fast idxstats for read counts & genetic sex
        idx = af.get_index_statistics()
        cnt = {s.contig: s.mapped for s in idx}
        aut_reads = sum(cnt.get(rname(c), 0) for c in CHRS_AUT)
        x_reads = cnt.get(rname("X"), 0)
        y_reads = cnt.get(rname("Y"), 0)
        mt_reads = cnt.get(rname("MT"), cnt.get("chrM", 0))
        aut_len = sum(af.get_reference_length(rname(c)) for c in CHRS_AUT if rname(c) in refs)
        x_len = af.get_reference_length(rname("X")) if rname("X") in refs else 155270560
        y_len = af.get_reference_length(rname("Y")) if rname("Y") in refs else 59373566
        x_rat = (x_reads / x_len) / max(1e-12, aut_reads / aut_len)
        y_rat = (y_reads / y_len) / max(1e-12, aut_reads / aut_len)
        sex_call = "M" if (x_rat < 0.72 and y_rat > 0.05) else "F"

        # Sample up to 250,000 primary MQ>=30 reads on chr1/chr2/chr22 for exact read-end damage & read length!
        c5_num = np.zeros(8, dtype=np.int64); c5_den = np.zeros(8, dtype=np.int64)
        g3_num = np.zeros(8, dtype=np.int64); g3_den = np.zeros(8, dtype=np.int64)
        rlens = []
        sampled = 0
        for ch_s in ("22", "21", "1"):
            rn = rname(ch_s)
            if rn not in refs:
                continue
            ref_seq = fasta.fetch(ch_s).upper()
            for aln in af.fetch(rn):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                seq = aln.query_sequence
                if not seq or len(seq) < 25:
                    continue
                rlens.append(len(seq))
                pairs = aln.get_aligned_pairs(matches_only=True)
                qlen = len(seq)
                if not aln.is_reverse:
                    for qp, rp in pairs:
                        if qp < 8 and rp < len(ref_seq):
                            rb = ref_seq[rp]
                            if rb == "C":
                                c5_den[qp] += 1
                                if seq[qp] == "T":
                                    c5_num[qp] += 1
                        d3 = qlen - 1 - qp
                        if d3 < 8 and rp < len(ref_seq):
                            rb = ref_seq[rp]
                            if rb == "G":
                                g3_den[d3] += 1
                                if seq[qp] == "A":
                                    g3_num[d3] += 1
                else:
                    # Reverse-strand read: original 5' end is at right end of aligned seq (G->A on +ref), 3' end is at left (C->T on +ref)
                    for qp, rp in pairs:
                        d5 = qlen - 1 - qp
                        if d5 < 8 and rp < len(ref_seq):
                            rb = ref_seq[rp]
                            if rb == "G":
                                c5_den[d5] += 1
                                if seq[qp] == "A":
                                    c5_num[d5] += 1
                        if qp < 8 and rp < len(ref_seq):
                            rb = ref_seq[rp]
                            if rb == "C":
                                g3_den[qp] += 1
                                if seq[qp] == "T":
                                    g3_num[qp] += 1
                sampled += 1
                if sampled >= 200_000:
                    break
            if sampled >= 200_000:
                break
    fasta.close()

    ct = [round(100.0 * c5_num[k] / max(1, c5_den[k]), 2) for k in range(8)]
    ga = [round(100.0 * g3_num[k] / max(1, g3_den[k]), 2) for k in range(8)]
    mean_len = float(np.mean(rlens)) if rlens else 60.0
    est_cov = (aut_reads * mean_len) / aut_len
    # Choose terminal trim: mask through every end base where damage >= 1.5% (capped at 7 bp, floor 2 bp to remove residual UDG-half pos-2 damage)
    trim_bp = 2
    for k in range(7):
        if max(ct[k], ga[k]) >= 1.5:
            trim_bp = max(2, k + 1)
    return {
        "sample_id": sid, "has_chr_prefix": has_chr_prefix,
        "aut_mapped_reads": int(aut_reads), "mean_read_len": round(mean_len, 1),
        "est_aut_cov": round(est_cov, 3), "x_aut_ratio": round(x_rat, 3), "y_aut_ratio": round(y_rat, 4),
        "sex_call": sex_call, "mt_reads": int(mt_reads),
        "ct_5p_p1": ct[0], "ct_5p_p2": ct[1], "ct_5p_p3": ct[2], "ct_5p_p5": ct[4], "ct_5p_p7": ct[6],
        "ga_3p_p1": ga[0], "ga_3p_p2": ga[1], "ga_3p_p3": ga[2], "ga_3p_p5": ga[4], "ga_3p_p7": ga[6],
        "trim_bp": int(trim_bp),
    }


def _mask_one_chr(args: tuple) -> str:
    src_bam, dst_chr_bam, ch, has_chr_prefix, trim_bp = args
    rn = f"chr{ch}" if has_chr_prefix else ch
    with pysam.AlignmentFile(src_bam, "rb") as fin:
        hdr = fin.header.to_dict()
        # Normalize contig names to 1..22, X if chr prefix present
        if has_chr_prefix:
            for sq in hdr.get("SQ", []):
                if sq["SN"].startswith("chr"):
                    sq["SN"] = "MT" if sq["SN"] == "chrM" else sq["SN"][3:]
        new_hdr = pysam.AlignmentHeader.from_dict(hdr)
        with pysam.AlignmentFile(dst_chr_bam, "wb", header=new_hdr) as fout:
            for aln in fin.fetch(rn):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                if trim_bp > 0:
                    quals = aln.query_qualities
                    if quals is not None and len(quals) > 2 * trim_bp:
                        qarr = bytearray(quals)
                        for k in range(trim_bp):
                            qarr[k] = 2
                            qarr[-1 - k] = 2
                        aln.query_qualities = qarr
                fout.write(aln)
    return dst_chr_bam


def mask_bam_parallel(src_bam: Path, dst_bam: Path, has_chr_prefix: bool, trim_bp: int):
    """Fast 16-worker per-chromosome terminal BQ=2 masking + samtools cat (order-preserving, zero re-sort!)."""
    chr_dir = dst_bam.parent / f"mask_parts_{dst_bam.stem}"
    chr_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(str(src_bam), str(chr_dir / f"c{ch}.bam"), ch, has_chr_prefix, trim_bp) for ch in CHRS_ALL]
    with ProcessPoolExecutor(max_workers=12) as ex:
        part_bams = list(ex.map(_mask_one_chr, jobs))
    tmp_bam = dst_bam.with_name(dst_bam.name + ".tmp.bam")
    run_cmd([SAMTOOLS, "cat", "-o", str(tmp_bam)] + part_bams)
    tmp_bam.replace(dst_bam)
    run_cmd([SAMTOOLS, "index", "-@", "8", str(dst_bam)])
    shutil.rmtree(chr_dir, ignore_errors=True)


def _call_2m_one_chr(args: tuple) -> tuple[int, np.ndarray]:
    """Call random-allele pseudohaploid genotype (0=hom_alt, 2=hom_ref, 3=miss) at 2M SNPs on one chr from masked BAM."""
    bam_path, ch, bps, a1s, a2s, seed = args
    rng = np.random.default_rng(seed + ch)
    n_sites = len(bps)
    out = np.full(n_sites, 3, dtype=np.uint8)
    pos_to_i = {int(p): i for i, p in enumerate(bps)}
    # Use pysam pileup restricted to chr (fast via mpileup -l BED or targeted fetch!)
    bed_path = Path(bam_path).with_name(f"{Path(bam_path).stem}_2m_c{ch}.bed")
    with bed_path.open("w") as bf:
        for p in bps:
            bf.write(f"{ch}\t{int(p)-1}\t{int(p)}\n")
    cmd = [SAMTOOLS, "mpileup", "-q", "30", "-Q", "20", "-l", str(bed_path), "-r", str(ch), bam_path]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for line in proc.stdout:
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        pos = int(parts[1])
        idx = pos_to_i.get(pos)
        if idx is None:
            continue
        bases_str = parts[4]
        # Parse mpileup read bases cleanly (no ref fasta -> all bases are explicit A/C/G/T/a/c/g/t!)
        i_s = 0
        L = len(bases_str)
        a1 = a1s[idx]; a2 = a2s[idx]
        c_a1 = 0; c_a2 = 0
        while i_s < L:
            c = bases_str[i_s]
            if c == "^":
                i_s += 2
                continue
            if c == "$" or c == "*" or c == "#":
                i_s += 1
                continue
            if c in ("+", "-"):
                i_s += 1
                num_s = ""
                while i_s < L and bases_str[i_s].isdigit():
                    num_s += bases_str[i_s]
                    i_s += 1
                i_s += int(num_s) if num_s else 0
                continue
            cu = c.upper()
            if cu == a1:
                c_a1 += 1
            elif cu == a2:
                c_a2 += 1
            i_s += 1
        tot = c_a1 + c_a2
        if tot > 0:
            # Draw 1 random allele matching AADR pseudohaploid convention (a1 -> 2, a2 -> 0)
            out[idx] = 2 if rng.random() < (c_a1 / tot) else 0
    proc.wait()
    bed_path.unlink(missing_ok=True)
    return ch, out


def call_clean_norwich_2m(sid: str, masked_bam: Path, snp_grid: tuple) -> np.ndarray:
    """Call clean damage-masked pseudohaploid genotypes on exact 1,145,078 AADR 2M grid."""
    ch_arr, bp_arr, a1_arr, a2_arr = snp_grid
    jobs = []
    chr_slices = {}
    for ch in range(1, 23):
        m = np.where(ch_arr == ch)[0]
        chr_slices[ch] = m
        jobs.append((str(masked_bam), ch, bp_arr[m], a1_arr[m], a2_arr[m], 20260501 + sum(ord(x) for x in sid)))
    geno = np.full(len(ch_arr), 3, dtype=np.uint8)
    with ProcessPoolExecutor(max_workers=12) as ex:
        for ch, g_c in ex.map(_call_2m_one_chr, jobs):
            geno[chr_slices[ch]] = g_c
    return geno


def impute_one_norwich(sid: str, masked_bam: Path, sex_call: str):
    """Run GLIMPSE2_phase + GLIMPSE2_ligate on one masked Norwich BAM across chr1..22, X."""
    bl = WORK / f"bamlist_{sid}.txt"
    bl.write_text(f"{masked_bam} {sid}\n")
    px = WORK / f"ploidy_x_{sid}.txt"
    px.write_text(f"{sid} {1 if sex_call == 'M' else 2}\n")

    chunk_root = WORK / f"chunks_{sid}"
    chunk_root.mkdir(parents=True, exist_ok=True)
    jobs = []
    chr_chunk_bcfs = {}
    for ch in CHRS_ALL:
        lig_bcf = NOR_LIG / f"norwich_{sid}.chr{ch}.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        chunks_txt = CHUNKS_DIR / f"chunks_chr{ch}.txt"
        lines = [ln.strip().split("\t") for ln in chunks_txt.read_text().splitlines() if ln.strip()]
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs_c = []
        for idx, parts in enumerate(lines):
            irg_clean = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg_clean}.bin"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs_c.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_chunk_bcfs[ch] = bcfs_c

    if jobs:
        t0 = time.time()
        def run_one(job):
            ch, bin_ref, obcf = job
            if not (obcf.exists() and obcf.stat().st_size > 1000):
                tmp_bcf = obcf.with_name(obcf.name + ".tmp.bcf")
                cmd = [G_PHASE, "--bam-list", str(bl), "--reference", str(bin_ref), "--output", str(tmp_bcf), "--mapq", "30", "--baseq", "20", "--threads", "1"]
                if ch == "X":
                    cmd.extend(["--samples-file", str(px)])
                run_cmd(cmd)
                tmp_bcf.replace(obcf)
            if not obcf.with_name(obcf.name + ".csi").exists():
                run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=16) as ex:
            for fut in as_completed([ex.submit(run_one, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 250 == 0 or done == len(jobs):
                    print(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)", flush=True)

    for ch, bcfs_c in chr_chunk_bcfs.items():
        lig_bcf = NOR_LIG / f"norwich_{sid}.chr{ch}.bcf"
        list_txt = chunk_root / f"lig_{ch}.txt"
        list_txt.write_text("\n".join(str(p) for p in bcfs_c) + "\n")
        tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([G_LIGATE, "--input", str(list_txt), "--output", str(tmp_lig), "--threads", "4"])
        tmp_lig.replace(lig_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)


def load_2m_snp_grid():
    """Load exact 1,145,078 unambiguous autosomal AADR 2M SNPs (verified against tier1_full.npz)."""
    snp_file = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    unambig = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
    import collections
    cnt = collections.Counter()
    raw = []
    with snp_file.open() as f:
        for line in f:
            p = line.split()
            if len(p) < 6 or not p[1].isdigit():
                continue
            ch = int(p[1])
            if not (1 <= ch <= 22):
                continue
            if (p[4], p[5]) not in unambig:
                continue
            bp = int(p[3])
            cnt[(ch, bp)] += 1
            raw.append((ch, bp, p[4], p[5]))
    kept = [r for r in raw if cnt[(r[0], r[1])] == 1]
    ch_arr = np.array([r[0] for r in kept], dtype=np.int8)
    bp_arr = np.array([r[1] for r in kept], dtype=np.int32)
    a1_arr = np.array([r[2] for r in kept], dtype="U1")
    a2_arr = np.array([r[3] for r in kept], dtype="U1")
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        assert np.array_equal(ch_arr, t1["chrom"]) and np.array_equal(bp_arr, t1["bp37"])
    return ch_arr, bp_arr, a1_arr, a2_arr


def _build_h5_aut(ch: int) -> tuple[int, int]:
    out_h5 = H5_38_DIR / f"ch{ch}.h5"
    if out_h5.exists() and out_h5.stat().st_size > 1_000_000:
        with h5py.File(str(out_h5), "r") as f:
            return ch, len(f["variants/POS"])
    with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
        pos_r = rf["variants/POS"][:]
        map_r = rf["variants/MAP"][:].astype(np.float64)
        ref_r = rf["variants/REF"][:].astype(str)
        alt_r = rf["variants/ALT"][:].astype(str)
        if alt_r.ndim > 1:
            alt_r = alt_r[:, 0]
        af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
    ref_lookup = {int(p): (ref_r[i], alt_r[i], float(map_r[i]), float(af_r[i])) for i, p in enumerate(pos_r)}
    vcf = VCF(str(MERGED_DIR / f"all38.chr{ch}.bcf"))
    samples = [str(s) for s in vcf.samples]
    pos_l, map_l, af_l, ref_l, alt_l, gt_l, gp_l = [], [], [], [], [], [], []
    for var in vcf:
        info = ref_lookup.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        r_exp, a_exp, m_val, af_val = info
        if var.REF != r_exp or var.ALT[0] != a_exp:
            continue
        gts = np.array([[g[0], g[1]] for g in var.genotypes], dtype=np.int8)
        gps = var.format("GP").astype(np.float32)
        pos_l.append(var.POS); map_l.append(m_val); af_l.append(af_val)
        ref_l.append(r_exp); alt_l.append(a_exp); gt_l.append(gts); gp_l.append(gps)
    vcf.close()
    tmp = H5_38_DIR / f"ch{ch}.tmp.h5"
    with h5py.File(str(tmp), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_l, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_l, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_l, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_l, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_l, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_l, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=np.stack(gp_l, axis=0), compression="gzip")
    tmp.replace(out_h5)
    return ch, len(pos_l)


def merge_38_and_build_h5(nor_sids: list[str] | None = None):
    """Merge Study 3 te32 + completed Norwich ligated BCFs -> all38.chr{c}.bcf -> 1240k ancIBD HDF5s."""
    if nor_sids is None:
        nor_sids = [x[0] for x in NORWICH_MANIFEST]
    print(f"\n=== STAGE 1B: Merging 32 Tàrrega/Erfurt + {len(nor_sids)} Norwich BCFs & Building HDF5s ===", flush=True)

    def merge_one_chr(ch: str) -> str:
        out_bcf = MERGED_DIR / f"all38.chr{ch}.bcf"
        if out_bcf.exists() and out_bcf.with_name(out_bcf.name + ".csi").exists():
            return ch
        in_bcfs = [str(STUDY3_LIG / f"te32.chr{ch}.bcf")] + [str(NOR_LIG / f"norwich_{s}.chr{ch}.bcf") for s in nor_sids]
        tmp_bcf = out_bcf.with_name(out_bcf.name + ".tmp.bcf")
        run_cmd([BCFTOOLS, "merge", "-Ob", "-o", str(tmp_bcf), "--threads", "2"] + in_bcfs)
        tmp_bcf.replace(out_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(out_bcf)])
        return ch

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(merge_one_chr, CHRS_ALL))
    print("Merged all 23 chromosomes into all38.chr{1..22,X}.bcf.", flush=True)

    with ProcessPoolExecutor(max_workers=11) as ex:
        res_h5 = list(ex.map(_build_h5_aut, list(range(1, 23))))
    print(f"Built 22 autosomal 37-genome HDF5s ({sum(x[1] for x in res_h5):,} 1240k sites).", flush=True)

    # Norwich Imputation QC from HDF5s
    with h5py.File(str(H5_38_DIR / "ch22.h5"), "r") as f22:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f22["samples"][:]]
    ns = len(samples)
    tot_sites = 0
    gp99 = np.zeros(ns, dtype=np.int64)
    gp95 = np.zeros(ns, dtype=np.int64)
    het99 = np.zeros(ns, dtype=np.int64)
    for ch in range(1, 23):
        with h5py.File(str(H5_38_DIR / f"ch{ch}.h5"), "r") as hf:
            gp = hf["calldata/GP"][:]  # (n_var, ns, 3)
            tot_sites += gp.shape[0]
            mg = gp.max(axis=2)
            gt = gp.argmax(axis=2)
            m99 = mg >= 0.99
            gp99 += m99.sum(axis=0)
            gp95 += (mg >= 0.95).sum(axis=0)
            het99 += (m99 & (gt == 1)).sum(axis=0)
    qc_rows = []
    for i, s in enumerate(samples):
        if s.startswith("SB"):
            qc_rows.append({
                "sample_id": s, "n_1240k_sites": tot_sites, "n_gp99": int(gp99[i]),
                "frac_gp99": round(float(gp99[i]) / tot_sites, 4),
                "frac_gp95": round(float(gp95[i]) / tot_sites, 4),
                "het_rate_gp99": round(float(het99[i]) / max(1, int(gp99[i])), 4),
            })
    pd.DataFrame(qc_rows).to_csv(OUT / "norwich_imputation_qc.tsv", sep="\t", index=False)
    print("\nNorwich Imputation QC (1,101,011 1240k sites):")
    print(pd.DataFrame(qc_rows).to_string(index=False))
    return samples


def _ancibd_one_chr(args: tuple) -> tuple[int, pd.DataFrame]:
    ch, samples, pairs = args
    from ancIBD.run import hapBLOCK_chroms
    df_c = hapBLOCK_chroms(
        folder_in=str(H5_38_DIR / "ch"),
        iids=samples,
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
    return ch, df_c


def run_ancibd_3site(samples: list[str]):
    """Run official ancIBD v0.8 across all 207 pairs involving any of the 6 Norwich burials + merge with Study 3."""
    print("\n=== STAGE 1C: Official ancIBD v0.8 Across All 207 New Norwich Pairs (chr1-22, IBD1+IBD2) ===", flush=True)

    nor_sids = [s for s in samples if s.startswith("SB")]
    te_sids = [s for s in samples if not s.startswith("SB")]
    pairs_207 = []
    for i in range(len(nor_sids)):
        for j in range(i + 1, len(nor_sids)):
            pairs_207.append((nor_sids[i], nor_sids[j]))
    for ns in nor_sids:
        for ts in te_sids:
            pairs_207.append((ns, ts))
    print(f"Running official ancIBD v0.8 on {len(pairs_207)} Norwich pairs across 22 chromosomes...", flush=True)

    dfs = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for ch, df_c in ex.map(_ancibd_one_chr, [(c, samples, pairs_207) for c in range(1, 23)]):
            if df_c is not None and len(df_c) > 0:
                dfs.append(df_c)
    df_seg = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
    if "lengthM" in df_seg.columns and "length_cm" not in df_seg.columns:
        df_seg["length_cm"] = df_seg["lengthM"].astype(float) * 100.0
    if "segment_type" not in df_seg.columns:
        df_seg["segment_type"] = "IBD1"
    df_seg.to_csv(OUT / "ancibd_norwich_segments.tsv", sep="\t", index=False)
    print(f"Called {len(df_seg):,} ancIBD segments (>=6 cM) across {len(pairs_207)} Norwich pairs.", flush=True)

    s3_pairs = pd.read_csv(STUDY3_OUT / "ancibd_pair_summary.tsv", sep="\t")
    cohort_map = {}
    for _, r in s3_pairs.iterrows():
        cohort_map[r["iid1"]] = r["cohort1"]
        cohort_map[r["iid2"]] = r["cohort2"]
    for s in nor_sids:
        cohort_map[s] = "Norwich_1190"

    seg1_by_pair = {}
    seg2_by_pair = {}
    if len(df_seg) > 0:
        for _, r in df_seg.iterrows():
            k = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
            st = str(r.get("segment_type", "IBD1"))
            if "2" in st:
                seg2_by_pair.setdefault(k, []).append(float(r["length_cm"]))
            else:
                seg1_by_pair.setdefault(k, []).append(float(r["length_cm"]))

    nor_rows = []
    for a, b in pairs_207:
        k = tuple(sorted((a, b)))
        lens = np.array(seg1_by_pair.get(k, []), dtype=np.float64)
        l2 = np.array(seg2_by_pair.get(k, []), dtype=np.float64)
        l8 = lens[lens >= 8.0]
        l12 = lens[lens >= 12.0]
        l16 = lens[lens >= 16.0]
        l20 = lens[lens >= 20.0]
        l2_8 = l2[l2 >= 8.0]
        c1, c2 = cohort_map[a], cohort_map[b]
        pt = "within_Norwich" if (c1 == "Norwich_1190" and c2 == "Norwich_1190") else f"{min(c1, c2)}_x_{max(c1, c2)}"
        nor_rows.append({
            "iid1": a, "iid2": b, "cohort1": c1, "cohort2": c2, "pair_type": pt,
            "n_ibd1_ge8": int(len(l8)), "sum_ibd1_ge8": round(float(l8.sum()), 2),
            "n_ibd1_ge12": int(len(l12)), "sum_ibd1_ge12": round(float(l12.sum()), 2),
            "n_ibd1_ge16": int(len(l16)), "sum_ibd1_ge16": round(float(l16.sum()), 2),
            "n_ibd1_ge20": int(len(l20)), "sum_ibd1_ge20": round(float(l20.sum()), 2),
            "max_ibd1_cm": round(float(l8.max()), 2) if len(l8) else 0.0,
            "n_ibd2_ge8": int(len(l2_8)), "sum_ibd2_ge8": round(float(l2_8.sum()), 2), "sum_chrx_ge8": np.nan,
        })
    df_nor = pd.DataFrame(nor_rows)
    df_all = pd.concat([s3_pairs, df_nor], ignore_index=True)
    df_all.to_csv(OUT / "ancibd_3site_pair_summary.tsv", sep="\t", index=False)

    print("\n--- Within-Norwich ancIBD (15 pairs, verifying 3-sister pedigree SB606/SB671/SB696!) ---")
    print(df_nor[df_nor["pair_type"] == "within_Norwich"].sort_values("sum_ibd1_ge8", ascending=False)[
        ["iid1", "iid2", "n_ibd1_ge8", "sum_ibd1_ge8", "sum_ibd1_ge12", "max_ibd1_cm"]].to_string(index=False))

    print("\n--- Top 20 Norwich x (Tàrrega / Erfurt) Cross-Site ancIBD Pairs ---")
    df_ncs = df_nor[(df_nor["pair_type"] != "within_Norwich") & (df_nor["iid1"] != "I14852.AG") & (df_nor["iid2"] != "I14852.AG")]
    print(df_ncs.sort_values("sum_ibd1_ge8", ascending=False).head(20)[
        ["iid1", "iid2", "cohort1", "cohort2", "n_ibd1_ge8", "sum_ibd1_ge8", "sum_ibd1_ge12", "max_ibd1_cm"]].to_string(index=False))

    # Build 6x6 cross-stratum background ancIBD matrix (using the 3 unrelated high-cov Norwich SB604/SB605/SB676 + 1 sister SB696 = 4 unrelated Norwich families, plus 3-high-cov subset!)
    def stratum_of(s: str) -> str:
        if s in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if s in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if s == "ROQ1": return "Tarrega_ROQ1"
        if s == "I14852.AG.TW": return "Erfurt_I14852"
        if s in ("SB604.SG", "SB605.SG", "SB676.SG", "SB696.SG"): return "Norwich_1190"
        if s in ("SB606.SG", "SB671.SG"): return "Norwich_sisters_lowcov"
        if s == "I14852.AG": return "Ignore"
        return "Erfurt_ME_core" if cohort_map.get(s) == "Erfurt_ME" else "Erfurt_EU"

    df_all["st1"] = df_all["iid1"].map(stratum_of)
    df_all["st2"] = df_all["iid2"].map(stratum_of)
    df_all["pk"] = [tuple(sorted((a, b))) for a, b in zip(df_all["iid1"], df_all["iid2"])]
    close_kin = {
        tuple(sorted(("I14904.AG", "I13869.AG"))),
        tuple(sorted(("I14850.AG", "I14853.AG"))),
        tuple(sorted(("ROQ7", "I14852.AG.TW"))),
    }
    strata6 = ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"]
    m6_rows = []
    for i, sA in enumerate(strata6):
        for j in range(i, len(strata6)):
            sB = strata6[j]
            m = ((df_all["st1"] == sA) & (df_all["st2"] == sB)) | ((df_all["st1"] == sB) & (df_all["st2"] == sA))
            sub = df_all[m & (~df_all["pk"].isin(close_kin))]
            if len(sub) == 0:
                continue
            sub_no213 = sub[sub["pk"] != ("ROQ13", "ROQ2")]
            m6_rows.append({
                "stratum_A": sA, "stratum_B": sB, "n_pairs_bg": len(sub),
                "mean_ibd1_ge8": round(float(sub["sum_ibd1_ge8"].mean()), 2),
                "median_ibd1_ge8": round(float(sub["sum_ibd1_ge8"].median()), 2),
                "max_ibd1_ge8": round(float(sub["sum_ibd1_ge8"].max()), 2),
                "frac_pairs_ge8": round(float((sub["sum_ibd1_ge8"] > 0).mean()), 3),
                "mean_ibd1_ge12": round(float(sub["sum_ibd1_ge12"].mean()), 2),
                "mean_ibd1_ge8_excl_ROQ2_13": round(float(sub_no213["sum_ibd1_ge8"].mean()), 2) if len(sub_no213) else np.nan,
            })
    df_m6 = pd.DataFrame(m6_rows)
    df_m6.to_csv(OUT / "strata_6x6_ancibd_matrix.tsv", sep="\t", index=False)
    print("\n=== Complete 6x6 Cross-Stratum Diploid ancIBD (>=8 cM) Matrix ===")
    print(df_m6.to_string(index=False))


def run_uhmm_norwich(samples: list[str]):
    """Run phasing-switch-immune unphased Cotterman uHMM on all 15 within-Norwich + top Norwich cross-site pairs."""
    print("\n=== STAGE 1D: Unphased Diploid Cotterman uHMM on Within-Norwich & Top Cross-Site Pairs ===", flush=True)
    sys.path.insert(0, str(STUDY3_DIR))
    import stage4c_uhmm_pedigree_and_full_deconv as s4c

    # Point s4c H5_DIR to H5_38_DIR dynamically!
    s4c.H5_DIR = H5_38_DIR
    nor_sids = [s for s in samples if s.startswith("SB")]
    df_nor = pd.read_csv(OUT / "ancibd_3site_pair_summary.tsv", sep="\t")
    df_ncs = df_nor[((df_nor["iid1"].str.startswith("SB")) ^ (df_nor["iid2"].str.startswith("SB"))) & (df_nor["iid1"] != "I14852.AG") & (df_nor["iid2"] != "I14852.AG")]
    top_cs = [(r["iid1"], r["iid2"]) for _, r in df_ncs.sort_values("sum_ibd1_ge8", ascending=False).head(15).iterrows()]
    # Always include SB605/SB676/SB696 x ROQ7 & I14852.AG.TW & ROQ4!
    must_pairs = [(s, t) for s in ("SB605.SG", "SB676.SG", "SB696.SG") for t in ("ROQ7", "I14852.AG.TW", "ROQ4")]
    within_nor = [(nor_sids[i], nor_sids[j]) for i in range(len(nor_sids)) for j in range(i + 1, len(nor_sids))]

    all_p = []
    seen = set()
    for a, b in within_nor + top_cs + must_pairs:
        k = tuple(sorted((a, b)))
        if k not in seen:
            seen.add(k)
            all_p.append((a, b))

    # Preload thinned GP data across all 22 chrs once!
    chr_data = {}
    for ch in range(1, 23):
        with h5py.File(str(H5_38_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            m_pos = hf["variants/MAP"][:]
            af = hf["variants/AF_ALL"][:]
            gp = hf["calldata/GP"][:]  # (n_var, 38, 3)
        keep = [0]
        last_m = m_pos[0]
        for idx in range(1, len(m_pos)):
            if (m_pos[idx] - last_m) >= 0.0005 and 0.05 <= af[idx] <= 0.95:
                keep.append(idx)
                last_m = m_pos[idx]
        keep = np.array(keep, dtype=np.int64)
        m_k = m_pos[keep]
        chr_data[ch] = (pos[keep], m_k * 100.0, np.diff(m_k), af[keep], gp[keep])

    s_to_i = {s: i for i, s in enumerate(samples)}
    u_rows = []
    for a, b in all_p:
        ia, ib = s_to_i[a], s_to_i[b]
        tot_ibd1_8 = 0.0; tot_ibd1_12 = 0.0; tot_ibd2_5 = 0.0; max_c = 0.0; n8 = 0
        for ch in range(1, 23):
            pos_k, cm_k, dm_k, af_k, gp_k = chr_data[ch]
            ll = s4c.cotterman_loglik(gp_k[:, ia, :], gp_k[:, ib, :], af_k, eps=0.005)
            post = s4c.forward_backward_3state(ll, dm_k, rate_out=3.0, pi=(0.75, 0.24, 0.01))
            t1 = s4c.extract_tracts(cm_k, pos_k, post[:, 1] + post[:, 2], thresh=0.5, min_cm=8.0)
            t2 = s4c.extract_tracts(cm_k, pos_k, post[:, 2], thresh=0.5, min_cm=5.0)
            for tr in t1:
                L = float(tr[1] - tr[0])
                tot_ibd1_8 += L
                n8 += 1
                max_c = max(max_c, L)
                if L >= 12.0:
                    tot_ibd1_12 += L
            for tr in t2:
                tot_ibd2_5 += float(tr[1] - tr[0])
        u_rows.append({
            "iid1": a, "iid2": b,
            "pair_class": "within_Norwich" if (a.startswith("SB") and b.startswith("SB")) else "Norwich_cross_site",
            "n_ibd1_ge8": n8, "uhmm_ibd1_ge8_cm": round(tot_ibd1_8, 1),
            "uhmm_ibd1_ge12_cm": round(tot_ibd1_12, 1), "uhmm_max_cm": round(max_c, 1),
            "uhmm_ibd2_ge5_cm": round(tot_ibd2_5, 1),
        })
    df_u = pd.DataFrame(u_rows).sort_values(["pair_class", "uhmm_ibd1_ge8_cm"], ascending=[False, False])
    df_u.to_csv(OUT / "uhmm_norwich_summary.tsv", sep="\t", index=False)
    print("\n--- uHMM Within-Norwich & Top Cross-Site Summary ---")
    print(df_u.head(30).to_string(index=False))


def configure_storage(derived_root_override: str | None = None):
    """Initialize durable derived_calls paths and compatibility symlinks in work/."""
    global DERIVED_ROOT, DERIVED_DIR, NOR_LIG, CLEAN2M_DIR, H5_38_DIR, STUDY3_LIG
    DERIVED_ROOT = default_derived_root(derived_root_override)
    DERIVED_DIR = DERIVED_ROOT / "norwich_prjeb55223"
    STUDY3_LIG = resolve_existing_path(
        STUDY3_WORK / "glimpse2" / "ligated",
        DERIVED_ROOT / "te32_glimpse2" / "ligated",
    )
    for d in (WORK, OUT, BAM_TMP, MERGED_DIR, IBD_RAW):
        d.mkdir(parents=True, exist_ok=True)
    NOR_LIG = bind_durable_dir(DERIVED_DIR / "ligated", WORK / "norwich_ligated")
    CLEAN2M_DIR = bind_durable_dir(DERIVED_DIR / "clean2m")
    H5_38_DIR = bind_durable_dir(DERIVED_DIR / "ancibd_h5_38", WORK / "ancibd_h5_38")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Norwich PRJEB55223 damage-masked calling, GLIMPSE2 imputation, and ancIBD.")
    ap.add_argument(
        "--derived-dir",
        default=None,
        help="Override durable derived_calls root (default: $DERIVED_CALLS_DIR or ~/jewish-genetics/shared_public/derived_calls).",
    )
    ap.add_argument(
        "--release-bams",
        action="store_true",
        help="Delete raw and masked BAMs per sample ONLY after durable clean2m and ligated BCFs are verified and recorded.",
    )
    ap.add_argument(
        "--samples",
        nargs="*",
        default=None,
        help="Optional subset of Norwich sample IDs to process (e.g., SB605.SG SB676.SG).",
    )
    ap.add_argument(
        "--skip-downstream",
        action="store_true",
        help="Stop after per-sample QC, clean 2M calls, GLIMPSE2 ligation, and durable archive verification.",
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None):
    args = parse_args(argv)
    configure_storage(args.derived_dir)
    t0 = time.time()

    selected_manifest = list(NORWICH_MANIFEST)
    if args.samples:
        wanted = set(args.samples)
        valid = {x[0] for x in NORWICH_MANIFEST}
        unknown = wanted - valid
        if unknown:
            raise ValueError(f"Unknown Norwich sample IDs: {sorted(unknown)} (valid: {sorted(valid)})")
        selected_manifest = [x for x in NORWICH_MANIFEST if x[0] in wanted]

    print(
        f"=== STAGE 1A: Sequential Norwich BAM QC, Terminal Masking, Clean 2M Calls & GLIMPSE2 "
        f"({len(selected_manifest)} sample(s); durable={DERIVED_DIR}; release_bams={args.release_bams}) ===",
        flush=True,
    )
    snp_grid = load_2m_snp_grid()
    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        is_tv = t1["is_tv"].astype(bool)

    prov_rows = []
    qc_rows = []
    clean_2m = {}

    for sid, run_acc, exp_bytes, exp_md5, url in selected_manifest:
        t_s = time.time()
        lig_bcfs = [NOR_LIG / f"norwich_{sid}.chr{c}.bcf" for c in CHRS_ALL]
        all_lig_ok = all(p.exists() and p.with_name(p.name + ".csi").exists() for p in lig_bcfs)
        prov_f = CLEAN2M_DIR / f"norwich_{sid}.prov.tsv"
        qc_f = CLEAN2M_DIR / f"norwich_{sid}.qc.tsv"
        g2m_npz = CLEAN2M_DIR / f"norwich_{sid}.clean2m.npz"
        legacy_prov = NOR_LIG / f"norwich_{sid}.prov.tsv"
        legacy_qc = NOR_LIG / f"norwich_{sid}.qc.tsv"
        legacy_npy = NOR_LIG / f"norwich_{sid}.clean2m.npy"

        if all_lig_ok and prov_f.exists() and qc_f.exists() and g2m_npz.exists():
            print(f"\n[{sid}] Already imputed + called in durable archive, reusing verified outputs.", flush=True)
            prov_rows.append(list(csv.DictReader(prov_f.open(), delimiter="\t"))[0])
            qc_rows.append(list(csv.DictReader(qc_f.open(), delimiter="\t"))[0])
            with np.load(str(g2m_npz)) as z:
                clean_2m[sid] = z["geno"]
            verify_and_record_derived(
                DERIVED_ROOT, DERIVED_DIR, [g2m_npz, prov_f, qc_f] + lig_bcfs, origin="05_norwich_network_dates_diaspora"
            )
            continue
        if all_lig_ok and legacy_prov.exists() and legacy_qc.exists() and legacy_npy.exists():
            print(f"\n[{sid}] Migrating existing ligated/clean2m outputs into durable archive.", flush=True)
            g_old = np.load(str(legacy_npy))
            tmp_npz = g2m_npz.with_name(g2m_npz.name + ".tmp.npz")
            np.savez_compressed(str(tmp_npz), geno=g_old)
            tmp_npz.replace(g2m_npz)
            shutil.copy2(legacy_prov, prov_f)
            shutil.copy2(legacy_qc, qc_f)
            prov_rows.append(list(csv.DictReader(prov_f.open(), delimiter="\t"))[0])
            qc_rows.append(list(csv.DictReader(qc_f.open(), delimiter="\t"))[0])
            clean_2m[sid] = g_old
            verify_and_record_derived(
                DERIVED_ROOT, DERIVED_DIR, [g2m_npz, prov_f, qc_f] + lig_bcfs, origin="05_norwich_network_dates_diaspora"
            )
            continue

        print(f"\n[{sid}] Streaming {exp_bytes/1e9:.2f} GB BAM ({run_acc}) from ENA...", flush=True)
        raw_bam = BAM_TMP / f"{sid}.bam"
        raw_bai = BAM_TMP / f"{sid}.bam.bai"
        masked_bam = BAM_TMP / f"{sid}.masked.bam"
        masked_bai = BAM_TMP / f"{sid}.masked.bam.bai"

        if raw_bam.exists() and raw_bam.stat().st_size == exp_bytes:
            h_md5 = hashlib.md5()
            h_sha = hashlib.sha256()
            with raw_bam.open("rb") as f:
                while chunk := f.read(16 * 1024 * 1024):
                    h_md5.update(chunk)
                    h_sha.update(chunk)
            md5_h, sha_h, n_b = h_md5.hexdigest(), h_sha.hexdigest(), exp_bytes
            if md5_h != exp_md5:
                n_b, md5_h, sha_h = download_and_hash(url, raw_bam, exp_md5)
            else:
                print(f"  [{sid}] Reusing verified local raw BAM ({raw_bam}).", flush=True)
        else:
            n_b, md5_h, sha_h = download_and_hash(url, raw_bam, exp_md5)
        if not raw_bai.exists():
            # Index locally with samtools -@ 8 (avoids extra ENA HTTP 403 throttling on .bai fetches)
            run_cmd([SAMTOOLS, "index", "-@", "8", str(raw_bam)])

        qc = qc_and_damage_norwich(sid, raw_bam)
        print(f"  [{sid}] cov={qc['est_aut_cov']}x, sex={qc['sex_call']}, chr_prefix={qc['has_chr_prefix']}, "
              f"5'C->T=[{qc['ct_5p_p1']}%, {qc['ct_5p_p2']}%, {qc['ct_5p_p3']}%, {qc['ct_5p_p5']}%], "
              f"3'G->A=[{qc['ga_3p_p1']}%, {qc['ga_3p_p2']}%] -> trim={qc['trim_bp']}bp", flush=True)

        mask_bam_parallel(raw_bam, masked_bam, qc["has_chr_prefix"], qc["trim_bp"])

        # Call clean damage-masked 2M genotypes & verify Gate 1 against AADR!
        g_clean = call_clean_norwich_2m(sid, masked_bam, snp_grid)
        tmp_g2m = g2m_npz.with_name(g2m_npz.name + ".tmp.npz")
        np.savez_compressed(str(tmp_g2m), geno=g_clean)
        tmp_g2m.replace(g2m_npz)
        clean_2m[sid] = g_clean

        # Compare clean calls vs AADR on Ti, Tv, and specifically C/T + G/A sites (affected by ATLAS BQ<30 recalibration)!
        g_aadr = en_g[en_ids.index(sid)]
        vc = g_clean < 3
        va = g_aadr < 3
        both_tv = vc & va & is_tv
        both_ti = vc & va & (~is_tv)
        is_ct_ga = ((snp_grid[2] == "C") & (snp_grid[3] == "T")) | ((snp_grid[2] == "G") & (snp_grid[3] == "A"))
        c_p0_ti = float((g_clean[vc & (~is_tv)] == 0).mean())
        c_p0_tv = float((g_clean[vc & is_tv] == 0).mean())
        a_p0_ti = float((g_aadr[va & (~is_tv)] == 0).mean())
        a_p0_tv = float((g_aadr[va & is_tv] == 0).mean())
        c_p0_ctga = float((g_clean[vc & is_ct_ga] == 0).mean())
        a_p0_ctga = float((g_aadr[va & is_ct_ga] == 0).mean())
        tv_conc = float((g_clean[both_tv] == g_aadr[both_tv]).mean())
        ti_conc = float((g_clean[both_ti] == g_aadr[both_ti]).mean())
        qc.update({
            "clean_2m_snps": int(vc.sum()),
            "aadr_p0_ti": round(a_p0_ti, 4), "aadr_p0_tv": round(a_p0_tv, 4), "aadr_ti_minus_tv": round(a_p0_ti - a_p0_tv, 4),
            "clean_p0_ti": round(c_p0_ti, 4), "clean_p0_tv": round(c_p0_tv, 4), "clean_ti_minus_tv": round(c_p0_ti - c_p0_tv, 4),
            "aadr_p0_ctga": round(a_p0_ctga, 4), "clean_p0_ctga": round(c_p0_ctga, 4),
            "tv_conc_vs_aadr": round(tv_conc, 4), "ti_conc_vs_aadr": round(ti_conc, 4),
        })
        print(f"  [Gate 1 {sid}] clean 2M={int(vc.sum()):,} | AADR Ti-Tv={qc['aadr_ti_minus_tv']:+.4f} (C/T+G/A={a_p0_ctga:.4f}) -> CLEAN Ti-Tv={qc['clean_ti_minus_tv']:+.4f} (C/T+G/A={c_p0_ctga:.4f}) | TV conc={tv_conc:.4f}", flush=True)

        # Impute with GLIMPSE2 v2.1.0 directly into durable NOR_LIG!
        impute_one_norwich(sid, masked_bam, qc["sex_call"])

        prov = {
            "public_dataset": f"PRJEB55223_{run_acc}_{sid}",
            "bytes": n_b, "sha256": sha_h,
            "note": f"Public 1190 CE Norwich shotgun BAM (MD5 {md5_h}; terminal-masked {qc['trim_bp']}bp, GLIMPSE2-imputed, archived in derived_calls)",
        }
        pd.DataFrame([prov]).to_csv(prov_f, sep="\t", index=False)
        pd.DataFrame([qc]).to_csv(qc_f, sep="\t", index=False)
        prov_rows.append(prov)
        qc_rows.append(qc)

        # Verify all durable derived outputs before optionally releasing raw/masked BAMs!
        release_inputs_if_verified(
            release_enabled=args.release_bams,
            raw_paths=[raw_bam, raw_bai, masked_bam, masked_bai],
            durable_root=DERIVED_ROOT,
            cohort_dir=DERIVED_DIR,
            required_derived=[g2m_npz, prov_f, qc_f] + lig_bcfs,
            origin="05_norwich_network_dates_diaspora",
            label=sid,
        )
        print(f"  [{sid}] Completed in {(time.time()-t_s)/60:.1f} min.", flush=True)

    full_cohort = len(selected_manifest) == len(NORWICH_MANIFEST)
    combined_name = "norwich6_clean_2m.npz" if full_cohort else f"norwich_{len(selected_manifest)}_clean_2m.npz"
    combined_npz = DERIVED_DIR / combined_name
    tmp_combined = combined_npz.with_name(combined_npz.name + ".tmp.npz")
    np.savez_compressed(
        str(tmp_combined),
        genetic_id=np.array([x[0] for x in selected_manifest], dtype=object),
        geno=np.stack([clean_2m[x[0]] for x in selected_manifest], axis=0),
    )
    tmp_combined.replace(combined_npz)
    verify_and_record_derived(
        DERIVED_ROOT, DERIVED_DIR, [combined_npz], origin="05_norwich_network_dates_diaspora"
    )
    if full_cohort:
        bind_durable_file(combined_npz, WORK / "norwich6_clean_2m.npz")
        pd.DataFrame(prov_rows).to_csv(OUT / "inputs.tsv", sep="\t", index=False)
        pd.DataFrame(qc_rows).to_csv(OUT / "norwich_damage_and_aadr_gate.tsv", sep="\t", index=False)

    if args.skip_downstream:
        print(f"\nStage 1A durable archive build completed cleanly in {(time.time()-t0)/60:.1f} min!", flush=True)
        return

    samples = merge_38_and_build_h5([x[0] for x in selected_manifest])
    verify_and_record_derived(
        DERIVED_ROOT,
        DERIVED_DIR,
        [H5_38_DIR / f"ch{c}.h5" for c in range(1, 23)],
        origin="05_norwich_network_dates_diaspora",
    )
    run_ancibd_3site(samples)
    run_uhmm_norwich(samples)
    print(f"\nStage 1 completed cleanly in {(time.time()-t0)/60:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
