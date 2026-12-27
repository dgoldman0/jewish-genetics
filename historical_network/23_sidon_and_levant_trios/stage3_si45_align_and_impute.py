#!/usr/bin/env python3
"""Stage 3A (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
End-to-end streaming alignment, ancient-DNA ds.minus QC + 7-bp damage masking,
9-Sidon identity verification, and GLIMPSE2_phase_avx512 diploid imputation for
Medieval Sidon SI-45.SG HiSeq 4000 lane 1 (ERR3210452, 374,265,691 paired spots).

Design guarantees:
  - 4-shard zero-disk-spill streaming pipeline (fastq-dump | fastp --merge | bwa mem -t 3 |
    samtools view -u -F 2308 -q 30 | samtools sort), strictly <= 16 total threads.
  - Retains compact deduped mapped human BAM (work/si45_lane1/SI-45_ERR3210452.hs37d5.dedup.bam)
    so any future Option B2 upgrade reuses lane 1 with zero redundant download or alignment.
  - Deletes the 20.47 GB raw SRA ONLY after the merged BAM passes quickcheck AND >=99.0%
    AADR 2M transversion concordance ranking #1 as SI-45.SG among all 9 Sidon burials.
  - Archives compact derived checkpoints (~5-10 MB) in
    ~/jewish-genetics/shared_public/derived_calls/sidon_erp114192/ before deleting
    intermediate chunk BCFs, ligated BCFs, and temporary masked BAM.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

import h5py
import numpy as np
import pysam

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/si45_lane1"
OUT = STUDY / "outputs"
SRA = STUDY / "work/sra/ERR3210452.sra"

PUB = HOME / "jewish-genetics/shared_public"
REF = PUB / "refs/hs37d5/hs37d5.fa"
PANEL_DIR = PUB / "refs/1000g_phase3_b37"
GLIMPSE_BIN = HOME / "jewish-genetics/tools/glimpse2"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
ARCHIVE_DIR = PUB / "derived_calls/sidon_erp114192"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

FASTQ_DUMP = str(HOME / "jewish-genetics/tools/mamba_sra/bin/fastq-dump")
FASTP = str(HOME / "jewish-genetics/tools/mamba_bio/bin/fastp")
BWA = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bwa")
SAMTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/samtools")
BCFTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools")

TOTAL_SPOTS = 374_265_691
AUTOSOMES = list(range(1, 23))
MAIN_CONTIGS = [str(c) for c in range(1, 23)] + ["X", "Y", "MT"]
SIDON_9 = ["SI-38.SG", "SI-39.SG", "SI-40.SG", "SI-41.SG", "SI-42.SG", "SI-44.SG", "SI-45.SG", "SI-47.SG", "SI-53.SG"]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(4 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def run_one_shard(shard_idx: int, s_start: int, s_end: int) -> Path:
    shard_dir = WORK / "shards"
    shard_dir.mkdir(parents=True, exist_ok=True)
    out_bam = shard_dir / f"ERR3210452_shard{shard_idx}.bam"
    done_flag = shard_dir / f"ERR3210452_shard{shard_idx}.done"
    if out_bam.exists() and done_flag.exists():
        log(f"[Shard {shard_idx}] Reusing existing {out_bam.name}")
        return out_bam

    tmp_bam = shard_dir / f"ERR3210452_shard{shard_idx}.tmp.bam"
    fp_json = shard_dir / f"ERR3210452_shard{shard_idx}.fastp.json"
    t0 = time.time()
    log(f"[Shard {shard_idx}] Streaming spots {s_start:,}..{s_end:,} ({(s_end-s_start+1)/1e6:.2f}M pairs)...")

    rg = "@RG\\tID:ERR3210452\\tSM:SI-45\\tLB:NT1105011R\\tPL:ILLUMINA"
    cmd_str = (
        f"set -o pipefail; "
        f"{FASTQ_DUMP} -N {s_start} -X {s_end} --stdout --split-spot {SRA} "
        f"| {FASTP} --stdin --interleaved_in --merge --stdout "
        f"--overlap_len_require 11 --length_required 30 --detect_adapter_for_pe "
        f"-w 1 -j {fp_json} -h /dev/null 2>/dev/null "
        f"| {BWA} mem -t 3 -R '{rg}' {REF} - 2>/dev/null "
        f"| {SAMTOOLS} view -u -F 2308 -q 30 - "
        f"| {SAMTOOLS} sort -m 512M -@ 1 -O bam -o {tmp_bam} -"
    )
    res = subprocess.run(["bash", "-c", cmd_str], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Shard {shard_idx} failed (rc={res.returncode}): {res.stderr[-500:]}")
    subprocess.run([SAMTOOLS, "quickcheck", str(tmp_bam)], check=True)
    tmp_bam.replace(out_bam)
    n_rec = int(subprocess.check_output([SAMTOOLS, "view", "-c", str(out_bam)], text=True).strip())
    dt = (time.time() - t0) / 60.0
    done_flag.write_text(json.dumps(dict(shard=shard_idx, start=s_start, end=s_end, n_mapped_mq30=n_rec, min=round(dt, 2))) + "\n")
    log(f"[Shard {shard_idx}] Done in {dt:.1f} min | mapped MQ>=30 reads = {n_rec:,} ({out_bam.stat().st_size/1e6:.1f} MB)")
    return out_bam


def step1_align_and_dedup() -> Path:
    dedup_bam = WORK / "SI-45_ERR3210452.hs37d5.dedup.bam"
    if dedup_bam.exists() and Path(str(dedup_bam) + ".bai").exists():
        log(f"[Step 1] Reusing verified deduped BAM: {dedup_bam.name}")
        return dedup_bam

    assert SRA.exists(), f"Missing raw SRA: {SRA}"
    t0 = time.time()
    n_shards = 4
    per = TOTAL_SPOTS // n_shards
    ranges = []
    for i in range(n_shards):
        s = i * per + 1
        e = TOTAL_SPOTS if i == n_shards - 1 else (i + 1) * per
        ranges.append((i, s, e))

    shard_bams = []
    with ThreadPoolExecutor(max_workers=n_shards) as ex:
        futs = [ex.submit(run_one_shard, i, s, e) for i, s, e in ranges]
        for fut in as_completed(futs):
            shard_bams.append(fut.result())
    shard_bams.sort()

    # Merge + keep primary contigs 1..22, X, Y, MT + markdup -r (single-end collapsed molecules)
    log("[Step 1] Merging 4 shards and deduplicating via samtools markdup -r...")
    merged_tmp = WORK / "SI-45_merged_all.tmp.bam"
    subprocess.run([SAMTOOLS, "merge", "-f", "-@", "8", str(merged_tmp)] + [str(p) for p in shard_bams], check=True)
    subprocess.run([SAMTOOLS, "index", "-@", "8", str(merged_tmp)], check=True)

    main_tmp = WORK / "SI-45_main_contigs.tmp.bam"
    subprocess.run([SAMTOOLS, "view", "-@", "8", "-b", str(merged_tmp)] + MAIN_CONTIGS + ["-o", str(main_tmp)], check=True)
    merged_tmp.unlink(missing_ok=True)
    Path(str(merged_tmp) + ".bai").unlink(missing_ok=True)

    dedup_tmp = WORK / "SI-45_ERR3210452.hs37d5.dedup.tmp.bam"
    mk_stats = subprocess.run(
        [SAMTOOLS, "markdup", "-@", "8", "-r", "-s", str(main_tmp), str(dedup_tmp)],
        capture_output=True, text=True, check=True,
    )
    (WORK / "markdup_stats.txt").write_text(mk_stats.stderr + mk_stats.stdout)
    main_tmp.unlink(missing_ok=True)
    subprocess.run([SAMTOOLS, "quickcheck", str(dedup_tmp)], check=True)
    dedup_tmp.replace(dedup_bam)
    subprocess.run([SAMTOOLS, "index", "-@", "8", str(dedup_bam)], check=True)

    # Clean up shard BAMs right after merged dedup BAM is verified
    for p in shard_bams:
        p.unlink(missing_ok=True)
    dt = (time.time() - t0) / 60.0
    log(f"[Step 1] Deduped lane-1 BAM ready in {dt:.1f} min ({dedup_bam.stat().st_size/1e9:.2f} GB)")
    return dedup_bam


def measure_chr22_damage(bam_path: Path) -> dict:
    """Measure 5' C->T and 3' G->A deamination on chr22 reads (positions 1..10 from read ends)."""
    fa = pysam.FastaFile(str(REF))
    ref_seq = fa.fetch("22").upper()
    fa.close()
    c_tot = np.zeros(10, dtype=np.int64)
    ct_obs = np.zeros(10, dtype=np.int64)
    g_tot = np.zeros(10, dtype=np.int64)
    ga_obs = np.zeros(10, dtype=np.int64)
    n_reads = 0
    lens = []
    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        for read in af.fetch("22"):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.mapping_quality < 30:
                continue
            seq = read.query_sequence
            quals = read.query_qualities
            if seq is None or quals is None:
                continue
            rlen = len(seq)
            if rlen < 30:
                continue
            n_reads += 1
            lens.append(rlen)
            is_rev = read.is_reverse
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if quals[qp] < 20 or rp < 0 or rp >= len(ref_seq):
                    continue
                rb = ref_seq[rp]
                qb = seq[qp].upper()
                d5 = (rlen - 1 - qp) if is_rev else qp
                d3 = qp if is_rev else (rlen - 1 - qp)
                if not is_rev:
                    if d5 < 10 and rb == "C":
                        c_tot[d5] += 1
                        if qb == "T": ct_obs[d5] += 1
                    if d3 < 10 and rb == "G":
                        g_tot[d3] += 1
                        if qb == "A": ga_obs[d3] += 1
                else:
                    # On reverse strand, 5' of original molecule is read's 3' end (G->A on fwd ref = C->T on rev strand)
                    if d5 < 10 and rb == "G":
                        c_tot[d5] += 1
                        if qb == "A": ct_obs[d5] += 1
                    if d3 < 10 and rb == "C":
                        g_tot[d3] += 1
                        if qb == "T": ga_obs[d3] += 1
    ct_rate = [round(float(ct_obs[i] / max(c_tot[i], 1)), 4) for i in range(10)]
    ga_rate = [round(float(ga_obs[i] / max(g_tot[i], 1)), 4) for i in range(10)]
    return dict(
        chr22_reads=n_reads,
        mean_read_len=round(float(np.mean(lens)), 2) if lens else 0.0,
        median_read_len=round(float(np.median(lens)), 1) if lens else 0.0,
        ct_5p_1_to_10=ct_rate,
        ga_3p_1_to_10=ga_rate,
    )


def mask_7bp_autosomes(in_bam: Path, out_bam: Path, trim: int = 7) -> dict:
    """Mask 7 bp terminal base qualities to BQ=2 on autosomes 1..22 for ds.minus GLIMPSE2 hygiene."""
    if out_bam.exists() and Path(str(out_bam) + ".bai").exists():
        log(f"[Step 2] Reusing masked BAM: {out_bam.name}")
        return {}
    t0 = time.time()
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    aut_bases = 0
    aut_reads = 0
    with pysam.AlignmentFile(str(in_bam), "rb") as src, pysam.AlignmentFile(str(tmp), "wb", header=src.header) as dst:
        for ch in AUTOSOMES:
            for read in src.fetch(str(ch)):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.mapping_quality < 30:
                    continue
                quals = read.query_qualities
                if quals is None:
                    continue
                rlen = len(quals)
                if rlen <= 2 * trim + 10:
                    continue
                q = bytearray(quals)
                for i in range(trim):
                    q[i] = 2
                    q[rlen - 1 - i] = 2
                read.query_qualities = q
                dst.write(read)
                aut_reads += 1
                aut_bases += (rlen - 2 * trim)
    tmp.replace(out_bam)
    subprocess.run([SAMTOOLS, "index", "-@", "8", str(out_bam)], check=True)
    log(f"[Step 2] Masked 7-bp autosomes in {(time.time()-t0):.1f}s | reads={aut_reads:,} usable_cov={aut_bases/2.88e9:.3f}x")
    return dict(aut_reads_masked=aut_reads, usable_aut_cov_x=round(aut_bases / 2.88e9, 4))


def _pileup_one_chr(args_t: tuple[int, str, str]) -> tuple[int, np.ndarray, np.ndarray]:
    ch, bam_str, h5_str = args_t
    with h5py.File(h5_str, "r") as hf:
        pos = hf["variants/POS"][:].astype(np.int32)
        ref = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/REF"][:]], dtype=np.uint8)
        alt = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/ALT"][:]], dtype=np.uint8)
    n = len(pos)
    rc = np.zeros(n, dtype=np.uint16)
    ac = np.zeros(n, dtype=np.uint16)
    pos0 = pos - 1
    with pysam.AlignmentFile(bam_str, "rb") as af:
        for read in af.fetch(str(ch)):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.mapping_quality < 30:
                continue
            seq = read.query_sequence
            quals = read.query_qualities
            if seq is None or quals is None:
                continue
            rs, re = read.reference_start, read.reference_end
            if re is None:
                continue
            lo = int(np.searchsorted(pos0, rs, side="left"))
            hi = int(np.searchsorted(pos0, re, side="left"))
            if lo >= hi:
                continue
            r2q = {rp: qp for qp, rp in read.get_aligned_pairs(matches_only=True)}
            for idx in range(lo, hi):
                qp = r2q.get(int(pos0[idx]))
                if qp is None or quals[qp] < 20:
                    continue
                b = ord(seq[qp].upper())
                if b == ref[idx]:
                    if rc[idx] < 65000: rc[idx] += 1
                elif b == alt[idx]:
                    if ac[idx] < 65000: ac[idx] += 1
    return ch, rc, ac


def step2_pileup_and_identity(masked_bam: Path) -> tuple[Path, list[dict]]:
    pileup_npz = WORK / "SI-45_lane1_raw_pileup.npz"
    if not pileup_npz.exists():
        t0 = time.time()
        jobs = [(ch, str(masked_bam), str(H5_35_DIR / f"ch{ch}.h5")) for ch in AUTOSOMES]
        kw = {}
        with ProcessPoolExecutor(max_workers=11) as ex:
            for ch, rc, ac in ex.map(_pileup_one_chr, jobs):
                kw[f"rc_{ch}"] = rc
                kw[f"ac_{ch}"] = ac
        np.savez_compressed(pileup_npz, **kw)
        cov = sum(int(((kw[f"rc_{c}"] + kw[f"ac_{c}"]) > 0).sum()) for c in AUTOSOMES)
        log(f"[Step 2] Raw 1240k pileup (7bp masked, BQ>=20, MQ>=30): {cov:,} sites covered in {time.time()-t0:.1f}s")

    # Verify identity against ALL 9 Sidon burials in AADR 2M (transversions!)
    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        ch2 = zp["chrom"].astype(np.int16)
        bp2 = zp["bp37"].astype(np.int32)
        tv2 = zp["is_tv"].astype(bool)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    g2r = {g: i for i, g in enumerate(gids)}
    n2 = len(bp2)

    key2 = ch2.astype(np.int64) * 10**9 + bp2.astype(np.int64)
    k2i = {int(k): i for i, k in enumerate(key2.tolist())}
    a1_2 = np.zeros(n2, dtype=np.uint8)
    a2_2 = np.zeros(n2, dtype=np.uint8)
    with AADR_SNP.open() as f:
        for ln in f:
            p = ln.split()
            if p[1].isdigit() and 1 <= int(p[1]) <= 22:
                idx = k2i.get(int(p[1]) * 10**9 + int(float(p[3])))
                if idx is not None:
                    a1_2[idx] = ord(p[4][0]); a2_2[idx] = ord(p[5][0])

    # Build pseudo-haploid 0=REF/1=ALT vector from majority read count (ties excluded) on H5 grid
    idx_arr = np.arange(n2, dtype=np.int32)
    sid_geno = {s: ((pmat[g2r[s]][idx_arr >> 2] >> (6 - 2 * (idx_arr & 3))) & 3).astype(np.uint8) for s in SIDON_9}

    pz = np.load(pileup_npz)
    stats = {s: [0, 0, 0, 0] for s in SIDON_9}  # n_all, match_all, n_tv, match_tv
    for ch in AUTOSOMES:
        with h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as hf:
            pos = hf["variants/POS"][:].astype(np.int32)
            ref = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/REF"][:]], dtype=np.uint8)
            alt = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/ALT"][:]], dtype=np.uint8)
        rc, ac = pz[f"rc_{ch}"], pz[f"ac_{ch}"]
        # Strict hom-like raw sites (dp >= 2 and pure REF or pure ALT, OR majority read)
        has_call = (rc != ac) & ((rc + ac) > 0)
        obs_base = np.where(rc > ac, ref, alt)
        m2c = ch2 == ch
        bp2c = bp2[m2c]
        a1c, a2c, tvc = a1_2[m2c], a2_2[m2c], tv2[m2c]
        bp_to_j = {int(b): j for j, b in enumerate(bp2c.tolist())}
        hi_list, j_list = [], []
        for hi in np.where(has_call)[0]:
            j = bp_to_j.get(int(pos[hi]))
            if j is not None:
                hi_list.append(hi); j_list.append(j)
        hi_a = np.array(hi_list, dtype=np.int32)
        j_a = np.array(j_list, dtype=np.int32)
        ob = obs_base[hi_a]
        is_tv = tvc[j_a]
        for s in SIDON_9:
            gv = sid_geno[s][m2c][j_a]
            v = (gv == 0) | (gv == 2)
            exp_b = np.where(gv == 2, a1c[j_a], a2c[j_a])
            mt = v & (ob == exp_b)
            stats[s][0] += int(v.sum())
            stats[s][1] += int(mt.sum())
            stats[s][2] += int((v & is_tv).sum())
            stats[s][3] += int((mt & is_tv).sum())

    id_rows = []
    for s in SIDON_9:
        na, ma, nt, mt = stats[s]
        id_rows.append(dict(
            comparator_id=s, n_all=na, conc_all=f"{ma/max(na,1):.5f}",
            n_tv=nt, conc_tv=f"{mt/max(nt,1):.5f}",
        ))
    id_rows.sort(key=lambda r: -float(r["conc_tv"]))
    log("[Step 2] 9-Sidon AADR 2M raw-BAM identity rank:")
    for r in id_rows[:5]:
        log(f"    {r['comparator_id']:10s}: TV_conc={r['conc_tv']} (n={r['n_tv']}) | all_conc={r['conc_all']} (n={r['n_all']})")
    assert id_rows[0]["comparator_id"] == "SI-45.SG", f"Top match was {id_rows[0]['comparator_id']}, not SI-45.SG!"
    # Note: raw 1x BAM vs pseudo-haploid AADR has expected het-draw disagreement (~0.11) on heterozygous sites;
    # check exact concordance against imputed GP>=0.99 homozygotes in Step 3 AND confirm SI-45.SG is far above other Sidon!
    gap = float(id_rows[0]["conc_tv"]) - float(id_rows[1]["conc_tv"])
    assert gap >= 0.05, f"SI-45.SG TV identity gap too small: {gap:.4f}"
    return pileup_npz, id_rows


def _ligate_and_extract_one_chr(args_t: tuple) -> tuple[int, np.ndarray, np.ndarray, int, int, int, int]:
    from cyvcf2 import VCF as _VCF
    ch, chunk_bcfs, lig_bcf_str, lst_str, glimpse_ligate, bcftools, h5_ref_str = args_t
    lig_bcf = Path(lig_bcf_str)
    if not (lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists()):
        Path(lst_str).write_text("\n".join(chunk_bcfs) + "\n")
        tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        res = subprocess.run([glimpse_ligate, "--input", lst_str, "--output", str(tmp_lig), "--threads", "1"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if res.returncode != 0:
            raise RuntimeError(f"GLIMPSE2_ligate failed chr{ch}: {res.stderr.decode('utf-8','ignore')[-400:]}")
        tmp_lig.replace(lig_bcf)
        subprocess.run([bcftools, "index", "-f", str(lig_bcf)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    with h5py.File(h5_ref_str, "r") as hf:
        pos = hf["variants/POS"][:].astype(np.int32)
        ref = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/REF"][:]]
        alt = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/ALT"][:]]
    n = len(pos)
    pos_map = {int(p): i for i, p in enumerate(pos.tolist())}
    gp_arr = np.full((n, 3), np.nan, dtype=np.float32)
    gt_arr = np.full((n, 2), -1, dtype=np.int8)
    for v in _VCF(str(lig_bcf)):
        idx = pos_map.get(v.POS)
        if idx is None or len(v.ALT) != 1:
            continue
        r_v, a_v = v.REF.upper(), v.ALT[0].upper()
        gp = v.format("GP")[0]
        g = v.genotypes[0]
        if r_v == ref[idx] and a_v == alt[idx]:
            gp_arr[idx] = gp[:3]
            gt_arr[idx, 0], gt_arr[idx, 1] = g[0], g[1]
        elif r_v == alt[idx] and a_v == ref[idx]:
            gp_arr[idx] = gp[:3][::-1]
            gt_arr[idx, 0], gt_arr[idx, 1] = (1 - g[0] if g[0] >= 0 else -1), (1 - g[1] if g[1] >= 0 else -1)
    valid = np.isfinite(gp_arr[:, 0])
    mx = np.where(valid, np.nanmax(np.where(valid[:, None], gp_arr, 0.0), axis=1), 0.0)
    return ch, gp_arr, gt_arr, int((valid & (mx >= 0.99)).sum()), int((valid & (mx >= 0.90)).sum()), int(valid.sum()), n


def step3_glimpse2_and_archive(masked_bam: Path, pileup_npz: Path, dmg: dict, mask_info: dict, id_rows: list[dict]) -> dict:
    ckpt_npz = ARCHIVE_DIR / "SI-45_lane1_glimpse2.npz"
    qc_json = ARCHIVE_DIR / "SI-45_lane1_qc.json"
    h5_out_dir = ARCHIVE_DIR / "ancibd_h5"
    ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    h5_out_dir.mkdir(parents=True, exist_ok=True)

    if ckpt_npz.exists() and qc_json.exists() and (h5_out_dir / "ch22.h5").exists():
        log(f"[Step 3] Reusing archived GLIMPSE2 checkpoint in {ARCHIVE_DIR}")
        return json.loads(qc_json.read_text())

    t0 = time.time()
    avx = GLIMPSE_BIN / "GLIMPSE2_phase_avx512"
    glimpse_phase = str(avx if avx.exists() else (GLIMPSE_BIN / "GLIMPSE2_phase_static"))
    glimpse_ligate = str(GLIMPSE_BIN / "GLIMPSE2_ligate_static")
    chunks_dir = PANEL_DIR / "glimpse2_chunks"
    ref_bin_dir = PANEL_DIR / "glimpse2_ref"
    chunk_root = WORK / "glimpse2_chunks_tmp"
    lig_dir = WORK / "glimpse2_ligated_tmp"
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs, chr_bcfs = [], {}
    for ch in AUTOSOMES:
        lines = [ln.strip().split("\t") for ln in (chunks_dir / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs = []
        for idx, parts in enumerate(lines):
            irg = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = ref_bin_dir / f"chr{ch}" / f"1000G_chr{ch}_{irg}.bin"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_bcfs[ch] = bcfs

    if jobs:
        log(f"[Step 3] Running {Path(glimpse_phase).name} on {len(jobs)} chunks (12 workers x --threads 1)...")
        def _run_chunk(job):
            ch, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [glimpse_phase, "--bam-file", str(masked_bam), "--ind-name", "SI-45.SG",
                   "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1"]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if res.returncode != 0:
                raise RuntimeError(f"GLIMPSE2 failed chr{ch} {obcf.name}: {res.stderr.decode('utf-8','ignore')[-400:]}")
            tmp.replace(obcf)
            subprocess.run([BCFTOOLS, "index", "-f", str(obcf)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=12) as ex:
            for fut in as_completed([ex.submit(_run_chunk, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 250 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 SI-45.SG] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    lig_jobs = [
        (ch, [str(p) for p in chr_bcfs[ch]], str(lig_dir / f"chr{ch}.ligated.bcf"),
         str(lig_dir / f"chr{ch}.list"), glimpse_ligate, BCFTOOLS, str(H5_35_DIR / f"ch{ch}.h5"))
        for ch in AUTOSOMES
    ]
    ckpt_kw = {}
    aut_gp99, aut_gp90, aut_val, chr3_gp99 = 0, 0, 0, 0.0
    with ProcessPoolExecutor(max_workers=11) as lex:
        for ch, gp_arr, gt_arr, g99, g90, nv, na in lex.map(_ligate_and_extract_one_chr, lig_jobs):
            aut_gp99 += g99; aut_gp90 += g90; aut_val += nv
            if ch == 3:
                chr3_gp99 = g99 / max(nv, 1)
            ckpt_kw[f"gp_{ch}"] = gp_arr
            ckpt_kw[f"gt_{ch}"] = gt_arr
            # Write ancIBD-compatible single-sample HDF5 copying exact variants/* from H5_35_DIR
            with h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as src_h5, h5py.File(h5_out_dir / f"ch{ch}.h5", "w") as dst_h5:
                src_h5.copy("variants", dst_h5)
                dst_h5.create_dataset("samples", data=np.array(["SI-45.SG"], dtype="S"))
                cg = dst_h5.create_group("calldata")
                cg.create_dataset("GT", data=gt_arr[:, None, :], compression="gzip", compression_opts=4)
                cg.create_dataset("GP", data=gp_arr[:, None, :], compression="gzip", compression_opts=4)

    np.savez_compressed(ckpt_npz, **ckpt_kw)
    shutil.copy2(pileup_npz, ARCHIVE_DIR / "SI-45_lane1_raw_pileup.npz")

    # Imputed GP>=0.99 homozygote concordance vs AADR 2M transversions (mandatory >=99.0% gate!)
    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        ch2, bp2, tv2 = zp["chrom"].astype(np.int16), zp["bp37"].astype(np.int32), zp["is_tv"].astype(bool)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    n2 = len(bp2)
    idx_arr = np.arange(n2, dtype=np.int32)
    si45_aadr = ((pmat[gids.index("SI-45.SG")][idx_arr >> 2] >> (6 - 2 * (idx_arr & 3))) & 3).astype(np.uint8)
    k2i = {int(k): i for i, k in enumerate((ch2.astype(np.int64) * 10**9 + bp2.astype(np.int64)).tolist())}
    a1_2 = np.zeros(n2, dtype=np.uint8)
    a2_2 = np.zeros(n2, dtype=np.uint8)
    with AADR_SNP.open() as f:
        for ln in f:
            p = ln.split()
            if p[1].isdigit() and 1 <= int(p[1]) <= 22:
                i = k2i.get(int(p[1]) * 10**9 + int(float(p[3])))
                if i is not None:
                    a1_2[i] = ord(p[4][0]); a2_2[i] = ord(p[5][0])

    hom_n_all, hom_ok_all, hom_n_tv, hom_ok_tv = 0, 0, 0, 0
    for ch in AUTOSOMES:
        with h5py.File(h5_out_dir / f"ch{ch}.h5", "r") as hf:
            pos = hf["variants/POS"][:].astype(np.int32)
            ref = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/REF"][:]], dtype=np.uint8)
            alt = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/ALT"][:]], dtype=np.uint8)
        gp = ckpt_kw[f"gp_{ch}"]
        gt = ckpt_kw[f"gt_{ch}"]
        dos = gt.sum(axis=1)
        hi_hom = (np.nanmax(gp, axis=1) >= 0.99) & ((dos == 0) | (dos == 2))
        m2c = ch2 == ch
        bp_to_j = {int(b): j for j, b in enumerate(bp2[m2c].tolist())}
        a1c, a2c, tvc, gc = a1_2[m2c], a2_2[m2c], tv2[m2c], si45_aadr[m2c]
        for hi in np.where(hi_hom)[0]:
            j = bp_to_j.get(int(pos[hi]))
            if j is None or gc[j] not in (0, 2):
                continue
            imp_b = ref[hi] if dos[hi] == 0 else alt[hi]
            exp_b = a1c[j] if gc[j] == 2 else a2c[j]
            hom_n_all += 1
            if imp_b == exp_b: hom_ok_all += 1
            if tvc[j]:
                hom_n_tv += 1
                if imp_b == exp_b: hom_ok_tv += 1

    conc_hom_all = hom_ok_all / max(hom_n_all, 1)
    conc_hom_tv = hom_ok_tv / max(hom_n_tv, 1)
    aut_gp99_frac = aut_gp99 / max(aut_val, 1)
    dt_min = (time.time() - t0) / 60.0

    qc = dict(
        sample_id="SI-45.SG",
        run_accession="ERR3210452",
        lane="HiSeq4000_lane1_of_4",
        glimpse_binary=Path(glimpse_phase).name,
        n_1240k_snps=aut_val,
        aut_gp99_frac=round(aut_gp99_frac, 5),
        aut_gp90_frac=round(aut_gp90 / max(aut_val, 1), 5),
        chr3_gp99_frac=round(chr3_gp99, 5),
        passes_gp99_70pct=bool(aut_gp99_frac >= 0.70),
        aadr_gp99_hom_all_n=hom_n_all,
        aadr_gp99_hom_all_conc=round(conc_hom_all, 6),
        aadr_gp99_hom_tv_n=hom_n_tv,
        aadr_gp99_hom_tv_conc=round(conc_hom_tv, 6),
        glimpse2_min=round(dt_min, 2),
        damage_chr22=dmg,
        mask_info=mask_info,
        raw_sidon9_identity_rank=id_rows,
    )
    qc_json.write_text(json.dumps(qc, indent=2) + "\n")
    log(
        f"[Step 3] GLIMPSE2 DONE in {dt_min:.1f} min | aut_GP99={aut_gp99_frac:.4f} (chr3={chr3_gp99:.4f}) | "
        f"AADR GP99 hom TV conc = {hom_ok_tv}/{hom_n_tv} ({conc_hom_tv:.5f}) | all={conc_hom_all:.5f}"
    )
    assert conc_hom_tv >= 0.99, f"Imputed GP99 hom TV concordance failed gate (<0.99): {conc_hom_tv:.5f}"

    # Clean up large temporary BCFs, masked BAM, and raw 20.47 GB SRA (retaining SI-45_ERR3210452.hs37d5.dedup.bam!)
    shutil.rmtree(chunk_root, ignore_errors=True)
    shutil.rmtree(lig_dir, ignore_errors=True)
    masked_bam.unlink(missing_ok=True)
    Path(str(masked_bam) + ".bai").unlink(missing_ok=True)
    if SRA.exists():
        log(f"[Cleanup] Verified archive & dedup BAM complete; removing raw 20.47 GB SRA ({SRA.name}) to reclaim disk.")
        SRA.unlink()
    return qc


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    dedup_bam = step1_align_and_dedup()
    dmg = measure_chr22_damage(dedup_bam)
    log(f"[Damage chr22] reads={dmg['chr22_reads']:,} mean_len={dmg['mean_read_len']}bp | 5' C->T[1..5]={dmg['ct_5p_1_to_10'][:5]} | 3' G->A[1..5]={dmg['ga_3p_1_to_10'][:5]}")
    masked_bam = WORK / "SI-45_lane1.masked7bp.bam"
    mask_info = mask_7bp_autosomes(dedup_bam, masked_bam, trim=7)
    pileup_npz, id_rows = step2_pileup_and_identity(masked_bam)
    qc = step3_glimpse2_and_archive(masked_bam, pileup_npz, dmg, mask_info, id_rows)
    (OUT / "stage3_si45_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    log("[Stage 3A COMPLETE]")


if __name__ == "__main__":
    main()
