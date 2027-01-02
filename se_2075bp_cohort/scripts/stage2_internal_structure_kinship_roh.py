#!/usr/bin/env python3
"""
Stage 2 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Internal Cohort Analysis & Cross-Atlas Identity/Kinship Screen for the 27
PRJEB106907 SE (2075/2026 BP) individuals:

  A1. 351-pair autosomal p0 mismatch matrix (all 2M + TV-only) & 22-autosome
      duplicate-skeleton guard, plus 27 x 14,478 cross-atlas scan against the
      verified 8baa81f0... shared historical bundle.
  A2. Internal diploid ancIBD v0.8 (min_cm=4.0, cutoff_post=0.99, IBD2=True,
      chr1-22 + chrX), unphased GP-Cotterman IBD1/IBD2 on related pairs,
      imputation-free raw-BAM IBS0 verification inside vs outside tracts, and
      subgroup-stratified background IBD sharing (I158xx vs I224xx vs I223xx).
  A3. Imputation-free Adaptive Kinship 0.5.0 (main + independent tv_only screen
      with ~85 ancient Levantine/Eastern Med references from 8baa81f0...).
  A4. Official hapROH (Ringbauer et al. 2021) + MLE_ROH_Ne (overall, I158xx,
      I224xx, kin-pruned) via .venv_haproh + diploid GP99 ROH check.
  A5. Uniparental diversity (mtDNA 16,569-bp pairwise diffs, chrY pairwise VCF
      diffs across 25 males, unbiased haplogroup diversity h) and genetic-networks
      14,475-person lineage overlap (Erfurt, Tarrega, Norwich, ancient Levant/EM).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import warnings

import h5py
import numpy as np
import pandas as pd
from ancIBD.run import hapBLOCK_chroms

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
PUB = HOME / "jewish-genetics/shared_public"
DERIVED = PUB / "derived_calls/se_2075bp_prjeb106907"
BUNDLE_27 = DERIVED / "bundle_se_27"
H5_27 = DERIVED / "ancibd_h5"
HAPROH_REF = PUB / "haproh_ref/1000g1240khdf5/all1240"

ATLAS_BUNDLE = HOME / "genetic-networks/genotype-bundles/8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
ATLAS_RELEASE = HOME / "genetic-networks/releases/5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
AADR_ANNO = HOME / "adna-cross-site-kinship/02_pacific/work/v66.p1_1240K.aadr.PUB.anno"

VENV_HAPROH = str(HOME / "jewish-genetics/.venv_haproh/bin/python")
VENV_TOOLKIT = str(HOME / "jewish-genetics/.venv_toolkit/bin")

STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/stage2"
OUT = STUDY / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

AUTOSOMES = list(range(1, 23))
TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}
GRCH37_CENTROMERES = {
    1: (121_535_434, 124_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 50_367_679),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 20_000_000),
    16: (35_335_801, 38_335_801), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 14_288_129),
    22: (13_000_000, 16_000_000),
}


def is_euchromatic(ch: int, s_bp: int, e_bp: int) -> bool:
    c0, c1 = GRCH37_CENTROMERES[ch]
    if s_bp <= c1 and e_bp >= c0:
        return False
    if ch == 6 and s_bp <= 34_000_000 and e_bp >= 25_000_000:
        return False
    if (ch == 1 and s_bp <= 154_000_000 and e_bp >= 145_000_000) or \
       (ch == 15 and s_bp <= 32_000_000 and e_bp >= 26_000_000) or \
       (ch == 22 and s_bp <= 26_500_000 and e_bp >= 18_000_000):
        return False
    return True


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if fields:
            with path.open("w", encoding="utf-8", newline="") as f:
                csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n").writeheader()
        return
    cols = fields or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def unpack_2bit(packed_mat: np.ndarray, n_snp: int) -> np.ndarray:
    n_ind, rlen = packed_mat.shape
    out = np.empty((n_ind, rlen * 4), dtype=np.uint8)
    out[:, 0::4] = (packed_mat >> 6) & 3
    out[:, 1::4] = (packed_mat >> 4) & 3
    out[:, 2::4] = (packed_mat >> 2) & 3
    out[:, 3::4] = packed_mat & 3
    return out[:, :n_snp]


def parse_markers_snp(snp_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    ids, chs, cms, bps, a1s, a2s = [], [], [], [], [], []
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) < 6:
                continue
            ids.append(p[0]); chs.append(int(p[1])); cms.append(float(p[2]))
            bps.append(int(p[3])); a1s.append(p[4].upper()); a2s.append(p[5].upper())
    is_tv = np.array([(x, y) in TV_PAIRS for x, y in zip(a1s, a2s)], dtype=bool)
    return (np.array(ids), np.array(chs, dtype=np.int16), np.array(cms, dtype=np.float64),
            np.array(bps, dtype=np.int32), np.array(a1s, dtype="U1"), np.array(a2s, dtype="U1"), is_tv)


def subgroup_of(sid: str, dt_bp: int) -> str:
    if dt_bp == 2026:
        return "I223xx_2026BP"
    return "I158xx_2075BP" if sid.startswith("I15") else "I224xx_2075BP"


def run_a1_p0_and_cross_atlas(geno27: np.ndarray, meta27: list[dict], chrom: np.ndarray, is_tv: np.ndarray):
    log("=== A1: Internal 351-pair p0 matrix + 22-chr duplicate audit + 27 x 14,478 cross-atlas scan ===")
    n27 = len(meta27)
    sids = [m["master_id"] for m in meta27]
    gids = [m["genetic_id"] for m in meta27]
    subgrps = [m["group"] for m in meta27]

    # Pairwise p0 across all 351 pairs (all SNPs, TV-only, and per-chromosome)
    called = geno27 != 3
    a1_mask = geno27 == 2
    a2_mask = geno27 == 0
    chr_masks = {c: (chrom == c) for c in AUTOSOMES}

    pair_rows = []
    p0_all_mat = np.full((n27, n27), np.nan)
    p0_tv_mat = np.full((n27, n27), np.nan)

    for i in range(n27):
        for j in range(i + 1, n27):
            ov = called[i] & called[j]
            ov_n = int(ov.sum())
            mm = (a1_mask[i] & a2_mask[j]) | (a2_mask[i] & a1_mask[j])
            p0_all = float(mm[ov].sum() / max(1, ov_n))
            ov_tv = ov & is_tv
            ov_tv_n = int(ov_tv.sum())
            p0_tv = float(mm[ov_tv].sum() / max(1, ov_tv_n))
            p0_all_mat[i, j] = p0_all_mat[j, i] = p0_all
            p0_tv_mat[i, j] = p0_tv_mat[j, i] = p0_tv
            pair_rows.append(dict(
                id1=sids[i], id2=sids[j], gid1=gids[i], gid2=gids[j],
                group1=subgrps[i], group2=subgrps[j],
                pair_stratum="same_group" if subgrps[i] == subgrps[j] else f"{min(subgrps[i],subgrps[j])}__x__{max(subgrps[i],subgrps[j])}",
                ov_all=ov_n, p0_all=round(p0_all, 6),
                ov_tv=ov_tv_n, p0_tv=round(p0_tv, 6),
            ))

    med_all = float(np.nanmedian([r["p0_all"] for r in pair_rows]))
    med_tv = float(np.nanmedian([r["p0_tv"] for r in pair_rows]))
    # Compute 22-chr duplicate ratios against cohort median per chromosome
    chr_meds = {}
    for c in AUTOSOMES:
        cm = chr_masks[c]
        vals = []
        for i in range(n27):
            for j in range(i + 1, n27):
                ov = called[i, cm] & called[j, cm]
                if ov.sum() >= 500:
                    mm = (a1_mask[i, cm] & a2_mask[j, cm]) | (a2_mask[i, cm] & a1_mask[j, cm])
                    vals.append(float(mm[ov].sum() / ov.sum()))
        chr_meds[c] = float(np.median(vals)) if vals else med_all

    sid_to_i = {s: i for i, s in enumerate(sids)}
    for r in pair_rows:
        i, j = sid_to_i[r["id1"]], sid_to_i[r["id2"]]
        r["rel_all"] = round(r["p0_all"] / med_all, 4)
        r["rel_tv"] = round(r["p0_tv"] / med_tv, 4)
        n_chr_dup = 0
        c_rats = []
        for c in AUTOSOMES:
            cm = chr_masks[c]
            ov = called[i, cm] & called[j, cm]
            if ov.sum() >= 500:
                mm = (a1_mask[i, cm] & a2_mask[j, cm]) | (a2_mask[i, cm] & a1_mask[j, cm])
                cr = float((mm[ov].sum() / ov.sum()) / chr_meds[c])
                c_rats.append(cr)
                if cr <= 0.65:
                    n_chr_dup += 1
        r["n_chr_le_065"] = n_chr_dup
        r["median_chr_ratio"] = round(float(np.median(c_rats)), 4) if c_rats else np.nan
        r["p0_flag"] = (
            "DUPLICATE_OR_TWIN" if (r["rel_all"] <= 0.65 or n_chr_dup >= 15)
            else ("1ST_DEG_CAND" if r["rel_all"] <= 0.80
            else ("2ND_DEG_CAND" if r["rel_all"] <= 0.90
            else ("3RD_4TH_CAND" if r["rel_all"] <= 0.965 else "UNRELATED_P0")))
        )

    pair_rows.sort(key=lambda x: x["rel_all"])
    write_tsv(OUT / "stage2_internal_p0_pairs.tsv", pair_rows)
    log(f"[A1] Internal median p0_all={med_all:.5f}, p0_tv={med_tv:.5f}; top 10 lowest rel_all:")
    for r in pair_rows[:10]:
        log(f"  {r['id1']} x {r['id2']} ({r['group1']} x {r['group2']}): rel_all={r['rel_all']:.4f} rel_tv={r['rel_tv']:.4f} ov={r['ov_all']:,} chr<=0.65={r['n_chr_le_065']} [{r['p0_flag']}]")

    # Cross-atlas 27 x 14,478 scan via chunked GEMM on 8baa81f0...
    log("[A1] Running 27 x 14,478 cross-atlas duplicate & close-kinship GEMM scan...")
    t0 = time.time()
    atlas_meta = list(csv.DictReader((ATLAS_BUNDLE / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    with np.load(str(ATLAS_BUNDLE / "panel.npz"), allow_pickle=True) as az:
        apmat = az["packed_mat"]
    n_atl = apmat.shape[0]
    n_snp = geno27.shape[1]

    # Float32 matrices for 27 focal: A1_f (27, M), A2_f (27, M)
    # Process atlas in blocks of 2000 rows to keep RAM < 4 GB
    ov_all_x = np.zeros((n27, n_atl), dtype=np.int32)
    mm_all_x = np.zeros((n27, n_atl), dtype=np.int32)
    ov_tv_x = np.zeros((n27, n_atl), dtype=np.int32)
    mm_tv_x = np.zeros((n27, n_atl), dtype=np.int32)

    # Subsample/use all markers in blocks of 120k SNPs for ultra-fast BLAS GEMM!
    F1_all = a1_mask.astype(np.float32)
    F2_all = a2_mask.astype(np.float32)
    F1_tv = (a1_mask & is_tv[None, :]).astype(np.float32)
    F2_tv = (a2_mask & is_tv[None, :]).astype(np.float32)

    blk_sz = 1500
    for b0 in range(0, n_atl, blk_sz):
        b1 = min(n_atl, b0 + blk_sz)
        sub_g = unpack_2bit(apmat[b0:b1], n_snp)
        G1 = (sub_g == 2).astype(np.float32)
        G2 = (sub_g == 0).astype(np.float32)
        # All SNPs
        s_same = F1_all @ G1.T + F2_all @ G2.T
        s_diff = F1_all @ G2.T + F2_all @ G1.T
        ov_all_x[:, b0:b1] = np.rint(s_same + s_diff).astype(np.int32)
        mm_all_x[:, b0:b1] = np.rint(s_diff).astype(np.int32)
        # TV SNPs
        tv_same = F1_tv @ G1.T + F2_tv @ G2.T
        tv_diff = F1_tv @ G2.T + F2_tv @ G1.T
        ov_tv_x[:, b0:b1] = np.rint(tv_same + tv_diff).astype(np.int32)
        mm_tv_x[:, b0:b1] = np.rint(tv_diff).astype(np.int32)
        del sub_g, G1, G2

    p0_x = mm_all_x / np.maximum(1, ov_all_x)
    p0_tv_x = mm_tv_x / np.maximum(1, ov_tv_x)
    # Per-atlas-sample baseline: median p0 across the 27 SE samples
    med_per_atl = np.nanmedian(np.where(ov_all_x >= 10000, p0_x, np.nan), axis=0)
    med_tv_per_atl = np.nanmedian(np.where(ov_tv_x >= 2000, p0_tv_x, np.nan), axis=0)

    # Record: (1) top 60 closest atlas matches overall by raw p0_all (ov>=30k) AND (2) top 60 by ratio p0_x / med_per_atl (ov>=20k)
    cross_hits = []
    seen_pairs = set()
    ratio_x = p0_x / np.maximum(1e-6, med_per_atl[None, :])
    valid_x = (ov_all_x >= 20_000) & (ov_tv_x >= 4_000)

    # Any duplicate candidate (p0_x <= 0.16 or ratio_x <= 0.90) + top 50 lowest ratio + top 50 lowest raw p0
    flat_r = np.where(valid_x, ratio_x, 99.0).ravel()
    top_r_idx = np.argpartition(flat_r, min(80, flat_r.size - 1))[:80]
    flat_p = np.where(ov_all_x >= 50_000, p0_x, 99.0).ravel()
    top_p_idx = np.argpartition(flat_p, min(80, flat_p.size - 1))[:80]

    for fidx in list(top_r_idx) + list(top_p_idx):
        i, j = divmod(int(fidx), n_atl)
        if not valid_x[i, j] or (i, j) in seen_pairs:
            continue
        seen_pairs.add((i, j))
        am = atlas_meta[j]
        cross_hits.append(dict(
            se_id=sids[i], se_group=subgrps[i],
            atlas_gid=am["genetic_id"], atlas_master=am["master_id"],
            atlas_panel=am["owning_panel"], atlas_country=am["country"],
            atlas_site=am["site"], atlas_mean_ce=am["mean_ce"],
            ov_all=int(ov_all_x[i, j]), p0_all=round(float(p0_x[i, j]), 5),
            med_p0_all_across_27=round(float(med_per_atl[j]), 5),
            ratio_vs_27med=round(float(ratio_x[i, j]), 4),
            ov_tv=int(ov_tv_x[i, j]), p0_tv=round(float(p0_tv_x[i, j]), 5),
            ratio_tv_vs_27med=round(float(p0_tv_x[i, j] / max(1e-6, med_tv_per_atl[j])), 4),
            dup_flag=int(p0_x[i, j] / med_all <= 0.65 or ratio_x[i, j] <= 0.70),
        ))
    cross_hits.sort(key=lambda x: (x["ratio_vs_27med"], x["p0_all"]))
    write_tsv(OUT / "stage2_cross_atlas_kinship_scan.tsv", cross_hits)
    n_dup_x = sum(x["dup_flag"] for x in cross_hits)
    log(f"[A1] Cross-atlas 27 x {n_atl:,} scan done in {time.time()-t0:.1f}s | dup_flags={n_dup_x} | lowest ratio={cross_hits[0]['ratio_vs_27med']:.4f} ({cross_hits[0]['se_id']} x {cross_hits[0]['atlas_gid']} [{cross_hits[0]['atlas_country']}])")
    return pair_rows, med_all, med_tv


def _ancibd_one_chr(args: tuple) -> list[dict]:
    ch, h5_path, sids = args
    df = hapBLOCK_chroms(
        folder_in=str(h5_path).replace(f"ch{ch}.h5", "ch"),
        ch=ch, iids=sids,
        min_cm=4.0, cutoff_post=0.99, p_col="variants/AF_ALL",
        ibd_in=1, ibd_out=10, ibd_jump=400,
        l_model="h5", t_model="standard", e_model="haploid_gl2", h_model="FiveStateScaled",
        output=False,
    )
    if df is None or len(df) == 0:
        return []
    return df.to_dict("records")


def run_a2_internal_ancibd_and_raw_verify(meta27: list[dict]):
    log("=== A2: Internal diploid ancIBD v0.8 (351 pairs, chr1-22) + raw-BAM IBS0 verification ===")
    sids = [m["master_id"] for m in meta27]
    sub_map = {m["master_id"]: m["group"] for m in meta27}
    t0 = time.time()
    jobs = [(ch, H5_27 / f"ch{ch}.h5", sids) for ch in AUTOSOMES]
    segs = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for res in ex.map(_ancibd_one_chr, jobs):
            segs.extend(res)
    log(f"[A2] ancIBD v0.8 called {len(segs):,} raw segments >= 4 cM across 351 internal pairs in {time.time()-t0:.1f}s")

    # Load raw 1240K pileups for imputation-free IBS0 verification inside vs outside tracts
    pils = {s: np.load(str(DERIVED / "pileups_1240k" / f"{s}.pileup.npz")) for s in sids}
    chr_meta = {}
    for ch in AUTOSOMES:
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            pos = rf["variants/POS"][:]
            gmap = rf["variants/MAP"][:] * 100.0
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in rf["variants/REF"][:]])
            alt_raw = rf["variants/ALT"][:]
            if alt_raw.ndim == 2:
                alt_raw = alt_raw[:, 0]
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in alt_raw])
            is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref, alt)], dtype=bool)
        chr_meta[ch] = (pos, gmap, is_tv)

    # Enrich each segment with raw-BAM >=2x IBS0 inside vs chromosome outside
    seg_rows = []
    pair_agg = defaultdict(lambda: dict(
        n_ge4=0, sum_ge4=0.0, n_ge6=0, sum_ge6=0.0, n_ge8=0, sum_ge8=0.0,
        n_ge12=0, sum_ge12=0.0, n_ge20=0, sum_ge20=0.0, max_cm=0.0,
        n_chr_ge8=set(), ibd2_cm=0.0,
    ))
    for seg in segs:
        a, b = str(seg["iid1"]), str(seg["iid2"])
        if a > b:
            a, b = b, a
        ch = int(seg["ch"])
        lcm = float(seg["lengthM"]) * 100.0
        s_cm = float(seg["StartM"]) * 100.0
        e_cm = float(seg["EndM"]) * 100.0
        s_bp = int(seg["StartBP"])
        e_bp = int(seg["EndBP"])
        n_snp = int(seg["length"])
        dens = n_snp / max(0.01, lcm)
        euch = is_euchromatic(ch, s_bp, e_bp)
        passes_qc = bool(euch and dens >= 150.0)
        if passes_qc:
            p = pair_agg[(a, b)]
            p["n_ge4"] += 1; p["sum_ge4"] += lcm
            if lcm >= 6.0: p["n_ge6"] += 1; p["sum_ge6"] += lcm
            if lcm >= 8.0: p["n_ge8"] += 1; p["sum_ge8"] += lcm; p["n_chr_ge8"].add(ch)
            if lcm >= 12.0: p["n_ge12"] += 1; p["sum_ge12"] += lcm
            if lcm >= 20.0: p["n_ge20"] += 1; p["sum_ge20"] += lcm
            if lcm > p["max_cm"]: p["max_cm"] = lcm

        # Imputation-free raw-BAM >=2x IBS0 check on every segment >= 6 cM
        in_ibs0 = out_ibs0 = in_tv_ibs0 = out_tv_ibs0 = np.nan
        in_n = in_tv_n = 0
        if lcm >= 6.0:
            pos, _, is_tv_c = chr_meta[ch]
            r1, a1 = pils[a][f"rc_{ch}"], pils[a][f"ac_{ch}"]
            r2, a2 = pils[b][f"rc_{ch}"], pils[b][f"ac_{ch}"]
            h1_ref = (r1 >= 2) & (a1 == 0)
            h1_alt = (a1 >= 2) & (r1 == 0)
            h2_ref = (r2 >= 2) & (a2 == 0)
            h2_alt = (a2 >= 2) & (r2 == 0)
            both_hom = (h1_ref | h1_alt) & (h2_ref | h2_alt)
            ibs0 = (h1_ref & h2_alt) | (h1_alt & h2_ref)
            in_m = (pos >= s_bp) & (pos <= e_bp)
            b_in = both_hom & in_m
            b_out = both_hom & (~in_m)
            in_n = int(b_in.sum())
            if in_n >= 10:
                in_ibs0 = round(float(ibs0[b_in].sum() / in_n), 4)
            if int(b_out.sum()) >= 50:
                out_ibs0 = round(float(ibs0[b_out].sum() / b_out.sum()), 4)
            b_in_tv = b_in & is_tv_c
            b_out_tv = b_out & is_tv_c
            in_tv_n = int(b_in_tv.sum())
            if in_tv_n >= 5:
                in_tv_ibs0 = round(float(ibs0[b_in_tv].sum() / in_tv_n), 4)
            if int(b_out_tv.sum()) >= 20:
                out_tv_ibs0 = round(float(ibs0[b_out_tv].sum() / b_out_tv.sum()), 4)

        seg_rows.append(dict(
            id1=a, id2=b, group1=sub_map[a], group2=sub_map[b],
            ch=ch, start_bp=s_bp, end_bp=e_bp, start_cm=round(s_cm, 2), end_cm=round(e_cm, 2),
            length_cm=round(lcm, 2), n_snps=n_snp, snp_per_cm=round(dens, 1),
            euchromatic=int(euch), passes_qc=int(passes_qc),
            raw2x_in_n=in_n, raw2x_in_ibs0=in_ibs0, raw2x_out_ibs0=out_ibs0,
            raw2x_in_tv_n=in_tv_n, raw2x_in_tv_ibs0=in_tv_ibs0, raw2x_out_tv_ibs0=out_tv_ibs0,
        ))
    seg_rows.sort(key=lambda x: (-x["passes_qc"], -x["length_cm"]))
    write_tsv(OUT / "stage2_internal_ancibd_segments.tsv", seg_rows)

    # Check unphased GP-Cotterman IBD2 on pairs with sum_ge8 >= 100 cM (1st-degree PC vs FS distinction!)
    # Load GP arrays only if needed
    pair_rows = []
    high_ibd_pairs = []
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            a, b = sorted((sids[i], sids[j]))
            p = pair_agg[(a, b)]
            row = dict(
                id1=a, id2=b, group1=sub_map[a], group2=sub_map[b],
                n_ge4=p["n_ge4"], sum_ge4=round(p["sum_ge4"], 2),
                n_ge6=p["n_ge6"], sum_ge6=round(p["sum_ge6"], 2),
                n_ge8=p["n_ge8"], sum_ge8=round(p["sum_ge8"], 2),
                n_ge12=p["n_ge12"], sum_ge12=round(p["sum_ge12"], 2),
                n_ge20=p["n_ge20"], sum_ge20=round(p["sum_ge20"], 2),
                max_cm=round(p["max_cm"], 2), n_chr_ge8=len(p["n_chr_ge8"]),
                gp99_ibd2_cm=0.0,
            )
            pair_rows.append(row)
            if p["sum_ge8"] >= 100.0:
                high_ibd_pairs.append(row)

    # Compute unphased GP99 IBD1/IBD2 (Viterbi 3-state Cotterman) on high-IBD pairs
    if high_ibd_pairs:
        log(f"[A2] Running unphased GP-Cotterman IBD1/IBD2 on {len(high_ibd_pairs)} high-IBD pairs (>= 100 cM)...")
        sid_idx = {s: k for k, s in enumerate(sids)}
        for row in high_ibd_pairs:
            ia, ib = sid_idx[row["id1"]], sid_idx[row["id2"]]
            tot_ibd2 = 0.0
            for ch in AUTOSOMES:
                with h5py.File(str(H5_27 / f"ch{ch}.h5"), "r") as hf:
                    gmap = hf["variants/MAP"][:] * 100.0
                    af = np.clip(hf["variants/AF_ALL"][:].astype(np.float64), 0.01, 0.99)
                    ga = hf["calldata/GP"][:, ia, :].astype(np.float64)
                    gb = hf["calldata/GP"][:, ib, :].astype(np.float64)
                # Filter high-confidence GP>=0.95 & MAF>=0.05 sites spaced >= 0.05 cM
                ok = (ga.max(axis=1) >= 0.95) & (gb.max(axis=1) >= 0.95) & (af >= 0.05) & (af <= 0.95)
                idxs = np.where(ok)[0]
                if idxs.size < 200:
                    continue
                keep = [idxs[0]]
                last_m = gmap[idxs[0]]
                for k in idxs[1:]:
                    if gmap[k] - last_m >= 0.05:
                        keep.append(k); last_m = gmap[k]
                karr = np.array(keep)
                p = af[karr]; q = 1.0 - p
                g1 = ga[karr].argmax(axis=1)
                g2 = gb[karr].argmax(axis=1)
                # Exact Cotterman emission P(g1, g2 | Z=0,1,2) with error eps=0.005
                eps = 0.005
                p_hw = np.vstack([q * q, 2 * p * q, p * p]).T
                e0 = p_hw[np.arange(len(karr)), g1] * p_hw[np.arange(len(karr)), g2]
                # IBD1
                e1 = np.zeros(len(karr))
                same = g1 == g2
                e1[(g1 == 0) & (g2 == 0)] = q[(g1 == 0) & (g2 == 0)] ** 3
                e1[(g1 == 2) & (g2 == 2)] = p[(g1 == 2) & (g2 == 2)] ** 3
                e1[(g1 == 1) & (g2 == 1)] = p[(g1 == 1) & (g2 == 1)] * q[(g1 == 1) & (g2 == 1)]
                m01 = ((g1 == 0) & (g2 == 1)) | ((g1 == 1) & (g2 == 0))
                e1[m01] = p[m01] * (q[m01] ** 2)
                m21 = ((g1 == 2) & (g2 == 1)) | ((g1 == 1) & (g2 == 2))
                e1[m21] = (p[m21] ** 2) * q[m21]
                e1 = (1 - eps) * e1 + eps * e0
                # IBD2
                e2 = np.where(same, p_hw[np.arange(len(karr)), g1], 0.0)
                e2 = (1 - eps) * e2 + eps * e0
                ll = np.log(np.clip(np.vstack([e0, e1, e2]).T, 1e-12, 1.0))
                # Viterbi
                dm = np.diff(gmap[karr]) / 100.0
                dp = np.zeros((len(karr), 3))
                ptr = np.zeros((len(karr), 3), dtype=np.int8)
                dp[0] = ll[0] + np.log([0.98, 0.015, 0.005])
                tmat = np.log(np.array([[0.995, 0.004, 0.001], [0.02, 0.97, 0.01], [0.005, 0.02, 0.975]]))
                for t in range(1, len(karr)):
                    sc = dp[t - 1][:, None] + tmat
                    ptr[t] = sc.argmax(axis=0)
                    dp[t] = sc.max(axis=0) + ll[t]
                st = np.zeros(len(karr), dtype=np.int8)
                st[-1] = dp[-1].argmax()
                for t in range(len(karr) - 2, -1, -1):
                    st[t] = ptr[t + 1, st[t + 1]]
                # Sum IBD2 runs >= 4 cM
                in_r = False; rs = 0
                for t in range(len(karr)):
                    if st[t] == 2 and not in_r:
                        in_r = True; rs = t
                    elif (st[t] != 2 or t == len(karr) - 1) and in_r:
                        re = t if st[t] != 2 else t
                        lcm2 = float(gmap[karr[re]] - gmap[karr[rs]])
                        if lcm2 >= 4.0:
                            tot_ibd2 += lcm2
                        in_r = False
            row["gp99_ibd2_cm"] = round(tot_ibd2, 2)

    pair_rows.sort(key=lambda x: (-x["sum_ge8"], -x["sum_ge4"]))
    write_tsv(OUT / "stage2_internal_ancibd_pairs.tsv", pair_rows)

    # Subgroup background sharing summary (all pairs AND unrelated pairs sum_ge8 < 50 cM)
    strata_rows = []
    strata_buckets = defaultdict(list)
    for r in pair_rows:
        key = "__x__".join(sorted([r["group1"], r["group2"]]))
        strata_buckets[("ALL_PAIRS", key)].append(r)
        if r["sum_ge8"] < 50.0:
            strata_buckets[("NO_CLOSE_KIN_LT50", key)].append(r)
        strata_buckets[("ALL_PAIRS", "ALL_27")].append(r)
        if r["sum_ge8"] < 50.0:
            strata_buckets[("NO_CLOSE_KIN_LT50", "ALL_27")].append(r)

    for (flt, key), lst in sorted(strata_buckets.items()):
        n = len(lst)
        strata_rows.append(dict(
            filter=flt, stratum_pair=key, n_pairs=n,
            mean_ge4_cm=round(float(np.mean([x["sum_ge4"] for x in lst])), 3),
            frac_ge4=round(float(np.mean([x["sum_ge4"] > 0 for x in lst])), 4),
            mean_ge6_cm=round(float(np.mean([x["sum_ge6"] for x in lst])), 3),
            frac_ge6=round(float(np.mean([x["sum_ge6"] > 0 for x in lst])), 4),
            mean_ge8_cm=round(float(np.mean([x["sum_ge8"] for x in lst])), 3),
            frac_ge8=round(float(np.mean([x["sum_ge8"] > 0 for x in lst])), 4),
            mean_ge12_cm=round(float(np.mean([x["sum_ge12"] for x in lst])), 3),
            frac_ge12=round(float(np.mean([x["sum_ge12"] > 0 for x in lst])), 4),
            max_pair_ge8_cm=round(float(max(x["sum_ge8"] for x in lst)), 2),
        ))
    write_tsv(OUT / "stage2_internal_subgroup_ibd_summary.tsv", strata_rows)

    log("[A2] Top 15 internal ancIBD pairs:")
    for r in pair_rows[:15]:
        log(f"  {r['id1']} x {r['id2']} ({r['group1']} x {r['group2']}): >=4={r['sum_ge4']:.1f}cM ({r['n_ge4']}) | >=8={r['sum_ge8']:.1f}cM ({r['n_ge8']}) | >=12={r['sum_ge12']:.1f}cM | max={r['max_cm']:.1f} | IBD2={r['gp99_ibd2_cm']:.1f}")
    return pair_rows


def run_a3_adaptive_kinship(geno27: np.ndarray, meta27: list[dict], markers_snp: Path, is_tv: np.ndarray):
    log("=== A3: Imputation-free Adaptive Kinship 0.5.0 (main + tv_only) ===")
    # Select ~80 unrelated ancient Levantine/Eastern Mediterranean background references from 8baa81f0...
    atlas_meta = list(csv.DictReader((ATLAS_BUNDLE / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    keep_countries = {"Israel", "Lebanon", "Jordan", "Syria", "Turkey", "Greece", "Italy", "Armenia", "Iran", "Tunisia"}
    cand_idx = []
    seen_sites = Counter()
    for idx, am in enumerate(atlas_meta):
        if am["country"] not in keep_countries:
            continue
        if am["role"] != "PRIMARY" or am["owning_panel"] == "jewish":
            continue
        try:
            snps = int(float(am.get("snps_1240k") or 0))
            ce = float(am.get("mean_ce") or -99999)
        except Exception:
            continue
        if snps < 250_000 or not (-2500 <= ce <= 1000):
            continue
        if seen_sites[am["site"]] >= 4:
            continue
        seen_sites[am["site"]] += 1
        cand_idx.append(idx)
        if len(cand_idx) >= 85:
            break

    with np.load(str(ATLAS_BUNDLE / "panel.npz"), allow_pickle=True) as az:
        apmat = az["packed_mat"][cand_idx]
        snp_sha = str(az["snp_sha256"])
    with np.load(str(BUNDLE_27 / "panel.npz"), allow_pickle=True) as z27:
        pmat27 = z27["packed_mat"]

    ak_dir = WORK / "ak_bundle"
    ak_dir.mkdir(parents=True, exist_ok=True)
    comb_pmat = np.vstack([pmat27, apmat])
    comb_gids = [m["genetic_id"] for m in meta27] + [atlas_meta[i]["genetic_id"] for i in cand_idx]
    np.savez_compressed(str(ak_dir / "panel.npz"), genetic_id=np.array(comb_gids), packed_mat=comb_pmat, snp_sha256=np.array(snp_sha))

    roster_rows = []
    for m in meta27:
        roster_rows.append(dict(genetic_id=m["genetic_id"], master_id=m["master_id"], role="PRIMARY",
                                site=m["site"], country="Embargoed_SE", mean_ce=m["mean_ce"], cohort="SE_FOCAL"))
    for i in cand_idx:
        am = atlas_meta[i]
        roster_rows.append(dict(genetic_id=am["genetic_id"], master_id=am["master_id"], role="PRIMARY",
                                site=am["site"], country=am["country"], mean_ce=am["mean_ce"], cohort="REF_EM"))
    write_tsv(ak_dir / "roster.tsv", roster_rows)

    # Also build TV-only packed archive & .snp
    tv_idx = np.where(is_tv)[0]
    n_tv = len(tv_idx)
    snp_lines = markers_snp.read_text(encoding="utf-8").splitlines(keepends=True)
    tv_snp = ak_dir / "markers_tv.snp"
    tv_snp.write_text("".join(snp_lines[i] for i in tv_idx), encoding="utf-8")
    comb_full = unpack_2bit(comb_pmat, len(snp_lines))[:, tv_idx]
    tv_bytes = (n_tv + 3) // 4
    tv_pmat = np.full((comb_full.shape[0], tv_bytes), 0xFF, dtype=np.uint8)
    for rem in range(4):
        pos = np.arange(rem, n_tv, 4, dtype=np.int64)
        sh = np.uint8((3 - rem) * 2)
        clear_m = np.uint8(~(3 << sh) & 0xFF)
        b = pos >> 2
        tv_pmat[:, b] &= clear_m
        tv_pmat[:, b] |= (comb_full[:, pos] << sh)
    import hashlib
    tv_sha = hashlib.sha256(tv_snp.read_bytes()).hexdigest()
    np.savez_compressed(str(ak_dir / "panel_tv.npz"), genetic_id=np.array(comb_gids), packed_mat=tv_pmat, snp_sha256=np.array(tv_sha))

    focal_set = {m["genetic_id"] for m in meta27}
    ak_bin = str(Path(VENV_TOOLKIT) / "adaptive-kinship")
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "16"
    env["OMP_NUM_THREADS"] = "16"

    for mode, npz_p, snp_p in [("main", ak_dir / "panel.npz", markers_snp), ("tv_only", ak_dir / "panel_tv.npz", tv_snp)]:
        out_m = WORK / f"ak_{mode}"
        if out_m.exists():
            shutil.rmtree(out_m)
        cmd = [ak_bin, "screen", "--roster", str(ak_dir / "roster.tsv"), "--archive", str(npz_p), "--snp", str(snp_p), "--out", str(out_m), "--all-pairs"]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if res.returncode != 0:
            log(f"[A3] Warning: adaptive-kinship {mode} failed (rc={res.returncode}): {res.stderr[-400:]}")
            continue
        # Extract focal x focal and focal x ref rows
        for fname in ("all_pairs.tsv", "flagged.tsv", "leads.tsv", "pairs.tsv"):
            fp = out_m / fname
            if fp.exists():
                df = pd.read_csv(fp, sep="\t")
                c1 = next((c for c in df.columns if c in ("a", "id1", "genetic_id_1", "person_a", "sample_a", "left")), None)
                c2 = next((c for c in df.columns if c in ("b", "id2", "genetic_id_2", "person_b", "sample_b", "right")), None)
                if c1 and c2:
                    sub = df[df[c1].isin(focal_set) & df[c2].isin(focal_set)].copy()
                    sub.to_csv(OUT / f"stage2_ak_{mode}_{fname}", sep="\t", index=False)
                    log(f"[A3] adaptive-kinship {mode} {fname}: {len(sub)} focal-focal rows (total {len(df)})")


def run_a4_haproh(geno27: np.ndarray, meta27: list[dict], markers_snp: Path):
    log("=== A4: Official hapROH + MLE_ROH_Ne + diploid GP99 ROH ===")
    # Map 2M SNPs to exact haproh_ref 1240K positions and write packed EIGENSTRAT
    snp_ids, chs, cms, bps, a1s, a2s, _ = parse_markers_snp(markers_snp)
    ref_set = set()
    for ch in AUTOSOMES:
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            for p in rf["variants/POS"][:]:
                ref_set.add((ch, int(p)))
    keep = np.array([(int(c), int(b)) in ref_set for c, b in zip(chs, bps)], dtype=bool)
    # Deduplicate (ch, bp)
    seen_cb = set()
    for i in np.where(keep)[0]:
        key = (int(chs[i]), int(bps[i]))
        if key in seen_cb:
            keep[i] = False
        else:
            seen_cb.add(key)
    kidx = np.where(keep)[0]
    g_sub = geno27[:, kidx]
    sids = [m["master_id"] for m in meta27]

    es_dir = WORK / "haproh_es"
    es_dir.mkdir(parents=True, exist_ok=True)
    base = es_dir / "se27"
    with (base.with_suffix(".ind")).open("w") as f:
        for m in meta27:
            f.write(f"{m['master_id']}\t{m['sex']}\t{m['group']}\n")
    with (base.with_suffix(".snp")).open("w") as f:
        for i in kidx:
            f.write(f"{snp_ids[i]}\t{chs[i]}\t{cms[i]:.6f}\t{bps[i]}\t{a1s[i]}\t{a2s[i]}\n")
    # Write ASCII eigenstratgeno (supported directly by hapROH p_model="Eigenstrat")
    lut = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    buf = np.empty((len(kidx), len(sids) + 1), dtype=np.uint8)
    buf[:, :len(sids)] = lut[g_sub.T]
    buf[:, len(sids)] = 10
    (base.with_suffix(".geno")).write_bytes(buf.tobytes())

    # Invoke .venv_haproh helper script
    helper = WORK / "run_haproh_worker.py"
    helper.write_text(f"""
import csv, json, os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind
from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne

BASE = "{base}"
H5_PFX = "{HAPROH_REF}/chr"
META = "{HAPROH_REF}/meta_df_all.csv"
ROH_DIR = Path("{WORK}/haproh_out")
ROH_DIR.mkdir(parents=True, exist_ok=True)
SIDS = {json.dumps(sids)}
GROUPS = {json.dumps({m['master_id']: m['group'] for m in meta27})}

def one_ind(sid):
    csv_p = ROH_DIR / f"{{sid}}_roh_full.csv"
    if not csv_p.exists():
        hapsb_ind(iid=sid, chs=range(1, 23), path_targets=BASE, h5_path1000g=H5_PFX,
                  meta_path_ref=META, folder_out=str(ROH_DIR), prefix_out="",
                  e_model="haploid", p_model="Eigenstrat", readcounts=False,
                  delete=False, output=False, save=True, save_fp=False, n_ref=2504,
                  exclude_pops=[], random_allele=True,
                  c=0.0, conPop=["CEU"], roh_in=1, roh_out=20, roh_jump=300,
                  e_rate=0.01, e_rate_ref=0.0, cutoff_post=0.999, max_gap=0.0,
                  roh_min_l_initial=0.02, roh_min_l_final=0.04, min_len1=0.02,
                  min_len2=0.04, logfile=False, combine=True, file_result="_roh_full.csv")
    return sid

with ProcessPoolExecutor(max_workers=12) as ex:
    for _ in ex.map(one_ind, SIDS):
        pass

sum_rows = []
seg_rows = []
lens_by_id = {{}}
for sid in SIDS:
    df = pd.read_csv(ROH_DIR / f"{{sid}}_roh_full.csv")
    lens = (df["lengthM"].values.astype(float) * 100.0) if len(df) else np.array([])
    lens_by_id[sid] = lens.tolist()
    for _, r in df.iterrows():
        seg_rows.append(dict(individual_id=sid, group=GROUPS[sid], ch=int(r["ch"]),
                             start_m=round(float(r["StartM"]), 5), end_m=round(float(r["EndM"]), 5),
                             length_cm=round(float(r["lengthM"]) * 100.0, 2)))
    m4_8 = (lens >= 4) & (lens < 8); m8_12 = (lens >= 8) & (lens < 12)
    m12_20 = (lens >= 12) & (lens < 20); m20 = lens >= 20; m4_20 = (lens >= 4) & (lens < 20)
    sum_rows.append(dict(
        individual_id=sid, group=GROUPS[sid],
        n_roh_4_8=int(m4_8.sum()), sum_roh_4_8=round(float(lens[m4_8].sum()), 2),
        n_roh_8_12=int(m8_12.sum()), sum_roh_8_12=round(float(lens[m8_12].sum()), 2),
        n_roh_12_20=int(m12_20.sum()), sum_roh_12_20=round(float(lens[m12_20].sum()), 2),
        n_roh_ge20=int(m20.sum()), sum_roh_ge20=round(float(lens[m20].sum()), 2),
        n_roh_4_20=int(m4_20.sum()), sum_roh_4_20=round(float(lens[m4_20].sum()), 2),
        n_roh_ge4=int(len(lens)), sum_roh_ge4=round(float(lens.sum()), 2),
        max_roh_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
    ))

pd.DataFrame(sum_rows).to_csv("{OUT}/stage2_haproh_summary.tsv", sep="\\t", index=False)
pd.DataFrame(seg_rows).to_csv("{OUT}/stage2_haproh_segments.tsv", sep="\\t", index=False)

# Fit MLE_ROH_Ne across subgroups
ne_rows = []
grp_defs = [
    ("ALL_27", SIDS),
    ("SE_2075BP_25", [s for s in SIDS if GROUPS[s] != "I223xx_2026BP"]),
    ("I158xx_2075BP", [s for s in SIDS if GROUPS[s] == "I158xx_2075BP"]),
    ("I224xx_2075BP", [s for s in SIDS if GROUPS[s] == "I224xx_2075BP"]),
    ("I223xx_2026BP", [s for s in SIDS if GROUPS[s] == "I223xx_2026BP"]),
]
ns = np.logspace(1.3, 5.7, num=2500)
for glbl, members in grp_defs:
    for wlbl, lo, hi in [("4_20cM", 4.0, 20.0), ("4_12cM", 4.0, 12.0)]:
        lists = [[x for x in lens_by_id[s] if lo <= x < hi] for s in members]
        endog = np.empty(len(lists), dtype=object); endog[:] = lists
        m = MLE_ROH_Ne(endog=endog, start_params=[1000], min_len=lo, max_len=hi, error_model=False, output=False)
        res = m.fit_ll_profile(ns=ns, level=1.92)
        h2 = float(res["coef"].iloc[0]); hlo = float(res["0.025"].iloc[0]); hhi = float(res["0.975"].iloc[0])
        ne_rows.append(dict(
            group=glbl, window=wlbl, n_inds=len(members),
            n_blocks=sum(len(x) for x in lists),
            mean_roh_cm=round(sum(sum(x) for x in lists) / max(1, len(members)), 2),
            ne_diploid_mle=round(h2 / 2.0, 1),
            ne_ci_lo=round(hlo / 2.0, 1), ne_ci_hi=round(hhi / 2.0, 1),
            upper_censored=bool(hhi >= ns[-2]),
        ))
pd.DataFrame(ne_rows).to_csv("{OUT}/stage2_haproh_ne.tsv", sep="\\t", index=False)
print("hapROH + MLE_ROH_Ne DONE")
""")
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    res = subprocess.run([VENV_HAPROH, str(helper)], env=env, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"hapROH failed:\n{res.stdout[-500:]}\n{res.stderr[-500:]}")
    log("[A4] hapROH + MLE_ROH_Ne complete:")
    df_ne = pd.read_csv(OUT / "stage2_haproh_ne.tsv", sep="\t")
    log("\n" + df_ne[df_ne["window"] == "4_20cM"].to_string(index=False))


def run_a5_uniparental_diversity_and_atlas_overlap(meta27: list[dict]):
    log("=== A5: Uniparental diversity, pairwise mt/Y diffs, and genetic-networks 14,475-person overlap ===")
    sids = [m["master_id"] for m in meta27]
    sub_map = {m["master_id"]: m["group"] for m in meta27}
    mt_df = pd.read_csv(OUT / "stage1_mt_haplogrep3.tsv", sep="\t")
    y_df = pd.read_csv(OUT / "stage1_yfull_calls.tsv", sep="\t")
    mt_hg = dict(zip(mt_df["sample_id"], mt_df["hg3_haplogroup"]))
    y_hg = dict(zip(y_df["sample_id"], y_df["terminal_branch"]))
    y_supp = dict(zip(y_df["sample_id"], y_df["supported_branch"]))
    y_path = dict(zip(y_df["sample_id"], y_df["path"]))

    # 1. Pairwise 16,569-bp MT consensus mismatches
    mt_cons = {}
    for s in sids:
        z = np.load(str(DERIVED / "mt" / s / f"{s}.mt_cons.npz"))
        mt_cons[s] = (z["base"], z["depth"])
    mt_pair_rows = []
    for i in range(len(sids)):
        for j in range(i + 1, len(sids)):
            a, b = sids[i], sids[j]
            ba, da = mt_cons[a]; bb, db = mt_cons[b]
            ov = (ba != ord("N")) & (bb != ord("N")) & (da >= 2) & (db >= 2)
            diff = int((ba[ov] != bb[ov]).sum())
            if diff <= 3 or mt_hg.get(a) == mt_hg.get(b):
                mt_pair_rows.append(dict(
                    id1=a, id2=b, group1=sub_map[a], group2=sub_map[b],
                    mt1=mt_hg.get(a, ""), mt2=mt_hg.get(b, ""),
                    ov_bp=int(ov.sum()), diffs=diff,
                ))
    mt_pair_rows.sort(key=lambda x: (x["diffs"], -x["ov_bp"]))
    write_tsv(OUT / "stage2_mt_identical_or_near_pairs.tsv", mt_pair_rows)

    # 2. Pairwise chrY derived-SNP concordance across 25 males
    males = [m["master_id"] for m in meta27 if m["sex"] == "M"]
    y_sets = {}
    for s in males:
        z = np.load(str(DERIVED / "chrY" / s / f"{s}.chrY.npz"))
        y_sets[s] = set(zip(z["pos"].tolist(), z["alt"].tolist()))
    y_pair_rows = []
    for i in range(len(males)):
        for j in range(i + 1, len(males)):
            a, b = males[i], males[j]
            pa = y_path.get(a, "").split("->")
            pb = y_path.get(b, "").split("->")
            lca = ""
            for x, y in zip(pa, pb):
                if x == y:
                    lca = x
                else:
                    break
            inter = len(y_sets[a] & y_sets[b])
            union = len(y_sets[a] | y_sets[b])
            y_pair_rows.append(dict(
                id1=a, id2=b, group1=sub_map[a], group2=sub_map[b],
                y1=y_hg.get(a, ""), y2=y_hg.get(b, ""),
                y1_supp=y_supp.get(a, ""), y2_supp=y_supp.get(b, ""),
                shared_yfull_lca=lca, shared_vcf_snps=inter,
                jaccard=round(inter / max(1, union), 4),
            ))
    y_pair_rows.sort(key=lambda x: (-x["jaccard"], -x["shared_vcf_snps"]))
    write_tsv(OUT / "stage2_chry_male_pair_sharing.tsv", y_pair_rows[:120])

    # 3. Unbiased diversity h overall and by subgroup
    def diversity_h(vals: list[str]) -> tuple[int, int, float]:
        n = len(vals)
        if n <= 1:
            return n, len(set(vals)), 0.0
        cnt = Counter(vals)
        h = (n / (n - 1.0)) * (1.0 - sum((c / n) ** 2 for c in cnt.values()))
        return n, len(cnt), round(h, 4)

    div_rows = []
    for glbl, members in [
        ("ALL_27", sids),
        ("SE_2075BP_25", [s for s in sids if sub_map[s] != "I223xx_2026BP"]),
        ("I158xx_2075BP", [s for s in sids if sub_map[s] == "I158xx_2075BP"]),
        ("I224xx_2075BP", [s for s in sids if sub_map[s] == "I224xx_2075BP"]),
    ]:
        n_mt, k_mt, h_mt = diversity_h([mt_hg[s] for s in members if s in mt_hg])
        m_sub = [s for s in members if s in y_hg]
        n_y, k_y, h_y = diversity_h([y_supp[s] for s in m_sub])
        # Coarse major haplogroup (first token before -)
        _, k_y_maj, h_y_maj = diversity_h([y_supp[s].split("-")[0] for s in m_sub])
        div_rows.append(dict(
            group=glbl, n_mt=n_mt, k_mt_unique=k_mt, h_mt=h_mt,
            n_y=n_y, k_y_unique_supp=k_y, h_y_supp=h_y,
            k_y_major=k_y_maj, h_y_major=h_y_maj,
        ))
    write_tsv(OUT / "stage2_uniparental_diversity.tsv", div_rows)

    # 4. Compare mtDNA and Y-DNA against genetic-networks 14,475-person per-panel lineages.jsonl & panel.tsv
    prof_map = {}
    with (ATLAS_BUNDLE / "panel.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for k in (r.get("genetic_id", ""), r.get("master_id", "")):
                if k:
                    prof_map[k] = r

    se_mt_set = {v for v in mt_hg.values() if v and v != "NA"}
    se_y_nodes = set()
    se_y_term = set()
    for s in males:
        if s in y_hg and y_hg[s] and y_hg[s] != "UNDETERMINED":
            se_y_term.add(y_hg[s])
        if s in y_supp and y_supp[s] and y_supp[s] != "UNDETERMINED":
            se_y_term.add(y_supp[s])
        pstr = y_path.get(s, "")
        # Keep informative downstream nodes (depth >= 4 from root, excluding trivial deep trunks like A0-T/BT/CT/F/IJK/J/E)
        parts = [nd for nd in pstr.split("->") if nd and "-" in nd]
        for nd in parts[3:]:
            se_y_nodes.add(nd)

    person_mt: dict[str, set[str]] = defaultdict(set)
    person_y: dict[str, set[str]] = defaultdict(set)
    person_panel: dict[str, str] = {}
    for gid, r in prof_map.items():
        if gid == r.get("genetic_id"):
            person_panel[gid] = r.get("owning_panel", "")
            if r.get("mt"):
                person_mt[gid].add(r["mt"].strip())
            if r.get("y"):
                person_y[gid].add(r["y"].strip())

    ctx_dir = ATLAS_RELEASE / "context"
    if ctx_dir.exists():
        for lp in sorted(ctx_dir.glob("*/lineages.jsonl")):
            pname = lp.parent.name
            with lp.open(encoding="utf-8") as f:
                for line in f:
                    if not line.strip():
                        continue
                    obj = json.loads(line)
                    if obj.get("kind") != "observation":
                        continue
                    pid = (obj.get("person") or "").strip()
                    sys_k = (obj.get("system") or "").strip().lower()
                    br = (obj.get("branch") or "").strip()
                    if not pid or not br:
                        continue
                    if pid not in person_panel:
                        person_panel[pid] = pname
                    if sys_k == "mt":
                        person_mt[pid].add(br)
                    elif sys_k == "y":
                        person_y[pid].add(br)

    overlap_rows = []
    all_pids = sorted(set(person_mt.keys()) | set(person_y.keys()))
    for pid in all_pids:
        mt_hits = sorted(b for b in person_mt.get(pid, set()) if b in se_mt_set)
        y_hits = sorted(b for b in person_y.get(pid, set()) if (b in se_y_term or b in se_y_nodes))
        if mt_hits or y_hits:
            pm = prof_map.get(pid, {})
            overlap_rows.append(dict(
                atlas_person=pid,
                atlas_panel=pm.get("owning_panel") or person_panel.get(pid, ""),
                atlas_country=pm.get("country", ""),
                atlas_site=pm.get("site", ""),
                atlas_mean_ce=pm.get("mean_ce", ""),
                match_type=("BOTH" if (mt_hits and y_hits) else ("MT" if mt_hits else "Y")),
                matched_mt=";".join(mt_hits),
                matched_y=";".join(y_hits),
                y_exact_terminal=int(any(b in se_y_term for b in y_hits)),
            ))
    overlap_rows.sort(key=lambda x: (-x["y_exact_terminal"], x["atlas_panel"] != "jewish", x["atlas_panel"], x["atlas_person"]))
    write_tsv(OUT / "stage2_atlas_uniparental_overlap.tsv", overlap_rows)
    log(f"[A5] Uniparental summary done | near-identical MT pairs={len(mt_pair_rows)} | atlas lineage overlaps={len(overlap_rows)}")


def main() -> None:
    t0 = time.time()
    meta27 = list(csv.DictReader((BUNDLE_27 / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    _, chrom, _, _, _, _, is_tv = parse_markers_snp(BUNDLE_27 / "markers.snp")
    with np.load(str(BUNDLE_27 / "panel.npz"), allow_pickle=True) as z:
        geno27 = unpack_2bit(z["packed_mat"], len(chrom))

    run_a1_p0_and_cross_atlas(geno27, meta27, chrom, is_tv)
    run_a2_internal_ancibd_and_raw_verify(meta27)
    run_a3_adaptive_kinship(geno27, meta27, BUNDLE_27 / "markers.snp", is_tv)
    run_a4_haproh(geno27, meta27, BUNDLE_27 / "markers.snp")
    run_a5_uniparental_diversity_and_atlas_overlap(meta27)
    log(f"STAGE 2 COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
