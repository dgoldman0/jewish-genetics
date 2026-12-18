#!/usr/bin/env python3
"""
Stage 3 of Medieval Tsarfat Study 01 (runs on geekom):
  3A. Chromosome-by-chromosome (chr1-22) 272-Ashkenazi IBD landscape & 5-cM window hotspots
      using exact 2-state diploid Cotterman HMM on ancibd_h5/ch1..22.h5 (32 imputed medieval
      genomes) x 272 public Gladstein-Hammer Ashkenazi controls (134,042 LD SNPs, strictly
      public gh_geno only).
  3B. Non-PAR chrX vs. autosome diversity & drift audit (te32.chrX.bcf + ancibd_h5/ch1..22.h5):
      block-jackknife Hudson F_ST_X, F_ST_A, Keinan/Ramachandran Q = ln(1-F_X)/ln(1-F_A),
      unbiased expected heterozygosity H_X/H_A (all SNPs + transversions), accounting for
      male hemizygosity vs. female diploidy.
  3C. Unified medieval Tsarfat hapROH MLE_ROH_Ne (including ROQ1 alongside ROQ4, ROQ5, ROQ7,
      I14852, and non-consanguineous Norwich_1190) using official hapROH MLE_ROH_Ne via
      .venv_haproh on Study 2 verified ROH segments.
  3D. Complete 4-sphere uniparental (mtDNA & chrY) repertoire, Shannon/Simpson diversity,
      and exact Fisher enrichment tests (canonical Ashkenazi mtDNA K1a1b1a and Big-4 founders).
  3E. Provenance SHA-256 manifest (outputs/inputs.tsv) citing strictly public inputs.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, pearsonr, spearmanr

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

MAMBA_BIN = HOME / "jewish-genetics/tools/mamba_bio/bin"
BCFTOOLS = str(MAMBA_BIN / "bcftools")
HAPROH_PY = str(HOME / "jewish-genetics/.venv_haproh/bin/python")

SHARED = HOME / "jewish-genetics/shared_public"
AADR_CACHE = SHARED / "aadr_cache"
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"
TIER2_NPZ = AADR_CACHE / "tier2_matched.npz"
AADR_SNP = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

S2_OUT = HOME / "jewish-genetics/tarrega_erfurt_kinship/02_hap_roh_bottleneck/outputs"
S3_WORK = HOME / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work"
H5_32_DIR = S3_WORK / "ancibd_h5"
LIG_DIR = S3_WORK / "glimpse2/ligated"
CHRX_BCF = LIG_DIR / "te32.chrX.bcf"

TSARFAT_5 = ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"]
TSARFAT_4_ROQ = ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]
TSARFAT_4_I14852 = ["ROQ1", "ROQ4", "ROQ5", "I14852.AG.TW"]
SEPHARAD_TAR = ["ROQ2", "ROQ3", "ROQ13"]
ASHKENAZ_ME = [
    "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG",
    "I13867.AG", "I13870.AG", "I14736.AG", "I14737.AG",
    "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG",
]
KNAAN_EU = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG",
    "I14738.AG", "I14740.AG", "I14847.AG", "I14850.AG",
    "I14853.AG", "I14897.AG.TW", "I14904.AG",
]
KNAAN_EU_HAPROH = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG",
    "I14738.SG", "I14740.SG", "I14847.SG", "I14850.AG",
    "I14853.AG", "I14897.AG.TW", "I14904.AG",
]

# Verified molecular sex (from AADR v66.p1 + Pallares-Vina 2026)
SEX_MAP = {
    "ROQ1": "M", "ROQ4": "M", "ROQ5": "F", "ROQ7": "M", "I14852.AG.TW": "F", "I14852.AG": "F",
    "ROQ2": "M", "ROQ3": "F", "ROQ13": "F",
    "I13861.AG": "F", "I13863.AG.TW": "F", "I13864.AG": "M", "I13865.AG": "M",
    "I13867.AG": "F", "I13870.AG": "M", "I14736.AG": "F", "I14737.AG": "F",
    "I14739.AG": "F", "I14741.AG.TW": "F", "I14851.AG": "F", "I14903.AG": "F",
    "I13862.AG": "M", "I13866.AG": "M", "I13868.AG": "M", "I13869.AG": "F",
    "I14738.AG": "F", "I14740.AG": "F", "I14847.AG": "M", "I14850.AG": "F",
    "I14853.AG": "M", "I14897.AG.TW": "F", "I14904.AG": "M",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ==============================================================================
# PART 3A: Exact 2-State Diploid Cotterman HMM on chr1-22 x 272 AJ controls
# ==============================================================================
def diploid_ibd01_ll(g1: np.ndarray, g2: np.ndarray, f: np.ndarray, eps: float = 0.008):
    p = np.clip(f, 0.01, 0.99)
    q = 1.0 - p
    valid = (g1 < 3) & (g2 < 3)
    idx = np.where(valid, g1 * 3 + g2, 0)
    pg = np.stack([q * q, 2.0 * p * q, p * p], axis=1)
    p0 = (pg[:, :, None] * pg[:, None, :]).reshape(-1, 9)
    p1 = np.empty_like(p0)
    p1[:, 0] = q * q * q
    p1[:, 1] = p * q * q
    p1[:, 2] = 0.0
    p1[:, 3] = p * q * q
    p1[:, 4] = p * q
    p1[:, 5] = p * p * q
    p1[:, 6] = 0.0
    p1[:, 7] = p * p * q
    p1[:, 8] = p * p * p
    p1_err = (1.0 - eps) * p1 + eps * p0
    rows = np.arange(len(g1))
    l0 = np.where(valid, np.log(np.maximum(p0[rows, idx], 1e-12)), 0.0)
    l1 = np.where(valid, np.log(np.maximum(p1_err[rows, idx], 1e-12)), 0.0)
    return l0, l1


def fb_2state_tracts(l0, l1, cm, pos, r_in=0.004, r_out=0.08, pi1=0.015, min_cm=6.0):
    n = len(l0)
    if n < 20:
        return []
    d_cm = np.maximum(1e-5, np.diff(cm))
    t01 = np.clip(1.0 - np.exp(-r_in * d_cm), 1e-12, 0.49)
    t10 = np.clip(1.0 - np.exp(-r_out * d_cm), 1e-12, 0.49)
    lt00 = np.log(1.0 - t01)
    lt01 = np.log(t01)
    lt10 = np.log(t10)
    lt11 = np.log(1.0 - t10)

    a0 = np.empty(n, dtype=np.float64)
    a1 = np.empty(n, dtype=np.float64)
    a0[0] = np.log(1.0 - pi1) + l0[0]
    a1[0] = np.log(pi1) + l1[0]
    for i in range(1, n):
        x0, x1 = a0[i - 1] + lt00[i - 1], a1[i - 1] + lt10[i - 1]
        m = x0 if x0 > x1 else x1
        a0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m)) + l0[i]
        y0, y1 = a0[i - 1] + lt01[i - 1], a1[i - 1] + lt11[i - 1]
        m2 = y0 if y0 > y1 else y1
        a1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2)) + l1[i]
        sc = a0[i] if a0[i] > a1[i] else a1[i]
        a0[i] -= sc
        a1[i] -= sc

    b0 = np.zeros(n, dtype=np.float64)
    b1 = np.zeros(n, dtype=np.float64)
    for i in range(n - 2, -1, -1):
        v0 = l0[i + 1] + b0[i + 1]
        v1 = l1[i + 1] + b1[i + 1]
        x0, x1 = lt00[i] + v0, lt01[i] + v1
        m = x0 if x0 > x1 else x1
        b0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m))
        y0, y1 = lt10[i] + v0, lt11[i] + v1
        m2 = y0 if y0 > y1 else y1
        b1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2))
        sc = b0[i] if b0[i] > b1[i] else b1[i]
        b0[i] -= sc
        b1[i] -= sc

    p0_log = a0 + b0
    p1_log = a1 + b1
    mx = np.maximum(p0_log, p1_log)
    p1 = np.exp(p1_log - mx) / (np.exp(p0_log - mx) + np.exp(p1_log - mx))

    above = p1 >= 0.80
    tracts = []
    i = 0
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            L = float(cm[j] - cm[i])
            if L >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), L))
            i = j + 1
        else:
            i += 1
    return tracts


_G_GH = None
_G_AF = None
_G_CHR_SLICES = None


def _init_ibd_worker(gh_ld, af_ld, chr_slices):
    global _G_GH, _G_AF, _G_CHR_SLICES
    _G_GH = gh_ld
    _G_AF = af_ld
    _G_CHR_SLICES = chr_slices


def _score_one_medieval(args):
    sid, g_med = args
    segs = []
    n_aj = _G_GH.shape[0]
    for ch, (sl, cm_c, bp_c) in _G_CHR_SLICES.items():
        g1 = g_med[sl]
        if (g1 < 3).sum() < 50:
            continue
        af_c = _G_AF[sl]
        gh_c = _G_GH[:, sl]
        for j in range(n_aj):
            l0, l1 = diploid_ibd01_ll(g1, gh_c[j], af_c, eps=0.008)
            trs = fb_2state_tracts(l0, l1, cm_c, bp_c, r_in=0.004, r_out=0.08, pi1=0.015, min_cm=6.0)
            for s_cm, e_cm, s_bp, e_bp, L in trs:
                segs.append((sid, j, ch, round(s_cm, 2), round(e_cm, 2), s_bp, e_bp, round(L, 2)))
    return sid, segs


def run_part3a_chr_ibd_landscape():
    import h5py

    print("\n=== PART 3A: Chromosome-by-Chromosome 272-AJ IBD Landscape ===", flush=True)
    t0 = time.time()
    # Load strictly public arrays from tier2_matched.npz & tier1_full.npz
    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        t1_idx = t2["t1_idx"].astype(np.int64)
        ch2 = t2["chrom"].astype(int)
        bp2 = t2["bp37"].astype(int)
        cm2 = t2["cm"].astype(np.float64)
        ld_mask = t2["ld_mask"].astype(bool)
        gh_geno = t2["gh_geno"].astype(np.uint8)  # strictly public 272 AJ controls

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        ix1 = t1["ix"].astype(np.int64)

    snp_df = pd.read_csv(AADR_SNP, sep=r"\s+", header=None, usecols=[4, 5], names=["a1", "a2"])
    a1_t1 = snp_df["a1"].to_numpy()[ix1]
    a2_t1 = snp_df["a2"].to_numpy()[ix1]

    ld_idx = np.where(ld_mask)[0]
    n_ld = len(ld_idx)
    gh_ld = np.ascontiguousarray(gh_geno[:, ld_idx])
    ch_ld = ch2[ld_idx]
    bp_ld = bp2[ld_idx]
    cm_ld = cm2[ld_idx]
    a1_ld = a1_t1[t1_idx[ld_idx]]
    a2_ld = a2_t1[t1_idx[ld_idx]]

    v_gh = gh_ld < 3
    p_aj_emp = np.where(v_gh, gh_ld * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_gh.sum(axis=0))

    with h5py.File(str(H5_32_DIR / "ch22.h5"), "r") as f22:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f22["samples"][:]]
    ns = len(samples)
    med_geno_ld = np.full((ns, n_ld), 3, dtype=np.uint8)

    matched_tot = 0
    for ch in range(1, 23):
        m_c = np.where(ch_ld == ch)[0]
        bp_map = {int(bp_ld[k]): k for k in m_c}
        with h5py.File(str(H5_32_DIR / f"ch{ch}.h5"), "r") as hf:
            h_pos = hf["variants/POS"][:]
            h_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/REF"][:]])
            h_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/ALT"][:]])
            h_gp = hf["calldata/GP"][:]
        for vi, p_bp in enumerate(h_pos):
            k = bp_map.get(int(p_bp))
            if k is None:
                continue
            r_b, al_b = h_ref[vi], h_alt[vi]
            a1, a2 = a1_ld[k], a2_ld[k]
            gp_v = h_gp[vi]
            mg = gp_v.max(axis=1)
            gt_alt = gp_v.argmax(axis=1).astype(np.uint8)
            if r_b == a1 and al_b == a2:
                g_al = 2 - gt_alt
            elif r_b == a2 and al_b == a1:
                g_al = gt_alt
            else:
                continue
            med_geno_ld[:, k] = np.where(mg >= 0.90, g_al, 3).astype(np.uint8)
            matched_tot += 1

    # Hard allele-orientation gate
    erf_mask = np.array([s.startswith("I1") for s in samples])
    sub_erf = med_geno_ld[erf_mask]
    v_erf = sub_erf < 3
    p_erf = np.where(v_erf, sub_erf * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_erf.sum(axis=0))
    ok = (v_erf.sum(axis=0) >= 15) & np.isfinite(p_aj_emp)
    r_al = float(np.corrcoef(p_erf[ok], p_aj_emp[ok])[0, 1])
    print(f"  Aligned {matched_tot:,}/{n_ld:,} LD SNPs across {ns} genomes (Erfurt vs 272-AJ r={r_al:.6f})", flush=True)
    assert r_al > 0.96, f"Allele alignment gate failed: r={r_al}"

    chr_slices = {}
    chr_len_morgans = {}
    for ch in range(1, 23):
        sl = np.where(ch_ld == ch)[0]
        chr_slices[ch] = (sl, cm_ld[sl], bp_ld[sl])
        chr_len_morgans[ch] = float(cm_ld[sl].max() - cm_ld[sl].min()) / 100.0

    # Score all 31 primary genomes (skipping I14852.AG duplicate)
    jobs = [(samples[i], med_geno_ld[i]) for i in range(ns) if samples[i] != "I14852.AG"]
    all_segs = []
    with ProcessPoolExecutor(max_workers=12, initializer=_init_ibd_worker, initargs=(gh_ld, p_aj_emp, chr_slices)) as ex:
        for sid, segs in ex.map(_score_one_medieval, jobs):
            all_segs.extend(segs)

    df_seg = pd.DataFrame(all_segs, columns=["sample_id", "aj_idx", "ch", "start_cm", "end_cm", "start_bp", "end_bp", "length_cm"])
    df_seg.to_csv(WORK / "te31_aj272_segments.tsv", sep="\t", index=False)
    print(f"  Called {len(df_seg):,} diploid IBD segments (>=6 cM) in {time.time()-t0:.1f}s.", flush=True)

    groups = {
        "Tsarfat_5": TSARFAT_5,
        "Tsarfat_4_ROQ": TSARFAT_4_ROQ,
        "Tsarfat_4_I14852": TSARFAT_4_I14852,
        "Ashkenaz_ErfME": ASHKENAZ_ME,
        "Knaan_ErfEU": KNAAN_EU,
        "Sepharad_TarIbe": SEPHARAD_TAR,
        "ROQ7_only": ["ROQ7"],
        "I14852_only": ["I14852.AG.TW"],
    }

    rows = []
    for ch in range(1, 23):
        Lm = chr_len_morgans[ch]
        sub_c = df_seg[df_seg["ch"] == ch]
        for gname, members in groups.items():
            sg = sub_c[sub_c["sample_id"].isin(members)]
            sg8 = sg[sg["length_cm"] >= 8.0]
            denom_ind = len(members) * 272.0
            cm_per_aj_6 = float(sg["length_cm"].sum()) / denom_ind
            cm_per_aj_8 = float(sg8["length_cm"].sum()) / denom_ind
            rows.append({
                "ch": ch,
                "chr_len_morgans": round(Lm, 4),
                "group": gname,
                "n_inds": len(members),
                "n_seg_ge6": int(len(sg)),
                "n_seg_ge8": int(len(sg8)),
                "cm_per_aj_ge6": round(cm_per_aj_6, 5),
                "cm_per_aj_ge8": round(cm_per_aj_8, 5),
                "cm_per_aj_per_morgan_ge6": round(cm_per_aj_6 / Lm, 5),
                "cm_per_aj_per_morgan_ge8": round(cm_per_aj_8 / Lm, 5),
            })
    df_chr = pd.DataFrame(rows)
    df_chr.to_csv(OUT / "chr_ibd_landscape.tsv", sep="\t", index=False)

    # Cross-chromosome correlation matrix across the 22 autosomes
    piv6 = df_chr.pivot(index="ch", columns="group", values="cm_per_aj_per_morgan_ge6")
    piv8 = df_chr.pivot(index="ch", columns="group", values="cm_per_aj_per_morgan_ge8")
    corr_pairs = [
        ("Tsarfat_5", "Ashkenaz_ErfME"),
        ("Tsarfat_4_ROQ", "Ashkenaz_ErfME"),
        ("Tsarfat_4_I14852", "Ashkenaz_ErfME"),
        ("Tsarfat_5", "Knaan_ErfEU"),
        ("Tsarfat_4_ROQ", "Knaan_ErfEU"),
        ("Tsarfat_5", "Sepharad_TarIbe"),
        ("Tsarfat_4_ROQ", "Sepharad_TarIbe"),
        ("Ashkenaz_ErfME", "Knaan_ErfEU"),
        ("Ashkenaz_ErfME", "Sepharad_TarIbe"),
        ("Knaan_ErfEU", "Sepharad_TarIbe"),
        ("ROQ7_only", "I14852_only"),
        ("ROQ7_only", "Ashkenaz_ErfME"),
        ("I14852_only", "Ashkenaz_ErfME"),
    ]
    corr_rows = []
    for thr, piv in [("ge6", piv6), ("ge8", piv8)]:
        for g1, g2 in corr_pairs:
            pr, pp = pearsonr(piv[g1], piv[g2])
            sr, sp = spearmanr(piv[g1], piv[g2])
            corr_rows.append({
                "threshold": thr,
                "group1": g1,
                "group2": g2,
                "pearson_r": round(float(pr), 4),
                "pearson_p": float(f"{pp:.4g}"),
                "spearman_rho": round(float(sr), 4),
                "spearman_p": float(f"{sp:.4g}"),
            })
    df_corr = pd.DataFrame(corr_rows)
    df_corr.to_csv(OUT / "chr_ibd_correlations.tsv", sep="\t", index=False)
    print("  Top cross-chromosome IBD correlations (cM/AJ/Morgan, >=6 cM):")
    print(df_corr[df_corr["threshold"] == "ge6"].head(10).to_string(index=False))

    # 5-cM sliding-window locus hotspot scan (ge8 cM segments)
    win_rows = []
    df_seg8 = df_seg[df_seg["length_cm"] >= 8.0]
    for ch in range(1, 23):
        max_cm = chr_len_morgans[ch] * 100.0
        sub_c = df_seg8[df_seg8["ch"] == ch]
        for w0 in np.arange(0.0, max_cm, 5.0):
            w1 = w0 + 5.0
            # Segment overlaps [w0, w1]
            ov = sub_c[(sub_c["end_cm"] >= w0) & (sub_c["start_cm"] <= w1)]
            if len(ov) == 0:
                continue
            r_out = {"ch": ch, "win_start_cm": round(float(w0), 1), "win_end_cm": round(float(w1), 1)}
            for gname in ["Tsarfat_5", "Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Knaan_ErfEU", "Sepharad_TarIbe"]:
                mems = groups[gname]
                ov_g = ov[ov["sample_id"].isin(mems)]
                # Fraction of (medieval_ind x 272_AJ) pairs carrying IBD >=8 cM over this window
                rate = len(ov_g) / (len(mems) * 272.0)
                r_out[f"rate_{gname}"] = round(rate, 5)
            # Representative bp midpoint from chr_slices
            sl, cm_c, bp_c = chr_slices[ch]
            idx_m = int(np.argmin(np.abs(cm_c - (w0 + 2.5))))
            r_out["mid_bp"] = int(bp_c[idx_m])
            win_rows.append(r_out)
    df_win = pd.DataFrame(win_rows).sort_values("rate_Tsarfat_5", ascending=False)
    df_win.to_csv(OUT / "ibd_window_hotspots.tsv", sep="\t", index=False)
    print("  Top 8 5-cM Ashkenazi-IBD windows in Tsarfat_5 (>=8 cM):")
    print(df_win.head(8).to_string(index=False))


# ==============================================================================
# PART 3B: Non-PAR chrX vs. Autosome Diversity & Drift Audit (X/A)
# ==============================================================================
def _hudson_fst_from_counts(c1, n1, c2, n2, blocks, min_n=3):
    ok = (n1 >= min_n) & (n2 >= min_n)
    p1 = c1[ok] / n1[ok]
    p2 = c2[ok] / n2[ok]
    n1k, n2k = n1[ok], n2[ok]
    num = (p1 - p2) ** 2 - (p1 * (1.0 - p1)) / (n1k - 1.0) - (p2 * (1.0 - p2)) / (n2k - 1.0)
    den = p1 * (1.0 - p2) + p2 * (1.0 - p1)
    bl = blocks[ok]
    uniq_b, inv = np.unique(bl, return_inverse=True)
    b_num = np.bincount(inv, weights=num)
    b_den = np.bincount(inv, weights=den)
    b_cnt = np.bincount(inv).astype(np.float64)
    t_num, t_den, t_cnt = b_num.sum(), b_den.sum(), b_cnt.sum()
    est = float(t_num / t_den)
    g = len(uniq_b)
    loo = (t_num - b_num) / (t_den - b_den)
    h_j = t_cnt / b_cnt
    pseudo = h_j * est - (h_j - 1.0) * loo
    mean_p = g * est - np.sum((1.0 - b_cnt / t_cnt) * loo)
    var = np.sum(((pseudo - mean_p) ** 2) / (h_j - 1.0)) / g
    se = float(np.sqrt(max(var, 1e-20)))
    return est, se, int(ok.sum()), g


def _unbiased_het(c, n, blocks, min_n=3):
    ok = n >= min_n
    p = c[ok] / n[ok]
    nk = n[ok]
    h = (nk / (nk - 1.0)) * 2.0 * p * (1.0 - p)
    bl = blocks[ok]
    uniq_b, inv = np.unique(bl, return_inverse=True)
    b_sum = np.bincount(inv, weights=h)
    b_cnt = np.bincount(inv).astype(np.float64)
    t_sum, t_cnt = b_sum.sum(), b_cnt.sum()
    est = float(t_sum / t_cnt)
    g = len(uniq_b)
    loo = (t_sum - b_sum) / (t_cnt - b_cnt)
    h_j = t_cnt / b_cnt
    pseudo = h_j * est - (h_j - 1.0) * loo
    mean_p = g * est - np.sum((1.0 - b_cnt / t_cnt) * loo)
    var = np.sum(((pseudo - mean_p) ** 2) / (h_j - 1.0)) / g
    se = float(np.sqrt(max(var, 1e-20)))
    return est, se, int(ok.sum())


def _load_aut_bcf_chr(args):
    ch, bcf_path, stride = args
    tv_pairs = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
    cmd = [
        BCFTOOLS, "query",
        "-i", 'TYPE="snp" && N_ALT=1 && INFO/INFO>=0.70 && INFO/RAF>=0.05 && INFO/RAF<=0.95',
        "-f", "%POS\t%REF\t%ALT\t%INFO/RAF\t[%GP\t]\n",
        str(bcf_path),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    alt_rows, nal_rows, tv_list, blk_list, raf_list = [], [], [], [], []
    k = 0
    for line in proc.stdout:
        k += 1
        if stride > 1 and (k % stride) != 1:
            continue
        parts = line.rstrip("\t\n").split("\t")
        ref, alt = parts[1], parts[2]
        if len(ref) != 1 or len(alt) != 1:
            continue
        raf = float(parts[3])
        gps_fields = parts[4:]
        ns = len(gps_fields)
        ac = np.zeros(ns, dtype=np.int8)
        na = np.zeros(ns, dtype=np.int8)
        for i, gp_s in enumerate(gps_fields):
            vals = gp_s.split(",")
            if len(vals) != 3:
                continue
            g0, g1, g2 = float(vals[0]), float(vals[1]), float(vals[2])
            if g0 >= 0.90:
                ac[i] = 0; na[i] = 2
            elif g1 >= 0.90:
                ac[i] = 1; na[i] = 2
            elif g2 >= 0.90:
                ac[i] = 2; na[i] = 2
        if na.sum() >= 30:
            alt_rows.append(ac)
            nal_rows.append(na)
            tv_list.append((ref, alt) in tv_pairs)
            blk_list.append(int(parts[0]) // 5_000_000 + ch * 100)
            raf_list.append(raf)
    proc.wait()
    return (
        np.vstack(alt_rows).astype(np.float64),
        np.vstack(nal_rows).astype(np.float64),
        np.array(tv_list, dtype=bool),
        np.array(blk_list, dtype=np.int64),
        np.array(raf_list, dtype=np.float64),
    )


def run_part3b_chrx_vs_autosome():
    print("\n=== PART 3B: Non-PAR chrX vs. Autosome Diversity & Drift Audit (1000G RAF-Matched) ===", flush=True)
    t0 = time.time()
    # 1. Read te32.chrX.bcf samples & high-confidence non-PAR SNPs (INFO >= 0.70, 1000G RAF in [0.05, 0.95])
    s_out = subprocess.check_output([BCFTOOLS, "query", "-l", str(CHRX_BCF)], text=True)
    x_samples = [s.strip() for s in s_out.splitlines() if s.strip()]
    ns_x = len(x_samples)
    x_idx_map = {s: i for i, s in enumerate(x_samples)}

    cmd = [
        BCFTOOLS, "query",
        "-i", 'TYPE="snp" && N_ALT=1 && INFO/INFO>=0.70 && INFO/RAF>=0.05 && INFO/RAF<=0.95',
        "-r", "X:2699520-154931044",
        "-f", "%POS\t%REF\t%ALT\t%INFO/RAF\t[%GT:%GP\t]\n",
        str(CHRX_BCF),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    x_pos_list, x_tv_list, x_raf_list = [], [], []
    alt_rows, nal_rows = [], []
    is_male = np.array([SEX_MAP[s] == "M" for s in x_samples], dtype=bool)
    tv_pairs = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}

    for line in proc.stdout:
        parts = line.rstrip("\t\n").split("\t")
        pos = int(parts[0])
        ref, alt = parts[1], parts[2]
        if len(ref) != 1 or len(alt) != 1:
            continue
        raf = float(parts[3])
        fields = parts[4:]
        if len(fields) != ns_x:
            continue
        ac = np.zeros(ns_x, dtype=np.int8)
        na = np.zeros(ns_x, dtype=np.int8)
        for i, fld in enumerate(fields):
            gt_s, gp_s = fld.split(":")
            gps = [float(x) for x in gp_s.split(",")]
            if max(gps) < 0.90:
                continue
            if is_male[i]:
                if len(gps) == 2:
                    ac[i] = 1 if gps[1] >= 0.90 else 0
                    na[i] = 1
                else:
                    if gps[0] >= 0.90:
                        ac[i] = 0; na[i] = 1
                    elif gps[2] >= 0.90:
                        ac[i] = 1; na[i] = 1
            else:
                if len(gps) == 3:
                    ac[i] = int(np.argmax(gps))
                    na[i] = 2
        if na.sum() >= 20:
            x_pos_list.append(pos)
            x_tv_list.append((ref, alt) in tv_pairs)
            x_raf_list.append(raf)
            alt_rows.append(ac)
            nal_rows.append(na)
    proc.wait()

    x_pos = np.array(x_pos_list, dtype=np.int64)
    x_tv = np.array(x_tv_list, dtype=bool)
    x_raf = np.array(x_raf_list, dtype=np.float64)
    x_alt = np.vstack(alt_rows).astype(np.float64)
    x_nal = np.vstack(nal_rows).astype(np.float64)
    x_blocks = x_pos // 5_000_000
    print(f"  Loaded {len(x_pos):,} non-PAR chrX SNPs ({int(x_tv.sum()):,} TV) in {time.time()-t0:.1f}s.", flush=True)

    m_na = x_nal[:, is_male]
    f_na = x_nal[:, ~is_male]
    assert np.all((m_na == 0) | (m_na == 1)), "Male chrX ploidy check failed"
    assert np.all((f_na == 0) | (f_na == 2)), "Female chrX ploidy check failed"

    # 2. Load identically ascertained autosomal SNPs from te32.chr{1..22}.bcf (INFO>=0.70, RAF in [0.05,0.95], stride=20 -> ~300k SNPs)
    t1 = time.time()
    s_aut = subprocess.check_output([BCFTOOLS, "query", "-l", str(LIG_DIR / "te32.chr22.bcf")], text=True)
    a_samples = [s.strip() for s in s_aut.splitlines() if s.strip()]
    a_idx_map = {s: i for i, s in enumerate(a_samples)}

    aut_jobs = [(ch, LIG_DIR / f"te32.chr{ch}.bcf", 20) for ch in range(1, 23)]
    a_alt_list, a_nal_list, a_tv_list, a_blk_list, a_raf_list = [], [], [], [], []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for ac_c, na_c, tv_c, bl_c, rf_c in ex.map(_load_aut_bcf_chr, aut_jobs):
            a_alt_list.append(ac_c)
            a_nal_list.append(na_c)
            a_tv_list.append(tv_c)
            a_blk_list.append(bl_c)
            a_raf_list.append(rf_c)

    a_alt = np.vstack(a_alt_list)
    a_nal = np.vstack(a_nal_list)
    a_tv = np.concatenate(a_tv_list)
    a_blocks = np.concatenate(a_blk_list)
    a_raf = np.concatenate(a_raf_list)
    print(f"  Loaded {len(a_blocks):,} identically ascertained autosomal 1000G SNPs ({int(a_tv.sum()):,} TV) in {time.time()-t1:.1f}s.", flush=True)

    groups = {
        "Tsarfat_5": TSARFAT_5,
        "Tsarfat_4_ROQ": TSARFAT_4_ROQ,
        "Tsarfat_4_I14852": TSARFAT_4_I14852,
        "Ashkenaz_ErfME": ASHKENAZ_ME,
        "Knaan_ErfEU": KNAAN_EU,
        "Sepharad_TarIbe": SEPHARAD_TAR,
    }

    def grp_counts(alt_mat, nal_mat, idx_map, members):
        ix = [idx_map[m] for m in members]
        return alt_mat[:, ix].sum(axis=1), nal_mat[:, ix].sum(axis=1)

    audit_rows = []
    # Within-sphere H_X / H_A diversity audit normalized by 1000G Phase 3 reference heterozygosity 2*RAF*(1-RAF)
    for mode, mx, ma in [("all", np.ones(len(x_pos), dtype=bool), np.ones(len(a_blocks), dtype=bool)), ("tv", x_tv, a_tv)]:
        hx_ref_arr = 2.0 * x_raf[mx] * (1.0 - x_raf[mx])
        ha_ref_arr = 2.0 * a_raf[ma] * (1.0 - a_raf[ma])
        for gname, members in groups.items():
            n_m = sum(1 for m in members if SEX_MAP[m] == "M")
            n_f = sum(1 for m in members if SEX_MAP[m] == "F")
            cx, nx = grp_counts(x_alt[mx], x_nal[mx], x_idx_map, members)
            ca, na = grp_counts(a_alt[ma], a_nal[ma], a_idx_map, members)
            hx, hx_se, n_sx = _unbiased_het(cx, nx, x_blocks[mx], min_n=3)
            ha, ha_se, n_sa = _unbiased_het(ca, na, a_blocks[ma], min_n=4)
            hx_ref = float(hx_ref_arr[nx >= 3].mean())
            ha_ref = float(ha_ref_arr[na >= 4].mean())
            # Relative X-vs-A diversity retention normalized to 1000G global SFS (neutral equal-sex expectation = 1.0)
            rel_ret = (hx / hx_ref) / (ha / ha_ref)
            rel_ret_se = rel_ret * np.sqrt((hx_se / hx) ** 2 + (ha_se / ha) ** 2)
            # Also observed female heterozygosity on chrX vs autosomes where >=1 female
            f_mems = [m for m in members if SEX_MAP[m] == "F"]
            obs_hx_f, obs_ha_f = np.nan, np.nan
            if f_mems:
                fx_ix = [x_idx_map[m] for m in f_mems]
                fa_ix = [a_idx_map[m] for m in f_mems]
                vx = x_nal[mx][:, fx_ix] == 2
                va = a_nal[ma][:, fa_ix] == 2
                obs_hx_f = float(((x_alt[mx][:, fx_ix] == 1) & vx).sum() / max(1, vx.sum()))
                obs_ha_f = float(((a_alt[ma][:, fa_ix] == 1) & va).sum() / max(1, va.sum()))
            audit_rows.append({
                "metric_type": "within_sphere_diversity_rel1000G",
                "snp_mode": mode,
                "pop1": gname,
                "pop2": "",
                "n_chrX_alleles_max": n_m + 2 * n_f,
                "n_males_females": f"{n_m}M/{n_f}F",
                "val_chrX": round(hx, 6),
                "se_chrX": round(hx_se, 6),
                "n_snps_chrX": n_sx,
                "val_autosome": round(ha, 6),
                "se_autosome": round(ha_se, 6),
                "n_snps_autosome": n_sa,
                "ratio_or_Q": round(rel_ret, 4),
                "se_ratio_or_Q": round(rel_ret_se, 4),
                "z_vs_neutral": round((rel_ret - 1.0) / max(rel_ret_se, 1e-9), 2),
                "female_obs_het_X_over_A": round((obs_hx_f / hx_ref) / (obs_ha_f / ha_ref), 4) if pd.notna(obs_hx_f) and obs_ha_f > 0 else np.nan,
            })

    # Pairwise F_ST_X vs F_ST_A and Keinan/Ramachandran Q
    pairs = [
        ("Tsarfat_4_ROQ", "Ashkenaz_ErfME"),
        ("Tsarfat_4_I14852", "Ashkenaz_ErfME"),
        ("Tsarfat_5", "Ashkenaz_ErfME"),
        ("Tsarfat_4_ROQ", "Knaan_ErfEU"),
        ("Tsarfat_5", "Knaan_ErfEU"),
        ("Tsarfat_4_ROQ", "Sepharad_TarIbe"),
        ("Tsarfat_5", "Sepharad_TarIbe"),
        ("Ashkenaz_ErfME", "Knaan_ErfEU"),
        ("Ashkenaz_ErfME", "Sepharad_TarIbe"),
        ("Knaan_ErfEU", "Sepharad_TarIbe"),
    ]
    for mode, mx, ma in [("all", np.ones(len(x_pos), dtype=bool), np.ones(len(a_blocks), dtype=bool)), ("tv", x_tv, a_tv)]:
        for g1, g2 in pairs:
            cx1, nx1 = grp_counts(x_alt[mx], x_nal[mx], x_idx_map, groups[g1])
            cx2, nx2 = grp_counts(x_alt[mx], x_nal[mx], x_idx_map, groups[g2])
            ca1, na1 = grp_counts(a_alt[ma], a_nal[ma], a_idx_map, groups[g1])
            ca2, na2 = grp_counts(a_alt[ma], a_nal[ma], a_idx_map, groups[g2])
            fx, fx_se, n_sx, _ = _hudson_fst_from_counts(cx1, nx1, cx2, nx2, x_blocks[mx], min_n=3)
            fa, fa_se, n_sa, _ = _hudson_fst_from_counts(ca1, na1, ca2, na2, a_blocks[ma], min_n=4)
            if fa > 0.001 and fx > -0.2 and fx < 0.95:
                # Standard Keinan Q = ln(1 - 2*F_ST_A) / ln(1 - 2*F_ST_X)? Wait: exact Ramachandran/Keinan is
                # F_ST_X = 1 - (1 - F_ST_A)^(1/Q) => Q = ln(1 - 2*F_ST_A) / ln(1 - 2*F_ST_X) in some papers,
                # OR standard Keinan et al. 2009 Nature Genetics eq. 1: Q = ln(1 - 2*F_A) / ln(1 - 2*F_X) [expected 0.75!]
                # Verify: when N_eX = 0.75 * N_eA, drift on X is 4/3 as fast as on A => F_ST_X ≈ (4/3)*F_ST_A,
                # so ln(1 - 2*F_A) / ln(1 - 2*F_X) ≈ (2*F_A) / (2*(4/3)*F_A) = 3/4 = 0.75!
                # Check both when F_ST_X > 0:
                if fx > 0.0005:
                    Q = float(np.log(1.0 - 2.0 * fa) / np.log(1.0 - 2.0 * fx))
                    # Delta-method SE propagating independent block-jackknife SE(F_X) and SE(F_A)
                    dQ_dfa = (-2.0 / (1.0 - 2.0 * fa)) / np.log(1.0 - 2.0 * fx)
                    dQ_dfx = -Q * (-2.0 / (1.0 - 2.0 * fx)) / np.log(1.0 - 2.0 * fx)
                    Q_se = float(np.sqrt((dQ_dfa * fa_se) ** 2 + (dQ_dfx * fx_se) ** 2))
                    z_q = round((Q - 0.75) / max(Q_se, 1e-9), 2)
                else:
                    Q, Q_se, z_q = np.nan, np.nan, np.nan
            else:
                Q, Q_se, z_q = np.nan, np.nan, np.nan
            audit_rows.append({
                "metric_type": "pairwise_fst_Q",
                "snp_mode": mode,
                "pop1": g1,
                "pop2": g2,
                "n_chrX_alleles_max": sum(1 if SEX_MAP[m] == "M" else 2 for m in groups[g1]),
                "n_males_females": f"{len(groups[g1])}vs{len(groups[g2])}",
                "val_chrX": round(fx, 6),
                "se_chrX": round(fx_se, 6),
                "n_snps_chrX": n_sx,
                "val_autosome": round(fa, 6),
                "se_autosome": round(fa_se, 6),
                "n_snps_autosome": n_sa,
                "ratio_or_Q": round(Q, 4) if pd.notna(Q) else np.nan,
                "se_ratio_or_Q": round(Q_se, 4) if pd.notna(Q_se) else np.nan,
                "z_vs_neutral": z_q,
                "female_obs_het_X_over_A": np.nan,
            })

    df_xa = pd.DataFrame(audit_rows)
    df_xa.to_csv(OUT / "chrx_vs_autosome_audit.tsv", sep="\t", index=False)
    print("  Summary of non-PAR chrX vs Autosome audit (all SNPs):")
    print(df_xa[df_xa["snp_mode"] == "all"][["metric_type", "pop1", "pop2", "val_chrX", "val_autosome", "ratio_or_Q", "se_ratio_or_Q", "z_vs_neutral"]].to_string(index=False))


# ==============================================================================
# PART 3C: Complete Unified Tsarfat hapROH MLE_ROH_Ne (official hapROH)
# ==============================================================================
def run_part3c_tsarfat_haproh_ne():
    print("\n=== PART 3C: Complete Unified Tsarfat hapROH MLE_ROH_Ne (including ROQ1) ===", flush=True)
    seg_path = S2_OUT / "haproh_segments.tsv"
    sum_path = S2_OUT / "haproh_summary.tsv"
    assert seg_path.exists() and sum_path.exists(), "Study 2 hapROH outputs missing on geekom"

    helper_code = r"""
import json, sys
import numpy as np
import pandas as pd
from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne

seg_df = pd.read_csv(sys.argv[1], sep="\t")
sum_df = pd.read_csv(sys.argv[2], sep="\t")

groups = {
    "Tsarfat_5_incl_ROQ1": ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"],
    "Tsarfat_4_ROQ_unrel": ["ROQ1", "ROQ4", "ROQ5", "ROQ7"],
    "Tsarfat_4_I14852_unrel": ["ROQ1", "ROQ4", "ROQ5", "I14852.AG.TW"],
    "Tsarfat_3_noROQ1_ROQ457": ["ROQ4", "ROQ5", "ROQ7"],
    "Tsarfat_plus_Norwich_nonconsang": ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW", "SB605.SG", "SB676.SG"],
    "Tsarfat4ROQ_plus_Norwich_nonconsang": ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "SB605.SG", "SB676.SG"],
    "Norwich_nonconsang_2": ["SB605.SG", "SB676.SG"],
    "Ashkenaz_ErfME_all12": ["I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG", "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG"],
    "Ashkenaz_ErfME_nonconsang9": ["I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG", "I14737.AG", "I14851.AG", "I14903.AG"],
    "Knaan_ErfEU_all11": ["I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.SG", "I14740.SG", "I14847.SG", "I14850.AG", "I14853.AG", "I14897.AG.TW", "I14904.AG"],
    "Knaan_ErfEU_unrel9": ["I13862.AG", "I13866.AG", "I13868.AG", "I14738.SG", "I14740.SG", "I14847.SG", "I14850.AG", "I14897.AG.TW", "I14904.AG"],
    "Sepharad_TarIbe_3": ["ROQ2", "ROQ3", "ROQ13"],
    "Medieval_Europe_Control_10": ["SWG001.AG", "SWG002.AG", "SWG006.AG", "R53.SG", "R55.SG", "R60.SG", "R63.SG", "I7499.AG", "VK166.SG", "cambridgeshire1155.SG"],
}

def fit_one(ids, min_l, max_l):
    roh_lists = []
    sum_4_20_vals = []
    n_ge20 = 0
    for gid in ids:
        sub = seg_df[seg_df["genetic_id"] == gid]
        lens_cm = sub["length_cm"].to_numpy(dtype=float).tolist()
        roh_lists.append(lens_cm)
        srow = sum_df[sum_df["genetic_id"] == gid].iloc[0]
        sum_4_20_vals.append(float(srow["sum_roh_4_20"]))
        if float(srow["sum_roh_ge20"]) > 0:
            n_ge20 += 1
    ns = np.logspace(1.3, 5.7, num=2500)
    endog = np.empty(len(roh_lists), dtype=object)
    endog[:] = roh_lists
    model = MLE_ROH_Ne(endog=endog, start_params=[1000], min_len=min_l, max_len=max_l, error_model=False, output=False)
    res = model.fit_ll_profile(ns=ns, level=1.92)
    h2 = float(res["coef"].iloc[0])
    lo = float(res["0.025"].iloc[0])
    hi = float(res["0.975"].iloc[0])
    return {
        "n_inds": len(ids),
        "n_with_roh_ge20": n_ge20,
        "mean_sum_roh_4_20_cm": round(float(np.mean(sum_4_20_vals)), 2),
        "median_sum_roh_4_20_cm": round(float(np.median(sum_4_20_vals)), 2),
        "n_blocks_in_window": int(model.print_block_nr()),
        "ne_diploid_mle": round(h2 / 2.0, 1),
        "ne_diploid_ci_lo": round(lo / 2.0, 1),
        "ne_diploid_ci_hi": round(hi / 2.0, 1),
        "upper_censored": bool(hi >= ns[-2]),
    }

rows = []
for gname, ids in groups.items():
    for wname, lo_cm, hi_cm in [("4_20cM_primary", 4.0, 20.0), ("4_8cM_background", 4.0, 8.0), ("8_20cM_recent", 8.0, 20.0)]:
        r = fit_one(ids, lo_cm, hi_cm)
        rows.append({"group": gname, "window": wname, "members": ",".join(ids), **r})
print(json.dumps(rows))
"""
    out_json = subprocess.check_output([HAPROH_PY, "-c", helper_code, str(seg_path), str(sum_path)], text=True)
    rows = json.loads(out_json)
    df_ne = pd.DataFrame(rows)
    df_ne.to_csv(OUT / "tsarfat_haproh_ne.tsv", sep="\t", index=False)
    print("  Unified hapROH MLE_ROH_Ne (4-20 cM primary):")
    print(df_ne[df_ne["window"] == "4_20cM_primary"][["group", "n_inds", "n_blocks_in_window", "mean_sum_roh_4_20_cm", "ne_diploid_mle", "ne_diploid_ci_lo", "ne_diploid_ci_hi"]].to_string(index=False))


# ==============================================================================
# PART 3D: Complete 4-Sphere Uniparental (mtDNA & chrY) Repertoire & Fisher Tests
# ==============================================================================
def run_part3d_uniparental():
    print("\n=== PART 3D: Complete 4-Sphere Uniparental Repertoire & Exact Fisher Tests ===", flush=True)
    # Verified strictly from AADR v66.p1 .anno, Brace et al. 2022, Waldman et al. 2022, Pallares-Vina et al. 2026, & Study 5 ROQ7 chrY audit
    # Format: (sample_id, site, sphere, sub_stratum, sex, mtdna, ydna_terminal, ydna_macro, independent_maternal_lineage, source)
    catalog = [
        # --- MEDIEVAL TSARFAT (Norwich 1190 + Tarrega_West + Erfurt I14852) ---
        ("SB604.SG", "Norwich_1190", "Tsarfat", "Norwich_1190", "M", "J1c5c1", "J1a2a1a2d2b2 (J-P58)", "J1", True, "Brace2022;AADR_v66p1"),
        ("SB605.SG", "Norwich_1190", "Tsarfat", "Norwich_1190", "F", "H5c2", "NA", "NA", True, "Brace2022;AADR_v66p1 (rep of sisters SB605/606/671)"),
        ("SB676.SG", "Norwich_1190", "Tsarfat", "Norwich_1190", "M", "H3w", "E1b1b1b2a1b1a (E-M34)", "E1b1b", True, "Brace2022;AADR_v66p1"),
        ("SB696.SG", "Norwich_1190", "Tsarfat", "Norwich_1190", "M", "U6a1b1b", "T1a1a1b2b1 (T-Y125274)", "T1a", True, "Brace2022;AADR_v66p1"),
        ("ROQ1", "Tarrega_1348", "Tsarfat", "Tarrega_West", "M", "L2a1c+16129", "J2a2a1~* (J-Y31564)", "J2a", True, "PallaresVina2026"),
        ("ROQ4", "Tarrega_1348", "Tsarfat", "Tarrega_West", "M", "M1a1b1c", "G1a1a1b2b (G-PH1944)", "G1a", True, "PallaresVina2026"),
        ("ROQ5", "Tarrega_1348", "Tsarfat", "Tarrega_West", "F", "L2a1c+16129", "NA", "NA", False, "PallaresVina2026 (shares L2a1c+16129 with ROQ1)"),
        ("ROQ7", "Tarrega_1348", "Tsarfat", "Tarrega_West", "M", "R0a4", "E2a~* (E-Y231455, published), E2 (read audit)", "E2", True, "PallaresVina2026;Study5_chrY"),
        ("I14852.AG.TW", "Erfurt_14c", "Tsarfat", "Erfurt_I14852", "F", "H6a1a1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        # --- RHINELAND ASHKENAZ (Erfurt_ME_core, n=12) ---
        ("I13861.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I13863.AG.TW", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a9", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I13864.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "M", "H3p", "J2a1a1a2b2a2b3a2 (J-Y15223)", "J2a", True, "Waldman2022;AADR_v66p1"),
        ("I13865.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "M", "L2a1l2a", "R1b1a1b1b (R-Y19847/Z2103)", "R1b-Z2103", True, "Waldman2022;AADR_v66p1"),
        ("I13867.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I13870.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "M", "K1a1b1a", "J2a1a1a2b2a1a1a3b (J-L556)", "J2a", True, "Waldman2022;AADR_v66p1"),
        ("I14736.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14737.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "N1b1b1", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14739.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "H5c2", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14741.AG.TW", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14851.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14903.AG", "Erfurt_14c", "Ashkenaz_ErfME", "Erfurt_ME_core", "F", "K1a1b1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        # --- KNAAN / EASTERN ASHKENAZIC (Erfurt_EU, n=11 primary; I14853 is son of I14850) ---
        ("I13862.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "K1a1b1a", "T1a1a1b2b2b1a1a (T-Y105938)", "T1a", True, "Waldman2022;AADR_v66p1"),
        ("I13866.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "K1a1b1a", "J1a2a1a2d2b (J-ZS2622)", "J1", True, "Waldman2022;AADR_v66p1"),
        ("I13868.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "H1as2", "R1b1a1b1a1a2b3a (R-L4)", "R1b-L51", True, "Waldman2022;AADR_v66p1"),
        ("I13869.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "F", "H11b1", "NA", "NA", True, "Waldman2022;AADR_v66p1 (daughter of I14904; diff mtDNA)"),
        ("I14738.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "F", "U3a1a", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14740.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "F", "N9a3", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14847.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "H1aj1a", "E1b1b1b2a1a6d2 (E-Y133118)", "E1b1b", True, "Waldman2022;AADR_v66p1"),
        ("I14850.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "F", "U1b1", "NA", "NA", True, "Waldman2022;AADR_v66p1 (mother of I14853 & I14898)"),
        ("I14853.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "U1b1", "R1b1a1b1b (R-FGC14608/Z2103)", "R1b-Z2103", False, "Waldman2022;AADR_v66p1 (son of I14850)"),
        ("I14897.AG.TW", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "F", "J1c1", "NA", "NA", True, "Waldman2022;AADR_v66p1"),
        ("I14904.AG", "Erfurt_14c", "Knaan_ErfEU", "Erfurt_EU", "M", "T1a1b", "R1b1a1b1b (R-Y35893/Z2103)", "R1b-Z2103", True, "Waldman2022;AADR_v66p1"),
        # --- SEPHARAD (Tarrega_Iberian: 3 high-cov primary + 3 low-cov flagged) ---
        ("ROQ2", "Tarrega_1348", "Sepharad_TarIbe", "Tarrega_Iberian_highcov", "M", "U4a2", "E1b1b1a1a1c1b1a1a~ (E-CTS9507)", "E1b1b", True, "PallaresVina2026"),
        ("ROQ3", "Tarrega_1348", "Sepharad_TarIbe", "Tarrega_Iberian_highcov", "F", "J1c1f", "NA", "NA", True, "PallaresVina2026"),
        ("ROQ13", "Tarrega_1348", "Sepharad_TarIbe", "Tarrega_Iberian_highcov", "F", "H1bo", "NA", "NA", True, "PallaresVina2026"),
        ("ROQ10", "Tarrega_1348", "Sepharad_TarIbe_lowcov", "Tarrega_Iberian_lowcov", "F", "H1bo", "NA", "NA", False, "PallaresVina2026 (lowcov; shares H1bo with ROQ13)"),
        ("ROQ11", "Tarrega_1348", "Sepharad_TarIbe_lowcov", "Tarrega_Iberian_lowcov", "F", "H20a1a", "NA", "NA", True, "PallaresVina2026 (lowcov)"),
        ("ROQ12", "Tarrega_1348", "Sepharad_TarIbe_lowcov", "Tarrega_Iberian_lowcov", "F", "K1a1b1a", "NA", "NA", True, "PallaresVina2026 (lowcov; FS 164)"),
    ]

    BIG4_MT = {"K1a1b1a", "K1a9", "K2a2a1", "N1b1b1"}
    df_uni = pd.DataFrame(
        catalog,
        columns=["sample_id", "site", "sphere", "sub_stratum", "sex", "mtdna", "ydna_terminal", "ydna_macro", "independent_maternal_lineage", "source"],
    )
    df_uni["is_K1a1b1a"] = df_uni["mtdna"] == "K1a1b1a"
    df_uni["is_AJ_big4_mt"] = df_uni["mtdna"].isin(BIG4_MT)
    df_uni.to_csv(OUT / "uniparental_4sphere_repertoire.tsv", sep="\t", index=False)

    # Diversity & Fisher exact tests
    test_rows = []
    sphere_sets = {
        "Tsarfat_all9": df_uni[df_uni["sphere"] == "Tsarfat"],
        "Tsarfat_indep_mat8": df_uni[(df_uni["sphere"] == "Tsarfat") & (df_uni["independent_maternal_lineage"])],
        "Tsarfat_14c_5": df_uni[(df_uni["sphere"] == "Tsarfat") & (df_uni["site"] != "Norwich_1190")],
        "Ashkenaz_ErfME_12": df_uni[df_uni["sphere"] == "Ashkenaz_ErfME"],
        "Knaan_ErfEU_all11": df_uni[df_uni["sphere"] == "Knaan_ErfEU"],
        "Knaan_ErfEU_indep10": df_uni[(df_uni["sphere"] == "Knaan_ErfEU") & (df_uni["independent_maternal_lineage"])],
        "Sepharad_highcov3": df_uni[df_uni["sphere"] == "Sepharad_TarIbe"],
        "Sepharad_all6": df_uni[df_uni["sphere"].str.startswith("Sepharad_")],
    }
    for sname, sub in sphere_sets.items():
        n = len(sub)
        vc = sub["mtdna"].value_counts()
        probs = vc.to_numpy(dtype=float) / n
        shannon = float(-np.sum(probs * np.log(probs)))
        simpson = float(1.0 - np.sum(probs ** 2))
        unbiased_div = float((n / max(1, n - 1)) * simpson) if n > 1 else np.nan
        n_k1a = int(sub["is_K1a1b1a"].sum())
        n_big4 = int(sub["is_AJ_big4_mt"].sum())
        males = sub[sub["sex"] == "M"]
        test_rows.append({
            "test_type": "sphere_diversity",
            "group1": sname,
            "group2": "",
            "n1": n,
            "k1_K1a1b1a": n_k1a,
            "k1_AJ_big4": n_big4,
            "n_distinct_mtdna": int(len(vc)),
            "shannon_H": round(shannon, 4),
            "effective_lineages_expH": round(float(np.exp(shannon)), 2),
            "simpson_unbiased_h": round(unbiased_div, 4) if pd.notna(unbiased_div) else np.nan,
            "n_males": int(len(males)),
            "ydna_macros": ",".join(sorted(males["ydna_macro"].tolist())),
            "fisher_p_two_sided": np.nan,
            "odds_ratio": np.nan,
        })

    # Exact Fisher comparisons
    fisher_specs = [
        ("K1a1b1a_Tsarfat9_vs_Ashkenaz12", "Tsarfat_all9", "Ashkenaz_ErfME_12", "is_K1a1b1a"),
        ("K1a1b1a_TsarfatIndep8_vs_Ashkenaz12", "Tsarfat_indep_mat8", "Ashkenaz_ErfME_12", "is_K1a1b1a"),
        ("K1a1b1a_Tsarfat14c5_vs_Ashkenaz12", "Tsarfat_14c_5", "Ashkenaz_ErfME_12", "is_K1a1b1a"),
        ("K1a1b1a_Knaan10_vs_Ashkenaz12", "Knaan_ErfEU_indep10", "Ashkenaz_ErfME_12", "is_K1a1b1a"),
        ("AJ_Big4_Tsarfat9_vs_Ashkenaz12", "Tsarfat_all9", "Ashkenaz_ErfME_12", "is_AJ_big4_mt"),
        ("AJ_Big4_TsarfatIndep8_vs_Ashkenaz12", "Tsarfat_indep_mat8", "Ashkenaz_ErfME_12", "is_AJ_big4_mt"),
        ("AJ_Big4_Tsarfat14c5_vs_Ashkenaz12", "Tsarfat_14c_5", "Ashkenaz_ErfME_12", "is_AJ_big4_mt"),
        ("AJ_Big4_Knaan10_vs_Ashkenaz12", "Knaan_ErfEU_indep10", "Ashkenaz_ErfME_12", "is_AJ_big4_mt"),
        ("AJ_Big4_SepharadAll6_vs_Ashkenaz12", "Sepharad_all6", "Ashkenaz_ErfME_12", "is_AJ_big4_mt"),
    ]
    for tid, g1, g2, col in fisher_specs:
        s1, s2 = sphere_sets[g1], sphere_sets[g2]
        k1, n1 = int(s1[col].sum()), len(s1)
        k2, n2 = int(s2[col].sum()), len(s2)
        or_val, p_val = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]], alternative="two-sided")
        test_rows.append({
            "test_type": tid,
            "group1": f"{g1} ({k1}/{n1})",
            "group2": f"{g2} ({k2}/{n2})",
            "n1": n1,
            "k1_K1a1b1a": k1,
            "k1_AJ_big4": k2,
            "n_distinct_mtdna": np.nan,
            "shannon_H": np.nan,
            "effective_lineages_expH": np.nan,
            "simpson_unbiased_h": np.nan,
            "n_males": np.nan,
            "ydna_macros": "",
            "fisher_p_two_sided": float(f"{p_val:.6g}"),
            "odds_ratio": round(float(or_val), 4) if np.isfinite(or_val) else np.inf,
        })

    df_tests = pd.DataFrame(test_rows)
    df_tests.to_csv(OUT / "uniparental_tests.tsv", sep="\t", index=False, na_rep="NA")
    print("  Uniparental diversity & exact Fisher tests:")
    print(df_tests[["test_type", "group1", "group2", "n_distinct_mtdna", "effective_lineages_expH", "fisher_p_two_sided"]].to_string(index=False))


# ==============================================================================
# PART 3E: Provenance SHA-256 Manifest (outputs/inputs.tsv)
# ==============================================================================
def write_inputs_manifest():
    print("\n=== PART 3E: Writing SHA-256 Provenance Manifest (outputs/inputs.tsv) ===", flush=True)
    # Record strictly public accessions & SHA-256 checksums without exposing any non-public local paths
    inputs = [
        ("PRJEB107193_tarrega_11_called_npz", "PRJEB107193 (Pallares-Vina et al. 2026); AADR v66.p1 2M grid", AADR_CACHE / "roquetes_11_called.npz"),
        ("AADR_v66p1_erfurt_norwich_50_aut_npz", "PRJEB53475 (Waldman et al. 2022) + PRJEB55223 (Brace et al. 2022); AADR v66.p1", AADR_CACHE / "erfurt_norwich_50_aut.npz"),
        ("AADR_v66p1_public_comparators_subset", "AADR v66.p1 public ancient arrays only (anc_geno, anc_ids, chrom, bp37, cm, ix, is_tv)", TIER1_NPZ),
        ("GladsteinHammer_AJ272_public_subset", "Gladstein & Hammer (2019) 272 public Ashkenazi controls only (gh_geno, t1_idx, ld_mask)", TIER2_NPZ),
        ("AADR_v66p1_2M_snp_manifest", "AADR v66.p1 2M SNP alleles (v66.p1_2M_compatibility.aadr.patch.PUB.snp)", AADR_SNP),
        ("Behar2013_khazar3_plink_bed", "Behar et al. (2013) Estonian Biocentre khazar3 modern Jewish & West Eurasian panel (.bed)", SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.bed"),
        ("Behar2013_khazar3_plink_bim", "Behar et al. (2013) Estonian Biocentre khazar3 modern Jewish & West Eurasian panel (.bim)", SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.bim"),
        ("Behar2013_khazar3_plink_fam", "Behar et al. (2013) Estonian Biocentre khazar3 modern Jewish & West Eurasian panel (.fam)", SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.fam"),
        ("Behar2013_public_sample_map", "Behar et al. (2013) public population assignments", SHARED / "khazar3_public_samples.tsv"),
        ("te32_GLIMPSE2_chrX_bcf", "Study 3 GLIMPSE2 diploid/hemizygous chrX imputation (PRJEB107193 + PRJEB53475 on 1000G Phase 3)", CHRX_BCF),
        ("te32_GLIMPSE2_chr22_h5", "Study 3 ancIBD/GLIMPSE2 autosomal HDF5 (representative chr22; chr1-22 used)", H5_32_DIR / "ch22.h5"),
        ("Study2_hapROH_segments_tsv", "Study 2 verified hapROH segments (1000G 1240k panel, >=4 cM)", S2_OUT / "haproh_segments.tsv"),
        ("Waldman2022_DataS2_Table6_sites", "Waldman et al. (2022) Cell Data S2 Table 6 (69 AJ founder/functional loci)", WORK / "waldman_t6_sites.tsv"),
    ]
    rows = []
    for name, pub_desc, p in inputs:
        if p.exists():
            rows.append({
                "input_id": name,
                "public_source_accession": pub_desc,
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            })
    df_in = pd.DataFrame(rows)
    df_in.to_csv(OUT / "inputs.tsv", sep="\t", index=False)
    print(f"  Recorded {len(df_in)} SHA-256 input checksums in outputs/inputs.tsv.", flush=True)


def main():
    t0 = time.time()
    if "--haproh-only" in sys.argv:
        run_part3c_tsarfat_haproh_ne()
        return
    run_part3a_chr_ibd_landscape()
    run_part3b_chrx_vs_autosome()
    run_part3c_tsarfat_haproh_ne()
    run_part3d_uniparental()
    write_inputs_manifest()
    print(f"\n=== STAGE 3 COMPLETE in {time.time()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
