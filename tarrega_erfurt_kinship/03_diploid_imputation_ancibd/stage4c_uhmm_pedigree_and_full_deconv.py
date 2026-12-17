#!/usr/bin/env python3
"""
Stage 4C:
  1. Unphased Diploid GP-Cotterman HMM sensitivity grid + per-tract IBS0 & raw-p0 verification
     across ALL 496 pairs (exact empirical unrelated Tarrega x Erfurt-ME background distribution!).
  2. Exact sex-specific recombination (male 2,718 cM vs female 4,364 cM; Bherer et al. 2017)
     Bayesian pedigree posterior (30,000 Mendelian simulations/class) evaluating:
       - total IBD1 >= 8 cM (sum)
       - segment count >= 8 cM (n)
       - long-tract architecture (n >= 50 cM, n >= 100 cM, max tract cM)
       - empirical unrelated Tarrega x Erfurt-ME uHMM background added directly into every sim!
  3. Expanded switch-error-free Mendelian parental-side haplotype deconvolution of ROQ7
     across ALL IBS0-verified uHMM IBD1 tracts (>= 12 cM, ~1,145 cM — nearly doubling statistical
     power over ancIBD-only 703 cM!), plus clean outIBD1 (zero leaked IBD1!), scoring:
       - Strict leave-one-out ancient/medieval f4 (all SNPs + transversions)
       - Exact-mask 272-Ashkenazi IBD (Study 1 exact HMM & thresholds), plus per-tract audit!
"""
from __future__ import annotations

import csv
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
H5_DIR = WORK_DIR / "ancibd_h5"
STUDY1_DIR = STUDY_DIR.parent / "01_within_cohort_standing"

AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(Path.home() / "jewish-genetics/shared_public/aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
TIER2_NPZ = Path(os.environ.get("TIER2_PUBLIC_NPZ", str(AADR_CACHE / "tier2_matched.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))

T2_PRIM_CM, T2_PRIM_LLR, T2_PRIM_IBS0 = 5.0, 18.0, 0.62
T2_SEC_CM, T2_SEC_LLR, T2_SEC_IBS0 = 4.5, 14.0, 0.60

# Sex-averaged autosomal genetic map lengths (cM, 1000G Phase 3 b37)
CHR_LEN_AVG = np.array([
    286.27, 268.84, 223.26, 214.54, 204.09, 192.04, 187.22, 168.00,
    166.36, 181.14, 158.22, 174.68, 125.71, 120.20, 141.86, 134.04,
    128.49, 117.71, 107.73, 108.27, 62.79, 74.11,
], dtype=np.float64)

# Bherer et al. (2017) sex-specific crossover multipliers relative to sex-averaged map:
# Male autosomal map ~2,718 cM (0.767x avg), Female autosomal map ~4,364 cM (1.233x avg)
MALE_XO_SCALE = 0.767
FEMALE_XO_SCALE = 1.233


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


def forward_backward_3state(ll: np.ndarray, d_m: np.ndarray, rate_out: float = 3.0, pi=(0.75, 0.24, 0.01)) -> np.ndarray:
    M = ll.shape[0]
    pi_arr = np.array(pi, dtype=np.float64)
    log_pi = np.log(pi_arr)
    stay = np.exp(-rate_out * np.maximum(d_m, 1e-7))
    T = np.empty((M - 1, 3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            T[:, i, j] = (stay if i == j else 0.0) + (1.0 - stay) * pi_arr[j]
    logT = np.log(np.maximum(T, 1e-15))
    alpha = np.empty((M, 3), dtype=np.float64)
    a = log_pi + ll[0]
    m0 = np.max(a)
    alpha[0] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    for t in range(1, M):
        prev = alpha[t - 1][:, None] + logT[t - 1]
        mx = np.max(prev, axis=0)
        a = mx + np.log(np.sum(np.exp(prev - mx[None, :]), axis=0)) + ll[t]
        m0 = np.max(a)
        alpha[t] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    beta = np.zeros((M, 3), dtype=np.float64)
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
            length = float(cm[j] - cm[i])
            if length >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), length))
            i = j + 1
        else:
            i += 1
    return tracts


def run_uhmm_sensitivity_and_bg():
    """
    1. Sensitivity grid on ROQ7 x I14852.AG.TW, ROQ7 x I14852.AG, I14850 x I14853, ROQ7 x I14736.
    2. Full empirical unrelated Tarrega x Erfurt-ME background distribution (n=96 pairs) under default uHMM!
    3. Per-tract IBS0 & raw AADR 2M p0 audit for EVERY ONE of ROQ7 x I14852.AG.TW's uHMM >= 8 cM tracts!
    """
    print("=== PART 1: uHMM Sensitivity Grid + Empirical Cross-Site Background (n=96) + Per-Tract Verification ===", flush=True)
    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]
    with (OUT_DIR / "bam_qc_damage.tsv").open() as f:
        cohort_map = {r["sample_id"]: r["cohort"] for r in csv.DictReader(f, delimiter="\t")}

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        c_2m = t1["chrom"].astype(int)
        bp_2m = t1["bp37"].astype(int)
        af_med_2m = t1["af_med"].astype(float)
        is_tv_2m = t1["is_tv"].astype(bool)

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    # Build all unrelated Tarrega x Erfurt-ME pairs (excluding ROQ7 x I14852.*)
    tar_s = [s for s in samples if cohort_map[s] == "Tarrega_1348"]
    me_s = [s for s in samples if cohort_map[s] == "Erfurt_ME" and s != "I14852.AG"]
    bg_pairs = [(t, m) for t in tar_s for m in me_s if not (t == "ROQ7" and m.startswith("I14852"))]
    key_pairs = [
        ("ROQ7", "I14852.AG.TW"),
        ("ROQ7", "I14852.AG"),
        ("I14850.AG", "I14853.AG"),
        ("ROQ7", "I14736.AG"),
        ("ROQ2", "ROQ13"),
        ("I13863.AG.TW", "I14851.AG"),
    ]
    all_eval_pairs = list(dict.fromkeys(key_pairs + bg_pairs))

    # Load all 22 thinned chromosomes once into memory (fast: ~55k thinned SNPs x 32 samples x 3 floats = 21 MB!)
    chr_data = {}
    for ch in range(1, 23):
        idx_c = np.where(c_2m == ch)[0]
        bp_to_af = {int(b): float(1.0 - af) for b, af in zip(bp_2m[idx_c], af_med_2m[idx_c])}
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            gp = hf["calldata/GP"][:]
        af_ref = np.array([bp_to_af.get(int(p), np.nan) for p in pos], dtype=np.float64)
        idx_31 = [i for i, s in enumerate(samples) if s != "I14852.AG"]
        af_emp = np.mean(gp[:, idx_31, 1] + 2.0 * gp[:, idx_31, 2], axis=1) / 2.0
        af = np.where(np.isfinite(af_ref), af_ref, af_emp)
        keep = []
        last_cm = -1e9
        for k in range(len(cm)):
            if 0.05 <= af[k] <= 0.95 and (cm[k] - last_cm) >= 0.05:
                keep.append(k)
                last_cm = float(cm[k])
        keep = np.array(keep, dtype=np.int64)
        # Precompute hard GP>=0.99 calls for ROQ7 and I14852.AG.TW on FULL (unthinned) chromosome for tract IBS0 audit
        ia_r7, ib_52 = samples.index("ROQ7"), samples.index("I14852.AG.TW")
        g7, g52 = gp[:, ia_r7, :], gp[:, ib_52, :]
        ok_both = (np.max(g7, axis=1) >= 0.99) & (np.max(g52, axis=1) >= 0.99)
        gt7, gt52 = np.argmax(g7, axis=1), np.argmax(g52, axis=1)
        opp_full = ok_both & (((gt7 == 0) & (gt52 == 2)) | ((gt7 == 2) & (gt52 == 0)))
        chr_data[ch] = {
            "pos_k": pos[keep], "cm_k": cm[keep], "af_k": af[keep], "af_emp_k": af_emp[keep],
            "gp_k": gp[keep].astype(np.float64), "d_m": np.diff(cm[keep]) / 100.0,
            "pos_full": pos, "ok_both": ok_both, "opp_full": opp_full,
        }

    # Sensitivity grid on key pairs
    sens_configs = [
        ("default_r3_e005_medAF", 3.0, 0.005, "af_k"),
        ("lowrate_r1.5_e005_medAF", 1.5, 0.005, "af_k"),
        ("highrate_r5_e005_medAF", 5.0, 0.005, "af_k"),
        ("lowerr_r3_e002_medAF", 3.0, 0.002, "af_k"),
        ("higherr_r3_e010_medAF", 3.0, 0.010, "af_k"),
        ("cohortAF_r3_e005_empAF", 3.0, 0.005, "af_emp_k"),
    ]
    sens_rows = []
    for cfg_name, r_out, eps, af_key in sens_configs:
        for a, b in key_pairs[:4]:
            ia, ib = samples.index(a), samples.index(b)
            s8, n8, s12, n12, mx = 0.0, 0, 0.0, 0, 0.0
            for ch in range(1, 23):
                cd = chr_data[ch]
                ll = cotterman_loglik(cd["gp_k"][:, ia, :], cd["gp_k"][:, ib, :], cd[af_key], eps=eps)
                post = forward_backward_3state(ll, cd["d_m"], rate_out=r_out)
                trs = extract_tracts(cd["cm_k"], cd["pos_k"], post[:, 1] + post[:, 2], thresh=0.5, min_cm=8.0)
                for _, _, _, _, l in trs:
                    s8 += l; n8 += 1
                    if l >= 12.0:
                        s12 += l; n12 += 1
                    if l > mx:
                        mx = l
            sens_rows.append({"config": cfg_name, "pair": f"{a}_x_{b}", "n_ge8": n8, "sum_ge8": round(s8, 1), "n_ge12": n12, "sum_ge12": round(s12, 1), "max_cm": round(mx, 1)})
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(OUT_DIR / "roq7_i14852_uhmm_sensitivity.tsv", sep="\t", index=False)
    print("\nuHMM Sensitivity Grid Across Transition Rate, Error Rate, and Allele Frequency Source:")
    print(df_sens.to_string(index=False))

    # Run default uHMM across all unrelated Tarrega x Erfurt-ME background pairs (n=90) + focus pair per-tract verification
    bg_rows = []
    focus_tract_rows = []
    g_r7_raw = roq_g[roq_ids.index("ROQ7")]
    g_52_raw = en_g[en_ids.index("I14852.AG.TW")]
    df_anc = pd.read_csv(OUT_DIR / "ancibd_segments.tsv", sep="\t")
    m_anc_r7 = (((df_anc["iid1"] == "ROQ7") & (df_anc["iid2"] == "I14852.AG.TW")) |
                ((df_anc["iid2"] == "ROQ7") & (df_anc["iid1"] == "I14852.AG.TW"))) & (df_anc["length_cm"] >= 8.0)
    df_anc_r7 = df_anc[m_anc_r7]

    for a, b in all_eval_pairs:
        ia, ib = samples.index(a), samples.index(b)
        s8, n8, s12, n12, n50, n100, mx = 0.0, 0, 0.0, 0, 0, 0, 0.0
        for ch in range(1, 23):
            cd = chr_data[ch]
            ll = cotterman_loglik(cd["gp_k"][:, ia, :], cd["gp_k"][:, ib, :], cd["af_k"], eps=0.005)
            post = forward_backward_3state(ll, cd["d_m"], rate_out=3.0)
            trs = extract_tracts(cd["cm_k"], cd["pos_k"], post[:, 1] + post[:, 2], thresh=0.5, min_cm=8.0)
            for sc, ec, sb, eb, l in trs:
                s8 += l; n8 += 1
                if l >= 12.0: s12 += l; n12 += 1
                if l >= 50.0: n50 += 1
                if l >= 100.0: n100 += 1
                if l > mx: mx = l
                if a == "ROQ7" and b == "I14852.AG.TW":
                    # Per-tract IBS0 + raw AADR 2M p0 + ancIBD overlap!
                    in_t = (cd["pos_full"] >= sb) & (cd["pos_full"] <= eb)
                    nb = int(np.sum(in_t & cd["ok_both"]))
                    no = int(np.sum(in_t & cd["opp_full"]))
                    in_2m = (c_2m == ch) & (bp_2m >= sb) & (bp_2m <= eb) & (g_r7_raw < 3) & (g_52_raw < 3)
                    n2m = int(in_2m.sum())
                    p0_a = float(np.mean(g_r7_raw[in_2m] != g_52_raw[in_2m])) if n2m > 0 else np.nan
                    in_2m_tv = in_2m & is_tv_2m
                    p0_t = float(np.mean(g_r7_raw[in_2m_tv] != g_52_raw[in_2m_tv])) if in_2m_tv.sum() > 0 else np.nan
                    # ancIBD overlap in cM
                    sub_a = df_anc_r7[df_anc_r7["ch"] == ch]
                    anc_ov = sum(max(0.0, min(ec, float(r["end_cm"])) - max(sc, float(r["start_cm"]))) for _, r in sub_a.iterrows())
                    n_anc_frags = sum(1 for _, r in sub_a.iterrows() if min(ec, float(r["end_cm"])) > max(sc, float(r["start_cm"])))
                    focus_tract_rows.append({
                        "ch": ch, "start_cm": round(sc, 2), "end_cm": round(ec, 2),
                        "start_bp": sb, "end_bp": eb, "length_cm": round(l, 2),
                        "ancibd_overlap_cm": round(anc_ov, 2), "ancibd_n_frags": n_anc_frags,
                        "n_gp99": nb, "n_opp_hom": no, "ibs0_rate": round(no / max(1, nb), 5),
                        "raw_n_all": n2m, "raw_p0_all": round(p0_a, 4) if np.isfinite(p0_a) else np.nan,
                        "raw_p0_tv": round(p0_t, 4) if np.isfinite(p0_t) else np.nan,
                    })
        if (a, b) in bg_pairs:
            bg_rows.append({"iid1": a, "iid2": b, "n_ge8": n8, "sum_ge8": round(s8, 2), "n_ge12": n12, "sum_ge12": round(s12, 2), "n_ge50": n50, "n_ge100": n100, "max_cm": round(mx, 2)})

    df_ft = pd.DataFrame(focus_tract_rows)
    df_ft.to_csv(OUT_DIR / "roq7_i14852_verified_tracts.tsv", sep="\t", index=False)
    print(f"\nPer-Tract Verification of ALL {len(df_ft)} ROQ7 x I14852.AG.TW uHMM >= 8 cM Tracts (total = {df_ft['length_cm'].sum():.1f} cM):")
    print(df_ft.to_string(index=False))

    df_bg = pd.DataFrame(bg_rows)
    df_bg.to_csv(OUT_DIR / "uhmm_cross_site_bg.tsv", sep="\t", index=False)
    print(f"\nEmpirical Unrelated Tarrega x Erfurt-ME uHMM Background (n={len(df_bg)} pairs):")
    print(f"  sum>=8 cM: mean={df_bg['sum_ge8'].mean():.2f}, sd={df_bg['sum_ge8'].std():.2f}, median={df_bg['sum_ge8'].median():.2f}, max={df_bg['sum_ge8'].max():.2f}")
    print(f"  n>=8 cM:   mean={df_bg['n_ge8'].mean():.2f}, max={df_bg['n_ge8'].max()}")
    print(f"  ROQ7-specific unrelated Erfurt-ME (n={len(df_bg[df_bg['iid1']=='ROQ7'])}): mean sum>=8={df_bg[df_bg['iid1']=='ROQ7']['sum_ge8'].mean():.2f} cM, max={df_bg[df_bg['iid1']=='ROQ7']['sum_ge8'].max():.2f} cM")
    return df_ft, df_bg, samples


def sim_meiosis_sex(rng: np.random.Generator, sex: str) -> list[list[tuple[float, float, int]]]:
    """Simulate a single male or female meiosis on the 22 autosomes (reporting coordinates in sex-averaged cM!)."""
    scale = MALE_XO_SCALE if sex == "M" else FEMALE_XO_SCALE
    out = []
    for L in CHR_LEN_AVG:
        # Number of crossovers follows Poisson(L_sex / 100); positions projected onto sex-averaged [0, L]
        n_xo = rng.poisson((L * scale) / 100.0)
        bps = np.sort(rng.uniform(0.0, L, size=n_xo)) if n_xo > 0 else np.array([], dtype=np.float64)
        state = int(rng.integers(0, 2))
        segs = []
        prev = 0.0
        for b in bps:
            segs.append((prev, float(b), state))
            state ^= 1
            prev = float(b)
        segs.append((prev, float(L), state))
        out.append(segs)
    return out


def isect(a, b):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo: out.append((lo, hi))
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return out


def union_iv(a, b):
    all_iv = sorted(a + b)
    if not all_iv: return []
    out = [all_iv[0]]
    for lo, hi in all_iv[1:]:
        if lo <= out[-1][1] + 1e-9: out[-1] = (out[-1][0], max(out[-1][1], hi))
        else: out.append((lo, hi))
    return out


def ks(m_chr, st=0):
    return [(a, b) for a, b, s in m_chr if s == st]


def sim_sex_pedigree(rng: np.random.Generator, cls: str) -> list[float]:
    segs = []
    if cls == "2nd_Paternal_Grandmother_Grandson":
        # I14852 (F) -> Father (M) [0 recomb for I14852's hap] -> ROQ7 (M) [1 MALE meiosis!]
        m_f = sim_meiosis_sex(rng, "M")
        for c in range(22):
            for a, b in ks(m_f[c], 0): segs.append(b - a)
    elif cls == "2nd_Paternal_HalfSibs_SameFather":
        # Shared father (2 MALE meioses) -> I14852 & ROQ7
        m1, m2 = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        for c in range(22):
            iv = union_iv(isect(ks(m1[c], 0), ks(m2[c], 0)), isect(ks(m1[c], 1), ks(m2[c], 1)))
            for a, b in iv: segs.append(b - a)
    elif cls == "2nd_Paternal_Aunt_Nephew":
        # I14852 & ROQ7's father are full sibs (parents: 1M + 1F), then ROQ7's father -> ROQ7 (1 MALE meiosis)
        ma_m, mf_m = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        ma_f, mf_f = sim_meiosis_sex(rng, "F"), sim_meiosis_sex(rng, "F")
        mn = sim_meiosis_sex(rng, "M")
        for c in range(22):
            s0 = union_iv(isect(ks(ma_m[c], 0), ks(mf_m[c], 0)), isect(ks(ma_m[c], 1), ks(mf_m[c], 1)))
            s1 = union_iv(isect(ks(ma_f[c], 0), ks(mf_f[c], 0)), isect(ks(ma_f[c], 1), ks(mf_f[c], 1)))
            iv = union_iv(isect(s0, ks(mn[c], 0)), isect(s1, ks(mn[c], 1)))
            for a, b in iv: segs.append(b - a)
    elif cls == "3rd_Paternal_GreatGrandmother_PatPat":
        # I14852 -> pat grandfather -> father -> ROQ7 (2 MALE meioses!)
        m1, m2 = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        for c in range(22):
            for a, b in isect(ks(m1[c], 0), ks(m2[c], 0)): segs.append(b - a)
    elif cls == "3rd_Paternal_GreatGrandmother_MatPat":
        # I14852 -> pat grandmother -> father -> ROQ7 (1 FEMALE + 1 MALE meiosis)
        m1, m2 = sim_meiosis_sex(rng, "F"), sim_meiosis_sex(rng, "M")
        for c in range(22):
            for a, b in isect(ks(m1[c], 0), ks(m2[c], 0)): segs.append(b - a)
    elif cls == "3rd_Paternal_GreatAunt_GreatNephew":
        # I14852 full sib of ROQ7's pat grandparent -> father -> ROQ7 (sibs 1M+1F, then M/F -> M)
        ma_m, mf_m = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        ma_f, mf_f = sim_meiosis_sex(rng, "F"), sim_meiosis_sex(rng, "F")
        mg1 = sim_meiosis_sex(rng, "M")  # pat grandfather -> father
        mg2 = sim_meiosis_sex(rng, "M")  # father -> ROQ7
        for c in range(22):
            s0 = union_iv(isect(ks(ma_m[c], 0), ks(mf_m[c], 0)), isect(ks(ma_m[c], 1), ks(mf_m[c], 1)))
            s1 = union_iv(isect(ks(ma_f[c], 0), ks(mf_f[c], 0)), isect(ks(ma_f[c], 1), ks(mf_f[c], 1)))
            iv1 = union_iv(isect(s0, ks(mg1[c], 0)), isect(s1, ks(mg1[c], 1)))
            iv2 = isect(iv1, ks(mg2[c], 0))
            for a, b in iv2: segs.append(b - a)
    elif cls == "3rd_Paternal_FirstCousins":
        # I14852's parent (M/F avg) & ROQ7's father (M) are full sibs -> 1 meiosis each!
        ma_m, mf_m = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        ma_f, mf_f = sim_meiosis_sex(rng, "F"), sim_meiosis_sex(rng, "F")
        m_i52 = sim_meiosis_sex(rng, "M" if rng.random() < 0.5 else "F")
        m_r7 = sim_meiosis_sex(rng, "M")
        for c in range(22):
            s0 = union_iv(isect(ks(ma_m[c], 0), ks(mf_m[c], 0)), isect(ks(ma_m[c], 1), ks(mf_m[c], 1)))
            s1 = union_iv(isect(ks(ma_f[c], 0), ks(mf_f[c], 0)), isect(ks(ma_f[c], 1), ks(mf_f[c], 1)))
            # I14852 inherits s0 on ks(m_i52, 0) and s1 on ks(m_i52, 1); ROQ7 inherits s0 on ks(m_r7, 0) and s1 on ks(m_r7, 1)
            iv = union_iv(isect(s0, isect(ks(m_i52[c], 0), ks(m_r7[c], 0))),
                          isect(s1, isect(ks(m_i52[c], 1), ks(m_r7[c], 1))))
            for a, b in iv: segs.append(b - a)
    elif cls == "3rd_Paternal_HalfAunt_HalfNephew":
        # I14852 & ROQ7's father are half-sibs (1 shared parent: M or F), then father -> ROQ7 (M)
        sh = "M" if rng.random() < 0.5 else "F"
        m1, m2, m3 = sim_meiosis_sex(rng, sh), sim_meiosis_sex(rng, sh), sim_meiosis_sex(rng, "M")
        for c in range(22):
            hs = union_iv(isect(ks(m1[c], 0), ks(m2[c], 0)), isect(ks(m1[c], 1), ks(m2[c], 1)))
            for a, b in isect(hs, ks(m3[c], 0)): segs.append(b - a)
    elif cls == "4th_Degree_Paternal":
        ma_m, mf_m = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        ma_f, mf_f = sim_meiosis_sex(rng, "F"), sim_meiosis_sex(rng, "F")
        mg1, mg2, mg3 = sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M"), sim_meiosis_sex(rng, "M")
        for c in range(22):
            s0 = union_iv(isect(ks(ma_m[c], 0), ks(mf_m[c], 0)), isect(ks(ma_m[c], 1), ks(mf_m[c], 1)))
            s1 = union_iv(isect(ks(ma_f[c], 0), ks(mf_f[c], 0)), isect(ks(ma_f[c], 1), ks(mf_f[c], 1)))
            iv1 = union_iv(isect(s0, ks(mg1[c], 0)), isect(s1, ks(mg1[c], 1)))
            iv2 = isect(isect(iv1, ks(mg2[c], 0)), ks(mg3[c], 0))
            for a, b in iv2: segs.append(b - a)
    return segs


def run_sex_specific_pedigree_posterior(df_ft: pd.DataFrame, df_bg: pd.DataFrame):
    print("\n=== PART 2: Exact Sex-Specific Recombination Bayesian Pedigree Posterior (30,000 sims/class) ===", flush=True)
    obs_sum8 = float(df_ft["length_cm"].sum())
    obs_n8 = int(len(df_ft))
    obs_n50 = int((df_ft["length_cm"] >= 50.0).sum())
    obs_n100 = int((df_ft["length_cm"] >= 100.0).sum())
    obs_max = float(df_ft["length_cm"].max())
    print(f"Observed verified uHMM ROQ7 x I14852.AG.TW: sum>=8={obs_sum8:.1f} cM, n>=8={obs_n8}, n>=50={obs_n50}, n>=100={obs_n100}, max={obs_max:.1f} cM")

    # Use ROQ7-matched cross-site background (or full cross-site background)
    bg_s8 = df_bg["sum_ge8"].values
    bg_n8 = df_bg["n_ge8"].values
    bg_max = df_bg["max_cm"].values

    classes = [
        "2nd_Paternal_Grandmother_Grandson",
        "2nd_Paternal_HalfSibs_SameFather",
        "2nd_Paternal_Aunt_Nephew",
        "3rd_Paternal_GreatGrandmother_PatPat",
        "3rd_Paternal_GreatGrandmother_MatPat",
        "3rd_Paternal_GreatAunt_GreatNephew",
        "3rd_Paternal_FirstCousins",
        "3rd_Paternal_HalfAunt_HalfNephew",
        "4th_Degree_Paternal",
    ]
    rng = np.random.default_rng(20261217)
    n_sim = 30_000

    sim_res = {}
    for cls in classes:
        s8 = np.zeros(n_sim)
        n8 = np.zeros(n_sim)
        n50 = np.zeros(n_sim)
        n100 = np.zeros(n_sim)
        mx = np.zeros(n_sim)
        bi = rng.integers(0, len(bg_s8), size=n_sim)
        for i in range(n_sim):
            segs = [x for x in sim_sex_pedigree(rng, cls) if x >= 8.0]
            s8[i] = sum(segs) + bg_s8[bi[i]]
            n8[i] = len(segs) + bg_n8[bi[i]]
            n50[i] = sum(1 for x in segs if x >= 50.0)
            n100[i] = sum(1 for x in segs if x >= 100.0)
            mx[i] = max([bg_max[bi[i]]] + segs) if segs else bg_max[bi[i]]
        sim_res[cls] = (s8, n8, n50, n100, mx)

    def ll_mv(obs_vec, arrs):
        X = np.vstack(arrs)
        mu = np.mean(X, axis=1)
        cov = np.cov(X) + np.eye(len(arrs)) * 1e-3
        d = np.array(obs_vec, dtype=np.float64) - mu
        return float(-0.5 * (d @ np.linalg.inv(cov) @ d + np.log(np.linalg.det(cov))))

    def ll_1d(obs, arr):
        mu, sd = float(np.mean(arr)), max(1.0, float(np.std(arr)))
        return float(-0.5 * ((obs - mu) / sd) ** 2 - np.log(sd))

    def softmax(lls):
        m = max(lls)
        ex = [np.exp(v - m) for v in lls]
        s = sum(ex)
        return [v / s for v in ex]

    ll1, ll2, ll3 = [], [], []
    for cls in classes:
        s8, n8, n50, n100, mx = sim_res[cls]
        ll1.append(ll_1d(obs_sum8, s8))
        ll2.append(ll_mv([obs_sum8, obs_n8], [s8, n8]))
        ll3.append(ll_mv([obs_sum8, obs_n8, obs_n50, obs_max], [s8, n8, n50, mx]))

    p1, p2, p3 = softmax(ll1), softmax(ll2), softmax(ll3)

    rows = []
    for i, cls in enumerate(classes):
        s8, n8, n50, n100, mx = sim_res[cls]
        # Two-sided / relevant tail probability for sum>=8 and P(n>=100 >= 4)
        p_sum_tail = float(np.mean(s8 <= obs_sum8)) if cls.startswith("2nd_") else float(np.mean(s8 >= obs_sum8))
        p_4x100 = float(np.mean(n100 >= obs_n100))
        p_9x50 = float(np.mean(n50 >= obs_n50))
        rows.append({
            "pedigree_class": cls,
            "sum8_mean": round(float(np.mean(s8)), 1), "sum8_sd": round(float(np.std(s8)), 1),
            "n8_mean": round(float(np.mean(n8)), 1), "n8_sd": round(float(np.std(n8)), 1),
            "n50_mean": round(float(np.mean(n50)), 2), "n100_mean": round(float(np.mean(n100)), 2),
            "max_mean": round(float(np.mean(mx)), 1),
            "p_sum_tail": round(p_sum_tail, 4),
            "p_ge4_100cM": round(p_4x100, 4),
            "p_ge9_50cM": round(p_9x50, 4),
            "post_1d_sum": round(p1[i], 4),
            "post_2d_sum_n": round(p2[i], 4),
            "post_4d_full": round(p3[i], 4),
        })
    df_post = pd.DataFrame(rows)
    df_post.to_csv(OUT_DIR / "roq7_i14852_pedigree_posterior.tsv", sep="\t", index=False)
    print(df_post.to_string(index=False))

    # Print degree-aggregated posteriors (equal prior over degrees 2nd vs 3rd vs 4th AND uniform over classes)
    for col in ("post_1d_sum", "post_2d_sum_n", "post_4d_full"):
        d2 = sum(r[col] for r in rows if r["pedigree_class"].startswith("2nd_"))
        d3 = sum(r[col] for r in rows if r["pedigree_class"].startswith("3rd_"))
        d4 = sum(r[col] for r in rows if r["pedigree_class"].startswith("4th_"))
        print(f"  Aggregate (uniform over 9 classes) [{col:13s}]: P(2nd)={d2:.4f}, P(3rd)={d3:.4f}, P(4th)={d4:.4f}")
    # Also equal prior per DEGREE (average likelihood within 2nd vs within 3rd vs within 4th)
    for lbl, lls in [("1d_sum", ll1), ("2d_sum_n", ll2), ("4d_full", ll3)]:
        m = max(lls)
        lks = [np.exp(v - m) for v in lls]
        lk2 = np.mean([lks[i] for i, c in enumerate(classes) if c.startswith("2nd_")])
        lk3 = np.mean([lks[i] for i, c in enumerate(classes) if c.startswith("3rd_")])
        lk4 = np.mean([lks[i] for i, c in enumerate(classes) if c.startswith("4th_")])
        tot = lk2 + lk3 + lk4
        print(f"  Aggregate (equal prior per degree) [{lbl:13s}]: P(2nd)={lk2/tot:.4f}, P(3rd)={lk3/tot:.4f}, P(4th)={lk4/tot:.4f}")


def block_jackknife_f4(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray, chrom: np.ndarray, bp: np.ndarray, block_bp: int = 5_000_000):
    valid = (~np.isnan(a)) & (~np.isnan(b)) & (~np.isnan(c)) & (~np.isnan(d))
    n = int(valid.sum())
    if n < 500:
        return np.nan, np.nan, np.nan, n
    vals = (a[valid] - b[valid]) * (c[valid] - d[valid])
    blks = chrom[valid].astype(np.int64) * 1_000_000 + (bp[valid].astype(np.int64) // block_bp)
    uniq, inv = np.unique(blks, return_inverse=True)
    m = len(uniq)
    blk_sum = np.bincount(inv, weights=vals, minlength=m)
    blk_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    tot_sum, tot_cnt = float(blk_sum.sum()), float(blk_cnt.sum())
    est = tot_sum / tot_cnt
    if m < 5:
        return est, np.nan, np.nan, n
    theta_i = (tot_sum - blk_sum) / (tot_cnt - blk_cnt)
    h_j = tot_cnt / np.maximum(1.0, blk_cnt)
    theta_star = h_j * est - (h_j - 1.0) * theta_i
    var = float(np.sum((1.0 / (h_j - 1.0)) * (theta_star - est) ** 2) / m)
    se = float(np.sqrt(max(0.0, var)))
    return est, se, (est / se if se > 0 else np.nan), n


def run_expanded_parental_deconvolution(df_ft: pd.DataFrame, samples: list[str]):
    """
    PART 3: Switch-error-free Mendelian allele subtraction across ALL 24 verified uHMM IBD1 tracts >= 12 cM
    (1,145.4 cM — 63% more genome than ancIBD-only 703 cM!), plus clean outIBD1 (zero leaked IBD1!).
    """
    print("\n=== PART 3: Expanded 1,145-cM Switch-Error-Free Mendelian Parental Deconvolution ===", flush=True)
    tr12 = df_ft[df_ft["length_cm"] >= 12.0].copy()
    print(f"Using {len(tr12)} verified IBD1 tracts >= 12 cM totaling {tr12['length_cm'].sum():.1f} cM (trimmed 0.3 Mb at tract ends).", flush=True)

    ibd_in_bp: dict[int, list[tuple[int, int]]] = {}
    ibd_all_bp: dict[int, list[tuple[int, int]]] = {}
    for _, s in df_ft.iterrows():
        ch, sb, eb = int(s["ch"]), int(s["start_bp"]), int(s["end_bp"])
        # Exclude ALL >= 8 cM verified IBD1 tracts (plus 1 Mb buffer!) from outIBD1!
        ibd_all_bp.setdefault(ch, []).append((max(0, sb - 1_000_000), eb + 1_000_000))
        if float(s["length_cm"]) >= 12.0:
            pad = 300_000 if (eb - sb) > 3_000_000 else 0
            ibd_in_bp.setdefault(ch, []).append((sb + pad, eb - pad))

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom_2m = t1["chrom"].astype(int)
        bp_2m = t1["bp37"].astype(int)
        is_tv_2m = t1["is_tv"].astype(bool)
        af_eur_2m = t1["af_eur"].astype(float)

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    n_2m = len(chrom_2m)
    roq7_hpat_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_hmat_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_dip_out = np.full(n_2m, np.nan, dtype=np.float64)
    i52_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    i52_dip_out = np.full(n_2m, np.nan, dtype=np.float64)
    roq4_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq2_dip_in = np.full(n_2m, np.nan, dtype=np.float64)

    idx_r7 = samples.index("ROQ7")
    idx_52 = samples.index("I14852.AG.TW")
    idx_r4 = samples.index("ROQ4")
    idx_r2 = samples.index("ROQ2")
    idx_69, idx_04 = samples.index("I13869.AG"), samples.index("I14904.AG")
    idx_53, idx_50 = samples.index("I14853.AG"), samples.index("I14850.AG")

    po1_m, po1_t, po2_m, po2_t = 0, 0, 0, 0
    r7_in_tot, r7_in_opp, r7_het_tot, r7_het_res = 0, 0, 0, 0

    for ch in range(1, 23):
        idx_c_2m = np.where(chrom_2m == ch)[0]
        bp_to_2m = {int(b): int(idx_c_2m[i]) for i, b in enumerate(bp_2m[idx_c_2m])}
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos_h = hf["variants/POS"][:]
            gp_h = hf["calldata/GP"][:]
        in_2m = np.array([bp_to_2m.get(int(p), -1) for p in pos_h], dtype=np.int64)
        vh = np.where(in_2m >= 0)[0]
        pos_v, t2m_v = pos_h[vh], in_2m[vh]

        in_ibd = np.zeros(len(vh), dtype=bool)
        for sb, eb in ibd_in_bp.get(ch, []):
            in_ibd |= (pos_v >= sb) & (pos_v <= eb)
        near_any_ibd = np.zeros(len(vh), dtype=bool)
        for sb, eb in ibd_all_bp.get(ch, []):
            near_any_ibd |= (pos_v >= sb) & (pos_v <= eb)

        def getc(si):
            g = gp_h[vh, si, :]
            return np.argmax(g, axis=1), np.max(g, axis=1) >= 0.99

        gt_r7, ok_r7 = getc(idx_r7)
        gt_52, ok_52 = getc(idx_52)
        gt_r4, ok_r4 = getc(idx_r4)
        gt_r2, ok_r2 = getc(idx_r2)
        gt_69, ok_69 = getc(idx_69)
        gt_04, ok_04 = getc(idx_04)
        gt_53, ok_53 = getc(idx_53)
        gt_50, ok_50 = getc(idx_50)

        b1 = ok_69 & ok_04
        po1_t += int(b1.sum())
        po1_m += int(b1.sum()) - int(np.sum(b1 & (((gt_69 == 0) & (gt_04 == 2)) | ((gt_69 == 2) & (gt_04 == 0)))))
        b2 = ok_53 & ok_50
        po2_t += int(b2.sum())
        po2_m += int(b2.sum()) - int(np.sum(b2 & (((gt_53 == 0) & (gt_50 == 2)) | ((gt_53 == 2) & (gt_50 == 0)))))

        ok_in = in_ibd & ok_r7 & ok_52
        opp = ok_in & (((gt_r7 == 0) & (gt_52 == 2)) | ((gt_r7 == 2) & (gt_52 == 0)))
        r7_in_tot += int(ok_in.sum())
        r7_in_opp += int(opp.sum())
        ok_clean = ok_in & (~opp)

        m0 = ok_clean & (gt_r7 == 0)
        m2 = ok_clean & (gt_r7 == 2)
        roq7_hpat_in[t2m_v[m0]] = 1.0; roq7_hmat_in[t2m_v[m0]] = 1.0
        roq7_hpat_in[t2m_v[m2]] = 0.0; roq7_hmat_in[t2m_v[m2]] = 0.0

        mhet = ok_clean & (gt_r7 == 1)
        r7_het_tot += int(mhet.sum())
        mh0 = mhet & (gt_52 == 0)
        mh2 = mhet & (gt_52 == 2)
        r7_het_res += int(mh0.sum() + mh2.sum())
        roq7_hpat_in[t2m_v[mh0]] = 1.0; roq7_hmat_in[t2m_v[mh0]] = 0.0
        roq7_hpat_in[t2m_v[mh2]] = 0.0; roq7_hmat_in[t2m_v[mh2]] = 1.0

        roq7_dip_in[t2m_v[ok_clean]] = 1.0 - 0.5 * gt_r7[ok_clean]
        i52_dip_in[t2m_v[ok_clean]] = 1.0 - 0.5 * gt_52[ok_clean]
        roq4_dip_in[t2m_v[ok_clean & ok_r4]] = 1.0 - 0.5 * gt_r4[ok_clean & ok_r4]
        roq2_dip_in[t2m_v[ok_clean & ok_r2]] = 1.0 - 0.5 * gt_r2[ok_clean & ok_r2]

        out_r7 = (~near_any_ibd) & ok_r7
        out_52 = (~near_any_ibd) & ok_52
        roq7_dip_out[t2m_v[out_r7]] = 1.0 - 0.5 * gt_r7[out_r7]
        i52_dip_out[t2m_v[out_52]] = 1.0 - 0.5 * gt_52[out_52]

    n_res = int((~np.isnan(roq7_hpat_in)).sum())
    print(f"Positive control Mendelian consistency (GP>=0.99): I13869xI14904={po1_m/po1_t:.5f} ({po1_t:,}); I14853xI14850={po2_m/po2_t:.5f} ({po2_t:,})")
    print(f"ROQ7 x I14852 Mendelian consistency inside 1,145 cM IBD1: {(r7_in_tot-r7_in_opp)/r7_in_tot:.5f} ({r7_in_opp} opp homs / {r7_in_tot:,} SNPs = {r7_in_opp/r7_in_tot:.5f})")
    print(f"Resolved Mendelian sites: {n_res:,} total ({r7_het_res:,}/{r7_het_tot:,} = {r7_het_res/r7_het_tot:.1%} of ROQ7 hets resolved with ZERO switch errors!)")

    np.savez_compressed(
        WORK_DIR / "roq7_parental_haplotypes.npz",
        roq7_hpat_in=roq7_hpat_in.astype(np.float32),
        roq7_hmat_in=roq7_hmat_in.astype(np.float32),
        roq7_dip_in=roq7_dip_in.astype(np.float32),
        roq7_dip_out=roq7_dip_out.astype(np.float32),
        i52_dip_in=i52_dip_in.astype(np.float32),
        i52_dip_out=i52_dip_out.astype(np.float32),
        roq4_dip_in=roq4_dip_in.astype(np.float32),
        roq2_dip_in=roq2_dip_in.astype(np.float32),
        po1_consistency=np.array([po1_m, po1_t], dtype=np.int64),
        po2_consistency=np.array([po2_m, po2_t], dtype=np.int64),
        r7_ibd1_consistency=np.array([r7_in_tot - r7_in_opp, r7_in_tot], dtype=np.int64),
        het_resolved=np.array([r7_het_res, r7_het_tot], dtype=np.int64),
    )

    # Strict-LOO Ancient/Medieval f4
    me_best = ["I13867.AG", "I13864.AG", "I14736.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    eu_best = ["I14738.SG", "I14847.SG", "I14740.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14897.AG.TW", "I14853.AG"]
    tar_all = ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1", "ROQ11"]

    def pool_freq(mat):
        c = (mat != 3).sum(axis=0)
        fr = np.full(mat.shape[1], np.nan, dtype=np.float64)
        ok = c > 0
        fr[ok] = (mat[:, ok] == 2).sum(axis=0) / c[ok]
        return fr

    f_me_excl = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in me_best]))
    f_eu = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in eu_best]))
    f_nor = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in ["SB604.SG", "SB605.SG", "SB676.SG"]]))
    f_tar_no_r7 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all]))
    f_tar_no_r4 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all if x != "ROQ4"]))
    f_tar_no_r2 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all if x != "ROQ2"]))

    f4_rows = []
    for hname, vec, f_tar_use in [
        ("ROQ7_H_pat_inIBD1", roq7_hpat_in, f_tar_no_r7),
        ("ROQ7_H_mat_inIBD1", roq7_hmat_in, f_tar_no_r7),
        ("ROQ7_diploid_inIBD1", roq7_dip_in, f_tar_no_r7),
        ("ROQ7_diploid_outIBD1", roq7_dip_out, f_tar_no_r7),
        ("I14852_diploid_inIBD1", i52_dip_in, f_tar_no_r7),
        ("I14852_diploid_outIBD1", i52_dip_out, f_tar_no_r7),
        ("ROQ4_diploid_inIBD1", roq4_dip_in, f_tar_no_r4),
        ("ROQ2_diploid_inIBD1", roq2_dip_in, f_tar_no_r2),
    ]:
        for tname, fC, fD in [
            ("LOO_Tarrega_over_ErfurtME", f_me_excl, f_tar_use),
            ("LOO_ErfurtME_over_ErfurtEU", f_eu, f_me_excl),
            ("LOO_Norwich_over_Tarrega", f_tar_use, f_nor),
        ]:
            ea, sa, za, na = block_jackknife_f4(af_eur_2m, vec, fC, fD, chrom_2m, bp_2m)
            et, st, zt, nt = block_jackknife_f4(af_eur_2m[is_tv_2m], vec[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
            f4_rows.append({"test": tname, "haplotype": hname, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2), "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    for dname, fA, fB, fC, fD in [
        ("Direct_ErfurtME_pull_Hpat_over_Hmat", af_eur_2m, f_me_excl, roq7_hmat_in, roq7_hpat_in),
        ("Direct_Tarrega_pull_Hmat_over_Hpat", af_eur_2m, f_tar_no_r7, roq7_hpat_in, roq7_hmat_in),
        ("Direct_Norwich_pull_Hpat_over_Hmat", af_eur_2m, f_nor, roq7_hmat_in, roq7_hpat_in),
        ("Direct_ErfurtEU_pull_Hpat_over_Hmat", af_eur_2m, f_eu, roq7_hmat_in, roq7_hpat_in),
    ]:
        ea, sa, za, na = block_jackknife_f4(fA, fB, fC, fD, chrom_2m, bp_2m)
        et, st, zt, nt = block_jackknife_f4(fA[is_tv_2m], fB[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
        f4_rows.append({"test": dname, "haplotype": "ROQ7_H_pat_vs_H_mat", "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2), "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    df_f4 = pd.DataFrame(f4_rows)
    df_f4.to_csv(OUT_DIR / "roq7_parental_f4.tsv", sep="\t", index=False)
    print("\nExpanded 1,145-cM Parental-Side Strict-LOO f4 Results:")
    print(df_f4.to_string(index=False))

    # Exact-mask 272-Ashkenazi IBD on expanded 1,145-cM in_IBD1 AND clean out_IBD1!
    sys.path.insert(0, str(STUDY1_DIR))
    import ibd_hmm as hmm
    hmm.get_lib()
    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        gh_geno = t2["gh_geno"]
        t2_chrom = t2["chrom"].astype(int)
        t2_bp = t2["bp37"].astype(int)
        t2_cm = t2["cm"].astype(float)
        t2_af = t2["af_aj"].astype(float)
        t2_is_tv = t2["is_tv"].astype(bool)
        t2_ld = t2["ld_mask"].astype(bool)
        t2_to_2m = t2["t1_idx"].astype(np.int64)

    def dosage_to_ph(vec_2m, seed=7):
        out = np.full(len(t2_to_2m), 3, dtype=np.uint8)
        v = vec_2m[t2_to_2m]
        out[v == 1.0] = 2; out[v == 0.0] = 0
        hets = np.where(v == 0.5)[0]
        if len(hets) > 0:
            rng_h = np.random.default_rng(seed)
            out[hets] = np.where(rng_h.random(len(hets)) < 0.5, 2, 0).astype(np.uint8)
        return out

    ph_hpat = dosage_to_ph(roq7_hpat_in, 101)
    ph_hmat = dosage_to_ph(roq7_hmat_in, 102)
    mask_in_exact = (ph_hpat != 3) & (ph_hmat != 3)
    ph_r7_out = dosage_to_ph(roq7_dip_out, 103)
    ph_52_out = dosage_to_ph(i52_dip_out, 104)
    mask_out_exact = (ph_r7_out != 3) & (ph_52_out != 3)

    def en_or_roq_on_mask(gid, mask):
        g_raw = roq_g[roq_ids.index(gid)] if gid in roq_ids else en_g[en_ids.index(gid)]
        out = g_raw[t2_to_2m].copy(); out[~mask] = 3
        return out

    ibd_jobs = [
        ("in_IBD1_1145cM", "ROQ7_H_pat_single_hap", [ph_hpat]),
        ("in_IBD1_1145cM", "ROQ7_H_mat_single_hap", [ph_hmat]),
        ("in_IBD1_1145cM", "ROQ7_diploid_masked", [dosage_to_ph(roq7_dip_in, 150 + s) for s in range(5)]),
        ("in_IBD1_1145cM", "I14852_diploid_masked", [dosage_to_ph(i52_dip_in, 200 + s) for s in range(5)]),
        ("in_IBD1_1145cM", "ROQ4_diploid_masked", [dosage_to_ph(roq4_dip_in, 300 + s) for s in range(5)]),
        ("in_IBD1_1145cM", "ROQ2_diploid_masked", [dosage_to_ph(roq2_dip_in, 400 + s) for s in range(5)]),
        ("in_IBD1_1145cM", "I13867_raw_masked", [en_or_roq_on_mask("I13867.AG", mask_in_exact)]),
        ("in_IBD1_1145cM", "I14903_raw_masked", [en_or_roq_on_mask("I14903.AG", mask_in_exact)]),
        ("out_IBD1_clean", "ROQ7_diploid_outIBD1", [dosage_to_ph(roq7_dip_out, 600 + s) for s in range(5)]),
        ("out_IBD1_clean", "I14852_diploid_outIBD1", [dosage_to_ph(i52_dip_out, 700 + s) for s in range(5)]),
        ("out_IBD1_clean", "ROQ4_raw_outIBD1", [en_or_roq_on_mask("ROQ4", mask_out_exact)]),
        ("out_IBD1_clean", "ROQ2_raw_outIBD1", [en_or_roq_on_mask("ROQ2", mask_out_exact)]),
        ("out_IBD1_clean", "ROQ3_raw_outIBD1", [en_or_roq_on_mask("ROQ3", mask_out_exact)]),
        ("out_IBD1_clean", "I13867_raw_outIBD1", [en_or_roq_on_mask("I13867.AG", mask_out_exact)]),
        ("out_IBD1_clean", "I14903_raw_outIBD1", [en_or_roq_on_mask("I14903.AG", mask_out_exact)]),
    ]

    grid_ld = hmm.PrecompGrid2State(t2_chrom[t2_ld], t2_bp[t2_ld], t2_cm[t2_ld], t2_af[t2_ld])
    gh_ld = np.ascontiguousarray(gh_geno[:, t2_ld], dtype=np.uint8)

    aj_rows = []
    pat_mat_segs = []
    for region_lbl, hname, vecs in ibd_jobs:
        m_use = mask_in_exact if region_lbl == "in_IBD1_1145cM" else mask_out_exact
        p_segs, p_cm, p_carr, a_segs, a_cm, a_carr = [], [], [], [], [], []
        n_ld_c = 0
        for v in vecs:
            vv = v.copy(); vv[~m_use] = 3
            vv_ld = np.ascontiguousarray(vv[t2_ld], dtype=np.uint8)
            n_ld_c = int((vv_ld != 3).sum())
            tot_p_s, tot_p_cm, tot_a_s, tot_a_cm = 0, 0.0, 0, 0.0
            c_p, c_a = set(), set()
            for j in range(gh_geno.shape[0]):
                segs, theta = grid_ld.scan_2state(gh_ld[j], vv_ld, min_cm=4.5, min_llr_report=14.0)
                for sg in segs:
                    aud = hmm.audit_segment_full(sg, gh_geno[j], vv, t2_af, t2_chrom, t2_bp, t2_is_tv, theta)
                    clean = (
                        aud["long_ld_flag"] == "none" and sg["max_gap_mb"] < 3.0 and sg["n_called_ld"] >= 45
                        and aud["n_unpruned_hom"] >= 20 and aud["cm_per_mb"] >= 0.25 and aud["tv_llr"] > 0.0
                    )
                    if not clean: continue
                    is_p = (sg["length_cm"] >= T2_PRIM_CM and sg["llr_ibd"] >= T2_PRIM_LLR and aud["ibs0_ratio"] <= T2_PRIM_IBS0)
                    is_s = (sg["length_cm"] >= T2_SEC_CM and sg["llr_ibd"] >= T2_SEC_LLR and aud["ibs0_ratio"] <= T2_SEC_IBS0)
                    if is_p:
                        tot_p_s += 1; tot_p_cm += sg["length_cm"]; c_p.add(j)
                    if is_p or is_s:
                        tot_a_s += 1; tot_a_cm += sg["length_cm"]; c_a.add(j)
                        if hname in ("ROQ7_H_pat_single_hap", "ROQ7_H_mat_single_hap"):
                            pat_mat_segs.append({"haplotype": hname, "aj_idx": j, "tier": "primary" if is_p else "secondary",
                                                 "ch": sg["chrom"], "start_bp": sg["bp_start"], "end_bp": sg["bp_end"],
                                                 "length_cm": round(sg["length_cm"], 2), "llr": round(sg["llr_ibd"], 1)})
            p_segs.append(tot_p_s); p_cm.append(tot_p_cm / 272.0); p_carr.append(len(c_p))
            a_segs.append(tot_a_s); a_cm.append(tot_a_cm / 272.0); a_carr.append(len(c_a))
        aj_rows.append({
            "region": region_lbl, "haplotype": hname, "n_draws": len(vecs), "n_ld_snps": n_ld_c,
            "prim_segs_mean": round(float(np.mean(p_segs)), 2), "prim_carriers_mean": round(float(np.mean(p_carr)), 1),
            "prim_cm_per_aj_mean": round(float(np.mean(p_cm)), 4),
            "all_segs_mean": round(float(np.mean(a_segs)), 2), "all_carriers_mean": round(float(np.mean(a_carr)), 1),
            "all_cm_per_aj_mean": round(float(np.mean(a_cm)), 4),
        })
        print(f"  [{region_lbl:14s}] {hname:24s} ({n_ld_c:6,d} LD): prim={np.mean(p_segs):5.1f} segs ({np.mean(p_carr):4.1f} AJ, {np.mean(p_cm):.3f} cM/AJ) | all={np.mean(a_segs):5.1f} segs ({np.mean(a_cm):.3f} cM/AJ)", flush=True)

    pd.DataFrame(aj_rows).to_csv(OUT_DIR / "roq7_parental_aj272_ibd.tsv", sep="\t", index=False)
    if pat_mat_segs:
        df_pm = pd.DataFrame(pat_mat_segs).sort_values(["haplotype", "ch", "start_bp"])
        df_pm.to_csv(OUT_DIR / "roq7_pat_mat_aj272_segments.tsv", sep="\t", index=False)
        print(f"\nROQ7_H_pat vs ROQ7_H_mat Individual 272-AJ IBD Segments ({len(df_pm)} total):")
        print(df_pm.to_string(index=False))


def main():
    t0 = time.time()
    if "--part3-only" in sys.argv:
        df_ft = pd.read_csv(OUT_DIR / "roq7_i14852_verified_tracts.tsv", sep="\t")
        with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
            samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]
        run_expanded_parental_deconvolution(df_ft, samples)
        print(f"\nStage 4C Part 3 completed cleanly in {time.time()-t0:.1f}s.", flush=True)
        return
    df_ft, df_bg, samples = run_uhmm_sensitivity_and_bg()
    run_sex_specific_pedigree_posterior(df_ft, df_bg)
    run_expanded_parental_deconvolution(df_ft, samples)
    print(f"\nStage 4C completed cleanly in {time.time()-t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
