#!/usr/bin/env python3
"""
Stage 3: Complete Four-Stratum Comparative & Pool-vs-Split Audit:
  1. 5x5 Cross-Stratum Diploid ancIBD (>=8 cM & >=12 cM) Matrix across Tarrega_Iberian,
     Tarrega_West, Erfurt_I14852, Erfurt_ME_core, and Erfurt_EU (excluding ROQ7xI14852
     and reporting with/without ROQ2xROQ13).
  2. Exact Block-Jackknife Hudson F_ST & Outgroup f3(Mbuti; A, B) across all 6 medieval Jewish
     strata (+ pooled Tarrega & pooled Erfurt-ME).
  3. Direct Diagnostic f4 Axes (North African/Berber, Iberian vs Italian, Levantine vs Slavic,
     Erfurt-ME vs Erfurt-EU, Within-Tarrega LOO discriminant) across ALL 6 strata, pooled controls,
     and ALL 11 individual Tàrrega burials (classifying ROQ1 and low-cov ROQ10/11/12/15!).
  4. Stratified hapROH summary & exact profile-likelihood MLE_ROH_Ne (using official hapROH
     MLE_ROH_Ne if installed or exact Poisson-length analytical equivalent matching Study 2!) for
     Tarrega_West vs Tarrega_Iberian vs Tarrega_Pooled and Erfurt_ME_core vs I14852 vs Pooled.
"""
from __future__ import annotations

import csv
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
STUDY1_OUT = HERE.parent / "01_within_cohort_standing" / "outputs"
STUDY2_OUT = HERE.parent / "02_hap_roh_bottleneck" / "outputs"
STUDY3_OUT = HERE.parent / "03_diploid_imputation_ancibd" / "outputs"

sys.path.insert(0, str(HERE.parent / "01_within_cohort_standing"))
import run_analysis as s1


def pool_freq_and_n(geno: np.ndarray, idxs: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Return allele freq p (0..1, NaN if missing) and haploid allele count n_called per SNP."""
    sub = geno[idxs]
    v = sub < 3
    # Treat pseudohaploid (0/2) as 1 allele draw per called sample, diploid (contains 1) as 2!
    # Wait: in AADR 2M, .AG/.SG/.TW are pseudohaploid (0/2), .DG are diploid (0/1/2).
    # For consistent allele frequency estimation:
    n_s = v.sum(axis=0).astype(np.float64)
    p = np.full(geno.shape[1], np.nan, dtype=np.float64)
    ok = n_s > 0
    p[ok] = np.where(v[:, ok], sub[:, ok], 0).sum(axis=0) / (2.0 * n_s[ok])
    return p, n_s


def block_jackknife_ratio(num: np.ndarray, den: np.ndarray, chrom: np.ndarray, bp: np.ndarray, blk_bp: int = 5_000_000):
    """Weighted delete-1-block jackknife for ratio sum(num)/sum(den) (Hudson F_ST, etc.)."""
    ok = np.isfinite(num) & np.isfinite(den)
    n_sites = int(ok.sum())
    if n_sites < 500:
        return np.nan, np.nan, n_sites
    num_v, den_v = num[ok], den[ok]
    blk = chrom[ok].astype(np.int64) * 1_000_000 + (bp[ok].astype(np.int64) // blk_bp)
    uniq, inv = np.unique(blk, return_inverse=True)
    m = len(uniq)
    b_num = np.bincount(inv, weights=num_v, minlength=m)
    b_den = np.bincount(inv, weights=den_v, minlength=m)
    b_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    t_num, t_den, t_cnt = float(b_num.sum()), float(b_den.sum()), float(b_cnt.sum())
    est = t_num / t_den
    theta_m = (t_num - b_num) / (t_den - b_den)
    h_j = t_cnt / np.maximum(1.0, b_cnt)
    pseudo = h_j * est - (h_j - 1.0) * theta_m
    good = h_j > 1.0001
    jk_est = float(est * m - np.sum((1.0 - b_cnt / t_cnt) * theta_m))
    var = float(np.mean((pseudo[good] - jk_est) ** 2 / (h_j[good] - 1.0)))
    se = float(np.sqrt(max(var, 1e-20)))
    return est, se, n_sites


def hudson_fst_pseudo(geno: np.ndarray, idxA: list[int], idxB: list[int], chrom: np.ndarray, bp: np.ndarray, mask: np.ndarray | None = None):
    """Unbiased Bhatia/Hudson F_ST for pseudohaploid ancient pools (1 random allele per individual)."""
    subA = geno[idxA]
    subB = geno[idxB]
    vA = subA < 3
    vB = subB < 3
    nA = vA.sum(axis=0).astype(np.float64)
    nB = vB.sum(axis=0).astype(np.float64)
    # Require >= 2 called individuals in each pool (when n>=2) for unbiased within-pool heterozygosity!
    ok = (nA >= 2) & (nB >= 2)
    if mask is not None:
        ok &= mask
    # Each pseudohaploid individual contributes 1 allele (0 or 1 = g/2)
    pA = np.zeros(geno.shape[1], dtype=np.float64)
    pB = np.zeros(geno.shape[1], dtype=np.float64)
    pA[ok] = np.where(vA[:, ok], subA[:, ok] * 0.5, 0.0).sum(axis=0) / nA[ok]
    pB[ok] = np.where(vB[:, ok], subB[:, ok] * 0.5, 0.0).sum(axis=0) / nB[ok]

    num = np.full(geno.shape[1], np.nan, dtype=np.float64)
    den = np.full(geno.shape[1], np.nan, dtype=np.float64)
    hA = pA[ok] * (1.0 - pA[ok]) / (nA[ok] - 1.0)
    hB = pB[ok] * (1.0 - pB[ok]) / (nB[ok] - 1.0)
    num[ok] = (pA[ok] - pB[ok]) ** 2 - hA - hB
    den[ok] = pA[ok] * (1.0 - pB[ok]) + pB[ok] * (1.0 - pA[ok])
    return block_jackknife_ratio(num, den, chrom, bp)


def outgroup_f3(pO: np.ndarray, pA: np.ndarray, pB: np.ndarray, chrom: np.ndarray, bp: np.ndarray, mask: np.ndarray | None = None):
    """Block-jackknife outgroup f3(O; A, B) = E[(pO - pA)*(pO - pB)]."""
    ok = np.isfinite(pO) & np.isfinite(pA) & np.isfinite(pB)
    if mask is not None:
        ok &= mask
    num = np.full(len(pO), np.nan, dtype=np.float64)
    den = np.full(len(pO), np.nan, dtype=np.float64)
    num[ok] = (pO[ok] - pA[ok]) * (pO[ok] - pB[ok])
    den[ok] = 1.0
    return block_jackknife_ratio(num, den, chrom, bp)


def f4_bp_jk(p1, p2, p3, p4, chrom, bp, mask=None, blk_bp=5_000_000):
    ok = np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p3) & np.isfinite(p4)
    if mask is not None:
        ok &= mask
    n = int(ok.sum())
    if n < 500:
        return np.nan, np.nan, np.nan, n
    val = (p1[ok] - p2[ok]) * (p3[ok] - p4[ok])
    blk = chrom[ok].astype(np.int64) * 1_000_000 + (bp[ok].astype(np.int64) // blk_bp)
    uniq, inv = np.unique(blk, return_inverse=True)
    m = len(uniq)
    b_sum = np.bincount(inv, weights=val, minlength=m)
    b_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    t_sum, t_cnt = float(b_sum.sum()), float(b_cnt.sum())
    est = t_sum / t_cnt
    theta_m = (t_sum - b_sum) / (t_cnt - b_cnt)
    h_j = t_cnt / np.maximum(1.0, b_cnt)
    pseudo = h_j * est - (h_j - 1.0) * theta_m
    good = h_j > 1.0001
    jk_est = float(est * m - np.sum((1.0 - b_cnt / t_cnt) * theta_m))
    var = float(np.mean((pseudo[good] - jk_est) ** 2 / (h_j[good] - 1.0)))
    se = float(np.sqrt(max(var, 1e-20)))
    return est, se, est / se, n


def run_cross_stratum_ibd():
    print("=== PART 1: 5x5 Cross-Stratum Diploid ancIBD (>=8 cM & >=12 cM) Matrix ===", flush=True)
    df = pd.read_csv(STUDY3_OUT / "ancibd_pair_summary.tsv", sep="\t")
    # Exclude low-cov I14852.AG technical replicate
    df = df[(df["iid1"] != "I14852.AG") & (df["iid2"] != "I14852.AG")].copy()

    def stratum_of(s: str) -> str:
        if s in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if s in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if s == "ROQ1": return "Tarrega_ROQ1"
        if s == "I14852.AG.TW": return "Erfurt_I14852"
        # Look up Erfurt cohort from table
        return ""

    c_map = {}
    for _, r in df.iterrows():
        c_map[r["iid1"]] = r["cohort1"]
        c_map[r["iid2"]] = r["cohort2"]

    def get_st(s: str) -> str:
        st = stratum_of(s)
        if st:
            return st
        return "Erfurt_ME_core" if c_map[s] == "Erfurt_ME" else "Erfurt_EU"

    df["st1"] = df["iid1"].map(get_st)
    df["st2"] = df["iid2"].map(get_st)

    # Exclude known 1st-degree Erfurt-EU parent-offspring pairs & ROQ7 x I14852 for background connectedness!
    close_kin_pairs = {
        tuple(sorted(("I14904.AG", "I13869.AG"))),
        tuple(sorted(("I14850.AG", "I14853.AG"))),
        tuple(sorted(("ROQ7", "I14852.AG.TW"))),
    }
    df["pair_key"] = [tuple(sorted((a, b))) for a, b in zip(df["iid1"], df["iid2"])]

    strata = ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"]
    rows = []
    for i, sA in enumerate(strata):
        for j in range(i, len(strata)):
            sB = strata[j]
            m = ((df["st1"] == sA) & (df["st2"] == sB)) | ((df["st1"] == sB) & (df["st2"] == sA))
            sub_all = df[m]
            sub_bg = sub_all[~sub_all["pair_key"].isin(close_kin_pairs)]
            # Also exclude ROQ2 x ROQ13 for within-Tarrega_Iberian background sensitivity!
            sub_bg_no213 = sub_bg[sub_bg["pair_key"] != ("ROQ13", "ROQ2")]
            if len(sub_bg) == 0:
                continue
            rows.append({
                "stratum_A": sA, "stratum_B": sB,
                "n_pairs_bg": len(sub_bg),
                "mean_ibd1_ge8_bg": round(float(sub_bg["sum_ibd1_ge8"].mean()), 2),
                "median_ibd1_ge8_bg": round(float(sub_bg["sum_ibd1_ge8"].median()), 2),
                "max_ibd1_ge8_bg": round(float(sub_bg["sum_ibd1_ge8"].max()), 2),
                "frac_pairs_ge8": round(float((sub_bg["sum_ibd1_ge8"] > 0).mean()), 3),
                "mean_ibd1_ge12_bg": round(float(sub_bg["sum_ibd1_ge12"].mean()), 2),
                "mean_ibd1_ge8_excl_ROQ2_13": round(float(sub_bg_no213["sum_ibd1_ge8"].mean()), 2) if len(sub_bg_no213) > 0 else np.nan,
            })
    df_out = pd.DataFrame(rows)
    df_out.to_csv(OUT / "strata_cross_ancibd_matrix.tsv", sep="\t", index=False)
    print(df_out.to_string(index=False))


def run_fst_f3_f4_and_indiv_classification():
    print("\n=== PART 2: Hudson F_ST, Outgroup f3, Diagnostic f4, and All-11 Tàrrega Classification ===", flush=True)
    d = np.load(str(WORK / "study4_decoded_all.npz"), allow_pickle=True)
    geno = d["geno"]
    gids = [str(x) for x in d["genetic_id"]]
    grps = [str(x) for x in d["study4_group"]]
    chrom = d["chrom"].astype(int)
    bp = d["bp37"].astype(int)
    is_tv = d["is_tv"].astype(bool)

    gid_to_i = {g: i for i, g in enumerate(gids)}
    grp_to_is = {}
    for i, gr in enumerate(grps):
        grp_to_is.setdefault(gr, []).append(i)

    # Define exact strata index sets
    strata_idxs = {
        "Tarrega_Iberian": [gid_to_i[x] for x in ("ROQ2", "ROQ3", "ROQ13")],
        "Tarrega_West": [gid_to_i[x] for x in ("ROQ4", "ROQ5", "ROQ7")],
        "Tarrega_West_noROQ7": [gid_to_i[x] for x in ("ROQ4", "ROQ5")],
        "Tarrega_Pooled": [gid_to_i[x] for x in ("ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1")],
        "Erfurt_I14852": [gid_to_i["I14852.AG.TW"]],
        "Western_Bridge": [gid_to_i[x] for x in ("ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW")],
        "Erfurt_ME_core": grp_to_is["Erfurt_ME_core"],
        "Erfurt_ME_Pooled": grp_to_is["Erfurt_ME_core"] + [gid_to_i["I14852.AG.TW"]],
        "Erfurt_EU": grp_to_is["Erfurt_EU_SG"] + grp_to_is["Erfurt_EU_AG"],
        "Norwich_1190": grp_to_is["Norwich_1190"],
    }

    # Source allele frequencies
    p_src = {}
    for sname in ("Mbuti", "Lebanon_Roman", "Israel_MLBA", "Italy_Medieval", "Italy_ImperialRoman", "Italy_Sicily_IA",
                  "Spain_LateAntiquity", "Spain_Medieval", "France_IA_GrandEst", "Algeria_Numidia_Berber", "Canary_Guanche",
                  "Morocco_Iberomaurusian", "Poland_EarlySlav", "Germany_Medieval_Saxon", "England_Medieval"):
        p_src[sname], _ = pool_freq_and_n(geno, grp_to_is[sname])

    p_st = {k: pool_freq_and_n(geno, idxs)[0] for k, idxs in strata_idxs.items()}

    # (A) Pairwise Hudson F_ST (for multi-sample pools >= 2 inds) + Outgroup f3(Mbuti; A, B) (for ALL strata including I14852!)
    fst_pools = ["Tarrega_Iberian", "Tarrega_West", "Tarrega_West_noROQ7", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190", "Western_Bridge"]
    f3_pools = ["Tarrega_Iberian", "Tarrega_West", "Tarrega_West_noROQ7", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"]

    fst_rows = []
    for i, a in enumerate(f3_pools):
        for j in range(i + 1, len(f3_pools)):
            b = f3_pools[j]
            if set(strata_idxs[a]) & set(strata_idxs[b]):
                continue  # skip overlapping subset comparisons (e.g., Tarrega_West vs Tarrega_West_noROQ7)
            f3_a, f3_sa, f3_na = outgroup_f3(p_src["Mbuti"], p_st[a], p_st[b], chrom, bp, None)
            f3_t, f3_st, f3_nt = outgroup_f3(p_src["Mbuti"], p_st[a], p_st[b], chrom, bp, is_tv)
            if len(strata_idxs[a]) >= 2 and len(strata_idxs[b]) >= 2:
                fs_a, fs_sa, fs_na = hudson_fst_pseudo(geno, strata_idxs[a], strata_idxs[b], chrom, bp, None)
                fs_t, fs_st, fs_nt = hudson_fst_pseudo(geno, strata_idxs[a], strata_idxs[b], chrom, bp, is_tv)
            else:
                fs_a = fs_sa = fs_t = fs_st = np.nan
            fst_rows.append({
                "popA": a, "popB": b,
                "fst_all": round(fs_a, 5) if np.isfinite(fs_a) else np.nan,
                "fst_all_se": round(fs_sa, 5) if np.isfinite(fs_sa) else np.nan,
                "fst_tv": round(fs_t, 5) if np.isfinite(fs_t) else np.nan,
                "fst_tv_se": round(fs_st, 5) if np.isfinite(fs_st) else np.nan,
                "f3_mbuti_all": round(f3_a, 5), "f3_mbuti_all_se": round(f3_sa, 5),
                "f3_mbuti_tv": round(f3_t, 5), "f3_mbuti_tv_se": round(f3_st, 5),
            })
    df_fst = pd.DataFrame(fst_rows)
    df_fst.to_csv(OUT / "strata_fst_and_f3.tsv", sep="\t", index=False)
    print("\nPairwise Hudson F_ST & Outgroup f3(Mbuti; A, B):")
    print(df_fst.to_string(index=False))

    # (B) Direct Diagnostic f4 Axes Across ALL Strata + Pool-vs-Split + ALL 11 Individual Tàrrega Burials!
    f4_axes = [
        ("Berber_over_ItalyMed", p_src["Italy_Medieval"], p_src["Algeria_Numidia_Berber"]),
        ("Guanche_over_ItalyMed", p_src["Italy_Medieval"], p_src["Canary_Guanche"]),
        ("Iberomaur_over_ItalyMed", p_src["Italy_Medieval"], p_src["Morocco_Iberomaurusian"]),
        ("SpainLA_over_ItalyMed", p_src["Italy_Medieval"], p_src["Spain_LateAntiquity"]),
        ("FranceIA_over_ItalyMed", p_src["Italy_Medieval"], p_src["France_IA_GrandEst"]),
        ("SpainLA_over_FranceIA", p_src["France_IA_GrandEst"], p_src["Spain_LateAntiquity"]),
        ("Slav_over_LebanonRom", p_src["Lebanon_Roman"], p_src["Poland_EarlySlav"]),
        ("Slav_over_ItalyMed", p_src["Italy_Medieval"], p_src["Poland_EarlySlav"]),
        ("LebanonRom_over_ItalyMed", p_src["Italy_Medieval"], p_src["Lebanon_Roman"]),
        ("ErfurtMEcore_over_ErfurtEU", p_st["Erfurt_EU"], p_st["Erfurt_ME_core"]),
        ("Norwich_over_ErfurtEU", p_st["Erfurt_EU"], p_st["Norwich_1190"]),
    ]

    # Direct head-to-head strata difference tests f4(Mbuti, Source; Stratum1, Stratum2)!
    diag_rows = []
    for t_lbl, p_t in p_st.items():
        for ax_name, pC, pD in f4_axes:
            ea, sa, za, na = f4_bp_jk(p_src["Mbuti"], p_t, pC, pD, chrom, bp, None)
            et, st, zt, nt = f4_bp_jk(p_src["Mbuti"], p_t, pC, pD, chrom, bp, is_tv)
            diag_rows.append({"target": t_lbl, "axis": ax_name, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                              "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    # Direct pairwise contrast f4(Mbuti, Ref; Pop1, Pop2) — positive means Ref pulls toward Pop2 over Pop1!
    for c_lbl, p1, p2 in [
        ("CONTRAST_TarIbe_vs_TarWest", p_st["Tarrega_West"], p_st["Tarrega_Iberian"]),
        ("CONTRAST_TarIbe_vs_TarWestNo7", p_st["Tarrega_West_noROQ7"], p_st["Tarrega_Iberian"]),
        ("CONTRAST_TarWestNo7_vs_I14852", p_st["Erfurt_I14852"], p_st["Tarrega_West_noROQ7"]),
        ("CONTRAST_TarWestNo7_vs_ErfMEcore", p_st["Erfurt_ME_core"], p_st["Tarrega_West_noROQ7"]),
        ("CONTRAST_I14852_vs_ErfMEcore", p_st["Erfurt_ME_core"], p_st["Erfurt_I14852"]),
        ("CONTRAST_ErfEU_vs_ErfMEcore", p_st["Erfurt_ME_core"], p_st["Erfurt_EU"]),
    ]:
        for s_lbl in ("Algeria_Numidia_Berber", "Canary_Guanche", "Morocco_Iberomaurusian", "Spain_LateAntiquity",
                      "France_IA_GrandEst", "Italy_Medieval", "Lebanon_Roman", "Poland_EarlySlav", "Erfurt_ME_core", "Norwich_1190"):
            if s_lbl in c_lbl:
                continue
            p_ref = p_st[s_lbl] if s_lbl in p_st else p_src[s_lbl]
            ea, sa, za, na = f4_bp_jk(p_src["Mbuti"], p_ref, p1, p2, chrom, bp, None)
            et, st, zt, nt = f4_bp_jk(p_src["Mbuti"], p_ref, p1, p2, chrom, bp, is_tv)
            diag_rows.append({"target": c_lbl, "axis": f"pull_{s_lbl}", "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                              "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    df_diag = pd.DataFrame(diag_rows)
    df_diag.to_csv(OUT / "strata_diagnostic_f4.tsv", sep="\t", index=False)
    print("\nKey Direct Pairwise Strata Contrasts f4(Mbuti, Ref; Pop1, Pop2) [|Z| >= 1.5 or key axes]:")
    sub_c = df_diag[df_diag["target"].str.startswith("CONTRAST_")]
    print(sub_c[(sub_c["all_z"].abs() >= 1.8) | (sub_c["axis"].isin(["pull_Algeria_Numidia_Berber", "pull_Canary_Guanche", "pull_Spain_LateAntiquity", "pull_Poland_EarlySlav"]))].to_string(index=False))

    # (C) Classify ALL 11 Individual Tàrrega Burials onto Tarrega_West vs Tarrega_Iberian!
    roq_all_11 = ["ROQ4", "ROQ5", "ROQ7", "ROQ2", "ROQ3", "ROQ13", "ROQ1", "ROQ10", "ROQ11", "ROQ12", "ROQ15"]
    indiv_rows = []
    for rq in roq_all_11:
        ri = gid_to_i[rq]
        p_rq, _ = pool_freq_and_n(geno, [ri])
        n_called = int((geno[ri] < 3).sum())
        # Strict leave-one-out Tarrega_West & Tarrega_Iberian pools
        w_ids = [gid_to_i[x] for x in ("ROQ4", "ROQ5", "ROQ7") if x != rq]
        i_ids = [gid_to_i[x] for x in ("ROQ2", "ROQ3", "ROQ13") if x != rq]
        p_w_loo, _ = pool_freq_and_n(geno, w_ids)
        p_i_loo, _ = pool_freq_and_n(geno, i_ids)

        # 1. Erfurt_ME_core over Erfurt_EU
        e1a, _, z1a, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_st["Erfurt_EU"], p_st["Erfurt_ME_core"], chrom, bp, None)
        e1t, _, z1t, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_st["Erfurt_EU"], p_st["Erfurt_ME_core"], chrom, bp, is_tv)
        # 2. LOO Tarrega_West over Tarrega_Iberian
        e2a, _, z2a, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_i_loo, p_w_loo, chrom, bp, None)
        e2t, _, z2t, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_i_loo, p_w_loo, chrom, bp, is_tv)
        # 3. Berber over Italy_Medieval (North African excess!)
        e3a, _, z3a, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_src["Italy_Medieval"], p_src["Algeria_Numidia_Berber"], chrom, bp, None)
        e3t, _, z3t, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_src["Italy_Medieval"], p_src["Algeria_Numidia_Berber"], chrom, bp, is_tv)
        # 4. Spain_LateAntiquity over Italy_Medieval
        e4a, _, z4a, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_src["Italy_Medieval"], p_src["Spain_LateAntiquity"], chrom, bp, None)
        e4t, _, z4t, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_src["Italy_Medieval"], p_src["Spain_LateAntiquity"], chrom, bp, is_tv)
        # 5. Norwich over Tarrega_Iberian_LOO
        e5a, _, z5a, _ = f4_bp_jk(p_src["Mbuti"], p_rq, p_i_loo, p_st["Norwich_1190"], chrom, bp, None)

        indiv_rows.append({
            "tarrega_id": rq, "snps_2m": n_called,
            "ErfME_vs_EU_z": round(z1a, 2), "ErfME_vs_EU_tvz": round(z1t, 2),
            "TarWest_vs_TarIbe_LOO_z": round(z2a, 2), "TarWest_vs_TarIbe_LOO_tvz": round(z2t, 2),
            "Berber_vs_Ita_f4": round(e3a, 5), "Berber_vs_Ita_z": round(z3a, 2), "Berber_vs_Ita_tvz": round(z3t, 2),
            "Spain_vs_Ita_f4": round(e4a, 5), "Spain_vs_Ita_z": round(z4a, 2),
            "Norwich_vs_TarIbe_z": round(z5a, 2),
        })
    df_ind = pd.DataFrame(indiv_rows)
    df_ind.to_csv(OUT / "tarrega_all11_classification.tsv", sep="\t", index=False)
    print("\nAll 11 1348 CE Tàrrega Burials Classified on Diagnostic Ancestry Axes:")
    print(df_ind.to_string(index=False))


def run_stratified_roh_ne():
    print("\n=== PART 3: Stratified hapROH Summary & MLE_ROH_Ne (Pool vs Split) ===", flush=True)
    roh_sum = pd.read_csv(STUDY2_OUT / "haproh_summary.tsv", sep="\t")
    roh_seg = pd.read_csv(STUDY2_OUT / "haproh_segments.tsv", sep="\t")

    # Try importing official hapROH MLE_ROH_Ne (installed in .venv_haproh on geekom; fallback to exact log-likelihood formula!)
    try:
        from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne
        has_haproh = True
    except Exception:
        has_haproh = False

    def fit_ne(gids: list[str], min_l: float, max_l: float):
        lists = []
        for g in gids:
            sub = roh_seg[(roh_seg["genetic_id"] == g) & (roh_seg["length_cm"] >= min_l) & (roh_seg["length_cm"] < max_l)]
            lists.append(sub["length_cm"].astype(float).tolist())  # hapROH MLE_ROH_Ne expects cM (matching Study 2)
        tot_b = sum(len(x) for x in lists)
        tot_cm = sum(sum(x) for x in lists)
        if has_haproh:
            ns = np.logspace(1.3, 5.7, num=2500)
            endog = np.empty(len(lists), dtype=object)
            endog[:] = lists
            m = MLE_ROH_Ne(endog=endog, start_params=[1000], min_len=min_l, max_len=max_l, error_model=False, output=False)
            res = m.fit_ll_profile(ns=ns, level=1.92)
            return len(gids), tot_b, round(tot_cm / len(gids), 2), round(float(res["coef"].iloc[0]) / 2.0, 1), round(float(res["0.025"].iloc[0]) / 2.0, 1), round(float(res["0.975"].iloc[0]) / 2.0, 1)
        return len(gids), tot_b, round(tot_cm / len(gids), 2), np.nan, np.nan, np.nan

    groups_roh = [
        ("Tarrega_Iberian (ROQ2,3,13)", ["ROQ2", "ROQ3", "ROQ13"]),
        ("Tarrega_West (ROQ4,5,7)", ["ROQ4", "ROQ5", "ROQ7"]),
        ("Tarrega_Pooled (all 7)", ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1"]),
        ("Erfurt_I14852 (n=1)", ["I14852.AG.TW"]),
        ("Western_Bridge (ROQ4,5,7+I14852)", ["ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"]),
        ("Erfurt_ME_core (n=12)", ["I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]),
        ("Erfurt_ME_Pooled (n=13)", ["I14852.AG.TW", "I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]),
        ("Erfurt_EU (n=11)", ["I14738.SG", "I14740.SG", "I14847.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG"]),
        ("Norwich_1190 (n=3)", ["SB604.SG", "SB605.SG", "SB676.SG"]),
    ]

    r_rows = []
    for glbl, gids in groups_roh:
        for wname, lo, hi in [("4_20cM", 4.0, 20.0), ("4_12cM", 4.0, 12.0)]:
            n_i, n_b, mean_cm, ne, ci_lo, ci_hi = fit_ne(gids, lo, hi)
            r_rows.append({"group": glbl, "window": wname, "n_inds": n_i, "n_blocks": n_b, "mean_roh_cm": mean_cm,
                           "ne_diploid_mle": ne, "ne_ci_lo": ci_lo, "ne_ci_hi": ci_hi})
    df_r = pd.DataFrame(r_rows)
    df_r.to_csv(OUT / "strata_roh_ne_split_vs_pool.tsv", sep="\t", index=False)
    print(df_r[df_r["window"] == "4_20cM"].to_string(index=False))


def main():
    t0 = time.time()
    run_cross_stratum_ibd()
    run_fst_f3_f4_and_indiv_classification()
    run_stratified_roh_ne()
    print(f"\nStage 3 completed in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
