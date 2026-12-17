#!/usr/bin/env python3
"""
Stage 4B: Direct opposite-homozygote (IBS0) chromosome audit, raw un-imputed p0 partition,
coverage-calibrated Bayesian pedigree posterior, strict-LOO parental f4, and exact-mask
272-Ashkenazi IBD for ROQ7_H_pat vs ROQ7_H_mat.

Strictly public datasets only (Tàrrega PRJEB107193, Erfurt PRJEB53475/PRJEB106907,
AADR v66.p1 public arrays, 272 public Gladstein-Hammer Ashkenazi controls).
"""
from __future__ import annotations

import csv
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
H5_DIR = WORK_DIR / "ancibd_h5"

SHARED_DIR = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(Path.home() / "jewish-genetics/shared_public")))
STUDY1_DIR = STUDY_DIR.parent / "01_within_cohort_standing"

AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED_DIR / "aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
TIER2_NPZ = Path(os.environ.get("TIER2_PUBLIC_NPZ", str(AADR_CACHE / "tier2_matched.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))

# Exact Study 1 calibrated thresholds for 272-Ashkenazi IBD HMM
T2_PRIM_CM, T2_PRIM_LLR, T2_PRIM_IBS0 = 5.0, 18.0, 0.62
T2_SEC_CM, T2_SEC_LLR, T2_SEC_IBS0 = 4.5, 14.0, 0.60

# Exact Rutgers / 1000G Phase 3 b37 autosomal genetic lengths (cM)
CHR_LEN_CM = np.array([
    286.27, 268.84, 223.26, 214.54, 204.09, 192.04, 187.22, 168.00,
    166.36, 181.14, 158.22, 174.68, 125.71, 120.20, 141.86, 134.04,
    128.49, 117.71, 107.73, 108.27, 62.79, 74.11,
], dtype=np.float64)


def block_jackknife_f4(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray, chrom: np.ndarray, bp: np.ndarray, block_bp: int = 5_000_000) -> tuple[float, float, float, int]:
    """Compute f4(a, b; c, d) = mean((a-b)*(c-d)) with 5 Mb Busing weighted block jackknife SE and Z."""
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
    tot_sum = float(blk_sum.sum())
    tot_cnt = float(blk_cnt.sum())
    est = tot_sum / tot_cnt
    if m < 5:
        return est, np.nan, np.nan, n
    theta_i = (tot_sum - blk_sum) / (tot_cnt - blk_cnt)
    w_i = blk_cnt / tot_cnt
    h_j = 1.0 / np.maximum(1e-12, w_i)
    theta_j_star = h_j * est - (h_j - 1.0) * theta_i
    var = float(np.sum((1.0 / (h_j - 1.0)) * (theta_j_star - est) ** 2) / m)
    se = float(np.sqrt(max(0.0, var)))
    z = est / se if se > 0 else np.nan
    return est, se, z, n


def run_ibs0_and_gap_audit(df_segs: pd.DataFrame, samples: list[str]):
    """
    Audit A: Direct 5-cM opposite-homozygote (IBS0 at GP>=0.99) scan across all 22 autosomes
    for ROQ7 x I14852.AG.TW and 5 controls, plus exact inter-tract gap diagnosis.
    """
    print("\n=== AUDIT A: Direct Opposite-Homozygote (IBS0 at GP>=0.99) 5-cM Autosomal Scan ===", flush=True)
    audit_pairs = [
        ("ROQ7", "I14852.AG.TW", "focus_TW"),
        ("ROQ7", "I14852.AG", "focus_AG"),
        ("I14850.AG", "I14853.AG", "ctrl_1st_lowcov"),
        ("I14904.AG", "I13869.AG", "ctrl_1st_highcov"),
        ("ROQ2", "ROQ13", "ctrl_4th_tarrega"),
        ("ROQ4", "I14852.AG.TW", "ctrl_unrel_cross1"),
        ("ROQ2", "I14852.AG.TW", "ctrl_unrel_cross2"),
    ]
    pair_idx = [(samples.index(a), samples.index(b), a, b, lbl) for a, b, lbl in audit_pairs]

    # Collect ROQ7 x I14852.AG.TW ancIBD >= 8 cM segments by chromosome
    m_r752 = (
        ((df_segs["iid1"] == "ROQ7") & (df_segs["iid2"] == "I14852.AG.TW")) |
        ((df_segs["iid2"] == "ROQ7") & (df_segs["iid1"] == "I14852.AG.TW"))
    ) & (df_segs["ibd_type"] == "IBD1") & (df_segs["length_cm"] >= 8.0)
    r752_segs = df_segs[m_r752].sort_values(["ch", "start_cm"]).copy()

    win_rows = []
    gap_rows = []
    pair_win_stats = {lbl: {"tot_cm": 0.0, "cm_ibs0_lt010": 0.0, "cm_ibs0_lt015": 0.0, "cm_ibs0_lt020": 0.0, "cm_ibs0_lt025": 0.0, "tot_snps": 0, "tot_opp": 0} for _, _, lbl in audit_pairs}

    # Track low-IBS0 intervals (bp) for ROQ7 x I14852.AG.TW to use in Audit B raw-p0 partition!
    low_ibs0_bp_intervals: dict[int, list[tuple[int, int]]] = {}
    ancibd_bp_intervals: dict[int, list[tuple[int, int]]] = {}
    for _, s in r752_segs.iterrows():
        ancibd_bp_intervals.setdefault(int(s["ch"]), []).append((int(s["start_bp"]), int(s["end_bp"])))

    # Also build IBS0-bridged contiguous tracts for ROQ7 x I14852.AG.TW
    bridged_tracts = []

    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            gp = hf["calldata/GP"][:]  # (L, N, 3)

        # Precompute hard GP>=0.99 calls for unique samples in audit_pairs
        uniq_si = sorted({i for i, j, _, _, _ in pair_idx} | {j for i, j, _, _, _ in pair_idx})
        gt_map, ok_map = {}, {}
        for si in uniq_si:
            g = gp[:, si, :]
            ok_map[si] = np.max(g, axis=1) >= 0.99
            gt_map[si] = np.argmax(g, axis=1)

        ch_segs = r752_segs[r752_segs["ch"] == ch].sort_values("start_cm")

        # 5-cM windows along chromosome
        c_min, c_max = float(cm[0]), float(cm[-1])
        edges = np.arange(np.floor(c_min / 5.0) * 5.0, c_max + 5.0, 5.0)
        for w0, w1 in zip(edges[:-1], edges[1:]):
            in_w = (cm >= w0) & (cm < w1)
            if int(in_w.sum()) < 50:
                continue
            w_len = float(cm[in_w][-1] - cm[in_w][0])
            bp0, bp1 = int(pos[in_w][0]), int(pos[in_w][-1])

            # Overlap with ROQ7 x I14852.AG.TW ancIBD >= 8 cM
            anc_ov = 0.0
            for _, s in ch_segs.iterrows():
                ov = max(0.0, min(w1, float(s["end_cm"])) - max(w0, float(s["start_cm"])))
                anc_ov += ov

            row = {"ch": ch, "win_start_cm": round(w0, 2), "win_end_cm": round(w1, 2), "win_len_cm": round(w_len, 2), "bp_start": bp0, "bp_end": bp1, "ancibd_overlap_cm": round(anc_ov, 2)}
            for ia, ib, a, b, lbl in pair_idx:
                both = in_w & ok_map[ia] & ok_map[ib]
                nb = int(both.sum())
                opp = int(np.sum(both & (((gt_map[ia] == 0) & (gt_map[ib] == 2)) | ((gt_map[ia] == 2) & (gt_map[ib] == 0)))))
                rate = opp / nb if nb > 0 else np.nan
                row[f"n_{lbl}"] = nb
                row[f"opp_{lbl}"] = opp
                row[f"ibs0_{lbl}"] = round(rate, 5) if np.isfinite(rate) else np.nan

                st = pair_win_stats[lbl]
                st["tot_cm"] += w_len
                st["tot_snps"] += nb
                st["tot_opp"] += opp
                if nb >= 100:
                    if rate < 0.010:
                        st["cm_ibs0_lt010"] += w_len
                    if rate < 0.015:
                        st["cm_ibs0_lt015"] += w_len
                        if lbl == "focus_TW":
                            low_ibs0_bp_intervals.setdefault(ch, []).append((bp0, bp1))
                    if rate < 0.020:
                        st["cm_ibs0_lt020"] += w_len
                    if rate < 0.025:
                        st["cm_ibs0_lt025"] += w_len
            win_rows.append(row)

        # Inspect every gap between consecutive ancIBD >= 8 cM segments on this chromosome for ROQ7 x I14852.AG.TW
        ia_f, ib_f = samples.index("ROQ7"), samples.index("I14852.AG.TW")
        seg_list = ch_segs.to_dict("records")
        if seg_list:
            cur_s = float(seg_list[0]["start_cm"])
            cur_e = float(seg_list[0]["end_cm"])
            cur_n = 1
            for k in range(len(seg_list) - 1):
                s1, s2 = seg_list[k], seg_list[k + 1]
                g0, g1 = float(s1["end_cm"]), float(s2["start_cm"])
                g_len = g1 - g0
                in_g = (cm > g0) & (cm < g1)
                both_g = in_g & ok_map[ia_f] & ok_map[ib_f]
                nb_g = int(both_g.sum())
                opp_g = int(np.sum(both_g & (((gt_map[ia_f] == 0) & (gt_map[ib_f] == 2)) | ((gt_map[ia_f] == 2) & (gt_map[ib_f] == 0)))))
                rate_g = opp_g / nb_g if nb_g > 0 else np.nan
                is_ibd1_gap = (nb_g > 0 and rate_g < 0.015) or (g_len < 1.5 and opp_g <= 2)
                verdict = "IBD1_FRAGMENTED_GAP" if is_ibd1_gap else ("AMBIGUOUS_GAP" if (np.isfinite(rate_g) and rate_g < 0.030) else "IBD0_RECOMB_GAP")
                gap_rows.append({
                    "ch": ch,
                    "seg1_end_cm": round(g0, 2), "seg2_start_cm": round(g1, 2),
                    "gap_cm": round(g_len, 2),
                    "n_gp99_snps": nb_g, "n_opp_hom": opp_g,
                    "ibs0_rate": round(rate_g, 5) if np.isfinite(rate_g) else np.nan,
                    "verdict": verdict,
                })
                if is_ibd1_gap:
                    cur_e = float(s2["end_cm"])
                    cur_n += 1
                else:
                    bridged_tracts.append((ch, cur_s, cur_e, cur_e - cur_s, cur_n))
                    cur_s = float(s2["start_cm"])
                    cur_e = float(s2["end_cm"])
                    cur_n = 1
            bridged_tracts.append((ch, cur_s, cur_e, cur_e - cur_s, cur_n))

    df_win = pd.DataFrame(win_rows)
    df_win.to_csv(OUT_DIR / "roq7_i14852_chr_ibs0_audit.tsv", sep="\t", index=False)

    df_gaps = pd.DataFrame(gap_rows)
    df_gaps.to_csv(OUT_DIR / "roq7_i14852_gap_audit.tsv", sep="\t", index=False)

    print("\n5-cM Window IBS0 Summary Across All 22 Autosomes (GP >= 0.99):")
    for _, _, a, b, lbl in pair_idx:
        st = pair_win_stats[lbl]
        mean_ibs0 = st["tot_opp"] / max(1, st["tot_snps"])
        print(f"  {lbl:18s} ({a:12s} x {b:12s}): mean_IBS0={mean_ibs0:.5f} | <1.0%={st['cm_ibs0_lt010']:7.1f} cM | <1.5%={st['cm_ibs0_lt015']:7.1f} cM | <2.0%={st['cm_ibs0_lt020']:7.1f} cM | <2.5%={st['cm_ibs0_lt025']:7.1f} cM (of {st['tot_cm']:.0f} cM)")

    print(f"\nInter-Tract Gap Audit for ROQ7 x I14852.AG.TW ({len(df_gaps)} gaps across all chromosomes):")
    print(df_gaps.to_string(index=False))

    b_lens = [x[3] for x in bridged_tracts]
    b12 = [x for x in b_lens if x >= 12.0]
    b8 = [x for x in b_lens if x >= 8.0]
    print(f"\nIBS0-Bridged Contiguous Tracts (ROQ7 x I14852.AG.TW):")
    print(f"  Raw ancIBD >=8 cM:     {len(r752_segs):2d} tracts, sum = {r752_segs['length_cm'].sum():.2f} cM (max = {r752_segs['length_cm'].max():.2f} cM)")
    print(f"  IBS0-bridged >=8 cM:   {len(b8):2d} tracts, sum = {sum(b8):.2f} cM (max = {max(b8):.2f} cM)")
    print(f"  IBS0-bridged >=12 cM:  {len(b12):2d} tracts, sum = {sum(b12):.2f} cM")
    for ch, s, e, l, nm in bridged_tracts:
        if nm > 1 or l >= 35.0:
            print(f"    chr{ch:2d}: {s:6.2f}-{e:6.2f} cM ({l:5.2f} cM, merged {nm} ancIBD segs)")

    # Check windows OUTSIDE ancIBD >= 8 cM that still have IBS0 < 0.015 (potential missed IBD1!)
    m_missed = (df_win["ancibd_overlap_cm"] == 0.0) & (df_win["n_focus_TW"] >= 100) & (df_win["ibs0_focus_TW"] < 0.015)
    df_missed = df_win[m_missed][["ch", "win_start_cm", "win_end_cm", "win_len_cm", "n_focus_TW", "opp_focus_TW", "ibs0_focus_TW", "ibs0_ctrl_unrel_cross1"]]
    print(f"\nLow-IBS0 (<1.5%) 5-cM Windows with ZERO ancIBD>=8cM Overlap ({len(df_missed)} windows, total = {df_missed['win_len_cm'].sum():.1f} cM):")
    if len(df_missed) > 0:
        print(df_missed.to_string(index=False))

    return ancibd_bp_intervals, low_ibs0_bp_intervals, bridged_tracts, pair_win_stats


def run_raw_p0_partition_audit(ancibd_bp_intervals: dict[int, list[tuple[int, int]]], low_ibs0_bp_intervals: dict[int, list[tuple[int, int]]]):
    """
    Audit B: Completely imputation-FREE raw AADR 2M pseudo-haploid p0 (all SNPs and TV only)
    partitioned into:
      1. Inside ancIBD >= 8 cM tracts of ROQ7 x I14852.AG.TW
      2. Inside extra low-IBS0 (<1.5%) windows NOT covered by ancIBD >= 8 cM
      3. Strictly OUTSIDE both ancIBD >= 8 cM and low-IBS0 (<1.5%) windows!
    Directly tests whether ANY undetected IBD1 remains outside the ~850-950 cM verified tracts!
    """
    print("\n=== AUDIT B: Imputation-FREE Raw AADR 2M Pseudo-Haploid p0 Partition ===", flush=True)
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom = t1["chrom"].astype(int)
        bp = t1["bp37"].astype(int)
        is_tv = t1["is_tv"].astype(bool)

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    in_anc = np.zeros(len(chrom), dtype=bool)
    in_low = np.zeros(len(chrom), dtype=bool)
    for ch in range(1, 23):
        c_idx = np.where(chrom == ch)[0]
        b_c = bp[c_idx]
        m1 = np.zeros(len(c_idx), dtype=bool)
        for s, e in ancibd_bp_intervals.get(ch, []):
            m1 |= (b_c >= s) & (b_c <= e)
        m2 = np.zeros(len(c_idx), dtype=bool)
        for s, e in low_ibs0_bp_intervals.get(ch, []):
            m2 |= (b_c >= s) & (b_c <= e)
        in_anc[c_idx] = m1
        in_low[c_idx] = m2

    masks = {
        "1_genome_wide": np.ones(len(chrom), dtype=bool),
        "2_in_ancIBD_ge8": in_anc,
        "3_extra_lowIBS0_only": (~in_anc) & in_low,
        "4_outside_all_IBD1_and_lowIBS0": (~in_anc) & (~in_low),
    }

    def calc_p0(g1: np.ndarray, g2: np.ndarray, m: np.ndarray):
        ok = m & (g1 < 3) & (g2 < 3)
        n_a = int(ok.sum())
        p0_a = float(np.mean(g1[ok] != g2[ok])) if n_a > 0 else np.nan
        ok_t = ok & is_tv
        n_t = int(ok_t.sum())
        p0_t = float(np.mean(g1[ok_t] != g2[ok_t])) if n_t > 0 else np.nan
        return n_a, p0_a, n_t, p0_t

    me_unrel = ["I13867.AG", "I13864.AG", "I14736.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    tar_unrel = ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1"]

    rows = []
    for m_name, m_vec in masks.items():
        # Focus pairs
        for p_lbl, g1, g2 in [
            ("ROQ7_x_I14852.AG.TW", roq_g[roq_ids.index("ROQ7")], en_g[en_ids.index("I14852.AG.TW")]),
            ("ROQ7_x_I14852.AG", roq_g[roq_ids.index("ROQ7")], en_g[en_ids.index("I14852.AG")]),
            ("I14850_x_I14853_1stDeg", en_g[en_ids.index("I14850.AG")], en_g[en_ids.index("I14853.AG")]),
            ("I14904_x_I13869_1stDeg", en_g[en_ids.index("I14904.AG")], en_g[en_ids.index("I13869.AG")]),
        ]:
            na, pa, nt, pt = calc_p0(g1, g2, m_vec)
            rows.append({"partition": m_name, "pair": p_lbl, "n_all": na, "p0_all": round(pa, 5), "n_tv": nt, "p0_tv": round(pt, 5)})

        # Unrelated Tarrega x Erfurt-ME baseline (excluding ROQ7 x I14852)
        bg_pa, bg_pt = [], []
        r7_bg_pa, r7_bg_pt = [], []
        i52_bg_pa, i52_bg_pt = [], []
        for t_id in tar_unrel:
            gt = roq_g[roq_ids.index(t_id)]
            for e_id in me_unrel:
                ge = en_g[en_ids.index(e_id)]
                na, pa, nt, pt = calc_p0(gt, ge, m_vec)
                if nt >= 1500:
                    bg_pa.append(pa)
                    bg_pt.append(pt)
            na, pa, nt, pt = calc_p0(gt, en_g[en_ids.index("I14852.AG.TW")], m_vec)
            if nt >= 1500:
                i52_bg_pa.append(pa)
                i52_bg_pt.append(pt)
        for e_id in me_unrel:
            na, pa, nt, pt = calc_p0(roq_g[roq_ids.index("ROQ7")], en_g[en_ids.index(e_id)], m_vec)
            if nt >= 1500:
                r7_bg_pa.append(pa)
                r7_bg_pt.append(pt)

        rows.append({"partition": m_name, "pair": "ROQ7_x_other_ErfurtME_mean", "n_all": len(r7_bg_pa), "p0_all": round(float(np.mean(r7_bg_pa)), 5), "n_tv": len(r7_bg_pt), "p0_tv": round(float(np.mean(r7_bg_pt)), 5)})
        rows.append({"partition": m_name, "pair": "I14852_x_other_Tarrega_mean", "n_all": len(i52_bg_pa), "p0_all": round(float(np.mean(i52_bg_pa)), 5), "n_tv": len(i52_bg_pt), "p0_tv": round(float(np.mean(i52_bg_pt)), 5)})
        rows.append({"partition": m_name, "pair": "Unrel_Tarrega_x_ErfurtME_mean", "n_all": len(bg_pa), "p0_all": round(float(np.mean(bg_pa)), 5), "n_tv": len(bg_pt), "p0_tv": round(float(np.mean(bg_pt)), 5)})

    df_p0 = pd.DataFrame(rows)
    df_p0.to_csv(OUT_DIR / "roq7_i14852_raw_p0_partition.tsv", sep="\t", index=False)
    print(df_p0.to_string(index=False))

    # Quantify exact implied hidden IBD1 fraction outside ancIBD + low-IBS0!
    sub_out = df_p0[df_p0["partition"] == "4_outside_all_IBD1_and_lowIBS0"].set_index("pair")
    sub_gw = df_p0[df_p0["partition"] == "1_genome_wide"].set_index("pair")
    for col in ("p0_all", "p0_tv"):
        p_obs_gw = sub_gw.loc["ROQ7_x_I14852.AG.TW", col]
        p_bg_gw = sub_gw.loc["ROQ7_x_other_ErfurtME_mean", col]
        p_bg2_gw = sub_gw.loc["Unrel_Tarrega_x_ErfurtME_mean", col]
        k1_gw_r7 = 4.0 * (1.0 - p_obs_gw / p_bg_gw)
        k1_gw_un = 4.0 * (1.0 - p_obs_gw / p_bg2_gw)

        p_obs_out = sub_out.loc["ROQ7_x_I14852.AG.TW", col]
        p_bg_out = sub_out.loc["ROQ7_x_other_ErfurtME_mean", col]
        p_bg2_out = sub_out.loc["Unrel_Tarrega_x_ErfurtME_mean", col]
        k1_out_r7 = 4.0 * (1.0 - p_obs_out / p_bg_out)
        k1_out_un = 4.0 * (1.0 - p_obs_out / p_bg2_out)
        print(f"  [{col}] Genome-wide implied k1: vs ROQ7-ErfME={k1_gw_r7:.3f} ({k1_gw_r7*3540:.0f} cM), vs Unrel-Cross={k1_gw_un:.3f} ({k1_gw_un*3540:.0f} cM)")
        print(f"  [{col}] OUTSIDE IBD1+lowIBS0 implied hidden k1: vs ROQ7-ErfME={k1_out_r7:.3f}, vs Unrel-Cross={k1_out_un:.3f}")


def simulate_meiosis_mask(rng: np.random.Generator, chr_lens: np.ndarray) -> list[list[tuple[float, float, int]]]:
    """Simulate a single Mendelian meiosis (Poisson crossovers, rate 0.01/cM) along 22 autosomes."""
    out = []
    for L in chr_lens:
        n_xo = rng.poisson(L / 100.0)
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


def intersect_intervals(a: list[tuple[float, float]], b: list[tuple[float, float]]) -> list[tuple[float, float]]:
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        lo = max(a[i][0], b[j][0])
        hi = min(a[i][1], b[j][1])
        if hi > lo:
            out.append((lo, hi))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def union_intervals(a: list[tuple[float, float]], b: list[tuple[float, float]]) -> list[tuple[float, float]]:
    all_iv = sorted(a + b)
    if not all_iv:
        return []
    out = [all_iv[0]]
    for lo, hi in all_iv[1:]:
        if lo <= out[-1][1] + 1e-9:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


def sim_pedigree_ibd(rng: np.random.Generator, ptype: str, chr_lens: np.ndarray) -> list[float]:
    """Return list of shared IBD1 segment lengths (cM) for a given paternal-line pedigree class."""
    def keep_state(meiosis_chr, st=0):
        return [(a, b) for a, b, s in meiosis_chr if s == st]

    segs_all = []
    if ptype == "2nd_Paternal_Grandmother_Grandson":
        m1 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            for a, b in keep_state(m1[ch], 0):
                segs_all.append(b - a)
    elif ptype == "2nd_Paternal_Half_Siblings":
        m1 = simulate_meiosis_mask(rng, chr_lens)
        m2 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            iv = union_intervals(intersect_intervals(keep_state(m1[ch], 0), keep_state(m2[ch], 0)),
                                 intersect_intervals(keep_state(m1[ch], 1), keep_state(m2[ch], 1)))
            for a, b in iv:
                segs_all.append(b - a)
    elif ptype == "2nd_Paternal_Aunt_Nephew":
        m_a1 = simulate_meiosis_mask(rng, chr_lens)
        m_a2 = simulate_meiosis_mask(rng, chr_lens)
        m_f1 = simulate_meiosis_mask(rng, chr_lens)
        m_f2 = simulate_meiosis_mask(rng, chr_lens)
        m_n = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            s0 = union_intervals(intersect_intervals(keep_state(m_a1[ch], 0), keep_state(m_f1[ch], 0)),
                                 intersect_intervals(keep_state(m_a1[ch], 1), keep_state(m_f1[ch], 1)))
            s1 = union_intervals(intersect_intervals(keep_state(m_a2[ch], 0), keep_state(m_f2[ch], 0)),
                                 intersect_intervals(keep_state(m_a2[ch], 1), keep_state(m_f2[ch], 1)))
            iv = union_intervals(intersect_intervals(s0, keep_state(m_n[ch], 0)),
                                 intersect_intervals(s1, keep_state(m_n[ch], 1)))
            for a, b in iv:
                segs_all.append(b - a)
    elif ptype == "3rd_Paternal_GreatGrandmother":
        m1 = simulate_meiosis_mask(rng, chr_lens)
        m2 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            iv = intersect_intervals(keep_state(m1[ch], 0), keep_state(m2[ch], 0))
            for a, b in iv:
                segs_all.append(b - a)
    elif ptype == "3rd_Paternal_GreatAunt_or_1stCousin":
        m_a1 = simulate_meiosis_mask(rng, chr_lens)
        m_a2 = simulate_meiosis_mask(rng, chr_lens)
        m_f1 = simulate_meiosis_mask(rng, chr_lens)
        m_f2 = simulate_meiosis_mask(rng, chr_lens)
        m_g1 = simulate_meiosis_mask(rng, chr_lens)
        m_g2 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            s0 = union_intervals(intersect_intervals(keep_state(m_a1[ch], 0), keep_state(m_f1[ch], 0)),
                                 intersect_intervals(keep_state(m_a1[ch], 1), keep_state(m_f1[ch], 1)))
            s1 = union_intervals(intersect_intervals(keep_state(m_a2[ch], 0), keep_state(m_f2[ch], 0)),
                                 intersect_intervals(keep_state(m_a2[ch], 1), keep_state(m_f2[ch], 1)))
            iv1 = union_intervals(intersect_intervals(s0, keep_state(m_g1[ch], 0)),
                                  intersect_intervals(s1, keep_state(m_g1[ch], 1)))
            iv2 = intersect_intervals(iv1, keep_state(m_g2[ch], 0))
            for a, b in iv2:
                segs_all.append(b - a)
    elif ptype == "3rd_Paternal_HalfAunt_HalfNephew":
        # Half-siblings share 1 parent (k1=0.5), then 1 more meiosis -> k1=0.25 (E~885 cM)
        m1 = simulate_meiosis_mask(rng, chr_lens)
        m2 = simulate_meiosis_mask(rng, chr_lens)
        m3 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            hs = union_intervals(intersect_intervals(keep_state(m1[ch], 0), keep_state(m2[ch], 0)),
                                 intersect_intervals(keep_state(m1[ch], 1), keep_state(m2[ch], 1)))
            iv = intersect_intervals(hs, keep_state(m3[ch], 0))
            for a, b in iv:
                segs_all.append(b - a)
    elif ptype == "4th_Degree_Paternal":
        m_a1 = simulate_meiosis_mask(rng, chr_lens)
        m_a2 = simulate_meiosis_mask(rng, chr_lens)
        m_f1 = simulate_meiosis_mask(rng, chr_lens)
        m_f2 = simulate_meiosis_mask(rng, chr_lens)
        m_g1 = simulate_meiosis_mask(rng, chr_lens)
        m_g2 = simulate_meiosis_mask(rng, chr_lens)
        m_g3 = simulate_meiosis_mask(rng, chr_lens)
        for ch in range(len(chr_lens)):
            s0 = union_intervals(intersect_intervals(keep_state(m_a1[ch], 0), keep_state(m_f1[ch], 0)),
                                 intersect_intervals(keep_state(m_a1[ch], 1), keep_state(m_f1[ch], 1)))
            s1 = union_intervals(intersect_intervals(keep_state(m_a2[ch], 0), keep_state(m_f2[ch], 0)),
                                 intersect_intervals(keep_state(m_a2[ch], 1), keep_state(m_f2[ch], 1)))
            iv1 = union_intervals(intersect_intervals(s0, keep_state(m_g1[ch], 0)),
                                  intersect_intervals(s1, keep_state(m_g1[ch], 1)))
            iv2 = intersect_intervals(intersect_intervals(iv1, keep_state(m_g2[ch], 0)), keep_state(m_g3[ch], 0))
            for a, b in iv2:
                segs_all.append(b - a)
    return segs_all


def run_calibrated_pedigree_posterior(df_pairs: pd.DataFrame, bridged_tracts: list[tuple], pair_win_stats: dict):
    """
    Audit C: Re-compute calibrated Bayesian pedigree posterior across 20,000 exact Mendelian sims/class:
      1. Using IBS0-bridged contiguous tracts (n_bridged, sum_bridged) against unattenuated Mendelian sims + background
      2. Using raw ancIBD >= 8 cM & >= 12 cM with empirical 90% length recovery (calibrated from I14850 x I14853: 3,181/3,540 = 0.899)
      3. Using total-cM-only (ignoring fragmented segment count!) across recovery factors 1.00, 0.90, and 0.80!
    """
    print("\n=== AUDIT C: Sensitivity & Coverage-Calibrated Bayesian Pedigree Posterior ===", flush=True)
    row_r752 = df_pairs[((df_pairs["iid1"] == "ROQ7") & (df_pairs["iid2"] == "I14852.AG.TW")) |
                        ((df_pairs["iid2"] == "ROQ7") & (df_pairs["iid1"] == "I14852.AG.TW"))].iloc[0]
    obs_raw_sum8 = float(row_r752["sum_ibd1_ge8"])
    obs_raw_sum12 = float(row_r752["sum_ibd1_ge12"])

    b_lens = [x[3] for x in bridged_tracts]
    obs_br_n8 = len([x for x in b_lens if x >= 8.0])
    obs_br_sum8 = float(sum(x for x in b_lens if x >= 8.0))
    obs_br_n12 = len([x for x in b_lens if x >= 12.0])
    obs_br_sum12 = float(sum(x for x in b_lens if x >= 12.0))
    obs_ibs0_cm = float(pair_win_stats["focus_TW"]["cm_ibs0_lt015"])

    # Unrelated Tarrega x Erfurt-ME empirical background
    bg_df = df_pairs[
        (df_pairs["pair_type"] == "Erfurt_ME_x_Tarrega_1348") &
        (~(((df_pairs["iid1"] == "ROQ7") & (df_pairs["iid2"].str.startswith("I14852"))) |
           ((df_pairs["iid2"] == "ROQ7") & (df_pairs["iid1"].str.startswith("I14852")))))
    ]
    bg_sum8 = bg_df["sum_ibd1_ge8"].values
    bg_n8 = bg_df["n_ibd1_ge8"].values
    bg_sum12 = bg_df["sum_ibd1_ge12"].values
    bg_n12 = bg_df["n_ibd1_ge12"].values

    print(f"Empirical unrelated Tarrega x Erfurt-ME background (n={len(bg_df)} pairs): mean sum>=8 = {bg_sum8.mean():.2f} cM (max={bg_sum8.max():.2f}), mean sum>=12 = {bg_sum12.mean():.2f} cM")
    print(f"Observed ROQ7 x I14852.AG.TW: raw ancIBD>=8={obs_raw_sum8:.1f} cM | IBS0-bridged>=8={obs_br_sum8:.1f} cM (n={obs_br_n8}) | IBS0-bridged>=12={obs_br_sum12:.1f} cM (n={obs_br_n12}) | 5cM IBS0<1.5%={obs_ibs0_cm:.1f} cM")

    # Empirical ancIBD length recovery from I14850.AG x I14853.AG (joint GP99=0.58 vs ROQ7xI14852=0.56)
    row_po = df_pairs[((df_pairs["iid1"] == "I14850.AG") & (df_pairs["iid2"] == "I14853.AG")) |
                      ((df_pairs["iid2"] == "I14850.AG") & (df_pairs["iid1"] == "I14853.AG"))].iloc[0]
    emp_rec = float(row_po["sum_ibd1_ge8"]) / float(CHR_LEN_CM.sum())
    print(f"Empirical low-coverage 1st-degree recovery (I14850 x I14853): {row_po['sum_ibd1_ge8']:.1f} / {CHR_LEN_CM.sum():.1f} cM = {emp_rec:.4f}")

    rng = np.random.default_rng(20261217)
    n_sim = 20_000
    classes = [
        "2nd_Paternal_Grandmother_Grandson",
        "2nd_Paternal_Aunt_Nephew",
        "2nd_Paternal_Half_Siblings",
        "3rd_Paternal_GreatAunt_or_1stCousin",
        "3rd_Paternal_HalfAunt_HalfNephew",
        "3rd_Paternal_GreatGrandmother",
        "4th_Degree_Paternal",
    ]
    sim_stats = {}
    for cls in classes:
        s8 = np.zeros(n_sim)
        n8 = np.zeros(n_sim)
        s12 = np.zeros(n_sim)
        n12 = np.zeros(n_sim)
        bi = rng.integers(0, len(bg_sum8), size=n_sim)
        for i in range(n_sim):
            segs = sim_pedigree_ibd(rng, cls, CHR_LEN_CM)
            a8 = [x for x in segs if x >= 8.0]
            a12 = [x for x in segs if x >= 12.0]
            s8[i] = sum(a8) + bg_sum8[bi[i]]
            n8[i] = len(a8) + bg_n8[bi[i]]
            s12[i] = sum(a12) + bg_sum12[bi[i]]
            n12[i] = len(a12) + bg_n12[bi[i]]
        sim_stats[cls] = (s8, n8, s12, n12)

    def ll_1d(obs: float, arr: np.ndarray) -> float:
        mu, sd = float(np.mean(arr)), max(1.0, float(np.std(arr)))
        return -0.5 * ((obs - mu) / sd) ** 2 - np.log(sd)

    def ll_2d(o1: float, o2: float, a1: np.ndarray, a2: np.ndarray) -> float:
        X = np.vstack([a1, a2])
        mu = np.mean(X, axis=1)
        cov = np.cov(X) + np.eye(2) * 1e-3
        d = np.array([o1, o2]) - mu
        return float(-0.5 * (d @ np.linalg.inv(cov) @ d + np.log(np.linalg.det(cov))))

    def softmax(lls: list[float]) -> list[float]:
        m = max(lls)
        ex = [np.exp(v - m) for v in lls]
        s = sum(ex)
        return [v / s for v in ex]

    # Compute posteriors across 4 principled evaluation regimes!
    # Regime 1: IBS0-bridged 2D (sum>=8, n>=8)
    # Regime 2: IBS0-bridged 1D (sum>=8 only, count-free)
    # Regime 3: Raw ancIBD sum>=8 divided by empirical recovery (0.899), 1D count-free
    # Regime 4: Conservative 80% recovery (raw ancIBD / 0.80 = 980.8 cM), 1D count-free
    # Regime 5: Direct 5-cM IBS0<1.5% total cM (count-free, no ancIBD used at all!)
    obs_rec90 = obs_raw_sum8 / emp_rec
    obs_rec80 = obs_raw_sum8 / 0.80

    ll_br2d, ll_br1d, ll_r90, ll_r80, ll_ibs0 = [], [], [], [], []
    for cls in classes:
        s8, n8, s12, n12 = sim_stats[cls]
        ll_br2d.append(ll_2d(obs_br_sum8, obs_br_n8, s8, n8))
        ll_br1d.append(ll_1d(obs_br_sum8, s8))
        ll_r90.append(ll_1d(obs_rec90, s8))
        ll_r80.append(ll_1d(obs_rec80, s8))
        ll_ibs0.append(ll_1d(obs_ibs0_cm, s8))

    p_br2d = softmax(ll_br2d)
    p_br1d = softmax(ll_br1d)
    p_r90 = softmax(ll_r90)
    p_r80 = softmax(ll_r80)
    p_ibs0 = softmax(ll_ibs0)

    out_rows = []
    for idx, cls in enumerate(classes):
        s8, n8, s12, n12 = sim_stats[cls]
        # Empirical lower tail P(sim_sum8 <= obs_br_sum8)
        tail_br = float(np.mean(s8 <= obs_br_sum8))
        tail_r80 = float(np.mean(s8 <= obs_rec80))
        out_rows.append({
            "pedigree_class": cls,
            "sim_sum_ge8_mean": round(float(np.mean(s8)), 1),
            "sim_sum_ge8_sd": round(float(np.std(s8)), 1),
            "sim_n_ge8_mean": round(float(np.mean(n8)), 1),
            "sim_n_ge8_sd": round(float(np.std(n8)), 1),
            "tail_p_le_bridged": round(tail_br, 5),
            "tail_p_le_rec80": round(tail_r80, 5),
            "post_bridged_2d": round(p_br2d[idx], 5),
            "post_bridged_1d": round(p_br1d[idx], 5),
            "post_rec90_1d": round(p_r90[idx], 5),
            "post_rec80_1d": round(p_r80[idx], 5),
            "post_ibs0win_1d": round(p_ibs0[idx], 5),
        })

    df_post = pd.DataFrame(out_rows)
    df_post.to_csv(OUT_DIR / "roq7_i14852_pedigree_posterior.tsv", sep="\t", index=False)
    print(df_post.to_string(index=False))
    p2_br = sum(r["post_bridged_1d"] for r in out_rows if r["pedigree_class"].startswith("2nd_"))
    p3_br = sum(r["post_bridged_1d"] for r in out_rows if r["pedigree_class"].startswith("3rd_"))
    p2_r80 = sum(r["post_rec80_1d"] for r in out_rows if r["pedigree_class"].startswith("2nd_"))
    p3_r80 = sum(r["post_rec80_1d"] for r in out_rows if r["pedigree_class"].startswith("3rd_"))
    print(f"Aggregate Degree Posterior (IBS0-bridged 1D, {obs_br_sum8:.1f} cM):  P(2nd)={p2_br:.4f}, P(3rd)={p3_br:.4f}")
    print(f"Aggregate Degree Posterior (rec80 1D, {obs_rec80:.1f} cM):          P(2nd)={p2_r80:.4f}, P(3rd)={p3_r80:.4f}")


def finish_parental_f4_and_aj272_ibd():
    """
    Audit D: Recompute strict-LOO parental f4 (fixing ROQ4/ROQ2 self-exclusion) AND run exact
    Study-1-calibrated 272-Ashkenazi IBD HMM on ROQ7_H_pat vs ROQ7_H_mat (and outIBD1 + controls).
    """
    print("\n=== AUDIT D: Strict-LOO Parental f4 + Exact-Mask 272-Ashkenazi IBD ===", flush=True)
    hap = np.load(str(WORK_DIR / "roq7_parental_haplotypes.npz"))
    roq7_hpat_in = hap["roq7_hpat_in"].astype(np.float64)
    roq7_hmat_in = hap["roq7_hmat_in"].astype(np.float64)
    roq7_dip_in = hap["roq7_dip_in"].astype(np.float64)
    roq7_dip_out = hap["roq7_dip_out"].astype(np.float64)
    i52_dip_in = hap["i52_dip_in"].astype(np.float64)
    i52_dip_out = hap["i52_dip_out"].astype(np.float64)
    roq4_dip_in = hap["roq4_dip_in"].astype(np.float64)
    roq2_dip_in = hap["roq2_dip_in"].astype(np.float64)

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

    me_best = ["I13867.AG", "I13864.AG", "I14736.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    eu_best = ["I14738.SG", "I14847.SG", "I14740.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14897.AG.TW", "I14853.AG"]
    tar_all = ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1", "ROQ11"]

    def pool_freq(mat: np.ndarray) -> np.ndarray:
        called = (mat != 3)
        cnt = called.sum(axis=0)
        freq = np.full(mat.shape[1], np.nan, dtype=np.float64)
        ok = cnt > 0
        freq[ok] = (mat[:, ok] == 2).sum(axis=0) / cnt[ok]
        return freq

    f_me_excl = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in me_best]))
    f_eu = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in eu_best]))
    f_nor = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in ["SB604.SG", "SB605.SG", "SB676.SG"]]))

    def f_tar_loo(excl_id: str | None) -> np.ndarray:
        ids = [x for x in tar_all if x != excl_id]
        return pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in ids]))

    f_tar_no_r7 = f_tar_loo(None)
    f_tar_no_r4 = f_tar_loo("ROQ4")
    f_tar_no_r2 = f_tar_loo("ROQ2")

    targets_f4 = [
        ("ROQ7_H_pat_inIBD1", roq7_hpat_in, f_tar_no_r7),
        ("ROQ7_H_mat_inIBD1", roq7_hmat_in, f_tar_no_r7),
        ("ROQ7_diploid_inIBD1", roq7_dip_in, f_tar_no_r7),
        ("ROQ7_diploid_outIBD1", roq7_dip_out, f_tar_no_r7),
        ("I14852_diploid_inIBD1", i52_dip_in, f_tar_no_r7),
        ("I14852_diploid_outIBD1", i52_dip_out, f_tar_no_r7),
        ("ROQ4_diploid_inIBD1", roq4_dip_in, f_tar_no_r4),
        ("ROQ2_diploid_inIBD1", roq2_dip_in, f_tar_no_r2),
    ]

    f4_rows = []
    for hname, vec, f_tar_use in targets_f4:
        for tname, fC, fD in [
            ("LOO_Tarrega_over_ErfurtME", f_me_excl, f_tar_use),
            ("LOO_ErfurtME_over_ErfurtEU", f_eu, f_me_excl),
            ("LOO_Norwich_over_Tarrega", f_tar_use, f_nor),
        ]:
            ea, sa, za, na = block_jackknife_f4(af_eur_2m, vec, fC, fD, chrom_2m, bp_2m)
            et, st, zt, nt = block_jackknife_f4(af_eur_2m[is_tv_2m], vec[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
            f4_rows.append({
                "test": tname, "haplotype": hname,
                "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2),
            })

    # Direct head-to-head paternal vs maternal asymmetry f4 tests
    for dname, fA, fB, fC, fD in [
        ("Direct_ErfurtME_pull_Hpat_over_Hmat", af_eur_2m, f_me_excl, roq7_hmat_in, roq7_hpat_in),
        ("Direct_Tarrega_pull_Hmat_over_Hpat", af_eur_2m, f_tar_no_r7, roq7_hpat_in, roq7_hmat_in),
        ("Direct_Norwich_pull_Hpat_over_Hmat", af_eur_2m, f_nor, roq7_hmat_in, roq7_hpat_in),
        ("Direct_ErfurtEU_pull_Hpat_over_Hmat", af_eur_2m, f_eu, roq7_hmat_in, roq7_hpat_in),
    ]:
        ea, sa, za, na = block_jackknife_f4(fA, fB, fC, fD, chrom_2m, bp_2m)
        et, st, zt, nt = block_jackknife_f4(fA[is_tv_2m], fB[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
        f4_rows.append({
            "test": dname, "haplotype": "ROQ7_H_pat_vs_H_mat",
            "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
            "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2),
        })

    df_f4 = pd.DataFrame(f4_rows)
    df_f4.to_csv(OUT_DIR / "roq7_parental_f4.tsv", sep="\t", index=False)
    print(df_f4.to_string(index=False))

    # Exact-mask 272-Ashkenazi IBD using Study 1's calibrated PrecompGrid2State + af_aj + exact T2_PRIM/T2_SEC cutoffs!
    sys.path.insert(0, str(STUDY1_DIR))
    import ibd_hmm as hmm
    hmm.get_lib()

    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        # Strictly public arrays ONLY (gh_geno + SNP metadata)
        gh_geno = t2["gh_geno"]
        t2_chrom = t2["chrom"].astype(int)
        t2_bp = t2["bp37"].astype(int)
        t2_cm = t2["cm"].astype(float)
        t2_af = t2["af_aj"].astype(float)
        t2_is_tv = t2["is_tv"].astype(bool)
        t2_ld = t2["ld_mask"].astype(bool)
        t2_to_2m = t2["t1_idx"].astype(np.int64)

    def dosage_to_ph(vec_2m: np.ndarray, rng_seed: int = 7) -> np.ndarray:
        out = np.full(len(t2_to_2m), 3, dtype=np.uint8)
        v = vec_2m[t2_to_2m]
        out[v == 1.0] = 2
        out[v == 0.0] = 0
        hets = np.where(v == 0.5)[0]
        if len(hets) > 0:
            rng_h = np.random.default_rng(rng_seed)
            out[hets] = np.where(rng_h.random(len(hets)) < 0.5, 2, 0).astype(np.uint8)
        return out

    ph_hpat = dosage_to_ph(roq7_hpat_in, 101)
    ph_hmat = dosage_to_ph(roq7_hmat_in, 102)
    mask_in_exact = (ph_hpat != 3) & (ph_hmat != 3)

    ph_r7_out = dosage_to_ph(roq7_dip_out, 103)
    ph_52_out = dosage_to_ph(i52_dip_out, 104)
    mask_out_exact = (ph_r7_out != 3) & (ph_52_out != 3)

    def en_or_roq_on_mask(gid: str, mask: np.ndarray) -> np.ndarray:
        g_raw = roq_g[roq_ids.index(gid)] if gid in roq_ids else en_g[en_ids.index(gid)]
        out = g_raw[t2_to_2m].copy()
        out[~mask] = 3
        return out

    # Also build diploid random-draw comparators on mask_in_exact AND mask_out_exact (5 seeds each)
    ibd_jobs = [
        ("in_IBD1_exact", "ROQ7_H_pat_single_hap", [ph_hpat]),
        ("in_IBD1_exact", "ROQ7_H_mat_single_hap", [ph_hmat]),
        ("in_IBD1_exact", "ROQ7_diploid_masked", [dosage_to_ph(roq7_dip_in, 150 + s) for s in range(5)]),
        ("in_IBD1_exact", "I14852_diploid_masked", [dosage_to_ph(i52_dip_in, 200 + s) for s in range(5)]),
        ("in_IBD1_exact", "ROQ4_diploid_masked", [dosage_to_ph(roq4_dip_in, 300 + s) for s in range(5)]),
        ("in_IBD1_exact", "ROQ2_diploid_masked", [dosage_to_ph(roq2_dip_in, 400 + s) for s in range(5)]),
        ("in_IBD1_exact", "I13867_raw_masked", [en_or_roq_on_mask("I13867.AG", mask_in_exact)]),
        ("in_IBD1_exact", "I14903_raw_masked", [en_or_roq_on_mask("I14903.AG", mask_in_exact)]),
        ("out_IBD1_exact", "ROQ7_diploid_outIBD1", [dosage_to_ph(roq7_dip_out, 600 + s) for s in range(5)]),
        ("out_IBD1_exact", "I14852_diploid_outIBD1", [dosage_to_ph(i52_dip_out, 700 + s) for s in range(5)]),
        ("out_IBD1_exact", "ROQ4_raw_outIBD1", [en_or_roq_on_mask("ROQ4", mask_out_exact)]),
        ("out_IBD1_exact", "ROQ2_raw_outIBD1", [en_or_roq_on_mask("ROQ2", mask_out_exact)]),
        ("out_IBD1_exact", "ROQ3_raw_outIBD1", [en_or_roq_on_mask("ROQ3", mask_out_exact)]),
        ("out_IBD1_exact", "I13867_raw_outIBD1", [en_or_roq_on_mask("I13867.AG", mask_out_exact)]),
        ("out_IBD1_exact", "I14903_raw_outIBD1", [en_or_roq_on_mask("I14903.AG", mask_out_exact)]),
    ]

    grid_ld = hmm.PrecompGrid2State(t2_chrom[t2_ld], t2_bp[t2_ld], t2_cm[t2_ld], t2_af[t2_ld])
    gh_ld = np.ascontiguousarray(gh_geno[:, t2_ld], dtype=np.uint8)

    aj_rows = []
    for region_lbl, hname, vecs in ibd_jobs:
        m_use = mask_in_exact if region_lbl == "in_IBD1_exact" else mask_out_exact
        p_segs, p_cm, p_carr, a_segs, a_cm, a_carr = [], [], [], [], [], []
        n_ld_c = 0
        for v in vecs:
            vv = v.copy()
            vv[~m_use] = 3
            vv_ld = np.ascontiguousarray(vv[t2_ld], dtype=np.uint8)
            n_ld_c = int((vv_ld != 3).sum())
            tot_p_s, tot_p_cm, tot_a_s, tot_a_cm = 0, 0.0, 0, 0.0
            c_p, c_a = set(), set()
            for j in range(gh_geno.shape[0]):
                segs, theta = grid_ld.scan_2state(gh_ld[j], vv_ld, min_cm=4.5, min_llr_report=14.0)
                for sg in segs:
                    aud = hmm.audit_segment_full(sg, gh_geno[j], vv, t2_af, t2_chrom, t2_bp, t2_is_tv, theta)
                    clean = (
                        aud["long_ld_flag"] == "none"
                        and sg["max_gap_mb"] < 3.0
                        and sg["n_called_ld"] >= 45
                        and aud["n_unpruned_hom"] >= 20
                        and aud["cm_per_mb"] >= 0.25
                        and aud["tv_llr"] > 0.0
                    )
                    if not clean:
                        continue
                    is_p = (sg["length_cm"] >= T2_PRIM_CM and sg["llr_ibd"] >= T2_PRIM_LLR and aud["ibs0_ratio"] <= T2_PRIM_IBS0)
                    is_s = (sg["length_cm"] >= T2_SEC_CM and sg["llr_ibd"] >= T2_SEC_LLR and aud["ibs0_ratio"] <= T2_SEC_IBS0)
                    if is_p:
                        tot_p_s += 1
                        tot_p_cm += sg["length_cm"]
                        c_p.add(j)
                    if is_p or is_s:
                        tot_a_s += 1
                        tot_a_cm += sg["length_cm"]
                        c_a.add(j)
            p_segs.append(tot_p_s)
            p_cm.append(tot_p_cm / 272.0)
            p_carr.append(len(c_p))
            a_segs.append(tot_a_s)
            a_cm.append(tot_a_cm / 272.0)
            a_carr.append(len(c_a))
        aj_rows.append({
            "region": region_lbl,
            "haplotype": hname,
            "n_draws": len(vecs),
            "n_ld_snps": n_ld_c,
            "prim_segs_mean": round(float(np.mean(p_segs)), 2),
            "prim_carriers_mean": round(float(np.mean(p_carr)), 1),
            "prim_cm_per_aj_mean": round(float(np.mean(p_cm)), 4),
            "all_segs_mean": round(float(np.mean(a_segs)), 2),
            "all_carriers_mean": round(float(np.mean(a_carr)), 1),
            "all_cm_per_aj_mean": round(float(np.mean(a_cm)), 4),
        })
        print(f"  [{region_lbl:14s}] {hname:24s} ({n_ld_c:6,d} LD): prim={np.mean(p_segs):5.1f} segs ({np.mean(p_carr):4.1f} AJ, {np.mean(p_cm):.3f} cM/AJ) | all={np.mean(a_segs):5.1f} segs ({np.mean(a_cm):.3f} cM/AJ)", flush=True)

    pd.DataFrame(aj_rows).to_csv(OUT_DIR / "roq7_parental_aj272_ibd.tsv", sep="\t", index=False)


def main():
    t0 = time.time()
    df_segs = pd.read_csv(OUT_DIR / "ancibd_segments.tsv", sep="\t")
    df_pairs = pd.read_csv(OUT_DIR / "ancibd_pair_summary.tsv", sep="\t")
    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]

    anc_bp, low_bp, bridged, pstats = run_ibs0_and_gap_audit(df_segs, samples)
    run_raw_p0_partition_audit(anc_bp, low_bp)
    run_calibrated_pedigree_posterior(df_pairs, bridged, pstats)
    finish_parental_f4_and_aj272_ibd()
    print(f"\nStage 4B audit & deconvolution completed in {time.time()-t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
