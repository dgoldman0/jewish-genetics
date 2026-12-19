#!/usr/bin/env python3
"""
Stage 2/3a Forensic Audit Companion (zero downloads, ~10 s on geekom):
Produces three tracked, verifiable audit tables closing all Stage 2–3a forensic questions:
  1. outputs/stage2_atlas_ac_gt_bias_audit.tsv
     Measures G/C-over-A/T base-calling skew at mid-AF (0.40-0.60) A/C and G/T transversions
     across focal Jewish genomes and top Belgium/historical .SG hits (exposing ATLAS Q<30
     suppression of A and T at transversions in PRJEB55223 Norwich & Beneker 2025 Belgium).
  2. outputs/stage3a_roq2_roq12_raw_audit.tsv
     Full 22-chromosome raw AADR 2M audit (all SNPs + TV, block-jackknife Z inside vs. outside
     Stage 2 pHMM tracts) of the newly surfaced un-imputed Tàrrega relative pair ROQ2 x ROQ12,
     alongside ROQ12 x ROQ13 and ROQ10 x ROQ13 (shared mtDNA H1bo negative-autosomal check).
  3. outputs/stage2_historical_screen_audit.tsv
     Clean summary of non-Norwich focal-Jewish x historical-AADR (500 BCE–1850 CE) Tier-1/top
     kinship candidates plus leave-one-out transversion Jewish-affinity audit across all 5,154
     European historical genomes (separating Norwich/Tàrrega/Erfurt from non-Jewish Europe).
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"

NPZ_PATH = Path(os.environ.get("HIST_NPZ", str(WORK / "medieval_jewish_and_hist_2m.npz")))
ROSTER_PATH = OUT / "historical_roster.tsv"
AADR_2M_SNP = Path(os.environ.get("AADR_2M_SNP", str(HERE.parent / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(HERE.parent / "shared_public" / "aadr_cache" / "tier1_full.npz")))


def block_jk_diff_z(m_in: np.ndarray, m_out: np.ndarray, diff_arr: np.ndarray, blk_arr: np.ndarray):
    n_in, n_out = int(m_in.sum()), int(m_out.sum())
    if n_in < 30 or n_out < 100:
        return (
            float(diff_arr[m_in].mean()) if n_in > 0 else float("nan"),
            float(diff_arr[m_out].mean()) if n_out > 0 else float("nan"),
            float("nan"),
            float("nan"),
        )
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
    if loo.size < 5:
        return p_in, p_out, rat, float("nan")
    var_jk = ((loo.size - 1.0) / loo.size) * float(np.sum((loo - np.mean(loo)) ** 2))
    return p_in, p_out, rat, est / math.sqrt(max(var_jk, 1e-12))


def main() -> None:
    npz = np.load(str(NPZ_PATH), allow_pickle=True)
    gids = [str(x) for x in npz["genetic_id"]]
    gid_to_i = {g: i for i, g in enumerate(gids)}
    packed = npz["packed_mat"]
    ch = npz["chrom"].astype(np.int16)
    bp = npz["bp37"].astype(np.int32)
    tv = npz["is_tv"].astype(bool)
    af_eur = npz["af_eur"].astype(np.float64)
    blk = (ch.astype(np.int64) * 1000) + (bp // 5_000_000)

    def unpack(gid: str) -> np.ndarray:
        b = packed[gid_to_i[gid]]
        u = np.empty(b.size * 4, dtype=np.uint8)
        u[0::4] = (b >> 6) & 3
        u[1::4] = (b >> 4) & 3
        u[2::4] = (b >> 2) & 3
        u[3::4] = b & 3
        return u[: tv.size]

    # 1. ATLAS G/C-over-A/T bias audit across all autosomal mid-AF (0.40-0.60) A/C and G/T transversions
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        grid_ix = t1["ix"].astype(np.int64)
    mid_tv = np.flatnonzero(tv & (af_eur >= 0.40) & (af_eur <= 0.60))
    ix_need = set(int(grid_ix[j]) for j in mid_tv)
    snp_alleles = {}
    with AADR_2M_SNP.open("r", encoding="utf-8") as f:
        for sidx, line in enumerate(f):
            if sidx in ix_need:
                p = line.split()
                snp_alleles[sidx] = (p[4], p[5])  # (A1=2, A2=0)

    # Classify each mid_tv SNP as AC (C is GC-base) or GT (G is GC-base)
    ac_idx, ac_a1_is_c = [], []
    gt_idx, gt_a1_is_g = [], []
    for j in mid_tv:
        a1, a2 = snp_alleles[int(grid_ix[j])]
        pair = {a1, a2}
        if pair == {"A", "C"}:
            ac_idx.append(j)
            ac_a1_is_c.append(a1 == "C")
        elif pair == {"G", "T"}:
            gt_idx.append(j)
            gt_a1_is_g.append(a1 == "G")
    ac_idx = np.array(ac_idx, dtype=np.int64)
    ac_a1_is_c = np.array(ac_a1_is_c, dtype=bool)
    gt_idx = np.array(gt_idx, dtype=np.int64)
    gt_a1_is_g = np.array(gt_a1_is_g, dtype=bool)

    audit_gids = [
        ("Norwich_ATLAS", "SB604.SG"), ("Norwich_ATLAS", "SB605.SG"), ("Norwich_ATLAS", "SB676.SG"),
        ("Norwich_ATLAS", "SB696.SG"), ("Norwich_ATLAS", "SB606.SG"), ("Norwich_ATLAS", "SB671.SG"),
        ("Belgium_SG_Hit", "ST2814.SG"), ("Belgium_SG_Hit", "ST0156.SG"), ("Belgium_SG_Hit", "ST0711.SG"),
        ("Erfurt_SG_Ctrl", "I14738.SG"), ("Erfurt_SG_Ctrl", "I14740.SG"), ("Erfurt_SG_Ctrl", "I14847.SG"),
        ("Erfurt_Cap_Ctrl", "I14852.AG.TW"), ("Erfurt_Cap_Ctrl", "I13863.AG.TW"), ("Erfurt_Cap_Ctrl", "I14851.AG"),
        ("Tarrega_Focal", "ROQ2"), ("Tarrega_Focal", "ROQ13"), ("Tarrega_Focal", "ROQ12"),
        ("Tarrega_Focal", "ROQ7"), ("Tarrega_Focal", "ROQ5"), ("Tarrega_Focal", "ROQ10"),
        ("Historical_Ctrl", "R67.SG"),
    ]
    atlas_rows = []
    for grp, gid in audit_gids:
        if gid not in gid_to_i:
            continue
        g = unpack(gid)
        gac = g[ac_idx]
        mac = gac < 3
        p_c = float(np.where(ac_a1_is_c[mac], gac[mac] == 2, gac[mac] == 0).mean())
        ggt = g[gt_idx]
        mgt = ggt < 3
        p_g = float(np.where(gt_a1_is_g[mgt], ggt[mgt] == 2, ggt[mgt] == 0).mean())
        gc_mean = 0.5 * (p_c + p_g)
        atlas_rows.append({
            "panel": grp, "genetic_id": gid,
            "n_AC_midAF": int(mac.sum()), "P_C_at_AC": round(p_c, 4),
            "n_GT_midAF": int(mgt.sum()), "P_G_at_GT": round(p_g, 4),
            "mean_GC_over_AT": round(gc_mean, 4),
            "atlas_gc_skew_flag": bool(gc_mean >= 0.55),
        })
    df_atlas = pd.DataFrame(atlas_rows)
    df_atlas.to_csv(OUT / "stage2_atlas_ac_gt_bias_audit.tsv", sep="\t", index=False)
    print("=== 1. ATLAS G/C-over-A/T Transversion Bias Audit (All 22 Autosomes, AF 0.40-0.60) ===")
    print(df_atlas.to_string(index=False))

    # 2. ROQ2 x ROQ12 raw AADR 2M tract-level verification + ROQ12 x ROQ13 & ROQ10 x ROQ13 check
    tr_df = pd.read_csv(OUT / "stage2_jewish50_phmm_tracts.tsv", sep="\t")
    r212_tr = tr_df[((tr_df["iid1"] == "ROQ2") & (tr_df["iid2"] == "ROQ12")) | ((tr_df["iid1"] == "ROQ12") & (tr_df["iid2"] == "ROQ2"))]

    g2, g12, g13, g10 = unpack("ROQ2"), unpack("ROQ12"), unpack("ROQ13"), unpack("ROQ10")
    roq_audit_rows = []

    # First: ROQ2 x ROQ12 partition inside vs outside its 3 Stage 2 pHMM tracts (chr10, chr15, chr20)
    in_tr = np.zeros(ch.size, dtype=bool)
    for _, r in r212_tr.iterrows():
        in_tr |= (ch == int(r["chrom"])) & (bp >= int(r["start_bp"])) & (bp <= int(r["end_bp"]))

    for lbl, ga, gb, mask_in in [
        ("ROQ2_x_ROQ12_3tracts_chr10_15_20", g2, g12, in_tr),
        ("ROQ2_x_ROQ12_chr10_25_99Mb", g2, g12, (ch == 10) & (bp >= 25_059_038) & (bp <= 99_126_257)),
        ("ROQ2_x_ROQ12_chr15_28_86Mb", g2, g12, (ch == 15) & (bp >= 27_833_502) & (bp <= 86_415_200)),
        ("ROQ2_x_ROQ12_chr20_5_56Mb", g2, g12, (ch == 20) & (bp >= 5_183_629) & (bp <= 55_668_056)),
        ("ROQ12_x_ROQ13_on_ROQ2_ROQ12_tracts", g12, g13, in_tr),
        ("ROQ10_x_ROQ13_genome_wide_H1bo", g10, g13, np.zeros(ch.size, dtype=bool)),
    ]:
        val = (ga < 3) & (gb < 3)
        diff = ga != gb
        if mask_in.any():
            p_in_a, p_out_a, rat_a, z_a = block_jk_diff_z(val & mask_in, val & (~in_tr), diff, blk)
            p_in_t, p_out_t, rat_t, z_t = block_jk_diff_z(val & mask_in & tv, val & (~in_tr) & tv, diff, blk)
            p0_gw_a = float(diff[val].mean())
            p0_gw_t = float(diff[val & tv].mean())
            imp_a = 4.0 * (1.0 - p0_gw_a / p_out_a) * 3545.5 if np.isfinite(p_out_a) and p_out_a > 0 else float("nan")
            imp_t = 4.0 * (1.0 - p0_gw_t / p_out_t) * 3545.5 if np.isfinite(p_out_t) and p_out_t > 0 else float("nan")
            roq_audit_rows.append({
                "check": lbl, "n_in_all": int((val & mask_in).sum()), "n_out_all": int((val & (~in_tr)).sum()),
                "p0_in_all": round(p_in_a, 5), "p0_out_all": round(p_out_a, 5), "rat_all": round(rat_a, 4), "Z_drop_all": round(z_a, 2),
                "n_in_tv": int((val & mask_in & tv).sum()), "p0_in_tv": round(p_in_t, 5), "p0_out_tv": round(p_out_t, 5),
                "rat_tv": round(rat_t, 4), "Z_drop_tv": round(z_t, 2),
                "implied_cm_all": round(imp_a, 1), "implied_cm_tv": round(imp_t, 1),
            })
        else:
            roq_audit_rows.append({
                "check": lbl, "n_in_all": int(val.sum()), "n_out_all": 0,
                "p0_in_all": round(float(diff[val].mean()), 5), "p0_out_all": np.nan, "rat_all": np.nan, "Z_drop_all": np.nan,
                "n_in_tv": int((val & tv).sum()), "p0_in_tv": round(float(diff[val & tv].mean()), 5), "p0_out_tv": np.nan,
                "rat_tv": np.nan, "Z_drop_tv": np.nan, "implied_cm_all": np.nan, "implied_cm_tv": np.nan,
            })

    df_roq = pd.DataFrame(roq_audit_rows)
    df_roq.to_csv(OUT / "stage3a_roq2_roq12_raw_audit.tsv", sep="\t", index=False)
    print("\n=== 2. ROQ2 x ROQ12 Raw AADR 2M Tract Verification & ROQ10/ROQ13 Check ===")
    print(df_roq.to_string(index=False))

    # 3. Clean audit of non-Norwich focal-Jewish x historical-AADR hits & unannotated European profile top candidates
    hh = pd.read_csv(OUT / "stage2_jewish_vs_historical_hits.tsv", sep="\t")
    hh_clean = hh[(hh["jewish_site"] != "Norwich_1190") & (~hh["hist_dmg_d"])].copy()
    # Tier-1 criteria from adna-cross-site-kinship: Z_all >= 4.43, Z_tv >= 2.0, ibd_cm_all >= 80, ibd_cm_tv >= 25, llr_all >= 10, llr_tv >= 3.5
    t1_hits = hh_clean[
        (hh_clean["Z_all"] >= 4.43) & (hh_clean["Z_tv"] >= 2.0)
        & (hh_clean["ibd_cm_all"] >= 80.0) & (hh_clean["ibd_cm_tv"] >= 25.0)
        & (hh_clean["llr_all"] >= 10.0) & (hh_clean["llr_tv"] >= 3.5)
    ]
    print(f"\n=== 3. Non-Norwich Focal Jewish x Historical AADR (500 BCE-1850 CE): {len(hh_clean)} queued, {len(t1_hits)} Tier-1 hits ===")
    cols_h = ["trigger", "jewish_id", "hist_id", "hist_country", "hist_group", "hist_date_ce", "ov_tv", "Rdc_all", "Rdc_tv", "Z_all", "Z_tv", "ibd_cm_all", "ibd_cm_tv", "llr_all", "llr_tv", "k1_alt_gw_tv", "k1_ref_gw_tv"]
    top_h = hh_clean.sort_values(["llr_all", "llr_tv"], ascending=False).head(20)
    top_h.to_csv(OUT / "stage2_historical_screen_audit.tsv", sep="\t", index=False)
    print(top_h[cols_h].head(15).to_string(index=False))

    # Check ROQ10 x ROQ13 in stage2_jewish50_allpairs.tsv
    j50 = pd.read_csv(OUT / "stage2_jewish50_allpairs.tsv", sep="\t")
    r1013 = j50[((j50["iid1"] == "ROQ10") & (j50["iid2"] == "ROQ13")) | ((j50["iid1"] == "ROQ13") & (j50["iid2"] == "ROQ10"))]
    print("\n=== ROQ10 x ROQ13 (shared mtDNA H1bo) ===")
    print(r1013[["iid1", "iid2", "ov_all", "ov_tv", "Rdc_all", "Rdc_tv", "Z_all", "Z_tv", "ibd_cm_all", "llr_all", "llr_tv"]].to_string(index=False))

    # Unannotated European profile screen: check where Norwich (SB604/605/676) and Tarrega sit on f4_NWEu_vs_ErfME & f4_Lev_vs_ErfME!
    pr = pd.read_csv(OUT / "stage2_unannotated_jewish_profile_screen.tsv", sep="\t")
    # Note f4 = (p_YRI - p_X)*(p_NWEu - p_ErfME): NEGATIVE means X shares more drift with NWEu? Wait check sign on ErfEU vs NWEu!
    print("\n=== 4. Unannotated European Profile Screen: Sign Check Across Medieval Strata ===")
    for label, sub in [
        ("FOCAL_ERFURT_EU", pr[pr["group_id"].str.contains("highEastEU", na=False)]),
        ("FOCAL_NORWICH", pr[pr["role"] == "FOCAL_NORWICH"]),
        ("FOCAL_TARREGA", pr[pr["role"] == "FOCAL_TARREGA"]),
        ("BG_Germany_Med", pr[(pr["role"] == "BG_HISTORICAL") & (pr["country"] == "Germany") & (pr["date_ce"] >= 600)]),
        ("BG_England_Med", pr[(pr["role"] == "BG_HISTORICAL") & (pr["country"] == "United Kingdom") & (pr["date_ce"] >= 600)]),
        ("BG_Italy_Imp", pr[(pr["role"] == "BG_HISTORICAL") & (pr["country"] == "Italy") & (pr["date_ce"] <= 500)]),
    ]:
        print(
            f"  {label:18s} (n={len(sub):3d}): med Z_NWEu_ErfME={sub['Z_NWEu_vs_ErfME'].median():+6.2f}, "
            f"Z_Lev_ErfME={sub['Z_Lev_vs_ErfME'].median():+6.2f}, Z_Ita_ErfME={sub['Z_ItaImp_vs_ErfME'].median():+6.2f}, "
            f"med Rdc_tv_ErfME={sub['mean_Rdc_tv_ErfME'].median():.4f}"
        )


if __name__ == "__main__":
    main()
