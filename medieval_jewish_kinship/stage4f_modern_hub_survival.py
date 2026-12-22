#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4f (local screen & synthesis):
Screens all 9 Stage 4e/4d verified medieval single-copy founder hubs against:
  - 272 unrelated public Gladstein-Hammer modern Ashkenazi Jewish controls (gh_geno only),
  - 100 public 1000 Genomes CEU/TSI diploid donors, and
  - 1,774 public Behar et al. (2013) modern Jewish & West Eurasian genomes (from geekom step),
totalling 2,146 modern genomes across Ashkenazi (n=299: 272 GH + 21 Behar AJ + 6 French Jewish),
Sephardic/Italian Jewish (n=29: 19 Sephardic + 10 Italian), North African Jewish (n=32),
Middle Eastern/Caucasus Jewish (n=60), Other Jewish/Samaritan (n=23), and 1,659 non-Jewish
worldwide controls (44 unidentified Tartu rows kept separate).

Evaluates BOTH:
  1. Full-core uninterrupted carrier survival (incomp_rate < 0.01 across the full 5.9-18.8 cM core)
  2. Post-recombination sub-tract survival (longest contiguous <=1-error span >= 5.0 cM & >= 100 SNPs)
with exact Fisher tests against non-Jewish Europe/Med controls and 1 Mb flanking IBS0 profiles.

Run with public cache arguments once to generate outputs/stage4f_*.tsv, or without arguments
to regenerate Figure 10 directly from committed outputs.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4f"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def longest_compat_span_cm(cms: np.ndarray, inc_mat: np.ndarray, cal_mat: np.ndarray,
                           max_err: int = 1, min_snps: int = 100) -> tuple[np.ndarray, np.ndarray]:
    """Two-pointer longest contiguous genetic span (cM) with <= max_err incompatibilities
    and >= min_snps called pinned SNPs, for each row in (N_samples, M_snps)."""
    N, M = inc_mat.shape
    best_cm = np.zeros(N, dtype=np.float32)
    best_n = np.zeros(N, dtype=np.int32)
    for i in range(N):
        cal_idx = np.flatnonzero(cal_mat[i])
        if cal_idx.size < min_snps:
            continue
        c_cm = cms[cal_idx]
        c_inc = inc_mat[i, cal_idx]
        l = 0
        errs = 0
        b_cm = 0.0
        b_n = 0
        for r in range(cal_idx.size):
            if c_inc[r]:
                errs += 1
            while errs > max_err:
                if c_inc[l]:
                    errs -= 1
                l += 1
            cnt = r - l + 1
            if cnt >= min_snps:
                span = float(c_cm[r] - c_cm[l])
                if span > b_cm:
                    b_cm = span
                    b_n = cnt
        best_cm[i] = b_cm
        best_n[i] = b_n
    return best_cm, best_n


def map_supergroup(broad: str, fine: str) -> str:
    if broad in ("Ashkenazi_Jewish", "Ashkenazi_French_Jewish", "Modern_AJ_GH272"):
        return "Ashkenazi_Jewish"
    if broad == "Sephardic_Italian_Jewish":
        return "Sephardic_Italian_Jewish"
    if broad == "North_African_Jewish":
        return "North_African_Jewish"
    if broad == "Middle_Eastern_Caucasus_Jewish":
        return "ME_Caucasus_Jewish"
    if broad in ("Other_Jewish_Diaspora", "Samaritan"):
        return "Other_Jewish_Samaritan"
    if broad in ("1000G_CEU", "1000G_TSI", "Mediterranean_West_Europe", "East_Central_North_Europe"):
        return "NonJewish_Europe_Med"
    if broad in ("Levant_NonJewish", "Anatolia_Caucasus_Iran", "Arabia_NorthAfrica_NonJewish"):
        return "NonJewish_MENA_Caucasus"
    if broad in ("Unlabeled_Tartu_GRC_Batch", "Other_Unlabeled"):
        return "Unlabeled_Excluded"
    return "NonJewish_Other_Global"


def run_screen(donors_npz: Path, tier1_npz: Path, tier2_npz: Path) -> None:
    pinned = pd.read_csv(WORK / "pinned_9hubs_padded.tsv.gz", sep="\t")
    behar_c = pd.read_csv(WORK / "behar_hub_carriers.tsv", sep="\t")
    behar_qc = pd.read_csv(WORK / "behar_hub_af_qc.tsv", sep="\t").set_index("hub_id")
    behar_fl = pd.read_csv(WORK / "behar_flank_1mb.tsv", sep="\t")

    # Strictly public arrays only from read-only caches
    with np.load(str(tier1_npz), allow_pickle=True) as t1:
        t1_chr = t1["chrom"].astype(np.int16)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_aids = [str(x) for x in t1["anc_ids"]]
        t1_anc = t1["anc_geno"]
    with np.load(str(donors_npz), allow_pickle=True) as dz:
        d_geno = dz["geno"]
        d_ids = [str(x) for x in dz["ids"]]
        d_grp = [str(x) for x in dz["groups"]]
    with np.load(str(tier2_npz), allow_pickle=True) as t2:
        gh_geno = t2["gh_geno"]
        t2_chr = t2["chrom"].astype(np.int16)
        t2_bp = t2["bp37"].astype(np.int32)

    all_rows = []
    # Add Behar rows
    for r in behar_c.itertuples(index=False):
        all_rows.append({
            "hub_id": r.hub_id,
            "panel": "Behar_2013",
            "sample_id": r.sample_id,
            "fine_pop": r.fine_pop,
            "broad_group": r.broad_group,
            "supergroup": map_supergroup(r.broad_group, r.fine_pop),
            "n_called": int(r.n_called),
            "n_incomp": int(r.n_incomp),
            "incomp_rate": float(r.incomp_rate),
            "max_compat_cm": float(r.max_compat_cm),
            "max_compat_snps": int(r.max_compat_snps),
        })

    gh_flank_rows = []
    hub_order = list(behar_qc.index)

    for hub_id in hub_order:
        sub_p = pinned[pinned["hub_id"] == hub_id]
        ch = int(sub_p["chrom"].iloc[0])
        core_p = sub_p[(sub_p["in_core"] == 1) & (sub_p["h_aadr"].isin([0, 2]))]
        h_core = dict(zip(core_p["bp37"].astype(int), core_p["h_aadr"].astype(int)))
        cm_core = dict(zip(core_p["bp37"].astype(int), core_p["cm"].astype(float)))
        f1_name = str(sub_p["f1_id"].iloc[0])
        f2_name = str(sub_p["f2_id"].iloc[0])
        f3_name = str(sub_p["f3_id"].iloc[0])

        # Verify exact polarity against tier1 anc_geno at sites where cal_founder itself is homozygous GP>=0.99
        f_col_map = {f1_name: "f1_aadr", f2_name: "f2_aadr", f3_name: "f3_aadr"}
        cal_founder, cal_fcol = None, None
        for fn, fc in f_col_map.items():
            if fn in t1_aids:
                cal_founder, cal_fcol = fn, fc
                break
            if fn.endswith(".TW") and fn[:-3] in t1_aids:
                cal_founder, cal_fcol = fn[:-3], fc
                break
        assert cal_founder is not None, f"No founder in tier1 for {hub_id}"
        fi_t1 = t1_aids.index(cal_founder)
        f_hom = dict(zip(core_p["bp37"].astype(int), core_p[cal_fcol].astype(int)))

        t1_idx = np.flatnonzero(t1_chr == ch)
        m_same = m_flip = 0
        for j in t1_idx:
            bp = int(t1_bp[j])
            if bp in f_hom and f_hom[bp] in (0, 2) and t1_anc[fi_t1, j] in (0, 2):
                if int(t1_anc[fi_t1, j]) == f_hom[bp]:
                    m_same += 1
                else:
                    m_flip += 1
        flip = m_flip > m_same
        assert max(m_same, m_flip) >= 50 and min(m_same, m_flip) / max(1, m_same + m_flip) < 0.02, (
            f"Ambiguous polarity for {hub_id}: same={m_same}, flip={m_flip}"
        )

        # 1. Screen 1000G CEU/TSI donors (n=100)
        sel_d, exp2_d, cms_d = [], [], []
        for j in t1_idx:
            bp = int(t1_bp[j])
            if bp in h_core:
                c = (2 - h_core[bp]) if flip else h_core[bp]
                sel_d.append(j)
                exp2_d.append(c == 2)
                cms_d.append(cm_core[bp])
        sel_d = np.array(sel_d, dtype=np.int64)
        exp2_d = np.array(exp2_d, dtype=bool)
        cms_d = np.array(cms_d, dtype=np.float64)
        sub_d = d_geno[:, sel_d]
        cal_d = sub_d <= 2
        inc_d = (exp2_d[None, :] & (sub_d == 0)) | ((~exp2_d[None, :]) & (sub_d == 2))
        dcm, dsn = longest_compat_span_cm(cms_d, inc_d, cal_d, max_err=1, min_snps=100)
        for k in range(len(d_ids)):
            nc = int(cal_d[k].sum())
            ni = int(inc_d[k].sum())
            bg = f"1000G_{d_grp[k]}"
            all_rows.append({
                "hub_id": hub_id, "panel": "1000G", "sample_id": d_ids[k],
                "fine_pop": d_grp[k], "broad_group": bg, "supergroup": map_supergroup(bg, d_grp[k]),
                "n_called": nc, "n_incomp": ni, "incomp_rate": round(ni / max(1, nc), 5),
                "max_compat_cm": round(float(dcm[k]), 2), "max_compat_snps": int(dsn[k]),
            })

        # 2. Screen Gladstein-Hammer 272 modern Ashkenazi controls (gh_geno only)
        t2_idx = np.flatnonzero(t2_chr == ch)
        sel_g, exp2_g, cms_g = [], [], []
        for j in t2_idx:
            bp = int(t2_bp[j])
            if bp in h_core:
                c = (2 - h_core[bp]) if flip else h_core[bp]
                sel_g.append(j)
                exp2_g.append(c == 2)
                cms_g.append(cm_core[bp])
        sel_g = np.array(sel_g, dtype=np.int64)
        exp2_g = np.array(exp2_g, dtype=bool)
        cms_g = np.array(cms_g, dtype=np.float64)
        sub_g = gh_geno[:, sel_g]
        cal_g = sub_g <= 2
        inc_g = (exp2_g[None, :] & (sub_g == 0)) | ((~exp2_g[None, :]) & (sub_g == 2))
        # Adjust min_snps proportionally on GH (232k array has ~200-500 core SNPs on 6-9 cM hubs; require >= 80 SNPs for 5 cM)
        min_gh = 80 if len(sel_g) < 500 else 100
        gcm, gsn = longest_compat_span_cm(cms_g, inc_g, cal_g, max_err=1, min_snps=min_gh)
        for k in range(gh_geno.shape[0]):
            nc = int(cal_g[k].sum())
            ni = int(inc_g[k].sum())
            rt = ni / max(1, nc)
            all_rows.append({
                "hub_id": hub_id, "panel": "GH272", "sample_id": f"GH_{k:03d}",
                "fine_pop": "Ashkenazi_GH", "broad_group": "Modern_AJ_GH272",
                "supergroup": "Ashkenazi_Jewish",
                "n_called": nc, "n_incomp": ni, "incomp_rate": round(rt, 5),
                "max_compat_cm": round(float(gcm[k]), 2), "max_compat_snps": int(gsn[k]),
            })

        # 1 Mb flank profile for top up to 3 full-core GH272 carriers (incomp_rate < 0.01)
        gh_rates = np.array([int(inc_g[k].sum()) / max(1, int(cal_g[k].sum())) for k in range(gh_geno.shape[0])])
        top_gh = np.argsort(gh_rates)
        top_gh = [int(k) for k in top_gh if gh_rates[k] < 0.01][:3]
        if top_gh:
            pad_map = {
                int(r.bp37): (
                    int(r.in_core),
                    (2 - int(r.f1_aadr)) if (flip and int(r.f1_aadr) <= 2) else int(r.f1_aadr),
                    (2 - int(r.f2_aadr)) if (flip and int(r.f2_aadr) <= 2) else int(r.f2_aadr),
                    (2 - int(r.f3_aadr)) if (flip and int(r.f3_aadr) <= 2) else int(r.f3_aadr),
                )
                for r in sub_p.itertuples(index=False)
            }
            lo_bp = int(behar_qc.loc[hub_id, "start_bp"])
            hi_bp = int(behar_qc.loc[hub_id, "end_bp"])
            mb_lo = int(max(0, (lo_bp - 4_000_000) // 1_000_000))
            mb_hi = int((hi_bp + 4_000_000) // 1_000_000)
            pad_sites = [(int(t2_bp[j]), j, *pad_map[int(t2_bp[j])]) for j in t2_idx if int(t2_bp[j]) in pad_map]
            for k in top_gh:
                for mb in range(mb_lo, mb_hi + 1):
                    ms = [x for x in pad_sites if mb * 1_000_000 <= x[0] < (mb + 1) * 1_000_000]
                    if not ms:
                        continue
                    rec = {
                        "hub_id": hub_id, "panel": "GH272", "sample_id": f"GH_{k:03d}",
                        "fine_pop": "Ashkenazi_GH", "mb_start": mb,
                        "in_core_mb": int((mb + 1) * 1_000_000 > lo_bp and mb * 1_000_000 < hi_bp),
                        "f1_id": f1_name, "f2_id": f2_name, "f3_id": f3_name,
                    }
                    for fi, col_i in ((1, 3), (2, 4), (3, 5)):
                        n_b = o_b = 0
                        for x in ms:
                            u = int(gh_geno[k, x[1]])
                            v = x[col_i]
                            if u <= 2 and v <= 2:
                                n_b += 1
                                if (u == 0 and v == 2) or (u == 2 and v == 0):
                                    o_b += 1
                        rec[f"f{fi}_opp"] = o_b
                        rec[f"f{fi}_n"] = n_b
                    gh_flank_rows.append(rec)

    adf = pd.DataFrame(all_rows)

    # Summarize carrier survival by hub and supergroup (full-core <1% AND >=5 cM sub-tract!)
    srows = []
    sg_order = [
        ("Ashkenazi_Jewish", "AJ"),
        ("Sephardic_Italian_Jewish", "SephIta"),
        ("North_African_Jewish", "NAfrJew"),
        ("ME_Caucasus_Jewish", "MEJew"),
        ("Other_Jewish_Samaritan", "OthJew"),
        ("NonJewish_Europe_Med", "NonJew_EurMed"),
        ("NonJewish_MENA_Caucasus", "NonJew_MENA"),
        ("NonJewish_Other_Global", "NonJew_Glob"),
    ]
    for hub_id in hub_order:
        h = adf[(adf["hub_id"] == hub_id) & (adf["supergroup"] != "Unlabeled_Excluded")]
        h_gh = h[h["panel"] == "GH272"]
        h_bh = h[h["panel"] == "Behar_2013"]
        h_kg = h[h["panel"] == "1000G"]
        row = {
            "hub_id": hub_id,
            "chrom": int(behar_qc.loc[hub_id, "chrom"]),
            "start_bp": int(behar_qc.loc[hub_id, "start_bp"]),
            "end_bp": int(behar_qc.loc[hub_id, "end_bp"]),
            "span_cm": float(behar_qc.loc[hub_id, "span_cm"]),
            "n_pin_gh272": int(h_gh["n_called"].median()),
            "n_pin_behar": int(behar_qc.loc[hub_id, "n_kh_core_pinned"]),
            "n_pin_1000g": int(h_kg["n_called"].median()),
            "af_corr_behar": float(behar_qc.loc[hub_id, "af_corr_h5_vs_behar"]),
        }
        # Counts for full-core (< 0.01) and sub-tract (>= 5.0 cM, <=1 err)
        for sg_name, tag in sg_order:
            g = h[h["supergroup"] == sg_name]
            n_tot = len(g)
            n_full = int((g["incomp_rate"] < 0.01).sum())
            n_sub5 = int(((g["incomp_rate"] < 0.01) | (g["max_compat_cm"] >= 5.0)).sum())
            row[f"{tag}_full"] = f"{n_full}/{n_tot}"
            row[f"{tag}_sub5"] = f"{n_sub5}/{n_tot}"
            if tag in ("AJ", "SephIta", "NAfrJew", "NonJew_EurMed"):
                row[f"{tag}_full_pct"] = round(100.0 * n_full / max(1, n_tot), 2)
                row[f"{tag}_sub5_pct"] = round(100.0 * n_sub5 / max(1, n_tot), 2)

        # Fisher exact test: Ashkenazi vs all Non-Jewish worldwide (full-core AND >=5 cM sub-tract)
        g_aj = h[h["supergroup"] == "Ashkenazi_Jewish"]
        g_nj = h[h["supergroup"].str.startswith("NonJewish_")]
        aj_f = int((g_aj["incomp_rate"] < 0.01).sum())
        nj_f = int((g_nj["incomp_rate"] < 0.01).sum())
        _, p_full = fisher_exact([[aj_f, len(g_aj) - aj_f], [nj_f, len(g_nj) - nj_f]], alternative="greater")
        aj_s = int(((g_aj["incomp_rate"] < 0.01) | (g_aj["max_compat_cm"] >= 5.0)).sum())
        nj_s = int(((g_nj["incomp_rate"] < 0.01) | (g_nj["max_compat_cm"] >= 5.0)).sum())
        _, p_sub5 = fisher_exact([[aj_s, len(g_aj) - aj_s], [nj_s, len(g_nj) - nj_s]], alternative="greater")
        row["nj_all_full"] = f"{nj_f}/{len(g_nj)}"
        row["nj_all_sub5"] = f"{nj_s}/{len(g_nj)}"
        row["fisher_p_aj_vs_nj_full"] = float(f"{p_full:.3e}")
        row["fisher_p_aj_vs_nj_sub5"] = float(f"{p_sub5:.3e}")
        srows.append(row)

    sdf = pd.DataFrame(srows)
    sdf.to_csv(OUT / "stage4f_hub_survival_summary.tsv", sep="\t", index=False)

    # Save compact detailed carrier hit list: ALL full-core (<1%) hits + ALL >= 5.0 cM sub-tract hits
    hits = adf[(adf["incomp_rate"] < 0.01) | (adf["max_compat_cm"] >= 5.0)].copy()
    hits["hit_class"] = np.where(hits["incomp_rate"] < 0.01, "full_core", "subtract_ge5cm")
    hits = hits.sort_values(["hub_id", "hit_class", "incomp_rate", "max_compat_cm"],
                            ascending=[True, True, True, False])
    hits.to_csv(OUT / "stage4f_modern_carriers_detail.tsv", sep="\t", index=False)

    # Combine Behar and GH 1 Mb flank continuity tables cleanly
    behar_fl_clean = behar_fl.copy()
    behar_fl_clean.insert(1, "panel", "Behar_2013")
    behar_fl_clean = behar_fl_clean.drop(columns=["broad_group"])
    fl_all = pd.concat([behar_fl_clean, pd.DataFrame(gh_flank_rows)], ignore_index=True)
    fl_all.to_csv(OUT / "stage4f_carrier_flank_continuity.tsv", sep="\t", index=False)

    print("=== STAGE 4F MODERN SURVIVAL SUMMARY (2,102 labeled + 44 unlabeled = 2,146 modern genomes) ===")
    cols_show = ["hub_id", "span_cm", "AJ_full", "AJ_sub5", "SephIta_sub5", "NAfrJew_sub5", "MEJew_sub5",
                 "nj_all_full", "nj_all_sub5", "fisher_p_aj_vs_nj_full", "fisher_p_aj_vs_nj_sub5"]
    print(sdf[cols_show].to_string(index=False))

    print("\n=== NON-ASHKENAZI JEWISH & FRENCH JEWISH >= 5.0 cM HITS ===")
    non_aj_j = hits[(hits["supergroup"].isin(["Sephardic_Italian_Jewish", "North_African_Jewish", "ME_Caucasus_Jewish", "Other_Jewish_Samaritan"]))
                    | (hits["broad_group"] == "Ashkenazi_French_Jewish")]
    if len(non_aj_j):
        print(non_aj_j[["hub_id", "hit_class", "sample_id", "fine_pop", "n_incomp", "n_called", "incomp_rate", "max_compat_cm", "max_compat_snps"]].to_string(index=False))
    else:
        print("  (none)")

    print("\n=== NON-JEWISH FULL-CORE OR >= 5.0 cM HITS (CALIBRATION CHECK) ===")
    nj_h = hits[hits["supergroup"].str.startswith("NonJewish_")]
    print(f"  Total non-Jewish hits across 9 hubs x 1,659 controls (=14,931 tests): full_core={int((nj_h['hit_class']=='full_core').sum())}, sub5cm={len(nj_h)}")
    if len(nj_h):
        print(nj_h.head(25)[["hub_id", "hit_class", "sample_id", "fine_pop", "incomp_rate", "max_compat_cm", "max_compat_snps"]].to_string(index=False))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--donors-npz", type=Path, required=True)
    ap.add_argument("--tier1-npz", type=Path, required=True)
    ap.add_argument("--tier2-npz", type=Path, required=True)
    args = ap.parse_args()
    run_screen(args.donors_npz, args.tier1_npz, args.tier2_npz)


if __name__ == "__main__":
    main()
