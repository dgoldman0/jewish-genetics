#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4g Synthesis & Figure 11:
Deduplicates the 11 cross-array biological replicates (IBS2 = 0.9976-0.9995, IBS0 = 0.00000)
between Behar et al. (2013) (Illumina 271k) and HumanOriginsPublic2068 (Affymetrix 622k),
produces compact tracked Stage 4g summary tables under outputs/, and renders Figure 11:
  - Panel A: Genome-wide >=5.0 cM sharing with 1348 CE Tarrega vs. 1349 CE Erfurt across
             deduplicated Behar + independent HO Jewish and matched non-Jewish populations.
  - Panel B: Tarrega / Erfurt sharing ratio gradient (95% bootstrap CIs) with independent
             Behar vs. HO_Unique replication markers.
  - Panel C1: Exact-coordinate Tarrega-specific (absent in 24/24 Erfurt) vs. Pan-Western
              (Tarrega + Erfurt) segment partition resolving Stage 4f hub ascertainment.
  - Panel C2: Tarrega_Iberian vs. Tarrega_West subgroup sharing polarity across Sephardic,
              North African, Italian, Ashkenazi, and regional non-Jewish comparators.

Outputs:
  - outputs/stage4g_inputs.tsv
  - outputs/stage4g_ho_behar_duplicate_audit.tsv
  - outputs/stage4g_combined_pop_summary.tsv
  - outputs/stage4g_tarrega_partition_summary.tsv
  - outputs/stage4g_top_med_sephardic_segments.tsv
  - outputs/stage4g_ho_9hub_carriers.tsv
  - figures/fig11_stage4g_sepharad_genomewide_and_ho.pdf
  - figures/fig11_stage4g_sepharad_genomewide_and_ho.png
"""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4g"
OUT = HERE / "outputs"
FIG = HERE / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def boot_ratio_ci(t: np.ndarray, e: np.ndarray, rng: np.random.Generator, n_boot: int = 10000) -> tuple[float, float]:
    n = len(t)
    if n == 0 or e.sum() == 0:
        return np.nan, np.nan
    idx = rng.integers(0, n, size=(n_boot, n))
    bt = t[idx].mean(axis=1)
    be = e[idx].mean(axis=1)
    valid = be > 0
    if valid.sum() < 100:
        return np.nan, np.nan
    rats = bt[valid] / be[valid]
    lo, hi = np.percentile(rats, [2.5, 97.5])
    return float(lo), float(hi)


def wilcoxon_p(t: np.ndarray, e: np.ndarray) -> float:
    diff = t - e
    if np.all(diff == 0) or len(diff) < 3:
        return np.nan
    try:
        return float(stats.wilcoxon(t, e).pvalue)
    except Exception:
        return np.nan


def main() -> None:
    b_tot = pd.read_csv(WORK / "stage4g_modern_sample_totals.tsv", sep="\t")
    ho_tot = pd.read_csv(WORK / "stage4g_ho_sample_totals.tsv", sep="\t")
    b_seg = pd.read_csv(WORK / "stage4g_segments_verified.tsv", sep="\t")
    ho_seg = pd.read_csv(WORK / "stage4g_ho_segments.tsv", sep="\t")
    dups = pd.read_csv(WORK / "stage4g_ho_behar_duplicate_audit.tsv", sep="\t")
    ho_hub = pd.read_csv(WORK / "stage4g_ho_9hub_carriers.tsv", sep="\t")
    ho_af = pd.read_csv(WORK / "stage4g_ho_af_qc.tsv", sep="\t")

    dup_ho_ids = set(dups["ho_id"])

    # ------------------------------------------------------------------
    # 1. Provenance manifest (strictly public accessions & verified hashes)
    # ------------------------------------------------------------------
    inp_rows = [
        (
            "NearEastPublic.tar.gz",
            231613796,
            "23369e9a2b310aeafe0903446892766bf178c29034954a3a22d1a355149d043f",
            "Reich Lab public archive (Lazaridis et al. 2016, Nature 536:419-424; https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/NearEastPublic.tar.gz)",
        ),
        (
            "HumanOriginsPublic2068.geno",
            321583080,
            "4c9a72d94ca27597189c772ba8740a50cb2bab013710aae9187b8f16cb57371c",
            "Extracted from NearEastPublic.tar.gz (2,068 modern Human Origins Affymetrix genomes x 621,799 GRCh37 SNPs)",
        ),
        (
            "HumanOriginsPublic2068.snp",
            39491717,
            "ee7ee8a3852d5a432cff69b16457b52142574c4ffb0f421c119a91ebacc781b1",
            "Extracted from NearEastPublic.tar.gz (621,799 GRCh37 SNP manifest)",
        ),
        (
            "HumanOriginsPublic2068.ind",
            71593,
            "d86871a7ba95bf24174e3aa5abe04dfa9b38e56c28c28302bf526e73ac384f03",
            "Extracted from NearEastPublic.tar.gz (2,068 individual manifest)",
        ),
        (
            "Behar2013_khazar3.bed",
            120278715,
            "25cd5e2f24d297565b22a26a84dabdfa4863688564885f925133e4cfd74ab6e0",
            "Behar et al. (2013) Human Biology 85(6):859-900 public PLINK binary genotypes (1,774 genomes x 270,898 GRCh37 SNPs)",
        ),
        (
            "Behar2013_khazar3.bim",
            7522220,
            "14db779480560d75806d38fea3be0bdae9d2f8be4bc4ba8fec3b7a6b9e23fe27",
            "Behar et al. (2013) public PLINK SNP manifest (270,898 GRCh37 SNPs)",
        ),
        (
            "Behar2013_khazar3.fam",
            51650,
            "6843a2933eab2bda057c8df642df31c3668eb6c7be2d7cbcfbbb4953654c9c26",
            "Behar et al. (2013) public PLINK sample manifest (1,774 samples)",
        ),
    ]
    pd.DataFrame(inp_rows, columns=["dataset_id", "bytes", "sha256", "public_provenance"]).to_csv(
        OUT / "stage4g_inputs.tsv", sep="\t", index=False
    )

    # ------------------------------------------------------------------
    # 2. Enriched cross-array biological duplicate audit (11 pairs)
    # ------------------------------------------------------------------
    b_idx = b_tot.set_index("mod_id")
    h_idx = ho_tot.set_index("mod_id")
    dup_out = dups.copy()
    dup_out["behar_tar_cm5"] = [round(float(b_idx.loc[x, "tar_all_mean_cm5"]), 3) for x in dup_out["behar_id"]]
    dup_out["ho_tar_cm5"] = [round(float(h_idx.loc[x, "tar_all_mean_cm5"]), 3) for x in dup_out["ho_id"]]
    dup_out["behar_erf_cm5"] = [round(float(b_idx.loc[x, "erf_all_mean_cm5"]), 3) for x in dup_out["behar_id"]]
    dup_out["ho_erf_cm5"] = [round(float(h_idx.loc[x, "erf_all_mean_cm5"]), 3) for x in dup_out["ho_id"]]
    dup_out["renamed_id"] = [
        int(h.replace("Libyan", "Libya").replace("Tunisian", "Tunisia").replace("Iranian", "Iran") != b)
        for h, b in zip(dup_out["ho_id"], dup_out["behar_id"])
    ]
    dup_out.to_csv(OUT / "stage4g_ho_behar_duplicate_audit.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. Combined deduplicated population summary (Behar, HO_Unique, Pooled)
    # ------------------------------------------------------------------
    ho_u = ho_tot[~ho_tot["mod_id"].isin(dup_ho_ids)].copy()
    comb_j = pd.concat([b_tot, ho_u], ignore_index=True)

    rng = np.random.default_rng(42)

    def summarize_df(df: pd.DataFrame, scope: str, cohort_group: str, cohort_label: str) -> dict:
        n = len(df)
        t5 = df["tar_all_mean_cm5"].to_numpy(dtype=float)
        e5 = df["erf_all_mean_cm5"].to_numpy(dtype=float)
        t8 = df["tar_all_mean_cm8"].to_numpy(dtype=float)
        e8 = df["erf_all_mean_cm8"].to_numpy(dtype=float)
        ti = df["tar_ibe_mean_cm5"].to_numpy(dtype=float)
        tw = df["tar_west_mean_cm5"].to_numpy(dtype=float)
        em = df["erf_me_mean_cm5"].to_numpy(dtype=float)
        ee = df["erf_eu_mean_cm5"].to_numpy(dtype=float)
        rat = float(t5.mean() / e5.mean()) if e5.mean() > 0 else np.nan
        lo, hi = boot_ratio_ci(t5, e5, rng)
        wp = wilcoxon_p(t5, e5)
        n_t_gt_e = int((t5 > e5).sum())
        return {
            "scope": scope,
            "cohort_group": cohort_group,
            "cohort_label": cohort_label,
            "n_samples": n,
            "tar_any5": f"{int(df['tar_all_any5'].sum())}/{n}",
            "tar_any8": f"{int(df['tar_all_any8'].sum())}/{n}",
            "tar_mean_cm5": round(float(t5.mean()), 3),
            "tar_mean_cm8": round(float(t8.mean()), 3),
            "tar_ibe_mean_cm5": round(float(ti.mean()), 3),
            "tar_west_mean_cm5": round(float(tw.mean()), 3),
            "erf_any5": f"{int(df['erf_all_any5'].sum())}/{n}",
            "erf_any8": f"{int(df['erf_all_any8'].sum())}/{n}",
            "erf_mean_cm5": round(float(e5.mean()), 3),
            "erf_mean_cm8": round(float(e8.mean()), 3),
            "erf_me_mean_cm5": round(float(em.mean()), 3),
            "erf_eu_mean_cm5": round(float(ee.mean()), 3),
            "ratio_tar_over_erf_cm5": round(rat, 3) if np.isfinite(rat) else np.nan,
            "ratio_ci95_lo": round(lo, 3) if np.isfinite(lo) else np.nan,
            "ratio_ci95_hi": round(hi, 3) if np.isfinite(hi) else np.nan,
            "n_tar_gt_erf": f"{n_t_gt_e}/{n}",
            "paired_wilcoxon_p": f"{wp:.2e}" if np.isfinite(wp) else "NA",
        }

    sum_rows = []
    # Pooled unique Jewish regional cohorts
    pooled_defs = [
        ("North_African_Jews", "Algerian_Jews", ["AlgeriaJew"]),
        ("North_African_Jews", "Moroccan_Jews", ["Morocco_Jews", "HO_Jew_Moroccan"]),
        ("North_African_Jews", "Tunisian_Jews", ["TunisiaJew", "HO_Jew_Tunisian"]),
        ("North_African_Jews", "Libyan_Jews", ["LibyaJew", "HO_Jew_Libyan"]),
        ("North_African_Jews", "POOLED_North_African_Jews", ["AlgeriaJew", "Morocco_Jews", "HO_Jew_Moroccan", "TunisiaJew", "HO_Jew_Tunisian", "LibyaJew", "HO_Jew_Libyan"]),
        ("Sephardic_Jews", "Turkish_Sephardic", ["Sephardic_Tur", "HO_Jew_Turkish"]),
        ("Sephardic_Jews", "Bulgarian_Sephardic", ["Sephardic_Bul"]),
        ("Sephardic_Jews", "POOLED_Sephardic_Jews", ["Sephardic_Tur", "HO_Jew_Turkish", "Sephardic_Bul"]),
        ("Italian_Jews", "Italian_Jews", ["ItalyJew"]),
        ("Western_Med_NAfr_All", "POOLED_All_WesternMed_NAfr_Jews", ["AlgeriaJew", "Morocco_Jews", "HO_Jew_Moroccan", "TunisiaJew", "HO_Jew_Tunisian", "LibyaJew", "HO_Jew_Libyan", "Sephardic_Tur", "HO_Jew_Turkish", "Sephardic_Bul", "ItalyJew"]),
        ("Ashkenazi", "French_Jews", ["FranceJewF"]),
        ("Ashkenazi", "Ashkenazi_Jews", ["Ashkenazy_Jews", "HO_Jew_Ashkenazi"]),
        ("Ashkenazi", "POOLED_Ashkenazi_and_French", ["FranceJewF", "Ashkenazy_Jews", "HO_Jew_Ashkenazi"]),
    ]
    for grp, lbl, pops in pooled_defs:
        sub = comb_j[comb_j["mod_pop"].isin(pops)]
        sum_rows.append(summarize_df(sub, "Pooled_Unique", grp, lbl))

    # Mizrahi/Caucasus & Other Jewish pooled unique
    sum_rows.append(summarize_df(comb_j[comb_j["mod_group"] == "Mizrahi_Caucasus_Jews"], "Pooled_Unique", "Mizrahi_Caucasus_Jews", "POOLED_Mizrahi_Caucasus_Jews"))
    sum_rows.append(summarize_df(ho_u[ho_u["mod_pop"] == "HO_Jew_Cochin"], "HO_Unique", "Other_Jewish", "HO_Jew_Cochin"))
    sum_rows.append(summarize_df(ho_u[ho_u["mod_pop"] == "HO_Jew_Ethiopian"], "HO_Unique", "Other_Jewish", "HO_Jew_Ethiopian"))

    # Panel-specific Jewish replication rows (Behar vs HO_Unique vs HO_All)
    for pop in ["AlgeriaJew", "Morocco_Jews", "TunisiaJew", "LibyaJew", "Sephardic_Tur", "Sephardic_Bul", "ItalyJew", "FranceJewF", "Ashkenazy_Jews"]:
        sub = b_tot[b_tot["mod_pop"] == pop]
        sum_rows.append(summarize_df(sub, "Behar_2013", sub["mod_group"].iloc[0], pop))
    for pop in ["HO_Jew_Moroccan", "HO_Jew_Tunisian", "HO_Jew_Libyan", "HO_Jew_Turkish", "HO_Jew_Ashkenazi"]:
        sub_u = ho_u[ho_u["mod_pop"] == pop]
        sum_rows.append(summarize_df(sub_u, "HO_Unique", sub_u["mod_group"].iloc[0], pop))
        sub_a = ho_tot[ho_tot["mod_pop"] == pop]
        sum_rows.append(summarize_df(sub_a, "HO_All", sub_a["mod_group"].iloc[0], pop))

    # Flagged Behar outliers
    for pop in ["Outlier_TunisiaJew", "Outlier_SyriaJewK"]:
        sub = b_tot[b_tot["mod_pop"] == pop]
        sum_rows.append(summarize_df(sub, "Behar_2013", "Flagged_Outlier", pop))

    # Matched Non-Jewish regional baselines (per panel to avoid HGDP double-counting)
    for scope_lbl, df_src in [("Behar_2013", b_tot), ("HO_Public2068", ho_tot)]:
        for grp in sorted(df_src[df_src["mod_group"].str.startswith("NonJew")]["mod_group"].unique()):
            sub = df_src[df_src["mod_group"] == grp]
            sum_rows.append(summarize_df(sub, scope_lbl, grp, f"{scope_lbl}_{grp}"))
    # Specific Iberian/Island/Turkish/Maghrebi non-Jewish benchmarks
    for scope_lbl, df_src, pop in [
        ("Behar_2013", b_tot, "Spaniards"),
        ("Behar_2013", b_tot, "Sicily"),
        ("Behar_2013", b_tot, "Moroccans"),
        ("HO_Public2068", ho_tot, "HO_Spanish"),
        ("HO_Public2068", ho_tot, "HO_Spanish_North"),
        ("HO_Public2068", ho_tot, "HO_Canary_Islander"),
        ("HO_Public2068", ho_tot, "HO_Sicilian"),
        ("HO_Public2068", ho_tot, "HO_Maltese"),
        ("HO_Public2068", ho_tot, "HO_Italian_North"),
        ("HO_Public2068", ho_tot, "HO_Turkish"),
        ("HO_Public2068", ho_tot, "HO_Moroccan"),
        ("HO_Public2068", ho_tot, "HO_Algerian"),
        ("HO_Public2068", ho_tot, "HO_Tunisian"),
        ("HO_Public2068", ho_tot, "HO_Libyan"),
    ]:
        sub = df_src[df_src["mod_pop"] == pop]
        sum_rows.append(summarize_df(sub, scope_lbl, sub["mod_group"].iloc[0], pop))

    pop_sum_df = pd.DataFrame(sum_rows)
    pop_sum_df.to_csv(OUT / "stage4g_combined_pop_summary.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 4. Exact-coordinate Tarrega-specific vs Pan-Western partition summary
    # ------------------------------------------------------------------
    ho_seg_u = ho_seg[~ho_seg["mod_id"].isin(dup_ho_ids)].copy()
    pooled_seg_u = pd.concat([b_seg, ho_seg_u], ignore_index=True)

    part_rows = []
    for scope_lbl, seg_df in [("Behar_2013", b_seg), ("HO_Unique", ho_seg_u), ("HO_All", ho_seg), ("Pooled_Unique", pooled_seg_u)]:
        tar = seg_df[seg_df["med_stratum"].isin(["Tarrega_Iberian", "Tarrega_West"])]
        for grp in ["North_African_Jews", "Sephardic_Jews", "Italian_Jews", "Ashkenazi", "Mizrahi_Caucasus_Jews", "NonJew_Med_WestEur", "NonJew_Levant", "NonJew_NAfr_Arabia"]:
            g = tar[tar["mod_group"] == grp]
            if len(g) == 0:
                continue
            n5 = len(g)
            ts5 = int((g["site_partition"] == "tarrega_specific_no_erfurt").sum())
            pw5 = int((g["site_partition"] == "pan_western_tarrega_and_erfurt").sum())
            g8 = g[g["pass8"] == True]
            n8 = len(g8)
            ts8 = int((g8["site_partition"] == "tarrega_specific_no_erfurt").sum())
            pw8 = int((g8["site_partition"] == "pan_western_tarrega_and_erfurt").sum())
            part_rows.append({
                "scope": scope_lbl,
                "mod_group": grp,
                "n_tar_ge5": n5,
                "tarrega_specific_ge5": ts5,
                "pan_western_ge5": pw5,
                "pct_tarrega_specific_ge5": round(100.0 * ts5 / n5, 1),
                "n_tar_ge8": n8,
                "tarrega_specific_ge8": ts8,
                "pan_western_ge8": pw8,
                "pct_tarrega_specific_ge8": round(100.0 * ts8 / n8, 1) if n8 > 0 else np.nan,
            })
    part_df = pd.DataFrame(part_rows)
    part_df.to_csv(OUT / "stage4g_tarrega_partition_summary.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 5. Curated >=8.0 cM verified segments (unique Western Med/NAfr Jews + non-Jewish Iberian/Med)
    # ------------------------------------------------------------------
    top_j = pooled_seg_u[
        (pooled_seg_u["pass8"] == True)
        & (pooled_seg_u["med_stratum"].isin(["Tarrega_Iberian", "Tarrega_West"]))
        & (pooled_seg_u["mod_group"].isin(["North_African_Jews", "Sephardic_Jews", "Italian_Jews"]))
    ].copy()
    top_j["section"] = "WesternMed_NAfr_Jewish_Tarrega_ge8"

    top_nj = pd.concat([b_seg, ho_seg], ignore_index=True)
    top_nj = top_nj[
        (top_nj["pass8"] == True)
        & (top_nj["mod_pop"].isin(["Spaniards", "Sicily", "ItalyAbruzzo", "Tuscan", "HO_Spanish", "HO_Spanish_North", "HO_Canary_Islander", "HO_Sicilian", "HO_Maltese", "HO_Italian_North", "HO_Italian_South", "HO_Sardinian"]))
    ].copy()
    top_nj["section"] = "NonJewish_Iberian_Med_ge8"

    cols_keep = [
        "section", "panel", "mod_group", "mod_pop", "mod_id", "med_id", "med_stratum",
        "chrom", "start_bp", "end_bp", "length_cm", "n_snps", "snps_per_cm",
        "n_opp_hom", "llr_ibd1", "n_tar_match", "n_erf_match", "site_partition",
    ]
    top_all = pd.concat([
        top_j.sort_values("length_cm", ascending=False)[cols_keep],
        top_nj.sort_values("length_cm", ascending=False)[cols_keep],
    ], ignore_index=True)
    top_all.to_csv(OUT / "stage4g_top_med_sephardic_segments.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 6. HO 9-hub replication + AF QC
    # ------------------------------------------------------------------
    ho_hub_out = ho_hub.copy()
    ho_hub_out["is_behar_dup"] = ho_hub_out["sample_id"].isin(dup_ho_ids).astype(int)
    ho_hub_out.to_csv(OUT / "stage4g_ho_9hub_carriers.tsv", sep="\t", index=False)
    ho_af.to_csv(OUT / "stage4g_ho_af_qc.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 7. Render Figure 11
    # ------------------------------------------------------------------
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.2,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
    })

    fig = plt.figure(figsize=(14.4, 10.6), dpi=220)
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.16, 0.96],
        width_ratios=[1.04, 1.0],
        hspace=0.36, wspace=0.33,
        left=0.115, right=0.975, top=0.925, bottom=0.085,
    )

    # ==================================================================
    # Panel A: Genome-Wide >=5.0 cM Sharing (Erfurt vs Tarrega, Behar & HO_Unique)
    # ==================================================================
    axA = fig.add_subplot(gs[0, 0])
    ps = pop_sum_df.set_index(["scope", "cohort_label"])

    # Diagonal y = x parity line + 2.5x and 0.25x reference guides
    xv_line = np.linspace(0.05, 32.0, 200)
    axA.plot(xv_line, xv_line, ls="--", lw=1.0, color="#64748b", alpha=0.85, zorder=1)
    axA.plot(xv_line, 2.5 * xv_line, ls=":", lw=0.85, color="#b45309", alpha=0.65, zorder=1)
    axA.plot(xv_line, 0.25 * xv_line, ls=":", lw=0.85, color="#1d4ed8", alpha=0.65, zorder=1)
    axA.text(0.135, 0.40, "2.5× Tàrrega", fontsize=6.5, color="#b45309", rotation=38, alpha=0.85)
    axA.text(0.42, 0.49, "1:1 parity", fontsize=6.5, color="#475569", rotation=38)
    axA.text(3.4, 0.96, "0.25× (4× Erfurt)", fontsize=6.5, color="#1d4ed8", rotation=38, alpha=0.85)

    # Color palette by biogeographic group
    grp_col = {
        "North_African_Jews": "#d97706",
        "Sephardic_Jews": "#0f766e",
        "Italian_Jews": "#7c3aed",
        "Ashkenazi": "#1d4ed8",
        "Mizrahi_Caucasus_Jews": "#64748b",
        "NonJew_Med_WestEur": "#94a3b8",
        "NonJew_NAfr_Arabia": "#cbd5e1",
        "NonJew_Levant": "#9ca3af",
    }

    # Plot Behar (circles) and HO_Unique (squares) for Jewish cohorts + Non-Jewish baselines (triangles)
    pts_A = [
        # (scope, label, display_name, marker, size, dx, dy, ha)
        ("Behar_2013", "AlgeriaJew", "Algerian J. (5)", "o", 68, -14, 24, "right"),
        ("Behar_2013", "Morocco_Jews", "Moroccan J. (B 15)", "o", 68, -16, 2, "right"),
        ("HO_Unique", "HO_Jew_Moroccan", "Moroccan J. (HO 4)", "s", 64, 8, 34, "center"),
        ("Behar_2013", "TunisiaJew", "Tunisian J. (B 5)", "o", 60, 12, -2, "left"),
        ("HO_Unique", "HO_Jew_Tunisian", "Tunisian J. (HO 4)", "s", 60, -14, -10, "right"),
        ("Behar_2013", "LibyaJew", "Libyan J. (B 6 / HO 7)", "o", 56, 10, -12, "left"),
        ("HO_Unique", "HO_Jew_Libyan", "", "s", 56, 0, 0, "left"),
        ("Behar_2013", "Sephardic_Tur", "Turkish Seph. (B 10)", "o", 68, 4, 18, "center"),
        ("HO_Unique", "HO_Jew_Turkish", "Turkish Seph. (HO 8)", "s", 64, 4, -26, "left"),
        ("Behar_2013", "Sephardic_Bul", "Bulgarian Seph. (9)", "o", 66, -4, -18, "center"),
        ("Behar_2013", "ItalyJew", "Italian J. (10)", "o", 72, -10, 22, "right"),
        ("Behar_2013", "FranceJewF", "French J. (6)", "o", 68, -14, 14, "right"),
        ("Behar_2013", "Ashkenazy_Jews", "Ashkenazi\n(B 21 / HO 6)", "o", 68, 8, -24, "center"),
        ("HO_Unique", "HO_Jew_Ashkenazi", "", "s", 62, 0, 0, "right"),
        ("Pooled_Unique", "POOLED_Mizrahi_Caucasus_Jews", "Mizrahi/Cauc. J. (86)", "D", 46, 10, -12, "left"),
        ("HO_Public2068", "HO_Spanish", "Non-J. Spanish (53)", "^", 46, -10, -6, "right"),
        ("Behar_2013", "Behar_2013_NonJew_Med_WestEur", "Non-J. Med/Eur (165)", "^", 42, 12, 4, "left"),
        ("Behar_2013", "Behar_2013_NonJew_NAfr_Arabia", "Non-J. Maghreb/Lev", "^", 42, 10, -4, "left"),
    ]
    for sc, lbl, disp, mk, sz, dx, dy, ha in pts_A:
        r = ps.loc[(sc, lbl)]
        x = max(0.08, float(r["erf_mean_cm5"]))
        y = max(0.08, float(r["tar_mean_cm5"]))
        col = grp_col.get(r["cohort_group"], "#6b7280")
        axA.scatter(x, y, s=sz, c=col, marker=mk, edgecolors="#111827", lw=0.65, zorder=4)
        if disp:
            axA.annotate(
                disp, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=6.4, color="#111827", ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.55),
            )

    # Connect Behar and HO_Unique pairs with thin solid lines to show cross-panel replication
    for b_lbl, h_lbl in [
        ("Morocco_Jews", "HO_Jew_Moroccan"),
        ("TunisiaJew", "HO_Jew_Tunisian"),
        ("LibyaJew", "HO_Jew_Libyan"),
        ("Sephardic_Tur", "HO_Jew_Turkish"),
        ("Ashkenazy_Jews", "HO_Jew_Ashkenazi"),
    ]:
        rb = ps.loc[("Behar_2013", b_lbl)]
        rh = ps.loc[("HO_Unique", h_lbl)]
        axA.plot(
            [float(rb["erf_mean_cm5"]), float(rh["erf_mean_cm5"])],
            [float(rb["tar_mean_cm5"]), float(rh["tar_mean_cm5"])],
            color=grp_col[rb["cohort_group"]], lw=1.0, ls="-", alpha=0.55, zorder=3,
        )

    axA.set_xscale("log")
    axA.set_yscale("log")
    axA.set_xlim(0.09, 34.0)
    axA.set_ylim(0.09, 11.5)
    axA.set_xticks([0.1, 0.3, 1.0, 3.0, 10.0, 25.0])
    axA.set_xticklabels(["0.1", "0.3", "1", "3", "10", "25"])
    axA.set_yticks([0.1, 0.3, 1.0, 3.0, 8.0])
    axA.set_yticklabels(["0.1", "0.3", "1", "3", "8"])
    axA.set_xlabel("Mean >=5.0 cM IBD per pair with 1349 CE Erfurt (24 burials, log cM)")
    axA.set_ylabel("Mean >=5.0 cM IBD per pair with 1348 CE Tàrrega (7 burials, log cM)")
    axA.set_title("A. Genome-Wide Tàrrega vs. Erfurt Sharing (83 Unique Med/NAfr Jews)", loc="left")

    # Compact legend in upper-left of Panel A
    leg_handles = [
        mpl.lines.Line2D([], [], marker="o", ls="none", color="#334155", markerfacecolor="#ffffff", ms=6, label="Behar 2013 (Illumina 271k)"),
        mpl.lines.Line2D([], [], marker="s", ls="none", color="#334155", markerfacecolor="#ffffff", ms=6, label="HO_Unique (Affy 622k, non-dup)"),
        mpl.lines.Line2D([], [], marker="^", ls="none", color="#334155", markerfacecolor="#94a3b8", ms=6, label="Non-Jewish controls (Out-of-Region = 0.00)"),
    ]
    axA.legend(handles=leg_handles, loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.4)

    # ==================================================================
    # Panel B: Tarrega / Erfurt Ratio Forest Plot (95% Bootstrap CIs)
    # ==================================================================
    axB = fig.add_subplot(gs[0, 1])
    forest_spec = [
        ("Algerian_Jews", "Algerian Jews (n=5)", None, None),
        ("Moroccan_Jews", "Moroccan Jews (n=19)", "Morocco_Jews", "HO_Jew_Moroccan"),
        ("Tunisian_Jews", "Tunisian Jews (n=9)", "TunisiaJew", "HO_Jew_Tunisian"),
        ("Libyan_Jews", "Libyan Jews (n=13)", "LibyaJew", "HO_Jew_Libyan"),
        ("Turkish_Sephardic", "Turkish Sephardic (n=18)", "Sephardic_Tur", "HO_Jew_Turkish"),
        ("Italian_Jews", "Italian Jews (n=10)", None, None),
        ("Bulgarian_Sephardic", "Bulgarian Sephardic (n=9)", None, None),
        ("French_Jews", "French Jews (n=6)", None, None),
        ("Ashkenazi_Jews", "Ashkenazi Jews (n=27)", "Ashkenazy_Jews", "HO_Jew_Ashkenazi"),
    ]
    y_pos = np.arange(len(forest_spec))[::-1]
    axB.axvline(1.0, ls="--", lw=1.1, color="#475569", zorder=1)
    axB.axvspan(1.0, 16.0, color="#fef3c7", alpha=0.28, zorder=0)
    axB.axvspan(0.10, 1.0, color="#dbeafe", alpha=0.25, zorder=0)

    for yi, (p_lbl, disp, b_sub, h_sub) in zip(y_pos, forest_spec):
        rp = ps.loc[("Pooled_Unique", p_lbl)]
        col = grp_col[rp["cohort_group"]]
        rat = float(rp["ratio_tar_over_erf_cm5"])
        lo = float(rp["ratio_ci95_lo"])
        hi = float(rp["ratio_ci95_hi"])
        axB.errorbar(
            rat, yi, xerr=[[rat - lo], [hi - rat]],
            fmt="D", ms=6.2, color=col, markeredgecolor="#111827", markeredgewidth=0.65,
            ecolor=col, elinewidth=1.4, capsize=2.8, zorder=4,
        )
        if b_sub is not None and h_sub is not None:
            rb = float(ps.loc[("Behar_2013", b_sub), "ratio_tar_over_erf_cm5"])
            rh = float(ps.loc[("HO_Unique", h_sub), "ratio_tar_over_erf_cm5"])
            axB.scatter([rb], [yi + 0.22], s=26, marker="o", c="white", edgecolors=col, lw=1.0, zorder=5)
            axB.scatter([rh], [yi - 0.22], s=26, marker="s", c="white", edgecolors=col, lw=1.0, zorder=5)
        lbl_txt = f"{rat:.2f}× [{lo:.2f}–{hi:.2f}]"
        axB.text(hi * 1.07, yi, lbl_txt, va="center", ha="left", fontsize=6.7, color="#1f2937")

    legB = [
        mpl.lines.Line2D([], [], marker="D", ls="none", color="#334155", markerfacecolor="#475569", ms=5.5, label="Pooled unique (95% boot CI)"),
        mpl.lines.Line2D([], [], marker="o", ls="none", color="#334155", markerfacecolor="white", ms=5.2, label="Behar 2013"),
        mpl.lines.Line2D([], [], marker="s", ls="none", color="#334155", markerfacecolor="white", ms=5.2, label="HO_Unique"),
    ]
    axB.legend(handles=legB, loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.3)

    axB.set_xscale("log")
    axB.set_xlim(0.11, 15.0)
    axB.set_xticks([0.15, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    axB.set_xticklabels(["0.15×", "0.25×", "0.5×", "1×", "2×", "4×", "8×"])
    axB.set_yticks(y_pos)
    axB.set_yticklabels([x[1] for x in forest_spec], fontsize=7.4)
    axB.set_xlabel("Tàrrega / Erfurt mean >=5.0 cM sharing ratio (log scale, 95% bootstrap CI)")
    axB.set_title("B. West-to-East Tàrrega/Erfurt Ratio Gradient (Behar + HO)", loc="left")
    axB.text(0.125, -0.75, "← Erfurt-shifted", fontsize=6.9, color="#1d4ed8", fontweight="bold")
    axB.text(1.12, -0.75, "Tàrrega-shifted (Pooled NAfr: 2.55×, p=1.2e-5) →", fontsize=6.9, color="#b45309", fontweight="bold")
    axB.set_ylim(-1.05, len(forest_spec) - 0.35)

    # ==================================================================
    # Panel C1 (Bottom Left): Tarrega-Specific vs Pan-Western Partition
    # ==================================================================
    axC1 = fig.add_subplot(gs[1, 0])
    p_u = part_df[part_df["scope"] == "Pooled_Unique"].set_index("mod_group")
    c1_groups = [
        ("North_African_Jews", "North African Jews\n(n=46 unique)"),
        ("Sephardic_Jews", "Sephardic (Tur+Bul)\n(n=27 unique)"),
        ("Italian_Jews", "Italian Jews\n(n=10)"),
        ("Ashkenazi", "Ashkenazi & French\n(n=33 unique)"),
    ]
    y_base = np.arange(len(c1_groups))[::-1] * 2.2
    bar_h = 0.72
    for yi, (gk, glbl) in zip(y_base, c1_groups):
        r = p_u.loc[gk]
        pct5_ts = float(r["pct_tarrega_specific_ge5"])
        pct5_pw = 100.0 - pct5_ts
        pct8_ts = float(r["pct_tarrega_specific_ge8"])
        pct8_pw = 100.0 - pct8_ts

        # >=5 cM bar (upper)
        axC1.barh(yi + 0.42, pct5_ts, height=bar_h, color="#d97706", edgecolor="#78350f", lw=0.6,
                  label="Tàrrega-specific (absent in 24/24 Erfurt)" if yi == y_base[0] else None)
        axC1.barh(yi + 0.42, pct5_pw, left=pct5_ts, height=bar_h, color="#60a5fa", edgecolor="#1e3a8a", lw=0.6,
                  label="Pan-Western (shared with >=1 Erfurt)" if yi == y_base[0] else None)
        axC1.text(pct5_ts / 2.0, yi + 0.42, f">=5 cM: {int(r['tarrega_specific_ge5'])}/{int(r['n_tar_ge5'])} ({pct5_ts:.0f}%)",
                  ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
        if pct5_pw >= 22:
            axC1.text(pct5_ts + pct5_pw / 2.0, yi + 0.42, f"{int(r['pan_western_ge5'])}",
                      ha="center", va="center", fontsize=6.4, color="#0f172a", fontweight="bold")

        # >=8 cM bar (lower, hatched slightly darker)
        axC1.barh(yi - 0.42, pct8_ts, height=bar_h, color="#b45309", edgecolor="#451a03", lw=0.6, hatch="///")
        axC1.barh(yi - 0.42, pct8_pw, left=pct8_ts, height=bar_h, color="#93c5fd", edgecolor="#1e3a8a", lw=0.6, hatch="///")
        axC1.text(pct8_ts / 2.0, yi - 0.42, f">=8 cM: {int(r['tarrega_specific_ge8'])}/{int(r['n_tar_ge8'])} ({pct8_ts:.0f}%)",
                  ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")

    axC1.set_yticks(y_base)
    axC1.set_yticklabels([x[1] for x in c1_groups], fontsize=7.4)
    axC1.set_xlim(0, 102)
    axC1.set_ylim(-1.1, 7.6)
    axC1.set_xlabel("Share of verified Tàrrega IBD segments (%)  [solid = >=5 cM; hatched = >=8 cM]")
    axC1.set_title("C1. Why Stage 4f Erfurt Hubs Missed Sephardic/Maghrebi Signal", loc="left")
    axC1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.185), ncol=2, frameon=True,
                facecolor="white", framealpha=0.95, fontsize=6.5)

    # ==================================================================
    # Panel C2 (Bottom Right): Tarrega_Iberian vs Tarrega_West Subgroup Polarity
    # ==================================================================
    axC2 = fig.add_subplot(gs[1, 1])
    c2_defs = [
        ("Sephardic\n(Tur+Bul, 27)", comb_j[comb_j["mod_pop"].isin(["Sephardic_Tur", "HO_Jew_Turkish", "Sephardic_Bul"])]),
        ("North African\nJews (46)", comb_j[comb_j["mod_pop"].isin(["AlgeriaJew", "Morocco_Jews", "HO_Jew_Moroccan", "TunisiaJew", "HO_Jew_Tunisian", "LibyaJew", "HO_Jew_Libyan"])]),
        ("Italian\nJews (10)", comb_j[comb_j["mod_pop"] == "ItalyJew"]),
        ("Ashkenazi &\nFrench (33)", comb_j[comb_j["mod_pop"].isin(["Ashkenazy_Jews", "HO_Jew_Ashkenazi", "FranceJewF"])]),
        ("Non-J. Spain\n(HO 53)", ho_tot[ho_tot["mod_pop"] == "HO_Spanish"]),
        ("Non-J. Maghreb\n(HO 30)", ho_tot[ho_tot["mod_group"] == "NonJew_NAfr_Arabia"]),
        ("Out-of-Region\n(326)", pd.concat([b_tot[b_tot["mod_group"] == "NonJew_OutOfRegion"], ho_tot[ho_tot["mod_group"] == "NonJew_OutOfRegion"]], ignore_index=True)),
    ]
    x_c2 = np.arange(len(c2_defs))
    w_c2 = 0.36
    ibe_vals = [df["tar_ibe_mean_cm5"].mean() for _, df in c2_defs]
    west_vals = [df["tar_west_mean_cm5"].mean() for _, df in c2_defs]
    ibe_se = [df["tar_ibe_mean_cm5"].std(ddof=1) / np.sqrt(len(df)) if len(df) > 1 else 0.0 for _, df in c2_defs]
    west_se = [df["tar_west_mean_cm5"].std(ddof=1) / np.sqrt(len(df)) if len(df) > 1 else 0.0 for _, df in c2_defs]

    axC2.bar(x_c2 - w_c2 / 2, ibe_vals, width=w_c2, yerr=ibe_se, capsize=2.2,
             color="#0f766e", edgecolor="#064e3b", lw=0.6, error_kw={"lw": 0.9, "ecolor": "#064e3b"},
             label="Tarrega_Iberian (ROQ2, ROQ3, ROQ13)")
    axC2.bar(x_c2 + w_c2 / 2, west_vals, width=w_c2, yerr=west_se, capsize=2.2,
             color="#e09f3e", edgecolor="#78350f", lw=0.6, error_kw={"lw": 0.9, "ecolor": "#78350f"},
             label="Tarrega_West (ROQ1, ROQ4, ROQ5, ROQ7)")

    for i, (iv, wv) in enumerate(zip(ibe_vals, west_vals)):
        if max(iv, wv) > 0.4:
            rat_iw = iv / max(wv, 1e-9)
            axC2.text(i, max(iv + ibe_se[i], wv + west_se[i]) + 0.22, f"{rat_iw:.2f}×",
                      ha="center", va="bottom", fontsize=6.6, color="#1f2937", fontweight="bold")
        elif max(iv, wv) == 0.0:
            axC2.text(i, 0.14, "0.00", ha="center", va="bottom", fontsize=6.6, color="#64748b")

    axC2.set_xticks(x_c2)
    axC2.set_xticklabels([x[0] for x in c2_defs], fontsize=6.8)
    axC2.set_ylim(0, 7.65)
    axC2.set_ylabel("Mean >=5.0 cM IBD per pair (+/- SE, cM)")
    axC2.set_title("C2. Tàrrega Subgroup Polarity (Iberian/West Ratio Shown Above)", loc="left")
    axC2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.5)

    fig.suptitle(
        "Stage 4g: Genome-Wide 1348 CE Tàrrega vs. 1349 CE Erfurt Survival Across Behar 2013 & HumanOriginsPublic2068",
        fontsize=11.0, fontweight="bold", y=0.972, color="#111827",
    )

    fig.savefig(FIG / "fig11_stage4g_sepharad_genomewide_and_ho.pdf")
    fig.savefig(FIG / "fig11_stage4g_sepharad_genomewide_and_ho.png", dpi=220)
    print("Wrote all Stage 4g outputs and Figure 11 cleanly.")


if __name__ == "__main__":
    main()
