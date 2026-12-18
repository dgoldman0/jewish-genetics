#!/usr/bin/env python3
"""
Generate three publication-grade vector PDF + 300-DPI PNG figures for
Medieval Tsarfat Study 01 (01_integrated_tsarfat_profile):
  Fig 1: Cladality vs. bottleneck drift (F_ST + qpWave) & modern Jewish 4-sphere f4/qpAdm.
  Fig 2: Genome-wide Ashkenazi founder-drift capture (TSI & pure MedJew baselines + individuals)
         and high-confidence functional/pigmentation/plague/founder variant profile.
  Fig 3: Chromosome-by-chromosome 272-AJ IBD landscape, unified hapROH MLE_ROH_Ne (incl. ROQ1),
         and 4-sphere uniparental mtDNA founder divergence (K1a1b1a / Big-4).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 8.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

COLORS = {
    "Tsarfat": "#8E1F3A",
    "Norwich": "#6A1B9A",
    "Ashkenaz": "#1B4F72",
    "Knaan": "#117864",
    "Sepharad": "#B9770E",
    "Control": "#5D6D7E",
}


def make_fig1():
    df_fst = pd.read_csv(OUT / "tsarfat_af_divergence_fst.tsv", sep="\t")
    df_qpw = pd.read_csv(OUT / "tsarfat_homogeneity_qpwave.tsv", sep="\t")
    df_f4 = pd.read_csv(OUT / "modern_jewish_4sphere_f4.tsv", sep="\t")

    fig = plt.figure(figsize=(13.6, 5.8))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.02, 1.28], wspace=0.30)

    # Panel A: Pairwise Hudson F_ST (te32_diploid vs raw_capture) annotated with qpWave rank-0 p
    ax = fig.add_subplot(gs[0, 0])
    pair_specs = [
        ("Tsarfat_4_I14852", "Sepharad_TarIbe", "Tsarfat (I14852) vs Sepharad", "Tsarfat4_I14852_vs_Sepharad_TarIbe"),
        ("Tsarfat_4_ROQ", "Sepharad_TarIbe", "Tsarfat (ROQ1,4,5,7) vs Sepharad", "Tsarfat4_ROQ_vs_Sepharad_TarIbe"),
        ("Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Tsarfat (ROQ1,4,5,7) vs Ashkenaz", "Tsarfat4_ROQ_vs_Ashkenaz_ErfME"),
        ("Tsarfat_4_I14852", "Ashkenaz_ErfME", "Tsarfat (I14852) vs Ashkenaz", "Tsarfat4_I14852_vs_Ashkenaz_ErfME"),
        ("Tsarfat_5", "Ashkenaz_ErfME", "Tsarfat (all 5) vs Ashkenaz", None),
        ("Tsarfat_4_ROQ", "Knaan_ErfEU", "Tsarfat (ROQ1,4,5,7) vs Knaan", "Tsarfat4_ROQ_vs_Knaan_ErfEU"),
        ("Ashkenaz_ErfME", "Sepharad_TarIbe", "Ashkenaz vs Sepharad", "Ashkenaz_vs_Sepharad"),
        ("Ashkenaz_ErfME", "Knaan_ErfEU", "Ashkenaz vs Knaan", "Ashkenaz_vs_Knaan"),
        ("Knaan_ErfEU", "Sepharad_TarIbe", "Knaan vs Sepharad", None),
    ]
    y = np.arange(len(pair_specs))
    qpw_all = df_qpw[df_qpw["snp_mode"] == "all"].set_index("test_id")
    fst_dip = df_fst[(df_fst["dataset"] == "te32_diploid") & (df_fst["snp_mode"] == "all")].set_index(["pop1", "pop2"])
    fst_raw = df_fst[(df_fst["dataset"] == "raw_capture") & (df_fst["snp_mode"] == "all")].set_index(["pop1", "pop2"])

    dip_vals, dip_ses, raw_vals, raw_ses, qlabels = [], [], [], [], []
    for p1, p2, lbl, qid in pair_specs:
        r_d = fst_dip.loc[(p1, p2)]
        r_r = fst_raw.loc[(p1, p2)]
        dip_vals.append(float(r_d["fst"]) * 1000.0)
        dip_ses.append(float(r_d["se"]) * 1000.0)
        raw_vals.append(float(r_r["fst"]) * 1000.0)
        raw_ses.append(float(r_r["se"]) * 1000.0)
        if qid and qid in qpw_all.index and pd.notna(qpw_all.loc[qid, "rank0_p"]):
            pv = float(qpw_all.loc[qid, "rank0_p"])
            qlabels.append(f"qpWave p={pv:.2f}" if pv >= 0.01 else f"qpWave p={pv:.1e}")
        else:
            qlabels.append("")

    h = 0.34
    ax.barh(y - h / 2, dip_vals, xerr=dip_ses, height=h, color=COLORS["Tsarfat"], alpha=0.88,
            capsize=2.5, error_kw={"lw": 0.9, "ecolor": "#333333"}, label="Imputed diploid (155k SNPs)")
    ax.barh(y + h / 2, raw_vals, xerr=raw_ses, height=h, color=COLORS["Ashkenaz"], alpha=0.62,
            capsize=2.5, error_kw={"lw": 0.9, "ecolor": "#333333"}, label="Raw pseudohaploid capture")

    for i, ql in enumerate(qlabels):
        if ql:
            xm = max(dip_vals[i] + dip_ses[i], raw_vals[i] + raw_ses[i]) + 0.55
            c_txt = "#922B21" if "e-" in ql else "#1B4F72"
            ax.text(xm, y[i], ql, va="center", ha="left", fontsize=7.5, fontweight="bold" if "e-" in ql else "normal", color=c_txt)

    ax.set_yticks(y)
    ax.set_yticklabels([x[2] for x in pair_specs], fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlabel(r"Pairwise Hudson $F_{\mathrm{ST}}$ ($\times 10^{-3}$, $\pm$1 block-jackknife SE)")
    ax.set_xlim(0, 26.5)
    ax.set_title("A. Deep Cladality (qpWave) vs. Bottleneck Drift ($F_{\\mathrm{ST}}$)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", ls=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.8)

    # Panel B: Modern Jewish diaspora directional f4 (raw_capture, all SNPs)
    ax2 = fig.add_subplot(gs[0, 1])
    t_order = [
        "France_Jew", "Western_Ashkenazi", "Eastern_Ashkenazi", "Romanian_Jew",
        "Italy_Jew", "Turkish_Sephardic", "Balkan_Sephardic",
        "Morocco_Jew", "Maghreb_Other_Jew", "Iraq_Jew", "Iran_Kurd_Jew", "Yemen_Jew",
    ]
    t_labels = [
        "France Jew (n=6)", "Western Ashkenazi (n=9)", "Eastern Ashkenazi (n=9)", "Romanian Jew (n=3)",
        "Italian Jew (n=10)", "Turkish Sephardic (n=10)", "Balkan Sephardic (n=9)",
        "Moroccan Jew (n=15)", "Other Maghrebi (n=17)", "Iraqi Jew (n=10)", "Iran/Kurd Jew (n=19)", "Yemeni Jew (n=15)",
    ]
    raw_f4 = df_f4[df_f4["dataset"] == "raw_capture"]
    sub1 = raw_f4[(raw_f4["sphere_A"] == "Ashkenaz_ErfME") & (raw_f4["sphere_B"] == "Tsarfat_4_ROQ")].set_index("modern_target").loc[t_order]
    sub2 = raw_f4[(raw_f4["sphere_A"] == "Sepharad_TarIbe") & (raw_f4["sphere_B"] == "Tsarfat_4_ROQ")].set_index("modern_target").loc[t_order]
    sub3 = raw_f4[(raw_f4["sphere_A"] == "Sepharad_TarIbe") & (raw_f4["sphere_B"] == "Ashkenaz_ErfME")].set_index("modern_target").loc[t_order]

    y2 = np.arange(len(t_order))
    ax2.axvline(0.0, color="#333333", lw=0.9)
    ax2.axvspan(-2.0, 2.0, color="#EAECEE", alpha=0.55, zorder=0)
    ax2.axvline(-3.0, color="#999999", ls="--", lw=0.7)
    ax2.axvline(3.0, color="#999999", ls="--", lw=0.7)

    # Note sign convention: flip sub1 so positive = Ashkenaz over Tsarfat, negative = Tsarfat over Ashkenaz
    ax2.scatter(-sub1["all_z"], y2 - 0.18, s=46, marker="o", color=COLORS["Ashkenaz"], zorder=4,
                label="Ashkenaz over Tsarfat: −f4(Yor, Mod; Ashk, Tsar)")
    ax2.scatter(sub3["all_z"], y2, s=46, marker="s", color=COLORS["Tsarfat"], zorder=4,
                label="Ashkenaz over Sepharad: f4(Yor, Mod; Seph, Ashk)")
    ax2.scatter(sub2["all_z"], y2 + 0.18, s=46, marker="^", color=COLORS["Sepharad"], zorder=4,
                label="Tsarfat over Sepharad: f4(Yor, Mod; Seph, Tsar)")
    # Horizontal subtle guides
    for yi in y2:
        ax2.axhline(yi, color="#EEEEEE", lw=0.5, zorder=1)
    ax2.axhline(3.5, color="#888888", ls=":", lw=0.8)
    ax2.axhline(6.5, color="#888888", ls=":", lw=0.8)
    ax2.axhline(8.5, color="#888888", ls=":", lw=0.8)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_labels, fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlabel("Block-Jackknife $Z$-Score (Raw Unimputed Capture, 155k SNPs)")
    ax2.set_xlim(-3.5, 7.6)
    ax2.set_title("B. Living Jewish Diaspora Affinity Across Medieval Spheres (Behar 2013)")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.6)

    fig.savefig(FIG / "fig1_tsarfat_homogeneity_and_modern_legacy.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_tsarfat_homogeneity_and_modern_legacy.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    df_drift = pd.read_csv(OUT / "founder_drift_enrichment.tsv", sep="\t")
    df_pure = pd.read_csv(OUT / "founder_drift_pure_aj_vs_medjew.tsv", sep="\t")
    df_ind = pd.read_csv(OUT / "founder_drift_per_individual.tsv", sep="\t")
    df_var = pd.read_csv(OUT / "functional_and_founder_variants.tsv", sep="\t")

    fig = plt.figure(figsize=(13.8, 6.0))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.18, 1.05], wspace=0.32)

    # Panel A: Genome-wide Ashkenazi Founder-Drift Capture (TSI baseline + Pure MedJew baseline + Individual strip)
    ax = fig.add_subplot(gs[0, 0])
    d_tsi = df_drift[(df_drift["ascertainment"] == "delta_ge_0.15") & (df_drift["snp_mode"] == "all")].set_index("group")
    d_tsi_tv = df_drift[(df_drift["ascertainment"] == "delta_ge_0.15") & (df_drift["snp_mode"] == "tv")].set_index("group")
    d_pure = df_pure[(df_pure["ascertainment"] == "medjew_delta_ge_0.12") & (df_pure["snp_mode"] == "all")].set_index("group")
    d_pure_tv = df_pure[(df_pure["ascertainment"] == "medjew_delta_ge_0.12") & (df_pure["snp_mode"] == "tv")].set_index("group")

    grp_specs = [
        ("Ashkenaz_ErfME", "Ashkenaz (Erfurt-ME, n=12)", COLORS["Ashkenaz"], False),
        ("Norwich_1190", "Norwich 1190 CE (TV, n=3)", COLORS["Norwich"], True),
        ("Knaan_ErfEU", "Knaan (Erfurt-EU, n=11)", COLORS["Knaan"], False),
        ("Tsarfat_5", "Tsarfat (all 5: ROQ1,4,5,7 + I14852)", COLORS["Tsarfat"], False),
        ("Tsarfat_4_ROQ", "Tsarfat pruned (ROQ1,4,5,7)", COLORS["Tsarfat"], False),
        ("Sepharad_TarIbe", "Sepharad (Tàrrega Iberian, n=3)", COLORS["Sepharad"], False),
        ("TSI_heldout_ctrl", "Non-Jewish Ctrl (1000G TSI)", COLORS["Control"], False),
    ]
    y = np.arange(len(grp_specs))
    h = 0.34
    for i, (gk, lbl, col, tv_only) in enumerate(grp_specs):
        # TSI-anchored drift capture
        src_t = d_tsi_tv if tv_only else d_tsi
        v1 = float(src_t.loc[gk, "drift_capture_pct"])
        e1 = float(src_t.loc[gk, "drift_capture_se_pct"])
        ax.barh(i - h / 2, v1, xerr=e1, height=h, color=col, alpha=0.88,
                capsize=2.5, error_kw={"lw": 0.9, "ecolor": "#222222"},
                label="vs. 1000G TSI+Med baseline (2,256 SNPs)" if i == 0 else None)
        # Pure ancestry-matched MedJew drift capture (where available)
        src_p = d_pure_tv if tv_only else d_pure
        if gk in src_p.index and pd.notna(src_p.loc[gk, "pure_aj_drift_pct"]):
            v2 = float(src_p.loc[gk, "pure_aj_drift_pct"])
            e2 = float(src_p.loc[gk, "pure_aj_drift_se_pct"])
            ax.barh(i + h / 2, v2, xerr=e2, height=h, color=col, alpha=0.35, hatch="///", edgecolor=col,
                    capsize=2.5, error_kw={"lw": 0.9, "ecolor": "#444444"},
                    label="Pure AJ drift vs. Behar MedJew (ancestry-matched)" if i == 0 else None)

    # Overlay individual dots (all-SNP TSI baseline) for Ashkenaz, Knaan, Tsarfat_5, Sepharad
    ind_all = df_ind[df_ind["snp_mode"] == "all"]
    ind_map = {"Ashkenaz_ErfME": 0, "Knaan_ErfEU": 2, "Tsarfat": 3, "Sepharad_TarIbe": 5}
    rng = np.random.default_rng(42)
    for sp, row_i in ind_map.items():
        vals = ind_all[ind_all["sphere"] == sp]["drift_capture_pct"].to_numpy()
        jit = rng.uniform(-0.10, 0.10, size=len(vals))
        ax.scatter(vals, np.full(len(vals), row_i - h / 2) + jit, s=16, color="#111111", alpha=0.72, zorder=6,
                   label="Individual medieval genomes (TSI axis)" if sp == "Ashkenaz_ErfME" else None)

    ax.axvline(0.0, color="#444444", lw=0.8)
    ax.axvline(100.0, color="#922B21", ls="--", lw=1.0, alpha=0.75, label="Modern AJ272 held-out anchor (100%)")
    ax.set_yticks(y)
    ax.set_yticklabels([x[1] for x in grp_specs], fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlabel("Unbiased Ashkenazi Founder-Drift Capture (% of Held-Out AJ272 Shift, ±1 SE)")
    ax.set_xlim(-44, 152)
    ax.set_title("A. Genome-Wide Ashkenazi Founder-Drift Capture Across Spheres")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", ls=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.3)

    # Panel B: High-confidence functional / pigmentation / lactase / plague / founder variants (INFO >= 0.40)
    ax2 = fig.add_subplot(gs[0, 1])
    hc = df_var[df_var["audit_tier"] == "HIGH_CONF_IMPUTED"].copy()
    keep_order = [
        ("rs16891982", "SLC45A2 (Pigment L374F)"),
        ("rs1042602", "TYR (Pigment S192Y)"),
        ("rs10839708", "NLRP14 (Plague locus)"),
        ("rs12913832", "HERC2 (Blue-eye allele)"),
        ("rs429358", "APOE (e4 allele)*"),
        ("rs4988235", "MCM6/LCT (Lactase pers.)"),
        ("rs17514136", "FCN2 (Plague locus)"),
        ("rs1805009", "MC1R (D294H red hair)"),
        ("rs12203592", "IRF4 (Freckling)"),
        ("rs1805007", "MC1R (R151C red hair)"),
        ("rs76763715", "GBA (Gaucher N409S)"),
        ("rs34637584", "LRRK2 (Parkinson G2019S)"),
    ]
    hc_idx = hc.set_index("rsid")
    rsids_ok = [(r, l) for r, l in keep_order if r in hc_idx.index]
    mat = np.zeros((len(rsids_ok), 4))
    ylabels_v = []
    for i, (rs, lb) in enumerate(rsids_ok):
        row = hc_idx.loc[rs]
        mat[i, 0] = float(row["tsarfat5_imp_af"])
        mat[i, 1] = float(row["ashkenaz_me_imp_af"])
        mat[i, 2] = float(row["knaan_eu_imp_af"])
        mat[i, 3] = float(row["sepharad_tar_imp_af"])
        ylabels_v.append(f"{lb}\n[INFO={float(row['glimpse2_info']):.2f}]")

    im = ax2.imshow(mat, aspect="auto", cmap="YlOrRd", vmin=0.0, vmax=0.95)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            tc = "white" if v > 0.55 else "#1C2833"
            ax2.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold" if v >= 0.18 else "normal", color=tc)

    ax2.set_xticks(range(4))
    ax2.set_xticklabels(["Tsarfat\n(n=5)", "Ashkenaz\n(n=12)", "Knaan\n(n=11)", "Sepharad\n(n=3)"], fontsize=8.4)
    ax2.set_yticks(range(len(ylabels_v)))
    ax2.set_yticklabels(ylabels_v, fontsize=7.6)
    ax2.set_title("B. High-Confidence Imputed Functional & Founder AFs (INFO ≥ 0.40)")
    ax2.set_xlabel("*APOE rs429358 flagged for I14852 AG.TW vs. AG replicate discrepancy (ΔDS = 0.88).", fontsize=7.2, color="#566573", labelpad=6)
    cbar = fig.colorbar(im, ax=ax2, fraction=0.045, pad=0.03)
    cbar.set_label("Imputed Alternate Allele Frequency", fontsize=8.2)

    fig.savefig(FIG / "fig2_founder_drift_and_functional_profile.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_founder_drift_and_functional_profile.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    df_chr = pd.read_csv(OUT / "chr_ibd_landscape.tsv", sep="\t")
    df_corr = pd.read_csv(OUT / "chr_ibd_correlations.tsv", sep="\t")
    df_ne = pd.read_csv(OUT / "tsarfat_haproh_ne.tsv", sep="\t")
    df_uni = pd.read_csv(OUT / "uniparental_tests.tsv", sep="\t")

    fig = plt.figure(figsize=(14.4, 9.0))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.10, 1.0], hspace=0.40, wspace=0.34)

    # Panel A (top full width): Chromosome-by-chromosome 272-AJ IBD density (cM/AJ/Morgan, >=6 cM)
    ax1 = fig.add_subplot(gs[0, :])
    piv = df_chr.pivot(index="ch", columns="group", values="cm_per_aj_per_morgan_ge6")
    chs = np.arange(1, 23)
    w = 0.20
    ax1.bar(chs - 1.5 * w, piv.loc[chs, "Ashkenaz_ErfME"], width=w, color=COLORS["Ashkenaz"], alpha=0.88, label="Ashkenaz (Erfurt-ME, n=12)")
    ax1.bar(chs - 0.5 * w, piv.loc[chs, "Tsarfat_4_ROQ"], width=w, color=COLORS["Tsarfat"], alpha=0.88, label="Tsarfat pruned (ROQ1,4,5,7, n=4)")
    ax1.bar(chs + 0.5 * w, piv.loc[chs, "Knaan_ErfEU"], width=w, color=COLORS["Knaan"], alpha=0.82, label="Knaan (Erfurt-EU, n=11)")
    ax1.bar(chs + 1.5 * w, piv.loc[chs, "Sepharad_TarIbe"], width=w, color=COLORS["Sepharad"], alpha=0.85, label="Sepharad (Tàrrega Iberian, n=3)")

    c6 = df_corr[df_corr["threshold"] == "ge6"].set_index(["group1", "group2"])
    r_ta = float(c6.loc[("Tsarfat_4_ROQ", "Ashkenaz_ErfME"), "pearson_r"])
    p_ta = float(c6.loc[("Tsarfat_4_ROQ", "Ashkenaz_ErfME"), "pearson_p"])
    r_t5a = float(c6.loc[("Tsarfat_5", "Ashkenaz_ErfME"), "pearson_r"])
    p_t5a = float(c6.loc[("Tsarfat_5", "Ashkenaz_ErfME"), "pearson_p"])
    ax1.text(
        0.99, 0.95,
        f"Cross-chr r (Tsarfat_4_ROQ vs Ashkenaz): r = {r_ta:.2f} (p = {p_ta:.3g})\n"
        f"Cross-chr r (Tsarfat_5 vs Ashkenaz): r = {r_t5a:.2f} (p = {p_t5a:.3g})",
        transform=ax1.transAxes, ha="right", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9F9", edgecolor="#BDC3C7", lw=0.8),
    )

    ax1.set_xticks(chs)
    ax1.set_xticklabels([f"chr{c}" for c in chs], fontsize=8.2)
    ax1.set_ylim(0, 1.15)
    ax1.set_ylabel("Mean IBD Sharing with 272 Living AJ\n(cM per control per Morgan, ≥6 cM)")
    ax1.set_title("A. Chromosome-by-Chromosome Modern Ashkenazi IBD Sharing Across Medieval Jewish Spheres", pad=26)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", ls=":", alpha=0.45)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.50, 1.13), ncol=4, frameon=True, framealpha=0.94, fontsize=8.0)

    # Panel B (bottom left): Unified hapROH MLE_ROH_Ne (4-20 cM, incl. ROQ1)
    ax2 = fig.add_subplot(gs[1, 0])
    ne4 = df_ne[df_ne["window"] == "4_20cM_primary"].set_index("group")
    ne_specs = [
        ("Ashkenaz_ErfME_all12", "Ashkenaz (Erfurt-ME, n=12)", COLORS["Ashkenaz"]),
        ("Ashkenaz_ErfME_nonconsang9", "Ashkenaz non-consang (n=9)", "#2E86C1"),
        ("Knaan_ErfEU_unrel9", "Knaan unrelated (n=9)", COLORS["Knaan"]),
        ("Sepharad_TarIbe_3", "Sepharad (Tàrrega Ibe, n=3)", COLORS["Sepharad"]),
        ("Tsarfat_5_incl_ROQ1", "Tsarfat all 5 (incl. ROQ1)", COLORS["Tsarfat"]),
        ("Tsarfat_4_ROQ_unrel", "Tsarfat pruned (ROQ1,4,5,7)", "#B03A2E"),
        ("Tsarfat_plus_Norwich_nonconsang", "Tsarfat + Norwich non-consang (n=7)", COLORS["Norwich"]),
    ]
    y2 = np.arange(len(ne_specs))
    for i, (gk, lbl, col) in enumerate(ne_specs):
        r = ne4.loc[gk]
        mle = float(r["ne_diploid_mle"])
        lo = float(r["ne_diploid_ci_lo"])
        hi = float(r["ne_diploid_ci_hi"])
        ax2.errorbar(mle, i, xerr=[[mle - lo], [hi - mle]], fmt="o", color=col, ms=7.2,
                     elinewidth=2.0, capsize=4.0, zorder=5)
        ax2.text(hi * 1.07, i, f"{int(round(mle)):,} ({int(round(lo)):,}–{int(round(hi)):,})",
                 va="center", ha="left", fontsize=7.8, color="#222222")

    ax2.set_xscale("log")
    ax2.set_xlim(450, 22000)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[1] for x in ne_specs], fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlabel("Effective Population Size $N_e$ (hapROH 4–20 cM MLE, 95% Profile CI)")
    ax2.set_title("B. Unified Demographic Bottleneck Depth ($N_e$, Including ROQ1)")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", which="both", ls=":", alpha=0.45)

    # Panel C (bottom right): Uniparental 4-sphere maternal founder divergence (K1a1b1a & AJ Big-4)
    ax3 = fig.add_subplot(gs[1, 1])
    u_div = df_uni[df_uni["test_type"] == "sphere_diversity"].set_index("group1")
    u_tst = df_uni[df_uni["test_type"] != "sphere_diversity"].set_index("test_type")
    u_specs = [
        ("Ashkenaz_ErfME_12", "Ashkenaz\n(Erf-ME, n=12)", COLORS["Ashkenaz"]),
        ("Knaan_ErfEU_indep10", "Knaan\n(Erf-EU, n=10*)", COLORS["Knaan"]),
        ("Tsarfat_all9", "Tsarfat\n(Nor+Tar+I14852, n=9)", COLORS["Tsarfat"]),
        ("Sepharad_all6", "Sepharad\n(Tàrrega Ibe, n=6)", COLORS["Sepharad"]),
    ]
    x3 = np.arange(len(u_specs))
    k1a_pct = [100.0 * float(u_div.loc[g, "k1_K1a1b1a"]) / float(u_div.loc[g, "n1"]) for g, _, _ in u_specs]
    big4_pct = [100.0 * float(u_div.loc[g, "k1_AJ_big4"]) / float(u_div.loc[g, "n1"]) for g, _, _ in u_specs]
    eff_l = [float(u_div.loc[g, "effective_lineages_expH"]) for g, _, _ in u_specs]
    ns_u = [int(u_div.loc[g, "n1"]) for g, _, _ in u_specs]

    wb = 0.34
    ax3.bar(x3 - wb / 2, k1a_pct, width=wb, color=[c for _, _, c in u_specs], alpha=0.90, label="mtDNA K1a1b1a (%)")
    ax3.bar(x3 + wb / 2, big4_pct, width=wb, color=[c for _, _, c in u_specs], alpha=0.38, hatch="///",
            edgecolor=[c for _, _, c in u_specs], label="AJ Big-4 mtDNA (K1a1b1a, K1a9, K2a2a1, N1b1b1)")

    for i in range(len(u_specs)):
        k1 = int(u_div.loc[u_specs[i][0], "k1_K1a1b1a"])
        kb = int(u_div.loc[u_specs[i][0], "k1_AJ_big4"])
        ax3.text(i - wb / 2, k1a_pct[i] + 2.0, f"{k1}/{ns_u[i]}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
        ax3.text(i + wb / 2, big4_pct[i] + 2.0, f"{kb}/{ns_u[i]}", ha="center", va="bottom", fontsize=7.8)
        ax3.text(i, 105.0, f"exp(H)={eff_l[i]:.1f}", ha="center", va="center", fontsize=7.6, color="#34495E",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#F4F6F7", edgecolor="#D5DBDB", lw=0.6))

    p_k1a = float(u_tst.loc["K1a1b1a_Tsarfat9_vs_Ashkenaz12", "fisher_p_two_sided"])
    p_b4 = float(u_tst.loc["AJ_Big4_Tsarfat9_vs_Ashkenaz12", "fisher_p_two_sided"])
    ax3.text(
        0.64, 0.80,
        f"Tsarfat vs. Ashkenaz Fisher exact:\nK1a1b1a: p = {p_k1a:.4f} | AJ Big-4: p = {p_b4:.4f}",
        transform=ax3.transAxes, ha="center", va="top", fontsize=7.7, fontweight="bold", color="#7B241C",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FDEDEC", edgecolor="#E6B0AA", lw=0.8),
    )

    ax3.set_xticks(x3)
    ax3.set_xticklabels([x[1] for x in u_specs], fontsize=8.0)
    ax3.set_ylim(0, 115)
    ax3.set_ylabel("Canonical Ashkenazi Maternal Founders (%)")
    ax3.set_title("C. Maternal Founder Divergence & Lineage Diversity Across Spheres", pad=10)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.grid(axis="y", ls=":", alpha=0.45)
    ax3.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2, bbox_to_anchor=(0.99, 0.62))

    fig.savefig(FIG / "fig3_ibd_landscape_chrx_roh_uniparental.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig3_ibd_landscape_chrx_roh_uniparental.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 publication figures (PDF + 300-DPI PNG) in figures/.")


if __name__ == "__main__":
    main()
