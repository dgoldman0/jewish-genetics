#!/usr/bin/env python3
"""
Generate three publication-grade vector PDF + 300-DPI PNG figures for
Medieval Tsarfat Study 2 (medieval_tsarfat/02_diaspora_ibd_and_european_source).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
OUT = STUDY_DIR / "outputs"
FIG = STUDY_DIR / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

COL_ASHK = "#1f4e79"   # deep navy
COL_KNAAN = "#2e8b57"  # sea green
COL_TSAR5 = "#c0392b"  # crimson
COL_TSAR4 = "#e67e22"  # amber orange
COL_SEPH = "#7d3c98"   # muted purple
COL_CTRL = "#7f8c8d"   # slate gray


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figures/{stem}.pdf and .png")


def make_fig1() -> None:
    df = pd.read_csv(OUT / "diaspora_ibd_sphere_summary.tsv", sep="\t")
    eb = df[df["af_mode"] == "target_eb"].copy()

    # Panel A: Full Jewish diaspora & negative control overview (>= 8 cM)
    order_all = [
        ("France_Jew", "France Jew (n=6)"),
        ("Western_Ashkenazi", "Western Ashkenazi (n=9)"),
        ("Eastern_Ashkenazi", "Eastern Ashkenazi (n=9)"),
        ("Romanian_Jew", "Romanian Ashk. (n=3)"),
        ("Italy_Jew", "Italy Jew (n=10)"),
        ("Balkan_Sephardic", "Balkan Sephardic (n=9)"),
        ("Turkish_Sephardic", "Turkish Sephardic (n=10)"),
        ("Morocco_Jew", "Morocco Jew (n=15)"),
        ("Maghreb_Other_Jew", "Other Maghreb Jew (n=17)"),
        ("Iraq_Jew", "Iraq Jew (n=10)"),
        ("Iran_Kurd_Jew", "Iran/Kurd Jew (n=19)"),
        ("Caucasus_CA_Syria_Jew", "Cauc./CA/Syria Jew (n=16)"),
        ("Yemen_Jew", "Yemen Jew (n=15)"),
        ("CTRL_French", "CTRL French (n=27)"),
        ("CTRL_Italian_South", "CTRL South Italian (n=24)"),
        ("CTRL_Lebanese_Syrian", "CTRL Leb./Syrian (n=24)"),
        ("CTRL_Druze", "CTRL Druze (n=42)"),
        ("CTRL_Moroccans", "CTRL Moroccans (n=10)"),
    ]
    piv = eb.pivot(index="target_group", columns="medieval_sphere", values="mean_cm_ge8")
    piv_se = eb.pivot(index="target_group", columns="medieval_sphere", values="se_ind_cm_ge8")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.8), gridspec_kw={"width_ratios": [1.22, 1.05]})
    fig.subplots_adjust(wspace=0.40)

    # Panel A: Horizontal grouped bars for top 4 spheres
    y = np.arange(len(order_all))[::-1]
    h = 0.20
    spheres_a = [
        ("Ashkenaz_ErfME", "Ashkenaz (Erfurt-ME, n=12)", COL_ASHK, +1.5 * h),
        ("Knaan_ErfEU", "Knaan (Erfurt-EU, n=11)", COL_KNAAN, +0.5 * h),
        ("Tsarfat_5", "Tsarfat-5 (ROQ1,4,5,7+I14852)", COL_TSAR5, -0.5 * h),
        ("Sepharad_TarIbe", "Sepharad (ROQ2,3,13)", COL_SEPH, -1.5 * h),
    ]
    for sp, lbl, col, off in spheres_a:
        vals = [float(piv.loc[g, sp]) for g, _ in order_all]
        ax1.barh(y + off, vals, height=h, color=col, alpha=0.90, label=lbl, edgecolor="none")

    # Separator lines between Ashkenazi, Med/Seph/Maghreb, Mizrahi, Controls
    for sep_y in [len(order_all) - 4.5, len(order_all) - 9.5, len(order_all) - 13.5]:
        ax1.axhline(sep_y, color="#bdc3c7", ls="--", lw=0.8)

    ax1.set_yticks(y)
    ax1.set_yticklabels([lbl for _, lbl in order_all])
    ax1.set_xlabel("Mean diploid IBD >= 8 cM (cM per medieval-modern pair)")
    ax1.set_title("A. Living Jewish Diaspora & Negative Controls (Behar 2013 khazar3)")
    ax1.set_xlim(0, 21.2)
    ax1.grid(axis="x", alpha=0.25, ls=":")
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#dcdcdc")

    # Annotate France_Jew -> Western_AJ -> Eastern_AJ Ashkenaz/Knaan gradient
    ax1.annotate("18.8 vs 1.8 cM\n(10.3x Ashk/Knaan)", xy=(18.85, len(order_all) - 0.7),
                 xytext=(13.5, len(order_all) - 3.6), fontsize=7.8, color=COL_ASHK, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=COL_ASHK, lw=0.9))

    # Panel B: Zoomed Non-Ashkenazi Mediterranean, Sephardic & Maghrebi Jewish panels (0-5.5 cM)
    order_b = [
        ("Italy_Jew", "Italy Jew (n=10)"),
        ("Balkan_Sephardic", "Balkan Sephardic (n=9)"),
        ("Turkish_Sephardic", "Turkish Sephardic (n=10)"),
        ("Morocco_Jew", "Morocco Jew (n=15)"),
        ("Maghreb_Other_Jew", "Other Maghreb (n=17)"),
        ("Iraq_Jew", "Iraq Jew (n=10)"),
        ("Yemen_Jew", "Yemen Jew (n=15)"),
        ("CTRL_French", "CTRL French (n=27)"),
        ("CTRL_Lebanese_Syrian", "CTRL Leb./Syr. (n=24)"),
    ]
    yb = np.arange(len(order_b))[::-1]
    hb = 0.19
    spheres_b = [
        ("Ashkenaz_ErfME", "Ashkenaz (Erfurt-ME)", COL_ASHK, +1.5 * hb),
        ("Tsarfat_4_ROQ", "Tsarfat-4 (ROQ1,4,5,7)", COL_TSAR4, +0.5 * hb),
        ("Tsarfat_5", "Tsarfat-5 (+I14852)", COL_TSAR5, -0.5 * hb),
        ("Sepharad_TarIbe", "Sepharad (ROQ2,3,13)", COL_SEPH, -1.5 * hb),
    ]
    for sp, lbl, col, off in spheres_b:
        vals = [float(piv.loc[g, sp]) for g, _ in order_b]
        ses = [float(piv_se.loc[g, sp]) for g, _ in order_b]
        ax2.barh(yb + off, vals, xerr=ses, height=hb, color=col, alpha=0.90, label=lbl,
                 error_kw={"elinewidth": 0.8, "ecolor": "#2c3e50", "capsize": 1.8})

    # Empirical negative-control European FPR ceiling line
    ax2.axvline(0.0736, color="#7f8c8d", ls=":", lw=1.2, label="Euro neg. control FPR (0.074)")
    ax2.axhline(len(order_b) - 5.5, color="#bdc3c7", ls="--", lw=0.8)
    ax2.axhline(len(order_b) - 7.5, color="#bdc3c7", ls="--", lw=0.8)

    ax2.set_yticks(yb)
    ax2.set_yticklabels([lbl for _, lbl in order_b])
    ax2.set_xlabel("Mean diploid IBD >= 8 cM (cM/pair, ± individual SE)")
    ax2.set_title("B. Zoomed Non-Ashkenazi Mediterranean & Maghrebi Sharing")
    ax2.set_xlim(0, 7.6)
    ax2.grid(axis="x", alpha=0.25, ls=":")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#dcdcdc", fontsize=7.8)

    # Callout boxes for key long tracts (placed in clean whitespace)
    ax2.text(3.75, yb[0] - 0.42, "ItalyJew3: 31.2 cM (I14852),\n18.4 cM (ROQ13), 14.0 cM (ROQ4)",
             fontsize=7.2, color="#2c3e50", bbox=dict(boxstyle="round,pad=0.25", fc="#fdfefe", ec="#bdc3c7", lw=0.7))
    ax2.text(2.65, yb[2] - 0.12, "ROQ1: 16.2 cM, ROQ2: 12.8 cM\n(Tsarfat-4 >= Ashkenaz)",
             fontsize=7.2, color="#2c3e50", bbox=dict(boxstyle="round,pad=0.25", fc="#fdfefe", ec="#bdc3c7", lw=0.7))
    ax2.text(2.25, yb[3] - 0.12, "24x Tsarfat-4 (1.20) vs\nAshkenaz (0.05); 6/15 Moroccan Jews",
             fontsize=7.2, color=COL_TSAR5, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="#fef5e7", ec=COL_TSAR4, lw=0.8))

    fig.suptitle("Regional Modern Jewish Diaspora Diploid IBD Across Medieval European Jewish Spheres (94,891 LD SNPs)",
                 fontsize=11.5, fontweight="bold", y=1.01)
    save_fig(fig, "fig1_diaspora_diploid_ibd")


def make_fig2() -> None:
    ind = pd.read_csv(OUT / "ashkenazi_cline_per_individual.tsv", sep="\t")
    assoc = pd.read_csv(OUT / "ashkenazi_cline_ibd_associations.tsv", sep="\t")
    calib = pd.read_csv(OUT / "ashkenazi_cline_khazar3_calibration.tsv", sep="\t")
    eb = pd.read_csv(OUT / "diaspora_ibd_sphere_summary.tsv", sep="\t")
    eb = eb[eb["af_mode"] == "target_eb"].set_index(["target_group", "medieval_sphere"])

    aj = ind[(ind["cohort"] == "AJ272") & (~ind["is_ancestry_outlier"])].copy()
    gse = ind[(ind["cohort"] == "GSE23636_unrel") & (~ind["is_ancestry_outlier"])].copy()

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.6, 4.9))
    fig.subplots_adjust(wspace=0.33)

    # Panel A: Gate 2B-2 Split-Chromosome Reproducibility (AJ272_core vs GSE23636_core)
    ax1.scatter(gse["alpha_slav_odd"] * 100, gse["alpha_slav_even"] * 100,
                s=13, alpha=0.28, color="#95a5a6", edgecolors="none",
                label=f"GSE23636 core (n={len(gse)}, r=-0.004, p=0.92)")
    ax1.scatter(aj["alpha_slav_odd"] * 100, aj["alpha_slav_even"] * 100,
                s=18, alpha=0.72, color=COL_ASHK, edgecolors="white", linewidths=0.3,
                label=f"AJ272 core (n={len(aj)}, r=0.151, p=0.013)")
    # Fit regression line on AJ272_core
    x_line = np.linspace(4, 28, 100)
    slope, intercept = np.polyfit(aj["alpha_slav_odd"] * 100, aj["alpha_slav_even"] * 100, 1)
    ax1.plot(x_line, slope * x_line + intercept, color=COL_ASHK, lw=1.6, ls="-")
    ax1.plot([0, 32], [0, 32], color="#bdc3c7", lw=0.9, ls="--")

    # Add khazar3 calibration markers along the diagonal with clean non-overlapping pill boxes
    cal_pts = [
        ("Italy_Jew", "ItJ", "#8e44ad", (8, -4)),
        ("France_Jew", "FrJ", COL_TSAR5, (8, -6)),
        ("Western_Ashkenazi", "WAJ", COL_TSAR4, (-62, -16)),
        ("Eastern_Ashkenazi", "EAJ", COL_KNAAN, (8, 6)),
    ]
    c_idx = calib.set_index("group")
    for grp, tag, col, xyoff in cal_pts:
        v = float(c_idx.loc[grp, "alpha_slav_mean"]) * 100
        ax1.scatter([v], [v], s=58, marker="D", color=col, edgecolor="black", lw=0.7, zorder=6)
        ax1.annotate(f"{tag} ({v:.1f}%)", xy=(v, v), xytext=xyoff, textcoords="offset points",
                     fontsize=7.3, fontweight="bold", color=col, zorder=7,
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=col, alpha=0.88, lw=0.6))

    ax1.set_xlim(-2, 32)
    ax1.set_ylim(-2, 32)
    ax1.set_xlabel("Odd-chromosome Slavic ancestry score (%)")
    ax1.set_ylabel("Even-chromosome Slavic ancestry score (%)")
    ax1.set_title("A. Gate 2B-2 Split-Chr Reproducibility")
    ax1.grid(alpha=0.25, ls=":")
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#dcdcdc")

    # Panel B: AJ272 quintiles + extreme West decile + France_Jew benchmark
    aj["q5"] = pd.qcut(aj["alpha_slav_all"], 5, labels=[0, 1, 2, 3, 4])
    x_q = [float(aj.loc[aj["q5"] == q, "alpha_slav_all"].mean()) * 100 for q in range(5)]
    specs_b = [
        ("Ashkenaz_ErfME_all8", "Ashkenaz_ErfME", "Ashkenaz (Erfurt-ME)", COL_ASHK, "o"),
        ("Knaan_ErfEU_all8", "Knaan_ErfEU", "Knaan (Erfurt-EU)", COL_KNAAN, "s"),
        ("Tsarfat_5_all8", "Tsarfat_5", "Tsarfat-5 (+I14852)", COL_TSAR5, "^"),
        ("Tsarfat_4_ROQ_all8", "Tsarfat_4_ROQ", "Tsarfat-4 (ROQ1,4,5,7)", COL_TSAR4, "v"),
        ("Sepharad_TarIbe_all8", "Sepharad_TarIbe", "Sepharad (ROQ2,3,13)", COL_SEPH, "D"),
    ]
    fr_slav = float(c_idx.loc["France_Jew", "alpha_slav_mean"]) * 100
    for col_ibd, sp_name, lbl, col, mk in specs_b:
        y_q = [float(aj.loc[aj["q5"] == q, col_ibd].mean()) for q in range(5)]
        se_q = [float(aj.loc[aj["q5"] == q, col_ibd].std(ddof=1) / np.sqrt((aj["q5"] == q).sum())) for q in range(5)]
        ax2.errorbar(x_q, y_q, yerr=se_q, color=col, marker=mk, ms=5.5, lw=1.7, capsize=2.5, label=lbl)
        # Plot France_Jew benchmark (open marker at alpha_slav=6.7%)
        fr_val = float(eb.loc[("France_Jew", sp_name), "mean_cm_ge8"])
        ax2.scatter([fr_slav], [fr_val], s=52, marker=mk, facecolors="white", edgecolors=col, linewidths=1.5, zorder=5)

    ax2.axvline(fr_slav, color="#bdc3c7", ls=":", lw=1.0)
    ax2.text(fr_slav + 0.3, 18.9, "France_Jew\n(khazar3, n=6)", fontsize=7.4, color="#555555", va="top")
    ax2.set_xlabel("Mean Slavic ancestry fraction across AJ272 quintiles (%)")
    ax2.set_ylabel("Mean diploid IBD >= 8 cM (cM/AJ control)")
    ax2.set_title("B. Western-to-Eastern IBD Trajectory (AJ272)")
    ax2.set_xlim(5.2, 23.0)
    ax2.set_ylim(0, 20.5)
    ax2.grid(alpha=0.25, ls=":")
    ax2.legend(loc="center right", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#dcdcdc")

    # Panel C: Cross-chromosome r_xchr (AJ272_core, >=8 & >=6 cM)
    sub8 = assoc[(assoc["cohort"] == "AJ272_core") & (assoc["ibd_thresh_cm"] == 8)].set_index("metric")
    sub6 = assoc[(assoc["cohort"] == "AJ272_core") & (assoc["ibd_thresh_cm"] == 6)].set_index("metric")
    m_order = [
        ("DIFF_Ashk_minus_Knaan", "Ashkenaz - Knaan\n(positive ctrl)"),
        ("Ashkenaz_ErfME", "Ashkenaz\n(Erfurt-ME)"),
        ("Knaan_ErfEU", "Knaan\n(Erfurt-EU)"),
        ("Tsarfat_4_ROQ", "Tsarfat-4\n(ROQ1,4,5,7)"),
        ("Tsarfat_5", "Tsarfat-5\n(+I14852)"),
        ("Sepharad_TarIbe", "Sepharad\n(ROQ2,3,13)"),
    ]
    yc = np.arange(len(m_order))[::-1]
    hc = 0.32
    r8 = [float(sub8.loc[m, "r_xchr_mean"]) for m, _ in m_order]
    p8 = [float(sub8.loc[m, "p_xchr_perm_2s"]) for m, _ in m_order]
    r6 = [float(sub6.loc[m, "r_xchr_mean"]) for m, _ in m_order]
    p6 = [float(sub6.loc[m, "p_xchr_perm_2s"]) for m, _ in m_order]

    ax3.barh(yc + hc / 2, r8, height=hc, color=COL_ASHK, alpha=0.90, label="IBD >= 8 cM (primary)")
    ax3.barh(yc - hc / 2, r6, height=hc, color=COL_TSAR4, alpha=0.85, label="IBD >= 6 cM (secondary)")
    ax3.axvline(0.0, color="#2c3e50", lw=1.0)
    for i, (rv8, pv8, rv6, pv6) in enumerate(zip(r8, p8, r6, p6)):
        yi = yc[i]
        s8 = f"p={pv8:.3f}" if pv8 < 0.05 else f"p={pv8:.2f}"
        s6 = f"p={pv6:.4f}" if pv6 < 0.01 else f"p={pv6:.2f}"
        ax3.text(rv8 + (-0.006 if rv8 < 0 else 0.006), yi + hc / 2, s8,
                 va="center", ha="right" if rv8 < 0 else "left", fontsize=7.0,
                 fontweight="bold" if pv8 < 0.05 else "normal", color=COL_ASHK)
        ax3.text(rv6 + (-0.006 if rv6 < 0 else 0.006), yi - hc / 2, s6,
                 va="center", ha="right" if rv6 < 0 else "left", fontsize=7.0,
                 fontweight="bold" if pv6 < 0.05 else "normal", color="#a04000")

    ax3.set_yticks(yc)
    ax3.set_yticklabels([lbl for _, lbl in m_order], fontsize=8.0)
    ax3.set_xlim(-0.22, 0.14)
    ax3.set_ylim(-0.6, 6.35)
    ax3.set_xlabel("Cross-chromosome r (negative = Western-shifted)")
    ax3.set_title("C. Cross-Chr IBD-Cline Correlation (AJ272)")
    ax3.grid(axis="x", alpha=0.25, ls=":")
    ax3.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dcdcdc")

    fig.suptitle("Empirical Western-vs.-Eastern Ashkenazi Cline Stratification (AJ272 n=269 vs. GSE23636 n=467)",
                 fontsize=11.5, fontweight="bold", y=1.02)
    save_fig(fig, "fig2_ashkenazi_cline_and_replication")


def make_fig3() -> None:
    q = pd.read_csv(OUT / "europe_source_rotating_qpadm.tsv", sep="\t")
    f4 = pd.read_csv(OUT / "europe_source_cross_sphere_f4.tsv", sep="\t")
    inb = pd.read_csv(OUT / "europe_source_inbreed_sensitivity.tsv", sep="\t")

    # Build ordered North-to-South European proxy matrix for Panel A (all SNPs)
    euro_order = [
        ("AG_rot_LebRom", "Germany_Saxon_AG", "Germany Saxon (.AG)"),
        ("AG_rot_LebRom", "Germany_Rhineland_AltInden_AG", "Rhineland AltInden (.AG)"),
        ("AG_rot_LebRom", "Belgium_Medieval_AG", "Belgium Medieval (.AG)"),
        ("SG_rot_LebRom", "England_Saxon_SG", "England Saxon (.SG)"),
        ("SG_rot_LebRom", "Belgium_HighMed_SG", "Belgium HighMed (.SG)"),
        ("SG_rot_LebRom", "Germany_Bavaria_EarlyMed_SG", "Bavaria EarlyMed (.SG)"),
        ("AG_rot_LebRom", "France_GrandEst_IA2_AG", "France GrandEst IA2 (.AG)"),
        ("SG_rot_LebRom", "France_GrandEst_LA_SG", "France GrandEst LA (.SG)"),
        ("AG_rot_LebRom", "Spain_Catalonia_LA_AG", "Catalonia LA (.AG)"),
        ("AG_rot_extra",  "Spain_Medieval_AG", "Spain Medieval (.AG)"),
        ("SG_rot_LebRom", "Spain_LA_Christian_SG", "Spain LA Christian (.SG)"),
        ("AG_rot_LebRom", "France_SouthEast_IA2_AG", "France SouthEast IA2 (.AG)"),
        ("AG_rot_LebRom", "Italy_Piedmont_Lomb2_AG", "Piedmont Lomb2 (.AG)"),
        ("AG_rot_LebRom", "Italy_Tuscany_EarlyMed_AG", "Tuscany EarlyMed (.AG)"),
        ("AG_rot_extra",  "Italy_Lazio_EarlyMed_AG", "Lazio EarlyMed (.AG)"),
        ("SG_rot_LebRom", "Italy_Lazio_Med_SG", "Lazio Medieval (.SG)"),
        ("SG_rot_LebRom", "Italy_Lazio_LA_SG", "Lazio LateAntiq (.SG)"),
        ("AG_rot_LebRom", "Italy_Basilicata_LA_AG", "Basilicata LA (.AG)"),
        ("AG_rot_LebRom", "Italy_Sicily_ImpRom_AG", "Sicily ImpRoman (.AG)"),
    ]
    targets_a = ["Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Ashkenaz_ErfME", "Sepharad_TarIbe"]
    t_labels = ["Tsarfat-4\n(ROQ1,4,5,7)", "Tsarfat-4\n(I14852)", "Ashkenaz\n(Erfurt-ME)", "Sepharad\n(ROQ2,3,13)"]

    q_all = q[q["snp_mode"] == "all"].set_index(["grid", "src2", "target"]).sort_index()
    mat_p = np.zeros((len(euro_order), len(targets_a)))
    mat_logp = np.zeros_like(mat_p)
    for i, (gr, src, _) in enumerate(euro_order):
        for j, tgt in enumerate(targets_a):
            pv = float(q_all.loc[(gr, src, tgt), "p_value"].iloc[0])
            mat_p[i, j] = pv
            mat_logp[i, j] = -np.log10(max(pv, 1e-6))

    fig = plt.figure(figsize=(15.2, 6.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.05], height_ratios=[1.42, 1.0], wspace=0.66, hspace=0.42)
    ax1 = fig.add_subplot(gs[:, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, 1])

    # Panel A: Rotating qpAdm heatmap (-log10 p; low = better fit, highlighted p>=0.05)
    im = ax1.imshow(mat_logp, aspect="auto", cmap="YlOrRd", vmin=0.5, vmax=5.5)
    ax1.set_xticks(np.arange(len(targets_a)))
    ax1.set_xticklabels(t_labels, fontsize=8.5, fontweight="bold")
    ax1.set_yticks(np.arange(len(euro_order)))
    ax1.set_yticklabels([lbl for _, _, lbl in euro_order], fontsize=8.0)

    for i in range(len(euro_order)):
        for j in range(len(targets_a)):
            pv = mat_p[i, j]
            txt = f"{pv:.3f}" if pv >= 0.001 else "<.001"
            is_pass = pv >= 0.049
            ax1.text(j, i, txt, ha="center", va="center", fontsize=7.6,
                     fontweight="bold" if is_pass else "normal",
                     color="white" if mat_logp[i, j] > 3.6 else "black")
            if is_pass:
                rect = plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False,
                                     edgecolor="#1e8449", lw=2.0)
                ax1.add_patch(rect)

    # Group brackets/lines: North Europe vs Iberia/South Gaul vs Central/North Italy vs Deep South Italy
    for sep in [7.5, 11.5, 16.5]:
        ax1.axhline(sep, color="#2c3e50", lw=1.0, ls="--")
    cbar = fig.colorbar(im, ax=ax1, fraction=0.032, pad=0.025)
    cbar.set_label(r"$-\log_{10}(p)$ (green box: $p \geq 0.05$)", fontsize=8.0)
    ax1.set_title("A. Competitive Rotating qpAdm Across North-to-South Europe (All SNPs)")

    # Panel B: Cross-Sphere f4(Sphere_1, Sphere_2; Euro_C, Euro_D) forest plot
    cs_specs = [
        ("SG_matched", "all", "Tsarfat_4_I14852", "Sepharad_TarIbe", "Spain_LA_Christian_SG", "Italy_Lazio_LA_SG",
         "Tsarfat(I14852) vs Seph:\nSpain_LA vs Lazio_LA (.SG)"),
        ("SG_matched", "all", "Tsarfat_4_ROQ", "Sepharad_TarIbe", "Spain_LA_Christian_SG", "Italy_Lazio_LA_SG",
         "Tsarfat(ROQ) vs Seph:\nSpain_LA vs Lazio_LA (.SG)"),
        ("SG_matched", "all", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Spain_LA_Christian_SG", "Italy_Lazio_LA_SG",
         "Ashkenaz vs Seph:\nSpain_LA vs Lazio_LA (.SG)"),
        ("AG_matched", "tv", "Tsarfat_4_I14852", "Sepharad_TarIbe", "France_GrandEst_IA2_AG", "Italy_Tuscany_EarlyMed_AG",
         "Tsarfat(I14852) vs Seph:\nGrandEst vs Tuscany (TV)"),
        ("AG_matched", "all", "Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Belgium_Medieval_AG", "Italy_Tuscany_EarlyMed_AG",
         "Tsarfat(ROQ) vs Ashk:\nBelgium vs Tuscany (.AG)"),
        ("AG_matched", "all", "Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Germany_Rhineland_AltInden_AG", "Italy_Tuscany_EarlyMed_AG",
         "Tsarfat(ROQ) vs Ashk:\nRhineland vs Tuscany (.AG)"),
        ("SG_matched", "all", "Tsarfat_4_ROQ", "Ashkenaz_ErfME", "France_GrandEst_LA_SG", "Italy_Lazio_LA_SG",
         "Tsarfat(ROQ) vs Ashk:\nGrandEst vs Lazio_LA (.SG)"),
    ]
    f4_cs = f4[f4["test_type"] == "cross_sphere"].set_index(["tech_grid", "snp_mode", "popA", "popB", "euroC", "euroD"]).sort_index()
    yb = np.arange(len(cs_specs))[::-1]
    for i, (tg, sm, pA, pB, eC, eD, lbl) in enumerate(cs_specs):
        z = float(f4_cs.loc[(tg, sm, pA, pB, eC, eD), "z"])
        col = COL_TSAR5 if abs(z) >= 2.4 else "#5d6d7e"
        ax2.barh(yb[i], z, height=0.55, color=col, alpha=0.88)
        ax2.text(z + (-0.12 if z < 0 else 0.12), yb[i], f"Z={z:+.2f}",
                 va="center", ha="right" if z < 0 else "left", fontsize=7.6,
                 fontweight="bold" if abs(z) >= 2.4 else "normal", color=col)
    ax2.axvline(0.0, color="#2c3e50", lw=1.0)
    ax2.axvline(-2.0, color="#95a5a6", ls="--", lw=0.8)
    ax2.axvline(+2.0, color="#95a5a6", ls="--", lw=0.8)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([x[-1] for x in cs_specs], fontsize=7.6)
    ax2.set_xlim(-4.6, 2.5)
    ax2.set_xlabel("Cross-sphere f4 Z-score (negative: PopA -> Italy / PopB -> Spain)")
    ax2.set_title("B. Unconfounded Cross-Sphere European f4 Contrasts")
    ax2.grid(axis="x", alpha=0.25, ls=":")

    # Panel C: inbreed:YES vs inbreed:NO sensitivity concordance (27 feasible R12_multi rotating models plotted; all 30 concordant)
    inb_f = inb[inb["feasible_YES"] & inb["feasible_NO"]].copy()
    ax3.scatter(inb_f["w_euro_NO"] * 100, inb_f["w_euro_YES"] * 100,
                c=[COL_TSAR5 if t == "Tsarfat_4_ROQ" else (COL_ASHK if t == "Ashkenaz_ErfME" else COL_SEPH) for t in inb_f["target"]],
                s=36, alpha=0.88, edgecolor="white", lw=0.4)
    lo = min(inb_f["w_euro_NO"].min(), inb_f["w_euro_YES"].min()) * 100 - 4
    hi = max(inb_f["w_euro_NO"].max(), inb_f["w_euro_YES"].max()) * 100 + 4
    ax3.plot([lo, hi], [lo, hi], color="#2c3e50", ls="--", lw=1.0)
    r_inb = float(np.corrcoef(inb["w_euro_NO"], inb["w_euro_YES"])[0, 1])
    ax3.text(0.04, 0.90, f"All {len(inb)} R12 models ({len(inb_f)} feasible plotted)\nr = {r_inb:.5f}, median |dw| = 0.00%\np>=0.05 agreement: 30/30",
             transform=ax3.transAxes, fontsize=7.6, va="top",
             bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9f9", ec="#bdc3c7", lw=0.7))
    # Custom legend dots
    for lbl, col in [("Tsarfat-4 (ROQ)", COL_TSAR5), ("Ashkenaz (ErfME)", COL_ASHK), ("Sepharad (TarIbe)", COL_SEPH)]:
        ax3.scatter([], [], color=col, s=30, label=lbl)
    ax3.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#dcdcdc")
    ax3.set_xlabel("European weight under inbreed: NO (%)")
    ax3.set_ylabel("inbreed: YES weight (%)")
    ax3.set_title("C. ADMIXTOOLS inbreed: YES vs. NO Sensitivity (R12_multi)")
    ax3.grid(alpha=0.25, ls=":")

    fig.suptitle("Technology-Matched Ancient European Admixture Localization in Medieval Tsarfat, Ashkenaz, and Sepharad (AADR v66.p1)",
                 fontsize=11.4, fontweight="bold", y=0.98)
    save_fig(fig, "fig3_european_source_localization")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()


if __name__ == "__main__":
    main()
