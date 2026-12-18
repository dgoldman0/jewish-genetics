#!/usr/bin/env python3
"""
Generate publication-grade PDF and 300-DPI PNG figures for Study 6:
  fig1_tarrega_onomastics_and_fs164_clustering.{pdf,png}
  fig2_erfurt_isotopes_chronology_and_qc.{pdf,png}
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

STUDY_DIR = Path(__file__).resolve().parent
OUT_DIR = STUDY_DIR / "outputs"
FIG_DIR = STUDY_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.3,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def make_fig1() -> None:
    df_sum = pd.read_csv(OUT_DIR / "tarrega_onomastic_summary.tsv", sep="\t").set_index("onomastic_class")
    df_mg = pd.read_csv(OUT_DIR / "tarrega_mass_grave_stratification.tsv", sep="\t")
    seq = df_mg[df_mg["sequenced_clean"]].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.8), gridspec_kw={"width_ratios": [1.02, 1.18]})
    fig.subplots_adjust(left=0.06, right=0.985, top=0.87, bottom=0.25, wspace=0.24)

    # ---------------- Panel A: Tarrega Archival Onomastics (70 List no. 1 families) ----------------
    periods = ["list1_pre_1306_1280_1305", "list1_post_1306_pre_1348", "list1_post_1348_new"]
    period_labels = [
        "Pre-1306 Founding\n(1280–1305)\nn = 13",
        "Post-1306 Expansion\n(1308–1347)\nn = 39",
        "Post-1348 New Entries\n(1352–1361)\nn = 18",
    ]
    cls_order = [
        ("Arabic_Iberian_Hebrew_Patronymic", "Arabic-Iberian / Hebrew patronymics", "#4E79A7"),
        ("Catalan_Aragonese_Iberian_Toponym", "Catalan / Iberian toponyms", "#76B7B2"),
        ("Catalan_Occitan_Romance_Jewish", "Catalan–Occitan Romance Jewish", "#F28E2B"),
        ("Trans_Pyrenean_Occitan_Provencal", "Explicit Occitan / Provençal toponyms*", "#D62728"),
        ("Maghrebi_Toponym", "Maghrebi toponym (de Fez, post-1348)", "#8C564B"),
    ]

    x = np.arange(len(periods))
    totals = np.array([df_sum[p].sum() for p in periods], dtype=float)
    bottom = np.zeros(len(periods))
    for cls_key, label, color in cls_order:
        vals = np.array([df_sum.loc[cls_key, p] for p in periods], dtype=float)
        pcts = 100.0 * vals / totals
        ax1.bar(x, pcts, bottom=bottom, width=0.56, color=color, edgecolor="white", linewidth=0.9, label=label)
        for xi, v, pct, b in zip(x, vals, pcts, bottom):
            if v >= 2 and pct >= 6.5:
                txt_col = "white" if color in {"#4E79A7", "#D62728", "#8C564B"} else "#1A1A1A"
                ax1.text(xi, b + pct / 2.0, f"{int(v)}\n({pct:.0f}%)", ha="center", va="center", fontsize=8.3, fontweight="bold", color=txt_col)
            elif v > 0:
                ax1.text(xi + 0.32, b + pct / 2.0, f"{int(v)} ({pct:.1f}%)", ha="left", va="center", fontsize=8.0, fontweight="bold", color=color)
        bottom += pcts

    ax1.set_xticks(x)
    ax1.set_xticklabels(period_labels)
    ax1.set_xlim(-0.48, 2.78)
    ax1.set_ylim(0, 121)
    ax1.set_ylabel("Share of newly attested Tàrrega families (%)")
    ax1.set_title("A. Tàrrega Archival Onomastic Shift (1280–1361, n = 70)", loc="left", pad=10)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)
    ax1.set_axisbelow(True)

    ax1.annotate(
        "Romance + Trans-Pyrenean share:\n7.7% → 48.7% (OR = 11.4, p = 0.0092)\nExplicit N. French tags: 0 / 52 pre-1348",
        xy=(1.0, 100.8),
        xytext=(0.12, 106.0),
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF8EB", edgecolor="#C97A2B", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#C97A2B", lw=1.0, connectionstyle="arc3,rad=-0.12"),
    )
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=False, handlelength=1.2, columnspacing=1.0)

    # ---------------- Panel B: Les Roquetes Mass-Grave Spatial Stratification ----------------
    fs164 = seq[seq["in_fs164"]].sort_values("ue_number")
    other = seq[~seq["in_fs164"]].copy()
    g_rank = {"54": 1, "162": 2, "163": 3, "166": 4, "Individual grave": 5}
    other["gr"] = other["grave_fs"].map(g_rank)
    other = other.sort_values("gr")

    xs_left = np.arange(len(fs164), dtype=float)
    xs_right = np.arange(len(other), dtype=float) + len(fs164) + 1.15
    all_df = pd.concat([fs164.assign(xpos=xs_left), other.assign(xpos=xs_right)], ignore_index=True)

    ax2.axvspan(-0.55, len(fs164) - 0.45, color="#FDECEC", alpha=0.52, zorder=0)
    ax2.axvspan(len(fs164) + 0.55, xs_right[-1] + 0.65, color="#EEF4FA", alpha=0.65, zorder=0)
    ax2.axvline(len(fs164) + 0.05, color="#666666", linestyle="--", linewidth=1.0, zorder=1)
    ax2.axhline(0.0, color="#888888", linestyle=":", linewidth=0.9, zorder=1)
    ax2.axhline(2.0, color="#C0392B", linestyle=":", linewidth=0.9, alpha=0.65, zorder=1)

    color_map = {
        "Tarrega_West": "#C0392B",
        "Tarrega_Iberian": "#2C6E91",
        "Tarrega_Iberian_leaning_lowcov": "#7CA7C0",
        "Individual_grave_lowcov": "#7F8C8D",
    }
    marker_map = {
        "Tarrega_West": "o",
        "Tarrega_Iberian": "s",
        "Tarrega_Iberian_leaning_lowcov": "^",
        "Individual_grave_lowcov": "D",
    }

    for _, row in all_df.iterrows():
        st = row["genetic_stratum"]
        sz = 120 if row["snps_2m"] >= 300000 else 72
        ax2.scatter(
            row["xpos"],
            row["f4_ErfME_over_EU_z"],
            s=sz,
            color=color_map[st],
            marker=marker_map[st],
            edgecolor="black",
            linewidth=0.8,
            zorder=4,
        )
        rid = row["roq_id"]
        xp, yp = row["xpos"], row["f4_ErfME_over_EU_z"]
        if rid == "ROQ7":
            ax2.text(xp - 0.34, yp + 0.32, "ROQ7 (M)\nE2 | R0a4\n2nd-deg I14852", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#922B21")
        elif rid == "ROQ4":
            ax2.text(xp + 0.32, yp + 0.29, "ROQ4 (M)\nM1a1b1c", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#922B21")
        elif rid == "ROQ1":
            ax2.text(xp, yp + 0.28, "ROQ1 (M)\nL2a1c+16129‡", ha="center", va="bottom", fontsize=7.5, color="#922B21")
        elif rid == "ROQ5":
            ax2.text(xp, yp - 0.48, "ROQ5 (F)\nL2a1c+16129‡", ha="center", va="top", fontsize=7.5, color="#922B21")
        elif rid == "ROQ3":
            ax2.text(xp, yp - 0.33, "ROQ3 (F)\nJ1c1f", ha="center", va="top", fontsize=7.5, color="#1F4E68")
        elif rid == "ROQ12":
            ax2.text(xp, yp - 0.28, "ROQ12 (F)\nK1a1b1a\n(low cov)", ha="center", va="top", fontsize=7.3, color="#4A6B82")
        elif rid == "ROQ13":
            ax2.text(xp, yp - 0.32, "ROQ13 (F)\nH1bo†\n222 cM ROQ2", ha="center", va="top", fontsize=7.3, color="#1F4E68")
        elif rid == "ROQ10":
            ax2.text(xp, yp + 0.30, "ROQ10 (F)\nH1bo†\n(low cov)", ha="center", va="bottom", fontsize=7.3, color="#4A6B82")
        elif rid == "ROQ11":
            ax2.text(xp, yp + 0.28, "ROQ11 (F)\nH20a1a\n(low cov)", ha="center", va="bottom", fontsize=7.3, color="#4A6B82")
        elif rid == "ROQ2":
            ax2.text(xp, yp - 0.32, "ROQ2 (M)\nU4a2 | E1b1b\n222 cM ROQ13", ha="center", va="top", fontsize=7.3, color="#1F4E68")
        elif rid == "ROQ15":
            ax2.text(xp, yp + 0.76, "ROQ15 (F)\nU5a2b\n(indiv. grave)", ha="center", va="bottom", fontsize=7.3, color="#555555")

    ax2.text(2.5, 7.05, "Mass Grave FS 164 (n = 6)\n4 / 6 Tarrega_West (adjacent UE 1210–1222)", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#922B21")
    ax2.text(xs_right.mean(), 7.05, "All Other Graves (n = 5)\n0 / 5 Tarrega_West", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#1F4E68")

    xt_labels = []
    for _, row in all_df.iterrows():
        if row["in_fs164"]:
            xt_labels.append(f"UE\n{int(row['ue_number'])}")
        else:
            g = "UF2\n(indiv)" if row["grave_fs"] == "Individual grave" else f"FS\n{row['grave_fs']}"
            xt_labels.append(g)
    ax2.set_xticks(all_df["xpos"])
    ax2.set_xticklabels(xt_labels, fontsize=8.2)
    ax2.set_xlim(-0.68, xs_right[-1] + 0.92)
    ax2.set_ylim(-1.25, 7.30)
    ax2.set_ylabel("f4(CEU, ROQx; Erfurt-EU, Erfurt-ME) Z-score")
    ax2.set_title("B. Les Roquetes Mass-Grave Spatial Stratification (n = 11)", loc="left", pad=10)
    ax2.grid(axis="y", linestyle=":", alpha=0.45)

    ax2.text(
        xs_right.mean(),
        -1.08,
        "FS 164 enrichment (all 11): 4/6 vs 0/5\nFisher 1-sided p = 0.045, 2-sided p = 0.061",
        ha="center",
        va="bottom",
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#666666", lw=0.8),
    )

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#C0392B", markeredgecolor="k", markersize=8.5, label="Tarrega_West (≥300k SNPs)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#2C6E91", markeredgecolor="k", markersize=8.5, label="Tarrega_Iberian (≥300k SNPs)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#7CA7C0", markeredgecolor="k", markersize=7.5, label="Iberian-leaning (<250k SNPs)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#7F8C8D", markeredgecolor="k", markersize=7.2, label="Individual grave UF2 (<150k SNPs)"),
    ]
    ax2.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=False)

    fig.suptitle(
        "Tàrrega Archival Onomastics (1280–1361) and Les Roquetes Mass-Grave Stratification (July 1348)",
        fontsize=12.6,
        fontweight="bold",
        y=0.955,
    )
    fig.text(
        0.06,
        0.015,
        "*Explicit Occitan/Provençal toponyms in pre-1348 Tàrrega: Provençal (1339), de Besiers (1342–1346), plus marriage-linked de Narbona (1341, #42 Abenafia).  Shared mtDNA: ‡L2a1c+16129 (ROQ1 & ROQ5, both FS 164); †H1bo (ROQ13 FS 54 & ROQ10 FS 162).",
        fontsize=7.7,
        color="#444444",
    )

    fig.savefig(FIG_DIR / "fig1_tarrega_onomastics_and_fs164_clustering.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig1_tarrega_onomastics_and_fs164_clustering.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    df_erf = pd.read_csv(OUT_DIR / "erfurt_bioarchaeology_isotopes.tsv", sep="\t")
    iso = df_erf[df_erf["d18O_enamel_vpdb"].notna()].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.6), gridspec_kw={"width_ratios": [1.02, 1.18]})
    fig.subplots_adjust(left=0.065, right=0.985, top=0.87, bottom=0.22, wspace=0.30)

    # ---------------- Panel A: Erfurt Enamel d18O vs d13C + FTIR QC Flag ----------------
    eu = iso[iso["subgroup"] == "Erfurt-EU"]
    me_core = iso[(iso["subgroup"] == "Erfurt-ME") & (iso["sample_id"] != "I14852")]
    i4852 = iso[iso["sample_id"] == "I14852"].iloc[0]

    for grp, col in [(eu, "#3B75AF"), (me_core, "#D97B29")]:
        mx, sx = grp["d13C_enamel_vpdb"].mean(), grp["d13C_enamel_vpdb"].std(ddof=1)
        my, sy = grp["d18O_enamel_vpdb"].mean(), grp["d18O_enamel_vpdb"].std(ddof=1)
        rect = FancyBboxPatch(
            (mx - sx, my - sy), 2 * sx, 2 * sy,
            boxstyle="round,pad=0.04", facecolor=col, edgecolor=col, alpha=0.14, lw=1.0, zorder=1
        )
        ax1.add_patch(rect)

    ax1.scatter(eu["d13C_enamel_vpdb"], eu["d18O_enamel_vpdb"], s=78, color="#2B6CB0", marker="o", edgecolor="black", lw=0.7, label="Erfurt-EU (n = 10, clean enamel)", zorder=3)
    ax1.scatter(me_core["d13C_enamel_vpdb"], me_core["d18O_enamel_vpdb"], s=82, color="#D97B29", marker="s", edgecolor="black", lw=0.7, label="Erfurt-ME core (n = 9, clean enamel)", zorder=3)
    ax1.scatter(
        [i4852["d13C_enamel_vpdb"]],
        [i4852["d18O_enamel_vpdb"]],
        s=155,
        facecolor="#FFF0F0",
        edgecolor="#C0392B",
        marker="D",
        lw=2.0,
        label="I14852 (Grave 41) — FTIR QC FLAG",
        zorder=5,
    )

    ax1.annotate(
        "I14852 (Grave 41, 60+ F)\nδ¹⁸O = −9.13‰ (−5.18 SD vs 19 clean)\nδ¹³C = −13.96‰ (−2.67 SD)\nFTIR QC FLAG: unique Amide I/II peaks\n(dentin admixture; Tooth = '-', 3.8 mg)\n→ Precludes geographic assignment",
        xy=(i4852["d13C_enamel_vpdb"], i4852["d18O_enamel_vpdb"]),
        xytext=(-13.52, -8.85),
        fontsize=8.0,
        color="#8B1A1A",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF5F5", edgecolor="#C0392B", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.2, connectionstyle="arc3,rad=0.12"),
        zorder=6,
    )

    # Clean non-overlapping leader annotations for key clean burials
    annots = [
        ("I14850", "I14850 (1349 hoard jewelry)", (-12.33, -2.92), "right"),
        ("I14904", "I14904 (killed)", (-12.35, -4.40), "right"),
        ("I14903", "I14903", (-13.28, -6.28), "right"),
        ("I13865", "I13865", (-13.52, -6.68), "left"),
    ]
    for sid, txt, xy_txt, ha in annots:
        row = iso[iso["sample_id"] == sid].iloc[0]
        ax1.annotate(
            txt,
            xy=(row["d13C_enamel_vpdb"], row["d18O_enamel_vpdb"]),
            xytext=xy_txt,
            ha=ha,
            va="center",
            fontsize=7.6,
            color="#2D3748",
            arrowprops=dict(arrowstyle="-", color="#718096", lw=0.75, shrinkA=2, shrinkB=5),
            zorder=5,
        )

    ax1.text(
        -14.08,
        -2.62,
        "Clean-enamel group separation:\nErfurt-EU mean δ¹⁸O = −4.11 ± 0.58‰\nErfurt-ME core mean = −5.32 ± 0.64‰\nMWU p = 0.0022 (excl. I14852)",
        fontsize=8.0,
        va="top",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#64748B", lw=0.8),
    )

    ax1.set_xlim(-14.15, -12.30)
    ax1.set_ylim(-9.85, -2.35)
    ax1.set_xlabel("Enamel bioapatite δ¹³C (‰ VPDB)")
    ax1.set_ylabel("Enamel bioapatite δ¹⁸O (‰ VPDB)")
    ax1.set_title("A. Erfurt Enamel Isotopes & FTIR-ATR QC Audit (n = 20)", loc="left", pad=10)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, frameon=False)

    # ---------------- Panel B: Erfurt 14C Calibration Plateau & 1st vs 2nd Community Chronology ----------------
    c14_rows = [
        ("I13869 (Gr. 48, EU, Fam B)", 1266, 1298, "Erfurt-EU", "XAD"),
        ("I13869 (Gr. 48, EU, Fam B)", 1278, 1380, "Erfurt-EU", "Gelatin"),
        ("I14898 (Gr. 51, EU, Fam A)", 1282, 1389, "Erfurt-EU", "XAD"),
        ("I14741 (Gr. 13, ME)", 1285, 1389, "Erfurt-ME", "Gelatin"),
        ("I14853 (Gr. 50, EU, Fam A)", 1288, 1389, "Erfurt-EU", "Gelatin"),
        ("I14904 (Gr. 53, EU, killed)", 1288, 1389, "Erfurt-EU", "XAD"),
        ("I14897 (Gr. 33, EU)", 1295, 1394, "Erfurt-EU", "Gelatin"),
        ("I14737 (Gr. 57, ME)", 1296, 1394, "Erfurt-ME", "Gelatin"),
        ("I14850 (Gr. 19, EU, Fam A*)", 1297, 1395, "Erfurt-EU", "XAD"),
        ("I14904 (Gr. 53, EU, killed)", 1297, 1395, "Erfurt-EU", "Gelatin"),
        ("I14851 (Gr. 20, ME)", 1301, 1397, "Erfurt-ME", "Gelatin"),
        ("I14740 (Gr. 59, EU)", 1304, 1398, "Erfurt-EU", "XAD"),
    ]

    ax2.axvspan(1258, 1349.2, color="#EDF2F7", alpha=0.55, zorder=0)
    ax2.axvspan(1354.0, 1420, color="#FFF7ED", alpha=0.65, zorder=0)
    ax2.axvspan(1349.2, 1354.0, color="#FADBD8", alpha=0.60, zorder=0)

    y_pos = np.arange(len(c14_rows))[::-1] + 1.4
    for yp, (lbl, lo, hi, grp, method) in zip(y_pos, c14_rows):
        col = "#2B6CB0" if grp == "Erfurt-EU" else "#D97B29"
        ax2.plot([lo, hi], [yp, yp], color=col, lw=3.2, solid_capstyle="round", zorder=3)
        ax2.scatter([lo, hi], [yp, yp], s=22, color=col, zorder=4)
        if method == "XAD":
            ax2.text(hi + 1.6, yp, "XAD", va="center", ha="left", fontsize=7.0, color="#555555")

    ax2.plot([1330, 1349], [0.25, 0.25], color="#C0392B", lw=3.0, linestyle="--", zorder=3)
    ax2.plot([1354, 1384], [0.25, 0.25], color="#C0392B", lw=3.6, linestyle="-", zorder=3)
    ax2.scatter([1349, 1354], [0.25, 0.25], s=32, color="#C0392B", zorder=4)
    ax2.text(1328, 0.25, "1st comm. (≤1349)", ha="right", va="center", fontsize=7.5, color="#922B21", fontweight="bold")
    ax2.text(1386, 0.25, "2nd comm. (≥1354)", ha="left", va="center", fontsize=7.5, color="#922B21", fontweight="bold")

    for yr, col, ls in [
        (1306.55, "#6B46C1", "-"),
        (1324.5, "#4A5568", "--"),
        (1348.55, "#B91C1C", "--"),
        (1349.22, "#B91C1C", "-"),
        (1354.0, "#B45309", "--"),
    ]:
        ax2.axvline(yr, color=col, linestyle=ls, lw=1.0, alpha=0.82, zorder=2)

    # Clean non-overlapping top milestone labels
    ax2.text(1304.8, 13.55, "1306 French\nexpulsion", ha="right", va="bottom", fontsize=7.6, fontweight="bold", color="#553C9A")
    ax2.text(1323.5, 13.55, "1324/25 Brühl\nmoat timber", ha="center", va="bottom", fontsize=7.4, color="#4A5568")
    ax2.text(1348.0, 13.55, "1348–49\npogroms", ha="right", va="bottom", fontsize=7.5, fontweight="bold", color="#991B1B")
    ax2.text(1356.0, 13.55, "1354+ 2nd community\n(outer-wall hypothesis)", ha="left", va="bottom", fontsize=7.6, fontweight="bold", color="#9A3412")

    yticks = list(y_pos) + [0.25]
    ylabels = [r[0] for r in c14_rows] + ["I14852 (Gr. 41, 60+ F,\nno direct ¹⁴C)"]
    ax2.set_yticks(yticks)
    ax2.set_yticklabels(ylabels, fontsize=8.0)
    ax2.set_xlim(1258, 1420)
    ax2.set_ylim(-0.6, 14.9)
    ax2.set_xlabel("Calibrated date (cal CE, 95.4% IntCal20) and historical milestones")
    ax2.set_title("B. Erfurt ¹⁴C Calibration Plateau & First vs. Second Community Openness", loc="left", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)

    handles2 = [
        plt.Line2D([0], [0], color="#2B6CB0", lw=3.2, label="Erfurt-EU ¹⁴C 95.4% CI"),
        plt.Line2D([0], [0], color="#D97B29", lw=3.2, label="Erfurt-ME ¹⁴C 95.4% CI"),
        plt.Line2D([0], [0], color="#C0392B", lw=3.2, linestyle="-", label="I14852 plausible burial windows"),
    ]
    ax2.legend(handles=handles2, loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=3, frameon=False)

    fig.suptitle(
        "Erfurt Bioarchaeological Audit: Enamel Isotope FTIR Quality Control and Cemetery Chronology",
        fontsize=12.6,
        fontweight="bold",
        y=0.955,
    )
    fig.text(
        0.065,
        0.015,
        "*I14850 (Grave 19) wore jewelry closely paralleling the 1349 Weißenfels treasure; I14904 (Grave 53) died from sharp-force blows to the head. Primary data: Waldman et al. (2022) Data S1–S2.",
        fontsize=7.7,
        color="#444444",
    )

    fig.savefig(FIG_DIR / "fig2_erfurt_isotopes_chronology_and_qc.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig2_erfurt_isotopes_chronology_and_qc.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated polished fig1 and fig2 (PDF + PNG) cleanly.")
