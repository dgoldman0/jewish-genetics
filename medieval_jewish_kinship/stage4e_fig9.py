#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4e Figure 9:
Visualizes (A) genetic-kinship copies single-allele calibration vs diploid GP>=0.99
across all 45 independent size>=3 loci, (B) overlap junction topology separating
hidden single-copy trios from two-homolog phase hubs across 47 imputed overlap
junctions, and (C) the phased two-homolog architecture of the chr4p multi-site hub
(8-41 Mb) and the chr18q quartet/recurrence hub (61-75 Mb).

Outputs:
  - figures/fig9_stage4e_loci_junctions_and_copies.pdf
  - figures/fig9_stage4e_loci_junctions_and_copies.png
"""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def main() -> None:
    loci = pd.read_csv(OUT / "stage4e_loci_copies_audit.tsv", sep="\t")
    junc = pd.read_csv(OUT / "stage4e_junctions_breakpoints_audit.tsv", sep="\t")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
    })

    fig = plt.figure(figsize=(13.5, 9.6), dpi=220)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.0], hspace=0.34, wspace=0.25,
                           left=0.065, right=0.975, top=0.925, bottom=0.065)

    # ------------------------------------------------------------------
    # Panel A: genetic-kinship copies vs ts_obs across 45 size>=3 loci
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    loci["ts_obs_num"] = pd.to_numeric(loci["ts_obs"], errors="coerce")
    loci["ts_diff_num"] = pd.to_numeric(loci["ts_diff_hist"], errors="coerce")

    axA.axvspan(25, 400, color="#f0f2f5", zorder=0)
    axA.text(33, 14.3, "Low 3-way single-allele\njoint coverage (<400 TS)",
             fontsize=7.3, color="#55606e", va="top")
    axA.axhline(0.0, color="#777777", lw=0.9, ls="--", zorder=1)
    axA.axhline(2.0, color="#2a7f62", lw=0.8, ls=":", alpha=0.85, zorder=1)

    m_et = (loci["has_norwich"] == 0) & (loci["n_sites"] >= 2)
    m_ee = (loci["has_norwich"] == 0) & (loci["n_sites"] == 1)
    m_nor = loci["has_norwich"] == 1

    axA.scatter(loci.loc[m_ee, "ts_obs_num"], loci.loc[m_ee, "ts_diff_num"],
                s=46, c="#3b8ea5", edgecolors="#1c4e5c", lw=0.7, alpha=0.9, zorder=3,
                label=f"Intra-Erfurt diploid single-copy (n={int(m_ee.sum())})")
    axA.scatter(loci.loc[m_et, "ts_obs_num"], loci.loc[m_et, "ts_diff_num"],
                s=64, c="#1b4965", edgecolors="#0b2230", lw=0.9, alpha=0.95, zorder=4,
                label=f"Erfurt + Tarrega diploid single-copy (n={int(m_et.sum())})")
    axA.scatter(loci.loc[m_nor, "ts_obs_num"], loci.loc[m_nor, "ts_diff_num"],
                s=56, marker="^", c="#e09f3e", edgecolors="#7c5211", lw=0.75, alpha=0.92, zorder=3,
                label=f"Norwich-linked (ATLAS TV note, n={int(m_nor.sum())})")

    # Curated non-overlapping annotations on Panel A
    ann_A = [
        ("2ecf967f80", "chr10: I13862/I14738/ROQ4\n(16.4 cM, +14.4 / +3.2 TV)", (-14, -14), "right"),
        ("bb3439ca80", "chr22: I13862/I13866/I14847\n(18.8 cM, +7.4)", (-6, 22), "center"),
        ("a4c0bd3b7f", "chr3: Erfurt trio (+8.4)", (-12, 16), "right"),
        ("9d9e659df9", "chr2: Erfurt trio (+6.7)", (-10, 12), "right"),
        ("25ff2f269d", "chr4: I14903/ROQ2/SB676\n(3-site, +5.4 / +1.1 TV)", (10, 0), "left"),
        ("ecbb8693ff", "chr4: I13862/I13868/SB605\n(ME+EU+Norwich, +5.3)", (-12, 8), "right"),
        ("ff59ead937", "chr4: I13870/SB605/SB676 (+3.2)", (10, -10), "left"),
        ("0cae2f571d", "chr13: Norwich trio (+4.6/+5.0 TV)", (10, -4), "left"),
    ]
    for pref, txt, (dx, dy), ha in ann_A:
        sub = loci[loci["locus"].str.startswith(pref)]
        if len(sub):
            r = sub.iloc[0]
            axA.annotate(txt, xy=(r["ts_obs_num"], r["ts_diff_num"]),
                         xytext=(dx, dy), textcoords="offset points",
                         fontsize=6.8, color="#1b2631", ha=ha, va="center",
                         arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    axA.set_xscale("log")
    axA.set_xlim(25, 3800)
    axA.set_ylim(-6.0, 16.0)
    axA.set_xlabel("Jointly observed AADR 2M transition markers (log scale)")
    axA.set_ylabel("genetic-kinship copies TS margin (AB/AC/AD - best alt)")
    axA.set_title("A. Single-Allele Copies Audit vs. Diploid Truth (45 size>=3 Loci)", loc="left")
    axA.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.1)

    # ------------------------------------------------------------------
    # Panel B: Overlap junction topology across 47 imputed overlaps
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    imp_ov = junc[(junc["dip_all3_imp"] == 1) & (junc["geometry"] == "overlap")].copy()
    imp_ov["lr_pct"] = pd.to_numeric(imp_ov["dip_M_LR_rate"], errors="coerce") * 100.0
    imp_ov["ov_ts"] = pd.to_numeric(imp_ov["ov_copies_ts_diff"], errors="coerce")
    imp_ov_plot = imp_ov.dropna(subset=["lr_pct", "ov_ts"]).copy()

    axB.axvline(1.0, color="#888888", lw=0.8, ls=":", zorder=1)
    axB.axvline(3.0, color="#b23a48", lw=0.8, ls=":", zorder=1)
    axB.axhline(0.0, color="#777777", lw=0.9, ls="--", zorder=1)

    vstyles = [
        ("overlap_same_copy", "#2a9d8f", "#145951", "o", "Same copy (hidden single-copy trio)"),
        ("overlap_mixed", "#e76f51", "#8c3b27", "s", "Mixed / partial boundary overlap"),
        ("overlap_opposite_copies", "#c1121f", "#6a040f", "D", "Opposite copies (2-homolog phase hub)"),
    ]
    for vkey, col, ecol, mk, lbl in vstyles:
        sub = imp_ov_plot[imp_ov_plot["diploid_junction_verdict"] == vkey]
        n_tot = int((imp_ov["diploid_junction_verdict"] == vkey).sum())
        axB.scatter(sub["lr_pct"], sub["ov_ts"], s=54, c=col, edgecolors=ecol,
                    marker=mk, lw=0.8, alpha=0.92, zorder=4, label=f"{lbl} (n={n_tot})")

    ann_B = [
        ("aace5f1a2d", "chr4: I14903 (ROQ7 vs ROQ2)\n8.6% opp-hom, TS=-11.1", (-10, 14), "right"),
        ("e818fc8f10", "chr16: I14741 (R51 200CE vs I13863)\n6.2%, TS=-3.8", (8, 14), "left"),
        ("066bc51b5f", "chr3: I14852 (ROQ7 vs I13864)\n4.4%, TS=-7.3", (10, -10), "left"),
        ("87c1d1da8e", "chr18: I14903 (I13865 vs ROQ13)\n3.3%, TS=-5.5", (10, -6), "left"),
        ("d8525ef04d", "chr20: I14737 (I14741 vs VEN015 700CE)\n3.4%, TS=-1.7", (14, 16), "left"),
        ("59cfe7a9b0", "chr17: I14741 (ROQ7 vs I33893 400CE)\n2.0% (local opposite block)", (40, 62), "left"),
        ("f466ef321a", "chr2 rec: I13865 (I14736+I14741)\n0.0%, TS=+2.6", (12, 12), "left"),
        ("83e1a33c57", "chr14: I13863 (ROQ7+I14851, 14.2 cM)\n0.1% opp-hom (hidden trio)", (44, 6), "left"),
    ]
    for pref, txt, (dx, dy), ha in ann_B:
        sub = imp_ov_plot[imp_ov_plot["junction"].str.startswith(pref)]
        if len(sub):
            r = sub.iloc[0]
            axB.annotate(txt, xy=(r["lr_pct"], r["ov_ts"]),
                         xytext=(dx, dy), textcoords="offset points",
                         fontsize=6.6, color="#1b2631", ha=ha, va="center",
                         arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    axB.set_xlim(-0.4, 9.6)
    axB.set_ylim(-12.5, 4.8)
    axB.set_xlabel("Diploid GP>=0.99 left-right partner opposite-homozygote rate in overlap (%)")
    axB.set_ylabel("genetic-kinship copies TS margin inside overlap")
    axB.set_title("B. Overlap Junction Topology (47 Imputed Overlaps; 8/9 Opposite < 0)", loc="left")
    axB.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.1)

    # ------------------------------------------------------------------
    # Panel C (Bottom): Two-Homolog Phased Hubs on chr4p and chr18q
    # ------------------------------------------------------------------
    gsC = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, :], width_ratios=[1.48, 1.0], wspace=0.18)
    axC1 = fig.add_subplot(gsC[0, 0])
    axC2 = fig.add_subplot(gsC[0, 1])

    # Panel C1: chr4p (8 - 41 Mb) — paired adjacent homolog tracks (zero crossing!)
    bars_chr4 = [
        # (y, x0, x1, color, label, sublabel, side)
        (4.35, 8.38, 14.90, "#4361ee", "Homolog A1 (4-person, 2-site): I14741 + I14903 + I13865 + ROQ7",
         "0/521 4-way (8.4-12.0 Mb); 0/1,372 trio", "right"),
        (3.15, 11.29, 17.22, "#2a9d8f", "Homolog B1 (4-person, 3-site): I14903 + I13861 + ROQ2 + SB676",
         "1/914 imputed; SB676 copies TS=+5.42, TV=+1.15", "right"),
        (1.85, 14.93, 24.75, "#7209b7", "Homolog A2 (I14851 + ROQ7 arm)",
         "Opposite homolog from ROQ1/ROQ4 in I14851", "right"),
        (0.65, 19.84, 29.42, "#1d8a4e", "Homolog B2 (5-person, 2-site):\nI14851 + ROQ1 + ROQ4 (+I13861/65)",
         "13.61 cM core (0/985); 5-way 0/180 (24.7-27.6 Mb)", "left"),
        (-0.45, 27.50, 36.08, "#e09f3e", "ME+EU+Norwich: I13862 + I13868 (EU) + SB605",
         "TS=+5.34, TV=+0.65; I13862-I13868 0/1,647", "left"),
        (-1.45, 31.11, 40.26, "#d97706", "Erfurt+Norwich: I13870 + SB605 + SB676",
         "10.25 cM; copies TS=+3.24, TV=+2.03", "left"),
    ]
    for y, x0, x1, col, lbl, subl, side in bars_chr4:
        axC1.barh(y, x1 - x0, left=x0, height=0.46, color=col, alpha=0.86, edgecolor="#1c2541", lw=0.7)
        if side == "right":
            tx, ha = x1 + 0.55, "left"
        else:
            tx, ha = x0 - 0.55, "right"
        if "\n" in lbl:
            axC1.text(tx, y + 0.14, lbl, fontsize=6.6, fontweight="bold", color="#111827", ha=ha, va="center")
            axC1.text(tx, y - 0.25, subl, fontsize=6.1, color="#4b5563", ha=ha, va="center")
        else:
            axC1.text(tx, y + 0.08, lbl, fontsize=6.8, fontweight="bold", color="#111827", ha=ha, va="center")
            axC1.text(tx, y - 0.18, subl, fontsize=6.2, color="#4b5563", ha=ha, va="center")

    # Clean non-crossing opposite-homolog phase arrows between adjacent A/B pairs
    axC1.annotate("", xy=(13.1, 3.41), xytext=(13.1, 4.09),
                  arrowprops=dict(arrowstyle="<->", color="#c1121f", lw=1.5))
    axC1.text(12.65, 3.75, "I14903 opp. 8.6%", fontsize=6.4, fontweight="bold",
              color="#9b2226", ha="right", va="center")
    axC1.annotate("", xy=(22.3, 0.91), xytext=(22.3, 1.59),
                  arrowprops=dict(arrowstyle="<->", color="#c1121f", lw=1.5))
    axC1.text(22.75, 1.25, "I14851 opp. 3.6-3.8%", fontsize=6.4, fontweight="bold",
              color="#9b2226", ha="left", va="center")

    axC1.set_xlim(6.5, 42.0)
    axC1.set_ylim(-2.05, 5.0)
    axC1.set_yticks([])
    axC1.set_xlabel("Chromosome 4p physical position (GRCh37 Mb)")
    axC1.set_title("C1. Phased Two-Homolog Architecture Across chr4p (8-41 Mb)", loc="left")

    # Panel C2: chr18q (61 - 75.5 Mb)
    bars_chr18 = [
        (3.4, 62.60, 68.80, "#e09f3e", "Norwich + Erfurt-ME trio:\nSB696 + I14739 + I14903 (8.7 cM)",
         "I14739-I14903 0/773; recurrent switch ->"),
        (2.1, 66.29, 72.54, "#3b8ea5", "Erfurt-ME extended trio:\nI13865 + I14739 + I14903 (12.7 cM)",
         "0/674 opp-hom, 36.4% cyclic-forbidden"),
        (0.95, 69.97, 72.20, "#1b4965", "5-person ME + EU core:\nI13861/65/14739/14903 + I14897 (EU)",
         "0/172 5-way, 43.0% cyclic-forbidden"),
        (-0.35, 69.97, 74.06, "#c1121f", "Homolog B (I14903 + Tarrega):\nI14903 + ROQ13 + I13864",
         "ROQ13-I13864 6/685 (0.9%); opp. to quartet"),
    ]
    axC2.axvspan(66.29, 69.97, color="#fff3cd", alpha=0.55, zorder=0)
    axC2.text(68.13, 4.35, "Recurrent SB696 -> Erfurt\nswitch (I14739 & I14903)",
              fontsize=6.5, color="#856404", ha="center", va="center", fontweight="bold")
    for y, x0, x1, col, lbl, subl in bars_chr18:
        axC2.barh(y, x1 - x0, left=x0, height=0.52, color=col, alpha=0.86, edgecolor="#1c2541", lw=0.7)
        if x0 < 66.5:
            axC2.text(x0, y + 0.34, lbl.replace("\n", " "), fontsize=6.6, fontweight="bold", color="#111827", ha="left", va="bottom")
            axC2.text(x0, y - 0.34, subl, fontsize=6.1, color="#4b5563", ha="left", va="top")
        else:
            axC2.text(x0 - 0.35, y + 0.12, lbl, fontsize=6.5, fontweight="bold", color="#111827", ha="right", va="center")
            axC2.text(x0 - 0.35, y - 0.34, subl, fontsize=6.0, color="#4b5563", ha="right", va="center")

    axC2.annotate("", xy=(71.3, -0.06), xytext=(71.3, 0.66),
                  arrowprops=dict(arrowstyle="<->", color="#c1121f", lw=1.4))
    axC2.text(71.65, 0.30, "I14903 opp.\n3.3% (32/959)", fontsize=6.4, fontweight="bold",
              color="#9b2226", ha="left", va="center")

    axC2.set_xlim(61.5, 75.2)
    axC2.set_ylim(-1.15, 4.85)
    axC2.set_yticks([])
    axC2.set_xlabel("Chromosome 18q physical position (GRCh37 Mb)")
    axC2.set_title("C2. chr18q Quartet + Recurrent Norwich Switch (61-75 Mb)", loc="left")

    fig.suptitle(
        "Stage 4e: Automated Locus, Partner-Switch, and Multi-Copy Haplotype Audit (54 Ancient Genomes, 946 Clean IBD Intervals)",
        fontsize=11.0, fontweight="bold", y=0.972, color="#111827"
    )

    fig.savefig(FIG / "fig9_stage4e_loci_junctions_and_copies.pdf")
    fig.savefig(FIG / "fig9_stage4e_loci_junctions_and_copies.png", dpi=220)
    plt.close(fig)
    print("Saved Figure 9 PDF and PNG cleanly.")


if __name__ == "__main__":
    main()
