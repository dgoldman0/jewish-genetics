#!/usr/bin/env python3
"""Generate publication-grade vector (PDF) and raster (PNG) figures for 03_diploid_imputation_ancibd."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.3,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
})

# Unified palette matching Studies 1 and 2
COL_ROQ7 = "#c53030"
COL_I14852 = "#805ad5"
COL_TAR = "#2b6cb0"
COL_ME = "#2f855a"
COL_EU = "#718096"
COL_NOR = "#b7791f"
COL_UHMM = "#4c51bf"
COL_ANC = "#e53e3e"
COL_BG = "#e2e8f0"

CHR_LEN_CM = {
    1: 286.27, 2: 268.84, 3: 223.26, 4: 214.54, 5: 204.09, 6: 192.04,
    7: 187.22, 8: 168.00, 9: 166.36, 10: 181.14, 11: 158.22, 12: 174.68,
    13: 125.71, 14: 120.20, 15: 141.86, 16: 134.04, 17: 128.49, 18: 117.71,
    19: 107.73, 20: 108.27, 21: 62.79, 22: 74.11, 23: 181.00,
}


def make_fig1():
    """
    Fig 1: Two-panel diploid IBD karyogram & imputation-free raw AADR 2M p0 verification.
      A. 22-autosome + chrX karyogram of ROQ7 x I14852.AG.TW comparing phasing-switch-immune
         diploid GP-Cotterman HMM tracts (28 tracts, 1,183.0 cM) against official phased ancIBD v0.8
         (40 fragmented tracts, 784.6 cM).
      B. Imputation-free raw AADR 2M p0 verification across 3 disjoint genomic partitions
         confirming 100% IBD1 in the ~400 cM missed by ancIBD and 0% hidden IBD1 outside.
    """
    df_uhmm = pd.read_csv(OUT / "roq7_i14852_verified_tracts.tsv", sep="\t")
    df_anc = pd.read_csv(OUT / "ancibd_segments.tsv", sep="\t")
    m_r7 = (
        ((df_anc["iid1"] == "ROQ7") & (df_anc["iid2"] == "I14852.AG.TW"))
        | ((df_anc["iid2"] == "ROQ7") & (df_anc["iid1"] == "I14852.AG.TW"))
    ) & (df_anc["ibd_type"] == "IBD1") & (df_anc["length_cm"] >= 8.0)
    df_anc_r7 = df_anc[m_r7].copy()

    df_ver = pd.read_csv(OUT / "roq7_i14852_uhmm_raw_p0_verify.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 7.6), gridspec_kw={"width_ratios": [1.32, 1.0]}
    )

    # --- Panel A: Chromosome-by-chromosome karyogram ---
    chroms = list(range(1, 23)) + [23]
    y_map = {c: len(chroms) - 1 - i for i, c in enumerate(chroms)}
    bar_h = 0.62

    for c in chroms:
        y = y_map[c]
        L = CHR_LEN_CM[c]
        # Chromosome background bar
        ax1.barh(y, L, height=bar_h, left=0.0, color=COL_BG, edgecolor="#cbd5e0", linewidth=0.7, zorder=1)
        if c == 23:
            ax1.text(L + 4.0, y, "0.0 cM (male ROQ7: paternal-line)", va="center", ha="left",
                     fontsize=7.6, color="#4a5568", style="italic")
            continue

        # uHMM verified IBD1 tracts (full bar height)
        sub_u = df_uhmm[df_uhmm["ch"] == c]
        for _, r in sub_u.iterrows():
            s = max(0.0, float(r["start_cm"]))
            w = max(0.5, float(r["end_cm"]) - s)
            ax1.barh(y, w, height=bar_h, left=s, color=COL_UHMM, alpha=0.82, edgecolor="#312e81", linewidth=0.5, zorder=2)

        # Official phased ancIBD >= 8 cM overlay (slim inner crimson stripe so both layers read clearly!)
        sub_a = df_anc_r7[df_anc_r7["ch"] == c]
        for _, r in sub_a.iterrows():
            s = max(0.0, float(r["start_cm"]))
            w = max(0.5, float(r["end_cm"]) - s)
            ax1.barh(y, w, height=bar_h * 0.42, left=s, color=COL_ANC, alpha=0.95, edgecolor="white", linewidth=0.35, zorder=3)

        # Annotate notable tracts (4 >100 cM super-tracts, whole chr21, ancIBD-missed chr12/chr22)
        tot_u = float(sub_u["length_cm"].sum())
        if c in (1, 3, 10, 16):
            mx_u = float(sub_u["length_cm"].max())
            ax1.text(L + 4.0, y, f"{mx_u:.0f} cM tract", va="center", ha="left", fontsize=7.5, fontweight="bold", color=COL_UHMM)
        elif c == 21:
            ax1.text(L + 4.0, y, "63.6 cM (whole chr21)", va="center", ha="left", fontsize=7.5, fontweight="bold", color=COL_UHMM)
        elif c == 22:
            ax1.text(L + 4.0, y, "29.1 cM (0/3,008 IBS0; missed by ancIBD)", va="center", ha="left", fontsize=7.4, color="#9b2c2c")
        elif c == 12:
            ax1.text(L + 4.0, y, "21 + 29 cM (2nd missed by ancIBD)", va="center", ha="left", fontsize=7.4, color="#9b2c2c")

    ax1.set_yticks([y_map[c] for c in chroms])
    ax1.set_yticklabels([f"chr{c}" if c <= 22 else "chrX" for c in chroms], fontsize=8.1)
    ax1.set_xlim(0, 355)
    ax1.set_ylim(-0.8, len(chroms) - 0.1)
    ax1.set_xlabel("Genetic Position (cM, 1000 Genomes Phase 3 GRCh37)")
    ax1.set_title("A. Diploid Autosomal & chrX IBD1 Karyogram (ROQ7 × I14852.AG.TW)", pad=44)
    ax1.grid(axis="x", alpha=0.22, zorder=0)

    # Legend cleanly placed above Panel A below title
    leg_h = [
        mpatches.Patch(fc=COL_UHMM, alpha=0.85, ec="#312e81", label="Unphased GP-Cotterman HMM: 28 tracts, 1,183.0 cM (4 >100 cM)"),
        mpatches.Patch(fc=COL_ANC, alpha=0.95, ec="white", label="Official phased ancIBD v0.8: 40 frags, 784.6 cM (598 switch errors)"),
    ]
    ax1.legend(handles=leg_h, loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=1, frameon=True, framealpha=0.95, fontsize=7.8)

    # Compact stats box in clean empty space right of chr13–chr19
    stats_txt = (
        "ROQ7 × I14852.AG.TW Summary\n"
        "• Verified IBD1 ≥8 cM: 1,183.0 cM (28 tracts)\n"
        "• Replicate I14852.AG: 1,232.1 cM (30 tracts)\n"
        "• Max tract: 125.7 cM (chr10); 9 tracts ≥50 cM\n"
        "• IBD2 ≥8 cM: 0.0 cM  |  chrX IBD: 0.0 cM\n"
        "• Mendelian consistency (1,145 cM): 99.944%\n"
        "• Matched unrel. uHMM bg: 17.8 cM (n=90)"
    )
    ax1.text(
        198.0, y_map[16] - 0.4, stats_txt,
        fontsize=7.3, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.42", fc="#f7fafc", ec="#a0aec0", lw=0.8, alpha=0.97),
        zorder=5,
    )

    # --- Panel B: Imputation-FREE raw AADR 2M p0 verification ---
    part_order = [
        ("A_in_BOTH_ancIBD_and_uHMM", "Inside BOTH\nancIBD & uHMM\n(53,396 raw SNPs)"),
        ("B_in_uHMM_ONLY_missed_by_ancIBD", "uHMM ONLY\n(missed by ancIBD)\n(29,211 raw SNPs)"),
        ("D_OUTSIDE_BOTH_ancIBD_and_uHMM", "Outside BOTH\n(remaining 66%)\n(163,915 raw SNPs)"),
    ]
    x = np.arange(len(part_order))
    w = 0.24

    pair_styles = [
        ("ROQ7xI14852.TW", "ROQ7 × I14852.AG.TW (all SNPs)", COL_ROQ7, "p0_all", -w),
        ("ROQ7xI14852.TW", "ROQ7 × I14852.AG.TW (TV only)", "#9b2c2c", "p0_tv", 0.0),
        ("ROQ7xI14736(unrel)", "Unrelated ROQ7 × I14736 (all)", COL_EU, "p0_all", +w),
    ]

    for idx_s, (pkey, plbl, pcol, col_val, dx) in enumerate(pair_styles):
        vals = []
        errs = []
        for pname, _ in part_order:
            row = df_ver[(df_ver["partition"] == pname) & (df_ver["pair"] == pkey)].iloc[0]
            p = float(row[col_val])
            n_col = "n_all" if col_val == "p0_all" else "n_tv"
            n = int(row[n_col])
            se = np.sqrt(p * (1.0 - p) / max(1, n))
            vals.append(p)
            errs.append(1.96 * se)
        hatch = "///" if col_val == "p0_tv" else None
        bars = ax2.bar(
            x + dx, vals, width=w * 0.92, yerr=errs, capsize=2.8,
            color=pcol, alpha=0.88 if col_val == "p0_all" else 0.72,
            edgecolor="white" if hatch is None else "#4a0e0e",
            hatch=hatch, linewidth=0.6, label=plbl, zorder=3,
        )
        for bx, v, e in zip(x + dx, vals, errs):
            ax2.text(bx, v + e + 0.0014, f"{v:.3f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold" if pkey == "ROQ7xI14852.TW" else "normal", color="#1a202c")

    # Add standalone I14852.AG replicate markers (diamonds!) on top for independent validation
    ag_all, ag_tv = [], []
    for pname, _ in part_order:
        row = df_ver[(df_ver["partition"] == pname) & (df_ver["pair"] == "ROQ7xI14852.AG")].iloc[0]
        ag_all.append(float(row["p0_all"]))
        ag_tv.append(float(row["p0_tv"]))
    ax2.scatter(x - w, ag_all, marker="D", s=34, color=COL_I14852, edgecolor="white", lw=0.7, zorder=6, label="Replicate ROQ7 × I14852.AG (all)")
    ax2.scatter(x, ag_tv, marker="D", s=34, color="#553c9a", edgecolor="white", lw=0.7, zorder=6, label="Replicate ROQ7 × I14852.AG (TV)")

    # Reference horizontal lines with cleanly placed labels (zero bar overlap)
    ax2.axhline(0.1274, color=COL_UHMM, ls="--", lw=1.0, alpha=0.75, zorder=2)
    ax2.annotate(
        "100% IBD1 line\n(3/4 × p0_IBD0 = 0.127)",
        xy=(0.82, 0.1274), xytext=(0.76, 0.1430), ha="center", va="bottom",
        fontsize=7.1, color=COL_UHMM, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_UHMM, lw=0.8),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=COL_UHMM, lw=0.6, alpha=0.95),
        zorder=7,
    )
    ax2.axhline(0.1652, color="#4a5568", ls=":", lw=1.1, alpha=0.8, zorder=2)
    ax2.annotate(
        "Unrelated Tàrrega × Erfurt-ME baseline (0.165)",
        xy=(0.74, 0.1652), xytext=(0.74, 0.1755), ha="center", va="bottom",
        fontsize=7.2, color="#4a5568",
        arrowprops=dict(arrowstyle="->", color="#4a5568", lw=0.7),
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#cbd5e0", lw=0.6, alpha=0.95),
        zorder=7,
    )

    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, lbl in part_order], fontsize=8.0)
    ax2.set_xlim(-0.48, 2.48)
    ax2.set_ylim(0.095, 0.198)
    ax2.set_ylabel("Imputation-Free Raw AADR 2M Mismatch Rate (p0)")
    ax2.set_title("B. Raw Un-Imputed DNA Verification of Tract Partitions", pad=16)
    ax2.legend(loc="upper left", fontsize=7.3, frameon=True, framealpha=0.95)
    ax2.grid(axis="y", alpha=0.22, zorder=0)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG / "fig1_diploid_ibd_karyogram_and_audit.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_diploid_ibd_karyogram_and_audit.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    """
    Fig 2: Multi-method k1 convergence + Sex-specific Bayesian pedigree posterior (30,000 sims/class).
    """
    df_post = pd.read_csv(OUT / "roq7_i14852_pedigree_posterior.tsv", sep="\t")
    df_kin = pd.read_csv(OUT / "kin_official_results.tsv", sep="\t")
    df_read = pd.read_csv(OUT / "readv2_results.tsv", sep="\t")
    df_uhmm = pd.read_csv(OUT / "uhmm_pair_summary.tsv", sep="\t")
    df_anc = pd.read_csv(OUT / "ancibd_pair_summary.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 6.2), gridspec_kw={"width_ratios": [1.0, 1.24]}
    )

    # --- Panel A: Five-Method Convergence on ROQ7 x I14852 Total Shared IBD1 (k1) ---
    # Extract exact k1 values directly from synced TSV outputs
    kin_all_c = float(df_kin[(df_kin["Pair"] == "I14852.AG.TW_._ROQ7") & (df_kin["mode"] == "all_snps_cross_p0")].iloc[0]["k1"])
    kin_tv_c = float(df_kin[(df_kin["Pair"] == "I14852.AG.TW_._ROQ7") & (df_kin["mode"] == "tv_only_cross_p0")].iloc[0]["k1"])
    kin_all_p = float(df_kin[(df_kin["Pair"] == "I14852.AG.TW_._ROQ7") & (df_kin["mode"] == "all_snps")].iloc[0]["k1"])

    read_tw = float(df_read[(df_read["PairIndividuals"] == "I14852.AG.TW,ROQ7") & (df_read["mode"] == "all_snps_cross_p0")].iloc[0]["KinshipCoefficient"]) * 4.0
    read_ag = float(df_read[(df_read["PairIndividuals"] == "I14852.AG,ROQ7") & (df_read["mode"] == "all_snps_cross_p0")].iloc[0]["KinshipCoefficient"]) * 4.0

    uh_tw = float(df_uhmm[df_uhmm["pair_label"] == "FOCUS_ROQ7_x_I14852TW"].iloc[0]["ibd1_ge8_cm"]) / 3545.6
    uh_ag = float(df_uhmm[df_uhmm["pair_label"] == "FOCUS_ROQ7_x_I14852AG"].iloc[0]["ibd1_ge8_cm"]) / 3545.6
    # Matched-coverage mean_IBS0 linear interpolation
    ibs0_f = float(df_uhmm[df_uhmm["pair_label"] == "FOCUS_ROQ7_x_I14852TW"].iloc[0]["mean_ibs0"])
    ibs0_1 = float(df_uhmm[df_uhmm["pair_label"] == "CTRL_1ST_LOWCOV"].iloc[0]["mean_ibs0"])
    ibs0_0 = float(df_uhmm[df_uhmm["pair_label"].str.startswith("CTRL_UNREL_ROQ7")]["mean_ibs0"].mean())
    k1_ibs0 = (ibs0_0 - ibs0_f) / (ibs0_0 - ibs0_1)

    # Raw AADR 2M p0 interpolation from synced partition tables
    df_p0 = pd.read_csv(OUT / "roq7_i14852_raw_p0_partition.tsv", sep="\t")
    df_v = pd.read_csv(OUT / "roq7_i14852_uhmm_raw_p0_verify.tsv", sep="\t")
    p0_gw_a = float(df_p0[(df_p0["partition"] == "1_genome_wide") & (df_p0["pair"] == "ROQ7_x_I14852.AG.TW")].iloc[0]["p0_all"])
    p0_gw_t = float(df_p0[(df_p0["partition"] == "1_genome_wide") & (df_p0["pair"] == "ROQ7_x_I14852.AG.TW")].iloc[0]["p0_tv"])
    p0_out_a = float(df_v[(df_v["partition"] == "D_OUTSIDE_BOTH_ancIBD_and_uHMM") & (df_v["pair"] == "ROQ7xI14852.TW")].iloc[0]["p0_all"])
    p0_out_t = float(df_v[(df_v["partition"] == "D_OUTSIDE_BOTH_ancIBD_and_uHMM") & (df_v["pair"] == "ROQ7xI14852.TW")].iloc[0]["p0_tv"])
    p0_in_a = float(df_v[(df_v["partition"] == "A_in_BOTH_ancIBD_and_uHMM") & (df_v["pair"] == "ROQ7xI14852.TW")].iloc[0]["p0_all"])
    p0_in_t = float(df_v[(df_v["partition"] == "B_in_uHMM_ONLY_missed_by_ancIBD") & (df_v["pair"] == "ROQ7xI14852.TW")].iloc[0]["p0_tv"])
    k1_raw_a = (p0_out_a - p0_gw_a) / (p0_out_a - p0_in_a)
    k1_raw_t = (p0_out_t - p0_gw_t) / (p0_out_t - 0.5 * (p0_in_t + float(df_v[(df_v["partition"] == "A_in_BOTH_ancIBD_and_uHMM") & (df_v["pair"] == "ROQ7xI14852.TW")].iloc[0]["p0_tv"])))

    anc_tw = float(df_anc[(df_anc["iid1"] == "I14852.AG.TW") & (df_anc["iid2"] == "ROQ7")].iloc[0]["sum_ibd1_ge8"]) / 3545.6

    methods = [
        ("Raw-BAM KIN (cross-site p0, TV)", kin_tv_c, COL_ME, "2nd deg (LLR 0.05)"),
        ("Raw-BAM KIN (cross-site p0, all)", kin_all_c, COL_ME, "2nd deg (LLR 0.33)"),
        ("Raw-BAM KIN (pooled p0, all)", kin_all_p, "#68d391", "3rd deg (LLR 2.58)"),
        ("Raw-BAM READv2 (cross-site, AG)", read_ag, COL_TAR, "2nd deg (P0=0.902)"),
        ("Raw-BAM READv2 (cross-site, TW)", read_tw, COL_TAR, "3rd/2nd (P0=0.910)"),
        ("Matched GP≥0.99 mean IBS0", k1_ibs0, COL_I14852, f"{k1_ibs0*3545.6:.0f} cM"),
        ("Unphased GP-Cotterman (AG)", uh_ag, COL_UHMM, "1,232 cM (30 tracts)"),
        ("Unphased GP-Cotterman (TW)", uh_tw, COL_UHMM, "1,183 cM (28 tracts)"),
        ("Raw AADR 2M p0 (all / TV)", k1_raw_a, COL_ROQ7, f"{k1_raw_a*3545.6:.0f} / {k1_raw_t*3545.6:.0f} cM"),
        ("Phased ancIBD v0.8 (unadjusted*)", anc_tw, "#a0aec0", "785 cM (598 switches)"),
    ]

    # Reference bands: 3rd degree (0.25 ± 0.053) and 2nd degree (0.50 ± 0.063)
    ax1.axvspan(0.25 - 0.053, 0.25 + 0.053, color=COL_TAR, alpha=0.11, zorder=0)
    ax1.axvline(0.25, color=COL_TAR, ls="--", lw=1.2, zorder=1)
    ax1.text(0.25, len(methods) - 0.15, "3rd deg\n(k1=0.25)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=COL_TAR)

    ax1.axvspan(0.50 - 0.063, 0.50 + 0.063, color=COL_ROQ7, alpha=0.10, zorder=0)
    ax1.axvline(0.50, color=COL_ROQ7, ls="--", lw=1.2, zorder=1)
    ax1.text(0.50, len(methods) - 0.15, "2nd deg\n(k1=0.50)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=COL_ROQ7)

    # Highlight convergent consensus band (0.33-0.38)
    ax1.axvspan(0.334, 0.375, color="#fefcbf", alpha=0.7, zorder=0)

    yp = np.arange(len(methods))[::-1]
    for y, (mlbl, val, col, note) in zip(yp, methods):
        mk = "x" if "ancIBD" in mlbl else "o"
        ax1.scatter(val, y, s=56, color=col, marker=mk, zorder=4, edgecolor="white" if mk == "o" else None, lw=0.8)
        ax1.hlines(y, 0.0, val, color=col, lw=1.6, alpha=0.45, zorder=2)
        ax1.text(val + 0.014, y, f"{val:.3f}  [{note}]", va="center", ha="left", fontsize=7.3, color="#1a202c",
                 fontweight="bold" if "Unphased GP-Cotterman (TW)" in mlbl or "Raw AADR" in mlbl else "normal")

    ax1.set_yticks(yp)
    ax1.set_yticklabels([m[0] for m in methods], fontsize=7.9)
    ax1.set_xlim(0.10, 0.72)
    ax1.set_ylim(-0.7, len(methods) + 0.45)
    ax1.set_xlabel("Estimated Genome Fraction Shared IBD1 (k1)")
    ax1.set_title("A. Multi-Method Convergence on ROQ7 × I14852 (k1 ≈ 0.34–0.38)", pad=18)
    ax1.grid(axis="x", alpha=0.2)

    # --- Panel B: Sex-Specific Recombination Bayesian Pedigree Posterior ---
    label_map = {
        "2nd_Paternal_Grandmother_Grandson": "2nd: Paternal Grandmother–Grandson (1M)",
        "2nd_Paternal_HalfSibs_SameFather": "2nd: Paternal Half-Siblings (2M)",
        "2nd_Paternal_Aunt_Nephew": "2nd: Paternal Full-Aunt–Nephew",
        "3rd_Paternal_GreatGrandmother_PatPat": "3rd: Pat. Great-Grandmother (M+M)",
        "3rd_Paternal_GreatGrandmother_MatPat": "3rd: Pat. Great-Grandmother (F+M)",
        "3rd_Paternal_GreatAunt_GreatNephew": "3rd: Paternal Great-Aunt–Great-Nephew",
        "3rd_Paternal_HalfAunt_HalfNephew": "3rd: Paternal Half-Aunt–Half-Nephew",
        "3rd_Paternal_FirstCousins": "3rd: Paternal First Cousins",
        "4th_Degree_Paternal": "4th: Paternal 4th-Degree Relative",
    }
    order_cls = list(label_map.keys())
    df_p_ord = df_post.set_index("pedigree_class").loc[order_cls].reset_index()

    y2 = np.arange(len(df_p_ord))[::-1]
    obs_cm = 1183.0
    ax2.axvline(obs_cm, color=COL_UHMM, ls="-", lw=2.0, zorder=5)
    ax2.text(obs_cm + 18, len(df_p_ord) - 0.15, "Observed verified\n1,183.0 cM", ha="left", va="bottom",
             fontsize=7.8, fontweight="bold", color=COL_UHMM)

    for y, (_, r) in zip(y2, df_p_ord.iterrows()):
        cls = r["pedigree_class"]
        mu, sd = float(r["sum8_mean"]), float(r["sum8_sd"])
        p4d = float(r["post_4d_full"])
        p1d = float(r["post_1d_sum"])
        col = COL_ROQ7 if cls.startswith("2nd_") else (COL_TAR if cls.startswith("3rd_") else COL_EU)

        # ±1.96 SD light bar + ±1 SD thick bar + mean dot
        ax2.hlines(y, max(0, mu - 1.96 * sd), mu + 1.96 * sd, color=col, lw=2.0, alpha=0.30, zorder=2)
        ax2.hlines(y, max(0, mu - sd), mu + sd, color=col, lw=5.2, alpha=0.68, zorder=3)
        ax2.scatter(mu, y, s=42, color=col, edgecolor="white", lw=0.8, zorder=4)

        # Right-side posterior readout
        ax2.text(2360, y, f"P(4D)={p4d*100:4.1f}%  |  P(1D)={p1d*100:4.1f}%", va="center", ha="left",
                 fontsize=7.5, fontweight="bold" if p4d >= 0.15 else "normal", color=col)

    ax2.axhline(5.5, color="#cbd5e0", ls=":", lw=0.9)
    ax2.axhline(0.5, color="#cbd5e0", ls=":", lw=0.9)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([label_map[c] for c in order_cls], fontsize=7.9)
    ax2.set_xlim(0, 3260)
    ax2.set_ylim(-0.7, len(df_p_ord) + 0.55)
    ax2.set_xlabel("Simulated Total Autosomal IBD1 ≥ 8 cM (cM; mean ± 1 SD & ± 1.96 SD)")
    ax2.set_title("B. Sex-Specific Recombination Pedigree Posterior (30,000 sims/class)", pad=18)
    ax2.grid(axis="x", alpha=0.2)

    # Aggregate posterior summary box cleanly placed in wide open top-left quadrant (left of 2nd-deg bars!)
    agg_txt = (
        "Aggregate Posterior\n(equal degree prior)\n"
        "• 3rd-Deg: 89.6–96.2%\n"
        "• 2nd-Deg:  3.8–10.5%\n"
        "• 4th-Deg:  0.0%"
    )
    ax2.text(
        55, 7.1, agg_txt, fontsize=7.4, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.4", fc="#f7fafc", ec=COL_TAR, lw=0.85, alpha=0.97),
        zorder=6,
    )

    fig.tight_layout(w_pad=2.4)
    fig.savefig(FIG / "fig2_pedigree_posterior_and_cross_method.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_pedigree_posterior_and_cross_method.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    """
    Fig 3: Decisive H1 vs H2b Parental-Side Deconvolution of ROQ7 (Unbiased Mendelian-Anchored).
      A. Forest plot of unbiased anchored ROQ7_H_pat vs ROQ7_H_mat (inside 1,145 cM IBD1) +
         clean ROQ7_outIBD1 & I14852_outIBD1 across Modern Behar 2013 & Ancient LOO f4 axes.
      B. Exact-mask 272-Ashkenazi IBD sharing on single-haplotype ROQ7_H_pat vs ROQ7_H_mat
         calibrated against symmetric parent-offspring control I13869 (Erfurt-EU) + clean outIBD1.
    """
    df_beh = pd.read_csv(OUT / "roq7_parental_behar_f4.tsv", sep="\t")
    df_anc = pd.read_csv(OUT / "roq7_parental_f4.tsv", sep="\t")
    df_aj = pd.read_csv(OUT / "roq7_parental_aj272_ibd.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 6.6), gridspec_kw={"width_ratios": [1.18, 1.0]}
    )

    # --- Panel A: Parental-side f4 forest plot across 4 key axes ---
    axes_spec = [
        (df_beh, "MaghrebiJew_over_AshkE", "Behar 2013: Maghrebi Jew vs Ashk. East\n(negative = Ashkenazi-shifted)"),
        (df_beh, "MoroccoJew_over_AshkE", "Behar 2013: Moroccan Jew vs Ashk. East\n(negative = Ashkenazi-shifted)"),
        (df_anc, "LOO_ErfurtME_over_ErfurtEU", "Ancient LOO: Erfurt-ME vs Erfurt-EU\n(positive = Erfurt-ME-shifted)"),
        (df_anc, "LOO_Tarrega_over_ErfurtME", "Ancient LOO: Tàrrega vs Erfurt-ME\n(negative = Erfurt-ME-shifted)"),
    ]
    haps_spec = [
        ("ROQ7_H_pat_anchored", "ROQ7 Paternal hap (I14852-shared)", COL_I14852, "o", +0.27),
        ("ROQ7_H_mat_anchored", "ROQ7 Maternal hap (unshared)", COL_ROQ7, "s", +0.09),
        ("ROQ7_diploid_outIBD1", "ROQ7 Diploid outside all IBD1", "#dd6b20", "^", -0.09),
        ("I14852_diploid_outIBD1", "I14852 Diploid outside all IBD1", COL_ME, "D", -0.27),
    ]

    ax1.axvline(0.0, color="#4a5568", ls="--", lw=1.0, zorder=1)
    y_centers = np.arange(len(axes_spec))[::-1] * 1.15

    for yc, (df_src, tkey, tlbl) in zip(y_centers, axes_spec):
        ax1.axhspan(yc - 0.45, yc + 0.45, color="#f7fafc", zorder=0)
        for hkey, hlbl, hcol, hmk, dy in haps_spec:
            row = df_src[(df_src["test"] == tkey) & (df_src["haplotype"] == hkey)].iloc[0]
            est, se, z = float(row["all_f4"]), float(row["all_se"]), float(row["all_z"])
            y = yc + dy
            lbl = hlbl if yc == y_centers[0] else None
            ax1.errorbar(
                est, y, xerr=1.96 * se, fmt=hmk, color=hcol, markersize=6.0,
                elinewidth=1.4, capsize=2.8, label=lbl, zorder=4,
            )
            # Clean right-aligned Z label
            x_txt = est + 1.96 * se + 0.00010 if est >= 0 else est - 1.96 * se - 0.00010
            ha_txt = "left" if est >= 0 else "right"
            ax1.text(x_txt, y, f"Z={z:+.2f}", va="center", ha=ha_txt, fontsize=7.1, color=hcol, fontweight="bold" if abs(z) >= 2.0 else "normal")

    ax1.set_yticks(y_centers)
    ax1.set_yticklabels([x[2] for x in axes_spec], fontsize=8.0)
    ax1.set_xlim(-0.0038, 0.00255)
    ax1.set_ylim(-0.65, y_centers[0] + 0.65)
    ax1.set_xlabel("f4 Estimate (± 1.96 Block-Jackknife SE)")
    ax1.set_title("A. Parental-Side f4 Ancestry: Both ROQ7 Haplotypes Match Ashkenazi/Erfurt-ME", pad=42)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, frameon=True, framealpha=0.96, fontsize=7.5)
    ax1.grid(axis="x", alpha=0.2)

    # Direct contrast callout box cleanly placed in open left quadrant beside Erfurt-ME axis
    c_mag = df_beh[(df_beh["test"] == "Contrast_AshkE_vs_Maghrebi_Hpat_minus_Hmat") & (df_beh["haplotype"] == "ROQ7_H_pat_vs_H_mat")].iloc[0]
    c_sep = df_beh[(df_beh["test"] == "Contrast_AshkE_vs_Sephardic_Hpat_minus_Hmat") & (df_beh["haplotype"] == "ROQ7_H_pat_vs_H_mat")].iloc[0]
    c_me = df_anc[(df_anc["test"] == "Direct_ErfurtME_pull_Hpat_over_Hmat") & (df_anc["haplotype"] == "ROQ7_H_pat_vs_H_mat")].iloc[0]
    box_txt = (
        "Direct H_pat vs H_mat Asymmetry Tests\n"
        f"• AshkE vs Maghrebi: Z = {float(c_mag['all_z']):+.2f} (TV {float(c_mag['tv_z']):+.2f})\n"
        f"• AshkE vs Sephardic: Z = {float(c_sep['all_z']):+.2f} (TV {float(c_sep['tv_z']):+.2f})\n"
        f"• Erfurt-ME pull: Z = {float(c_me['all_z']):+.2f} (TV {float(c_me['tv_z']):+.2f})\n"
        "→ Zero paternal excess (H2b refuted)"
    )
    ax1.text(
        -0.00365, y_centers[2] + 0.02, box_txt, fontsize=7.3, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.38", fc="#fff5f5", ec=COL_ROQ7, lw=0.8, alpha=0.96),
        zorder=6,
    )

    # --- Panel B: Exact-Mask 272-Ashkenazi IBD (Single-Hap In-IBD1 + Diploid Out-IBD1) ---
    bar_spec = [
        ("in_IBD1_anchored", "ROQ7_H_pat_anchored", "ROQ7 Paternal hap\n(I14852-shared, 18.9k LD)", COL_I14852),
        ("in_IBD1_anchored", "ROQ7_H_mat_anchored", "ROQ7 Maternal hap\n(unshared, 18.9k LD)", COL_ROQ7),
        ("in_IBD1_anchored", "CTRL_I13869_H_pat_anchored", "Control I13869 Pat. hap\n(I14904-shared, 14.8k LD)", "#a0aec0"),
        ("in_IBD1_anchored", "CTRL_I13869_H_mat_anchored", "Control I13869 Mat. hap\n(unshared, 14.8k LD)", "#718096"),
        ("out_IBD1_clean", "I14852_diploid_outIBD1", "I14852 diploid outIBD1\n(34.2k LD, 5 draws)", COL_ME),
        ("out_IBD1_clean", "ROQ7_diploid_outIBD1", "ROQ7 diploid outIBD1\n(34.2k LD, 5 draws)", "#dd6b20"),
        ("out_IBD1_clean", "I13867_raw_outIBD1", "I13867 Erfurt-ME outIBD1\n(raw masked, 22.2k LD)", "#48bb78"),
        ("out_IBD1_clean", "ROQ4_raw_outIBD1", "ROQ4 Tàrrega outIBD1\n(raw masked, 32.0k LD)", COL_TAR),
        ("out_IBD1_clean", "ROQ3_raw_outIBD1", "ROQ3 Tàrrega outIBD1\n(raw masked, 28.3k LD)", "#63b3ed"),
    ]

    yb = np.arange(len(bar_spec))[::-1]
    # Add visual gap between single-haplotype (top 4) and diploid outIBD1 (bottom 5)
    yb = np.array([y + 0.55 if i < 4 else float(y) for i, y in enumerate(yb)])

    for y, (reg, hkey, hlbl, col) in zip(yb, bar_spec):
        row = df_aj[(df_aj["region"] == reg) & (df_aj["haplotype"] == hkey)].iloc[0]
        v_all = float(row["all_cm_per_aj_mean"])
        v_prim = float(row["prim_cm_per_aj_mean"])
        n_p = float(row["prim_segs_mean"])
        n_a = float(row["all_segs_mean"])
        ax2.barh(y, v_all, height=0.64, color=col, alpha=0.35, edgecolor=col, lw=1.0, zorder=2)
        ax2.barh(y, v_prim, height=0.64, color=col, alpha=0.92, edgecolor="white", lw=0.6, zorder=3)
        ax2.text(
            v_all + 0.04, y,
            f"{v_all:.2f} cM/AJ  ({n_p:.0f} prim / {n_a:.0f} all)" if n_p == int(n_p) else f"{v_all:.2f} cM/AJ  ({n_p:.1f} prim / {n_a:.1f} all)",
            va="center", ha="left", fontsize=7.4,
            fontweight="bold" if hkey in ("ROQ7_H_pat_anchored", "ROQ7_H_mat_anchored", "ROQ7_diploid_outIBD1") else "normal",
            color="#1a202c",
        )

    sep_y = 0.5 * (yb[3] + yb[4])
    ax2.axhline(sep_y, color="#a0aec0", ls=":", lw=1.1)
    ax2.text(2.38, yb[0] + 0.52, "Single-Haplotype (In 1,145 cM IBD1)", ha="right", va="bottom", fontsize=7.6, fontweight="bold", color="#2d3748")
    ax2.text(2.38, sep_y - 0.14, "Diploid / Pseudo-Haploid (Outside All IBD1)", ha="right", va="top", fontsize=7.6, fontweight="bold", color="#2d3748")

    ax2.set_yticks(yb)
    ax2.set_yticklabels([x[2] for x in bar_spec], fontsize=7.7)
    ax2.set_xlim(0, 2.55)
    ax2.set_ylim(-0.90, yb[0] + 0.95)
    ax2.set_xlabel("Mean Shared IBD per Modern Ashkenazi Control (cM/AJ; n=272)")
    ax2.set_title("B. 272-Ashkenazi IBD: Both ROQ7 Parents Carry Founder-Pool IBD", pad=16)
    ax2.grid(axis="x", alpha=0.2)

    leg_b = [
        mpatches.Patch(fc="#4a5568", alpha=0.92, label="Primary tier (≥5.0 cM, LLR ≥18)"),
        mpatches.Patch(fc="#4a5568", alpha=0.32, ec="#4a5568", label="All clean (Primary + Secondary ≥4.5 cM)"),
    ]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, framealpha=0.95, fontsize=7.4)

    fig.tight_layout(w_pad=2.4)
    fig.savefig(FIG / "fig3_parental_deconvolution_h1_vs_h2b.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig3_parental_deconvolution_h1_vs_h2b.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 Study 3 PDF & PNG figures cleanly.")
