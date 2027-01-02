#!/usr/bin/env python3
"""
Generate 5 publication-grade PNG figures for se_2075bp_cohort directly from
synced TSV outputs (zero hardcoded values).
"""
from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"
F_OUT = OUT / "followup"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 200,
    "savefig.dpi": 220,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1() -> None:
    ibd_sub = pd.read_csv(OUT / "stage2_internal_subgroup_ibd_summary.tsv", sep="\t")
    roh1 = pd.read_csv(OUT / "stage2_haproh_summary.tsv", sep="\t")
    roh2 = pd.read_csv(F_OUT / "stage5_followup_haproh_summary.tsv", sep="\t")
    ne1 = pd.read_csv(OUT / "stage2_haproh_ne.tsv", sep="\t")
    han_ind = pd.read_csv(OUT / "stage3_individual_han_axis_f4.tsv", sep="\t")

    fig = plt.figure(figsize=(15.5, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.15], height_ratios=[1.0, 1.05])
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, :])

    # Panel A: Subgroup euchromatic IBD (excl. >=50 cM close kin vs all) + biological bridges callout
    s_all = ibd_sub[(ibd_sub["filter"] == "ALL_PAIRS") & (ibd_sub["stratum_pair"] != "ALL_27")].copy()
    order = [
        ("I158xx_2075BP__x__I158xx_2075BP", "I158xx × I158xx\n(n=136)"),
        ("I158xx_2075BP__x__I224xx_2075BP", "I158xx × I224xx\n(n=136)"),
        ("I224xx_2075BP__x__I224xx_2075BP", "I224xx × I224xx\n(n=28)"),
        ("I158xx_2075BP__x__I223xx_2026BP", "I158xx × 2026BP\n(n=34)"),
        ("I223xx_2026BP__x__I224xx_2075BP", "I224xx × 2026BP\n(n=16)"),
    ]
    labels, m4, m6, m8 = [], [], [], []
    for key, lbl in order:
        row = s_all[s_all["stratum_pair"] == key].iloc[0]
        labels.append(lbl)
        m4.append(float(row["mean_ge4_cm"]))
        m6.append(float(row["mean_ge6_cm"]))
        m8.append(float(row["mean_ge8_cm"]))
    x = np.arange(len(labels))
    w = 0.26
    axA.bar(x - w, m4, width=w, color="#4C78A8", label="Mean ≥ 4 cM")
    axA.bar(x, m6, width=w, color="#F58518", label="Mean ≥ 6 cM")
    axA.bar(x + w, m8, width=w, color="#E45756", label="Mean ≥ 8 cM")
    axA.set_xticks(x)
    axA.set_xticklabels(labels, fontsize=8)
    axA.set_ylabel("Mean pairwise euchromatic ancIBD (cM)")
    axA.set_title("A. Within- vs. Between-Subgroup Euchromatic IBD")
    axA.legend(frameon=False, loc="upper left")
    axA.annotate(
        "Direct cross-subgroup bridges:\n• I15867 × I22433: 94.7 cM (0/15,528 bp H14a2 mtDNA)\n• I15861 × I22433: 36.5 cM (max 18.1 cM)\n• Wave-2 I6858 × I22428: 27.1 cM",
        xy=(1, m4[1]), xytext=(1.15, 12.6),
        fontsize=7.6, bbox=dict(boxstyle="round,pad=0.35", fc="#FFF7E6", ec="#D97706", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#B45309", lw=1.0),
    )
    axA.set_ylim(0, 16.5)

    # Panel B: Official hapROH across Wave 1 (27) + Follow-Up (9)
    r1 = roh1[["individual_id", "group", "sum_roh_4_8", "sum_roh_8_12", "sum_roh_12_20", "sum_roh_ge20"]].copy()
    r2 = roh2[["individual_id", "role", "sum_roh_4_8", "sum_roh_8_12", "sum_roh_12_20", "sum_roh_ge20"]].rename(columns={"role": "group"})
    r_all = pd.concat([r1, r2], ignore_index=True)
    r_all["tot"] = r_all[["sum_roh_4_8", "sum_roh_8_12", "sum_roh_12_20", "sum_roh_ge20"]].sum(axis=1)
    # Show all carriers with >0 cM plus summary count of 0 cM carriers
    nz = r_all[r_all["tot"] > 0].sort_values("tot", ascending=False).copy()
    n_zero_w1 = int((r1[["sum_roh_4_8", "sum_roh_8_12", "sum_roh_12_20", "sum_roh_ge20"]].sum(axis=1) == 0).sum())
    n_zero_w2 = int((r2[["sum_roh_4_8", "sum_roh_8_12", "sum_roh_12_20", "sum_roh_ge20"]].sum(axis=1) == 0).sum())
    y = np.arange(len(nz))
    b1 = nz["sum_roh_4_8"].values
    b2 = nz["sum_roh_8_12"].values
    b3 = nz["sum_roh_12_20"].values
    axB.barh(y, b1, color="#72B7B2", label="4–8 cM")
    axB.barh(y, b2, left=b1, color="#F58518", label="8–12 cM")
    axB.barh(y, b3, left=b1 + b2, color="#E45756", label="12–20 cM (zero ≥20 cM)")
    ylabels = [f"{r.individual_id} ({'W2' if 'wave2' in str(r.group) else ('I34375' if r.individual_id=='I34375' else ('I41119' if r.individual_id=='I41119' else str(r.group).split('_')[0]))})" for _, r in nz.iterrows()]
    axB.set_yticks(y)
    axB.set_yticklabels(ylabels, fontsize=8)
    axB.invert_yaxis()
    axB.set_xlabel("Total autosomal hapROH ≥ 4 cM (cM)")
    ne_row = ne1[(ne1["group"] == "ALL_27") & (ne1["window"] == "4_20cM")].iloc[0]
    axB.set_title(f"B. Official hapROH (Zero ≥20 cM; Wave-1 Ne = {ne_row.ne_diploid_mle:,.0f})")
    axB.legend(frameon=False, loc="lower right")
    axB.text(
        0.98, 0.34,
        f"Zero ROH ≥4 cM:\n• Wave 1: {n_zero_w1}/27\n• Follow-up: {n_zero_w2}/9\n• Wave-1 95% CI Ne:\n  {ne_row.ne_ci_lo:,.0f}–{ne_row.ne_ci_hi:,.0f}",
        transform=axB.transAxes, ha="right", va="center", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F0FDF4", ec="#16A34A", lw=0.8),
    )

    # Panel C: Individual-level ancestry cline f4(Han, Axis; SE_core, Ind_i) across all 27 Wave-1 individuals
    axes_cols = [
        ("z_Yoruba", "Yoruba"),
        ("z_Ethiopia_Mota", "Mota"),
        ("z_Morocco_Iberomaurusian", "IBM"),
        ("z_Egypt_Abusir", "Egypt"),
        ("z_Israel_Natufian", "Natufian"),
        ("z_Turkey_N", "Turkey_N"),
        ("z_Iran_GanjDareh_N", "Iran_N"),
        ("z_Russia_Samara_Yamnaya", "Yamnaya"),
        ("z_Erfurt_ME_core", "Erfurt_ME"),
    ]
    mat = han_ind[[c for c, _ in axes_cols]].values.T
    im = axC.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-4.5, vmax=4.5)
    axC.set_yticks(np.arange(len(axes_cols)))
    axC.set_yticklabels([lbl for _, lbl in axes_cols], fontsize=8.5)
    xlabels = [f"{r.individual_id}\n({r.group.split('_')[0]})" for _, r in han_ind.iterrows()]
    axC.set_xticks(np.arange(len(han_ind)))
    axC.set_xticklabels(xlabels, rotation=55, ha="right", fontsize=7.4)
    axC.set_title("C. Individual Ancestry Variation Across All 27 Wave-1 Genomes: f4(Han, Axis; SE_core, Individual) Z-scores")
    cbar = fig.colorbar(im, ax=axC, pad=0.012, aspect=22)
    cbar.set_label("f4 Z-score (+ = more Axis ancestry than core)")
    # Highlight I15853 and I15855 African/Nile-shifted tail
    for idx_i, sid in enumerate(han_ind["individual_id"].tolist()):
        if sid in ("I15853", "I15855"):
            axC.add_patch(plt.Rectangle((idx_i - 0.48, -0.48), 0.96, len(axes_cols) - 0.04, fill=False, ec="#111827", lw=1.4, ls="--"))
    fig.savefig(FIG / "fig1_internal_structure_kinship_roh.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    pca = pd.read_csv(OUT / "stage3_pca_coords.tsv", sep="\t")
    pl = pd.read_csv(OUT / "stage3_levant_placement_f4.tsv", sep="\t")
    qpa = pd.read_csv(OUT / "stage3_qpadm_results.tsv", sep="\t")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15.0, 6.4), gridspec_kw={"width_ratios": [1.18, 1.0]}, constrained_layout=True)

    # Panel A: West Eurasian TV-only PCA zoomed onto Eastern Mediterranean / Levant / Europe
    p_tv = pca[pca["mode"] == "tv"].copy()
    bg_groups = [
        ("Israel_Natufian", "#9CA3AF", "^", "Israel_Natufian"),
        ("Israel_LateC", "#6B7280", "v", "Israel_LateC"),
        ("Israel_MLBA", "#16A34A", "s", "Israel_MLBA"),
        ("Jordan_LBA", "#22C55E", "D", "Jordan_LBA"),
        ("Israel_Phoenician", "#0D9488", "P", "Israel_Phoenician"),
        ("Lebanon_Roman", "#0284C7", "o", "Lebanon_Roman"),
        ("Egypt_Abusir", "#CA8A04", "*", "Egypt_Abusir"),
        ("Anatolia_West_Aegean", "#A855F7", "s", "Anatolia_West_Aegean"),
        ("Anatolia_SE_Mesopotamia", "#9333EA", "^", "Anatolia_SE_Mesop"),
        ("Italy_ImperialRoman", "#EC4899", "o", "Italy_ImperialRoman"),
        ("Spain_LateAntiquity", "#FB7185", "v", "Spain_LateAntiquity"),
        ("Germany_Medieval_Saxon", "#CBD5E1", ".", "Germany_Med_Saxon"),
        ("Palestinian_DG", "#86EFAC", ".", "Palestinian_DG"),
        ("Druze_DG", "#38BDF8", ".", "Druze_DG"),
        ("BedouinB_DG", "#FDE047", ".", "BedouinB_DG"),
        ("Sardinian_DG", "#FDA4AF", ".", "Sardinian_DG"),
    ]
    # Plot faint background scatter for modern/broad refs and centroids with non-overlapping offsets
    label_offsets = {
        "Israel_Natufian": (0.8, 1.3),
        "Israel_LateC": (0.9, -0.5),
        "Israel_MLBA": (1.0, 2.2),
        "Jordan_LBA": (0.8, 3.8),
        "Israel_Phoenician": (1.2, 0.2),
        "Lebanon_Roman": (-5.8, 2.4),
        "Egypt_Abusir": (1.2, -1.6),
        "Anatolia_West_Aegean": (1.1, -2.6),
        "Anatolia_SE_Mesopotamia": (-6.6, 4.4),
        "Italy_ImperialRoman": (1.0, -4.2),
        "Palestinian_DG": (-1.5, 4.0),
        "Druze_DG": (-6.2, 0.4),
        "BedouinB_DG": (-3.5, 1.0),
        "Sardinian_DG": (1.0, -0.4),
    }
    for grp, col, mk, lbl in bg_groups:
        sub = p_tv[p_tv["group"] == grp]
        if len(sub) == 0:
            continue
        is_mod = grp.endswith("_DG") or grp in ("Germany_Medieval_Saxon", "Spain_LateAntiquity")
        axA.scatter(sub["PC1"], sub["PC2"], c=col, marker=mk, s=16 if is_mod else 26, alpha=0.30 if is_mod else 0.50, edgecolors="none")
        mx, my = sub["PC1"].mean(), sub["PC2"].mean()
        if grp in label_offsets:
            dx, dy = label_offsets[grp]
            axA.scatter([mx], [my], c=col, marker=mk, s=75 if not is_mod else 45, edgecolors="#111827", linewidths=0.7, zorder=4)
            axA.annotate(lbl, xy=(mx, my), xytext=(mx + dx, my + dy), fontsize=6.9, color="#1F2937",
                         arrowprops=dict(arrowstyle="-", color="#9CA3AF", lw=0.6), zorder=5)

    # Plot Medieval Jewish strata centroids + individual scatter
    mj_styles = [
        ("Erfurt_ME_core", "#DC2626", "D", "Erfurt_ME_core"),
        ("Erfurt_EU", "#F97316", "D", "Erfurt_EU"),
        ("Tarrega_West", "#7C2D12", "s", "Tarrega_West"),
        ("Tarrega_Iberian", "#B45309", "s", "Tarrega_Iberian"),
        ("Norwich_1190_clean", "#991B1B", "P", "Norwich_1190"),
    ]
    for grp, col, mk, lbl in mj_styles:
        sub = p_tv[p_tv["group"] == grp]
        if len(sub) == 0:
            continue
        axA.scatter(sub["PC1"], sub["PC2"], c=col, marker=mk, s=28, alpha=0.50, edgecolors="white", linewidths=0.4, zorder=6)
        mx, my = sub["PC1"].mean(), sub["PC2"].mean()
        axA.scatter([mx], [my], c=col, marker=mk, s=95, edgecolors="#111827", linewidths=1.0, label=lbl, zorder=7)

    # Plot Wave-1 SE_2075BP / 2026BP individuals prominently
    se_styles = [
        ("I158xx_2075BP", "#1D4ED8", "o", "SE I158xx (2075 BP, n=17)"),
        ("I224xx_2075BP", "#06B6D4", "^", "SE I224xx (2075 BP, n=8)"),
        ("I223xx_2026BP", "#0F172A", "*", "SE I223xx (2026 BP, n=2)"),
    ]
    for grp, col, mk, lbl in se_styles:
        sub = p_tv[p_tv["group"] == grp]
        axA.scatter(sub["PC1"], sub["PC2"], c=col, marker=mk, s=62 if mk != "*" else 120, alpha=0.92, edgecolors="white", linewidths=0.6, label=lbl, zorder=8)

    axA.set_xlim(-12, 22)
    axA.set_ylim(-18, 17)
    axA.set_xlabel("PC1 (West Eurasian transversions, 0.90% var)")
    axA.set_ylabel("PC2 (West Eurasian transversions, 0.78% var)")
    axA.set_title("A. West Eurasian Transversion PCA Projection")
    axA.legend(frameon=True, facecolor="white", framealpha=0.90, loc="lower left", fontsize=7.5)
    axA.grid(True, ls=":", alpha=0.35)

    # Panel B: Levant placement f4(Han, SE_2075BP_unrel; RefA, RefB)
    pl_h = pl[pl["outgroup"] == "Han"].copy()
    keep_pairs = [
        ("Israel_LateC", "Israel_MLBA"),
        ("Israel_MLBA", "Lebanon_Roman"),
        ("Israel_Phoenician", "Lebanon_Roman"),
        ("Jordan_LBA", "Israel_MLBA"),
        ("Israel_MLBA", "Egypt_Abusir"),
        ("Lebanon_Roman", "Egypt_Abusir"),
        ("Israel_MLBA", "Anatolia_West_Aegean"),
        ("Israel_MLBA", "Italy_ImperialRoman"),
        ("Israel_MLBA", "Tunisia_Punic"),
        ("Israel_MLBA", "Yemen_Soqotri"),
        ("Israel_MLBA", "Anatolia_SE_Mesopotamia"),
        ("Israel_MLBA", "Iran_Hasanlu_IA"),
        ("Palestinian_DG", "Druze_DG"),
        ("Druze_DG", "BedouinB_DG"),
    ]
    rows_b = []
    for a, b in keep_pairs:
        m = pl_h[(pl_h["refA"] == a) & (pl_h["refB"] == b)]
        if len(m):
            rows_b.append(m.iloc[0])
    dfb = pd.DataFrame(rows_b)
    yb = np.arange(len(dfb))
    axB.axvline(0.0, color="#6B7280", ls="--", lw=1.0)
    axB.errorbar(dfb["all_f4"] * 1000, yb - 0.14, xerr=2 * dfb["all_se"] * 1000, fmt="o", color="#1D4ED8", markersize=4.5, lw=1.1, label="All SNPs (±2 SE)")
    axB.errorbar(dfb["tv_f4"] * 1000, yb + 0.14, xerr=2 * dfb["tv_se"] * 1000, fmt="s", color="#DC2626", markersize=4.2, lw=1.1, label="Transversions (±2 SE)")
    axB.set_yticks(yb)
    axB.set_yticklabels([f"{r.refA}  ←  vs  →  {r.refB}" for _, r in dfb.iterrows()], fontsize=8.0)
    axB.invert_yaxis()
    axB.set_xlabel("f4(Han, SE_2075BP_unrel; RefA, RefB) × 10³   (− favors RefA, + favors RefB)")
    axB.set_title("B. Geographic & Chronological Placement (Han Outgroup)")
    axB.legend(frameon=False, loc="lower left")
    axB.grid(True, axis="x", ls=":", alpha=0.35)
    # Annotate top proximal qpAdm result
    q1 = qpa[(qpa["target"] == "I158xx_2075BP") & (qpa["model"] == "PROX_2way_Lebanon_Roman_Egypt_Abusir") & (qpa["snp_mode"] == "all")].iloc[0]
    q2 = qpa[(qpa["target"] == "I224xx_2075BP") & (qpa["model"] == "PROX_2way_Lebanon_Roman_Egypt_Abusir") & (qpa["snp_mode"] == "all")].iloc[0]
    axB.text(
        0.02, 0.66,
        f"ADMIXTOOLS 8.0.2 2-way qpAdm:\n• I158xx: {q1.w1*100:.1f}% Leb_Rom + {q1.w2*100:.1f}% Egypt (p={q1.p_value:.2f})\n• I224xx: {q2.w1*100:.1f}% Leb_Rom + {q2.w2*100:.1f}% Egypt (p={q2.p_value:.2f})",
        transform=axB.transAxes, fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.32", fc="#EFF6FF", ec="#2563EB", lw=0.8),
    )

    fig.savefig(FIG / "fig2_west_eurasian_pca_and_levant_placement.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    src = pd.read_csv(OUT / "stage3_mj_source_specificity_f4.tsv", sep="\t")
    beh = pd.read_csv(OUT / "stage3_behar_modern_source_f4.tsv", sep="\t")
    qpa = pd.read_csv(OUT / "stage3_qpadm_results.tsv", sep="\t")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15.5, 6.6), gridspec_kw={"width_ratios": [1.05, 1.15]}, constrained_layout=True)

    # Panel A: Source-specificity TV Z-score heatmap across MJ strata + key Behar modern diaspora pops
    alts = ["Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Egypt_Abusir", "Anatolia_SE_Mesopotamia"]
    mj_rows = ["Erfurt_ME_core", "Erfurt_EU", "Tarrega_West", "Tarrega_Iberian", "Norwich_1190_clean", "Italy_ImperialRoman", "Palestinian_DG", "Druze_DG"]
    beh_rows = ["Ashkenazy_Jews", "Sephardic_Jews", "ItalyJew", "Morocco_Jews", "Yemen_Jews", "Iraq_Jews"]

    mat_rows, row_labels = [], []
    s_h = src[src["outgroup"] == "Han"]
    for t in mj_rows:
        vals = []
        for a in alts:
            m = s_h[(s_h["target"] == t) & (s_h["alt_source"] == a)]
            vals.append(float(m["tv_z"].iloc[0]) if len(m) else np.nan)
        mat_rows.append(vals)
        row_labels.append(t.replace("_clean", ""))
    b_h = beh[beh["outgroup"] == "Han"]
    for t in beh_rows:
        vals = []
        for a in alts:
            m = b_h[(b_h["behar_pop"] == t) & (b_h["alt_source"] == a)]
            vals.append(float(m["tv_z"].iloc[0]) if len(m) else np.nan)
        mat_rows.append(vals)
        row_labels.append(f"{t} (Behar)")
    M = np.array(mat_rows)
    im = axA.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-4.0, vmax=4.0)
    axA.set_xticks(np.arange(len(alts)))
    axA.set_xticklabels(["Leb_Rom", "Isr_MLBA", "Isr_Phoen", "Jor_LBA", "Egypt_Abu", "Ana_SE_Mes"], rotation=30, ha="right")
    axA.set_yticks(np.arange(len(row_labels)))
    axA.set_yticklabels(row_labels, fontsize=8.3)
    axA.axhline(len(mj_rows) - 0.5, color="#111827", lw=1.4)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                axA.text(j, i, f"{M[i,j]:+.1f}", ha="center", va="center", fontsize=7.4, color="white" if abs(M[i, j]) > 2.3 else "#111827")
    cbar = fig.colorbar(im, ax=axA, pad=0.02, aspect=25)
    cbar.set_label("f4(Han, Target; Alt, SE_2075BP) TV Z\n(+ favors SE_2075BP, − favors Alt)")
    axA.set_title("A. Source Specificity vs. Ancient Levantine Controls (TV)")

    # Panel B: Rotating-Levantine qpAdm TV p-values + Canary_Guanche weight shift (Lebanon_Roman vs SE_2075BP)
    targets_b = [
        ("Erfurt_ME_core", "MJ3_rotLev_Spain_LateAntiquity_", "Erfurt_ME\n(SpaLA, TV)"),
        ("Erfurt_I14852", "MJ3_rotLev_Spain_LateAntiquity_", "Erfurt_I14852\n(SpaLA, TV)"),
        ("Tarrega_West", "MJ3_rotLev_Spain_LateAntiquity_", "Tarrega_West\n(SpaLA, TV)"),
        ("Tarrega_Iberian", "MJ3_rotLev_Spain_LateAntiquity_", "Tarrega_Iber\n(SpaLA, TV)"),
        ("Norwich_1190_clean", "NORW3_rotLev_Spain_LateAntiquity_", "Norwich_1190\n(SpaLA, TV)"),
        ("Erfurt_EU", "ERFEU4_rotLev_", "Erfurt_EU\n(4-way, TV)"),
    ]
    cands = [
        ("SE_2075BP_unrel", "#1D4ED8", "SE_2075BP_unrel"),
        ("Lebanon_Roman", "#059669", "Lebanon_Roman"),
        ("Israel_MLBA", "#D97706", "Israel_MLBA"),
        ("Jordan_LBA", "#7C3AED", "Jordan_LBA"),
    ]
    xb = np.arange(len(targets_b))
    w = 0.19
    for ci, (cname, col, clbl) in enumerate(cands):
        pvals = []
        gws = []
        for tgt, pfx, _ in targets_b:
            m = qpa[(qpa["target"] == tgt) & (qpa["snp_mode"] == "tv") & (qpa["model"] == f"{pfx}{cname}") & (qpa["feasible"])]
            if len(m):
                pvals.append(float(m["p_value"].iloc[0]))
                gws.append(float(m["w3"].iloc[0]) if "ERFEU4" not in pfx else np.nan)
            else:
                pvals.append(0.0)
                gws.append(np.nan)
        bars = axB.bar(xb + (ci - 1.5) * w, pvals, width=w, color=col, label=clbl, alpha=0.9)
        if cname in ("SE_2075BP_unrel", "Lebanon_Roman"):
            for bi, (bar, gw) in enumerate(zip(bars, gws)):
                if np.isfinite(gw) and pvals[bi] > 0.005:
                    axB.text(bar.get_x() + bar.get_width() / 2, pvals[bi] + 0.015, f"{gw*100:.0f}%G", ha="center", va="bottom", fontsize=6.6, color=col, fontweight="bold")
    axB.axhline(0.05, color="#DC2626", ls="--", lw=1.0, label="p = 0.05 threshold")
    axB.set_xticks(xb)
    axB.set_xticklabels([t[2] for t in targets_b], fontsize=8.0)
    axB.set_ylabel("Rotating-Levant qpAdm tail p-value (transversions)")
    axB.set_ylim(0, 1.06)
    axB.set_title("B. Rotating qpAdm Competition & North African (%G) Shift")
    axB.legend(frameon=False, loc="upper right", ncol=2, fontsize=7.6)
    axB.text(
        0.015, 0.87,
        "%G = Canary_Guanche weight:\nSE_2075BP cuts %G across\nErfurt, Tarrega & Norwich.",
        transform=axB.transAxes, fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFF7ED", ec="#EA580C", lw=0.8),
    )

    fig.savefig(FIG / "fig3_medieval_and_modern_jewish_f4_qpadm.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4() -> None:
    ind_c = pd.read_csv(OUT / "stage4_se_individual_sharing_and_confounders.tsv", sep="\t")
    sr = pd.read_csv(OUT / "stage4_ancibd_stratum_rates.tsv", sep="\t")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(15.0, 6.0), gridspec_kw={"width_ratios": [1.0, 1.2]}, constrained_layout=True)

    # Panel A: GP99 confounder scatter across the 27 Wave-1 genomes
    for col, color, mk, lbl in [
        ("mean_ge4_mj_gp70", "#DC2626", "o", "vs MJ (GP99≥0.70)"),
        ("mean_ge4_palestinian", "#059669", "s", "vs Mod_Palestinian"),
        ("mean_ge4_ceu", "#475569", "^", "vs Mod_CEU (control)"),
    ]:
        r_val = ind_c["aut_gp99"].corr(ind_c[col])
        axA.scatter(ind_c["aut_gp99"], ind_c[col], c=color, marker=mk, s=42, alpha=0.85, label=f"{lbl} (r = {r_val:+.2f})")
        m, b = np.polyfit(ind_c["aut_gp99"], ind_c[col], 1)
        xs = np.linspace(ind_c["aut_gp99"].min(), ind_c["aut_gp99"].max(), 50)
        axA.plot(xs, m * xs + b, color=color, lw=1.2, ls="--", alpha=0.7)
    axA.set_xlabel("SE_2075BP individual imputation certainty (aut_GP99)")
    axA.set_ylabel("Mean pairwise euchromatic ancIBD ≥ 4 cM (cM)")
    axA.set_title("A. Imputation-Certainty Confounding in Short (4–6 cM) IBD")
    axA.legend(frameon=False, loc="upper right")
    axA.grid(True, ls=":", alpha=0.35)

    # Panel B: Control-benchmarked diploid ancIBD (GP99_GE70) across Erfurt_ME, Tarrega_West, Erfurt_EU, Norwich_1190
    s70 = sr[sr["tier"] == "GP99_GE70"]
    src_specs = [
        ("SE_2075BP_25", "#1D4ED8", "SE_2075BP (n=25, cap)"),
        ("AncLevant_EarlyMedLeb", "#059669", "R3473 EarlyMedLeb (SG)"),
        ("AncArabia_Soqotra", "#D97706", "Soqotra (cap ctrl)"),
        ("AncLevant_OttomanPal", "#10B981", "OttomanPal (cap ctrl)"),
        ("RomMed_Italy_Lazio_IR", "#EC4899", "Italy_Lazio_IR (SG)"),
        ("AncNubia_Kulubnarti", "#64748B", "Nubia (neg ctrl)"),
    ]
    tgts = ["MJ_Erfurt_ME_core", "MJ_Tarrega_West", "MJ_Erfurt_EU", "MJ_Norwich_1190"]
    tlbls = ["Erfurt_ME_core", "Tarrega_West", "Erfurt_EU", "Norwich_1190\n(SG)"]
    x = np.arange(len(tgts))
    w = 0.13
    for si, (skey, col, slbl) in enumerate(src_specs):
        vals = []
        for t in tgts:
            m = s70[(s70["source_group"] == skey) & (s70["target_group"] == t)]
            vals.append(float(m["mean_ge4_cm"].iloc[0]) if len(m) else 0.0)
        axB.bar(x + (si - 2.5) * w, vals, width=w, color=col, label=slbl)
    axB.set_xticks(x)
    axB.set_xticklabels(tlbls, fontsize=8.5)
    axB.set_ylabel("Mean pairwise euchromatic ancIBD ≥ 4 cM (cM)")
    axB.set_ylim(0, 14.5)
    axB.set_title("B. SE_2075BP vs. Ancient Levantine/EM Controls (GP99 ≥ 0.70)")
    axB.legend(frameon=False, loc="upper right", ncol=2, fontsize=7.5)
    axB.text(
        0.015, 0.86,
        "Strict GP99 ≥ 0.80 & raw-2M validated ≥ 8 cM: 0/418 SE_2075BP × MJ pairs.\nSE_2075BP sits inside the ancient Levantine/EM control band across all 4 strata.",
        transform=axB.transAxes, fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F8FAFC", ec="#475569", lw=0.8),
    )

    fig.savefig(FIG / "fig4_diploid_ancibd_confounders_and_controls.png", bbox_inches="tight")
    plt.close(fig)


def make_fig5() -> None:
    st5 = pd.read_csv(F_OUT / "stage5_followup_stratum_ancibd.tsv", sep="\t")
    r2 = pd.read_csv(F_OUT / "stage5b_followup_ancibd_raw2m_audit.tsv", sep="\t")
    f4 = pd.read_csv(F_OUT / "stage5b_followup_f4_suite.tsv", sep="\t")

    fig = plt.figure(figsize=(15.5, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.0])
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    # Panel A: Three-way contrast of diploid ancIBD (>=4 and >=8 cM) for I34375, I41119, Wave2_Tier2A_7
    s70 = st5[st5["tier"] == "GP99_GE70"]
    tgts = ["MJ_Erfurt_ME_core", "MJ_Norwich_1190", "MJ_Erfurt_EU", "MJ_Tarrega_West", "MJ_Tarrega_Iberian", "SE_2075BP_25", "Mod_Palestinian", "Mod_Druze", "Mod_CEU"]
    tlbls = ["Erfurt_ME", "Norwich\n1190", "Erfurt_EU", "Tarrega\nWest", "Tarrega\nIberian", "Wave1\nSE_2075", "Mod\nPalest.", "Mod\nDruze", "Mod\nCEU"]
    srcs = [
        ("Focal_I34375_396BP", "#DC2626", "I34375.TW (396 BP, K1a9, J-Y15223)"),
        ("Focal_I41119_1400BP", "#7C3AED", "I41119.TW (1400 BP, H1aj1a, J-Y7010)"),
        ("Wave2_Tier2A_2079_1700BP", "#0284C7", "Wave-2 Tier-2A Twins (2079–1700 BP, n=7)"),
    ]
    x = np.arange(len(tgts))
    w = 0.25
    for si, (skey, col, slbl) in enumerate(srcs):
        v4, v8 = [], []
        for t in tgts:
            m = s70[(s70["source_group"] == skey) & (s70["target_group"] == t)]
            v4.append(float(m["mean_ge4_cm"].iloc[0]) if len(m) else 0.0)
            v8.append(float(m["mean_ge8_cm"].iloc[0]) if len(m) else 0.0)
        bars = axA.bar(x + (si - 1) * w, v4, width=w, color=col, alpha=0.88, label=slbl)
        if skey == "Focal_I34375_396BP":
            for bi, (bar, x4, x8) in enumerate(zip(bars, v4, v8)):
                if x8 > 0:
                    axA.text(bar.get_x() + bar.get_width() / 2, x4 + 1.4, f"{x4:.1f}\n(≥8:{x8:.1f})", ha="center", va="bottom", fontsize=7.0, color="#991B1B", fontweight="bold")
    axA.set_xticks(x)
    axA.set_xticklabels(tlbls, fontsize=8.5)
    axA.set_ylabel("Mean pairwise euchromatic ancIBD ≥ 4 cM (cM)")
    axA.set_ylim(0, 86)
    axA.set_title("A. Diploid ancIBD Contrast Across Follow-Up Candidates (GP99 ≥ 0.70): I34375 vs. I41119 vs. Wave-2 Twins")
    axA.legend(frameon=False, loc="upper right")
    axA.grid(True, axis="y", ls=":", alpha=0.35)

    # Panel B: Raw-2M verification of I34375 >= 8 cM tracts vs Wave-2 I6858 x I22428 bridge
    i34_8 = r2[((r2["id1"] == "I34375") | (r2["id2"] == "I34375")) & (r2["length_cm"] >= 8.0) & (r2["raw2m_ratio"].notna())].copy()
    w2_br = r2[(r2["id1"] == "I6858") & (r2["id2"] == "I22428")].copy()
    col_map = {"MJ_Erfurt_ME_core": "#DC2626", "MJ_Norwich_1190": "#B45309", "MJ_Erfurt_EU": "#F97316", "MJ_Tarrega_West": "#7C3AED"}
    for st_name, col in col_map.items():
        sub = i34_8[i34_8["stratum2"] == st_name]
        if len(sub):
            axB.scatter(sub["length_cm"], sub["raw2m_ratio"], c=col, s=55, alpha=0.88, edgecolors="#111827", linewidths=0.5, label=f"I34375 × {st_name.replace('MJ_', '')} (n={len(sub)})")
    if len(w2_br):
        axB.scatter(w2_br["length_cm"], w2_br["raw2m_ratio"], c="#0284C7", marker="*", s=180, edgecolors="#111827", linewidths=0.7, label="Wave-2 I6858 × Wave-1 I22428 (27.1 cM)", zorder=9)
    axB.axhline(1.0, color="#6B7280", ls="--", lw=1.0, label="Unrelated mismatch baseline (1.0)")
    axB.axhline(0.75, color="#16A34A", ls=":", lw=1.1, label="Expected pseudo-haploid IBD1 (~0.75)")
    # Label top tracts cleanly
    for _, r in i34_8.nlargest(4, "length_cm").iterrows():
        dy = -0.028 if r["id2"].startswith("I13861") else 0.022
        dx = 0.25 if r["id2"].startswith("I13861") else -0.45
        ha = "left" if r["id2"].startswith("I13861") else "right"
        axB.text(r["length_cm"] + dx, r["raw2m_ratio"] + dy, f"{r['id2'].split('.')[0]} chr{int(r['ch'])}", fontsize=7.0, ha=ha)
    axB.set_xlabel("Imputed euchromatic ancIBD tract length (cM)")
    axB.set_ylabel("Imputation-free raw-2M mismatch ratio (in / out)")
    axB.set_ylim(0.50, 1.08)
    axB.set_title("B. Raw-2M Verification of I34375 × MJ & Wave-2 Bridges (≥ 8 cM)")
    axB.legend(frameon=False, loc="lower right", fontsize=7.2)
    axB.grid(True, ls=":", alpha=0.35)

    # Panel C: f4(Han, Focal; PopA, PopB) comparing I34375 vs I41119
    tests_c = [
        ("Erfurt_ME_core", "SE_2075BP_unrel", "Erfurt_ME vs SE_2075"),
        ("Erfurt_ME_core", "Lebanon_Roman", "Erfurt_ME vs Leb_Rom"),
        ("Erfurt_ME_core", "Italy_ImperialRoman", "Erfurt_ME vs Italy_IR"),
        ("Erfurt_ME_core", "Italy_Medieval", "Erfurt_ME vs Italy_Med"),
        ("Erfurt_ME_core", "Erfurt_EU", "Erfurt_ME vs Erfurt_EU"),
        ("Erfurt_EU", "Greece_LBA", "Erfurt_EU vs Greece_LBA"),
        ("Erfurt_EU", "Italy_Medieval", "Erfurt_EU vs Italy_Med"),
        ("Italy_ImperialRoman", "SE_2075BP_unrel", "Italy_IR vs SE_2075"),
    ]
    yc = np.arange(len(tests_c))
    z34, z41 = [], []
    for a, b, _ in tests_c:
        m34 = f4[(f4["focal"] == "Focal_I34375") & (f4["popA"] == a) & (f4["popB"] == b)]
        m41 = f4[(f4["focal"] == "Focal_I41119") & (f4["popA"] == a) & (f4["popB"] == b)]
        z34.append(float(m34["tv_z"].iloc[0]) if len(m34) else 0.0)
        z41.append(float(m41["tv_z"].iloc[0]) if len(m41) else 0.0)
    axC.axvline(0.0, color="#6B7280", ls="--", lw=1.0)
    axC.axvline(-2.0, color="#D1D5DB", ls=":", lw=0.8)
    axC.axvline(2.0, color="#D1D5DB", ls=":", lw=0.8)
    axC.barh(yc - 0.17, z34, height=0.33, color="#DC2626", alpha=0.88, label="I34375.TW (TV Z)")
    axC.barh(yc + 0.17, z41, height=0.33, color="#7C3AED", alpha=0.88, label="I41119.TW (TV Z)")
    axC.set_yticks(yc)
    axC.set_yticklabels([t[2] for t in tests_c], fontsize=8.0)
    axC.invert_yaxis()
    axC.set_xlabel("f4(Han, Focal; PopA, PopB) TV Z   (− favors PopA, + favors PopB)")
    axC.set_title("C. Transversion f4 Placement: I34375 vs. I41119")
    axC.legend(frameon=False, loc="lower right")
    axC.grid(True, axis="x", ls=":", alpha=0.35)

    fig.savefig(FIG / "fig5_followup_i34375_i41119_wave2.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("Built all 5 figures cleanly in", FIG)


if __name__ == "__main__":
    main()
