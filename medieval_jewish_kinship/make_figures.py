#!/usr/bin/env python3
"""
Generate publication-quality vector PDF and 300-DPI PNG figures for medieval_jewish_kinship:
  - figures/fig1_stage2_screen_and_atlas_audit.{pdf,png}
  - figures/fig2_raw_p0_verification_and_roq2_family.{pdf,png}
  - figures/fig3_stratum_calibrated_pedigree_posteriors.{pdf,png}
"""
from __future__ import annotations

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
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

CHR_LEN_MB = [
    249.3, 243.2, 198.0, 191.2, 180.9, 171.1, 159.1, 146.4, 141.2, 135.5,
    135.0, 133.9, 115.2, 107.3, 102.5, 90.4, 81.2, 78.1, 59.1, 63.0, 48.1, 51.3, 155.3,
]


def make_fig1() -> None:
    j50 = pd.read_csv(OUT / "stage2_jewish50_allpairs.tsv", sep="\t")
    atlas = pd.read_csv(OUT / "stage2_atlas_ac_gt_bias_audit.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Non-Norwich Jewish-50 Z_all vs Z_tv (Norwich excluded due to ATLAS G/C skew)
    nn = j50[(~j50["norwich_tv_gated"]) & (j50["ov_all"] >= 3000) & (j50["ov_tv"] >= 600)].copy()
    is_known = nn["known_control"].astype(bool)
    is_tar_tar = nn["pair_site"] == "Tarrega_1348_x_Tarrega_1348"
    is_cross = nn["pair_site"] == "Erfurt_14c_x_Tarrega_1348"
    is_erf = nn["pair_site"] == "Erfurt_14c_x_Erfurt_14c"

    bg_m = (~is_known) & (nn["Z_all"] < 6.0)
    ax1.scatter(nn.loc[bg_m & is_erf, "Z_all"], nn.loc[bg_m & is_erf, "Z_tv"], s=14, c="#9aa5b1", alpha=0.45, edgecolors="none", label="Erfurt × Erfurt (background)")
    ax1.scatter(nn.loc[bg_m & is_cross, "Z_all"], nn.loc[bg_m & is_cross, "Z_tv"], s=14, c="#cbd2d9", alpha=0.45, edgecolors="none", label="Tàrrega × Erfurt (background)")
    ax1.scatter(nn.loc[bg_m & is_tar_tar, "Z_all"], nn.loc[bg_m & is_tar_tar, "Z_tv"], s=20, c="#d97706", alpha=0.65, edgecolors="none", label="Tàrrega × Tàrrega")

    # Highlight focal discoveries & known controls (cap axis for readability, annotate 1st-deg arrows)
    hi = nn[(nn["Z_all"] >= 5.5) | is_known].copy()
    hi_in = hi[hi["Z_all"] <= 20.0]
    for _, r in hi_in.iterrows():
        pair = f"{r['iid1'].split('.')[0]}×{r['iid2'].split('.')[0]}"
        if r["known_control"]:
            ax1.scatter(r["Z_all"], r["Z_tv"], s=75, c="#1d4ed8", marker="D", edgecolors="black", linewidth=0.7, zorder=5)
        elif "ROQ12" in pair:
            ax1.scatter(r["Z_all"], r["Z_tv"], s=95, c="#dc2626", marker="*", edgecolors="black", linewidth=0.7, zorder=6)
        elif "ROQ2" in pair and "ROQ13" in pair:
            ax1.scatter(r["Z_all"], r["Z_tv"], s=85, c="#ea580c", marker="s", edgecolors="black", linewidth=0.7, zorder=6)
        else:
            ax1.scatter(r["Z_all"], r["Z_tv"], s=65, c="#059669", marker="o", edgecolors="black", linewidth=0.7, zorder=5)

    ann_offsets = {
        "I14852×ROQ7": (-5.0, -0.9, "ROQ7 × I14852\n(headline 2nd/3rd)"),
        "ROQ2×ROQ13": (1.0, 0.7, "ROQ2 × ROQ13\n(Z=10.7 / 6.8; 333 cM)"),
        "I13863×I14851": (2.2, -0.35, "I13863 × I14851\n(Z=9.1 / 5.4; 433 cM)"),
        "I14851×I13863": (2.2, -0.35, "I13863 × I14851\n(Z=9.1 / 5.4; 433 cM)"),
        "I14903×I14741": (2.8, -1.65, "I14741 × I14903\n(Z=6.6 / 4.3; 296 cM)"),
        "ROQ2×ROQ12": (-5.6, 2.2, "ROQ2 × ROQ12 (NEW)\n(un-imputed; Z=6.4 / 3.9)"),
    }
    for _, r in hi_in.iterrows():
        p1 = f"{r['iid1'].split('.')[0]}×{r['iid2'].split('.')[0]}"
        p2 = f"{r['iid2'].split('.')[0]}×{r['iid1'].split('.')[0]}"
        key = p1 if p1 in ann_offsets else (p2 if p2 in ann_offsets else None)
        if key:
            dx, dy, txt = ann_offsets[key]
            ax1.annotate(
                txt, xy=(r["Z_all"], r["Z_tv"]), xytext=(r["Z_all"] + dx, r["Z_tv"] + dy),
                fontsize=8.0, fontweight="bold",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#334155"),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#94a3b8", alpha=0.9),
            )

    ax1.axvline(4.43, color="#64748b", ls="--", lw=0.9)
    ax1.axhline(2.0, color="#64748b", ls="--", lw=0.9)
    ax1.add_patch(mpatches.Rectangle((-4.0, -3.5), 8.08, 5.93, fc="#e2e8f0", alpha=0.25, ec="#64748b", ls=":", lw=0.8))
    ax1.text(-3.5, -3.1, "Gate 3: 300 distant neg. controls\n(0/300 Tier-1; max Z_all=4.08, Z_tv=2.43)", fontsize=7.6, color="#475569")
    ax1.text(-3.7, 9.6, "1st-deg Erfurt controls off-scale:\nI14904×I13869 (Z=54.1 / 32.7)\nI14850×I14853 (Z=45.3 / 28.0)\nI14898 Family A (Z=23.4–23.7)", fontsize=7.6, color="#1e3a8a", bbox=dict(boxstyle="round,pad=0.3", fc="#eff6ff", ec="#93c5fd"))
    ax1.set_xlim(-4.2, 20.5)
    ax1.set_ylim(-3.8, 12.8)
    ax1.set_xlabel("Double-Centered All-SNP Z-score ($Z_{\\mathrm{all}}$)")
    ax1.set_ylabel("Double-Centered Transversion Z-score ($Z_{\\mathrm{tv}}$)")
    ax1.set_title("A. Stage 2 Double-Centered Kinship Screen (Non-Norwich Jewish Pairs)")
    ax1.legend(loc="lower right", fontsize=7.8, frameon=True, framealpha=0.9)

    # Panel B: ATLAS G/C-over-A/T bias audit
    panel_colors = {
        "Norwich_ATLAS": "#dc2626",
        "Belgium_SG_Hit": "#d97706",
        "Erfurt_SG_Ctrl": "#2563eb",
        "Erfurt_Cap_Ctrl": "#059669",
        "Tarrega_Focal": "#7c3aed",
        "Historical_Ctrl": "#475569",
    }
    panel_labels = {
        "Norwich_ATLAS": "Norwich AADR .SG (ATLAS)",
        "Belgium_SG_Hit": "Belgium AADR .SG (Beneker 2025)",
        "Erfurt_SG_Ctrl": "Erfurt .SG (Akbari 2026)",
        "Erfurt_Cap_Ctrl": "Erfurt .AG/.TW capture",
        "Tarrega_Focal": "Tàrrega PRJEB107193 (incl. ROQ12)",
        "Historical_Ctrl": "Historical .SG control",
    }
    plotted_p = set()
    for _, r in atlas.iterrows():
        p = r["panel"]
        lbl = panel_labels[p] if p not in plotted_p else None
        plotted_p.add(p)
        ax2.scatter(r["P_C_at_AC"], r["P_G_at_GT"], s=65 if p in ("Norwich_ATLAS", "Belgium_SG_Hit") else 48,
                    c=panel_colors[p], edgecolors="black", linewidth=0.6, alpha=0.9, label=lbl, zorder=5)
        if r["genetic_id"] in ("SB676.SG", "SB605.SG", "SB604.SG", "SB696.SG", "ST2814.SG", "ROQ12", "ROQ2"):
            dx = -0.022 if r["genetic_id"] in ("SB604.SG", "ROQ12") else 0.006
            dy = -0.015 if r["genetic_id"] in ("SB604.SG", "ROQ2") else 0.005
            ax2.annotate(r["genetic_id"], (r["P_C_at_AC"], r["P_G_at_GT"]), xytext=(r["P_C_at_AC"] + dx, r["P_G_at_GT"] + dy), fontsize=7.6, fontweight="bold" if r["atlas_gc_skew_flag"] else "normal")

    ax2.axvline(0.50, color="#64748b", ls="--", lw=0.9)
    ax2.axhline(0.50, color="#64748b", ls="--", lw=0.9)
    ax2.axvspan(0.55, 0.73, ymin=0.35, ymax=1.0, color="#fee2e2", alpha=0.3)
    ax2.text(0.555, 0.708, "ATLAS Q<30 A/T suppression zone\n(creates spurious TV identity across\nNorwich & Belgium .SG pairs)", fontsize=7.6, color="#991b1b")
    ax2.set_xlim(0.455, 0.725)
    ax2.set_ylim(0.465, 0.725)
    ax2.set_xlabel("P(C called) at mid-AF A/C transversions")
    ax2.set_ylabel("P(G called) at mid-AF G/T transversions")
    ax2.set_title("B. Forensic Audit: ATLAS G/C-over-A/T Skew in AADR v66.p1")
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True, framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig1_stage2_screen_and_atlas_audit.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    ver = pd.read_csv(OUT / "stage3a_raw_p0_tract_verification.tsv", sep="\t")
    r12 = pd.read_csv(OUT / "stage3a_roq2_roq12_raw_audit.tsv", sep="\t")
    tr = pd.read_csv(OUT / "stage3a_candidate_tracts_detail.tsv", sep="\t")
    p2_tr = pd.read_csv(OUT / "stage2_jewish50_phmm_tracts.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # Panel A: Imputation-free raw AADR 2M mismatch ratio inside tracts vs outside
    sel_pairs = [
        ("ROQ7 × I14852 (bench)", "ROQ7", "I14852.AG.TW", "te32"),
        ("ROQ2 × ROQ13 (Tàrrega)", "ROQ2", "ROQ13", "te32"),
        ("ROQ2 × ROQ12 (NEW, un-imp.)", "ROQ2", "ROQ12", "roq12"),
        ("I13863 × I14851 (Erfurt-ME)", "I13863.AG.TW", "I14851.AG", "te32"),
        ("I14741 × I14903 (Erfurt-ME)", "I14741.AG.TW", "I14903.AG", "te32"),
        ("I13863 × I13870 (Erfurt-ME)", "I13863.AG.TW", "I13870.AG", "te32"),
        ("I14847 × I13866 (Erfurt-EU)", "I14847.AG", "I13866.AG", "te32"),
        ("I14904 × I13868 (Erfurt-EU)", "I14904.AG", "I13868.AG", "te32"),
        ("ROQ7 × I13870 (cross-site)", "ROQ7", "I13870.AG", "te32"),
        ("SB605 × SB676 (Norwich TV)", "SB605.SG", "SB676.SG", "norw"),
        ("SB696 × SB605 (Norwich TV)", "SB696.SG", "SB605.SG", "norw"),
        ("SB696 × SB676 (Norwich TV)", "SB696.SG", "SB676.SG", "norw"),
        ("SB605 × I14736 (Norw×Erf TV)", "SB605.SG", "I14736.AG", "norw"),
        ("SB676 × ROQ7 (Norw×Tàr TV)", "SB676.SG", "ROQ7", "norw"),
    ]
    y_pos = np.arange(len(sel_pairs))[::-1]
    labels = []
    for yi, (lbl, a, b, kind) in zip(y_pos, sel_pairs):
        labels.append(lbl)
        if kind == "te32":
            row = ver[((ver["iid1"] == a) & (ver["iid2"] == b)) | ((ver["iid1"] == b) & (ver["iid2"] == a))].iloc[0]
            ax1.scatter(row["raw_rat_anc_all"], yi + 0.14, s=55, c="#1d4ed8", marker="o", edgecolors="black", lw=0.5, label="Raw all-SNP in ancIBD" if yi == y_pos[0] else None)
            ax1.scatter(row["raw_rat_uonly_all"], yi - 0.14, s=55, c="#ea580c", marker="s", edgecolors="black", lw=0.5, label="Raw all-SNP in uHMM-only" if yi == y_pos[0] else None)
            ax1.scatter(row["raw_rat_uall_tv"], yi, s=50, c="#059669", marker="^", edgecolors="black", lw=0.5, label="Raw TV in called tracts" if yi == y_pos[0] else None)
            ax1.text(1.015, yi, f"Z={row['raw_Z_anc_all']:.1f}/{row['raw_Z_uonly_all']:.1f}", va="center", fontsize=7.3, color="#334155")
        elif kind == "roq12":
            row = r12[r12["check"] == "ROQ2_x_ROQ12_3tracts_chr10_15_20"].iloc[0]
            ax1.scatter(row["rat_all"], yi + 0.10, s=75, c="#dc2626", marker="*", edgecolors="black", lw=0.5, label="ROQ2×ROQ12 raw pHMM tracts" if yi == y_pos[2] else None)
            ax1.scatter(row["rat_tv"], yi - 0.10, s=50, c="#059669", marker="^", edgecolors="black", lw=0.5)
            ax1.text(1.015, yi, f"Z={row['Z_drop_all']:.1f}/{row['Z_drop_tv']:.1f} (TV)", va="center", fontsize=7.3, fontweight="bold", color="#991b1b")
        else:
            row = ver[((ver["iid1"] == a) & (ver["iid2"] == b)) | ((ver["iid1"] == b) & (ver["iid2"] == a))].iloc[0]
            ax1.scatter(row["raw_rat_anc_tv"], yi, s=60, c="#059669", marker="^", edgecolors="black", lw=0.5)
            ax1.text(1.015, yi, f"TV Z={row['raw_Z_anc_tv']:.1f} (~{row['raw_implied_cm_tv']:.0f} cM)", va="center", fontsize=7.3, color="#065f46")

    ax1.axvline(0.75, color="#1d4ed8", ls="--", lw=1.0, alpha=0.8)
    ax1.axvline(1.00, color="#64748b", ls=":", lw=1.0)
    ax1.text(0.753, len(sel_pairs) - 0.35, "IBD1 (0.75)", fontsize=7.8, color="#1d4ed8", fontweight="bold")
    ax1.text(0.955, len(sel_pairs) - 0.35, "IBD0", fontsize=7.8, color="#475569")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.2)
    ax1.set_xlim(0.60, 1.18)
    ax1.set_ylim(-0.7, len(sel_pairs) + 0.15)
    ax1.set_xlabel("Raw Un-Imputed AADR 2M Mismatch Ratio ($p_{0,\\mathrm{in}} / p_{0,\\mathrm{out}}$)")
    ax1.set_title("A. Imputation-Free Raw-Genotype Tract Verification")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=7.5, frameon=True, framealpha=0.95)

    # Panel B: 3-Grave Tàrrega Extended Family Karyogram (ROQ2 x ROQ13 + ROQ2 x ROQ12 + chrX)
    r213_tr = tr[((tr["iid1"] == "ROQ2") & (tr["iid2"] == "ROQ13")) | ((tr["iid1"] == "ROQ13") & (tr["iid2"] == "ROQ2"))]
    r212_tr = p2_tr[((p2_tr["iid1"] == "ROQ2") & (p2_tr["iid2"] == "ROQ12")) | ((p2_tr["iid1"] == "ROQ12") & (p2_tr["iid2"] == "ROQ2"))]

    chr_labels = [str(c) for c in range(1, 23)] + ["X"]
    for idx_c, (clab, clen) in enumerate(zip(chr_labels, CHR_LEN_MB)):
        y = 22 - idx_c
        ax2.barh(y, clen, height=0.58, color="#f1f5f9", edgecolor="#94a3b8", linewidth=0.6)

    # Plot ROQ2 x ROQ13 autosomal uHMM tracts (top half of bar)
    for _, r in r213_tr.iterrows():
        y = 22 - (int(r["ch"]) - 1)
        s_mb, e_mb = r["start_bp"] / 1e6, r["end_bp"] / 1e6
        col = "#ea580c" if r["ibs0_rate"] <= 0.01 else "#fdba74"
        ax2.barh(y + 0.13, e_mb - s_mb, left=s_mb, height=0.28, color=col, edgecolor="#7c2d12", linewidth=0.4)

    # Plot ROQ2 x ROQ13 verified chrX tracts (106.9-118.2 Mb, 123.6-139.3 Mb)
    for s_mb, e_mb in [(106.9, 118.2), (123.6, 139.3)]:
        ax2.barh(0 + 0.13, e_mb - s_mb, left=s_mb, height=0.30, color="#7c3aed", edgecolor="#4c1d95", linewidth=0.5)

    # Plot ROQ2 x ROQ12 verified raw pHMM tracts (bottom half of bar: chr10, chr15, chr20)
    for _, r in r212_tr.iterrows():
        y = 22 - (int(r["chrom"]) - 1)
        s_mb, e_mb = r["start_bp"] / 1e6, r["end_bp"] / 1e6
        ax2.barh(y - 0.14, e_mb - s_mb, left=s_mb, height=0.28, color="#dc2626", edgecolor="#7f1d1d", linewidth=0.5)

    ax2.set_yticks(np.arange(23)[::-1])
    ax2.set_yticklabels(chr_labels, fontsize=7.8)
    ax2.set_xlabel("Physical Position (Mb, GRCh37)")
    ax2.set_ylabel("Chromosome")
    ax2.set_xlim(0, 260)
    ax2.set_ylim(-0.8, 22.8)
    ax2.set_title("B. 3-Grave Tàrrega Extended Family: ROQ2 (FS166) × ROQ13 (FS54) & ROQ12 (FS164)")

    leg_patches = [
        mpatches.Patch(fc="#ea580c", ec="#7c2d12", label="ROQ2 × ROQ13 aut. uHMM (333 cM; IBS0=0.0021)"),
        mpatches.Patch(fc="#7c3aed", ec="#4c1d95", label="ROQ2 × ROQ13 chrX (29.9 cM; IBS0=0.00052)"),
        mpatches.Patch(fc="#dc2626", ec="#7f1d1d", label="ROQ2 × ROQ12 raw pHMM (chr10/15/20; ~222–271 cM)"),
    ]
    ax2.legend(handles=leg_patches, loc="upper center", bbox_to_anchor=(0.50, -0.14), ncol=1, fontsize=7.6, frameon=True, framealpha=0.95)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig2_raw_p0_verification_and_roq2_family.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    df_all = pd.read_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t")
    ped = pd.read_csv(OUT / "stage3a_pedigree_posteriors.tsv", sep="\t")
    topo = pd.read_csv(OUT / "stage3a_roq2_roq13_chrx_topologies.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Panel A: Empirical unrelated uHMM background by stratum + candidate overlays
    close_ex = {
        tuple(sorted(p)) for p in [
            ("I14852.AG.TW", "I14852.AG"), ("I14904.AG", "I13869.AG"), ("I14850.AG", "I14853.AG"),
            ("ROQ7", "I14852.AG.TW"), ("ROQ7", "I14852.AG"), ("ROQ2", "ROQ13"),
            ("I13863.AG.TW", "I14851.AG"), ("I14741.AG.TW", "I14903.AG"),
        ]
    }
    clean = df_all[~df_all["stratum_pair"].str.contains("dup")].copy()
    clean["is_close"] = [tuple(sorted((a, b))) in close_ex for a, b in zip(clean["iid1"], clean["iid2"])]
    unrel = clean[~clean["is_close"]]

    strata_defs = [
        ("Tàrrega ×\nErfurt-ME\n(n=90)", unrel[unrel["stratum_pair"].isin(["Erfurt_ME_x_Tarrega_West", "Erfurt_ME_x_Tarrega_Iberian", "Erfurt_I14852_x_Tarrega_West", "Erfurt_I14852_x_Tarrega_Iberian"])]["uhmm_sum8"].values, [(106.7, "ROQ7×I13870")]),
        ("Tàrrega\nwithin-site\n(n=20)", unrel[unrel["stratum_pair"].str.startswith("Tarrega_")]["uhmm_sum8"].values, [(333.0, "ROQ2×ROQ13")]),
        ("Erfurt-EU\nwithin-site\n(n=53)", unrel[unrel["stratum_pair"] == "Erfurt_EU_x_Erfurt_EU"]["uhmm_sum8"].values, [(139.3, "I14847×I13866"), (89.4, "I14738×I13869")]),
        ("Erfurt-ME\nwithin-site\n(n=64)", unrel[unrel["stratum_pair"] == "Erfurt_ME_x_Erfurt_ME"]["uhmm_sum8"].values, [(432.7, "I13863×I14851"), (296.4, "I14741×I14903"), (229.0, "I13863×I13870")]),
    ]
    data_list = [d[1] for d in strata_defs]
    bp = ax1.boxplot(data_list, positions=np.arange(len(strata_defs)), widths=0.45, patch_artist=True,
                     boxprops=dict(facecolor="#e2e8f0", color="#475569"),
                     medianprops=dict(color="#1e293b", lw=1.6),
                     whiskerprops=dict(color="#475569"), capprops=dict(color="#475569"),
                     flierprops=dict(marker="o", markersize=3.5, markerfacecolor="#94a3b8", markeredgecolor="none"))

    rng = np.random.default_rng(7)
    for i, (_, vals, cands) in enumerate(strata_defs):
        xj = i + rng.uniform(-0.14, 0.14, size=len(vals))
        ax1.scatter(xj, vals, s=11, c="#64748b", alpha=0.45, zorder=3)
        for val_c, clbl in cands:
            ax1.scatter(i, val_c, s=75, c="#dc2626" if val_c >= 250 else "#d97706", marker="D", edgecolors="black", lw=0.7, zorder=6)
            if clbl == "I14738×I13869":
                dx, dy = -0.82, 42
            elif clbl == "I14847×I13866":
                dx, dy = -0.78, 52
            elif i == 3:
                dx, dy = -0.58, 12
            else:
                dx, dy = 0.14, 14
            ax1.annotate(f"{clbl}\n({val_c:.0f} cM)", (i, val_c), xytext=(i + dx, val_c + dy),
                         fontsize=7.5, fontweight="bold",
                         arrowprops=dict(arrowstyle="->", lw=0.7, color="#334155"))

    ax1.set_xticks(np.arange(len(strata_defs)))
    ax1.set_xticklabels([d[0] for d in strata_defs], fontsize=8.3)
    ax1.set_ylabel("Unphased GP-Cotterman IBD1 >= 8 cM (cM)")
    ax1.set_ylim(-15, 485)
    ax1.set_title("A. Empirical Unrelated Stratum Background vs. Candidate Pairs")

    # Panel B: Stacked Degree Posteriors (4D equal-degree prior)
    order_t = [
        ("ROQ7 x I14852 (uHMM bench)", "ROQ7 × I14852 (1,183 cM)"),
        ("I13863 x I14851 (uHMM)", "I13863 × I14851 (433 cM)"),
        ("ROQ2 x ROQ13 (uHMM verified)", "ROQ2 × ROQ13 (333 cM)"),
        ("ROQ2 x ROQ13 (ancIBD)", "ROQ2 × ROQ13 ancIBD (253 cM)"),
        ("I14741 x I14903 (uHMM)", "I14741 × I14903 (296 cM)"),
        ("I13863 x I13870 (uHMM)", "I13863 × I13870 (229 cM)"),
        ("I14847 x I13866 (uHMM)", "I14847 × I13866 (139 cM)"),
        ("ROQ7 x I13870 (uHMM)", "ROQ7 × I13870 (107 cM)"),
        ("I14738 x I13869 (uHMM)", "I14738 × I13869 (89 cM)"),
    ]
    deg_order = [2, 3, 4, 5, 6, 7, 99]
    deg_cols = {
        2: "#1e3a8a", 3: "#2563eb", 4: "#059669", 5: "#10b981",
        6: "#f59e0b", 7: "#fbbf24", 99: "#94a3b8",
    }
    deg_names = {
        2: "2nd deg", 3: "3rd deg", 4: "4th deg", 5: "5th deg",
        6: "6th deg", 7: "7th deg", 99: "Unrelated BG",
    }
    y_b = np.arange(len(order_t))[::-1]
    lefts = np.zeros(len(order_t))
    for d in deg_order:
        vals = []
        for tkey, _ in order_t:
            sub = ped[(ped["target"] == tkey) & (ped["degree"] == d)]
            vals.append(float(sub["post_4d_eqdeg"].sum()))
        vals = np.array(vals)
        ax2.barh(y_b, vals * 100.0, left=lefts * 100.0, height=0.62, color=deg_cols[d], edgecolor="white", linewidth=0.5, label=deg_names[d])
        for k_i, v in enumerate(vals):
            if v >= 0.14:
                ax2.text((lefts[k_i] + v * 0.5) * 100.0, y_b[k_i], f"{v*100:.0f}%", va="center", ha="center", fontsize=7.6, color="white" if d in (2, 3, 4) else "#1e293b", fontweight="bold")
        lefts += vals

    ax2.set_yticks(y_b)
    ax2.set_yticklabels([x[1] for x in order_t], fontsize=8.3)
    ax2.set_xlabel("Posterior Probability (%) — 4D Geometry, Equal Prior per Degree")
    ax2.set_xlim(0, 100)
    ax2.set_title("B. Stratum-Background-Calibrated Diploid Pedigree Posteriors")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=4, fontsize=7.8, frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig3_stratum_calibrated_pedigree_posteriors.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Generated Figures 1–3 (PDF + 300-DPI PNG) in", FIG)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
