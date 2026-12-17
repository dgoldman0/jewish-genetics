#!/usr/bin/env python3
"""
Generate publication-grade vector PDF + 300-DPI PNG figures for Study 5:
  Fig 1: Norwich 1190 CE Gate 1 (ATLAS Q<30 recalibration fix) & 6x6 3-site diploid ancIBD network.
  Fig 2: Diploid 37 x 272 modern Ashkenazi sharing + ROQ7/I14852 bilateral overlap & Behar 2013 diaspora f4.
  Fig 3: Multi-epoch chronology (DATES v4010 + ancIBD coalescence) & 3-way ROQ7 x I14852 triangulation.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

STRATA_ORDER = [
    "Tarrega_Iberian",
    "Tarrega_West",
    "Erfurt_I14852",
    "Erfurt_ME_core",
    "Norwich_1190",
    "Erfurt_EU",
]
STRATA_LABELS = {
    "Tarrega_Iberian": "Tàrrega\nIberian",
    "Tarrega_West": "Tàrrega\nWest",
    "Erfurt_I14852": "Erfurt\nI14852",
    "Erfurt_ME_core": "Erfurt-ME\ncore",
    "Norwich_1190": "Norwich\n1190 CE",
    "Erfurt_EU": "Erfurt-EU",
}
STRATA_FLAT = {
    "Tarrega_Iberian": "Tàrrega Iberian",
    "Tarrega_West": "Tàrrega West",
    "Erfurt_I14852": "Erfurt I14852",
    "Erfurt_ME_core": "Erfurt-ME core",
    "Norwich_1190": "Norwich 1190 CE",
    "Erfurt_EU": "Erfurt-EU",
}


def make_fig1():
    gate = pd.read_csv(OUT / "norwich_damage_and_aadr_gate.tsv", sep="\t")
    mat_df = pd.read_csv(OUT / "strata_6x6_ancibd_matrix.tsv", sep="\t")
    qpa = pd.read_csv(OUT / "norwich_clean_qpwave_qpadm.tsv", sep="\t")

    fig = plt.figure(figsize=(13.2, 5.8))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.05, 1.25], wspace=0.28)

    # Panel A: Gate 1 - AADR Q>=30 vs Clean Q>=20 (2bp-masked) across 5 Norwich BAMs
    ax = fig.add_subplot(gs[0, 0])
    s_order = ["SB605.SG", "SB676.SG", "SB696.SG", "SB606.SG", "SB671.SG"]
    g = gate.set_index("sample_id").loc[s_order].reset_index()
    y = np.arange(len(g))
    h = 0.34
    ax.barh(y + h / 2, g["aadr_p0_ctga"] * 100.0, height=h, color="#c0392b", alpha=0.85, label="AADR v66.p1 (Q≥30 drops C/T, G/A)")
    ax.barh(y - h / 2, g["clean_p0_ctga"] * 100.0, height=h, color="#1f618d", alpha=0.92, label="Clean 2bp-masked, Q≥20 (this study)")
    ax.axvline(16.1, color="#2e7d32", ls="--", lw=1.1, label="Erfurt-ME baseline (16.1%)")

    ylabels = []
    for _, r in g.iterrows():
        tag = "non-UDG" if r["sample_id"] == "SB671.SG" else "UDG-half"
        ylabels.append(f"{r['sample_id'].replace('.SG','')}\n({r['est_aut_cov']:.2f}×, {tag})")
    ax.set_yticks(y)
    ax.set_yticklabels(ylabels, fontsize=8.5)
    ax.set_ylim(-0.6, 5.55)
    ax.invert_yaxis()
    ax.set_xlabel("Alternate-allele call rate at C/T & G/A transitions (%)")
    ax.set_xlim(0, 23.5)
    ax.set_title("A. Gate 1: Resolving AADR Norwich Transition Bias")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", alpha=0.25, ls=":")

    for i, r in g.iterrows():
        ax.text(r["aadr_p0_ctga"] * 100 + 0.3, i + h / 2, f"{r['aadr_p0_ctga']*100:.1f}% (Δ={r['aadr_ti_minus_tv']:+.3f})",
                va="center", fontsize=7.5, color="#8e241b")
        ax.text(r["clean_p0_ctga"] * 100 + 0.3, i - h / 2, f"{r['clean_p0_ctga']*100:.1f}% (Δ={r['clean_ti_minus_tv']:+.3f})",
                va="center", fontsize=7.5, color="#154360", fontweight="bold")

    # Add compact qpAdm verification inset box cleanly below SB671 bar at bottom-right
    q_clean = qpa[(qpa["tool"] == "qpAdm") & (qpa["target"] == "Norwich_clean") & (qpa["model"] == "3way_LevIbeGua") & (qpa["snp_mode"] == "all")].iloc[0]
    q_raw = qpa[(qpa["tool"] == "qpAdm") & (qpa["target"] == "Norwich_AADR_raw") & (qpa["model"] == "3way_LevIbeGua") & (qpa["snp_mode"] == "all")].iloc[0]
    box_txt = (
        "All-SNP qpAdm (Lev+Ibe+NAf):\n"
        f"• AADR raw: χ²={q_raw['chisq']:.1f}, p<10⁻⁹⁰\n"
        f"• Clean Q≥20: χ²={q_clean['chisq']:.2f}, p={q_clean['p_value']:.3f}\n"
        "  (65.9% Lev, 31.5% Eur, 2.6% NAf)"
    )
    ax.text(0.98, 0.03, box_txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.38", facecolor="#f8f9fa", edgecolor="#aaaaaa", lw=0.8))
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=1, frameon=True, framealpha=0.95, fontsize=7.8)

    # Panel B: Complete 6x6 Cross-Stratum Diploid ancIBD (>=8 cM) Heatmap
    ax2 = fig.add_subplot(gs[0, 1])
    n = len(STRATA_ORDER)
    M = np.zeros((n, n), dtype=float)
    M_excl = np.zeros((n, n), dtype=float)
    for _, r in mat_df.iterrows():
        a, b = r["stratum_A"], r["stratum_B"]
        if a in STRATA_ORDER and b in STRATA_ORDER:
            i, j = STRATA_ORDER.index(a), STRATA_ORDER.index(b)
            v = float(r["mean_ibd1_ge8_excl_ROQ2_13"])
            M[i, j] = M[j, i] = v
            M_excl[i, j] = M_excl[j, i] = float(r["mean_ibd1_ge8"])

    # Log1p color scale so 2.7..65.7..267.4 cM are all clearly legible!
    C = np.log1p(M)
    im = ax2.imshow(C, cmap="YlGnBu", aspect="equal", vmin=0, vmax=np.log1p(120.0))
    ax2.set_xticks(range(n))
    ax2.set_xticklabels([STRATA_LABELS[s] for s in STRATA_ORDER], fontsize=8.3)
    ax2.set_yticks(range(n))
    ax2.set_yticklabels([STRATA_LABELS[s] for s in STRATA_ORDER], fontsize=8.3)
    ax2.set_title("B. 3-Site Diploid ancIBD (≥8 cM) Mean Sharing (cM / pair)")

    for i in range(n):
        for j in range(n):
            val = M[i, j]
            if i == j and STRATA_ORDER[i] == "Erfurt_I14852":
                txt = "n=1"
                col = "#666666"
            else:
                txt = f"{val:.1f}"
                if i == 0 and j == 0:
                    txt = f"{val:.1f}*"
                col = "white" if C[i, j] > np.log1p(28.0) else "#111111"
            wt = "bold" if ((STRATA_ORDER[i] == "Norwich_1190" or STRATA_ORDER[j] == "Norwich_1190") and i != j and val >= 25) else "normal"
            ax2.text(j, i, txt, ha="center", va="center", color=col, fontsize=8.7, fontweight=wt)

    # Highlight Norwich_1190 row & column lightly
    ni = STRATA_ORDER.index("Norwich_1190")
    rect1 = plt.Rectangle((ni - 0.5, -0.5), 1, n, fill=False, edgecolor="#d35400", lw=1.6, ls="--")
    rect2 = plt.Rectangle((-0.5, ni - 0.5), n, 1, fill=False, edgecolor="#d35400", lw=1.6, ls="--")
    ax2.add_patch(rect1)
    ax2.add_patch(rect2)

    cbar = plt.colorbar(im, ax=ax2, fraction=0.044, pad=0.03)
    ticks_cm = [0, 5, 15, 30, 60, 120]
    cbar.set_ticks([np.log1p(t) for t in ticks_cm])
    cbar.set_ticklabels([f"{t}" for t in ticks_cm])
    cbar.set_label("Mean diploid IBD ≥8 cM (cM)", fontsize=8.5)
    ax2.text(0.5, -0.18,
             "*Tàrrega Iberian diagonal excludes 3rd/4th-degree pair ROQ2×ROQ13 (90.1 cM incl.).\nNorwich 1190 CE uses 3 unrelated lineages (SB605, SB676, SB696; excluding identical copies SB606/SB671).",
             transform=ax2.transAxes, ha="center", va="top", fontsize=7.5, color="#444444")

    fig.subplots_adjust(left=0.11, right=0.93, top=0.91, bottom=0.22)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig1_norwich_3site_network_and_gate1.{ext}", dpi=300)
    plt.close(fig)


def make_fig2():
    aj_sum = pd.read_csv(OUT / "imputed38_aj272_ibd_summary.tsv", sep="\t")
    ov = pd.read_csv(OUT / "roq7_i14852_aj272_overlap.tsv", sep="\t")
    beh = pd.read_csv(OUT / "behar2013_strata_f3_f4.tsv", sep="\t")

    fig = plt.figure(figsize=(13.6, 6.2))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.08, 1.12], hspace=0.42, wspace=0.28)

    # Panel A (top-left): Diploid 37 x 272 modern AJ sharing by stratum (dots + stratum mean bars)
    ax1 = fig.add_subplot(gs[0, 0])
    # Map clean strata (exclude replicate I14852_rep and duplicate SB606/SB671; plot SB696 with Norwich)
    def clean_st(r):
        s = r["sample_id"]
        if s in ("I14852.AG", "SB606.SG", "SB671.SG"):
            return None
        if s in ("SB605.SG", "SB676.SG", "SB696.SG"):
            return "Norwich_1190"
        if s == "ROQ1":
            return "Tarrega_ROQ1"
        return r["stratum"]

    aj_sum["plot_st"] = [clean_st(r) for _, r in aj_sum.iterrows()]
    sub = aj_sum[aj_sum["plot_st"].notna()].copy()
    p_order = ["Erfurt_ME_core", "Norwich_1190", "Erfurt_I14852", "Erfurt_EU", "Tarrega_West", "Tarrega_ROQ1", "Tarrega_Iberian"]
    p_lbls = ["Erfurt-ME\n(n=12)", "Norwich\n1190 (n=3)", "Erfurt\nI14852", "Erfurt-EU\n(n=11)", "Tàrrega\nWest (n=3)", "Tàrrega\nROQ1", "Tàrrega\nIber. (n=3)"]
    p_cols = ["#1b4f72", "#d35400", "#8e44ad", "#2e86c1", "#b9770e", "#7d6608", "#7f8c8d"]

    rng = np.random.default_rng(7)
    means = [sub[sub["plot_st"] == st]["cm_per_aj_ge8"].mean() for st in p_order]
    x = np.arange(len(p_order))
    ax1.bar(x, means, width=0.58, color=p_cols, alpha=0.35, edgecolor=p_cols, lw=1.1)
    for i, st in enumerate(p_order):
        vals = sub[sub["plot_st"] == st]["cm_per_aj_ge8"].values
        sids = sub[sub["plot_st"] == st]["sample_id"].values
        jit = rng.uniform(-0.14, 0.14, size=len(vals)) if len(vals) > 1 else np.array([0.0])
        ax1.scatter(i + jit, vals, color=p_cols[i], s=32, zorder=4, edgecolor="white", lw=0.4)
        if st == "Tarrega_West":
            for xi, vi, si in zip(i + jit, vals, sids):
                off = 0.55 if si == "ROQ7" else (0.40 if si == "ROQ4" else 0.15)
                ax1.text(xi + 0.15, vi + off, si, fontsize=7.3, fontweight="bold", color="#7e5109", va="bottom")
    ax1.set_xticks(x)
    ax1.set_xticklabels(p_lbls, fontsize=8.0)
    ax1.set_ylabel("Mean diploid IBD ≥8 cM\nper living AJ control (cM)")
    ax1.set_title("A. Modern Ashkenazi (n=272) Diploid Sharing by Stratum")
    ax1.set_ylim(0, 22.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", alpha=0.25, ls=":")

    # Panel B (bottom-left): ROQ7 vs I14852 bilateral modern-AJ decomposition & exact-locus co-matching
    ax2 = fig.add_subplot(gs[1, 0])
    sel_ov = [
        ("CTRL_PO_I13869_vs_I14904_ge8", "PO control\n(I13869×I14904)", "#2c3e50"),
        ("ROQ7_vs_I14852_INSIDE_IBD1_ge8", "ROQ7 vs I14852\nINSIDE IBD1 (33%)", "#8e44ad"),
        ("ROQ7_vs_I14852_OUTSIDE_IBD1_ge8", "ROQ7 vs I14852\nOUTSIDE IBD1 (67%)", "#d35400"),
        ("NORWICH_SB676_vs_I14852_ge8", "Norwich SB676\nvs I14852", "#16a085"),
        ("CTRL_ME_I13867_vs_I14736_ge8", "Unrel. Erfurt-ME\n(I13867×I14736)", "#7f8c8d"),
    ]
    ov_i = ov.set_index("comparison")
    y2 = np.arange(len(sel_ov))
    fracs = [ov_i.loc[k, "frac_co_A_in_B"] * 100.0 for k, _, _ in sel_ov]
    cols2 = [c for _, _, c in sel_ov]
    ax2.barh(y2, fracs, height=0.58, color=cols2, alpha=0.88)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([lbl for _, lbl, _ in sel_ov], fontsize=8.1)
    ax2.invert_yaxis()
    ax2.set_xlabel("Exact-locus co-matching to identical AJ control (%)")
    ax2.set_xlim(0, 54)
    ax2.set_title("B. Bilateral Modern-AJ Overlap: ROQ7 Inside vs. Outside IBD1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", alpha=0.25, ls=":")
    for i, (k, _, _) in enumerate(sel_ov):
        r = ov_i.loc[k]
        co = int(r["exact_locus_co_A_in_B"]); na = int(r["n_seg_A"]); scm = float(r["sum_cm_A"])
        ax2.text(fracs[i] + 0.8, i, f"{fracs[i]:.1f}% ({co}/{na} segs; {scm:.0f} cM)", va="center", fontsize=7.7, color="#222222")

    # Panel C (right full height): Behar 2013 Global Modern Jewish Diaspora f4 Z-scores Heatmap
    ax3 = fig.add_subplot(gs[:, 1])
    b_strata = [
        ("Erfurt_ME_core", "Erfurt-ME core"),
        ("Norwich_1190_clean", "Norwich 1190 (clean)"),
        ("Erfurt_I14852", "Erfurt I14852"),
        ("Western_Bridge", "Western Bridge (n=4)"),
        ("Tarrega_West_noROQ7", "Tàrrega West (no ROQ7)"),
        ("Tarrega_ROQ1", "Tàrrega ROQ1"),
        ("Tarrega_Iberian", "Tàrrega Iberian"),
        ("Erfurt_EU", "Erfurt-EU"),
    ]
    b_axes = [
        ("AshkE_over_Seph", "Ashk. East\nvs Seph."),
        ("AshkW_over_Seph", "Ashk. West\nvs Seph."),
        ("FranceJewF_over_Seph", "French Jew\nvs Seph."),
        ("AshkW_over_AshkE", "Ashk. West\nvs Ashk. E."),
        ("ItalyJew_over_AshkE", "Italian Jew\nvs Ashk. E."),
        ("AshkE_over_Maghrebi", "Ashk. East\nvs Maghrebi"),
        ("Seph_over_Maghrebi", "Sephardic\nvs Maghrebi"),
    ]
    f4_sub = beh[beh["stat_type"] == "f4_Yoruba"].pivot(index="stratum", columns="axis_or_pop", values="all_z")
    Z = np.array([[float(f4_sub.loc[s, a]) for a, _ in b_axes] for s, _ in b_strata])
    im3 = ax3.imshow(Z, cmap="RdBu_r", vmin=-10, vmax=12, aspect="auto")
    ax3.set_xticks(range(len(b_axes)))
    ax3.set_xticklabels([lbl for _, lbl in b_axes], fontsize=8.0, rotation=22, ha="right")
    ax3.set_yticks(range(len(b_strata)))
    ax3.set_yticklabels([lbl for _, lbl in b_strata], fontsize=8.5)
    ax3.set_title("C. Behar (2013) Global Jewish Diaspora f₄(Yoruba, Stratum; C, D) Z-Scores")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            v = Z[i, j]
            col = "white" if (v > 6.5 or v < -5.5) else "#111111"
            wt = "bold" if abs(v) >= 2.5 else "normal"
            ax3.text(j, i, f"{v:+.1f}", ha="center", va="center", color=col, fontsize=8.2, fontweight=wt)
    cbar3 = plt.colorbar(im3, ax=ax3, fraction=0.042, pad=0.03)
    cbar3.set_label("Block-jackknife Z-score (+ favors top population)", fontsize=8.3)
    ax3.axvline(2.5, color="#333333", lw=1.0, ls="--", alpha=0.6)
    ax3.axvline(4.5, color="#333333", lw=1.0, ls="--", alpha=0.6)

    fig.subplots_adjust(left=0.11, right=0.95, top=0.92, bottom=0.13)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig2_modern_diaspora_and_aj272_overlap.{ext}", dpi=300)
    plt.close(fig)


def make_fig3():
    dt = pd.read_csv(OUT / "dates_v4010_results.tsv", sep="\t").set_index("run_id")
    ibd_t = pd.read_csv(OUT / "ibd_divergence_timing.tsv", sep="\t")
    curves = pd.read_csv(OUT / "dates_fit_curves.tsv", sep="\t")
    tri = pd.read_csv(OUT / "roq7_triangulation_audit.tsv", sep="\t")

    fig = plt.figure(figsize=(13.6, 6.4))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.25, 0.95], width_ratios=[1.18, 1.0], hspace=0.40, wspace=0.28)

    # Panel A (top-left): Integrated Multi-Epoch Chronology (DATES v4010 + ancIBD coalescence)
    ax1 = fig.add_subplot(gs[0, 0])
    # Select clean, interpretable DATES fits (NRMSD < 0.65) + key IBD coalescence intervals
    timeline = [
        ("DATES: Erfurt-ME Med./NAf (Moz–Fr)", dt.loc["ErfME_MozDG_vs_FrDG", "est_year_ce"], dt.loc["ErfME_MozDG_vs_FrDG", "ci95_lo_ce"], dt.loc["ErfME_MozDG_vs_FrDG", "ci95_hi_ce"], "#1b4f72", "s"),
        ("DATES: Tàrrega Med./NAf (Moz–Spa)", dt.loc["TarPool_MozDG_vs_SpaDG", "est_year_ce"], dt.loc["TarPool_MozDG_vs_SpaDG", "ci95_lo_ce"], dt.loc["TarPool_MozDG_vs_SpaDG", "ci95_hi_ce"], "#7f8c8d", "s"),
        ("DATES: Norwich 1190 Med./NAf (Moz–Fr)", dt.loc["NorClean_MozDG_vs_FrDG", "est_year_ce"], dt.loc["NorClean_MozDG_vs_FrDG", "ci95_lo_ce"], dt.loc["NorClean_MozDG_vs_FrDG", "ci95_hi_ce"], "#d35400", "s"),
        ("DATES: Erfurt-EU East Asian (Han–Fr)", dt.loc["ErfEU_Han_vs_FrenchDG", "est_year_ce"], dt.loc["ErfEU_Han_vs_FrenchDG", "ci95_lo_ce"], dt.loc["ErfEU_Han_vs_FrenchDG", "ci95_hi_ce"], "#8e44ad", "D"),
        ("DATES: Erfurt-EU Slavic (PolSlav–ErfME)", dt.loc["ErfEU_Slav_vs_ErfME", "est_year_ce"], dt.loc["ErfEU_Slav_vs_ErfME", "ci95_lo_ce"], dt.loc["ErfEU_Slav_vs_ErfME", "ci95_hi_ce"], "#2980b9", "D"),
    ]
    # Add IBD coalescence dates (mean + 95% bootstrap CI converted to CE)
    def get_ibd_row(a, b):
        m = ((ibd_t["stratum_A"] == a) & (ibd_t["stratum_B"] == b)) | ((ibd_t["stratum_A"] == b) & (ibd_t["stratum_B"] == a))
        r = ibd_t[m].iloc[0]
        ref = float(r["ref_site_ce"])
        return ref - 28.0 * r["t_coal_gen_before_older"], ref - 28.0 * r["t_ci_hi_gen"], ref - 28.0 * r["t_ci_lo_gen"]

    for lbl, a, b, col in [
        ("IBD coal.: Erfurt-ME × Norwich 1190", "Erfurt_ME_core", "Norwich_1190", "#16a085"),
        ("IBD coal.: Tàrrega West × Norwich 1190", "Tarrega_West", "Norwich_1190", "#b9770e"),
        ("IBD coal.: Within Norwich 1190 (bottleneck)", "Norwich_1190", "Norwich_1190", "#d35400"),
        ("IBD coal.: Within Erfurt-ME core", "Erfurt_ME_core", "Erfurt_ME_core", "#1b4f72"),
    ]:
        est, lo, hi = get_ibd_row(a, b)
        timeline.append((lbl, est, lo, hi, col, "o"))

    y = np.arange(len(timeline))
    ax1.axvspan(1190, 1350, color="#f9e79f", alpha=0.35, label="Site sampling dates (1190–1350 CE)")
    ax1.axvline(0, color="#999999", lw=0.8, ls=":")
    ax1.axhline(4.5, color="#aaaaaa", lw=0.8, ls="--")
    for i, (lbl, est, lo, hi, col, mk) in enumerate(timeline):
        lo_c = max(-1550, lo); hi_c = min(1450, hi)
        ax1.plot([lo_c, hi_c], [i, i], color=col, lw=2.0, alpha=0.8)
        ax1.scatter([est], [i], color=col, marker=mk, s=46, zorder=4, edgecolor="white", lw=0.5)
        yr_str = f"{int(round(est))} CE" if est >= 0 else f"{int(round(-est))} BCE"
        ax1.text(min(1430, hi_c) + 25, i, yr_str, va="center", fontsize=7.6, color="#222222", fontweight="bold")
    ax1.set_yticks(y)
    ax1.set_yticklabels([t[0] for t in timeline], fontsize=7.9)
    ax1.invert_yaxis()
    ax1.set_xlim(-1600, 1680)
    ax1.set_xlabel("Calendar year (BCE / CE; 28 yrs/gen, 95% CI)")
    ax1.set_title("A. Multi-Epoch Admixture (DATES v4010) & IBD Coalescence Timeline")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", alpha=0.22, ls=":")
    ax1.legend(loc="lower left", fontsize=7.5, frameon=True)

    # Panel B (bottom-left): DATES v4010 LD-decay curves (observed + exponential fits)
    ax2 = fig.add_subplot(gs[1, 0])
    curve_specs = [
        ("ErfEU_Han_vs_FrenchDG", "Erfurt-EU East Asian (26.4 gen, NRMSD=0.21)", "#8e44ad"),
        ("ErfEU_Slav_vs_ErfME", "Erfurt-EU Slavic (11.1 gen, NRMSD=0.54)", "#2980b9"),
        ("ErfME_MozDG_vs_FrDG", "Erfurt-ME Med./NAf (60.9 gen, NRMSD=0.32)", "#1b4f72"),
    ]
    for rid, lbl, col in curve_specs:
        csub = curves[(curves["run_id"] == rid) & (curves["dist_cm"] <= 15.0)].copy()
        if len(csub) == 0:
            continue
        # Normalize each curve by its fit intercept at 0.5 cM for visual comparability across source pairs
        scale = max(1e-6, float(csub["fit_cov"].iloc[0] - csub["fit_cov"].iloc[-1]))
        base = float(csub["fit_cov"].iloc[-1])
        # Bin observed points slightly (0.3 cM) for clean readability
        csub["bin"] = (csub["dist_cm"] / 0.4).round() * 0.4
        b_obs = csub.groupby("bin")["obs_cov"].mean().reset_index()
        ax2.scatter(b_obs["bin"], (b_obs["obs_cov"] - base) / scale, s=12, color=col, alpha=0.35)
        ax2.plot(csub["dist_cm"], (csub["fit_cov"] - base) / scale, color=col, lw=1.9, label=lbl)
    ax2.axhline(0, color="#999999", lw=0.7, ls=":")
    ax2.set_xlim(0.4, 15.0)
    ax2.set_ylim(-0.35, 1.35)
    ax2.set_xlabel("Genetic distance (cM)")
    ax2.set_ylabel("Normalized admixture LD")
    ax2.set_title("B. Official DATES v4010 Weighted Covariance Decay Fits")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(alpha=0.22, ls=":")
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel C (right full height): 3-Way Haplotype Triangulation on ROQ7 x I14852 IBD1 Tracts
    ax3 = fig.add_subplot(gs[:, 1])
    t_ov = tri[(tri["in_frac"] >= 0.5) & (tri["n_deconv_hom_snps"] >= 100)].copy()
    # Deduplicate SB606/SB671 identical copies of SB605 so Norwich isn't visually triple-counted!
    t_ov = t_ov[~t_ov["peer"].isin(["SB606.SG", "SB671.SG"])].copy()

    ax3.fill_between([0, 0.022], [0.035, 0.035], [0.14, 0.14], color="#2980b9", alpha=0.09)
    ax3.fill_between([0.035, 0.14], [0, 0], [0.025, 0.025], color="#c0392b", alpha=0.09)
    ax3.plot([0, 0.14], [0, 0.14], color="#888888", ls="--", lw=0.9)

    ax3.text(0.003, 0.104, "PATERNAL (I14852-shared)\n3-way co-inheritance", fontsize=8.0, fontweight="bold", color="#1b4f72", va="top")
    ax3.text(0.135, 0.044, "MATERNAL (unshared)\nindependent community IBD", fontsize=8.0, fontweight="bold", color="#922b21", ha="right", va="bottom")

    coh_styles = {
        "Erfurt_ME": ("#1b4f72", "o", "Erfurt-ME core"),
        "Erfurt_EU": ("#2980b9", "^", "Erfurt-EU"),
        "Norwich_1190": ("#d35400", "s", "Norwich 1190 CE"),
    }
    plotted_lbls = set()
    for _, r in t_ov.iterrows():
        col, mk, clbl = coh_styles.get(r["peer_cohort"], ("#555555", "o", r["peer_cohort"]))
        lbl_use = clbl if clbl not in plotted_lbls else None
        plotted_lbls.add(clbl)
        sz = float(r["length_cm"]) * 5.5
        ax3.scatter(r["hpat_mismatch_rate"], r["hmat_mismatch_rate"], s=sz, color=col, marker=mk,
                    alpha=0.88, edgecolor="white", lw=0.8, label=lbl_use, zorder=4)

    # Annotate key informative segments clearly without collision
    ann_specs = [
        ("I13870.AG", 3, (-8, 12), "right"),
        ("I13870.AG", 4, (-10, 8), "right"),
        ("I13865.AG", 16, (6, -12), "left"),
        ("I14850.AG", 16, (2, 11), "center"),
        ("I14737.AG", 17, (8, 3), "left"),
        ("I14739.AG", 14, (8, -6), "left"),
        ("SB676.SG", 12, (10, -2), "left"),
        ("SB696.SG", 16, (8, 2), "left"),
    ]
    for pr, ch_n, offs, ha_v in ann_specs:
        m = t_ov[(t_ov["peer"] == pr) & (t_ov["ch"] == ch_n)]
        if len(m) == 0:
            continue
        r = m.iloc[0]
        short_p = pr.replace(".AG.TW", "").replace(".AG", "").replace(".SG", "")
        ax3.annotate(
            f"{short_p}\nchr{int(r['ch'])} ({r['length_cm']:.1f} cM)",
            xy=(r["hpat_mismatch_rate"], r["hmat_mismatch_rate"]),
            xytext=offs, textcoords="offset points",
            fontsize=7.6, color="#222222", ha=ha_v, fontweight="bold" if r["length_cm"] >= 15 else "normal",
            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.6),
        )

    ax3.set_xlim(-0.005, 0.138)
    ax3.set_ylim(-0.005, 0.138)
    ax3.set_xlabel("Mismatch rate vs. ROQ7 paternal haplotype (H_pat, I14852-shared)")
    ax3.set_ylabel("Mismatch rate vs. ROQ7 maternal haplotype (H_mat, unshared)")
    ax3.set_title("C. 3-Way Triangulation Inside ROQ7 × I14852 IBD1 Tracts")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.grid(alpha=0.22, ls=":")
    ax3.legend(loc="center right", frameon=True, framealpha=0.93, title="Peer stratum (size ∝ cM)", title_fontsize=7.8)

    fig.subplots_adjust(left=0.22, right=0.96, top=0.92, bottom=0.10)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig3_chronology_dates_and_triangulation.{ext}", dpi=300)
    plt.close(fig)


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated all 3 Study 5 figures (PDF + PNG) cleanly.")


if __name__ == "__main__":
    main()
