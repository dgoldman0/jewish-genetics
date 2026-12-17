#!/usr/bin/env python3
"""Generate publication-grade PDF and 300-DPI PNG figures for Study 4 (04_medieval_jewish_strata)."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)
BASE = HERE.parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.3,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "—"
    if p < 1e-4:
        exp = int(np.floor(np.log10(max(p, 1e-300))))
        mant = p / (10.0 ** exp)
        return f"{mant:.1f}e{exp}"
    if p < 0.01:
        return f"{p:.4f}"
    if p < 0.1:
        return f"{p:.3f}"
    return f"{p:.2f}"


def make_fig1():
    """Fig 1: Two-Layer Structure — Panel A: qpWave Cladality (All/TV) vs Panel B: Diploid ancIBD & Hudson F_ST."""
    qpw = pd.read_csv(OUT / "qpwave_pairwise.tsv", sep="\t")
    ibd = pd.read_csv(OUT / "strata_cross_ancibd_matrix.tsv", sep="\t")
    fst = pd.read_csv(OUT / "strata_fst_and_f3.tsv", sep="\t")

    strata = ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"]
    labels = ["Tàrrega\nIberian\n(n=3)", "Tàrrega\nWest\n(n=3)", "Erfurt\nI14852\n(n=1)", "Erfurt-ME\ncore\n(n=12)", "Erfurt-EU\n(n=11)"]
    n = len(strata)

    # Panel A matrix: upper = All SNPs R22 -log10(p), lower = TV R22 -log10(p)
    mat_a = np.full((n, n), np.nan)
    txt_a = [[""] * n for _ in range(n)]
    sub_r22 = qpw[qpw["right_set"] == "R22_highres"]

    def get_qpw_p(a, b, mode):
        m = sub_r22[(sub_r22["snp_mode"] == mode) & (
            (sub_r22["left_pops"] == f"{a},{b}") | (sub_r22["left_pops"] == f"{b},{a}")
        )]
        return float(m["r0_p"].iloc[0]) if len(m) else np.nan

    for i in range(n):
        txt_a[i][i] = "—"
        for j in range(i + 1, n):
            p_all = get_qpw_p(strata[i], strata[j], "all")
            p_tv = get_qpw_p(strata[i], strata[j], "tv")
            mat_a[i, j] = min(15.0, -np.log10(max(p_all, 1e-300)))
            mat_a[j, i] = min(15.0, -np.log10(max(p_tv, 1e-300)))
            txt_a[i][j] = fmt_p(p_all)
            txt_a[j][i] = fmt_p(p_tv)

    # Panel B matrix: upper + diag = mean ancIBD >= 8 cM; lower = Hudson F_ST (all / TV)
    ibd_map = {}
    for _, r in ibd.iterrows():
        ibd_map[(r["stratum_A"], r["stratum_B"])] = float(r["mean_ibd1_ge8_bg"])
        ibd_map[(r["stratum_B"], r["stratum_A"])] = float(r["mean_ibd1_ge8_bg"])
    # For Tarrega_Iberian diagonal, display background excluding 4th-degree ROQ2xROQ13 (8.8 cM) with footnote
    ibd_ti_bg = float(ibd[(ibd["stratum_A"] == "Tarrega_Iberian") & (ibd["stratum_B"] == "Tarrega_Iberian")]["mean_ibd1_ge8_excl_ROQ2_13"].iloc[0])

    fst_map = {}
    for _, r in fst.iterrows():
        fst_map[(r["popA"], r["popB"])] = (r["fst_all"], r["fst_tv"])
        fst_map[(r["popB"], r["popA"])] = (r["fst_all"], r["fst_tv"])

    mat_ibd = np.full((n, n), np.nan)
    mat_fst = np.full((n, n), np.nan)
    txt_b = [[""] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                if strata[i] == "Erfurt_I14852":
                    txt_b[i][j] = "n = 1"
                elif strata[i] == "Tarrega_Iberian":
                    mat_ibd[i, j] = ibd_ti_bg
                    txt_b[i][j] = f"{ibd_ti_bg:.1f}*\ncM"
                else:
                    val = ibd_map.get((strata[i], strata[j]), np.nan)
                    mat_ibd[i, j] = val
                    txt_b[i][j] = f"{val:.1f}\ncM"
            elif i < j:
                val = ibd_map.get((strata[i], strata[j]), np.nan)
                mat_ibd[i, j] = val
                txt_b[i][j] = f"{val:.1f}\ncM"
            else:
                fa, ft = fst_map.get((strata[i], strata[j]), (np.nan, np.nan))
                if pd.notna(fa):
                    mat_fst[i, j] = fa * 1000.0  # F_ST x 1000
                    txt_b[i][j] = f"{fa:.4f}\n({ft:.4f})"
                else:
                    txt_b[i][j] = "n = 1"

    fig = plt.figure(figsize=(13.6, 6.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.045, 1.0], wspace=0.28, left=0.08, right=0.97, top=0.84, bottom=0.22)
    ax1 = fig.add_subplot(gs[0])
    cax = fig.add_subplot(gs[1])
    ax2 = fig.add_subplot(gs[2])

    # --- Plot Panel A ---
    cmap_a = LinearSegmentedColormap.from_list("qpw", ["#f4f7fb", "#cfe2f3", "#f6c98e", "#d95f02", "#7f0000"])
    im1 = ax1.imshow(mat_a, cmap=cmap_a, vmin=0, vmax=15, aspect="equal")
    for i in range(n):
        for j in range(n):
            if i == j:
                ax1.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#e9ecef", edgecolor="#ced4da", lw=0.8))
                ax1.text(j, i, "—", ha="center", va="center", color="#6c757d", fontsize=10)
            else:
                v = mat_a[i, j]
                col = "white" if v > 6.5 else "#1a1a1a"
                fw = "bold" if v > -np.log10(0.05) else "normal"
                ax1.text(j, i, txt_a[i][j], ha="center", va="center", color=col, fontsize=8.6, fontweight=fw)
                if v > -np.log10(0.05):
                    ax1.add_patch(mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor="#222222", lw=1.2))
    ax1.set_xticks(range(n))
    ax1.set_yticks(range(n))
    ax1.set_xticklabels(labels, fontsize=8.4)
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.set_title("A. Deep Cladality: Official ADMIXTOOLS qpWave (R22)\nUpper: All SNPs p-value  |  Lower: Transversions p-value", pad=12)
    cb1 = fig.colorbar(im1, cax=cax)
    cb1.set_label(r"$-\log_{10}(p)$ (capped at 15; box: $p < 0.05$)", fontsize=8.5)

    # --- Plot Panel B ---
    cmap_ibd = LinearSegmentedColormap.from_list("ibd", ["#f7fbff", "#bdd7e7", "#6baed6", "#2171b5", "#084594"])
    cmap_fst = LinearSegmentedColormap.from_list("fst", ["#fff7ec", "#fdd49e", "#fc8d59", "#b30000"])
    ax2.set_xlim(-0.5, n - 0.5)
    ax2.set_ylim(n - 0.5, -0.5)
    ax2.set_aspect("equal")
    for i in range(n):
        for j in range(n):
            if i <= j:
                v = mat_ibd[i, j]
                if pd.isna(v):
                    fc = "#e9ecef"
                    tc = "#6c757d"
                else:
                    norm_v = min(1.0, max(0.0, v / 66.0))
                    fc = cmap_ibd(norm_v)
                    tc = "white" if norm_v > 0.48 else "#111111"
                ax2.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=fc, edgecolor="white", lw=1.1))
                ax2.text(j, i, txt_b[i][j], ha="center", va="center", color=tc, fontsize=8.5,
                         fontweight="bold" if (pd.notna(v) and v >= 15.0) else "normal")
            else:
                v = mat_fst[i, j]
                if pd.isna(v):
                    fc = "#f1f3f5"
                    tc = "#6c757d"
                else:
                    norm_v = min(1.0, max(0.0, v / 15.0))
                    fc = cmap_fst(norm_v)
                    tc = "white" if norm_v > 0.65 else "#111111"
                ax2.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=fc, edgecolor="white", lw=1.1))
                ax2.text(j, i, txt_b[i][j], ha="center", va="center", color=tc, fontsize=8.0,
                         fontweight="bold" if (pd.notna(v) and v >= 7.0) else "normal")
    ax2.plot([-0.5, n - 0.5], [-0.5, n - 0.5], color="#333333", lw=1.0, ls="--", alpha=0.5)
    ax2.set_xticks(range(n))
    ax2.set_yticks(range(n))
    ax2.set_xticklabels(labels, fontsize=8.4)
    ax2.set_yticklabels(labels, fontsize=8.4)
    ax2.set_title("B. Recent Demographic Structure: Diploid ancIBD & Hudson $F_{ST}$\nUpper + Diag: Mean ancIBD $\\geq$ 8 cM  |  Lower: $F_{ST}$ All (TV)", pad=12)

    fig.text(0.08, 0.055,
             "Panel A: Zero-kinship ROQ4+5 vs I14852 p = 0.16 (All), 0.34 (TV). Multi-group rank-1 (2 streams) fits all 5 strata (p = 0.18 All, 0.15 TV). Gate 2 (.SG vs .AG): p = 0.021 (All), 0.286 (TV).\n"
             "Panel B: Background ancIBD excludes 1st-deg Erfurt-EU pairs & ROQ7×I14852 (*Tàrrega Iberian diagonal excludes 4th-deg ROQ2×ROQ13; 90.1 cM incl.). Blue = IBD (0–66 cM); orange = $F_{ST}$ (0–0.015).",
             fontsize=7.9, color="#333333", va="top", ha="left")

    fig.savefig(FIG / "fig1_qpwave_cladality_and_strata_ibd.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_qpwave_cladality_and_strata_ibd.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig1_qpwave_cladality_and_strata_ibd.{pdf,png}")


def make_fig2():
    """Fig 2: Panel A: Official qpAdm Ancestry Proportions Across Strata + Pooled Controls; Panel B: Stratified hapROH MLE_ROH_Ne."""
    qpa = pd.read_csv(OUT / "qpadm_models.tsv", sep="\t")
    roh = pd.read_csv(OUT / "strata_roh_ne_split_vs_pool.tsv", sep="\t")

    # Assemble clean rows for Panel A
    # Top block: CANON_3way_LevIbeGua (all SNPs, except Norwich_1190 on TV only to avoid non-UDG transition bias!)
    # Bottom row: Erfurt_EU on HAN_4way_LevItaSlaHan (All SNPs p=0.057, TV p=0.335)
    rows_a = [
        ("Tàrrega Iberian (n=3)",       "Tarrega_Iberian",     "CANON_3way_LevIbeGua", "all", False),
        ("Tàrrega Pooled (n=7)",        "Tarrega_Pooled",      "CANON_3way_LevIbeGua", "all", True),
        ("Tàrrega West (n=3)",          "Tarrega_West",        "CANON_3way_LevIbeGua", "all", False),
        ("Tàrrega West noROQ7 (n=2)",   "Tarrega_West_noROQ7", "CANON_3way_LevIbeGua", "all", False),
        ("Western Bridge (n=4)",        "Western_Bridge",      "CANON_3way_LevIbeGua", "all", False),
        ("Erfurt I14852 (n=1)",         "Erfurt_I14852",       "CANON_3way_LevIbeGua", "all", False),
        ("Erfurt-ME core (n=12, strict)","Erfurt_ME_core",     "STRICT_3way_LevIbeGua","all", False),
        ("Erfurt-ME Pooled (n=13)",     "Erfurt_ME_Pooled",    "CANON_3way_LevIbeGua", "all", True),
        ("Norwich 1190 (n=3, TV only)", "Norwich_1190",        "CANON_3way_LevIbeGua", "tv",  False),
        ("Erfurt-EU (n=11, +Slav+Han)", "Erfurt_EU",           "HAN_4way_LevItaSlaHan","all", False),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.0), gridspec_kw={"width_ratios": [1.35, 1.0]}, constrained_layout=True)

    # Colors (colorblind-safe Okabe-Ito inspired)
    c_lev = "#d55e00"   # Levantine (Lebanon_Roman)
    c_ibe = "#0072b2"   # Western European (Spain_LateAntiquity)
    c_ita = "#56b4e9"   # Italian (Italy_Medieval)
    c_gua = "#e69f00"   # North African (Canary_Guanche)
    c_sla = "#009e73"   # Slavic (Poland_EarlySlav)
    c_han = "#cc79a7"   # East Asian (Han)

    y_pos = np.arange(len(rows_a))[::-1]
    y_labels = []
    for idx, (disp, tgt, mname, sm, is_pool) in enumerate(rows_a):
        y = y_pos[idx]
        y_labels.append(disp)
        r = qpa[(qpa["target"] == tgt) & (qpa["model_name"] == mname) & (qpa["snp_mode"] == sm)].iloc[0]
        k = int(r["n_sources"])
        left = 0.0
        hatch = "///" if is_pool else None
        ec = "#222222" if is_pool else "white"
        lw = 1.1 if is_pool else 0.7
        for s_i in range(k):
            sname = r[f"src{s_i+1}"]
            w = max(0.0, float(r[f"w{s_i+1}"]) * 100.0)
            col = {
                "Lebanon_Roman": c_lev,
                "Spain_LateAntiquity": c_ibe,
                "Italy_Medieval": c_ita,
                "Canary_Guanche": c_gua,
                "Poland_EarlySlav": c_sla,
                "Han": c_han,
            }[sname]
            ax1.barh(y, w, left=left, height=0.66, color=col, edgecolor=ec, lw=lw, hatch=hatch, alpha=0.92)
            if w >= 5.0:
                tc = "white" if col in (c_lev, c_ibe, c_sla) else "#111111"
                ax1.text(left + w / 2.0, y, f"{w:.0f}%", ha="center", va="center", color=tc, fontsize=7.8, fontweight="bold")
            left += w
        # Annotate p-value neatly on the right
        pv = float(r["p_value"])
        p_txt = f"p={pv:.2f}" if pv >= 0.01 else f"p={pv:.3f}"
        if tgt == "Erfurt_EU":
            p_txt += " (TV 0.34)"
        elif tgt == "Erfurt_ME_core":
            p_txt += " (TV 0.44)"
        ax1.text(101.5, y, p_txt, va="center", ha="left", fontsize=7.9, color="#222222")

    # Separator line above Erfurt_EU
    ax1.axhline(0.5, color="#333333", ls="--", lw=1.0)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(y_labels, fontsize=8.5)
    ax1.set_xlim(0, 124)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xlabel("ADMIXTOOLS 8.0.2 qpAdm Ancestry Proportion (%)")
    ax1.set_title("A. Official qpAdm Ancestry Proportions (Pool vs. Split)", pad=10)

    leg_handles = [
        mpatches.Patch(color=c_lev, label="Levantine (Lebanon_Roman)"),
        mpatches.Patch(color=c_ibe, label="West Eur. (Spain_LA)"),
        mpatches.Patch(color=c_ita, label="Italian (Italy_Medieval)"),
        mpatches.Patch(color=c_gua, label="North African (Guanche)"),
        mpatches.Patch(color=c_sla, label="Slavic (Poland_EarlySlav)"),
        mpatches.Patch(color=c_han, label="East Asian (Han)"),
        mpatches.Patch(facecolor="#dddddd", edgecolor="#222222", hatch="///", label="Pooled cohort"),
    ]
    ax1.legend(handles=leg_handles, loc="upper center", bbox_to_anchor=(0.48, -0.13), ncol=3, frameon=False, fontsize=7.9)

    # --- Panel B: Stratified hapROH MLE_ROH_Ne (4–20 cM) ---
    roh420 = roh[roh["window"] == "4_20cM"].copy()
    order_b = [
        ("Norwich_1190 (n=3)",              "Norwich 1190 (n=3)",        "#7f7f7f", False),
        ("Erfurt_ME_core (n=12)",           "Erfurt-ME core (n=12)",     "#c0392b", False),
        ("Erfurt_ME_Pooled (n=13)",         "Erfurt-ME Pooled (n=13)",   "#c0392b", True),
        ("Erfurt_EU (n=11)",                "Erfurt-EU (n=11)",          "#27ae60", False),
        ("Erfurt_I14852 (n=1)",             "Erfurt I14852 (n=1)",       "#8e44ad", False),
        ("Tarrega_Iberian (ROQ2,3,13)",     "Tàrrega Iberian (n=3)",     "#d35400", False),
        ("Tarrega_Pooled (all 7)",          "Tàrrega Pooled (n=7)",      "#555555", True),
        ("Western_Bridge (ROQ4,5,7+I14852)","Western Bridge (n=4)",      "#2980b9", False),
        ("Tarrega_West (ROQ4,5,7)",         "Tàrrega West (n=3)",        "#2980b9", False),
    ]
    yb = np.arange(len(order_b))

    # Shade Erfurt_ME_core 95% CI vertical band to highlight non-overlap with Western Bridge & Tàrrega West!
    r_me = roh420[roh420["group"] == "Erfurt_ME_core (n=12)"].iloc[0]
    ax2.axvspan(float(r_me["ne_ci_lo"]), float(r_me["ne_ci_hi"]), color="#c0392b", alpha=0.10, zorder=0)
    ax2.axvline(float(r_me["ne_ci_hi"]), color="#c0392b", ls=":", lw=1.0, alpha=0.65)

    for idx, (gkey, glbl, col, is_pool) in enumerate(order_b):
        r = roh420[roh420["group"] == gkey].iloc[0]
        ne = float(r["ne_diploid_mle"])
        lo = float(r["ne_ci_lo"])
        hi = float(r["ne_ci_hi"])
        mkr = "s" if is_pool else "o"
        ms = 6.5 if is_pool else 7.2
        ax2.errorbar(ne, idx, xerr=[[ne - lo], [hi - ne]], fmt=mkr, color=col,
                     ecolor=col, elinewidth=1.8, capsize=3.5, markersize=ms,
                     markerfacecolor="white" if is_pool else col, markeredgewidth=1.6, zorder=3)
        ax2.text(hi * 1.07, idx, f"{int(round(ne)):,}", va="center", ha="left", fontsize=8.0, color="#222222",
                 fontweight="bold" if gkey in ("Erfurt_ME_core (n=12)", "Western_Bridge (ROQ4,5,7+I14852)", "Tarrega_West (ROQ4,5,7)") else "normal")

    ax2.set_xscale("log")
    ax2.set_xlim(380, 19000)
    ax2.set_xticks([500, 1000, 2000, 4000, 8000, 16000])
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
    ax2.set_yticks(yb)
    ax2.set_yticklabels([x[1] for x in order_b], fontsize=8.5)
    ax2.set_xlabel("Diploid $N_e$ (4–20 cM hapROH MLE, 95% CI)")
    ax2.set_title("B. Stratified Founder-Bottleneck $N_e$ (Pool vs. Split)", pad=10)
    ax2.text(0.98, 0.04,
             "Red band: Erfurt-ME core 95% CI [755–1,222]\nDisjoint from Western Bridge [1,299–4,890]",
             transform=ax2.transAxes, fontsize=7.4, color="#7f1d1d", ha="right", va="bottom",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff5f5", edgecolor="#e5b4b4", lw=0.8))

    fig.savefig(FIG / "fig2_qpadm_four_strata_and_pool_bias.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_qpadm_four_strata_and_pool_bias.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig2_qpadm_four_strata_and_pool_bias.{pdf,png}")


def make_fig3():
    """Fig 3: Complete Classification of All 11 1348 CE Tàrrega Burials (Axes + Individual qpAdm & Erfurt-ME IBD)."""
    s1_anc = pd.read_csv(BASE / "01_within_cohort_standing/outputs/f4_ancient_axes.tsv", sep="\t")
    s3_ibd = pd.read_csv(BASE / "03_diploid_imputation_ancibd/outputs/ancibd_pair_summary.tsv", sep="\t")
    s4_cls = pd.read_csv(OUT / "tarrega_all11_classification.tsv", sep="\t")
    s4_qpa = pd.read_csv(OUT / "qpadm_tarrega_indiv.tsv", sep="\t")

    roq_meta = {
        "ROQ7":  ("Tarrega_West",     "#1f77b4", (-0.18,  0.18)),
        "ROQ4":  ("Tarrega_West",     "#1f77b4", (0.16,  -0.12)),
        "ROQ1":  ("Tarrega_West",     "#1f77b4", (0.16,  -0.18)),
        "ROQ5":  ("Tarrega_West",     "#1f77b4", (0.16,   0.12)),
        "ROQ2":  ("Tarrega_Iberian",  "#d95f02", (-0.18,  0.34)),
        "ROQ3":  ("Tarrega_Iberian",  "#d95f02", (0.16,   0.12)),
        "ROQ13": ("Tarrega_Iberian",  "#d95f02", (0.05,  0.38)),
        "ROQ10": ("Low-cov Iberian",  "#e6ab02", (0.16,  -0.25)),
        "ROQ12": ("Low-cov Iberian",  "#e6ab02", (0.16,   0.12)),
        "ROQ11": ("Low-cov ambig.",   "#7f7f7f", (0.16,   0.10)),
        "ROQ15": ("Low-cov ambig.",   "#7f7f7f", (0.16,  -0.22)),
    }

    fig = plt.figure(figsize=(13.2, 5.5), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 0.72])
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])
    ax3 = fig.add_subplot(gs[2], sharey=ax2)

    # --- Panel A: 2D Stratum Scatter Across All 11 Tàrrega Burials ---
    ax1.axvline(0, color="#aaaaaa", ls="--", lw=0.9, zorder=0)
    ax1.axhline(2.0, color="#aaaaaa", ls="--", lw=0.9, zorder=0)
    ax1.axvspan(0, 3.6, ymin=0.45, ymax=1.0, color="#1f77b4", alpha=0.05, zorder=0)
    ax1.axvspan(-6.0, 0, ymin=0.0, ymax=0.45, color="#d95f02", alpha=0.05, zorder=0)

    for rq, (grp, col, (dx, dy)) in roq_meta.items():
        r4 = s4_cls[s4_cls["tarrega_id"] == rq].iloc[0]
        a1 = s1_anc[(s1_anc["genetic_id"] == rq) & (s1_anc["test"] == "LOO_ErfurtME_over_ErfurtEU")]
        x = float(r4["TarWest_vs_TarIbe_LOO_z"])
        y = float(a1["all_z"].iloc[0])
        snps = int(r4["snps_2m"])
        sz = 40 + 210 * (snps / 1_050_000.0)
        ec = "#111111" if snps >= 300_000 else "#555555"
        ax1.scatter(x, y, s=sz, color=col, edgecolor=ec, lw=1.1, alpha=0.92, zorder=3)
        ha = "left" if dx >= 0 else "right"
        lbl = f"{rq} ({snps/1e3:.0f}k)"
        ax1.text(x + dx, y + dy, lbl, fontsize=8.0, ha=ha, va="center", color="#1a1a1a",
                 fontweight="bold" if rq in ("ROQ7", "ROQ4", "ROQ1", "ROQ2", "ROQ13") else "normal")

    ax1.set_xlim(-5.9, 4.1)
    ax1.set_ylim(-0.5, 5.8)
    ax1.set_xlabel("Leave-One-Out Within-Tàrrega Pull $f_4$(Mbuti, X; Tàrrega_Iberian, Tàrrega_West) Z")
    ax1.set_ylabel("Erfurt-ME vs. Erfurt-EU Pull $f_4$(CEU, X; Erfurt-EU, Erfurt-ME) Z")
    ax1.set_title("A. Two-Axis Classification of All 11 Tàrrega Burials", pad=10)
    ax1.text(3.9, 2.22, "Tàrrega West /\nErfurt-ME-linked", ha="right", va="bottom", fontsize=8.2, color="#155787", fontweight="bold")
    ax1.text(-5.65, -0.28, "Tàrrega Iberian\n(local stratum)", ha="left", va="bottom", fontsize=8.2, color="#9e4200", fontweight="bold")

    leg_a = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f77b4", markeredgecolor="#111", markersize=7.5, label="Tàrrega West / Erfurt-ME-linked (≥345k)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#d95f02", markeredgecolor="#111", markersize=7.5, label="Tàrrega Iberian core (≥664k)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#e6ab02", markeredgecolor="#555", markersize=6.0, label="Low-cov Iberian-leaning (77–103k)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#7f7f7f", markeredgecolor="#555", markersize=6.0, label="Low-cov intermediate (111–210k)"),
    ]
    ax1.legend(handles=leg_a, loc="upper left", frameon=True, facecolor="white", framealpha=0.88, edgecolor="#cccccc", fontsize=7.4)

    # --- Panel B & C: 7 Imputed Burials — Individual qpAdm + Mean ancIBD to Erfurt_ME_core ---
    ind_order = ["ROQ7", "ROQ4", "ROQ1", "ROQ5", "ROQ2", "ROQ3", "ROQ13"]
    yy = np.arange(len(ind_order))[::-1]
    c_lev, c_ibe, c_gua = "#d55e00", "#0072b2", "#e69f00"

    for i, rq in enumerate(ind_order):
        y = yy[i]
        r = s4_qpa[(s4_qpa["target"] == f"IND_{rq}") & (s4_qpa["model_name"] == "IND_3way_LevIbeGua") & (s4_qpa["snp_mode"] == "all")].iloc[0]
        w1, w2, w3 = float(r["w1"]) * 100, float(r["w2"]) * 100, float(r["w3"]) * 100
        ax2.barh(y, w1, left=0, height=0.62, color=c_lev, edgecolor="white", lw=0.7)
        ax2.barh(y, w2, left=w1, height=0.62, color=c_ibe, edgecolor="white", lw=0.7)
        ax2.barh(y, w3, left=w1 + w2, height=0.62, color=c_gua, edgecolor="white", lw=0.7)
        ax2.text(w1 / 2, y, f"{w1:.0f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        ax2.text(w1 + w2 / 2, y, f"{w2:.0f}%", ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
        if w3 >= 5.5:
            ax2.text(w1 + w2 + w3 / 2, y, f"{w3:.0f}%", ha="center", va="center", color="#111", fontsize=7.6, fontweight="bold")

        # Panel C: Mean ancIBD >= 8 cM to Erfurt_ME_core (excluding I14852!)
        ibd_me = s3_ibd[((s3_ibd["iid1"] == rq) & (s3_ibd["cohort2"] == "Erfurt_ME") & (~s3_ibd["iid2"].str.startswith("I14852"))) |
                        ((s3_ibd["iid2"] == rq) & (s3_ibd["cohort1"] == "Erfurt_ME") & (~s3_ibd["iid1"].str.startswith("I14852")))]
        m_ibd = float(ibd_me["sum_ibd1_ge8"].mean())
        bcol = "#1f77b4" if rq in ("ROQ7", "ROQ4", "ROQ1", "ROQ5") else "#d95f02"
        ax3.barh(y, m_ibd, height=0.62, color=bcol, alpha=0.88, edgecolor="#222222", lw=0.7)
        ax3.text(m_ibd + 0.8, y, f"{m_ibd:.1f} cM", va="center", ha="left", fontsize=8.1, color="#111111",
                 fontweight="bold" if m_ibd >= 9.5 else "normal")

    ax2.axhline(2.5, color="#333333", ls="--", lw=1.0)
    ax3.axhline(2.5, color="#333333", ls="--", lw=1.0)
    ax2.set_yticks(yy)
    ax2.set_yticklabels(ind_order, fontsize=8.8, fontweight="bold")
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("Individual qpAdm (Lev / Ibe / Gua, %)")
    ax2.set_title("B. Individual qpAdm (All p > 0.05)", pad=10)
    leg_b = [
        mpatches.Patch(color=c_lev, label="Levantine"),
        mpatches.Patch(color=c_ibe, label="Iberian (Spain_LA)"),
        mpatches.Patch(color=c_gua, label="North Afr. (Guanche)"),
    ]
    ax2.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False, fontsize=7.6)

    plt.setp(ax3.get_yticklabels(), visible=False)
    ax3.set_xlim(0, 46)
    ax3.set_xlabel("Mean ancIBD to Erfurt-ME core (cM)")
    ax3.set_title("C. Erfurt-ME Core IBD\n(excl. I14852)", pad=10)

    fig.savefig(FIG / "fig3_tarrega_all11_classification.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig3_tarrega_all11_classification.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig3_tarrega_all11_classification.{pdf,png}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
