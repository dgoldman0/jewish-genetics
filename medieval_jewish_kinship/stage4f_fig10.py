#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4f Figure 10:
Visualizes (A) modern carrier survival frequencies across 299 Ashkenazi Jewish
genomes (GH272 + Behar 2013 AJ/French Jewish) vs. 1,659 non-Jewish worldwide
controls for all 9 verified medieval founder hubs (full-core intact and >=5 cM
post-recombination sub-tracts), (B) medieval multi-carrier prevalence vs. modern
Ashkenazi survival highlighting post-1349 bottleneck drift variance, and (C) 1 Mb
diploid opposite-homozygote continuity profiles for living carriers across three
flagship cross-site hubs (chr4p Homolog B, chr4p Distal, and chr14 14.2 cM).

Outputs:
  - figures/fig10_stage4f_modern_hub_survival.pdf
  - figures/fig10_stage4f_modern_hub_survival.png
"""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


def parse_kn(s: str) -> tuple[int, int]:
    a, b = str(s).split("/")
    return int(a), int(b)


def main() -> None:
    sdf = pd.read_csv(OUT / "stage4f_hub_survival_summary.tsv", sep="\t")
    fl = pd.read_csv(OUT / "stage4f_carrier_flank_continuity.tsv", sep="\t")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
    })

    hub_meta = {
        "H_chr4p_A": ("chr4p Homolog A (9.2 cM)\nErfurt-ME (3) + ROQ7", 4, "ME_cross"),
        "H_chr18_MEEU": ("chr18q Quartet+1 (6.2 cM)\nErfurt-ME (4) + EU (1)", 5, "ME_EU"),
        "H_chr4p_D": ("chr4p Distal (13.6 cM)\nErfurt-ME (3) + ROQ1/4", 5, "ME_cross"),
        "H_chr14": ("chr14 Hidden Trio (14.2 cM)\nErfurt-ME (2) + ROQ7", 3, "ME_cross"),
        "H_chr4p_B": ("chr4p Homolog B (5.9 cM)\nErf-ME (2)+ROQ2+SB676", 4, "ME_3site"),
        "H_chr9_anchor": ("chr9 Anchor (8.9 cM)\nSlovakia 800CE + Erf-EU", 2, "EU_anc"),
        "H_chr10": ("chr10 Benchmark (16.4 cM)\nErfurt-EU (2) + ROQ4", 3, "EU_cross"),
        "H_chr12": ("chr12 3-Site (8.6 cM)\nI14852 + ROQ4/7 + SB676", 4, "ME_3site"),
        "H_chr22_Erf": ("chr22 Erfurt-EU (18.8 cM)\nI13862 + I13866 + I14847", 3, "EU_only"),
    }

    sdf["aj_f_k"] = [parse_kn(x)[0] for x in sdf["AJ_full"]]
    sdf["aj_s_k"] = [parse_kn(x)[0] for x in sdf["AJ_sub5"]]
    sdf["nj_s_k"] = [parse_kn(x)[0] for x in sdf["nj_all_sub5"]]
    sdf["aj_f_pct"] = 100.0 * sdf["aj_f_k"] / 299.0
    sdf["aj_s_pct"] = 100.0 * sdf["aj_s_k"] / 299.0
    sdf["nj_s_pct"] = 100.0 * sdf["nj_s_k"] / 1659.0
    sdf = sdf.sort_values(["aj_s_pct", "aj_f_pct"], ascending=[True, True]).reset_index(drop=True)

    fig = plt.figure(figsize=(13.6, 9.8), dpi=220)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 0.95], hspace=0.35, wspace=0.26,
                           left=0.145, right=0.975, top=0.925, bottom=0.065)

    # ------------------------------------------------------------------
    # Panel A: Horizontal survival bars (AJ n=299 vs Non-Jewish n=1,659)
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    y = np.arange(len(sdf))
    axA.barh(y, sdf["aj_f_pct"], height=0.58, color="#1b4965", edgecolor="#0b2230", lw=0.6,
             label="Ashkenazi full-core intact (<1% incomp, n=299)")
    axA.barh(y, sdf["aj_s_pct"] - sdf["aj_f_pct"], left=sdf["aj_f_pct"], height=0.58,
             color="#62b6cb", edgecolor="#1b4965", lw=0.6,
             label="Ashkenazi >=5.0 cM post-recomb. sub-tract (n=299)")
    axA.scatter(sdf["nj_s_pct"], y, marker="D", s=34, color="#c1121f", edgecolor="white",
                lw=0.6, zorder=5, label="Non-Jewish worldwide >=5.0 cM (n=1,659)")

    for i, r in sdf.iterrows():
        p_val = float(r["fisher_p_aj_vs_nj_sub5"])
        p_txt = f"p={p_val:.1e}" if p_val < 0.01 else f"p={p_val:.2f}"
        lbl_r = f"{r['aj_s_k']}/299 ({r['aj_s_pct']:.1f}%) vs {r['nj_s_k']}/1659 | {p_txt}"
        axA.text(max(r["aj_s_pct"], r["nj_s_pct"]) + 0.25, i, lbl_r,
                 va="center", ha="left", fontsize=6.5, color="#1f2937")

    axA.set_yticks(y)
    axA.set_yticklabels([hub_meta[h][0] for h in sdf["hub_id"]], fontsize=7.0)
    axA.set_xlim(0, 14.2)
    axA.set_xlabel("Modern carrier frequency (%)")
    axA.set_title("A. Modern Survival Across 299 Ashkenazi vs. 1,659 Non-Jews", loc="left")
    axA.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.7)

    # ------------------------------------------------------------------
    # Panel B: Medieval Carrier Prevalence vs. Modern AJ Survival
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    cat_style = {
        "ME_cross": ("#1b4965", "o", "Erfurt-ME + Tarrega_West"),
        "ME_3site": ("#2a9d8f", "s", "3-Site (Norwich + Tarrega + Erfurt-ME)"),
        "ME_EU": ("#7209b7", "D", "Erfurt-ME + Erfurt-EU"),
        "EU_cross": ("#e09f3e", "^", "Erfurt-EU (+ Tarrega / Slovakia)"),
        "EU_anc": ("#e09f3e", "^", None),
        "EU_only": ("#e09f3e", "^", None),
    }
    seen_leg = set()
    # Slight deterministic x-jitter so overlapping carrier counts separate cleanly
    x_jit = {
        "H_chr4p_A": -0.07, "H_chr4p_B": 0.08, "H_chr12": 0.00,
        "H_chr4p_D": -0.07, "H_chr18_MEEU": 0.07,
        "H_chr14": -0.08, "H_chr10": 0.00, "H_chr22_Erf": 0.09,
        "H_chr9_anchor": 0.0,
    }
    ann_B = {
        "H_chr4p_A": ("H_chr4p_A\n(8.4%)", (-12, 12), "right"),
        "H_chr18_MEEU": ("H_chr18_MEEU\n(7.7%)", (-10, 10), "right"),
        "H_chr4p_D": ("H_chr4p_D\n(6.0%)", (-12, -10), "right"),
        "H_chr14": ("H_chr14 (6.0%)\n+Seph/Yem sub", (10, 8), "left"),
        "H_chr4p_B": ("H_chr4p_B 3-site\n(3.0%)", (10, 4), "left"),
        "H_chr9_anchor": ("H_chr9 (0.7%)\n+Belarus sub", (8, 22), "left"),
        "H_chr10": ("H_chr10\n(0.7%)", (0, 48), "center"),
        "H_chr12": ("H_chr12 3-site\n(0/299, drifted)", (10, 10), "left"),
        "H_chr22_Erf": ("H_chr22_Erf\n(0/299)", (10, 12), "left"),
    }
    for _, r in sdf.iterrows():
        h = r["hub_id"]
        _, n_med, cat = hub_meta[h]
        col, mk, leg_lbl = cat_style[cat]
        lo, hi = wilson_ci(int(r["aj_s_k"]), 299)
        xv = n_med + x_jit[h]
        yv = float(r["aj_s_pct"])
        axB.errorbar(xv, yv, yerr=[[yv - 100 * lo], [100 * hi - yv]],
                     fmt="none", ecolor=col, elinewidth=1.0, capsize=2.5, alpha=0.75, zorder=2)
        lbl_use = leg_lbl if (leg_lbl and leg_lbl not in seen_leg) else None
        if lbl_use:
            seen_leg.add(lbl_use)
        axB.scatter(xv, yv, s=68, c=col, marker=mk, edgecolors="#111827", lw=0.7, zorder=4, label=lbl_use)
        txt, (dx, dy), ha = ann_B[h]
        axB.annotate(txt, xy=(xv, yv), xytext=(dx, dy), textcoords="offset points",
                     fontsize=6.6, color="#111827", ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color="#777777", lw=0.55))

    axB.set_xlim(1.55, 5.45)
    axB.set_xticks([2, 3, 4, 5])
    axB.set_ylim(-0.6, 12.6)
    axB.set_xlabel("Independent medieval carriers (Erfurt + Tarrega + Norwich)")
    axB.set_ylabel("Modern Ashkenazi >=5.0 cM carrier rate (% +/- 95% Wilson CI)")
    axB.set_title("B. Post-1349 Bottleneck Drift Across 9 Medieval Hubs", loc="left")
    axB.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.7)

    # ------------------------------------------------------------------
    # Panel C (Bottom): 1 Mb Diploid Opposite-Homozygote Continuity Heatmaps
    # ------------------------------------------------------------------
    gsC = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1, :], width_ratios=[1.0, 1.12, 1.38], wspace=0.46)

    def plot_flank_panel(ax, hub_id: str, samples: list[tuple[str, str]],
                         core_lo_mb: float, core_hi_mb: float, title: str):
        sub = fl[fl["hub_id"] == hub_id].copy()
        mbs = sorted(sub["mb_start"].unique())
        mb_to_c = {m: i for i, m in enumerate(mbs)}
        f1, f2, f3 = sub["f1_id"].iloc[0], sub["f2_id"].iloc[0], sub["f3_id"].iloc[0]
        rows_mat = []
        row_labels = []
        for sid, slbl in samples:
            g = sub[sub["sample_id"] == sid]
            for fi, fn in ((1, f1), (2, f2), (3, f3)):
                vec = np.full(len(mbs), np.nan)
                for r in g.itertuples(index=False):
                    n_v = getattr(r, f"f{fi}_n")
                    o_v = getattr(r, f"f{fi}_opp")
                    if n_v >= 10:
                        vec[mb_to_c[int(r.mb_start)]] = 100.0 * o_v / n_v
                rows_mat.append(vec)
                short_fn = fn.replace(".AG.TW", "").replace(".AG", "")
                row_labels.append(f"{slbl} | {short_fn}")
        mat = np.array(rows_mat)
        cmap = plt.cm.RdYlGn_r.copy()
        cmap.set_bad("#e5e7eb")
        im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0.0, vmax=10.0, interpolation="nearest")
        for s_i in range(1, len(samples)):
            ax.axhline(s_i * 3 - 0.5, color="#111827", lw=1.3)
        c_left = core_lo_mb - mbs[0] - 0.5
        c_right = core_hi_mb - mbs[0] - 0.5
        ax.axvline(c_left, color="#f8fafc", lw=1.6, ls="--")
        ax.axvline(c_right, color="#f8fafc", lw=1.6, ls="--")
        for ri in range(mat.shape[0]):
            for ci in range(mat.shape[1]):
                if np.isfinite(mat[ri, ci]) and mat[ri, ci] == 0.0:
                    ax.text(ci, ri, "0", ha="center", va="center", fontsize=5.3, color="#ecfdf5", fontweight="bold")
        step_x = 2 if len(mbs) <= 16 else 3
        ticks = np.arange(0, len(mbs), step_x)
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(mbs[t]) for t in ticks], fontsize=7.0)
        ax.set_yticks(np.arange(len(row_labels)))
        ax.set_yticklabels(row_labels, fontsize=6.4)
        ax.set_xlabel(f"chr{int(sdf.loc[sdf['hub_id']==hub_id, 'chrom'].iloc[0])} position (Mb; dashed = core)", fontsize=7.6)
        ax.set_title(title, loc="left", fontsize=8.3)
        return im

    axC1 = fig.add_subplot(gsC[0, 0])
    plot_flank_panel(
        axC1, "H_chr4p_B",
        [("ashkenazy10w", "AJ-10w"), ("GH_258", "GH_258")],
        11.29, 15.96, "C1. chr4p Homolog B (3-Site + Flank)"
    )

    axC2 = fig.add_subplot(gsC[0, 1])
    plot_flank_panel(
        axC2, "H_chr4p_D",
        [("GH_182", "GH_182")],
        19.84, 29.42, "C2. chr4p Distal (13.6 cM Intact)"
    )

    axC3 = fig.add_subplot(gsC[0, 2])
    im3 = plot_flank_panel(
        axC3, "H_chr14",
        [("ashkenazy10e", "AJ-10e"), ("sephardic12bul", "Seph-Bul"), ("Yemen_Jew_11", "YemenJ")],
        43.93, 58.05, "C3. chr14 14.2 cM (AJ + Seph/Yem)"
    )
    cbar = fig.colorbar(im3, ax=axC3, fraction=0.04, pad=0.02)
    cbar.set_label("Diploid IBS0 (%)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.8)

    fig.suptitle(
        "Stage 4f: Modern Survival of Medieval Multi-Carrier Jewish Founder Haplotypes Across 2,146 Genomes",
        fontsize=11.0, fontweight="bold", y=0.972, color="#111827"
    )

    fig.savefig(FIG / "fig10_stage4f_modern_hub_survival.pdf")
    fig.savefig(FIG / "fig10_stage4f_modern_hub_survival.png", dpi=220)
    plt.close(fig)
    print("Saved Figure 10 PDF and PNG cleanly.")


if __name__ == "__main__":
    main()
