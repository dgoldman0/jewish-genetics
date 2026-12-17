"""Generate clean vector (PDF) and raster (PNG) figures for 01_within_cohort_standing."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
})

COL_TAR = "#2b6cb0"
COL_ME = "#2f855a"
COL_EU = "#718096"
COL_NOR = "#b7791f"
COL_ROQ7 = "#c53030"
COL_I14852 = "#805ad5"

BEST_ME = {
    "I13867.AG", "I14852.AG.TW", "I14736.AG", "I13864.AG", "I14741.AG.TW",
    "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG",
    "I13870.AG", "I13861.AG", "I14739.AG",
}


def load_tsv(name: str) -> list[dict]:
    with (OUT / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def make_fig1():
    ds_rows = load_tsv("downsampled_aj272_ibd.tsv")
    f4_rows = load_tsv("f4_ancient_axes.tsv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4), gridspec_kw={"width_ratios": [1.05, 1.0]})

    # --- Panel A: Downsampled 50k 272-Ashkenazi IBD ---
    sub50 = [r for r in ds_rows if r["mode"] == "ds_50k"]
    tar50 = sorted([r for r in sub50 if r["subgroup"] == "Tarrega_1348"], key=lambda r: float(r["all_cm_per_aj_mean"]))
    me50 = sorted(
        [r for r in sub50 if r["subgroup"] == "Erfurt_ME" and r["genetic_id"] in (BEST_ME | {"I14852.TW"})],
        key=lambda r: float(r["all_cm_per_aj_mean"]),
    )
    items = tar50 + [None] + me50
    y_pos = np.arange(len(items))

    for y, r in zip(y_pos, items):
        if r is None:
            continue
        val = float(r["all_cm_per_aj_mean"])
        sd = float(r["all_cm_per_aj_sd"])
        pval = float(r["prim_cm_per_aj_mean"])
        if r["indiv_id"] == "ROQ7":
            col = COL_ROQ7
        elif r["indiv_id"] == "I14852":
            col = COL_I14852
        elif r["subgroup"] == "Tarrega_1348":
            col = COL_TAR
        else:
            col = COL_ME
        ax1.barh(y, val, xerr=sd, height=0.68, color=col, alpha=0.86, edgecolor="white", linewidth=0.5, capsize=2.5, error_kw={"lw": 1.0, "ecolor": "#2d3748"})
        ax1.barh(y, pval, height=0.68, color="black", alpha=0.18)

    # Vertical reference line at ROQ7 / I14852 convergence (1.29 cM/AJ)
    roq7_v = float([r for r in tar50 if r["indiv_id"] == "ROQ7"][0]["all_cm_per_aj_mean"])
    ax1.axvline(roq7_v, color="#4a5568", linestyle="--", linewidth=1.0, alpha=0.75)
    ax1.text(roq7_v + 0.08, 0.3, f"ROQ7 = {roq7_v:.2f}\nI14852.AG.TW = 1.29", fontsize=8.0, color="#2d3748", va="bottom", bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cbd5e0", alpha=0.92))

    # Divider line between cohorts
    sep_y = len(tar50)
    ax1.axhline(sep_y, color="#a0aec0", linestyle=":", linewidth=0.9)
    ax1.text(5.85, len(tar50) - 1.0, "1348 CE Tàrrega", fontsize=8.5, fontweight="bold", color=COL_TAR, ha="right")
    ax1.text(5.85, sep_y + 1.0, "14th-c. Erfurt-ME", fontsize=8.5, fontweight="bold", color=COL_ME, ha="right")

    def clean_lbl(r, keep_ag_for_52=False):
        if r is None:
            return ""
        g = r["genetic_id"]
        if g.endswith(".AG.TW"):
            return g[:-6] + " (AG.TW)"
        if g.endswith(".TW"):
            return g[:-3] + " (TW)"
        if g.endswith(".AG"):
            return g[:-3] + (" (AG)" if (keep_ag_for_52 and r["indiv_id"] == "I14852") else "")
        return g

    ylabels = [clean_lbl(r) for r in items]
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(ylabels)
    for tick, r in zip(ax1.get_yticklabels(), items):
        if r is not None and r["indiv_id"] in ("ROQ7", "I14852"):
            tick.set_fontweight("bold")
            tick.set_color(COL_ROQ7 if r["indiv_id"] == "ROQ7" else COL_I14852)
    ax1.set_xlabel("Mean total IBD per modern Ashkenazi control (cM/AJ, 50k LD SNPs)")
    ax1.set_xlim(0, 6.0)
    ax1.set_title("A. Coverage-Matched 272-Ashkenazi IBD (50k LD SNPs, 5 seeds)")
    ax1.grid(axis="x", alpha=0.25, linestyle="-")

    # --- Panel B: LOO f4(CEU, X; Erfurt-ME_excl_I14852, Tarrega_excl_ROQ7) ---
    loo = [r for r in f4_rows if r["test"] == "LOO_Tarrega_over_ErfurtME"]
    tar_f4 = sorted(
        [r for r in loo if r["site"] == "Tarrega" and r["subgroup"] != "Cohort" and int(r["snps_2m"]) >= 200_000],
        key=lambda r: float(r["all_f4"]),
    )
    me_f4 = sorted(
        [r for r in loo if r["genetic_id"] in (BEST_ME | {"I14852.TW", "I14852.AG"})],
        key=lambda r: float(r["all_f4"]),
    )
    items2 = me_f4 + [None] + tar_f4
    y2 = np.arange(len(items2))

    ax2.axvline(0.0, color="#4a5568", linestyle="--", linewidth=1.0, alpha=0.75)
    for y, r in zip(y2, items2):
        if r is None:
            continue
        ea, sa = float(r["all_f4"]) * 1000.0, float(r["all_se"]) * 1000.0
        et, st = float(r["tv_f4"]) * 1000.0, float(r["tv_se"]) * 1000.0
        if r["indiv_id"] == "ROQ7":
            col = COL_ROQ7
        elif r["indiv_id"] == "I14852":
            col = COL_I14852
        elif r["site"] == "Tarrega":
            col = COL_TAR
        else:
            col = COL_ME
        ax2.errorbar(ea, y + 0.14, xerr=sa, fmt="o", color=col, markersize=5.2, elinewidth=1.2, capsize=2.2, zorder=4)
        ax2.errorbar(et, y - 0.14, xerr=st, fmt="s", color=col, mfc="white", markersize=4.6, elinewidth=1.0, capsize=2.0, alpha=0.88, zorder=3)

    ax2.axhline(len(me_f4), color="#a0aec0", linestyle=":", linewidth=0.9)
    ax2.text(-1.96, len(items2) - 0.7, "← Erfurt-ME pull", fontsize=8.4, color=COL_ME, fontweight="bold", va="center")
    ax2.text(1.56, len(me_f4) - 0.9, "Tàrrega pull →", fontsize=8.4, color=COL_TAR, fontweight="bold", ha="right", va="center")

    ylabels2 = [clean_lbl(r, keep_ag_for_52=True) for r in items2]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(ylabels2)
    for tick, r in zip(ax2.get_yticklabels(), items2):
        if r is not None and r["indiv_id"] in ("ROQ7", "I14852"):
            tick.set_fontweight("bold")
            tick.set_color(COL_ROQ7 if r["indiv_id"] == "ROQ7" else COL_I14852)

    # Legend for All vs TV markers
    ax2.plot([], [], "o", color="#2d3748", label="All SNPs (±1 SE)")
    ax2.plot([], [], "s", color="#2d3748", mfc="white", label="Transversions (±1 SE)")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax2.set_xlabel(r"$f_4(\mathrm{CEU}, X;\ \mathrm{Erfurt\text{-}ME}_{\mathrm{excl}},\ \mathrm{T\grave{a}rrega}_{\mathrm{excl}}) \times 10^3$")
    ax2.set_xlim(-2.05, 1.65)
    ax2.set_title("B. Leave-One-Out Affinity: Erfurt-ME vs. Tàrrega")
    ax2.grid(axis="x", alpha=0.25, linestyle="-")

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG / "fig1_mirror_standing.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_mirror_standing.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    pca_rows = load_tsv("pca_med_jewish.tsv")
    p0_rows = load_tsv("p0_centrality.tsv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.3), gridspec_kw={"width_ratios": [1.12, 1.0]})

    # --- Panel A: Projected med_jewish PCA (PC1 vs PC3) ---
    mod_by_pop = defaultdict(list)
    for r in pca_rows:
        if r["sample_type"] == "modern":
            mod_by_pop[r["group"]].append((float(r["PC1"]), float(r["PC3"])))

    mod_show = [
        ("FranceJewF", "French AJ", "#4a5568", (0, 6)),
        ("Ashkenazi_West", "West AJ", "#4a5568", (-26, 6)),
        ("Ashkenazi_East", "East AJ", "#4a5568", (8, -11)),
        ("ItalyJew", "Italian J.", "#4a5568", (7, 4)),
        ("Sephardic_Jews", "Sephardic J.", "#4a5568", (7, -3)),
        ("Morocco_Jews", "Moroccan J.", "#4a5568", (7, -2)),
        ("AlgeriaJew", "Algerian J.", "#718096", (6, -3)),
        ("TunisiaJew", "Tunisian J.", "#718096", (6, 2)),
        ("Sicily", "Sicily", "#a0aec0", (-26, -12)),
        ("ItalyAbruzzo", "S. Italy", "#a0aec0", (-22, 6)),
        ("Spaniards", "Spaniards", "#a0aec0", (-14, 7)),
        ("Lebanese", "Lebanese", "#a0aec0", (-22, -11)),
    ]
    for pop, lbl, col, (dx, dy) in mod_show:
        pts = np.array(mod_by_pop[pop])
        ax1.scatter(pts[:, 0], pts[:, 1], s=14, color="#cbd5e0", alpha=0.55, edgecolors="none", zorder=1)
        mx, my = pts[:, 0].mean(), pts[:, 1].mean()
        ax1.scatter([mx], [my], s=36, marker="D", color=col, alpha=0.85, zorder=2)
        ax1.annotate(lbl, (mx, my), xytext=(dx, dy), textcoords="offset points", fontsize=7.8, color=col, fontweight="semibold" if "J." in lbl or "AJ" in lbl else "normal")

    # Ancient projected (all_snps, >=30k)
    anc = [r for r in pca_rows if r["sample_type"] == "ancient_projected" and r["proj_mode"] == "all_snps" and int(r["n_snps_used"]) >= 30_000]
    eu_best = {"I14738.SG", "I14740.SG", "I14847.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG"}
    nor_best = {"SB604.SG", "SB605.SG", "SB676.SG"}

    # Plot groups
    def pts_for(pred):
        return [(r["genetic_id"], float(r["PC1"]), float(r["PC3"])) for r in anc if pred(r)]

    eu_pts = pts_for(lambda r: r["genetic_id"] in eu_best)
    me_pts = pts_for(lambda r: r["genetic_id"] in BEST_ME and r["indiv_id"] != "I14852")
    tar_pts = pts_for(lambda r: r["site"] == "Tarrega" and r["indiv_id"] != "ROQ7")
    nor_pts = pts_for(lambda r: r["genetic_id"] in nor_best)

    ax1.scatter([p[1] for p in eu_pts], [p[2] for p in eu_pts], s=36, marker="^", color=COL_EU, alpha=0.80, label="Erfurt-EU (n=11)", zorder=3)
    ax1.scatter([p[1] for p in nor_pts], [p[2] for p in nor_pts], s=42, marker="P", color=COL_NOR, alpha=0.90, label="1190 CE Norwich (n=3)", zorder=3)
    ax1.scatter([p[1] for p in me_pts], [p[2] for p in me_pts], s=46, marker="o", color=COL_ME, alpha=0.88, edgecolors="white", lw=0.5, label="Erfurt-ME peers (n=12)", zorder=4)
    ax1.scatter([p[1] for p in tar_pts], [p[2] for p in tar_pts], s=48, marker="s", color=COL_TAR, alpha=0.88, edgecolors="white", lw=0.5, label="Tàrrega peers (n=7)", zorder=4)

    # Highlight ROQ7 & I14852
    r7 = [r for r in anc if r["genetic_id"] == "ROQ7"][0]
    i52 = [r for r in anc if r["genetic_id"] == "I14852.AG.TW"][0]
    i52t = [r for r in anc if r["genetic_id"] == "I14852.TW"][0]
    r4 = [r for r in anc if r["genetic_id"] == "ROQ4"][0]

    ax1.scatter([float(r7["PC1"])], [float(r7["PC3"])], s=115, marker="*", color=COL_ROQ7, edgecolors="black", lw=0.7, label="ROQ7 (Tàrrega)", zorder=6)
    ax1.scatter([float(i52["PC1"])], [float(i52["PC3"])], s=105, marker="*", color=COL_I14852, edgecolors="black", lw=0.7, label="I14852.AG.TW (Erfurt-ME)", zorder=6)
    ax1.scatter([float(i52t["PC1"])], [float(i52t["PC3"])], s=38, marker="o", color=COL_I14852, alpha=0.7, zorder=5)
    ax1.plot([float(r7["PC1"]), float(i52["PC1"])], [float(r7["PC3"]), float(i52["PC3"])], color="#2d3748", ls="--", lw=1.0, alpha=0.7, zorder=5)

    ax1.annotate("ROQ7", (float(r7["PC1"]), float(r7["PC3"])), xytext=(8, 4), textcoords="offset points", fontsize=8.8, fontweight="bold", color=COL_ROQ7)
    ax1.annotate("I14852", (float(i52["PC1"]), float(i52["PC3"])), xytext=(-46, -2), textcoords="offset points", fontsize=8.8, fontweight="bold", color=COL_I14852)
    ax1.annotate("ROQ4", (float(r4["PC1"]), float(r4["PC3"])), xytext=(7, -10), textcoords="offset points", fontsize=7.8, color=COL_TAR)

    ax1.set_xlim(-38, 33)
    ax1.set_ylim(-14, 59)
    ax1.set_xlabel("PC1 (European ← → Levantine / North African)")
    ax1.set_ylabel("PC3 (Non-Jewish / Sephardic ← → Western Ashkenazi drift)")
    ax1.set_title("A. Projected Med-Jewish PCA: Founder-Drift Axis (PC3)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=1)
    ax1.grid(alpha=0.22)

    # --- Panel B: Within-cemetery vs Cross-cemetery P0_tv centrality ---
    p0_tar = [r for r in p0_rows if r["subgroup"] == "Tarrega_1348" and int(r["snps_2m"]) >= 200_000]
    p0_me = [r for r in p0_rows if r["genetic_id"] in (BEST_ME | {"I14852.AG", "I14852.TW"})]

    # X = own-cohort mean P0_tv, Y = other-cohort mean P0_tv (Tarrega->ErfurtME_excl; ErfurtME->Tarrega_excl)
    for r in p0_tar:
        x = float(r["own_group_mean_p0_tv"])
        y = float(r["mean_p0_tv_to_ErfurtME_excl"])
        is_r7 = r["indiv_id"] == "ROQ7"
        ax2.scatter([x], [y], s=115 if is_r7 else 48, marker="*" if is_r7 else "s",
                    color=COL_ROQ7 if is_r7 else COL_TAR, edgecolors="black" if is_r7 else "white", lw=0.7 if is_r7 else 0.5, zorder=6 if is_r7 else 4)
        if is_r7:
            ax2.annotate("ROQ7", (x, y), xytext=(-34, -13), textcoords="offset points", fontsize=8.8, fontweight="bold", color=COL_ROQ7)
        elif r["genetic_id"] in ("ROQ2", "ROQ4", "ROQ13"):
            off = {"ROQ2": (-6, 7), "ROQ4": (7, -4), "ROQ13": (-18, -13)}[r["genetic_id"]]
            ax2.annotate(r["genetic_id"], (x, y), xytext=off, textcoords="offset points", fontsize=7.8, color=COL_TAR)

    for r in p0_me:
        x = float(r["own_group_mean_p0_tv"])
        y = float(r["mean_p0_tv_to_Tarrega_excl"])
        is_52 = r["indiv_id"] == "I14852"
        if is_52 and r["genetic_id"] != "I14852.AG.TW":
            ax2.scatter([x], [y], s=36, marker="o", color=COL_I14852, alpha=0.6, zorder=4)
            lbl = "I14852.AG" if r["genetic_id"] == "I14852.AG" else "I14852.TW"
            off = (-56, -3) if lbl == "I14852.AG" else (7, -3)
            ax2.annotate(lbl, (x, y), xytext=off, textcoords="offset points", fontsize=7.6, color=COL_I14852)
            continue
        ax2.scatter([x], [y], s=110 if is_52 else 46, marker="*" if is_52 else "o",
                    color=COL_I14852 if is_52 else COL_ME, edgecolors="black" if is_52 else "white", lw=0.7 if is_52 else 0.5, zorder=6 if is_52 else 4)
        if is_52:
            ax2.annotate("I14852.AG.TW", (x, y), xytext=(-68, -13), textcoords="offset points", fontsize=8.6, fontweight="bold", color=COL_I14852)
        elif r["genetic_id"] in ("I14903.AG", "I13863.AG.TW"):
            off = {"I14903.AG": (6, -4), "I13863.AG.TW": (-48, 7)}[r["genetic_id"]]
            ax2.annotate(r["indiv_id"], (x, y), xytext=off, textcoords="offset points", fontsize=7.8, color=COL_ME)

    lo, hi = 0.974, 1.013
    ax2.plot([lo, hi], [lo, hi], color="#4a5568", ls="--", lw=1.0, alpha=0.8)
    ax2.fill_between([lo, hi], [lo, hi], [lo, lo], color="#edf2f7", alpha=0.45, zorder=0)
    ax2.text(0.9755, 1.0105, "Closer to own cohort", fontsize=8.2, color="#4a5568", style="italic")
    ax2.text(1.0115, 0.9765, "Closer to OTHER cohort\n(excl. relative pair)", fontsize=8.2, color="#2d3748", style="italic", ha="right")

    ax2.scatter([], [], s=48, marker="s", color=COL_TAR, label="Tàrrega peers (vs. Erfurt-ME)")
    ax2.scatter([], [], s=46, marker="o", color=COL_ME, label="Erfurt-ME peers (vs. Tàrrega)")
    ax2.scatter([], [], s=100, marker="*", color=COL_ROQ7, edgecolors="black", lw=0.6, label="ROQ7")
    ax2.scatter([], [], s=100, marker="*", color=COL_I14852, edgecolors="black", lw=0.6, label="I14852 (AG.TW / TW / AG)")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.9)
    ax2.set_xlim(lo, hi)
    ax2.set_ylim(lo, hi)
    ax2.set_xlabel("Mean transversion mismatch to OWN cohort (P0_tv)")
    ax2.set_ylabel("Mean transversion mismatch to OTHER cohort (P0_tv)")
    ax2.set_title("B. Within-Cohort vs. Cross-Cohort Transversion Distance")
    ax2.grid(alpha=0.22)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG / "fig2_pca_and_centrality.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_pca_and_centrality.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated fig1_mirror_standing and fig2_pca_and_centrality cleanly.")
