"""Generate clean vector (PDF) and raster (PNG) figures for 02_hap_roh_bottleneck."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)
STUDY1_OUT = HERE.parent / "01_within_cohort_standing" / "outputs"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.4,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
})

# Cohort colors matching 01_within_cohort_standing
COL_TAR = "#2b6cb0"
COL_ME = "#2f855a"
COL_EU = "#718096"
COL_NOR = "#b7791f"
COL_CTRL = "#a0aec0"
COL_ROQ7 = "#c53030"
COL_I14852 = "#805ad5"

# Ringbauer-style stacked ROH bin colors
BIN_COLORS = {
    "4_8": "#4c9be8",
    "8_12": "#2b6cb0",
    "12_20": "#ed8936",
    "ge20": "#c53030",
}


def load_tsv(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def clean_label(r: dict) -> str:
    gid = r["genetic_id"]
    if gid.endswith(".AG.TW"):
        return gid[:-6]
    if gid.endswith(".AG") or gid.endswith(".SG") or gid.endswith(".TW"):
        return gid[:-3]
    return gid


def make_fig1():
    roh = [r for r in load_tsv(OUT / "haproh_summary.tsv") if r["is_primary"] == "True"]
    ne_rows = load_tsv(OUT / "haproh_ne_estimates.tsv")

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(13.2, 8.2), gridspec_kw={"height_ratios": [1.55, 1.0]}
    )

    # --- Panel A: Stacked ROH barplot across all 44 primary genomes ---
    cohort_order = [
        ("Tarrega_1348", "1348 CE Tàrrega\n(n=7)", COL_TAR),
        ("Erfurt_ME", "14th-c. Erfurt-ME\n(n=13)", COL_ME),
        ("Erfurt_EU", "14th-c. Erfurt-EU\n(n=11)", COL_EU),
        ("Norwich_1190", "1190 CE\nNorwich (n=3)", COL_NOR),
        ("Medieval_Europe_Control", "Non-Jewish Medieval Europe\nControls (n=10)", "#4a5568"),
    ]

    bars = []
    group_spans = []
    x = 0.0
    for cname, clabel, ccol in cohort_order:
        sub = [r for r in roh if r["cohort"] == cname]
        sub.sort(key=lambda r: (-float(r["sum_roh_4_20"]), -float(r["sum_roh_ge4"]), r["genetic_id"]))
        start_x = x
        for r in sub:
            bars.append((x, r))
            x += 1.0
        group_spans.append((start_x, x - 1.0, clabel, ccol))
        x += 1.15  # visual gap between cohorts

    y_cap = 175.0
    for bx, r in bars:
        s48 = float(r["sum_roh_4_8"])
        s812 = float(r["sum_roh_8_12"])
        s1220 = float(r["sum_roh_12_20"])
        s20 = float(r["sum_roh_ge20"])
        tot = s48 + s812 + s1220 + s20

        # Subtle highlight column behind ROQ7 and I14852
        if r["indiv_id"] == "ROQ7":
            ax1.axvspan(bx - 0.46, bx + 0.46, color=COL_ROQ7, alpha=0.11, zorder=0)
        elif r["indiv_id"] == "I14852":
            ax1.axvspan(bx - 0.46, bx + 0.46, color=COL_I14852, alpha=0.11, zorder=0)

        bottom = 0.0
        for key, val in [("4_8", s48), ("8_12", s812), ("12_20", s1220), ("ge20", s20)]:
            if val <= 0 or bottom >= y_cap:
                continue
            draw_val = min(val, y_cap - bottom)
            ax1.bar(bx, draw_val, bottom=bottom, width=0.76, color=BIN_COLORS[key], edgecolor="white", linewidth=0.45, zorder=3)
            bottom += draw_val

        if tot > y_cap:
            ax1.text(bx, y_cap - 2.0, "//", ha="center", va="top", fontsize=9.5, fontweight="bold", color="white", zorder=5)
            ax1.annotate(
                f"355 cM\n(168+187)",
                xy=(bx, y_cap), xytext=(bx + 0.9, y_cap - 16),
                fontsize=7.4, fontweight="bold", color=COL_NOR,
                ha="left", va="top",
                arrowprops=dict(arrowstyle="-", color=COL_NOR, lw=0.8),
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=COL_NOR, lw=0.6, alpha=0.92),
                zorder=6,
            )

        if r["indiv_id"] == "ROQ7":
            ax1.annotate(
                f"ROQ7\n{tot:.1f} cM",
                xy=(bx, tot + 1.5), xytext=(bx + 0.1, tot + 32),
                ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=COL_ROQ7,
                arrowprops=dict(arrowstyle="->", color=COL_ROQ7, lw=1.0),
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=COL_ROQ7, lw=0.8, alpha=0.95),
                zorder=6,
            )
        elif r["indiv_id"] == "I14852":
            ax1.annotate(
                f"I14852\n{tot:.1f} cM",
                xy=(bx, tot + 1.5), xytext=(bx + 0.3, tot + 38),
                ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=COL_I14852,
                arrowprops=dict(arrowstyle="->", color=COL_I14852, lw=1.0),
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=COL_I14852, lw=0.8, alpha=0.95),
                zorder=6,
            )

    # Cohort separator lines & headers
    for i, (s_x, e_x, clabel, ccol) in enumerate(group_spans):
        mid = 0.5 * (s_x + e_x)
        ax1.text(mid, y_cap + 6.0, clabel, ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=ccol)
        if i > 0:
            prev_e = group_spans[i - 1][1]
            ax1.axvline(0.5 * (prev_e + s_x), color="#cbd5e0", ls=":", lw=1.0, zorder=1)

    ax1.set_xticks([b[0] for b in bars])
    ax1.set_xticklabels([clean_label(b[1]) for b in bars], rotation=60, ha="right", fontsize=7.5)
    for tick, (_, r) in zip(ax1.get_xticklabels(), bars):
        if r["indiv_id"] == "ROQ7":
            tick.set_fontweight("bold")
            tick.set_color(COL_ROQ7)
        elif r["indiv_id"] == "I14852":
            tick.set_fontweight("bold")
            tick.set_color(COL_I14852)

    ax1.set_xlim(-0.85, bars[-1][0] + 0.85)
    ax1.set_ylim(0, y_cap + 28)
    ax1.set_yticks([0, 25, 50, 75, 100, 125, 150, 175])
    ax1.set_ylabel("Sum of ROH ≥ 4 cM (cM)")
    ax1.set_title("A. Official hapROH Profiles Across Medieval Jewish and Non-Jewish European Assemblages", pad=28)
    ax1.grid(axis="y", alpha=0.25)

    # Legend cleanly placed above cohort headers (zero overlap)
    handles = [
        plt.Rectangle((0, 0), 1, 1, fc=BIN_COLORS["4_8"], label="4–8 cM"),
        plt.Rectangle((0, 0), 1, 1, fc=BIN_COLORS["8_12"], label="8–12 cM"),
        plt.Rectangle((0, 0), 1, 1, fc=BIN_COLORS["12_20"], label="12–20 cM"),
        plt.Rectangle((0, 0), 1, 1, fc=BIN_COLORS["ge20"], label="≥ 20 cM (recent consanguinity)"),
    ]
    ax1.legend(handles=handles, loc="lower center", ncol=4, frameon=True, framealpha=0.95, bbox_to_anchor=(0.5, 1.01))

    # --- Panel B: Diploid Ne MLEs with 95% profile-likelihood CIs (log scale) ---
    ne_map = {(r["group"], r["roh_window"]): r for r in ne_rows}
    show_groups = [
        ("Norwich_1190_3", "1190 CE Norwich (n=3)", COL_NOR),
        ("Erfurt_ME_excl_I14852_12", "Erfurt-ME excl. I14852 (n=12)", COL_ME),
        ("Erfurt_EU_all_11", "14th-c. Erfurt-EU (n=11)", COL_EU),
        ("Tarrega_all_7", "1348 CE Tàrrega (n=7)", COL_TAR),
        ("Single_I14852_AG_TW", "I14852 alone (n=1, 3 blocks)", COL_I14852),
        ("Single_ROQ7", "ROQ7 alone (n=1, 2 blocks)", COL_ROQ7),
        ("Medieval_Europe_Control_10", "Non-Jewish Medieval Europe (n=10)", "#4a5568"),
    ]
    y_pos = np.arange(len(show_groups))[::-1]
    for y, (gkey, glbl, gcol) in zip(y_pos, show_groups):
        r420 = ne_map[(gkey, "4_20cM")]
        r412 = ne_map[(gkey, "4_12cM")]
        m1, lo1, hi1 = float(r420["ne_diploid_mle"]), float(r420["ne_diploid_ci_lo"]), float(r420["ne_diploid_ci_hi"])
        m2, lo2, hi2 = float(r412["ne_diploid_mle"]), float(r412["ne_diploid_ci_lo"]), float(r412["ne_diploid_ci_hi"])

        ax2.errorbar(
            m1, y + 0.13, xerr=[[m1 - lo1], [hi1 - m1]],
            fmt="o", color=gcol, markersize=6.2, elinewidth=1.6, capsize=3.0, zorder=4,
        )
        ax2.errorbar(
            m2, y - 0.14, xerr=[[m2 - lo2], [hi2 - m2]],
            fmt="s", color=gcol, mfc="white", markersize=5.0, elinewidth=1.1, capsize=2.3, alpha=0.85, zorder=3,
        )
        ax2.text(
            hi1 * 1.12, y + 0.12,
            f"Ne = {int(round(m1)):,}  [{int(round(lo1)):,}–{int(round(hi1)):,}]",
            va="center", ha="left", fontsize=7.9,
            fontweight="bold" if gkey in ("Single_ROQ7", "Single_I14852_AG_TW", "Tarrega_all_7", "Erfurt_ME_excl_I14852_12") else "normal",
            color=gcol,
        )

    ax2.set_xscale("log")
    ax2.set_xlim(350, 1_450_000)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([g[1] for g in show_groups])
    for tick, (gkey, _, gcol) in zip(ax2.get_yticklabels(), show_groups):
        if gkey in ("Single_ROQ7", "Single_I14852_AG_TW"):
            tick.set_fontweight("bold")
            tick.set_color(gcol)
    ax2.axhline(1.5, color="#cbd5e0", ls=":", lw=0.9)
    ax2.axhline(3.5, color="#cbd5e0", ls=":", lw=0.9)
    ax2.plot([], [], "o", color="#2d3748", label="4–20 cM ROH window (primary MLE ± 95% profile CI)")
    ax2.plot([], [], "s", color="#2d3748", mfc="white", label="4–12 cM ROH window (sensitivity)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95)
    ax2.set_xlabel("Diploid Effective Population Size, Ne (log scale; haploid 2Ne / 2)")
    ax2.set_title("B. Maximum-Likelihood Effective Population Size Estimates (MLE_ROH_Ne)")
    ax2.grid(axis="x", which="both", alpha=0.22)

    fig.tight_layout(h_pad=2.0)
    fig.savefig(FIG / "fig1_haproh_stacked_bars.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_haproh_stacked_bars.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    roh = [r for r in load_tsv(OUT / "haproh_summary.tsv") if r["is_primary"] == "True"]
    ibd = [r for r in load_tsv(STUDY1_OUT / "downsampled_aj272_ibd.tsv") if r["mode"] == "ds_50k"]
    ds = load_tsv(OUT / "haproh_downsampled_sensitivity.tsv")

    ibd_map = {r["genetic_id"]: float(r["all_cm_per_aj_mean"]) for r in ibd}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.4), gridspec_kw={"width_ratios": [1.14, 1.0]})

    # --- Panel A: Joint 50k 272-AJ IBD vs 4-20 cM Founder ROH ---
    style = {
        "Tarrega_1348": (COL_TAR, "s", "1348 CE Tàrrega peers (n=5)"),
        "Erfurt_ME": (COL_ME, "o", "Erfurt-ME peers (n=7)"),
        "Erfurt_EU": (COL_EU, "^", "Erfurt-EU (n=11)"),
        "Norwich_1190": (COL_NOR, "P", "1190 CE Norwich (n=3)"),
    }
    plotted_lbls = set()
    r7_xy = None
    i52_xy = None

    for r in roh:
        gid = r["genetic_id"]
        if gid not in ibd_map:
            continue
        x = ibd_map[gid]
        y = float(r["sum_roh_4_20"])
        if r["indiv_id"] == "ROQ7":
            r7_xy = (x, y)
            continue
        if r["indiv_id"] == "I14852":
            i52_xy = (x, y)
            continue
        col, mk, lbl = style[r["cohort"]]
        ax1.scatter(
            [x], [y], s=52 if mk != "P" else 58, marker=mk, color=col,
            alpha=0.86, edgecolors="white", lw=0.5,
            label=lbl if lbl not in plotted_lbls else None, zorder=4,
        )
        plotted_lbls.add(lbl)

        # Selected peer labels placed cleanly
        peer_offsets = {
            "ROQ3": (6, 4),
            "ROQ4": (6, 3),
            "ROQ2": (6, -3),
            "ROQ5": (7, -3),
            "I14903.AG": (-46, -12),
            "I13863.AG.TW": (-48, 6),
            "I14736.AG": (7, -2),
            "I13866.AG": (7, -2),
            "SB604.SG": (7, -2),
            "SB605.SG": (7, 3),
        }
        if gid in peer_offsets:
            dx, dy = peer_offsets[gid]
            ax1.annotate(clean_label(r), (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7.6, color=col)

    # Highlight ROQ7 and I14852 and connect with vertical convergence line
    assert r7_xy is not None and i52_xy is not None
    ax1.plot([r7_xy[0], i52_xy[0]], [r7_xy[1], i52_xy[1]], color="#2d3748", ls="--", lw=1.2, alpha=0.75, zorder=5)
    ax1.scatter([r7_xy[0]], [r7_xy[1]], s=140, marker="*", color=COL_ROQ7, edgecolors="black", lw=0.75, label="ROQ7 (Tàrrega)", zorder=7)
    ax1.scatter([i52_xy[0]], [i52_xy[1]], s=135, marker="*", color=COL_I14852, edgecolors="black", lw=0.75, label="I14852.AG.TW (Erfurt-ME)", zorder=7)
    ax1.annotate("ROQ7 (12.1 cM)", r7_xy, xytext=(10, -8), textcoords="offset points", fontsize=8.4, fontweight="bold", color=COL_ROQ7)
    ax1.annotate("I14852 (26.9 cM)", i52_xy, xytext=(10, 4), textcoords="offset points", fontsize=8.4, fontweight="bold", color=COL_I14852)

    # Shaded Medieval European non-Jewish baseline band
    ax1.axhspan(0, 4.4, color="#cbd5e0", alpha=0.28, zorder=0)
    ax1.text(5.8, 7.2, "Non-Jewish Med. Europe baseline (9/10 ≤ 4.4 cM)", fontsize=7.4, color="#4a5568", ha="right", va="bottom", style="italic")

    ax1.set_xlim(-0.15, 5.95)
    ax1.set_ylim(-5, 178)
    ax1.set_xlabel("Coverage-matched 272-Ashkenazi IBD (cM/AJ, 50k LD SNPs)")
    ax1.set_ylabel("Founder-bottleneck ROH in 4–20 cM bin (cM)")
    ax1.set_title("A. Founder-Bottleneck ROH vs. Modern Ashkenazi IBD Sharing")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.8)
    ax1.grid(alpha=0.22)

    # --- Panel B: ROQ7-depth (273,311 SNPs) Coverage-Downsampling Validation ---
    max_v = 96.0
    ax2.plot([0, max_v], [0, max_v], color="#4a5568", ls="--", lw=1.0, alpha=0.8, label="1:1 perfect recovery", zorder=1)
    ax2.fill_between([0, max_v], [0, 0.85 * max_v], [0, 1.15 * max_v], color="#edf2f7", alpha=0.6, zorder=0, label="±15% band")

    ds_offsets = {
        "ROQ4": (8, -11),
        "ROQ2": (7, -10),
        "ROQ3": (8, 5),
        "I14852.AG.TW": (-48, 8),
        "I13867.AG": (-46, 3),
        "I14903.AG": (-46, -12),
        "I13863.AG.TW": (-52, 9),
        "I14738.SG": (8, -11),
        "SB605.SG": (8, -6),
    }
    col_map = {
        "Tarrega_1348": COL_TAR,
        "Erfurt_ME": COL_ME,
        "Erfurt_EU": COL_EU,
        "Norwich_1190": COL_NOR,
    }
    for r in ds:
        gid = r["genetic_id"]
        fx = float(r["full_sum_4_20"])
        dy = float(r["ds_sum_4_20_mean"])
        dsd = float(r["ds_sum_4_20_sd"])
        col = COL_I14852 if gid == "I14852.AG.TW" else col_map[r["cohort"]]
        mk = "*" if gid == "I14852.AG.TW" else "o"
        ms = 8.5 if gid == "I14852.AG.TW" else 5.8
        ax2.errorbar(fx, dy, yerr=dsd, fmt=mk, color=col, markersize=ms, elinewidth=1.2, capsize=2.6, zorder=4)
        ox, oy = ds_offsets.get(gid, (6, 4))
        lbl = gid.replace(".AG.TW", "").replace(".AG", "").replace(".SG", "")
        ax2.annotate(lbl, (fx, dy), xytext=(ox, oy), textcoords="offset points", fontsize=7.6, color=col,
                     fontweight="bold" if gid == "I14852.AG.TW" else "normal")

    # Mark ROQ7's observed 12.1 cM value on Y axis
    ax2.axhline(12.082, color=COL_ROQ7, ls=":", lw=1.1, alpha=0.85, zorder=2)
    ax2.text(94.0, 13.8, "ROQ7 observed at 273k SNPs (12.1 cM)", ha="right", va="bottom", fontsize=7.8, fontweight="bold", color=COL_ROQ7)

    # Summary stats callout
    ax2.text(
        4.0, 82.0,
        "9 benchmarks × 3 seeds at 273,311 SNPs\n"
        "Median 4–20 cM retention: 98.2%\n"
        "Mean 4–20 cM retention: 94.5%\n"
        "AADR >20 cM gate (n=33): r = 0.985",
        fontsize=7.8, color="#2d3748", va="top",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#cbd5e0", alpha=0.94),
    )

    ax2.set_xlim(0, max_v)
    ax2.set_ylim(0, max_v)
    ax2.set_xlabel("Full-coverage 4–20 cM ROH (cM)")
    ax2.set_ylabel("Downsampled to ROQ7 depth (273,311 SNPs) 4–20 cM ROH (cM, ±1 SD)")
    ax2.set_title("B. Coverage-Downsampling Validation at ROQ7 Depth")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.9)
    ax2.grid(alpha=0.22)

    fig.tight_layout(w_pad=2.4)
    fig.savefig(FIG / "fig2_roh_vs_ibd_and_validation.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_roh_vs_ibd_and_validation.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated fig1_haproh_stacked_bars and fig2_roh_vs_ibd_and_validation cleanly.")
