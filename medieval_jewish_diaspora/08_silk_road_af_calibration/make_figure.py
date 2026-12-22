#!/usr/bin/env python3
"""Generate publication-quality two-panel figure for 08_silk_road_af_calibration."""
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


def main() -> None:
    mod = list(csv.DictReader((OUT / "window_summary_modern.tsv").open(), delimiter="\t"))
    segs = list(csv.DictReader((OUT / "af_inflation_segments.tsv").open(), delimiter="\t"))
    pos = list(csv.DictReader((OUT / "positive_control_segments.tsv").open(), delimiter="\t"))

    gh_max = np.array([float(r["max_llr_all"]) for r in mod if r["cohort"] == "GH_272"])
    eur_max = np.array([float(r["max_llr_all"]) for r in mod if r["cohort"] != "GH_272"])

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.1))

    # Panel A: Genome-wide max 6 cM EAS-vs-EUR LLR distribution (GH_272 vs 1000G CEU/TSI)
    bins = np.linspace(-10, 68, 32)
    ax1.hist(eur_max, bins=bins, density=True, alpha=0.65, color="#2980B9", edgecolor="white", label=f"1000G CEU/TSI (n={len(eur_max)}, med={np.median(eur_max):.1f})")
    ax1.hist(gh_max, bins=bins, density=True, alpha=0.62, color="#D35400", edgecolor="white", label=f"GH Ashkenazi (n={len(gh_max)}, med={np.median(gh_max):.1f})")
    ax1.axvline(10.0, color="#7F8C8D", ls="--", lw=1.0, label="EAS-tract threshold (+10 nats)")
    ax1.annotate(
        "55.1% of GH_272 ≥ +10\nvs. 3.0% of 1000G EUR\n(MWU p = 3.9 × 10⁻³¹)",
        xy=(18.0, 0.042), xytext=(24.0, 0.072),
        fontsize=8.2, fontweight="bold", color="#935116",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF5E7", edgecolor="#D35400", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#D35400", lw=0.9),
    )
    ax1.set_xlabel("Genome-Wide Maximum 6 cM Window LLR (EAS vs. EUR, nats)")
    ax1.set_ylabel("Density")
    ax1.set_title("A. Unbiased East-Asian Local-Ancestry Tail in GH_272", fontweight="bold", loc="left", pad=8)
    ax1.set_xlim(-10, 68)
    ax1.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white")

    # Panel B: af_EUR vs af_EAS IBD LLR collapse on GH_Top25_EAS + Erfurt_EU_Top10
    style = {
        "Americas_NegCtrl": ("Americas zero-kinship controls", "#C0392B", "o"),
        "EastSEAsia_NegCtrl": ("East/SE Asia zero-kinship controls", "#E67E22", "s"),
        "Xiongnu_Steppe": ("Mongolia Xiongnu", "#8E44AD", "^"),
        "Avar_Steppe": ("Carpathian Basin Avars", "#2980B9", "D"),
    }
    ax2.plot([15, 50], [15, 50], color="#888888", ls=":", lw=1.0, zorder=1, label="No change (LLR_EAS = LLR_EUR)")
    ax2.axhline(18.0, color="#555555", ls="--", lw=0.9, zorder=1, label="Discovery cutoff (LLR = 18)")

    for st, (lab, col, mk) in style.items():
        sub = [r for r in segs if r["focal_group"] in ("GH_Top25_EAS", "Erfurt_EU_Top10") and r["anc_stratum"] == st and float(r["focal_eas_win_llr"]) >= 10.0]
        xs = [float(r["llr_eur"]) for r in sub]
        ys = [float(r["llr_eas"]) for r in sub]
        # Add slight y-jitter to zeros so point density is visible
        rng = np.random.default_rng(42)
        ys_plot = [y if y > 0 else float(rng.uniform(0.0, 1.4)) for y in ys]
        ax2.scatter(xs, ys_plot, color=col, marker=mk, s=26, alpha=0.72, edgecolor="white", linewidth=0.35, label=f"{lab} (n={len(sub)})", zorder=3)

    ax2.text(32.5, 4.0, "Collapsed to 0 under af_EAS\n(93%–98% of out-of-region hits)", fontsize=8.0, color="#922B21",
             fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDEDEC", edgecolor="#C0392B", lw=0.7))
    ax2.set_xlabel("IBD HMM LLR under af_EUR (nats, ≥ 5 cM)")
    ax2.set_ylabel("Same Interval Re-Scored under af_EAS (nats)")
    ax2.set_title("B. Collapse of af_EUR IBD Spikes in EAS-Shifted Windows", fontweight="bold", loc="left", pad=8)
    ax2.set_xlim(17, 48)
    ax2.set_ylim(-1.5, 48)
    ax2.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG / "silk_road_af_calibration.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "silk_road_af_calibration.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG / 'silk_road_af_calibration.png'} and .pdf")


if __name__ == "__main__":
    main()
