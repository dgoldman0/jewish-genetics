#!/usr/bin/env python3
"""Generate publication-quality two-panel figure for mediterranean_diaspora_sweep."""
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
    reg = list(csv.DictReader((OUT / "pillar1_region_summary.tsv").open(), delimiter="\t"))
    bench = list(csv.DictReader((OUT / "pillar1_medieval_benchmark.tsv").open(), delimiter="\t"))
    audit = list(csv.DictReader((OUT / "behar_aj_ibd_audit.tsv").open(), delimiter="\t"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.4), gridspec_kw={"width_ratios": [1.05, 1.25]})

    # Panel A: Pillar 1 ancient-to-modern >=5 cM (LLR>=20) rate per 1,000 pairs (log x-axis)
    # Compute medieval Jewish benchmark aggregate rates
    bench_n = len(bench)
    bench_gh = sum(int(r["gh_segs_ge20"]) for r in bench)
    bench_eur = sum(int(r["eur_segs_ge20"]) for r in bench)
    bench_gh_rate = 1000.0 * bench_gh / (bench_n * 272)
    bench_eur_rate = 1000.0 * bench_eur / (bench_n * 100)

    labels = [
        f"Medieval Jewish\nBenchmark (n={bench_n})",
        "Anatolia & Aegean\n(n=114)",
        "North Africa\n(n=42)",
        "Levant & Egypt\n(n=43)",
        "Iberia\n(n=151)",
        "Italy\n(n=331)",
    ]
    reg_by_name = {r["region"]: r for r in reg}
    gh_rates = [
        bench_gh_rate,
        float(reg_by_name["Anatolia_Aegean"]["gh_rate_per_1k"]),
        float(reg_by_name["North_Africa"]["gh_rate_per_1k"]),
        float(reg_by_name["Levant_Egypt"]["gh_rate_per_1k"]),
        float(reg_by_name["Iberia"]["gh_rate_per_1k"]),
        float(reg_by_name["Italy"]["gh_rate_per_1k"]),
    ]
    eur_rates = [
        max(0.05, bench_eur_rate),
        max(0.05, float(reg_by_name["Anatolia_Aegean"]["eur_rate_per_1k"])),
        max(0.05, float(reg_by_name["North_Africa"]["eur_rate_per_1k"])),
        max(0.05, float(reg_by_name["Levant_Egypt"]["eur_rate_per_1k"])),
        max(0.05, float(reg_by_name["Iberia"]["eur_rate_per_1k"])),
        max(0.05, float(reg_by_name["Italy"]["eur_rate_per_1k"])),
    ]

    y = np.arange(len(labels))[::-1]
    h = 0.34
    ax1.barh(y + h / 2, gh_rates, height=h, color="#C0392B", alpha=0.88, label="GH_272 Ashkenazi (n=272)")
    ax1.barh(y - h / 2, eur_rates, height=h, color="#2980B9", alpha=0.82, label="1000G CEU/TSI controls (n=100)")
    ax1.set_xscale("log")
    ax1.set_xlim(0.04, 1200.0)
    for idx_i, (gr, er, yv) in enumerate(zip(gh_rates, eur_rates, y)):
        ax1.text(gr * 1.15, yv + h / 2, f"{gr:.1f}" if gr >= 10 else f"{gr:.2f}", va="center", fontsize=7.6, color="#922B21", fontweight="bold")
        er_true = bench_eur_rate if idx_i == 0 else float(reg_by_name[["", "Anatolia_Aegean", "North_Africa", "Levant_Egypt", "Iberia", "Italy"][idx_i]]["eur_rate_per_1k"])
        ax1.text(er * 1.15, yv - h / 2, f"{er_true:.2f}", va="center", fontsize=7.4, color="#1F618D")

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.set_xlabel("Clean ≥5 cM Segments (LLR ≥ 20) per 1,000 Ancient–Modern Pairs (log scale)")
    ax1.set_title("A. Blind 681-Mediterranean Sweep vs. Medieval Jewish Benchmark", fontweight="bold", loc="left", pad=8)
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white")

    # Panel B: Pillar 2 Behar/Tartu empirical diploid Ashkenazi-IBD audit (1,774 x 272 pairs)
    group_specs = [
        ("Ashkenazy_Jews (21)", lambda r: r["fine_pop"] == "Ashkenazy_Jews", "#C0392B"),
        ("FranceJewF (6)", lambda r: r["fine_pop"] == "FranceJewF", "#E67E22"),
        ("ItalyJew (10)", lambda r: r["fine_pop"] == "ItalyJew", "#D4AC0D"),
        ("Sephardic_Jews (19)", lambda r: r["fine_pop"] == "Sephardic_Jews", "#27AE60"),
        ("North African Jews (32)", lambda r: r["broad_group"] == "North_African_Jewish", "#16A085"),
        ("Middle East / Cauc. Jews (60)", lambda r: r["broad_group"] == "Middle_Eastern_Caucasus_Jewish", "#2980B9"),
        ("Unlabeled GRC Batch (43)", lambda r: r["audit_flag"] == "unlabeled_grc_batch", "#8E44AD"),
        ("Europe Non-Jewish (434)", lambda r: r["broad_group"] in ("East_Central_North_Europe", "Mediterranean_West_Europe"), "#5D6D7E"),
        ("Out-of-Region Neg. Ctrls (125)", lambda r: r["fine_pop"] in ("Han", "Japanese", "Yoruba", "BiakaPygmy", "Mandenka"), "#95A5A6"),
    ]
    rng = np.random.default_rng(1348)
    y2 = np.arange(len(group_specs))[::-1]
    ax2.axvline(2.0, color="#7F8C8D", ls="--", lw=0.85, zorder=1)
    ax2.axvline(10.0, color="#922B21", ls=":", lw=0.85, zorder=1)

    annot_targets = {
        "TunisiaJew6074": (0.28, 24.5, "TunisiaJew6074"),
        "SyriaJewK6": (0.28, 12.0, "SyriaJewK6"),
        "GRC12118117": (0.30, 29.0, "GRC12118117"),
        "HGDP00520": (0.28, 8.0, "HGDP00520"),
    }

    for gi, (glabel, fn, col) in enumerate(group_specs):
        sub = [r for r in audit if fn(r)]
        vals = np.array([float(r["mean_cm_per_aj"]) for r in sub])
        jitter = rng.uniform(-0.22, 0.22, size=len(vals))
        ax2.scatter(vals, np.full_like(vals, y2[gi]) + jitter, color=col, s=16, alpha=0.72, edgecolor="none", zorder=3)
        if len(vals) > 0:
            med = float(np.median(vals))
            ax2.plot([med, med], [y2[gi] - 0.30, y2[gi] + 0.30], color="#1C2833", lw=1.8, zorder=4)
        for r, v in zip(sub, vals):
            if r["orig_id"] in annot_targets:
                dy_a, tx, txt = annot_targets[r["orig_id"]]
                ax2.annotate(
                    f"{txt} ({v:.1f})",
                    xy=(v, y2[gi]), xytext=(tx, y2[gi] + dy_a),
                    fontsize=7.2, fontweight="bold", color="#2C3E50",
                    arrowprops=dict(arrowstyle="->", color="#566573", lw=0.75),
                )

    ax2.set_yticks(y2)
    ax2.set_yticklabels([g[0] for g in group_specs])
    ax2.set_xlabel("Mean Shared Diploid IBD ≥4 cM per GH_272 Ashkenazi Control (cM)")
    ax2.set_title("B. Behar/Tartu Empirical Ashkenazi-IBD Audit (482,528 Pairs)", fontweight="bold", loc="left", pad=8)
    ax2.set_xlim(-1.0, 42.5)
    ax2.set_ylim(-0.75, len(group_specs) - 0.35)
    ax2.text(2.4, -0.58, "2 cM\nnon-Jew", fontsize=7.0, color="#5D6D7E", va="bottom")
    ax2.text(10.5, -0.58, "10 cM\ndistant-Jew", fontsize=7.0, color="#922B21", va="bottom")

    fig.tight_layout()
    fig.savefig(FIG / "mediterranean_diaspora_sweep.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "mediterranean_diaspora_sweep.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG / 'mediterranean_diaspora_sweep.png'} and .pdf")


if __name__ == "__main__":
    main()
