#!/usr/bin/env python3
"""Generate publication-quality two-panel figure for 07_aegean_rome_f4."""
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
    core = list(csv.DictReader((OUT / "f4_core.tsv").open(), delimiter="\t"))
    by_key = {(r["outgroup"], r["target"], r["ref_y"], r["ref_z"]): r for r in core}
    inds = list(csv.DictReader((OUT / "f4_anatolia_individuals.tsv").open(), delimiter="\t"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.8), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel A: Target x Reference contrast against Italy_Imperial_Rome (Han outgroup)
    targets = [
        ("Erfurt_ME", "Erfurt-ME (14th c.)"),
        ("Erfurt_EU", "Erfurt-EU (14th c.)"),
        ("Tarrega_West", "Tàrrega West (1348)"),
        ("Tarrega_Iberian", "Tàrrega Iberian (1348)"),
        ("GH_272", "GH Ashkenazi (n=272)"),
        ("Behar_ItalyJew", "Italian Jews (n=10)"),
        ("Behar_Sephardic", "Sephardic Jews (n=19)"),
        ("Behar_MoroccoJew", "Moroccan Jews (n=15)"),
    ]
    series = [
        ("Anatolia_ImperialRoman", "Imperial Roman Anatolia (pooled, n=12)", "#C0392B", "o", -0.28),
        ("Anatolia_ImperialRoman_noCedit", "Imperial Roman Anatolia (no Cedit, n=10)", "#E67E22", "s", -0.14),
        ("Anatolia_SE_Mesopotamia", "SE Anatolia / Upper Mesopotamia (>=37°E)", "#8E44AD", "^", 0.00),
        ("Anatolia_West_Aegean_RomanByz", "West Aegean / Marmara Anatolia (<30.5°E)", "#2980B9", "D", 0.14),
        ("Aegean_Classical_Greek", "Classical Greek Aegean / Himera (n=22)", "#27AE60", "v", 0.28),
    ]

    y_base = np.arange(len(targets))[::-1]
    ax1.axvspan(-3.0, 3.0, color="#ECEFF1", alpha=0.8, zorder=0)
    ax1.axvline(0.0, color="#555555", lw=0.9, ls="-", zorder=1)
    ax1.axvline(-3.0, color="#888888", lw=0.8, ls="--", zorder=1)
    ax1.axvline(3.0, color="#888888", lw=0.8, ls="--", zorder=1)

    for ref_y, label, col, mk, dy in series:
        xs_all, xs_tv, ys = [], [], []
        for idx_t, (tkey, _tlab) in enumerate(targets):
            r = by_key.get(("Han", tkey, ref_y, "Italy_Imperial_Rome"))
            if r and r["z_all"] != "NA":
                xs_all.append(float(r["z_all"]))
                xs_tv.append(float(r["z_tv"]) if r["z_tv"] != "NA" else np.nan)
                ys.append(y_base[idx_t] + dy)
        ax1.scatter(xs_all, ys, color=col, marker=mk, s=42, zorder=4, label=label, edgecolor="white", linewidth=0.4)
        ax1.scatter(xs_tv, ys, facecolors="none", edgecolors=col, marker=mk, s=46, linewidths=1.1, zorder=3)
        for xa, xt, yv in zip(xs_all, xs_tv, ys):
            if np.isfinite(xt):
                ax1.plot([xt, xa], [yv, yv], color=col, lw=0.9, alpha=0.65, zorder=2)

    ax1.set_yticks(y_base)
    ax1.set_yticklabels([t[1] for t in targets])
    ax1.set_xlabel("f₄(Han, Target; Reference Y, Italy_Imperial_Rome)  Z-score\n(filled = all SNPs; hollow = transversions; > 0 favors Imperial Rome)")
    ax1.set_title("A. Central vs. Eastern Mediterranean Reference Contrast", fontweight="bold", loc="left", pad=8)
    ax1.set_xlim(-4.8, 12.2)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.6, frameon=True, facecolor="white")

    # Panel B: Individual Anatolia Han-affinity diagnostic by longitude
    ax2.axhspan(-3.0, 3.0, color="#ECEFF1", alpha=0.8, zorder=0)
    ax2.axhline(0.0, color="#555555", lw=0.9, zorder=1)
    ax2.axvline(30.5, color="#555555", lw=0.9, ls=":", zorder=1)
    ax2.axvline(37.0, color="#7F8C8D", lw=0.9, ls=":", zorder=1)

    cats = {
        "West Aegean/Marmara (<30.5°E)": ([], [], "#2980B9", "D"),
        "Central Anatolia (30.5–37°E, non-Cedit)": ([], [], "#E67E22", "s"),
        "Pontic Cedit / Samsun outliers": ([], [], "#C0392B", "o"),
        "SE Anatolia / Upper Mesopotamia (>=37°E)": ([], [], "#8E44AD", "^"),
    }
    for r in inds:
        if r["lon"] == "NA":
            continue
        lon = float(r["lon"])
        z_han = float(r["han_aff_z_all"])
        mid = r["master_id"]
        if mid in ("I4529", "I4531"):
            key = "Pontic Cedit / Samsun outliers"
        elif lon < 30.5:
            key = "West Aegean/Marmara (<30.5°E)"
        elif lon < 37.0:
            key = "Central Anatolia (30.5–37°E, non-Cedit)"
        else:
            key = "SE Anatolia / Upper Mesopotamia (>=37°E)"
        cats[key][0].append(lon)
        cats[key][1].append(z_han)
        if mid in ("I4529", "I4531"):
            tx = 37.3 if mid == "I4529" else 37.3
            ty = 10.6 if mid == "I4529" else 8.4
            ax2.annotate(
                f"{r['genetic_id']} (Cedit, Z={z_han:+.1f})",
                xy=(lon, z_han), xytext=(tx, ty),
                fontsize=7.6, color="#922B21", fontweight="bold", ha="left",
                arrowprops=dict(arrowstyle="->", color="#922B21", lw=0.9),
            )

    for label, (xs, ys, col, mk) in cats.items():
        ax2.scatter(xs, ys, color=col, marker=mk, s=46, alpha=0.88, edgecolor="white", linewidth=0.5, label=label, zorder=4)

    ax2.text(28.3, -3.9, "Aegean &\nMarmara", fontsize=7.5, color="#2980B9", ha="center")
    ax2.text(33.7, -3.9, "Central\nPlateau", fontsize=7.5, color="#B9770E", ha="center")
    ax2.text(39.7, -3.9, "SE Anatolia /\nMesopotamia", fontsize=7.5, color="#6C3483", ha="center")
    ax2.set_xlabel("Burial Longitude (°E)")
    ax2.set_ylabel("f₄(Mbuti, Han; Italy_Imperial_Rome, Burial)  Z-score")
    ax2.set_title("B. Anatolian Individual Outgroup-Affinity Diagnostic", fontweight="bold", loc="left", pad=8)
    ax2.set_xlim(26.5, 43.4)
    ax2.set_ylim(-4.6, 11.8)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1, fontsize=7.6, frameon=True, facecolor="white")

    fig.tight_layout()
    fig.subplots_adjust(bottom=0.25)
    fig.savefig(FIG / "aegean_rome_f4.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "aegean_rome_f4.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG / 'aegean_rome_f4.png'} and .pdf")


if __name__ == "__main__":
    main()
