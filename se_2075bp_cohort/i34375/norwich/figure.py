"""Show observed spans of genotype agreement and disagreement within fixed bins."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

HERE = Path(__file__).resolve().parent


def plot():
    with (HERE / "outputs/pairwise.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    records = {(r["a"], r["b"], r["region"]): r for r in rows}
    names = [
        ("SB676", "Norwich"),
        ("I13861", "Erfurt"),
        ("I14903", "Erfurt"),
        ("ROQ2", "Tàrrega"),
        ("ROQ7", "Tàrrega"),
    ]
    navy = "#173445"
    dim = "#466072"
    teal = "#167771"
    rust = "#b34822"
    sparse = "#dee5e9"
    sand = "#fff0be"
    fig = plt.figure(figsize=(11.7, 5.6), facecolor="white")
    fig.text(
        0.036,
        0.908,
        "Which chromosome 4 segments fit I34375?",
        fontsize=20,
        fontweight="bold",
        color=navy,
    )
    fig.text(
        0.036,
        0.845,
        "Each tile compares one person with I34375 across half a million bases. Counts at right cover the overlap only.",
        fontsize=11,
        color=dim,
    )
    ax = fig.add_axes((0.22, 0.234, 0.581, 0.538))
    ax.set_xlim(6, 18)
    ax.set_ylim(5.15, -2.0)
    ax.set_yticks([])
    ax.set_xticks(range(6, 19))
    ax.tick_params(axis="x", labelsize=10.5, length=0, pad=4, colors=dim)
    ax.set_xlabel(
        "Position on chromosome 4 (millions of bases, GRCh37)", fontsize=10.5, color=dim, labelpad=6
    )
    ax.spines[:].set_visible(False)
    ax.axvspan(11.285331, 13.153756, fc=sand, zorder=-1)
    for y, label, lo, hi, c in [
        (-1.62, "Norwich", 7.682895, 13.153756, "#175678"),
        (-0.96, "Erfurt–Tàrrega", 11.285331, 15.958951, "#5d5283"),
    ]:
        ax.plot([lo, hi], [y, y], lw=3, c=c, marker="|", mew=2, ms=10)
        ax.text(
            (lo + hi) / 2,
            y - 0.055,
            label,
            ha="center",
            va="bottom",
            color=c,
            fontsize=10,
            fontweight="bold",
        )
    for i, (who, place) in enumerate(names):
        for k in range(24):
            left = 6 + k / 2
            r = records["I34375", who, str(int(left * 1e6))]
            n = int(r["sites"])
            v = int(r["opposite"])
            c = rust if v else (teal if n >= 20 else sparse)
            ax.add_patch(Rectangle((left + 0.015, i - 0.303), 0.468, 0.605, fc=c, lw=0))
        for x, t in [(-0.316, place), (-0.166, who)]:
            ax.text(
                x, i, t, va="center", color=navy, fontsize=11, transform=ax.get_yaxis_transform()
            )
        r = records["I34375", who, "intersect"]
        ax.text(
            1.058,
            i,
            r["opposite"] + " / " + r["sites"],
            va="center",
            color=rust if int(r["opposite"]) else teal,
            fontsize=11,
            fontweight="bold",
            transform=ax.get_yaxis_transform(),
        )
    ax.text(
        1.027,
        -1.11,
        "Conflicts / sites",
        fontsize=10.6,
        color=navy,
        transform=ax.get_yaxis_transform(),
        fontweight="bold",
    )
    handles = [
        Patch(fc=c, label=s)
        for c, s in [
            (teal, "No conflicts, ≥20 sites"),
            (rust, "At least one conflict"),
            (sparse, "Fewer than 20 sites, no conflict"),
            (sand, "2.05 cM overlap"),
        ]
    ]
    fig.legend(
        handles=handles,
        ncol=4,
        loc="center",
        bbox_to_anchor=(0.5, 0.069),
        columnspacing=1.9,
        handlelength=1.3,
        frameon=False,
        labelcolor=navy,
        fontsize=10,
    )
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "copies.png", dpi=122)
    plt.close(fig)


if __name__ == "__main__":
    plot()
