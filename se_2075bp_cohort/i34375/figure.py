"""Show the separate between-family reference for each strict medieval match."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from common import BASE, read


def plot():
    out = BASE / "outputs"
    selected = {r["person"] for r in read(out / "prior.tsv") if r["strict"] == "1"}
    records = [
        r
        for r in read(out / "background.tsv")
        if r["person"] in selected
        and r["selection"] == "quality_family"
        and r["reference"] == "all"
        and r["measure"] == "total"
    ]
    records.sort(key=lambda r: (r["group"].split("_")[0], -float(r["value"])))
    assert len(records) == len(selected) == 8
    ink, shade, focus, limit = "#132f40", "#456475", "#006f78", "#b84d23"
    fig = plt.figure(figsize=(11.4, 6.15), facecolor="white")
    ax = fig.add_axes([0.207, 0.16, 0.593, 0.595])
    fig.text(
        0.036,
        0.921,
        "How much did each medieval person share with I34375?",
        fontsize=19,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.036,
        0.861,
        "Each row compares the same person with I34375 and with other medieval people outside their family group.",
        fontsize=11.6,
        color=shade,
    )
    labels = [
        Line2D([], [], color=focus, marker="o", ls="", ms=9, label="With I34375"),
        Line2D([], [], color=shade, marker="|", ls="", ms=13, mew=2.0, label="Median among peers"),
        Line2D([], [], color=limit, marker="D", ls="", ms=7, label="95th percentile among peers"),
    ]
    fig.legend(
        handles=labels,
        loc="center left",
        bbox_to_anchor=(0.027, 0.803),
        fontsize=10.8,
        ncol=3,
        columnspacing=1.5,
        handletextpad=0.3,
        frameon=False,
        labelcolor=ink,
    )
    ax.set_xlim(-2, 307)
    ax.set_ylim(7.55, -0.55)
    ax.set_xticks(range(0, 301, 50))
    ax.set_yticks([])
    ax.tick_params(axis="x", length=0, pad=8, labelsize=10, colors=shade)
    ax.set_xlabel(
        "Total length of segments of at least 8 centimorgans (cM)",
        fontsize=11,
        color=ink,
        labelpad=7,
    )
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color="#e3ebee", linewidth=0.9)
    form = ax.get_yaxis_transform()
    for x, title in [
        (-0.29, "Site"),
        (-0.143, "Person"),
        (1.01, "With I34375"),
        (1.175, "Peers ≥"),
    ]:
        ax.text(
            x,
            -0.72,
            title,
            ha="left",
            va="center",
            transform=form,
            weight="bold",
            color=ink,
            fontsize=10.2,
        )
    for i, r in enumerate(records):
        y = i
        if i % 2 == 0:
            ax.axhspan(
                i - 0.47, i + 0.47, xmin=-0.303, xmax=1.27, fc="#f1f6f7", clip_on=False, zorder=-1
            )
        val, mid, high = (float(r[k]) for k in ["value", "median", "p95"])
        ax.hlines(y, 0, high, color="#bdcfd4", lw=3, zorder=2)
        ax.plot(mid, y, marker="|", ms=14, mew=2, color=shade, zorder=3)
        ax.plot(high, y, marker="D", ms=6.8, color=limit, zorder=3)
        ax.plot(val, y, marker="o", ms=9.8, color=focus, mec="white", mew=1.2, zorder=4)
        for x, value, color in [
            (-0.29, r["group"].split("_")[0], shade),
            (-0.143, r["person"], ink),
            (1.01, f"{val:5.1f} cM", focus),
            (1.175, r["at_least"] + " / " + r["n"], ink),
        ]:
            ax.text(x, y, value, ha="left", va="center", fontsize=11, color=color, transform=form)
    fig.text(
        0.036,
        0.027,
        "Peers ≥ counts medieval comparisons with at least as much sharing as I34375. Totals come from the unphased scan.",
        fontsize=10,
        color=shade,
    )
    target = BASE / "figures"
    target.mkdir(exist_ok=True)
    fig.savefig(target / "medieval_comparisons.png", dpi=135)
    plt.close(fig)


if __name__ == "__main__":
    plot()
