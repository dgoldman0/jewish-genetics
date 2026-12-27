"""Plot matched historical windows from the exported peer audit."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from register import HERE, OUT, read

INK = "#162f42"
MUTED = "#456173"
ACCENT = "#b44820"
TEAL = "#00776e"


def draw():
    pairs = read(OUT/"comparisons.tsv")
    cases = {}
    for r in read(OUT/"tracts.tsv"):
        if r["source"] != "manual_window":
            continue
        test = next(p for p in pairs if {p["first"], p["second"]} == {r["a"], r["b"]}
                    and p["chrom"] == r["chrom"] and float(p["start_cm"]) == float(r["start_cm"]))
        label = f"{test['first'].split('.')[0]}  /  {test['second'].split('.')[0]}"
        kind = test["category"]
        if kind == "Norwich":
            label = "Norwich control"
        if kind == "Tarrega_Norwich":
            label = "Tàrrega / Norwich control"
        n, tv = int(r["null_le_pair_all"]), int(r["null_le_pair_tv"])
        assert r["null_n_all"] == r["null_n_tv"] == "135"
        cases[label, r["chrom"]] = (kind, n, tv)
    items = sorted(cases.items(), key=lambda x: ({"new": 0, "primary": 1}.get(x[1][0], 2),
                                                  max(x[1][1:]), x[0]))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": MUTED})
    fig = plt.figure(figsize=(10.6, 7.1), facecolor="white")
    fig.text(.04, .943, "How often did other historical pairs match as closely?",
             weight="bold", fontsize=16)
    fig.text(.04, .894, "Each point counts comparisons with an equal or lower mismatch ratio in the same 12 cM window.",
             fontsize=11, color=MUTED)
    ax = fig.add_axes([.38, .168, .57, .627])
    ax.set_xlim(-2, 137)
    ax.set_ylim(len(items)-.4, -.6)
    ax.set_xticks([0, 20, 40, 60, 80, 100, 120, 135])
    ax.set_yticks([])
    ax.tick_params(length=0, pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color="#d9e2e6", linewidth=.7, zorder=0)
    ax.axhspan(-.5, 1.5, xmin=-.59, xmax=1, color="#fcf0e8", clip_on=False, zorder=-2)
    ax.axhspan(13.5, 15.5, xmin=-.59, xmax=1, color="#e8f2f1", clip_on=False, zorder=-2)
    ax.text(-.59, 1.04, "Historical pair", transform=ax.transAxes, weight="bold", color=MUTED)
    ax.text(-.08, 1.04, "Chr.", transform=ax.transAxes, ha="right", color=MUTED, weight="bold")
    ax.text(0, 1.04, "Comparable results among 135 peer comparisons", transform=ax.transAxes,
            color=MUTED, weight="bold")
    for y, ((label, chrom), (kind, a, b)) in enumerate(items):
        ax.text(-.59, y, label, transform=ax.get_yaxis_transform(), va="center",
                color=INK, weight="bold" if kind == "new" else "normal")
        ax.text(-.08, y, chrom, transform=ax.get_yaxis_transform(), ha="right", va="center", color=MUTED)
        ax.plot([a, b], [y, y], color="#99b2bb", lw=1.6, zorder=2)
        ax.scatter(a, y, color=TEAL, s=36, zorder=4)
        ax.scatter(b, y, marker="D", s=41 if b != a else 77, facecolor="none" if b == a else ACCENT,
                   edgecolor=ACCENT, lw=1.2, zorder=5)
    handles = [Line2D([], [], color=c, marker=m, linestyle="none", markersize=7, label=l)
               for c, m, l in [(TEAL, "o", "All markers"), (ACCENT, "D", "Transversions")]]
    fig.legend(handles=handles, frameon=False, bbox_to_anchor=(.96, .119), loc="upper right", ncol=2)
    fig.text(.04, .076, "Top two rows show the new backward nominations.", size=10, weight="bold")
    fig.text(.04, .037, "All three overlapping Tàrrega / Norwich windows gave the same counts. Lower values indicate rarer agreement.", color=MUTED)
    dest = HERE/"figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/"historical_comparisons.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    draw()
