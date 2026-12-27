"""Show who determines the conditional base and where the modern phase disagrees."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator

HERE = Path(__file__).resolve().parent
with (HERE/"outputs/sequence.tsv").open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
diff = [r for r in rows if r["excludes_modern_phase"] != "."]
assert len(diff) == 6 and all(r["excludes_modern_phase"] == "R3359.SG" for r in diff)
ink, muted, line = "#112E43", "#486076", "#DCE4E8"
teal, orange = "#057568", "#B03F22"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": ink,
                     "xtick.color": muted, "axes.labelcolor": muted})
fig = plt.figure(figsize=(12.4, 6.6), facecolor="white")
fig.text(.038, .926, "Which pair determines the possible shared base?", fontsize=19, weight="bold")
fig.text(.038, .867, "Chromosome 6     /     269 markers with genotypes in all four people     /     GRCh37",
         fontsize=11.5, color=muted)
ax = fig.add_axes([.235, .49, .724, .302])
ax.set_xlim(100.24, 106.42)
ax.set_ylim(-.58, 3.66)
ax.set_yticks([])
ax.set_xticks([100.5, 101, 102, 103, 104, 105, 106])
ax.set_xticklabels(["100.5", "101", "102", "103", "104", "105", "106"])
ax.xaxis.set_minor_locator(FixedLocator([]))
ax.tick_params(axis="x", length=0, labelsize=10, pad=7)
for side in ax.spines.values():
    side.set_visible(False)
ax.set_xlabel("Position in millions of base pairs", fontsize=10, labelpad=6)
ax.set_axisbelow(True)
ax.grid(axis="x", color=line, lw=.7)
ax.axvspan(100.289626, 100.539626, color="#FDE7DA")
for level, (key, name, color) in enumerate([(".", "Either base", "#7051A0"),
                                             ("modern", "Modern pair", "#4A68A4"),
                                             ("historical", "Historical pair", teal),
                                             ("both", "Both pairs", ink)]):
    chosen = [r for r in rows if r["decides"] == key]
    ax.text(-.271, level, name, transform=ax.get_yaxis_transform(), fontsize=11.4, va="center")
    ax.text(-.023, level, str(len(chosen)), transform=ax.get_yaxis_transform(),
            fontsize=11.4, va="center", ha="right", weight="bold", color=color)
    ax.hlines(level, 100.289626, 106.369045, lw=1, color=line)
    for r in chosen:
        p = int(r["bp"])/1e6
        if r in diff:
            ax.vlines(p, level-.31, level+.31, lw=2, color=orange)
        else:
            ax.vlines(p, level-.255, level+.255, lw=1.45, color=color)
fig.text(.038, .297, "Six disagreements in the first 250,000 base pairs", fontsize=13.5,
         color=orange, weight="bold")
fig.text(.038, .251, "Only the Tell Masaikh genotype excludes the modern estimate at these sites.",
         fontsize=11.2, color=muted)
fig.add_artist(Rectangle((.038, .056), .924, .161, facecolor="#F3F6F7", edgecolor="none",
                         transform=fig.transFigure, zorder=-1))
for row, (label, field) in enumerate([("Position", "bp"), ("Conditional base", "conditional_base"),
                                      ("Modern estimate", "modern_phase")]):
    y = .189-.053*row
    fig.text(.051, y, label, va="center", fontsize=10.6, color=muted)
    for i, s in enumerate(diff):
        is_pos = field == "bp"
        txt = f'{int(s[field]):,}' if is_pos else s[field]
        fig.text(.295+i*.120, y, txt, ha="center", va="center", fontsize=10.4 if is_pos else 12.7,
                 color=orange if row == 2 else ink, weight="normal" if is_pos else "bold")
(HERE/"figures").mkdir(exist_ok=True)
fig.savefig(HERE/"figures/marker_evidence.png", dpi=155)
plt.close(fig)
