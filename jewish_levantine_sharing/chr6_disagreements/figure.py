"""Show the scope of the copy ambiguity and each supporting read position."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from models import table

HERE = Path(__file__).resolve().parent
ink, green, red, grey, grid = "#15344B", "#086C62", "#AC3B21", "#526679", "#DFE6E9"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": ink, "xtick.color": grey})
fig = plt.figure(figsize=(12, 6.55), facecolor="white")
fig.text(.033, .924, "Two ways to align the modern copies with Tell Masaikh", fontsize=18, weight="bold")
fig.text(.033, .874, "Chromosome 6    /    GRCh37    /    Each tick is a tested marker. Crosses show conflicts.",
         fontsize=11, color=grey)
ax = fig.add_axes([.248, .43, .707, .35])
lo, hi = 100.246, 100.464
ax.axvspan(lo, 100.289626, color="#EEF1F4")
ax.axvspan(100.403514, 100.457411, color="#E1F1ED")
ax.text(100.267, 2.89, "Left flank", ha="center", color=grey, fontsize=10)
ax.text(100.344, 2.89, "First 114,000 bases", ha="center", color=grey, fontsize=10)
ax.text(100.43, 2.89, "Either pair fits", ha="center", color=green, fontsize=10)
ax.axvline(100.289626, color=grey, lw=1, ls="--")
ax.axvline(100.457411, color=grey, lw=1, ls="--")
original = [r for r in table("identical") if r["run"] == "1" and r["choice"] == "selected"]
for y, title in [(2.2, "Modern genotypes"), (1.2, "Selected copies"), (.2, "Both other copies")]:
    ax.text(-.303, y, title, transform=ax.get_yaxis_transform(), fontsize=11.2, va="center", weight="bold")
    ax.hlines(y, lo, hi, color=grid, lw=1)
    if y == 2.2:
        ax.vlines([int(s["bp"])/1e6 for s in original], y-.20, y+.20, color=ink, lw=1.8)
        ax.scatter([100.249106, 100.457411], [y, y], marker="x", color=red, lw=1.9, s=45, zorder=4)
        ax.text(-.303, y-.32, "52 identical calls", transform=ax.get_yaxis_transform(), color=grey, fontsize=10)
        continue
    key = "selected" if y == 1.2 else "both_swap"
    sub = [r for r in table("identical") if r["run"] == "1" and r["choice"] == key and r["r_test"] == "1"]
    bad = [int(r["bp"])/1e6 for r in sub if r["r_bad"] == "1"]
    good = [int(r["bp"])/1e6 for r in sub if r["r_bad"] == "0"]
    ax.vlines(good, y-.18, y+.18, color=green, lw=2.1)
    ax.scatter(bad, [y]*len(bad), color=red, marker="x", lw=2, s=45, zorder=4)
    label = "conflict" if len(bad) == 1 else "conflicts"
    ax.text(-.303, y-.32, f"{len(bad)} {label} at {len(sub)} sites", transform=ax.get_yaxis_transform(),
            color=grey, fontsize=10)
ax.set_xlim(lo, hi)
ax.set_ylim(-.42, 3.07)
ax.set_xticks([100.25, 100.29, 100.33, 100.37, 100.41, 100.45])
ax.ticklabel_format(useOffset=False)
ax.set_yticks([])
ax.tick_params(axis="x", length=0, pad=4)
for spine in ax.spines.values():
    spine.set_visible(False)
fig.text(.60, .337, "Position in millions of base pairs", ha="center", fontsize=10.5, color=grey)
fig.text(.033, .255, "Which bases do the original Tell Masaikh reads support?", fontsize=13.5, weight="bold")
rows = table("six")
for j, (name, k) in enumerate([("Position", "bp"), ("Selected modern copies", "modern"),
                                ("Other modern copies", "hist"), ("Read after strict trimming", "read")]):
    y = .194-.047*j
    fig.text(.034, y, name, va="center", fontsize=10.4)
    for i, r in enumerate(rows):
        text = (f'{int(r["bp"]):,}' if k == "bp" else
                (r["hist"] if r["strict7_h"] == "1" else "No read") if k == "read" else r[k])
        letter = len(text) == 1
        fig.text(.306+.1187*i, y, text, ha="center", va="center", weight="bold" if letter else "normal",
                 color=grey if not letter else ink if k == "modern" else green, fontsize=12 if letter else 9.9)
(HERE/"figures").mkdir(exist_ok=True)
fig.savefig(HERE/"figures/copy_choices.png", dpi=138)
plt.close(fig)
