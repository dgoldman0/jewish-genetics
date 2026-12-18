"""Plot each omission at the original 8 cM threshold."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from analyze import HERE, PANELS, read

out = HERE / "outputs"
figdir = HERE / "figures"
figdir.mkdir(exist_ok=True)
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 10, "text.color": "#203549"})
omissions = read(out / "omissions.tsv")
ref = {r["panel"]: float(r["delta_cm"]) for r in read(out / "contrasts.tsv") if r["min_cm"] == "8"}
labels = ["Moroccan", "Other Maghrebi", "Italian", "European Sephardic", "Turkish"]
fig, ax = plt.subplots(figsize=(9.5, 5.25))
fig.subplots_adjust(left=.205, right=.96, bottom=.23, top=.789)
fig.text(.046, .927, "Tàrrega and five Jewish communities around the Mediterranean",
         fontsize=15, weight="bold")
fig.text(.046, .861, "Each dot shows how the difference changes when one person or one chromosome is left out.")
colors = ["#a44224", "#007571", "#6d6ca2"]
ax.axvline(0, color="#566470", lw=1.1)
for y, p in enumerate(PANELS):
    ax.axhline(y + .50, color="#e0e6e8", linewidth=.8)
    for j, kind in enumerate(("burial", "recipient", "chromosome")):
        xs = [float(r["delta_cm"]) for r in omissions if r["min_cm"] == "8" and r["panel"] == p
              and r["kind"] == kind and "+" not in r["omitted"]]
        ax.scatter(xs, [y + (j - 1)*.19]*len(xs), color=colors[j], edgecolor="white", lw=.42, s=32)
    ax.scatter([ref[p]], [y], marker="D", s=54, color="#182631", edgecolor="white", lw=.8, zorder=4)
ax.set_yticks(range(5), labels)
ax.set_ylim(4.54, -.54)
ax.set_xlabel("Western minus Iberian Tàrrega group, cM per medieval–modern pair", labelpad=9)
ax.tick_params(length=0, pad=8)
ax.spines[:].set_visible(False)
ax.grid(axis="x", color="#dce3e5", lw=.55)
ax.set_axisbelow(True)
keys = [Line2D([], [], color=c, marker=m, ls="", ms=7) for c,m in
        [("#182631", "D")] + [(c, "o") for c in colors]]
fig.legend(keys, ["All pairs", "One medieval person", "One modern person", "One chromosome"],
           loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, .022), handletextpad=.25)
fig.savefig(figdir / "sharing.pdf", metadata={"CreationDate": None})
fig.savefig(figdir / "sharing.png", dpi=180)
