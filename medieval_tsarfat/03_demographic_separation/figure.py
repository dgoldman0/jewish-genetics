"""Plot the same eight sample selections on a sharing and a model-based time scale."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from records import HERE, OUT, read

INK, SUBTLE, RULE = "#172d40", "#445d70", "#d9e3e8"
ACROSS, WITHIN, AGE = "#9c421a", "#006b70", "#3f468c"
SELECTIONS = {
    "primary": "Western quartet and Erfurt core",
    "trio": "Original trio without ROQ1",
    "neither_kin": "Omit ROQ7",
    "swap_kin": "Replace ROQ7 with I14852",
    "swap_kin_AG": "Use I14852’s 1240k profile",
    "no_Twist": "Omit both combined Erfurt profiles",
    "no_long_runs": "Omit three people with long runs",
    "coverage": "At least 300,000 sites each",
}


def plot():
    sharing = {(r["sample"], r["group"]): float(r["cm8"]) for r in read(OUT/"sharing.tsv")
               if r["omit_chr"] == "0"}
    fits = {r["sample"]: r for r in read(OUT/"sensitivity.tsv")
            if r["omit_chr"] == "0" and r["min_cm"] == "8"}
    plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 11,
                         "text.color": INK, "xtick.color": SUBTLE, "ytick.color": INK,
                         "axes.labelcolor": INK})
    fig = plt.figure(figsize=(12.2, 6.4))
    fig.text(.025, .928, "Shared DNA in the Erfurt core and the western group at Tàrrega", weight="bold", fontsize=18)
    fig.text(.025, .874, "Autosomal segments at least 8 centimorgans (cM) long. Each row uses the same people in both panels.",
             color=SUBTLE, fontsize=11.5)
    left, right = [fig.add_axes([x,.255,w,.49]) for x,w in ((.283,.325),(.668,.296))]
    for ax, title, xmax, step, label in (
        (left, "A    Mean shared length per pair", 80, 20, "Centimorgans per pair"),
        (right, "B    Separation under isolation", 35, 5, "Generations before the older sample"),
    ):
        ax.text(0, 1.175, title, transform=ax.transAxes, weight="bold", fontsize=12.5)
        ax.set(xlim=(-3 if ax is left else -1,xmax+1), ylim=(len(SELECTIONS)-.5,-.5), xticks=range(0,xmax+1,step))
        ax.set_xlabel(label, labelpad=8)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=RULE, lw=.8)
        ax.axhspan(-.48,.48, color="#e9f3f4", zorder=-1)
        ax.tick_params(length=0, pad=9, axis="both")
        ax.spines[:].set_visible(False)
    left.set_yticks(range(len(SELECTIONS)), list(SELECTIONS.values()))
    left.get_yticklabels()[0].set_weight("bold")
    right.set_yticks([])
    left.legend(handles=[Line2D([], [], marker=m, ls="", color=c, label=t, ms=8)
                         for m,c,t in (("D",ACROSS,"Across groups"),("o",WITHIN,"Within Erfurt"))],
                ncol=2, loc="lower left", bbox_to_anchor=(0,1.02), borderaxespad=0,
                handlelength=1, handletextpad=.5, columnspacing=1.4, frameon=False, fontsize=10.5)
    right.legend(handles=[Line2D([], [], marker="o", lw=2.6, color=AGE,
                                 label="Best fit and support range", ms=7)],
                 loc="lower left", bbox_to_anchor=(0,1.02), borderaxespad=0, frameon=False, fontsize=10.5)
    for y, name in enumerate(SELECTIONS):
        x, z = (sharing[name,g] for g in ("WE","EE"))
        left.plot([x,z], [y,y], lw=1.9, color="#a0b4c0")
        for v, marker, color, side in ((x,"D",ACROSS,-1),(z,"o",WITHIN,1)):
            left.plot(v,y, marker, color=color, ms=7.5)
            left.annotate(f"{v:.1f}", (v,y), (side*9,0), textcoords="offset points",
                          ha="left" if side==1 else "right", va="center", color=color, fontsize=10)
        fit = fits[name]
        lo, best, hi = (int(fit[k]) for k in ("earliest_G","best_G","latest_G"))
        right.plot([lo,hi], [y,y], lw=3, color="#969dc9", solid_capstyle="round")
        right.plot(best,y,"o",ms=8,color=AGE)
        right.annotate(str(best),(best,y),(0,6),textcoords="offset points",
                       ha="center",va="bottom",color=AGE,fontsize=10)
    fig.add_artist(Line2D([.025,.97], [.125,.125], color=RULE, lw=1))
    fig.text(.025,.077,"The primary sample includes four people from Tàrrega and twelve from Erfurt. Pair means include zeroes.",
             color=SUBTLE,fontsize=10.5)
    fig.text(.025,.035,"Panel B conditions on each row’s segment count. Ranges include fits with twice the log likelihood loss ≤ 3.84.",
             color=SUBTLE,fontsize=10.5)
    dest = HERE/"figures"
    dest.mkdir(exist_ok=True)
    fig.savefig(dest/"sharing.pdf", metadata={"CreationDate": None, "Title": "Shared DNA in the Erfurt core and the western group at Tàrrega"})
    fig.savefig(dest/"sharing.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    plot()
