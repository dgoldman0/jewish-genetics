"""Draw the two conditional tract likelihood curves from the archived measurements."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK, GREY, GREEN, RUST = "#15344B", "#495F71", "#086C62", "#AA4125"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "xtick.color": GREY,
                     "ytick.color": GREY, "font.size": 10.5})


def rows(name):
    with (HERE/"outputs"/(name+".tsv")).open() as f:
        return [r for r in csv.DictReader(f, delimiter="\t")
                if (r["span"], r["syria_ce"], r["gen_years"], r["model"]) ==
                ("measured", "741", "28", "tract")]


def plot():
    fig = plt.figure(figsize=(11.5, 6.0), facecolor="white")
    fig.text(.04, .91, "How the length cutoff changes the inferred date", weight="bold", fontsize=18)
    fig.text(.04, .855, "Tell Masaikh and Tàrrega    /    Chromosome 6    /    5.993 centimorgans (cM)",
             color=GREY, fontsize=11.5)
    ax = fig.add_axes([.093, .255, .85, .46])
    yr = np.arange(-2499, 742)
    rate = (741+1348-2*yr)/2800
    for k, color, ls, point, label in [(4, RUST, (0, (5, 3)), "s", "4 cM initial scan"),
                                        (5, GREEN, "-", "o", "5 cM follow-up")]:
        row, = [r for r in rows("lengths") if int(r["cutoff"]) == k]
        x = float(row["peak_year"])
        date = f"{1-round(x)} BCE" if x <= 0 else f"{round(x)} CE"
        excess = float(row["length_cm"])-k
        relative = lambda r: r*excess*np.exp(1-r*excess)
        ax.plot(yr, relative(rate), color=color, lw=2.5, ls=ls, label=label, zorder=3)
        ax.scatter([x], [1], marker=point, c=color, s=66, ec="white", lw=1, zorder=4, clip_on=False)
        ax.text(x, 1.055, date, ha="center", color=color, weight="bold", size=11)
        data = [r for r in rows("dates") if int(r["cutoff"]) == k]
        assert all(abs(relative((741+1348-2*int(r["year"]))/2800)-float(r["relative"])) < 1e-8
                   for r in data)
    fig.legend(loc="center right", bbox_to_anchor=(.965, .795), ncol=2, handlelength=2.7,
               frameon=False, fontsize=11)
    fig.text(.04, .775, "Relative likelihood", color=INK, weight="bold", fontsize=11.5)
    ax.set_xlim(yr[0], yr[-1])
    ax.set_ylim(0, 1.02)
    ax.set_xticks([-2499, -1999, -1499, -999, -499, 1, 741],
                  ["2500 BCE", "2000 BCE", "1500 BCE", "1000 BCE", "500 BCE", "1 CE", "741 CE"])
    ax.set_yticks([0, .25, .5, .75, 1], ["0", "0.25", "0.50", "0.75", "1.00"])
    ax.tick_params(length=0, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="y", color="#DCE4E8")
    ax.axvline(741, color=GREY, lw=1.4, ls=":")
    ax.set_xlabel("Possible date of the common ancestor", labelpad=11, fontsize=11.5, color=INK)
    fig.text(.04, .074, "The peaks fall 707 years apart for the same segment. Each curve is scaled to its own maximum.",
             fontsize=10.5)
    fig.text(.04, .034, "The calculation assumes one inherited segment, 28 years per generation and sample dates of 741 and 1348 CE.",
             fontsize=10.2, color=GREY)
    (HERE/"figures").mkdir(exist_ok=True)
    fig.savefig(HERE/"figures/likelihood.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    plot()
