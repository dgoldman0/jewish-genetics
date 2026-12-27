"""Map the same calls before and after chromosome-wide filtering."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def table(name):
    with (HERE/"outputs"/(name+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def draw():
    unmerged=[r for r in table("reported") if (r["posterior"],r["minimum"],r["gap"])==("0.99","3","0")]
    filtered=table("filter_map")
    colors=["#234b76","#117667","#874e7d"]
    labels=["Tàrrega – Erfurt","Tàrrega – Tell Masaikh","Erfurt – Tell Masaikh"]
    ink="#17283c"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":ink,
                         "axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink})
    fig,axs=plt.subplots(2,1,figsize=(11,5.65),sharex=True)
    fig.subplots_adjust(left=.24,right=.97,bottom=.16,top=.82,hspace=.69)
    fig.text(.036,.917,"Chromosome 6   /   How filtering changes the three matches",
             fontsize=17,weight="bold")
    for n,ax in enumerate(axs):
        ax.set(xlim=(97.45,111.87),ylim=(-.57,2.8))
        ax.set_xticks(range(98,112,2))
        ax.set_yticks([2,1,0],labels=labels)
        ax.tick_params(axis="both",length=0,pad=8)
        ax.grid(axis="x",lw=.8,color="#d9e1e8")
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        caption=("A    Original estimates, with merging off" if n==0 else
                 "B    Markers with at least 99% genotype confidence in all three people")
        ax.text(-.28,1.09,caption,weight="bold",fontsize=12,transform=ax.transAxes)
        for i,pair in enumerate(("TE","TR","ER")):
            ranges=[(float(r["start_cm"]),float(r["end_cm"]))
                    for r in (unmerged,filtered)[n] if r["pair"]==pair]
            for a,b in ranges:
                ax.barh(2-i,b-a,left=a,height=.62,color=colors[i])
                ax.text(.5*(a+b),2-i,f"{b-a:.2f} cM",ha="center",va="center",color="white",weight="bold")
        if n==0:
            left,right=[r for r in unmerged if r["pair"]=="TE"]
            a,b=float(left["end_cm"]),float(right["start_cm"])
            ax.plot([a,b],[2,2],color="#c76b27",lw=2.5)
            ax.annotate("0.31 cM gap",xy=(.5*(a+b),2.02),xytext=(.5*(a+b),2.78),
                        ha="center",fontsize=10,color="#924111",weight="bold",
                        arrowprops=dict(arrowstyle="-",color="#c76b27",lw=1.3))
    axs[-1].set_xlabel("Chromosome 6 genetic position in centimorgans (cM)",labelpad=11)
    (HERE/"figures").mkdir(exist_ok=True)
    fig.savefig(HERE/"figures"/"matches.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw()
