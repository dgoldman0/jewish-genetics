"""Observed mismatch at fixed targets and twelve equal-width intervals per comparison."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from roster import rows
from sources import HESI, ERF, GR21, SYR, CAT

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
FIG = HERE/"figures"
NAMES = {
    ("1q",HESI,ERF):"1q    Erfurt I14741",
    ("1q_full",HESI,ERF):"1q    Erfurt I14741, wider",
    ("2p",HESI,ERF):"2p    Erfurt I14741",
    ("2q",HESI,CAT):"2q    Tàrrega ROQ4",
    ("2q_core",HESI,CAT):"2q    Tàrrega ROQ4, overlap",
    ("2q_core",HESI,GR21):"2q    Erfurt I13863, overlap",
    ("1q",HESI,SYR):"1q    Tell Masaikh R3361",
    ("1q",SYR,ERF):"1q    Tell Masaikh and I14741",
    ("2q_core",CAT,GR21):"2q    ROQ4 and I13863, overlap"
}


def key(r):
    return r["window"],r["a"],r["b"]


def draw():
    data = {key(r):r for r in rows(OUT/"pair_summary.tsv")}
    ctrl = [s for s in rows(OUT/"read_controls.tsv") if s["trim"]=="standard" and
            s["markers"]=="all" and s["ref"]=="eur" and int(s["n"])]
    ink,muted,teal,gray = "#163144","#48657a","#006b62","#94adbd"
    fig = plt.figure(figsize=(11.4,6.6),facecolor="white")
    ax = fig.add_axes([.34,.195,.52,.59])
    fig.text(.035,.935,"How often do the two DNA reads disagree?",fontsize=18,weight="bold",color=ink)
    fig.text(.035,.88,"Each row compares sites outside the original search markers. Lower values indicate closer agreement.",
             fontsize=11,color=muted)
    fig.text(.035,.805,"Compared with Tell el-Hesi I11095",weight="bold",fontsize=10,color=ink)
    fig.text(.922,.805,"Sites",weight="bold",fontsize=10,ha="center",color=ink)
    ax.set_ylim(10.1,-.6)
    for i,(k,name) in enumerate(NAMES.items()):
        y = i if i<7 else i+1.15
        r = data[k]
        vals = sorted(float(s["mm"]) for s in ctrl if key(s)==k)
        # Small deterministic offsets to separate similar values.
        offsets = [0,.12,-.12,.055,-.055,.17,-.17]
        placed = []
        for x in vals:
            off = next((v for v in offsets if not any(abs(x-a)<.007 and abs(v-b)<.09 for a,b in placed)),0)
            placed.append((x,off))
        ax.scatter(vals,[y+off for x,off in placed],s=26,edgecolor="white",linewidth=.45,color=gray,zorder=2)
        ax.scatter([float(r["mismatch"])],[y],s=90,marker="D",edgecolor="white",linewidth=1.2,color=teal,zorder=3)
        ax.text(-.585,y,name,transform=ax.get_yaxis_transform(),va="center",fontsize=10.5,color=ink)
        ax.text(1.12,y,r["n"],ha="center",va="center",transform=ax.get_yaxis_transform(),fontsize=10.5,color=ink)
    ax.text(-.585,7.19,"Other pairs",transform=ax.get_yaxis_transform(),va="center",weight="bold",fontsize=10,color=ink)
    ax.set_xlim(left=0)
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.set_yticks([])
    ax.tick_params(axis="x",length=0,pad=8,colors=muted)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x",color="#dbe5eb",linewidth=.8)
    ax.scatter([],[],s=65,color=teal,marker="D",label="Selected interval")
    ax.scatter([],[],s=28,color=gray,label="Nearby windows")
    ax.legend(loc="lower center",bbox_to_anchor=(.50,1.0),ncols=2,frameon=False,
              labelcolor=muted,fontsize=10,columnspacing=1,handletextpad=.4)
    fig.text(.035,.082,"The overlap is the shorter interval inside the Tàrrega match. Repeated windows reuse the same DNA.",
             fontsize=10,color=muted)
    fig.text(.035,.042,"Sites are positions with a read in both people. The 12 comparison windows per row have the same physical length.",
             fontsize=10,color=muted)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG/"read_comparison.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    draw()
