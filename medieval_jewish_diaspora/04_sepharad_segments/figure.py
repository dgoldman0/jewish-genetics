"""Show how much DNA matches and how widely the matches occur."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from common import HERE, TARGET, rows

ink, grey, light = "#152f45", "#53677a", "#dfe6e9"
tar, erf = "#006e68", "#ad431c"
plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink,
                     "xtick.color": grey, "ytick.color": ink, "pdf.fonttype": 42})
groups = ["Morocco", "Algeria, Libya, Tunisia", "Italy", "Bulgaria", "Turkey"]
def primary(key):
    return [r for r in rows(key) if r["sample"] == "Town" and r["min_cm"] == "8"]

data = {r["panel"]: r for r in primary("sharing")}
rates = {(r["panel"], r["metric"]): float(r["in_panel"])*100 for r in primary("regions")}
control = primary("continuity")
fig = plt.figure(figsize=(12.3, 6.35))
left = fig.add_axes((.233, .252, .31, .481))
right = fig.add_axes((.625, .252, .337, .481))
fig.text(.034, .918, "DNA shared with seven people buried at Tàrrega in 1348", fontsize=19, weight="bold")
fig.text(.034, .86, "Each row represents a modern Jewish sample. The comparison includes segments of at least 8 centimorgans (cM).",
         color=grey, fontsize=11.5)
def legend(ax, labels, colors):
    handles = [Line2D([], [], marker=m, ms=8, markerfacecolor=c, markeredgecolor=c, ls="")
               for m,c in zip(("o","D"),colors)]
    ax.legend(handles, labels, loc="lower left", ncol=2, frameon=False, borderpad=0,
              handletextpad=.4, columnspacing=1.3, handlelength=1, fontsize=10,
              bbox_to_anchor=(-.01, 1.016))
for ax,title in [(left, "A   Length shared with Tàrrega"), (right, "B   People with at least one match")]:
    ax.text(0, 1.145, title, transform=ax.transAxes, weight="bold", fontsize=12.5)
    ax.spines[:].set_visible(False)
    ax.set_ylim(4.5,-.5)
    ax.set_yticks(range(5))
    ax.tick_params(length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=light, linewidth=.7)
    for i in range(6):
        ax.axhline(i-.5, color=light, lw=.7)
left.set_yticklabels([f"{g}   ({data[p]['people']})" for g,p in zip(groups, TARGET)])
right.set_yticklabels([])
legend(left, ["Observed", "Highest after shuffling"], [tar,grey])
legend(right, ["Tàrrega", "Erfurt, seven of twelve"], [tar,erf])
left.set_xlim(0,2.08)
left.set_xticks([0,.5,1,1.5,2], ["0","0.5","1.0","1.5","2.0"])
left.set_xlabel("Mean cM per medieval–modern pair", labelpad=9)
right.set_xlim(0,100)
right.set_xticks([0,20,40,60,80,100])
right.set_xlabel("Share of each modern sample (%)", labelpad=9)
for i,p in enumerate(TARGET):
    observed = float(data[p]["cm_per_pair"])
    maximum = max(float(r["mosaic_max_cm"]) for r in control if r["panel"] == p) / int(data[p]["pairs"])
    left.plot([maximum,observed],[i,i],lw=2,color="#acc4c5")
    for x,c,m,sign in [(observed,tar,"o",1),(maximum,grey,"D",-1)]:
        left.scatter(x,i,s=75,marker=m,color=c,edgecolor="white",lw=.8,zorder=4)
        left.text(x+sign*.066,i,f"{x:.2f}",ha="left" if sign>0 else "right",va="center",fontsize=10,color=c)
    for metric,c,m,dy in [("Tarrega",tar,"o",-.145),("Erfurt",erf,"D",.145)]:
        v = rates[p,metric]
        y = i+dy
        right.plot([0,v],[y,y],color=c,alpha=.47,lw=2)
        right.scatter(v,y,s=75,marker=m,color=c,edgecolor="white",lw=.8,zorder=4)
        sign = 1 if v < 88 else -1
        right.text(v+sign*3,y,f"{v:.1f}%",ha="left" if sign>0 else "right",va="center",
                   fontsize=10,color=c,bbox=dict(facecolor="white",edgecolor="none",pad=.55))
fig.text(.034,.086,"A   The comparison preserves short blocks of DNA within each population, with 399 shuffles each at 1 and 2 cM.",fontsize=10)
fig.text(.034,.039,"B   Erfurt rates average all 792 subsets of seven burials. Match rates describe these samples and do not estimate ancestry proportions.",fontsize=10)
out = HERE / "figures"
out.mkdir(exist_ok=True)
fig.savefig(out/"sharing.pdf",metadata={"CreationDate":None})
fig.savefig(out/"sharing.png",dpi=175)
