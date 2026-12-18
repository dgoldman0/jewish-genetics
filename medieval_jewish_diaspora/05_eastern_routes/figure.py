"""Plot the fixed-weight stress test and the simulated ability to separate the models."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import HERE, load

ink,muted,green,rust = "#182f46","#516479","#006d70","#ab4223"
plt.rcParams.update({"pdf.fonttype":42,"font.size":11,"text.color":ink,"axes.labelcolor":ink,
                     "xtick.color":muted,"ytick.color":muted})
fig = plt.figure(figsize=(12,6.0))
fig.text(.043,.914,"Two explanations for the eastern affinity at Erfurt",fontsize=19,weight="bold")
fig.text(.043,.852,"Both models include the Erfurt core and medieval Poland. The third reference is either Shekshovo or Jinan.",
         fontsize=11.5,color=muted)
a,b = [fig.add_axes(rect) for rect in [(.088,.258,.38,.433),(.586,.258,.38,.433)]]
for ax,title in [(a,"A   Which Jinan weights fit?"),(b,"B   Can we identify the generating model?")]:
    ax.text(-.06,1.218,title,transform=ax.transAxes,weight="bold",fontsize=12.2)
    ax.grid(axis="y",color="#dee4e7",linewidth=.8)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7)
for mode,label,col in [("all","All markers",green),("tv","Transversions",rust)]:
    p = [r for r in load("profile") if r["mode"]==mode]
    a.plot([float(r["jinan"])*100 for r in p],[float(r["max_z"]) for r in p],
           lw=2.3,color=col,marker="o" if mode=="all" else "s",ms=3.3,label=label)
a.legend(loc="lower left",bbox_to_anchor=(-.04,1.005),frameon=False,ncol=2,fontsize=10)
a.set_xlim(-.1,8.1)
a.set_ylim(0,1.09*max(float(r["max_z"]) for r in load("profile")))
a.set_xlabel("Fixed weight on Jinan (%)",labelpad=9)
a.set_ylabel("Largest error (standard errors)",labelpad=7)
a.axhspan(0,3,color="#eef6f4",zorder=-1)
a.axhline(3,ls="--",color=ink,lw=1.2)
a.text(7.8,2.55,"Below the limit",ha="right",va="top",fontsize=10)
for truth,dx,label,col in [("European",-.18,"Shekshovo",green),("Additional",.18,"Jinan",rust)]:
    r = [r for r in load("recovery") if r["truth"]==truth and float(r["equivalent"])==.03]
    v = [int(x["choose_europe" if dx<0 else "choose_extra"])/100 for x in r]
    bars = b.bar([i+dx for i in range(2)],v,width=.32,color=col,label=label,zorder=2.4)
    for bar,z in zip(bars,v):
        b.text(bar.get_x()+bar.get_width()/2,z-7,f"{z:.1f}%",color="white",ha="center",weight="bold")
b.set_xticks([0,1],["All markers","Transversions"])
b.set_xlim(-.55,1.55)
b.set_ylim(0,100)
b.set_ylabel("Correct classifications (%)",labelpad=7)
b.legend(loc="lower left",bbox_to_anchor=(-.04,1.005),frameon=False,ncol=2,fontsize=10)
b.axhline(80,ls="--",color=ink,lw=1.2)
b.text(1.5,83,"80% target",ha="right",fontsize=10)
fig.text(.043,.10,"A   The weight on Shekshovo can vary. Both marker sets meet the residual limits from 0% through 3% on the tested grid.",fontsize=10)
fig.text(.043,.048,"B   Each bar covers 10,000 trials with a 3% Jinan contribution or its closest European alternative. Ties count as unresolved.",fontsize=10)
dest = HERE/"figures"
dest.mkdir(exist_ok=True)
fig.savefig(dest/"routes.pdf",metadata={"CreationDate":None})
fig.savefig(dest/"routes.png",dpi=180)
