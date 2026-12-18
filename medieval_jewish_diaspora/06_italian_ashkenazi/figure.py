"""Compare the observed amount with the simulated length distributions."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from scipy.stats import binom
from common import HERE,rows,PANELS

ink,muted,green,rust = "#152d45","#495f71","#006d67","#ad431c"
plt.rcParams.update({"pdf.fonttype":42,"font.size":10.5,"text.color":ink,"axes.labelcolor":ink,
                     "xtick.color":muted,"ytick.color":muted})
fig = plt.figure(figsize=(12.3,6.3))
fig.text(.04,.919,"DNA shared with living Ashkenazi Jews",fontsize=19,weight="bold")
fig.text(.04,.858,"Italian Jewish participants shared more DNA overall. The lengths of the shared segments leave the timing open.",
         fontsize=11.5,color=muted)
a,b = [fig.add_axes(rect) for rect in [(.104,.26,.332,.425),(.556,.26,.406,.425)]]
for ax,name in [(a,"A   Length per pair"),(b,"B   Long segments among 56 Italian matches")]:
    ax.text(-.06,1.247,name,fontsize=12.5,weight="bold",transform=ax.transAxes)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
a.grid(axis="x",color="#dde4e7",lw=.7)
a.set_xlim(0,3.66)
a.set_ylim(2.5,-.5)
order = ["Italy","Turkey","Morocco"]
a.set_yticks(np.arange(3),order)
for i,name in enumerate(order):
    entry, = [r for r in rows("totals") if r["method"]=="pool" and r["panel"]==name and r["side"]=="both"]
    total = float(entry["cm_pair"])
    long = sum(float(r["cm"]) for r in rows("segments") if r["method"]=="pool" and
               r["passes"]=="True" and r["panel"]==name and float(r["cm"])>=12)/int(entry["pairs"])
    a.barh(i,total-long,height=.44,color=green)
    a.barh(i,long,height=.44,left=total-long,color=rust)
    a.text(total+.065,i,f"{total:.2f}",va="center",weight="bold")
a.set_xlabel("Mean centimorgans (cM) per pair",labelpad=10)
a.legend(handles=[Patch(color=green,label="8 to <12 cM"),Patch(color=rust,label="12 cM or longer")],
         frameon=False,loc="lower left",ncol=2,bbox_to_anchor=(-.06,1.036),fontsize=10)
b.grid(axis="y",color="#dde4e7",lw=.7)
b.set_xlim(-.6,15.6)
b.set_ylim(0,23.7)
b.set_xticks(np.arange(0,16,2))
b.set_xlabel("Number of segments reaching 12 cM",labelpad=10)
b.set_ylabel("Probability (%)",labelpad=8)
xx = np.arange(16)
for name,age,color,m in [("Older ancestry alone",0,green,"o"),("With later contact",20,rust,"s")]:
    s, = [r for r in rows("scenarios") if r["split"]=="35" and r["founder"]=="350" and
          r["ancestral"]=="2000" and int(r["entry"])==age and float(r["weight"])==(.15 if age else 0)]
    p = binom.pmf(xx,int(s["segments"]),float(s["expected_tail"]))
    b.plot(xx,p*100,lw=2,marker=m,color=color,label=name,ms=5)
b.axvline(6,color=ink,lw=1.3,ls="--",zorder=0)
b.text(6.35,21,"6 observed",weight="bold",va="center")
b.legend(frameon=False,loc="lower left",ncol=2,bbox_to_anchor=(-.04,1.036),fontsize=10)
fig.text(.04,.101,"A   Each community is paired with the same 18 Ashkenazi participants. Pairs with no detected segment count toward the mean.",fontsize=10)
fig.text(.04,.05,"B   Both models assume separation 35 generations ago. The second adds contact affecting 15% of lineages 20 generations ago.",fontsize=10)
dest = HERE/"figures"
dest.mkdir(exist_ok=True)
fig.savefig(dest/"sharing.pdf",metadata={"CreationDate":None})
fig.savefig(dest/"sharing.png",dpi=180)
