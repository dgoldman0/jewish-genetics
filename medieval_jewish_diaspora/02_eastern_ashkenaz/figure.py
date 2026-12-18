"""Conditional Erfurt residuals with jackknife intervals on the common marker set."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tables import HERE, OUT, read

figdir = HERE / "figures"
figdir.mkdir(exist_ok=True)
plt.rcParams.update({"pdf.fonttype":42, "font.size":10, "text.color":"#163347"})
fig, ax = plt.subplots(figsize=(9.6,5.35))
fig.subplots_adjust(left=.244, right=.78, top=.78, bottom=.236)
fig.text(.047,.923,"Erfurt’s residual affinity depends on the comparison population",
         fontsize=15,weight="bold")
fig.text(.047,.852,"The model compares Erfurt-EU with a reference weighted 69% Erfurt-ME and 31% medieval Polish.")
fig.text(.79,.794,"Z score",weight="bold")
ax.axvline(0,color="#53616c",lw=1)
rows = [r for r in read(OUT / "affinities.tsv") if r["variant"] == "primary" and r["weight"] == "0.31"]
refs = ["Mbuti","Yoruba","Karitiana","Papuan"]
for i,ref in enumerate(refs):
    if i:
        ax.axhline(i-.5,color="#d6e1e6",lw=.9)
    for mode,shift,color,shape in (("all",-.14,"#115977","o"),("tv",.14,"#ad4828","s")):
        r, = [t for t in rows if t["reference"]==ref and t["mode"]==mode]
        ax.errorbar(1e3*float(r["f4"]),i+shift,xerr=1960*float(r["se"]),color=color,fmt=shape,ms=6,
                    capsize=3,lw=1.6,label=("All sites" if mode=="all" else "Transversions") if i==0 else None)
        ax.text(1.02,i+shift,f'{float(r["z"]):+.2f}',color=color,va="center",transform=ax.get_yaxis_transform())
ax.set_yticks(range(4),["Han versus "+r for r in refs])
ax.set_ylim(3.52,-.52)
ax.set_xlim(-.36,.86)
ax.spines[:].set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis="x",color="#e2e8ec",lw=.65)
ax.tick_params(length=0,pad=8)
ax.set_xlabel("Residual f₄ × 1,000",labelpad=8)
fig.legend(loc="lower left",bbox_to_anchor=(.045,.02),ncol=2,frameon=False)
fig.text(.46,.051,"Lines show approximate 95% jackknife intervals.",fontsize=10)
fig.savefig(figdir / "erfurt.pdf",metadata={"CreationDate":None})
fig.savefig(figdir / "erfurt.png",dpi=180)
