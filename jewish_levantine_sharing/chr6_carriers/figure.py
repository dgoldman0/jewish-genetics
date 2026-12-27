"""Show the observed and imputed genotypes behind the conditional reconstruction."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
INK, MUTED, TEAL, RUST = "#14364A", "#53697A", "#07685F", "#A33D23"
LIGHT, OPEN, RULE = "#D0ECE6", "#EEF2F6", "#C8D4DC"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"font.size":10})


def draw():
    with (HERE/"outputs/disputed.tsv").open() as f:
        markers = list(csv.DictReader(f,delimiter="\t"))
    assert len(markers)==18 and all(r["B0418"]==r["B0462"] for r in markers)
    fig = plt.figure(figsize=(13.1,6.4),facecolor="white")
    fig.text(.035,.92,"Which bases could the additional people share?",fontsize=18,weight="bold")
    fig.text(.035,.865,"Each cell gives the two alleles at one site on chromosome 6. The historical genotypes are imputed.",
             color=MUTED,fontsize=11.5)
    ax = fig.add_axes([.035,.215,.94,.60])
    ax.set_xlim(-4.1,18.65)
    ax.set_ylim(8.4,-2.65)
    ax.axis("off")
    ax.text(0,-2.1,"Six disputed sites",fontsize=12,weight="bold")
    ax.text(6.6,-2.1,"Twelve sites left open by the original four people",fontsize=12,weight="bold")
    rows = [("estimated","Modern estimate"),("R3359.SG","Tell Masaikh  ·  R3359"),
            ("ROQ4","Tàrrega  ·  ROQ4"),("B0418","B0418 and B0462"),("B0047","B0047"),
            ("B0168","B0168"),("B0258","B0258"),("B0458","B0458")]
    for y,(key,label) in enumerate(rows):
        ax.text(-4.08,y+.46,label,va="center",fontsize=10.7,weight="bold" if key in ("B0047","estimated") else "normal")
    for j,r in enumerate(markers):
        x = j+(.6 if j>=6 else 0)
        ax.text(x+.46,-.92,f"{int(r['bp'])/1e6:.3f}",ha="center",va="center",fontsize=8.5,color=MUTED)
        for y,(key,_) in enumerate(rows):
            value = r[key]
            if y==0:
                fill,fg = INK,"white"
            elif value==r["estimated"]*2:
                fill,fg = LIGHT,TEAL
            elif r["estimated"] in value:
                fill,fg = OPEN,INK
            else:
                fill,fg = RUST,"white"
            ax.add_patch(Rectangle((x,y),.93,.91,fc=fill,ec="none"))
            ax.text(x+.465,y+.46,value,color=fg,fontsize=10.3,ha="center",va="center",weight="bold" if fill!=OPEN else "normal")
    ax.text(-4.08,-.92,"Position in megabases",fontsize=9.5,va="center",color=MUTED)
    ax.plot([-4.08,18.53],[3.96]*2,color=RULE,lw=.7)
    for x,c,t in [(.035,LIGHT,"Both alleles match the estimate"),(.377,OPEN,"Either base is possible"),(.668,RUST,"Neither allele matches")]:
        fig.add_artist(Rectangle((x,.15),.019,.029,facecolor=c,transform=fig.transFigure))
        fig.text(x+.026,.163,t,fontsize=10.3,va="center")
    fig.text(.035,.088,"Sites are ordered by position in GRCh37 and spaced equally. The six disputed sites precede the window for B0047 and B0168.",
             fontsize=10,color=MUTED)
    fig.text(.035,.044,"The window for B0258 and B0458 ends at 105.539 megabases. Agreement at a site permits sharing on either chromosome copy.",
             fontsize=10,color=MUTED)
    (HERE/"figures").mkdir(exist_ok=True)
    fig.savefig(HERE/"figures/alleles.png",dpi=145)
    plt.close(fig)


if __name__=="__main__":
    draw()
