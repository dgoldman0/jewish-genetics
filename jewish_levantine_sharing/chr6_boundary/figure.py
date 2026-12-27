"""Plot counts and two-site-set comparisons from the archived tables."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
OUT = HERE/"figures"
OUT.mkdir(exist_ok=True)
INK,DIM,GRAY = "#112f46","#4f6576","#e4ecf0"
H,M = "#9d4521","#08695f"
LABELS = {"syria":"Tell Masaikh   R3359","wgs":"Tàrrega   ROQ4","erfurt":"Erfurt   I13865"}


def select(name,**kwargs):
    with (HERE/"outputs"/(name+".tsv")).open() as f:
        return [r for r in csv.DictReader(f,delimiter="\t") if all(r[k]==str(v) for k,v in kwargs.items())]


def main():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,
                         "axes.labelcolor":INK,"xtick.color":DIM,"ytick.color":INK})
    fig = plt.figure(figsize=(11.2,7.2),dpi=132,facecolor="white")
    fig.text(.038,.94,"Chromosome 6   /   What the original reads show",fontsize=18,weight="bold")
    fig.text(.038,.877,"A    Read counts at six separated markers",weight="bold",fontsize=13)
    fig.text(.038,.835,"Tell Masaikh estimate",color=H,weight="bold")
    fig.text(.216,.835,"/",color=DIM)
    fig.text(.234,.835,"B0047 allele",color=M,weight="bold")
    fig.text(.36,.835,"A dash indicates no usable reads. Tàrrega uses the larger run alone.",color=DIM)
    a = fig.add_axes([.23,.573,.746,.232])
    a.set_xlim(-.5,5.5)
    a.set_ylim(-.55,3.45)
    a.axis("off")
    for j,(lib,label) in enumerate(LABELS.items()):
        y = 2-j
        a.text(-.66,y,label,va="center",ha="right",weight="medium")
        rows = select("version_sites",library=lib,group="six",trim=7)
        for i,r in enumerate(rows):
            x,z = int(r["H_calls"]),int(r["M_calls"])
            if not j:
                a.text(i,3.06,f'{int(r["bp"]):,}',ha="center",va="center",color=DIM,fontsize=10)
            a.add_patch(Rectangle((i-.49,y-.44),.98,.88,color="#f3f6f7" if x+z else "#fafbfb",lw=0))
            if x+z:
                a.text(i-.06,y,r["H"]+" "+str(x),color=H,ha="right",va="center",weight="bold" if x else "normal")
                a.text(i,y,"/",color="#9ba9b2",ha="center",va="center")
                a.text(i+.06,y,r["M"]+" "+str(z),color=M,ha="left",va="center",weight="bold" if z else "normal")
            else:
                a.text(i,y,"—",color=DIM,va="center",ha="center")
    fig.text(.038,.505,"B    Agreement with B0047 relative to 1,006 European comparison chromosomes",weight="bold",fontsize=13)
    fig.text(.038,.457,"One million bases on each side of 100,403,514, excluding the six markers and 54 previously selected sites.",color=DIM)
    for col,(code,heading) in enumerate((("all","All usable markers"),("tv","Transversions only"))):
        a = fig.add_axes([.178+.426*col,.183,.353,.192])
        a.set_title(heading,fontsize=11.5,loc="center",pad=9,color=INK)
        a.set_ylim(-.42,1.44)
        a.set_yticks([1,0],["Tell Masaikh","Tàrrega"] if col==0 else [])
        a.set_xlim(-14,32)
        a.set_xticks([-10,0,10,20,30])
        a.tick_params(length=0,pad=7)
        for spine in a.spines.values():
            spine.set_visible(False)
        a.grid(axis="x",color=GRAY,zorder=0)
        a.axvline(0,color="#9caeb8",lw=1,zorder=1)
        for y,lib in ((1,"syria"),(0,"wgs")):
            r, = select("contrasts",library=lib,panel="eur",trim=7,analysis="clean",
                        markers=code,same_sites=0)
            lo,hi = [float(r[side+"_gain"]) for side in ("left","right")]
            a.plot([lo,hi],[y,y],lw=2,c="#b6c4cb",zorder=2)
            for value,dy,marker,color in ((lo,.235,"s","#47566d"),(hi,-.25,"o","#00796e")):
                a.scatter(value,y,marker=marker,s=58,color=color,zorder=3)
                a.text(value,y+dy,f"{value:+.1f}",color=color,va="center",ha="center",weight="bold",fontsize=10)
    fig.text(.18,.086,"■   Left",weight="bold",color="#47566d")
    fig.text(.261,.086,"●   Right",weight="bold",color="#00796e")
    fig.text(.361,.086,"Percentage points above or below the expectation at the same sites.",color=DIM)
    fig.text(.038,.026,"Positions in base pairs on GRCh37. Seven bases trimmed at each end. Each covered site contributes equally to panel B.",fontsize=9.4,color=DIM)
    fig.savefig(OUT/"reads.png")
    plt.close(fig)


if __name__=="__main__":
    main()
