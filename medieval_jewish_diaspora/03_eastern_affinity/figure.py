"""Render the fitted contrasts and geographic recovery from the compact tables."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from panel import HERE, OUT, PROXIES, np, read

COLORS = ["#166565","#B84F26"]
INK = "#192F43"
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,"axes.labelcolor":INK,
                     "pdf.fonttype":42,"ytick.color":INK,"xtick.color":INK,"axes.edgecolor":"#ACB8C0"})
FIG = HERE/"figures"
FIG.mkdir(exist_ok=True)


def finish(fig,name):
    for ext in ("pdf","png"):
        fig.savefig(FIG/(name+"."+ext),dpi=165,metadata={"CreationDate":None} if ext=="pdf" else None)
    plt.close(fig)


def style(ax,labels):
    ax.set_ylim(len(labels)-.45,-.6)
    ax.set_yticks(np.arange(len(labels)),labels)
    ax.tick_params(axis="y",length=0,pad=12)
    ax.tick_params(axis="x",length=3,labelsize=10)
    ax.spines[["top","left","right"]].set_visible(False)
    for j in range(len(labels)):
        if j%2==0:
            ax.axhspan(j-.5,j+.5,fc="#F1F5F6",zorder=0)


def donors():
    rows = {(r["model"],r["mode"]):r for r in read(OUT/"europe.tsv") if r["variant"]=="main"}
    keys = ["Poland","OldRus","Ivanovo","Czechia","Hungary","Estonia","Russian","Ukraine"]
    labs = ["Poland","Gnezdovo","Ivanovo","Czechia","Hungary","Estonia","Vologda (modern)","Ukraine*"]
    fig,axes = plt.subplots(1,3,figsize=(11.2,6.3),gridspec_kw={"width_ratios":[.9,1,1]})
    fig.subplots_adjust(left=.18,right=.974,bottom=.18,top=.765,wspace=.15)
    fig.text(.045,.92,"How the European reference changes the Erfurt comparison",fontsize=17,weight="bold")
    fig.text(.045,.86,"Points show estimates with approximate 95% intervals.",fontsize=11)
    fig.legend([Line2D([0],[0],color=c,marker=m,lw=1.5,markersize=5) for c,m in zip(COLORS,["o","D"])],
               ["All markers","Transversions"],loc="upper right",ncol=2,frameon=False,bbox_to_anchor=(.98,.908))
    for j,(ax,col,title) in enumerate(zip(axes,["weight2","Han_Mbuti","Han_Karitiana"],
                                          ["European weight","Han relative to Mbuti","Han relative to Karitiana"])):
        style(ax,labs if j==0 else [""]*len(labs))
        if j:
            ax.axvline(0,c="#748391",lw=1,ls="--")
        for i,key in enumerate(keys):
            for mode,c,m,d in zip(("all","tv"),COLORS,("o","D"),(-.135,.135)):
                r = rows[key,mode]
                x = float(r[col])
                sd = float(r[col+"_se" if j else "se2"])
                scale = 1000 if j else 100
                # At the constrained zero boundary the symmetric interval has no meaning.
                ax.errorbar(x*scale,i+d,xerr=1.96*sd*scale if x!=0 else None,
                            color=c,fmt=m,ms=4.6,capsize=2.1,lw=1.35,mfc="white" if key=="Ukraine" else c)
        ax.set_title(title,fontsize=11.3,pad=10,weight="bold",color=INK)
        ax.set_xlabel("Residual × 1,000" if j else "Percent",labelpad=6)
        ax.set_xlim((-1.05,1.15) if j else (-2,55))
        ax.set_xticks([-1,-.5,0,.5,1] if j else [0,10,20,30,40,50])
    fig.text(.045,.035,"* The Ukrainian sample missed the western validation threshold. Its transversion weight reached the lower bound.",
             color="#45596C",fontsize=10.1)
    finish(fig,"europe")


def recovery():
    data = {(r["mode"],r["source"]):r for r in read(OUT/"recovery.tsv") if r["fraction"]=="0.03"}
    fig,axes = plt.subplots(1,2,figsize=(10.2,4.9))
    fig.subplots_adjust(left=.19,right=.963,bottom=.2,top=.72,wspace=.15)
    fig.text(.04,.90,"Can a 3% contribution be traced to the right region?",fontsize=16.5,weight="bold")
    fig.text(.04,.82,"Each row represents 10,000 simulations per marker set. Dark bars count correct assignments.",fontsize=10.8)
    labels = ["Sargatka","Kazakhstan","Mongolia","Kola Peninsula","Jinan"]
    for j,(mode,ax) in enumerate(zip(("all","tv"),axes)):
        style(ax,labels if j==0 else [""]*5)
        ax.set_title(["All markers","Transversions"][j],weight="bold",color=INK,pad=9,fontsize=12)
        ax.set_xlim(0,100.3)
        for i,name in enumerate(PROXIES):
            r = data[mode,name]
            det,correct = [float(r[k])*100 for k in ("detected","correct")]
            ax.barh(i,det,color="#BDC9D4",height=.59)
            ax.barh(i,correct,color=COLORS[j],height=.59)
            ax.text(correct+1.3 if correct<20 else correct-1.3,i,f"{correct:.1f}%",
                    va="center",ha="left" if correct<20 else "right",fontsize=9.6,weight="bold",
                    color=INK if correct<20 else "white")
        ax.axvline(80,ls="--",lw=1,c=INK)
        ax.set_xlabel("Percent of all simulations",labelpad=6)
    fig.text(.04,.035,"Gray shows detections assigned to a different region. The dashed line marks the 80% criterion.",fontsize=10.3)
    finish(fig,"recovery")


if __name__=="__main__":
    donors()
    recovery()
