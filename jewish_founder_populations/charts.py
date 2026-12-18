"""Two-column vector figures for the study reports."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

INK='#172e42'
TEAL='#08796d'
COPPER='#b4582a'
STEEL='#3d6696'

def panels(heading,left,right,subtitle):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':INK,'text.color':INK,'axes.titlecolor':INK,
                         'axes.edgecolor':'#abb8c1','pdf.fonttype':42,'font.family':'DejaVu Sans'})
    fig,axes=plt.subplots(1,2,figsize=(11.6,4.35))
    fig.subplots_adjust(left=.133,right=.974,top=.708,bottom=.19,wspace=.57)
    fig.text(.026,.895,heading,fontsize=16,fontweight='bold')
    fig.text(.026,.808,subtitle,fontsize=10)
    for a,title in zip(axes,(left,right)):
        a.set_title(title,loc='left',fontsize=11,fontweight='bold',pad=12)
        a.set_axisbelow(True)
        a.grid(axis='x',color='#e1e8eb',lw=.8)
        a.tick_params(length=0,pad=7)
        a.xaxis.set_major_locator(MaxNLocator(nbins=5))
    return axes

def bars(ax,names,values,unit,colors=TEAL):
    ax.barh(names,values,height=.57,color=colors)
    ax.axvline(0,lw=.8,color=INK)
    ax.invert_yaxis()
    ax.set_xlabel(unit,labelpad=8)

def finish(here):
    folder=here/'figures'
    folder.mkdir(exist_ok=True)
    for ext in ('pdf','png'):
        plt.savefig(folder/('comparison.'+ext),dpi=145,metadata={'CreationDate':None} if ext=='pdf' else {})
    plt.close()
