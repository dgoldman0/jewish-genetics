"""Absolute sharing predictions and leverage of participants and genomic intervals."""
from collections import Counter
import numpy as np
from common import ASH,LENGTHS,PANELS,rows,save
from summary import BY,select
from histories import T,hazard,counts,measured,ANCESTRAL,FOUNDER,SPLITS


def predictions():
    _,_,chrom,rates = measured()
    def above(length):
        d = np.maximum(chrom-length/100,0)
        return ((d>0).sum()+2*T*d.sum())*np.exp(-2*T*length/100)
    raw = counts(chrom,rates)
    nominal = np.column_stack([above(8),above(12)])
    restricted = raw.copy()
    for i,(l,r) in enumerate([(4,5),(5,7),(7,8)]):
        restricted -= (above(l)-above(r))[:,None]*rates[i]
    kernel = np.column_stack([raw,restricted,nominal])
    def info(split,n,f,m,w):
        base = hazard(split,n,f,split)
        later = hazard(split,n,f,m)
        target = ((1-w)*base+w*later)@kernel*4*180
        control = hazard(split,n,f,1)@kernel*4*153
        return dict(split=split,ancestral=n,founder=f,entry=m,weight=w,
                    **{pop+"_"+kind+str(threshold):z[2*i+j] for pop,z in (("italy",target),("within",control))
                       for i,kind in enumerate(("empirical","restricted","ideal"))
                       for j,threshold in enumerate((8,12))})
    for r in rows("scenarios"):
        yield info(int(r["split"]),int(r["ancestral"]),int(r["founder"]),int(r["entry"]),float(r["weight"]))
    for split in SPLITS:
        for n in range(100,min(ANCESTRAL),25):
            yield info(split,n,350,0,0.)


def leverage():
    z = [r for r in select() if r["panel"] in PANELS]
    hits = sorted([r for r in z if r["panel"]=="Italy"],key=lambda r:(int(r["chrom"]),int(r["start_bp"])))
    clusters = []
    last = None
    for r in hits:
        if r["chrom"]!=last or int(r["start_bp"])>end:
            last,end = r["chrom"],int(r["end_bp"])
            clusters.append([])
        end = max(end,int(r["end_bp"]))
        clusters[-1].append(r)
    def deletions():
        yield "none","all",z,0,0
        for p in PANELS+(ASH,):
            for k in BY[p]:
                yield "participant",k,[r for r in z if str(k) not in (r["left"],r["right"])],k,0
        for k in range(1,23):
            yield "chromosome",k,[r for r in z if int(r["chrom"])!=k],None,0
        for u in clusters:
            label = u[0]["chrom"]+"_"+u[0]["start_bp"]+"_"+str(max(int(r["end_bp"]) for r in u))
            yield "cluster",label,[r for r in z if r not in u],None,0
        for k in sorted({(r["left"],r["right"]) for r in hits}):
            yield "pair","_".join(k),[r for r in z if (r["left"],r["right"])!=k],None,1
    for kind,name,keep,i,lost in deletions():
        out = dict(drop=kind,who=name)
        for p in PANELS:
            denomin = (len(BY[p])-int(i in BY[p]))*(18-int(i in BY[ASH]))-(lost if p=="Italy" else 0)
            length = round(sum(float(r["cm"]) for r in keep if r["panel"]==p),3)
            out.update({p+"_cm":length,p+"_pairs":denomin,p+"_mean":length/denomin})
        yield out


if __name__=="__main__":
    save("absolute",predictions())
    save("leverage",leverage())
