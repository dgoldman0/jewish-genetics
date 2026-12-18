"""Summarize the two-person comparisons, with zero matches and shared partners retained."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import fsum
import numpy as np
from common import PANELS,ASH,CONTROL,LENGTHS,people,rows,save,prior

GROUPS = people()
BY = {p:[i for i,(k,_) in GROUPS.items() if k==p] for p in PANELS+CONTROL+(ASH,)}
CALLS = rows("segments")
SIDES = ("Western_Ashkenazi","Eastern_Ashkenazi")


def select(method="pool",raw=False):
    return [r for r in CALLS if r["method"]==method and (raw or r["passes"]=="True")]


def table(method="pool",raw=False):
    lookup = defaultdict(list)
    for r in select(method,raw):
        lookup[int(r["left"]),int(r["right"])].append(float(r["cm"]))
    for panel,ix in BY.items():
        pairs = combinations(ix,2) if panel==ASH else product(ix,BY[ASH])
        for i,j in pairs:
            lengths = lookup[i,j]
            yield dict(method=method,panel=panel,left=i,right=j,side=GROUPS[j][1],
                       cm=round(fsum(lengths),3),maximum=max(lengths,default=0),
                       **{"n"+str(k):sum(v>=k for v in lengths) for k in (8,12,16,20)})


def describe(t):
    for panel in BY:
        for side in (("both",) if panel==ASH else ("both",)+SIDES):
            z = [r for r in t if r["panel"]==panel and side in ("both",r["side"])]
            hit = [r for r in z if r["n8"]]
            total = fsum(r["cm"] for r in z)
            left,right = ({r[k] for r in hit} for k in ("left","right"))
            n = {k:sum(r[k] for r in z) for k in ("n8","n12","n16","n20")}
            yield dict(method=t[0]["method"],panel=panel,side=side,pairs=len(z),matched=len(hit),
                       people=len(left|right if panel==ASH else left),partners=len(right) if panel!=ASH else "NA",
                       **n,tail=n["n12"]/n["n8"] if n["n8"] else "NA",cm=round(total,3),
                       cm_pair=total/len(z),largest=max(r["maximum"] for r in z),pair_max=max(r["cm"] for r in z))


def permutations(pairs):
    rng = np.random.default_rng(221206)
    for other in ("Morocco","Turkey"):
        ids = BY["Italy"]+BY[other]
        m,n = len(BY["Italy"]),len(BY[other])
        values = np.array([[sum(r[k] for r in pairs if r["left"]==i and r["panel"]!=ASH)
                            for k in ("n8","n12","cm")] for i in ids])
        mask = np.vstack([np.arange(m+n),rng.permuted(np.tile(np.arange(m+n),(19999,1)),axis=1)])<m
        a = mask@values
        b = values.sum(axis=0)-a
        for metric in ("tail","cm_pair","long_pair"):
            def statistic(z,size):
                if metric=="tail":
                    return np.divide(z[:,1],z[:,0],out=np.full(len(z),np.nan),where=z[:,0]>0)
                return z[:,2 if metric=="cm_pair" else 1]/(size*len(BY[ASH]))
            x,y = statistic(a,m),statistic(b,n)
            d = x-y
            valid = int(np.isfinite(d[1:]).sum())
            ge = int((d[1:]>=d[0]-1.e-12).sum())
            yield dict(compare=other,metric=metric,italy=x[0],other=y[0],difference=d[0],
                       ge=ge,valid=valid,p=(ge+1)/(valid+1) if np.isfinite(d[0]) else "NA")


def sensitivity(t):
    high = {(str(r["left"]),str(r["right"])) for r in t if r["cm"]>100}
    standard = select()
    def variants():
        yield "full","none",standard
        yield "regularized","none",select("regularized")
        yield "discovery","none",select(raw=True)
        yield "pair_limit","100",[r for r in standard if (r["left"],r["right"]) not in high]
        for side in SIDES:
            yield "keep",side,[r for r in standard if r["side"]==side]
        for i,(panel,_) in GROUPS.items():
            if panel in PANELS+(ASH,):
                yield "participant",i,[r for r in standard if str(i) not in (r["left"],r["right"])]
        for c in range(1,23):
            yield "chromosome",c,[r for r in standard if int(r["chrom"])!=c]
    for test,value,hits in variants():
        for panel in PANELS:
            z = [r for r in hits if r["panel"]==panel]
            y = sum(float(r["cm"])>=12 for r in z)
            yield dict(test=test,value=value,panel=panel,n8=len(z),n12=y,
                       tail=y/len(z) if z else "NA",cm=round(fsum(float(r["cm"]) for r in z),3))


def technical(t):
    controls = rows("shuffles")
    for panel,width in product(PANELS,(1,2)):
        trials = [r for r in controls if r["panel"]==panel and int(r["width"])==width]
        assert len(trials)==99
        for field in ("n8","n12"):
            truth = sum(r[field] for r in t if r["panel"]==panel)
            counts = [int(r[field]) for r in trials]
            yield dict(panel=panel,width=width,field=field,observed=truth,maximum=max(counts),
                       mean=sum(counts)/99,p=(1+sum(x>=truth for x in counts))/100)


def calibration():
    records = rows("calibration")
    for kind,size in product(("background","insert"),LENGTHS):
        z = [r for r in records if int(r["truth"])==size and r["kind"]==kind]
        yield dict(kind=kind,truth=size,**{k:sum(int(r[k]) for r in z) for k in ("trials","n8","n12","n16","n20")})


def main():
    a,b = list(table()),list(table("regularized"))
    save("pairs",a+b)
    save("totals",list(describe(a))+list(describe(b)))
    save("tests",permutations(a))
    save("sensitivity",sensitivity(a))
    save("continuity",technical(a))
    save("capture",calibration())
    save("inputs",rows("search_inputs")+rows("reference_inputs")+prior())


if __name__=="__main__":
    main()
