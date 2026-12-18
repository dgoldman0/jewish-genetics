"""Decompose the change in the Polish benchmark across common marker sets and fits."""
from panel import MED, TEST, Panel, np, save
from moments import Sums, probes, se, summarize
from europe import variants


def main():
    p = Panel()
    g = p.groups
    eu,me = MED[:2]
    baseline = [g[eu],g[me],g["Poland"]]
    keep = baseline+[x for _,k,x in variants(p) if k in (eu,me,"Poland")]
    # The previous study required a call after every individual omission.
    prior = baseline+[x for name,k,x in variants(p) if k in (eu,me,"Poland")
                      and not name.startswith("omit_family_")]
    old = prior+[p.mean([j for j in p.ids[k] if j!=i]) for k in (eu,me) for i in p.ids[k]]
    axes = probes(g)
    rows = []
    for mask,refs,values in [("previous",axes[-4:],old),("plus_west",axes,old),("current",axes,keep)]:
        s = Sums(p,refs,values)
        for mode,n,(y,d) in s.samples([s.project(g[k]-g[me]) for k in (eu,"Poland")]):
            for fit in ("fixed","refit"):
                if fit=="refit" and mask=="previous":
                    continue
                if fit=="refit":
                    summary,_ = summarize(n,mode,"full",eu,"Poland",mask,y,[d])
                    w = summary["weight2"]
                else:
                    w = .31
                for j,k in enumerate(TEST,-4):
                    if fit=="fixed":
                        residual = y[:,j]-w*d[:,j]
                        value,sd = residual[0],se(n,residual)
                    else:
                        value,sd = summary[k],summary[k+"_se"]
                    rows.append(dict(mask=mask,mode=mode,fit=fit,sites=n.sum(),test=k,
                                     weight=w,estimate=value,se=sd,z=value/sd))
    save("benchmark",rows)


if __name__=="__main__":
    main()
