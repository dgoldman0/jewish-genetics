"""Follow-up comparisons specified after seeing the control failure."""
from collections import defaultdict
from statistics import mean, median

from inputs import CONTROL, D, OUT, VOTES, WORK, read, save
from historical import fmt, measurable


def run(out=OUT, work=WORK):
    by=defaultdict(list)
    for r in read(out/"observations.tsv"):
        by[r["ref"]].append(r)
    catalog=read(out/"catalog.tsv")
    rows=[]
    for control in CONTROL.values():
        regime=[r for r in catalog if r["control"]==control and r["minimum"]=="12" and r["hard"]=="0"]
        tracts=[by[r["ref"]] for r in regime if r["include"]=="1" and measurable(by[r["ref"]][0])]
        row=dict(control=control,unmasked=len(regime),sum_cm=f"{sum(D(r['length_cm']) for r in regime):.4f}",
                 measurable=len(tracts))
        ratios=[[] for _ in tracts]
        for part in VOTES:
            for scope in ("in","out"):
                fraction=lambda r:D(r[part+"_"+scope+"_diff"])/D(r[part+"_"+scope+"_n"])
                row[part+"_"+scope]=fmt(median(fraction(t[0]) for t in tracts))
            for i,(original,*peers) in enumerate(tracts):
                for tv in (False,True):
                    suffix="_tv" if tv else ""
                    denom="_in_tv" if tv else "_in_n"
                    def rate(x):
                        return D(x[part+"_in_diff"+suffix])/D(x[part+denom])
                    p=[rate(x) for x in peers if measurable(x)]
                    if p and mean(p)>0:
                        ratios[i].append(rate(original)/mean(p))
        eligible=[v for v in ratios if len(v)==4]
        row.update(matched=len(eligible),all_lower=sum(max(v)<1 for v in eligible),
                   below_rule=sum(max(v[::2])<D(".90") and max(v[1::2])<1 for v in eligible))
        rows.append(row)
    save(out/"background.tsv",rows)
    keep=defaultdict(list)
    for r in read(out/"replication.tsv"):
        if (r["series"]=="medieval" and r["control"]=="none" and r["measurable"]=="1" and int(r["peers"])):
            for group in ("all",r["band"]):
                keep[group,r["a"],r["b"]].append((int(r["both"]),int(r["peer_hits"])/int(r["peers"])))
    rows=[]
    for group in ("all","8-12","12-20","20+"):
        matrix=[v for (k,a,b),v in keep.items() if k==group]
        rates=[mean(mean(x[j] for x in v) for v in matrix) for j in (0,1)]
        rows.append(dict(band=group,segments=sum(map(len,matrix)),pairs=len(matrix),
                         original=fmt(rates[0]),substituted=fmt(rates[1])))
    save(out/"without_controls.tsv",rows)


if __name__=="__main__":
    run()
