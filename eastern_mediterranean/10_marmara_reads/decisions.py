"""Apply the two predeclared comparisons and summarize empirical windows using deposited precision."""
from materials import check


def outcomes(excess,leaveout,controls):
    def select(data,lead,arm,kind):
        return [v for v in data if (v["region"],v["arm"],v["kind"])==(lead,arm,kind)]

    for lead,n in (("first",7),("best",4)):
        result = []
        for arm in ("primary","strict","far30","separate"):
            for kind in ("all","tv"):
                row, = select(excess,lead,arm,kind)
                dropped = select(leaveout,lead,arm,kind)
                background = select(controls,lead,arm,kind)
                check(len(dropped)==n and len(background)>0,(lead,arm,kind))
                omit = [float(r["delta"]) for r in dropped if r["delta"]!="NA"]
                control = [float(r["delta"]) for r in background if r["delta"]!="NA"]
                better = "NA"
                lower = "NA"
                if row["delta"]!="NA":
                    val = float(row["delta"])
                    better = sum(t<=val for t in control)
                    lower = int(val<0)
                result.append(dict(region=lead,arm=arm,kind=kind,matched=row["matched"],
                                   delta=row["delta"],below=lower,drops=n,usable_drops=len(omit),
                                   negative_drops=sum(t<0 for t in omit),
                                   max_drop_delta=max(omit,default="NA"),windows=len(background),
                                   usable_windows=len(control),as_low=better))
        ok = all(r["below"]==1 and (r["arm"]!="primary" or r["negative_drops"]==n)
                 for r in result if r["arm"] in ("primary","strict"))
        for r in result:
            yield dict(**r,lead_passes=int(ok))
