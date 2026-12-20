"""Shift control windows only. Reuse the original depth, distance and exterior matching."""
import math

from materials import REGIONS, check

ZONES = ("exterior","left","right")


def starts(width,limits):
    for tick in range(math.ceil(4*limits[0]),math.floor(4*(limits[1]-width))+1):
        start = tick/4
        stop = start+width
        if stop<=38.5 or start>=70:
            yield "exterior",start,stop
        elif start>=38.5 and stop<=49:
            yield "left",start,stop
        elif start>=59.5 and stop<=70:
            yield "right",start,stop


def scan(arm,limits,profile,span,bg):
    from differences import LEADS, compare, totals
    for name in LEADS:
        lo,hi = REGIONS[name]
        for zone,s,t in starts(hi-lo,limits):
            sample = totals(profile,span(s,t))
            all_sites,tv = compare(sample,bg-sample if zone=="exterior" else bg,{})
            yield dict(arm=arm,region=name,zone=zone,lo=s,hi=t,sites=all_sites["sites"],
                       matched=all_sites["matched"],unmatched=all_sites["unmatched"],
                       delta=all_sites["delta"],delta_tv=tv["delta"])


def summarize(grid,controls,excess):
    index = {(r["arm"],r["region"],float(r["lo"])):r for r in grid}
    check(len(index)==len(grid),"Unique windows")
    for c in controls:
        r = index[c["arm"],c["region"],float(c["lo"])]
        check(r["zone"]=="exterior" and float(c["hi"])==float(r["hi"]) and
              r["delta" if c["kind"]=="all" else "delta_tv"]==c["delta"] and
              all(c[k]==r[k] for k in ("sites","matched","unmatched")),c)
    for arm,name in sorted({(r["arm"],r["region"]) for r in grid}):
        def select(data):
            return [r for r in data if (r["arm"],r["region"])==(arm,name)]
        targets = {r["kind"]:float(r["delta"]) for r in select(excess)}
        for zone in ZONES:
            windows = [r for r in select(grid) if r["zone"]==zone]
            scored = [r for r in windows if r["delta"]!="NA" and r["delta_tv"]!="NA"]
            a,t = targets["all"],targets["tv"]
            both = [(float(r["delta"]),float(r["delta_tv"])) for r in scored]
            yield dict(arm=arm,region=name,zone=zone,windows=len(windows),usable=len(scored),
                       with_unmatched=sum(int(r["unmatched"])>0 for r in windows),
                       min_matched=min(int(r["matched"]) for r in windows),
                       max_matched=max(int(r["matched"]) for r in windows),
                       as_low=sum(x<=a for x,y in both),as_low_tv=sum(y<=t for x,y in both),
                       as_low_both=sum(x<=a and y<=t for x,y in both),
                       minimum=min((x for x,y in both),default="NA"),
                       minimum_tv=min((y for x,y in both),default="NA"))
