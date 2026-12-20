"""Dependence on a selected family, repeated people and substitute sites."""
from collections import defaultdict
from itertools import combinations,product
from math import ceil
from statistics import mean

from cohort import STARTS, ORIGINS, saved, save, require
from ranking import partners
from affinity import FAMILY


def choices(out,method):
    rows = saved("affinity",out/"alternative") if method=="affinity" else saved("pools",out)
    return {k:[r["id"] for r in rows if r["branch"]==k and r.get("selected","1")=="1"] for k in ORIGINS}


def trimmed(path,people,exclude):
    ranked = defaultdict(set)
    site = people[FAMILY[0]]["site"]
    sizes = {q["comparison"]:ceil(int(q["eligible"])*.01)
             for q in saved("opportunities",path) if q["assay"]=="all"}
    for row in saved("leaders",path):
        c,a,b = row["comparison"],row["start"],row["other"]
        if row["assay"]!="all" or c=="MM":
            continue
        if exclude and people[b]["site"]==site:
            continue
        if len(ranked[c,a])<sizes[c]:
            ranked[c,a].add(b)
    require(all(len(v)==sizes[c] for (c,_),v in ranked.items()),"refill from top two percent")
    return ranked


def sensitivities(people,out,dest,common=False):
    results,summary = [], []
    for method in ("geographic","affinity"):
        path = out if method=="geographic" else out/"alternative"
        if common:
            path = out/"common"
        pools = choices(out,method)
        for remove in (False,True):
            ranked = trimmed(path,people,remove)
            # Each tuple retains one person from each older region and two from Marmara.
            series = defaultdict(list)
            for d,v,m in product(pools["D"],pools["V"],combinations(pools["M"],2)):
                group = dict(D=(d,),V=(v,),M=m)
                names = d,v,*m
                measure = [set.intersection(*partners(c,group,ranked)) for c in ("DV","DM","VM")]
                flags = ["all"]
                if set(names).isdisjoint(STARTS):
                    flags.append("substitutes_only")
                    if people[m[0]]["site"]!=people[m[1]]["site"]:
                        flags.append("different_sites")
                if group==ORIGINS:
                    summary.append(dict(matching=method,omit_site=int(remove),
                                        dv=len(measure[0]),dm=len(measure[1]),vm=len(measure[2]),
                                        people=",".join(sorted(set.union(*measure))) or "none"))
                for f in flags:
                    series[f,"overlaps"].append(sum(map(len,measure)))
                    series[f,"unique"].append(len(set.union(*measure)))
            for (draws,unit),counts in series.items():
                observed = series["all",unit][0]
                ge = sum(x>=observed for x in counts)
                results.append(dict(matching=method,omit_site=int(remove),draws=draws,unit=unit,
                                    observed=observed,mean=round(mean(counts),6),at_least=ge,
                                    selections=len(counts),upper=round(ge/len(counts),7)))
    save(dest,"sensitivity",results)
    save(dest,"shared",summary)
