"""Apply the fixed comparison rules to the saved scores. No genotype access required."""
from math import ceil
from bisect import bisect_left

from materials import rows, save, check

GROUPS = ("direct","AA","BB","imputed","extra")
TABLES = (*GROUPS,"source_check","arrays","template","coordinates","recovery","original","imputation","maxima","power",
          "members","joint","extra_qc","extra_maxima","summary","review","network","layers","proposals",
          "archived","transmission","pending")


def distribution(values):
    values = sorted(map(float,values))
    check(len(values)==1024,"Simulation count")
    return values,values[ceil(.95*(len(values)-1))]


def failures(row):
    problems = []
    if row["representative"]!="1":
        problems.append("excluded")
    if row["clear"]!="1":
        problems.append("review")
    for arm in ("","strict_","global_"):
        if row[arm+"covered"]!="1":
            problems.append(arm+"sparse")
        for k in ("total","left","right","tv"):
            if float(row[arm+k])<=0:
                problems.append(arm+k)
    return problems


def decisions(dest,network,earlier):
    main = rows(dest/"maxima.tsv")
    search,cutoff = distribution(r["search"] for r in main)
    core = {r["direct"]:r["role"] for r in network}
    imputed = {r["person"]:r["role"] for r in network}
    prior = {m[e]:m["seed"] for m in earlier for e in ("id","a","b")}
    summary,review = [],[]
    for key in GROUPS:
        secondary = key=="extra"
        null = rows(dest/"extra_maxima.tsv") if secondary else main
        peaks,local = distribution(r[key] for r in null)
        limit = max(local,cutoff) if secondary else cutoff
        records = rows(dest/(key+".tsv"))
        included = [r for r in records if r["representative"]=="1"]
        def total(r):
            return float(r["total"])
        ranked = sorted((r for r in included if r["covered"]=="1"),key=total,reverse=True)
        consistent = [r for r in ranked if r["stable"]=="1"]
        clear = [r for r in consistent if r["clear"]=="1"]
        def best(items):
            if items:
                return items[0]["id"],items[0]["total"]
            return "none","NA"
        summaries = dict(cohort=key,rows=len(records),included=len(included),covered=len(ranked),
                         positive=sum(int(r["primary_positive"]) for r in ranked),
                         stable=len(consistent),stable_clear=len(clear))
        for label,vals in (("top",ranked),("consistent",consistent),("clear",clear)):
            summaries[label],summaries[label+"_score"] = best(vals)
        summaries.update(cohort_cutoff=f"{local:.7f}",search_cutoff=f"{cutoff:.7f}",
                         above_cohort=sum(total(r)>local for r in ranked),
                         above_search=sum(total(r)>cutoff for r in ranked),
                         follow_up=sum(total(r)>limit for r in clear))
        summary.append(summaries)
        for rank,r in enumerate(ranked,1):
            name = r["id"]
            if (rank>3 and r["stable"]=="0" and name not in prior and
                    not (key=="direct" and name in core) and key not in ("extra","imputed") and
                    total(r)<=min(local,cutoff)):
                continue
            why = failures(r)
            if total(r)<=cutoff:
                why.append("search_cutoff")
            if secondary and total(r)<=local:
                why.append("secondary_cutoff")
            roles = core if key=="direct" else imputed
            review.append(dict(cohort=key,id=name,rank=rank,role=roles.get(name,"-"),entry=prior.get(name,"-"),
                               n=r["n"],total=r["total"],left=r["left"],right=r["right"],tv=r["tv"],
                               stable=r["stable"],review=r["review"],maxima_ge=len(peaks)-bisect_left(peaks,total(r)),
                               search_ge=len(search)-bisect_left(search,total(r)),
                               follow_up=int(not why),failed=",".join(why) or "none"))
    return summary,review


def report(dest,network,earlier):
    for name,data in zip(("summary","review"),decisions(dest,network,earlier),strict=True):
        save(dest/(name+".tsv"),data)
