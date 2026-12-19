"""Separate the primary release, the shorter comparison, and the source-only candidates."""
from collections import Counter, defaultdict
from decimal import Decimal as D
from common import OUT, WORK, key, masked, read, require, save, vote


def eligible(x):
    return x["clean"]==x["raw"]==x["coverage"]=="1"


def classify(out=OUT):
    counts=read(out/"counts.tsv")
    by={(x["ref"],x["partition"]):x for x in counts}
    require(len(counts)==len(by),"duplicate votes")
    tests=[]
    for r in read(out/"tracts.tsv"):
        ref=r["ref"]
        length=D(r["end_cm"])-D(r["start_cm"])
        require(length>=6 and abs(length-D(r["length_cm"]))<D(".00051"),ref)
        require(int(r["clean"])==(not int(r["masked"]) and D(r["markers"])>=220*length),ref)
        excluded=masked(*(int(r[k]) for k in ("chrom","start_bp","end_bp")))
        votes=[]
        errors=[]
        for role in ("check","audit"):
            row=by.pop((ref,role),None)
            require((row is None)==excluded,("marker availability",ref))
            if excluded:
                votes.append("excluded")
                continue
            require(int(row["minimum"])==(12 if length>=12 else 6),ref)
            errors.append(D(row["map_error_cm"]))
            require(errors[-1]<D(".5"),"inspect map discrepancy")
            result=vote(row)
            require(row["result"]==result,ref)
            votes.append(result)
        if r["coverage"]=="0":
            status="coverage"
        elif not int(r["clean"]):
            status="region_or_density"
        elif not int(r["raw"]):
            status="source_failed"
        elif "fail" in votes:
            status="failed"
        elif "sparse" in votes:
            status="sparse"
        else:
            require(votes==["pass","pass"] and max(errors)<D(".1"),ref)
            status="main" if length>=12 else "exploratory"
        tests.append(dict(**r,check=votes[0],audit=votes[1],status=status))
    require(not by,"orphan counts")
    return tests


def decision(rows,coverage):
    if not coverage:
        return "coverage"
    if not rows:
        return "no_tract"
    for result in ("main","exploratory","failed","sparse","source_failed","region_or_density"):
        if any(x["status"]==result for x in rows):
            return result
    raise ValueError("unaccounted survey")


def run(out=OUT,work=WORK):
    tests=classify(out)
    groups=defaultdict(list)
    for t in tests:
        groups[key(t["a"],t["b"])].append(t)
    surveys=read(out/"surveys.tsv")
    people={x["person"]:x for x in read(out/"people.tsv")}
    ledger=[]
    for s in surveys:
        pair=key(s["a"],s["b"])
        rows=groups.pop(pair,[])
        cov=all(int(people[s[k]]["eligible"]) for k in ("left","right"))
        require(cov==int(s["coverage"]) and len(rows)==int(s["single"]) and
                all(all(r[k]==s[k] for k in ("left","right","stage","coverage")) for r in rows),pair)
        long=[r for r in rows if D(r["end_cm"])-D(r["start_cm"])>=12]
        ledger.append(dict(**s,main=decision(long,cov),with_short=decision(rows,cov),
                           long_n=len(long),primary=sum(x["status"]=="main" for x in rows),
                           short=sum(x["status"]=="exploratory" for x in rows)))
    require(not groups,"orphan segment")
    save(out/"review.tsv",ledger)
    save(out/"candidates.tsv",(r for r in tests if r["raw"]==r["clean"]=="1"))
    save(out/"segments.tsv",(dict(ref=r["ref"],check=r["check"],audit=r["audit"],status=r["status"])
                             for r in tests))
    source=[r for r in tests if r["stage"]=="4d" and r["kind"]=="CROSS_ERA"
            and r["raw"]==r["clean"]=="1"]
    require(len(source)==6,"new source list")
    save(out/"six.tsv",source)
    old=[r for r in tests if r["stage"]=="4b" and r["kind"]=="CROSS_ERA" and eligible(r)]
    forecast=[r for r in read(work/"forecast.tsv") if r["raw"]==r["clean"]=="1"]
    require(len(old)==len(forecast)==5 and
        {(r["left"],r["right"],r["chrom"],r["start_bp"],r["end_bp"]) for r in old}==
        {(r["older"],r["medieval"],r["chrom"],r["start_bp"],r["end_bp"]) for r in forecast},
        "forecast reconciliation")
    require(any(r["pairs"]=="416" and r["tier"]=="density" and r["cm"]=="6" and
                r["hit"]=="5" for r in read(work/"counts.tsv")),"forecast status")
    focals=[]
    for x in read(work/"focal.tsv"):
        a,b=x["lead_id"],x["med_id"]
        pair,=[r for r in ledger if r["left"]==a and r["right"]==b]
        overlap=max([D(0)]+[min(D(x["end_cm"]),D(r["end_cm"]))-max(D(x["start_cm"]),D(r["start_cm"]))
                for r in tests if r["left"]==a and r["right"]==b and r["chrom"]==x["ch"]
                and int(x["end_bp"])>=int(r["start_bp"]) and int(x["start_bp"])<=int(r["end_bp"])])
        require(overlap==D(x["anc_ov_cm"])==0,"changed focal result")
        focals.append(dict(stage=pair["stage"],a=pair["a"],b=pair["b"],chrom=x["ch"],
                         start_bp=x["start_bp"],end_bp=x["end_bp"],start_cm=x["start_cm"],end_cm=x["end_cm"],
                         overlap_cm=str(overlap),source_verdict=x["verdict"],survey=pair["with_short"]))
    require(len(focals)==11,"focal count")
    save(out/"focal.tsv",focals)
    counts=Counter((x["stage"],x["kind"],x["status"]) for x in tests)
    save(out/"totals.tsv",[dict(stage=g,kind=k,status=s,segments=n) for (g,k,s),n in sorted(counts.items())])
    print("Accepted main and exploratory",Counter((r["stage"],r["status"]) for r in tests
                                                    if r["status"] in ("main","exploratory")))


if __name__=="__main__":
    run()
