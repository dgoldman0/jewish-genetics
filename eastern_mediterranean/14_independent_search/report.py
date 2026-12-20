"""Build the compact historical interpretation from saved, chromosome-blind scans."""
from collections import Counter, defaultdict
from itertools import combinations,product
from statistics import mean,median
from cohort import (OUT, STARTS, ORIGINS, CHECKS, extra, saved, save, registry, require, pair)
from sensitivity import choices,sensitivities
from affinity import FAMILY


def approved():
    profiles = {r["id"]:int(r["root"]) for r in extra("profiles")}
    base = {r["person"]:r["direct"] for r in extra("base_people") if r["panel"]=="medieval"}
    edges = []
    for q,t in zip(extra("base_check"),extra("base_audit"),strict=True):
        require(all(q[k]==t[k] for k in ("a","b","source_row","chrom","start_bp","end_bp")),"baseline")
        if q["result"]==t["result"]=="pass":
            edges.append(pair(base[q["a"]],base[q["b"]]))
    edges += [pair(q["a"],q["b"]) for q in extra("edges") if q["tier"]=="main"]
    require((len(profiles),sum(profiles.values()),len(edges),len(set(edges)))==(379,28,139,70),"release")
    connected = {a for a in profiles if profiles[a]}
    while True:
        expanded = connected | {i for e in edges if connected.intersection(e) for i in e}
        if expanded==connected:
            break
        connected = expanded
    return profiles,set(edges),connected


def assess(rows,out):
    audits = {(r["start"],r["other"]):r for r in saved("audits",out)}
    leave = {(r["start"],r["other"]):r for r in saved("leave",out)}
    result = []
    for r in rows:
        a,b = key = r["start"],r["other"]
        z = float(r["all_z"])>=4.43 and float(r["tv_z"])>=2
        report = audits.get(key,{})
        kind = report.get("support","unfitted")
        data = leave.get(key,{})
        other_chr = float(data.get("all_z",0))>0 and float(data.get("tv_z",0))>0
        overlap = float(data.get("overlap",0))
        if kind=="segment":
            require(data,"missing test without strongest chromosome")
        result.append(dict(start=a,other=b,fit=int(r["tested"]),available=int(r["available"]),
                           hold=r["hold"],both=int(z),segment=int(kind=="segment"),
                           supported=int(kind!="unfitted" and kind!="none"),
                           passed=int(kind=="segment" and other_chr and overlap>=12 and
                                      r["hold"]=="none" and "duplicate" not in report["flags"])))
    return result


def summarize_search(reg,out,dest):
    p = reg.people
    profiles,edges,reachable = approved()
    survey = {r["master_id"] for r in extra("survey")}
    origins = set(STARTS)
    main = [q for q in assess(saved("screen",out),out) if q["start"] in origins]
    late = assess(saved("screen",out/"late"),out/"late")
    rows = []
    def count(label,group):
        rows.append(dict(scope=label,pairs=len(group),**{k:sum(r[k] for r in group)
            for k in ("available","fit","both","supported","segment","passed")},
            flagged=sum(q["hold"]!="none" for q in group),
            outside_survey=sum(reg.record[q["other"]]["master_id"] not in survey for q in group),
            prior_edge=sum(pair(q["start"],q["other"]) in edges for q in group)))
    for a in STARTS:
        count(a,[q for q in main if q["start"]==a])
    count("total",main)
    count("among_starts",[q for q in main if q["other"] in origins])
    count("historical_profiles",[q for q in main if q["other"] in profiles])
    count("reachable_from_medieval",[q for q in main if q["other"] in reachable])
    count("medieval_roots",[q for q in main if profiles.get(q["other"])==1])
    count("outside_survey",[q for q in main if reg.record[q["other"]]["master_id"] not in survey])
    for bound in (670,700,775):
        count("Venosa_"+str(bound),[q for q in main+late if q["start"]=="VEN015.AG" and
                                  float(p[q["other"]]["mean_ce"])<=bound])
    save(dest,"exposure",rows)
    require(not any(q["passed"] for q in main),"A new start needs review before the next round")
    # Review every origin, control, convergent person and high-scoring comparison.
    contacts = {q["other"] for q in saved("contacts",out) if q["assay"]=="all" and q["per_thousand"]=="10"}
    people = origins | contacts | set(FAMILY) | {x for edge in CHECKS for x in edge}
    people.update(q["other"] for q in main if q["both"] or q["supported"])
    people.update(q["other"] for q in saved("leaders",out/"common") if q["comparison"]=="DVM"
                  and q["assay"]=="all" and q["rank"]=="1" and q["start"] in origins)
    locus = {q["id"]:q for q in extra("original_locus") if q["cohort"]=="direct"}
    selected = []
    background = {j["genetic_id"]:j for j in extra("ancestry")}
    for a in sorted(people):
        raw,t = reg.record[a],p[a]
        old = locus.get(a,{})
        selected.append(dict(id=a,origin=int(a in origins),primary_contact=int(a in contacts),
                          survey=int(raw["master_id"] in survey),profile=int(a in profiles),
                          medieval=int(profiles.get(a,0)),reachable=int(a in reachable),
                          accepted_edges=sum(a in key for key in edges),
                          chr18_n=old.get("n","NA"),chr18_score=old.get("total","NA"),
                          chr18_final_quarter=old.get("right","NA"),chr18_tv=old.get("tv","NA"),
                          chr18_follow=old.get("follow","NA"),sex=raw["sex"],library=raw["udg"],
                          accession=raw["ena_link"],archive_group=raw["group_id"],
                          prior_distance=background.get(a,{}).get("min_dist4D_MedJew","NA"),
                          **{k:t[k] for k in ("country","site","mean_ce",
                          "full_date","assay","snps1240k","build","release","damage","mt","x",
                          "hapcon","review","warning","source")}))
    save(dest,"people",selected)
    gates = []
    for label,path in [("primary",out),("family",out/"alternative/family")]:
        for q in saved("audits",path):
            if not (label=="family" or
                    q["other"] in origins or q["other"] in contacts or q["control"]=="Hvar" or
                    float(q["all_z"])>=4.43 and float(q["tv_z"])>=2):
                continue
            fail = [k for k in ("k1_alt_gw_all","k1_ref_gw_all","k1_alt_gw_tv","k1_ref_gw_tv")
                    if float(q[k])<=0]
            gates.append(dict(test=label,**{k:q[k] for k in ("start","other","all_n","tv_n","all_z",
                        "tv_z","llr_all","llr_tv","ibd_cm_all","ibd_cm_tv","support")},
                        failed_alleles=",".join(fail) or "none",known=q["annotated"]))
    save(dest,"review",gates)


def first_places(reg,out,dest):
    people=reg.people
    leaders = [r for r in saved("leaders",out/"common") if r["assay"]=="all" and
               r["comparison"]=="DVM" and r["rank"]=="1"]
    first = {r["start"]:r["other"] for r in leaders}
    per_origin = [dict(start=a,other=b,site=people[b]["site"],country=people[b]["country"],
                       original=int(a in STARTS)) for a,b in first.items()]
    save(dest,"first",per_origin)
    results,distances,coincident = [],[],[]
    profiles = {q["id"]:q for q in saved("affinity",out/"alternative")}
    for method in ("geographic","affinity"):
        pool = choices(out,method)
        for k,ids in pool.items():
            others = [profiles[i] for i in ids if i not in STARTS]
            distances.append(dict(matching=method,region=k,controls=len(others),
                        sites=len({q["site"] for q in others}),
                        mean_distance=round(mean(float(q["rms"]) for q in others),9),
                        median_years=median(float(q["years_max"]) for q in others),
                        first=min(float(q["mean_ce"]) for q in others),
                        last=max(float(q["mean_ce"]) for q in others)))
        counts = defaultdict(list)
        for d,v,m in product(pool["D"],pool["V"],combinations(pool["M"],2)):
            ids = [first[a] for a in (d,v,*m)]
            sites = [people[b]["site"] for b in ids]
            regions = Counter(sites[:2])+Counter(set(sites[2:]))
            if max(regions.values())==3:
                coincident.append(dict(matching=method,site=sites[0],croatia=d,italy=v,
                                       turkey_a=m[0],turkey_b=m[1],first_ids=",".join(ids),
                                       originals=len(set((d,v,*m)).intersection(STARTS))))
            counts["same_site"].append(max(Counter(sites).values()))
            counts["regions"].append(max(regions.values()))
            counts["distinct_people"].append(len(set(ids)))
        for key,x in counts.items():
            above = sum(z<=x[0] if key=="distinct_people" else z>=x[0] for z in x)
            results.append(dict(matching=method,measure=key,observed=x[0],mean=round(mean(x),6),
                                tail="lower" if key=="distinct_people" else "upper",
                                extreme=above,total=len(x),fraction=round(above/len(x),7)))
    save(dest,"first_counts",results)
    save(dest,"coincident",coincident)
    save(dest,"matching",distances)


def build(out,dest):
    reg = registry()
    summarize_search(reg,out,dest)
    sensitivities(reg.people,out,dest)
    (dest/"common").mkdir(exist_ok=True)
    sensitivities(reg.people,out,dest/"common",common=True)
    first_places(reg,out,dest)


if __name__=="__main__":
    build(OUT,OUT)
