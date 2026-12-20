"""Summarize the census, prior proposals and possible intervals. No network updates."""
from collections import Counter
from prepare import HIST, BACK, ROOT, OUT, FOCAL, LATER, check, rows, save

# Source rows are one-based spreadsheet rows, including headings.
DATES = {
    "I13867":("Waldman S2 T1",10,"45","undated individually"),
    "I14903":("Waldman S2 T1",35,"47","undated individually"),
    "I13866":("Waldman S2 T1",9,"46","undated individually"),
    "I14737":("Waldman S2 T1",15,"57","1296-1394 calCE"),
    "I26766":("Olalde S2 T1",107,"G 9","650-800 CE"),
    "I35081":("Olalde S2 T1",132,"G23, U-1786","650-870 CE"),
    "I20572":("Lazaridis S1",762,"18CS249","1325-1425 calCE (550±20 BP, PSUAMS-8791)"),
    "I20571":("Lazaridis S1",769,"18CS206","1444-1618 calCE (400±20 BP, PSUAMS-8836)")
}


def source(path):
    return rows(ROOT.parents[1]/path)


def intervals(text):
    if text in ("none","untested"):
        return []
    return [(int(c),float(a),float(b)) for c,a,b in (s.split(":") for s in text.split(","))]


def common(target,*others):
    c,start,end = target
    intersections = [(start,end)]
    for spans in others:
        intersections = [(max(a,lo),min(b,hi)) for a,b in intersections
                         for ch,lo,hi in spans if ch==c and min(b,hi)>max(a,lo)]
    return max((b-a for a,b in intersections),default=0.)


def read_summary():
    for prefix,targets in (("",FOCAL),("anatolia_",LATER)):
        def select(name,c,**terms):
            found = [r for r in rows(OUT/(prefix+name+".tsv")) if int(r["chrom"])==c and
                     all(r[k]==str(v) for k,v in terms.items())]
            r, = found
            return r
        for c,pair in targets.items():
            a,b,lo = pair[:3]
            hi = pair[3] if prefix else lo+12
            ref = "mixed" if prefix else "croatia"
            sim = select("recovery",c,group=ref,arm="reads",inserted=1)
            record = dict(west=a,east=b,chrom=c,start_cm=lo,end_cm=hi,reference=ref,
                          reads_cm=select("scans",c,group=ref,arm="reads",cost=10)["overlap_cm"],
                          tv_cm=select("scans",c,group=ref,arm="tv",cost=10)["overlap_cm"],
                          permissive_cm=select("scans",c,group=ref,arm="reads",cost=8)["overlap_cm"])
            for region in ("core","outside"):
                r = select("outside",c,group="both",region=region)
                record[region+"_sites"] = r["sites"]
                for k in ("between","between_tv"):
                    record[region+"_"+k+"_per_million"] = round(float(r[k])*1e6/int(r["sites"]),2)
            yield dict(**record,simulated=sim["runs"],recovered_half=sim["at_least_half"],
                       recovered_full=sim["full"],observed_loglr=sim["observed"],
                       lower_or_equal=sim["at_or_below"],decision="no_network_admission")


def statuses(name):
    status = source(HIST+name+"/status.tsv")
    return {(r["id"],s["id"]):v for i,r in enumerate(status[:-1])
            for s,v in zip(status[i+1:],r["later"],strict=True)}


def label(p):
    if p["region"]=="West":
        return p["role"].split("_")[-1].title()
    if p["master_id"] in ("syr005","syr013"):
        return "Tell Qarassa North"
    return p["site"].split(" (")[0]


def tables():
    meta = {r["id"]:r for r in source(HIST+"people.tsv")}
    direct = {(r["id1"],r["id2"]):r for r in rows(OUT/"direct/pairs.tsv")}
    prim = {(r["id1"],r["id2"]):r for r in rows(OUT/"short.tsv")}
    checks = {(r["id1"],r["id2"],r["arm"]):r for r in rows(OUT/"short_checks.tsv")}
    trials = {(r["a"],r["b"]):r["control"] for r in source(HIST+"review.tsv")
              if r["fit"]=="wide" and r["control"]!="-"}
    late = statuses("late")
    cross = {k:v for k,v in statuses("wide").items() if meta[k[0]]["area"]!=meta[k[1]]["area"]}
    check(set(prim)==set(direct)=={k for k,v in cross.items() if v=="s"} | set(trials), "Panel comparison keys")
    count,results,controls,prior,changes = {},[],[],[],[]
    for k,status in cross.items():
        a,b = sorted(k,key=lambda i:meta[i]["area"],reverse=True)
        x,y = meta[a],meta[b]
        year = float(y["mean_ce"])
        period = "1-500" if year<=500 else "501-999" if year<1000 else "1000-1850"
        groups = [("all","all"),("period",period),("west",label(x)),("region",y["region"]),
                  ("west_region",label(x)+"/"+y["region"])]
        for group in groups:
            cnt = count.setdefault(group,Counter())
            cnt["possible"] += 1
            cnt[{"s":"scored","o":"low_overlap","d":"damage"}[status]] += 1
            if late.get(k)=="s":
                cnt["late_scored"] += 1
        if k in late and late[k]!=status:
            changes.append(dict(west=a,east=b,late=late[k],wide=status))
        if status!="s":
            continue
        r = prim[k]
        calls = intervals(r["intervals"])
        total = Counter(direct_joint=int(direct[k]["joint"]),stable=int(direct[k]["evidence"]=="stable"),
                        primary=int(bool(calls)),long12=int(float(r["longest"])>=12))
        for c,lo,hi in calls:
            t = c,lo,hi
            tv,alt = [intervals(checks[k+(arm,)]["intervals"]) for arm in ("tv","regional")]
            dt,da,both = common(t,tv), common(t,alt), common(t,tv,alt)
            results.append(dict(west=a,east=b,western_site=label(x),eastern_site=label(y),region=y["region"],
                                west_date=x["full_date"],east_date=y["full_date"],west_assay=x["assay"],
                                east_assay=y["assay"],west_review=x["review"],east_review=y["review"],
                                chrom=c,start=lo,end=hi,cm=hi-lo,tv_cm=dt,alternative_cm=da,all_cm=both))
            for key,val in (("alt_any",da>0),("alt8",da>=8),("alt12",da>=12),("tv_any",dt>0),
                            ("all_any",both>0),("all8",both>=8),("all12",both>=12)):
                total[key] = max(total[key],int(val))
        for group in groups:
            count[group].update(total)
    for k,name in trials.items():
        calls = intervals(prim[k]["intervals"])
        tv,alt = [checks[k+(arm,)] for arm in ("tv","regional")]
        controls.append(dict(control=name,id1=k[0],id2=k[1],votes=direct[k]["priority_votes"],
                             longest=prim[k]["longest"],tv_longest=tv["longest"],alt_longest=alt["longest"],
                             max_common=max([common(t,intervals(tv["intervals"]),intervals(alt["intervals"]))
                                             for t in calls],default=0.)))
    for r in source(BACK+"review.tsv"):
        a,b = r["recent"],r["earlier"]
        k = (a,b) if (a,b) in cross else (b,a)
        if k not in cross:
            continue
        t = int(r["chrom"]),float(r["start_cm"]),float(r["end_cm"])
        entry = {f:r[f] for f in ("recent","earlier","window","chrom","start_cm","end_cm","starts","n","tv")}
        reg = direct[k]
        check(reg["joint"]=="0","Review the exact baseline and replay windows for new joint calls")
        calls = intervals(prim[k]["intervals"])
        tv,alt = [intervals(checks[k+(arm,)]["intervals"]) for arm in ("tv","regional")]
        read = any((a,b,t)==(i,j,(c,s,s+12)) for c,(i,j,s) in FOCAL.items())
        prior.append(dict(**entry,regional=reg["original"],direct_joint=reg["joint"],primary_cm=common(t,calls),
                          tv_cm=common(t,tv),alternative_cm=common(t,alt),any_primary_elsewhere=int(
                              any(ch!=t[0] or min(end,t[2])<=max(start,t[1]) for ch,start,end in calls)),
                          read_follow_up=int(read)))
    fields = ("possible scored low_overlap damage late_scored direct_joint stable primary long12 alt_any "
              "alt8 alt12 tv_any all_any all8 all12").split()
    coverage = [dict(group=g,category=v,**{k:count[g,v][k] for k in fields}) for g,v in sorted(count)]
    results.sort(key=lambda r:(-r["alternative_cm"],-r["cm"],r["west"],r["east"]))
    for c,(a,b,lo,hi) in LATER.items():
        check(any((r["west"],r["east"],r["chrom"],r["start"],r["end"],r["alternative_cm"])==
                  (a,b,c,lo,hi,hi-lo) for r in results), "Anatolian lead")
    people = []
    for c,pair in list(FOCAL.items())+list(LATER.items()):
        for ident in pair[:2]:
            r = meta[ident]
            source_table,row,burial,date = DATES[r["master_id"]]
            record = dict(id=ident,chrom=c,site=label(r),source_table=source_table,row=row,
                          grave_or_sample=burial,published_date=date,archive_date=r["full_date"])
            people.append(dict(**record,**{k:r[k] for k in ("sex","assay","build","library","snps1240k",
                             "release","damage","mt","x","hapcon","warning","gc","source","accession")}))
    return dict(coverage=coverage,changes=changes,intervals=results,controls=controls,backward=prior,
                burials=people,read_review=list(read_summary()))


if __name__=="__main__":
    for name,table in tables().items():
        save(OUT/(name+".tsv"),table)
