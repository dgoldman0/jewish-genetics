"""Review public identities and assays and keep one representative per known repeat."""
import csv

from materials import check, source, PAIR, rows


def historical(paths):
    roster = source("roster")
    people = [r for r in source("quality") if r["exclude"]=="none"]
    chron = {r["master_id"] for r in source("dates")}
    survey = {r["genetic_id"]:r for r in source("survey")}
    core = {r["direct"]:r for r in source("network")}
    check(len(people)==5137 and len(survey)==2042 and len(core)==55,"Historical cohorts")
    ids = {v["id"] for v in people}
    check(len(ids)==len(people) and set(survey)<=ids and set(core)<=ids,"Network inclusion")
    burials = {v["person"]:v for v in source("burials")}
    with paths["anno"].open(encoding="utf-8-sig",errors="replace") as fp:
        annotations = {r[0]:r for r in csv.reader(fp,delimiter="\t") if r[0] in ids}
    check(ids==set(annotations)|set(burials),"Historical metadata coverage")
    alias = {r["olv"]:r["representative"] for r in source("burial_ids") if r["both"]=="1"}
    alias["SB671"] = "SB606"
    check(len(alias)==8 and {frozenset((k,v)) for k,v in alias.items()}==
          {frozenset((r["a"],r["b"])) for r in source("aliases")},"Repeat burials")
    for r in people:
        name = r["id"]
        orig = roster[int(r["idx"])]
        code = orig["master_id"]
        check((orig["genetic_id"],orig["full_date"],orig["assessment"],orig["data_type"])==
              (name,r["full_date"],r["release"],r["assay"]) and r["build"]=="GRCh37" and
              r["release"].lower()=="pass" and .45<=float(r["gc"])<.55,name)
        if name in burials:
            b = burials[name]
            check(b["source_pass"]=="YES" and b["date"]=="July 1348 CE" and b["build"]==r["build"]
                  and float(r["mean_ce"])==1348 and b["sites"]==r["snps1240k"]
                  and r["assay"]=="TW_WGS" and float(b["read_ct_pct"])/100==float(r["damage"])
                  and r["mt"]==f'[{b["mt_low"]},{b["mt_high"]}]',name)
        else:
            a = [x.strip() for x in annotations[name]]
            check(a[2]==code and a[12]==r["full_date"] and a[12] not in ("..","")
                  and round(1950-float(a[10]),1)==float(r["mean_ce"]) and a[21]==r["assay"]
                  and int(a[26])==int(r["snps1240k"]) and a[47]==r["release"]
                  and [a[k] for k in (39,40,42,43,48,7)]==
                  [r[k] for k in ("mt","damage","x","hapcon","warning","source")],name)
            check(name.endswith(".SG" if "Shotgun" in a[21] else ".TW" if "Twist" in a[21] else ".AG"),name)
        r.update(master=code,representative=alias.get(code,code),time="unresolved" if code in chron else "archive",
                 network=core.get(name,{}).get("role","outside"),survey=int(name in survey))
        if name in core:
            c = core[name]
            check(c["build"]==r["build"] and c["idx"]==r["idx"] and c["full_date"]==r["full_date"],name)
        r["include"] = int(code not in alias and code not in PAIR)
        r["clear"] = int(r["include"] and r["review"]=="none" and code not in chron)
    check(len({r["master"] for r in people})==5137 and sum(r["include"] for r in people)==5127,
          "Historical identities")
    check(all(r["representative"] in {v["master"] for v in people if v["include"]}
              for r in people if not r["include"] and r["master"] not in PAIR),"Aliases")
    return people


def modern(paths):
    participants = [r["person"] for r in source("participants")]
    names = [s.split()[1] for s in paths["fam"].read_text().splitlines()]
    pilot = {int(r["row"]) for r in source("people")}
    remain = [i for i in range(len(names)) if i not in pilot]
    labels = {v["orig_id"]:(v["broad_group"],v["fine_pop"]) for v in rows(paths["tsv"])}
    check([labels[names[i]] for i in remain]==[(r["broad"],r["population"]) for r in source("labels")],
          "Behar roster")
    bray = [s.split()[1] for s in paths["br_fam"].read_text().splitlines()]
    chosen = [bray.index(r["ind_id"]) for r in source("retained")
              if r["cohort"]=="GSE23636_unrel" and r["is_ancestry_outlier"]=="False"]
    check(len(remain)==1449 and len(chosen)==len(set(chosen))==467 and
          participants==[f"A{i:04}" for i in range(1449)]+[f"B{i:04}" for i in range(467)],"Modern roster")
    return {"AA":(len(names),remain,participants[:1449]),"BB":(len(bray),chosen,participants[1449:])}
