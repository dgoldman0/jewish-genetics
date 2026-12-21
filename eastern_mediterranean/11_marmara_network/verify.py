"""Verify saved public results in a clean repository with the Python standard library."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import network

from decisions import GROUPS, TABLES, report
from materials import (current, ROOT, OUT, REPO, LO, HI, NAMES, PAIR, check, verify, stage, save, sha,
                       overlap, rows)


def get(k):
    return rows(OUT/(k+".tsv"))


def manifest(git):
    pins = {v["key"]:v for v in get("inputs")}
    check(len(pins)==len(get("inputs")),"Repeated source key")
    for r in pins.values():
        if r["kind"] in ("repo","local"):
            verify(REPO/current(r["file"]) if r["kind"]=="repo" else ROOT/r["file"],r)
    for r in rows(ROOT/"extra_pins.tsv"):
        check(all(pins[r["key"]][k]==v for k,v in r.items()),"Historical genotype provenance")
    if git:
        with TemporaryDirectory() as tmp:
            stage(Path(tmp))
            for name in ("inputs.tsv","entries.tsv"):
                check(sha(Path(tmp)/"outputs"/name)==sha(OUT/name),name)
    return lambda k:rows(REPO/current(pins[k]["file"]))


def scores(r):
    flags = []
    for pre in ("","strict_","global_"):
        def val(k):
            return float(r[pre+k])
        if pre!="global_":
            n,l,tv = [int(val(k)) for k in ("n","left_n","tv_n")]
            ok = (n>=40 and 10<=l<=n-10 and tv>=8)
            check(0<=val("contrary_tv")<=val("contrary")<=val("fixed")<=n,r["id"])
            if "copy1" in r:
                for j in ("1","2"):
                    e,c = "errors"+j,"copy"+j
                    check(val("contrary")<=val(e)<=val("fixed") and val(e+"_tv")<=val(e)
                          and val(e+"_left")<=val("fixed_left"),"Phased conflicts")
                    check(abs(val(c)-val(c+"_left")-val(c+"_right"))<2e-7,"Copy totals")
        else:
            ok = bool(int(r["covered"]))
        check(int(val("covered"))==ok and abs(val("total")-val("left")-val("right"))<2e-7,r["id"])
        flags.append(ok and min(val(x) for x in ("total","left","right","tv"))>0)
    check(int(r["primary_positive"])==flags[0] and int(r["stable"])==all(flags),r["id"])
    check(int(r["strict_n"])<=int(r["n"]),"Read filtering")


def populations(src):
    q = [r["id"] for r in src("quality") if r["exclude"]=="none" and r["id"].split(".")[0] not in PAIR]
    net = src("network")
    data = {}
    for k in GROUPS:
        z = get(k)
        data[k] = {r["id"]:r for r in z}
        check(len(z)==len(data[k]) and all(r["cohort"]==k for r in z),k)
        for r in z:
            scores(r)
    check(q==list(data["direct"]) and len(q)==5135,"Public historical subset")
    check(list(data["AA"])+list(data["BB"])==[r["person"] for r in src("participants")],"Modern order")
    core = [data["direct"][r["direct"]] for r in net]
    check(len(core)==55 and all(r["covered"]==r["representative"]=="1" for r in core),"Network coverage")
    check([r["id"] for r in core if r["stable"]=="1"]==["I26707.AG"],"Direct network results")
    for k,audit in (("imputed","imputation"),("extra","extra_qc")):
        check(list(data[k])==[r["person"] for r in get(audit)],k)
        for r in get(audit):
            v = data[k][r["person"]]
            check(v["n"]==r["high_confidence"] and v["representative"]==r["eligible"],k)
            if r["role"]!="duplicate":
                check(int(r["disagreements"])<=.05*int(r["homozygotes"]) and r["tv_disagreements"]=="0",k)
    for r in net:
        k = "imputed" if r["group"]=="06" else "extra"
        check(data[k][r["person"]]["representative"]==r["eligible"],r["person"])
    intact = [r["id"] for k in ("imputed","extra") for r in data[k].values()
              if r["representative"]=="1" and r["contrary"]=="0"]
    check(intact==["I26709.AG"],"Compatible unphased genotypes")
    r = data["extra"][intact[0]]
    check([int(r[k]) for k in ("fixed","errors1","errors2","strict_fixed","strict_errors1")]==
          [90,4,23,73,4] and float(r["left"])<0,"Dobrić diagnostics")
    return data


def locations(src,entries):
    hist = src("intervals")
    check(len(hist)==657 and len(src("entries"))==1566,"Prior intervals")
    check(len(entries)==3 and len(get("coordinates"))==3,"Intersection count")
    for e,r in zip(entries,get("coordinates"),strict=True):
        first,last = int(r["start_bp"]),int(r["end_bp_exclusive"])
        check(r["seed"]==e["seed"] and r["different"]==r["prior_overlaps"]=="0" and
              int(e["start_bp"])<=int(r["first"])<=int(r["last"])<=int(e["end_bp"]),r["seed"])
        check(not any(v["chrom"]=="18" and ((float(v["end_cm"])>LO and float(v["start_cm"])<HI) or
                  (int(v["start_bp"])<last and int(v["end_bp"])>=first)) for v in hist),"Historical overlap")
    check([r["bp"] for r in src("conflicts") if r["arm"]=="primary" and LO<=float(r["cm"])<HI]
          ==["30356647"],"Original disagreement")
    original = {(r["reference"],r["id"]):r for r in get("original")}
    regional = [r for r in src("regional") if r["part"]=="best"]
    check(len(original)==14102 and len(regional)==78,"Previous comparison counts")
    for r in regional:
        v = original[r["reference"],r["id"]]
        check(all(abs(float(v[k])-float(r[k]))<=5.01e-8 for k in
                  ("sites","match","left_sites","right_sites","ll","left","right","tv","tv_sites")),r["id"])
    check([(r["n"],r["fixed"],r["outside"]) for r in get("template")]==
          [("755","100","453"),("654","82","385")],"Shared read sites")
    check([r["checked_calls"] for r in get("arrays")]==["208656","51837"],"Aligned arrays")


def comparisons(data,entries):
    members,joint = get("members"),get("joint")
    check(len(members)==48 and len(joint)==12,"Window checks")
    for v in members:
        if v["region"]=="full":
            r = data[v["cohort"]][v["id"]]
            p = "" if v["arm"]=="primary" else "strict_"
            check(abs(float(v["score"])-float(r[p+"total"]))<2e-7 and
                  all(v[k]==r[p+k] for k in ("fixed","n","tv_n","contrary","contrary_tv")),v["id"])
    for arm,bad in (("primary",[1,2,3]),("strict",[1,2,2])):
        z = [v for v in joint if v["arm"]==arm and v["region"]=="intersection"]
        check([int(v["contrary"]) for v in z]==bad and tuple(v["erfurt"] for v in z)==NAMES,arm)
        check(all(int(v["compatible"])+int(v["contrary"])==int(v["fixed"])<=int(v["joint"]) for v in z),arm)
    targets = {(k,n) for k in ("direct","imputed") for n in NAMES}
    targets.update(("BB",r[k]) for r in entries for k in ("a","b"))
    check(len(get("power"))==len(targets)==12,"Insertion trials")
    for v in get("power"):
        k,n = v["cohort"],v["id"]
        targets.remove((k,n))
        r = data[k][n]
        check(v["n"]==r["n"] and r["total"]==v["observed"] and float(r["total"])<0 and
              v["trials"]=="1024" and v["at_or_below"]=="0","Insertion diagnostic")
        check(0<=int(v["recovered"])<=min(int(v["over_search"]),int(v["positive_parts"]))<=1024,n)
    for i,(v,w) in enumerate(zip(get("maxima"),get("extra_maxima"),strict=True)):
        check(v["trial"]==w["trial"]==str(i) and float(v["search"])==
              max(float(v[k]) for k in GROUPS if k!="extra"),"Search maxima")


def audit(git):
    src = manifest(git)
    entries = overlap(src("entries"))
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        save(tmp/"entries.tsv",entries)
        report_temp = {k:get(k) for k in (*GROUPS,"maxima","extra_maxima")}
        for k,v in report_temp.items():
            save(tmp/(k+".tsv"),v)
        report(tmp,src("network"),entries)
        save(tmp/"coordinates.tsv",get("coordinates"))
        network.review(src,tmp,get("direct"))
        for k in ("summary","review","entries","network","archived","proposals","layers"):
            check(sha(tmp/(k+".tsv"))==sha(OUT/(k+".tsv")),k)
    registry = get("network")
    check(len(registry)==379 and sum(int(v["covered"]) for v in registry)==377 and
          sum(int(v["stable"]) for v in registry)==3,"Release membership")
    check([int(v["overlap"]) for v in get("layers")]==[0,0,3,4,0,2,0,0],"Release overlaps")
    check(len(get("pending"))==16,"Overlap with pending cases")
    families = {(r["ref"],r["arm"],r["subset"]):r for r in get("transmission")}
    check(len(families)==40,"Transmission checks")
    for (ref,arm,part),r in families.items():
        check(int(r["joint"])==sum(int(r[k]) for k in ("assigned","opposing","both_het")) and
              int(r["assigned"])>=int(r["fixed"])==int(r["compatible"])+int(r["contrary"]),ref)
        if part=="all":
            check(all(int(r[k])==sum(int(families[ref,arm,s][k]) for s in ("left","right"))
                      for k in list(r)[3:]),"Transmission by half")
    locations(src,entries)
    comparisons(populations(src),entries)
    counts = [(5127,4175,55),(1449,1449,3),(467,467,2),(26,26,0),(23,23,0)]
    for v,ns in zip(get("summary"),counts,strict=True):
        check(tuple(int(v[k]) for k in ("included","covered","stable"))==ns and
              v["above_search"]==v["follow_up"]=="0" and v["search_cutoff"]=="31.7745167",v["cohort"])


def replay(other):
    table = OUT/"replay.tsv"
    if other:
        check(other.resolve()!=OUT.resolve(),"Use a separate output directory")
        results = []
        for k in TABLES:
            name = k+".tsv"
            a,b = sha(OUT/name),sha(other/name)
            check(a==b,name)
            results.append(dict(table=k,rows=len(get(k)),sha256=a,repeat_sha256=b))
        save(table,results)
    repeat = get("replay")
    check([v["table"] for v in repeat]==list(TABLES),"Replay inventory")
    for v in repeat:
        k = v["table"]
        check(sha(OUT/(k+".tsv"))==v["sha256"]==v["repeat_sha256"] and int(v["rows"])==len(get(k)),k)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true",help="reconstruct source manifest from Git")
    p.add_argument("--compare",type=Path,help="check a second execution and write its replay record")
    args = p.parse_args()
    audit(args.sources)
    replay(args.compare)
    print(f"Verified {len(TABLES)} repeated tables, 379 historical profiles and three earlier entries.")
