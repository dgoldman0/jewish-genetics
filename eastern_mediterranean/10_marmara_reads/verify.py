"""Verify the compact evidence for chromosome 18 using only Python's standard library."""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from decisions import outcomes
from fetch import OUT, PEOPLE, ROOT
from materials import (BASE, DESIGN, GRID, REPO, REGIONS, CONFLICTS, STUDIES, check,
                       inputs, rows, save, sha, stage, verify)
import moving
from molecules import FOCAL, summarize

TABLES = ("map_audit","molecules","coverage","between","excess","controls","leaveout",
          "strata","conflicts","opposing","outcomes","moving","origins")
ARMS = ("primary","strict","far30","separate")
BLOCKS = {"slice%02d"%(k+1):(49+k*.75,49+(k+1)*.75) for k in range(14)}
AREAS = {**REGIONS,**BLOCKS}


def table(key):
    return rows(OUT/(key+".tsv"))


def close(s,v):
    if v is None:
        check(s=="NA",s)
    else:
        check(s!="NA" and math.isclose(float(s),v,abs_tol=1e-5), (s,v))


def keyed(data,*keys):
    index = {tuple(r[k] for k in keys):r for r in data}
    check(len(index)==len(data),keys)
    return index


def write_check(name,data):
    with TemporaryDirectory() as folder:
        f = Path(folder)/(name+".tsv")
        save(f,data)
        check(f.read_bytes()==(OUT/f.name).read_bytes(),name)


def sources(rebuild):
    pins = inputs()
    check(len(pins)==len(table("inputs")) and pins[str((ROOT/"DESIGN.md").relative_to(REPO))]["revision"]==DESIGN,
          "Source identities")
    for k,r in pins.items():
        if r["source"]=="jewish-genetics" and r["revision"]!="deposited":
            check(r["revision"] in (BASE,DESIGN,GRID),k)
            verify(REPO/k,r)
        check(len(bytes.fromhex(r["sha256"]))==32,k)
    if rebuild:
        with TemporaryDirectory() as tmp:
            stage(Path(tmp))
            for f in ("people.tsv","inputs.tsv"):
                check((Path(tmp)/"outputs"/f).read_bytes()==(OUT/f).read_bytes(),f)
    people = keyed(table("people"),"master_id")
    check(len(people)==2,"Sample count")
    for i,person in enumerate(PEOPLE):
        p = people[person,]
        check((p["sex"],p["lo"],p["hi"],p["code"],p["damage"],p["release"],p["library"],p["assay"],p["build"])
              ==(("F","1479","1635","ZK-77","0.103") if i==0 else ("M","1490","1639","M3b","0.101"))
              +("Pass","ds.half","1240k","GRCh37"),person)
        files = table(person+"_files")
        check(len(files)==2 and files==rows(STUDIES[i]/(person+"_files.tsv")),person)
        for v in files:
            pin = pins[Path(v["url"]).name]
            check(v["project"]==pin["source"]=="PRJEB54831" and v["person"]==person and
                  v["run"]==pin["revision"]==("ERR10043388","ERR10043389")[i] and
                  v["sha256"]==pin["sha256"] and v["size_bytes"]==pin["size_bytes"] and
                  len(bytes.fromhex(v["md5"]))==16,v)
        q, = table(person+"_qc")
        groups = rows(STUDIES[i]/(person+"_groups.tsv"))
        check(int(q["panel"])==int(q["markers"])==37150 and int(q["groups"])==len(groups)==(8,12)[i]
              and len({g["library"] for g in groups})==1 and q["person"]==person and
              int(q["mapped"])>=int(q["passing"])>=max(int(q["strict_reads"]),int(q["separate_reads"]))
              and int(q["primary"])>=max(int(q[k]) for k in ("strict","separate","covered"))
              and len(bytes.fromhex(q["sha256"]))==32,person)
        wins = table(person+"_windows")
        check([int(r["start_bp"]) for r in wins]==[15000001,28625001,33750001] and
              all(int(r["end_bp"])-int(r["start_bp"])==249999 and
                  int(r["primary"])>=max(int(r["strict"]),int(r["separate"]))>0 for r in wins),person)
    conflicts = rows(CONFLICTS)
    check(len(conflicts)==10 and int(conflicts[0]["bp37"])==FOCAL,"Known disagreements")
    write_check("molecules",summarize(conflicts))
    for r in table("molecules"):
        if int(r["bp"])==FOCAL and r["filter"]=="strict":
            print(r["person"],r["expected"],r["supporting_endpoints"],"strict endpoints, passes",r["passes"])


def coverage():
    m, = table("map_audit")
    check(int(m["joint"])==sum(int(m[k]) for k in ("retained","outside","excluded")) and
          int(m["panel"])==37150 and int(m["excluded"])<=37150 and int(m["grid"])<=37150,m)
    between = keyed(table("between"),"arm","region","kind")
    excess = keyed(table("excess"),"arm","region","kind")
    check(len(between)==len(excess)==len(ARMS)*len(AREAS)*2,"Dimensions")
    summary = keyed(table("coverage"),"arm")
    check(summary["primary",]["joint"]==m["retained"],"Map and coverage")
    for arm in ARMS:
        r = summary[arm,]
        check(int(r["joint"])==sum(int(r[k]) for k in ("exterior","flanks","full"))
              and r["full"]==between[arm,"full","all"]["sites"],arm)
        for index in (between,excess):
            counts = {}
            for name,(lo,hi) in AREAS.items():
                t = index[arm,name,"all"]
                v = index[arm,name,"tv"]
                check((float(t["lo"]),float(t["hi"]))==(lo,hi) and
                      all(t[k]==v[k] for k in ("sites","matched","unmatched","strata","background_sites"))
                      and int(t["sites"])<=int(between[arm,name,"all"]["sites"])
                      and int(t["sites"])<=int(index["primary",name,"all"]["sites"]),(arm,name))
                counts[name] = int(t["sites"])
            check(sum(counts[k] for k in BLOCKS)==counts["full"]==counts["first"]+counts["second"]
                  and counts["best"]+counts["shoulder"]==counts["first"],arm)
    for name in ("between","excess","controls","leaveout"):
        for r in table(name):
            check(int(r["sites"])==int(r["matched"])+int(r["unmatched"])
                  and 0<=int(r["matched"])<=int(r["sites"]),r)
            if not int(r["matched"]):
                check(r["between"]=="NA" and r.get("delta",r.get("delta_between"))=="NA",r)
                continue
            if name=="between":
                close(r["delta_between"],float(r["between"])-float(r["expected_between"]))
                continue
            for prefix in ("raw_","","expected_"):
                b,x,y = (float(r[prefix+k]) for k in ("between","woman","infant"))
                check(0<=min(b,x,y)<=max(b,x,y)<=1e6,r)
                close(r[prefix+"excess"],b-(x+y)/2)
            close(r["delta"],float(r["excess"])-float(r["expected_excess"]))
    return m


def standardization():
    """Independently weight the exported strata with scalar arithmetic."""
    bins = {}
    for r in table("strata"):
        k = (int(r["woman_bin"]),int(r["infant_bin"]),int(r["distance_bin"]))
        c = bins.setdefault((r["arm"],r["region"]),{})
        check(k not in c and 0<=min(k) and max(k[:2])<6 and k[2]<4 and int(r["sites"])>0,r)
        c[k] = r
    for arm in ARMS:
        bg = bins[arm,"exterior"]
        summary, = [r for r in table("coverage") if r["arm"]==arm]
        check(sum(int(v["sites"]) for v in bg.values())==int(summary["exterior"]),arm)
    for name in ("between","excess"):
        for r in table(name):
            if r["region"] not in REGIONS:
                continue
            a = r["arm"]
            bg = bins[a,"exterior"]
            f = {k:v for k,v in bins.get((a,r["region"]),{}).items()
                 if name=="between" or min(k[:2])>0}
            common = sorted(f.keys() & bg.keys())
            n = sum(int(f[k]["sites"]) for k in common)
            check(int(r["sites"])==sum(int(v["sites"]) for v in f.values()) and n==int(r["matched"])
                  and len(common)==int(r["strata"]) and
                  sum(int(bg[k]["sites"]) for k in common)==int(r["background_sites"]),r)
            if not n:
                continue
            for measure in (("between",) if name=="between" else ("between","woman","infant")):
                key = measure+("_tv" if r["kind"]=="tv" else "")
                close(r[measure],1e6*sum(float(f[k][key]) for k in common)/n)
                close(r["expected_"+measure],1e6*sum(float(bg[k][key])*int(f[k]["sites"])/
                                                      int(bg[k]["sites"]) for k in common)/n)


def windows(m):
    ix = keyed(table("excess"),"arm","region","kind")
    for arm in ARMS:
        for name in ("first","best"):
            lo,hi = REGIONS[name]
            width = hi-lo
            expected = [(lo+i*width,hi+i*width) for i in range(-100,100)
                        if float(m["min_cm"])<=lo+i*width and hi+i*width<=float(m["max_cm"])
                        and (hi+i*width<=38.5 or lo+i*width>=70)]
            for kind in ("all","tv"):
                key = arm,name,kind
                def group(t):
                    return [r for r in table(t) if (r["arm"],r["region"],r["kind"])==key]
                check([(float(r["lo"]),float(r["hi"])) for r in group("controls")]==expected,key)
                omissions = group("leaveout")
                check([r["omit"] for r in omissions]==[k for k,(s,t) in BLOCKS.items() if s>=lo and t<=hi],key)
                for r in omissions:
                    sub = ix[arm,r["omit"],kind]
                    for field in ("sites","matched"):
                        check(int(r[field])+int(sub[field])==int(ix[key][field]),r)
                    if min(int(r["matched"]),int(sub["matched"]))>0:
                        weighted = sum(float(z["delta"])*int(z["matched"]) for z in (sub,r))
                        close(ix[key]["delta"],weighted/int(ix[key]["matched"]))
    write_check("outcomes",outcomes(table("excess"),table("leaveout"),table("controls")))
    grid = table("moving")
    limits = (float(m["min_cm"]),float(m["max_cm"]))
    shapes = [(arm,name,zone,s,t) for arm in ARMS for name in ("first","best")
              for zone,s,t in moving.starts(REGIONS[name][1]-REGIONS[name][0],limits)]
    check([(r["arm"],r["region"],r["zone"],float(r["lo"]),float(r["hi"])) for r in grid]==shapes,
          "Control origins")
    check(all(int(r["matched"])+int(r["unmatched"])==int(r["sites"]) and
              ((int(r["matched"])==0)==(r["delta"]=="NA" and r["delta_tv"]=="NA")) for r in grid),
          "Moving control coverage")
    write_check("origins",moving.summarize(grid,table("controls"),table("excess")))
    for lead in ("first","best"):
        values = [r for r in table("outcomes") if r["region"]==lead]
        passed = all(r["delta"]!="NA" and float(r["delta"])<0 and
                     (r["arm"]=="strict" or int(r["negative_drops"])==int(r["drops"]))
                     for r in values if r["arm"] in ("primary","strict"))
        check({int(v["lead_passes"]) for v in values}=={int(passed)},lead)
        print(lead,"passes",passed)


def opposing():
    found = keyed(table("conflicts"),"arm","bp")
    for r in found.values():
        x,y = r["woman"],r["infant"]
        check(x!=y and x in "ACGT" and y in "ACGT" and
              int(r["tv"])==int((x in "AG")!=(y in "AG")) and
              min(int(r[k]) for k in ("depth_woman","depth_infant"))>=6 and
              int(r["distance"])>(30 if r["arm"]=="far30" else 0),r)
        p = found.get(("primary",r["bp"]))
        if p:
            check((x,y)==(p["woman"],p["infant"]),r)
    values = keyed(table("opposing"),"arm","region","depth")
    check(len(values)==len(ARMS)*(len(AREAS)+1)*2,"Opposing genotype dimensions")
    for (arm,name,threshold),r in values.items():
        def selected(a):
            def include(cm):
                return cm<38.5 or cm>=70 if name=="exterior" else AREAS[name][0]<=cm<AREAS[name][1]
            return {p for (k,p),z in found.items() if k==a and include(float(z["cm"]))
                    and min(int(z["depth_woman"]),int(z["depth_infant"]))>=int(threshold)}
        hits = selected(arm)
        other = "strict" if arm=="primary" else "primary"
        both = hits & selected(other)
        check(int(r["eligible"])>=len(hits)==int(r["conflicts"]) and
              int(r["tv"])==sum(int(found[arm,p]["tv"]) for p in hits) and
              int(r["joint_eligible"])>=len(both)==int(r["joint_conflicts"]) and
              int(r["joint_tv"])==sum(int(found[arm,p]["tv"]) for p in both) and
              int(r["joint_eligible"])<=min(int(r["eligible"]),int(values[other,name,threshold]["eligible"]))
              and int(values[arm,name,"10"]["eligible"])<=int(values[arm,name,"6"]["eligible"]),r)


def replay(other):
    copies = []
    for name in TABLES:
        p = OUT/(name+".tsv")
        h = sha(p)
        if other:
            path = other/p.name
            check(path.resolve()!=p.resolve() and path.read_bytes()==p.read_bytes(),p)
            h = sha(path)
        copies.append(dict(file=p.name,rows=len(rows(p)),sha256=sha(p),repeat_sha256=h))
    if other:
        save(OUT/"replay.tsv",copies)
    write_check("replay",copies)
    print("Verified",len(copies),"replayed tables")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare",type=Path)
    parser.add_argument("--sources",action="store_true")
    args = parser.parse_args()
    sources(args.sources)
    data = coverage()
    standardization()
    windows(data)
    opposing()
    replay(args.compare)
