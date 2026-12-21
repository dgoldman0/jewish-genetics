"""Check archive identities, controls, all four comparisons and the byte-for-byte replay."""
import argparse
from itertools import product, combinations_with_replacement, combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from prepare import current, registered_metadata, NEW, CHROMS, INNER, OUT, ROOT, RUNS, check, rows, save, sha, stage
from study import BABY, MAN, YOUNG, WOMAN, CASES, GRAVE7
from summary import report

PREVIOUS = ROOT.parent/"04_erfurt_connections/outputs"
EARLIER = ROOT.parent/"07_erfurt_zeytinliada/outputs"
ARMS = ("reads","no_extra","lower_error","tv","cost8","cost12","single")
FIELDS = ("total8","total12","n12","longest")
PRIMARY = ("scans tracts markers off_panel single references transmission banks fits recovery "
           "confusion controls conflicts matched power").split()
FURTHER = "template scores ranks comparisons additional reserved same_positions".split()


def table(name):
    return rows(OUT/(name+".tsv"))


def replay(repeat=None):
    files = FURTHER+[case+"/"+k for case in CASES for k in PRIMARY]
    files += [r["folder"]+"/"+k for r in table("additional") for k in
              ("markers","conflicts","selection","simulation")]
    records = []
    for name in sorted(files):
        f = name+".tsv"
        h = sha(OUT/f)
        other = sha(repeat/f) if repeat else h
        check(h==other,f)
        records.append(dict(file=f,first=h,repeat=other))
    if repeat:
        save(OUT/"replay.tsv",records)
    else:
        check(records==table("replay"),"Repeat results")
    print("Matched",len(files),"numerical tables")


def sources(method):
    pins = table("inputs")
    for r in pins:
        if r["source"]=="jewish-genetics":
            path = ROOT/r["file"] if r["revision"]=="deposited" else ROOT.parents[1]/current(r["file"])
            check(registered_metadata(path)==(int(r["size_bytes"]), r["sha256"]),path)
    if method:
        with TemporaryDirectory() as tmp:
            f = Path(tmp)/"manifest.tsv"
            stage(method.resolve(),Path(tmp)/"stage",f)
            check(sha(f)==sha(OUT/"inputs.tsv"), "Manifest reproduction")
    source = table("archive")
    check(len(source)==4 and sum(int(r["size_bytes"]) for r in source)==1172002384, "Archive size")
    people = {r["id"]:r for r in table("people")}
    for i,person in enumerate(NEW):
        meta = people[person+".AG"]
        check(meta["master_id"]==person and meta["basis"]==("direct" if i==0 else "context"),person)
        check(meta["build"]=="GRCh37" and meta["release"]=="Pass" and meta["review"]=="none",person)
        archive = table(person+"_files")
        check(len(archive)==2, person)
        for r in archive:
            check({k:v for k,v in r.items() if k!="sha256"} in source and
                  (r["project"],r["run"],r["sample"])==RUNS[i], r)
            check(any(p["file"]==Path(r["url"]).name and p["sha256"]==r["sha256"] and
                      p["revision"]==r["run"] for p in pins),r["url"])
        qc, = table(person+"_qc")
        groups = table(person+"_groups")
        libs = {v["library"] for v in table("libraries") if v["id"]==meta["id"]}
        sample = person
        check(len(groups)==int(qc["groups"]) and {r["library"] for r in groups}==libs
              and all(r["sample"]==sample and r["assay"]==meta["assay"] for r in groups),person)
        check(qc["grid"]=="1145078" and qc["additional"]=="98453" and
              0<=int(qc["high"])<=int(qc["confident"])<=int(qc["covered"])<=1243531 and
              0<int(qc["passing"])<=int(qc["primary"]), qc)
        check([int(r["chrom"]) for r in table(person+"_checks")]==[4,9,11,13]+[c for c in CHROMS[person] for _ in range(2)] and
              all(0<int(r["filtered_bases"])<=int(r["raw_bases"]) for r in table(person+"_checks")), person)
        small,medium,high = table(person+"_agreement")
        check([int(r["min_depth"]) for r in (small,medium,high)]==[3,6,10] and
              int(small["sites"])>=int(medium["sites"])>=int(high["sites"]) and
              int(small["sites"])>=1000 and int(small["disagreed"])<.025*int(small["sites"]),person)


def intervals(s):
    if s=="none":
        return []
    return [(int(c),float(lo),float(hi)) for c,lo,hi in (v.split(":") for v in s.split(","))]


def scan_check(r):
    parts = intervals(r["intervals"])
    lengths = [b-a for _,a,b in parts]
    check(all(1<=c<=22 and b-a>=8 for c,a,b in parts) and parts==sorted(parts),parts)
    expected = [sum(lengths),sum(l for l in lengths if l>=12),sum(l>=12 for l in lengths),max(lengths,default=0)]
    check(expected==[float(r[k]) for k in FIELDS] and 0<int(r["bins"])<=int(r["sites"]),r)
    return parts


def fixed(by,table,ids):
    data = table("markers")
    check(len(data)==36, "Marker comparisons")
    for k,m in product(("difference","opposite","depth10"),("grid","grid_tv","extra","extra_tv")):
        a,b,c = [r for r in data if r["arm"]==k and r["markers"]==m]
        for field in ("sites","observed","matched","seen","expected"):
            check(abs(float(a[field])-float(b[field])-float(c[field]))<2e-6,(k,m,field))
    data = table("off_panel")
    check(len(data)==18 and len({r["excluded"] for r in data})==1,"Off panel")
    for group in ("both",*(i.split(".")[0]+"_depth2" for i in ids)):
        d = {r["region"]:r for r in data if r["group"]==group}
        for field in ("sites","between","between_tv","within","within_tv"):
            if group=="both" and field.startswith("within"):
                continue
            check(abs(float(d["core"][field])-float(d["first"][field])-float(d["second"][field]))<2e-8,field)
            if field!="sites":
                for r in d.values():
                    if int(r["sites"]):
                        check(abs(float(r[field])*1e6/int(r["sites"])-float(r[field+"_per_million"]))<.0051,field)
                    else:
                        check(r[field+"_per_million"]=="NA",field)
    power = table("power")
    check(len(power)==len({r["seed"] for r in power})==12,"Diagnostic replicates")
    for r in power:
        check(2048==int(r["runs"])>=int(r["any"])>=int(r["at_least_8"])>=int(r["at_least_half"])>=
              int(r["full"])>=0 and 0<=int(r["at_or_below"])<=2048,"Recovery count")
        if r["group"]=="mixed" or r["arm"]=="reads":
            target = by[r["arm"] if r["group"]=="mixed" else r["group"]]
            check((r["observed"],r["sites"])==(target["grid_ll"],target["grid_sites"]),"Observed score")


def pedigree(by,table):
    names = ["background"]+[f"{k}_{i}" for k in ("direct","full","half") for i in range(1+(k=="half"),8)]
    names.extend(f"double_{i}_{j}" for i,j in combinations_with_replacement(range(4,8),2))
    check([r["model"] for r in table("transmission")]==names and len(names)==31,"Pedigrees")
    for r in table("transmission"):
        for k in ("one","two"):
            check(int(r["replicates"])==8192 and abs(float(r["observed_"+k])-float(r["expected_"+k]))<=
                  6*float(r["se_"+k])+1e-7, r["model"])
    for file in ("fits","recovery"):
        data = table(file)
        check(len(data)==217 and {(r["arm"],r["model"]) for r in data}==set(product(ARMS,names)),file)
    for r in table("recovery"):
        check(int(r["runs"])==8192 and 0<=int(r["multiple_12"])<=int(r["at_least_12"])<=
              8192-int(r["zero"])<=8192,r["model"])
    for r in table("fits"):
        p = (int(r["farther"])+1)/4097
        check(int(r["calibration"])==4096 and round(p,7)==float(r["tail"]) and
              int(p>=.05)==int(r["compatible"]),r["model"])
        target = by.get(r["arm"],by["reads"])
        check(all(float(target[k])==float(r[k]) for k in FIELDS),r["arm"])
    check(len(table("banks"))==12 and len(table("confusion"))==961 and
          {(r["generated"],r["tested"]) for r in table("confusion")}==set(product(names,names)) and
          all(0<=int(r["compatible"])<=512==int(r["held_out"]) for r in table("confusion")), "Held-out cases")
    groups = {r["group"] for r in table("single") if r["group"]!="background"}
    controls = table("controls")
    check(len(controls)==186 and {(r["group"],r["model"]) for r in controls}==set(product(groups,names))
          and all(int(r["compatible"])==int(float(r["tail"])>=.05) for r in controls), "Control fits")


def controls(table):
    hist = {r["id"]:r["family"] for r in rows(ROOT.parent/"02_historical_search/outputs/people.tsv")}
    close = {f"{kind}_{d}" for kind,d in product(("direct","full","half"),(2,3))}
    expected = {"Hesi_sisters":{"full_1"},"Erfurt_first":{"direct_1"},"Erfurt_second":{"direct_1"},
                "Hvar":close,"Hvar_second_degree":close}
    reported = {"Hesi_sisters":"1.0d sisters","Erfurt_first":"1.0d daughter-father",
                "Erfurt_second":"1.0d mother-son","Hvar":"2.5d","Hvar_second_degree":"2.0d"}
    observed = {r["group"]:r for r in table("single") if r["group"] in expected}
    initial = {(r["group"],r["model"]):r["tail"] for r in table("controls")}
    tested = table("matched")
    check(len(tested)==15 and {(r["group"],r["model"]) for r in tested}==
          {(k,m) for k,models in expected.items() for m in models},"Matched reference models")
    for r in tested:
        group = r["group"]
        targets = observed[group]
        check(all(r[k]==targets[k] for k in ("id1","id2","total8")) and
              (r["markers"],r["nonempty"])==(targets["sites"],targets["bins"]),r)
        check(all(any(t.startswith(reported[group]+":") and all(r[k].split(".")[0] in t for k in ("id1","id2"))
                      for t in hist[r[s]].split(",")) for s in ("id1","id2")),group)
        check(r["initial"]==initial[group,r["model"]] and int(r["compatible"])==int(float(r["tail"])>=.05)
              and float(r["p05"])<=float(r["median"])<=float(r["p95"]),group)


def pairs(case):
    x,y,c,lo,hi = CASES[case]
    left,right = INNER if c==19 else (lo,hi)
    def read(name):
        return table(case+"/"+name)
    scans = read("scans")
    by = {v["arm"]:v for v in scans}
    check(len(scans)==len(by)==14,case)
    for r in scans:
        parts = scan_check(r)
        tracts = [v for v in read("tracts") if v["arm"]==r["arm"]]
        check(parts==[(int(v["chrom"]),float(v["start"]),float(v["end"])) for v in tracts],r["arm"])
        def overlap(a,b):
            return sum(max(0,min(t,b)-max(s,a)) for k,s,t in parts if k==c)
        check(abs(overlap(left,right)-float(r["overlap_cm"]))<1e-6,case)
        if c==19:
            check(abs(overlap(51.5,76.5)-float(r["erfurt_overlap_cm"]))<1e-6,case)
        check(int(r["first_sites"])+int(r["second_sites"])==int(r["target_sites"]) and
              abs(float(r["first_ll"])+float(r["second_ll"])-float(r["target_ll"]))<2e-6,case)
    for name in ("short","short_checks"):
        for old in rows(PREVIOUS/(name+".tsv")):
            if (old["id1"],old["id2"])==(x,y):
                key = "single" if old["arm"]=="mixed" else "single_"+old["arm"]
                check(all(old[k]==by[key][k] for k in ("sites","bins","intervals",*FIELDS)),case)
    earlier, = [v for v in rows(ROOT.parent/"02_historical_search/outputs/late/direct/pairs.tsv")
                if {v["id1"],v["id2"]}=={x,y}]
    check(earlier["joint"]=="0",case)
    family = {r["id"]:r["family"] for r in rows(PREVIOUS/"families.tsv")}
    region = {r["id"]:r["region"] for r in rows(ROOT.parent/"02_historical_search/outputs/people.tsv")}
    original = [r for r in rows(PREVIOUS/"short_references.tsv") if r["region"]=="Anatolia"]
    for group in ("mixed","regional","four"):
        omit = (x,y) if group!="four" else (BABY,MAN,YOUNG,WOMAN if c==19 else GRAVE7)
        ids = [v["id"] for v in read("references") if v["kind"]==group]
        check(ids==[v["id"] for v in original if v["kind"]==("mixed" if group=="four" else group)
                    and v["family"] not in {family[k] for k in omit}],case)
        if group=="mixed":
            west,ana = ([i for i in ids if region[i]==area] for area in ("West","Anatolia"))
            expect = list(combinations(ana,2) if case=="zeytinliada" else product(west,ana))
            check([(v["id1"],v["id2"]) for v in read("single") if v["group"]=="background"]==expect,case)
    for v in read("single"):
        scan_check(v)
    hits = read("conflicts")
    check(all(lo<=float(h["cm"])<hi and int(h["chrom"])==c for h in hits),case)
    check(len(hits)==sum(float(v["observed"]) for v in read("markers") if v["region"]=="core"
                         and v["arm"]=="opposite" and v["markers"] in ("grid","extra")),case)
    fixed(by,read,(x,y))
    pedigree(by,read)
    controls(read)


def recognition():
    check(sha(OUT/"template.tsv")==sha(EARLIER/"template.tsv"),"Allele template")
    stored = rows(EARLIER/"copy_scores.tsv")
    obs = table("scores")
    check(len(obs)==12 and [v for v in obs if v["source"]=="archive"]==
          [v for v in stored if v["id"]==BABY],"Published scores")
    check(len(table("ranks"))==84,"Ranking")
    for v in table("ranks"):
        p, = [r for r in obs if r["template"]==v["template"] and r["source"]==v["source"]]
        controls = [r for r in stored if r["source"]=="archive" and r["template"]==v["template"]
                    and r["id"] not in (MAN,YOUNG,BABY) and r["covered"]=="1"]
        col = v["part"]+"_"
        check(all(v[k]==p[col+k] for k in ("sites","ll","scaled")) and len(controls)==int(v["eligible"]),v)
        if p["covered"]=="1" and controls:
            check(int(v["rank"])==1+sum(float(r[col+"scaled"])>=float(v["scaled"]) for r in controls),v)
        else:
            check(v["rank"]=="NA",v)
    a,b = table("same_positions")
    check(all(a[part+k]==b[part+k] for part in ("all_","all_tv_","left_","right_")
              for k in ("sites","base","delta")),"Paired query")
    for r in obs+[a,b]:
        for k in ("sites","ll","delta","base"):
            check(abs(float(r["all_"+k])-float(r["left_"+k])-float(r["right_"+k]))<2e-8,k)
            check(abs(float(r["all_"+k])-float(r["all_ts_"+k])-float(r["all_tv_"+k]))<2e-8,k)


def further():
    expected = []
    for case,(_,_,c,lo,hi) in CASES.items():
        for r in table(case+"/tracts"):
            if r["arm"]=="reads" and (int(r["chrom"])!=c or float(r["end"])<=lo or float(r["start"])>=hi):
                expected.append((case,r["chrom"],r["start"],r["end"]))
    extra = table("additional")
    check(expected==[(v["case"],v["chrom"],v["start"],v["end"]) for v in extra],"Other calls")
    for v in extra:
        name = v["folder"]+"/"
        conflicts = table(name+"conflicts")
        sims = table(name+"simulation")
        check(len(sims)==24 and all(0<=int(s["at_least"])<=2048==int(s["runs"]) and
              0<=int(s["at_most"])<=2048 and int(s["at_most"])+int(s["at_least"])>=2048 for s in sims),name)
        check(sum(int(r["conflicts"]) for r in table(name+"selection") if r["part"]=="all")==len(conflicts),name)
        for h in conflicts:
            a,b = (k.split(".")[0] for k in CASES[v["case"]][:2])
            check((float(h["cm"])>=float(v["start"]) and float(h["cm"])<float(v["end"])) and
                  (int(h[a+"_first"])>0)!=(int(h[b+"_first"])>0) and
                  all(max(int(h[k+"_first"]),int(h[k+"_second"]))>=6 for k in (a,b)),h)
    sets = table("reserved")
    names = set(CASES)|{v["folder"] for v in extra}
    check(len(sets)==18*len(names),"Disjoint positions")
    for name in names:
        for arm,tv in product(("primary","second","all_unused"),"01"):
            d = {v["part"]:v for v in sets if v["interval"]==name and v["selection"]==arm and v["tv"]==tv}
            for k in ("sites","ll"):
                check(abs(float(d["all"][k])-float(d["left"][k])-float(d["right"][k]))<2e-6,name)
            if name in CASES and arm=="primary" and tv=="0":
                r, = [r for r in table(name+"/scans") if r["arm"]=="reads"]
                check(d["all"]["ll"]==r["target_ll"] and d["all"]["sites"]==r["target_sites"],name)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--compare",type=Path)
    ap.add_argument("--method",type=Path)
    ap.add_argument("--metadata",type=Path,nargs=3)
    args = ap.parse_args()
    replay(args.compare)
    if not args.compare:
        sources(args.method)
        with TemporaryDirectory() as folder:
            tmp = Path(folder)
            if args.metadata:
                from sources import build
                build(*args.metadata,tmp)
                for f in ("libraries.tsv","people.tsv"):
                    check(sha(tmp/f)==sha(OUT/f),f)
            save(tmp/"comparisons.tsv",report(OUT))
            check(sha(tmp/"comparisons.tsv")==sha(OUT/"comparisons.tsv"),"Pair summary")
        for case in CASES:
            pairs(case)
        recognition()
        further()
        check((ROOT/"CHECKSUMS.sha256").read_text().splitlines()==
              [sha(f)+"  "+str(f.relative_to(ROOT)) for f in sorted(OUT.rglob("*.tsv"))],"Table checksums")
        print("Verified four pairs, 868 fits, controls, allele rankings, marker subsets and archive records.")
