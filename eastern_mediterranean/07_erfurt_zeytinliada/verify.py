"""Check the study from deposited tables, or compare two independent executions."""
import argparse
from itertools import combinations, product, combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
from prepare import current, registered_metadata, ALL, CODES, IDS, PAIR, C, LO, HI, INNER, OUT, ROOT, RUNS, check, rows, save, sha, stage

PREVIOUS = ROOT.parent/"04_erfurt_connections/outputs"
FILES = "single scans tracts markers off_panel power transmission banks fits recovery confusion controls conflicts matched".split()
FILES += "template copy_scores copy_rank training_reads edges joint_bases".split()
ARMS = ("reads","no_extra","lower_error","tv","cost8","cost12","single")
FIELDS = ("total8","total12","n12","longest")


def table(name):
    return rows(OUT/(name+".tsv"))


def replay(repeat=None):
    evidence = []
    for name in FILES:
        f = name+".tsv"
        expected = sha(OUT/f)
        also = sha(repeat/f) if repeat else expected
        check(expected==also, f)
        evidence.append(dict(file=f,first=expected,repeat=also))
    if repeat:
        save(OUT/"replay.tsv",evidence)
    else:
        check(evidence==table("replay"),"Replay digests")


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
    check(len(source)==6 and sum(int(r["size_bytes"]) for r in source)==1629467641, "Archive size")
    people = {r["id"]:r for r in table("burials")}
    for i,person in enumerate(ALL):
        meta = people[CODES[i]]
        check(meta["master_id"]==person and meta["basis"]==("context" if i==0 else "direct"),person)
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
        sample = "I14741_v56.0" if person=="I14741" else person
        check(len(groups)==int(qc["groups"]) and {r["library"] for r in groups}==libs
              and all(r["sample"]==sample and r["assay"]==meta["assay"] for r in groups),person)
        check(qc["grid"]=="1145078" and qc["additional"]=="98453" and
              0<=int(qc["high"])<=int(qc["confident"])<=int(qc["covered"])<=1243531 and
              0<int(qc["passing"])<=int(qc["primary"]), qc)
        check([int(r["chrom"]) for r in table(person+"_checks")]==[4,9,11,13,19,19] and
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


def scans():
    raw = table("scans")
    by = {r["arm"]:r for r in raw}
    expected = set("reads tv cost8 cost12 sparse two_copy single single_tv regional single_regional without_third single_without_third".split())
    check(set(by)==expected and len(by)==len(raw),"Scans")
    for r in raw:
        parts = scan_check(r)
        tracts = [v for v in table("tracts") if v["arm"]==r["arm"]]
        check(parts==[(int(v["chrom"]),float(v["start"]),float(v["end"])) for v in tracts],r["arm"])
        check(sum(max(0,min(b,HI)-max(a,LO)) for c,a,b in parts if c==C)==float(r["overlap_cm"]),r["arm"])
        check(int(r["first_sites"])+int(r["second_sites"])==int(r["core_sites"]) and
              abs(float(r["first_loglr"])+float(r["second_loglr"])-float(r["core_loglr"]))<2e-6,r["arm"])
    original = [r for f in ("short.tsv","short_checks.tsv") for r in rows(PREVIOUS/f)
                if (r["id1"],r["id2"])==PAIR]
    check(len(original)==3,"Prior scans")
    for prev in original:
        arm = "single" if prev["arm"]=="mixed" else "single_"+prev["arm"]
        check(all(by[arm][k]==prev[k] for k in ("sites","bins","intervals",*FIELDS)),arm)
    check(intervals(by["single"]["intervals"])==[(C,LO,HI)],"Original position")
    comparison = table("single")
    bg = [r for r in comparison if r["group"]=="background"]
    ids = rows(PREVIOUS/"short_references.tsv")
    region = {r["id"]:r["region"] for r in rows(ROOT.parent/"02_historical_search/outputs/people.tsv")}
    left,right = ([r["id"] for r in ids if r["region"]=="Anatolia" and r["kind"]=="mixed" and
                   region[r["id"]]==area] for area in ("West","Anatolia"))
    check(len(bg)==484 and [(r["id1"],r["id2"]) for r in bg]==list(product(left,right))
          and all(int(r["refs"])==42 for r in bg),"Background pairs")
    for r in comparison:
        scan_check(r)
    controls = {r["control"]:(r["id1"],r["id2"]) for r in rows(PREVIOUS/"controls.tsv")}
    controls["Hvar_second_degree"] = ("I33810.TW","I33886.TW")
    check(len(comparison)==490 and {r["group"]:(r["id1"],r["id2"]) for r in comparison[len(bg):]}
          ==controls,"Six positive comparisons")
    return by


def fixed(by):
    data = table("markers")
    check(len(data)==36, "Marker comparisons")
    for k,m in product(("difference","opposite","depth10"),("grid","grid_tv","extra","extra_tv")):
        a,b,c = [r for r in data if r["arm"]==k and r["markers"]==m]
        for field in ("sites","observed","matched","seen","expected"):
            check(abs(float(a[field])-float(b[field])-float(c[field]))<2e-6,(k,m,field))
    data = table("off_panel")
    check(len(data)==18 and len({r["excluded"] for r in data})==1,"Off panel")
    for group in ("both","I13870_depth2","I14820_depth2"):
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
            check((r["observed"],r["sites"])==(target["core_loglr"],target["core_sites"]),"Observed score")


def followup(by):
    hits = table("conflicts")
    for h in hits:
        cm = float(h["cm"])
        check(int(h["chrom"])==C and LO<=cm<HI,h)
        check(int(h["transversion"])==int((h["first"] in "AG")!=(h["second"] in "AG")),h)
        def values(*groups):
            return [sum(int(h[g+"_"+k]) for g in groups) for k in ("first","second","other")]
        a,b = values(IDS[0]),values(IDS[1])
        check(min(sum(a),sum(b))>=6 and min(a[:2])==min(b[:2])==a[2]==b[2]==0
              and (a[0]==0)!=(b[0]==0),h)
    for r in table("markers"):
        if r["arm"]!="opposite":
            continue
        lo,hi = {"core":(LO,HI),"first":(LO,(LO+HI)/2),"second":((LO+HI)/2,HI)}[r["region"]]
        subset = [h for h in hits if lo<=float(h["cm"])<hi and h["markers"]==r["markers"].split("_")[0]
                  and (not r["markers"].endswith("_tv") or h["transversion"]=="1")]
        check(len(subset)==float(r["observed"]),r)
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


def pedigree(by):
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


def three(by):
    prior, = table("prior")
    check((prior["west"],prior["east"])==PAIR and prior["survey_joint"]=="0" and
          float(prior["cm"])==HI-LO and {v["network_gp_pass"] for v in table("burials")}=={"NA","1","0"},
          "Public contexts")
    t, = table("template")
    check((t["trainer1"],t["trainer2"])==(CODES[0],CODES[2]) and
          int(t["sites"])>=int(t["pass_af"])>=int(t["joint_high"])==
          int(t["fixed"])+int(t["conflicts"])+int(t["both_het"]) and
          int(t["fixed"])>=int(t["projected"])>=max(int(t["two_homo"]),int(t["tv"])),t)
    training = table("training_reads")
    check(len(training)==8 and all(int(r["sites"])==sum(int(r[k]) for k in ("agrees","opposite","mixed"))
                                   for r in training),"Erfurt trainers")
    scores = table("copy_scores")
    peer, = table("first_peer")
    regional = [r for r in scores if r["source"]=="archive" and r["template"]=="joint"
                and r["covered"]=="1" and r["id"] not in CODES]
    first = max(regional,key=lambda r:float(r["all_scaled"]))
    check(all(peer[k]==first[k] for k in ("id","all_sites","all_scaled","all_ll","all_tv_ll","left_ll","right_ll")),
          "Leading comparison")
    masks = ("joint","observed","both_observed","man_called","man_missing","missing_observed")
    refs = rows(PREVIOUS/"short_references.tsv")
    fam = {r["id"]:r["family"] for r in rows(PREVIOUS/"families.tsv")}
    ban = {fam[k] for k in CODES}
    peers = {r["id"] for r in refs if r["region"]=="Anatolia" and r["kind"]=="regional" and r["family"] not in ban}
    check(len(peers)==44 and len(scores)==300 and
          {(r["template"],r["id"],r["source"]) for r in scores}==
          set(product(masks,peers,["archive"]))|set(product(masks,CODES,["archive","reads"])),"People")
    for r in scores:
        n = [int(r["q"+str(j)]) for j in range(1,5)]
        check(sum(n)==int(r["all_sites"]) and int(r["covered"])==
              int(sum(n)>=200 and min(n)>=20 and int(r["all_tv_sites"])>=40),"Coverage")
        for k in ("sites","match","ll","base","delta"):
            value = lambda part: float(r[part+"_"+k])
            check(abs(value("all")-value("left")-value("right"))<2e-8,k)
            for part in ("all","left","right"):
                check(abs(value(part)-value(part+"_ts")-value(part+"_tv"))<2e-8,k)
        for part in ("all","left","right","all_ts","all_tv","left_ts","left_tv","right_ts","right_tv"):
            delta = float(r[part+"_delta"])
            if delta:
                score = (float(r[part+"_ll"])-float(r[part+"_base"]))/delta
                check(abs(score-float(r[part+"_scaled"]))<2e-6,part)
            else:
                check(r[part+"_scaled"]=="NA",part)
    lookup = {(r["id"],r["source"],r["template"]):r for r in scores}
    for r in scores:
        if r["template"]!="joint":
            continue
        a,b = [lookup[r["id"],r["source"],key] for key in ("man_called","man_missing")]
        for k in ("all_sites","all_ll","all_tv_sites","all_tv_ll","left_ll","right_ll","all_base","all_delta"):
            check(abs(float(r[k])-float(a[k])-float(b[k]))<2e-8,k)
    ranks = table("copy_rank")
    check(len(ranks)==84,"Query ranks")
    for r in ranks:
        group = [s for s in scores if s["template"]==r["template"]]
        q, = [s for s in group if s["id"]==PAIR[1] and s["source"]==r["source"]]
        controls = [s for s in group if s["id"] in peers and s["covered"]=="1"]
        check(len(controls)==int(r["eligible"]) and all(q[r["part"]+"_"+k]==r[k] for k in ("sites","scaled","ll")),r)
        if controls and q["covered"]=="1":
            check(int(r["rank"])==1+sum(float(s[r["part"]+"_scaled"])>=float(r["scaled"]) for s in controls),r)
        else:
            check(r["rank"]=="NA",r)
    edges = table("edges")
    check(len(edges)==12 and len(table("joint_bases"))==12,"Three edges")
    for a,b in combinations(CODES,2):
        calls = [r for r in edges if (r["id1"],r["id2"])==(a,b)]
        check({(r["source"],r["tv"]) for r in calls}==set(product(("single","reads"),"01")),a)
        for r in calls:
            parts = scan_check(r)
            overlap = sum(max(0,min(hi,INNER[1])-max(lo,INNER[0])) for c,lo,hi in parts if c==C)
            check(int(r["refs"])==43 and abs(overlap-float(r["inner_overlap_cm"]))<1e-6 and
                  int(r["left_sites"])+int(r["right_sites"])==int(r["inner_sites"]) and
                  abs(float(r["left_ll"])+float(r["right_ll"])-float(r["inner_ll"]))<2e-6,"Inner interval")
            if (a,b)==PAIR and r["tv"]=="0":
                original = by[("single_" if r["source"]=="single" else "")+"without_third"]
                check(r["intervals"]==original["intervals"] and r["outer_ll"]==original["core_loglr"],r)
        data = {r["region"]:r for r in table("joint_bases") if (r["id1"],r["id2"])==(a,b)}
        for k in ("sites","differences","tv"):
            check(abs(float(data["left"][k])+float(data["right"][k])-float(data["inner"][k]))<2e-8,k)
        for name,v in data.items():
            check(0<=float(v["tv"])<=float(v["differences"])<=int(v["sites"]) and
                  {r["sites"] for r in table("joint_bases") if r["region"]==name}=={v["sites"]},name)
            for k,label in (("differences","per_million"),("tv","tv_per_million")):
                check(abs(1e6*float(v[k])/int(v["sites"])-float(v[label]))<.0051,k)


def checksums():
    listed = (ROOT/"CHECKSUMS.sha256").read_text().splitlines()
    current = [sha(f)+"  "+str(f.relative_to(ROOT)) for f in sorted(OUT.glob("*.tsv"))]
    check(listed==current,"Output digests")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--method",type=Path)
    ap.add_argument("--workbooks",nargs=3,type=Path,metavar=("WALDMAN","LAZARIDIS","AADR"))
    ap.add_argument("--compare",type=Path,help="Write a digest record after comparing two computations")
    args = ap.parse_args()
    replay(args.compare)
    if not args.compare:
        sources(args.method)
        if args.workbooks:
            from context import burials, earlier, libraries, first_peer
            with TemporaryDirectory() as tmp:
                for name,result in [("burials",burials(*args.workbooks[:2])),("prior",earlier()),
                                    ("libraries",libraries(args.workbooks[2])),("first_peer",first_peer(args.workbooks[1]))]:
                    f = Path(tmp)/(name+".tsv")
                    save(f,result)
                    check(sha(f)==sha(OUT/f.name),name)
        by = scans()
        fixed(by)
        pedigree(by)
        followup(by)
        three(by)
        checksums()
        print("Verified three burials, earlier calls, 484 backgrounds, six controls, 31 models and 217 fits.")
    print(f"Checked all {len(FILES)} analysis tables against their repeat digests.")
