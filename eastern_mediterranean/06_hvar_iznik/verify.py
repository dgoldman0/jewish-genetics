"""Check the study from deposited tables, or compare two independent executions."""
import argparse
from itertools import product, combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from prepare import IDS, PAIR, C, LO, HI, OUT, ROOT, RUNS, check, rows, save, sha, stage

PREVIOUS = ROOT.parent/"05_balkans_anatolia/outputs"
FILES = "single scans tracts markers off_panel power transmission banks fits recovery confusion controls conflicts matched".split()
ARMS = ("reads","no_extra","lower_error","tv","cost8","cost12","single")
FIELDS = ("total8","total12","n12","longest")


def table(name):
    return rows(OUT/(name+".tsv"))


def context(book):
    pin, = [p for p in table("inputs") if p["file"]==book.name]
    check(sha(book)==pin["sha256"], book)
    with ZipFile(book) as archive:
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        def sheet(page):
            records = {}
            doc = ET.fromstring(archive.read(f"xl/worksheets/sheet{page}.xml"))
            for row in doc.findall(".//{*}row"):
                values = {}
                for cell in row.findall("{*}c"):
                    val = cell.findtext("{*}v","")
                    col = cell.get("r").rstrip("0123456789")
                    values[col] = strings[int(val)] if val and cell.get("t")=="s" else val
                records[int(row.get("r"))] = values
            return records
        person = sheet(1)[18]
        check([person[k] for k in "ABDE"]==["I33811","G3","female","30-40"],person)
        label = "WestAnatolia_Roman_Byzantine"
        proxy = {i:r["A"] for i,r in sheet(5).items() if r.get("B")==label}
        check(len(proxy)==len(set(proxy.values()))==26 and proxy[189]=="I14839",proxy)
        for page,n,first,second in ((7,29,"Albania_BA_IA","Aegean_BA_IA"),(7,30,"Albania_BA_IA",""),
                                    (8,22,label,""),(8,35,"Albania_BA_IA",label)):
            model = sheet(page)[n]
            check([model[k] for k in "ABC"]==["Hvar_G3",first,second] and float(model["E"])>.05,model)
    print("Checked Hvar grave 3 and the four published ancestry fits, including the İznik reference.")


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
            path = (ROOT if r["revision"]=="deposited" else ROOT.parents[1])/r["file"]
            check(sha(path)==r["sha256"] and path.stat().st_size==int(r["size_bytes"]),path)
    if method:
        with TemporaryDirectory() as tmp:
            f = Path(tmp)/"manifest.tsv"
            stage(method.resolve(),Path(tmp)/"stage",f)
            check(sha(f)==sha(OUT/"inputs.tsv"), "Manifest reproduction")
    source = table("archive")
    check(len(source)==4 and sum(int(r["size_bytes"]) for r in source)==1388181646, "Archive size")
    people = {r["id"]:r for r in rows(PREVIOUS/"people.tsv")}
    for i,person in enumerate(IDS):
        meta = people[PAIR[i]]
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
        check(len(groups)==int(qc["groups"]) and {r["library"] for r in groups}==set(meta["libraries"].split(","))
              and all(r["sample"].split(".")[0]==person and r["assay"]==meta["assay"] for r in groups),person)
        check(qc["grid"]=="1145078" and qc["additional"]=="98453" and
              0<int(qc["high"])<=int(qc["confident"])<=int(qc["covered"])<=1243531 and
              0<int(qc["passing"])<=int(qc["primary"]), qc)
        check([int(r["chrom"]) for r in table(person+"_checks")]==[4,9,11,13,14,14] and
              all(0<int(r["filtered_bases"])<=int(r["raw_bases"]) for r in table(person+"_checks")), person)
        small,medium,high = table(person+"_agreement")
        check([int(r["min_depth"]) for r in (small,medium,high)]==[3,6,10] and
              int(small["sites"])>=int(medium["sites"])>=int(high["sites"]) and
              int(medium["sites"])>=1000 and int(medium["disagreed"])<.025*int(medium["sites"]),person)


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
    expected = set("reads tv cost8 cost12 sparse two_copy single single_tv Balkans single_Balkans Anatolia single_Anatolia restricted single_restricted S33811 S35031".split())
    check(set(by)==expected and len(by)==len(raw),"Scans")
    for r in raw:
        parts = scan_check(r)
        tracts = [v for v in table("tracts") if v["arm"]==r["arm"]]
        check(parts==[(int(v["chrom"]),float(v["start"]),float(v["end"])) for v in tracts],r["arm"])
        check(sum(max(0,min(b,HI)-max(a,LO)) for c,a,b in parts if c==C)==float(r["overlap_cm"]),r["arm"])
        check(int(r["first_sites"])+int(r["second_sites"])==int(r["core_sites"]) and
              abs(float(r["first_loglr"])+float(r["second_loglr"])-float(r["core_loglr"]))<2e-6,r["arm"])
    original = [r for r in rows(PREVIOUS/"short.tsv") if (r["id1"],r["id2"])==PAIR]
    paired, = [r for r in rows(PREVIOUS/"pairs.tsv") if (r["balkan"],r["anatolian"])==PAIR]
    check(paired["direct"]=="asymmetric" and paired["western_cm"]=="0.0", "Prior direct comparison")
    west = [r for r in rows(PREVIOUS/"western.tsv") if (r["balkan"],r["anatolian"])==PAIR]
    check([(r["east"],r["west"],r["chrom"]) for r in west]==
          [(PAIR[0],"ROQ13","2"),(PAIR[1],"I13862.AG","9")],"Earlier western positions")
    check(len(original)==4, "Four earlier tests")
    for prev in original:
        arm = "single" if prev["arm"]=="mixed" else "single_"+prev["arm"]
        check(all(by[arm][k]==prev[k] for k in ("sites","bins","intervals",*FIELDS)),arm)
    check(intervals(by["single"]["intervals"])==[(C,LO,HI)],"Original position")
    comparison = table("single")
    bg = [r for r in comparison if r["group"]=="background"]
    ids = rows(PREVIOUS/"references.tsv")
    left,right = ([r["id"] for r in ids if r["pool"]=="mixed" and r["region"]==region]
                  for region in ("Balkans","Anatolia"))
    check(len(bg)==484 and [(r["id1"],r["id2"]) for r in bg]==list(product(left,right))
          and all(int(r["refs"])==42 for r in bg),"Background pairs")
    for r in comparison:
        scan_check(r)
    controls = {r["control"]:r for r in rows(PREVIOUS/"controls.tsv") if r["group"]=="original"}
    check(len(comparison)==490 and {r["group"] for r in comparison[len(bg):]}==
          set(controls)|{"Hvar_second_degree"}, "Six positive comparisons")
    for r in comparison[len(bg):]:
        if r["group"] in controls:
            p = controls[r["group"]]
            check((r["id1"],r["id2"],r["longest"])==(p["id1"],p["id2"],p["mixed_cm"]),r["group"])
        else:
            p, = [s for s in rows(PREVIOUS/"focus.tsv") if s["id1"]=="I33810.TW"
                  and s["id2"]=="I33886.TW" and s["arm"]=="mixed"]
            check(r["intervals"]==p["intervals"],"Hvar family")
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
    for group in ("both","Hvar_depth2","Iznik_depth2"):
        d = {r["region"]:r for r in data if r["group"]==group}
        for field in ("sites","between","between_tv","within","within_tv"):
            if group=="both" and field.startswith("within"):
                continue
            check(abs(float(d["core"][field])-float(d["first"][field])-float(d["second"][field]))<2e-8,field)
            if field!="sites":
                for r in d.values():
                    check(abs(float(r[field])*1e6/int(r["sites"])-float(r[field+"_per_million"]))<.0051,field)
    power = table("power")
    check(len(power)==len({r["seed"] for r in power})==12,"Diagnostic replicates")
    for r in power:
        check(2048==int(r["runs"])>=int(r["any"])>=int(r["at_least_half"])>=int(r["at_least_8"])>=
              int(r["full"])>=0 and 0<=int(r["at_or_below"])<=2048,"Recovery count")
        if r["group"]=="mixed" or r["arm"]=="reads":
            target = by[r["arm"] if r["group"]=="mixed" else r["group"]]
            check((r["observed"],r["sites"])==(target["core_loglr"],target["core_sites"]),"Observed score")


def followup(by):
    hits = table("conflicts")
    spans = intervals(by["S35031"]["intervals"])
    for h in hits:
        cm = float(h["cm"])
        check(int(h["chrom"])==C and LO<=cm<HI and int(h["in_S35031"])==
              int(any(c==C and a<=cm<b for c,a,b in spans)),h)
        check(int(h["transversion"])==int((h["first"] in "AG")!=(h["second"] in "AG")),h)
        def values(*groups):
            return [sum(int(h[g+"_"+k]) for g in groups) for k in ("first","second","other")]
        a,b = values("S33811","S35031"),values("S14839")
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


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--method",type=Path)
    ap.add_argument("--hvar",type=Path,help="Check grave 3 and its published reference models from the workbook")
    ap.add_argument("--compare",type=Path,help="Write a digest record after comparing two computations")
    args = ap.parse_args()
    replay(args.compare)
    if not args.compare:
        sources(args.method)
        if args.hvar:
            context(args.hvar)
        by = scans()
        fixed(by)
        pedigree(by)
        followup(by)
        print("Verified both samples, earlier calls, 484 backgrounds, six controls, 31 models and 217 fits.")
    print(f"Checked all {len(FILES)} analysis tables against their repeat digests.")
