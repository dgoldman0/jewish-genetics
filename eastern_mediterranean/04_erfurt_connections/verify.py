"""Audit the deposited tables offline. Optional checks require the method repository or publications."""
import argparse
from io import BytesIO
import hashlib
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from zipfile import ZipFile

from prepare import OUT, ROOT, FOCAL, LATER, HIST, READ, rows, save, check, sha, stage, manifest
from summarize import source, tables, intervals


def near(a,b):
    return abs(float(a)-float(b))<.00001


def inputs(method,tmp):
    pins = rows(OUT/"inputs.tsv")
    check(len(pins)==len({(r["source"],r["file"]) for r in pins}),"Unique inputs")
    for r in pins:
        check(re.fullmatch("[a-f0-9]{64}",r["sha256"]) and int(r["size_bytes"])>0,r["file"])
        if r["source"]=="jewish-genetics":
            path = ROOT.parents[1]/r["file"]
            check(sha(path)==r["sha256"] and path.stat().st_size==int(r["size_bytes"]),path)
    if method:
        stage(method,tmp)
        manifest(tmp,tmp/"manifest.tsv")
        check((tmp/"manifest.tsv").read_bytes()==(OUT/"inputs.tsv").read_bytes(),"Manifest reproduction")
    for file,fields,n in (("direct/replay.tsv",("forward","reverse"),2),
                          ("short_replay.tsv",("forward","reverse"),1),
                          ("read_replay.tsv",("first","repeated"),14),
                          ("pairing_replay.tsv",("forward","reverse"),1)):
        replay = rows(OUT/file)
        check(len(replay)==len({r["file"] for r in replay})==n,file)
        for r in replay:
            check(sha((OUT/file).parent/r["file"])==r[fields[0]]==r[fields[1]],r["file"])
    return {r["file"]:r for r in pins}


def literature(paths,pins):
    def check_book(data,name,ids,col):
        check(hashlib.sha256(data).hexdigest()==pins[name]["sha256"],name)
        with ZipFile(BytesIO(data)) as book:
            strings = ["".join(v.text or "" for v in t.findall(".//{*}t"))
                       for t in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
            sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
            seen = {}
            for row in sheet.findall(".//{*}row"):
                cells = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v","")
                    cells[re.sub("[0-9]","",cell.get("r"))] = strings[int(v)] if v and cell.get("t")=="s" else v
                if cells.get(col) in ids:
                    seen[cells[col]] = (row.get("r"),cells)
        check(set(seen)==set(ids), name)
        return seen
    erf,cro,anatolia = paths
    samples = {r["id"].split(".")[0]:r for r in rows(OUT/"burials.tsv")}
    for path,tag,field,grave in ((erf,"Waldman","P","B"),(cro,"Olalde","E","B")):
        ids = [k for k,r in samples.items() if r["source_table"].startswith(tag)]
        for k,(i,r) in check_book(path.read_bytes(),path.name,ids,"A").items():
            s = samples[k]
            date = r[field].strip()
            check((s["row"],s["grave_or_sample"],s["published_date"])==
                  (i,r[grave],"undated individually" if date=="-" else date),k)
    check(sha(anatolia)==pins["ChalcolithicBronzeAge_Supplement%20.zip"]["sha256"],"Southern Arc ZIP")
    with ZipFile(anatolia) as outer:
        with ZipFile(BytesIO(outer.read("ChalcolithicBronzeAge_SupplementaryDataTables.zip"))) as arc:
            for n,col in enumerate("ABC",1):
                name, = [v for v in arc.namelist() if v.startswith("DataS"+str(n)+"(")]
                for k,(i,r) in check_book(arc.read(name),name,["I20571","I20572"],col).items():
                    s = samples[k]
                    if n==1:
                        check((i,r["C"],r["K"])==(s["row"],s["grave_or_sample"],s["published_date"]),k)
                    if n==2:
                        check(r["A"]=="S"+k[1:]+".Y1.E1.L1" and r["F"]==s["published_date"],k)
                    if n==3:
                        check(r["T"]+"-"+r["U"]+" calCE ("+r["M"]+"±"+r["N"]+" BP, "+r["A"]+")"
                              ==s["published_date"],k)
    print("Verified source dates and the two Çapalıbağ library and radiocarbon records.")


def census(tmp):
    for name,table in tables().items():
        path = tmp/(name+".tsv")
        save(path,table)
        check(path.read_bytes()==(OUT/path.name).read_bytes(),name)
    overall = rows(OUT/"coverage.tsv")[0]
    check([int(overall[k]) for k in "possible scored low_overlap damage stable primary alt8 alt12 tv_any".split()]
          ==[14391,13930,423,38,0,168,54,43,0],"Coverage")
    direct = rows(OUT/"direct/pairs.tsv")
    check(len(direct)==13935 and sum(int(r["joint"]) for r in direct)==5,"Direct sample")
    controls = {(r["id1"],r["id2"]) for r in rows(OUT/"controls.tsv")}
    original = {(r["id1"],r["id2"]):r for r in source(HIST+"wide/pairs.tsv")}
    for r in direct:
        k = r["id1"],r["id2"]
        if k in controls:
            check(all(r[f]==original[k][f] for f in r if f!="study") and r["priority_votes"]=="20",k)
        else:
            check(r["baseline"]=="none" and r["priority_votes"]=="NA" and r["trigger"]=="0",k)
    draws = rows(OUT/"direct/draws.tsv")
    check(len(draws)==200 and {(r["id1"],r["id2"],r["arm"],int(r["draw"])) for r in draws}==
          {(a,b,s,i) for a,b in controls for s in ("priority","density") for i in range(1,21)}, "Control trials")
    backward = rows(OUT/"backward.tsv")
    check(len(backward)==31 and len({(r["recent"],r["earlier"]) for r in backward})==30 and
          all(float(r[x])==0 for r in backward for x in ("primary_cm","alternative_cm","tv_cm")) and
          sum(int(r["read_follow_up"]) for r in backward)==2,"Earlier proposals")
    primary,tests = [rows(OUT/(k+".tsv")) for k in ("short","short_checks")]
    planned = {frozenset((r["recent"],r["earlier"])) for r in backward}
    needed = {(r["id1"],r["id2"]) for r in primary
              if r["intervals"]!="none" or frozenset((r["id1"],r["id2"])) in planned}
    check(len(primary)==13935 and len(tests)==2*len(needed) and
          {(r["id1"],r["id2"],r["arm"]) for r in tests}=={(a,b,k) for a,b in needed
          for k in ("regional","tv")}, "Secondary checks")
    family = {r["id"]:r["family"] for r in rows(OUT/"families.tsv")}
    check(len(family)==392,"Family groups")
    members = {}
    for r in rows(OUT/"short_references.tsv"):
        check(family[r["id"]]==r["family"],r["id"])
        keys = members.setdefault((r["region"],r["kind"]),set())
        check(r["family"] not in keys and r["id"]!="I20322_d.AG","Reference eligibility")
        keys.add(r["family"])
    for r in primary+tests:
        group = members[r["region"],"regional" if r["arm"]=="regional" else "mixed"]
        check(int(r["refs"])==len(group-{family[r["id1"]],family[r["id2"]]}) and int(r["sites"])>0,"Usable calls")
        lengths = [b-a for c,a,b in intervals(r["intervals"])]
        large = [v for v in lengths if v>=12]
        check(all(v>=8 for v in lengths) and (sum(lengths),sum(large),len(large),max(lengths,default=0))==
              tuple(float(r[k]) for k in ("total8","total12","n12","longest")),r["id1"])
    check(len(rows(OUT/"intervals.tsv"))==170, "All candidate intervals")
    sveta = {(r["west"],r["east"],r["chrom"],r["alternative_cm"]) for r in rows(OUT/"intervals.tsv")
             if r["eastern_site"]=="Sveta-Ana" and float(r["alternative_cm"])>=8}
    check(sveta=={("ROQ2","I35010.TW","10","13.5"),("ROQ3","I35014.TW","18","19.5")} and
          not any(r["arm"]=="reads" and r["chrom"]=="10" for r in source(READ+"tracts.tsv")),"Sveta Ana")


def alignments(pins):
    archive = rows(OUT/"archive.tsv")
    check(len(archive)==16 and sha(OUT/"archive.tsv")==pins["archive.tsv"]["sha256"],"ENA metadata")
    total = 0
    for r in rows(OUT/"burials.tsv"):
        k = r["id"].split(".")[0]
        bam,bai = sorted((z for z in archive if z["person"]==k),key=lambda x:x["file"])
        rec = rows(OUT/(k+"_ranges.tsv"))
        q, = rows(OUT/(k+"_qc.tsv"))
        check(q["id"]==r["id"] and q["chrom"]==r["chrom"] and q["library"]=="S"+k[1:]+".Y1.E1.L1" and
              q["capture"]==("twist" if r["id"].endswith("TW") else "1240k") and
              min(int(q[x]) for x in ("audit1","audit2","mapped","passed"))>0, k)
        check(r["build"]=="GRCh37" and r["release"]=="Pass" and .45<=float(r["gc"])<.55,k)
        check(rec[0]["size_bytes"]==bai["size_bytes"] and rec[0]["file"]==bai["file"] and
              rec[1]["offset"]=="0" and int(rec[-1]["offset"])+28==int(bam["size_bytes"]),k)
        for a,b in zip(rec[2:-2],rec[3:-1]):
            check(int(a["offset"])+int(a["size_bytes"])==int(b["offset"]),"Range continuity")
        for item in rec:
            entry = pins[item["file"]+"@"+item["offset"]]
            check(entry["sha256"]==item["sha256"] and entry["size_bytes"]==item["size_bytes"] and
                  item["run"]==bam["run"] and item["mapped"]==q["mapped"] and item["chrom"]==q["chrom"],k)
            total += int(item["size_bytes"])
    check(total==414920191, "Verified byte total")


def evidence():
    for prefix,targets in (("",FOCAL),("anatolia_",LATER)):
        def table(name):
            return rows(OUT/(prefix+name+".tsv"))
        check(len(table("concordance"))==4 and all(int(r["unanimous"])>=50 and
              int(r["disagreed"])/int(r["unanimous"])<.025 for r in table("concordance")),"Concordance")
        scans = {(int(r["chrom"]),r["group"],r["arm"],int(r["cost"])):r for r in table("scans")}
        check(len(scans)==20 and len(table("recovery"))==16,"Read models")
        for t in table("recovery"):
            c,g,arm = int(t["chrom"]),t["group"],t["arm"]
            obs = scans[c,g,arm,10]
            check(near(float(obs["first_loglr"])+float(obs["second_loglr"]),t["observed"]) and
                  int(obs["first_sites"])+int(obs["second_sites"])==int(t["sites"]), "Window likelihood")
            check(0<=int(t["full"])<=int(t["at_least_half"])<=int(t["any"])<=int(t["runs"])==2048 and
                  0<=int(t["at_or_below"])<=2048,"Recovery")
            check(obs["segments"]=="none" and float(obs["overlap_cm"])==0,"No primary read tract")
        for c,pair in targets.items():
            if prefix:
                for group in ("mixed","regional"):
                    check(scans[c,group,"single",10]["segments"]==f"{pair[2]}-{pair[3]}", "Initial endpoints")
                check(scans[10,"mixed","reads",8]["segments"]=="138.0-149.5","Secondary call")
            outside = {(r["region"],r["group"]):r for r in table("outside") if int(r["chrom"])==c}
            check(len(outside)==18,c)
            for (name,group),r in outside.items():
                check(0<=float(r["between_tv"])<=float(r["between"])<=int(r["sites"]),name)
                if name=="core":
                    for key in ("sites","between","between_tv","within","within_tv"):
                        if r[key]!="NA":
                            check(near(sum(float(outside[h,group][key]) for h in ("first","second")),r[key]),key)
                if name=="core" and prefix:
                    parts = [t for t in rows(OUT/"fragment.tsv") if t["group"]==group and t["region"]!="outside"]
                    if c==10:
                        for key in ("sites","between","between_tv"):
                            check(near(sum(float(t[key]) for t in parts),r[key]),"Fragment")
            if not prefix:
                tiles = [r for r in rows(OUT/"tiles.tsv") if int(r["chrom"])==c]
                check(len(tiles)==17,"Tiling")
                core, = [r for r in tiles if r["offset"]=="0"]
                check(near(core["between"],outside["core","both"]["between"]), "Window alignment")
                check([sum(float(r[k])<float(core[k]) for r in tiles) for k in ("per_million","tv_per_million")]
                      ==([0,5] if c==3 else [3,3]),"Tile comparison")
        for r in table("markers"):
            check(0<=int(r["matched"])<=int(r["sites"]) and 0<=float(r["expected"])<=int(r["matched"]),r)
    for r in rows(OUT/"substitutions.tsv"):
        check(near(2*float(r["excess"]),float(r["erfurt_sub"])+float(r["croatia_sub"])-
                   float(r["focal"])-float(r["reference"])), "Local deviations")
    swaps = {(r["markers"],r["change"],r["region"]):r for r in rows(OUT/"pairing.tsv")}
    check(len(swaps)==42 and swaps["off_panel","all","core"]["sites"]=="238459","Common coverage")
    for (grid,change,region),r in swaps.items():
        check(near(r["swap_minus_original"],float(r["swap_sipar"])+float(r["swap_anatolia"])-
                   float(r["sipar"])-float(r["anatolia"])), "Pair exchange")
        if region=="core":
            for k in ("sites","sipar","anatolia","swap_sipar","swap_anatolia"):
                check(near(r[k],sum(float(swaps[grid,change,s][k]) for s in ("first","second"))),k)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method",type=Path)
    parser.add_argument("--literature",nargs=3,type=Path,metavar=("ERFURT","BALKANS","SOUTHERN_ARC"))
    args = parser.parse_args()
    with TemporaryDirectory() as d:
        pins = inputs(args.method,Path(d))
        if args.literature:
            literature(args.literature,pins)
        census(Path(d))
    alignments(pins)
    evidence()
    print("Verified 13,930 comparisons, 5 controls, 31 prior windows, 170 candidate stretches, 8 read sets and 4 read comparisons.")
