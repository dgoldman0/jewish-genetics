"""Bound the roster by dates, geography and inherited quality checks. No scoring here."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
WORK, OUT = ROOT/"work", ROOT/"outputs"
STAGE = WORK/"source"
GIT = "f53b96d55be36535501d560d31776cc9bd1186f9"
DESIGN = "a16b4540f9d4b2ebdc3cd5bdc6474dd5f49a3e09"
SCAN = "8237f4d61e2418406ad21a812593b79d654d8999"
AM = "05_americas"
ENGINE = "03_adaptive_kinship"
ANNO = "v66.p1_1240K.aadr.PUB.anno"
IND = "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
GENO = "2M.geno.zst"
HIST = "medieval_jewish_and_hist_2m.npz"
FILES = {
    "roster":"medieval_jewish_kinship/outputs/historical_roster.tsv",
    "quality":"modern_placement/04_backward/outputs/quality.tsv",
    "quality_rules":"modern_placement/04_backward/history.py",
    "location_audit":"eastern_mediterranean/02_historical_search/README.md",
    "interval_review":"eastern_mediterranean/03_interval_validation/README.md",
    "gate":"medieval_jewish_kinship/README.md",
    "eastern":"eastern_mediterranean/04_erfurt_connections/outputs/intervals.tsv",
    "backward":"eastern_mediterranean/04_erfurt_connections/outputs/backward.tsv",
    "wide":"eastern_mediterranean/02_historical_search/outputs/review.tsv",
    "windows":"eastern_mediterranean/02_historical_search/outputs/recurrence.tsv",
    "prior_test":"eastern_mediterranean/06_hvar_iznik/README.md",
    "earlier":"eastern_mediterranean/02_historical_search/outputs/inputs.tsv",
    "conflicts":"eastern_mediterranean/05_balkans_anatolia/QUALITY.md",
    "norwich":"tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md",
    "burials":"tarrega_erfurt_kinship/README.md",
    "anchors":"medieval_jewish_kinship/outputs/stage2_jewish50_allpairs.tsv",
}
MED = set("Spain Portugal France Italy Malta Croatia Serbia Greece Turkey Lebanon Syria Israel Jordan Egypt Tunisia Algeria Morocco Libya Cyprus Bosnia Albania Montenegro Slovenia Bulgaria Romania Iraq Bosnia-Herzegovina Palestine Kosovo".split()) | {"Bosnia and Herzegovina","North Macedonia"}
LATE = MED | {"United Kingdom"} | set("Germany Austria Netherlands Belgium Switzerland Ireland Poland Lithuania Hungary Czechia Slovakia Ukraine Moldova Belarus".split())
DISPUTED = {"I34299.TW","I19561.AG"}
FOCAL = {"FOCAL_ERFURT":"Erfurt","FOCAL_TARREGA":"Tarrega","FOCAL_NORWICH":"Norwich"}
WATCH = (("ROQ7","I14852"),("ROQ2","ROQ13"),("I13863","I14851"),("I14741","I14903"),
         ("I33810","I33886"),("I33809","I33893"),("I11094","I11095"),("I35095","I35010"),
         ("I33811","I14839"),("SB606","SB671"))


def check(ok, label):
    if not ok:
        raise ValueError(label)


def sha(f):
    with Path(f).open("rb") as data:
        return hashlib.file_digest(data,"sha256").hexdigest()


def rows(f):
    with Path(f).open(encoding="utf8",newline="") as data:
        return list(csv.DictReader(data,delimiter="\t"))


def table(name, folder=OUT):
    return rows(folder/(name+".tsv"))


def write(f, data, fields=None):
    data = list(data)
    f.parent.mkdir(exist_ok=True,parents=True)
    with f.open("w",encoding="utf8",newline="") as stream:
        out = csv.DictWriter(stream,fields or list(data[0]),delimiter="\t",lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def source(k):
    return ROOT.parent/FILES[k]


def stage(repo, target=STAGE, out=OUT):
    import dates
    from sint import inputs
    pins = []
    def pin(origin,rev,name,file,public=""):
        pins.append(dict(repository=origin,revision=rev,file=name,accession=public,
                         size_bytes=file.stat().st_size,sha256=sha(file)))
    for name in [*FILES.values(),"diaspora_survey/DESIGN.md"]:
        file = ROOT.parent/name
        revision = DESIGN if name.endswith("/DESIGN.md") else GIT
        check(file.read_bytes()==subprocess.check_output(["git","-C",ROOT.parent,"show",revision+":"+name]),name)
        pin("jewish-genetics",revision,name,file)
    method = ["01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py","02_pacific/prepare.py"]
    method += [ENGINE+"/"+f+".py" for f in ("adaptive background background_measures background_peers "
                "background_reads benchmark benchmark_panels consensus hierarchy location panels read_stats "
                "regional regional_segments stability stability_rules study_paths").split()]
    method += [ENGINE+"/"+f for f in ("background_peers.cpp","marker_priority.c","regional_peers.c")]
    method += [AM+"/"+f for f in ("inventory.py","sweep/scan.py","sweep/tabulate.py","sweep/summaries.py",
               "continent/outputs/inputs.tsv","continent/outputs/setup.tsv","continent/REPRODUCE.md",
               "sweep/outputs/setup.tsv","sweep/README.md","continent/run.py",
               "sweep/outputs/validation.tsv","continent/outputs/validation.tsv")]
    for path in method:
        f = target/path
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(subprocess.check_output(["git","-C",repo,"show",SCAN+":"+path]))
        pin("adna-cross-site-kinship",SCAN,path,f)
    for r in rows(target/AM/"continent/outputs/inputs.tsv"):
        if r["input_id"] in (ANNO,IND,SNP,GENO):
            pins.append(dict(repository="public",revision="v66.p1",file=r["input_id"],
                             accession=r["public_source_accession"],size_bytes=r["size_bytes"],sha256=r["sha256"]))
    old, = [r for r in rows(source("earlier")) if r["file"]==HIST]
    pins.append(dict(repository="public",revision="archived",file=HIST,accession=old["accession"],
                     size_bytes=old["size_bytes"],sha256=old["sha256"]))
    pins.extend(inputs())
    pins.extend(dates.inputs())
    for script in sorted(ROOT.glob("*.py")):
        pin("jewish-genetics","deposited",script.name,script)
    write(out/"inputs.tsv",pins)


def activate():
    for r in table("inputs"):
        if r["repository"]=="adna-cross-site-kinship":
            check(sha(STAGE/r["file"])==r["sha256"],r["file"])
    sys.path[:0]=[str(STAGE/AM/"sweep"),str(STAGE/AM),str(STAGE/ENGINE),str(STAGE/"02_pacific")]


def validate(path, name):
    pin, = [r for r in table("inputs") if r["file"]==name and r["repository"]=="public"]
    check(path.stat().st_size==int(pin["size_bytes"]) and sha(path)==pin["sha256"], name)


def cohort():
    quality = {r["id"]:r for r in rows(source("quality"))}
    seen = set()
    for r in rows(source("roster")):
        k,role = r["genetic_id"],r["role"]
        if role!="BG_HISTORICAL" and role not in FOCAL:
            continue
        check(r["master_id"] not in seen,r["master_id"])
        seen.add(r["master_id"])
        year = float(r["date_ce"])
        a = (role in FOCAL or r["country"] in MED) and -500<=year<=1850
        b = (role in FOCAL or r["country"] in LATE) and 851<=year<=1850
        q = quality.get(k)
        if not (a or b) or not q or q["exclude"]!="none" or k in DISPUTED:
            continue
        if int(r["snps_1240k"])<15000 or not r["assessment"].upper().startswith(("PASS","MERGE_PASS","PROVISIONAL_PASS")):
            continue
        check(q["build"]=="GRCh37" and q["role"]==role and q["idx"]==r["idx"] and
              all(q[x]==r[y] for x,y in zip("site mean_ce country full_date assay release snps1240k".split(),
                "locality date_ce country full_date data_type assessment snps_1240k".split())),k)
        yield r,q,("both" if a and b else "med" if a else "late")


def archive_check(s, r, q):
    gid = r["genetic_id"]
    for name, j in (("skeletal_code",3), ("sex",30), ("udg",44), ("lat",17), ("lon",18)):
        check(s[j] == r[name], (gid, name))
    for name, j in (("mt",39), ("x",42), ("hapcon",43), ("warning",48), ("damage",40), ("source",7)):
        check(s[j] == q[name], (gid, name))
    suffix = ".SG" if "Shotgun" in s[21] else ".TW" if "Twist" in s[21] else ".AG"
    check(gid.endswith(suffix), (gid, suffix))


def prior_intervals(records, out):
    # Descriptive crosswalk only. These short intervals have a different ascertainment.
    ids = {r["genetic_id"]: r["master_id"] for r in records}
    comparisons = []
    for k in ("eastern", "backward"):
        for r in rows(source(k)):
            if k == "eastern":
                if float(r["alternative_cm"]) < 8:
                    continue
                x, y = r["west"], r["east"]
                start, end = r["start"], r["end"]
            else:
                if r["read_follow_up"] != "1":
                    continue
                x, y = r["recent"], r["earlier"]
                start, end = r["start_cm"], r["end_cm"]
            a, b = sorted((ids.get(x, "NA"), ids.get(y, "NA")))
            comparisons.append(dict(origin=k, west=x, east=y, chrom=r["chrom"],
                                    start_cm=start, end_cm=end, a=a, b=b, included=int("NA" not in (a,b))))
    check(Counter(r["origin"] for r in comparisons) == dict(eastern=54, backward=2), "historical leads")
    write(out/"earlier.tsv", comparisons)
    windows = {tuple(sorted((r["a"],r["b"]))): r["best_window"] for r in rows(source("windows"))
               if r["fit"] == "wide"}
    wide = []
    for r in rows(source("wide")):
        if r["fit"] != "wide":
            continue
        key = tuple(sorted((r["a"],r["b"])))
        a,b = sorted(ids[g] for g in key)
        check((r["evidence"] == "stable") == (key in windows), key)
        wide.append(dict(a=a, b=b, earlier=r["evidence"], old_votes=r["priority_votes"],
                         old_window=windows.get(key,"none"), included=1))
    check(len(wide) == 48 and len(windows) == 37, "earlier regional review")
    write(out/"wide.tsv", wide)


def build(anno, index, out=OUT):
    activate()
    import inventory
    validate(anno,ANNO)
    validate(index,IND)
    ids=[r.split()[0] for r in index.read_text().splitlines()]
    selected=sorted(cohort(),key=lambda triple:triple[0]["master_id"])
    master={r["master_id"] for r,_,_ in selected}
    check(len(selected)==len(master)==2042 and len(ids)==len(set(ids))==23098,"Roster size")
    pub,records={},[]
    labels,witnesses=defaultdict(set),defaultdict(set)
    with anno.open(encoding="utf-8",newline="") as f:
        t=csv.reader(f,delimiter="\t")
        next(t)
        for item in t:
            s=[v.strip() for v in item]
            if s[2] not in master:
                continue
            pub[s[0]]=s
            for token in s[31].replace(";",",").split(","):
                if token.strip() in ("","..","n/a","n/a (no relatives detected)"):
                    continue
                tag,u,v=(j.strip() for j in token.rsplit(":",2))
                check(s[2] in (u,v) and u!=v,token)
                if u in master and v in master:
                    pair=tuple(sorted((u,v)))
                    labels[pair].add(tag)
                    witnesses[pair].add(s[0])
    for r,q,part in selected:
        k,m,year=r["genetic_id"],r["master_id"],float(r["date_ce"])
        row=int(r["aadr_row_idx"])
        if row>=0:
            s=pub[k]
            check(ids[row]==k and s[2]==m and s[12]==r["full_date"] and s[21]==q["assay"] and
                  s[26]==q["snps1240k"] and s[47]==q["release"] and s[16]==q["country"] and
                  s[15]==q["site"] and abs(1950-float(s[10])-year)<.051,k)
            archive_check(s, r, q)
            lo,hi,flag=inventory.date_range(s[12],year)
            exact = re.fullmatch(r"(\d+) (BCE|CE)", s[12])
            if exact:
                lo = hi = int(exact[1]) * (-1 if exact[2] == "BCE" else 1)
                flag = "ok" if year == lo else "mean_outside"
            method=s[9]
        else:
            check(r["role"]=="FOCAL_TARREGA" and year==1348 and q["source"]=="PRJEB107193",k)
            lo,hi,flag,method=1348,1348,"ok","Context: July 1348 mass grave"
        try:
            valid= -90<=float(r["lat"])<=90 and -180<=float(r["lon"])<=180
        except ValueError:
            valid=False
        # The excavation places Tell Qarassa North in southern Syria. Preserve
        # the archive fields for audit and withhold their distance estimates.
        if m in ("syr005","syr013"):
            valid=False
        records.append(dict(master_id=m,genetic_id=k,role="PRIMARY",damage=int("_d." in k or "_pmd" in k),
            anchor=FOCAL.get(r["role"],"none"),selection=part,panels="all",idx=r["idx"],source_row=row,
            area=r["country"],locality=r["locality"],lat=r["lat"],lon=r["lon"],location_check="in_bounds" if valid else "review",
            year=year,lo=lo,hi=hi,date_check=flag,basis=inventory.date_basis(method),method=method,full_date=r["full_date"],
            skeletal_code=r["skeletal_code"],sex=r["sex"],assay=q["assay"],library=r["udg"],
            **{v:q[v] for v in "snps1240k period source build release mt x hapcon gc warning review".split()},
            damage_estimate=q["damage"]))
    check(Counter(x["selection"] for x in records)==dict(both=232,med=835,late=975),"Selection counts")
    check(Counter(x["anchor"] for x in records)==dict(none=2002,Erfurt=31,Tarrega=7,Norwich=2),"Anchor counts")
    bones=[(r["area"],r["locality"],r["skeletal_code"]) for r in records if r["skeletal_code"] not in ("","..","n/a")]
    check(len(bones)==len(set(bones)),"Repeated specimen at locality")
    prior_intervals(records, out)
    write(out/"people.tsv",records)
    write(out/"controls.tsv",(dict(a=a,b=b,labels="|".join(sorted(labels[a,b])),
              witnesses="|".join(sorted(witnesses[a,b]))) for a,b in sorted(labels)))
    write(out/"previous.tsv",(dict(a=min(a,b),b=max(a,b),included=int(a in master and b in master),
               purpose="identity" if a=="SB606" else "uncertain" if a=="I33811" else "prior_signal")
               for a,b in WATCH))
    print(len(records),"records,",len(labels),"control pairs,",Counter(r["date_check"] for r in records))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method",type=Path)
    parser.add_argument("--metadata",nargs=2,type=Path,metavar=("ANNO","IND"))
    args=parser.parse_args()
    stage(args.method.resolve())
    if args.metadata:
        build(*args.metadata)
