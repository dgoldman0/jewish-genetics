"""Check the retained evidence without access to the archive or large arrays."""
import argparse
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median

from registry import current, check, rows, verify, ROOT, OUT, REPO, sha, stage, PEOPLE, save
from decisions import TABLES, decide


def get(k):
    return rows(OUT/(k+".tsv"))


def provenance(original):
    pins = {r["key"]:r for r in get("inputs")}
    check(len(pins)==len(get("inputs")),"Input identity")
    for key,p in pins.items():
        if p["kind"] in ("repo","local"):
            verify(REPO/current(p["file"]) if p["kind"]=="repo" else ROOT/p["file"],p)
    if original:
        with TemporaryDirectory() as tmp:
            stage(Path(tmp))
            for name in ("inputs.tsv","people.tsv"):
                check(sha(Path(tmp)/"outputs"/name)==sha(OUT/name),name)
    for s,f in zip(rows(ROOT/"archive.tsv"),get("files"),strict=True):
        check(all(f[k]==v for k,v in s.items()) and
              f["sha256"]==pins[Path(s["url"]).name]["sha256"],"ENA metadata")
    prior = rows(REPO/pins["archive"]["file"])
    old, = [v for v in prior if v["genetic_id"]=="I26709.AG"]
    check(old["sha256"]==get("files")[0]["sha256"],"Original alignment hash")
    people = get("people")
    check(tuple(r["master_id"] for r in people)==PEOPLE and people[-1]["age"]=="Fetus; 34-40 wks." and
          people[-1]["full_date"]=="300-600 CE","Published burial")
    check(len(get("groups"))==6 and all(v["LB"]=="S26709.Y1.E1.L1" for v in get("groups")),"Capture")
    count, = get("counts")
    check(count["sha256"]==pins["dobric_counts"]["sha256"] and count["passing"]=="364250" and
          len(get("windows"))==3 and all(int(r["primary"])>=int(r["strict"])>0 for r in get("windows")),
          "Chromosome count")
    old, = [r for r in rows(REPO/pins["screen"]["file"]) if r["id"]=="I26709.AG"]
    new, = get("imputed")
    check(all(new[k]==v for k,v in old.items() if k!="cohort"),"Prior score")
    check(all(r["wrong"]==r["tv_wrong"]=="0" and int(r["tv"])>2000 for r in get("orientation")),"Orientation")


def calibration():
    direct = {(r["arm"],r["region"]):r for r in get("direct") if r["subset"]=="all"}
    for arm in ("primary","strict"):
        for k in ("n","tv_n","fixed","resolved","contrary","score","tv"):
            full = float(direct[arm,"full"][k])
            for parts in (("left","right"),tuple(f"quarter{i}" for i in range(1,5))):
                check(abs(full-sum(float(direct[arm,p][k]) for p in parts))<4e-7,("Sum",arm,k))
    trials = get("simulations")
    check(len(trials)==12288,"Trial count")
    for r in get("calibration"):
        k = r["region"]
        q = [v for v in trials if v["region"]==k]
        check([int(v["trial"]) for v in q]==list(range(4096)) and r["score"]==direct["primary",k]["score"],k)
        target = float(r["score"])
        for field in ("null","fixed"):
            t = sorted(float(v[field]) for v in q)
            cutoff = t[ceil(.95*(len(t)-1))]
            check(int(r[field+"_ge"])==sum(v>=target for v in t) and float(r[field+"95"])==cutoff,k)
        pos = [float(v["carrier"]) for v in q]
        check(int(r["carrier_le"])==sum(v<=target for v in pos) and
              abs(float(r["carrier_median"])-median(pos))<2e-7 and
              int(r["recovered"])==sum(v>float(r["null95"]) for v in pos),k)


def untyped():
    controls = get("controls")
    focal = get("pairs")
    check(len(focal)==54 and len(get("quarters"))==72 and len(controls)==2448,"Comparison grid")
    for r in controls+focal+get("quarters"):
        check(int(r["matched"])+int(r["unmatched"])==int(r["sites"]),r["region"])
        for prefix in ("","expected_"):
            val = float(r[prefix+"between"])-(float(r[prefix+"first"])+float(r[prefix+"second"]))/2
            check(abs(val-float(r[prefix+"excess"]))<2e-7,r["pair"])
        check(abs(float(r["excess"])-float(r["expected_excess"])-float(r["delta"]))<2e-7,r["arm"])
    for v in focal:
        group = [r for r in controls if r["pair"]==v["pair"] and r["arm"]==v["arm"] and
                 r["kind"]==v["kind"] and r["region"]==v["region"] and int(r["matched"])>=1000]
        check(all(float(r["lo"])>=70 or float(r["hi"])<=38.5 for r in group),"Exterior")
        count = sum(float(r["delta"])<=float(v["delta"]) for r in group)
        check(count==int(v["as_close"]) and len(group)==int(v["controls"]) and
              abs((count+1)/(len(group)+1)-float(v["rank_fraction"]))<1e-7,"Rank")
    check(not get("contrary"),"Unanimous differences outside both grids")


def calls():
    phases = get("phase_check")
    check(len(phases)==8 and all(r in get("predictions") and int(r["support"])>0 and
          r["copy1"]!=r["predicted_alt"] and r["copy2"]==r["predicted_alt"] for r in phases),"Phasing")
    for r in get("reference"):
        check(0<=int(r["perfect"])<=int(r["as_good"])<=int(r["references"])==1006,"Reference distribution")
    z = {(r["arm"],r["region"],r["comparison"]):r for r in get("calls")}
    check(len(z)==56,"Comparison count")
    for (arm,reg,pair),r in z.items():
        check(int(r["depth6"])>=int(r["called"])>=int(r["two_bases"])>=int(r["variable"])>=
              int(r["incompatible"]) and int(r["depth6"])>=int(r["unanimous"])>=int(r["opposing"]),"Calls")
        if reg=="full":
            for k in list(r)[3:]:
                check(int(r[k])==sum(int(z[arm,p,pair][k]) for p in ("left","right"))==
                      sum(int(z[arm,f"quarter{i}",pair][k]) for i in range(1,5)),k)
    check(len(get("conflicts"))==2 and len(get("molecules"))==2,"Conflicting site")
    for r,m in zip(get("conflicts"),get("molecules"),strict=True):
        check(r["bp"]==m["bp"]=="30356647" and r["arm"]==m["arm"] and r["grid"]=="1"
              and r["panel"]=="0" and [r[k+"_genotype"] for k in PEOPLE]==["T","C","T"] and
              int(m["reads"])==sum(map(int,r["I26709_ACGT"].split(",")))==int(m["forward"])+int(m["reverse"])
              and int(m["endpoints"])>=11 and int(m["lanes"])>=4,"Read evidence")
        check(z[r["arm"],"right","trio"]["incompatible"]=="0" and
              z[r["arm"],"left","trio"]["incompatible"]=="1","Conflict location")


def repeat(other):
    if other:
        check(other.resolve()!=OUT.resolve(),"Need a separate run")
        results = []
        for k in TABLES:
            name = k+".tsv"
            a,b = sha(OUT/name),sha(other/name)
            check(a==b,k)
            results.append(dict(table=k,rows=len(get(k)),sha256=a,repeat_sha256=b))
        save(OUT/"repeat.tsv",results)
    check([r["table"] for r in get("repeat")]==list(TABLES),"Repeated table list")
    for r in get("repeat"):
        check(r["sha256"]==r["repeat_sha256"]==sha(OUT/(r["table"]+".tsv")) and
              len(get(r["table"]))==int(r["rows"]),r["table"])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--compare",type=Path)
    args = p.parse_args()
    provenance(args.sources)
    calibration()
    untyped()
    calls()
    final = [{k:str(v) for k,v in r.items()} for r in decide(OUT)]
    check(final==get("decisions") and [r["passed"] for r in final]==["1","0","1"],"Decision")
    repeat(args.compare)
    print("Verified the public input records, all three intervals, 12,288 simulation rows and 16 repeated tables.")
