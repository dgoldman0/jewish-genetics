"""Audit the compact study without downloading sequence or opening genotype matrices."""
import argparse
from math import ceil, isclose
from pathlib import Path
import statistics
from tempfile import TemporaryDirectory

from register import ROOT, OUT, F, D, R, PLAN, BASE, check, rows, save, digest, stage, verify
from conclusions import conclusions


def read(name):
    return rows(OUT/(name+".tsv"))


def one(name,**fields):
    r, = [x for x in read(name) if all(x[k]==str(v) for k,v in fields.items())]
    return r


def close(x,y,what="numerical agreement"):
    check(isclose(float(x),float(y),rel_tol=0,abs_tol=0.0000002),(what,x,y))


def threshold(v):
    return sorted(v)[ceil((len(v)-1)*.95)]


def tails(r,values):
    score = float(r["observed"])
    check(len(values)==int(r["n_trial"]),"Trial count")
    check(sum(x>=score for x in values)==int(r["ge"]),r)
    close(statistics.median(values),r["median"])
    close(threshold(values),r["cut"])
    check((score>threshold(values))==bool(int(r["above"])),"Threshold crossing")


def inputs(full):
    pins = {r["key"]:r for r in read("inputs")}
    check(len(pins)==len(read("inputs")) and pins["plan"]["revision"]==PLAN,"Manifest")
    for r in pins.values():
        check(len(r["sha256"])==64 and int(r["size_bytes"])>0,r["key"])
        if r["kind"]=="local":
            verify(ROOT/r["file"],r)
    for k in ("plan","diagnostics","read_plan","read_archive","selection_plan"):
        verify(ROOT/Path(pins[k]["file"]).name,pins[k])
    check(read("files")==read("archive")[:2],"Dobrić inputs")
    for r in read("archive")+read("venosa_files"):
        q = pins[Path(r["url"]).name]
        check(q["revision"]==r["run"] and q["sha256"]==r["sha256"] and q["size_bytes"]==r["size_bytes"],q)
    for name in ("I26709","ROQ7","VEN015"):
        r = one(name+"_counts")
        check(pins["counts_"+name]["sha256"]==r["sha256"] and int(r["bases"])>=int(r["strict"])>0,name)
    check(len(read("people"))==5 and {r["build"] for r in read("people")}=={"GRCh37"},"Build")
    check(one("context")["calibrated"]=="670-775 CE","Venosa context")
    if full:
        with TemporaryDirectory() as data:
            stage(Path(data))
            for f in ("archive","context","inputs"):
                check((Path(data)/"outputs"/(f+".tsv")).read_bytes()==(OUT/(f+".tsv")).read_bytes(),f)


def medieval():
    trials = read("copy_trials")
    check(len(trials)==4096,"Medieval trials")
    largest = [max(float(r["shared"]),float(r["other"])) for r in trials]
    for r in read("copy_controls"):
        tails(r,largest)
        k = r["copy"]
        close(r["observed"],one("copies",assay=F,arm="primary",copy=k,subset="all")["score"])
        true = [float(v[k+"_true"]) for v in trials]
        check(sum(x>threshold(largest) for x in true)==int(r["carrier_above"]),k)
        close(statistics.median(true),r["carrier_median"])
    check(len(read("copies"))==56 and len(read("orientation"))==4,"Both assays and filters")
    for x in read("copies"):
        if x["subset"]!="all":
            continue
        tag = {k:x[k] for k in ("assay","arm","copy")}
        bad = [v for v in read("incompatible") if all(v[k]==w for k,w in tag.items())]
        check(len(bad)==int(x["conflicts"]) and sum(int(v["tv"]) for v in bad)==int(x["tv_conflicts"]),tag)
        for parts in (("left","right"),("original","outside_grid")):
            rr = [one("copies",**tag,subset=s) for s in parts]
            for k in ("score","tv","n","tv_n","conflicts","resolved"):
                close(sum(float(a[k]) for a in rr),x[k])
    pair = one("pair_control")
    tails(pair,[float(x["score"]) for x in read("pair_trials")])
    close(one("pair",region="all",arm="primary")["score"],pair["observed"])
    check(all(r["grid"]==r["aligned"]=="945" and r["disagree"]=="0" for r in read("orientation")),"Grid")


def marmara():
    check([int(r["eligible"]) for r in read("reconstruction")]==[4175,1449,467,26,23],"Prior cohorts")
    trials = read("selection_trials")
    for r in read("selection"):
        k = r["scope"]+"_"+r["choice"]
        tails(r,[float(v[k]) for v in trials])
    for r in read("retest"):
        tails(r,[float(x[r["strategy"]]) for x in read("retest_trials")])
    for a in read("sharing"):
        x = one("sharing",arm=a["arm"],region=a["region"],model="common")
        close(float(a["vs_independent"])+float(a["common_minus"]),x["vs_independent"])
    trials = read("sharing_trials")
    check(len(trials)==9*1024,"Models")
    for r in read("sharing_controls"):
        k = r["model"]
        z = [a for a in trials if a["truth"]==k]
        tails(r,[float(a[k]) for a in z])
        close(r["observed"],one("sharing",arm="primary",region="right",model=k)["common_minus"])
        if k!="common":
            check(sum(min(float(x) for x in list(a.values())[2:])==0 for a in z)==int(r["best_common"]),k)
    for r in read("intact"):
        k = "quarter"+r["quarter"]
        score = float(r["common_minus_pair"])
        close(score,one("sharing",arm="primary",region=k,model="ZI")["common_minus"])
        trials = read("intact_trials")
        check(sum(float(a[k])<=score for a in trials)==int(r["le"]) and
              sum(min(float(a["quarter3"]),float(a["quarter4"]))<=score for a in trials)==int(r["either_le"]),k)
    check(all(int(v["either"])<=int(v["one_switch"])<=min(int(v["copy1"]),int(v["copy2"]))
              for v in read("switch")),"Phase compatibility")


def screen():
    t = read("outward")
    trials = read("outward_trials")
    labels = [x["cohort"] for x in read("summary")]
    check(len(trials)==1024 and len(t)==7090 and all(r["id"] not in (D,"I14820.AG","I14844.AG","I14852.AG")
                                                     for r in t),"Roster")
    check(all(max(float(a[k]) for k in labels)==float(a["joint"]) for a in trials),"Search maxima")
    cut = threshold([float(a["joint"]) for a in trials])
    for r in read("summary"):
        k = r["cohort"]
        part = [x for x in t if x["cohort"]==k]
        check(len({x["id"] for x in part})==len(part)==int(r["people"]),"Cohort")
        close(r["joint"],cut)
        own = threshold([float(a[k]) for a in trials])
        close(r["cutoff"],own)
        for x in part:
            stable = True
            for pre in ("","strict_","global_"):
                covered = int(x[pre+"covered"]) if pre!="global_" else int(x["covered"])
                close(float(x[pre+"left"])+float(x[pre+"right"]),x[pre+"total"])
                positive = covered and all(float(x[pre+f])>0 for f in ("left","right","tv","total"))
                check(int(x[pre+"positive"])==positive,x["id"])
                stable &= bool(positive)
            ok = int(x["covered"])
            check(stable==int(x["stable"]) and (ok and float(x["total"])>own)==int(x["over_cohort"])
                  and (ok and float(x["total"])>cut)==int(x["over_joint"]) and
                  (stable and int(x["clear"]) and int(x["over_joint"]))==int(x["follow"]),x["id"])
        for f in ("covered","positive","stable","over_joint","follow"):
            check(sum(int(a[f]) for a in part)==int(r[f]),(k,f))
    later = read("quarter_trials")
    for v in read("quarters"):
        score = max(float(v["q3"]),float(v["q4"]))
        close(float(v["q3"])+float(v["q4"]),v["primary"])
        for col,key in (("cohort_ge",v["cohort"]),("joint_ge","joint"),("expanded_ge","expanded")):
            check(sum(float(x[key])>=score for x in later)==int(v[col]),key)
    for a,b in zip(trials,later,strict=True):
        close(max(float(a["joint"]),float(b["joint"])),b["expanded"])
    check(sum(r["follow"]=="1" for r in t)==0,"No qualification")


def venosa():
    choices = read("fourth_trials")
    check(len(choices)==8192,"Selected comparisons")
    for r in read("fourth"):
        tails(r,[float(a[r["strategy"]]) for a in choices])
        close(r["observed"],one("venosa_reads",arm="primary",region="q4",subset="all")["score"])
    trials = read("venosa_trials")
    check(len(trials)==4096 and len(read("venosa_windows"))==3,"Venosa trial or count coverage")
    for r in read("venosa_control"):
        k = r["region"]
        tails(r,[float(x[k]) for x in trials])
        close(r["observed"],one("venosa_reads",arm="primary",region=k,subset="all")["score"])
    for arm in ("primary","strict"):
        for subset in ("all","outside","grid"):
            z = {k:one("venosa_reads",arm=arm,region=k,subset=subset) for k in ("q3","q4","right")}
            for k in ("n","tv_n","reads","hard","resolved","conflicts","score","tv"):
                close(float(z["q3"][k])+float(z["q4"][k]),z["right"][k])
    win = read("venosa_background")
    pairs = read("venosa_pairs")
    check(len(pairs)==54,"Three comparisons, masks and regions, both outcomes")
    for v in pairs:
        others = [w for w in win if int(w["matched"])>=1000 and
                  all(w[k]==v[k] for k in ("partner","arm","region","kind"))]
        check(len(others)==int(v["controls"]) and sum(float(w["delta"])<=float(v["delta"]) for w in others)
              ==int(v["as_close"]),"Window ranks")
        close(float(v["excess"])-float(v["expected_excess"]),v["delta"])


def replay(folder):
    administrative = {"inputs","archive","context","files","venosa_files","decisions","repeat",
                      "venosa_windows","venosa_groups","ROQ7_counts","I26709_counts","VEN015_counts"}
    names = sorted(f.name for f in OUT.glob("*.tsv") if f.stem not in administrative)
    if folder:
        result = []
        for name in names:
            a,b = OUT/name,folder/name
            check(a.read_bytes()==b.read_bytes(),name)
            result.append(dict(file=name,sha256=digest(a),bytes=a.stat().st_size,identical=1))
        save(OUT/"repeat.tsv",result)
    repeat = read("repeat")
    check([r["file"] for r in repeat]==names,"All tables replayed")
    for r in repeat:
        verify(OUT/r["file"],dict(size_bytes=r["bytes"],sha256=r["sha256"]))
    print("Verified",len(names),"replayed tables and the public input manifest")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--sources",action="store_true")
    p.add_argument("--compare",type=Path)
    args = p.parse_args()
    inputs(args.sources)
    medieval()
    marmara()
    screen()
    venosa()
    check([{k:str(v) for k,v in r.items()} for r in conclusions(OUT)]==read("decisions"),"Decisions")
    replay(args.compare)
