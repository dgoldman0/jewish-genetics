"""Audit the deposited tables with the Python standard library, optionally checking both Git histories."""
import argparse
import math
from itertools import product, combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare import (ROOT,REPO,OUT,EARLY,LAST,TRIO,BOY,rows,save,sha,check,verify,
                     make_people,prepare)
from outcomes import PARTS,build

TABLES = ("assays assignments conflicts insertions moving outcomes panel_controls priorities read_scores "
          "references regional reproduction sampling sliding spacing strongest windows").split()
REF = ("mixed","regional")
GROUPS = ("earlier","expanded")


def read(name):
    return rows(OUT/(name+".tsv"))


def q95(values):
    return sorted(values)[math.ceil(.95*(len(values)-1))]


def sources():
    for pin in read("inputs"):
        if pin["source"]=="jewish-genetics":
            verify((ROOT if pin["revision"]=="deposited" else REPO)/pin["file"],pin)
    people = read("people")
    expected = [{k:str(v) for k,v in r.items()} for r in make_people()]
    check(people==expected,"Historical metadata")
    roster = {r["id"]:r for r in people}
    for r,i in zip(read("burials"),TRIO,strict=True):
        check(r["id"]==i and r["date"]==roster[i]["full_date"] and
              r["sex"]==roster[i]["sex"] and r["assessment"]=="PASS","Southern Arc")
    old = [r for r in rows(EARLY/"late/direct/pairs.tsv") if r["id1"] in TRIO and r["id2"] in TRIO]
    check({frozenset([r["id1"],r["id2"]]) for r in old if r["joint"]=="0"}==
          {frozenset(v) for v in combinations(TRIO,2)},"Earlier comparisons")
    ctrl = rows(LAST/"zeytinliada/references.tsv")
    omit = {roster[i]["family"] for i in TRIO}
    for key in (*REF,*GROUPS):
        ids = [r["id"] for r in read("references") if r["panel"]==key]
        if key in REF:
            wanted = [r["id"] for r in ctrl if r["kind"]==key and r["family"] not in omit]
        else:
            wanted = [i for i,p in roster.items() if p[key]=="1"]
            check(len(set(roster[i]["family"] for i in ids))==len(ids) and
                  all(roster[i]["role"]=="earlier" for i in ids),key)
        check(ids==wanted and not set(ids)&set(TRIO),key)
    return {i:r for i,r in roster.items() if r["role"] in ("query","boy")}


def pair_tests():
    old = [r for r in rows(LAST/"reserved.tsv") if r["interval"]=="zeytinliada_18_49.0_59.5"]
    new = read("reproduction")
    check(len(old)==len(new)==18 and [dict(**r,repeated=r["ll"]) for r in old]==new,"Earlier scores")
    previous = rows(LAST/"zeytinliada_18_49.0_59.5/conflicts.tsv")
    check(len(previous)==10,"Prior conflicts")
    for b in read("conflicts"):
        check(0<=int(b["opposite10"])<=int(b["opposite"])<=int(b["typed"])<=int(b["sites"]),b)
        r, = [s for s in read("read_scores") if s["part"]==b["part"] and s["reference"]=="mixed"]
        hits = [s for s in previous if s["markers"]==b["markers"] and
                float(r["start"])<=float(s["cm"])<float(r["end"])]
        check(int(b["opposite"])==len(hits) and
              (",".join(s["bp37"] for s in hits) or "none")==b["conflicting_bp"],"Opposing positions")
    check(len(read("spacing"))==16 and len(read("conflicts"))==8 and len(read("read_scores"))==8,"Intervals")
    for key in REF:
        data = [w for w in read("windows") if w["reference"]==key]
        w0,other = data[0],data[1:]
        check(len(other)==len(set((w["chrom"],w["start"]) for w in other))==304 and
              (w0["chrom"],w0["start"])==("18","49.0"),"Genome blocks")
        for w in data:
            check(bool(int(w["matched"]))==(abs(int(w["sites"])-int(w0["sites"]))<=.25*int(w0["sites"])) and
                  float(w["start"])<=float(w["best_start"])<float(w["best_end"])<=float(w["start"])+10.5 and
                  float(w["best_end"])-float(w["best_start"]) in (3,4,5.25,6),w)
        matched = [w for w in other if w["matched"]=="1"]
        for part in PARTS:
            a, = [r for r in read("read_scores") if (r["reference"],r["part"])==(key,part)]
            score = min(float(a["s1"]),float(a["s2"]))
            check(score==float(a["score"]) and (score==float(w0[part]) or (part=="best" and key=="regional")),a)
            high = q95([float(w[part]) for w in matched])
            check(high==float(a["matched_p95"]) and len(matched)==int(a["matched"])>=20 and
                  sum(float(w[part])>=score for w in matched)==int(a["matched_at_least"]) and
                  sum(float(w[part])>=score for w in other)==int(a["at_least"]),a)
            for kind in ("tv","all"):
                r, = [v for v in read("spacing") if (v["reference"],v["part"],v["kind"])==(key,part,kind)]
                check(0<=int(r["positive"])<=256==int(r["runs"]) and
                      float(r["p05"])<=float(r["median"])<=float(r["p95"]),r)
            passed = score>max(high,0) and int(r["positive"])>=256*.9 and float(a["tv"])>0
            check(r["positive"]==a["positive_draws"] and int(passed)==int(a["pass_reference"]),a)
        m = [w for w in read("moving") if w["reference"]==key]
        for w,b in zip(m,other,strict=True):
            check((w["chrom"],w["block"],w["matched"])==(b["chrom"],b["start"],b["matched"]) and
                  float(w["score"])>=float(b["first"]) and 1<=int(w["available"])<=22,w)
        s, = [s for s in read("sliding") if s["reference"]==key]
        mm = [float(r["score"]) for r in m if r["matched"]=="1"]
        check(s["score"]==w0["first"] and q95(mm)==float(s["p95"]) and
              sum(v>=float(s["score"]) for v in mm)==int(s["matched_at_least"]) and
              sum(float(v["score"])>=float(s["score"]) for v in m)==int(s["at_least"]) and
              0<=int(s["joint_regions"])<=int(s["joint_starts"])<=int(s["starts_at_least"])<=int(s["starts"]),s)
    top = read("strongest")
    check(len(top)==5 and all(x["chrom"]!=y["chrom"] or abs(float(x["start"])-float(y["start"]))>=5.25
                              for x,y in combinations(top,2)),"Distinct regions")
    for r in top:
        check(abs(min(float(r[s["reference"]])-float(s["score"]) for s in read("sliding"))-
                  float(r["margin"]))<1e-6,r)
    trials = read("insertions")
    check(len(trials)==len(set(v["seed"] for v in trials))==20,"Recovery")
    for r in trials:
        n = int(r["runs"])
        check(n==(1024 if r["mode"]=="background" else 2048) and
              0<=int(r["localized"])<=int(r["above"])<=n and
              0<=int(r["localized_empirical"])<=int(r["above_empirical"])<=n and
              all(0<=int(r["at_least_"+k])<=n for k in ("first","full","best")),r)


def queries(targets):
    check(len(targets)==39 and BOY in targets,"39 comparison people")
    data = read("regional")
    results = {(r["id"],r["reference"],r["part"]):r for r in data}
    check(len(data)==312 and set(results)==set(product(targets,GROUPS,PARTS)),"39 people in eight comparisons")
    for pat in read("assignments"):
        key,name = pat["reference"],pat["part"]
        check(sum(int(pat[k]) for k in ("opposite","ambiguous","third_base","no_reference","assigned"))==
              int(pat["joint"]),"Assigned alleles")
        obs = [results[i,key,name] for i in targets]
        enough = [r for r in obs if r["covered"]=="1"]
        for r in obs:
            i = r["id"]
            l,h = int(r["left_sites"]),int(r["right_sites"])
            check(l+h==int(r["sites"])<=int(pat["assigned"]) and
                  int(r["tv_sites"])<=int(pat["tv"]) and int(r["match"])<=l+h and
                  0<=int(r["rare_match"])<=int(r["rare_sites"])<=int(pat["rare"]) and
                  (r["review"],r["assay"])==(targets[i]["review"],targets[i]["assay"]),r)
            check(abs(float(r["ll"])-float(r["left"])-float(r["right"]))<2e-6,r)
            if r["normalized"]!="NA":
                check(abs(float(r["expected"])+float(r["gain"])*float(r["normalized"])-float(r["ll"]))<1e-5,r)
            check((r in enough)==(l+h>=40 and min(l,h)>=10 and int(r["tv_sites"])>=8),r)
            for clear in (False,True):
                group = [v for v in enough if not clear or v["review"]=="none"]
                prefix = "clear_" if clear else ""
                rank = str(1+sum(float(v["normalized"])>float(r["normalized"]) for v in group)) if r in group else "NA"
                check(int(r[prefix+"eligible"])==len(group) and r[prefix+"rank"]==rank,(key,name,i,rank))
    simulations = read("sampling")
    check(len(simulations)==len({r["seed"] for r in simulations})==312 and
          {(r["id"],r["reference"],r["part"]) for r in simulations}==set(results),"Carrier experiments")
    for r in simulations:
        check(int(r["runs"])==2048 and all(0<=int(r[k])<=2048 for k in
              ("bg_at_least","carrier_at_least","power","bg_positive_parts","carrier_positive_parts")),r)
    checks = read("priorities")
    check(len(checks)==78 and {(r["id"],r["part"]) for r in checks}==set(product(targets,("first","best"))),"Follow-ups")
    for r in checks:
        name,i = r["part"],r["id"]
        a,b = [results[i,key,name] for key in GROUPS]
        controls = [p for p in read("panel_controls") if p["part"]==name]
        maxima = [float(v["maximum"]) for v in controls if int(v["eligible"])>0]
        check(len(controls)==304 and len(maxima)==int(r["group_windows"])>=20 and
              q95(maxima)==float(r["group_p95"]) and a["ll"]==r["ll"] and
              sum(v>=float(r["ll"]) for v in maxima)==int(r["group_at_least"]),r)
        adequate = a["covered"]==b["covered"]=="1"
        good = adequate and min(float(v[k]) for v in (a,b) for k in ("ll","left","right","tv"))>0
        lead = good and a["review"]=="none" and float(a["ll"])>q95(maxima)
        check(int(adequate)==int(r["adequate"]) and int(good)==int(r["positive_both"]) and
              int(lead)==int(r["follow_up"]),r)
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        for key in ("regional","read_scores","priorities","conflicts"):
            save(tmp/(key+".tsv"),read(key))
        build(tmp)
        for f in ("outcomes.tsv","assays.tsv"):
            check(sha(tmp/f)==sha(OUT/f),f)


def replay(repeat):
    if repeat:
        check(repeat.resolve()!=OUT.resolve(),"Repeat directory must differ")
    pairs = []
    for k in TABLES:
        f = k+".tsv"
        h = sha(OUT/f)
        other = sha(repeat/f) if repeat else h
        check(h==other,f)
        pairs.append(dict(file=f,first=h,repeat=other))
    if repeat:
        save(OUT/"replay.tsv",pairs)
    else:
        check(pairs==read("replay"),"Repeat digests")
    print("Matched",len(pairs),"result tables.")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--compare",type=Path)
    ap.add_argument("--sources",type=Path,nargs=2,metavar=("KINSHIP","WORKBOOK"))
    a = ap.parse_args()
    replay(a.compare)
    if not a.compare:
        targets = sources()
        if a.sources:
            with TemporaryDirectory() as temp:
                tmp = Path(temp)
                prepare(tmp,*a.sources)
                for f in ("inputs.tsv","people.tsv","burials.tsv"):
                    check(sha(tmp/"outputs"/f)==sha(OUT/f),f)
        pair_tests()
        queries(targets)
        check((ROOT/"CHECKSUMS.sha256").read_text().splitlines()==
              [sha(f)+"  "+str(f.relative_to(ROOT)) for f in sorted(OUT.glob("*.tsv"))],"Output hashes")
        print("Verified sources, read scores, windows, inserted copies, 39 regional comparisons and decisions.")
