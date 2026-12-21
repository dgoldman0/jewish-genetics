"""Verify compact tables without numerical dependencies. Optional checks use Git or run files."""
import argparse
from hashlib import sha256
from math import isclose
from pathlib import Path
import re

from summarize import OUT, read, summaries

HERE=OUT.parent
SUBJECT="I13863.AG.TW"
FIELDS="n maternal paternal expected_maternal difference".split()


def require(ok,part):
    if not ok:
        raise ValueError(part)


def ints(r,keys):
    return tuple(int(r[k]) for k in keys.split())


def select(rows,**fields):
    selected,=[r for r in rows if all(r[k]==str(v) for k,v in fields.items())]
    return selected


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def inventory(sources):
    paths={HERE/r["file"]:r["sha256"] for r in read("files")}
    expected={HERE/"DESIGN.md",HERE/"DIAGNOSTICS.md",*HERE.glob("*.py"),*HERE.glob("*.sh"),
              *(p for p in OUT.glob("*.tsv") if p.name!="files.tsv")}
    require(set(paths)==expected and len(paths)==len(read("files")),"file inventory")
    for path,h in paths.items():
        require(digest(path)==h,path.name)
    pins=read("inputs")
    require(len(pins)==len({r["key"] for r in pins})==46,"unique inputs")
    for r in pins:
        require(int(r["size_bytes"])>0 and re.fullmatch("[0-9a-f]{64}",r["sha256"]),r["key"])
    if sources:
        import stage
        data={k:stage.frozen(k) for k in stage.REFS}
        require([tuple(r.values()) for r in pins]==[tuple(map(str,r)) for r in stage.inventory(data)],
                "pinned sources")
        print("Verified the frozen public Git records and upstream input manifest.")


def counts():
    for name,expected in summaries().items():
        require(read(name)==expected,name)
    align=read("alignment")
    require([int(r["chrom"]) for r in align]==list(range(1,23)),"autosomes")
    require(sum(int(r["common"]) for r in align)==695387 and
            sum(int(r["excluded"]) for r in align)==27,"common map")
    for r in align:
        a,b,c,d,e=ints(r,"common direct_flip direct_same map_exclusions excluded")
        require(a==b+c+e-d and d==int(r["chrom"]=="17"),"map arithmetic")
    subjects=read("identity")
    require(len({r["sample"].split(".")[0] for r in subjects})==len(subjects)==14,"one record per person")
    require(all(r["build"]=="GRCh37" and r["date"] and r["assay"] for r in subjects),"metadata")
    require({r["master"] for r in read("assays")}=={"I13863"},"same woman")
    polarity=read("polarity")
    for p in subjects:
        if p["gp99"]=="NA":
            require(p["sample"]=="I14898.AG","only the sister lacks probabilities")
            continue
        rows=[r for r in polarity if r["sample"]==p["sample"]]
        require(len(rows)==22 and sum(int(r["agree"]) for r in rows)>=
                .98*sum(int(r["called"]) for r in rows)>0,"polarity")
    ts=read("transmissions")
    require(len(ts)==264 and len(read("products"))==44,"family coverage")
    for r in ts:
        before,n,bad,amb,equal,diff,resolved,both=ints(r,
            "before usable conflict ambiguous equal distinct resolved distinct_both_observed")
        require(before>=n==bad+amb+resolved and resolved==equal+diff and 0<=both<=diff,"genotype states")
    for r in read("products"):
        record=select(ts,family=r["family"],chrom=r["chrom"],gp="0.99",sites="all")
        require(record["usable"]==r["records"] and r["child"]==record["child"] and
                r["parent"]==record["parent"],"product summary")
    for family,target in (("A",(470159,470134,432709,39080)),("B",(545777,545752,497469,48488))):
        r=select(read("families"),family=family,gp="0.99",sites="all")
        require(ints(r,"before usable resolved distinct")==target,"primary counts")
    sis=select(read("sister"),span="target",sites="all")
    require(ints(sis,"distinct_seen other_than_mother equal_hom_seen opposite")== (15,6,181,0),"sister")


def test_contrast(r):
    n,m,p=ints(r,"n maternal paternal")
    e=float(r["expected_maternal"])
    require(n==m+p and 0<=e<=n,"background tally")
    if n:
        require(isclose((m-e)/n,float(r["difference"]),abs_tol=1e-8),"contrast")
    else:
        require(r["difference"]=="NA","sparse contrast")


def compare():
    rows=read("direction")
    for name in ("direction","direct_subsets","captures","comparators","rotations","reference_checks"):
        for r in read(name):
            test_contrast(r)
    for r in rows:
        x,y,a,b,u,v,n,l,m=ints(r,"raw_maternal raw_paternal opposite_maternal opposite_paternal "
                                "missing permits_either distinct shared_conflicts comparable")
        require(a==y+l and b==x+l and x+y+u+v==n and a+b-l<=m,"oppositions")
    for mode in ("direct","imputed"):
        for group in ("all","tv"):
            r=select(rows,mode=mode,sites=group,span="whole",gp="0.99")
            s=select(read("recount"),mode=mode,sites=group)
            require(all(s[k]==r[k] for k in s if not k.startswith("expected_")) and
                    isclose(int(s["expected_numerator"])/int(s["expected_denominator"]),
                            float(r["expected_maternal"]),abs_tol=1e-8),"scalar recount")
            cuts=[z for z in rows if z["mode"]==mode and z["sites"]==group
                  and z["span"].startswith("quarter_")]
            require(len(cuts)==4 and all(sum(int(z[k]) for z in cuts)==int(r[k])
                    for k in list(r)[4:-2]),"quarter totals")
            if mode=="direct":
                a=select(read("captures"),sample=SUBJECT,span="all_calls",sites=group)
                require(all(a[k]==r[k] for k in FIELDS),"split count")
                raw=[s for s in read("direct_subsets") if s["sites"]==group]
                require(all(sum(int(z[k]) for z in raw)==int(r[k]) for k in FIELDS[:3]),"partition totals")
    for r in read("rotations"):
        if r["sample"]!=SUBJECT:
            continue
        key=r["check"]
        if key.startswith("drop_"):
            ref=select(read("reference_checks"),mode=r["mode"],sites="all",test="omit",person=key[5:])
        else:
            ref=select(rows,mode=r["mode"],gp=r["gp"],sites="tv" if key=="tv" else "all",
                       span="whole" if key in ("tv","all") else key)
        require(all(ref[k]==r[k] for k in FIELDS),"target rotation")
    decision=select(read("decisions"),sample=SUBJECT)
    require(decision["stable"]=="father" and int(decision["paternal"])==40,"registered direction")
    for row in read("direct_triples"):
        n,m,x,y=ints(row,"joint discordant boy mother")
        require(n>=m==x+y,"direct observations")
    for r in read("pairs"):
        n,tv,a,b=ints(r,"in_n in_tv out_n out_tv")
        u,v,s,t=[float(r[k]) for k in ("in_diff","in_diff_tv","out_diff","out_diff_tv")]
        ok="sparse" if n<30 or tv<6 or a<300 or b<60 or min(s,t)==0 else (
            "pass" if u/n<.90*s/a and v/tv<t/b else "fail")
        require(r["result"]==ok and (ok=="pass")== (r["person"]=="I14853.AG"),"direct pairs")
    for r in read("implants"):
        require(int(r["trials"])==sum(ints(r,"maternal paternal ties sparse")),"control totals")
    require(len(read("timing"))==2,"time records")


def replay(name):
    require(name.isidentifier(),"trial name")
    trial=HERE/"work"/name
    files={p.name for p in (trial/"summary").glob("*.tsv")}
    summary={k+".tsv" for k in summaries()}
    require(files=={p.name for p in OUT.glob("*.tsv")}-summary-
            {"inputs.tsv","assays.tsv","timing.tsv","files.tsv"},"run manifest")
    for f in files:
        require((trial/"summary"/f).read_bytes()==(OUT/f).read_bytes(),f)
    for r in read("products"):
        p=trial/r["file"]
        require(p.stat().st_size==int(r["size_bytes"]) and digest(p)==r["sha256"],p.name)
    print(name,len(files),"compact result tables and 44 transmission files verified.")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--sources",action="store_true")
    parser.add_argument("--replay",nargs="+",default=[])
    args=parser.parse_args()
    inventory(args.sources)
    counts()
    compare()
    print("Verified both families, all 22 autosomes, the fixed interval, controls and assay checks.")
    for trial in args.replay:
        replay(trial)
