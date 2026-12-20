"""Reconstruct the dated searches and all matched comparisons from compact records."""
import argparse
from collections import defaultdict
from math import ceil,isclose
from pathlib import Path
from tempfile import TemporaryDirectory

from cohort import (HERE,OUT,ORIGINS,STARTS,CHECKS,require,validate,registry,
                    prepare,saved,holds,pair,extra)
from affinity import candidates, reference, choose, FAMILY, PROXIES
from sensitivity import choices
from ranking import (COMPARISONS,common_roster,participants,matches,summarize)
from report import assess, build
from discovery import classify
from scan import longest


def compare_files(generated, reference):
    files = sorted(p for p in generated.rglob("*.tsv") if p.is_file())
    require(bool(files),"no generated tables")
    for path in files:
        rel = path.relative_to(generated)
        require(path.read_bytes()==(reference/rel).read_bytes(),rel)
    return len(files)


def check_pairs(reg,path,expected,passing,mandatory):
    scores = saved("screen",path)
    fits = saved("audits",path)
    def key(r):
        return r["start"],r["other"]
    require(list(map(key,scores))==expected,"direct list")
    require(len({pair(*k) for k in expected})==len(expected),"duplicate pairs")
    require([key(q) for q in fits]==[key(q) for q in scores if q["tested"]=="1"],"fitted set")
    available = holds(reg)
    for q in scores:
        a,b = k = key(q)
        require(q["hold"]==available[b] and int(q["annotated"])==int(pair(*k) in reg.known),k)
        ok = int(q["all_n"])>=3000 and int(q["tv_n"])>=600
        require(ok==bool(int(q["available"])),k)
        high = float(q["all_z"])>=4.43 and float(q["tv_z"])>=2
        take = (high or k in mandatory or q["trigger"]!="none" or q["annotated"]=="1" or q["audit"]!="none")
        require(bool(int(q["tested"]))==(ok and take),k)
    tracts = defaultdict(list)
    for q in saved("segments",path):
        require(q["panel"]=="no18" and int(q["chrom"]) in set(range(1,23))-{18},key(q))
        t = dict(q, start_cm=float(q["start_cm"]),end_cm=float(q["end_cm"]))
        require(t["end_cm"]>t["start_cm"] and float(t["len_cm"])>=12,"length")
        tracts[key(q)].append(t)
    indices = {key(q):q for q in scores}
    fields = "k1_alt_gw_all k1_alt_gw_tv k1_ref_gw_all k1_ref_gw_tv tract_k1_alt_all tract_k1_ref_all ibd_cm_all ibd_cm_tv llr_all llr_tv max_tract_all max_tract_tv".split()
    for r in fits:
        k = key(r)
        require(r["panel"]=="no18" and r["omitted"]=="18",k)
        require(all(isclose(float(r[q]),float(indices[k][q])) for q in
                ("all_z","tv_z","all_n","tv_n","all_r","tv_r")),k)
        kind = classify(dict(r,all_z=float(r["all_z"]),tv_z=float(r["tv_z"])),{f:float(r[f]) for f in fields})
        require(kind==r["support"],k)
        if kind=="segment":
            for mode in ("all","tv"):
                total = sum(float(x["len_cm"]) for x in tracts[k] if x["mode"]==mode)
                require(abs(total-float(r["ibd_cm_"+mode]))<.2,k)
    for r in saved("leave",path):
        size,c = longest(tracts[key(r)])
        require(float(r["overlap"])==max(0,size) and c==int(r["chrom"]),key(r))
    require({key(r) for r in assess(scores,path) if r["passed"]}==set(passing),"promotion gates")


def check_lists(reg,path,pools,combined=False):
    sizes = {}
    for q in saved("opportunities",path):
        c,assay = q["comparison"],q["assay"]
        cap,targets = common_roster(reg,pools,c)
        require(float(q["cap_ce"])==cap and int(q["available"])==len(targets),"shared roster")
        require(int(q["starts"])==len(participants(c,pools)),"pool count")
        sizes[c,assay] = int(q["eligible"]),set(targets)
    seen = defaultdict(list)
    for r in saved("leaders",path):
        c,t,a,b = (r[k] for k in ("comparison","assay","start","other"))
        n,targets = sizes[c,t]
        require(a in participants(c,pools) and b in targets and
                (t=="all" or reg.people[b]["assay"]==t),r)
        require(int(r["worst"])==max(int(r[q+"_rank"]) for q in ("odd","even","tv"))<=n,r)
        seen[c,t,a].append((int(r["rank"]),int(r["worst"]),-float(r["all_z"]),b))
    for c in COMPARISONS+(("DVM",) if combined else ()):
        for a in participants(c,pools):
            for t in ("all","1240k"):
                rows = seen[c,t,a]
                n = ceil(sizes[c,t][0]*(.02 if t=="all" else .01))
                require([j[0] for j in rows]==list(range(1,n+1)) and len({v[-1] for v in rows})==n,(a,c))
                require([v[1:] for v in rows]==sorted(v[1:] for v in rows),(a,c,"ordering"))


def audit(tmp,publications):
    validate()
    prepare(tmp)
    r = registry()
    require(len(saved("arithmetic"))==156 and all(isclose(float(x["expected"]),float(x["fast"]),
            rel_tol=.00001,abs_tol=.00011) for x in saved("arithmetic")),"direct arithmetic")
    require(len(saved("duplicates"))==7 and all(max(float(x["all_r"]),float(x["tv_r"]))<.62
            for x in saved("duplicates")),"technical replicates")
    require([int(t["sites"]) for t in saved("calibration")]==[714780,119265],"marker sets")
    common = {(a,b) for _,b,origins in matches(saved("opportunities"),saved("leaders")) for a in origins}
    check_pairs(r,OUT,r.pairs+CHECKS,CHECKS,common|{(a,b) for a,b in r.pairs if b in STARTS}|set(CHECKS))
    late = [("VEN015.AG",b) for b,q in r.people.items() if 700<float(q["mean_ce"])<=775]
    require(len(late)==984,"Venosa boundary")
    check_pairs(r,OUT/"late",late,[],set())
    family = [(a,b) for a in STARTS for b in FAMILY]+[FAMILY]
    check_pairs(r,OUT/"alternative/family",family,[FAMILY],set(family))
    require(any((x["a"],x["b"])==("QED-2","QED-7") for x in extra("recurring")),"known family")
    alt = tmp/"alternative"
    alt.mkdir()
    original = choices(OUT,"geographic")
    group = candidates(r)
    require({j["id"]:j["country"] for j in saved("reference",OUT/"alternative")}==reference(r,group),
            "late references")
    coords = {j["id"]:{k:float(j[k]) for k in PROXIES} for j in saved("affinity",OUT/"alternative")}
    second = choose(r,group,coords,alt)
    for source,dest,pool in ((OUT,tmp,original),(OUT/"alternative",alt,second)):
        check_lists(r,source,pool)
        summarize(pool,r.people,source,dest)
    both = {k:list(dict.fromkeys(original[k]+second[k])) for k in ORIGINS}
    check_lists(r,OUT/"common",both,True)
    build(OUT,tmp)
    if publications:
        from sources import check_publication
        check_publication(HERE/"work",tmp)
    require([q["other"] for q in saved("first") if q["original"]=="1"]==
            ["QED-2.SG","QED-7.SG","I26753.AG","QED-7.SG"],"first places")
    require(all(q["chr18_follow"]=="0" for q in saved("people") if q["id"] in FAMILY),"source interval")
    print("Verified 13,493 pairs, 984 date checks, two Hvar controls and the Qornet ed-Deir family.")
    print("Rebuilt",compare_files(tmp,OUT),"tables. All comparisons match.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--publications",action="store_true")
    cli.add_argument("--cache",type=Path,help="Full replay on compute host")
    cli.add_argument("--runs",action="store_true",help="Check the three retained local copies of the runs")
    args=cli.parse_args()
    with TemporaryDirectory() as root:
        audit(Path(root),args.publications)
    if args.runs:
        for tag in ("first","replay","common"):
            print(tag,compare_files(HERE/"work"/tag,OUT),"identical tables")
    if args.cache:
        from scan import run
        with TemporaryDirectory(dir=HERE) as root:
            target = Path(root)/"replay"
            run(args.cache,target,STARTS)
            print(compare_files(target,OUT),"identical genomic outputs")
