"""Audit archived public tables without the genotype caches, toolkit, or compute host."""
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"
RECON = HERE.parent/"chr6_reconstruction/outputs"


def require(ok, item):
    if not ok:
        raise ValueError(item)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    require(rows and all(None not in r and None not in r.values() for r in rows),path)
    return rows


def table(name):
    return read(OUT/(name+".tsv"))


def select(rows, **keys):
    return [r for r in rows if all(r[k]==str(v) for k,v in keys.items())]


def one(rows, **keys):
    r, = select(rows,**keys)
    return r


def totals(rows,*keys):
    return tuple(sum(int(r[k]) for r in rows) for k in keys)


def archive():
    manifest = read(HERE/"checksums.tsv")
    paths = sorted(OUT.glob("*.tsv"))
    require({p.name:sha(p) for p in paths}=={r["file"]:r["sha256"] for r in manifest},"output hashes")
    inputs = table("inputs")
    pin = {r["input"]:r["sha256"] for r in inputs}
    require(len(inputs)==len(pin),"input identity")
    prior = {r["input"]:r["sha256"] for r in read(RECON/"inputs.tsv")}
    for r in inputs:
        k = r["input"]
        require(int(r["bytes"])>0 and len(bytes.fromhex(pin[k]))==32 and not k.startswith("/"),k)
        if k in prior:
            require(pin[k]==prior[k],k)
        if k.startswith(("jewish_levantine_sharing/","jewish_founder_populations/")) and "/work/" not in k:
            require(sha(ROOT/k)==pin[k],k)
    require(pin["FOLLOWUP.md"]==sha(HERE/"FOLLOWUP.md"),"secondary plan")
    require(pin["bundle/markers.snp"]==pin["v66.p1_2M_compatibility.aadr.patch.PUB.snp"],"map")
    require(all(r in inputs for r in table("catalog_inputs")),"catalog provenance")
    for r in read(RECON/"phasing.tsv"):
        if r["chrom"]=="6":
            require(pin[f'run_6_{r["side"]}_{r["seed"]}.npy']==r["calls_sha256"],"copy inputs")
    require(all(r in read(HERE.parent/"outputs/samples.tsv") and r["build"]=="GRCh37"
                for r in table("anchors")),"sample identities")
    print("Verified",len(paths),"tables and",len(pin),"input records")


def historical():
    groups = ("east","west")
    cohort, = table("cohort")
    require(totals([cohort],"people","east","west")== (13706,384,1062),"collection")
    profiles = {r["genetic_id"]:r for r in table("people")}
    require(set(profiles)=={r["sample"] for r in table("quality")},"metadata coverage")
    keys = ("reference","locus_id")
    hits,spec,controls = table("hits"),table("specificity"),table("controls")
    observed = set()
    for r in table("summary"):
        key = {k:r[k] for k in keys}
        observed.add(tuple(key.values()))
        cov = one(table("coverage"),**key)
        require(int(cov["polymorphic"])==int(r["d_forced"])+int(r["h_forced"]) and
                int(cov["testable_candidates"])<=int(cov["testable"])<=int(cov["ranked"])<=13705,key)
        require(r["template_ok"]=="1" and r["d_bad"]==r["h_bad"]=="0",key)
        found = select(hits,**key)
        require(len(found)==len({h["target_id"] for h in found}),key)
        cand = select(found,target_role="candidate")
        require(len(cand)==int(r["candidate_both_pass"]) and
                len(found)-len(cand)==int(r["control_hits"])==1,key)
        require(totals(select(controls,**key),"both")== (1,),key)
        require(sum(h["direction"]=="backward" for h in cand)==int(cov["earlier_hits"]),key)
        require(sum(max(float(h["worst_oh_ratio_all"]),float(h["worst_oh_ratio_tv"]))<.65
                    for h in cand)==int(cov["mismatch_both"]),key)
        for h in found:
            require(h["target_id"] not in h["members"].split(",") and
                    profiles[h["target_id"]]["master_id"]==h["target_master_id"],h)
            for half in ("d","h"):
                require(int(h[half+"_n"])>=25 and int(h[half+"_tv"])>=5 and
                        float(h[half+"_z"])>=2.5 and float(h[half+"_ztv"])>0,h)
            require(h["continuity_flag"]!="continuous_all_carrier",h)
        ranked = select(spec,**key)
        require([int(x["rank_z"]) for x in ranked]==list(range(1,31)) and
                all(x["total_tested"]==cov["ranked"] for x in ranked),key)
        require(all(bool(int(x["passed_two_half"]))==(x["target_id"] in {h["target_id"] for h in found})
                    for x in ranked),key)
    require(len(observed)==10,"complete scans")
    for ref,n in zip(groups,(29,22)):
        s = one(table("summary"),reference=ref,locus_id="primary")
        require(int(s["candidate_both_pass"])==n and s["candidate_continuous"]=="0",ref)
        require(one(spec,reference=ref,locus_id="control4",rank_z=1)["target_id"]=="I14903.AG",ref)
        for results in (spec,table("restricted_top")):
            top = [r["target_id"] for r in select(results,reference=ref,locus_id="primary")[:3]]
            require(top==["I13865.AG","CGG_2_107508.SG","I2143.AG"],top)
    require(len(table("extra_markers"))==15 and
            all(r["tv"]=="1" for r in table("extra_markers")),"extra historical markers")
    require(all(r["candidate_continuous"]=="0" for r in table("restricted")),"restricted")
    hitset = {(r["reference"],r["locus_id"],r["target_id"]) for r in hits}
    candidates = table("candidates")
    require(len(candidates)==33 and totals(candidates,"both_references","also_trimmed","also_full",
            "top_three","both_continuous")== (18,8,7,2,0),"historical decisions")
    for r in candidates:
        name = r["sample"]
        p,t,f = [all((g,k,name) in hitset for g in groups) for k in ("primary","trim250","full")]
        require(totals([r],"both_references","also_trimmed","also_full")== (p,p and t,p and t and f),name)
    for r in table("observations"):
        require(int(r["tv_matches"])<=int(r["tv_calls"])<=int(r["calls"])<=int(r["sites"])
                and int(r["matches"])<=int(r["calls"]),r)
    simulated = table("trials")
    require(len(simulated)==len({r["sim"] for r in simulated})==288,"simulations")
    require(set(Counter(r["donor"] for r in simulated).values())=={3},"paired backgrounds")
    for r in table("calibration"):
        block = select(simulated,band=r["band"],mode=r["mode"])
        require(len(block)==int(r["profiles"])==32,r)
        keys = ("both","low","bins","span","tv_span","continuous")
        require(totals(block,*keys)==totals([r],*keys),r)
        require(all(int(t["changed"])<=int(t["replaced"])<=int(t["calls"]) for t in block),r)
    require(totals(select(simulated,mode="full"),"both","span","tv_span","continuous")== (45,22,0,0),
            "calibration")
    print("Reconciled both frequency panels, five intervals, controls and 288 calibration profiles")


def extension():
    intervals = table("intervals")
    for r in table("network"):
        flag = "independent" if r["independent"]=="1" else "eligible"
        pairs = [x for x in intervals if x["panel"]==r["panel"] and x[flag]=="1"]
        require(len(pairs)==int(r["pairs"]),r)
        if r["independent"]=="1":
            require(r["triples"]==r["quartets"]=="0",r)
    tab = table("compatibility")
    group = defaultdict(list)
    fields = ("test","window","lo","hi","gp","kind","template","people")
    def key(r):
        return tuple(r[k] for k in fields)
    for r in tab:
        group[key(r)].append(r)
    loc = defaultdict(list)
    for r in table("exclusions"):
        x = set(r["dosage"].split(","))
        require("0" in x and "2" in x and "3" not in x,r)
        loc[key(r)].append(int(r["bp"]))
    bounds = {key(r):r for r in table("bounds")}
    require(set(bounds)==set(group) and set(loc)<=set(group),"comparison coverage")
    for k,rows in group.items():
        total = one(rows,grid="all")
        parts = [r for r in rows if r["grid"]!="all"]
        names = ("called","bad","tv","bad_tv")
        require(totals(parts,*names)==totals([total],*names),k)
        require(int(total["bad_tv"])<=int(total["bad"])<=int(total["called"]),k)
        b = bounds[k]
        lo,hi = int(b["lo"]),int(b["hi"])
        if k in loc or total["bad"]=="0":
            ix = loc[k]
            require(len(ix)==int(total["bad"]) and ix==sorted(set(ix)),k)
            ends = [lo-1,*ix,hi+1]
            gaps = [right-left-1 for left,right in zip(ends,ends[1:])]
            require((gaps[0],max(gaps),gaps[-1])==totals([b],"from_left","bp","from_right"),k)
            require(not ix or (str(ix[0]),str(ix[-1]))==(total["first"],total["last"]),k)
    for lab,n,nt in (("full",269,56),("primary",256,54),("trim250",251,53)):
        r = one(tab,test="replay",window=lab,grid="all",gp=99,kind="joint")
        require(totals([r],"called","bad","tv")== (n,0,nt),r)
    for lab,n in (("four",120),("historical",848)):
        r = one(tab,test="erfurt",window="erfurt",grid="all",gp=99,kind=lab)
        require(totals([r],"called","bad")== (n,0),r)
    for gp,expect in ((99,[30,36,54,151]),(999,[23,29,32,120])):
        pairs = [r for r in select(tab,window="intersection",kind="joint",grid="all",gp=gp)
                 if r["test"].startswith("I")]
        require(sorted(int(r["bad"]) for r in pairs)==expect and all(int(r["bad_tv"])>0 for r in pairs),gp)
    for gp,n in ((99,251),(999,223)):
        r = one(tab,test="M13692",window="intersection",kind="all_people",gp=gp,grid="all")
        require(totals([r],"called","bad")== (n,0),r)
    for trial in (1,2,3):
        for lab,n in (("M13692",0),("M29392",4)):
            rows = select(tab,test=lab,window="intersection",grid="all",kind=f"phase{trial}",gp=99)
            pair, = [r for r in rows if "," in r["people"]]
            require(int(pair["bad"])==n,pair)
    phase = table("phase_review")
    require(len(phase)==60 and len(select(phase,test="M13692",event="continuous",eligible=1))==12,"phase")
    require(all(r["event"]=="unresolved" for r in phase if r["test"] in ("short","long","primary")),"review")
    print("Checked network overlaps, both marker grids, exclusions, flanks and 60 phase reviews")


def modern():
    d = table("disputed")
    seq = {r["bp"]:r for r in read(RECON/"sequence.tsv")}
    forced = {r["bp"]:r for r in table("conditional")}
    require(len(forced)==251 and all(r["with_pair"] in "ACGT" for r in forced.values()),"six-person bases")
    require(Counter(r["grid"] for r in forced.values())=={"original":166,"other":85},"two grids")
    for p,r in forced.items():
        require(r["original"]==seq[p]["conditional_base"] and r["with_pair"]==r["estimated"]
                and all(r["with_pair"] in r[name] for name in ("B0047","B0168")),p)
    require(len(d)==18 and len(select(d,historical="."))==12,"disputed and unresolved")
    for r in d:
        p = r["bp"]
        require(r["B0047"]==2*r["estimated"] and r["estimated"]==seq[p]["modern_phase"],p)
        if r["historical"]==".":
            require(r["M13692"]=="1" and forced[p]["with_pair"]==r["estimated"],p)
        else:
            require(r["M13692"]=="0" and r["R3359.SG"]==2*r["historical"] and
                    r["historical"]!=r["estimated"],p)
    proxy = table("modern_proxy")
    require(Counter(r["status"] for r in proxy)=={"fixed":1039,"either":1,"missing":3},"proxy calls")
    require({r["bp"] for r in proxy if r["status"]!="fixed"}=={r["bp"] for r in table("unfixed")},
            "unfixed positions")
    require({r["bp"] for r in proxy if r["comparison"]=="differ"}==
            {r["bp"] for r in d if r["historical"]!="."},"direct disagreements")
    require(all(r["modern_B0047"]=="." or r["modern_B0047"]==forced[r["bp"]]["with_pair"]
                for r in proxy if r["bp"] in forced),"modern comparison")
    for r in table("specific_bases"):
        require(r["ids"]=="B0047" and r["force_all"]=="1",r)
    require(totals(select(table("direct"),sample="B0047",window="primary"),"called","bad")== (223,0),
            "B0047 comparison")
    for name,n in (("B0418",1012),("B0462",1034)):
        require(totals(select(table("b0047"),sample=name,window="full"),"called","conflicts")== (n,0),name)
    for r in table("bray"):
        zero = Counter(x["sample"] for x in select(table("bray_detail"),window=r["window"],bad=0,adequate=1))
        require(set(r["ids"].split(","))=={s for s,n in zero.items() if n==3},r)
    print("Reconciled the modern proxy, 251 conditional bases and all 18 diagnostic sites")


def sensitivity():
    original = select(read(RECON/"orientations.tsv"),chrom=6)
    calls = table("refit_choices")
    for row in original:
        require(dict(panel="prior",**row) in calls,row)
    commands = table("refit_runs")
    require(len(commands)==12 and len(calls)==27,"phasing replicates")
    for mode,n in (("omit47",614),("omit_leads",608)):
        jobs = select(commands,panel=mode)
        require(len(jobs)==6 and all(int(r["subjects"])==n and int(r["markers"])==1565 for r in jobs),mode)
        require({(r["side"],r["seed"],r["map_sha256"]) for r in jobs}==
                {(r["side"],r["seed"],r["map_sha256"]) for r in read(RECON/"phasing.tsv") if r["chrom"]=="6"},mode)
    for mode,expected in (("prior",[1,2,1]),("omit47",[1,2,1]),("omit_leads",[3,2,2])):
        require([int(r["selected"]) for r in select(calls,panel=mode,sites="other")]==expected,mode)
        require(all(r["unique"]=="1" and r["selected"]=="0"
                    for r in select(calls,panel=mode,sites="original")),mode)
        results = select(table("refit_bases"),panel=mode)
        require(Counter(r["site"] for r in results)=={"open":12,"disputed":6},mode)
        for r in results:
            require(one(table("disputed"),bp=r["bp"])["estimated"]==r["prior"]==r["estimate"],r)
        checks = select(table("refit_b0047"),panel=mode)
        require(len(checks)==3 and all(1005<=int(r["called"])<=1007 and r["bad"]=="0" for r in checks),mode)
        c = one(table("refit_controls"),panel=mode,sites="all")
        require(c["shared_pass"]=="0" and c["shared_pairs"]=="150"
                and int(c["simulated_correct"])<.95*int(c["simulated_proposed"]),mode)
    print("Checked copy choices, controls and repeated phasing inputs")


if __name__=="__main__":
    archive()
    historical()
    extension()
    modern()
    sensitivity()
