"""Reconcile the immutable public surveys, assays, dates and coverage."""
import ast
from collections import Counter
from decimal import Decimal as D
from itertools import combinations, product
from subprocess import check_output
from common import HERE, OUT, WORK, MATRIX, SOURCE, digest, key, masked, read, require, save

ROOT = HERE.parents[1]
PUBLIC = "AADR v66.p1 doi:10.7910/DVN/FFIDCW, PRJEB107193, PRJEB53475, PRJEB106907, PRJEB55223"
PRIMARY = "medieval_jewish_kinship/"
REPLAY = "modern_placement/06_replay/outputs/"


def prepare(out=OUT, work=WORK):
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    manifest = []

    def take(name, path, accession=PUBLIC):
        data = check_output(["git", "-C", str(ROOT), "show", SOURCE+":"+path])
        dest = work/name
        dest.write_bytes(data)
        manifest.append(dict(file=path, revision=SOURCE, accession=accession, size_bytes=len(data),
                             sha256=digest(dest)))
        return read(dest) if name.endswith(".tsv") else data.decode()

    old = take("original.tsv", REPLAY+"inputs.tsv")
    cache, = [r for r in old if r["key"] == "matrix"]
    require(cache["sha256"] == MATRIX, "input archive")
    manifest.append(dict(file=cache["source"], revision="public_cache", accession=cache["accession"],
                         size_bytes=cache["size_bytes"], sha256=MATRIX))
    roster = take("roster.tsv", PRIMARY+"outputs/historical_roster.tsv")
    quality = {r['id']:r for r in take("quality.tsv", "modern_placement/04_backward/outputs/quality.tsv")}
    earlier = take("people.tsv", REPLAY+"people.tsv")
    for name in ("check","audit","partition"):
        take(name+".tsv", REPLAY+name+".tsv")
    take("map.tsv", "medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv")
    take("forecast.tsv", "modern_placement/06_replay/forecast_evaluation/outputs/segments.tsv")
    take("counts.tsv", "modern_placement/06_replay/forecast_evaluation/outputs/counts.tsv")
    take("focal.tsv", PRIMARY+"outputs/stage4d_focal_windows_audit.tsv")
    text = take("density.py", PRIMARY+"stage4b_density_audit_and_fig7.py")
    cent, = [ast.literal_eval(n.value) for n in ast.parse(text).body
             if isinstance(n,ast.Assign) and getattr(n.targets[0],"id",None)=="CENTROMERES_GRCH37"]
    require(set(cent)==set(range(1,23)), "centromere map")
    for k in ("roster","quality","map"):
        require(digest(work/(k+".tsv")) == next(r['sha256'] for r in old if r['key']==k), k)
    base = {r["person"]:r for r in earlier}
    med = {s for s,r in base.items() if r["panel"]!="older"}
    cohort = {}
    tables = {}
    registry = {}
    for g in ("4b","4d"):
        folder = PRIMARY+"outputs/stage"+g+"_"
        inputs = take(g+"_inputs.tsv", folder+"inputs.tsv")
        studies = ", ".join(sorted({r["study"] for r in inputs}))+", "+PUBLIC
        for name in ("imputation_qc","tracts_verified","cross_era_pairs","within_era_pairs"):
            tables[g,name] = take(g+"_"+name+".tsv", folder+name+".tsv", studies)
        cohort[g] = {r["genetic_id"] for r in inputs}
        for x in tables[g,"imputation_qc"]:
            who = x["genetic_id"]
            meta, = [v for v in inputs if v["genetic_id"]==who]
            require(meta["assay"]==x["assay"] and meta["build_chr1_len"]=="249250621" and
                    (D(x["gp99_frac"])>=D(".65"))==(x["pass_cov_gate"]=="True"), who)
            require(who not in registry and D(quality[who]["mean_ce"])==D(x["date_ce"]), who)
            registry[who] = (g, who, x["gp99_frac"], x["assay"], meta["study"], x["ct_5p_pos1_pct"],
                             x["raw_conc_tv"], x.get("lead_group",x.get("cohort")))
    require(len(med)==31 and len(cohort["4b"])==17 and len(cohort["4d"])==7 and
            cohort["4b"]==set(base)-med and len(registry)==24,"survey membership")
    for who in med:
        x = base[who]
        registry[who] = ("06",x["direct"],x["gp99"],x["other_assay"],x["source"],"see_release",
                         "see_release",x["panel"])
        require((D(x["gp99"])>=D(".65"))==(x["panel"]=="medieval"),who)
    people=[]
    for who,(g,call,gp,assay,accession,damage,tv,role) in sorted(registry.items()):
        q=quality[call]
        row=roster[int(q["idx"])]
        require(q["exclude"]=="none" and q["release"].lower()=="pass" and q["build"]=="GRCh37"
                and q["id"]==row["genetic_id"] and q["assay"]==row["data_type"]
                and q["mean_ce"]==row["date_ce"] and q["full_date"]==row["full_date"]
                and D(".45")<=D(q["gc"])<D(".55"), who)
        if who in base:
            require(base[who]["direct"]==call and base[who]["idx"]==q["idx"] and
                    q["assay"]==base[who]["direct_assay"],who)
        else:
            require(assay=="CAP" and q["assay"] in {"Twist1.4M","1240k","1240k,Twist1.4M"}, who)
        people.append(dict(person=who,direct=call,group=g,role=role,imputed_assay=assay,gp99=gp,
                           eligible=int(D(gp)>=D(".65")),input=accession,damage_5p=damage,raw_tv_concordance=tv,
                           **{k:q[k] for k in ("idx","build","site","mean_ce","full_date","assay","damage",
                                               "mt","x","hapcon","gc","review","warning","release","source")}))
    who={r["person"]:r for r in people}
    require(len({p["direct"] for p in people})==55,"distinct direct assays")
    save(out/"people.tsv",people)
    save(out/"inputs.tsv",manifest)
    surveys, tracts = [], []
    for g in ("4b","4d"):
        invent = tables[g,"cross_era_pairs"]+tables[g,"within_era_pairs"]
        expected = {key(a,b) for a,b in product(cohort[g],med|{"I14852.AG"})}
        expected.update(key(a,b) for a,b in combinations(cohort[g],2))
        if g=="4d":
            expected.update(key(a,b) for a,b in product(cohort[g],cohort["4b"]))
        require(len(invent)==len(expected) and {key(p["iid1"],p["iid2"]) for p in invent}==expected,
                "missing survey "+g)
        records = tables[g,"tracts_verified"]
        counted, single = Counter(),Counter()
        for i,r in enumerate(records,2):
            a,b = r["iid1"],r["iid2"]
            if r["pair_type"]=="S4B_OVERLAP":
                require(g=="4d" and key(a,b) in {key(t["iid1"],t["iid2"]) for t in tables["4b","cross_era_pairs"]},
                        "repeated comparison")
                continue
            ab=key(a,b)
            require(ab in expected,ab)
            # 4d n_tr6 counts every output row including four shorter two-copy records.
            if g=="4d" or D(r["length_cm"])>=6:
                counted[ab]+=1
            if r["segment_type"]=="IBD2":
                require(D(r["length_cm"])<6,"two-copy row")
                continue
            require(r["segment_type"]=="IBD1" and a!="I14852.AG", "segment type")
            single[ab]+=1
            if b=="I14852.AG":
                continue
            c,x,y=[int(r[k]) for k in ("ch","StartBP","EndBP")]
            start,end = D(r["StartM"])*100,D(r["EndM"])*100
            length=end-start
            require(length>=6 and abs(length-D(r["length_cm"]))<D(".00051") and 0<x<y,"span")
            cs,ce=cent[c]
            blocked=masked(c,x,y) or (x<=ce+2000000 and y>=cs-2000000)
            density=D(r["length"])/length
            clean=not blocked and density>=220
            if g=="4d":
                require(clean==(r["clean_220"]=="True") and blocked==(r["spans_centro_mhc"]=="True"),
                        "published mask")
            raw=r["raw_verified"]=="True"
            if raw:
                require(int(r["gp99_n_in"])>=100 and D(r["gp99_ibs0_in"])<=D(".01") and
                        int(r["raw_n_in_all"])>=30 and D(r["raw_rat_all"])<=D(".88") and
                        D(r["raw_z_all"])>=D("1.5"), "source verification")
            tracts.append(dict(ref=f"{g}/{i}",stage=g,kind=r["pair_type"],left=a,right=b,
                         a=who[a]["direct"], b=who[b]["direct"],chrom=c,start_bp=x,end_bp=y,
                         start_cm=start,end_cm=end,length_cm=r["length_cm"],markers=r["length"],
                         density=round(density,3),masked=int(blocked),clean=int(clean),raw=int(raw),
                         raw_tv_n=r["raw_n_in_tv"],raw_tv_ratio=r["raw_rat_tv"] or "NA",
                         coverage=who[a]["eligible"]*who[b]["eligible"]))
        for p in invent:
            a,b=p["iid1"],p["iid2"]
            ab=key(a,b)
            require(int(p["n_tr6"])==counted[ab],("count",g,ab,counted[ab],p["n_tr6"]))
            require((p["is_dup_i14852"]=="True")==("I14852.AG" in ab),"technical alias")
            if "I14852.AG" in ab:
                continue
            surveys.append(dict(stage=g,left=a,right=b,a=who[a]["direct"],b=who[b]["direct"],
                   coverage=who[a]["eligible"]*who[b]["eligible"],single=single[ab]))
    require(len(surveys)==len({key(p["a"],p["b"]) for p in surveys})==1020,"survey totals")
    save(out/"surveys.tsv",surveys)
    save(out/"tracts.tsv",tracts)
    print("Public surveys",len(surveys),"one-copy segments",len(tracts),
          "quality-eligible comparisons",sum(p["coverage"] for p in surveys))


if __name__=="__main__":
    prepare()
