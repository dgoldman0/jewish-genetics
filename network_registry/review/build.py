"""Build review-only evidence from public study tables. Never change the source panels."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
NOR = HERE.parent / "norwich_release/outputs"
KIN = ROOT / "medieval_jewish_kinship/outputs"
J = ROOT / "jewish_levantine_sharing"
STUDY = {p.name[:2]:p/"outputs" for p in (ROOT/"historical_network").glob("[0-9][0-9]_*")}
TOOL = ROOT.parent / "genetic-network-discovery"
sys.path.insert(0, str(TOOL))
from genetic_network import review
from genetic_network.model import require

SOURCES = {}
SPLITS = ("check", "audit")
COORD = ("chrom","start_bp","end_bp","start_cm","end_cm")
FIELDS = ("in_n","in_tv","in_diff","in_diff_tv","out_n","out_tv","out_diff","out_diff_tv")


def record(path):
    data = path.read_bytes()
    key = str(path.relative_to(ROOT.parent))
    SOURCES[key] = dict(file=key, bytes=len(data), sha256=sha256(data).hexdigest())
    return data.decode().splitlines()


def table(path):
    return list(csv.DictReader(record(path),delimiter="\t"))


def study(number, name):
    return table(STUDY[number]/(name+".tsv"))


def key(a,b):
    return tuple(sorted((a,b)))


def pair(r):
    return key(r["a"],r["b"])


def pick(r, names):
    return {k:r[k] for k in names.split()}


def span(r):
    return [int(r[k]) for k in COORD[:3]] + [r[k] for k in COORD[3:]]


def write(folder, name, rows):
    rows = list(rows)
    require(rows, name)
    with (folder/(name+".tsv")).open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def panel(name):
    return [json.loads(line) for line in record(NOR/"panels"/(name+".jsonl"))]


def primary(folder, links):
    # Reconstruct the complete admitted set before assigning pair-level credit.
    rows = []
    def add(ref, a, b, r, clean, partitions):
        counts = {p:{k:D(partitions[p][k]) for k in FIELDS} for p in SPLITS}
        tract, first, second = review.tract(dict(segment=ref, span=span(r), **counts), "GRCh37")
        require([first,second] == [partitions[p]["result"] for p in SPLITS], ref)
        x,y = key(a,b)
        rows.append(dict(ref=ref,a=x,b=y,**{k:r[k] for k in COORD},strict=clean,
                         check=first,audit=second,**{p+'_'+k:v for p in SPLITS for k,v in counts[p].items()}))

    direct = {r["person"]:r["direct"] for r in study("06","people")}
    catalog = {r["ref"]:r for r in study("11","catalog")}
    audit = {r["source_row"]:r for r in study("06","audit")}
    for r in study("06","check"):
        ref = "06/"+r["source_row"]
        other = audit.pop(r["source_row"])
        require(pair(r) == pair(other) and span(r) == span(other), ref)
        add(ref,direct[r["a"]],direct[r["b"]],r,catalog[ref]["clean"],dict(check=r,audit=other))
    require(not audit, "unmatched audit")
    status = {r["ref"]:r for r in study("10","segments")}
    counts = {(r["ref"],r["partition"]):r for r in study("10","counts")}
    for r in study("10","tracts"):
        ref = r["ref"]
        selected = (r["coverage"] == r["clean"] == r["raw"] == "1" and
                    D(r["end_cm"]) - D(r["start_cm"]) >= 12)
        st = status.pop(ref)
        if not selected:
            require(st["status"] != "main", ref)
            continue
        parts = {p:counts[ref,p] for p in SPLITS}
        require(all(parts[p]["minimum"] == "12" and parts[p]["result"] == st[p]
                    and D(parts[p]["map_error_cm"]) < D("0.5") for p in SPLITS), ref)
        require((st["status"] == "main") == (st["check"] == st["audit"] == "pass"), ref)
        if st["status"] == "main":
            require(all(D(parts[p]["map_error_cm"]) < D("0.1") for p in SPLITS),ref)
        add("10/"+ref,r["a"],r["b"],r,r["clean"],parts)
    require(not status, "orphaned survey")
    for n,group in (("14","norwich"),("17","sb604")):
        for r in study(n,group+"_reserved_checks_clean"):
            if (r["eligible_pair"],r["hard"],r["regime"]) != ("1","0","ge12"):
                continue
            parts = {p:dict(result=r[p],**{k:r[p+"_"+k] for k in FIELDS}) for p in SPLITS}
            add(n+"/"+r["ref"],r["direct1"],r["direct2"],r,r["clean_strict"],parts)
    passed = [r for r in rows if r["check"] == r["audit"] == "pass"]
    def canonical(ids, coords):
        return ids + tuple(coords[:3]) + tuple(map(D,coords[3:]))
    require(len(rows) == len({r["ref"] for r in rows}), "duplicate reference")
    require({r["ref"]:canonical(pair(r),span(r)) for r in passed} ==
            {r["ref"]:canonical(pair(r),r["span"]) for r in links}, "replay differs from panel")
    require(len(passed)==len(links)==197 and sum(int(r["strict"]) for r in passed)==152,
            "primary or secondary set")
    write(folder,"reserved",rows)
    return rows


def family(folder, rows):
    rels = {pair(r):r for r in table(NOR/"family/relationships.tsv") if r["medieval_starts"]=="2"
            and (r["read_ratio"]!="NA" or r["recurring_screen"]=="1")}
    raw = []
    for r in table(KIN/"stage3b_bam_damage_ibs0_audit.tsv"):
        p = key(r["iid1"],r["iid2"])
        if p not in rels or r["domain"]!="AUT" or r["metric_type"]!="READ_P0" or r["stratum"] not in (
                "ALL_TRIM2","ALL_TRIM2_TV"):
            continue
        require(min(int(r["n_in"]),int(r["n_out"]))>0 and 0<D(r["ratio_in_out"])<1, p)
        require(abs(D(r["val_in"])/D(r["val_out"])-D(r["ratio_in_out"])) < D("0.0001"),p)
        raw.append(dict(a=p[0], b=p[1],**r))
    require(len({pair(r) for r in raw})==5 and len(raw)==12, "autosomal read evidence")
    write(folder,"reads",raw)
    approved = Counter(pair(r) for r in rows if r["check"]==r["audit"]=="pass")
    decisions = []
    for p in sorted(approved.keys() | rels.keys()):
        r = rels.get(p,{})
        if p in approved:
            basis = "reserved"
        elif r["replay"] == "fail":
            require(any(pair(s)==p and "fail" in (s["check"],s["audit"]) for s in rows), p)
            basis = "conflicting"
        elif r["family"].startswith("1.0d") and r["recurring_screen"]=="1":
            basis = "documented"
        else:
            require(p==("ROQ12","ROQ2"),p)
            basis = "reads"
        decisions.append(dict(a=p[0],b=p[1],basis=basis,accepted=approved[p],
                              strict=sum(pair(s)==p and s["strict"]=="1" and
                                         s["check"]==s["audit"]=="pass" for s in rows)))
    require(Counter(d["basis"] for d in decisions)==dict(reserved=94,conflicting=1,documented=2,reads=1),
            "unexpected pair decisions")
    write(folder,"decisions",decisions)
    return decisions


def earlier(folder):
    tests=[]
    for n,phase in (("16","stage2"),("17","stage3")):
        for i,r in enumerate(study(n,phase+"_stability_results"),2):
            if not r["pair_role"].startswith("cross_panel:"):
                continue
            require(r["trigger"]==r["joint"]=="0", "review new hit")
            a,b=key(r["id1"],r["id2"])
            fields="partition pair_role evidence trigger joint original ratio z z_tv all_n tv_n priority_votes priority_window density_votes density_window hmm_coincident_12cm"
            tests.append(dict(study=n,row=i,a=a,b=b,**pick(r,fields)))
    require(len(tests)==876 and len(set(map(pair,tests)))==572,"cross-panel tests")
    write(folder,"cross_panel",tests)
    rejected=[]
    for n,name in (("16","stage3_sb676_i21850_audit"),("16","addendum_post1000_med_raw_audit"),
                   ("16","addendum_nw885_hmm_raw_and_diploid_audit"),("16","addendum_outliers10_hmm_raw_audit"),
                   ("17","stage3_diploid_oh_audit")):
        for i,r in enumerate(study(n,name),2):
            if r["verdict"]=="BLIND_JEWISH_CONTROL":
                continue
            require(r["verdict"].startswith("REJECTED_"),name)
            if "pair" in r:
                a,b = r["pair"].split(" x ")
            elif "id1" in r:
                a,b = r["id1"],r["id2"]
            else:
                a,b = r["root_id"],r["target_id"]
            window = r.get("window",r.get("window_cm"))
            if window is None:
                window = f'chr{r["chrom"]}:{r["start_cm"]}-{r["end_cm"]}'
            rejected.append(dict(a=a,b=b,study=n,table=name,row=i,window_cm=window,outcome=r["verdict"],
                                 all_ratio=r.get("win_all_ratio",r.get("ratio_all_vs_chr_bg")),
                                 tv_ratio=r.get("win_tv_ratio",r.get("ratio_tv_vs_chr_bg"))))
    require(len(rejected)==24 and len(set(map(pair,rejected)))==20,"rejected windows")
    write(folder,"rejected",rejected)


def entries(folder, records):
    registered={(r["seed"],r["origin"]):r for r in records if r["kind"]=="entry"}
    triples=study("15","norwich_direct_diploid_3way")+study("18","sb604_direct_diploid_3way")
    for r in triples:
        t=registered[r["seed"],r["norwich"]]
        require(pair(t)==key(r["mod_a"],r["mod_b"]) and t["span"]==span(r),r["seed"])
    require(len({(r["seed"],r["norwich"]) for r in triples})==352,"Norwich starts")
    write(folder,"entries",triples)
    rows=study("20","norwich_diploid_crosscheck")
    for r in rows:
        require(all(pair(registered[r["seed"],r[k]])==pair(r) for k in ("origin_a","origin_b")),r["seed"])
        require(r["dip4_matched"]=="1",r["seed"])
        r["both_positive"]=int(min(D(r["dip4_llr_1v2"]),D(r["dip4_llr_1vs"]))>0)
    require(len(rows)==66 and sum(r["both_positive"] for r in rows)==63,"quartet comparisons")
    write(folder,"quartets",rows)


def regions(folder):
    rows=[]
    def add(test, ref, a, b, r, interpretation, sites="NA", ratio="NA", tv="NA"):
        require(a!=b and int(r["start_bp"])<int(r["end_bp"]) and D(r["start_cm"])<D(r["end_cm"]),ref)
        rows.append(dict(test=test,ref=ref,a=a,b=b,**{k:r[k] for k in COORD},
                         markers=sites,ratio=ratio,tv_ratio=tv,interpretation=interpretation))

    for i,r in enumerate(study("22","stage1_levant_mj35_segments"),2):
        if r["euchromatic_clean"]=="1":
            add("levant22",i,r["levant_id"],r["mj_id"],r,"short screen only",
                r["n_h5_snps"],r["raw2m_ratio"],r["raw2m_tv_ratio"])
    extended={}
    for i,r in enumerate(study("22","stage1_cluster_mj_extensions"),2):
        if D(r["length_cm"])>=8:
            k=key(r["mj1"],r["mj2"])+tuple(span(r))
            extended.setdefault(k,[]).append((i,r))
    for k,group in sorted(extended.items()):
        r=group[0][1]
        info="cluster extension only"
        if k[:3] in (("I13863.AG.TW","I14736.AG",7),("I14847.AG","I14897.AG.TW",1)):
            info="registered assay failed audit" + (", capture passed both" if k[2]==1 else "")
        if k[:3]==("I13865.AG","ROQ4",6):
            info="joined across a gap, compare chr6_unjoined"
        add("extension22",",".join(str(i) for i,_ in group),*k[:2],r,info,r["n_snps"])
    qc={r["sample_id"]:r for r in study("22","stage1_sample_qc")}
    for i,r in enumerate(study("23","stage3b_si45_mj35_segments"),2):
        if (r["pass_s52_220"]=="1" and r["is_replicate"]=="0" and
                D(qc[r["target_id"]]["aut_gp99_frac"])>=D(".70")):
            add("sidon23",i,r["iid1"],r["iid2"],r,"high coverage, dense short screen only",
                r["n_h5_snps"],r["raw_ratio_all"],r["raw_ratio_tv"])
    grid={r["window"]:r for r in study("24","grid") if r["part"]=="core"}
    for i,r in enumerate(study("24","pair_summary"),2):
        w=grid[r["window"]]
        info=" ".join(k+"="+r[k] for k in ("window","primary_screen","identity_all_regions_trims",
                                          "read_support","direction","failed_primary"))
        add("hesi24",i,r["a"],r["b"],dict(w,start_bp=w["start"],end_bp=w["end"]),info,r["n"])

    trio=J/"chr6_nested/outputs"
    names={"T":"ROQ4","E":"I13865.AG","R":"R3359.SG"}
    for i,r in enumerate(table(trio/"reported.tsv"),2):
        if (r["posterior"],r["minimum"],r["gap"])==("0.99","3","0"):
            a,b=(names[x] for x in r["pair"])
            add("chr6_unjoined",i,a,b,dict(r,chrom=6,start_bp=r["lo"],end_bp=r["hi"]),
                "posterior 0.99, minimum 3 cM, no joining, common copy unresolved")
    require(Counter(r["test"] for r in rows)==dict(levant22=231,extension22=71,sidon23=11,
                                                   hesi24=9,chr6_unjoined=4),"regional selection")
    write(folder,"regional",rows)
    for name in ("geometry","intersections","samples"):
        write(folder,"chr6_"+name,table(trio/(name+".tsv")))
    hap=table(J/"chr6_reconstruction/outputs/haplotype.tsv")
    forced=[r for r in hap if r["status"]=="forced"]
    require(len(forced)==257, "conditional reconstruction")
    write(folder,"chr6_conditional",forced)
    paths=table(J/"outputs/opportunities.tsv")
    require(len(paths)==237 and sum(r["result"]=="passed" and r["already"]=="0" for r in paths)==2,
            "backward test")
    write(folder,"backward",paths)


def identity(folder):
    groups=defaultdict(list)
    counts=table(OUT/"identity_counts.tsv")
    for r in counts:
        groups[r["group"],r["markers"],r["chrom"]].append(r)
    summaries=[]
    for (name,markers,chrom),values in groups.items():
        if chrom!="all":
            continue
        rates=[]
        n=int(values[0]["overlap"])
        require(n >= (10000 if markers=="all" else 1000) and len(values)==3,name)
        for i,r in enumerate(values):
            parts=[groups[name,markers,str(c)][i] for c in range(1,23)]
            require(int(r["overlap"])==n and all(pair(s)==pair(r) for s in parts) and
                    all(sum(D(s[k]) for s in parts)==D(r[k]) for k in ("overlap","differences")),name)
            rates.append(D(r["differences"])/n)
        reduced=sum(D(t[0]["differences"])<min(D(r["differences"]) for r in t[1:])
                    for t in (groups[name,markers,str(c)] for c in range(1,23)))
        summaries.append(dict(group=name,markers=markers,first=values[0]["a"],second=values[0]["b"],
             third=values[1]["b"],joint=n,mismatch=f"{rates[0]:.6f}",first_third=f"{rates[1]:.6f}",
             second_third=f"{rates[2]:.6f}",below_both_70pct=int(rates[0]<D("0.7")*min(rates[1:])),
             chromosomes_lower=reduced))
    require(len(summaries)==10 and all(bool(r["below_both_70pct"])==r["group"].startswith("grave")
                                      for r in summaries), "inspect identity comparisons")
    write(folder,"identity",summaries)


def window_history(folder, rows, decisions):
    """Index earlier tests of missing endpoint pairs, retaining the original window."""
    covered = {pair(r) for r in decisions}
    repeated = {r["ref"] for r in table(OUT/"erfurt.tsv") if r["span"]=="previous"}
    index=[]
    for line,r in enumerate(rows,2):
        if pair(r) in covered:
            continue
        require((r["check"],r["audit"])!=("pass","pass"), r["ref"])
        index.append(dict(line=line, **pick(r,"ref a b chrom start_bp end_bp check audit"),
                          source="erfurt" if r["ref"] in repeated else "reserved"))
    require(len(index)==33 and len({pair(r) for r in index})==32 and
            [r["ref"] for r in index if r["source"]=="erfurt"]==["06/490"],"previous marker tests")
    write(folder,"window_index",index)
    for name,n in (("phase_review_primary",51),("phase_review_sensitivity",479),
                   ("holdout_allele_audit",10),("validation_gates",5)):
        tests=study("21",name)
        require(len(tests)==n, name)
        write(folder,name,tests)


def build(folder):
    folder.mkdir(exist_ok=True,parents=True)
    SOURCES.clear()
    records=panel("panel")
    rows=primary(folder,[r for r in records if r["kind"]=="link"])
    decisions=family(folder,rows)
    window_history(folder,rows,decisions)
    earlier(folder)
    entries(folder,records)
    regions(folder)
    identity(folder)
    for path in (HERE/"DESIGN.md",HERE/"build.py",HERE/"recheck.py",TOOL/"genetic_network/review.py",
                 TOOL/"genetic_network/model.py",STUDY["10"].parent/"measure.py",STUDY["10"].parent/"common.py",
                 KIN/"historical_roster.tsv",KIN/"inputs.tsv",STUDY["10"]/"people.tsv",STUDY["06"]/"partition.tsv",
                 ROOT/"medieval_tsarfat/03_demographic_separation/outputs/map_inputs.tsv",
                 STUDY["11"]/"observations.tsv",STUDY["22"]/"inputs.tsv",NOR/"family/reviews.tsv",
                 NOR/"panels/exploratory.jsonl",J/"outputs/exchange_scope.tsv",J/"outputs/backward_summary.tsv"):
        record(path)
    for name in ("erfurt","reference","identity_samples","replay"):
        record(OUT/(name+".tsv"))
    for n in ("06","10","11","14","15","16","17","18","20","21","23","24"):
        record(STUDY[n]/"inputs.tsv")
    refs=table(OUT/"reference.tsv")
    r=next(r for r in study("06","inputs") if r["key"]=="matrix")
    refs.append(dict(file=Path(r["source"]).name,bytes=r["size_bytes"],sha256=r["sha256"],source=r["accession"]))
    for k,v in sorted(SOURCES.items()):
        refs.append(dict(**v,source="Discovery 0.8.3" if k.startswith("genetic-network-") else "Public study record"))
    write(folder,"inputs",refs)


if __name__=="__main__":
    build(OUT)
