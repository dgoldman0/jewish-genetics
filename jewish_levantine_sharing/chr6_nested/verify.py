"""Recount observed and simulated results from compact tables without the compute environment."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"
TR = (100289626, 106369045)
ER = (102609098, 106350725)
CORE = (103486590, ER[1])


def need(value, context):
    if not value:
        raise ValueError(context)


def read(p):
    with p.open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    need(rows and all(None not in x and None not in x.values() for x in rows), p)
    return rows


def table(name):
    return read(OUT/(name+".tsv"))


def one(name, **keys):
    found = [r for r in table(name) if all(r[k]==str(v) for k,v in keys.items())]
    need(len(found)==1, (name, keys))
    return found[0]


def counts(r, **expected):
    for k,v in expected.items():
        need(int(r[k])==v, (k,v,r))


def manifests():
    paths = {p for p in OUT.glob("*.tsv") if p.stem!="checksums"} | {HERE/"figures/matches.png"}
    need(paths=={ROOT/r["input"] for r in table("checksums")}, "Output coverage")
    sources = table("sources")
    ledger = table("inputs")
    need(ledger[:len(sources)]==sources, "Compute ledger")
    need({p for p in HERE.glob("*.py")} <= {ROOT/r["input"] for r in ledger}, "Script coverage")
    remote = set()
    for r in ledger + table("checksums"):
        x = r["input"]
        need(len(r["sha256"])==64 and int(r["sha256"],16)>0 and int(r["bytes"])>0, x)
        need(not x.startswith("/") and ".." not in Path(x).parts, x)
        if x.startswith("genetic_kinship/"):
            p = ROOT.parent/"genetic-network-discovery"/x
            if not p.is_file():
                remote.add(x)
                continue
        elif x.startswith(("jewish_levantine_sharing/","historical_network/")):
            p = ROOT/x
        else:
            remote.add(x)
            continue
        need(p.stat().st_size==int(r["bytes"]) and sha256(p.read_bytes()).hexdigest()==r["sha256"], p)
    records = read(HERE.parent/"chr6_boundary/outputs/inputs.tsv")
    need(all(r in records for r in sources if "/" not in r["input"]), "Public input provenance")
    need(table("samples")==read(HERE.parent/"chr6_boundary/outputs/samples.tsv"), "Samples")
    need({r["sample"] for r in table("samples") if r["build"]=="GRCh37" and r["exclude"]=="none"}
         =={"ROQ4","R3359.SG","I13865.AG"}, "Trio")
    print(f"Checked {len(paths)} outputs. {len(remote)} external inputs identified by ledger only.")


def reconstruct():
    seq = table("sequence")
    pos = [int(r["bp"]) for r in seq]
    need(pos==sorted(set(pos)) and len(pos)==5302, "Position order")
    need((pos[0],pos[-1])==(91646159,106805167), "Reconstruction bounds")
    summary = table("reconstruction")
    for level in (990,999):
        states = {}
        for r in seq:
            p = int(r["bp"])
            ref,alt = r["ref"],r["alt"]
            need(int(r["tv"])==(ref+alt not in ("AG","GA","CT","TC")), p)
            choices = [{ref},{ref,alt},{alt}]
            calls = [choices[int(r[w+"_dose"])] if float(r[w+"_gp"])>=level/1000 else set() for w in "TER"]
            a,b,c = calls
            ab,abc = a&b,a&b&c
            ab_base = next(iter(ab)) if len(ab)==1 else "."
            abc_base = next(iter(abc)) if len(abc)==1 else ("!" if ab and c and not abc else ".")
            need((r["TE_"+str(level)],r["TER_"+str(level)])==(ab_base,abc_base), (p,level))
            states[p]=dict(sites=1,TE=int(bool(a and b)),TE_conflict=int(bool(a and b and not ab)),
                           unresolved=int(len(ab)==2),required=int(len(ab)==1),joint=int(all(calls)),
                           tested_R=int(len(ab)==1 and bool(c)),R_conflict=int(abc_base=="!"),
                           opposite_in_T=int(abc_base=="!" and len(a)==2),
                           all_het_resolved_R=int(len(ab)==2 and len(abc)==1))
        for s in summary:
            if float(s["cutoff"])!=level/1000:
                continue
            check = Counter()
            for r,p in zip(seq,pos):
                if int(s["lo"])<=p<=int(s["hi"]):
                    grid = "grid" if int(r["grid"]) else "other"
                    if s["markers"] in ("all",grid) or (s["markers"]=="tv" and int(r["tv"])):
                        check.update(states[p])
            counts(s, **check)
        if level==990:
            need({p for p,v in states.items() if v["R_conflict"]}==
                 {int(r["bp"]) for r in table("conflicts")}, "Conflicts")
            counts(one("reconstruction",region="common",markers="all",cutoff=.99),
                   joint=942,tested_R=852,R_conflict=0,all_het_resolved_R=23)
            rows = [r for p,r in zip(pos,seq) if CORE[0]<=p<=CORE[1] and r["TER_990"]!="."]
            need(len(rows)==748 and sum(r["TE_990"]!="." for r in rows)==725, "Unmerged right")
            bad = [r for r in table("conflicts") if TR[0]<=int(r["bp"])<=TR[1]]
            need(len(bad)==4 and all(r["opposite_in_T"]=="1" and r["at999"]=="0"
                 and r["R_ref"]==r["R_alt"]=="0" for r in bad), "Four conflicts")
    old = read(HERE.parent/"chr6_disagreements/outputs/six.tsv")
    six = table("six")
    need(len(six)==6 and [(r["bp"],r["H"],r["M"]) for r in six]==
         [(r["bp"],r["hist"],r["modern"]) for r in old], "Original six")
    for k in ("T_TE","E_TE","T_TR","E_ER","R_TR","R_ER"):
        need("".join(r[k] for r in six)==("TGCGAG" if k.endswith("TE") else "CTTAGA"), k)
    first = [r for r in seq if TR[0]<=int(r["bp"])<=100411417]
    need(len(first)==42 and all(r["T_dose"]==r["E_dose"] for r in first)
         and sum(r["T_dose"]=="1" for r in first)==16, "Double heterozygotes")
    counts(one("masked",omit="six"), sites=36, TE_different=36)
    print("Recounted both genotype cutoffs, both marker grids, transversions and the six sites.")


def orientation():
    margins = table("margins")
    need(len(margins)==2071, "Margins")
    tags = []
    resolved = []
    for r in margins:
        p = int(r["bp"])
        if min(float(r[k]) for k in ("TE","TR","ER"))<.99:
            tags.append((p,"weak_pair"))
            continue
        different = ""
        for w in "TER":
            a,b = [float(v) for k,v in r.items() if k.startswith(w+"1_")]
            if min(abs(a-.5),abs(b-.5)) < .4-1e-10:
                different = "unclear"
                break
            if (a>.5)!=(b>.5):
                different += w
        tags.append((p,different or "same"))
        if different!="unclear" and ER[0]<=p<=ER[1]:
            resolved.append((p,different,int(r["tv"])))
    runs = table("runs")
    for r in runs:
        t = [tag for p,tag in tags if int(r["lo"])<=p<=int(r["hi"])]
        need(len(t)==int(r["sites"]) and set(t)=={r["disagree"]},r)
    need(sum(int(r["sites"]) for r in runs)==len(tags), "Runs")
    for lo,s in ((ER[0],one("orientation",region="common",threshold=.9)),(CORE[0],one("right_orientation",level=.9))):
        u = [(d,v) for p,d,v in resolved if p>=lo]
        counts(s,resolved=len(u),same=sum(not d for d,v in u),tv=sum(v for d,v in u),
               same_tv=sum(v for d,v in u if not d))
    changed = [(p,d) for p,d,v in resolved if d]
    need(len(resolved)==610 and len(changed)==24 and changed[0][0]==104521604 and
         changed[-1][0]==104602973 and all(d=="ER" for p,d in changed), "Single discordant run")
    events = Counter(r["event"] for r in table("phase_review") if r["region"]=="common")
    need(events=={"phase_error":3,"unresolved":3}, events)
    print("Reproduced the 586 of 610 concordant positions and all orientation runs.")


def endpoints():
    seg = {r["pair"]:r for r in table("segments")}
    for k,r in seg.items():
        need(float(r["max_relabel_difference"])<1e-6, k)
        call = one("reported",pair=k,minimum=3,gap=.75,posterior=.99)
        need(all(r[f]==call[f] for f in ("lo","hi","start_cm","end_cm")), k)
    for side in ("start","end"):
        gap = abs(float(seg["ER"][side+"_cm"])-float(seg["TR"][side+"_cm"]))
        f = ("left" if side=="start" else "right")+"_discrepancy"
        need(abs(gap-float(one("geometry",TE="survey")[f]))<1e-6, f)
    need(len(table("intersections"))==26, "Threshold grid")
    for p in (.95,.99,.999):
        counts(one("intersections",posterior=p,minimum=3,gap=0),TE=2)
    counts(one("intersections",posterior=.99,minimum=3,gap=0),intersections=2,start=CORE[0],end=CORE[1])
    g = table("gap")
    bad = [r for r in g if {r["T_gt"],r["E_gt"]}=={"0|0","1|1"}]
    need(len(g)==52 and len(bad)==9 and all(float(r["TE"])<.99 for r in g), "Gap size")
    need(all(float(r["E_gp"])<.95 and r["R_gt"] in ("0|1","1|0") for r in bad), "Gap uncertainty")
    both = [r for r in bad if all(int(r[k+"_ref_7"])+int(r[k+"_alt_7"])>0 for k in "TE")]
    need(len(both)==2 and all(r["tv"]=="0" and int(r["E_alt_7"])==1 for r in both), "Gap support")
    counts(one("gap_omissions",omit="opposed"),removed=9,spans_both=1)
    counts(one("gap_omissions",omit="other"),removed=43,spans_both=0)
    row = one("confidence",who="TER",cutoff=.99)
    counts(row,kept=59850,sites=26,first_resolved=0,spans_both=1)
    for r in table("filter_map"):
        need(row[r["pair"]+"_start"]==r["lo"] and row[r["pair"]+"_end"]==r["hi"],r)
    print("Checked original and filtered calls, the gap and its direct coverage.")


def readings():
    for prefix in ("read","right"):
        grouped = defaultdict(list)
        def key(r):
            return tuple(r[k] for k in ("region","grid","panel","trim"))
        for r in table(prefix+"_checks"):
            grouped[key(r)].append(r)
        for r in table(prefix+"_summary"):
            rr = grouped[key(r)]
            need(len(rr)==10 and len({(v["marker"],v["omit"]) for v in rr})==10,r)
            med = {v["marker"]:v["median"] for v in rr if v["omit"]=="0"}
            need((r["median_ts"],r["median_tv"])==(med["ts"],med["tv"]),r)
            counts(r,positive=int(all(v!="." and float(v)>0 for v in med.values())),
                   stable=int(all(v["median"]!="." and float(v["median"])>0 for v in rr)),
                   adequate=int(int(r["tv"])>=20 and min(int(r[k+"_tv"]) for k in ("left","right"))>=5))
    need(all(int(r["passes"])==0 for r in table("read_decisions")), "Read decisions")
    counts(one("read_summary",region="common",grid="all",panel="eur",trim=7),covered=957,eligible=280,tv=63)
    print("Checked the original observation comparisons and quarter omissions.")


def rollups():
    low = min(float(r["TE"]) for r in table("gap"))
    delta = float(one("geometry",TE="survey")["left_discrepancy"])
    pair = {}
    for prefix,n in (("",18),("read_",6),("join_",6),("mask_",8)):
        grouped = defaultdict(list)
        def key(r):
            return tuple(r[x] for x in ("model","noise","cutoff") if x in r)
        for r in table(prefix+"trials"):
            grouped[key(r)].append(r)
            if prefix=="join_":
                pair[key(r)+(r["seed"],)] = r["split"]
                counts(r,deep=int(float(r["min_any"])<=low),deep_gap=int(float(r["min_gap"])<=low),
                       joined=int(r["split"]=="1" and r["reported"]=="1"))
            if prefix=="mask_":
                need(pair[key(r)[:2]+(r["seed"],)]==r["originally_split"], r)
            if not prefix:
                good = int(r["adequate"]) and int(r["same"])*20>=19*int(r["resolved"])
                counts(r,pass_rule=int(good and all(2*int(r[h+"_same"])>int(r[h]) for h in ("left","right"))))
        totals = table(prefix+"recovery")
        need(len(grouped)==len(totals)==n,prefix)
        seed = 84001 if prefix=="read_" else 64217
        for row in totals:
            rr = grouped[key(row)]
            need(len(rr)==120 and {int(r["seed"]) for r in rr}==set(range(seed,seed+120)), row)
            counts(row,trials=120)
            if prefix:
                for k in tuple(row)[tuple(row).index("trials")+1:]:
                    counts(row,**{k:sum(int(r[k]) for r in rr)})
            else:
                found = [r for r in rr if int(r["survey"])]
                enclosed = [r for r in found if int(r["contained"])]
                def total(rows,k):
                    return sum(int(r[k]) for r in rows)
                def jumps(rows):
                    return sum(float(r["left_gap"])>=delta-1e-6 for r in rows)
                counts(row,three=total(rr,"complete"),survey=len(found),resolved=total(rr,"adequate"),
                       passes=total(rr,"pass_rule"),survey_pass=total(found,"pass_rule"),
                       survey_resolved=total(found,"adequate"),survey_side_pass=total(found,"side_pass"),
                       left_gap=jumps(found),enclosed=len(enclosed),enclosed_gap=jumps(enclosed))
    print("Recounted 2,160 caller trials, 720 read trials, 720 join trials and 960 filtering trials.")


def timing():
    rows = table("timing")
    need(len(rows)==len({r["seed"] for r in rows})==240 and
         sum(int(r["draws"]) for r in rows)==28000000,"Timing grid")
    for r in rows:
        n = int(r["selected"])
        need(0<n<=min(int(r["found"]),int(r["RT_close"]))<=int(r["draws"]),r)
        for k in ("survey","alternative"):
            need(0<=int(r[k+"_contains_TR"])<=int(r[k+"_all_lengths"])<=
                 min(int(r[k+"_near"]),int(r["joint_lengths"]))<=n, r)
            need(abs(float(r[k+"_rate"])-int(r[k+"_long"])/n)<1e-7,r)
        counts(r,survey_contains_TR=0)
        t,e,s = [float(r[w+"_path"])*int(r["generation"]) for w in "TER"]
        need(abs(t+s-(1348+int(r["R_ce"])-2*int(r["old_ce"])))<1e-5 and
             abs(t+e-(1348+int(r["E_ce"])-2*int(r["TE_ce"])))<1e-5,r)
    print("Checked branch lengths, selection counts and containment in all 240 timing scenarios.")


if __name__=="__main__":
    manifests()
    reconstruct()
    orientation()
    endpoints()
    readings()
    rollups()
    timing()
