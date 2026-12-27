"""Audit published summaries independently using only the compact tables and the standard library."""
from collections import Counter, defaultdict
import csv
import sys
from hashlib import sha256
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"
A = 100403514
STEP = 250000
PANELS = {"eur":1006,"all":5008}
CLOSE = {"B0047","B0157","B0175","B0418","B0430","B0458","B0462"}
AMBIGUOUS = {"B0418","B0430","B0462"}


def need(value, clue):
    if not value:
        raise ValueError(clue)


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    need(rows and all(None not in r and None not in r.values() for r in rows),path)
    return rows


def get(name):
    return read(OUT/(name+".tsv"))


def where(rows,**filters):
    return [r for r in rows if all(r[k]==str(v) for k,v in filters.items())]


def totals(rows,*fields):
    return tuple(sum(int(r[f]) for r in rows) for f in fields)


def archive():
    manifest = read(HERE/"checksums.tsv")
    tables = {p.name:sha(p) for p in OUT.glob("*.tsv")}
    need(tables=={r["file"]:r["sha256"] for r in manifest},"table hashes")
    inputs = get("inputs")
    pins = {r["input"]:r["sha256"] for r in inputs}
    need(len(pins)==len(inputs),"input identities")
    for r in inputs:
        name = r["input"]
        need(not name.startswith("/") and int(r["bytes"])>0 and len(bytes.fromhex(pins[name]))==32,name)
        if name.startswith(("jewish_levantine_sharing/","jewish_founder_populations/")) and "/work/" not in name:
            need(sha(ROOT/name)==pins[name],name)
        if "/" not in name and (HERE/name).is_file():
            need(sha(HERE/name)==pins[name],name)
    for group in ("read_inputs","base_inputs","phase_sources","runs"):
        for r in get(group):
            need(pins[r["input"]]==r["sha256"],r["input"])
    for p in ("chr6_carriers","chr6_disagreements","chr6_reconstruction","chr6_dating"):
        for r in read(HERE.parent/p/"outputs/inputs.tsv"):
            if r["input"] in pins:
                need(r["sha256"]==pins[r["input"]],r["input"])
    runs = get("runs")
    need(Counter(r["sample"] for r in runs)==Counter({"ROQ4":2,"R3359.SG":1,"I13865.AG":1}),"runs")
    samples = read(HERE.parent/"outputs/samples.tsv")
    for s in get("samples"):
        need(s in samples and s["build"]=="GRCh37","sample")
        need(set(s["public_series_or_run"].split(","))=={r["source"] for r in where(runs,sample=s["sample"])},"run IDs")
    print("Checked",len(tables),"tables,",len(inputs),"input records and four public run identities")


def modern():
    rows = get("bray")
    need(len({r["sample"] for r in rows})==len(rows)==467,"Bray")
    full = [r for r in rows if int(r["right"])>=.95*1009 and int(r["bad"])==0]
    need({r["sample"] for r in full}==CLOSE and full==where(rows,compatible=1),"long fits")
    need({r["sample"] for r in full if r["six_dosages"]=="111111"}==AMBIGUOUS,"double fits")
    recurrence = get("recurrence")
    for panel,n,best in (("1000G",2504,73),("HGDP",929,78),("1000G_EUR",503,73),("Bray",467,0)):
        r, = where(recurrence,panel=panel,unit="person",length_bp=5965531,version="any")
        need(totals([r],"sites","total","eligible","compatible","best")==
             (1009,n,n,7 if panel=="Bray" else 0,best),r)
    for version,expected in (("M",7),("H",3),("both",3)):
        r, = where(recurrence,panel="Bray",unit="person",length_bp=5965531,version=version)
        need(int(r["compatible"])==expected,r)
    for r in get("repeated"):
        key = dict(panel=r["panel"],unit=r["unit"])
        b = where(get("brackets"),**key)
        bounds = where(b,last_left_opposition=A,first_compatible=100427881)
        count, = totals(bounds,"observations")
        short, = where(recurrence,**key,version="any",length_bp=STEP)
        need(totals(b,"observations")==totals([short],"compatible")==totals([r],"short_fits"),r)
        need(count==(6 if r["unit"]=="person" else int(r["panel"]=="1000G")),r)
        need(totals([r],"same_bracket","H","still_half_mb")== (count,count,0),r)
        need(all(t["version"]=="H" and A+STEP<int(t["first_right_opposition"])<=A+2*STEP for t in bounds),r)
    endpoints = where(get("brackets"),unit="person",last_left_opposition=A,
                      first_compatible=100427881,first_right_opposition=100743755)
    need(totals([r for r in endpoints if r["panel"]!="1000G_EUR"],"observations")== (12,),"right endpoints")
    ledger = get("refit_runs")
    need(len(ledger)==21 and len(get("refit"))==42,"Beagle runs")
    for s in CLOSE:
        need({r["seed"] for r in where(ledger,sample=s)}=={"13091","14533","30919"},s)
    backgrounds = {tuple(r["excluded_from_background"].split(",")) for r in ledger}
    excluded, = backgrounds
    need(len(set(excluded))==14 and CLOSE.issubset(excluded) and all(r["background"]=="453" for r in ledger),"refits")
    for name,flag in (("phase","best"),("refit","closer")):
        pairs = defaultdict(list)
        for r in get(name):
            if r["sample"] in CLOSE:
                pairs[(r["sample"],r.get("panel"),r.get("side"),r["seed"])].append(r)
        for key,pair in pairs.items():
            need({r["copy"] for r in pair}=={"0","1"} and len(pair)==2,key)
            n = min(int(r["bad"]) for r in pair)
            for r in pair:
                need((r[flag]=="1")== (int(r["bad"])==n),r)
                if r[flag]=="1":
                    need(r["sequence"]=="TGCGAG" and r["version"]=="M",r)
                if key[0]=="B0430":
                    need((r["sequence"],int(r["bad"]),int(r["sites"])) in
                         {("TGCGAG",0,1004),("CTTAGA",392,1004)},r)
    print("Checked modern recurrence, marker bounds and copy selection in archived and reduced panels")


def historical():
    summary,hits,review = get("historical_summary"),get("hits"),get("historical_review")
    need(len(summary)==4 and len(hits)==24,"search totals")
    for r in summary:
        matches = where(hits,locus_id=r["locus_id"],ref=r["ref"])
        need(len(matches)==len({m["target_id"] for m in matches})==int(r["candidate_both_pass"]),r)
        need(int(r["candidate_continuous"])==0 and 9109<=int(r["eligible"])<=9220,r)
    counts = Counter(r["target_id"] for r in hits)
    need({k for k,v in counts.items() if v==4}=={"I13833.AG.TW","I13865.AG","I29559.TW","M5.TW"},"four screens")
    need(counts["R3359.SG"]==2 and all(r["continuity_flag"]=="partial_or_single_carrier" for r in hits),"continuity")
    need(len(review)==5 and {r["sample"] for r in get("quality")}=={r["sample"] for r in review},"review")
    for r in review:
        need(counts[r["sample"]]==int(r["two_half"]) and "." in r["screened_bases"],r)
        q, = where(get("quality"),sample=r["sample"])
        need(q["source"]=="AADR" and q["published_date"]==r["date"] and q["published_assay"]==r["assay"],q)
    for name,n in (("six",6),("tags",54)):
        grid = where(get("historical_grid"),group=name)
        need(len(grid)==n and totals(grid,"usable")== (3,),name)
    print("Checked four historical searches, partial observations and published metadata")


def counts(row,library,t):
    libs = ["wgs","capture"] if library=="combined" else [library]
    return tuple(sum(int(row[f"{x}_{t}_{a}"]) for x in libs) for a in ("ref","alt"))


def diagnostic(rows):
    for r in get("overlap"):
        need(totals([r],"grid","capture_exceeds_wgs")== (221470,0),r)
        need(r["capture"]==r["both"] and int(r["counts_identical"])>.94*int(r["both"]),r)
        for s in rows:
            x = counts(s,"wgs",r["trim"])
            y = counts(s,"capture",r["trim"])
            need(min(a-b for a,b in zip(x,y))>=0,s)
    prior = HERE.parent/"chr6_disagreements/outputs"
    markers = {r["bp"]:r for name in ("six","tags") for r in read(prior/(name+".tsv"))}
    need(len(markers)==60 and {r["bp"] for r in rows if r["selected"]=="1"}==set(markers)&{r["bp"] for r in rows},"mask")
    need(totals(get("recount"),"changed","selected_changed")== (0,0),"recount")
    detail = get("version_sites")
    need(len(detail)==600 and len(get("versions"))==40,"marker detail")
    fixed = {r["bp"]:r for r in rows}
    for r in detail:
        old = markers[r["bp"]]
        need((r["H"],r["M"],r["tv"])==(old["hist"],old["modern"],old["tv"]),r)
        if r["bp"] in fixed:
            item = fixed[r["bp"]]
            x = counts(item,r["library"],r["trim"])
            need(totals([r],"H_calls","M_calls")== (x if item["ref"]==r["H"] else x[::-1]),r)
        if r["library"]=="combined":
            parts = [s for s in detail if s["bp"]==r["bp"] and s["trim"]==r["trim"] and s["library"] in ("wgs","capture")]
            need(totals(parts,"H_calls","M_calls")==totals([r],"H_calls","M_calls"),r)
    for r in get("versions"):
        group = where(detail,library=r["library"],trim=r["trim"],group=r["group"])
        if r["markers"]=="tv":
            group = where(group,tv=1)
        hx = [(int(s["H_calls"]),int(s["M_calls"])) for s in group]
        need(totals([r],"sites","covered","H_calls","M_calls","mixed")==
             (len(group),sum(h+m>0 for h,m in hx),*totals(group,"H_calls","M_calls"),sum(h*m>0 for h,m in hx)),r)
    s = where(get("versions"),library="syria",trim=7,markers="all")
    need(totals(s,"covered","H_calls","M_calls")== (22,26,0),"Syrian read counts")
    for r in get("identity"):
        n,bad = totals([r],"unanimous","discordant")
        need(r["status"]==("sparse" if n<20 else "check" if 100*bad>n else "pass"),r)
    print("Checked selected markers and read counts at both trims")


def approx(s,x):
    need((s=="." if x is None else abs(float(s)-x)<2e-6),(s,x))


def window_check(rows):
    # Recalculate agreement as the fraction carrying the modern allele at each site.
    expected,actual,depth = {},{},{}
    for r in rows:
        p = int(r["bp"])
        idx = int(r["B0047"]==r["alt"])
        need(r["B0047"] in (r["alt"],r["ref"]),r)
        for group,n in PANELS.items():
            alt = int(r[group+"_alt"])
            expected[group,p] = 100*(alt if idx else n-alt)/n
        for t in ("7","2"):
            for library in ("wgs","capture","combined","syria","erfurt"):
                x = counts(r,library,t)
                depth[library,t,p] = (sum(x),x[1-idx])
                if sum(x):
                    actual[library,t,p] = 100*x[idx]/sum(x)
    def gain(group,lib,t,mask):
        return mean(actual[lib,t,p]-expected[group,p] for p in mask) if mask else None
    for r in get("windows"):
        lib,t = r["library"],r["trim"]
        allowed = [int(s["bp"]) for s in rows if int(r["lo"])<=int(s["bp"])<=int(r["hi"]) and
                   (r["selection"]=="inclusive" or s["selected"]=="0") and (r["markers"]=="all" or s["tv"]=="1")]
        mask = [p for p in allowed if (lib,t,p) in actual]
        need(totals([r],"available","covered","calls","mismatch_calls")==
             (len(allowed),len(mask),*(sum(depth[lib,t,p][i] for p in mask) for i in (0,1))),r)
        approx(r["observed_pct"],100-mean(actual[lib,t,p] for p in mask) if mask else None)
        for group in PANELS:
            approx(r[group+"_gain"],gain(group,lib,t,mask))
            approx(r[group+"_pct"],100-mean(expected[group,p] for p in mask) if mask else None)
    masks = {int(r["bp"]):r for r in rows if A-4*STEP<int(r["bp"])<=A+4*STEP}
    results = {}
    def key(r):
        return tuple(r[k] for k in ("panel","trim","markers","analysis","same_sites"))
    for r in get("contrasts"):
        group,t,labels,mode,same = key(r)
        lib = r["library"]
        use = set()
        for p,s in masks.items():
            if (lib,t,p) not in actual or (labels=="tv" and s["tv"]=="0"):
                continue
            if same=="1" and not all((a,t,p) in actual for a in ("syria","wgs")):
                continue
            if mode!="inclusive" and s["selected"]=="1":
                continue
            if mode=="outside_original_grid" and s["original"]=="1":
                continue
            if mode=="omit_prefix" and 100289626<=p<=A:
                continue
            if mode=="drop"+str((p-1-A)//STEP):
                continue
            use.add(p)
        values,ok = [],True
        for side in ("left","right"):
            mask = [p for p in use if (p<=A)==(side=="left")]
            tv = sum(int(masks[p]["tv"]) for p in mask)
            need(totals([r],side+"_n",side+"_tv")== (len(mask),tv),r)
            g = gain(group,lib,t,mask)
            approx(r[side+"_gain"],g)
            values.append(g)
            ok &= len(mask)>=20 and tv>=5
        change = values[1]-values[0] if None not in values else None
        approx(r["change"],change)
        need(int(r["adequate"])==int(ok),r)
        results[key(r),lib]=(change,ok)
    for r in get("difference"):
        a,ok1 = results[key(r),"syria"]
        b,ok2 = results[key(r),r["tarrega_library"]]
        approx(r["syria"],a)
        approx(r["tarrega"],b)
        approx(r["difference"],a-b)
        need(int(r["adequate"])==int(ok1 and ok2) and 0<=int(r["at_least"])<=int(r["controls"])==PANELS[r["panel"]],r)
    diffs = get("difference")
    for row in where(diffs,tarrega_library="wgs"):
        pooled, = [r for r in diffs if r["tarrega_library"]=="combined" and key(row)==key(r)]
        if key(row)==("eur","7","all","clean","0"):
            need(abs(float(row["difference"])-float(pooled["difference"]))<.01,"pooling sensitivity")
            need(round(float(row["difference"]),1)==17.0 and row["at_least"]=="77",row)
            need(pooled["at_least"]=="78",pooled)
    print("Recomputed",len(get("windows")),"windows,",len(results),"contrasts and",len(diffs),"differences")


def check_ranks(rows, path):
    """Optionally repeat reference ranks by direct mismatch counting on the compute host."""
    import numpy as np
    with np.load(path) as d:
        bp = np.array([int(r["bp"]) for r in rows])
        idx = np.searchsorted(d["bp"],bp)
        need(np.array_equal(bp,d["bp"][idx]),"reference coordinates")
        panel = d["kg"][:,idx]
        eur = d["kg_eur"]
        fixed = d["proxy"][idx]
    def observed(lib,t):
        x = np.array([counts(r,lib,t) for r in rows])
        return x[:,1]/np.where(x.sum(1)>0,x.sum(1),np.nan)
    contrasts = get("contrasts")
    checked = 0
    for r in where(get("difference"),analysis="clean",tarrega_library="wgs"):
        z = panel[eur] if r["panel"]=="eur" else panel
        expected = z.mean(0)
        candidates = np.vstack((z,fixed))
        mask = (bp>A-4*STEP)&(bp<=A+4*STEP)&np.array([s["selected"]=="0" for s in rows])
        if r["markers"]=="tv":
            mask &= np.array([s["tv"]=="1" for s in rows])
        s,t = observed("syria",r["trim"]),observed("wgs",r["trim"])
        if r["same_sites"]=="1":
            mask &= np.isfinite(s+t)
        def change(p):
            def excess(allowed):
                i = allowed&mask&np.isfinite(p)
                x = candidates[:,i]
                return 100*(np.abs(x-expected[i]).mean(1)-np.abs(x-p[i]).mean(1))
            return excess(bp>A)-excess(bp<=A)
        first,second = change(s),change(t)
        filters = {k:r[k] for k in ("panel","trim","markers","analysis","same_sites")}
        for lib,values in (("syria",first),("wgs",second),("difference",first-second)):
            if lib=="difference":
                item,field = r,"difference"
            else:
                item, = where(contrasts,library=lib,**filters)
                field = "change"
            approx(item[field],values[-1])
            need((values[:-1]>=values[-1]-1e-8).sum()==int(item["at_least"]),item)
            checked += 1
    need(checked==48,"reference check count")
    print("Recomputed",checked,"effects and reference comparisons from the phased controls")


if __name__=="__main__":
    archive()
    modern()
    historical()
    rows = get("measured")
    proxy = {r["bp"]:r["modern_B0047"] for r in read(HERE.parent/"chr6_carriers/outputs/modern_proxy.tsv")
             if r["status"]=="fixed"}
    need({r["bp"]:r["B0047"] for r in rows if 100289626<=int(r["bp"])<=106369045}==proxy,"B0047")
    diagnostic(rows)
    window_check(rows)
    if len(sys.argv)>1:
        check_ranks(rows,Path(sys.argv[1]))
