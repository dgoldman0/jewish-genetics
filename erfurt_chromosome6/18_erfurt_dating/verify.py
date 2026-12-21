"""Audit the compact tables without loading individual genomes or phasing software."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import sqrt, exp, expm1

from ledger import HERE, OUT, WORK, PLAN, archive, check, read, sha

BUNDLE = "2b99335c4f32ab102b3c58895e4e22f78be352c8b755287e48706da4dac86f10"
DIAG = "fc602abd21773d6fb988ad19df48d466360fca0ff4fe0024b357aa71f19b4e1f"
RUNS = list(product(("wide", "prior", "separate"), ("17101","17102","17103")))
DATES = {"4": ("300","700","1050","1225","1500","1750"), "5": ("300","700","1050","1225")}


def groups(rows, *keys):
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in keys)].append(r)
    return out


def table(name):
    return read(OUT / (name+".tsv"))


def audit_sources(sources):
    check(sha(HERE / "DESIGN.md")==PLAN and sha(HERE / "DIAGNOSTICS.md")==DIAG, "plans")
    hashes = "".join(f"{sha(p)}  outputs/{p.name}\n" for p in sorted(OUT.glob("*.tsv")))
    check(sha256(hashes.encode()).hexdigest()==BUNDLE, "compact results")
    inputs = table("inputs")
    check(len({r["key"] for r in inputs})==len(inputs)==59, "input identifiers")
    if sources:
        check(inputs==archive(), "source ledger")
        check(any(r["iid1"]=="I14741.AG.TW" and r["iid2"]=="I14851.AG" and r["ch"]=="6"
                  and r["start_cm"]=="32.0731" and r["end_cm"]=="45.8145" and r["length_cm"]=="13.7414"
                  for r in read(WORK / "segments.tsv")), "historical pair")
    a, = table("alignment")
    check(a["n_people"]=="467" and a["phased_input"]=="4243" and a["prior_sites"]=="2408"
          and a["shared"]=="101" and a["mismatches"]=="0", "grid overlap")
    dates = {r["master"]: r["date"].split()[0] for r in table("burials")
             if r["build"]=="GRCh37" and r["release"]=="Pass" and r["exclude"]=="none"}
    check(dates==dict(I14853="1288-1389",I14850="1297-1395",I14741="1285-1389",I14851="1301-1397"), "burials")
    phases = table("phasing")
    check(len(phases)==3 and len({r["calls"] for r in phases})==3 and all(
        r["people"]=="467" and r["markers"]=="4243" and r["dosage_errors"]=="0" for r in phases), "phase")
    seeds = groups(table("selection"),"seed")
    check(len(seeds)==3, "selection")
    for halves in seeds.values():
        check(len(halves)==2 and sum(int(r["opposing"]) for r in halves)<=1 and
              all(float(r["score"])>=6 and r["score"]==r["archived"] for r in halves), "score")


def observations():
    rows = table("endpoints")
    check(len(rows)==393, "endpoint count")
    index = {(r["panel"],r["seed"],r["a"],r["b"],r["test"]):r for r in rows}
    check(len(index)==len(rows), "duplicate comparisons")
    for mode, n, lo, hi in (("first",1137,32.772442,41.028288),("third",1137,32.770704,41.055214),
                            ("tv",192,32.770704,41.522045)):
        r = index["genotype","0","all_four","joint",mode]
        check(int(r["n"])==n and r["core_conflicts"]=="0" and float(r["left_outside"])==lo
              and float(r["right_outside"])==hi, "opposing homozygotes")
    for r in rows:
        if r["panel"]=="genotype" or (r["panel"]=="imputed" and r["b"]=="paternal"):
            check(r["core_conflicts"]=="0", "genotype compatibility")
    choices = groups(table("choices"), "panel", "seed")
    loc = {(r["panel"],r["seed"],r["markers"]):r for r in table("localization")}
    check(set(choices)==set(RUNS) and len(loc)==54, "phase comparisons")
    for panel, seed in RUNS:
        alternative = panel=="wide" or (panel=="separate" and seed=="17101")
        full = loc[panel,seed,"all"]
        check(full["left"]=="649" and full["right"]=="488" and full["informative"]=="281"
              and int(full["alternative_left"])==132*alternative and full["alternative_right"]=="0"
              and full["brackets_cm"]==("35.820893-37.488323" if alternative else "-"), "orientation")
        choice = choices[panel,seed]
        check(len(choice)==4 and all(int(r["selected"])<int(r["other"]) and
              int(r["selected"])==13*(alternative and r["person"]=="B0210") for r in choice), "fixed copy")
        for marker, n, nr, diff in (("all",1137,488,None),("tv",192,88,None),("extra",795,342,91),
                                   ("extra_tv",142,65,14),("paternal",224,109,19),("paternal_tv",39,22,3)):
            r = loc[panel,seed,marker]
            check(int(r["left"])+int(r["right"])==n and int(r["right"])==nr and
                  r["diff_right"]==r["versus_ref_right"]==r["versus_pat_right"]=="0", marker)
            if diff is not None:
                check(int(r["diff_left"])==diff*alternative, marker)
            if marker.startswith("paternal"):
                check(int(r["versus_pat_left"])==diff*alternative and
                      int(r["versus_mat_right"])==(8 if marker=="paternal" else 5), "parental alternatives")
            if not marker.startswith("extra"):
                key = "paternal" if marker.startswith("paternal") else "joint"
                mode = "tv" if marker.endswith("tv") else "first"
                col = "versus_pat_left" if key=="paternal" else "diff_left"
                datum = index[panel,seed,"all_four",key,mode]
                check(datum["core_conflicts"]==r[col] and int(datum["n"])==n, "cross-table counts")
        check((full["diff_left"]=="0")== (panel!="wide" and seed=="17102"), "exact matches")


def trees():
    key = ("panel","seed","test","tips")
    by_tree, counts = [groups(table(k), *key) for k in ("trees","topology")]
    check(by_tree.keys()==counts.keys() and len(counts)==54, "tree groups")
    for group, rows in by_tree.items():
        panel, seed, mode, n = group
        record, = counts[group]
        if panel=="wide" or seed!="17102":
            check(len(rows)==1 and rows[0]["tree"]=="core_conflict" and record["min_slack"]=="NA", group)
            continue
        check(len({r["tree"] for r in rows})==len(rows)==(15 if n=="4" else 105), group)
        for r in rows:
            check(float(r["slack"])==max(float(r["left_slack"]),float(r["right_slack"])), "sides")
        minimum = min(float(r["slack"]) for r in rows)
        check(minimum==float(record["min_slack"]), "margin")
        if n=="5" and mode=="first":
            check(minimum==.637618, "five lineages")
        for a in (0,25,50):
            fit = [r for r in rows if float(r["slack"])<=a/100]
            splits = {r["split"] for r in fit}
            expected = 15 if n=="4" else 105 if mode=="third" and a==50 else 0
            check(len(fit)==int(record[f"trees_{a}"])==expected and
                  len(splits)==int(record[f"splits_{a}"])==(3 if expected else 0), group)


def analytical():
    checks = table("model_checks")
    check(len(checks)==20 and len({r["seed"] for r in checks})==10, "analytical cases")
    for r in checks:
        tips, sides, m = int(r["tips"]), int(r["sides"]), int(r["draws"])
        age = (2000-int(r["year"]))/28
        ancient = 0 if tips==4 else (2000-1338.5)/28
        rate = .08+sides/100
        factor = .08*expm1(-rate*age)/(rate*expm1(-.08*age))
        p = exp(-sides*(2*age-ancient)/100)*factor**(tips-2)
        z = (int(r["observed"])-p*m)/sqrt(p*(1-p)*m)
        check(m==4096 and abs(z)<2 and abs(z-float(r["standard_errors"]))<.00000051 and
              abs(p-float(r["probability"]))<5.1e-10, "branch survival check")


def recovery():
    settings = ("primary","uniform","core_only","errors","short","long")
    draws = table("draws")
    check(len({r["seed"] for r in draws})==len(draws)==120, "random seeds")
    for sample in ("train","test"):
        for s,n in product(settings, DATES):
            rows = [r for r in draws if (r["sample"],r["scenario"],r["tips"])==(sample,s,n)]
            check(tuple(r["year"] for r in rows)==DATES[n] and all(
                int(r["proposed"])>=int(r["retained"])==1000 for r in rows), "balanced dates")
    keys = ("scenario","tips","features","task")
    by_class = groups(table("confusion"), *keys)
    stats = groups(table("accuracy"), *keys)
    check(by_class.keys()==stats.keys() and len(stats)==144, "inventory")
    for key, entries in by_class.items():
        row, = stats[key]
        s, n, feature, task = key
        dates = DATES[n]
        labels = dates if task=="date" else ("AB|CD","AC|BD","AD|BC") if task=="split" else (
            ("pre1300","post1400") if n=="4" else ("300_700","1050_1225"))
        hits, totals = [], []
        for label in labels:
            cells = [r for r in entries if r["true_class"]==label]
            check(tuple(r["predicted"] for r in cells)==labels, "class order")
            total = int(cells[0]["n"])
            check(total>=200 and all(int(r["n"])==total and
                  abs(float(r["credit"])/total-float(r["fraction"]))<1e-8 for r in cells), "fractions")
            check(abs(sum(float(r["credit"]) for r in cells)-total)<.00001, "row totals")
            diag, = [r for r in cells if r["predicted"]==label]
            hits.append(float(diag["credit"])/total)
            totals.append(total)
        check(sum(totals)==len(dates)*1000, "test support")
        mean = sum(hits)/len(hits)
        se = sqrt(sum(p*(1-p)/t for p,t in zip(hits,totals)))/len(hits)
        for name, value in (("accuracy",mean),("least",min(hits)),("chance",1/len(hits)),("mc_se",se)):
            check(abs(float(row[name])-value)<.00000051, (key,name))
        check((mean<.80 or min(hits)<.70) and row["qualifies"]=="0", "gate")
    for n, vals in (("4",(.337764,.777375,.644984)), ("5",(.393542,.707750,.544158))):
        for task, expected in zip(("date","coarse","split"),vals):
            check(float(stats["primary",n,"phased",task][0]["accuracy"])==expected, "primary recovery")


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", action="store_true", help="rebuild public Git references")
    audit_sources(parser.parse_args().sources)
    observations()
    trees()
    analytical()
    recovery()
    print("Verified 59 inputs, 9 phase comparisons, 393 endpoint rows, 54 tree summaries, "
          "20 analytical checks, 120,000 simulations in the ledger and 144 recovery tests. No date or split qualifies.")
