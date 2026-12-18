"""Audit the compact study offline. The optional direct check also reads public arrays."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import fsum, isclose, sqrt
from pathlib import Path
from statistics import mean, median
import numpy as np

from records import (AG, ALT, ARCHIVE, CORE, ERF, FILES, HERE, IBD, OUT, ROH,
                     ROOT, TS, WEST, read, samples)
from decisions import decisions


def rows(name):
    return read(OUT/(name+".tsv"))


def close(a, b, tol=1e-10):
    assert isclose(float(a), float(b), abs_tol=tol, rel_tol=1e-10), (a,b)


def inputs():
    manifest = {r["source"]: r for r in rows("inputs")}
    assert len(manifest) == len(rows("inputs")) == 27
    for path, acc in FILES.items():
        r = manifest[str(path.relative_to(ROOT))]
        assert r["accession"] == acc and path.stat().st_size == int(r["bytes"])
        assert sha256(path.read_bytes()).hexdigest() == r["sha256"], path
    for r in rows("map_inputs"):
        assert r == manifest[r["source"]]
    for path, key, links in [
        (ARCHIVE/"outputs/inputs.tsv", "input_id", {"Erfurt Data S2": "waldman_2022_data_s2",
                                                   "Tàrrega supplement": "pallares_2026_s1_zip"}),
        (ERF/"outputs/inputs.tsv", "source", {"1240K annotation": "1240K_anno",
                                             "Earlier 115 public rows": "115 public rows in roster order, uint8/3 missing"}),
        (TS/"inputs.tsv", "input_id", {k:k for k in manifest if k.startswith(("PRJEB", "AADR_"))})]:
        upstream = {r[key]:r["sha256"] for r in read(path)}
        for local, original in links.items():
            assert manifest[local]["sha256"] == upstream[original]
    people = {r["id"]:r for r in rows("roster")}
    calls = {r["id"]:r for r in rows("calls")}
    assert set(people) == set(WEST+CORE+(ALT,AG)) and len(calls)==22
    assert len({r["person"] for r in people.values()}) == 17
    assert [k for k,r in people.items() if r["warning"].startswith("mtcontam")] == [ALT]
    for k,r in people.items():
        assert calls[k]["sites"] == r["sites"] and float(r["source_damage"])>0
        if k in CORE:
            assert r["source_pass"] == "Pass" and r["earlier_row_sha256"] == calls[k]["sha256"]
        if k in WEST:
            assert (r["grave"],r["date"],r["source_pass"]) == ("164","July 1348 CE","YES")
    for r in read(ROOT/"medieval_jewish_diaspora/03_eastern_affinity/outputs/tarrega.tsv"):
        if r["person"] in WEST:
            for field in ("sites","transversions"):
                assert calls[r["id"].replace("_capture","_cap")][field] == r[field]
    maps = rows("map")
    assert [int(r["chrom"]) for r in maps] == list(range(1,23))
    assert sum(int(r["sites"]) for r in maps) == 1145078
    assert sum(int(r["matched_endpoints"]) for r in maps) == 1330
    assert max(float(r["max_error_cm"]) for r in maps) < .001
    return manifest


def frequency():
    table = {(r["sample"],r["mode"]):r for r in rows("frequencies")}
    assert len(table) == 64
    for (name,mode),r in table.items():
        close(float(r["fst"])/float(r["se"]),r["z"])
        if name.startswith("matched_"):
            assert int(r["sites"]) == {"all":594382,"tv":109039}[mode]
    for mode,count in (("all",652970),("tv",119857)):
        data = [r for r in rows("blocks") if r["mode"]==mode]
        row = table["primary",mode]
        assert len({(r["chrom"],r["block"]) for r in data}) == len(data) == int(row["blocks"])
        a,b,n = (np.array([float(r[f]) for r in data]) for f in ("numerator","denominator","sites"))
        assert n.sum() == int(row["sites"]) == count
        point = a.sum()/b.sum()
        close(point,row["fst"])
        close(point,table["AADR_map",mode]["fst"])
        deleted = (a.sum()-a)/(b.sum()-b)
        w = n/n.sum()
        influence = (point-deleted)*(1-w)/w
        close(sqrt(np.mean((influence-w@influence)**2*w/(1-w))),row["se"])
    splits = rows("within_splits")
    assert len(splits)==462 and {tuple(r["first_six"].split(",")) for r in splits} == {
        (CORE[0],)+s for s in combinations(CORE[1:],5)}
    vals = np.array([float(r["fst"]) for r in splits])
    assert (vals > float(table["primary","tv"]["fst"])).sum() == 50
    close(np.quantile(vals,.95),.00508102,1e-8)
    assert 1.65 < float(table["primary","tv"]["z"]) < 1.67


def segments():
    coverage = {r["genetic_id"]:int(r["n_snps_1240k"]) for r in read(ROH/"haproh_summary.tsv")}
    groups = {name:(w,e) for name,w,e in samples()}
    groups["coverage"] = tuple(tuple(k for k in side if coverage[k]>=300000) for side in (WEST,CORE))
    assert len(groups)==26
    assert groups == {r["sample"]:(tuple(r["west"].split(",")),tuple(r["core"].split(",")))
                      for r in rows("selections")}
    for w,e in groups.values():
        ids = {k.split(".")[0] for k in w+e}
        assert len(ids)==len(w+e) and not {"ROQ7","I14852"} <= ids
    roh = defaultdict(list)
    for r in read(ROH/"haproh_segments.tsv"):
        roh[r["genetic_id"]].append(float(r["length_cm"]))
    assert len(rows("runs")) == 156
    for r in rows("runs"):
        side = groups[r["sample"]][int(r["group"]=="E")]
        lengths = [[v for v in roh[k] if int(r["min_cm"])<=v<int(r["below_cm"])] for k in side]
        assert len(side)==int(r["people"]) and sum(map(len,lengths))==int(r["segments"])
        close(mean(map(sum,lengths)),r["mean_cm"])
        close(median(map(sum,lengths)),r["median_cm"])
    pairs = {frozenset((r["iid1"],r["iid2"])):r for r in read(IBD/"ancibd_pair_summary.tsv")}
    assert len(pairs)==496
    calls = {k:[] for k in pairs}
    for r in read(IBD/"ancibd_segments.tsv"):
        assert r["ibd_type"]=="IBD1"
        calls[frozenset((r["iid1"],r["iid2"]))].append((int(r["ch"]),float(r["length_cm"])))
    for pair,r in pairs.items():
        for t in (8,12,16,20):
            values = [x for _,x in calls[pair] if x>=t]
            assert len(values)==int(r[f"n_ibd1_ge{t}"])
            close(sum(values),r[f"sum_ibd1_ge{t}"],.00501)
    table = {}
    for r in rows("sharing"):
        w,e = groups[r["sample"]]
        choices = {"WE": product(w,e), "WW": combinations(w,2), "EE": combinations(e,2)}
        selected = [calls[frozenset(p)] for p in choices[r["group"]]]
        assert len(selected)==int(r["pairs"])
        omit = int(r["omit_chr"])
        for t in (8,12,16,20):
            values = [x for segments in selected for c,x in segments if c!=omit and x>=t]
            close(fsum(values)/len(selected),r[f"cm{t}"])
            assert len(values)==int(r[f"n{t}"])
        if r["group"]=="WE":
            table[r["sample"],omit]=r
    assert len(rows("sharing"))==144 and len(table)==48
    assert int(table["primary",0]["n8"])==70 and int(table["neither_kin",0]["n8"])==33
    longest, = ((pair,c,v) for pair,values in calls.items() if pair.intersection(WEST) and pair.intersection(CORE)
                for c,v in values if v>=20)
    assert longest == ({"ROQ7","I13870.AG"},3,25.2758)
    old, = (r for r in read(IBD.parent.parent/"05_norwich_network_dates_diaspora/outputs/ibd_divergence_timing.tsv")
            if r["stratum_A"]=="Tarrega_West" and r["stratum_B"]=="Erfurt_ME_core")
    assert table["trio",0]["n8"] == old["n_segs_ge8"] == "59"
    close(old["t_coal_gen_before_older"],17.6)
    return groups, table


def mismatch(groups):
    pp = rows("mismatches")
    cc = rows("mismatch_chromosomes")
    assert len(pp)==720 and len(cc)==176
    for group,inside,tv in product(("EE","WE"),"01","01"):
        def total(data):
            return [fsum(float(r[k]) for r in data if (r["group"],r["inside"],r["transversion"])==(group,inside,tv))
                    for k in ("sites","mismatches","expected")]
        for a,b in zip(total(pp),total(cc)):
            close(a,b)
    assert len(rows("mismatch_checks"))==184
    for r in rows("mismatch_checks"):
        w,e = groups[r["sample"]]
        omit = int(r["omit_chr"])
        if omit:
            data = [p for p in cc if int(p["chrom"])!=omit]
        else:
            data = [p for p in pp if p["partner"] in e and p["focal"] in w+e]
        diff = 0
        for inside,label in enumerate(("outside","inside")):
            part = [p for p in data if p["group"]==r["group"] and int(p["inside"])==inside
                    and (r["mode"]=="all" or p["transversion"]=="1")]
            n,b,c = (fsum(float(p[k]) for p in part) for k in ("sites","mismatches","expected"))
            assert n==int(r[label+"_sites"])>0
            for field,value in (("observed",b),("other",c),("contrast",b-c)):
                close(value/n,r[label+"_"+field])
            diff += (2*inside-1)*(b-c)/n
        close(diff,r["difference"])
        assert diff<0


def direct(manifest, previous, tarrega, grid):
    """Independently calculate Hudson's numerator from within- and between-group diversity."""
    assert sha256(tarrega.read_bytes()).hexdigest()==manifest["PRJEB107193_tarrega_11_called_npz"]["sha256"]
    with np.load(previous) as f:
        g=f["g"]
        assert sha256(g.tobytes()).hexdigest()==manifest["Earlier 115 public rows"]["sha256"]
        east=g[[i for i,r in enumerate(read(ERF/"outputs/roster.tsv")) if r["genetic_id"] in CORE]]
        del g
    with np.load(tarrega) as f:
        west=f["merged_geno"][[f["individuals"].tolist().index(k) for k in WEST]]
    with np.load(grid) as f:
        ch,bp,tv,cm=(f[k] for k in ("chrom","bp37","is_tv","cm"))
    for a,r in zip((ch,bp,tv,cm),rows("map_inputs"),strict=True):
        assert sha256(a.tobytes()).hexdigest()==r["sha256"]
    keys=ch.astype(np.int64)*10**9+bp
    match=Counter()
    for r in read(IBD/"ancibd_segments.tsv"):
        c=int(r["ch"])
        for k in ("start","end"):
            pos=c*10**9+int(r[k+"_bp"])
            j=np.searchsorted(keys,pos)
            v=float(r[k+"_cm"])
            if j<len(keys) and keys[j]==pos:
                assert abs(float(cm[j])-v)<.001
                match["exact"]+=1
            elif 0<j<len(ch) and ch[j-1]==ch[j]==c:
                assert float(cm[j-1])-.001 <= v <= float(cm[j])+.001
                match["bracketed"]+=1
            else:
                edge=j if k=="start" else j-1
                assert ch[edge]==c and abs(float(cm[edge])-v)<.004
                match["terminal"]+=1
    assert match=={"exact":1330,"bracketed":862,"terminal":18}
    assert len(west)==4 and len(east)==12
    a,b,c,d=((group==allele).sum(0) for group in (west,east) for allele in (0,2))
    valid=(a+b>=2)&(c+d>=2)
    for row in rows("frequencies"):
        if row["sample"]!="primary":
            continue
        mask=valid if row["mode"]=="all" else valid&tv
        assert mask.sum()==int(row["sites"])
        i,j,k,l=(v[mask] for v in (a,b,c,d))
        across=(i*l+j*k)/((i+j)*(k+l))
        within=i*j/((i+j)*(i+j-1))+k*l/((k+l)*(k+l-1))
        close(1-within.sum()/across.sum(),row["fst"])
    print("Recomputed both primary estimates from observed alleles and checked all 2,210 segment endpoints.")


def predictions(spans, size, contact, gap, extra, recovery):
    """Sum by chromosome and recurse from older generations towards the present."""
    x = np.array([.08,.12,.16,.20])
    k = (2*np.arange(1,501)+gap+extra)[:,None]
    tails = sum((1+k*(length-x))*np.exp(-k*x) for length in spans)
    blocks = 4*(tails-np.column_stack([tails[:,1:],np.zeros(len(k))]))
    pool = np.zeros((501,4))
    for i in reversed(range(500)):
        pool[i] = pool[i+1]+(blocks[i]-pool[i+1])/(2*size)
    joined = pool[:51].copy()
    prob = contact
    earlier = np.zeros(4)
    for split in range(3,51):
        mass = prob/1902
        prob -= mass
        earlier += mass*blocks[split-1]
        joined[split] = (1-contact+prob)*pool[split]+earlier
    if recovery=="partial":
        joined *= [.5,.8,1,1]
    return joined


def timing(table):
    ages = [5,15,25]
    spans = [(float(r["end_cm"])-float(r["start_cm"]))/100 for r in rows("map")]
    main = table["primary",0]
    n = int(main["n8"])
    grid = list(product((2000,500,8000),(0,.05,.2),(0,3),(0,10),("full","partial")))
    spectra = [predictions(spans,*params) for params in grid]
    np.testing.assert_allclose(spectra[0][5:],spectra[2][:-5],rtol=1e-11,atol=0)

    def fit(r, sample, spectrum):
        start = (int(r["min_cm"])-8)//4
        counts = -np.diff([int(sample["n"+str(k)]) for k in (8,12,16,20)]+[0])[start:]
        assert counts.sum()==int(r["segments"])
        v = spectrum[:,start:]
        totals = v.sum(1)
        valid = counts>0
        loss = 2*(counts[valid]*np.log((counts[valid]/counts.sum())*totals[:,None]/v[:,valid])).sum(1)
        best = loss.argmin()
        close(loss[best],r["deviance"])
        close(totals[best]*int(sample["pairs"]),r["predicted_n"])
        assert best==int(r["best_G"])
        support = np.flatnonzero(loss-loss.min()<=3.84)
        assert [support[0],support[-1]]==[int(r[k]) for k in ("earliest_G","latest_G")]
        listed = []
        for interval in r["support"].split(","):
            bounds = interval.split("-")
            listed.extend(range(int(bounds[0]),int(bounds[-1])+1))
        assert listed==support.tolist()
        if "closest_class" in r:
            assert int(r["closest_class"]) == ages[loss[ages].argmin()]
        return loss-loss.min()

    profiles = {(int(r["scenario"]),int(r["G"])):r for r in rows("profiles")}
    assert len(profiles)==72*51 and len(rows("history_fits"))==144
    for r in rows("history_fits"):
        i = int(r["scenario"])
        assert grid[i]==(int(r["ancestral_N"]),float(r["contact"]),int(r["gap"]),
                         int(r["extra_breaks"]),r["recovery"])
        losses = fit(r,main,spectra[i])
        if r["min_cm"]=="8":
            for j,loss in enumerate(losses):
                profile = profiles[i,j]
                close(profile["loss"],loss,1e-8)
                for k,x in zip((8,12,16,20),spectra[i][j]):
                    close(profile["pred_"+str(k)],int(main["pairs"])*x,1e-9)
    reduced = {0:spectra[0]}
    for c in range(1,23):
        reduced[c] = predictions(spans[:c-1]+spans[c:],*grid[0])
    assert len(rows("sensitivity"))==96
    for r in rows("sensitivity"):
        c = int(r["omit_chr"])
        fit(r,table[r["sample"],c],reduced[c])

    rng = np.random.default_rng(314159)
    ref = spectra[0][ages]
    classifier = np.log(ref/ref.sum(axis=1,keepdims=True))
    success = Counter()
    for r,(i,age) in zip(rows("recovery"),product(range(72),ages),strict=True):
        assert (int(r["scenario"]),int(r["true_G"]),int(r["trials"])) == (i,age,2000)
        p = spectra[i][age]
        sim = rng.multinomial(n,p/p.sum(),size=2000)
        calls = np.argmax(sim@classifier.T,axis=1)
        counts = np.bincount(calls,minlength=3)
        assert counts.tolist()==[int(r[f"called_{x}"]) for x in ages]
        close(counts[ages.index(age)]/2000,r["correct"])
        success[i]+=float(r["correct"])>=.8
    assert sum(v==3 for v in success.values())==10


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--direct",action="store_true")
    parser.add_argument("--previous",type=Path,default=ERF/"work/public.npz")
    parser.add_argument("--tarrega",type=Path)
    parser.add_argument("--grid",type=Path)
    args = parser.parse_args()
    manifest = inputs()
    frequency()
    if args.direct:
        if not args.tarrega or not args.grid:
            parser.error("--direct requires --tarrega and --grid")
        direct(manifest,args.previous,args.tarrega,args.grid)
    groups,table = segments()
    mismatch(groups)
    timing(table)
    assert [{k:str(v) for k,v in r.items()} for r in decisions()]==rows("decisions")
    assert {r["measure"]:r["passed"] for r in rows("decisions") if r["test"]=="conclusion"}=={
        "consistent_segment_excess":"True","frequency_difference":"False","age_class":"False"}
    for ext in ("png","pdf"):
        assert (HERE/"figures"/("sharing."+ext)).stat().st_size>5000
    print("Verified 496 pairs, 26 selections, 462 splits, 72 histories, 432,000 classifications and all decisions.")
