"""Offline audit of public inputs, fits, power, individual correlations and control maxima."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import math

from panel import (ANCIENT, AJ, BASE, CHECK, DONORS, EAST, FIT, HERE, JEWS, MED,
                   OUT, PROXIES, TEST, read, np)


def rows(name):
    return read(OUT/(name+".tsv"))


def match(x,y):
    a,b = float(x),float(y)
    assert math.isclose(a,b,rel_tol=2e-7,abs_tol=1e-10),(a,b)


def provenance():
    old = HERE.parent/"02_eastern_ashkenaz"
    sources = {"inputs.tsv":HERE.parents[1]/"medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/inputs.tsv",
               "roster.tsv":old/"outputs/roster.tsv","burials.tsv":HERE.parent/"01_sepharad_diaspora/outputs/burials.tsv",
               "prepare.py":old/"prepare.py","tables.py":old/"tables.py"}
    manifest = {r["source"]:r["sha256"] for r in rows("inputs")}
    assert len(manifest)==18
    for name,path in sources.items():
        assert manifest[name]==sha256(path.read_bytes()).hexdigest()
    known = {r["sha256"] for r in read(sources["inputs.tsv"])}
    assert len(known.intersection(manifest.values()))==9
    data = rows("aadr")
    ids = {r["id"]:r for r in data}
    assert len(data)==len(ids)==572
    assert len({r["person"] for r in data})==len(data)-3
    for r in read(sources["roster.tsv"]):
        m = ids[r["genetic_id"]]
        assert m["sites"]==r["sites"] and m["date"]==r["dated"]
    for r in data:
        k = r["group"]
        assert int(r["sites"])>=int(r["transversions"])>0
        if r["date"]!="present":
            assert r["assessment"]==("Questionable" if k=="Norwich_QC" else "Pass")
            assert r["date"] and r["source"] and r["assay"]
        if k in ANCIENT:
            orig,assay=ANCIENT[k]
            assert r["original"] in orig.split() and r["assay"]==assay and r["family"]==".."
    assert {r["id"] for r in data if r["group"]=="Norwich"}=={"SB605.SG","SB676.SG"}
    assert ids["PCA0426.SG"]["date"].startswith("1028-1184")
    assert {r["locality"] for r in data if r["group"]=="Russian"}=={"Vologda Administrative Region"}
    assert all(float(r["frequency_r"])>.95 and int(r["aligned"])==155282 for r in rows("alignment"))
    a = Counter(r["group"] for r in data+rows("tarrega")+rows("modern"))
    assert [a[k] for k in MED]==[11,12,2,4,3]
    assert [a[k] for k in DONORS]==[30,8,6,8,4,12,3,20]
    assert sum(a[k] for k in JEWS)==108 and a[AJ[0]]==a[AJ[1]]==9
    for r in read(sources["burials.tsv"]):
        x, = [t for t in rows("tarrega") if t["id"]==r["person"]]
        assert x["year_ce"]==r["year_ce"] and x["sites"]==r["sites"]
        assert float(x["ct_first_pct"])==float(r["first_base_ct_pct"])>5
    print("Input identities, release checksums, assay labels, dates and panel sizes agree.")


def rebuild():
    # Recalculate the constrained projection directly from sums. Do not call the fitter.
    for mode in ("all","tv"):
        fields = [pop+"_"+key for pop in ("Erfurt_EU","Poland") for key in FIT+CHECK+TEST]
        totals = {}
        for r in rows("poland_blocks"):
            if mode=="all" or r["kind"]=="tv":
                totals.setdefault(r["block"],np.zeros(len(fields)+1))
                totals[r["block"]]+=np.array([float(r[k]) for k in ["sites"]+fields])
        data = np.array(list(totals.values()))
        n = data[:,0]
        for variant in ("main","fixed31"):
            estimates = []
            whole = data.sum(axis=0)
            for subset in [whole,*(whole-data)]:
                a,b = np.split(subset[1:]/subset[0],2)
                w = .31 if variant=="fixed31" else np.clip((a[:5]@b[:5])/(b[:5]@b[:5]),0,1)
                estimates.append([w,*(a[5:]-w*b[5:])])
            v = np.array(estimates)
            pseudo = v[0]+(v[0]-v[1:])*(n.sum()/n[:,None]-1)
            err = np.sqrt(np.mean((pseudo-v[0])**2/(n.sum()/n[:,None]-1),axis=0))
            q, = [r for r in rows("europe") if r["model"]=="Poland" and r["mode"]==mode and r["variant"]==variant]
            assert int(q["sites"])==n.sum() and int(q["blocks"])==len(n)
            match(q["weight2"],v[0,0])
            match(q["se2"],err[0])
            for j,k in enumerate(CHECK+TEST,1):
                match(q[k],v[0,j])
                match(q[k+"_se"],err[j])
                match(q[k+"_z"],v[0,j]/err[j])
    archived = read(HERE.parent/"02_eastern_ashkenaz/outputs/affinities.tsv")
    for r in rows("benchmark"):
        if r["mask"]=="previous":
            q, = [s for s in archived if s["variant"]=="primary" and s["mode"]==r["mode"]
                  and s["test"]=="residual" and s["weight"]=="0.31" and s["reference"]==r["test"].split("_")[1]]
            assert q["sites"]==r["sites"]
            match(r["estimate"],q["f4"])
            match(r["se"],q["se"])
    print("Previous four contrasts replicated on both grids. Polish weights and errors rebuilt from blocks.")


def comparisons():
    for name,count in [("europe",150),("communities",312),("neighbours",32),("exploratory_dates",6)]:
        rr=rows(name)
        assert len(rr)==count
        for r in rr:
            weights = [float(r[k]) for k in ("weight1","weight2","weight3") if r[k]!="NA"]
            match(sum(weights),1)
            assert min(weights)>=-1.e-10
            for k in CHECK+TEST:
                match(r[k+"_z"],float(r[k])/float(r[k+"_se"]))
            match(r["max_validation_z"],max(abs(float(r[k+"_z"])) for k in CHECK))
    paired = rows("paired_errors")
    assert len(paired)==56
    assert {(r["left"],r["right"]) for r in paired}==set(combinations(DONORS,2))
    for r in paired+rows("exploratory_donor_changes"):
        l,rhs = ("left_f4","right_f4") if "case" in r else ("left_rms","right_rms")
        match(float(r[l])-float(r[rhs]),r["difference"])
        match(float(r["difference"])/float(r["se"]),r["z"])
    for k in DONORS:
        assert any(float(r["z"])*(1 if r["right"]==k else -1)<(3 if r["mode"]=="all" else 2)
                   for r in paired if k in (r["left"],r["right"]))
    assert [r["donor"] for r in rows("europe_gates") if r["west_fit"]=="False"]==["Ukraine"]
    assert not any(r["specific"]=="True" for r in rows("europe_gates"))
    for r in rows("community_gates"):
        sample = [t for t in rows("communities") if t["target"]==r["target"] and t["variant"]=="main"
                  and t["panel"]==r["panel"] and (t["target"]!="Norwich" or t["mode"]=="tv")]
        assert len(sample)==(2 if r["target"]=="Norwich" else 4)
        assert {x["model"] for x in sample}==set(BASE)
        assert str(all(int(x["sites"])>=20000 and float(x["max_validation_z"])<3 for x in sample))==r["west_fit"]
        assert str(all(float(x[t+"_z"])>=(3 if x["mode"]=="all" else 2)
                       for t in TEST[2:] for x in sample))==r["specific"]
        if r["target"] in MED+JEWS:
            assert r["specific"]=="False"
    print("Eight European comparisons, paired errors, external backgrounds and neighbour contrasts checked.")


def geography():
    changed = rows("exploratory_geography")
    assert len(changed)==140
    for name in DONORS[1:]:
        for mode in ("all","tv"):
            sub = [x for x in changed if x["paired_with"]==name and x["mode"]==mode]
            assert len(sub)==10 and len(set(x["sites"] for x in sub))==1
            for proxy in PROXIES:
                a,b = [x for x in sub if x["proxy"]==proxy]
                assert (a["model"],b["model"])==("Poland",name)
                match(float(a["signed"])-float(b["signed"]),b["change"])
                if name=="Russian":
                    assert float(b["max_validation_z"])<3 and float(a["max_validation_z"])<3
                    assert float(a["gain"])>float(a["cutoff"]) and float(b["gain"])<float(b["cutoff"])
                    if proxy=="Jinan":
                        for r in (a,b):
                            match(r["signed"],r["fitted"])
                        assert float(b["change"])/float(b["change_se"])>3
    dates = rows("exploratory_dates")
    assert all(float(r["max_validation_z"])>3 for r in dates if r["model"]=="Ivanovo_before_1300")
    for k in PROXIES:
        a,b = [set(r["people"].split(",")) for r in rows("proxy_split") if r["proxy"]==k]
        assert not a&b and a|b=={r["id"] for r in rows("aadr") if r["group"]==k}
    for mode in ("all","tv"):
        def vector(r):
            return np.array([float(r[k]) for k in EAST])
        cov = np.stack([vector(r) for r in rows("noise") if r["mode"]==mode])
        assert np.linalg.eigvalsh(cov).min()>0
        data = {r["label"]:vector(r) for r in rows("profiles") if r["mode"]==mode}
        y = data["observed"]
        inv = np.linalg.inv(cov)
        for r in rows("geography"):
            if r["mode"]!=mode:
                continue
            template = data[r["proxy"]+"_training"]
            w = np.clip((y@inv@template)/(template@inv@template),0,float(r["maximum"]))
            delta = y-w*template
            match(w,r["fitted"])
            match(y@inv@y-delta@inv@delta,r["gain"])
        tests = [r for r in rows("recovery") if r["mode"]==mode]
        assert len(tests)==16
        for r in tests:
            n = int(r["draws"])
            missed = int(r["missed"])
            assert n==10000 and n==sum(int(r[k]) for k in PROXIES)+missed
            match(1-missed/n,r["detected"])
            match((missed if r["source"]=="none" else int(r[r["source"]]))/n,r["correct"])
            assert float(r["validation_fpr"])<=.06
            if r["source"]=="none":
                assert float(r["detected"])<=.06
            elif mode=="tv":
                assert float(r["correct"])<.8
    print("Geographic fit scores, proxy separation, nulls and simulation counts agree.")


def persons():
    assert len(rows("individuals"))==92
    for t in rows("inheritance"):
        ids = sorted({r["person"] for r in rows("individuals") if (t["scope"]=="both" or r["group"]==t["scope"])}
                     - set(t["omitted"].split("_")))
        assert len(ids)==int(t["n"])
        x = {(r["person"],r["chromosomes"]):r for r in rows("individuals") if r["mode"]==t["mode"]}
        values = []
        for a,b in (("odd","even"),("even","odd")):
            u = [float(x[i,a]["european_axis"]) for i in ids]
            v = [float(x[i,b][t["test"]]) for i in ids]
            values.append(np.corrcoef(u,v)[0,1])
            match(t[a+"_predicts_"+b],values[-1])
        match(t["mean_r"],np.mean(values))
        assert t["passes"]==str(min(values)>0 and float(t["p_two_sided"])<.05)
    for prefix in ("","broader_"):
        for panel,size,n in [("full",32,80),("array",108,118)]:
            mx = [float(r["maximum"]) for r in rows(prefix+"maxima") if r["panel"]==panel]
            sample = [r for r in rows(prefix+"windows") if r["panel"]==panel]
            assert len(sample)==size and len(mx)==n
            for r in sample:
                k = ("D","O") if prefix else ("K","P")
                peak = min(float(r[c+"_"+m]) for c in k for m in ("all","tv"))
                match(peak,r["peak"])
                assert int(r["peak_n"])>=200 and int(r["peak_tv"])>=40
                match((1+sum(a>=peak for a in mx))/(1+n),r["p_panel"])
                match(min(1.,size*float(r["p_genome"])),r["p_bonferroni"])
                assert float(r["p_bonferroni"])>.05
                assert int(r["recovered"])<=int(r["insertions"])==4*int(r["eligible"])
    assert {r["id"] for r in rows("peak_checks")}=={r["id"] for r in rows("windows") if r["passes"]=="True"}
    print("All split-chromosome correlations and both searches of 140 people checked.")


if __name__=="__main__":
    provenance()
    rebuild()
    comparisons()
    geography()
    persons()
    print("PASS")
