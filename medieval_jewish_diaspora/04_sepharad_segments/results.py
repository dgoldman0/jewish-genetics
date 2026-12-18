"""Evaluate continuity, observed alleles and destination specificity separately."""
from collections import defaultdict
from itertools import product
from math import fsum
from statistics import mean, median
from scipy.stats import fisher_exact
from common import ALL, CONTROLS, NAMES, OTHER, PRIOR, SETS, TARGET, read, rows, write

PEOPLE=rows("people")
TOWN=rows("replay")
ERFURT=rows("erfurt")
CORE=tuple(r["id"] for r in read(PRIOR/"roster.tsv") if r["group"]=="core")
SUBSETS={**SETS,"Town_omit2":ALL[1:],"Town_omit13":tuple(k for k in ALL if k!="ROQ13"),"Erfurt":CORE}
PANELS=TARGET+("Mediterranean",)+CONTROLS+OTHER+("European_Seph9","France_Jew","Romanian_Jew",
                                                "Caucasus_CA_Syria_Jew","Europe_Seph_unresolved")


def members(panel):
    if panel=="Mediterranean":
        return {r["index"] for r in PEOPLE if r["panel"] in TARGET}
    if panel=="European_Seph9":
        return {r["index"] for r in PEOPLE if r["group"]=="Balkan_Sephardic"}
    return {r["index"] for r in PEOPLE if r["panel"]==panel or r["fine"]==panel}


def sharing():
    data={}
    for name,panel,limit in product(SUBSETS,PANELS,(8,12)):
        group=members(panel)
        ancient=SUBSETS[name]
        hits=ERFURT if name=="Erfurt" else TOWN
        z=[r for r in hits if r["person"] in ancient and r["index"] in group and float(r["cm"])>=limit]
        pairs=len(group)*len(ancient)
        assert pairs>0
        cm=round(fsum(float(r["cm"]) for r in z),3)
        data[name,panel,limit]=dict(sample=name,panel=panel,min_cm=limit,people=len(group),
            recipients=len({r["index"] for r in z}),burials=len({r["person"] for r in z}),
            chromosomes=len({r["chrom"] for r in z}),pairs=pairs,segments=len(z),cm=cm,cm_per_pair=cm/pairs)
    write("sharing",data.values())
    return data


def continuity(data):
    sims=defaultdict(list)
    for r in rows("mosaics"):
        sims[r["panel"],int(r["block_cm"])].append(r)
    result={}
    for name,panel,limit,width in product(SETS,TARGET,(8,12),(1,2)):
        row=data[name,panel,limit]
        null=sims[panel,width]
        assert len(null)==399
        values=sorted(float(r[f"{name}_cm{limit}"]) for r in null)
        counts=[int(r[f"{name}_n{limit}"]) for r in null]
        ge=sum(x>=row["cm"] for x in values)
        result[name,panel,limit,width]=dict(sample=name,panel=panel,min_cm=limit,block_cm=width,
            observed_cm=row["cm"],observed_n=row["segments"],mosaic_mean_cm=mean(values),
            mosaic_median_cm=median(values),mosaic_p95_cm=values[379],mosaic_max_cm=values[-1],
            mosaic_mean_n=mean(counts),n_ge=ge,replicates=len(null),tail=(ge+1)/(len(null)+1))
    write("continuity",result.values())
    return result


def mismatch():
    obs=defaultdict(dict)
    for r in rows("mismatches"):
        assert int(r["out_sites"])>0
        obs[r["assay"],r["markers"],r["reference"]][int(r["hit"])]=r

    def calc(sample,panel,ix,assay,mode,drop="none",omitted="none"):
        ref="fine" if panel in OTHER else "panel"
        z=[obs[assay,mode,ref][i] for i in ix]
        n=sum(int(r["in_sites"]) for r in z)
        def total(field):
            return fsum(float(r[field]) for r in z)
        offset=fsum((float(r["out_other"])-float(r["out_partner"]))*int(r["in_sites"])/
                    int(r["out_sites"]) for r in z)
        other,partner=total("in_other"),total("in_partner")
        return dict(sample=sample,panel=panel,drop=drop,omitted=omitted,assay=assay,markers=mode,
                    intervals=len(z),sites=n,partner=partner,other=other,offset=offset,
                    corrected_pp=100*(other-partner-offset)/n if n else "NA")
    results,omit={},[]
    for name,panel in product(SETS,PANELS):
        group=members(panel)
        ix=[i for i,r in enumerate(TOWN) if r["person"] in SETS[name] and r["index"] in group]
        for assay,mode in product(("merged","capture"),("all","tv")):
            results[name,panel,assay,mode]=calc(name,panel,ix,assay,mode)
        if panel not in TARGET+("Mediterranean",) or name not in ("Town","Iberian","Western"):
            continue
        for field in ("person","index","chrom"):
            for k in sorted({TOWN[i][field] for i in ix}):
                remaining=[i for i in ix if TOWN[i][field]!=k]
                for mode in ("all","tv"):
                    omit.append(calc(name,panel,remaining,"merged",mode,field,k))
    write("agreement",results.values())
    write("omissions",omit)
    return results,omit


def comparisons(data):
    result=[]
    for name,limit,panel in product(SUBSETS,(8,12),CONTROLS):
        def size(label):
            v=data[name,label,limit]
            return [v["recipients"],v["people"]-v["recipients"]]
        a,b=size("Mediterranean"),size(panel)
        diff=a[0]/sum(a)-b[0]/sum(b)
        p=fisher_exact([a,b],alternative="greater").pvalue
        result.append(dict(sample=name,min_cm=limit,alternative=panel,med_matches=a[0],med_n=sum(a),
                           other_matches=b[0],other_n=sum(b),difference_pp=diff*100,p_greater=float(p)))
    write("comparisons",result)
    return result


def assess(data,sim,raw,omit,tests):
    def positive(val):
        return val!="NA" and val>0
    outcomes=[]
    for name,panel in product(("Town","Iberian","Western"),TARGET):
        row=data[name,panel,8]
        null=[sim[name,panel,8,w]["tail"] for w in (1,2)]
        valid=all(positive(raw[name,panel,a,m]["corrected_pp"])
                  for a,m in product(("merged","capture"),("all","tv")))
        size=raw[name,panel,"merged","all"]["sites"]>=100 and raw[name,panel,"merged","tv"]["sites"]>=20
        spread=min(row[k] for k in ("burials","recipients","chromosomes"))>=2
        exclusions=[x for x in omit if (x["sample"],x["panel"])==(name,panel)]
        stable=bool(exclusions) and all(positive(x["corrected_pp"]) for x in exclusions)
        outcomes.append(dict(sample=name,panel=panel,tail_1cm=null[0],tail_2cm=null[1],
                             continuity=max(null)<=.01,agreement=valid,site_count=size,
                             spread=spread,omissions=stable,
                             robust=max(null)<=.01 and valid and size and spread and stable))
    write("decisions",outcomes)
    final=[]
    for name,drops in [("Town",["Town_omit2","Town_omit13"]),("Iberian",["Omit2","Omit13"])]:
        match=all(x["p_greater"]<=.01 for x in tests if x["sample"]==name and x["min_cm"]==8)
        direction=all(x["difference_pp"]>0 for x in tests if x["sample"] in [name]+drops)
        robust=sum(v["robust"] for v in outcomes if v["sample"]==name)
        final.append(dict(sample=name,all_five_comparisons=match,direction_retained=direction,
                          robust_panels=robust,specific_excess=match and direction and robust==len(TARGET)))
    write("specificity",final)


if __name__=="__main__":
    d=sharing()
    s=continuity(d)
    r,o=mismatch()
    tests=comparisons(d)
    assess(d,s,r,o,tests)
