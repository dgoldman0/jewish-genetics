"""Estimate each contribution with western contrasts. Compare held-out errors on paired sites."""
from itertools import combinations, product
from panel import DONORS, MED, OUT, PAIRS, Panel, TEST, np, read, save
from moments import NAMES, Sums, mix, probes, se, summarize


def variants(p):
    eu,me = MED[:2]
    for a,b in product(*PAIRS):
        yield "omit_"+a+"_"+b,eu,p.mean([i for i in p.ids[eu] if i.split(".")[0] not in (a,b)])
    for a,b in PAIRS:
        yield "omit_family_"+a,eu,p.mean([i for i in p.ids[eu] if i.split(".")[0] not in (a,b)])
    for k in [eu,me]:
        yield "1240k",k,p.mean([i for i in p.ids[k] if not i.endswith(".TW")])
    sg = {i.split(".")[0]:i for i in p.ids["paired_SG"]}
    yield "shotgun_swap",eu,p.mean([sg.get(i.split(".")[0],i) for i in p.ids[eu]])
    yield "restricted_Poland","Poland",p.mean([r["id"] for r in read(OUT/"aadr.tsv") if r["restricted"]=="True"])
    yield "Czechia_dated","Czechia",p.mean([i for i in p.ids["Czechia"] if i!="I13780.AG"])


def assessment(rows):
    judged = []
    for donor in DONORS:
        r = [x for x in rows if x["model"]==donor and x["variant"]=="main"]
        valid = all(x["weight2"]>0 and x["max_validation_z"]<3 and x["sites"]>=20000 for x in r)
        q = [x for x in rows if x["model"]==donor and x["variant"] not in ("common","fixed31")]
        broad,specific = (all(row[name+"_z"]>=(3 if row["mode"]=="all" else 2) for name in names for row in r)
                          for names in (TEST[:2],TEST[2:]))
        judged.append(dict(donor=donor,west_fit=valid,broad=broad,specific=specific,
                           broad_all_checks=all(row[k+"_z"]>=(3 if row["mode"]=="all" else 2)
                                                for row in q for k in TEST[:2]),
                           specific_all_checks=all(row[k+"_z"]>=(3 if row["mode"]=="all" else 2)
                                                   for row in q for k in TEST[2:])))
    return judged


def main():
    p = Panel()
    eu,me = MED[:2]
    axes = probes(p.groups)
    g = {k:p.groups[k] for k in [eu,me]+DONORS}
    variants_by_name = {}
    for name,k,x in variants(p):
        variants_by_name.setdefault(name,{})[k]=x
    rows,blocks,paired,follow = [],[],[],[]
    for donor in DONORS:
        cases = {"main":{}}
        cases.update({name:v for name,v in variants_by_name.items() if set(v)&{eu,me,donor}})
        needed = {k:g[k] for k in (eu,me,donor)}
        for name,v in cases.items():
            for k,x in v.items():
                needed[name+k]=x
        s = Sums(p,axes,needed.values())
        # Subtract the same reference before summing to retain exact additivity.
        proj = {k:s.project(x-g[me]) for k,x in needed.items()}
        if donor=="Poland":
            cases["fixed31"]={}
            for i,label in enumerate(s.labels):
                for j,kind in enumerate(["ti","tv"]):
                    if s.totals[i,j]:
                        blocks.append(dict(block=label,kind=kind,sites=s.totals[i,j],
                                           **{t+"_"+key:value for t in (eu,donor)
                                              for key,value in zip(NAMES,proj[t][i,j])}))
        for name,v in cases.items():
            a,b,c = [proj[name+k if k in v else k] for k in (eu,me,donor)]
            for mode,n,(y,d) in s.samples([a-b,c-b]):
                info,_ = summarize(n,mode,p.kind,eu,donor,name,y,[d],.31 if name=="fixed31" else None)
                rows.append(info)
                if name=="main":
                    print(donor,mode,n.sum(),*(round(info[k],4) for k in
                          ["weight2","se2","max_validation_z"]+[t+"_z" for t in TEST]))
    save("poland_blocks",blocks)

    # The intersection with Estonia is sparse. Retain the number of markers for each comparison.
    for left,right in combinations(DONORS,2):
        s = Sums(p,axes,[g[k] for k in (eu,me,left,right)])
        for mode,n,(y,d1,d2) in s.samples([s.project(g[k]-g[me]) for k in (eu,left,right)]):
            (check1,err1),(check2,err2) = [summarize(n,mode,p.kind,eu,k,"common",y,[d])
                                          for k,d in [(left,d1),(right,d2)]]
            errors = [err1,err2]
            delta = errors[0]-errors[1]
            paired.append(dict(left=left,right=right,mode=mode,sites=n.sum(),left_rms=errors[0][0],
                               right_rms=errors[1][0],difference=delta[0],se=se(n,delta),z=delta[0]/se(n,delta),
                               left_validation=check1["max_validation_z"],right_validation=check2["max_validation_z"]))
            # Exploratory decomposition after the primary donor screen.
            if left=="Poland":
                for case,fixed in [("fit",None),("fixed",.31)]:
                    w1,r1 = mix(y,[d1],fixed)
                    w2,r2 = mix(y,[d2],fixed)
                    for j,k in enumerate(TEST,start=len(NAMES)-4):
                        change = r1[:,j]-r2[:,j]
                        follow.append(dict(left=left,right=right,mode=mode,case=case,sites=n.sum(),test=k,
                                           left_weight=w1[0,1],right_weight=w2[0,1],left_f4=r1[0,j],right_f4=r2[0,j],
                                           difference=change[0],se=se(n,change),z=change[0]/se(n,change)))
    save("exploratory_donor_changes",follow)
    # The two youngest Shekshovo date intervals extend into the fourteenth century.
    early = p.mean([k for k in p.ids["Ivanovo"] if k not in ("SHE008.AG","SHE009.AG")])
    comparison = [g[eu],g["Poland"],g["Ivanovo"],early]
    s = Sums(p,axes,[g[me],*comparison])
    timing = []
    for mode,n,(y,*ds) in s.samples([s.project(x-g[me]) for x in comparison]):
        for name,d in zip(["Poland","Ivanovo","Ivanovo_before_1300"],ds):
            info,_ = summarize(n,mode,p.kind,eu,name,"date_check",y,[d])
            timing.append(info)
    save("exploratory_dates",timing)
    save("europe",rows)
    save("paired_errors",paired)
    save("europe_gates",assessment(rows))


if __name__=="__main__":
    main()
