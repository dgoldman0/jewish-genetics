"""Project each community onto two external backgrounds and retain the neighbours as controls."""
from panel import AJ, BASE, CONTROL, JEWS, MED, NEIGHBORS, REGION, TEST, Panel, save
from moments import probes, Sums, summarize


def samples(p,k):
    yield "main", p.groups[k]
    if k.startswith("Tarrega"):
        yield "capture", p.groups[k+"_capture"]
        for i in p.ids[k]:
            yield "omit_"+i, p.mean([j for j in p.ids[k] if j!=i])
    if k=="Norwich":
        yield "include_SB696", p.mean(p.ids[k]+p.ids["Norwich_QC"])


def report(p,axes,modern_only=False):
    g = p.groups
    sources = {k:g[k] for names in BASE.values() for k in names}
    # The modern individuals all use the same array. Match the five ancient
    # benchmarks to those sites and to one another for this comparison only.
    if p.kind=="array":
        targets = JEWS+NEIGHBORS+([] if modern_only else MED)
        s = Sums(p,axes,[*sources.values()]+[g[k] for k in targets])
    else:
        targets = MED+CONTROL
    rows = []
    for target in targets:
        options = dict(samples(p,target)) if p.kind=="full" else {"main":g[target]}
        if p.kind=="full":
            s = Sums(p,axes,[*sources.values(),*options.values()])
        for model,(first,second,third) in BASE.items():
            d = [s.project(g[k]-g[first]) for k in (second,third)]
            for variant,x in options.items():
                for mode,n,(y,b,c) in s.samples([s.project(x-g[first]),*d]):
                    panel = "modern_only" if modern_only else p.kind
                    info,_ = summarize(n,mode,panel,target,model,variant,y,[b,c])
                    rows.append(info)
    return rows


def pairs(p,axes):
    g = p.groups
    comparisons = [(i+"_J",i) for i in REGION]+[tuple(AJ)]
    s = Sums(p,axes,[g[k] for pair in comparisons for k in pair]+[g["Poland"]])
    rows = []
    for first,second in comparisons:
        for mode,n,(y,d) in s.samples([s.project(g[k]-g[second]) for k in (first,"Poland")]):
            for variant,fixed in [("direct",0.),("fit",None)]:
                info,_ = summarize(n,mode,p.kind,first,second,variant,y,[d],fixed)
                rows.append(info)
    return rows


def gates(rows):
    gates = []
    for panel,target in sorted({(r["panel"],r["target"]) for r in rows}):
        x = [r for r in rows if r["panel"]==panel and r["target"]==target and r["variant"]=="main"
             and (target!="Norwich" or r["mode"]=="tv")]
        ok = all(t["max_validation_z"]<3 and t["sites"]>=20000 for t in x)
        def test(keys):
            return all(t[k+"_z"]>=(3 if t["mode"]=="all" else 2) for t in x for k in keys)
        gates.append(dict(panel=panel,target=target,min_sites=min(t["sites"] for t in x),west_fit=ok,
                          broad=test(TEST[:2]),specific=test(TEST[2:]),tv_only=target=="Norwich"))
    return gates


def main():
    rows = []
    for array in (False,True):
        p = Panel(array)
        axes = probes(p.groups)
        rows.extend(report(p,axes))
        if array:
            save("neighbours",pairs(p,axes))
            # Additional marker-coverage check after auditing the joint array mask.
            rows.extend(report(p,axes,modern_only=True))
        del p,axes
    save("communities",rows)
    save("community_gates",gates(rows))


if __name__=="__main__":
    main()
