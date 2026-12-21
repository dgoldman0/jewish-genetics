"""Measure overlap after shuffling complete bundles of starts within medieval strata."""
from collections import defaultdict
from decimal import Decimal as D
from random import Random
from statistics import mean

from inputs import OUT, WORK, pair, read, require, save

MINIMA=(4,5,6,7,8,10,12)
RELEASES=("main","exploratory","uniform_long")
DRAWS=9999


def span(r):
    return (int(r["chrom"]),int(r["start_bp"]),int(r["end_bp"]),D(r["start_cm"]),D(r["end_cm"]))


def paths(edges,origin,entry):
    todo=[((origin,),span(entry),())]
    seen=set()
    while todo:
        path,(chrom,x,y,a,b),refs=todo.pop(0)
        key=(path[-1],chrom,x,y,a,b)
        if key in seen:
            continue
        seen.add(key)
        if refs:
            yield (entry["a"],entry["b"],entry["seed"],origin,path[-1],">".join(path),",".join(refs),
                   chrom,x,y,a,b)
        for target,(c,l,h,start,end),ref in edges.get(path[-1],()):
            if target in path or chrom!=c:
                continue
            u,v,left,right=max(l,x),min(h,y),max(start,a),min(end,b)
            if u<v and right-left>=min(MINIMA):
                todo.append(((*path,target),(c,u,v,left,right),(*refs,ref)))


def graphs(out,work,people):
    catalog={r["ref"]:r for r in read(out/"catalog.tsv")}
    approved={k:{"06/"+r["source_row"] for r in read(work/"original"/"work"/(k+".tsv"))
                  if r["result"]=="pass"} for k in ("check","audit")}
    base=approved["check"]&approved["audit"]
    require(len(base)==122,"archived decisions")
    added=read(work/"admitted.tsv")
    years={r["direct"]:D(r["mean_ce"]) for r in people.values()}
    summary=[]
    graphs={}
    for name in RELEASES:
        refs={r for r in base if name!="uniform_long" or catalog[r]["clean"]=="1"}
        edges=defaultdict(list)
        med_pairs={pair(catalog[r]["left"],catalog[r]["right"]) for r in refs}
        summary.append(dict(scenario=name,medieval_links=len(refs),medieval_pairs=len(med_pairs)))
        refs.update(x["ref"][3:] for x in added if name=="exploratory" or x["tier"]=="main")
        for k in sorted(refs):
            r=catalog[k]
            a,b=(people[r[x]]["direct"] for x in ("left","right"))
            for u,v in ((a,b),(b,a)):
                if years[v]<=years[u]:
                    ref=k if k.startswith("06/") else "10/"+k
                    edges[u].append((v,span(r),ref))
        graphs[name]={k:sorted(v) for k,v in edges.items()}
    save(out/"quality.tsv",summary)
    return graphs


def report(out=OUT,work=WORK):
    people={r["person"]:r for r in read(out/"people.tsv")}
    registered=sorted(r["person"] for r in read(work/"register.tsv"))
    require(len(set(registered))==len(registered)==1916,"public participants")
    bits={k:1<<i for i,k in enumerate(registered)}
    entries=read(work/"entries.tsv")
    by=defaultdict(list)
    for r in entries:
        require(r["priority"]==r["balanced"]=="1","entry eligibility")
        by[r["id"]].append(r)
    require(len(entries)==1566 and len({x[k] for x in entries for k in ("a","b")})==619,"fixed starts")
    groups=defaultdict(list)
    for r in people.values():
        if r["role"]=="medieval":
            groups[r["locality"],r["stratum"],r["assay"]].append(r["direct"])
    # Both later roots have no original placement entries.
    others=["I14898.AG","I14901.AG"]
    require(set(by)=={s for group in groups.values() for s in group},"historical starts")
    groups.update({("later",i,"fixed"):[i] for i in others})
    sets=[sorted(g) for k,g in sorted(groups.items())]
    save(out/"blocks.tsv",[dict(people=",".join(g),n=len(g),entries=sum(len(by[k]) for k in g),
                                movable=int(len(g)>1)) for g in sets])
    assigned=[(i,j) for g in sets for i in g for j in g]
    index={v:i for i,v in enumerate(assigned)}
    matches={}
    archive=read(work/"intervals.tsv")
    for name,edges in graphs(out,work,people).items():
        fixed=[]
        for m in MINIMA:
            matches[name,m]=[]
        for i,j in assigned:
            masks={m:0 for m in MINIMA}
            for entry in by[i]:
                for path in paths(edges,j,entry):
                    if i==j:
                        fixed.append(path)
                    for m in MINIMA:
                        if path[-1]-path[-2]>=m:
                            masks[m]|=bits[path[0]]|bits[path[1]]
            for m in MINIMA:
                matches[name,m].append(masks[m])
        if name!="uniform_long":
            expected=[(r["a"],r["b"],r["seed"],r["origin"],r["destination"],r["path"],r["references"],
                      *span(r)) for r in archive if r["scenario"]==name]
            require(sorted(fixed)==sorted(expected), "Archived placements "+name)
    rng=Random(1348)
    draws=defaultdict(list)
    for d in range(DRAWS+1):
        order=[]
        for g in sets:
            shuffled=g.copy()
            if d:
                rng.shuffle(shuffled)
            order.extend(index[k] for k in zip(g,shuffled))
        for k,masks in matches.items():
            hits=0
            for i in order:
                hits|=masks[i]
            draws[k].append(hits.bit_count())
        for m in MINIMA:
            draws["gain",m].append(draws["exploratory",m][-1]-draws["main",m][-1])
    results=[]
    for (scenario,m),(obs,*null) in draws.items():
        null.sort()
        top=sum(n>=obs for n in null)
        results.append(dict(scenario=scenario,minimum_cm=m,participants=obs,draws=DRAWS,
                       expected=f"{mean(null):.4f}",p025=null[249],p975=null[9749],
                       as_large=top,upper_tail=f"{(1+top)/(DRAWS+1):.4f}"))
    save(out/"overlap.tsv",results)


if __name__=="__main__":
    report()
