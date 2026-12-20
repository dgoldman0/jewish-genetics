"""Rebuild the coverage and overlap of both releases from their frozen public inputs."""
from collections import defaultdict

from materials import LO, HI, check, save, rows


def geometry(r):
    return tuple(r[k] for k in ("chrom","start_bp","end_bp","start_cm","end_cm"))


def proposals(src):
    queue,review = src("queue"),src("nominations")
    outgoing = defaultdict(list)
    windows = {r["window"]:r for r in src("windows")}
    seed = {r["seed"]:r["window"] for r in src("seeds")}
    for r in src("paths"):
        outgoing[r["recent"]].append(r)
    seen,reachable = set(),set()
    pending = {r["earlier"] for r in review}
    while pending:
        a = pending.pop()
        seen.add(a)
        for r in outgoing[a]:
            b = r["earlier"]
            if b not in seen:
                pending.add(b)
            reachable.add((a,b,seed[r["seed"]]))
    check((len(queue),len(review),len(reachable))==(12,287,622),"Proposal history")
    all_rows = [(r["origin_calls"],r["target_calls"],r,"07") for r in queue]
    all_rows.extend((r["recent"],r["earlier"],r,"08") for r in review)
    all_rows.extend((a,b,windows[w],"04") for a,b,w in sorted(reachable))
    drop = {(r["origin"],r["target"],geometry(r)) for r in src("retired")}
    active = [v for v in all_rows if (v[0],v[1],geometry(v[2])) not in drop]
    check(len(drop)==9 and len(active)==912,"Retired windows")
    return {i for a,b,_,_ in all_rows for i in (a,b)},active


def review(src,dest,scores):
    med = {r["person"]:r["direct"] for r in src("base_people") if r["panel"]=="medieval"}
    roots = set(med.values()) | {r["direct"] for r in src("new_roots")}
    people,active = proposals(src)
    people |= roots
    check(len(roots)==28 and len(people)==365,"Original release")
    people |= {r["direct"] for r in src("network") if r["group"] in ("4b","4d") and r["eligible"]=="1"}
    check(len(people)==379,"Historical release")
    roster = {r["id"]:r for r in scores}
    persons = []
    for name in sorted(people):
        r = roster[name]
        persons.append(dict(id=name,root=int(name in roots),
                            **{k:r[k] for k in ("representative","covered","n","review","total","stable")}))
    save(dest/"network.tsv",persons)
    span = rows(dest/"coordinates.tsv")[0]
    lo,hi = int(span["start_bp"]),int(span["end_bp_exclusive"])
    def overlaps(r):
        if r["chrom"]!="18":
            return False
        bp = int(r["end_bp"])>=lo and int(r["start_bp"])<hi
        cm = float(r["end_cm"])>LO and float(r["start_cm"])<HI
        check(bp==cm,("Two coordinate systems",geometry(r)))
        return bp
    overlaps_open = [dict(origin=a,target=b,study=s,**dict(zip(
        ("chrom","start_bp","end_bp","start_cm","end_cm"),geometry(r))))
         for a,b,r,s in active if overlaps(r)]
    save(dest/"proposals.tsv",overlaps_open,["origin","target","study","chrom","start_bp","end_bp","start_cm","end_cm"])
    original = []
    for a,b in zip(src("baseline_check"),src("baseline_audit"),strict=True):
        check(all(a[k]==b[k] for k in ("source_row","a","b")) and geometry(a)==geometry(b),"Segment identity")
        if a["result"]==b["result"]=="pass":
            original.append(dict(a, a=med[a["a"]],b=med[a["b"]]))
    check(len(original)==122,"Original accepted intervals")
    layers = []
    def measure(k,items):
        layers.append(dict(layer=k,intervals=len(items),chr18=sum(v["chrom"]=="18" for v in items),
                           overlap=sum(overlaps(v) for v in items)))
    for v in src("released"):
        key = v["scenario"]
        if key not in ("main","exploratory"):
            continue
        accepted = original+[r for r in src("new_links") if r["tier"] in ("main",key)]
        pairs = {tuple(sorted((r["a"],r["b"]))) for r in accepted}
        check([len(people),len(active),len(accepted),len(pairs)]==
              [int(v[k]) for k in ("historical","windows","segments","linked_pairs")],key)
        check(all(r["a"] in people and r["b"] in people for r in accepted),key)
        measure(key,accepted)
    measure("all_entries",src("entries"))
    measure("pending",[v[2] for v in active])
    measure("retired",src("retired"))
    measure("medieval_catalog",[r for r in src("catalog") if r["series"]=="medieval"])
    measure("expansion_catalog",src("intervals"))
    measure("main_routes",[r for r in src("routes") if r["scenario"]=="main"])
    med_catalog = {r["ref"]:r for r in src("catalog") if overlaps(r)}
    calls = []
    why = {943:("father_daughter","centromere"),952:("mother_son","centromere"),
           955:("same_person","duplicate"),968:("other","low_gp99")}
    quality = {r["person"]:r for r in src("network")}
    for i,r in enumerate(src("raw_medieval"),2):
        if not overlaps(dict(r,chrom=r["ch"])):
            continue
        tag,cause = why[i]
        a,b = r["iid1"],r["iid2"]
        ref = "06/"+str(i)
        if cause=="centromere":
            v = med_catalog[ref]
            check(v["include"]==v["clean"]=="0" and int(r["start_bp"])<=15460898
                  and int(r["end_bp"])>=18460898 and float(r["length_cm"])*220<=int(r["n_snps"]),ref)
        elif cause=="duplicate":
            check({a,b}=={"I14852.AG.TW","I14852.AG"},ref)
        else:
            check(quality[b]["eligible"]=="0" and float(quality[b]["gp99"])<.65,ref)
        calls.append(dict(ref=ref,kind=tag,a=a,b=b,cm=r["length_cm"],excluded=cause))
    check(len(med_catalog)==2 and len(calls)==4,"Earlier overlapping calls")
    save(dest/"layers.tsv",layers)
    save(dest/"archived.tsv",calls)
    return calls
