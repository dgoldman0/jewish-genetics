"""Targeted site counts, previous results and disjoint direct-marker checks after the scan."""
from collections import defaultdict
import numpy as np

from stage import REF, MODES, GRAVE, SON, MOM, require, read, save
from scores import grouped, details

COORD = ("chrom","start_bp","end_bp","start_cm","end_cm")


def call(a,b):
    n,t,m,d = a
    outside,tv,x,y = b
    if n<30 or t<6 or outside<300 or tv<60 or min(x,y)==0:
        return "sparse"
    return "pass" if 100*m*outside<90*x*n and d*tv<y*t else "fail"


def direct_counts(x,p,intervals):
    def counts(diff,tv):
        return (len(diff), int(tv.sum()), float(diff.sum()), float(diff[tv].sum()))
    for who in (SON,MOM):
        a,b = x.direct[who],x.direct[p]
        for k,partition in enumerate(("check","audit"),1):
            i = np.flatnonzero((x.part==k)&(a<3)&(b<3))
            keys = x.key[i]
            d = np.where((a[i]==1)|(b[i]==1),.5,a[i]!=b[i])
            t = x.tv[i]
            totals = counts(d,t)
            for r in intervals:
                offset = int(r["chrom"])*10**9
                j,l = np.searchsorted(keys,[offset+int(r["start_bp"]),offset+int(r["end_bp"])+1])
                inside = counts(d[j:l],t[j:l])
                outside = tuple(full-part for full,part in zip(totals,inside))
                result = dict(id=p,source=r["source"],against=who,partition=partition)
                for tag,data in (("in",inside),("out",outside)):
                    for name,val in zip(("n","tv","diff","diff_tv"),data):
                        result[tag+"_"+name] = val
                result["result"] = call(inside,outside)
                yield result


def lookup(x,records):
    prior, requests = [],{}
    alias = {r["person"]:p for p,r in x.med.items()}
    for i,r in enumerate(read(REF/"intervals"),2):
        pair = {r["iid1"],r["iid2"]}
        if SON not in pair or MOM in pair:
            continue
        other, = pair-{SON}
        name = alias.get(other,"")
        span = dict(chrom=r["ch"],**{k:r[k] for k in COORD[1:]})
        source = f"old_{i}"
        prior.append(dict(source=source,capture=other,id=name,**span,
                          status="in_panel" if name else "outside_eligible_imputation"))
        if name:
            requests[name,source] = span
    require(len(prior)==44, "prior nominations")
    for r in records["passes"]:
        requests[r["id"],r["window"]] = {k:r[k] for k in COORD}
    entries = []
    for r in x.panel:
        if r["kind"]!="entry" or r["origin"]!=SON:
            continue
        span = dict(zip(COORD,map(str,r["span"])))
        entries.append(dict(seed=r["seed"],a=r["a"],b=r["b"],**span))
        for p in (r["a"],r["b"]):
            requests[p,r["seed"]] = span
    require(len(entries)==17, "earlier modern starts")
    return prior, entries, requests


def target(u,j,x,span):
    chrom,start,end,lo,hi = map(float,span.values())
    base = int(chrom)*10**9
    first,last = np.searchsorted(u.loc,np.searchsorted(x.key,[base+int(start),base+int(end)+1]))
    mid = first+np.searchsorted(x.cm[u.loc[first:last]],(lo+hi)/2)
    return details(u,j,first,last,mid)


def context(x,prior,passes):
    """A local pass can intersect a network interval without validating it."""
    spans = defaultdict(list)
    for r in x.panel:
        if r["kind"]=="link":
            for p,q in ((r["a"],r["b"]),(r["b"],r["a"])):
                spans[p].append((r["ref"],q,r["span"]))
        elif r["kind"]=="entry":
            for p in (r["a"],r["b"]):
                spans[p].append((r["seed"],r["origin"],r["span"]))
    for r in prior:
        if r["id"]:
            spans[r["id"]].append((r["source"],SON,[r[k] for k in COORD]))
    result = set()
    for row in passes:
        p = row["id"]
        for ref,b,(c,start,end,l,h) in spans[p]:
            if int(row["chrom"])!=int(c):
                continue
            overlap = min(float(row["end_cm"]),float(h))-max(float(row["start_cm"]),float(l))
            if overlap>=4 and int(start)<=int(row["end_bp"]) and int(end)>=int(row["start_bp"]):
                result.add((p,row["window"],ref,b,f"{overlap:.4f}"))
    keys = ("id","window","ref","contact","overlap_cm")
    return [dict(zip(keys,r)) for r in sorted(result)]


def follow(x,records,out):
    prior, entries, requests = lookup(x,records)
    save(out/"prior.tsv",prior)
    save(out/"entries.tsv",entries)
    save(out/"context.tsv",context(x,prior,records["passes"]),
         ["id","window","ref","contact","overlap_cm"])
    by_person = defaultdict(list)
    for (p,source),span in sorted(requests.items()):
        by_person[p].append(dict(source=source,**span))
    tests = [r for p,items in by_person.items() if p in x.direct for r in direct_counts(x,p,items)]
    archived = {("old_"+r["source_row"],k):r for k in ("check","audit") for r in read(REF/k)}
    for r in tests:
        prev = archived.get((r["source"],r["partition"])) if r["against"]==SON else None
        r["archived"] = "NA"
        if prev:
            require(all(float(prev[k])==float(r[k]) for k in r if k.startswith(("in_","out_")))
                    and prev["result"]==r["result"],("historical reproduction",r))
            r["archived"] = prev["result"]
    save(out/"direct_tests.tsv",tests)
    votes = {}
    for mode in MODES:
        for u in grouped(x,mode):
            for j,p in enumerate(u.names):
                for item in by_person.get(p,[]):
                    span = {k:item[k] for k in COORD}
                    votes[p,item["source"],mode] = dict(id=p,mode=mode,group=u.group,
                        **item,**target(u,j,x,span))
    for mode in MODES[:2]:
        t = votes[GRAVE,"old_678",mode]
        for r in read(REF/"positive"):
            if r["gp"]=="0.99" and r["mode"]==mode and r["span"]=="whole":
                prefix = "" if r["sites"]=="all" else "tv_"
                for key,prior_key in (("raw_f","raw_paternal"),("raw_m","raw_maternal"),
                                      ("n","n"),("father","paternal")):
                    require(t[prefix+key]==int(r[prior_key]),("positive",mode,key))
                require(abs(float(t[prefix+"expected"])+float(r["expected_maternal"])-int(r["n"]))<1e-6,
                        ("positive expectation",mode))
    for row in records["passes"]:
        q = votes[row["id"],row["window"],row["mode"]]
        require(all(q[k]==row[k] for k in ("raw_f","raw_m","n","tv_n","excess","direction")),
                ("window order",row["id"]))
    save(out/"contrasts.tsv",votes.values())
    result = {(r["id"],r["source"],r["against"],r["partition"]):r["result"] for r in tests}
    joined = []
    for (p,s),span in sorted(requests.items()):
        if p not in x.direct:
            continue
        a = votes[p,s,"direct"]
        b = votes.get((p,s,"imputed"),{})
        checks = [result[p,s,t,k] for t in (SON,MOM) for k in ("check","audit")]
        same = a["direction"] if a["direction"] in ("father","mother") and (
            a["direction"]==b.get("direction")) else "unresolved"
        joined.append(dict(id=p,source=s,**span,direct=a["direction"],
            imputed=b.get("direction","unavailable"),concordant=same,
            check=checks[0],audit=checks[1],mother_check=checks[2],mother_audit=checks[3],
            both=int(checks[:2]==["pass","pass"])))
    save(out/"historical_tests.tsv",joined)
    modern = []
    for e in entries:
        a,b = [votes[p,e["seed"],"Behar" if p[0]=="A" else "Bray"] for p in (e["a"],e["b"])]
        modern.append(dict(**e,first=a["direction"],second=b["direction"],
            same=int(a["direction"]==b["direction"] and a["direction"] in ("father","mother"))))
    save(out/"entry_tests.tsv",modern)
    print(len(joined),"historical comparisons and",len(entries),"modern entries rechecked")
