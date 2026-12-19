"""Pair-weighted recovery, replacement controls and held-out prediction of a second pass."""
from collections import Counter, defaultdict
from math import log
from statistics import mean

import numpy as np

from inputs import D, FIELDS, OUT, VOTES, WORK, pair, read, require, save
from extract import alternatives

MODELS={"prevalence":0,"length":1,"context":8,"first_check":11}


def fmt(x):
    return f"{x:.7f}" if x is not None else "NA"


def ratio(values):
    return fmt(mean(values)) if values else "NA"


def measurable(x):
    return all(x[k]!="sparse" for k in VOTES)


def repeat(x):
    return int(all(x[k]=="pass" for k in VOTES))


def audit(data, people, catalog, work):
    expected={}
    for v in VOTES:
        for r in read(work/"original"/"work"/(v+".tsv")):
            expected["06/"+r["source_row"],v]=r
    expected.update({(r["ref"],r["partition"]):r for r in read(work/"later_counts.tsv")})
    grouped=defaultdict(list)
    for row in data:
        for v in VOTES:
            obs=[D(row[v+"_"+f]) for f in FIELDS]
            n,t,d,z,m,u,b,c=obs
            require(0<=t<=n and 0<=u<=m and 0<=z<=t and 0<=d-z<=n-t and 0<=c<=u
                    and 0<=b-c<=m-u and all(x==int(x) for x in (n,t,m,u)),"count values")
            result=("sparse" if n<30 or t<6 or m<300 or u<60 or not b or not c
                    else "pass" if 10*d*m<9*b*n and z*u<c*t else "fail")
            require(row[v]==result,"vote")
            if row["replaced"]=="original" and (row["ref"],v) in expected:
                base=expected[row["ref"],v]
                require([D(base[f]) for f in FIELDS]==obs and result==base["result"],"prior count")
        grouped[row["ref"]].append(row)
    require(set(grouped)==set(catalog),"unmatched observations")
    for ref,rows in grouped.items():
        x=catalog[ref]
        require([(r["first"],r["second"],r["replaced"]) for r in rows]==
                list(alternatives(*pair(x["left"],x["right"]),people)),"replacement identities")
    return grouped


def compare(grouped,people,catalog,out):
    rows=[]
    for ref,items in sorted(grouped.items()):
        r=catalog[ref]
        a,b=pair(r["left"],r["right"])
        length=D(r["length_cm"])
        band="6-8" if length<8 else "8-12" if length<12 else "12-20" if length<20 else "20+"
        orig,*alts=items
        valid=[s for s in alts if measurable(s)]
        narrow=[s for s in valid if abs(D(people[s["first"]]["gp99"])-D(people[s["replaced"]]["gp99"]))<=D(".10")]
        rows.append(dict(ref=ref,a=a,b=b,series=r["series"],control=r["control"],band=band,
                         length_cm=str(length),first=orig["check"],second=orig["audit"],
                         measurable=int(measurable(orig)),both=repeat(orig),alternatives=len(alts),
                         peers=len(valid),peer_hits=sum(map(repeat,valid)),
                         close=len(narrow),close_hits=sum(map(repeat,narrow))))
    save(out/"replication.tsv",rows)
    summary=[]
    for series in ("medieval","cross"):
        for band in ("all","6-8","8-12","12-20","20+"):
            subset=[r for r in rows if r["series"]==series and (band=="all" or r["band"]==band)]
            for scope,count,hits in (("stratum","peers","peer_hits"),("coverage","close","close_hits")):
                groups=defaultdict(list)
                for r in subset:
                    if r["measurable"] and r[count]:
                        groups[r["a"],r["b"]].append((r["both"],r[hits]/r[count]))
                per=[(mean(x),mean(y)) for x,y in (zip(*v) for v in groups.values())]
                summary.append(dict(series=series,band=band,match=scope,total=len(subset),
                                    measurable=sum(r["measurable"] for r in subset),
                                    no_substitute=sum(not r["alternatives"] for r in subset),
                                    compared=sum(map(len,groups.values())),pairs=len(groups),
                                    original=ratio([x for x,y in per]),reassigned=ratio([y for x,y in per]),
                                    excess=ratio([x-y for x,y in per])))
    save(out/"recovery.tsv",summary)
    controls=[]
    for key in ("Erfurt","Tarrega_Erfurt","Hvar"):
        subset=[r for r in rows if r["control"]==key]
        controls.append(dict(control=key,clean=len(subset),measurable=sum(x["measurable"] for x in subset),
                             repeated=sum(x["both"] for x in subset)))
    save(out/"positive.tsv",controls)


def features(s,o,people):
    a,b=people[s["left"]],people[s["right"]]
    cm=float(s["length_cm"])
    n,t,d,z,m,u,bg,tvg=[float(o["check_"+k]) for k in FIELDS]
    return [log(cm),min(float(a["gp99"]),float(b["gp99"])),log(int(s["markers"])/cm),
            abs(float(a["mean_ce"])-float(b["mean_ce"]))/100,a["stratum"]!=b["stratum"],
            a["assay"]!=b["assay"],s["series"]=="cross",bg/m,d*m/(n*bg),z*u/(t*tvg),log(n)]


def logistic(train,y,w,test):
    """Solve the weighted, penalized likelihood with an unpenalized intercept."""
    center=np.average(train,axis=0,weights=w)
    scale=np.sqrt(np.average((train-center)**2,axis=0,weights=w))
    scale[scale<1e-10]=1.
    def design(x):
        return np.column_stack((np.ones(len(x)),(x-center)/scale))
    x=design(train)
    beta=np.zeros(x.shape[1])
    penalty=np.eye(len(beta))
    penalty[0,0]=0
    for _ in range(80):
        p=1/(1+np.exp(-np.clip(x@beta,-40,40)))
        g=x.T@(w*(p-y))+penalty@beta
        h=(x.T*(w*p*(1-p)))@x+penalty
        step=np.linalg.solve(h,g)
        beta-=step
        if np.max(abs(step))<1e-9:
            break
    else:
        raise ValueError("logistic model did not converge")
    return 1/(1+np.exp(-np.clip(design(test)@beta,-40,40)))


def predict(grouped,people,catalog,out):
    refs=[ref for ref in sorted(grouped) if catalog[ref]["control"]=="none" and measurable(grouped[ref][0])]
    obs=[grouped[k][0] for k in refs]
    pairs=[(r["first"],r["second"]) for r in obs]
    counts=Counter(pairs)
    y=np.array([int(o["audit"]=="pass") for o in obs])
    x=np.array([features(catalog[k],r,people) for k,r in zip(refs,obs,strict=True)])
    weights=np.array([1/counts[p] for p in pairs])
    predictions=[]
    for held in sorted(counts):
        train=np.array([not set(p).intersection(held) for p in pairs])
        test=np.array([p==held for p in pairs])
        require(not (train&test).any(),"evaluation leak")
        available=len(set(y[train]))==2
        estimates={}
        for name,size in MODELS.items():
            estimates[name]=(logistic(x[train,:size],y[train],weights[train],x[test,:size])
                             if available else [None]*int(test.sum()))
        for j,i in enumerate(np.flatnonzero(test)):
            k=refs[i]
            predictions.append(dict(ref=k,series=catalog[k]["series"],a=held[0],b=held[1],
                                    training_pairs=round(weights[train].sum()),training_segments=int(train.sum()),
                                    first=obs[i]["check"],audit=int(y[i]),
                                    **{name:fmt(est[j]) for name,est in estimates.items()}))
    save(out/"predictions.tsv",predictions)
    scores,calibration=[],[]
    for group in ("medieval","cross"):
        for condition in ("all","first_pass"):
            subset=[r for r in predictions if r["series"]==group and (condition=="all" or r["first"]=="pass")]
            valid=[r for r in subset if r["prevalence"]!="NA"]
            sizes=Counter((r["a"],r["b"]) for r in valid)
            losses={}
            for model in MODELS:
                buckets=defaultdict(list)
                for r in valid:
                    buckets[r["a"],r["b"]].append((float(r[model])-r["audit"])**2)
                losses[model]={k:mean(v) for k,v in buckets.items()}
                for q in range(4):
                    batch=[r for r in valid if min(3,int(float(r[model])*4))==q]
                    if not batch:
                        continue
                    w=[1/sizes[r["a"],r["b"]] for r in batch]
                    avg=lambda key:fmt(np.average([float(r[key]) for r in batch],weights=w))
                    calibration.append(dict(series=group,condition=condition,model=model,lower=q/4,
                                        segments=len(batch),pairs=len({(r["a"],r["b"]) for r in batch}),
                                        predicted=avg(model),observed=avg("audit")))
            for name,errs in losses.items():
                diff=[errs[k]-losses["length"][k] for k in errs]
                omitted=[(sum(diff)-d)/(len(diff)-1) for d in diff] if len(diff)>1 else []
                scores.append(dict(series=group,condition=condition,model=name,eligible=len(subset),
                                   scored=len(valid),pairs=len(sizes),brier=ratio(list(errs.values())),
                                   vs_length=ratio(diff),omit_min=fmt(min(omitted,default=None)),
                                   omit_max=fmt(max(omitted,default=None))))
    save(out/"errors.tsv",scores)
    save(out/"calibration.tsv",calibration)


def run(out=OUT,work=WORK):
    people={r["person"]:r for r in read(out/"people.tsv")}
    catalog={r["ref"]:r for r in read(out/"catalog.tsv") if r["include"]=="1"}
    grouped=audit(read(out/"observations.tsv"),people,catalog,work)
    compare(grouped,people,catalog,out)
    predict(grouped,people,catalog,out)


if __name__=="__main__":
    run()
