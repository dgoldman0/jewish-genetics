"""Post-discovery checks on control composition and the Lebanese family."""
from collections import Counter
from statistics import mean
import numpy as np

from cohort import ORIGINS, STARTS, holds, require, save, pair, registry
from ranking import rank_lists, summarize, COMPARISONS

FAMILY = ("QED-2.SG","QED-7.SG")
PROXIES = {
    "northwest": ("Belgium","United Kingdom","Denmark"),
    "central": ("Hungary","Poland","Ukraine"),
    "southwest": ("Italy","Spain"),
    "east": ("Turkey","Lebanon","Armenia"),
}


def candidates(reg):
    p, status = reg.people, holds(reg)
    limits = dict(D=350,V=568,M=1064)
    groups = {}
    for k,origins in ORIGINS.items():
        group = [b for b,t in p.items() if b not in STARTS and t["assay"]=="1240k"
                 and status[b]=="none" and float(t["mean_ce"])>=limits[k]
                 and all(t["country"]==p[a]["country"] and reg.geography(a,b)[1]<=1000
                         and abs(reg.gap(a,b))<=500 and int(t["snps1240k"])>=.45*int(p[a]["snps1240k"])
                         for a in origins)]
        groups[k] = list(origins) + sorted(group)
    return groups


def reference(reg,groups):
    excluded = {b for members in groups.values() for b in members}
    relatives = {j for edge in reg.known if excluded.intersection(edge) for j in edge}
    status = holds(reg)
    countries = {name for group in PROXIES.values() for name in group}
    return {b:t["country"] for b,t in reg.people.items() if t["role"]=="BG_HISTORICAL"
            and status[b]=="none" and b not in excluded and b not in relatives
            and t["country"] in countries and float(t["mean_ce"])>850
            and int(t["snps1240k"])>=150000}


def choose(reg,groups,fields,out):
    def distance(a,b):
        return mean((fields[a][k]-fields[b][k])**2 for k in PROXIES)
    substitute = {}
    details = []
    for k,options in groups.items():
        origins = ORIGINS[k]
        chosen = list(origins)
        sites = Counter()
        order = sorted((mean(distance(i,a) for a in origins), i) for i in options if i not in origins)
        for diff,i in order:
            site = reg.people[i]["site"]
            if sites[site]>=2 or any(pair(i,j) in reg.known for j in set(chosen)|set(STARTS)):
                continue
            sites[site]+=1
            chosen.append(i)
            if len(chosen)==6+len(origins):
                break
        require(len(chosen)==6+len(origins),"too few alternatives")
        substitute[k] = chosen
        for i in chosen+[i for _,i in order if i not in chosen]:
            p = reg.people[i]
            details.append(dict(branch=k,origin=int(i in origins),selected=int(i in chosen),id=i,
                                site=p["site"],mean_ce=p["mean_ce"],snps1240k=p["snps1240k"],
                                km_max=round(max(reg.geography(a,i)[1] for a in origins),2),
                                years_max=max(abs(reg.gap(a,i)) for a in origins),
                                rms=round(mean(distance(i,a) for a in origins)**.5,10),**fields[i]))
    save(out,"affinity",details)
    return substitute


def run(panel,cal,out,files,segment_tests,Batch):
    out.mkdir()
    reg = registry()
    options = candidates(reg)
    refs = reference(reg,options)
    save(out,"reference",[dict(id=b,country=c) for b,c in refs.items()])
    origins = {a for group in options.values() for a in group}
    batch = Batch(reg,panel,origins|set(FAMILY),cal)
    countries = {name:[batch.right[b] for b,c in refs.items() if c==name] for name in set(refs.values())}
    require(all(len(countries[name])>0 for names in PROXIES.values() for name in names),"empty country")
    fields = {}
    for a in sorted(origins):
        i = batch.left[a]
        require(all(batch.ok(a,b) for b in refs),"reference overlap")
        v = [mean(float(np.mean(batch.whole["all_r"][i,countries[name]])) for name in names)
             for names in PROXIES.values()]
        fields[a] = {k:round(x-mean(v),12) for k,x in zip(PROXIES,v)}
    group = choose(reg,options,fields,out)
    rank_lists(reg,group,batch.ok,batch.scores,out)
    summarize(group,reg.people,out,out)
    from sensitivity import choices
    combined = {k:list(dict.fromkeys(a+group[k])) for k,a in choices(out.parent,"geographic").items()}
    shared = out.parent/"common"
    shared.mkdir()
    rank_lists(reg,combined,batch.ok,batch.scores,shared,COMPARISONS+("DVM",))
    reg.pairs = [(a,b) for a in STARTS for b in FAMILY] + [FAMILY]
    (out/"family").mkdir()
    segment_tests(reg,panel,files,batch,set(reg.pairs),out/"family",False)
