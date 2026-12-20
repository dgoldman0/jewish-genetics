"""Compare a fixed number of leading partners for every choice of regional starts."""
from collections import defaultdict, Counter
from itertools import combinations, product
from math import ceil
from statistics import mean
from cohort import ORIGINS, STARTS, holds, require, pair, save, saved

COMPARISONS = ("DV","DM","VM","MM")
MODES = (("all",5),("all",10),("all",20),("1240k",10))


def participants(code, pools):
    return [i for k in dict.fromkeys(code) for i in pools[k]]


def common_roster(reg, pools, code):
    people = reg.people
    universe = {i for pool in pools.values() for i in pool}
    sites = {people[i]["site"] for i in universe}
    exclude = universe | {i for edge in reg.known if universe.intersection(edge) for i in edge}
    status = holds(reg)
    limit = min(float(people[i]["mean_ce"]) for i in participants(code,pools))
    return limit, sorted(i for i,r in people.items() if float(r["mean_ce"]) <= limit
                         and i not in exclude and r["site"] not in sites and status[i]=="none")


def rank_lists(reg, pools, ok, scores, out, comparisons=COMPARISONS):
    """Higher mismatch z means a closer match. Rank 1 is the highest z."""
    counts, leaders = [], []
    for code in comparisons:
        group = participants(code,pools)
        limit, roster = common_roster(reg,pools,code)
        joint = [b for b in roster if all(ok(a,b) for a in group)]
        for assay in ("all","1240k"):
            targets = [b for b in joint if assay=="all" or reg.people[b]["assay"] == assay]
            counts.append(dict(comparison=code,assay=assay,cap_ce=limit,starts=len(group),
                               available=len(roster),eligible=len(targets)))
            for a in group:
                values = {b:scores(a,b) for b in targets}
                def ranks(k):
                    return {b:n for n,b in enumerate(sorted(targets,key=lambda b:(-values[b][k],b)),1)}
                columns = [ranks(k) for k in ("odd","even","tv")]
                worst = {b:max(c[b] for c in columns) for b in targets}
                order = sorted(targets,key=lambda b:(worst[b],-values[b]["all"],b))
                for n,b in enumerate(order[:ceil(len(order)*(.02 if assay=="all" else .01))],1):
                    leaders.append(dict(comparison=code,assay=assay,start=a,other=b,rank=n,
                                        worst=worst[b],odd_rank=columns[0][b],even_rank=columns[1][b],
                                        tv_rank=columns[2][b],
                                        **{k+"_z":round(z,7) for k,z in values[b].items()}))
    save(out,"opportunities",counts)
    save(out,"leaders",leaders)
    return counts,leaders


def lists(counts, leaders, assay, depth):
    limits = {r["comparison"]:ceil(int(r["eligible"])*depth/1000) for r in counts if r["assay"]==assay}
    result = defaultdict(set)
    for r in leaders:
        c = r["comparison"]
        if r["assay"]==assay and int(r["rank"]) <= limits[c]:
            result[c,r["start"]].add(r["other"])
    require(all(len(v)==limits[c] for (c,_),v in result.items()),"list lengths")
    return result


def sides(code, chosen):
    if code=="MM":
        x,y = chosen["M"]
        return (x,),(y,)
    return tuple(chosen[k] for k in code)


def partners(code, chosen, ranked):
    return tuple(set.union(*(ranked[code,i] for i in ids)) for ids in sides(code,chosen))


def matches(counts,leaders,assay="all",depth=10):
    ranked = lists(counts,leaders,assay,depth)
    for code in COMPARISONS:
        x,y = partners(code,ORIGINS,ranked)
        for b in sorted(x & y):
            yield code,b,[a for a in STARTS if b in ranked[code,a]]


def summarize(pools, people, out, dest):
    counts,leaders = saved("opportunities",out),saved("leaders",out)
    grids = {k:list(combinations(v,len(ORIGINS[k]))) for k,v in pools.items()}
    require(all(grids[k][0]==ORIGINS[k] for k in grids),"focal selection")
    result, hits, distribution = [], [], []
    for assay,depth in MODES:
        ranked = lists(counts,leaders,assay,depth)
        for code,b,starts in matches(counts,leaders,assay,depth):
            t = people[b]
            hits.append(dict(assay=assay,per_thousand=depth,comparison=code,other=b,
                             starts=",".join(starts),site=t["site"],country=t["country"],
                             date=t["full_date"],method=t["assay"],review=t["review"]))
        for unit in ("person","site"):
            values = ranked if unit=="person" else defaultdict(set,{
                k:{people[b]["site"] for b in group} for k,group in ranked.items()})
            # Reuse the same choice of Marmara pair across both shores.
            by_choice = {}
            for code in COMPARISONS:
                keys = list(dict.fromkeys(code))
                for choice in product(*(grids[k] for k in keys)):
                    x,y = partners(code,dict(zip(keys,choice)),values)
                    by_choice[code,choice] = len(x & y)
            series = defaultdict(list)
            for d,v,m in product(*grids.values()):
                series["cross"].append(by_choice["DV",(d,v)]+by_choice["DM",(d,m)]+by_choice["VM",(v,m)])
            for (code,_),n in by_choice.items():
                series[code].append(n)
            for code,nums in series.items():
                obs = nums[0]
                ge = sum(x>=obs for x in nums)
                key = dict(assay=assay,per_thousand=depth,unit=unit,comparison=code)
                result.append(dict(**key,observed=obs,mean=round(mean(nums),6),
                                   selections=len(nums),at_least=ge,upper=round(ge/len(nums),7)))
                for n,freq in sorted(Counter(nums).items()):
                    distribution.append(dict(**key,value=n,frequency=freq))
    save(dest,"convergence",result)
    save(dest,"distribution",distribution)
    save(dest,"contacts",hits,"assay per_thousand comparison other starts site country date method review".split())
    return result
