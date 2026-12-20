"""Enumerate the complete comparison triangle and ask which recurring segments coincide."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import asin, cos, radians, sin, sqrt

from benchmarking import compare
from survey import OUT, check, table, write

CODES = dict(s="scored", w="scored", t="scored", l="low_overlap", d="damage",
             p="few_peers", u="unstable_prediction", i="iteration_limit")
MEASURES = "ordinary wider joint recurrent same_window automatic missed_ordinary missed_wider ranked_outside".split()


def pair(r):
    return r["a"], r["b"]


def index(name):
    rows = table(name)
    result = {pair(r): r for r in rows}
    check(len(result) == len(rows) and all(a < b for a,b in result), name)
    return result


def ranges(text):
    if text in ("none", "NA"):
        return []
    result = []
    for part in text.split(","):
        c, x, y = part.split(":")
        result.append((int(c), round(100*float(x)), round(100*float(y))))
    return result


def intersect(first, second):
    """Intersect half-open sets of possible starting positions, in hundredths of a cM."""
    return [(c, max(x,u), min(y,v)) for c,x,y in first for d,u,v in second
            if c == d and max(x,u) < min(y,v)]


def first_window(starts):
    if not starts:
        return "none"
    c,x,_ = starts[0]
    return f"{c}:{x/100:.2f}:{(x+1200)/100:.2f}"


def representatives():
    aliases = {r["olv"]: r["st"] for r in table("burials") if r["both"] == "1"}
    aliases["SB606"] = "SB671"
    return aliases


def band(r):
    if r["reason"] != "scored":
        return r["reason"]
    if r["original"] == "check_identity":
        return "identity"
    if r["trigger"] == "1":
        return "ordinary"
    return "wider_only" if r["wider"] == "1" else "direct"


@lru_cache(maxsize=50000)
def apart(lat, lon, lat2, lon2):
    x,y,u,v = map(radians, map(float, (lat,lon,lat2,lon2)))
    h = sin(.5*(x-u))**2 + cos(x)*cos(u)*sin(.5*(y-v))**2
    return 12742*asin(sqrt(h))


def context(p,q):
    country = p["area"] != q["area"]
    if not country and p["locality"] == q["locality"]:
        loc = "same"
    elif "review" in (p["location_check"], q["location_check"]):
        loc = "unresolved"
    else:
        loc = "apart" if apart(p["lat"], p["lon"], q["lat"], q["lon"]) >= 10 else "near"
    if p["date_check"] != "ok" or q["date_check"] != "ok":
        when, gap = "unresolved", "NA"
    else:
        x,y = max(int(p["lo"]),int(q["lo"])), min(int(p["hi"]),int(q["hi"]))
        gap = max(0, x-y-int(y < 0 < x))
        when = ("gap_over_100" if gap > 100 else "gap_1_100" if gap else
                "direct_overlap" if p["basis"] == q["basis"] == "direct" else "other_overlap")
    return loc, when, gap


def classify(p, q):
    if p["anchor"] == q["anchor"] == "none":
        return "background"
    if "none" in (p["anchor"], q["anchor"]):
        return "one_anchor"
    return "same_cemetery" if p["anchor"] == q["anchor"] else "between_cemeteries"


def tests():
    """Keep the combined run and its historical subsets on the same scoring basis."""
    people = {r["master_id"]:r for r in table("people")}
    ids = list(people)
    controls, evidence, starts = map(index, ("controls","evidence","starts"))
    raw = index("raw_identity")
    matched = {k: intersect(ranges(r["priority"]),ranges(r["density"])) for k,r in starts.items()}
    status = table("status")
    check([r["a"] for r in status] == ids[:-1], "triangle rows")
    score = defaultdict(Counter)
    visited = set()
    for i, row in enumerate(status):
        a = row["a"]
        p = people[a]
        for b, code in zip(ids[i+1:], row["later"], strict=True):
            q = people[b]
            key = (a,b)
            r = evidence.get(key)
            control = controls.get(key)
            loc, when, gap = context(p,q)
            group = classify(p,q)
            country = "cross" if p["area"] != q["area"] else "same"
            s,t = sorted((p["selection"], q["selection"]))
            exposure = "review" if loc == "apart" and gap != "NA" and gap <= 100 else "other"
            assay = "same" if p["assay"].lower() == q["assay"].lower() else "different"
            groups = [("survey","all"), ("records",group), ("selection",s+"+"+t),
                      ("location",loc), ("country", country), ("date",when),
                      ("historical",exposure), ("assay",assay),
                      ("archive","listed" if control else "unlisted")]
            if control:
                groups.append(("degree",control["labels"].split("d")[0]))
            if group == "one_anchor":
                groups.append(("external",p["anchor"] if q["anchor"] == "none" else q["anchor"]))
                groups.append(("external_dates",exposure))
            if country == "cross":
                groups.append(("cross_country_dates",exposure))
            if s != "late" and t != "late":
                groups.append(("selection_total","med"))
            if s != "med" and t != "med":
                groups.append(("selection_total","late"))
            if not r and (control or code == "t" or key in starts or key in raw):
                raise ValueError(f"Missing retained evidence {key}")
            results = [CODES[code]]
            if code == "t":
                results.append("ordinary")
            if code in "wt":
                results.append("wider")
            if r:
                visited.add(key)
                check((loc,when,str(gap)) == (r["location"],r["dates"],r["gap_years"]), key)
                check(r["reason"] == CODES[code] and int(r["trigger"]) == (code == "t")
                      and int(r["wider"]) == (code in "wt"), key)
                check(r["control"] == (control["labels"] if control else "none"), key)
                if key in raw:
                    results.append("identity")
                if r["joint"] == "1":
                    results.append("joint")
                    if int(r["votes"]) >= 11:
                        results.append("recurrent")
                        if matched[key]:
                            results.append("same_window")
                        if code != "t":
                            results.append("missed_ordinary")
                        if code == "s":
                            results.append("missed_wider")
                            if r["exceptional"] == "1":
                                results.append("ranked_outside")
                        if r["automatic"] == "1":
                            results.append("automatic")
            for factor in groups:
                counts = score[factor]
                counts["possible"] += 1
                for key2 in results:
                    counts[key2] += 1
    check(visited == set(evidence), "triangle coverage")
    fields = ["possible", *dict.fromkeys(CODES.values()), "identity", *MEASURES]
    return [dict(category=g, subset=v, **{k:c[k] for k in fields}) for (g,v),c in sorted(score.items())]


def graph(out):
    people = {r["master_id"]:r for r in table("people")}
    aliases = representatives()
    raw = index("raw_identity")
    edges = index("evidence")
    starts = index("starts")
    prior = {pair(r) for r in table("previous") if r["included"] == "1"}
    eastern = {pair(r) for r in table("earlier") if r["included"] == "1"}
    belgian = {pair(r) for r in table("sint") if r["included"] == "1"}
    documented = set(index("supplement"))
    links, paths = [], []
    adjacent = defaultdict(dict)
    for (a,b),s in starts.items():
        priority, density = ranges(s["priority"]), ranges(s["density"])
        if not priority or (a,b) in raw:
            continue
        u,v = sorted((aliases.get(a,a), aliases.get(b,b)))
        check(u != v, (a,b))
        both = intersect(priority, density)
        p,q = people[a], people[b]
        r = edges[a,b]
        flags = []
        if r["location"] == "apart" and r["gap_years"] != "NA" and int(r["gap_years"]) <= 100:
            flags.append("historical")
        if r["relative_date"] == "1":
            flags.append("relative_date")
        if r["dates"] == "unresolved":
            flags.append("date_conflict")
        if "wrong bam" in p["warning"]+q["warning"]:
            flags.append("file_warning")
        if a in aliases or b in aliases or a in aliases.values() or b in aliases.values():
            flags.append("repeated")
        links.append(dict(a=a, b=b, representative_a=u, representative_b=v, group=classify(p,q),
                          site_a=p["locality"], site_b=q["locality"], area_a=p["area"], area_b=q["area"],
                          assay_a=p["assay"], assay_b=q["assay"], km=r["km"], gap=r["gap_years"],
                          control=r["control"], prior=int((a,b) in prior), eastern=int((a,b) in eastern),
                          sint=int((a,b) in belgian), supplement=int((a,b) in documented),
                          flags=",".join(flags) or "none", route=band(r),
                          votes=r["votes"], window=r["window"], density_votes=r["density_votes"],
                          same_window=first_window(both),
                          shared_chromosomes=",".join(map(str,sorted({c for c,x,y in both}))) or "none",
                          qualifying_cm=r["total_cm"],
                          rank=r["rank"], automatic=r["automatic"]))
        adjacent[a][b] = adjacent[b][a] = (priority,both)
    write(out/"recurring.tsv", links)
    # Require the same measured middle record. Never splice two assays to construct a path.
    for center, neighbors in sorted(adjacent.items()):
        for a,b in combinations(sorted(neighbors),2):
            nodes = (a,center,b)
            if len({aliases.get(x,x) for x in nodes}) < 3:
                continue
            hits = [intersect(neighbors[a][i], neighbors[b][i]) for i in (0,1)]
            third = adjacent[a].get(b, ([],[]))
            triangle = [intersect(hits[i], third[i]) for i in (0,1)]
            paths.append(dict(a=a, middle=center, b=b, anchors=sum(people[x]["anchor"] != "none" for x in nodes),
                              sites=len({(people[x]["area"],people[x]["locality"]) for x in nodes}),
                              direct=int(bool(third[0])), common=first_window(hits[0]),
                              count_matched=first_window(hits[1]), triangle=first_window(triangle[0]),
                              triangle_matched=first_window(triangle[1])))
    write(out/"paths.tsv", paths, "a middle b anchors sites direct common count_matched triangle triangle_matched".split())


def checks(out):
    evidence = index("evidence")
    results = []
    for source in ("previous", "controls", "earlier", "sint", "supplement"):
        for i, row in enumerate(table(source), 2):
            a,b = pair(row)
            included = row.get("included","1") == "1"
            r = evidence[a,b] if included else {}
            results.append(dict(source=source, line=i, a=a,b=b, archive=r.get("control","NA"),
                                route=band(r) if included else "absent", original=r.get("original","NA"),
                                joint=r.get("joint","NA"), votes=r.get("votes","NA"),
                                recurrent=int(int(r.get("votes","NA").replace("NA","0")) >= 11),
                                automatic=r.get("automatic","NA")))
    write(out/"comparisons.tsv", results)
    starts = index("starts")
    repeated = []
    for k, r in index("wide").items():
        e = evidence[k]
        same = {}
        for arm in ("priority","density"):
            found = False
            for c,x,y in ranges(r["old_window"]):
                check(y-x == 1200, "old 12 cM window")
                found = any(c == d and u <= x < v for d,u,v in ranges(starts.get(k,{}).get(arm,"none")))
            same[arm] = int(found) if r["earlier"] == "stable" else "NA"
        repeated.append(dict(**r, route=band(e), votes=e["votes"], window=e["window"],
                             recurrent=int(bool(ranges(starts.get(k,{}).get("priority","none")))),
                             automatic=e["automatic"], **same))
    write(out/"window_comparison.tsv", repeated)


def main(out=OUT):
    write(out/"summary.tsv", tests())
    graph(out)
    checks(out)
    compare(out)


if __name__ == "__main__":
    main()
