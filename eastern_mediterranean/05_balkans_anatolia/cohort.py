"""Define the comparison set and the western positions without seeing new scores."""
from collections import defaultdict
from itertools import product

from prepare import check, rows

REGIONS = ("Balkans", "Anatolia")
ARMS = ("mixed", "tv", *REGIONS)


def key(a, b):
    return tuple(sorted((a, b)))


def ids(row):
    return row["id1"], row["id2"]


def spans(raw):
    if raw in ("none", "untested"):
        return []
    return [(int(c), float(x), float(y)) for c, x, y in
            (s.split(":") for s in raw.split(","))]


def intersect(left, right):
    return [(c, max(a, x), min(b, y)) for c, a, b in left for d, x, y in right
            if c == d and max(a, x) < min(b, y)]


def overlap(*groups):
    current, *rest = groups
    for group in rest:
        current = intersect(current, group)
    return max((b-a for _, a, b in current), default=0.)


def western(west):
    regional = {key(*ids(r)): spans(r["intervals"]) for r in rows(west/"short_checks.tsv")
                if r["arm"] == "regional"}
    links = defaultdict(list)
    for r in rows(west/"intervals.tsv"):
        if float(r["alternative_cm"]) < 8:
            continue
        w, e = r["west"], r["east"]
        v = (int(r["chrom"]), float(r["start"]), float(r["end"]))
        hit, = [x for x in intersect([v], regional[key(w, e)]) if x[2]-x[1] >= 8]
        check(hit[2]-hit[1] == float(r["alternative_cm"]), (w, e))
        links[e].append((w, hit))
    check(len({(w, e) for e in links for w, _ in links[e]}) ==
          sum(map(len, links.values())) == 54, "Western links")
    return links


def roster(prior, west):
    links = western(west)
    fam = {r["id"]: r["family"] for r in rows(west/"families.tsv")}
    meta = {r["id"]: r for r in rows(prior/"people.tsv") if r["id"] in fam}
    check(len(meta) == len(fam) == 392, "Historical panel")
    for r in rows(west/"intervals.tsv"):
        if float(r["alternative_cm"]) < 8:
            continue
        e = meta[r["east"]]
        check((e["region"], e["site"].split(" (")[0], e["full_date"], e["assay"], e["review"]) ==
              tuple(r[k] for k in ("region", "eastern_site", "east_date", "east_assay", "east_review")), e["id"])
    groups = [sorted(e for e in links if meta[e]["region"] == g) for g in REGIONS]
    check(list(map(len, groups)) == [39, 10] and len(links) == 49, "Regional membership")
    check(len({meta[i]["master_id"] for i in links}) == 49, "Duplicate people")
    check(all(meta[i]["build"] == "GRCh37" and meta[i]["exclude"] == "none" for i in links),
          "Public release eligibility")
    pairs = list(product(*groups))
    controls = {ids(r): r["control"] for r in rows(west/"controls.tsv")}
    status = rows(prior/"wide/status.tsv")
    order = {r["id"]: i for i, r in enumerate(status)}
    check(len(controls) == 5 and list(order) == list(fam), "Control count or panel order")
    for a, b in [*pairs, *controls]:
        i, j = sorted((order[a], order[b]))
        check(status[i]["later"][j-i-1] == "s", (a, b))
    return pairs, controls, links, fam, meta


def windows(pairs, links):
    common = {}
    for b, a in pairs:
        for (w, x), (v, y) in product(links[b], links[a]):
            for c, low, high in intersect([x], [y]):
                check((b, a) not in common and w != v, (b, a))
                common[b, a] = (c, low, high)
    check(common == {("I15555.AG", "I20571.AG"): (10, 111.5, 127.5),
                     ("I32299.TW", "I20571.AG"): (10, 115.5, 130.)}, "Fixed intersections")
    return common


def references(west):
    refs = rows(west/"short_references.tsv")
    pools = {g: [r["id"] for r in refs if r["kind"] == "regional" and r["region"] == g] for g in REGIONS}
    check(all(len(v) == 45 for v in pools.values()), "Regional representatives")
    pools["mixed"] = [k for g in REGIONS for k in pools[g][:22]]
    return pools
