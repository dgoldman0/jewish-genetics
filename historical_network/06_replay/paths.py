"""After the replay, intersect audited tracts and check each indirect endpoint directly."""
from collections import defaultdict
from decimal import Decimal
from itertools import pairwise

from audit import authenticate
from study import OUT, key, read, require, save


def intersection(left, right):
    return sorted({(c, max(x, u), min(y, v)) for c, x, y in left for d, u, v in right
                   if c == d and min(y, v) - max(x, u) >= 4})


def spans(items):
    return ",".join(f"{c}:{x}-{y}" for c, x, y in items) or "none"


def run(out=OUT):
    authenticate(out)
    supported = defaultdict(list)
    for x, y in zip(read(out/"check.tsv"), read(out/"audit.tsv"), strict=True):
        require(x["source_row"] == y["source_row"], "corresponding archived segments")
        if x["result"] == y["result"] == "pass":
            supported[x["a"], x["b"]].append((int(x["chrom"]), Decimal(x["start_cm"]), Decimal(x["end_cm"])))
    direct = {(p["a"], p["b"]): p for p in read(out/"pairs.tsv")}
    paths = defaultdict(dict)
    rows = []
    for x in read(out/"audit_log.tsv"):
        if x["linked"] != "1":
            continue
        root, a, b = x["root"], x["origin"], x["target"]
        d, m = x["retained"], x["model"]
        known = paths[root, d, m]
        chain = ((root,) if root == a else known[a]) + (b,)
        require(len(chain) == int(x["depth"])+1 and b not in known, "audited route")
        known[b] = chain
        if len(chain) == 2:
            continue
        steps = [supported[key(i, j)] for i, j in pairwise(chain)]
        require(all(steps), "audit missing on path")
        common = steps[0]
        for segment_list in steps[1:]:
            common = intersection(common, segment_list)
        end = key(root, b)
        final = intersection(common, supported[end])
        r = direct[end]
        require(bool(supported[end]) == (r["audit"] == "pass"), "endpoint audit")
        rows.append(dict(retained=d, model=m, root=root, via=",".join(chain[1:-1]), target=b,
                         depth=x["depth"], endpoint_check=r["check"], endpoint_audit=r["audit"],
                         any_tract=int(r["check"] != "no_tract"), direct_hit=int(bool(supported[end])),
                         common=int(bool(common)), including_endpoints=int(bool(final)),
                         steps_cm="|".join(map(spans, steps)), common_cm=spans(common),
                         endpoints_cm=spans(supported[end]), including_endpoints_cm=spans(final)))
    save(out, "paths", rows)
    summary = []
    for d, m in dict.fromkeys((x["retained"], x["model"]) for x in rows):
        group = [x for x in rows if (x["retained"], x["model"]) == (d, m)]
        def count(test):
            return len({key(x["root"], x["target"]) for x in group if test is None or x[test]})
        entry = dict(retained=d, model=m, indirect=len(group), distinct_pairs=count(None))
        for k in ("any_tract", "direct_hit", "common", "including_endpoints"):
            entry[k] = sum(x[k] for x in group)
            entry[k+"_pairs"] = count(k)
        summary.append(entry)
    save(out, "continuity", summary)


if __name__ == "__main__":
    run()
