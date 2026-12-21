"""Census of common intervals in the eligible archive after all decisions were fixed."""
from collections import defaultdict
from decimal import Decimal
from itertools import combinations, permutations

from audit import authenticate
from paths import intersection
from replay import Engine
from study import OUT, key, read, require, save


def ratio(row, tv):
    return round((float(row["in_diff"+tv])/int(row["in"+(tv or "_n")])) /
                 (float(row["out_diff"+tv])/int(row["out"+(tv or "_n")])), 6)


def run(out=OUT):
    authenticate(out)
    e = Engine(out)
    direct_rank = {}
    for i in e.med:
        options = sorted((-v[0], v[1], j) for j in e.med
                         if i != j and e.year[i] >= e.year[j] and (v := e.priority(i, 100, i, j)))
        for rank, (_, _, j) in enumerate(options, 1):
            direct_rank[i, j] = rank
    seen = set()
    for r in read(out/"paths.tsv"):
        if r["retained"] == "100" and r["model"] == "expand":
            chain = [r["root"], *r["via"].split(","), r["target"]]
            seen.add(tuple(sorted(chain[-3:])))
    both = defaultdict(list)
    raw = defaultdict(list)
    for x, y in zip(read(out/"check.tsv"), read(out/"audit.tsv"), strict=True):
        require(x["source_row"] == y["source_row"], "same tract")
        if x["result"] == y["result"] == "pass":
            pair = x["a"], x["b"]
            coords = (int(x["chrom"]), Decimal(x["start_cm"]), Decimal(x["end_cm"]))
            both[pair].append(coords)
            raw[pair].append((coords, x, y))

    census, evidence = [], []
    for trio in combinations(e.med, 3):
        mixed = 0 < sum(a.startswith("ROQ") for a in trio) < 3
        edges = list(combinations(trio, 2))
        path = any(e.year[i] >= e.year[j] >= e.year[k] and both[key(i, j)] and both[key(j, k)]
                   for i, j, k in permutations(trio))
        triple = all(both[p] for p in edges)
        spans = intersection(intersection(both[edges[0]], both[edges[1]]), both[edges[2]]) if triple else []
        require((not triple and trio not in seen) or path, "time-eligible trio")
        census.append(dict(mixed=mixed, temporal_path=path, triangle=triple, common=bool(spans),
                           reached=trio in seen, reached_common=bool(spans) and trio in seen))
        for c, x, y in spans:
            for i, j in edges:
                for (ch, a, b), check, audit in raw[i, j]:
                    if c == ch and a <= x and y <= b:
                        row = dict(trio=",".join(trio), mixed=int(mixed), reached=int(trio in seen),
                                   chrom=c, shared_start=x, shared_end=y, shared_cm=y-x, a=i, b=j,
                                   rank_from_a=direct_rank.get((i, j), "NA"),
                                   rank_from_b=direct_rank.get((j, i), "NA"))
                        row.update({k: check[k] for k in ("source_row", "start_cm", "end_cm", "start_bp", "end_bp")})
                        for label, part in [("check", check), ("audit", audit)]:
                            for k in ("in_n", "in_tv", "in_diff", "in_diff_tv", "out_n", "out_tv",
                                      "out_diff", "out_diff_tv"):
                                row[label+"_"+k] = part[k]
                            row[label+"_ratio"] = ratio(part, "")
                            row[label+"_ratio_tv"] = ratio(part, "_tv")
                        evidence.append(row)
    require(len(census) == 2600, "complete census")
    summary = []
    for label, mixed in (("all", None), ("both_sites", True), ("single_site", False)):
        subset = [r for r in census if mixed is None or r["mixed"] == mixed]
        summary.append(dict(group=label, trios=len(subset),
                            **{k: sum(r[k] for r in subset) for k in census[0] if k != "mixed"}))
    save(out, "census", summary)
    save(out, "trios", evidence)


if __name__ == "__main__":
    run()
