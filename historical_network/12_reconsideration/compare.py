"""Read external judgments only after checking the committed ranking lock."""
import argparse
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from inputs import (ARCHIVE, BUDGETS, GRAPHS, HERE, METHODS, MODES, ORDER, OUT, REPLAY, Sources, digest,
                    git, landscape, read, require, save, unique)
from details import details
from rank import STRATEGIES, linked, locality

FROZEN = "c0b1095d674912d0f3d1e3538634ee2209dff8ed"
UNPHASED = "medieval_jewish_kinship/outputs/stage3a_te32_uhmm_allpairs.tsv"
CLASS = {"First Degree": "first", "Parent-Child": "first", "Second Degree": "second",
         "Third Degree": "third", "Unrelated": "unrelated", "Identical": "identity",
         "IdenticalTwins/SameIndividual": "identity", "Unrelated/Consistent with Third Degree": "ambiguous"}
FILES = {"READv2": ("readv2_results.tsv", "PairIndividuals", ",", "Rel"),
         "KIN": ("kin_official_results.tsv", "Pair", "_._", "Relatedness")}
OUTCOMES = ("close", "through_third", "unrelated", "conflict", "ambiguous", "identity", "missing")


def locked(folder):
    file = folder/"lock.tsv"
    require(git(HERE, FROZEN, "modern_placement/12_reconsideration/outputs/lock.tsv") == file.read_bytes(),
            "Unexpected ranking manifest")
    for row in read(file):
        require(digest(folder/row["file"]) == row["sha256"], row["file"])


def archive(src):
    from genetic_network.model import number
    from genetic_network.reconsider import pair
    inputs = src.rows(ARCHIVE+"inputs.tsv")
    raw = {r["public_dataset"].split("_")[2] for r in inputs if r["public_dataset"].startswith("PRJEB")}
    individuals = unique(src.rows(ARCHIVE+"bam_qc_damage.tsv"), lambda r: r["sample_id"])
    require(raw == individuals.keys() and len(raw) == 32, "Archived assay inventory")
    pairs = set(combinations(sorted(raw), 2))
    require(len(pairs) == 496, "Expected 496 assay pairs")
    calls, hashes = {}, {}
    for method, (name, field, separator, result) in FILES.items():
        data = src.rows(ARCHIVE+name)
        hashes[method] = src.inputs[-1]["sha256"]
        index = unique(data, lambda r: (pair(*r[field].split(separator)), r["mode"]))
        require(index.keys() == set(product(pairs, MODES)), name)
        for (p, mode), r in index.items():
            require(r[result] in CLASS, "Unknown label")
            identity = p == ("I14852.AG", "I14852.AG.TW")
            require((CLASS[r[result]] == "identity") == identity, "Identity control")
            calls[p, method, mode] = r
    totals = unique(src.rows(UNPHASED), lambda x: pair(x["iid1"], x["iid2"]))
    require(totals.keys() == pairs and all(number(r["uhmm_sum12"]) >= 0 for r in totals.values()),
            "Incomplete unphased totals")
    return calls, hashes, totals


def adjudicate(panel, endpoints, calls, hashes, totals):
    from genetic_network.reconsider import evaluate, pair, register, request
    source = pair(*(panel.people[k]["source_id"] for k in endpoints))
    record = dict(a=endpoints[0], b=endpoints[1], site=locality(panel, endpoints),
                  a_source=panel.people[endpoints[0]]["source_id"],
                  b_source=panel.people[endpoints[1]]["source_id"],
                  unphased_cm=totals[source]["uhmm_sum12"])
    returns = []
    for method, (name, _, _, result) in FILES.items():
        values = {}
        for mode in MODES:
            r = calls[source, method, mode]
            raw = r[result]
            values[mode] = dict(category=CLASS[raw], raw=raw)
            record[method+"_"+mode] = raw
            if method == "READv2":
                record["type_"+mode] = r["1st_Type"]
        task = request(panel, endpoints, method, METHODS[method])
        returns.append(dict(task, source=ARCHIVE+name, source_sha256=hashes[method], calls=values))
    status, degree, missing = evaluate(panel, endpoints, METHODS, register(panel, returns))
    require(not missing, "Missing external method")
    return dict(record, status=status, unanimous_degree=degree), returns


def inventory(panels, pairs, measurements, folder):
    from genetic_network.reconsider import review
    ranks = unique(read(folder/"rankings.tsv"), lambda x: (x["graph"], x["a"], x["b"]))
    checks = unique(read(folder/"requests.tsv"), lambda r: r["request"])
    paired, history = {}, []
    for graph, panel in panels.items():
        recorded = []
        for p in pairs:
            result, returns = adjudicate(panel, p, *measurements)
            if graph == "original":
                paired[p] = result
            else:
                require(all(paired[p][k] == v for k, v in result.items()), "Changed judgment")
            rank = ranks.get((graph, *p))
            state = "linked" if not rank else "suggested" if int(rank["overlap"]) else "no_contact"
            require((state == "linked") == (p in linked(panel)), "Pair state")
            paired[p][graph] = state
            paired[p][graph+"_rank"] = int(rank["overlap"]) if rank else 0
            if rank and 0 < int(rank["overlap"]) <= max(BUDGETS):
                recorded.extend(returns)
        tables = review(panel, methods=METHODS, records=recorded, limit=max(BUDGETS))
        require(not tables["requests"][0], "Unfilled request")
        for row in tables["history"][0]:
            expected = checks.pop(row["request"])
            require(expected["graph"] == graph and all(v == expected[k] for k, v in row.items()
                    if k not in ("calls", "source", "source_sha256")), "Misassigned review")
            history.append(dict(graph=graph, rank=expected["rank"], **row))
        for r in tables["suggestions"][0]:
            p = r["a"], r["b"]
            require(r["rank"] == paired[p][graph+"_rank"], "Changed order")
            if r["rank"] <= max(BUDGETS):
                require(r["status"] == paired[p]["status"], "Wrong archived status")
            else:
                require(r["status"] == "missing", "Unexpected evidence")
    require(not checks, "Unexamined request")
    return paired, history


def compare(src, out, panels=None):
    locked(out)
    if panels is None:
        panels, _ = landscape(src)
        src.rows(ORDER, REPLAY)
    require(src.inputs == [dict(r, size_bytes=int(r["size_bytes"])) for r in read(out/"rank_inputs.tsv")],
            "Ranking inputs changed")
    pairs = sorted(combinations(sorted(panels["original"].people), 2))
    paired, history = inventory(panels, pairs, archive(src), out)
    save(out/"judgments.tsv", paired.values())
    save(out/"history.tsv", history)
    reviews = []
    candidates = read(out/"rankings.tsv")
    for g, s, b in product(GRAPHS, STRATEGIES, BUDGETS):
        chosen = [paired[x["a"], x["b"]] for x in candidates if x["graph"] == g and 0 < int(x[s]) <= b]
        counts = Counter(x["status"] for x in chosen)
        reviews.append(dict(graph=g, ranking=s, budget=b, pairs=len(chosen), requests=2*len(chosen),
                            earlier_links=sum(x["original"] == "linked" for x in chosen),
                            **{k: counts[k] for k in OUTCOMES}))
    save(out/"review.tsv", reviews)
    save(out/"inputs.tsv", src.inputs)
    details(panels, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, required=True)
    args = parser.parse_args()
    sources = Sources(args.tool)
    sources.load_tool()
    try:
        compare(sources, OUT)
    finally:
        sources.close()
