"""Check the public record alone, or rebuild every result with the pinned general tool."""
import argparse
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from compare import CLASS, FILES, UNPHASED, compare, locked
from inputs import (ARCHIVE, BASE, BUDGETS, GRAPHS, HERE, MODES, NEW, OUT, Sources,
                    digest, git, read, records, require, unique)
from rank import STRATEGIES, freeze


def pair(x):
    return x["a"], x["b"]


def local():
    locked(OUT)
    sources = read(OUT/"inputs.tsv")
    require(sources[:len(read(OUT/"rank_inputs.tsv"))] == read(OUT/"rank_inputs.tsv"), "Input order")
    for r in sources:
        if r["repository"] == "jewish-genetics":
            blob = git(HERE, r["revision"], r["file"])
            require(len(blob) == int(r["size_bytes"]) and sha256(blob).hexdigest() == r["sha256"], r["file"])
    people = {r["direct"]: r["person"] for r in records(git(HERE, BASE, NEW+"people.tsv"))
              if r["role"] == "medieval"}
    universe = set(combinations(sorted(people), 2))
    judgments = unique(read(OUT/"judgments.tsv"), pair)
    require(judgments.keys() == universe and len(universe) == 325, "Public pairs")
    require(Counter(r["status"] for r in judgments.values()) ==
            {"unrelated": 321, "close": 2, "through_third": 1, "conflict": 1}, "Method summaries")
    ids = sorted(r["sample_id"] for r in records(git(HERE, BASE, ARCHIVE+"bam_qc_damage.tsv")))
    expected = set(combinations(ids, 2))
    require(len(expected) == 496, "Source panel")
    totals = unique(records(git(HERE, BASE, UNPHASED)), lambda r: tuple(sorted((r["iid1"], r["iid2"]))))
    require(totals.keys() == expected, "Unphased pairs")
    for method, (file, column, delimiter, label) in FILES.items():
        rows = records(git(HERE, BASE, ARCHIVE+file))
        index = unique(rows, lambda x: (tuple(sorted(x[column].split(delimiter))), x["mode"]))
        require(index.keys() == set(product(expected, MODES)), method)
        for (a, b), r in judgments.items():
            require((r["a_source"], r["b_source"]) == (people[a], people[b]), "Wrong assay alias")
            sample = tuple(sorted((people[a], people[b])))
            require(r["unphased_cm"] == totals[sample]["uhmm_sum12"], "Unphased total")
            for mode in MODES:
                source = index[sample, mode]
                require(source[label] == r[method+"_"+mode], "Wrong method call")
                if method == "READv2":
                    require(source["1st_Type"] == r["type_"+mode], "Incorrect relationship subtype")
    requests = unique(read(OUT/"requests.tsv"), lambda r: r["request"])
    history = unique(read(OUT/"history.tsv"), lambda r: r["request"])
    require(requests.keys() == history.keys() and len(history) == 96, "Outstanding review return")
    hashes = {r["file"]: r["sha256"] for r in sources if r["revision"] == BASE}
    for key, r in history.items():
        require(all(r[k] == v for k, v in requests[key].items()), "Request mismatch")
        require(r["source"] == ARCHIVE+FILES[r["method"]][0] and
                r["source_sha256"] == hashes[r["source"]], "Call provenance")
        calls = json.loads(r["calls"])
        require(set(calls) == set(MODES), "Missing mode")
        for mode, call in calls.items():
            actual = judgments[pair(r)][r["method"]+"_"+mode]
            require(call == dict(raw=actual, category=CLASS[actual]), "Incorrect returned label")
    return judgments


def findings(judgments):
    folds = read(OUT/"folds.tsv")
    lists = read(OUT/"rankings.tsv")
    recovery = unique(read(OUT/"recovery.tsv"), lambda x: (x["graph"], x["site"], int(x["budget"]), x["ranking"]))
    require(len(recovery) == 72, "Recovery inventory")
    for g, n, expected in [("original", 69, [13, 12, 15, 19]), ("uniform", 56, [11, 5, 8, 10])]:
        cases = unique((x for x in folds if x["graph"] == g), pair)
        open_pairs = unique((x for x in lists if x["graph"] == g), pair)
        require(len(cases) == n and cases.keys().isdisjoint(open_pairs)
                and cases.keys() | open_pairs.keys() == judgments.keys(), "Fold coverage")
        for k, r in judgments.items():
            require((k in cases) == (r[g] == "linked"), "Supported pair")
            if k in open_pairs:
                require(r[g+"_rank"] == open_pairs[k]["overlap"] and
                        (r[g] == "suggested") == (int(r[g+"_rank"]) > 0), "Review coverage")
        for s, points in zip(STRATEGIES, expected, strict=True):
            require(int(recovery[g, "all", 6, s]["recovered"]) == points, "Primary endpoint")
            for b, site in product(BUDGETS, ("all", "within", "cross")):
                rows = [x for x in cases.values() if site in ("all", x["site"])]
                got = {pair(x) for x in rows if 0 < int(x[s]) <= b}
                direct = {pair(x) for x in rows if 0 < int(x["direct"]) <= b}
                r = recovery[g, site, b, s]
                require([int(r[k]) for k in ("cases", "pool", "short_lists", "recovered", "gained", "lost")] ==
                        [len(rows), 326-n, 0, len(got), len(got-direct), len(direct-got)], "Recovery count")
        hits = [r for r in read(OUT/"intersections.tsv") if r["graph"] == g and r["held"] != "none"]
        require(len(hits) == 3 and {pair(r) for r in hits} ==
                {p for p, x in cases.items() if Decimal(x["matched_cm"]) > 0}, "Locus matches")
        require(all({r["a"], r["b"], r["contact"]} == {"ROQ4", "I13862.AG", "I14738.SG"}
                    and (r["chrom"], r["matched_cm"]) == ("10", "16.3968") for r in hits), "Shared locus")
    require(Counter(r["uniform"] for r in judgments.values() if r["original"] == "linked") ==
            {"linked": 56, "suggested": 9, "no_contact": 4}, "Policy changes")
    timing = unique(read(OUT/"timing.tsv"), pair)
    require(timing.keys() == judgments.keys(), "Timing inventory")
    require(sum(x["outcome"] == "pass" for x in timing.values()) == 43, "Replay passes")
    for column, n in (("contact", 18), ("overlap", 2)):
        require(sum(0 < int(x[column]) < int(x["tested"]) for x in timing.values()
                    if x["outcome"] == "pass") == n, column)
    child = timing["I13869.AG", "I14904.AG"]
    require([child[k] for k in ("tested", "contact", "overlap")] == ["7", "13", "19"], "Erfurt timeline")
    require([(p, r["contact"]) for p, r in timing.items() if r["tested"] == "0" and r["contact"] != "0"]
            == [(("I13864.AG", "I14738.SG"), "21")], "Unreviewed suggestion")


def verify(tool=None):
    findings(local())
    print("Checked 125 hidden pairs, 325 archived judgments, all 96 requested returns and the replay timeline.")
    if tool:
        src = Sources(tool)
        src.load_tool()
        try:
            with TemporaryDirectory() as tmp:
                out = Path(tmp)
                panels = freeze(src, out)
                compare(src, out, panels)
                require({x.name for x in out.iterdir()} == {x.name for x in OUT.iterdir()}, "Output set")
                for f in out.iterdir():
                    require(digest(f) == digest(OUT/f.name), f.name)
        finally:
            src.close()
        print("Every output agrees byte for byte with a rebuild from the registered Git revisions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path)
    verify(parser.parse_args().tool)
