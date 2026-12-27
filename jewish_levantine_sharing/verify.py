"""Check public evidence, denominators and the reported decisions without raw genomes."""
import csv
from collections import Counter, defaultdict
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    with path.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    need(rows and all(None not in r and None not in r.values() for r in rows), path)
    return rows


def tab(name):
    return read(OUT/(name+".tsv"))


def index(name, *fields):
    rows = tab(name)
    result = {tuple(r[k] for k in fields): r for r in rows}
    need(len(rows) == len(result), "Duplicate key in "+name)
    return result


def total(rows, key):
    return sum(int(r[key]) for r in rows)


def frozen():
    expected = {r["file"]: r["sha256"] for r in read(HERE/"checksums.tsv")}
    need(set(expected) == {p.name for p in OUT.glob("*.tsv")}, "Changed public file set")
    for name, digest in expected.items():
        need(hashlib.sha256((OUT/name).read_bytes()).hexdigest() == digest, name)
        read(OUT/name)
    inputs = index("inputs", "sha256")
    for (h,), r in inputs.items():
        need(len(h) == 64 and int(h, 16) and int(r["bytes"]) > 0, "Source hash")
        p = HERE.parent/r["source"]
        if r["source"].startswith(("historical_network/", "medieval_", "modern_placement/",
                                   "eastern_mediterranean/")):
            need(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest() == h, r["source"])
    for k in ("backward_inputs", "peer_inputs"):
        need(all((r["sha256"],) in inputs for r in tab(k)), k)
    print(f"{len(expected)} compact tables and {len(inputs)} unique input hashes checked.")


def short():
    t = index("intervals", "test")
    roots = [r for r in t.values() if r["set"] == "core"]
    need(len(roots) == 17 and len({r["locus"] for r in roots}) == 8, "Frozen templates")
    nested = [r for r in t.values() if r["set"] == "nested"]
    need(len(nested) == 8 and len({r["nominee"] for r in nested}) == 8, "Containments")
    need(Counter(r["grid"] for r in tab("modern")) == dict(AA=487, BB=467, DG=159), "Modern roster")
    need(total(tab("array_alignment"), "identical_calls") == 1449*125222, "Behar alignment")
    need(total(tab("bray_alignment"), "identical") == 467*95988, "Bray alignment")
    need(total(tab("bray_alignment"), "unfiltered_union") == 255937, "Array union")
    need(total(tab("polarity"), "tv_discordant") == 0, "Short-interval allele polarity")
    valid = {}
    for r in tab("templates"):
        passed = all(int(r["forced"+k]) >= 32 and int(r["bad"+k])*40 <= int(r["joint"+k]) for k in "12")
        need(passed == bool(int(r["template_ok"])), "Template status")
        valid[r["test"]] = passed
    scores = index("candidates", "test", "grid", "person")
    members = defaultdict(set)
    for s in list(scores.values())+tab("bray_leads"):
        ok = valid[s["test"]] and all(int(s["n"+k]) >= 25 and int(s["tv"+k]) >= 5 for k in "12")
        split = ok and all(float(s["z"+k]) >= 2.5 and float(s["ztv"+k]) > 0 for k in "12")
        low = (int(s["called"])*10 >= int(s["available"])*9 and int(s["conflicts"]) <= 1
               and int(s["tv_conflicts"]) == 0)
        need([int(s[k]) for k in ("eligible", "split", "low", "strict")] ==
             [ok, split, low, split and low], "Split replication and strict gate")
        if "grid" in s and s["test"] <= "T17":
            for key in ("strict", "split"):
                if int(s[key]):
                    members[t[s["test"],]["locus"], s["grid"], key].add(s["person"])
    for r in tab("core_summary"):
        for key in ("strict", "split"):
            need(int(r[key]) == len(members[r["locus"], r["grid"], key]), "Core deduplication")
        for key in ("total", "eligible", "split", "strict"):
            need(int(r[key]) == total([p for p in tab("populations")
                                        if p["locus"] == r["locus"] and p["grid"] == r["grid"]], key),
                 "Population totals")
    overlaps = [scores[r["test"], "AA", r["nominee"]] for r in nested]
    need(total(overlaps, "eligible") == 4 and total(overlaps, "strict") == 0, "Eight nested matches")
    need(total(tab("calibration"), "thin_strict") == 6 and total(tab("calibration"), "contradicted") == 5,
         "Sparse-grid challenge")
    need([int(r["strict"]) for r in scores.values() if r["test"] >= "T26"] == [1, 1, 1, 0],
         "Known positive and opposite-copy controls")
    by = defaultdict(list)
    for r in tab("phase"):
        by[r["test"], r["person"]].append(r)
    need(len(by) == 130 and all(len(v) == 2 for v in by.values()), "Phase orientations")
    need(not any(all(int(p["eligible"]) and p["pooled"] == p["tv"] == "continuous" for p in v)
                 for v in by.values()), "No confirmed continuous phase")
    need({r["person"] for r in tab("bray_leads") if r["test"] == "T17" and r["strict"] == "1"}
         == {"B0324", "B0418", "B0462"}, "Full-grid candidates")
    held = index("withheld", "test", "people")["T17", "B0418,B0462"]
    counts = index("copy_counts", "test", "first", "second")["T17", "B0418", "B0462"]
    need((int(held["called"]), int(held["conflict"]), int(held["with_history"]),
          int(held["conflicts_with_history"])) == (776, 0, 92, 0), "Withheld markers")
    need(int(counts["joint"]) == 177 and counts["conflicts"] == "0", "Four-person sites")
    need(all(r["low"] == "0" for r in tab("european_controls")), "European comparison")
    print("Eight fixed cores, eight nested intervals, controls and withheld-site checks reconciled.")


def backward():
    people = {r["genetic_id"]: r for r in tab("strata")}
    need(len(people) == len(index("samples", "graph_id")) == 42, "Historical roster")
    need(all(r["build"] == "GRCh37" and r["full_date"] and r["assay"] for r in tab("samples")), "Registers")
    need(all(int(r["adequate_windows"]) > 0 or people[r["sample"]]["group"] == "lower_west"
             for r in tab("historical_coverage")), "Main sample coverage")
    need(all(r["prior"] == r["current"] == r["identical"] for r in tab("replay")), "Frozen starts")
    need(total(tab("replay"), "identical") == 8158+26052, "Replayed windows")
    need({"SB604.SG", "SB676.SG"} <= {r["person"] for r in tab("control")}, "Norwich replay")
    starts, direct = defaultdict(set), index("entries", "seed", "person")
    for (seed, person), r in direct.items():
        starts[seed].add(person)
        need(r["kept"] == "1" and float(r["minimum_z"]) >= 2.5 and float(r["minimum_tv_z"]) > 0,
             "Direct thresholds")
    need((len(direct), len(starts)) == (2258, 2075), "Direct totals")
    need(total(tab("grids"), "starts") == total(tab("denominators"), "starts") == 40001, "Modern windows")
    need(total(tab("callable"), "starts") == 40001*42 and total(tab("callable"), "callable") == 1475237,
         "Testable comparisons")
    need(total(tab("callable"), "entries") == total(tab("reach"), "entries") == len(direct), "Coverage totals")
    duplicates = {r["b"]: r["a"] for r in tab("duplicates")}
    need(len(duplicates) == len(set(duplicates.values())) == 128, "Cross-platform duplicate flags")
    def key(row):
        return (*sorted(duplicates.get(row[k], row[k]) for k in ("profile", "partner")), row["window"])
    need(len({key(r) for r in direct.values()}) == total(tab("deduplicated"), "distinct_with_hit") == 1966,
         "Repeated entries")
    primary = {seed for seed, names in starts.items()
               if {"Levant", "Medieval_Jewish"} <= {people[p]["group"] for p in names}}
    selected = [r for r in tab("comparisons") if r["category"] == "primary"]
    need(len(primary) == 13 and primary == {r["seed"] for r in selected}
         and len({key(r) for r in selected}) == 12, "Cross-group starts")
    opportunities = tab("opportunities")
    for r in opportunities:
        need((r["seed"], r["origin"]) in direct and
             int(people[r["target"]]["late_ce"]) < int(people[r["origin"]]["early_ce"]), "Strict ordering")
        passed = int(r["n"]) >= 100 and int(r["tv"]) >= 20 and float(r["z"]) >= 3 and float(r["ztv"]) >= 2
        if passed:
            passed = all(float(r[k]) > 0 for k in ("left_z", "right_z", "gain", "tv_gain"))
        need(passed == (r["result"] == "passed"), "Off-array gate")
    ext = tab("extensions")
    need({(r["seed"], r["origin"], r["target"]) for r in opportunities if r["result"] == "passed"} ==
         {(r["seed"], r["origin"], r["target"]) for r in ext}, "Passing extensions")
    need((len(opportunities), len(ext), total(ext, "already")) == (237, 32, 30), "Backward counts")
    new = [r for r in ext if r["already"] == "0"]
    need({r["target"] for r in new} == {"SI-45.SG", "syr013.SG"}, "New targets")
    match = ("period", "country", "site", "assay", "coverage")
    def reason(r):
        peer = [p for p in people.values() if all(p[k] == people[r["origin"]][k] for k in match)]
        if len(peer) < 5:
            return "small_block"
        return "incompatible" if int(people[r["target"]]["late_ce"]) >= min(int(p["early_ce"]) for p in peer) else "eligible"
    scope = tab("exchange_scope")[0]
    reasons = Counter(reason(r) for r in opportunities if r["already"] == "0")
    need(reasons == {k: int(scope[k]) for k in ("eligible", "incompatible", "small_block")}
         and scope["draws"] == "999" and scope["seed"] == "1347", "Exchange blocks")
    need(all(reason(r) != "eligible" for r in new) and tab("exchange")[0]["passed"] == "0", "No supported extension")
    paths = tab("paths")
    for r in paths:
        need((r["seed"], r["origin"]) in direct and float(r["end_cm"])-float(r["start_cm"]) >= 4-1e-7,
             "Measured interval")
    for r in tab("routes"):
        need(int(r["paths"]) == sum((p["network"], p["rule"]) == (r["network"], r["rule"]) for p in paths),
             "Traversal totals")
    candidates = {r["id"] for r in tab("peer_candidates") if r["exclude"] == "none"}
    need(len(candidates) == 653 and not set(people) & candidates, "Peer pool")
    need(all(r["peer_id"] in candidates for r in tab("peers")), "Peer provenance")
    for r in tab("tracts"):
        if r["source"] != "manual_window":
            continue
        control = {r["a"], r["b"]} in ({"SB604.SG", "SB676.SG"}, {"ROQ2", "SB676.SG"})
        need(r["null_n_all"] == r["null_n_tv"] == "135", "Peer counts")
        need(control == (r["null_le_pair_all"] == r["null_le_pair_tv"] == "0"), "Peer comparison")
    for r in tab("comparisons"):
        rows = [p for p in tab("consistency") if p["seed"] == r["seed"]]
        need(len(rows) == 3 and rows[-1]["half"] == "all", "Quartet coverage")
        for k in list(rows[0])[2:]:
            need(total(rows[:2], k) == int(rows[-1][k]), "Half totals")
        if r["category"] in ("new", "primary"):
            need(int(rows[-1]["hist_tv_bad"]) > 0, "Direct historical transversion conflicts")
    print("40,001 starts, 2,258 direct entries, measured routes, 237 earlier comparisons and peer checks reconciled.")


if __name__ == "__main__":
    frozen()
    short()
    backward()
