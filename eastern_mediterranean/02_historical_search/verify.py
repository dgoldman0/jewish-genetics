"""Audit the compact results without genotypes. Optionally restage the source records."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from collect import HERE, PILOT, PLAN, stage, prior, read, check, sha
from sources import FILES, review
from tabulate import (CODES, FITS, CONTROLS, panel, annotated, by_pair, spans, covers, tables, measured)

OUT = HERE/"outputs"
PREVIOUS = HERE.parent/"01_ottoman_palestine/outputs"


def same(rows, actual, name):
    check([{k: str(v) for k, v in r.items()} for r in rows] == actual, name)


def provenance(anno, method, literature):
    pins = read(OUT/"inputs.tsv")
    check(len({(r["repository"], r["file"]) for r in pins}) == len(pins), "Repeated source")
    source_ids = {r["file"]: r for r in pins}
    for r in pins:
        repo = r["repository"]
        if repo in ("public", "PubMed Central"):
            continue
        if repo == "adna-cross-site-kinship" and not method:
            continue
        data = prior.blob(HERE if repo == "jewish-genetics" else method, r["revision"], r["file"])
        check(len(data) == int(r["size_bytes"]) and sha256(data).hexdigest() == r["sha256"], r["file"])
        if r["accession"] == "design":
            check((HERE/Path(r["file"]).name).read_bytes() == data, "Changed plan")
        if r["file"].startswith(PILOT):
            check((HERE.parents[1]/r["file"]).read_bytes() == data, "Pilot changed")
    check(pins[0]["revision"] == PLAN, "Study design")
    for r in read(HERE.parents[1]/"medieval_jewish_kinship/outputs/inputs.tsv")[:2]:
        check(source_ids[r["dataset_id"]]["sha256"] == r["sha256"], "2M archive")
    for _, filename, _, digest in FILES:
        check(source_ids[filename]["sha256"] == digest, filename)
    if literature:
        manifest, results = review()
        same(manifest, pins[-3:], "Source files")
        same(results, read(OUT/"sveta_ana.tsv"), "Table 4")
    if anno:
        check(method is not None, "Supply --method to restage the census")
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)/"records"
            stage(anno, method, folder)
            staged = read(folder/"inputs.tsv")
            check(staged == pins[:len(staged)], "Restaged sources")
            earlier = {r["id"]: r for r in read(folder/"base"/prior.OLD/"outputs/quality.tsv")}
            for row, saved in zip(read(folder/"census.tsv"), read(OUT/"people.tsv"), strict=True):
                check(all(saved[k] == v for k, v in row.items() if k != "idx" or row["selection"] != "added"),
                      row["id"])
                if row["selection"] == "register":
                    check(all(saved[k] == earlier[row["id"]][k] for k in
                              ("gc", "ac", "gt", "review", "exclude")), "Prior QC")


def maximum(anchor, intervals):
    # Find the maximum overlap of admissible starts for a full 12 cM interval.
    events = Counter()
    for text in intervals:
        for c, a, b in spans(text):
            for k, x, y in spans(anchor):
                lo, hi = max(a, x), min(b, y)-12
                if c == k and lo <= hi:
                    events[c, lo] += 1
                    events[c, hi+Decimal(".01")] -= 1
    best = count = 0
    for loc in sorted(events):
        count += events[loc]
        best = max(best, count)
    return best


def trial(folder, expected, kind):
    replay = read(folder/"replay.tsv")
    check({r["file"] for r in replay} ==
          {n+".tsv" for n in ("inputs", "pairs", "draws", "summary", "method", "tracks")}, "Replay files")
    for r in replay:
        path = folder/r["file"]
        check(r["forward"] == r["reverse"] and
              (r["file"] == "tracks.tsv" and not path.exists() or r["forward"] == sha(path)), path)
    check(read(folder/"method.tsv") == read(PREVIOUS/"stability/method.tsv"), "Stability rules")
    seq = read(folder/"pairs.tsv")
    rows = by_pair(seq)
    check(len(seq) == len(expected) and rows.keys() == expected, f"Segment inventory {folder}")
    draws = defaultdict(dict)
    for d in read(folder/"draws.tsv"):
        k = frozenset((d["id1"], d["id2"]))
        draw = int(d["draw"])
        group = draws[k, d["arm"]]
        check(draw not in group and (d["intervals"] != "none") == (d["joint"] == "1"), "Draw")
        group[draw] = d["intervals"]
    for pair, r in rows.items():
        check(r["study"] == kind and (r["trigger"] == "1") == (kind == "panel"), "Diagnostic separation")
        check((r["baseline"] != "none") == (r["joint"] == "1"), "Baseline")
        if r["joint"] == "0":
            check(r["priority_votes"] == "NA" and r["evidence"] in ("check_identity", "asymmetric", "genome"),
                  "No joint interval")
            continue
        for arm in ("priority", "density"):
            selections = draws.pop((pair, arm))
            check(set(selections) == set(range(1, 21)), "Missing selections")
            votes = int(r[arm+"_votes"])
            check(sum(text != "none" for text in selections.values()) == int(r[arm+"_passes"]), "Passes")
            check(maximum(r["baseline"], selections.values()) == votes, "Peak votes")
            if votes:
                win, = spans(r[arm+"_window"])
                check(win[2]-win[1] == 12 and covers(r["baseline"], win) and
                      sum(covers(text, win) for text in selections.values()) == votes, "Window")
            else:
                check(r[arm+"_window"] == "none", "Unvoted window")
        check(r["evidence"] == ("stable" if int(r["priority_votes"]) >= 11 else "unstable"), "Decision")
    check(not draws, "Unassigned trials")
    return rows


def background(people):
    checks = read(OUT/"background.tsv")
    rows = {r["id"]: r for r in people}
    refs = defaultdict(list)
    for r in read(OUT/"reference_pairs.tsv"):
        refs[r["fit"], r["target"], r["arm"]].append(r)
    leads = {frozenset(("I35010.TW", "I35095.TW")), frozenset(("syr005.SG", "syr013.SG"))}
    blocked = set(annotated(panel(people, "nile"))) | set(CONTROLS) | leads
    review_rows = {(r["fit"], frozenset((r["a"], r["b"]))): r for r in read(OUT/"review.tsv")}
    for r in checks:
        peers = refs.pop((r["fit"], r["target"], r["arm"]), [])
        check(len(peers) == int(r["peers"]) <= 64, "Reference count")
        used = {r["family_a"], r["family_b"]}
        original = review_rows[r["fit"], frozenset((r["a"], r["b"]))]
        check(r["votes"] == original["priority_votes"], "Reference target")
        for ref in peers:
            a, b = ref["family_a"], ref["family_b"]
            check(a != b and a not in used and b not in used and
                  frozenset((ref["a"], ref["b"])) not in blocked, "Reference exclusions")
            used.update((a, b))
            for field in ("country", "site"):
                pair = lambda x: sorted(rows[x[k]][field] for k in ("a", "b"))
                check((pair(r) == pair(ref)) == (ref["same_"+field] == "1"), "Geography")
        ge = sum(int(s["retained_ticks"]) >= int(r["retained_ticks"]) for s in peers)
        check(ge == int(r["at_least_as_long"]) and
              sum(int(s["votes"]) >= 11 for s in peers) == int(r["stable"]), "Reference counts")
        check(all(sum(int(s[k]) for s in peers) == int(r[k]) for k in ("same_country", "same_site")), "Local")
        check((str(round((1+ge)/(1+len(peers)), 8)) if len(peers) >= 6 else "NA") == r["upper_tail"],
              "Reference rank")
    check(not refs and len(checks) == 40, "Matched inventory")
    chromosomes = defaultdict(set)
    for r in read(OUT/"chromosomes.tsv"):
        chromosomes[r["fit"], r["target"], r["markers"]].add(int(r["chrom"]))
    check(len(chromosomes) == 10 and all(c == set(range(1, 23)) for c in chromosomes.values()),
          "Chromosome accounting")


def audit():
    people = read(OUT/"people.tsv")
    check(len(people) == len({r["id"] for r in people}) == 513, "Census")
    first = [r["id"] for r in read(PREVIOUS/"people.tsv") if r["exclude"] == "none"]
    egypt = [r for r in people if r["country"] == "Egypt"]
    check(len(egypt) == 4 and all(r["exclude"] == "date" for r in egypt), "Egyptian coverage")
    check(sum(r["selection"] == "added" for r in people) == 66 and
          all(r["build"] == "GRCh37" for r in people), "Build and expansion")
    prior_stable = set()
    later = []
    for fit, size, count, annotated_count in zip(FITS, (130, 392, 451), (8154, 75319, 99253), (13, 38, 53)):
        base = OUT/fit
        roster = panel(people, fit)
        ids = [r["id"] for r in roster]
        check(len(ids) == size == len({r["master_id"] for r in roster})
              and ids[:len(first)] == first and set(later) <= set(ids), "Nested cohorts")
        later = ids
        check(all(r["release"].lower() == "pass" and int(r["ac"]) and int(r["gt"])
                  and .45 <= float(r["gc"]) < .55 for r in roster), "QC")
        states = read(base/"status.tsv")
        check([r["id"] for r in states] == ids, "Pair order")
        pairs = set()
        totals = Counter()
        for i, r in enumerate(states):
            tail = r["later"]
            if i == size-1:
                check(tail == "-", "Terminal sentinel")
                continue
            check(len(tail) == size-i-1 and set(tail) <= set(CODES.values()), "Status width")
            totals.update(tail)
            pairs.update(frozenset((r["id"], b)) for b, c in zip(ids[i+1:], tail, strict=True) if c == "s")
        check(len(pairs) == count and sum(totals.values()) == size*(size-1)//2, "Pair totals")
        summary, = read(base/"nested/summary.tsv")
        check(all(int(summary[k]) == totals[v] for k, v in CODES.items()), "Shared pair eligibility")
        markers = read(base/"markers.tsv")
        check([int(r["chrom"]) for r in markers] == list(range(1, 23)) and
              all(sum(int(r[k]) for r in markers) == int(summary[k]) for k in ("markers", "transversions"))
              and all(r["typed_floor"] == summary["min_calls"] for r in markers), "Marker counts")
        checks = read(base/"nested/validation.tsv")
        nodes = read(base/"nested/nodes.tsv")
        check(len(checks) == 6 and all(len({r["held"], r["train"], r["validate"]}) == 3 and
              int(r["leaves"]) == sum(n["held"] == r["held"] and n["decision"] != "split" for n in nodes)
              and float(r["adaptive_rmse"]) < float(r["flat_rmse"]) for r in checks), "Validation")
        selected = read(base/"selected.tsv")
        main = {frozenset((r["a"], r["b"])) for r in selected}
        check(len(main) == len(selected) and main <= pairs and
              all(r["selected"] == "1" and r["status"] == "scored" and float(r["z"]) >= 4.43 and
                  float(r["z_tv"]) >= 2 and float(r["ratio"]) <= .95 for r in selected), "Regional triggers")
        combined = by_pair(read(base/"nested/union.tsv"))
        nested = by_pair(read(base/"nested/screen.tsv"))
        check(combined.keys() <= pairs and main == {k for k, r in combined.items() if r["regional"] != "absent"}
              and nested.keys() == {k for k, r in combined.items() if r["nested"] != "absent"}, "Method union")
        check(all((k in nested) == (float(r["z"]) >= 4.43 and float(r["z_tv"]) >= 2 and
                  float(r["adjusted"]) <= .95) and (r["flat_trigger"] == "1" or k in main or k in nested)
                  for k, r in combined.items()), "Nested scores")
        known = set(annotated(roster))
        check(len(known) == annotated_count and known <= pairs, "Annotation coverage")
        additional = (pairs if fit == "late" else known) - combined.keys()
        carry = prior_stable - combined.keys() - additional
        expected = [main, combined.keys()-main, additional] + ([carry] if fit != "late" else [])
        tests = {}
        for path, group, kind in zip(measured(fit), expected, ("panel", "diagnostic", "direct", "repeat")):
            check(not tests.keys() & group, "Duplicate measurement")
            tests.update(trial(base/path, group, kind))
        check(all(tests[k]["evidence"] == combined[k]["regional"] for k in main), "Union decisions")
        for k, label in CONTROLS.items():
            if k <= set(ids):
                check(k in main and tests[k]["evidence"] == ("unstable" if label == "Kulubnarti_brothers"
                      else "stable"), label)
        prior_stable.update(k for k, r in tests.items() if r["evidence"] == "stable")
        if fit == "late":
            check(tests.keys() == pairs, "Direct coverage")
        print(f"{fit}  {size} people, {count} scored, {len(tests)} segment checks, {len(known)} archive pairs")
    background(people)
    for name, rows in tables(OUT).items():
        same(rows, read(OUT/(name+".tsv")), name)
    calls = read(OUT/"review.tsv")
    unlisted = {(r["a"], r["b"]) for r in calls if r["archive_degree"] == r["control"] == "-"
                and r["evidence"] == "stable"}
    check(unlisted == {("I35010.TW", "I35095.TW"), ("syr005.SG", "syr013.SG")}, "Local leads")
    check(all(r["evidence"] != "stable" for r in calls if r["scope"] in ("different_settlements", "east_west")),
          "Distant calls")
    c = read(OUT/"sveta_ana.tsv")
    check(len(c) == 15 and c[1]["table4_row"] == "1117" and c[1]["read_class"] == "Unrelated" and
          [r["late_interval"] for r in c].count("stable") == 2, "Croatian comparison")
    check([int(r["anchor_votes"]) for r in read(OUT/"recurrence.tsv") if r["a"] == "I35010.TW"] ==
          [15, 11, 12], "Fixed Croatian interval")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path)
    parser.add_argument("--anno", type=Path)
    parser.add_argument("--literature", action="store_true")
    args = parser.parse_args()
    provenance(args.anno, args.method, args.literature)
    audit()
    print("Historical search verified.")
