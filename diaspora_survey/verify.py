"""Verify the deposited public records with Python 3.11+. No genotype matrix is needed."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import tempfile
from time import monotonic

import benchmarking
import dates
import sint
import summarize as report
import survey
from survey import ROOT, OUT, check, sha, table
from summarize import pair, index, ranges, representatives


def inputs():
    pinned = set()
    for r in table("inputs"):
        check(len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0, r["file"])
        if r["repository"] == "jewish-genetics":
            local = r["revision"] == "deposited"
            path = (ROOT if local else ROOT.parent)/r["file"]
            check(path.stat().st_size == int(r["size_bytes"]) and sha(path) == r["sha256"], path)
            if local:
                pinned.add(r["file"])
    check(pinned == {f.name for f in ROOT.glob("*.py")}, "local script roster")
    for r in (*sint.inputs(), *dates.inputs()):
        check({k: str(v) for k,v in r.items()} in table("inputs"), r["file"])
    p = table("people")
    selected = sorted((r["master_id"],r["genetic_id"],part) for r,q,part in survey.cohort())
    check([(r["master_id"],r["genetic_id"],r["selection"]) for r in p] == selected, "roster")
    check(len(set(r["genetic_id"] for r in p)) == len(set(r["master_id"] for r in p)) == 2042, "size")
    check(Counter(r["selection"] for r in p) == dict(both=232, med=835, late=975), "scope")
    check(Counter(r["anchor"] for r in p) == dict(none=2002, Erfurt=31, Tarrega=7, Norwich=2), "anchors")
    check(len(index("controls")) == 159 and len(index("previous")) == 10, "comparison sets")
    for r in p:
        check(r["build"] == "GRCh37" and r["release"].lower() == "pass" and
              int(r["snps1240k"]) >= 15000 and .45 <= float(r["gc"]) < .55, r["master_id"])
        if r["date_check"] == "ok":
            check(int(r["lo"]) <= float(r["year"]) <= int(r["hi"]), r["master_id"])
    audit, = table("alignment")
    check((audit["markers"], audit["common"], audit["matching_cells"], audit["anchor_overlap"],
           audit["mismatch"], audit["correlation"]) ==
          ("1243531", "1145078", str(len(p)*1145078), "248045", "0.15489", "0.5083"), "panel audit")


def identical(directory, names):
    for name in names:
        path = name+".tsv"
        check((directory/path).read_bytes() == (OUT/path).read_bytes(), path)


def full_sources(repo, metadata):
    # Reconstruct in a temporary output directory, retaining the pinned input manifest.
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        survey.stage(repo.resolve(), out=out)
        survey.build(*metadata, out=out)
        sint.audit(out)
        dates.audit(out)
        benchmarking.benchmarks(out)
        identical(out, ("inputs people previous earlier wide controls burials sint dates supplement hungary "
                        "reference_runs reference_fits").split())


def model():
    audit, = table("alignment")
    source = {r["input_id"]:r["sha256"] for r in table("panels")}
    check(source["all.npz"] == audit["matrix_sha256"] and source["all.tsv"] == audit["roster_sha256"],
          "panel source")
    check(source[survey.SNP] == next(r["sha256"] for r in table("inputs") if r["file"] == survey.SNP),
          "map source")
    check(table("validation") == [dict(panel="all", **r) for r in table("fit")], "held-out validation")
    totals, paths = defaultdict(float), defaultdict(set)
    for r in table("members"):
        h = int(r["held"])
        totals[h,int(r["idx"])] += float(r["weight"])
        paths[h].add(r["path"])
    check(len(totals) == 2042*3 and all(abs(v-1)<1.e-7 for v in totals.values()), "membership mass")
    for r in table("fit"):
        h = int(r["held"])
        check(len(paths[h]) == int(r["leaves"]) and {h,int(r["train"]),int(r["validate"])} == {0,1,2},
              "rotations")
    for r in table("regional"):
        check((int(r["chrom"])-1)%3 == int(r["held"]) and
              0 <= int(r["supported"]) <= int(r["evaluated"]), "regional windows")
    flags = index("raw_identity")
    global_review = index("identity")
    check(set(global_review) == {pair(r) for r in flags.values() if r["global_flag"] == "1"},
          "identity review coverage")
    for k,r in global_review.items():
        check(float(r["ratio"]) < .62 and float(r["overlap"]) >= 3000 and float(r["tv"]) >= 600
              and len(r["profile"].split(",")) == 22, k)
    check({tuple(sorted(k)) for k in representatives().items()} == set(global_review), "reviewed aliases")
    check(sum(int(r["different_cells"]) == 0 for r in flags.values()) == 6, "identical full panels")


def intervals(text):
    spans = ranges(text)
    end = (0,0)
    for c,x,y in spans:
        check(1 <= c <= 22 and (c,x) >= end and y > x, "disjoint ordered spans")
        end = (c,y)
    return spans


def support(r,s):
    base = intervals(r["intervals"])
    lengths = [y-x for c,x,y in base]
    check(min(lengths) >= 1200 and sum(lengths) == round(100*float(r["total_cm"])) and
          max(lengths) == round(100*float(r["longest_cm"])), pair(r))
    for arm, prefix in (("priority",""),("density","density_")):
        starts = intervals(s[arm])
        votes = int(r[prefix+"votes"])
        window = intervals(r[prefix+"window"])
        check(0 <= votes <= 20 and len(window) == int(votes > 0) and bool(starts) == (votes >= 11), pair(r))
        for c,x,y in starts:
            check(any(c == d and u <= x and y-1+1200 <= v for d,u,v in base), "start outside segment")
        for c,x,y in window:
            check(y-x == 1200 and any(c == d and u <= x and y <= v for d,u,v in base), "winning window")
            if starts:
                check(any(c == d and u <= x < v for d,u,v in starts), "winning start")
    check(0 <= int(r["retained_ticks"]) <= 20*sum(lengths), "retained length")


def segment_tests():
    families = {r["master_id"]:r["inferred"] for r in table("families")}
    positions = {r["master_id"]:i for i,r in enumerate(table("people"))}
    triangle = {r["a"]:r["later"] for r in table("status")}
    evidence, starts, peers, profiles = map(index, ("evidence","starts","references","profiles"))
    joint = {k for k,r in evidence.items() if r["joint"] == "1"}
    flagged = {k for k,r in evidence.items() if r["original"] == "check_identity"}
    check(set(families) == set(positions), "inferred components")
    check(joint == set(starts) == set(peers) and set(profiles) == joint | flagged, "replays")
    check(flagged == {pair(r) for r in table("raw_identity") if r["segment_flag"] == "1"}, "identity flags")
    check(all(len(r["ratios"].split(",")) == 22 for r in profiles.values()), "chromosome reports")
    for k,r in evidence.items():
        if r["reason"] == "scored":
            check(int(r["overlap"]) >= 3000 and int(r["tv"]) >= 600, k)
        if k not in joint:
            check(r["automatic"] == r["exceptional"] == "0", k)
            continue
        support(r, starts[k])
        comps = peers[k]["comparisons"]
        used = {families[m] for m in k}
        values = []
        for entry in ([] if comps == "none" else comps.split("|")):
            x,y,score = entry.split(",")
            check(positions[x] < positions[y] and triangle[x][positions[y]-positions[x]-1] in "swt",
                  "reference eligibility")
            check((x,y) not in flagged and int(score) >= 0, "reference quality")
            check(int(score) == (int(evidence[x,y]["retained_ticks"]) if (x,y) in joint else 0),
                  "reference length")
            for m in (x,y):
                check(families[m] not in used, "family reuse")
                used.add(families[m])
            values.append(int(score))
        n = len(values)
        ge = sum(v >= int(r["retained_ticks"]) for v in values)
        check(n == int(r["peers"]) <= 64 and ge == int(r["ge"]), k)
        check(r["rank"] == (str(round((1+ge)/(1+n),8)) if n >= 6 else "NA"), k)
        exceptional = int(r["votes"]) >= 11 and n >= 19 and 20*(1+ge) <= 1+n
        check(int(r["exceptional"]) == exceptional and
              int(r["automatic"]) == (exceptional and r["wider"] == "1"), k)


def coverage():
    run, = table("setup")
    n = int(run["measured"])
    check(n == int(run["scored"]) and run["sampled"] == "50000", "all scorable pairs")
    check(int(run["inferred_families"]) == len({r["inferred"] for r in table("families")}), "families")
    replay = table("replay")
    check(len(replay) == 9, "export count")
    for r in replay:
        f = OUT/r["file"]
        check(sha(f) == r["sha256"] and f.stat().st_size == int(r["size_bytes"]), f)
    blocks = table("blocks")
    check(sum(int(r["count"]) for r in blocks) == n, "block measurements")
    for j,r in enumerate(blocks):
        check(int(r["first"]) == 1000*j and int(r["count"]) == min(1000,n-1000*j)
              and len(r["sha256"]) == 64, "block schedule")
    monitor = table("monitor")
    check(monitor[-1]["state"] == "0" and int(monitor[-1]["blocks"]) == len(blocks), "completion")
    times = {r["stage"]:float(r["seconds"]) for r in table("duration")}
    check(sum(times.values()) <= 2*times["run"]+.1 and times["run"] <= float(monitor[-1]["seconds"])+.1,
          "scan times")
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        report.main(out)
        identical(out, "summary recurring paths comparisons window_comparison scaling window_errors".split())
    counts = {(r["category"],r["subset"]):r for r in table("summary")}
    for key, expected in [(("survey","all"),2083861), (("selection","late+med"),814125),
                          (("records","one_anchor"),80080), (("records","background"),2003001),
                          (("selection_total","med"),1067*1066//2), (("selection_total","late"),1207*1206//2)]:
        check(int(counts[key]["possible"]) == expected, key)
    total = counts["survey","all"]
    check(int(total["scored"]) == n, "eligible triangle")
    route, = table("routing")
    check(int(route["eligible"]) == n and route["wider"] == total["wider"] and
          route["ordinary"] == total["ordinary"] and route["reference"] == run["sampled"] and
          int(route["union"]) == int(route["reference"]) + int(route["wider"]) - int(route["overlap"]) and
          int(route["union"]) + int(route["additional"]) == n and total["missed_wider"] == "0",
          "routing audit")
    for r in counts.values():
        check(sum(int(r[k]) for k in set(report.CODES.values())) == int(r["possible"]), "dispositions")
    spectrum = table("spectrum")
    for field in ("scored", "joint", "recurrent"):
        check(sum(int(r["pairs"]) for r in spectrum if field == "scored" or r[field]=="1") == int(total[field]),
              field)
    check(len(table("recurring")) == int(total["recurrent"]), "recurrent comparison count")
    recurring = table("recurring")
    check(len({(r["representative_a"],r["representative_b"]) for r in recurring}) == len(recurring)
          and not any("repeated" in r["flags"] for r in recurring), "duplicate endpoints")
    check(len({tuple(sorted((r["a"],r["middle"],r["b"]))) for r in table("paths")
               if r["triangle_matched"] != "none"}) == 23, "distinct triangles")
    print(f'Checked {total["possible"]} pairs, {n} measurements, {len(blocks)} checkpoints, '
          f'{total["joint"]} joint and {total["recurrent"]} recurring pairs.')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", nargs=3, type=Path, metavar=("REPOSITORY","ANNO","IND"))
    args = parser.parse_args()
    start = monotonic()
    inputs()
    if args.sources:
        full_sources(args.sources[0], args.sources[1:])
    model()
    segment_tests()
    coverage()
    print(f"Verified in {monotonic()-start:.2f} seconds.")
