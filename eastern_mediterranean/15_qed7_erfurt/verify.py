"""Audit the public records and reconstruct the interpretation from compact tables."""
from collections import Counter
from itertools import product
from math import isclose
from pathlib import Path
from statistics import quantiles
from tempfile import TemporaryDirectory

from audit import ARMS, SPANS, OUT, OLD, A, B, RUNS, rows, check, manifest, trace, write, pair


def indexed(name, keys, expected):
    table = rows(OUT / (name+".tsv"))
    result = {tuple(r[k] for k in keys): r for r in table}
    check(len(result) == len(table) and set(result) == set(expected), name)
    return result


def replay():
    with TemporaryDirectory() as td:
        for file, records in (("inputs.tsv", manifest()), ("proposals.tsv", trace())):
            path = Path(td) / file
            write(path, records)
            check(path.read_bytes() == (OUT / file).read_bytes(), file)
    props = {r["window"]: r for r in rows(OUT / "proposals.tsv")}
    check([(int(r["modern_pairs"]), int(r["modern_people"]), int(r["other_usable"]))
           for r in props.values()] == [(1, 2, 1), (3, 4, 1)], "Scope of the two historical comparisons")
    prior = {r["arm"]: r for name in ("short", "short_checks")
             for r in pair(OLD+"outputs/"+name+".tsv", ("id1", "id2"))}
    cov = indexed("coverage", ("arm", "span"), product(ARMS, SPANS))
    scores = indexed("recovery", ("arm", "span", "copies"), product(ARMS, SPANS, ("0", "1")))
    parts = indexed("contributions", ("arm", "span", "group"),
                    product(ARMS[:3], SPANS, ("historical", "array", "outside_frequency")))
    check(len({r["seed"] for r in scores.values()}) == 30, "Simulation streams")
    for (arm, span), c in cov.items():
        prefix = arm, span
        extra = arm.startswith("extra_")
        lo, hi = SPANS[span]
        check((int(c["start_cm"]), int(c["end_cm"])) == (lo, hi), c)
        n = int(c["retained"])
        check(0 < n <= int(c["joint"]) <= int(c["genome"]), c)
        check(0 <= int(c["reused"]) <= min(n, int(c["original"])), c)
        if extra:
            check(c["joint"] == c["joint_tv"] and c["retained_tv"] == c["retained"]
                  and c["original"] == c["reused"] == "0", c)
        else:
            check(c["genome"] == prior[arm]["sites"] and prior[arm]["intervals"] == "none", c)
            if span in props:
                check((c["original"], c["original_tv"]) ==
                      (props[span]["original"], props[span]["transversions"]), c)
            pieces = [parts[arm, span, k] for k in ("historical", "array", "outside_frequency")]
            check(pieces[0]["sites"] == c["reused"] and sum(int(x["sites"]) for x in pieces) == n, c)
            check(sum(int(x["transversions"]) for x in pieces) == int(c["retained_tv"]), c)
            check(isclose(sum(float(x["score"]) for x in pieces),
                          float(scores[arm, span, "0"]["observed"]), abs_tol=1e-8), c)
        null, insert = (scores[arm, span, k] for k in ("0", "1"))
        for state, r in enumerate((null, insert)):
            check(int(r["trials"]) == RUNS and int(r["sites"]) == n, prefix)
            check(int(r["seed"]) == 2026122000+10*ARMS.index(arm)+2*list(SPANS).index(span)+state, r)
            check(0 <= int(r["empty_bins"]) < 2*(hi-lo), r)
            check(r["observed"] == null["observed"], r)
            check(float(r["q025"]) <= float(r["median"]) <= float(r["q95"]) <= float(r["q975"]), r)
            check(0 <= int(r["at_or_above"]) <= RUNS and 0 <= int(r["at_or_below"]) <= RUNS
                  and int(r["at_or_above"])+int(r["at_or_below"]) >= RUNS, r)
            if extra:
                check(r["any"] == r["half"] == r["full"] == "NA", r)
            else:
                check(0 <= int(r["full"]) <= int(r["half"]) <= int(r["any"]) <= RUNS, r)
        check(int(null["above_null95"]) == 410 < int(insert["above_null95"]) <= RUNS, prefix)
        check(float(null["median"]) < 0 < float(insert["median"]), prefix)

    controls = rows(OUT/"background.tsv")
    seen = set()
    for r in controls:
        arm, chrom, x, y, size = r["arm"], *map(int, (r["chrom"], r["start_cm"], r["end_cm"], r["sites"]))
        check(arm in ARMS[3:] and 1 <= chrom <= 22 and chrom != 3 and y-x == 8 and x % 8 == 0, r)
        check(size >= int(cov[arm, "core"]["retained"]) and (arm, chrom, x) not in seen, r)
        seen.add((arm, chrom, x))
        check(isclose(float(r["mean"]), float(r["score"])/size, abs_tol=1e-9), r)
    check(Counter(r["arm"] for r in controls) == {"extra_mixed": 13, "extra_regional": 20}, "Controls")
    null = scores["extra_mixed", "core", "0"]
    other = scores["extra_regional", "core", "0"]
    values = [float(r["mean"]) for r in controls if r["arm"] == "extra_mixed"]
    mean = float(null["observed"])/int(null["sites"])
    gates = [float(null["observed"]) > float(null["q95"]),
             min(float(null["observed"]), float(other["observed"])) > 0,
             mean > quantiles(values, n=20, method="inclusive")[-1]]
    check(gates == [False, False, False] and sum(v >= mean for v in values) == 2, "Core interpretation")
    check([int(scores["mixed", k, "1"]["half"]) for k in SPANS] == [1949, 3979, 3930], "Recovery")
    check([int(scores[k, "core", "1"]["half"]) for k in ARMS[:3]] == [1949, 0, 78], "Scan checks")
    check([int(scores["extra_mixed", k, "1"]["above_null95"]) for k in SPANS] == [2790, 3494, 3280],
          "Extra-site sensitivity")
    check(null["at_or_above"] == "1601" and cov["mixed", "core"]["reused"] == "84"
          and cov["extra_mixed", "core"]["joint"] == "148", "Reported observations")
    print(f"{A} and {B}: two pending windows, {len(scores)*RUNS:,} simulated intervals, "
          f"{len(controls)} control windows, {sum(gates)} of 3 additional-marker criteria met.")


if __name__ == "__main__":
    replay()
