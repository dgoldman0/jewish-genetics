"""Verify the compact evidence locally, without opening the public genotype matrix."""
import io
import csv
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import collect
import discover
import engine
from engine import ARCHIVE, PILOT, digest, read, require, study
from collect import OUT, BACKENDS, NEW, RUNS
import selftest


def as_tsv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return hashlib.sha256(buf.getvalue().encode()).hexdigest()


def table(name):
    return read(OUT/(name+".tsv"))


def verify():
    with TemporaryDirectory() as tmp:
        study.save(Path(tmp), "inputs", list(collect.manifest()))
        require(read(Path(tmp)/"inputs.tsv") == table("inputs"), "input checksums")
    require(digest(ARCHIVE/"inputs.tsv") == study.MANIFEST, "public inputs")
    require(digest(PILOT/"outputs/verify_counts.tsv") == engine.fit.VERIFIED, "NPU counts")
    discover.audit.authenticate(ARCHIVE)
    results = table("runs")
    runs = {r["run"]: r for r in results}
    require(tuple(runs) == RUNS and len(results) == len(RUNS), "run inventory")
    require(len({r["context"] for r in results}) == 1, "one context")
    expected = {
        "seed": (1989, 1989), "grow": (2067, 78), "warm": (2067, 0), "after": (2067, 0),
        "first": (26, 26), "second": (26, 26), "both": (52, 0), "reversed": (52, 0),
        "fresh": (2067, 2067), "batch": (52, 52), "fixed": (325, 0), "expand": (325, 0),
        "closed": (325, 0), "mixed": (378, 1), "subset": (9, 0)}
    for k in BACKENDS:
        expected[k] = 52, 52
        expected[k+"_replay"] = 2067, 2067
    for k, r in runs.items():
        req, computed = expected[k]
        require((int(r["requests"]), int(r["computed"]), int(r["hits"])) ==
                (req, computed, req-computed), k)
        require(int(r["added"]) == {"batch": 2, "first": 1, "second": 1}.get(k, 0), k)
        require(int(r["masked"]) == {"seed": 37, "fresh": 37, "cpu": 35}.get(k, 0), k)
        require(int(r["people"]) == (43 if k in ("seed", "grow", "warm", "fresh") else
                                      44 if k == "first" else 45), k)
        require(0 < float(r["interval_s"]) <= float(r["wall_s"])+.01 and int(r["max_rss_kib"]) > 0, k)
        if r["action"] == "replay":
            require(int(r["matched"]) == 33 and r["windows"] == discover.WINDOWS and
                    r["direct"] == digest(ARCHIVE/"direct.tsv"), k)
        require(r["npu_chromosomes"] == ("22" if k == "npu" else "0"), k)
    require(float(runs["fresh"]["interval_s"]) > 2*float(runs["warm"]["interval_s"]), "timing gate")
    for k in ("batch", *BACKENDS):
        require(runs[k]["direct"] == runs["both"]["direct"] and
                runs[k]["windows"] == runs["both"]["windows"], k)

    initial = table("initial")
    require(len(initial) == len(results), "two complete series")
    source = {r["source"]: r for r in table("inputs")}
    for r in table("initial_inputs"):
        if not r["key"].startswith("07_incremental/"):
            require(r == source[r["source"]], "shared reference inputs")
    for x, y in zip(initial, results, strict=True):
        invariant = ("run", "policy", "checks", "build", "masked", "added", "npu_chromosomes",
                     "requests", "hits", "computed", "people", "stored", "matched", "chosen",
                     "pending", "direct", "windows")
        require(all(x[k] == y[k] for k in invariant), ("changed result", y["run"]))
    check_people()
    check_routes(runs)
    suite = unittest.defaultTestLoader.loadTestsFromModule(selftest)
    require(unittest.TextTestRunner().run(suite).wasSuccessful(), "unit tests")
    seconds = sum(float(r["wall_s"]) for r in results)
    print(f"Verified {len(runs)} recorded runs in {seconds:.2f} workstation seconds, "
          f"{sum(r['matched'] == '33' for r in results)} complete replays and 52 projected comparisons")


def check_people():
    p = selftest.public_catalogue()
    require(table("additions") == [p.people[k] for k in NEW], "metadata")
    rows = table("baselines")
    require(len(rows) == 10, "baseline inventory")
    for k in NEW:
        person = p.people[k]
        require(person["direct_assay"] == "1240k" and person["review"] == "none" and
                p.reg.rows[p.ids[k]]["role"] == "FOCAL_ERFURT", k)
        subset = [r for r in rows if r["person"] == k]
        require({r["backend"] for r in subset} == {"control", "incremental", *BACKENDS}, k)
        require(len({tuple(list(r.values())[1:]) for r in subset}) == 1, "both exact baselines and calls")
    pairs = table("direct")
    require([(r["origin"], r["target"]) for r in pairs] == [(a, b) for a in NEW for b in p.med], "grid")
    for r in pairs:
        if int(r["windows"]):
            require(int(r["all_n"]) >= 3000 and int(r["tv_n"]) >= 600 and
                    float(r["score"]) == study.rank_score(r["local"], r["all_z"], r["tv_z"], r["bonus"]), r)
        else:
            require(r["score"] == r["window"] == "NA", r)
    require(sum(r["score"] == "NA" for r in pairs) == 1, "sparse call")
    model = discover.Search(p, pairs, p.med)
    requests = [r for root in NEW for r in model.search(root, 100, "fixed", discover.checker(p, "archive"))]
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        study.save(out, "pending", requests)
        study.save(out, "people", [p.people[k] for k in list(NEW)+p.med])
        study.save(out, "windows", read(ARCHIVE/"windows.tsv"))
        study.save(out, "direct", pairs)
        study.freeze(["people", "windows", "direct"], out, "screen_lock")
        study.freeze(["screen_lock", "pending"], out, "replay_lock")
        queue = list(collect.queue_checks.candidates(out))
        require(as_tsv(queue) == digest(OUT/"queue.tsv"), "review queue")
        by = [{r["target"]: r["chrom"] for r in queue if r["root"] == a} for a in NEW]
        both = by[0].keys() & by[1].keys()
        require(len(both) == 4 and all(by[0][k] != by[1][k] for k in both), "recurring targets")
    require(len(requests) == 12 and all(r["check"] == "pending" for r in requests)
            and as_tsv(requests) == digest(OUT/"pending.tsv"), "pending requests")


def check_routes(runs):
    rows = table("direct")
    a, b = (rows[:26], rows[26:])
    for k, group in (("both", rows), ("first", a), ("second", b), ("reversed", b+a)):
        require(as_tsv(group) == runs[k]["direct"], k)
    for summary in table("routes"):
        name = summary["run"]
        if name == "closed":
            require(summary["pending"] == summary["requests"] and summary["indirect"] == "0", name)
        else:
            log = [r for r in read(ARCHIVE/"requests.tsv") if
                   r["model"] == name and r["retained"] == "100"]
            require(as_tsv(log) == summary["sha256"] and
                    int(summary["indirect"]) == sum(r["depth"] != "1" for r in log), name)
    years = {r["person"]: float(r["mean_ce"]) for r in read(ARCHIVE/"people.tsv")+table("additions")}
    for k in ("mixed", "subset"):
        log = table(k)
        require(len(log) == int(runs[k]["chosen"]), k)
        for r in log:
            a, b = r["origin"], r["target"]
            require(years[b] <= years[a] <= years[r["root"]], "date rule")
            require((a in NEW or b in NEW) == (r["check"] == "pending"), "coverage")
            if a != r["root"]:
                require(any(v["root"] == r["root"] and v["target"] == a and v["check"] == "pass"
                            and int(v["cycle"]) < int(r["cycle"]) for v in log), "unverified branch")


if __name__ == "__main__":
    verify()
