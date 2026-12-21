"""Offline audit of the public manifests, paired comparisons and complete trial records."""
import sys
from collections import Counter
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, registered_metadata

from report import (CHECKS, MODES, OUT, PILOT, REGIONS, TRIALS, build, table)
from common import ROOT, digest, metadata, read, require

OLD = {int(r["region"]): r for r in read(PILOT/"outputs/chunks.tsv") if r["trial"] == "1"}


def unique(rows, names, expected):
    keys = [tuple(r[k] if k in ("method", "markers", "field", "workload") else int(r[k]) for k in names) for r in rows]
    require(Counter(keys) == Counter(expected), f"coverage and uniqueness of {names}")
    return dict(zip(keys, rows, strict=True))


def provenance():
    metadata()
    rows = table("inputs")
    require(len({r["source"] for r in rows}) == len(rows), "duplicate inputs")
    previous = {r["source"]: r for r in read(PILOT/"outputs/regions_inputs.tsv")}
    for r in rows:
        p = Path(r["source"])
        require(not p.is_absolute() and ".." not in p.parts and int(r["bytes"]) > 0
                and re.fullmatch("[a-f0-9]{64}", r["sha256"]), str(p))
        if r["origin"] == "repo":
            f = ROOT/current(r["source"])
            require(registered_metadata(f) == (int(r["bytes"]), r["sha256"]), f)
        if r["origin"] in {"cache", "run"}:
            require(r == previous[r["source"]], str(p))
    counts = Counter(r["origin"] for r in rows)
    require(counts == dict(repo=22, cache=16, run=1, slice=1, build=5, binary=5, upstream=5, coverage=4), counts)
    require(sum(r["source"].endswith(".bin") for r in rows) == 13, "union of reference regions")
    loads = {r["workload"]+".bam": r["sha256"] for r in read(PILOT/"outputs/loads.tsv")}
    require({r["source"]: r["sha256"] for r in rows if r["origin"] == "coverage"} == loads, "read subsets")
    require(all("698e2b0b2248c55e3dd012de06adc7392967579a" in r["accession"]
                for r in rows if r["origin"] == "upstream"), "source revision")


def paired():
    rows = table("intermediate")
    info = unique(rows, ("region", "method", "iteration", "copy"),
                  ((i, m, j, c) for i in REGIONS for m in CHECKS if not i or m != "gpu"
                   for j in range(21) for c in range(2)))
    for (i, m, j, c), r in info.items():
        ref = info[i, "mixed", j, 0]
        require(all(r[k] == ref[k] for k in ("states", "variable", "total")), "same work")
        n = int(OLD[i]["records"])
        states = int(r["states"])
        require(0 < states <= 2000 and 0 < int(r["variable"]) < n and
                int(r["total"]) == n and int(r["probabilities"]) == 2*n, "dimensions")
        require(int(r["changed_fixed"]) == int(r["nonfinite"]) == 0, "invalid output")
        error = float(r["max_abs"])
        require(0 <= error <= 1 and 0 <= int(r["changed"]) <= 2*int(r["variable"]), "degree of error")
        if m != "gpu":
            require(error == 0 and int(r["changed"]) == 0, "paired posterior disagreement")
        nrows = int(r["packed_rows"])
        packed = m in ("combined", "direct") and c == 0
        require((nrows > 0 if packed else nrows == 0) and nrows <= int(r["variable"]) and
                int(r["packed_bytes"]) == nrows*((states+7)//8), "packing audit")
    require(any(int(r["states"]) % 8 for r in rows) and any(int(r["variable"]) % 16 for r in rows),
            "partial groups")
    require(sum(int(r["changed"]) for r in rows if r["method"] == "gpu") > 0, "device discrepancy")
    return sum(int(r["probabilities"]) for r in rows if r["method"] == "direct")


def measurements():
    trials = [(i, t, m) for i in REGIONS for t in TRIALS for m in MODES if not i or m != "gpu"]
    timed = unique(table("timing"), ("region", "trial", "method"), trials)
    data = unique(table("agreement"), ("region", "trial", "method", "markers"),
                  ((*t, label) for t in trials for label in ("all", "tv")))
    for i, t, m in trials:
        r = timed[i, t, m]
        order = [k for k in MODES if not i or k != "gpu"]
        require((order if t == 1 else order[::-1])[int(r["position"])] == m, "timing order")
        require(math.isfinite(float(r["elapsed_s"])) and float(r["elapsed_s"]) > 0, "wall time")
        if m != "installed":
            require(all(math.isfinite(float(v)) and float(v) >= 0 for k, v in r.items()
                        if k.endswith("_s")), "component time")
            posterior = float(r["cpu_s"])+float(r["candidate_s"])
            require((float(r["cpu_s"]) > 0) == (m in ("packed", "cpu")) and
                    (float(r["gpu_scan_s"]) > 0) == (m == "gpu") and
                    (float(r["cpu_scan_s"]) > 0) == (m in ("mixed", "combined", "direct")) and
                    (float(r["blocks_s"]) > 0) == (m in CHECKS), "expected path")
            parts = sum(float(r[k]) for k in ("setup_s", "cpu_scan_s", "transfer_s", "gpu_scan_s", "blocks_s"))
            require(parts <= posterior and posterior + float(r["rephase_s"]) + float(r["selection_s"])
                    <= float(r["person_s"]) <= float(r["elapsed_s"]), "nested timers")
        for label in ("all", "tv"):
            a = data[i, t, m, label]
            b = data[i, 1, "installed", label]
            n = int(a["sites"])
            require(a["variant_order"] == b["variant_order"] and a["sites"] == b["sites"] and
                    (n == int(OLD[i]["records"]) if label == "all" else 0 < n < int(OLD[i]["records"])),
                    "variant coverage")
            require(a["decoded"] == data[i, t, m, "all"]["decoded"], "full record hash")
            for key in ("gt_gp", "decoded", "variant_order"):
                require(re.fullmatch("[0-9a-f]{64}", a[key]), "digest")
            for key in ("phased", "unordered", "probabilities", "confidence"):
                require(0 <= int(a[key]) <= min(n, int(data[i, t, m, "all"][key])), "delta bounds")
            require(int(a["unordered"]) <= int(a["phased"]) and
                    int(a["confidence"]) <= int(a["probabilities"]), "nested comparisons")
            if m != "gpu":
                require(a["decoded"] == OLD[i]["decoded"] and a["gt_gp"] == b["gt_gp"]
                        and all(float(a[k]) == 0 for k in ("phased", "unordered", "probabilities",
                                                           "confidence", "max_gp_abs")), "exact reconstruction")
    return sum(int(data[i, 1, "installed", "tv"]["sites"]) for i in REGIONS)


def parallel(best):
    if not best:
        require(not (OUT/"parallel.tsv").exists(), "unplanned concurrent test")
        return
    methods = ("installed", "cpu", "packed", best)
    rows = unique(table("parallel"), ("region", "trial", "method"),
                  ((i, t, m) for i in REGIONS for t in TRIALS for m in methods))
    for (i, t, m), r in rows.items():
        require((methods if t == 1 else methods[::-1])[int(r["position"])] == m, "parallel order")
        require(r["decoded"] == OLD[i]["decoded"] and
                0 < float(r["elapsed_s"]) <= float(r["wall_s"]), "parallel control")


def fields():
    expected = [(i, m, label, key) for i in REGIONS for m in ("gpu", "direct") if i == 0 or m == "direct"
                for label in ("all", "tv") for key in ("GT", "GP", "DS", "RAF", "AF", "INFO")]
    rows = unique(table("fields"), ("region", "method", "markers", "field"), expected)
    for (i, m, label, field), r in rows.items():
        trials = [v for v in table("agreement") if int(v["region"]) == i and v["method"] == m
                  and v["markers"] == label]
        require(all(v["decoded"] == r["decoded"] and v["sites"] == r["sites"] for v in trials)
                and r["installed"] == OLD[i]["decoded"], "field audit provenance")
        if m == "gpu" and field in ("AF", "INFO"):
            require(0 < int(r["changed"]) <= int(r["sites"]) and 0 < float(r["max_abs"]) <= .001001,
                    "native field discrepancy")
        else:
            require(int(r["changed"]) == float(r["max_abs"]) == 0, "unexpected native field change")


def batches():
    regions = range(12)
    methods = ("installed", "cpu", "packed", "direct")
    labels = ("load100", "load75", "load50", "load25")
    checks = unique(table("batch_intermediate"), ("region",), ((i,) for i in regions))
    for (i,), r in checks.items():
        require(int(r["calls"]) == 168 and int(r["probabilities"]) == 336*int(OLD[i]["records"])
                and 0 < int(r["variable"]) < int(r["probabilities"])
                and 0 < int(r["packed_rows"]) <= int(r["packed_bytes"]), "paired batch coverage")
        require(int(r["changed"]) == int(r["nonfinite"]) == float(r["max_abs"]) == 0, "paired batch shift")
    timing = unique(table("batch_timing"), ("trial", "method"), ((t, m) for t in TRIALS for m in methods))
    for (t, m), r in timing.items():
        require((methods if t == 1 else methods[::-1])[int(r["position"])] == m, "batch order")
        require((r["workers"], r["inputs"], r["threads"]) == ("12", "4", "1")
                and 0 < float(r["wall_s"]) < 1200, "batch settings")
    old = {(int(r["trial"]), int(r["region"]), r["workload"], r["markers"]): r
           for r in read(PILOT/"outputs/batch_checks.tsv")}
    rows = unique(table("batch_agreement"), ("trial", "method", "region", "workload", "markers"),
                  ((t, m, i, k, s) for t in TRIALS for m in methods for i in regions for k in labels
                   for s in ("all", "tv")))
    for (_, _, i, k, s), r in rows.items():
        require(re.fullmatch("[0-9a-f]{64}", r["decoded"])
                and r["decoded"] == rows[1, "installed", i, "load100", "all"]["decoded"], "batch records")
        for earlier in (4, 5):
            ref = old[earlier, i, k, s]
            require(r["sites"] == ref["sites"] and r["gt_gp"] == ref["decoded"], "archived batch")
    return sum(int(r["probabilities"]) for r in checks.values())


def scheduled():
    methods = ("installed", "packed", "largest", "longest", "direct")
    large = set(sorted(range(12), key=lambda i: int(OLD[i]["records"]), reverse=True)[:3])
    require(large == {4, 6, 10}, "largest marker counts")
    prior = read(PILOT/"outputs/batch_jobs.tsv")
    for t in ("4", "5"):
        times = {int(r["chunk"].split("_")[0][1:]): float(r["elapsed_s"]) for r in prior if r["trial"] == t}
        slow = set(sorted(times, key=times.get, reverse=True)[:3])
        require(slow == {6, 10, 11}, "prior slowest regions")
    routes = dict(largest=large, longest=slow)
    loads = unique(table("load"), ("trial", "method"), ((t, m) for t in TRIALS for m in methods))
    for r in loads.values():
        other = (float(r["system_busy_cpu_s"])-float(r["command_cpu_s"]))/float(r["wall_s"])
        require(abs(other-float(r["other_cpus"])) < .00001, "other CPU estimate")
        require(int(r["gpu_samples"]) > 0 and 0 <= float(r["gpu_mean_pct"]) <=
                float(r["gpu_peak_pct"]) <= 100, "system GPU activity")
    baseline = {int(r["region"]): r["decoded"] for r in table("batch_agreement")
                if r["trial"] == "1" and r["method"] == "installed"}
    rows = unique(table("schedule"), ("trial", "method", "region"),
                  ((t, m, i) for t in TRIALS for m in methods for i in range(12)))
    for (t, m, i), r in rows.items():
        expected = ("direct" if i in routes[m] else "packed") if m in routes else m
        require(r["implementation"] == expected and r["decoded"] == baseline[i], "assignment and output")
        require(r["wall_s"] == loads[t, m]["wall_s"], "timing of system counters")
        require((methods if t == 1 else methods[::-1])[int(r["position"])] == m
                and 0 < float(r["elapsed_s"]) <= float(r["wall_s"]), "split timing")


if __name__ == "__main__":
    provenance()
    n = paired()
    tv = measurements()
    fields()
    batch = batches()
    scheduled()
    jobs = table("resources")
    require([r["step"] for r in jobs] == ["single", "parallel", "fields", "workload", "schedule"]
            and all(int(r["exit_status"]) == 0 and float(r["wall_s"]) > 0 and
                    int(r["max_rss_kib"]) > 0 for r in jobs), "completed commands")
    with TemporaryDirectory() as tmp:
        choice = build(Path(tmp))
        for name in ("summary.tsv", "profile.tsv", "batch_summary.tsv", "schedule_summary.tsv"):
            require((Path(tmp)/name).read_bytes() == (OUT/name).read_bytes(), name)
    parallel(choice)
    print(f"PASS. {n:,} posterior entries per mixed version. {tv:,} transversions per full trial.")
    print(f"PASS. {batch:,} posterior entries in the four-file test. All prior batch signatures matched.")
    print("Combined configuration meeting the serial timing criterion", choice)
