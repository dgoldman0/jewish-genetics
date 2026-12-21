"""Compact checks without an accelerator, sequence data or the FastFlow environment."""
import sys
import ast
from itertools import permutations
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, registered_metadata

from shared_run import HERE, OUT, REPLAY, ROOT, digest, read, require
from tabulate_results import build, table
from test_reuse import CacheTest
from reuse import audit, study


def sources():
    rows = table("inputs")
    identified = {r["source"]: r for r in rows}
    require(len(identified) == len(rows), "one manifest row per input")
    for key, r in identified.items():
        require(r["accession"] and not key.startswith("/") and int(r["bytes"]) > 0 and
                re.fullmatch("[0-9a-f]{64}", r["sha256"]), key)
        if r["origin"] == "repo":
            f = ROOT/current(r["source"])
            require(registered_metadata(f) == (int(r["bytes"]), r["sha256"]), f)
    for row in read(REPLAY/"outputs/inputs.tsv"):
        require(identified[row["source"]]["sha256"] == row["sha256"], row["key"])
    pins = (HERE/"requirements.txt").read_text().splitlines()
    require(len(pins) == 4, "SDK packages")
    for row, pin in zip(table("packages"), pins, strict=True):
        require(pin == row["package"]+"=="+row["version"]+" --hash=sha256:"+row["sha256"], "pinned wheel")
        item = identified[row["file"]]
        require(item["origin"] == "wheel" and (item["sha256"], item["bytes"]) ==
                (row["sha256"], row["bytes"]), row["package"])
    for name in ("full.py", "integer.py", "reuse.py", "shared_run.py", "reserved.py", "screen_npu.py",
                 "compact.py", "pack.cpp", "all_counts.py", "gpu_control.py", "run_device.sh"):
        require(str((HERE/name).relative_to(ROOT)) in identified, name)
    for path in HERE.glob("*.py"):
        ast.parse(path.read_text(), str(path))
    audit.authenticate(REPLAY/"outputs")
    panel, _ = study.sources("screen")
    people = study.registry(panel).people
    require(len(people) == 48 and all(r["build"] == "GRCh37" for r in people), "direct input checks")
    med, old = study.groups(people)
    withheld = old[-3:]
    tasks = [(r["origin"], r["target"], int(r["retained"])) for r in read(REPLAY/"outputs/direct.tsv")]
    require(len(tasks) == len(set(tasks)) == 2067, "requests")
    require([t for t in tasks if t[1] in withheld] == [(a, b, 100) for a in med for b in withheld],
            "withheld comparisons")
    require(sum(1 for p in (REPLAY/"outputs").glob("*.tsv") if p.name != "inputs.tsv") == 33, "inventory")
    print("Frozen public screen and", len(med)*len(withheld), "held-out requests verified")


def load_record(r):
    require(float(r["interval_s"]) > 0 and int(r["primary_start"]) >= 0 and int(r["primary_end"]) >= 0
            and math.isfinite(float(r["other_cpu"])), "workstation activity")


def replays():
    seed, grow, fresh, warm, busy = table("reuse")
    compact, extend, repeat = table("compact")
    gpu, = table("gpu_control")
    npu, = table("full")
    require(len({r["namespace"] for r in (seed, grow, fresh, warm, busy, gpu, npu)}) == 1, "single version")
    require(len({r["namespace"] for r in (compact, extend, repeat)}) == 1 and
            compact["namespace"] != seed["namespace"], "input cache identity")
    for a, b, c in ((seed, grow, warm), (compact, extend, repeat)):
        require([r["run"] for r in (a, b, c)] == ["seed", "grow", "warm"], "extension sequence")
        require([int(r["computed"]) for r in (a, b, c)] == [1989, 78, 0], "new work")
        require([int(r["hits"]) for r in (a, b, c)] == [0, 1989, 2067], "cached requests")
        require(a["windows"] == "partial" and int(a["matched"]) == 0, "partial run")
        require(0 < int(a["cache_bytes"]) < int(b["cache_bytes"]) == int(c["cache_bytes"]), "storage")
    require(int(extend["cache_bytes"])-int(grow["cache_bytes"]) == int(extend["input_bytes"])+64,
            "input cache and digest")
    require((fresh["run"], busy["run"], gpu["run"], npu["run"]) == ("fresh", "fresh", "gpu", "timed"),
            "fresh runs")
    for r in (fresh, busy, gpu, npu):
        require(int(r["computed"]) == 2067 and int(r["hits"]) == 0, "full score computation")
    require(sum(float(npu[k]) for k in ("stage_s", "client_s", "weighted_and_fit_s")) <=
            float(npu["calibration_s"]), "whole NPU call in calibration timer")
    require(sum(float(r["seconds"]) for r in table("timed_counts")) <= float(npu["client_s"]),
            "chromosome counters inside device client")
    for r in (seed, grow, fresh, warm, busy, compact, extend, repeat, gpu, npu):
        require(int(r["requests"]) == int(r["hits"])+int(r["computed"]), "compute or reuse")
        require(0 <= float(r["compute_s"])+float(r["calibration_s"]) <= float(r["screen_s"])
                <= float(r["elapsed_s"]) <= float(r["interval_s"]), "timing boundaries")
        load_record(r)
        if r["run"] != "seed":
            require(int(r["matched"]) == 33 and r["windows"] == fresh["windows"] and
                    re.fullmatch("[0-9a-f]{64}", r["windows"]), "archived tables and all window arrays")
    print("Eight complete replays matched the same 33 tables and full window-array digest")


def screens():
    dev, = table("devices")
    require("HRXTensor" in dev["backend"] and "npu" in dev["npu"], "NPU runtime")
    tests = set()
    for r in table("accuracy"):
        name, method = r["dataset"], r["method"]
        tests.add((name, method, r["markers"]))
        require(all(int(r[k]) == 0 for k in ("overlap_errors", "twice_mismatch_errors", "missing_errors")),
                "integer and missingness controls")
        require(int(r["pairs"]) == (int(name)*500 if name.isdecimal() else 257*500), "queries")
        if name == "empty_tv" and r["markers"] == "tv":
            require(r["pairs"] == r["no_overlap"], "empty subset")
    methods = ("cpu", "gpu", "npu")
    require(tests == {(size, method, m) for size in ("32", "256", "1024") for method in methods
                      for m in ("all", "tv")} | {(tag, "npu", m) for tag in ("synthetic", "empty_tv")
                                               for m in ("all", "tv")}, "test inventory")
    variants = ("cpu", "gpu", "npu_refresh", "npu_fixed", "gpu_fixed", "cpu_fixed")
    for file, sizes in (("counts", (32, 256, 1024)), ("fixed", (256, 1024))):
        orders = list(permutations(methods)) if file == "counts" else [
            variants[i:]+variants[:i] for i in range(1, 7)]
        expected = {(q, t, pos, name) for q in sizes for t, order in enumerate(orders, 1)
                    for pos, name in enumerate(order)}
        for row in table(file):
            expected.remove((int(row["queries"]), int(row["trial"]), int(row["position"]), row["method"]))
            require(int(row["references"]) == 500 and float(row["elapsed_ms"]) > 0, "count timing")
            if file == "fixed":
                require(int(row["errors"]) == 0 and int(row["first"]) == 257*int(row["trial"]), "rotation")
                require(0 <= float(row["pack_ms"])+float(row["device_ms"]) <= float(row["elapsed_ms"]),
                        "packing and computing")
        require(not expected, file)
    for name in ("activity", "fixed_activity", "counts_check"):
        for row in table(name):
            load_record(row)
    checks, timed = table("verify_counts"), table("timed_counts")
    require([int(r["chrom"]) for r in checks] == list(range(1, 23)), "chromosomes")
    require(sum(int(r["sites"]) for r in checks) == 442422 and sum(int(r["tv"]) for r in checks) == 73900,
            "frozen partition")
    for a, b in zip(checks, timed, strict=True):
        require(int(a["checked"]) == 5939*500*2 and int(b["checked"]) == 0 and
                a["errors"] == b["errors"] == "0" and float(a["seconds"]) > 0 and float(b["seconds"]) > 0,
                "NPU comparison count")
        require(all(a[k] == b[k] for k in ("chrom", "sites", "tv", "tiles", "sha256")) and
                re.fullmatch("[0-9a-f]{64}", a["sha256"]), "timed chromosome arrays")
    print("Verified 130,658,000 pair and marker-set checks and all timed count digests")


if __name__ == "__main__":
    sources()
    replays()
    screens()
    jobs = table("resources")
    require(len({r["step"] for r in jobs}) == len(jobs) == 14 and
            all(int(r["exit_status"]) == 0 and float(r["wall_s"]) > 0 and int(r["peak_kib"]) > 0
                for r in jobs), "successful runs")
    with TemporaryDirectory() as name:
        build(Path(name))
        for p in Path(name).glob("*.tsv"):
            require(p.read_bytes() == (OUT/p.name).read_bytes(), p.name)
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(CacheTest)
    require(unittest.TextTestRunner().run(tests).wasSuccessful(), "input identity and cache safety")
