"""Offline verification, using only the committed public summaries and standard library."""
import sys
from itertools import product
from math import isfinite
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, registered_metadata, original

from offline import HERE, OLD, OUT, REGIONS, generate, read, require
from common import ROOT, digest, metadata
from report import IMPUTE, METHODS, summary
from test_dispatch import Admissions


def manifest():
    records = read(OUT/"inputs.tsv")
    rows = {r["source"]: r for r in records}
    require(len(rows) == len(records), "unique input paths")
    for name, r in rows.items():
        require(re.fullmatch("[0-9a-f]{64}", r["sha256"]) and int(r["bytes"]) > 0 and
                r["accession"] and not Path(name).is_absolute(), name)
        if r["origin"] == "repo":
            p = ROOT/current(r["source"])
            require(registered_metadata(p) == (int(r["bytes"]), r["sha256"]), p)
    for r in metadata():
        require(rows[original(r["source"])]["sha256"] == r["sha256"], "public sample metadata")
    old = {r["source"]: r for r in read(OLD/"inputs.tsv")}
    for k in (old.keys() & rows.keys()) - {"GLIMPSE2_phase"}:
        require(rows[k]["sha256"] == old[k]["sha256"], k)
    for k in ("I33893.bam", "chr22.bam", "blocks.hsaco", "boundary.hsaco", "GLIMPSE2_phase",
              "phase/src/models/phasing_hmm.cpp", "phase/src/models/phasing_hmm.h",
              "tools/glimpse2/GLIMPSE2_phase_static"):
        require(k in rows, k)
    require(len([s for s in rows if s.endswith(".bin")]) == 2, "two reference regions")
    for d, names in [(HERE, ("bench.py", "prepare.py", "instrument.py", "build.sh", "rephase.inc",
                             "twin.inc", "boundary.hip")),
                     (OLD, ("inputs.tsv", "schedule.tsv", "load.tsv", "batch_agreement.tsv", "agreement.tsv")),
                     (HERE.parent/"01_pilot/outputs", ("batch_jobs.tsv", "chunks.tsv"))]:
        for name in names:
            require(str((d/name).relative_to(ROOT)) in rows, name)
    r, = read(OUT/"resources.tsv")
    require(r["command"] == "bench.py" and int(r["exit_status"]) == 0 and
            all(float(r[k]) > 0 for k in ("wall_s", "user_s", "system_s", "peak_kib")), "resource log")


def internals():
    rows = read(OUT/"paired.tsv")
    keys = set(product(("0", "6"), METHODS[1:], range(21)))
    totals = dict.fromkeys(METHODS[1:], 0)
    sizes = {}
    for r in rows:
        i, m, j = r["region"], r["method"], int(r["iteration"])
        keys.remove((i, m, j))
        n, b, f, p, c, k = (int(r[key]) for key in
                            ("states", "boundaries", "flat_sites", "positions", "central_flat", "checked"))
        require(0 < n <= 2048 and b > 0 and f > 0, "nonempty state space")
        require(sizes.setdefault((i, j), (n, b, f)) == (n, b, f), "identical draws for audit")
        require((p >= f and c in (0, p%2)) if m == "twin" else p == c == 0, "scan positions")
        require(k == 65*b+8*f+18*p, "full audit")
        require(int(r["different"]) == int(r["nonfinite"]) == 0 and float(r["max_abs"]) == 0, "arithmetic")
        totals[m] += k
    require(not keys and sum(int(r["central_flat"]) for r in rows) > 0, "coverage of centre case")
    print("Matching intermediate entries", totals, "total", sum(totals.values()))


def calls():
    control = {(r["region"], r["markers"]): r for r in read(OLD/"agreement.tsv")
               if r["trial"] == "1" and r["method"] == "installed"}
    rows = read(OUT/"times.tsv")
    keys = set(product(("0", "6"), ("1", "2"), IMPUTE, METHODS))
    expected = set()
    order = list(product(IMPUTE, METHODS))
    for r in rows:
        i, t, a, m = r["region"], r["trial"], r["imputation"], r["method"]
        keys.remove((i, t, a, m))
        pos = (order if t == "1" else order[::-1]).index((a, m))
        require(int(r["position"]) == pos, "timed run order")
        for label in ("all", "tv"):
            expected.add((i, t, str(pos), a, m, label))
        require(all(isfinite(float(v)) and float(v) >= 0 for k, v in r.items() if k.endswith("_s")), "times")
        require(float(r["wall_s"]) > float(r["rephase_s"]) > 0, "time bounds")
        require(0 < sum(float(r[k]) for k in ("setup_s", "flat_s", "matrix_s", "device_s"))
                <= float(r["rephase_s"]), "nested timers")
        require((float(r["device_s"]) > 0) == (m == "radeon"), "device timing")
    for r in read(OUT/"agreement.tsv"):
        expected.remove(tuple(r[k] for k in ("region", "trial", "position", "imputation", "method", "markers")))
        old = control[r["region"], r["markers"]]
        require(all(r[k] == old[k] for k in ("sites", "gt_gp", "decoded")), "installed output")
        require(all(int(r[k]) == 0 for k in ("phased", "unordered", "probability", "threshold")), "field checks")
    require(not keys and not expected, "all regions, orders and markers")
    print("Matching sampled runs", len(rows), "records and transversions per pair of regions",
          *[sum(int(control[i, k]["sites"]) for i in ("0", "6")) for k in ("all", "tv")])


def schedules():
    observations = {(r["trial"], r["method"]): r for r in read(OUT/"observed.tsv")}
    trace = read(OUT/"dispatch.tsv")
    outcomes = read(OUT/"replay.tsv")
    require(len(observations) == 10 and len(outcomes) == 16 and len(trace) == 192, "schedule counts")
    for row in outcomes:
        n, t, policy = int(row["workers"]), row["trial"], row["policy"]
        jobs = [r for r in trace if all(r[k] == row[k] for k in ("workers", "trial", "policy", "assumption"))]
        require(len(jobs) == 12 and {int(r["region"]) for r in jobs} == REGIONS, "once per region")
        peak = 0
        for job in jobs:
            now = float(job["start_s"])
            active = [r for r in jobs if float(r["start_s"]) <= now < float(r["finish_s"])]
            peak = max(peak, sum(r["mode"] == "direct" for r in active))
            require(0 <= now < float(job["finish_s"]) and len(active) <= n, "worker intervals")
        require(peak == int(row["peak_gpu"]) <= 3, "overlapping device calls")
        last = max(jobs, key=lambda r: float(r["finish_s"]))
        require(last["region"] == row["last_region"] and last["finish_s"] == row["finish_s"], "last region")
        if n == 12:
            old = observations[t, "packed" if policy == "cpu" else "longest"]
            require(last["finish_s"] == old["longest_s"] and all(float(r["start_s"]) == 0 for r in jobs),
                    "reconstruct one wave")
        if policy != "cpu":
            require({int(r["region"]) for r in jobs if float(r["start_s"]) == 0 and r["mode"] == "direct"}
                    == {6, 10, 11}, "initial device set")
        reuse = 3 if policy == "dynamic" and n == 6 else 0
        require(int(row["reused"]) == int(row["proxy"]) == reuse, "unobserved assignments")
        proxies = {int(r["region"]) for r in jobs if r["source"].startswith("proxy_")}
        require(proxies == ({3, 5, 7} if reuse else set()), "only three unobserved service times")
    with TemporaryDirectory() as name:
        tmp = Path(name)
        generate(tmp)
        summary(tmp)
        for p in tmp.glob("*.tsv"):
            require(p.read_bytes() == (OUT/p.name).read_bytes(), p.name)
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Admissions)
    require(unittest.TextTestRunner().run(tests).wasSuccessful(), "dispatcher tests")
    print("Verified 120 observations and reproduced 16 offline schedules with 192 assignments")


if __name__ == "__main__":
    manifest()
    internals()
    calls()
    schedules()
