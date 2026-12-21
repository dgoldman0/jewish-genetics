"""Check saved pilot sources, raw agreement counts, benchmark designs and derived tables."""
import sys
from pathlib import Path
import re
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, registered_metadata

import numpy as np

from common import GATE, OUT, REPLAY, ROOT, digest, metadata, read, require
from screen import METHODS, REPS, SIZES, centered
from summary import run, table


def provenance():
    metadata()
    sources = table("inputs")
    require(len(sources) == len({r["source"] for r in sources}), "duplicate sources")
    for r in sources:
        require(r["origin"] in ("cache", "run", "repo") and int(r["bytes"]) > 0 and
                re.fullmatch("[0-9a-f]{64}", r["sha256"]), r["source"])
        require(not Path(r["source"]).is_absolute() and ".." not in Path(r["source"]).parts, "public source")
        if r["origin"] == "repo":
            p = ROOT/current(r["source"])
            require(registered_metadata(p) == (int(r["bytes"]), r["sha256"]), p)
    require(len([r for r in sources if r["source"].endswith(".bin")]) == 15, "15 reference files")
    require(len([r for r in sources if r["origin"] == "run"]) == 1, "single biological input")


def arithmetic():
    rng = np.random.default_rng(1348)
    g = rng.integers(0, 4, (13, 77), dtype="u1")
    g[0] = 3
    g[1] = 1
    g[2, :-1] = 3
    h = rng.uniform(.02, .5, size=g.shape[1]).astype("f")
    for tv in (rng.random(g.shape[1]) < .2, np.zeros(len(h), bool), np.ones(len(h), bool)):
        ix = np.arange(len(g))
        outputs = centered(g, h, tv, ix, ix)
        for (n, e, r, obs), mask in zip(outputs, (np.ones(len(h), bool), tv), strict=True):
            for i, a in enumerate(g):
                for j, b in enumerate(g):
                    valid = (a < 3) & (b < 3) & mask
                    x, y = a[valid]*.5, b[valid]*.5
                    count, wt = int(valid.sum()), h[valid].sum(dtype="d")
                    observed = (x*(1-y) + y*(1-x)).sum()
                    require(n[i, j] == count and obs[i, j] == observed, "exact counts")
                    require(abs(e[i, j]-wt) <= GATE*max(1., wt), "weighted sites")
                    require(abs(r[i, j]-observed/wt) <= GATE if count else np.isnan(r[i, j]), "ratio")


def matrices():
    sizes = {str(s): s*500 for s in SIZES} | {"sparse": 36, "empty_tv": 36}
    expected = {(tag, m, k) for tag in sizes for m in METHODS for k in ("all", "tv")}
    for r in table("accuracy"):
        expected.remove((r["panel"], r["method"], r["markers"]))
        require(int(r["pairs"]) == sizes[r["panel"]], "batch size")
        require(r["passed"] == r["same_missing"] == "1" and
                all(int(r[k]) == 0 for k in ("threshold_errors", "mismatch_errors", "overlap_errors")) and
                all(0 <= float(r[k]) <= GATE for k in ("max_scaled_expected", "max_abs_ratio")), "accuracy")
        if r["markers"] == "tv" and r["panel"] == "empty_tv":
            require(int(r["missing"]) == 36, "unobserved scores")
    require(not expected, "missing checks")
    expected = {(s, m, j) for s in SIZES for m in METHODS for j in range(1, REPS+1)}
    for row in table("timings"):
        trial = int(row["trial"])
        expected.remove((int(row["rows"]), row["method"], trial))
        order = METHODS if trial % 2 else METHODS[::-1]
        require(int(row["references"]) == 500 and float(row["seconds"]) > 0 and
                row["method"] == order[int(row["position"])-1], "timing order")
    require(not expected, "missing trial")
    device, = table("hardware")
    require(int(device["sites"]) == 11276 and int(device["tv"]) == 1645, "marker sets")


def whole():
    original, gpu, mixed = table("reproduction")
    require([x["method"] for x in (original, gpu, mixed)] == ["original", "gpu", "mixed"], "order")
    for x in (original, gpu, mixed):
        require(0 < float(x["calibration_s"]) < float(x["screen_s"]) <= float(x["elapsed_s"]), "elapsed")
        expected = digest(REPLAY/"outputs/screen_lock.tsv")
        if x["screen_lock"] != expected:
            require(x["replay_lock"] == "pending" and int(x["generated"]) == 7 and x["passed"] == "0",
                    "stop before unsealing")
        else:
            require(x["replay_lock"] == digest(REPLAY/"outputs/replay_lock.tsv") and
                    x["generated"] == x["identical"] == "33" and x["passed"] == "1" and
                    all(x[k] == "0" for k in ("direct_score", "direct_window", "forecast_fixed_window",
                                              "forecast_fixed_rank", "top3_replaced")), "replay")
    require(original["passed"] == mixed["passed"] == "1", "mixed version must reproduce the baseline")
    require(gpu["passed"] == "0" and int(gpu["direct_score"]) ==
            sum(r["score"] != "NA" for r in read(REPLAY/"outputs/direct.tsv")) and
            all(int(gpu[k]) == 0 for k in ("direct_window", "forecast_fixed_rank",
                                           "forecast_fixed_window", "top3_replaced")), "GPU readback")


def schedule():
    regions = table("regions")
    for trial in regions:
        require(int(trial["threads"])*int(trial["workers"]) == 4 and
                all(float(trial[k]) > 0 for k in ("phase_index_s", "join_s", "extract_s")), "four threads")
    for r, c in zip(table("chunks"), table("components"), strict=True):
        require(r["threads"] == regions[int(r["trial"])-1]["threads"] and
                sum(float(c[k]) for k in c if k.endswith("_s")) < float(r["fit_s"])+.22,
                "reported timings")
    counts = [int(r["reads"]) for r in table("loads")]
    require(counts[0] == int(regions[0]["reads"]) and
            all(abs(x-counts[0]*(4-j)/4) < 1 for j, x in enumerate(counts)), "subset sizes")
    order = [(1, 2), (4, 2), (1, 1), (4, 1)]
    require([(int(r["batch"]), int(r["threads"])) for r in table("batch_times")] == order+order[::-1],
            "crossover design")
    reference, loads = {}, {r["workload"] for r in table("loads")}
    for x in table("batch_checks"):
        i = int(x["trial"])
        k = x["region"], x["workload"], x["markers"]
        require(x["workload"] in loads and 0 <= int(x["region"]) < 12 and x["markers"] in ("all", "tv"),
                "audit labels")
        if i == 1:
            reference[k] = x
        fields = [int(x[m]) for m in ("phased", "unordered", "probabilities", "confidence")]
        require(int(x["sites"]) > 0 and reference[k]["sites"] == x["sites"] and
                all(0 <= v <= int(x["sites"]) for v in fields) and fields[0] >= fields[1] and
                fields[2] >= fields[3], "marker counts")
        require((x["decoded"] == reference[k]["decoded"]) == (sum(fields) == 0), "decoded hash")
    require(len(reference) == 96, "reference grid")
    for row in table("repeatability"):
        n = int(row["sample_regions"])
        require(n == 48 and int(row["differing"]) ==
                (n if (row["batch"], row["threads"]) == ("4", "2") else 0), "reported repeats")
    times = table("resources")
    require({r["step"] for r in times} == {"regions", "smoke", "screen", "complete", "batch"} and
            all(int(r["exit_status"]) == 0 for r in times) and
            round(sum(float(r["wall_s"]) for r in times)) == 486, "recorded machine time")


if __name__ == "__main__":
    provenance()
    arithmetic()
    matrices()
    whole()
    schedule()
    with TemporaryDirectory() as d:
        run(Path(d))
        for f in Path(d).glob("*.tsv"):
            require(digest(f) == digest(OUT/f.name), f.name)
    print("PASS public input identities, count arithmetic, 90 timings, 60 region checks,")
    print("     8 batch trials, 3 full-screen attempts and all derived tables")
