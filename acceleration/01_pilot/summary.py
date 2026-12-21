"""Derive compact comparisons from individual time and accuracy records."""
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import original, registered_metadata
from common import OUT, REPLAY, ROOT, read, require, source, write


def table(name):
    return read(OUT/(name+".tsv"))


def med(rows, key):
    return median(float(r[key]) for r in rows)


def result(name, a, b, limit, exact=True):
    x, y = median(a), median(b)
    wins = sum(i > j for i, j in zip(a, b, strict=True))
    return dict(comparison=name, baseline_s=round(x, 8), test_s=round(y, 8),
                throughput=round(x/y, 5), savings_pct=round(100*(x-y)/x, 3),
                wins=wins, runs=len(a), reproducible=int(exact),
                faster=int(x/y >= limit and wins == len(a)))


def regions():
    trials, raw, logged = map(table, ("regions", "chunks", "components"))
    require(len(trials) == 4 and len(raw) == len(logged) == 60, "timing inventory")
    require([(r["trial"], r["region"]) for r in raw] == [(r["trial"], r["region"]) for r in logged],
            "alignment of timers")
    require(len({(r["region"], r["trial"]) for r in raw}) == 60 and
            len({(r["region"], r["records"], r["decoded"]) for r in raw}) == 15 and
            len({(r["arrays"], r["decoded"], r["matched"], r["reads"]) for r in trials}) == 1,
            "equivalent files")
    require([r["threads"] for r in trials] == list("2112"), "thread schedule")
    def times(n):
        return [float(r["phase_index_s"]) for r in trials if int(r["threads"]) == n]
    out = result("one_input_four_threads", times(2), times(1), 1.2)
    elapsed = sum(float(r["fit_s"]) for r in raw)
    profile = [dict(timer=k, sum_s=round(sum(float(r[k]) for r in logged), 3),
                    share_pct=round(sum(float(r[k]) for r in logged)*100/elapsed, 3))
               for k in ("hmm_s", "selection_s", "parse_s", "bam_s", "write_s")]
    profile.append(dict(timer="wall_sum", sum_s=round(elapsed, 3), share_pct=100))
    return out, profile


def screen():
    times = table("timings")
    accuracy = table("accuracy")
    require(len(times) == 90 and len(accuracy) == 50, "matrix trial count")
    rows = []
    for size in ("32", "256", "1024"):
        group = defaultdict(list)
        for r in times:
            if r["rows"] == size:
                group[r["method"]].append(r)
        require(set(group) == {"reference1", "reference4", "centered1", "centered4", "radeon"}
                and all(len(v) == 6 for v in group.values()), "matrix method count")
        values = {k: med(v, "seconds") for k, v in group.items()}
        best = min(v for k, v in values.items() if k != "radeon")
        gpu = values["radeon"]
        measured = [r for r in accuracy if r["method"] == "radeon" and r["panel"] == size]
        rows.append(dict(rows=size, pairs=int(size)*500, **{k+"_ms": round(values[k]*1000, 5)
                                                         for k in sorted(values)},
                         speed_vs_best_cpu=round(best/gpu, 4), speed_vs_reference4=round(values["reference4"]/gpu, 4),
                         exact_counts=int(all(int(r["overlap_errors"]) == int(r["mismatch_errors"]) == 0
                                              for r in measured)),
                         pass_speed=int(best/gpu >= 1.5)))
    return rows


def batches():
    trials, checks, jobs = map(table, ("batch_times", "batch_checks", "batch_jobs"))
    require(len(trials) == 8 and len(checks) == 8*12*4*2, "batch records")
    groups, by_run = defaultdict(list), defaultdict(dict)
    measures = []
    for t in trials:
        key = (int(t["batch"]), int(t["threads"]))
        idx = t["trial"]
        block = [r for r in jobs if r["trial"] == idx]
        require(len(block) == int(t["chunks"]) == 48//key[0] and
                int(t["workers"])*key[1] == 12, "batch workload")
        groups[key].append(idx)
        for r in checks:
            if r["trial"] == idx:
                by_run[idx][r["region"], r["workload"], r["markers"]] = r["decoded"]
        require(len(by_run[idx]) == 96, "unique region files")
        for m in ("all", "tv"):
            subset = [r for r in checks if r["trial"] == idx and r["markers"] == m]
            measured = {field: sum(int(r[field]) for r in subset)
                        for field in ("sites", "phased", "unordered", "probabilities", "confidence")}
            measures.append(dict(**t, markers=m, **measured,
                                 identical=int(by_run[idx] == by_run["1"]),
                                 repeated=int(by_run[idx] == by_run[groups[key][0]]) if len(groups[key]) == 2 else "NA",
                                 hmm_s=round(sum(float(x["hmm_s"]) for x in block), 3),
                                 selection_s=round(sum(float(x["selection_s"]) for x in block), 3)))
    seconds = {r["trial"]: float(r["wall_s"]) for r in trials}

    def compare(name, initial, final):
        a, b = groups[initial], groups[final]
        require(len(a) == len(b) == 2, "paired timings")
        same = all(by_run[i] == by_run[a[0]] for i in a+b)
        return result(name, [seconds[i] for i in a], [seconds[i] for i in b], 1.2, same)
    summary = [compare("batch_at_six_regions", (1, 2), (4, 2)),
               compare("batch_at_twelve_regions", (1, 1), (4, 1)),
               compare("twelve_regions_single", (1, 2), (1, 1)),
               compare("twelve_regions_batched", (4, 2), (4, 1))]
    repeats = []
    for (batch, threads), (a, b) in sorted(groups.items()):
        for label in ("all", "tv"):
            grid = [k for k in by_run[a] if k[2] == label]
            different = sum(by_run[a][k] != by_run[b][k] for k in grid)
            repeats.append(dict(batch=batch, threads=threads, first=a, second=b, markers=label,
                                sample_regions=len(grid), differing=different))
    return summary, measures, repeats


def run(out=OUT):
    baseline, profile = regions()
    comparison, checks, repeats = batches()
    write("batch_summary", checks, out)
    write("repeatability", repeats, out)
    write("schedules", [baseline, *comparison], out)
    write("screen_summary", screen(), out)
    write("profile", profile, out)
    manifest = table("regions_inputs") + table("screen_inputs")
    stage3 = ROOT/"tarrega_erfurt_kinship/03_diploid_imputation_ancibd/stage3_glimpse2_impute.py"
    manifest.append(source(stage3, "Medieval batch design at 37ec2e9", "repo"))
    for p in sorted(REPLAY.glob("*.py")) + sorted((REPLAY/"outputs").glob("*.tsv")):
        if original(p.relative_to(ROOT)) not in {r["source"] for r in manifest}:
            n, h = registered_metadata(p)
            manifest.append(dict(origin="repo", source=original(p.relative_to(ROOT)),
                                 accession="Frozen replay at 37ec2e9", bytes=n, sha256=h))
    write("inputs", manifest, out)


if __name__ == "__main__":
    run()
