"""Summarize complete work units without pooling incomparable regions or timings."""
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/"01_pilot"
sys.path.insert(0, str(PILOT))
from common import read, require, write

OUT = HERE/"outputs"
MODES = ("installed", "cpu", "packed", "mixed", "combined", "direct", "gpu")
REGIONS = (0, 6, 14)
CHECKS = ("mixed", "combined", "direct", "gpu")
TRIALS = (1, 2)


def table(name):
    return read(OUT/(name+".tsv"))


def summarize(rows, regions, parallel=False):
    methods = sorted({r["method"] for r in rows}, key=MODES.index)
    result = []
    for mode in methods:
        sample = [r for r in rows if r["method"] == mode and int(r["region"]) in regions]
        if not sample:
            continue
        trials = [[r for r in sample if int(r["trial"]) == t] for t in TRIALS]
        if not all(sorted(int(r["region"]) for r in trial) == list(regions) for trial in trials):
            continue
        if parallel:
            require(all(len({r["wall_s"] for r in s}) == 1 for s in trials), "parallel elapsed")
            a, b = [float(t[0]["wall_s"]) for t in trials]
        else:
            a, b = [sum(float(r["elapsed_s"]) for r in t) for t in trials]
        result.append(dict(schedule="concurrent" if parallel else "serial",
                           regions=",".join(map(str, regions)), method=mode,
                           first_s=round(a, 7), second_s=round(b, 7), median_s=round(median((a, b)), 8)))
    by_mode = {r["method"]: r for r in result}
    for r in result:
        passes = True
        for base in ("installed", "cpu", "packed"):
            c = by_mode[base]
            r["saved_pct_vs_"+base] = round(100*(1-r["median_s"]/c["median_s"]), 4)
            if base != "packed":
                passes &= (r["median_s"] <= .8*c["median_s"] and
                           all(r[k] < c[k] for k in ("first_s", "second_s")))
        r["timing_pass"] = int(passes)
    return result


def profile(rows):
    for mode in MODES[1:]:
        items = [r for r in rows if r["method"] == mode]
        def seconds(k):
            return sum(float(r[k]) for r in items)/2
        total = seconds("elapsed_s")
        person = seconds("person_s")
        posterior = seconds("cpu_s")+seconds("candidate_s")
        reference, rephase = seconds("selection_s"), seconds("rephase_s")
        yield dict(method=mode, regions="0" if mode == "gpu" else "0,6,14",
                   elapsed_s=round(total, 7), person_s=round(person, 7),
                   reference_s=round(reference, 7), posterior_s=round(posterior, 7),
                   rephase_s=round(rephase, 7), other_person_s=round(person-posterior-reference-rephase, 7),
                   outside_s=round(total-person, 7), person_pct=round(person/total*100, 4),
                   posterior_pct=round(posterior/total*100, 4),
                   **{k: round(seconds(k), 7) for k in ("setup_s", "cpu_scan_s", "transfer_s",
                                                        "gpu_scan_s", "blocks_s")})


def best_method(summary):
    eligible = [r for r in summary if r["schedule"] == "serial" and r["regions"] == "0,6,14"
                and r["method"] in ("combined", "direct") and r["timing_pass"]]
    return min(eligible, key=lambda r: r["median_s"])["method"] if eligible else None


def split_summary(rows):
    result = []
    for method in ("installed", "packed", "largest", "longest", "direct"):
        times, last = [], []
        for t in TRIALS:
            subset = [r for r in rows if r["method"] == method and int(r["trial"]) == t]
            require(len({r["wall_s"] for r in subset}) == 1, "common elapsed time")
            times.append(float(subset[0]["wall_s"]))
            last.append(max(subset, key=lambda r: float(r["elapsed_s"]))["region"])
        result.append(dict(method=method, first_s=times[0], second_s=times[1],
                           median_s=round(median(times), 8), longest_first=last[0], longest_second=last[1]))
    for row in result:
        passed = True
        for control in result[:2]:
            ratio = row["median_s"]/control["median_s"]
            row["saved_pct_vs_"+control["method"]] = round(100*(1-ratio), 4)
            passed &= ratio <= .8 and all(row[key] < control[key] for key in ("first_s", "second_s"))
        row["timing_pass"] = int(passed)
    return result


def build(dest):
    rows = table("timing")
    result = summarize(rows, REGIONS) + summarize(rows, (0,))
    if (OUT/"parallel.tsv").exists():
        result.extend(summarize(table("parallel"), REGIONS, True))
    write("summary", result, dest)
    write("profile", profile(rows), dest)
    if (OUT/"batch_timing.tsv").exists():
        # Each observation spans all twelve processes. Count its wall clock once.
        batch = [dict(r, region=0) for r in table("batch_timing")]
        totals = summarize(batch, (0,), True)
        for r in totals:
            r.update(regions="0-11", inputs=4)
        write("batch_summary", totals, dest)
    if (OUT/"schedule.tsv").exists():
        write("schedule_summary", split_summary(table("schedule")), dest)
    return best_method(result)


if __name__ == "__main__":
    print("Qualifying combined method", build(OUT))
