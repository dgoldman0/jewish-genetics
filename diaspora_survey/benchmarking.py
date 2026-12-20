"""Separate panel prediction accuracy, local errors and full pooled scan throughput."""
from math import sqrt
from survey import AM, STAGE, OUT, table, check, write


def benchmarks(out=OUT):
    scans, fits = [], []
    for name, filename, seconds in (("sweep", "README.md", 478), ("continent", "REPRODUCE.md", 1218)):
        source = STAGE/AM/name
        text = (source/filename).read_text()
        check(f"{seconds:,} seconds" in text, name)
        panel, = (r for r in table("setup", source/"outputs") if r["panel"] == "all")
        scans.append(dict(study=name, records=panel["people"], measured=panel["measured"],
                          markers=panel["markers"], tv=panel["tv"], seconds=seconds))
        for r in table("validation", source/"outputs"):
            if r["panel"] == "all":
                fits.append(dict(study=name, **r))
    write(out/"reference_runs.tsv", scans)
    write(out/"reference_fits.tsv", fits)


def compare(out):
    scans = table("reference_runs")
    duration = {r["stage"]: float(r["seconds"]) for r in table("duration")}
    run, = table("setup")
    scans.append(dict(study="combined", records=run["people"], measured=run["measured"],
                      markers=run["markers"], tv=run["tv"], seconds=duration["run"]))
    fits = table("reference_fits") + [dict(study="combined", **r) for r in table("validation")]
    for r in scans:
        n, m, s = int(r["records"]), int(r["measured"]), float(r["seconds"])
        r.update(possible=n*(n-1)//2, pairs_per_second=round(m/s, 2), ms_per_pair=round(s*1000/m, 4))
        for marker in ("all", "tv"):
            tests = [x for x in fits if x["study"] == r["study"] and x["markers"] == marker]
            check(len(tests) == 3 and all(x["stable"] == "1" for x in tests), "fit")
            if marker == "all":
                r["branches"] = ",".join(x["leaves"] for x in tests)
            for method in ("flat", "adaptive"):
                counts = sum(int(x["pairs"]) for x in tests)
                sse = sum(int(x["pairs"])*float(x[method+"_rmse"])**2 for x in tests)
                r[marker+"_"+method] = round(sqrt(sse/counts), 8)
            r[marker+"_reduction_pct"] = round(100*(1-r[marker+"_adaptive"]/r[marker+"_flat"]), 4)
    write(out/"scaling.tsv", scans)
    errors = []
    windows = table("regional")
    for marker in ("all", "tv"):
        series = [x for x in windows if x["markers"] == marker]
        count, supported, a, b = [sum(float(x[k]) for x in series)
                                  for k in ("evaluated","supported","squared_base","squared_regional")]
        errors.append(dict(markers=marker, windows=len(series), evaluated=int(count),
                           supported=int(supported), initial_rmse=round(sqrt(a/count), 8),
                           adjusted_rmse=round(sqrt(b/count), 8), change_pct=round(100*(sqrt(b/a)-1), 4)))
    write(out/"window_errors.tsv", errors)


if __name__ == "__main__":
    benchmarks()
