"""Summarize separately the fixed replay and the count-only device comparisons."""
from statistics import median

from shared_run import OUT, read, write


def table(name):
    return read(OUT/(name+".tsv"))


def comparisons():
    seed, grow, fresh, warm, repeat = table("reuse")
    built, extended, repeated = table("compact")
    npu, = table("full")
    gpu, = table("gpu_control")
    for label, sample, ref, baseline in (
            ("cpu_light", fresh, "cpu_light", fresh),
            ("reuse", grow, "cpu_light", fresh),
            ("reuse_repeat", warm, "cpu_light", fresh),
            ("cpu_busy", repeat, "cpu_busy", repeat),
            ("compact", extended, "cpu_busy", repeat),
            ("compact_repeat", repeated, "cpu_busy", repeat),
            ("npu", npu, "cpu_busy", repeat),
            ("radeon", gpu, "cpu_busy", repeat)):
        def elapsed(key):
            return float(sample[key])
        total = elapsed("elapsed_s")
        ratio = total/float(baseline["elapsed_s"])
        yield dict(method=label, cpu_reference=ref, other_cpu=sample["other_cpu"],
                   computed=sample["computed"], calibration_s=sample["calibration_s"],
                   pairs_s=sample["compute_s"], remaining_s=round(total-elapsed("calibration_s")-
                                                                  elapsed("compute_s"), 6),
                   elapsed_s=total, saved_pct=round(100*(1-ratio), 3), speedup=round(1/ratio, 4),
                   tables=sample["matched"])


def counts():
    for run in ("counts", "fixed"):
        data = table(run)
        keys = sorted({(int(r["queries"]), r["method"]) for r in data})
        for size, name in keys:
            items = [r for r in data if int(r["queries"]) == size and r["method"] == name]
            values = [float(r["elapsed_ms"]) for r in items]
            yield dict(run=run, queries=size, pairs=500*size, method=name, trials=len(items),
                       median_ms=round(median(values), 6), min_ms=min(values), max_ms=max(values),
                       pack_ms=round(median(float(r.get("pack_ms", 0)) for r in items), 6),
                       device_ms=round(median(float(r.get("device_ms", 0)) for r in items), 6))


def build(dest=OUT):
    write("summary", comparisons(), dest)
    write("count_summary", counts(), dest)


if __name__ == "__main__":
    build()
