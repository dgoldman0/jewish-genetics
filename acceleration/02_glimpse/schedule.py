"""Route three or twelve clients to the Radeon, measuring shared load in each timed run."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import resource
from statistics import mean
from tempfile import TemporaryDirectory
from threading import Event, Thread
from time import perf_counter

from pilot import HERE, PILOT, OUT, WORK, decoded, read, require, source, write
from workload import N, REGIONS, one, prepare

BUSY, = Path("/sys/class/drm").glob("card[0-9]*/device/gpu_busy_percent")
TICKS = os.sysconf("SC_CLK_TCK")


def counters():
    with open("/proc/stat") as f:
        times = list(map(int, f.readline().split()[1:]))
    system = sum(times[i] for i in (0, 1, 2, 5, 6))/TICKS
    own = 0
    for group in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN):
        usage = resource.getrusage(group)
        own += usage.ru_utime+usage.ru_stime
    return system, own


def monitor(stop, values):
    while not stop.wait(.25):
        values.append(int(BUSY.read_text()))


def execute(tmp):
    prepare(tmp)
    inputs = read(OUT/"inputs.tsv")
    inputs.extend(source(p, "Three-region scheduling rules", "repo")
                  for p in (HERE/"schedule.py", PILOT/"outputs/batch_jobs.tsv"))
    write("inputs", {r["source"]: r for r in inputs}.values(), OUT)
    markers = {int(r["region"]): int(r["records"]) for r in read(PILOT/"outputs/chunks.tsv") if r["trial"] == "1"}
    big = set(sorted(REGIONS, key=markers.get, reverse=True)[:3])
    require(big == {4, 6, 10}, "three largest marker lists")
    old = read(PILOT/"outputs/batch_jobs.tsv")
    for t in ("4", "5"):
        times = {int(r["chunk"].split("_")[0][1:]): float(r["elapsed_s"]) for r in old if r["trial"] == t}
        slow = set(sorted(times, key=times.get, reverse=True)[:3])
        require(slow == {6, 10, 11}, "three longest prior CPU runs")
    baseline = {int(r["region"]): r["decoded"] for r in read(OUT/"batch_agreement.tsv")
                if r["trial"] == "1" and r["method"] == "installed"}
    one((tmp, 0, "warm", "installed", False))
    routes = {"largest": big, "longest": slow}
    methods = ("installed", "packed", "largest", "longest", "direct")
    rows, load = [], []
    for t, order in enumerate((methods, methods[::-1]), 1):
        for pos, mode in enumerate(order):
            tag = f"dispatch_{t}_{mode}"

            def worker(i):
                path = mode
                if mode in routes:
                    path = "direct" if i in routes[mode] else "packed"
                start = perf_counter()
                _, bcf, _ = one((tmp, i, tag, path, False))
                return path, bcf, perf_counter()-start

            stop, values = Event(), []
            sensor = Thread(target=monitor, args=(stop, values), daemon=True)
            sensor.start()
            try:
                system, own = counters()
                start = perf_counter()
                with ThreadPoolExecutor(max_workers=N) as pool:
                    jobs = list(pool.map(worker, REGIONS))
                seconds = perf_counter()-start
                total, used = counters()
            finally:
                stop.set()
                sensor.join()
            outside = (total-system-used+own)/seconds
            require(values and 0 <= min(values) <= max(values) <= 100, "device measurements")
            for i, (path, bcf, elapsed) in enumerate(jobs):
                h = decoded(bcf)
                require(h == baseline[i], "scheduled record mismatch")
                rows.append(dict(trial=t, position=pos, method=mode, region=i, implementation=path,
                                 elapsed_s=round(elapsed, 7), wall_s=round(seconds, 7), decoded=h))
            load.append(dict(trial=t, method=mode, wall_s=round(seconds, 7),
                             system_busy_cpu_s=round(total-system, 6), command_cpu_s=round(used-own, 6),
                             other_cpus=round(outside, 5), gpu_samples=len(values),
                             gpu_mean_pct=round(mean(values), 3), gpu_peak_pct=max(values)))
            print(tag, round(seconds, 3), "s", round(outside, 2), "other CPUs", round(mean(values)), "% GPU")
            write("schedule", rows, OUT)
            write("load", load, OUT)


if __name__ == "__main__":
    with TemporaryDirectory(dir=WORK) as folder:
        execute(Path(folder))
