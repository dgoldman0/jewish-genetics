"""Recover ten measured schedules, then simulate admission with the same dispatcher."""
from heapq import heappop, heappush
from pathlib import Path
from statistics import mean, median
import sys

from dispatch import Dispatcher, Job

HERE = Path(__file__).resolve().parent
OUT, OLD, PILOT = HERE/"outputs", HERE.parent/"02_glimpse/outputs", HERE.parent/"01_pilot/outputs"
sys.path.insert(0, str(PILOT.parent))
from common import read, require, source, write

REGIONS = set(range(12))
METHODS = ("installed", "packed", "largest", "longest", "direct")
ROUNDS = (1, 2)


def top3(cost):
    return set(sorted(REGIONS, key=lambda i: (-cost[i], i))[:3])


def estimates():
    times = read(PILOT/"batch_jobs.tsv")
    reference = []
    for trial in ("4", "5"):
        rows = [r for r in times if r["trial"] == trial]
        values = {int(r["chunk"].split("_")[0][1:]): float(r["elapsed_s"]) for r in rows}
        require(len(rows) == 12 and values.keys() == REGIONS and top3(values) == {6, 10, 11},
                "earlier four-file CPU runs")
        reference.append(values)
    return {i: mean(row[i] for row in reference) for i in sorted(REGIONS)}


def observations(predicted):
    controls = [r for r in read(OLD/"batch_agreement.tsv")
                if (r["trial"], r["method"], r["markers"]) == ("1", "installed", "all")]
    hashes = {int(r["region"]): r["decoded"] for r in controls}
    require(len(controls) == 48 and all(hashes[int(r["region"])] == r["decoded"] for r in controls),
            "four targets in each archived file")
    counts = {int(r["region"]): int(r["records"]) for r in read(PILOT/"chunks.tsv") if r["trial"] == "1" and int(r["region"]) in REGIONS}
    require(hashes.keys() == counts.keys() == REGIONS and top3(counts) == {4, 6, 10}, "control regions")
    assigned = dict(installed=set(), packed=set(), largest=top3(counts),
                    longest=top3(predicted), direct=REGIONS)
    times = read(OLD/"schedule.tsv")
    walls = {(int(r["trial"]), r["method"]): float(r["wall_s"]) for r in read(OLD/"load.tsv")}
    require(len(times) == 120 and len(walls) == 10, "complete saved measurements")
    tables, observed = {}, []
    for trial, methods in zip(ROUNDS, (METHODS, METHODS[::-1])):
        for position, method in enumerate(methods):
            wall = walls[trial, method]
            group = [r for r in times if (int(r["trial"]), r["method"]) == (trial, method)]
            require(len(group) == 12 and {int(r["region"]) for r in group} == REGIONS, "unique jobs")
            costs = {}
            for r in group:
                i = int(r["region"])
                expected = "installed" if method == "installed" else ("direct" if i in assigned[method] else "packed")
                require(r["implementation"] == expected and int(r["position"]) == position and
                        r["decoded"] == hashes[i] and float(r["wall_s"]) == wall, "archived assignment")
                costs[i] = float(r["elapsed_s"])
                require(0 < costs[i] <= wall, "archived process time")
            tables[trial, method] = costs
            last = max(costs, key=costs.get)
            observed.append(dict(trial=trial, method=method, gpu_jobs=len(assigned[method]),
                                 last_region=last, longest_s=costs[last], wall_s=wall,
                                 gap_s=round(wall-costs[last], 7)))
    return tables, observed


def simulate(predicted, costs, trial, workers, policy, assumption):
    """Only earlier CPU estimates affect priority. Service costs enter *after* admission."""
    fixed = top3(predicted)
    jobs = [Job(i, p, policy == "dynamic" or i in fixed) for i, p in predicted.items()]
    cap = 0 if policy == "cpu" else 3
    q = Dispatcher(jobs, workers, cap)
    now, last, peak = 0., None, 0
    events, trace = [], []
    meta = dict(trial=trial, workers=workers, policy=policy, assumption=assumption)
    while q.pending or events:
        for i, mode in q.admit():
            # Reuse the measured three-client schedule unchanged on its original routes.
            if mode == "packed":
                origin = "packed" if policy == "cpu" or i in fixed else "longest"
                duration = costs[trial, origin][i]
            elif i in fixed or i in {4, 6, 10}:
                origin = "longest" if i in fixed else "largest"
                duration = costs[trial, origin][i]
            else:
                origin = "proxy_" + assumption
                if assumption == "scaled":
                    ratio = median(costs[trial, "longest"][j]/costs[trial, "packed"][j] for j in fixed)
                    duration = costs[trial, "longest"][i] * ratio
                elif assumption == "equal":
                    duration = costs[trial, "longest"][i]
                elif assumption == "crowded":
                    duration = costs[trial, "direct"][i]
                else:
                    raise ValueError("missing three-client cost")
            end = round(now + duration, 9)
            heappush(events, (end, i))
            trace.append(dict(**meta, region=i, predicted_s=round(predicted[i], 7), mode=mode,
                              source=origin, start_s=now, finish_s=end))
        peak = max(peak, q.busy)
        require(q.busy <= cap and len(q.running) <= workers, "admission limits")
        now = events[0][0]
        while events and events[0][0] == now:
            _, last = heappop(events)
            q.finish(last)
    require(q.completed == REGIONS and not q.running and not q.failed, "completion")
    direct = [r for r in trace if r["mode"] == "direct"]
    return dict(**meta, gpu_jobs=len(direct), peak_gpu=peak, reused=len(direct)-peak,
                proxy=sum(r["source"].startswith("proxy_") for r in trace),
                last_region=last, finish_s=now), trace


def generate(out):
    predicted = estimates()
    costs, observed = observations(predicted)
    summary, detail = [], []
    for trial in ROUNDS:
        for workers in (12, 6):
            for policy in ("cpu", "fixed", "dynamic"):
                choices = ("scaled", "equal", "crowded") if workers == 6 and policy == "dynamic" else ("archived",)
                for assumption in choices:
                    result, rows = simulate(predicted, costs, trial, workers, policy, assumption)
                    summary.append(result)
                    detail.extend(rows)
    write("observed", observed, out)
    write("replay", summary, out)
    write("dispatch", detail, out)


if __name__ == "__main__":
    generate(OUT)
    rows = read(OUT/"inputs.tsv")
    rows.extend(source(p, "Archived four-file controls and wall times", "repo") for p in
                (OLD/"batch_agreement.tsv", OLD/"load.tsv"))
    write("inputs", {r["source"]: r for r in rows}.values(), OUT)
