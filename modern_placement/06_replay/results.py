"""Evaluate frozen choices and re-run each policy with one person removed."""
from collections import Counter, defaultdict
from itertools import combinations

from audit import authenticate
from replay import CYCLES, MODELS, Engine, oracle
from study import DEPTH, OUT, key, overlap, read, require, save, sources


def frac(n, total):
    return round(n/total, 8) if total else "NA"


def evidence(engine, out):
    first, final = [read(out/(n+".tsv")) for n in ("check", "audit")]
    status = oracle(first)
    passed = defaultdict(list)
    both = defaultdict(list)
    tested = Counter()
    for x, y in zip(first, final, strict=True):
        require(list(x.items())[:9] == list(y.items())[:9], "held segment alignment")
        ab = x["a"], x["b"]
        if x["result"] == "pass":
            passed[ab].append(x)
            if y["result"] != "sparse":
                tested[ab] += 1
            if y["result"] == "pass":
                both[ab].append(x)
    rows = []
    for ab in combinations(engine.med, 2):
        initial = status(*ab)
        repeated = len(both[ab])
        result = ("pass" if repeated else "fail" if tested[ab] else
                  "sparse" if initial == "pass" else "not_admitted")
        rows.append(dict(a=ab[0], b=ab[1], check=initial, admitted=len(passed[ab]),
                         assessable=tested[ab], replicated=repeated, audit=result))
    save(out, "pairs", rows)
    return status, both


def covers(win, tracts):
    return any(overlap(win["chrom"], win["start_cm"], win["end_cm"],
                       x["chrom"], x["start_cm"], x["end_cm"]) for x in tracts)


def assess(log, engine, both):
    alive, kept, rows = set(), {}, []
    for x in log:
        a, b = x["origin"], x["target"]
        ab = key(a, b)
        t = both[ab]
        hit = bool(t)
        linked = hit and (a == x["root"] or a in alive)
        matched = covers(engine.windows[int(x["window"])], t)
        if linked:
            require(b not in alive, "distinct reached people")
            alive.add(b)
            kept[b] = ab
        rows.append(dict(**x, repeated=int(hit), linked=int(linked),
                         nominated=int(matched), nominated_linked=int(matched and linked),
                         blocked=int(hit and not linked), earlier=int(engine.year[b] < engine.year[a])))
    return rows, alive, kept


def metrics(rows):
    eligible = [r for r in rows if int(r["available"]) >= 6]
    requested = len(eligible)
    opened = sum(r["check"] == "pass" for r in eligible)
    repeated = sum(r["repeated"] for r in eligible)
    connected = [r for r in eligible if r["linked"]]
    edges = {key(r["origin"], r["target"]) for r in connected}
    return dict(requests=requested, no_tract=sum(r["check"] == "no_tract" for r in eligible),
                first_sparse=sum(r["check"] == "sparse" for r in eligible),
                first_fail=sum(r["check"] == "fail" for r in eligible), passed=opened,
                unreplicated=opened-repeated, failure_fraction=frac(opened-repeated, opened),
                repeated=repeated, blocked=repeated-len(connected), reached=len(connected),
                via_partner=sum(int(r["depth"]) > 1 for r in connected),
                earlier=sum(r["earlier"] for r in connected),
                unique_pairs=len(edges), unique_targets=len({r["target"] for r in connected}),
                changed=sum(r["partner"] != "none" for r in eligible),
                location=sum(r["nominated_linked"] for r in eligible))


def benchmarks(engine, both, rows, out):
    data, _ = sources("audit")
    cases = sorted({key(r["a"], r["b"]) for r in data["benchmark"]})
    require(len(cases) == 6, "previously studied pairs")
    reads = {(key(r["iid1"], r["iid2"]), r["stratum"]): r for r in data["reads"]
             if r["domain"] == "AUT" and r["metric_type"] == "READ_P0"}
    table = []
    for a, b in cases:
        possible = [k for k, v in ((a, b), (b, a)) if engine.year[k] >= engine.year[v]]
        runs = [r for r in rows if r["root"] in possible and key(r["origin"], r["target"]) == (a, b)]
        for d in DEPTH:
            for model in MODELS:
                found = [r for r in runs if int(r["retained"]) == d and r["model"] == model and r["linked"]]
                table.append(dict(a=a, b=b, retained=d, model=model, eligible_directions=len(possible),
                                  replicated_segments=len(both[a, b]), recovered=len(found),
                                  round1=sum(int(r["cycle"]) == 1 for r in found),
                                  nominated=sum(r["nominated_linked"] for r in found),
                                  read_ratio=reads.get(((a, b), "ALL_TRIM2"), {}).get("ratio_in_out", "NA"),
                                  read_tv_ratio=reads.get(((a, b), "ALL_TRIM2_TV"), {}).get("ratio_in_out", "NA")))
    save(out, "benchmarks", table)


def forecast_changes(engine, out):
    f, u = [read(out/("forecast_"+name+".tsv")) for name in ("fixed", "updated")]
    ledger = []
    for o in engine.old:
        fixed, updated = [{r["medieval"]: r for r in t if r["older"] == o} for t in (f, u)]
        direct, revised = [{k for k, r in t.items() if int(r["rank"]) <= 3} for t in (fixed, updated)]
        ledger.append(dict(older=o, updated_windows=sum(fixed[k]["window"] != updated[k]["window"] for k in fixed),
                           changed_ranks=sum(fixed[k]["rank"] != updated[k]["rank"] for k in fixed),
                           shared_top3=len(direct & revised), added=",".join(sorted(revised-direct)) or "none",
                           removed=",".join(sorted(direct-revised)) or "none"))
    save(out, "forecast_changes", ledger)


def run(out=OUT):
    authenticate(out)
    e = Engine(out)
    check, both = evidence(e, out)
    forecast_changes(e, out)
    logs = defaultdict(list)
    for r in read(out/"requests.tsv"):
        logs[r["root"], int(r["retained"]), r["model"]].append(r)
    all_rows, summaries, waves, seeds, differences = [], [], [], [], []
    count = {a: sum(b != a and e.year[b] <= e.year[a] for b in e.med) for a in e.med}
    n = sum(v >= 6 for v in count.values())
    scores = {}
    for d in DEPTH:
        reached, by_pair = {}, {}
        for m in MODELS:
            policy = []
            for a in e.med:
                assessed, members, pairs = assess(logs[a, d, m], e, both)
                reached[a, m] = members
                by_pair[a, m] = pairs
                seeds.append(dict(root=a, retained=d, model=m, available=count[a],
                                  primary=int(count[a] >= 6), requested=len(assessed), reached=len(members),
                                  people=",".join(sorted(members)) or "none"))
                policy.extend(assessed)
            all_rows.extend(policy)
            z = metrics(policy)
            scores[d, m] = z
            summaries.append(dict(retained=d, model=m, starts=n, budget=6*n,
                                  mean=frac(z["reached"], n), **z))
            for cycle in CYCLES:
                one = [r for r in policy if int(r["cycle"]) == cycle]
                waves.append(dict(retained=d, model=m, cycle=cycle, **metrics(one)))
        for r in e.med:
            if count[r] < 6:
                continue
            for m in MODELS[1:]:
                f, p = reached[r, "fixed"], reached[r, m]
                differences.append(dict(root=r, retained=d, model=m, fixed=len(f), reached=len(p),
                                        delta=len(p)-len(f), added=",".join(sorted(p-f)) or "none",
                                        lost=",".join(sorted(f-p)) or "none"))
    save(out, "audit_log", all_rows)
    save(out, "totals", summaries)
    save(out, "cycles", waves)
    save(out, "starts", seeds)
    save(out, "changes", differences)
    benchmarks(e, both, all_rows, out)
    omit = []
    for drop in e.med:
        starts = [a for a in e.med if a != drop and count[a] - int(e.year[drop] <= e.year[a]) >= 6]
        tally = {m: sum(len(assess(e.search(a, 100, m, check, exclude=drop), e, both)[1])
                        for a in starts) for m in MODELS}
        omit.append(dict(omitted=drop, starts=len(starts), **tally, gain=tally["combined"]-tally["fixed"],
                         interval_gain=tally["combined"]-tally["expand"]))
    save(out, "omit", omit)
    gates = []
    for d in DEPTH:
        for m in ("fixed", "expand"):
            gain = scores[d, "combined"]["reached"]-scores[d, m]["reached"]
            gates.append(dict(test="combined_minus_"+m, retained=d, value=gain, passed=int(gain > 0)))
    for k, name in [("gain", "minimum_gain_over_fixed"), ("interval_gain", "minimum_gain_over_expansion")]:
        value = min(r[k] for r in omit)
        gates.append(dict(test=name, retained=100, value=value, passed=int(value > 0)))
    f, c = scores[100, "fixed"], scores[100, "combined"]
    delta = c["failure_fraction"]-f["failure_fraction"]
    gates.append(dict(test="change_in_unreplicated_fraction", retained=100,
                      value=round(delta, 8), passed=int(delta <= 0)))
    save(out, "tests", gates)


if __name__ == "__main__":
    run()
