"""Exploratory shared check budget with no repeated pair in a study."""
from collections import defaultdict
from random import Random
from statistics import mean

from audit import authenticate
from replay import Engine, MODELS, CYCLES, oracle
from study import OUT, key, read, require, save


def step(known, links, year):
    available = set(known)
    for x, y in links:
        if x in known and year[x] >= year[y]:
            available.add(y)
        if y in known and year[y] >= year[x]:
            available.add(x)
    return available


def order_lists(e, active, graph, paid, interval):
    # A given origin has the same queue for all starting people using it.
    by_origin = {}
    for a in sorted(set.union(*active.values())):
        candidates = []
        for b in e.med:
            if b == a or e.year[b] > e.year[a] or key(a, b) in paid:
                continue
            v = e.priority(a, 100, a, b, graph[a] if interval else ())
            if v:
                candidates.append((-v[0], v[1], a, b))
        by_origin[a] = candidates
    return {root: sorted(t for a in members for t in by_origin[a]) for root, members in active.items()}


def allocate(queues, order, budget, global_order):
    chosen, seen = [], set()
    if global_order:
        queues = {"all": sorted(t for q in queues.values() for t in q)}
        order = ["all"]
    it = {a: iter(vals) for a, vals in queues.items()}
    while len(chosen) < budget:
        before = len(chosen)
        for root in order:
            for _, _, a, b in it[root]:
                if key(a, b) not in seen:
                    chosen.append((root, a, b))
                    seen.add(key(a, b))
                    break
            if len(chosen) == budget:
                break
        if before == len(chosen):
            break
    return chosen


def trial(e, orders, policy, check, hit):
    roots = sorted(orders[0])
    active = {a: {a} for a in roots}
    graph = defaultdict(set)
    paid, accepted, survived = set(), set(), set()
    detail = []
    reachable = set(roots)
    for cycle, order in zip(CYCLES, orders, strict=True):
        queues = order_lists(e, active, graph, paid, policy in ("combined", "interval"))
        batch = allocate(queues, order, 2*len(roots), policy == "pooled_fixed")
        for root, a, b in batch:
            k = key(a, b)
            require(k not in paid and e.year[a] >= e.year[b], "shared allocation")
            require(root == "all" or a in active[root], "new origin")
            paid.add(k)
            if check(a, b) == "pass":
                accepted.add(k)
                graph[a].add(b)
                graph[b].add(a)
                if k in hit:
                    survived.add(k)
            detail.append(dict(cycle=cycle, root=root, origin=a, target=b, replicated=int(k in survived)))
        if policy in ("combined", "expand", "unchecked"):
            allowed = paid if policy == "unchecked" else accepted
            active = {a: step(group, allowed, e.year) for a, group in active.items()}
        reachable = step(reachable, survived, e.year)
    connected = {k for k in survived if any(x in reachable and e.year[x] >= e.year[y]
                                           for x, y in (k, k[::-1]))}
    summary = dict(spent=len(paid), admitted=len(accepted), repeated=len(survived),
                   connected=len(connected), outside=len(reachable-set(roots)),
                   between_sites=sum(a.startswith("ROQ") != b.startswith("ROQ") for a, b in survived),
                   earlier=sum(e.year[a] != e.year[b] for a, b in survived))
    return summary, detail


def joint(e, out):
    check = oracle(read(out/"check.tsv"))
    hit = {(r["a"], r["b"]) for r in read(out/"pairs.tsv") if r["audit"] == "pass"}
    rng = Random(1349)
    runs, summary, example = [], [], []
    for cohort, roots in [("all", [a for a in e.med if sum(e.year[b] <= e.year[a] for b in e.med) >= 7]),
                          ("Tarrega", [a for a in e.med if a.startswith("ROQ")])]:
        for draw in range(100):
            order = [rng.sample(roots, len(roots)) for _ in CYCLES]
            for policy in MODELS + ("pooled_fixed",):
                row, log = trial(e, order, policy, check, hit)
                runs.append(dict(cohort=cohort, draw=draw, model=policy, starts=len(roots), **row))
                if not draw:
                    example.extend(dict(cohort=cohort, model=policy, **r) for r in log)
        for model in MODELS + ("pooled_fixed",):
            group = [r for r in runs if r["cohort"] == cohort and r["model"] == model]
            base = [r for r in runs if r["cohort"] == cohort and r["model"] == "fixed"]
            delta = [r["repeated"]-s["repeated"] for r, s in zip(group, base, strict=True)]
            summary.append(dict(cohort=cohort, model=model,
                                **{k: round(mean(r[k] for r in group), 3) for k in row},
                                low=min(r["repeated"] for r in group), high=max(r["repeated"] for r in group),
                                wins=sum(d > 0 for d in delta), losses=sum(d < 0 for d in delta)))
    save(out, "schedules", runs)
    save(out, "shared", summary)
    save(out, "example", example)


def controls(out):
    requested = {key(r["origin"], r["target"]) for r in read(out/"requests.tsv")
                 if r["model"] == "expand" and r["retained"] == "100"}
    grouped = defaultdict(list)
    for r in read(out/"exchange.tsv"):
        grouped[r["a"], r["b"]].append(r)
    ledger = []
    for ab, records in sorted(grouped.items()):
        real, *others = records
        require(real["original"] == "1" and all(r["original"] == "0" for r in others), "original first")
        good = sum(int(r["repeated"]) > 0 for r in others)
        ledger.append(dict(a=ab[0], b=ab[1], requested=int(ab in requested), others=len(others),
                           measurable=int(int(real["measured"]) > 0),
                           measurable_peers=sum(int(r["measured"]) > 0 for r in others),
                           original=int(int(real["repeated"]) > 0), peer_hits=good))
    save(out, "substitutions", ledger)
    rows = []
    for tag in ("all", "expand"):
        use = [r for r in ledger if r["others"] >= 3 and (tag == "all" or r["requested"])]
        rows.append(dict(group=tag, pairs=len(use), measured=sum(r["measurable"] for r in use),
                         passes=sum(r["original"] for r in use),
                         fraction=round(mean(r["original"] for r in use), 8),
                         substitutions=sum(r["others"] for r in use),
                         measured_peers=sum(r["measurable_peers"] for r in use),
                         peer_fraction=round(mean(r["peer_hits"]/r["others"] for r in use), 8)))
    save(out, "specificity", rows)


def run(out=OUT):
    authenticate(out)
    controls(out)
    joint(Engine(out), out)


if __name__ == "__main__":
    run()
