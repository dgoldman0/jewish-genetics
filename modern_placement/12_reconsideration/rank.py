"""Freeze rankings and the timing audit without loading any external relationship calls."""
import argparse
from collections import defaultdict
from pathlib import Path

from inputs import (BUDGETS, GRAPHS, METHODS, ORDER, OUT, REPLAY, Sources, digest,
                    landscape, require, save)

STRATEGIES = ("direct", "contacts", "overlap", "mixed")


def alternate(direct, overlap):
    result, seen = [], set()
    streams = [iter(direct), iter(overlap)]
    while streams:
        remaining = []
        for stream in streams:
            for candidate in stream:
                if candidate not in seen:
                    seen.add(candidate)
                    result.append(candidate)
                    remaining.append(stream)
                    break
        streams = remaining
    return result


def linked(panel):
    from genetic_network.reconsider import pair
    return {pair(e.a, e.b) for e in panel.links}


def locality(panel, p):
    a, b = (panel.people[k]["site"] for k in p)
    return "within" if a == b else "cross"


def rankings(graph, panel, scores, hidden=None):
    from genetic_network.reconsider import ranked, signals, strength
    found = signals(panel.links, panel.minimum, hidden=hidden)
    pool = set(scores) - linked(panel)
    if hidden:
        pool.add(hidden)
    require(found.keys() <= pool, "Unexpected suggestion")
    direct = sorted(pool, key=lambda p: (-scores[p], p))
    overlap = ranked(found)
    contacts = sorted(found, key=lambda p: (-len(found[p]), p))
    mixed = alternate(direct, overlap)
    require(len(mixed) == len(pool) and set(mixed) == pool, "Incomplete mixed list")
    orders = dict(direct=direct, contacts=contacts, overlap=overlap, mixed=mixed)
    ranks = {s: {p: i for i, p in enumerate(order, 1)} for s, order in orders.items()}
    ties = {}
    for s, metric in (("contacts", len), ("overlap", strength)):
        positions = defaultdict(list)
        for p, i in ranks[s].items():
            positions[metric(found[p])].append(i)
        ties[s] = {p: (ix[0], ix[-1]) for p in found for ix in [positions[metric(found[p])]]}
    rows = []
    for p in [hidden] if hidden else sorted(pool):
        n, length, count = strength(found.get(p, ()))
        row = dict(graph=graph, a=p[0], b=p[1], site=locality(panel, p), pool=len(pool),
                   eligible=len(found), score=scores[p], n_contacts=count, shared=n, longest_cm=length)
        for s in STRATEGIES:
            row[s] = ranks[s].get(p, 0)
            if s in ties:
                row[s+"_min"], row[s+"_max"] = ties[s].get(p, (0, 0))
        rows.append(row)
    if hidden:
        from genetic_network.reconsider import pair
        held = [e for e in panel.links if pair(e.a, e.b) == hidden]
        common = [s for w in found.get(hidden, ()) for s in w.overlaps]
        matches = [m for e in held for s in common if (m := e.span.intersect(s, panel.minimum))]
        rows[0].update(held=len(held), matched_cm=max((m.length for m in matches), default=0))
    return rows


def summarize(folds):
    rows = []
    for graph in GRAPHS:
        for site in ("all", "within", "cross"):
            subset = [x for x in folds if x["graph"] == graph and site in ("all", x["site"])]
            for budget in BUDGETS:
                direct = {i for i, r in enumerate(subset) if 0 < r["direct"] <= budget}
                for s in STRATEGIES:
                    hits = {i for i, r in enumerate(subset) if 0 < r[s] <= budget}
                    sizes = [min(budget, r["eligible"] if s in ("contacts", "overlap") else r["pool"])
                             for r in subset]
                    pool = subset[0]["pool"]
                    rows.append(dict(graph=graph, site=site, budget=budget, ranking=s,
                                     cases=len(subset), pool=pool, reviews=sum(sizes),
                                     short_lists=sum(v < budget for v in sizes),
                                     random=f"{len(subset)*budget/pool:.4f}",
                                     recovered=len(hits), gained=len(hits-direct), lost=len(direct-hits),
                                     same_locus=sum(subset[i]["matched_cm"] > 0 for i in hits)))
    return rows


def trace(panel, scores, sequence):
    """Observe only actual completed rounds. Also record signals that arrive too late."""
    from genetic_network.reconsider import pair, signals
    rounds, checked = defaultdict(list), {}
    accepted = linked(panel)
    for r in sequence:
        if r["start"] != "ROQ4":
            continue
        p = pair(r["path"].split(">")[-1], r["target"])
        require(p in scores and p not in checked and (r["outcome"] == "pass") == (p in accepted),
                f"Inconsistent return {p}")
        turn = int(r["round"])
        checked[p] = (turn, r["outcome"])
        if p in accepted:
            rounds[turn].append(p)
    require(len(checked) == 142 and sum(map(len, rounds.values())) == 43, "ROQ4 replay")
    first, overlap, completed, links = {}, {}, set(), []
    for turn in range(1, max(t for t, _ in checked.values())+1):
        if not rounds[turn]:
            continue
        links.extend(e for e in panel.links if pair(e.a, e.b) in rounds[turn])
        completed.update(rounds[turn])
        possible = signals(links, panel.minimum)
        # A pair may pass before or within the round that brings its first mutual contact.
        for p in sorted(completed - overlap.keys()):
            possible[p] = signals(links, panel.minimum, hidden=p).get(p, ())
        for p, contacts in possible.items():
            if contacts:
                first.setdefault(p, turn)
            if any(c.best for c in contacts):
                overlap.setdefault(p, turn)

    def timing(t, seen):
        if not t:
            return "absent"
        if not seen:
            return "unreviewed"
        return "advance" if t < seen else "same" if t == seen else "later"

    rows = []
    for p in sorted(scores):
        turn, status = checked.get(p, (0, "unreviewed"))
        t, u = first.get(p, 0), overlap.get(p, 0)
        rows.append(dict(a=p[0], b=p[1], site=locality(panel, p), tested=turn, outcome=status,
                         contact=t, contact_timing=timing(t, turn), overlap=u, overlap_timing=timing(u, turn),
                         in_full_graph=int(p in accepted)))
    return rows


def freeze(src, out):
    from genetic_network.reconsider import review
    panels, scores = landscape(src)
    frozen, folds, requests, witnesses = [], [], [], []
    for graph, panel in panels.items():
        for p in sorted(linked(panel)):
            folds.extend(rankings(graph, panel, scores, p))
        full = rankings(graph, panel, scores)
        frozen.extend(full)
        before = review(panel, methods=METHODS, limit=max(BUDGETS))
        ranking = {(r["a"], r["b"]): r["rank"] for r in before["suggestions"][0]}
        require(all(r["overlap"] == ranking.get((r["a"], r["b"]), 0) for r in full), graph)
        requests.extend(dict(graph=graph, rank=ranking[r["a"], r["b"]], **r)
                        for r in before["requests"][0])
        witnesses.extend(dict(graph=graph, **r) for r in before["witnesses"][0])
    order = trace(panels["original"], scores, src.rows(ORDER, REPLAY))
    out.mkdir(exist_ok=True, parents=True)
    tables = dict(folds=folds, recovery=summarize(folds), rankings=frozen, requests=requests,
                  witnesses=witnesses, timing=order, rank_inputs=src.inputs)
    lock = []
    for name, rows in tables.items():
        dest = out/(name+".tsv")
        save(dest, rows)
        lock.append(dict(file=dest.name, rows=len(rows), sha256=digest(dest)))
    save(out/"lock.tsv", lock)
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, required=True)
    args = parser.parse_args()
    require(not (OUT/"lock.tsv").exists(), "Frozen rankings already exist. Use verify.py to replay.")
    sources = Sources(args.tool)
    sources.load_tool()
    try:
        freeze(sources, OUT)
    finally:
        sources.close()
