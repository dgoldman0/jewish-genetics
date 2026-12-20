"""Diagnostic comparisons selected after the primary search. See CONTEXT.md."""
from itertools import combinations
from collections import defaultdict

from cohort import ARMS, ids, key, references, roster, spans, intersect, overlap
from prepare import PRIOR, WEST, OUT, WORK, rows, save, check, sha, bindings

FOUR = ("I33810.TW", "I33886.TW", "I8373.AG", "I20571.AG")
CHR18 = (18, 31., 55.5)
GROUPS = ("selected", "replace_Balkans", "replace_Anatolia", "replace_both")


def assign(links, family, meta):
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    def number(i):
        return int(meta[i]["snps1240k"])

    def group(i):
        return meta[i]["region"], meta[i]["assay"]

    floor = min(number(i) for i in links)
    used = {family[i] for i in links}
    peers = defaultdict(list)
    for i in meta:
        if (family[i] not in used and i != "I20322_d.AG" and number(i) >= floor
                and meta[i]["exclude"] == "none" and meta[i]["region"] in ("Balkans", "Anatolia")):
            peers[family[i]].append(i)
    people, columns = sorted(links), sorted(peers)
    cost = np.full((len(people), len(columns)), np.inf)
    choices = {}
    for row, i in enumerate(people):
        for col, f in enumerate(columns):
            options = [(abs(number(i)-number(j)), j) for j in peers[f] if group(i) == group(j)]
            if options:
                cost[row, col], choices[row, col] = min(options)
    ix, jx = linear_sum_assignment(cost)
    check(len(ix) == len(people), "Incomplete assignment")
    return {people[i]: choices[i, j] for i, j in zip(ix, jx, strict=True)}


def matches(exchange, family, meta):
    for i, j in exchange.items():
        a, b = meta[i], meta[j]
        yield dict(selected=i, comparison=j, region=a["region"], assay=a["assay"],
                   family=family[i], comparison_family=family[j], markers=a["snps1240k"],
                   comparison_markers=b["snps1240k"], date=a["full_date"], comparison_date=b["full_date"],
                   site=a["site"], comparison_site=b["site"], review=a["review"], comparison_review=b["review"])


def blocks(pairs, exchange):
    return {group: [(exchange[b] if v & 1 else b, exchange[a] if v & 2 else a) for b, a in pairs]
            for v, group in enumerate(GROUPS)}


def calls(data):
    return {(*ids(r), r["arm"]): spans(r["intervals"]) for r in data}


def focus(pairs, original):
    observed = calls(original)
    targets = {pair: CHR18 for pair in combinations(FOUR, 2)}
    x, y, a, b = FOUR
    check(intersect(observed[x, a, "mixed"], observed[y, b, "mixed"]) == [CHR18], "Hvar position")
    for pair in pairs:
        mixed, _, bal, ana = [observed[*pair, arm] for arm in ARMS]
        for shared in intersect(bal, ana):
            core = intersect([shared], mixed)
            if shared[2]-shared[1] >= 8:
                check(pair not in targets and len(core) <= 1, pair)
                targets[pair] = core[0] if core else shared
    check(len(targets) == 10, "Diagnostic windows")
    return targets


def eligibility(prior, tasks):
    status = rows(prior/"wide/status.tsv")
    order = {r["id"]: i for i, r in enumerate(status)}
    for a, b in tasks:
        i, j = sorted((order[a], order[b]))
        check(status[i]["later"][j-i-1] == "s", (a, b))


def measurement(s):
    mixed, tv, bal, ana = s
    return (int(bool(mixed)), int(max(overlap(mixed, bal), overlap(mixed, ana)) >= 8),
            int(overlap(mixed, bal, ana) >= 8), int(overlap(*s) >= 8), int(overlap(mixed, [CHR18]) > 0))


def counts(pairs, family, groups, observations):
    import numpy as np
    values = np.array([[measurement([observations[*k, arm] for arm in ARMS])
                        for k in group] for group in groups.values()], dtype="i2")
    codes = {f:i for i, f in enumerate(sorted({family[k] for pair in pairs for k in pair}))}
    index = np.array([[codes[family[k]] for k in pair] for pair in pairs])
    rng = np.random.Generator(np.random.PCG64(39054))
    draws = rng.integers(0, 2, (8192, len(codes)), dtype=np.int8)
    labels = draws[:, index[:, 0]] + 2*draws[:, index[:, 1]]
    totals = values.sum(axis=1)
    # Use the same exchange for all comparisons involving a given family.
    series = np.concatenate([values[batch, np.arange(len(pairs))].sum(axis=1)
                             for batch in np.split(labels, 32)])
    quantiles = np.quantile(series, [.025, .5, .975], axis=0, method="inverted_cdf")
    for i, name in enumerate(("primary", "either8", "both8", "all8", "chr18_any")):
        yield dict(metric=name, **dict(zip(GROUPS, totals[:, i], strict=True)),
                   lower=quantiles[0, i], median=quantiles[1, i], upper=quantiles[2, i],
                   reaching=int((series[:, i] >= totals[0, i]).sum()), draws=len(series))


def run(old, workers):
    import multiprocessing as mp
    from tempfile import TemporaryDirectory
    import scan
    from scan import short

    bindings()
    pairs, _, links, family, meta = roster(PRIOR, WEST)
    original = rows(OUT/"short.tsv")
    check(sha(OUT/"short.tsv") == next(r["forward"] for r in rows(OUT/"replay.tsv")
                                       if r["file"] == "short.tsv"), "Primary hash")
    targets = focus(pairs, original)
    exchange = assign(links, family, meta)
    groups = blocks(pairs, exchange)
    save(OUT/"matches.tsv", matches(exchange, family, meta))
    extra = [k for name in GROUPS[1:] for k in groups[name]]
    selected = [*extra, *targets]
    eligibility(PRIOR, selected)
    check(len({key(*k) for k in selected}) == 1180, "Distinct comparisons")
    p, alleles, damage = short.dataset(old)
    check(damage == {"I20322_d.AG"} and set(alleles) == set(family), "Available participants")
    pools = {k: scan.counts(v, alleles, family) for k, v in references(WEST).items()}
    tasks = [(*pair, arm) for pair in selected for arm in ARMS]
    with TemporaryDirectory(dir=WORK) as d:
        short.probabilities()
        scan.CONTEXT = (short.engine(d), p, short.grid(p), alleles, family, pools, targets)
        with mp.get_context("fork").Pool(workers) as pool:
            for rev, dest in ((False, OUT), (True, WORK/"reverse")):
                batch = [(*t, rev) for t in (tasks[::-1] if rev else tasks)]
                data = pool.map(scan.score, batch, chunksize=4)
                if rev:
                    data.reverse()
                check(all(r["sites"] for r, _ in data), "Missing results")
                save(dest/"comparison.tsv", (r for r, _ in data if ids(r) not in targets))
                save(dest/"focus.tsv", (dict(**w, intervals=r["intervals"]) for r, w in data if w))
                print("Completed", len(batch), "in", "reverse" if rev else "forward", "order", flush=True)
    replay = [dict(file=name, forward=sha(OUT/name), reverse=sha(WORK/"reverse"/name))
              for name in ("comparison.tsv", "focus.tsv")]
    check(all(r["forward"] == r["reverse"] for r in replay), "Comparison replay")
    save(OUT/"context_replay.tsv", replay)
    save(OUT/"context.tsv", counts(pairs, family, groups, calls(original + rows(OUT/"comparison.tsv"))))


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical", type=Path)
    ap.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = ap.parse_args()
    run(args.historical, args.workers)
