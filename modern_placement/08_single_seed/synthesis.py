"""Separate repeated reports, neighboring windows and distinct historical comparisons."""
from collections import Counter, defaultdict
from contextlib import closing
from itertools import groupby

from fileset import OUT, PRIOR, WORK, digest, read, require, save
from seed import Network, POLICIES, open_index, query

TRACE = ("B0124", "B0417")


def members(rows):
    return sorted({r[k] for r in rows for k in ("a", "b")})


def slots(entry):
    return {k: entry[k] for k in ("window", "chrom", "start_cm", "end_cm", "start_bp", "end_bp")}


def pending(entries, paths):
    people = {r["id"]: r for r in read(PRIOR/"outputs/quality.tsv") if r["exclude"] == "none"}
    groups = defaultdict(list)
    for p in paths:
        start = entries[p["seed"], p["recent"]]
        groups[p["recent"], p["earlier"], start["window"]].append(p)
    for (a, b, _), records in sorted(groups.items()):
        rows = [entries[p["seed"], a] for p in records]
        x, y = people[a], people[b]
        # The two burials supply the same observations for each modern pair on this window.
        ref = records[0]
        scores = ("n", "tv", "z", "ztv", "usable", "as_strong", "status")
        require(all(p[k] == ref[k] for p in records for k in scores), "repeated comparison")
        yield dict(recent=a, earlier=b, **slots(rows[0]), recent_site=x["site"], earlier_site=y["site"],
                   recent_date=x["full_date"], earlier_date=y["full_date"], recent_assay=x["assay"],
                   earlier_assay=y["assay"], recent_review=x["review"], earlier_review=y["review"],
                   **{k: ref[k] for k in scores}, starts=len(rows), people=len(members(rows)),
                   previous=sum(r["previous"] != "none" for r in rows),
                   passed_directly=sum(p["already"] == "1" for p in records),
                   seeds=",".join(r["seed"] for r in rows), review="pending")


def regions(requests):
    # Group overlapping genetic intervals transitively for the same burial pair.
    # Retain each original window and its own measured evidence in the queue.
    def pair(row):
        return row["recent"], row["earlier"], int(row["chrom"])
    for (a, b, chrom), rows in groupby(sorted(requests, key=lambda r: (*pair(r), int(r["start_cm"]))), pair):
        end = -1
        for row in rows:
            if int(row["start_cm"]) >= end:
                label = f'{a}/{b}/{chrom}/{row["start_cm"]}'
            end = max(end, int(row["end_cm"]))
            yield dict(row, region=label)


def continuity(entries, overlaps, windows):
    by = defaultdict(list)
    for r in overlaps:
        if r["same_interval_candidate"] == "1":
            # All observed examples happen to be adjacent. Never compress a longer route.
            require(r["depth"] == "1", "summarize multistep paths separately")
            x = entries[r["seed"], r["entry"]]
            require((r["seed"], r["target"]) in entries, "both endpoints qualify")
            a, b = sorted((r["entry"], r["target"]))
            by[x["window"], a, b].append(r)
    for (window, a, b), rs in sorted(by.items()):
        keys = sorted({r["seed"] for r in rs})
        rows = [entries[s, a] for s in keys]
        require(len({r["common_spans"] for r in rs}) == 1, "same locus")
        yield dict(first=a, second=b, **slots(rows[0]), common_spans=rs[0]["common_spans"],
                   common_cm=rs[0]["common_cm"], requests=len(rs), pairs=len(keys),
                   people=len(members(rows)), seeds=",".join(keys), participants=",".join(members(rows)),
                   panel_starts=windows[window], review="pending")


def trace(entries):
    checks = []
    for name in TRACE:
        q = WORK/"queries"/("trace_"+name)
        files = sorted(q.glob("*.tsv"))
        require(len(files) == 7, name)
        for file in files:
            require(digest(file) == digest(q.parent/("indexed_"+name)/file.name), file.name)
        preferred, = [r for r in read(q/"network.tsv") if r["same_interval_candidate"]=="1"]
        s = preferred["seed"]
        require(s == "S01068" and preferred["path"] == "ROQ7>I14852.AG.TW", name)
        start, = [r for r in read(q/"partners.tsv") if r["seed"]==s]
        hits = [r for r in read(q/"hits.tsv") if r["seed"]==s]
        for key in (preferred["entry"], preferred["target"]):
            hit, = [h for h in hits if h["id"]==key]
            require(entries[s, key] == {**{k:v for k,v in start.items() if k!="partner"}, **hit}, key)
        t, = read(WORK/"clock"/("query_trace_"+name+".tsv"))
        checks.append(dict(person=name, partner=start["partner"], seed=s, path=preferred["path"],
                           shared_cm=preferred["common_cm"], files_equal=len(files), seconds=t["seconds"]))
    save(OUT/"trace.tsv", checks)


def gain():
    """Compare destinations for each participant across all their partners and intervals."""
    names = Network().names
    with closing(open_index()) as db:
        for r in read(OUT/"participants.tsv"):
            if int(r["via_anchor"]) == 0:
                continue
            rows = list(query(db, r["person"]))
            direct = {h["id"] for _, hits, _ in rows for h in hits}
            via = {p["earlier"] for _, _, paths in rows for p in paths if p["recent"] in names}
            other = {p["earlier"] for _, _, paths in rows for p in paths if p["recent"] not in names}
            yield dict(person=r["person"], through=len(via), missed_direct=len(via-direct),
                       only_via_medieval=len(via-direct-other),
                       destinations=",".join(sorted(via)),
                       direct=",".join(sorted(via & direct)) or "none",
                       via_other=",".join(sorted(via & other)) or "none")


def depth(entries):
    """Count people once per minimum path length, regardless of repeated windows."""
    net = Network()
    for policy in POLICIES:
        groups = defaultdict(list)
        for r in entries.values():
            for x in net.follow(r, r["id"], set(), policy):
                if x["replicated_path"]:
                    for i in range(1, int(x["depth"])+1):
                        groups[i].append((r, x))
        for i in range(1, 4):
            rows = groups[i]
            yield dict(policy=policy, min_edges=i, requests=len(rows),
                       people=len(members([e for e, _ in rows])),
                       directed_pairs=len({(x["entry"], x["target"]) for _, x in rows}),
                       overlap=sum(x["common_cm"] >= 4 for _, x in rows))


def run():
    entries = {(r["seed"], r["id"]):r for r in read(OUT/"entries.tsv")}
    register = WORK/"prepared/all.tsv"
    require(digest(register) == read(OUT/"modern_lock.tsv")[0]["sha256"], "original windows")
    windows = Counter(r["window"] for r in read(register))
    save(OUT/"window_counts.tsv", [dict(window=w, starts=n) for w,n in sorted(windows.items())])
    save(OUT/"review.tsv", regions(pending(entries, read(OUT/"anchor_paths.tsv"))))
    save(OUT/"continuity.tsv", continuity(entries, read(OUT/"overlap.tsv"), windows))
    save(OUT/"gain.tsv", gain())
    save(OUT/"depth.tsv", depth(entries))
    trace(entries)


if __name__ == "__main__":
    run()
