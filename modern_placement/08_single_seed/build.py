"""Verify historical controls, compute right-half exchange means and index every interval once."""
from collections import Counter, defaultdict
from contextlib import closing
import json
import sqlite3
import zlib

import numpy as np

from fileset import NETWORK, OUT, PRIOR, WORK, digest, log, read, require, sample, save
from measurements import BASE, REGISTER, history, limits, locked
from scan import batches, context, screen, validate
from seed import INDEX, Network, POLICIES, follow, valid


class Exchange:
    """For group g the exact expectation is L_g R_g / n_g by linearity."""
    def __init__(self, people, site):
        ids = {}
        vec = []
        for r in people:
            k = history.stratum(r)+(r["site"] if site else "",)
            vec.append(ids.setdefault(k, len(ids)))
        self.group = np.array(vec)
        self.size = np.bincount(self.group)
        self.eligible = self.size[self.group] >= 5
        self.label = "site" if site else "country"
        self.stats = defaultdict(Counter)

    def add(self, sample, left, right, possible):
        l = self.group[left & self.eligible]
        counts = np.bincount(self.group[right], minlength=len(self.size))
        stats = self.stats[sample]
        stats["starts"] += 1
        stats["testable"] += int((possible & self.eligible).sum())
        stats["observed"] += int((left & right & self.eligible).sum())
        stats["expected"] += float(np.sum(counts[l]/self.size[l]))

    def results(self):
        for k, v in self.stats.items():
            yield dict(match=self.label, sample=k, people=int(self.eligible.sum()), starts=v["starts"],
                       testable=v["testable"], observed=v["observed"], expected=round(v["expected"], 6))


def grouped(path):
    result = defaultdict(list)
    for row in read(path):
        result[row["seed"]].append(row)
    return result


def decode(mask, n, hits, people):
    left, right, possible = [screen.decode(mask[k+"_mask"], n) for k in ("left", "right", "possible")]
    require(np.all(~(left & right) | possible) and int(mask["enough"]) == possible.sum(), "coverage")
    require([people[i]["id"] for i in np.flatnonzero(left & right)] ==
            [r["id"] for r in hits], "first hits")
    return left, right, possible


def verify_rows(mapping, original, seed, group):
    if seed in mapping:
        key = mapping[seed]
        require([dict(r, seed=key) for r in group] == original.get(key, []), (key, seed))


def generate(db):
    locked()
    net = Network()
    db.executescript("""
        CREATE TABLE intervals (seed TEXT PRIMARY KEY, payload BLOB NOT NULL);
        CREATE TABLE members (person TEXT, seed TEXT REFERENCES intervals(seed),
                              PRIMARY KEY (person, seed)) WITHOUT ROWID;
    """)
    rows = read(REGISTER)
    people = history.eligible()
    require(digest(BASE/"quality.tsv") == digest(PRIOR/"outputs/quality.tsv"), "historical people")
    previous = {r["seed"]: r["previous"] for r in read(BASE/"previous.tsv")}
    controls = [grouped(PRIOR/"outputs"/(name+".tsv")) for name in ("masks", "hits", "paths")]
    original = {r["seed"]: r for r in read(PRIOR/"outputs/seeds.tsv")}
    require(set(previous.values()) == set(original), "original starts")
    strict = {h["id"]: h for h in people}
    for h, name in net.names.items():
        require(h in strict, name)
    exchange = [Exchange(people, site) for site in (False, True)]
    all_stats, branch_stats = defaultdict(Counter), defaultdict(Counter)
    entries, extensions, checks = [], [], []
    roster = defaultdict(set)
    token = context()
    for (block, starts), record in zip(batches(rows), read(OUT/"blocks.tsv"), strict=True):
        folder = WORK/"scans"/block
        require(validate(folder, token, starts) == record, "batch identity")
        masks = read(folder/"masks.tsv")
        direct = grouped(folder/"hits.tsv")
        paths = grouped(folder/"paths.tsv")
        for start, mask in zip(starts, masks, strict=True):
            key = start["seed"]
            require(key == mask["seed"], "mask order")
            hits, older = direct.pop(key, []), paths.pop(key, [])
            label = "previous" if key in previous else "additional"
            if key in previous:
                old = original[previous[key]]
                require(all(start[k] == old[k] for k in ("window", "grid", "a", "b", "left_lr", "right_lr")),
                        "frozen start")
            for expected, group in zip(controls, ([mask], hits, older), strict=True):
                verify_rows(previous, expected, key, group)
            left, right, possible = decode(mask, len(people), hits, people)
            for test in exchange:
                test.add(label, left, right, possible)
            selected = {r["id"] for r in hits if valid(r)}
            entry = selected & net.names.keys()
            s = all_stats[label]
            s["starts"] += 1
            s["enough"] += int(mask["enough"])
            s["hits"] += len(hits)
            s["qualified"] += len(selected)
            s["anchor_hits"] += sum(r["id"] in net.names for r in hits)
            s["entries"] += len(entry)
            s["entry_starts"] += int(bool(entry))
            s["paths"] += len(older)
            s["anchor_paths"] += 0
            s["new_paths"] += sum(x["already"] == "0" for x in older)
            for a in sorted(entry):
                h, = [h for h in hits if h["id"] == a]
                entries.append(dict(**start, previous=previous.get(key, "none"), **{k:v for k,v in h.items() if k!="seed"}))
            for x in older:
                a, b = x["recent"], x["earlier"]
                require(a in selected and float(strict[a]["mean_ce"]) > float(strict[b]["mean_ce"]), "date")
                require(int(x["n"]) >= 100 and int(x["tv"]) >= 20, "extra markers")
                if a in entry:
                    s["anchor_paths"] += 1
                    extensions.append(dict(**x, pending="yes"))
            if entry:
                for policy in POLICIES:
                    result = list(follow(net, start, hits, policy))
                    b = branch_stats[label, policy]
                    b["requests"] += len(result)
                    b["via_neighbor"] += sum(int(r["depth"]) > 1 for r in result)
                    b["passes"] += sum(r["check"] == "pass" for r in result)
                    b["replicated"] += sum(r["replicated_path"] for r in result)
                    b["overlap"] += sum(r["common_cm"] >= 4 for r in result)
                    b["same_interval"] += sum(r["same_interval_candidate"] for r in result)
                    if policy == "expand":
                        checks.extend(r for r in result if r["common_cm"] >= 4)
            start = dict(start, previous=previous.get(key, "none"))
            payload = zlib.compress(json.dumps([start, hits, older], separators=(",", ":")).encode(), 3)
            db.execute("INSERT INTO intervals VALUES (?,?)", (key, payload))
            db.executemany("INSERT INTO members VALUES (?,?)", [(start[k], key) for k in ("a", "b")])
            for who in (start["a"], start["b"]):
                roster[who].add(key)
        require(not direct and not paths, "unclaimed measurements")
    require(all_stats["previous"]["hits"] == 14168 and all_stats["previous"]["paths"] == 15127,
            "historical controls")
    require(sum(map(len, roster.values())) == 2*len(rows), "endpoint index")
    save(OUT/"comparison.tsv", [dict(sample=k, **v) for k, v in sorted(all_stats.items())])
    save(OUT/"exchange.tsv", [row for test in exchange for row in test.results()])
    save(OUT/"policies.tsv", [dict(sample=k, policy=p, **v) for (k, p), v in sorted(branch_stats.items())])
    save(OUT/"entries.tsv", entries)
    save(OUT/"anchor_paths.tsv", extensions)
    from seed import NETWORK as columns
    save(OUT/"overlap.tsv", checks, columns)
    print("Recovered 5,120 prior starts, 14,168 hits, 15,127 paths.", len(entries), "network entries")


def run():
    limits()
    start = sample()
    temp = INDEX.with_suffix(".tmp")
    require(not temp.exists() and not INDEX.exists(), "build a new index in an unused work directory")
    with closing(sqlite3.connect(temp)) as db, db:
        db.execute("PRAGMA foreign_keys=ON")
        generate(db)
        require(db.execute("PRAGMA integrity_check").fetchone()[0] == "ok", "SQLite integrity")
    temp.replace(INDEX)
    save(OUT/"index.tsv", [dict(sha256=digest(INDEX), bytes=INDEX.stat().st_size,
                               decision_lock=digest(OUT/"decision_lock.tsv"),
                               quality=digest(PRIOR/"outputs/quality.tsv"),
                               anchors=digest(NETWORK/"outputs/people.tsv"),
                               segments=digest(NETWORK/"outputs/check.tsv"))])
    log("index", start)


if __name__ == "__main__":
    run()
