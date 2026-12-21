"""Bring back small, independently checkable records from completed workstation runs."""
import sys
from contextlib import closing
import json
import sqlite3

import numpy as np

import discover
import queue_checks
from engine import ARCHIVE, HERE, PILOT, REPLAY, digest, read, require, study
import ledger

OUT = HERE/"outputs"
WORK = HERE/"work"
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study_paths import original, registered_metadata
NEW = ("I14898.AG", "I14901.AG")
BACKENDS = ("cpu", "npu", "radeon")
RUNS = ("seed", "grow", "warm", "first", "second", "both", "reversed", "after", "fresh", "batch",
        "cpu", "cpu_replay", "npu", "npu_replay", "radeon", "radeon_replay",
        "fixed", "expand", "closed", "mixed", "subset")


def manifest():
    yield from read(ARCHIVE/"inputs.tsv")
    for root, names, citation in [
        (REPLAY, ["outputs/"+p.name for p in sorted(ARCHIVE.glob("*.tsv"))] +
         [x.name for x in sorted(REPLAY.glob("*.py"))], "Medieval discovery replay"),
        (PILOT, ["outputs/verify_counts.tsv", "outputs/packages.tsv", "outputs/reuse.tsv",
                 "reuse.py", "full.py", "shared_run.py", "reserved.py", "all_counts.py",
                 "integer.py", "pack.cpp"], "Exact count controls, f0f301c"),
        (PILOT.parent/"01_pilot", ["common.py", "device.hip", "end_to_end.py", "radeon.py",
                                 "screen.py"], "Radeon count implementation"),
        (HERE, ["DESIGN.md", "ledger.py", "discover.py", "calibration.py", "engine.py",
                "test.sh", "collect.py", "queue_checks.py", "outputs/initial.tsv", "outputs/initial_inputs.tsv"], "Incremental discovery")]:
        for name in names:
            path = root/name
            size, checksum = registered_metadata(path)
            yield dict(key=root.name+"/"+name, location="repo", source=original(path.relative_to(ROOT)),
                       accession=citation, size_bytes=size, sha256=checksum, role="control")


def snapshot(name, table):
    return read(WORK/name/(table+".tsv"))


def measurements(backend, token):
    path = WORK/(backend+".sqlite")
    with closing(sqlite3.connect(path.as_uri()+"?mode=ro", uri=True)) as db:
        store = ledger.Store(db, token)
        grid = ledger.unpack(store.get("grid", ""))
        data = read(ARCHIVE/"people.tsv")
        names = [r["person"] for r in data if r["panel"] != "low_gp"] + list(NEW)
        med, _ = study.groups(data)
        people = {}
        for name in names:
            blob = store.get("person", name)
            people[name] = ledger.sha(blob)
            if name not in NEW:
                continue
            row = ledger.unpack(blob)
            require(row["index"] not in grid["refs"], "held out of references")
            base, tv = row["base"], grid["tv"]
            valid = row["calls"] < 3
            yield dict(backend=backend, person=name, idx=int(row["index"]), called=int(valid.sum()),
                       tv=int((valid & tv).sum()), all_base=float(base[0]).hex(), tv_base=float(base[1]).hex(),
                       row_sha256=people[name], calls_sha256=ledger.sha(row["calls"].tobytes()))
        records = [ledger.read_pair(store, ledger.key_for((a, b, 100), people), 843)
                   for a in NEW for b in med]
        rows, values, flags = zip(*records, strict=True)
        require(list(rows) == snapshot("both", "direct"), "clean fit and projection")
        require(discover.window_hash(np.stack(values), np.stack(flags)) ==
                snapshot("both", "run")[0]["windows"], "all projected windows")
        require(people == person_hashes("cpu"), "all 45 rows")
        require(store.count("person") == len(names), "active panel")


def person_hashes(backend):
    with closing(sqlite3.connect((WORK/(backend+".sqlite")).as_uri()+"?mode=ro", uri=True)) as db:
        return {json.loads(k): ledger.sha(blob) for k, blob in
                db.execute("SELECT id,value FROM items WHERE kind='person'")}


def collect():
    OUT.mkdir(exist_ok=True)
    runs = []
    for name in RUNS:
        row, = snapshot(name, "run")
        label, seconds, peak, code = (WORK/(name+".time")).read_text().strip().split("\t")
        require(code == "0" and label == row["run"] == name, name)
        if row["action"] == "replay":
            for p in ARCHIVE.glob("*.tsv"):
                if p.name != "inputs.tsv":
                    require(digest(p) == digest(WORK/name/p.name), p.name)
        if row["action"] == "search":
            for title in ("screen_lock", "replay_lock"):
                study.locked(WORK/name, title)
        runs.append(dict(**row, wall_s=seconds, max_rss_kib=peak))
    require(len({r["context"] for r in runs}) == 1, "one measurement context")
    study.save(OUT, "runs", runs)
    checked = [row for backend in ("incremental", "control", *BACKENDS)
               for row in measurements(backend, runs[0]["context"])]
    study.save(OUT, "baselines", checked)
    study.save(OUT, "additions", [r for r in snapshot("both", "people") if r["person"] in NEW])
    study.save(OUT, "direct", snapshot("both", "direct"))
    study.save(OUT, "pending", snapshot("both", "pending"))
    queue = list(queue_checks.candidates(WORK/"both"))
    require(queue == snapshot("both", "queue"), "automatic candidate export")
    study.save(OUT, "queue", queue)
    study.save(OUT, "mixed", snapshot("mixed", "requests"))
    study.save(OUT, "subset", snapshot("subset", "requests"))
    archived = read(ARCHIVE/"requests.tsv")
    routes = []
    for name in ("fixed", "expand", "closed"):
        rows = snapshot(name, "requests")
        if name != "closed":
            require(rows == [r for r in archived if r["model"] == name and r["retained"] == "100"], name)
        else:
            require(all(r["origin"] == r["root"] and r["check"] == "pending" for r in rows), name)
        routes.append(dict(run=name, requests=len(rows), starts=len({r["root"] for r in rows}),
                           pending=sum(r["check"] == "pending" for r in rows),
                           passed=sum(r["check"] == "pass" for r in rows),
                           indirect=sum(r["origin"] != r["root"] for r in rows),
                           sha256=digest(WORK/name/"requests.tsv")))
    study.save(OUT, "routes", routes)
    for key in ("direct", "requests"):
        first, second = [snapshot(n, key) for n in ("first", "second")]
        require(first + second == snapshot("both", key) and second + first == snapshot("reversed", key),
                "order independence")
        for name in ("batch", *BACKENDS):
            require(snapshot(name, key) == first+second, (name, key))
    study.save(OUT, "inputs", list(manifest()))
    print(f"Checked {len(runs)} searches, {len(checked)} calibrations and all archived replay tables")


if __name__ == "__main__":
    collect()
