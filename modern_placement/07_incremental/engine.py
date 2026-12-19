"""Incremental public measurements in the coordinates of the historical replay."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter
from types import SimpleNamespace

import numpy as np

import calibration as fit
from calibration import HERE, PILOT, measure
import ledger
from reuse import audit, direct, study
from shared_run import CACHE, REPLAY, digest, identity, read, require
import stage4a_roman_mediterranean_screen as hmm

VECTORS = ("h", "tv", "ch", "bp", "blk", "f", "cm")
TABLES = ("people", "partition", "calibration", "windows")
ARCHIVE = REPLAY/"outputs"


def version():
    files = [HERE/name for name in ("engine.py", "ledger.py", "calibration.py")]
    files += [REPLAY/"direct.py", REPLAY/"study.py"]
    files += [PILOT/x for x in ("full.py", "all_counts.py", "integer.py", "reserved.py",
                               "pack.cpp", "reuse.py", "shared_run.py")]
    files += [PILOT.parent/"01_pilot"/x for x in ("end_to_end.py", "radeon.py", "device.hip",
                                                 "common.py", "screen.py")]
    return identity([study.MANIFEST, [digest(p) for p in files], sys.version, np.__version__,
                     platform.node(), platform.machine(), subprocess.check_output(
                         ["gcc", "-dumpfullversion"]).decode(), 1])


def catalogue(reg, quality):
    people = {p["person"]: p for p in reg.people if p["panel"] != "low_gp"}
    existing = {reg.rows[int(p["idx"])]["master_id"] for p in reg.people}
    for q in quality:
        if q["exclude"] != "none" or q["review"] != "none":
            continue
        r = reg.rows[int(q["idx"])]
        if r["master_id"] in existing:
            continue
        name = q["id"]
        require(q["build"] == "GRCh37" and q["release"].lower() == "pass" and
                name == r["genetic_id"] and q["assay"] == r["data_type"] and
                q["full_date"] == r["full_date"] and q["mean_ce"] == r["date_ce"] and
                .45 <= float(q["gc"]) < .55 and name not in people, name)
        people[name] = dict(person=name, direct=name, idx=q["idx"], panel="query", gp99="pending",
                            site=q["site"], mean_ce=q["mean_ce"], date=q["full_date"], build=q["build"],
                            direct_assay=q["assay"], other_assay="pending", damage=q["damage"],
                            mt=q["mt"], x=q["x"], hapcon=q["hapcon"], gc=q["gc"], review=q["review"],
                            source=q["source"])
    return people


class Panel:
    def __init__(self):
        self.tables, self.files = study.sources("screen", CACHE)
        self.reg = study.registry(self.tables)
        self.med, self.old = study.groups(self.reg.people)
        self.people = catalogue(self.reg, self.tables["quality"])
        self.ids = {k: int(r["idx"]) for k, r in self.people.items()}
        require(Path(hmm.__file__).resolve() == self.files["model"] and
                Path(measure.__file__).resolve() == self.files["measure"], "scorer imports")
        self.stats = dict(build="reuse", masked=0, added=0, panel_s=0, calibration_s=0,
                          project_s=0, compute_s=0, npu_chromosomes=0)

    def validate(self, names):
        require(set(names) <= self.ids.keys(), ("Unknown or ineligible people", sorted(set(names)-self.ids.keys())))
        masters = [self.reg.rows[self.ids[k]]["master_id"] for k in names]
        require(len(set(masters)) == len(names), "Repeated person or alternate assay")

    def original(self, partial=False):
        tasks = [(a, b, 100) for a, b in combinations(self.med, 2)]
        tasks += [(a, b, d) for d in study.DEPTH[1:] for a in self.med for b in self.med if a != b]
        tasks += [(a, b, 100) for a in self.med for b in (self.old[:-3] if partial else self.old)]
        return tasks

    def build(self, db, out, names, backend):
        t = perf_counter()
        work = out.parent/"work"
        study.save(out, "people", self.reg.people)
        p = measure.Panel(self.reg, self.tables, self.files)
        u = np.random.default_rng(1348).random(len(p.h))
        part = np.select([u < .6, u < .8], [0, 1], default=2).astype("u1")
        study.save(out, "partition", [dict(role=label, sites=int((part == k).sum()),
                                          tv=int(p.tv[part == k].sum()))
                                      for k, label in enumerate(("search", "check", "audit"))])
        direct.chop(p, part, [self.ids[m] for m in self.med], work)
        refs = measure.reference(self.reg, p.bg)
        require(len(refs) == 500 and set(refs) <= set(p.bg), "reference membership")
        self.stats["build"] = backend
        if backend == "cpu":
            omit = sorted(set(range(len(self.reg.ids)))-set(p.bg)-{self.ids[n] for n in names})
            p.g[omit] = 3
            self.stats["masked"] = len(omit)
        self.stats["panel_s"] = round(perf_counter()-t, 6)
        t = perf_counter()
        fitted = fit.fresh(p, self.reg, self.files, out, backend)
        self.stats["calibration_s"] = round(perf_counter()-t, 6)
        if backend == "npu":
            self.stats["npu_chromosomes"] = 22
        study.save(out, "windows", direct.windows(p))
        controls = {r["table"]: r["sha256"] for r in read(ARCHIVE/"screen_lock.tsv")}
        for key in TABLES:
            table = out/(key+".tsv")
            require(digest(table) == controls[key], key)
            db.add("table", key, table.read_bytes())
        db.add("reserved", "", (work/"reserved.npz").read_bytes())
        db.add("grid", "", ledger.pack(**{k: getattr(p, k) for k in VECTORS},
                                       slices=p.slices, refs=refs, pos=fit.positions(p, self.files["matrix"]),
                                       params=np.array([v[1:] for v in fitted], "d")))
        for name in names:
            i = self.ids[name]
            self.insert(db, name, p.g[i], np.array([v[0][i] for v in fitted], "d"))

    def insert(self, db, name, calls, base):
        db.add("person", name, ledger.pack(index=self.ids[name], calls=calls, base=base))

    def prepare(self, db, out, names, backend):
        names = list(dict.fromkeys(self.med + self.old + list(names)))
        self.validate(names)
        require(digest(ARCHIVE/"screen_lock.tsv") == audit.DIRECT, "registered screen lock")
        if not db.count("grid"):
            require(not db.count("person") and not db.count("pair"), "orphaned cache")
            with fit.two_workers():
                self.build(db, out, names, backend or "cpu")
        else:
            require(backend is None, "Choose a fresh database to build a new calibration")
            for key in TABLES:
                (out/(key+".tsv")).write_bytes(db.get("table", key))
        p = SimpleNamespace(**ledger.unpack(db.get("grid", "")))
        p.slices = [tuple(map(int, row)) for row in p.slices]
        t = perf_counter()
        rows = {k: db.get("person", k, optional=True) for k in names}
        missing = [k for k, blob in rows.items() if blob is None]
        if missing:
            require(all(self.people[k]["panel"] == "query" for k in missing), "missing original person")
            results = fit.project(self.reg, self.files, p, [self.ids[k] for k in missing])
            for k in missing:
                self.insert(db, k, *results[self.ids[k]])
                rows[k] = db.get("person", k)
        self.stats.update(added=len(missing), project_s=round(perf_counter()-t, 6))
        self.people_hash = {k: ledger.sha(blob) for k, blob in rows.items()}
        self.calib = [(dict(), *row) for row in p.params]
        p.g = {}
        for k, blob in rows.items():
            row = ledger.unpack(blob)
            i = self.ids[k]
            require(row["index"] == i and row["calls"].shape == p.h.shape and
                    row["base"].shape == (2,) and np.isfinite(row["base"]).all(), k)
            p.g[i] = row["calls"]
            for j in range(2):
                self.calib[j][0][i] = row["base"][j]
        self.p = p
        self.wins = direct.windows(p)
        require(len(self.wins) == 843, "window count")

    def compute(self, todo, work):
        rng = np.random.default_rng(1190)
        thin = {a: rng.random(len(self.p.h)) for a in self.med} if any(d < 100 for _, _, d in todo) else {}
        arrays = [np.array([w[k] for w in self.wins]) for k in ("left", "right", "chrom", "start_cm")]
        previous = hmm.WORK
        try:
            hmm.WORK = work
            direct.SHARED = self.p, self.ids, thin, self.calib, arrays, hmm, hmm.compile_hmm()
            with ProcessPoolExecutor(2, mp_context=get_context("fork")) as pool:
                return list(pool.map(direct.score, todo, chunksize=4))
        finally:
            direct.SHARED = None
            hmm.WORK = previous

    def score(self, db, tasks, work):
        require(len(tasks) == len(set(tasks)), "duplicate request")
        keys = {t: ledger.key_for(t, self.people_hash) for t in tasks}
        pairs = {t: ledger.read_pair(db, k, len(self.wins)) for t, k in keys.items()}
        todo = [t for t in tasks if pairs[t] is None]
        self.stats.update(requests=len(tasks), hits=len(tasks)-len(todo), computed=len(todo))
        if todo:
            start = perf_counter()
            fresh = self.compute(todo, work)
            self.stats["compute_s"] = round(perf_counter()-start, 6)
            for task, result in zip(todo, fresh, strict=True):
                ledger.write_pair(db, keys[task], result)
                pairs[task] = ledger.read_pair(db, keys[task], len(self.wins))
        self.stats.update(people=db.count("person"), stored=db.count("pair"))
        return [pairs[t] for t in tasks]
