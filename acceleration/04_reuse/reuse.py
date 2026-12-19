"""Cache only upstream direct measurements. A cache hit cannot bypass either evidence lock."""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter as clock
from unittest.mock import patch

import numpy as np

from shared_run import (CACHE, HERE, OUT, REPLAY, ROOT, WORK, activity, append, digest,
                        identity, load, read, require, threads)

sys.path[:0] = [str(REPLAY), str(REPLAY.parent/"05_discovery"), str(ROOT/"medieval_jewish_kinship")]
import audit
import checks
import direct
import exchange
import measure
import paths
import replay
import results
import shared
import study
import trios
import update


def namespace():
    """The frozen manifest pins every public input. study.sources checks the actual bytes."""
    return identity(dict(version=1, manifest=study.MANIFEST,
                         code=[digest(Path(m.__file__)) for m in (study, direct, measure)],
                         adapter=digest(Path(__file__)), python=sys.version, numpy=np.__version__,
                         threads=1, fractions=study.DEPTH))


def seal(path, **arrays):
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez(f, **arrays)
    stamp = path.with_suffix(".sha256")
    tmp.replace(path)
    stamp.write_text(digest(path))


def open_checked(path):
    require(digest(path) == path.with_suffix(".sha256").read_text(), "damaged direct cache")
    return np.load(path, allow_pickle=False)


def window_hash(local, bonus):
    h = hashlib.sha256()
    for a in (local, bonus):
        h.update(str((a.dtype, a.shape)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def pack(records):
    rows, values, bonus = zip(*records, strict=True)
    # Store the exact text the upstream TSV writer emits, never a rounded score.
    fields = [dict((k, str(v)) for k, v in r.items()) for r in rows]
    return dict(rows=np.array(json.dumps(fields)), values=np.stack(values), bonus=np.stack(bonus))


def unpack(archive):
    rows = json.loads(str(archive["rows"]))
    values, bonus = archive["values"], archive["bonus"]
    keys = [(r["origin"], r["target"], int(r["retained"])) for r in rows]
    require(len(keys) == len(set(keys)), "duplicate cache entry")
    return dict(zip(keys, zip(rows, values, bonus, strict=True), strict=True))


class SeedComplete(Exception):
    """The partial grid has no complete forecast and must stop before validation."""


class Trial:
    def __init__(self, kind):
        self.kind = kind
        self.token = namespace()
        self.folder = WORK/self.token
        self.folder.mkdir(exist_ok=True)
        self.prior = kind in ("grow", "warm")
        self.calculator = measure.calibrate
        self.metrics = dict(run=kind, namespace=self.token)
        self.bundle = self.folder/"pairs.npz"
        self.cal = self.folder/"calibration.npz"

    def calibrate(self, panel, reg, files, out):
        start = clock()
        med, older = study.groups(reg.people)
        self.hold = set(older[-3:])
        self.panel = identity([self.token, reg.ids, med, older, panel.slices, panel.g.shape,
                               digest(out/"partition.tsv"), digest(out/"people.tsv")])
        if self.prior:
            with open_checked(self.cal) as saved:
                require(str(saved["panel"]) == self.panel, "different ordered panel")
                (out/"calibration.tsv").write_bytes(saved["table"].tobytes())
                result = [tuple(saved[f"v{i}_{j}"] for j in range(5)) for i in range(2)]
                result = [(a, *(v[()] for v in row)) for a, *row in result]
        else:
            result = self.calculator(panel, reg, files, out)
            if self.kind == "seed":
                table = np.frombuffer((out/"calibration.tsv").read_bytes(), "u1")
                seal(self.cal, panel=self.panel, table=table,
                     **{f"v{i}_{j}": v for i, row in enumerate(result) for j, v in enumerate(row)})
        self.metrics["calibration_s"] = round(clock()-start, 6)
        self.context = identity([self.panel, digest(out/"calibration.tsv")])
        return result

    def executor(self, *args, **kwargs):
        self.ctx = kwargs["mp_context"]
        return self

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def map(self, scorer, tasks, chunksize):
        # Called in place of the pool only after the original panel construction,
        # partition, calibration, window map, thinning and HMM compilation.
        start = clock()
        tasks = list(tasks)
        require(len(tasks) == len(set(tasks)) == 2067, "replay requests")
        ctx = identity([self.context, tasks, digest(self.tmp/"windows.tsv")])
        if self.kind == "seed":
            tasks = [t for t in tasks if t[1] not in self.hold]
        records = {}
        if self.prior:
            with open_checked(self.bundle) as f:
                require(str(f["context"]) == ctx, "different requests or map")
                records = unpack(f)
        todo = [t for t in tasks if t not in records]
        require(set(records) <= set(tasks), "unexpected cached request")
        require(len(todo) == dict(seed=1989, grow=78, fresh=2067, warm=0)[self.kind], "request count")
        if self.kind == "grow":
            require(all(t[1] in self.hold for t in todo), "withheld targets")
        self.metrics.update(requests=len(tasks), hits=len(records), computed=len(todo),
                            read_s=round(clock()-start, 6))
        tick = clock()
        if todo:
            with ProcessPoolExecutor(max_workers=2, mp_context=self.ctx) as workers:
                for t, item in zip(todo, workers.map(scorer, todo, chunksize=chunksize), strict=True):
                    records[t] = item
        self.metrics["compute_s"] = round(clock()-tick, 6)
        tick = clock()
        ordered = [records[t] for t in tasks]
        if self.kind in ("seed", "grow"):
            seal(self.bundle, context=ctx, **pack(ordered))
        self.metrics.update(write_s=round(clock()-tick, 6),
                            cache_bytes=sum(p.stat().st_size for p in self.folder.iterdir())
                            if self.kind != "fresh" else 0)
        if self.kind == "seed":
            raise SeedComplete
        yield from ordered

    def run(self, tmp):
        self.tmp = tmp
        audit.authenticate(REPLAY/"outputs")
        start = clock()
        with ExitStack() as patches:
            patches.enter_context(patch.object(measure, "ThreadPoolExecutor", lambda n: ThreadPoolExecutor(2)))
            patches.enter_context(patch.object(measure, "calibrate", self.calibrate))
            patches.enter_context(patch.object(direct, "ProcessPoolExecutor", self.executor))
            try:
                direct.run(CACHE, tmp)
            except SeedComplete:
                require(self.kind == "seed", "seed stage")
        self.metrics["screen_s"] = round(clock()-start, 6)
        count, arrays = 0, "partial"
        if self.kind != "seed":
            require(digest(tmp/"screen_lock.tsv") == audit.DIRECT, "screen before reveal")
            checks.measure(tmp, "check")
            update.updates(tmp)
            replay.run(tmp)
            require(digest(tmp/"replay_lock.tsv") == audit.REPLAY, "replay before audit")
            audit.run(tmp)
            exchange.run(tmp)
            results.run(tmp)
            shared.run(tmp)
            paths.run(tmp)
            trios.run(tmp)
            self.metrics["elapsed_s"] = round(clock()-start, 6)
            with np.load(tmp.parent/"work/scores.npz", allow_pickle=False) as f:
                arrays = window_hash(f["local"], f["flags"])
            expected = {p.name for p in (REPLAY/"outputs").glob("*.tsv")} - {"inputs.tsv"}
            require({p.name for p in tmp.glob("*.tsv")} == expected and len(expected) == 33, "inventory")
            for name in sorted(expected):
                require(digest(tmp/name) == digest(REPLAY/"outputs"/name), name)
                count += 1
        else:
            self.metrics["elapsed_s"] = self.metrics["screen_s"]
        self.metrics.update(matched=count, windows=arrays)


if __name__ == "__main__":
    threads()
    run, = sys.argv[1:]
    require(run in ("seed", "grow", "fresh", "warm"), run)
    first = activity()
    trial = Trial(run)
    with TemporaryDirectory(dir=WORK) as tmp:
        out = Path(tmp)/"outputs"
        out.mkdir()
        trial.run(out)
    record = trial.metrics
    record.update(load(first))
    print("Result", record, flush=True)
    append("reuse", [record])
