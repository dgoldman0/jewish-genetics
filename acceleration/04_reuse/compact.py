"""Cache the filtered input rows as well as the score cache for a fixed replay panel."""
import sys
from tempfile import TemporaryDirectory
from time import perf_counter as clock
from types import SimpleNamespace
from unittest.mock import patch
from pathlib import Path

import numpy as np

import reuse
from reuse import Trial, direct, measure, open_checked, seal
from shared_run import WORK, activity, append, digest, identity, load, require, threads

VECTORS = ("h", "tv", "ch", "bp", "blk", "f", "cm")


class Rows:
    """Sparse view in the original roster coordinates. Missing rows raise KeyError."""
    def __init__(self, indices, g, total):
        self.index = {i: j for j, i in enumerate(indices)}
        require(len(self.index) == len(g), "retained rows")
        self.g = g
        self.shape = total, g.shape[1]

    def __getitem__(self, i):
        return self.g[self.index[i]]


class InputPanel:
    def __init__(self, trial):
        self.trial = trial
        self.path = trial.folder/"inputs.npz"
        self.source = measure.Panel
        self.chop = direct.chop

    def obtain(self, reg, tables, files):
        # study.sources has already checked all public screen inputs including the
        # complete matrix. Cache only pre-partition data in a separate archive.
        t = clock()
        ids = [int(p["idx"]) for p in reg.people if p["panel"] != "low_gp"]
        require(len(ids) == len(set(ids)) == 43, "fixed search roster")
        self.indices = ids
        self.total = len(reg.ids)
        token = identity([self.trial.token, reg.ids, ids])
        if self.trial.prior:
            with open_checked(self.path) as data:
                require(str(data["roster"]) == token, "different filtered input")
                p = SimpleNamespace(**{k: data[k] for k in VECTORS}, g=data["g"])
                require(p.g.shape == (len(ids), len(p.h)), "compact layout")
        else:
            p = self.source(reg, tables, files)
            seal(self.path, roster=token, g=p.g[ids], **{k: getattr(p, k) for k in VECTORS})
        self.elapsed = clock()-t
        return p

    def split(self, p, test, indices, work):
        if self.trial.prior:
            selected = [self.indices.index(i) for i in indices]
            self.chop(p, test, selected, work)
            p.g = Rows(self.indices, p.g, self.total)
        else:
            self.chop(p, test, indices, work)


def main(kind):
    require(kind in ("seed", "grow", "warm"), kind)
    threads()
    first = activity()
    token = identity([reuse.namespace(), digest(Path(__file__))])
    with patch.object(reuse, "namespace", lambda: token):
        trial = Trial(kind)
    panel = InputPanel(trial)
    with TemporaryDirectory(dir=WORK) as tmp:
        out = Path(tmp)/"outputs"
        out.mkdir()
        with patch.object(measure, "Panel", panel.obtain), patch.object(direct, "chop", panel.split):
            trial.run(out)
    record = trial.metrics
    record.update(input_bytes=panel.path.stat().st_size, panel_s=round(panel.elapsed, 6), **load(first))
    print("Result", record, flush=True)
    append("compact", [record])


if __name__ == "__main__":
    main(sys.argv[1])
