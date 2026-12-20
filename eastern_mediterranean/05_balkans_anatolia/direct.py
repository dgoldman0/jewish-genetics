"""Use the original regional fit to test the full selected rectangle directly."""
import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from cohort import ids, key, roster
from prepare import STAGE, WORK, OUT, PRIOR, WEST, bindings, rows, save, check, sha

sys.path.insert(0, str(STAGE/"03_adaptive_kinship"))
import adaptive
import panels
import regional
import stability


def run(old, workers):
    bindings()
    pairs, controls, _, _, _ = roster(PRIOR, WEST)
    requested = {key(*k) for k in [*pairs, *controls]}
    base = old/"work/wide"
    p = panels.load_panel(base/"panel.tsv", base/"panel.npz", old/"work/pilot.snp")
    check([{k:str(v) for k,v in r.items()} for r in p.sources] == rows(PRIOR/"wide/inputs.tsv"), "Panel")
    status = rows(PRIOR/"wide/status.tsv")
    names = [x["genetic_id"] for x in p.rows]
    check(names == [r["id"] for r in status], "Panel order")
    sums = panels.moments(p, WORK/"moments.npz")
    result = adaptive.cross_fit(sums)
    adaptive.apply_quality(result, p.rows)
    with TemporaryDirectory(dir=WORK) as d:
        data, _ = regional.regional_fit(p, sums, result, regional.compiler(d))
    order = [(names[i], names[j]) for i, j in zip(data["i"], data["j"], strict=True)]
    eligible = [(r["id"], names[i+j+1]) for i, r in enumerate(status)
                for j, v in enumerate(r["later"]) if v == "s"]
    check(order == eligible, "Eligible pair order")
    previous = {ids(r): r for r in rows(PRIOR/"wide/pairs.tsv")}
    check(set(previous) == {order[k] for k in np.flatnonzero(data["trigger"])}, "Previous selections")
    selected = [k for k, pair in enumerate(order) if key(*pair) in requested]
    check(len(selected) == len(requested) == 395, "Requested comparisons")
    for rev, dest in ((False, OUT/"direct"), (True, WORK/"reverse/direct")):
        batch = stability.execute("direct", p, result, data, selected, adaptive.PILOT_FILE, workers, rev)
        tests = [entry[0] for entry in batch]
        check([ids(r) for r in tests] == [order[k] for k in selected], "Returned pairs")
        for r in tests:
            if ids(r) in previous:
                check(all(str(v) == previous[ids(r)][k] for k, v in r.items() if k != "study"), ids(r))
        panels.write(dest/"pairs.tsv", tests, stability.PAIR_FIELDS)
        panels.write(dest/"draws.tsv", (r for _, runs, _, _ in batch for r in runs), stability.RUN_FIELDS)
        print("Joint", sum(r["joint"] for r in tests), "stable", sum(r["evidence"] == "stable" for r in tests),
              "including five controls", flush=True)
    replay = [dict(file=name, forward=sha(OUT/"direct"/name), reverse=sha(WORK/"reverse/direct"/name))
              for name in ("pairs.tsv", "draws.tsv")]
    check(all(r["forward"] == r["reverse"] for r in replay), "Reverse order")
    save(OUT/"direct/replay.tsv", replay)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("historical", type=Path)
    ap.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = ap.parse_args()
    run(args.historical, args.workers)
