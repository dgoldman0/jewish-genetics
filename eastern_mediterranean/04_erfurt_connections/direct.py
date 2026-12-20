"""Direct, symmetric segment review of the scorable western by eastern rectangle."""
import argparse
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from prepare import STAGE, WORK, PRIOR, OUT, rows, save, check, sha, bindings
sys.path.insert(0, str(STAGE/"03_adaptive_kinship"))
import adaptive
import panels
import regional
import stability
from background_peers import profiles


def reference_families(result, ids):
    family = dict(zip(ids, profiles(result)[0].tolist(), strict=True))
    for r in rows(PRIOR/"review.tsv"):
        if r["fit"] == "wide" and r["archive_degree"] != "-":
            lo, hi = sorted([family[r["a"]], family[r["b"]]])
            family = {k: lo if v == hi else v for k, v in family.items()}
    refs = [r for r in rows(PRIOR/"reads/references.tsv") if r["croatian"] == "1"]
    check(len(refs) == 45 and all(family[r["id"]] == int(r["family"]) for r in refs), "Family labels")
    save(OUT/"families.tsv", (dict(id=k, family=v) for k, v in family.items()))


def run(old, workers):
    bindings()
    base = old/"work/wide"
    p = panels.load_panel(base/"panel.tsv", base/"panel.npz", old/"work/pilot.snp")
    check([{k:str(v) for k,v in r.items()} for r in p.sources] == rows(PRIOR/"wide/inputs.tsv"), "Inputs")
    ids = [x["genetic_id"] for x in p.rows]
    status = rows(PRIOR/"wide/status.tsv")
    check(ids == [r["id"] for r in status], "Order")
    people = {r["id"]:r for r in rows(PRIOR/"people.tsv") if r["id"] in ids}
    sums = panels.moments(p, WORK/"moments.npz")
    result = adaptive.cross_fit(sums)
    adaptive.apply_quality(result, p.rows)
    reference_families(result, ids)
    with TemporaryDirectory(dir=WORK) as d:
        data, _ = regional.regional_fit(p, sums, result, regional.compiler(d))
    order = [(ids[i],ids[j]) for i,j in zip(data["i"],data["j"],strict=True)]
    eligible = [(r["id"],ids[i+j+1]) for i,r in enumerate(status) for j,v in enumerate(r["later"]) if v=="s"]
    check(order == eligible, "Scored roster")
    previous = {(r["id1"],r["id2"]):r for r in rows(PRIOR/"wide/pairs.tsv")}
    check(set(previous) == {order[k] for k in np.flatnonzero(data["trigger"])}, "Prior selections")
    controls = {(r["a"], r["b"]) for r in rows(PRIOR/"review.tsv") if r["fit"]=="wide" and r["control"]!="-"}
    selected = [k for k,(a,b) in enumerate(order) if (a,b) in controls or people[a]["area"] != people[b]["area"]]
    check(len(controls)==5 and len(selected)==13935, "Analysis scope")
    for rev in (False, True):
        dest = WORK/"reverse" if rev else OUT/"direct"
        batch = stability.execute("direct", p, result, data, selected, adaptive.PILOT_FILE, workers, rev)
        tests = [entry[0] for entry in batch]
        check([(r["id1"],r["id2"]) for r in tests] == [order[k] for k in selected], "Returned pairs")
        for r in tests:
            pair = r["id1"],r["id2"]
            if pair in controls:
                check(all(str(v)==previous[pair][k] for k,v in r.items() if k!="study"), pair)
        panels.write(dest/"pairs.tsv", tests, stability.PAIR_FIELDS)
        panels.write(dest/"draws.tsv", (r for _,runs,_,_ in batch for r in runs), stability.RUN_FIELDS)
        print("Joint", sum(r["joint"] for r in tests), "stable", sum(r["evidence"]=="stable" for r in tests),
              "including five controls", flush=True)
    replay = [dict(file=name, forward=sha(OUT/"direct"/name), reverse=sha(WORK/"reverse"/name))
              for name in ("pairs.tsv","draws.tsv")]
    check(all(r["forward"]==r["reverse"] for r in replay), "Reverse order")
    save(OUT/"direct/replay.tsv", replay)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical", type=Path)
    parser.add_argument("--workers", type=int, default=4, choices=range(1,9))
    args = parser.parse_args()
    run(args.historical, args.workers)
