"""Run the original self-nesting method and audit extra selections on the same panels."""
from itertools import combinations
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np
from compute import HERE, OUT, WORK, old, read, save, sha, check
from tabulate import CODES, FITS

PLAN = "ef86734381aa0df05d9ab9a5202f3ea4903f1ed4"
DIGEST = "abf2d22080907305fad8c27ada27361b488c7fb925d98d130c83fa348b167efa"


def compare(fit):
    folder = WORK/fit
    dest = OUT/fit/"nested"
    snp = WORK/"pilot.snp"
    p = old.panels.load_panel(folder/"panel.tsv", folder/"panel.npz", snp)
    check(p.sources == read(OUT/fit/"inputs.tsv") or
          [{k: str(v) for k, v in r.items()} for r in p.sources] == read(OUT/fit/"inputs.tsv"),
          "Panel binding")
    cache = folder/"moments.npz"
    result, calls = old.adaptive.run(p, folder/"nested", cache)
    dest.mkdir(exist_ok=True, parents=True)
    for name in ("agreement", "nodes", "validation", "summary", "screen"):
        shutil.copyfile(folder/"nested"/(name+".tsv"), dest/(name+".tsv"))
    order = [r["genetic_id"] for r in p.rows]
    nested = {(r["id1"], r["id2"]): r["call"] for r in calls}
    regional = {(r["id1"], r["id2"]): r for r in read(OUT/fit/"pairs.tsv")}
    status = read(OUT/fit/"status.tsv")
    check(order == [r["id"] for r in status], "Status order")
    union, extra = [], set()
    for i, j in combinations(range(len(order)), 2):
        code = CODES[old.adaptive.REASONS[result.reason[i, j]]]
        check(status[i]["later"][j-i-1] == code, "Eligibility")
        if code != "s":
            continue
        key = order[i], order[j]
        flat = int(result.flat_trigger[i, j])
        if not flat and key not in nested and key not in regional:
            continue
        row = old.adaptive.pair_metrics(p, result, i, j)
        check((row["score_fail"] == "none") == (key in nested), "Nested selection")
        union.append(dict(**row, nested=nested.get(key, "absent"),
                          regional=regional.get(key, {}).get("evidence", "absent")))
        if key not in regional:
            extra.add((i, j))
    save(dest/"union.tsv", union)
    print(fit, "additional checks", len(extra), flush=True)
    if not extra:
        return
    with TemporaryDirectory(dir=folder) as tmp:
        data, _ = old.regional.regional_fit(p, old.panels.moments(p, cache), result,
                                            old.regional.compiler(tmp))
    lookup = {(i, j): k for k, (i, j) in enumerate(zip(data["i"], data["j"]))}
    check({(order[i], order[j]) for (i, j), k in lookup.items() if data["trigger"][k]} ==
          set(regional), "Regional refit")
    keys = sorted(lookup[pair] for pair in extra)
    for rev in (False, True):
        d = folder/"reverse_extra" if rev else dest/"extra"
        batch = old.stability.execute("diagnostic", p, result, data, keys, old.adaptive.PILOT_FILE, 2, rev)
        rows = [r for r, _, _, _ in batch]
        check(all(not r["trigger"] for r in rows), "Diagnostic separation")
        flags = sum(r["original"] in ("genome", "segment") for r in rows)
        summary = old.stability.summarize("diagnostic", "extra", rows, len(rows), len(rows), flags, True)
        old.stability.export(d, batch, [summary], p.sources)
    replay = [dict(file=f.name, forward=sha(f), reverse=sha(folder/"reverse_extra"/f.name))
              for f in sorted((dest/"extra").glob("*.tsv"))]
    check(all(r["forward"] == r["reverse"] for r in replay), "Diagnostic replay")
    save(dest/"extra"/"replay.tsv", replay)


def main(fits):
    for fit in fits:
        check(fit in FITS, fit)
        compare(fit)
    manifest = read(HERE/"inputs.tsv")
    design = HERE/"NESTING.md"
    check(sha(design) == DIGEST, "Comparison plan")
    manifest.append(dict(repository="jewish-genetics", revision=PLAN,
                         file="eastern_mediterranean/02_historical_search/NESTING.md",
                         accession="design", size_bytes=design.stat().st_size, sha256=DIGEST))
    save(OUT/"inputs.tsv", manifest)


if __name__ == "__main__":
    main(sys.argv[1:] or FITS)
