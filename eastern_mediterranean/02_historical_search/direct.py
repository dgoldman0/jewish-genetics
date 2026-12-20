"""Use the published regional model directly on the remaining diagnostic pairs."""
from tempfile import TemporaryDirectory

import numpy as np

from compute import HERE, WORK, OUT, old, read, check, save, sha
from tabulate import FITS, annotated, panel

PLAN = "b82d4797cbdf0981be376d49bc702c2b0f4fb302"
DIGEST = "7cc86b312494433c4d72fcc68dc9692825adb50c1b798a82b6279771010d6a78"


def direct(fit, repeat=None):
    folder, dest = WORK/fit, OUT/fit
    p = old.panels.load_panel(folder/"panel.tsv", folder/"panel.npz", WORK/"pilot.snp")
    check([{k: str(v) for k, v in r.items()} for r in p.sources] == read(dest/"inputs.tsv"),
          "Panel binding")
    people = panel(read(OUT/"people.tsv"), fit)
    names = [r["genetic_id"] for r in p.rows]
    check(names == [r["id"] for r in people], "Roster order")
    relatives = annotated(people)
    covered = {(r["id1"], r["id2"]) for r in read(dest/"nested/union.tsv")}
    primary = {(r["id1"], r["id2"]) for r in read(dest/"pairs.tsv")}
    sums = old.panels.moments(p, folder/"moments.npz")
    result = old.adaptive.cross_fit(sums)
    old.adaptive.apply_quality(result, p.rows)
    with TemporaryDirectory(dir=folder) as tmp:
        data, _ = old.regional.regional_fit(p, sums, result, old.regional.compiler(tmp))
    order = [(names[i], names[j]) for i, j in zip(data["i"], data["j"])]
    check({order[k] for k in np.flatnonzero(data["trigger"])} == primary, "Refit")
    keys = [k for k, pair in enumerate(order) if pair not in covered and
            (fit == "late" or frozenset(pair) in relatives)]
    label = "direct" if repeat is None else "repeat"
    if repeat is not None:
        covered.update((r["id1"], r["id2"]) for r in read(dest/"direct/pairs.tsv"))
        keys = [k for k, pair in enumerate(order) if pair not in covered and frozenset(pair) in repeat]
    print(fit, len(keys), "additional pairs", flush=True)
    for rev in (False, True):
        d = folder/("reverse_"+label) if rev else dest/label
        batch = old.stability.execute(label, p, result, data, keys, old.adaptive.PILOT_FILE, 4, rev)
        rows = [r for r, _, _, _ in batch]
        check(all(not r["trigger"] for r in rows), "Unselected diagnostic pairs")
        flags = sum(r["original"] in ("genome", "segment") for r in rows)
        summary = old.stability.summarize(label, "additional", rows, len(rows), len(rows), flags, True)
        old.stability.export(d, batch, [summary], p.sources)
    replay = [dict(file=f.name, forward=sha(f), reverse=sha(folder/("reverse_"+label)/f.name))
              for f in sorted((dest/label).glob("*.tsv")) if f.name != "replay.tsv"]
    check(all(r["forward"] == r["reverse"] for r in replay), "Direct replay")
    save(dest/label/"replay.tsv", replay)


if __name__ == "__main__":
    design = HERE/"DIRECT.md"
    check(sha(design) == DIGEST, "Direct comparison plan")
    for name in FITS:
        direct(name)
    manifest = [r for r in read(OUT/"inputs.tsv") if r["revision"] != PLAN]
    manifest.append(dict(repository="jewish-genetics", revision=PLAN,
                         file="eastern_mediterranean/02_historical_search/DIRECT.md",
                         accession="design", size_bytes=design.stat().st_size, sha256=DIGEST))
    save(OUT/"inputs.tsv", manifest)
