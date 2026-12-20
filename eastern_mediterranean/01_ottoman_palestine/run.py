"""Run in a fresh staging directory on the workstation. No read downloads."""
import argparse
import hashlib
from itertools import combinations
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np

from prepare import (CACHES, HERE, OLD, OUT, SISTER, WORK, check, read, save, sha)

sys.path[:0] = [str(HERE/SISTER), str(HERE/OLD)]
import adaptive
import panels
import regional
import stability


def inputs(cache):
    pins = {r["key"]: r for r in read(HERE/OLD/"outputs/inputs.tsv")}
    paths = {key: cache/pins[key]["source"] for key in CACHES}
    for r in read(HERE/"inputs.tsv"):
        if r["repository"] != "public":
            check(sha(HERE/r["file"]) == r["sha256"], r["file"])
    for k, file in paths.items():
        check(file.stat().st_size == int(pins[k]["size_bytes"]) and sha(file) == pins[k]["sha256"], k)
    return paths, {k: read(HERE/pins[k]["source"]) for k in ("map", "roster", "labels", "people")}


def unpacked_map(paths, tables):
    with np.load(paths["matrix"]) as z:
        check(list(z["genetic_id"]) == [r["genetic_id"] for r in tables["roster"]], "Archive order")
        ch, bp, tv, cm = [z[k] for k in ("chrom", "bp37", "is_tv", "cm")]
        for v, pin in zip((ch, bp, tv, cm), tables["map"], strict=True):
            check(hashlib.sha256(v.tobytes()).hexdigest() == pin["sha256"], pin["source"])
        packed = z["packed_mat"]
    check(packed.shape == (5939, (len(bp)+3)//4) and packed.dtype == np.uint8, "Matrix shape")
    check(len(ch) == 1145078 and np.all(np.diff(ch.astype("i8")*10**9+bp) > 0), "Marker order")
    check(np.all((np.diff(ch) != 0) | (np.diff(cm) >= 0)), "Nonmonotonic genetic map")
    return ch, bp, tv, cm, packed


def marker_map(path, ch, bp, tv, cm, dest):
    """Match the same strand-unambiguous autosomal subset used in the backward search."""
    bases = []
    with path.open() as f, dest.open("w") as w:
        for line in f:
            rs, c, _, x, a, b = line.split()
            i = len(bases)
            if i == len(ch):
                break
            if c != str(ch[i]) or int(x) != bp[i] or a+b not in ("AC","CA","TG","GT","AG","GA","TC","CT"):
                continue
            bases.append(a+b)
            w.write(f"{rs}\t{c}\t{float(cm[i])/100:.15g}\t{x}\t{a}\t{b}\n")
    bases = np.array(bases)
    check(len(bases) == len(ch) and np.array_equal(np.isin(bases, ["AC","CA","TG","GT"]), tv),
          "Reference alleles or transversions")
    return bases


def historical(rows, packed, snp):
    valid = [r for r in rows if r["exclude"] == "none"]
    roster = [dict(genetic_id=r["id"], master_id=r["master_id"], role="PRIMARY",
                   damage=int("_d." in r["id"] or "_pmd." in r["id"])) for r in valid]
    save(WORK/"panel.tsv", roster)
    np.savez(WORK/"panel.npz", genetic_id=np.array([r["id"] for r in valid]),
             packed_mat=packed[[int(r["idx"]) for r in valid]], snp_sha256=sha(snp))
    p = panels.load_panel(WORK/"panel.tsv", WORK/"panel.npz", snp)
    sums = panels.moments(p)
    result = adaptive.cross_fit(sums)
    adaptive.apply_quality(result, p.rows)
    with TemporaryDirectory(dir=WORK) as tmp:
        data, _ = regional.regional_fit(p, sums, result, regional.compiler(tmp))
    lookup = {(i, j): k for k, (i, j) in enumerate(zip(data["i"], data["j"]))}
    selected = np.flatnonzero(data["trigger"]).tolist()
    print(len(lookup), "scored,", len(selected), "selected", flush=True)
    pairs = []
    for i, j in combinations(range(len(valid)), 2):
        k = lookup.get((i, j))
        a, b = valid[i], valid[j]
        check((k is None) == bool(result.reason[i, j]), "Regional coverage")
        pair = dict(a=a["id"], b=b["id"], scope="east_west" if a["area"] != b["area"]
                    else a["area"]+("_within" if a["site"] == b["site"] else "_between"),
                    status=adaptive.REASONS[result.reason[i, j]], markers=int(result.overlap[0, i, j]),
                    transversions=int(result.overlap[1, i, j]))
        for key, field, mode in (("ratio","ratio",0), ("ratio_tv","ratio",1), ("z","z",0), ("z_tv","z",1)):
            pair[key] = "NA" if k is None else round(float(data[field][mode, k]), 7)
        pair["selected"] = int(k is not None and data["trigger"][k])
        pairs.append(pair)
    save(OUT/"screen.tsv", pairs)
    save(OUT/"markers.tsv", [dict(chrom=c, markers=hi-lo, transversions=int(p.tv[lo:hi].sum()),
                                  typed_floor=p.floor) for c, lo, hi in p.slices])
    for reverse in (False, True):
        folder = WORK/"reverse" if reverse else OUT/"stability"
        batch = stability.execute("panel", p, result, data, selected, adaptive.PILOT_FILE, 2, reverse)
        measured = [r for r, _, _, _ in batch]
        flags = sum(r["original"] in ("segment", "genome") for r in measured)
        summary = stability.summarize("panel", "all", measured, len(pairs), len(lookup), flags, False)
        stability.export(folder, batch, [summary], p.sources)
    save(OUT/"replay.tsv", [dict(file=f.name, forward=sha(f), reverse=sha(WORK/"reverse"/f.name))
                            for f in sorted((OUT/"stability").glob("*.tsv"))])
    check(all(r["forward"] == r["reverse"] for r in read(OUT/"replay.tsv")), "Reverse replay")


def main(cache, mode):
    WORK.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    paths, tables = inputs(cache)
    ch, bp, tv, cm, packed = unpacked_map(paths, tables)
    print("Verified archive and genotype order", flush=True)
    snp = WORK/"pilot.snp"
    bases = marker_map(paths["snp"], ch, bp, tv, cm, snp)
    for name in ("people.tsv", "inputs.tsv"):
        shutil.copyfile(HERE/name, OUT/name)
    if mode in ("all", "historical"):
        historical(read(HERE/"people.tsv"), packed, snp)
    if mode in ("all", "modern"):
        from backward import modern
        modern(paths, tables, packed, ch, bp, cm, tv, bases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--mode", choices=["all", "historical", "modern"], default="all")
    args = parser.parse_args()
    main(args.cache, args.mode)
