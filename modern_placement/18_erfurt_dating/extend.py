"""Extend the fixed public grid and carry the earlier study's code and marker exclusions forward."""
import os
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from ledger import HERE, PRIOR, CACHE, OUT, PLAN, WORK, check, read, save, sha

sys.path.insert(0, str(PRIOR))
import prepare as prior
import phase
from stage import QUARTET, SIX, SEEDS, label, BOY, MOM, FIRST, SECOND

LO, HI = 16369767, 21971326
HASH = "e69ac429406186de1ef390530a9c3d7fac59d537f3b9230663f9f2e129d843bd"


def verify():
    check(sha(HERE / "DESIGN.md") == PLAN and sha(OUT / "inputs.tsv") == HASH, "plan")
    check(os.getpriority(os.PRIO_PROCESS, 0) >= 15 and Path.home() / "jewish-genetics" in HERE.parents, "workstation")
    check(sha(CACHE / "phases1/phasing.tsv") == sha(PRIOR / "outputs/phasing.tsv"), "prior phases")
    for r in read(OUT / "inputs.tsv"):
        if r["key"] == "archived6":
            check(sha(CACHE / "pre3/aligned6.npz") == r["sha256"], "prior grid")
        elif not r["key"].startswith(("public/", "c6_")):
            check(sha(WORK / r["key"]) == r["sha256"], r["key"])


def build(dst):
    verify()
    dst.mkdir()
    files = prior.validate()
    ids, columns = prior.metadata(files, dst)
    check(sha(dst/"identity.tsv") == sha(PRIOR/"outputs/identity.tsv"), "metadata")
    people = [r for r in read(dst/"identity.tsv") if r["id"] in (BOY, MOM, FIRST, SECOND)]
    save(dst / "burials.tsv", people)
    source = prior.historical(files, ids, columns)
    ch, pos = source[:2]
    lo, hi = 9020427, 24999999
    prior.BOUNDS[6] = (lo, hi, 37)
    d = prior.calls(files, 6, lo, hi, pos[ch == 6])
    info = prior.align(6, d, files, prior.index_raw(files), source)
    start = d["cm"][d["bp"] >= lo].min()
    print("First typed marker from 21 cM", start, "right edge", d["cm"].max(), flush=True)
    check(d["bp"].max() < 25000000 and d["cm"].min() < 21 <= start < 22 and d["cm"].max() > 45,
          "typed flanks on the historical map")
    d["focus"] = (d["hbp"] >= LO) & (d["hbp"] <= HI)
    d["bfocus"] = (d["bp"] >= LO) & (d["bp"] <= HI)
    with np.load(CACHE / "pre3/aligned6.npz") as old:
        v = np.searchsorted(d["bp"], old["bp"])
        # Extending the historical map can reverse the internal coding of a flanking site.
        ab = d["alleles"][v]
        flip = np.array([x == y[::-1] for x,y in zip(old["alleles"], ab)])
        check(((ab == old["alleles"]) | flip).all() and np.array_equal(d["bp"][v], old["bp"]), "overlap")
        check(np.array_equal(np.where(flip, prior.FLIP[old["bray"]], old["bray"]), d["bray"][:,v]),
              "prior calls")
        check(np.array_equal(d["bp"][d["bfocus"]], old["bp"][old["bfocus"]]), "identical core")
    a, b = d["a"], d["b"]
    use = d["focus"][a] & d["prev"][a] & d["original"][b]
    check(use.sum() == 101 and d["tv"][a[use]].sum() == 12, "selection")
    d["shared"] = np.zeros(len(d["bp"]), bool)
    d["shared"][b[use]] = True
    d["pat"], d["mat"] = np.full((2, len(d["bp"])), 3, dtype="i1")
    d["pat"][b], d["mat"][b] = d["f"][a], d["m"][a]
    d["prior_index"], d["prior_flip"] = v, flip
    p = np.where(d["bray"] < 3, d["bray"], 0).sum(0) / (2 * (d["bray"] < 3).sum(0))
    check(np.isfinite(p).all(), "frequencies")
    d["p"] = p
    np.savez(dst/"aligned6.npz", **d)
    save(dst/"alignment.tsv", [dict(**info, prior_sites=len(v), flipped=int(flip.sum()),
                                    shared=int(use.sum()), min_cm=float(d["cm"].min()), max_cm=float(d["cm"].max()))])
    print(info, flush=True)


def extend(src, dst):
    verify()
    dst.mkdir()
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(phase.phase, [(src, dst, 6, "all", seed) for seed in SEEDS]))
    save(dst/"phasing.tsv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(WORK / sys.argv[2])
    elif sys.argv[1] == "extend":
        extend(WORK / sys.argv[2], WORK / sys.argv[3])
    else:
        raise ValueError("command")
