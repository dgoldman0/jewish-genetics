"""Score fixed strings and necessary conditions on disjoint marker sets."""
from itertools import combinations
import hashlib
from pathlib import Path
import shutil
import sys

import numpy as np

from stage import (HERE, WORK, BOUNDS, SEEDS, FIRST, SECOND, SIX, QUARTET, label, require,
                   read, save)
from hungary import hungary
from phase import name


def strings(y, h, f, m, tv, orig, grids, left):
    # h has shape (2, sites). Select a copy ONCE from the original positions.
    called = y < 3
    require(np.array_equal(h[:, called].sum(0), y[called]), "phase genotype agreement")
    errors = (h != f)[:, called & orig].sum(1)
    pick = int(errors[1] < errors[0])
    rows = []
    for grid, sites in grids.items():
        for span, side in (("full", True), ("left", left), ("right", ~left)):
            mask = sites & called & side
            different = f != m
            mismatch = h != f
            hom = mismatch.all(0)
            opposite = (h != m).all(0)
            # For an allowed heterozygote exactly one column matches.
            # Successive forced columns determine the minimum switch count.
            path = mismatch[0, mask & (y == 1)]
            changes = int((path[1:] != path[:-1]).sum())
            rows.append(dict(grid=grid, span=span, chosen=pick, tied=int(errors[0] == errors[1]),
                             sites=int((sites & side).sum()), n=int(mask.sum()), tv_n=int((mask & tv).sum()),
                             distinct=int((mask & different).sum()), tv_distinct=int((mask & tv & different).sum()),
                             het=int(len(path)), forced_switches=changes,
                             both_f=int((mask & hom).sum()), both_m=int((mask & opposite).sum()),
                             tv_both_f=int((mask & tv & hom).sum()), tv_both_m=int((mask & tv & opposite).sum()),
                             chosen_f=int((mask & mismatch[pick]).sum()),
                             other_f=int((mask & mismatch[1-pick]).sum()),
                             tv_chosen_f=int((mask & tv & mismatch[pick]).sum()),
                             chosen_m=int((mask & (h[pick] != m)).sum()),
                             other_m=int((mask & (h[1-pick] != m)).sum()),
                             tv_chosen_m=int((mask & tv & (h[pick] != m)).sum())))
    return pick, rows


def historical(d, dest):
    parent = d["ok"] & d["focus"]
    prev = d["prev"]
    joint = (d["g"][:, 2:] < 3).all(1)
    records = []
    for col, who in enumerate((FIRST, SECOND), 2):
        g = d["g"][:, col]
        h = d["gt"][:, col].T
        orig = parent & prev
        pick, counts = strings(g, h, d["f"], d["m"], d["tv"], orig,
                               dict(original=orig, additional=parent & ~prev, combined=parent,
                                    joint_original=orig & joint, joint_additional=parent & ~prev & joint,
                                    joint_combined=parent & joint), d["hleft"])
        records.extend(dict(person=who, **row) for row in counts)
    save(dest / "historical_phase.tsv", records)


def necessary(g, tv, mask):
    valid = mask & (g < 3).all(0)
    bad = valid & (g == 0).any(0) & (g == 2).any(0)
    n, v = int(valid.sum()), int((valid & tv).sum())
    cf, ct = int(bad.sum()), int((bad & tv).sum())
    decision = "sparse" if n < 50 or v < 10 else "pass" if 100*cf <= n and ct <= 1 else "fail"
    return dict(n=n, tv_n=v, conflicts=cf, tv_conflicts=ct, tolerance=decision)


def groups(d, src, dest):
    registry = {(int(r["a"][1:]), int(r["b"][1:])): r["seed"] for r in read(src / "register.tsv")}
    pairs = {tuple(sorted(p)) for p in combinations(QUARTET, 2)}
    rows = []
    for ids in sorted(pairs | set(registry)) + sorted(tuple(sorted(t)) for t in combinations(SIX, 4)):
        kind = ("quartet" if set(ids) == set(QUARTET) else "other_four") if len(ids) == 4 else (
            "selected" if ids in pairs and ids in registry else "nonhub" if ids in pairs else "other_pair")
        for grid, sites in (("extra", d["extra"]), ("original", d["original"])):
            for span, mask in (("full", True), ("left", d["left"]), ("right", ~d["left"])):
                if span != "full" and kind in ("other_four", "other_pair"):
                    continue
                tests = necessary(d["bray"][list(ids)], d["btv"], sites & d["bfocus"] & mask)
                rows.append(dict(people=",".join(map(label, ids)), kind=kind,
                                 seed=registry.get(ids, "."), grid=grid, span=span, **tests))
    save(dest / "groups.tsv", rows)


def modern(c, d, phasing, rows, ranks, selected):
    a, b = d["a"], d["b"]
    f, m, tv = (d[k][a] for k in ("f", "m", "tv"))
    orig = d["prev"][a] & d["original"][b]
    grids = dict(original=orig, additional=~orig, fresh=d["extra"][b], combined=np.ones(len(a), bool))
    require(not np.any(orig & d["extra"][b]), "disjoint")
    targets = SIX if c == 6 else (272,)
    for panel in (["all"] + ([label(i) for i in QUARTET] if c == 6 else [])):
        for seed in SEEDS:
            file = phasing / name(c, panel, seed) / "phase.npz"
            with np.load(file) as z:
                ids, h = z["ids"], z["h"]
            meta, = [r for r in read(phasing / "phasing.tsv") if
                     (r["chrom"], r["panel"], r["seed"]) == (str(c), panel, str(seed))]
            require(hashlib.sha256(h.tobytes()).hexdigest() == meta["calls"], "phase digest")
            expected = d["bray"][ids]
            require(np.array_equal(h.sum(1), np.where(expected < 3, expected, 6)), "modern dosage")
            y = expected[:, b]
            for i in targets:
                if panel != "all" and panel != label(i):
                    continue
                k = list(ids).index(i)
                key = dict(chrom=c, person=label(i), panel=panel, seed=seed)
                pick, counts = strings(y[k], h[k][:, b], f, m, tv, orig, grids, d["left"][b])
                rows.extend(dict(**key, **row) for row in counts)
                if c == 6 and i in QUARTET:
                    selected[panel == "all", seed, i] = h[k, pick].copy()
                if panel != "all":
                    continue
                for grid in ("original", "combined"):
                    # Among complete comparators, select the better strand at original positions only.
                    common = (y[k] < 3) & grids[grid]
                    eligible = (y[:, common] < 3).all(1)
                    eligible[k] = False
                    calls = h[:, :, b]
                    ref = common & orig
                    pick_all = np.argmin((calls[:, :, ref] != f[ref]).sum(2), axis=1)
                    fixed = calls[np.arange(len(ids)), pick_all]
                    require(pick_all[k] == pick, "frozen choice")
                    match = (fixed[:, common] != f[common]).sum(1)
                    errors = match[eligible]
                    ranks.append(dict(**key, grid=grid, n=int(common.sum()), peers=len(errors),
                                      target=int(match[k]), fewer=int((errors < match[k]).sum()),
                                      equal=int((errors == match[k]).sum()),
                                      median=float(np.median(errors)) if len(errors) else "NA"))


def quartet(d, selected, dest):
    result = []
    for joint in (True, False):
        for seed in SEEDS:
            h = np.stack([selected[joint, seed, i] for i in QUARTET])
            for span, mask in (("full", True), ("left", d["left"]), ("right", ~d["left"])):
                use = d["bfocus"] & d["extra"] & (h < 3).all(0) & mask
                diff = use & (h != h[0]).any(0)
                reference = selected[True, SEEDS[0], QUARTET[0]]
                delta = {label(i) + "_vs_first": int(((copy != reference) & use).sum())
                         for i, copy in zip(QUARTET, h, strict=True)}
                result.append(dict(panel="all" if joint else "separate", seed=seed, span=span,
                                   n=int(use.sum()), conflicts=int(diff.sum()),
                                   tv_n=int((use & d["btv"]).sum()),
                                   tv_conflicts=int((diff & d["btv"]).sum()), **delta))
    save(dest / "quartet.tsv", result)


def intersection(d, dest):
    # Joint sitewise predictions must be counted at the intersection, never summed across panels.
    a, b = d["a"], d["b"]
    original = d["prev"][a] & d["original"][b]
    historic = d["g"][a, 2:].T
    modern_calls = d["bray"][list(QUARTET)][:, b]
    rows = []
    for group, calls, f, m, tv, grids in [
        ("ancient", d["g"][:, 2:].T, d["f"], d["m"], d["tv"],
         {"original": d["prev"], "additional": ~d["prev"],
          "fresh": ~d["prev"] & ~d["used"], "combined": d["ok"]}),
        ("modern", modern_calls, d["f"][a], d["m"][a], d["tv"][a],
         {"original": original, "additional": ~original,
          "fresh": d["extra"][b], "combined": np.ones(len(a), bool)}),
        ("joint", np.vstack([historic, modern_calls]), d["f"][a], d["m"][a], d["tv"][a],
         {"original": original, "additional": ~original,
          "fresh": d["extra"][b], "combined": np.ones(len(a), bool)})]:
        for grid, keep in grids.items():
            base = (d["ok"] & d["focus"]) if group == "ancient" else np.ones(len(a), bool)
            for kind, use in (("all", True), ("tv", tv)):
                common = keep & base & (calls < 3).all(0) & use
                bad_f = (calls == 2 * (1-f)).any(0)
                bad_m = (calls == 2 * (1-m)).any(0)
                rows.append(dict(group=group, grid=grid, markers=kind, n=int(common.sum()),
                                 distinct=int((common & (f != m)).sum()),
                                 against_f=int((common & bad_f).sum()), against_m=int((common & bad_m).sum()),
                                 f_only=int((common & ~bad_f & bad_m).sum()),
                                 m_only=int((common & ~bad_m & bad_f).sum())))
    save(dest / "intersection.tsv", rows)


def main(src, phasing, pilot, dest):
    dest.mkdir()
    pre = read(pilot / "phasing.tsv")
    full = read(phasing / "phasing.tsv")
    require(len(full) == 18 and full[:1] == pre, "repeated chromosome 6 phase")
    for folder in [src, phasing]:
        for p in folder.glob("*.tsv"):
            shutil.copyfile(p, dest / p.name)
    rows, ranks, selected = [], [], {}
    for c in BOUNDS:
        with np.load(src / f"aligned{c}.npz") as z:
            d = dict(z)
        modern(c, d, phasing, rows, ranks, selected)
        if c == 6:
            historical(d, dest)
            intersection(d, dest)
            groups(d, src, dest)
            quartet(d, selected, dest)
            hungary(d, dest)
    save(dest / "modern_phase.tsv", rows)
    save(dest / "ranks.tsv", ranks)


if __name__ == "__main__":
    require(Path.home() / "jewish-genetics" in HERE.parents, "workstation")
    main(*(WORK / name_part for name_part in sys.argv[1:]))
