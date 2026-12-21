"""Exploratory localization with the nine frozen copy choices. Never rephase a core."""
from collections import defaultdict
import sys
import numpy as np

from ledger import WORK, read, save, check, sha
from endpoints import panels, verify, QUARTET, NAMES


def changes(d, wide, dest):
    check(NAMES[2] == "B0210", "quartet index")
    g = d["bray"][list(QUARTET)]
    cm = d["cm"]
    ref = None
    for panel, seed, h in panels(d, wide, dest):
        if ref is None:
            ref = h[0].copy()
        check(np.array_equal((h<3).all(0) & d["bfocus"], (g<3).all(0) & d["bfocus"]), "joint sites")
        ref_diff = (h != ref).any(0)
        pat_diff = (h != d["pat"]).any(0) & (d["pat"]<3)
        mat_diff = (h != d["mat"]).any(0) & (d["mat"]<3)
        joint = (h<3).all(0) & d["bfocus"]
        discord = (h != h[0]).any(0)
        others = (h[[1,3]] == h[0]).all(0)
        informative = (g[2] == 1) & others
        selected_diff = h[2] != h[0]
        for kind, use in (("all",joint), ("tv",joint & d["btv"]), ("extra",joint & d["extra"]),
                          ("extra_tv",joint & d["extra"] & d["btv"]), ("paternal",joint & (d["pat"]<3)),
                          ("paternal_tv",joint & (d["pat"]<3) & d["btv"])):
            pos = np.flatnonzero(use & informative)
            k = np.flatnonzero(np.diff(selected_diff[pos]))
            bounds = ",".join(f"{cm[pos[i]]:.6f}-{cm[pos[i+1]]:.6f}" for i in k)
            l, r = use & (cm<37), use & (cm>=37)
            yield dict(panel=panel,seed=seed,markers=kind,left=int(l.sum()),right=int(r.sum()),
                       diff_left=int(discord[l].sum()),diff_right=int(discord[r].sum()),
                       other_three=int((use & ~others).sum()), informative=len(pos),
                       alternative_left=int((l & informative & selected_diff).sum()),
                       alternative_right=int((r & informative & selected_diff).sum()),
                       changes=len(k),brackets_cm=bounds or "-",
                       versus_ref_left=int(ref_diff[l].sum()),versus_ref_right=int(ref_diff[r].sum()),
                       versus_pat_left=int(pat_diff[l].sum()),versus_pat_right=int(pat_diff[r].sum()),
                       versus_mat_left=int(mat_diff[l].sum()),versus_mat_right=int(mat_diff[r].sum()))


def summarize(file):
    groups = defaultdict(list)
    keys = ("panel","seed","test","tips")
    for row in read(file):
        groups[tuple(row[k] for k in keys)].append(row)
    for key, group in groups.items():
        row = dict(zip(keys,key))
        valid = group[0]["tree"]!="core_conflict"
        row["min_slack"] = min(float(r["slack"]) for r in group) if valid else "NA"
        for x in (0,25,50):
            trees = [r for r in group if valid and float(r["slack"])<=x/100]
            row[f"trees_{x}"] = len(trees) if valid else "NA"
            row[f"splits_{x}"] = len({r["split"] for r in trees}) if valid else "NA"
        yield row


if __name__ == "__main__":
    verify()
    src, wide, ends, dest = (WORK/s for s in sys.argv[1:])
    dest.mkdir()
    with np.load(src/"aligned6.npz") as z:
        save(dest/"localization.tsv",changes(dict(z), wide, dest))
    for name in ("choices.tsv","donors.npy"):
        check(sha(ends/name)==sha(dest/name), "identical inputs and choices")
    save(dest/"topology.tsv",summarize(ends/"trees.tsv"))
