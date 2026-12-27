"""Supplementary fixed-site checks. Preserve the original array results."""
from collections import defaultdict
import sys

import h5py
import numpy as np
from register import SOURCE, OUT, PREP, GND, WORK, read, save, record, table
from prepare import MODERN, HIST, old, h5_map, FLIP
from cores import slab, dosage, project, review, screen, build_consensus_template

sys.path.insert(0, str(SOURCE/"03_blind"))
from arrays import match, calls

BRAY = old.HOME/"jewish-genetics/medieval_tsarfat/02_diaspora_ibd_and_european_source/work/gse23636"
SIDON = old.PUB/"derived_calls/sidon_erp114192/ancibd_h5/ch2.h5"


def arrays(d, modern):
    names = [s.split()[1] for s in (BRAY/"gse23636.fam").read_text().splitlines()]
    rows = np.array([names.index(r["ind_id"]) for r in table("retained")
                     if r["cohort"] == "GSE23636_unrel" and r["is_ancestry_outlier"] == "False"])
    keys = d["chrom"].astype("i8")*10**9+d["bp"]
    bases = [chr(x)+chr(y) for x, y in zip(d["a1"], d["a2"])]
    loc, pos, flip = match(BRAY/"gse23636.bim", keys, bases, old.AADR_SNP)
    g = calls(BRAY/"gse23636.bed", len(names), pos, flip, rows)
    keep = np.searchsorted(loc, modern["BB_loc"])
    assert np.array_equal(loc[keep], modern["BB_loc"]) and np.array_equal(g[:, keep], modern["BB"])
    union = np.union1d(modern["AA_loc"], loc)
    assert np.array_equal(union, np.load(PREP/"both_arrays.npy"))
    save(OUT/"bray_alignment.tsv", [dict(full=len(loc), retained=len(keep), identical=g[:, keep].size,
                                        people=len(g), unfiltered_union=len(union))])
    return loc, g


def single_arms(d, modern, raw, full):
    arms, extended, reviews, repeat = [], [], [], []
    leads = defaultdict(list)
    for c in read(OUT/"candidates.tsv"):
        if c["strict"] == "1" and c["grid"] in ("AA", "BB"):
            leads[c["test"]].append(c["person"])
    intervals = read(OUT/"intervals.tsv")
    for r in intervals:
        t = r["test"]
        if r["set"] == "nested" or (r["set"] == "control" and r["nominee"].startswith("B")):
            if r["nominee"] not in leads[t]:
                leads[t].append(r["nominee"])
        if t == "T15":
            leads[t] += leads["T16"]  # the other side of Tell el-Hesi
        if not leads[t] and r["set"] != "core":
            continue
        a, cm, counts, calls = slab(d, r)
        tv = d["is_tv"][a]
        gt = np.stack([dosage(calls[r[k]]) for k in ("first", "second")])
        f, joint, bad = build_consensus_template(gt)
        half = ((d["bp"][a]-int(r["start_bp"]))//250000) % 2 == 0
        halves = (half, ~half)
        valid = all((((f == 0) | (f == 2)) & h).sum() >= 32 and (bad & h).sum() <= .025*(joint & h).sum()
                    for h in halves)
        q = np.divide(counts[:, 0], counts.sum(1), out=np.full(len(a), np.nan), where=counts.sum(1) > 0)
        full_g, mask = project(*full, a)
        all_bb = screen(full_g, mask, f, q, tv, halves, valid)
        if r["set"] == "core":
            dense, dense_mask = project(modern["DG_loc"], modern["DG"], a)
            _, bb = project(modern["BB_loc"], modern["BB"], a)
            orig = screen(dense, bb & dense_mask, f, q, tv, halves, valid)
            thin = screen(dense, mask & dense_mask, f, q, tv, halves, valid)
            more = screen(dense, dense_mask, f, q, tv, halves, valid)
            worse = (more["conflicts"] > 1) | (more["tv_conflicts"] > 0)
            repeat.append(dict(test=t, locus=r["locus"], eligible=all_bb["eligible"].sum(),
                               split=all_bb["split"].sum(), strict=all_bb["strict"].sum(),
                               sparse_tested=orig["eligible"].sum(), sparse_strict=orig["strict"].sum(),
                               sparse_contradicted=(worse & (orig["strict"] == 1)).sum(),
                               full_tested=thin["eligible"].sum(), full_strict=thin["strict"].sum(),
                               full_contradicted=(worse & (thin["strict"] == 1)).sum()))
            for j in np.flatnonzero(all_bb["strict"]):
                who = f"B{j:04}"
                if who not in leads[t]:
                    leads[t].append(who)
                reviews.extend(review(r, who, full_g[j], cm, counts, calls, raw, d, a))
        for who in leads[t]:
            j = int(who[1:])
            grid = "AA" if who.startswith("A") else "BB"
            x, _ = project(modern[grid+"_loc"], modern[grid][j:j+1], a)
            views = [(grid, x[0])]
            if grid == "BB":
                extended.append(dict(test=t, person=who, **{k: v[j] for k, v in all_bb.items()}))
                views.append(("BB_full", full_g[j]))
            for view, x in views:
                for k, g in zip(("first", "second"), gt):
                    valid = (g < 3) & (x < 3)
                    oh = valid & (g != 1) & (x != 1) & (g != x)
                    arms.append(dict(test=t, grid=view, person=who, historical=r[k],
                                     n=valid.sum(), opposing=oh.sum(), tv=(valid & tv).sum(),
                                     opposing_tv=(oh & tv).sum()))
    save(OUT/"individual_arms.tsv", arms)
    save(OUT/"bray_full.tsv", repeat)
    save(OUT/"bray_leads.tsv", extended)
    save(OUT/"bray_phase.tsv", reviews, list(read(OUT/"phase.tsv")[0]))


def imputed(d, ch, lo, hi, who):
    directory = old.H5_35_DIR if who in d["ids"][:27] else old.S52_H5_DIR
    path = SIDON if who == "SI-45.SG" else directory/f"ch{ch}.h5"
    with h5py.File(path) as h:
        ids = h["samples"][:].astype(str).tolist()
        a, b, flip = h5_map(h, d, ch)
        use = (d["bp"][a] >= lo) & (d["bp"][a] <= hi)
        a, b, flip = a[use], b[use], flip[use]
        sl, j = slice(b[0], b[-1]+1), ids.index(who)
        gt = h["calldata/GT"][sl, j][b-b[0]].astype("i1")
        gp = h["calldata/GP"][sl, j][b-b[0]]
        ok = (gp.max(1) >= .99) & (gt.min(1) >= 0) & (gt.max(1) <= 1)
        g = dosage(gt)
        g[flip] = FLIP[g[flip]]
        g[~ok] = 3
        return a, g


def quartet(d, modern, raw, full):
    lookup = {r["graph_id"]: r["sample"] for r in read(OUT/"samples.tsv")}
    windows = {r["window"]: r for r in read(PREP/"windows.tsv")}
    counts, align, prev = [], [], []
    for r in read(OUT/"comparisons.tsv"):
        ch, lo, hi = (int(r[k]) for k in ("chrom", "start_bp", "end_bp"))
        people = [lookup[r[k]] for k in ("first", "second")]
        (ix, u), (iy, v) = [imputed(d, ch, lo, hi, name) for name in people]
        a, i, j = np.intersect1d(ix, iy, return_indices=True)
        x, y = u[i], v[j]
        for who, g in zip(people, (x, y)):
            obs = raw[who][a]
            hom = ((g == 0) | (g == 2)) & (obs < 3)
            tv = d["is_tv"][a]
            align.append(dict(seed=r["seed"], person=who, homo=hom.sum(), diff=((g != obs) & hom).sum(),
                              tv=(hom & tv).sum(), tv_diff=((g != obs) & hom & tv).sum()))
        mid = int(windows[r["window"]]["mid"])
        grid = r["grid"]
        rows = np.array([int(r[k][1:]) for k in ("profile", "partner")])
        # Include the observed modern calls on all available aligned sites.
        positions, g = full if grid == "BB" else (modern[grid+"_loc"], modern[grid])
        gen, _ = project(positions, g[rows], a)
        _, hist, opposite = build_consensus_template(np.stack([x, y]))
        _, all4, bad = build_consensus_template(np.vstack([x, y, gen]))
        _, mod, mo = build_consensus_template(gen)
        tv = d["is_tv"][a]
        for label, mask in (("left", a < mid), ("right", a >= mid), ("all", np.ones(len(a), bool))):
            def n(m):
                return int((m & mask).sum())
            counts.append(dict(seed=r["seed"], half=label, historical=n(hist), hist_bad=n(opposite),
                               hist_tv=n(hist & tv), hist_tv_bad=n(opposite & tv),
                               modern=n(mod), mod_bad=n(mo), joint=n(all4), bad=n(bad),
                               joint_tv=n(all4 & tv), bad_tv=n(bad & tv)))
        matches = []
        for p in table("clean")+table("sidon"):
            names = {p.get("levant_id", p.get("iid1")), p.get("mj_id", p.get("iid2"))}
            if names == set(people) and p["chrom"] == str(ch):
                if int(p["start_bp"]) <= hi and int(p["end_bp"]) >= lo:
                    matches.append(p)
        prev.append(dict(seed=r["seed"], reported_overlaps=len(matches),
                         clean=sum(p.get("euchromatic_clean") == "1" for p in matches),
                         prior_cm=",".join(p["length_cm"] for p in matches) or "-"))
    save(OUT/"consistency.tsv", counts)
    save(OUT/"historical_polarity.tsv", align)
    save(OUT/"previous_segments.tsv", prev)


def main():
    d, modern = (dict(np.load(p)) for p in (HIST, MODERN))
    raw = dict(zip(d["ids"], d["g"]))
    full = arrays(d, modern)
    single_arms(d, modern, raw, full)
    quartet(d, modern, raw, full)
    extras = [record(BRAY/("gse23636."+ext), "gse23636."+ext, "Bray GSE23636") for ext in ("bed", "bim", "fam")]
    extras.append(record(SIDON, "sidon_ch2.h5", "ERP114192 ERR3210452"))
    for ch in sorted({int(r["chrom"]) for r in read(OUT/"comparisons.tsv")}):
        extras.append(record(old.H5_35_DIR/f"ch{ch}.h5", f"medieval_ch{ch}.h5",
                             "PRJEB55223 PRJEB107193 PRJEB53475 PRJEB106907"))
    for p in ("stage2_validate", "prescreen_global"):
        extras.append(record(GND/f"tools/experimental/{p}.py", p+".py", "genetic-network-discovery 34c6adaa"))
    prior = read(OUT/"inputs.tsv")
    current = read(SOURCE/"sources.tsv")
    hashes = {r["sha256"] for r in current}
    for row in prior+extras+read(OUT/"backward_inputs.tsv")+read(OUT/"peer_inputs.tsv"):
        if row["sha256"] not in hashes:
            current.append(row)
            hashes.add(row["sha256"])
    save(OUT/"inputs.tsv", current)


if __name__ == "__main__":
    main()
