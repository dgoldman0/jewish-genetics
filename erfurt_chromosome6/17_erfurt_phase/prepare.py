"""Align original and additional public positions, reconstruct transmissions and freeze cohorts."""
import csv
from collections import Counter
import os
from pathlib import Path
import sys

import h5py
import numpy as np
import pysam

from stage import (design_sha, HERE, OUT, PLAN, REF, WORK, BOUNDS, BOY, MOM, FIRST, SECOND, HUNGARY, SIX,
                   label, read, require, save, sha)

PUB = Path.home() / "jewish-genetics"
MODERN = PUB / "singleseed.44Bmu9jD/modern_placement/08_single_seed/work/prepared"
TRANSMISSIONS = PUB / "erfurt_transmissions.QGv1dSnC/work/report_one"
INPUTS = "975a150db071bc6669297b9c1d6d83fbd78774829ea2dcd0bca6d9bdab9f6631"
FLIP = np.array([2, 1, 0, 3], "i1")
COMP = str.maketrans("ACGT", "TGCA")
TV = {"AC", "CA", "GT", "TG"}
PAIRS = TV | {"AG", "GA", "CT", "TC"}


def validate():
    require(design_sha() == PLAN and sha(OUT / "inputs.tsv") == INPUTS, "registration")
    require(os.getpriority(os.PRIO_PROCESS, 0) >= 15 and PUB in HERE.parents
            and os.environ["OPENBLAS_NUM_THREADS"] == "1", "workstation")
    files = {}
    for r in read(OUT / "inputs.tsv"):
        k = r["key"]
        if k == "annotation":
            p = PUB.parent / "adna-cross-site-kinship/02_pacific/work" / r["source"]
        elif k == "snp":
            p = PUB / "shared_public" / r["source"]
        elif k in ("all.tsv", "both_arrays.npy", "BB.npz"):
            p = MODERN / k
        elif k.startswith("A_"):
            p = TRANSMISSIONS / k
        elif (REF / k).is_file():
            p = REF / k
        else:
            p = PUB / r["source"]
        require((not r["size_bytes"] or int(r["size_bytes"]) == p.stat().st_size)
                and sha(p) == r["sha256"], k)
        files[k] = p
    return files


def metadata(files, dest):
    data = read(REF / "historical")
    lookup = {r["id"]: r for r in read(REF / "quality")}
    targets = [BOY, MOM, FIRST, SECOND, HUNGARY]
    peers = [r["id"] for r in data if r["country"] == "Hungary" and r["assay"] == "1240k"
             and "Hajdúnánás" not in r["site"] and r["exclude"] == "none"]
    require(len(peers) >= 20 and HUNGARY not in peers, "Hungarian comparison")
    with files["annotation"].open(encoding="utf-8-sig", errors="replace") as f:
        ann = {r[0].strip(): [v.strip() for v in r] for r in csv.reader(f, delimiter="\t")
               if r and r[0].strip() in targets + peers}
    index = {r["id"]: r for r in data}
    records = []
    for name in targets + peers:
        r, q, a = index[name], lookup[name], ann[name]
        require(r["release"].lower() == a[47].lower() == "pass" and r["exclude"] == q["exclude"] == "none"
                and r["build"] == q["build"] == "GRCh37" and r["master"] == a[2]
                and r["date"] == q["full_date"] == a[12]
                and r["assay"] == q["assay"] == a[21] == ("1240k,Twist1.4M" if name == FIRST else "1240k")
                and [a[i] for i in (39, 40, 42, 43, 48)] ==
                    [r[k] for k in ("mt", "damage", "x", "hapcon", "warning")], name)
        records.append(dict(role="target" if name in targets else "peer", **r))
    require(len({r["master"] for r in records}) == len(records), "duplicate people")
    save(dest / "identity.tsv", records)
    ids = [HUNGARY] + peers
    return ids, [int(lookup[k]["idx"]) for k in ids]


def register(files, dest):
    all_rows = read(files["all.tsv"])
    pairs = [r for r in all_rows if r["grid"] == "BB" and r["chrom"] == "6"
             and int(r["start_cm"]) <= 33 and int(r["end_cm"]) >= 41]
    require(len(all_rows) == 41315 and len(pairs) == len({(r["a"], r["b"]) for r in pairs}) == 57,
            "pair count")
    names = {label(i) for i in SIX}
    selected = [r["seed"] for r in pairs if {r["a"], r["b"]} <= names]
    require(selected == ["S14879", "S14880", "S14925"], selected)
    hits = [r for r in read(REF / "entries") if r["seed"] in selected]
    require([(r["seed"], r["person"]) for r in hits] ==
            [("S14879", FIRST), ("S14880", FIRST), ("S14880", BOY), ("S14925", HUNGARY)], "merged history")
    for r in hits:
        original, = [p for p in pairs if p["seed"] == r["seed"]]
        require(all(original[k] == r[k] for k in ("a", "b", "window", "chrom")), "pair identity")
    save(dest / "entries.tsv", hits)
    save(dest / "register.tsv", pairs)


def historical(files, ids, columns):
    with np.load(files["matrix"]) as z:
        ch, bp, cm, tv = (z[k] for k in ("chrom", "bp37", "cm", "is_tv"))
        require(list(z["genetic_id"][columns]) == ids, "Hungary rows")
        packed = z["packed_mat"][columns]
    with np.load(files["BB.npz"]) as z:
        loc, bray = z["loc"], z["g"].astype("i1")
        require(bray.shape == (467, 95988) and np.array_equal(z["cm"], cm[loc])
                and np.array_equal(z["tv"], tv[loc]), "original grid")
    used = np.load(files["both_arrays.npy"])
    require(len(used) == 255937 and np.isin(loc, used).all(), "selection markers")
    return ch, bp, cm, tv, packed, loc, bray, used


def calls(files, c, lo, hi, positions):
    with h5py.File(files[f"h5_{c}"]) as h:
        names = list(h["samples"].asstr()[:])
        j = [names.index(p) for p in (BOY, MOM, FIRST, SECOND)]
        bp = h["variants/POS"][:]
        mask = (bp >= lo) & (bp <= hi)
        bp = bp[mask]
        ref, alt = (h["variants/" + k][:][mask] for k in ("REF", "ALT"))
        gp = h["calldata/GP"][:][mask][:, j]
        gt = h["calldata/GT"][:][mask][:, j]
    require(np.all(np.diff(bp) > 0) and np.isfinite(gp).all() and np.isin(gt, [0, 1]).all(),
            "archived genotypes")
    g = np.where(gp.max(2) >= .99, gp.argmax(2), 3).astype("i1")
    boy, mom = g[:, 0], g[:, 1]
    ok = (boy < 3) & (mom < 3) & ((boy != 1) | (mom != 1)) & (abs(boy - mom) != 2)
    m = np.where(boy == 1, mom // 2, boy // 2)
    f = boy - m
    require(np.isin(f[ok], [0, 1]).all() and np.isin((mom - m)[ok], [0, 1]).all(), "inheritance")
    t = np.load(files[f"A_{c:02d}.npy"])
    t = t[(t["bp37"] >= lo) & (t["bp37"] <= hi)]
    k = np.searchsorted(bp, t["bp37"])
    require(np.array_equal(t["bp37"], bp[k]) and np.array_equal(t["ref"], ref[k])
            and np.array_equal(t["alt"], alt[k]) and np.array_equal(t["child_dose"], boy[k])
            and np.array_equal(t["sampled_dose"], mom[k]) and np.array_equal(t["state"] >= 2, ok[k])
            and np.array_equal(t["father"][ok[k]], f[k][ok[k]])
            and np.array_equal(t["mother"][ok[k]], m[k][ok[k]]), "Study 15 inheritance")
    prev = np.isin(bp, t["bp37"])
    require(np.isin(bp[prev], positions).all(), "historical positions")
    alleles = np.char.add(alt, ref).astype("U2")
    return dict(hbp=bp, ab=alleles, ok=ok, f=f, m=m, prev=prev, g=g, gt=gt.astype("i1"),
                tv=np.array([a in TV or a in ("AT", "TA", "CG", "GC") for a in alleles]))


def index_raw(files):
    fam = [r.split()[1] for r in files["gse23636.fam"].read_text().splitlines()]
    people = [r["ind_id"] for r in read(REF / "roster") if r["cohort"] == "GSE23636_unrel"
              and r["is_ancestry_outlier"] == "False"]
    rows = np.array([fam.index(x) for x in people])
    require(len(rows) == len(set(rows)) == 467 and len(set(fam)) == len(fam), "roster")
    bim = {}
    with files["gse23636.bim"].open() as f:
        for i, line in enumerate(f):
            chrom, rs, _, _, a, b = line.split()
            if chrom in ("3", "6"):
                key = (int(chrom), rs)
                bim[key] = None if key in bim else (i, a + b)
    mapped, bases = {}, {}
    with files["snp"].open() as f:
        for line in f:
            rs, chrom, _, bp, a, b = line.split()
            if chrom not in ("3", "6"):
                continue
            c, p = int(chrom), int(bp)
            if (c, rs) in bim:
                mapped[c, rs] = None if (c, rs) in mapped else (p, a + b)
            bases[c, p] = a + b
    bed = np.memmap(files["gse23636.bed"], "u1", "r")
    require(list(bed[:3]) == [108, 27, 1], "PLINK layout")
    return rows, bim, mapped, bases, bed[3:].reshape(-1, (len(fam) + 3) // 4)


def orient(pair, dest):
    if pair not in PAIRS or dest not in PAIRS:
        return None
    for flip, s in enumerate((pair, pair[::-1])):
        if s in (dest, dest.translate(COMP)):
            return flip
    return None


def align(c, d, files, raw, source):
    ch, pos, cm, tv, packed, loc, bray, used = source
    rows, bim, mapped, bases, bed = raw
    lo, hi, mid = BOUNDS[c]
    lower, upper = lo - 3000000, min(hi + 3000000, 24999999 if c == 6 else 10**9)
    keys = (ch == c)
    require(np.all(np.diff(pos[keys]) > 0), "map order")
    hbp = d["hbp"]
    d["hcm"] = np.interp(hbp, pos[keys], cm[keys])
    d["used"] = np.isin(hbp, pos[used[ch[used] == c]])
    d["focus"] = (hbp >= lo) & (hbp <= hi)
    d["hleft"] = d["hcm"] < mid
    i = np.flatnonzero(keys & (pos >= lo) & (pos <= hbp[-1]))
    _, a, b = np.intersect1d(hbp, pos[i], return_indices=True)
    b = i[b]
    # A shared position may describe different variants. Only compare exact allele pairs.
    first = np.array([bases[c, int(p)] for p in pos[b]])
    flip = np.array([ab == xy[::-1] for ab, xy in zip(first, d["ab"][a])])
    valid = flip | (first == d["ab"][a])
    require(np.array_equal(d["tv"][a[valid]], tv[b[valid]]), "mutation classes")
    require(np.isin(np.where(d["prev"])[0], a[valid]).all(), "historical orientation")
    d["ok"][a[~valid]] = False
    d["raw"] = np.full((len(packed), len(hbp)), 3, "i1")
    if c == 6:
        raw_calls = (packed[:, b // 4] >> (6 - 2 * (b % 4)).astype("u1")) & 3
        require(not np.any(raw_calls == 1), "single-allele calls")
        raw_calls[:, flip] = FLIP[raw_calls[:, flip]]
        d["raw"][:, a[valid]] = raw_calls[:, valid]
    old = np.flatnonzero((ch[loc] == c) & (pos[loc] >= lower) & (pos[loc] <= upper))
    old_bp = pos[loc[old]]
    hbase = dict(zip(hbp, d["ab"]))
    kg = {}
    with pysam.VariantFile(str(files[f"ALL.chr{c}.biallelic_snps.bcf"])) as f:
        for rec in f.fetch(str(c), lower - 1, upper):
            k = (c, rec.id)
            if k in bim and len(rec.alleles) == 2 and len(rec.ref) == len(rec.alts[0]) == 1:
                kg[k] = None if k in kg else (rec.pos, rec.alts[0] + rec.ref)
    chosen = {}
    skipped = Counter()
    for r, entry in bim.items():
        if r[0] != c or not entry:
            continue
        j, orig = entry
        if r in mapped and not mapped[r] or r in kg and not kg[r]:
            continue
        aa, kb = mapped.get(r), kg.get(r)
        if not aa and not kb:
            continue
        if aa and kb and (aa[0] != kb[0] or orient(aa[1], kb[1]) is None):
            skipped["discordant"] += 1
            continue
        p, order = aa or kb
        if not lower <= p <= upper:
            continue
        use = hbase.get(p, order)
        flip = orient(orig, use)
        if flip is None or orient(order, use) is None:
            continue
        chosen[p] = None if p in chosen else (j, flip, use)
    bp = np.array(sorted(p for p, v in chosen.items() if v))
    j, flip, ab = zip(*(chosen[p] for p in bp))
    ab = np.array(ab)
    codes = (bed[np.array(j)][:, rows // 4] >> ((rows % 4) * 2).astype("u1")) & 3
    g = np.array([2, 3, 1, 0], "i1")[codes.T]
    rev = np.array(flip, bool)
    g[:, rev] = FLIP[g[:, rev]]
    _, new, original = np.intersect1d(bp, old_bp, return_indices=True)
    require(len(new) == len(old), ("Bray marker identity", c, len(new), len(old)))
    flips = np.array([orient(bases[c, p], v) for p, v in zip(bp[new], ab[new])])
    require(np.isin(flips, [0, 1]).all(), "Bray allele identity")
    expected = bray[:, old[original]].copy()
    expected[:, flips == 1] = FLIP[expected[:, flips == 1]]
    require(np.array_equal(g[:, new], expected), "all original genotypes")
    freq = np.where(g == 3, 0, g).sum(0) / np.maximum(1, 2 * (g < 3).sum(0))
    keep = np.isin(bp, old_bp) | (((g < 3).mean(0) >= .98) & (freq >= .05) & (freq <= .95))
    bp, ab, g = bp[keep], ab[keep], g[:, keep]
    r = np.interp(bp, pos[keys], cm[keys])
    require(np.all(np.diff(r) >= 0), "phase map")
    off = ~np.isin(bp, pos[used[ch[used] == c]])
    d.update(bp=bp, alleles=ab, bray=g, cm=r, left=r < mid, original=np.isin(bp, old_bp),
             extra=off, bfocus=(bp >= lo) & (bp <= hi), btv=np.isin(ab, list(TV)))
    _, ia, ib = np.intersect1d(hbp, bp, return_indices=True)
    require(np.array_equal(ab[ib], d["ab"][ia]), "imputation strand")
    use = d["ok"][ia] & d["focus"][ia]
    d.update(a=ia[use], b=ib[use])
    return dict(chrom=c, original_array=len(old), phased_input=len(bp), aligned=len(new),
                n_people=len(g), mismatches=0, incompatible_map=int((~valid).sum()), discarded_crosswalk=skipped["discordant"],
                original_span=int((d["bfocus"] & d["original"]).sum()),
                extra_span=int((d["bfocus"] & d["extra"]).sum()))


def verify_original(c, d, dest):
    a, b = d["a"], d["b"]
    old = d["prev"][a] & d["original"][b]
    i, j = a[old], b[old]
    f, m = d["f"][i], d["m"][i]
    g = d["bray"][:, j]
    require(len(i) == {6: 101, 3: 209}[c], ("old counts", c, len(i)))
    name = "bray" if c == 6 else "modern_qc"
    audit = []
    for r in read(REF / name):
        if c == 3 and r["id"] != "B0272":
            continue
        y = g[int(r["id"][1:])]
        mask = (y < 3) & (d["tv"][i] if r["markers"] == "tv" else True)
        x, z = (y == 2 * (1 - f)), (y == 2 * (1 - m))
        cells = dict(n=mask, distinct=mask & (f != m), allow_f_only=mask & z & ~x,
                     allow_m_only=mask & x & ~z, either=mask & ~x & ~z, neither=mask & x & z,
                     against_f=mask & x, against_m=mask & z)
        require(all(v.sum() == int(r[k]) for k, v in cells.items()), ("Bray replication", r["id"]))
        audit.append(r["id"])
    require(len(audit) == (934 if c == 6 else 2), "replications")
    if c == 6:
        names = np.flatnonzero(~((g < 3) & (g == 2 * (1 - f))).any(1))
        require(set(names) == set(SIX), "compatible participants")
        for r in read(REF / "strings"):
            if r["source"] != "common" or r["id"] not in (FIRST, SECOND):
                continue
            col = 2 if r["id"] == FIRST else 3
            v = d["f"] if r["side"] == "father" else d["m"]
            mask = d["focus"] & d["prev"] & d["ok"] & (d["g"][:, col] < 3)
            if r["markers"] == "tv":
                mask &= d["tv"]
            h = d["gt"][mask, col]
            require(np.array_equal(h.sum(1), d["g"][mask, col]), "historical phase")
            require(len(h) == int(r["n"]) and list((h != v[mask, None]).sum(0)) ==
                    [int(r["first"]), int(r["second"])], "phase replication")
    save(dest / f"replication{c}.tsv", [dict(chrom=c, bray_checks=len(audit), original=len(i),
                                           transversions=int(d["tv"][i].sum()), phase_checks=8 if c == 6 else 0)])


def prepare(dest):
    files = validate()
    ids, columns = metadata(files, dest)
    register(files, dest)
    source = historical(files, ids, columns)
    raw = index_raw(files)
    rows = []
    for c, (lo, hi, mid) in BOUNDS.items():
        d = calls(files, c, lo, 23934445 if c == 6 else hi, source[1][source[0] == c])
        rows.append(align(c, d, files, raw, source))
        verify_original(c, d, dest)
        np.savez(dest / f"aligned{c}.npz", **d)
        print("Aligned", rows[-1], flush=True)
    save(dest / "alignment.tsv", rows)


if __name__ == "__main__":
    target = WORK / sys.argv[1]
    target.mkdir()
    prepare(target)
