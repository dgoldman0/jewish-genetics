"""Check modern compatibility on withheld array sites and thin European genomes."""
from collections import Counter
from itertools import combinations
import subprocess
import h5py
import numpy as np
from diagnostics import BRAY, arrays, calls, slab, dosage, build_consensus_template
from data import orientation
from prepare import HIST, MODERN, old
from register import WORK, OUT, read, save, table


def markers(ch, start, stop):
    bcf = old.KG_REF_DIR/f"ALL.chr{ch}.biallelic_snps.bcf"
    lines = subprocess.check_output([old.BCFTOOLS, "query", "-r", f"{ch}:{start}-{stop}", "-f",
                                     "%POS\t%ID\t%REF\t%ALT\n", bcf], text=True).splitlines()
    fields = [line.split() for line in lines]
    names = Counter(row[1] for row in fields)
    coords = Counter(row[0] for row in fields)
    return {rs: (int(p), alt+ref) for p, rs, ref, alt in fields
            if rs.startswith("rs") and names[rs] == coords[p] == 1}


def withheld(d, r, leads):
    ch, start, stop = (int(r[k]) for k in ("chrom", "start_bp", "end_bp"))
    inside = markers(ch, start, stop)
    known = set(d["bp"][d["chrom"] == ch])
    chosen = {}
    with (BRAY/"gse23636.bim").open() as f:
        for i, line in enumerate(f):
            c, rs, _, _, x, y = line.split()
            if c == str(ch) and rs in inside:
                pos, bases = inside[rs]
                direct = orientation(x+y, bases)
                if pos not in known and direct >= 0:
                    chosen[pos] = (pos, i, direct, bases) if pos not in chosen else None
    b, src, flip, bases = zip(*sorted(v for v in chosen.values() if v))
    tv = np.array([s not in ("CT", "TC", "GA", "AG") for s in bases])
    names = [s.split()[1] for s in (BRAY/"gse23636.fam").read_text().splitlines()]
    ids = np.array([names.index(t["ind_id"]) for t in table("retained")
                    if t["cohort"] == "GSE23636_unrel" and t["is_ancestry_outlier"] == "False"])
    raw = calls(BRAY/"gse23636.bed", len(names), np.array(src), np.array(flip), ids)
    # A discordance requires opposite homozygotes at a jointly called marker.
    a, h = (raw == 0).astype(float), (raw == 2).astype(float)
    called = (raw < 3).astype(float)
    tri = np.triu_indices(len(raw), 1)
    bad = a @ h.T
    errors = (bad+bad.T)[tri]
    tested = (called @ called.T)[tri] >= .9*len(b)
    details = dict(test=r["test"], sites=len(b), pairs=int(tested.sum()), median_oh=np.median(errors[tested]),
                   zero=int((tested & (errors == 0)).sum()), le_one=int((tested & (errors <= 1)).sum()))
    overlaps = []
    for key in ("first", "second"):
        who = r[key]
        path = old.S52_H5_DIR if who == "R3359.SG" else old.H5_35_DIR
        with h5py.File(path/f"ch{ch}.h5") as f:
            j = f["samples"][:].astype(str).tolist().index(who)
            pos = f["variants/POS"][:]
            pair = np.char.add(f["variants/ALT"][:], f["variants/REF"][:]).astype(str)
            idx = {int(p): k for k, p in enumerate(pos)}
            gt = f["calldata/GT"][:, j].astype("i1")
            good = (f["calldata/GP"][:, j].max(1) >= .99) & (gt.min(1) >= 0) & (gt.max(1) <= 1)
            overlaps.append(np.array([int(gt[idx[p]].sum()) if p in idx and pair[idx[p]] == s
                                      and good[idx[p]] else 3 for p, s in zip(b, bases)], "u1"))
    report = []
    for n in range(1, len(leads)+1):
        for members in combinations(leads, n):
            rows = raw[[int(i[1:]) for i in members]]
            _, joint, conflict = build_consensus_template(rows)
            _, usable, errs = build_consensus_template(np.vstack([*overlaps, rows]))
            report.append(dict(test=r["test"], people=",".join(members), called=joint.sum(),
                               conflict=conflict.sum(), tv=(tv & joint).sum(), tv_conflict=(conflict & tv).sum(),
                               with_history=usable.sum(), conflicts_with_history=errs.sum(),
                               history_tv=(tv & usable).sum(), conflicts_with_history_tv=(errs & tv).sum()))
    return details, report


def europe(d, r, loc):
    a, cm, counts, gt = slab(d, r)
    affine, _, _ = build_consensus_template(np.stack([dosage(gt[k]) for k in (r["first"], r["second"])]))
    fixed = np.isin(affine, [0, 2])
    a, f = a[fixed], affine[fixed]
    subset = np.isin(a, loc)
    assert subset.sum() == 153
    samples = WORK/"eur503.txt"
    samples.write_text("\n".join(old.load_kg_panel()[0])+"\n")
    markers_file = WORK/"fixed6.tsv"
    markers_file.write_text("".join(f"6\t{bp}\n" for bp in d["bp"][a]))
    bcf = old.KG_REF_DIR/"ALL.chr6.biallelic_snps.bcf"
    lines = subprocess.check_output([old.BCFTOOLS, "query", "-S", samples, "-R", markers_file,
                                     "-f", "%POS\t%REF\t%ALT[\t%GT]\n", bcf], text=True).splitlines()
    index = {int(bp): j for j, bp in enumerate(d["bp"][a])}
    conflict = np.zeros((503, len(a)), bool)
    seen = set()
    for line in lines:
        p, ref, alt, *calls = line.split()
        j = index[int(p)]
        assert j not in seen and len(calls) == 503
        seen.add(j)
        bases = [chr(d["a1"][a[j]]), chr(d["a2"][a[j]])]
        assert set(bases) == {ref, alt}
        forced = bases[0] if f[j] == 2 else bases[1]
        other = "1" if forced == ref else "0"
        assert all(x in {"0|0", "0|1", "1|0", "1|1"} for x in calls)
        conflict[:, j] = np.array(calls) == other+"|"+other
    assert len(seen) == len(a)
    tv = d["is_tv"][a]
    rows = []
    for name, selection in (("BB_full", subset), ("dense", np.ones(len(a), bool))):
        misses = conflict[:, selection].sum(1)
        tv_misses = conflict[:, selection & tv].sum(1)
        rows.append(dict(grid=name, people=503, sites=selection.sum(), tv=(selection & tv).sum(),
                         zero=(misses == 0).sum(), le_one=(misses <= 1).sum(),
                         low=((misses <= 1) & (tv_misses == 0)).sum(), median=np.median(misses)))
    save(OUT/"european_controls.tsv", rows)


def main():
    d, modern = (dict(np.load(p)) for p in (HIST, MODERN))
    loc, _ = arrays(d, modern)
    tests = {r["test"]: r for r in read(OUT/"intervals.tsv")}
    stats, counts = [], []
    for t, ids in (("T17", sorted({r["person"] for r in read(OUT/"bray_leads.tsv")
                                   if r["test"] == "T17" and int(r["strict"])})),
                   ("T26", ["B0265", "B0411"])):
        info, report = withheld(d, tests[t], ids)
        stats.append(info)
        counts.extend(report)
    save(OUT/"withheld.tsv", counts)
    save(OUT/"withheld_background.tsv", stats)
    europe(d, tests["T17"], loc)


if __name__ == "__main__":
    main()
