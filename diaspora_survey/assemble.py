"""Rebuild the full AADR panel and verify its common positions against the historical panel."""
import argparse
from pathlib import Path
from time import monotonic

import numpy as np
from survey import WORK, OUT, SNP, GENO, HIST, IND, activate, check, write, table, validate, sha


def unpack(x):
    y = np.empty(x.size * 4, np.uint8)
    for offset, bits in enumerate((6, 4, 2, 0)):
        y[offset::4] = (x >> bits) & 3
    return y


def align(path, chrom, bp, tv, cm):
    check(len(bp) == 1145078 and np.all(np.diff(chrom.astype('i8') * 10**9 + bp) > 0), "positions")
    check(np.all((np.diff(chrom) != 0) | (np.diff(cm) >= 0)), "genetic order")
    indices, types = [], []
    with path.open() as f:
        for n, line in enumerate(f, 1):
            _, c, _, pos, a, b = line.split()
            j = len(indices)
            if j == len(bp) or c != str(chrom[j]) or int(pos) != bp[j]:
                continue
            if a+b in ("AC", "CA", "TG", "GT", "AG", "GA", "TC", "CT"):
                indices.append(n-1)
                types.append(a+b in ("AC", "CA", "TG", "GT"))
    check(len(indices) == len(bp) and np.array_equal(types, tv), "common alleles")
    return np.array(indices, np.int32), n


def build(adr, hist):
    start = monotonic()
    activate()
    import prepare
    import scan
    import tabulate
    check(sha(scan.PILOT_FILE) == scan.PILOT_HASH, "segment engine")
    for name in (IND, SNP, GENO):
        validate(adr/name, name)
    validate(hist, HIST)
    ids = [x.split()[0] for x in (adr/IND).read_text().splitlines()]
    people = table("people")
    base = []
    with np.load(hist, allow_pickle=False) as z:
        index, count = align(adr/SNP, z["chrom"], z["bp37"], z["is_tv"], z["cm"])
        old_ids = z["genetic_id"].astype(str)
        matrix = z["packed_mat"]
    for r in people:
        gid, source = r["genetic_id"], int(r["source_row"])
        check(gid == old_ids[int(r["idx"])], gid)
        if source >= 0:
            check(ids[source] == gid, gid)
            base.append(dict(genetic_id=gid, source_row=source))
        else:
            check(r["anchor"] == "Tarrega", gid)
    check(len(base) == 2035 and len(people) == 2042, "panel size")
    print("Verified sources and common grid", len(index), "of", count)
    raw = prepare.stream_aadr(adr/GENO, len(ids), count, base)
    packed = np.empty((len(people), (count+3)//4), np.uint8)
    test = {}
    for i, r in enumerate(people):
        gid = r["genetic_id"]
        old = unpack(matrix[int(r["idx"])])[:len(index)]
        if gid in raw:
            packed[i] = raw[gid]
        else:
            y = np.full(4*packed.shape[1], 3, np.uint8)
            y[index] = old
            packed[i] = (y[::4]<<6) | (y[1::4]<<4) | (y[2::4]<<2) | y[3::4]
        decoded = unpack(packed[i])
        check(np.array_equal(decoded[index], old), gid)
        if gid not in raw:
            check((decoded != 3).sum() == (old != 3).sum(), gid)
        if gid in ("ROQ7", "I14852.AG.TW"):
            test[gid] = old
    a, b = test["ROQ7"], test["I14852.AG.TW"]
    ok = (a < 3) & (b < 3)
    mismatch = "%.5f" % (a[ok] != b[ok]).mean()
    corr = "%.4f" % np.corrcoef(a[ok], b[ok])[0, 1]
    check((ok.sum(), mismatch, corr) == (248045, "0.15489", "0.5083"), "allele polarity")
    write(WORK/"all.tsv", ({k: r[k] for k in ("master_id", "genetic_id", "role", "damage")}
                           for r in people))
    np.savez(WORK/"all.npz", genetic_id=np.array([r["genetic_id"] for r in people]),
             packed_mat=packed, snp_sha256=sha(adr/SNP))
    audit = dict(archive=len(raw), tarrega=len(people)-len(raw), markers=count,
                 common=len(index), matching_cells=len(people)*len(index), anchor_overlap=ok.sum(),
                 mismatch=mismatch, correlation=corr, matrix_sha256=sha(WORK/"all.npz"),
                 roster_sha256=sha(WORK/"all.tsv"), seconds=round(monotonic()-start, 3))
    write(OUT/"alignment.tsv", [audit])
    print(audit)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("archive", type=Path)
    args.add_argument("historical", type=Path)
    opt = args.parse_args()
    build(opt.archive, opt.historical)
