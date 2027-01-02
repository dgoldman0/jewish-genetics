"""Single-allele sensitivity on both trios, with actual observed reference counts."""

import numpy as np
from genetic_kinship import copies

from common import AK, OUT, SW, WORK, read, versions, windows, write


def main():
    versions()
    b = SW / "bundle_full_mj"
    rows = read(b / "panel.tsv")
    people = [x["person"] for x in read(OUT / "people.tsv")]
    names = [x["genetic_id"] for x in rows]
    bases = np.array([i for i, r in enumerate(rows) if r["basis"] == "1" and r["master_id"] != AK])
    assert all(rows[i]["identity_held"] == "0" for i in bases)
    with np.load(b / "panel.npz") as z:
        assert list(z["genetic_id"]) == names
        packed = z["packed_mat"]
    marker = np.loadtxt(b / "markers.snp", dtype="U16", usecols=(1, 3, 4, 5))
    index = {(int(c), int(bp)): j for j, (c, bp, _, _) in enumerate(marker) if c in ("10", "22")}
    checks = []
    for key, who, (ch, lo, hi) in windows():
        if len(who) != 3:
            continue
        d = dict(np.load(WORK / (key + ".npz")))
        cols = [people.index(i) for i in who]
        ids = [names.index(r["observed"]) for r in read(OUT / "people.tsv")]
        sub = (d["raw"][:, cols] < 3).all(1)
        bp, cm = d["bp"][sub], d["cm"][sub]
        ix = np.array([index[ch, p] for p in bp])
        flip = marker[ix, 2] == d["ref"][sub]

        def decode(rows):
            g = (packed[np.ix_(rows, ix // 4)] >> (6 - 2 * (ix % 4)).astype(np.uint8)) & 3
            return np.where((g < 3) & flip, 2 - g, g).T

        raw = decode(ids)
        assert np.array_equal(raw, d["raw"][sub])
        for ref, source in [
            ("capture", decode(bases)),
            ("medieval", np.delete(raw, sorted(set([0] + cols)), axis=1)),
        ]:
            obs = dict(
                chrom=np.full(len(ix), ch),
                cm=cm,
                bp=bp,
                tv=d["tv"][sub],
                calls=(raw[:, cols] // 2).astype(np.int8),
                ones=(source == 2).sum(1),
                zeros=(source == 0).sum(1),
            )
            res = copies.compare(
                obs, [(ch, float(d["cm"][0]), float(d["cm"][-1]) + 0.000001)], bounds=(lo, hi)
            )
            for r in res["checks"][0]:
                if r["comparison"] == "triple":
                    checks.append(dict(locus=key, reference=ref, **r))
    write(OUT / "observed_copies.tsv", checks)


if __name__ == "__main__":
    main()
