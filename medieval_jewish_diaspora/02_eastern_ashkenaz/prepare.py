"""Select public AADR v66.p1 autosomal calls and verify each source before testing."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from tables import A, AADR, D, EU, FILES, HERE, ME, OUT, PAIRS, PL, Q, SIZES, read, record, write

WORK = HERE / "work"
POLISH_TABLE = "f281d680c8ac54afe7cacaba3a1969150e474ba226b65a129949ce2d41a11e9d"
PANEL = D / "work/aadr_europe_selected_tgeno.npz"
PANEL_HASH = "bca1dc32a5244d487330ef8a26e6873d9995d777b56745ae5b4c86221766c5a0"


def markers(path):
    # Unique non-palindromic biallelic autosomal positions, as in the archived extraction.
    def sites():
        with path.open() as f:
            for i, line in enumerate(f):
                _, ch, m, bp, ref, alt = line.split()
                if ch.isdigit() and 1 <= int(ch) <= 22 and ref+alt in ("AC","CA","AG","GA","TC","CT","TG","GT"):
                    yield i, int(ch), float(m), int(bp), ref+alt in ("AC","CA","TG","GT")
        assert i + 1 == 1243531

    a = np.fromiter(sites(), dtype=[("i","<i4"),("chr","i1"),("m","<f8"),("bp","<i4"),("tv","?")])
    coord = a["chr"].astype(np.int64) * 10**9 + a["bp"]
    _, ix, n = np.unique(coord, return_index=True, return_counts=True)
    a = a[np.sort(ix[n == 1])]
    assert len(a) == 1145078 and a["tv"].sum() == 209767
    # AADR map units are Morgans. Round to map precision before taking block boundaries.
    block = a["chr"].astype(int) * 1000 + np.floor(np.round(20*a["m"], 8)).astype(int)
    return a, block


def roster(args):
    sys.path.insert(0, str(A))
    from analyze_archival_cross_check import read_xlsx_sheets
    sheet = read_xlsx_sheets(args.poland)["Table S1"]
    poland = {x[0]: x for x in sheet[2:] if x}
    assert poland["PCA0426"][14] == "1028-1184 AD (95.4%)"
    graves = {x["sample_id"]: x for x in read(A / "outputs/erfurt_bioarchaeology_isotopes.tsv")}
    group = {x["genetic_id"]: x["study2_group"] for x in read(D / "outputs/aadr_europe_source_roster.tsv")
             if x["study2_group"] in SIZES}
    assert Counter(group.values()) == SIZES
    old = read(Q / "aadr_source_roster.tsv")
    assert {x["genetic_id"] for x in old if x["study4_group"] == "Poland_EarlySlav"} == {
        k for k,v in group.items() if v == PL}
    group.update({i+".SG": "paired_SG" for i in PAIRS})
    ids = sorted(group)
    ind = {r[0]: (i, r[1], r[2]) for i, r in enumerate(line.split() for line in args.ind.open())}
    info = {}
    with args.anno.open() as f:
        for line in f:
            r = line.rstrip("\n").split("\t")
            if r[0] in group:
                info[r[0]] = [v.strip('"') for v in r]
    assert len({r[2] for r in info.values()}) == 112
    rows = []
    for k in ids:
        j, sex, orig = ind[k]
        a, g = info[k], group[k]
        assert sex == a[30] and a[47] == ("Pass" if g in (EU,ME,PL,"paired_SG") else "PROVISIONAL_PASS")
        date = a[12].split(" (")[0]
        mcontam = restricted = genetic_sex = "NA"
        if g in (EU, ME, "paired_SG"):
            assert graves[a[2]]["subgroup"] == ("Erfurt-ME" if g == ME else "Erfurt-EU")
            assert "CE" in date and 600 <= int(a[10]) <= 670 and a[2] != "I14852"
            if g == "paired_SG":
                assert info[a[2]+".AG"][2] == a[2] and a[21] == "Shotgun"
            else:
                assert a[21] in ("1240k","1240k,Twist1.4M")
        elif g == PL:
            row = poland[a[2]]
            assert row[13] == "1000AD-1200AD" and row[15] == "Middle Ages" and a[21] == "Shotgun"
            date = row[14] or row[13]
            mcontam = float(row[9]) if row[9] != "-" else "NA"
            genetic_sex = row[6] or "NA"
            restricted = genetic_sex in ("male","female") and mcontam != "NA" and mcontam <= .05
        else:
            assert orig == g and a[21] == "Shotgun.diploid" and date == "present"
        rows.append(dict(genetic_id=k, group=g, row_index=j, person=a[2], sex=sex, dated=date,
                         aadr_date=a[12].split(" (")[0], assay=a[21], assessment=a[47], warnings=a[48],
                         damage=a[40], mt_match=a[39], angsd_x=a[42], hapcon_x=a[43],
                         source_sex=genetic_sex, source_mt_contamination=mcontam,
                         restricted_poland=restricted, source=a[6]))
    return rows


def unpack(b, ix):
    return ((b[ix // 4] >> (6 - (ix % 4)*2)) & 3).astype(np.uint8)


def from_cache(rows, a, public):
    # Read only the public ancient rows and public marker coordinates of the comparison cache.
    with np.load(public, allow_pickle=True) as f:
        ids = f["anc_ids"].tolist()
        assert np.array_equal(a["chr"], f["chrom"]) and np.array_equal(a["bp"], f["bp37"])
        assert np.array_equal(a["tv"], f["is_tv"])
        anc = f["anc_geno"]
        paired = {x["genetic_id"]: anc[ids.index(x["genetic_id"])].copy() for x in rows
                  if x["group"] in (EU, ME, "paired_SG")}
        del anc
    assert sha256(PANEL.read_bytes()).hexdigest() == PANEL_HASH
    with np.load(PANEL, allow_pickle=True) as f:
        packed = f["packed_mat"]
        gids = f["genetic_id"].tolist()
        assert int(f["n_snp_2m"]) == 1243531
        assert gids == [r["genetic_id"] for r in read(D / "outputs/aadr_europe_source_roster.tsv")]
    data = []
    for r in rows:
        k = r["genetic_id"]
        if r["group"] == "paired_SG":
            data.append(paired[k])
        else:
            g = unpack(packed[gids.index(k)], a["i"])
            if k in paired:
                assert np.array_equal(g, paired[k]), k
            data.append(g)
    return np.stack(data)


def from_tgeno(rows, a, path):
    # Alternative for a public release in uncompressed individual-major TGENO format.
    with path.open("rb") as f:
        header = f.read(48).split(b"\0")[0].split()
        assert header[0] == b"TGENO" and int(header[2]) == 1243531
        size = (int(header[2]) + 3) // 4
        data = []
        for r in rows:
            f.seek(48 + size * r["row_index"])
            data.append(unpack(np.frombuffer(f.read(size), dtype=np.uint8), a["i"]))
        return np.stack(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("snp","ind","anno"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--poland", type=Path, default=WORK / "poland.xlsx")
    data = p.add_mutually_exclusive_group(required=True)
    data.add_argument("--tgeno", type=Path)
    data.add_argument("--public-ancient", type=Path)
    args = p.parse_args()
    OUT.mkdir(exist_ok=True)
    WORK.mkdir(exist_ok=True)
    inputs = [record(k.relative_to(HERE.parents[1]), v, k.read_bytes()) for k,v in FILES.items()]
    required = {r["input_id"]: r["sha256"] for r in read(D / "outputs/inputs.tsv")}
    for key, path in (("2M_snp_manifest",args.snp), ("2M_ind",args.ind), ("1240K_anno",args.anno)):
        entry = record(key, AADR, path.read_bytes())
        assert entry["sha256"] == required["AADR_v66p1_"+key], key
        inputs.append(entry)
    inputs.append(record("13059_2023_3013_MOESM2_ESM.xlsx", "10.1186/s13059-023-03013-9 S1", args.poland.read_bytes()))
    assert inputs[-1]["sha256"] == POLISH_TABLE
    rows = roster(args)
    sites, blocks = markers(args.snp)
    g = from_tgeno(rows, sites, args.tgeno) if args.tgeno else from_cache(rows, sites, args.public_ancient)
    assert g.shape == (115,1145078) and g.dtype == np.uint8 and g.max() == 3
    for r, row in zip(rows, g):
        r["sites"] = int((row < 3).sum())
        assert r["sites"] > 0
    inputs.append(record("115 public rows in roster order, uint8/3 missing", AADR, g.tobytes()))
    inputs.append(record("autosomal index, chr, Morgans, bp, transversion", AADR, sites.tobytes()))
    if inputs[-2]["sha256"] != "929328a973480af588bcf748c4bd4a0f5306331c99ccd8cf647740da0ecde175":
        raise ValueError("Public genotype rows differ from the study extract")
    if inputs[-1]["sha256"] != "869cd22a953be9a1576cedf5c48152b9316a32eb10d55fc539bcde0cdb428dba":
        raise ValueError("Autosomal grid mismatch")
    write("inputs", inputs)
    write("roster", rows)
    np.savez(WORK / "public.npz", g=g, block=blocks, tv=sites["tv"])
    print("Verified 115 public records, 1,145,078 markers and 209,767 transversions.")
    print("Restricted Polish panel:", sum(r["restricted_poland"] is True for r in rows))


if __name__ == "__main__":
    main()
