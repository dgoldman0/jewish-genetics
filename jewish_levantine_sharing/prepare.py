"""Prepare public GRCh37 A1 dosages. No imputation or phasing."""
import sys
import h5py
import numpy as np
from register import GND, PREP, WORK, SOURCE, OUT, table, read, save, record

sys.path[:0] = [str(GND), str(GND / "tools/experimental"), str(SOURCE)]
import stage1a_trios_and_sidon_2m as old

BASE = "khazar3_1-22_maf0.01mind0.035geno0.005."
FLIP = np.array([2, 1, 0, 3], "u1")
COMP = str.maketrans("ACGT", "TGCA")
MODERN = WORK / "modern.npz"
HIST = WORK / "historical.npz"
GRIDS = ("AA", "BB", "DG")
PREFIX = dict(AA="A", BB="B", DG="D")


def behar_panel():
    people, labels, early = table("people"), table("labels"), table("panel")
    remaining = sorted(set(range(1774)) - {int(r["row"]) for r in people})
    assert len(remaining) == len(labels) == 1449
    original, extra = [], []
    for r in people:
        group = "Jewish" if r["category"].startswith("Jewish_") else (
            "Levant" if r["panel"] == "Levant" else "Control")
        (extra if group == "Control" else original).append(
            (int(r["row"]), group, r["panel"], r["fine"]))
    for r, ix in zip(labels, remaining):
        pop = r["population"]
        if pop in ("Bedouin", "Palestinian"):
            original.append((ix, "Levant", pop, pop))
        elif r["broad"] in ("Other_Jewish_Diaspora", "Samaritan", "Levant_NonJewish"):
            extra.append((ix, {"Other_Jewish_Diaspora": "Jewish", "Samaritan": "Samaritan",
                               "Levant_NonJewish": "Levant"}[r["broad"]], pop, pop))
        elif pop.startswith("Sardinian"):
            extra.append((ix, "Control", "Sardinia", pop))
    assert len(original) == len(early) == 305 and len(extra) == 182
    for i, (_, _, panel, pop) in enumerate(original):
        assert (early[i]["id"], early[i]["panel"], early[i]["population"]) == (f"A{i:04}", panel, pop)
    return original + extra, remaining


def array(d, index, remaining, loc):
    keys = d["chrom"].astype("i8")*10**9 + d["bp"]
    pos = {}
    with (old.PUB / (BASE+"bim")).open() as f:
        for i, line in enumerate(f):
            chrom, _, _, bp, x, y = line.split()
            if chrom.isdigit() and 1 <= int(chrom) <= 22:
                k = int(chrom)*10**9 + int(bp)
                pos[k] = None if k in pos else (i, x+y)
    hits = []
    for j, k in enumerate(keys):
        if pos.get(k):
            i, pair = pos[k]
            ref = chr(d["a1"][j]) + chr(d["a2"][j])
            if ref not in ("AC", "CA", "GT", "TG", "AG", "GA", "TC", "CT"):
                continue
            direct = (ref, ref.translate(COMP))
            if pair in direct or pair[::-1] in direct:
                hits.append((j, i, int(pair not in direct)))
    ix, src, flip = np.array(hits).T
    raw = np.memmap(old.PUB / (BASE+"bed"), mode="r", dtype="u1")
    assert list(raw[:3]) == [108, 27, 1]
    bed = raw[3:].reshape(-1, (1774+3)//4)

    def calls(cols, rows):
        rows = np.array(rows)
        out = np.empty((len(rows), len(cols)), "u1")
        for i in range(0, len(cols), 5000):
            sel = cols[i:i+5000]
            code = (bed[src[sel]][:, rows//4] >> (2*(rows % 4)).astype("u1")) & 3
            g = np.array([2, 3, 1, 0], "u1")[code.T]
            rev = flip[sel].astype(bool)
            g[:, rev] = FLIP[g[:, rev]]
            out[:, i:i+len(sel)] = g
        return out
    cols = np.searchsorted(ix, loc)
    assert np.array_equal(ix[cols], loc)
    prior = np.load(PREP/"AA.npz")["g"]
    assert np.array_equal(prior, calls(cols, remaining))
    return ix, calls(np.arange(len(ix)), index), int(flip.sum()), prior.size


def h5_map(h, d, ch):
    """Indices in the 2M and HDF5 maps, with explicit ALT to A1 reversal."""
    pos = h["variants/POS"][:]
    assert np.all(np.diff(pos) > 0)
    ix = np.flatnonzero(d["chrom"] == ch)
    _, a, b = np.intersect1d(d["bp"][ix], pos, return_indices=True, assume_unique=True)
    a = ix[a]
    ref = h["variants/REF"][:].astype("S1").view("u1")[b]
    alt = h["variants/ALT"][:].astype("S1").view("u1")[b]
    same = (d["a1"][a] == alt) & (d["a2"][a] == ref)
    reverse = (d["a1"][a] == ref) & (d["a2"][a] == alt)
    valid = same | reverse
    return a[valid], b[valid], reverse[valid]


def dg_matrix(d, ids):
    pieces, loci, qc = [], [], []
    for ch in range(1, 23):
        with h5py.File(old.S52_H5_DIR / f"ch{ch}.h5") as h:
            names = h["samples"][:].astype(str).tolist()
            a, b, flip = h5_map(h, d, ch)
            gt = h["calldata/GT"][:][b][:, [names.index(i) for i in ids]]
            dose = np.where(((gt == 0) | (gt == 1)).all(2), gt.sum(2), 3).astype("u1")
            dose[flip] = FLIP[dose[flip]]
            pieces.append(dose.T)
            loci.append(a)
            qc.append(dict(chrom=ch, h5=len(h["variants/POS"]), aligned=len(a),
                           reversed=flip.sum(), missing=(dose == 3).sum()))
    save(OUT / "dense_alignment.tsv", qc)
    return np.concatenate(loci), np.hstack(pieces)


def prepare():
    d = old.load_2m_all()
    ch = d["chrom"]
    assert np.all(np.diff(ch.astype("i8")*10**9+d["bp"]) > 0)
    raw = d["raw_2m"]
    with np.load(old.MJ_PACKED_2M) as z:
        ids = z["genetic_id"].astype(str).tolist()
        packed = z["packed_mat"]
        for s in ("I14898.AG", "I14901.AG"):
            raw[s] = old.unpack_2m_row(packed[ids.index(s)], len(ch))
    samples = read(OUT/"samples.tsv")
    g = np.stack([raw[r["sample"]] for r in samples])
    assert (g < 3).any(1).all()
    ref = np.load(PREP/"map.npz")
    assert np.array_equal(d["is_tv"], ref["tv"])
    np.savez(HIST, ids=np.array([r["sample"] for r in samples]), g=g, cm=ref["cm"],
             **{k: d[k] for k in ("chrom", "bp", "a1", "a2", "is_tv")})
    people, remaining = behar_panel()
    aa = np.load(PREP/"AA.npz")
    bb = np.load(PREP/"BB.npz")
    ix, ag, rev, check = array(d, [p[0] for p in people], remaining, aa["loc"])
    dg = [r for r in read(old.MODERN_ROSTER) if r["genetic_id"] not in old.DROP_SGDP_DUPS]
    assert len(dg) == 159
    di, dg_g = dg_matrix(d, [r["genetic_id"] for r in dg])
    np.savez(MODERN, AA=ag, AA_loc=ix, BB=bb["g"], BB_loc=bb["loc"], DG=dg_g, DG_loc=di)
    rows = [dict(id=f"A{i:04}", grid="AA", group=group, panel=panel, population=pop,
                 previous=table_panel["group"] if i < 305 else "-")
            for i, ((_, group, panel, pop), table_panel) in enumerate(
                zip(people, table("panel")+[{}]*182))]
    rows += [dict(id=f"B{i:04}", grid="BB", group="Jewish", panel="Bray", population="Ashkenazi",
                  previous="-") for i in range(len(bb["g"]))]
    for i, r in enumerate(dg):
        pop = r["pop"]
        group = ("Control" if pop in ("Sardinian", "Mozabite", "CEU") else
                 "Samaritan" if pop == "Samaritan" else "Levant")
        rows.append(dict(id=f"D{i:04}", grid="DG", group=group, panel=pop, population=pop, previous="-"))
    save(OUT / "modern.tsv", rows)
    save(OUT / "array_alignment.tsv", [dict(people=len(ag), matched=len(ix), reversed=rev,
                                            previous_grid=len(aa["loc"]), identical_calls=check)])
    fam = [r.split()[1] for r in (old.PUB / (BASE+"fam")).read_text().splitlines()]
    assert len(fam) == 1774
    save(WORK / "key.tsv", [dict(iid=fam[r[0]], id=f"A{i:04}") for i, r in enumerate(people)])
    print("Checked array and reference", len(rows), len(ix), check, len(di), flush=True)


def sources():
    inputs = read(SOURCE/"sources.tsv")
    def add(p, name):
        inputs.append(record(p, p.name, name))
    for p in (old.MJ_PACKED_2M, old.NORW_CLEAN_2M, old.RAW_ANC10_NPZ, old.AADR_SNP):
        add(p, "AADR v66.p1 doi:10.7910/DVN/FFIDCW and public series in samples.tsv")
    add(old.MODERN_ROSTER, "HGDP/SGDP and CEU, Levant study 52")
    for ext in ("bim", "fam", "bed"):
        add(old.PUB / (BASE+ext), "Behar et al. 2013 Estonian Biocentre")
    for f in ("map.npz", "AA.npz", "BB.npz", "both_arrays.npy", "windows.tsv"):
        add(PREP/f, "Historical network 18, AADR v66.p1, Behar 2013 and Bray GSE23636")
    add(old.KG_PANEL_FILE, "1000 Genomes Phase 3")
    add(old.BCFTOOLS, "bcftools")
    for ch in range(1, 23):
        add(old.S52_H5_DIR / f"ch{ch}.h5", "Levant study 52, public series in samples.tsv and modern roster")
        if ch in {int(r["chrom"]) for r in read(OUT/"intervals.tsv")}:
            add(old.H5_35_DIR / f"ch{ch}.h5", "PRJEB55223 PRJEB107193 PRJEB53475 PRJEB106907")
            add(old.KG_REF_DIR / f"ALL.chr{ch}.biallelic_snps.bcf", "1000 Genomes Phase 3 GRCh37")
    for pattern in ("tools/experimental/profile*.py", "tools/experimental/scan_consensus.py",
                    "tools/experimental/backward-snowball-v1.json", "genetic_kinship/phase_review/*.py"):
        for p in sorted(GND.glob(pattern)):
            add(p, "genetic-network-discovery 34c6adaa9d1aaac046e16e9f671979efd50e7a71")
    save(OUT / "inputs.tsv", inputs)


if __name__ == "__main__":
    prepare()
