"""Prepare public rows and run the toolkit unchanged. No exploratory network input."""
from pathlib import Path
import sys
import subprocess

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "chr6_carriers"))
import common as c
from common import np, h5py, sc, old, orig, read, save, record, digest

OUT = HERE / "outputs"
WORK = HERE / "work"
TARGET = c.WORK / "target"
H5 = old.H5_35_DIR
SCRIPT = Path(sc.__file__)
SAMPLES = read(OUT / "samples.tsv")
NAMES = [r["sample"] for r in SAMPLES]
SEEDS = read(OUT / "seeds.tsv")
CHROMS = sorted({int(r["chrom"]) for r in SEEDS})
REFS = ("east", "west")
MEDIEVAL = "PRJEB55223 PRJEB107193 PRJEB53475 PRJEB106907"


def queries():
    rows = []
    for ch in CHROMS:
        with h5py.File(H5 / f"ch{ch}.h5") as f:
            bp = f["variants/POS"][:]
            cm = 100 * f["variants/MAP"][:].astype(float)
        assert np.all(np.diff(bp) > 0) and np.all(np.diff(cm) >= 0)
        for r in SEEDS:
            if int(r["chrom"]) != ch:
                continue
            a, b = int(r["start_bp"]), int(r["end_bp"])
            u, v = np.interp([a, b], bp, cm)
            slices = [(a, b)]
            if v-u > 8:
                starts = list(np.arange(u, v-8-1e-6, 4)) + [v-8]
                for i, x in enumerate(starts):
                    lo, hi = np.rint(np.interp([x, x+8], cm, bp)).astype(int)
                    slices.append((a if i == 0 else max(a, lo),
                                   b if i == len(starts)-1 else min(b, hi)))
            for i, (lo, hi) in enumerate(slices):
                assert a <= lo < hi <= b
                tag = r["locus_id"]
                rows.append(dict(locus_id=tag+(f"w{i}" if i else ""), seed=tag,
                                 chrom=ch, start_bp=lo, end_bp=hi, members=r["members"],
                                 scale=("tile" if i else "both" if len(slices)==1 else "full")))
    save(OUT / "queries.tsv", rows)
    return rows


def pack():
    """Align observed single alleles to exactly the scanner's markers and coding."""
    t = sc.open_packed_bundle(TARGET)
    with np.load(orig.HIST) as z:
        hist = dict(z)
    m = t.smap
    mk = m.chrom.astype("i8")*10**9 + m.bp
    hk = hist["chrom"].astype("i8")*10**9 + hist["bp"]
    assert (np.diff(hk) > 0).all()
    unique, first, n = np.unique(mk, return_index=True, return_counts=True)
    _, x, ih = np.intersect1d(unique[n == 1], hk, assume_unique=True, return_indices=True)
    im = first[n == 1][x]
    for k in ("a1", "a2"):
        assert np.array_equal(getattr(m, k)[im].astype("S1").view("u1"), hist[k][ih])
    assert np.array_equal(m.tv[im], hist["is_tv"][ih])
    raw = hist["g"][[hist["ids"].tolist().index(g) for g in NAMES]][:, ih]
    assert not (raw == 1).any()
    ix = m.idx[im]
    packed = np.full((len(NAMES), t.packed_mat.shape[1]), 255, dtype=np.uint8)
    for off in range(4):
        mask = (ix & 3) == off
        block, shift = ix[mask] >> 2, 2*(3-off)
        packed[:, block] = (packed[:, block] & np.uint8(255 ^ (3 << shift))) | (raw[:, mask] << shift)
    assert np.array_equal(raw, sc.unpack_subset(packed, np.arange(len(NAMES)), ix))
    print(len(ix), "observed marker coordinates aligned and checked")
    cohort, = read(c.OUT / "cohort.tsv")
    seen = {g.split(".")[0] for g in NAMES}
    for ref in REFS:
        p = WORK / ("bundle_"+ref)
        p.mkdir(exist_ok=True)
        if not (p / "markers.snp").exists():
            (p / "markers.snp").symlink_to(TARGET / "markers.snp")
        assert (p / "markers.snp").resolve() == (TARGET / "markers.snp").resolve()
        src = c.WORK / (ref+".txt")
        assert digest(src) == cohort[ref+"_sha"]
        af = src.read_text().splitlines()
        assert len(set(af)) == len(af) == int(cohort[ref])
        assert all(g.split(".")[0] not in seen for g in af)
        seen.update(g.split(".")[0] for g in af)
        ids = NAMES + af
        save(p / "panel.tsv", [dict(genetic_id=g, master_id=g, role="PRIMARY", isaf=int(g not in NAMES))
                                for g in ids])
        ref_rows = [t.id_to_pos[g] for g in af]
        np.savez(p / "panel.npz", packed_mat=np.vstack([packed, t.packed_mat[ref_rows]]),
                 genetic_id=np.array(ids), snp_sha256=t.digests["markers.snp"])


def baseline(q):
    """Count direct matches at every aligned forced site before frequency filtering."""
    b = sc.open_packed_bundle(WORK / "bundle_east")
    dip, _, _, _ = sc.load_diploid_from_h5(b, H5, "ch{chrom}.h5", CHROMS, NAMES, {})
    rows = []
    for ch, data in dip.items():
        bp = b.smap.bp[data.smap_pos]
        raw = sc.unpack_subset(b.packed_mat, np.arange(len(NAMES)), b.smap.idx[data.smap_pos])
        for query in q:
            if query["chrom"] != ch:
                continue
            select = (bp >= query["start_bp"]) & (bp <= query["end_bp"])
            pair = [data.carrier_to_row[g] for g in query["members"].split(",")]
            allele = sc.build_consensus_template(data.gt_a1[pair][:, select])[0]
            fixed = (allele == 0) | (allele == 2)
            calls = raw[:, select][:, fixed]
            n = (calls < 3).sum(axis=1)
            matches = (calls == allele[fixed]).sum(axis=1)
            for name, count, same in zip(NAMES, n, matches):
                if name not in query["members"].split(","):
                    rows.append(dict(locus_id=query["locus_id"], target_id=name, called=count, same=same))
    save(WORK / "baseline.tsv", rows)


def inputs():
    rows = read(OUT / "local_inputs.tsv")
    known = {r["input"]: r["sha256"] for r in read(c.OUT / "inputs.tsv")}
    def add(p, name, source):
        row = record(p, name, source)
        if name in known:
            assert known[name] == row["sha256"], name
        rows.append(row)
    add(SCRIPT, "scan_consensus.py", orig.TOOL)
    add(orig.HIST, "historical.npz", MEDIEVAL + " observed public calls in parent study")
    for key in ("markers.snp", "panel.npz"):
        add(TARGET / key, "bundle/"+key, c.SOURCE)
    add(TARGET / "panel.tsv", "target/panel.tsv", "Public roster from chr6_carriers")
    for ch in CHROMS:
        add(H5 / f"ch{ch}.h5", f"medieval_ch{ch}.h5", MEDIEVAL)
    for ref in REFS:
        add(c.WORK / (ref+".txt"), ref+".txt", "chr6_carriers reference list")
    for key in ("seeds.tsv", "samples.tsv", "queries.tsv"):
        add(OUT / key, key, "Public replay input")
    save(OUT / "scan_inputs.tsv", rows)


def main():
    WORK.mkdir(exist_ok=True)
    q = queries()
    print(len(q), "queries on", CHROMS)
    inputs()
    pack()
    baseline(q)
    for ref in REFS:
        print("Scanning", ref)
        subprocess.run([sys.executable, "-B", SCRIPT, "--bundle", WORK / ("bundle_"+ref),
                        "--diploid-h5-dir", H5, "--af-col", "isaf=1",
                        "--target-het-policy", "reject", "--loci", OUT / "queries.tsv",
                        "--top-specificity", "1500", "--specificity-all-loci",
                        "--out", WORK / ref], check=True)


if __name__ == "__main__":
    main()
