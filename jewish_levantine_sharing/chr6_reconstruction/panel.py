"""Make fixed GRCh37 marker panels from the public inputs of the original study."""
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
SHARED = PARENT.parent/"jewish_founder_populations/06_shared_copies"
sys.path[:0] = [str(PARENT), str(SHARED)]
from diagnostics import BRAY, calls, match
from data import orientation
from holdout import markers
from prepare import HIST, MODERN, FLIP, old, h5_map
from register import GND, SOURCE, read, save, table, record, digest
from config import JAR, REPS, SEEDS

WORK, OUT, PRIOR = HERE/"work", HERE/"outputs", PARENT/"outputs"
CASES = {6: ("T17", 418, 462), 4: ("T26", 265, 411)}
TESTS = {r["test"]: r for r in read(PRIOR/"intervals.tsv")}
KG = "1000 Genomes Project Phase 3 GRCh37, 20130502"
TOOL = "genetic-network-discovery 34c6adaa9d1aaac046e16e9f671979efd50e7a71"
SURVEY = PARENT.parent/"historical_network/22_levant_medieval_jewish_geva/outputs/stage1_cluster_carriers.tsv"
ERFURT = (102609098, 106350725)


def bed(ext):
    return BRAY/("gse23636."+ext)


def bcf(ch):
    return old.KG_REF_DIR/f"ALL.chr{ch}.biallelic_snps.bcf"


def gmap(ch):
    return old.KG_REF_DIR/f"gmaps/chr{ch}.b37.gmap.gz"


def inventory():
    previous = {r["sha256"] for r in read(PRIOR/"inputs.tsv")}
    items = []

    def add(p, source, frozen=False, name=None):
        row = record(p, name or p.name, source)
        if frozen:
            assert row["sha256"] in previous, p.name
        items.append(row)

    add(HIST, "Parent historical calls, AADR v66.p1 and samples.tsv")
    add(MODERN, "Parent arrays, GSE23636 and Behar et al. 2013")
    add(SOURCE/"retained.tsv", "GSE23636 retained sample order", True)
    add(old.AADR_SNP, "AADR v66.p1 doi:10.7910/DVN/FFIDCW", True)
    for ext in ("fam", "bim", "bed"):
        add(bed(ext), "Bray et al. 2010 GEO GSE23636", True)
    for name in ("samples", "modern", "intervals", "copy_counts", "withheld", "inputs"):
        add(PRIOR/(name+".tsv"), "jewish_levantine_sharing at a07740d")
    for p in ("03_blind/arrays.py", "02_snowball/data.py", "stage1a_trios_and_sidon_2m.py"):
        add(SOURCE/p, "Staged public study dependencies at a07740d", True)
    add(old.KG_PANEL_FILE, KG, True)
    add(old.BCFTOOLS, "bcftools", True)
    for ch in CASES:
        add(old.H5_35_DIR/f"ch{ch}.h5", "PRJEB107193 PRJEB55223 PRJEB53475", True, f"medieval_ch{ch}.h5")
        add(old.S52_H5_DIR/f"ch{ch}.h5", "Levant public panel including PRJEB53564", True, f"levant_ch{ch}.h5")
        add(gmap(ch), KG+" genetic map")
        add(bcf(ch), KG, True)
    for script in ("phase", "score", "config"):
        add(SHARED/(script+".py"), "jewish_founder_populations/06_shared_copies")
    add(JAR, "Beagle 5.5 doi:10.1016/j.ajhg.2021.08.005")
    assert items[-1]["sha256"] == "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70"
    add(GND/"tools/experimental/scan_consensus.py", TOOL)
    assert items[-1]["sha256"] == "75fba4cce1f3d52b48781eeb21c2cb26487f914274bd6a3ff55897998ef72c8c"
    import genetic_kinship.phase_review as review
    for p in sorted(Path(review.__file__).parent.glob("*.py")):
        add(p, TOOL, name="phase_review/"+p.name)
    add(SURVEY, str(SURVEY.relative_to(PARENT.parent)))
    carrier, = [r for r in read(SURVEY) if r["cluster_id"] == "CL06_R3359_100Mb" and
                r["carrier_id"] == "I13865.AG"]
    assert (int(carrier["ancibd_start_bp"]), int(carrier["ancibd_end_bp"])) == ERFURT
    save(OUT/"inputs.tsv", items)
    samples = [r for r in read(PRIOR/"samples.tsv") if r["sample"] in
               {"R3359.SG", "ROQ4", "I13865.AG", "SB676.SG", "ROQ2"}]
    assert len(samples) == 5 and all(s["build"] == "GRCh37" for s in samples)
    save(OUT/"samples.tsv", samples)


def bray(d):
    names = [s.split()[1] for s in bed("fam").read_text().splitlines()]
    rows = np.array([names.index(r["ind_id"]) for r in table("retained")
                     if r["cohort"] == "GSE23636_unrel" and r["is_ancestry_outlier"] == "False"])
    assert len(set(rows)) == 467
    keys = d["chrom"].astype("i8")*10**9+d["bp"]
    bases = [chr(x)+chr(y) for x, y in zip(d["a1"], d["a2"])]
    loc, src, reverse = match(bed("bim"), keys, bases, old.AADR_SNP)
    return len(names), rows, loc, src, reverse


def historical(ch, lo, hi, d, test):
    """Work in ALT dosage throughout. Require an exact ordered allele match across panels."""
    names = [test["first"], test["second"]] + (["I13865.AG"] if ch == 6 else [])
    gt, gp, stats = [], [], []
    with (h5py.File(old.H5_35_DIR/f"ch{ch}.h5") as h,
          h5py.File(old.S52_H5_DIR/f"ch{ch}.h5") as e):
        for field in ("POS", "REF", "ALT", "MAP"):
            assert np.array_equal(h["variants/"+field][:], e["variants/"+field][:])
        pos = h["variants/POS"][:]
        start, stop = np.searchsorted(pos, (lo, hi+1))
        sl = slice(start, stop)
        ab = np.char.add(h["variants/ALT"][sl], h["variants/REF"][sl]).astype(str)
        cm = h["variants/MAP"][sl].astype(float)*100
        a, b, flip = h5_map(h, d, ch)
        valid = (b >= start) & (b < stop)
        a, b, flip = a[valid], b[valid]-start, flip[valid]
        assert np.isin(pos[sl], d["bp"][d["chrom"] == ch]).sum() == len(a)
        for name in names:
            f = e if name == "R3359.SG" else h
            j = f["samples"][:].astype(str).tolist().index(name)
            z = f["calldata/GT"][sl, j].astype("i1")
            prob = f["calldata/GP"][sl, j]
            ok = (prob.max(1) >= .99) & np.isin(z, [0, 1]).all(1)
            disagree = ok & (z.sum(1) != prob.argmax(1))
            stats.append(dict(chrom=ch, sample=name, sites=len(z), on_2m=len(a),
                              gp99=ok.sum(), dosage_disagreement=disagree.sum()))
            assert not disagree.any(), stats[-1]
            gt.append(np.where(ok, z.sum(1), 3))
            gp.append(prob.max(1))
    raw = np.full((2, len(ab)), 3, "u1")
    for j, name in enumerate(names[:2]):
        raw[j, b] = d["g"][d["ids"].tolist().index(name), a]
    raw[:, b[flip]] = FLIP[raw[:, b[flip]]]
    return dict(hbp=pos[sl], hab=ab, hcm=cm, a=a, b=b, flip=flip, raw=raw,
                hist=np.array(gt, "u1"), gp=np.array(gp)), stats


def modern(ch, lo, hi, d, h, panel):
    n, rows, loc, src, reverse = panel
    # Use the original AADR crosswalk on 2M sites and the independent
    # 1000 Genomes crosswalk elsewhere. Reject duplicate coordinates.
    ref = markers(ch, lo-10**6, hi+10**6)
    known = set(d["bp"][d["chrom"] == ch])
    lookup = {int(p): (rs, ab) for rs, (p, ab) in ref.items()}
    assert len(lookup) == len(ref)
    variants = {}
    take = (d["chrom"][loc] == ch) & (d["bp"][loc] >= lo-10**6) & (d["bp"][loc] <= hi+10**6)
    for i, col, rev in zip(loc[take], src[take], reverse[take]):
        p = int(d["bp"][i])
        if p in lookup:
            rs, ab = lookup[p]
            s = chr(d["a1"][i])+chr(d["a2"][i])
            if s in (ab, ab[::-1]):
                variants[p] = (col, int(rev) ^ int(s != ab), rs, ab)
    with bed("bim").open() as f:
        for i, line in enumerate(f):
            c, rs, _, _, x, y = line.split()
            if c == str(ch) and rs in ref:
                p, ab = ref[rs]
                rev = orientation(x+y, ab)
                if p not in known and rev >= 0:
                    variants[p] = (i, rev, rs, ab) if p not in variants else None
    bp = np.array(sorted(p for p in variants if variants[p]))
    col, rev, rs, ab = map(np.array, zip(*(variants[p] for p in bp)))
    g = calls(bed("bed"), n, col, rev, rows)
    # Compare every participant, including missingness, to the frozen site map.
    _, j, k = np.intersect1d(bp, h["hbp"], return_indices=True)
    assert np.array_equal(ab[j], h["hab"][k])
    _, v, w = np.intersect1d(h["a"], loc, return_indices=True)
    auth = calls(bed("bed"), n, src[w], reverse[w], rows)
    auth[:, h["flip"][v]] = FLIP[auth[:, h["flip"][v]]]
    disc = np.isin(bp, h["hbp"][h["b"]])
    assert np.array_equal(bp[disc], d["bp"][loc[w]]) and np.array_equal(g[:, disc], auth)
    base, _, cm = np.loadtxt(gmap(ch), skiprows=1, unpack=True)
    m = np.interp(bp, base, cm)
    assert np.all(np.diff(m) >= -1e-6)
    return g, dict(bp=bp, rs=rs, ab=ab, cm=m, valid=(bp >= lo) & (bp <= hi),
                   discovery=disc, on2m=np.isin(bp, list(known)),
                   trans=~np.isin(ab, ["CT", "TC", "GA", "AG"]))


def donors(ch, data):
    """Read phased donor copies and independent allele counts for phase review."""
    ids = subprocess.check_output([old.BCFTOOLS, "query", "-l", bcf(ch)], text=True).splitlines()
    pop = {r["sample"]: r["pop"] for r in read(old.KG_PANEL_FILE)}
    ref = np.array([pop[s] != "CEU" for s in ids])
    donors = np.flatnonzero([pop[s] in ("IBS", "TSI", "CEU", "GBR") for s in ids])
    assert ref.sum() == 2405 and len(donors) == 404
    pos = WORK/f"chr{ch}_positions.tsv"
    pos.write_text("".join(f"{ch}\t{p}\n" for p in data["bp"]))
    cmd = [old.BCFTOOLS, "query", "-R", pos, "-f", "%POS\t%ALT\t%REF[\t%GT]\n", bcf(ch)]
    counts, phased = [], []
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for i, line in enumerate(proc.stdout):
            p, a, b, calls = line.rstrip().split(b"\t", 3)
            assert int(p) == data["bp"][i] and (a+b).decode() == data["ab"][i]
            z = np.frombuffer(calls+b"\t", "u1").reshape(len(ids), 4)
            assert (z[:, 1] == ord("|")).all()
            x = z[:, [0, 2]]-48
            assert x.max() <= 1
            alt = int(x[ref].sum())
            counts.append([alt, 2*int(ref.sum())-alt])
            phased.append(x[donors].ravel())
        assert proc.wait() == 0 and len(counts) == len(data["bp"])
    rng = np.random.default_rng(82190+ch)
    while True:
        draw = rng.permutation(2*len(donors))[:REPS*3].reshape(REPS, 3)
        # No donor supplies two copies to a shared pair or a rotated comparison.
        if all(len(set(row//2)) == 3 for row in draw) and all(
                len(set(np.r_[a[:2], b[[0, 2]]]//2)) == 4 for a, b in zip(draw, np.roll(draw, 1, 0))):
            break
    return np.array(phased).T[draw], np.array(counts)


def inputs(ch, g, data):
    _, left, right = CASES[ch]
    omit = [left, right]+([324] if ch == 6 else [])
    panel = np.delete(g, omit, axis=0)
    with (WORK/f"chr{ch}.map").open("w") as f:
        for p, m in zip(data["bp"], data["cm"]):
            print(ch, "m"+str(p), "%.8f"%m, p, file=f)
    for side, person in enumerate((left, right)):
        s = data["truth"]
        synth = s[:, 0]+s[:, 1+side]
        synth[:, g[person] == 3] = 3
        gt = np.vstack([g[person], synth, panel])
        with (WORK/f"chr{ch}_{side}.vcf").open("w") as f:
            print("##fileformat=VCFv4.2", f"##contig=<ID={ch}>",
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', sep="\n", file=f)
            print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                  *[f"s{i}" for i in range(len(gt))], sep="\t", file=f)
            labels = np.array(["0/0", "0/1", "1/1", "./."])
            for i, (p, ab) in enumerate(zip(data["bp"], data["ab"])):
                print(ch, p, "m"+str(p), ab[1], ab[0], ".", "PASS", ".", "GT",
                      "\t".join(labels[gt[:, i]]), sep="\t", file=f)
    return len(panel)


def main():
    WORK.mkdir(exist_ok=True)
    inventory()
    d = dict(np.load(HIST))
    panel = bray(d)
    checks, sizes = [], []
    for ch, (code, left, right) in CASES.items():
        test = TESTS[code]
        lo, hi = int(test["start_bp"]), int(test["end_bp"])
        hist, qc = historical(ch, lo, hi, d, test)
        checks.extend(qc)
        g, data = modern(ch, lo, hi, d, hist, panel)
        data["truth"], data["counts"] = donors(ch, data)
        data["modern"] = g[[left, right]]
        background = inputs(ch, g, data)
        if ch == 6:
            data["bray_check"] = g[324]
            with np.load(MODERN) as aa:
                _, v, w = np.intersect1d(hist["a"], aa["AA_loc"], return_indices=True)
                ext = np.full(len(hist["hbp"]), 3, "u1")
                x = aa["AA"][72, w]
                ext[hist["b"][v]] = np.where(hist["flip"][v], FLIP[x], x)
                data["behar_check"] = ext
        np.savez(WORK/f"chr{ch}.npz", **data, **hist)
        sizes.append(dict(chrom=ch, left=f"B{left:04}", right=f"B{right:04}", background=background,
                          flank_included=len(data["bp"]), interval=data["valid"].sum(),
                          discovery=data["discovery"].sum(), other=(data["valid"] & ~data["on2m"]).sum(),
                          simulations=REPS, original_genotypes_checked=467*int(data["discovery"].sum())))
        print(sizes[-1])
    save(OUT/"historical_qc.tsv", checks)
    save(OUT/"panels.tsv", sizes)


if __name__ == "__main__":
    main()
