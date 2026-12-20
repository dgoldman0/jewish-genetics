"""Diploid 4-way compatibility and 1-copy vs. 2-copy likelihoods on concordant loci."""
import argparse
import csv
import hashlib
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
EPS = 0.005
EMIT = np.array([
    [1.0 - EPS, EPS * 0.9, EPS * 0.1],
    [EPS * 0.5, 1.0 - EPS, EPS * 0.5],
    [EPS * 0.1, EPS * 0.9, 1.0 - EPS],
], dtype=float)
# H5 sample names use capture assay IDs where shotgun was used in panel.jsonl.
H5_ALIAS = {"I14740.SG": "I14740.AG"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pair_lik_one_copy(g1, g2, p):
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        p1 = q * EMIT[h, g1] + p * EMIT[h + 1, g1]
        p2 = q * EMIT[h, g2] + p * EMIT[h + 1, g2]
        out[h] = p1 * p2
    return out


def anc_lik_given_h(gp_a, p):
    eff = gp_a @ EMIT.T
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        out[h] = q * eff[:, h] + p * eff[:, h + 1]
    return out, eff


def eval_quartet_ll(g1, g2, gp_a, gp_b, p):
    q = 1.0 - p
    ph = np.vstack([q, p])
    m12 = pair_lik_one_copy(g1, g2, p)
    a_h, eff_a = anc_lik_given_h(gp_a, p)
    b_h, eff_b = anc_lik_given_h(gp_b, p)
    l_1copy = np.sum(ph * m12 * a_h * b_h, axis=0)
    l_sep = np.sum(ph * m12, axis=0) * np.sum(ph * a_h * b_h, axis=0)
    l_2a = np.zeros(len(p), dtype=float)
    l_2b = np.zeros(len(p), dtype=float)
    for h1 in (0, 1):
        for h2 in (0, 1):
            w = ph[h1] * ph[h2]
            l_2a += w * eff_a[:, h1 + h2] * m12[h1] * b_h[h2]
            l_2b += w * eff_b[:, h1 + h2] * m12[h1] * a_h[h2]
    return (
        float(np.log(np.maximum(l_1copy, 1e-300)).sum()),
        float(np.log(np.maximum(l_2a, 1e-300)).sum()),
        float(np.log(np.maximum(l_2b, 1e-300)).sum()),
        float(np.log(np.maximum(l_sep, 1e-300)).sum()),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trios", type=Path, required=True, help="outputs/trios.tsv from reassignment.py")
    parser.add_argument("--bb", type=Path, required=True, help="Bray BB.npz from Study 4")
    parser.add_argument("--matrix", type=Path, required=True, help="medieval_jewish_and_hist_2m.npz")
    parser.add_argument("--snp", type=Path, required=True, help="AADR v66.p1 2M PUB.snp")
    parser.add_argument("--h5-dir", type=Path, required=True, help="Directory containing GLIMPSE2 ch*.h5")
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    args = parser.parse_args()

    with args.trios.open(encoding="utf8", newline="") as f:
        trios = list(csv.DictReader(f, delimiter="\t"))

    with np.load(args.matrix) as z:
        chrom_grid = z["chrom"]
        bp_grid = z["bp37"] if "bp37" in z.files else z["bp"]
        anc_ids = [str(x) for x in z["genetic_id"]]
        packed = z["packed_mat"]
    i14903_mat = anc_ids.index("I14903.AG")

    with np.load(args.bb) as z:
        bb_loc = z["loc"]
        bb_g = z["g"]
        bb_p = z["p"]
        bb_tv = z["tv"]
        bb_cm = z["cm"]
    bb_chrom = chrom_grid[bb_loc]
    bb_bp = bp_grid[bb_loc]

    bb_keys = set(zip(bb_chrom.tolist(), bb_bp.tolist()))
    snp_alleles = {}
    with args.snp.open(encoding="utf8") as f:
        for line in f:
            parts = line.split()
            k = (int(parts[1]), int(parts[3]))
            if k in bb_keys:
                snp_alleles[k] = (parts[4], parts[5])

    needed_chroms = sorted({int(r["chrom"]) for r in trios})
    ch_data = {}
    polarity_rows = []
    for ch in needed_chroms:
        h5_path = args.h5_dir / f"ch{ch}.h5"
        with h5py.File(h5_path, "r") as f:
            samps = [s.decode() if isinstance(s, bytes) else s for s in f["samples"][:]]
            pos = f["variants/POS"][:]
            ref = np.array([x.decode() if isinstance(x, bytes) else x for x in f["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else x for x in f["variants/ALT"][:]])
            af = f["variants/AF_ALL"][:]
            gp = f["calldata/GP"][:]
            gt = f["calldata/GT"][:]
        m_bb = np.flatnonzero(bb_chrom == ch)
        pos_to_h5 = {int(p): i for i, p in enumerate(pos)}
        matched_bb, matched_h5, site_flip = [], [], []
        for bi in m_bb:
            bp = int(bb_bp[bi])
            hi = pos_to_h5.get(bp)
            if hi is None:
                continue
            a1, a2 = snp_alleles[(ch, bp)]
            r, al = ref[hi], alt[hi]
            if (a1, a2) == (r, al):
                matched_bb.append(bi); matched_h5.append(hi); site_flip.append(True)
            elif (a1, a2) == (al, r):
                matched_bb.append(bi); matched_h5.append(hi); site_flip.append(False)
        matched_bb = np.array(matched_bb, dtype=int)
        matched_h5 = np.array(matched_h5, dtype=int)
        site_flip = np.array(site_flip, dtype=bool)
        loci = bb_loc[matched_bb]
        raw_14903 = ((packed[i14903_mat, loci // 4] >> (6 - 2 * (loci % 4)).astype("u1")) & 3)
        h5_14903 = gp[matched_h5, samps.index("I14903.AG"), :]
        h5_call = h5_14903.argmax(axis=1)
        h5_al = np.where(site_flip, 2 - h5_call, h5_call)
        valid = (raw_14903 < 3) & (h5_14903.max(axis=1) >= 0.99) & (h5_al != 1)
        agree = float((raw_14903[valid] == h5_al[valid]).mean())
        af_al = np.where(site_flip, 1.0 - af[matched_h5], af[matched_h5])
        r_af = float(np.corrcoef(bb_p[matched_bb], af_al)[0, 1])
        if agree < 0.99 or r_af < 0.85:
            raise ValueError(f"Polarity check failed on chr{ch}: agree={agree}, r={r_af}")
        polarity_rows.append(dict(
            chrom=ch,
            matched_sites=len(matched_bb),
            flipped_sites=int(site_flip.sum()),
            i14903_hom_sites=int(valid.sum()),
            i14903_agreement=f"{agree:.6f}",
            af_correlation=f"{r_af:.6f}",
            h5_bytes=h5_path.stat().st_size,
            h5_sha256=sha256_file(h5_path),
        ))
        ch_data[ch] = (samps, matched_bb, matched_h5, site_flip, gp, gt)

    diploid_rows = []
    breakpoint_rows = []
    loci_seen = {}

    for r in trios:
        ch = int(r["chrom"])
        cm_lo, cm_hi = float(r["cm_start"]), float(r["cm_end"])
        a_id = H5_ALIAS.get(r["medieval_a"], r["medieval_a"])
        b_id = H5_ALIAS.get(r["medieval_b"], r["medieval_b"])
        im1, im2 = int(r["modern_a"][1:]), int(r["modern_b"][1:])

        samps, m_bb, m_h5, s_flip, gp, gt = ch_data[ch]
        ia, ib = samps.index(a_id), samps.index(b_id)
        in_w = (bb_cm[m_bb] >= cm_lo) & (bb_cm[m_bb] <= cm_hi)
        bi, hi, fl = m_bb[in_w], m_h5[in_w], s_flip[in_w]

        g1, g2 = bb_g[im1, bi], bb_g[im2, bi]
        p, tv, cm = bb_p[bi], bb_tv[bi], bb_cm[bi]
        gp_a = gp[hi, ia, :].copy()
        gp_b = gp[hi, ib, :].copy()
        gt_a = gt[hi, ia, :].copy()
        gt_b = gt[hi, ib, :].copy()
        gp_a[fl] = gp_a[fl, ::-1]
        gp_b[fl] = gp_b[fl, ::-1]
        gt_a[fl] = 1 - gt_a[fl]
        gt_b[fl] = 1 - gt_b[fl]

        call_a, call_b = gp_a.argmax(axis=1), gp_b.argmax(axis=1)
        conf = (g1 < 3) & (g2 < 3) & (gp_a.max(axis=1) >= 0.99) & (gp_b.max(axis=1) >= 0.99)
        g1c, g2c, gac, gbc = g1[conf], g2[conf], call_a[conf], call_b[conf]
        gpac, gpbc, pc, tvc, cmc = gp_a[conf], gp_b[conf], p[conf], tv[conf], cm[conf]

        ibs0 = lambda x, y: int((((x == 0) & (y == 2)) | ((x == 2) & (y == 0))).sum())
        c4_mask = (np.minimum.reduce([g1c, g2c, gac, gbc]) == 0) & (np.maximum.reduce([g1c, g2c, gac, gbc]) == 2)
        c4 = int(c4_mask.sum())
        c4_cms = [float(x) for x in cmc[c4_mask]]
        breaks = [cm_lo] + c4_cms + [cm_hi]
        max_clean = max(breaks[k + 1] - breaks[k] for k in range(len(breaks) - 1))

        other_idx = np.array([x for x in range(bb_g.shape[0]) if x not in (im1, im2)])
        bg_g = bb_g[other_idx][:, bi[conf]]
        bg_c3 = ((bg_g < 3) & (np.minimum(bg_g, np.minimum(gac, gbc)) == 0) &
                 (np.maximum(bg_g, np.maximum(gac, gbc)) == 2)).sum(axis=1)

        ll1, ll2a, ll2b, lls = eval_quartet_ll(g1c, g2c, gpac, gpbc, pc)
        t1, t2a, t2b, ts = eval_quartet_ll(g1c[tvc], g2c[tvc], gpac[tvc], gpbc[tvc], pc[tvc])

        gtac, gtbc = gt_a[conf], gt_b[conf]
        ha, hb = max(((x, y) for x in (0, 1) for y in (0, 1)),
                     key=lambda hh: int((gtac[:, hh[0]] == gtbc[:, hh[1]]).sum()))
        res = (g1c + g2c != 2) & ~(((g1c == 0) & (g2c == 2)) | ((g1c == 2) & (g2c == 0)))
        mod_a = ((g1c[res] + g2c[res]) > 2).astype(int)
        m_shared = float((mod_a == gtac[res, ha]).mean()) if len(mod_a) else float("nan")
        m_other = float(max((mod_a == gtac[res, 1 - ha]).mean(),
                            (mod_a == gtbc[res, 1 - hb]).mean())) if len(mod_a) else float("nan")

        diploid_rows.append(dict(
            seed=r["seed"],
            modern_a=r["modern_a"],
            modern_b=r["modern_b"],
            medieval_a=r["medieval_a"],
            medieval_b=r["medieval_b"],
            h5_a=a_id,
            h5_b=b_id,
            chrom=ch,
            cm_start=r["cm_start"],
            cm_end=r["cm_end"],
            n99=int(conf.sum()),
            c4_conflicts=c4,
            longest_zero_conflict_cm=f"{max_clean:.4f}",
            bg3_median=f"{float(np.median(bg_c3)):.2f}",
            bg3_le_c4=int((bg_c3 <= c4).sum()),
            bg3_pool=len(other_idx),
            ibs0_ab=ibs0(gac, gbc),
            ibs0_m1m2=ibs0(g1c, g2c),
            llr_1v2=f"{ll1 - max(ll2a, ll2b):.4f}",
            llr_1vs=f"{ll1 - lls:.4f}",
            tv_n99=int(tvc.sum()),
            tv_c4=int(c4_mask[tvc].sum()),
            tv_llr_1v2=f"{t1 - max(t2a, t2b):.4f}",
            tv_llr_1vs=f"{t1 - ts:.4f}",
            phased_shared_agree=f"{m_shared:.4f}",
            phased_other_agree=f"{m_other:.4f}",
        ))
        if c4 > 0:
            breakpoint_rows.append(dict(
                seed=r["seed"],
                chrom=ch,
                cm_start=r["cm_start"],
                cm_end=r["cm_end"],
                n99=int(conf.sum()),
                c4_conflicts=c4,
                longest_zero_conflict_cm=f"{max_clean:.4f}",
                conflict_cm=",".join(f"{x:.3f}" for x in c4_cms),
            ))

        lkey = (ch, r["cm_start"], r["cm_end"], r["medieval_a"], r["medieval_b"])
        if lkey not in loci_seen:
            conf_ab = (gp_a.max(axis=1) >= 0.99) & (gp_b.max(axis=1) >= 0.99)
            g_all = bb_g[:, bi[conf_ab]]
            ga_ab, gb_ab = call_a[conf_ab], call_b[conf_ab]
            c3 = ((g_all < 3) & (np.minimum(g_all, np.minimum(ga_ab, gb_ab)) == 0) &
                  (np.maximum(g_all, np.maximum(ga_ab, gb_ab)) == 2)).sum(axis=1)
            loci_seen[lkey] = dict(
                chrom=ch,
                cm_start=r["cm_start"],
                cm_end=r["cm_end"],
                medieval_a=r["medieval_a"],
                medieval_b=r["medieval_b"],
                ab_n99=int(conf_ab.sum()),
                bray_total=bb_g.shape[0],
                bray_zero_conflict=int((c3 == 0).sum()),
                bray_le1_conflict=int((c3 <= 1).sum()),
                bray_median_conflict=f"{float(np.median(c3)):.2f}",
            )

    carriers_rows = [
        loci_seen[k]
        for k in sorted(loci_seen, key=lambda x: (x[0], float(x[1]), float(x[2]), x[3], x[4]))
    ]
    write_tsv(args.out / "polarity.tsv", list(polarity_rows[0]), polarity_rows)
    write_tsv(args.out / "diploid.tsv", list(diploid_rows[0]), diploid_rows)
    write_tsv(args.out / "breakpoints.tsv", list(breakpoint_rows[0]), breakpoint_rows)
    write_tsv(args.out / "carriers.tsv", list(carriers_rows[0]), carriers_rows)
    print(f"Wrote {len(diploid_rows)} quartets across {len(carriers_rows)} loci to {args.out}")


if __name__ == "__main__":
    main()
