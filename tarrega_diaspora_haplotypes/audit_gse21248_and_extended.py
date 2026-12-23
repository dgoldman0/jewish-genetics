#!/usr/bin/env python3
"""Targeted follow-up checks completing Steps 3 & 4:
1. Properly aligned GSE21248 (100 Latin American genomes) screen across all candidate phased haplotypes
   using 1000G CLM+PUR AF polarity calibration (r >= 0.98) — fixing GPL8887 allele-tag parsing.
2. Exact interior-breakpoint evaluation of L3_chr3q11 (including I13870.AG Erfurt & HG02236 IBS!)
   and L4_chr7q31 (including ROQ4, Morocco_Jew_12, & HG01528 IBS!), plus I14739.AG on L1_chr2q37
   and L2a/L2b HG01174 x HG01070 shared-haplotype breakpoint check.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
KG_DIR = HOME / "jewish-genetics/shared_public/haproh_ref/1000g1240khdf5/all1240"
KG_META = KG_DIR / "meta_df_all.csv"
TE_DIR = HOME / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5"
ROQ_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/roquetes_11_called.npz"
T1_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/tier1_full.npz"
KH_PREF = HOME / "jewish-genetics/shared_public/khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics/shared_public/khazar3_public_samples.tsv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def dec(x) -> str:
    return x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)


def read_plink_bed_subset(bed_path: Path, n_ind: int, snp_indices: np.ndarray) -> np.ndarray:
    bytes_per_snp = (n_ind + 3) // 4
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    out = np.empty((len(snp_indices), n_ind), dtype=np.int8)
    with open(bed_path, "rb") as f:
        assert f.read(3) == b"\x6c\x1b\x01"
        for k, idx in enumerate(snp_indices):
            f.seek(3 + int(idx) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            row = np.empty(bytes_per_snp * 4, dtype=np.int8)
            row[0::4] = lut[raw & 3]
            row[1::4] = lut[(raw >> 2) & 3]
            row[2::4] = lut[(raw >> 4) & 3]
            row[3::4] = lut[(raw >> 6) & 3]
            out[k] = row[:n_ind]
    return out


def run_gse21248(out_dir: Path, work_dir: Path):
    print("=== 1. GSE21248 (100 Latin Americans) AF-POLARITY-VERIFIED LOCUS SCREEN ===")
    gse_gz = work_dir / "GSE21248_series_matrix.txt.gz"
    gpl_txt = work_dir / "GPL8887_table.txt"
    url_gse = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21248/matrix/GSE21248_series_matrix.txt.gz"
    url_gpl = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL8887&targ=self&form=text&view=data"
    if not gse_gz.exists():
        subprocess.run(["curl", "-fsSL", "-o", str(gse_gz), url_gse], check=True)
    if not gpl_txt.exists():
        subprocess.run(["curl", "-fsSL", "-o", str(gpl_txt), url_gpl], check=True)

    haps_z = np.load(work_dir / "candidate_phased_haps.npz", allow_pickle=True)
    loci = sorted(set(k.rsplit("_", 1)[0] for k in haps_z.files))
    bim = pd.read_csv(f"{KH_PREF}.bim", sep="\t", header=None, names=["chr", "rs", "cm", "bp", "a1", "a2"])

    keep_rs = set()
    locus_bim = {}
    for lid in loci:
        ch = int(haps_z[f"{lid}_chrom"][0])
        pos = haps_z[f"{lid}_pos"]
        lo, hi = int(pos.min()), int(pos.max())
        sub = bim[(bim["chr"] == ch) & (bim["bp"] >= lo) & (bim["bp"] <= hi)]
        locus_bim[lid] = sub
        keep_rs.update(sub["rs"].astype(str))

    id_to_rs = {}
    in_tab = False
    with open(gpl_txt, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True; next(f); continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) >= 4:
                rs = p[3] if p[3] in keep_rs else (p[0] if p[0] in keep_rs else None)
                if rs is not None:
                    id_to_rs[p[0]] = rs

    g_map = {"AA": 0, "AB": 1, "BB": 2}
    rs_geno = {}
    sample_ids, sample_pops = [], []
    with gzip.open(gse_gz, "rt", encoding="utf-8", errors="replace") as f:
        in_m = False
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
                sample_pops = ["GSE_" + t.rsplit(" ", 1)[0].replace(" ", "_") for t in titles]
            elif line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_m = True; next(f); continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_m:
                tab_i = line.find("\t")
                pid = line[:tab_i].strip('"')
                rs = id_to_rs.get(pid)
                if rs is None:
                    continue
                vals = line[tab_i + 1:].strip().split("\t")
                rs_geno[rs] = np.array([g_map.get(v, -1) for v in vals], dtype=np.int8)

    # Load 1000G CLM+PUR reference AF per chrom for strict polarity orientation (identical to module4)
    kg_meta = pd.read_csv(KG_META, sep="\t" if "\t" in open(KG_META).readline() else ",")
    pop_map = dict(zip(kg_meta["sample"].astype(str), kg_meta["pop"].astype(str)))

    gse_rows = []
    chr_clmpur_af = {}
    for lid in loci:
        ch = int(haps_z[f"{lid}_chrom"][0])
        if ch not in chr_clmpur_af:
            with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as f:
                samps = [dec(x) for x in f["samples"][:]]
                clmpur = np.array([pop_map.get(s) in ("CLM", "PUR") for s in samps])
                pos_all = f["variants/POS"][:]
                lo_c = min(int(haps_z[f"{x}_pos"].min()) for x in loci if int(haps_z[f"{x}_chrom"][0]) == ch)
                hi_c = max(int(haps_z[f"{x}_pos"].max()) for x in loci if int(haps_z[f"{x}_chrom"][0]) == ch)
                widx = np.flatnonzero((pos_all >= lo_c) & (pos_all <= hi_c))
                gt_sub = f["calldata/GT"][widx, :, :][:, clmpur, :]
                af_cp = gt_sub.mean(axis=(1, 2))
                chr_clmpur_af[ch] = dict(zip(pos_all[widx].tolist(), af_cp.tolist()))

        pos = haps_z[f"{lid}_pos"]
        hap = haps_z[f"{lid}_hap"]
        pos_to_i = {int(p): i for i, p in enumerate(pos)}

        aligned_g = []
        aligned_h = []
        aligned_ref_af = []
        for _, row in locus_bim[lid].iterrows():
            rs = str(row["rs"])
            bp = int(row["bp"])
            if rs not in rs_geno or bp not in pos_to_i or bp not in chr_clmpur_af[ch]:
                continue
            g = rs_geno[rs]
            val = g >= 0
            if val.mean() < 0.95:
                continue
            af_g = float(g[val].mean() / 2.0)
            af_r = float(chr_clmpur_af[ch][bp])
            if 0.42 <= af_r <= 0.58:
                continue
            d_same = abs(af_g - af_r)
            d_flip = abs((1.0 - af_g) - af_r)
            if d_same <= 0.12 and d_flip >= d_same + 0.08:
                aligned_g.append(g)
            elif d_flip <= 0.12 and d_same >= d_flip + 0.08:
                aligned_g.append(np.where(g >= 0, 2 - g, -1))
            else:
                continue
            aligned_h.append(int(hap[pos_to_i[bp]]))
            aligned_ref_af.append(af_r)

        gmat = np.vstack(aligned_g)
        hvec = np.array(aligned_h, dtype=np.int8)
        ref_af = np.array(aligned_ref_af, dtype=float)
        gse_af = np.maximum(gmat, 0).sum(axis=1) / np.maximum((gmat >= 0).sum(axis=1) * 2, 1)
        r_gse = float(np.corrcoef(gse_af, ref_af)[0, 1])
        assert r_gse >= 0.98, f"GSE polarity check failed on {lid}: r={r_gse}"

        opp = (((hvec[:, None] == 0) & (gmat == 2)) | ((hvec[:, None] == 1) & (gmat == 0))).sum(axis=0)
        called = (gmat >= 0).sum(axis=0)
        ord_s = np.argsort(opp)
        print(f"  [{lid:22s}] n_snps={len(aligned_g):4d}, r_CLMPUR={r_gse:.4f} | <=1 opp: {int((opp<=1).sum())}/100 | "
              f"top5: {[(sample_ids[k], sample_pops[k].replace('GSE_',''), int(opp[k])) for k in ord_s[:5]]}")
        for rk in range(10):
            k = int(ord_s[rk])
            gse_rows.append({
                "locus_id": lid, "n_gse_snps": len(aligned_g), "af_corr_clmpur": round(r_gse, 4),
                "rank": rk + 1, "sample_id": sample_ids[k], "pop": sample_pops[k],
                "opp_hom": int(opp[k]), "n_called": int(called[k]),
            })

    pd.DataFrame(gse_rows).to_csv(out_dir / "gse21248_locus_screen.tsv", sep="\t", index=False)
    gse_gz.unlink(missing_ok=True)
    gpl_txt.unlink(missing_ok=True)


def run_interior_and_extra_checks(out_dir: Path):
    print("\n=== 2. DEEP CHECKS ON L3 (I13870 Erfurt & HG02236 IBS), L4 (ROQ4, Morocco_Jew_12, HG01528 IBS), L1 (I14739 Erfurt) ===")
    kg_meta = pd.read_csv(KG_META, sep="\t" if "\t" in open(KG_META).readline() else ",")
    pop_map = dict(zip(kg_meta["sample"].astype(str), kg_meta["pop"].astype(str)))
    bim = pd.read_csv(f"{KH_PREF}.bim", sep="\t", header=None, names=["chr", "rs", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(f"{KH_PREF}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])
    kh_meta = pd.read_csv(KH_META, sep="\t")
    meta_by_vcf = dict(zip(kh_meta["vcf_id"].astype(str), kh_meta["orig_id"].astype(str)))
    kh_orig = np.array([meta_by_vcf.get(s, s) for s in fam["iid"].astype(str)])

    extra_rows = []

    def check_locus(lid, chrom, lo, hi, target_id, target_h, te_names, kg_extra, beh_extra):
        with h5py.File(KG_DIR / f"chr{chrom}.hdf5", "r") as f:
            pos = f["variants/POS"][:]
            mp = f["variants/MAP"][:]
            cm = mp * (100.0 if np.nanmax(mp) < 10.0 else 1.0)
            ref = np.array([dec(x) for x in f["variants/REF"][:]])
            alt = np.array([dec(x[0]) for x in f["variants/ALT"][:]])
            samps = np.array([dec(x) for x in f["samples"][:]])
            w_m = (pos >= lo - 5_000_000) & (pos <= hi + 5_000_000)
            w_idx = np.flatnonzero(w_m)
            gt_w = f["calldata/GT"][w_idx, :, :]
        w_pos, w_cm, w_ref, w_alt = pos[w_idx], cm[w_idx], ref[w_idx], alt[w_idx]
        p2i = {int(p): i for i, p in enumerate(w_pos)}
        core = (w_pos >= lo) & (w_pos <= hi)
        ti = int(np.where(samps == target_id)[0][0])
        th = gt_w[:, ti, target_h]
        core_cm = float(w_cm[core][-1] - w_cm[core][0])
        print(f"\n--- {lid} (chr{chrom}:{lo:,}-{hi:,}, {core_cm:.2f} cM, n_1KG={int(core.sum())}) ---")

        # Check extra 1000G phased carriers (exact unbroken 0-diff / <=1% diff span)
        for sid in kg_extra:
            si = int(np.where(samps == sid)[0][0])
            for hk in (0, 1):
                d_core = int((gt_w[core, si, hk] != th[core]).sum())
                if d_core < core.sum() * 0.15:
                    # Find exact start/end where diff density stays < 1%
                    neq = (gt_w[:, si, hk] != th)
                    # Longest window with <= 2 diffs overlapping core
                    pts = np.concatenate([[-1], np.flatnonzero(neq), [len(w_pos)]])
                    best = (0.0, 0, 0, 0)
                    for k in range(len(pts) - 3):
                        a, b = int(pts[k] + 1), int(pts[k + 3] - 1)
                        if b - a < 50: continue
                        if w_pos[b] >= lo and w_pos[a] <= hi:
                            lcm = float(w_cm[b] - w_cm[a])
                            if lcm > best[0]:
                                best = (lcm, int(w_pos[a]), int(w_pos[b]), int(b - a + 1))
                    print(f"  1000G {sid} ({pop_map.get(sid)}) hap{hk}: core_diffs={d_core}/{int(core.sum())} | "
                          f"<=2diff_span={best[0]:.2f} cM ({best[1]:,}-{best[2]:,}, {best[3]} SNPs)")
                    extra_rows.append({"locus_id": lid, "entity_type": "1000G_phased", "entity_id": f"{sid}_hap{hk}",
                                       "pop": pop_map.get(sid), "core_conflicts": d_core, "core_n": int(core.sum()),
                                       "unbroken_cm": round(best[0], 2), "span_bp": f"{best[1]}-{best[2]}"})

        # Check extra ancibd_h5 medieval genomes (e.g., I13870.AG, I14739.AG, ROQ2, ROQ3, ROQ4)
        with h5py.File(TE_DIR / f"ch{chrom}.h5", "r") as f:
            tpos = f["variants/POS"][:]
            tsamps = np.array([dec(x) for x in f["samples"][:]])
            tm = (tpos >= lo - 5_000_000) & (tpos <= hi + 5_000_000)
            tidx = np.flatnonzero(tm)
            tgp = f["calldata/GP"][tidx, :, :]
            tpos_s = tpos[tidx]
        gp_w = np.full((len(w_pos), len(tsamps), 3), np.nan, dtype=np.float32)
        for j, p in enumerate(tpos_s):
            i = p2i.get(int(p))
            if i is not None:
                gp_w[i] = tgp[j]

        for tnm in te_names:
            hits = np.where(tsamps == tnm)[0]
            if not len(hits):
                continue
            j = int(hits[0])
            gp = gp_w[:, j, :]
            hom = np.isfinite(gp[:, 0]) & ((gp[:, 0] >= 0.99) | (gp[:, 2] >= 0.99))
            al = np.where(gp[:, 2] >= 0.99, 1, 0)
            opp_c = int((th[core & hom] != al[core & hom]).sum())
            n_hc = int((core & hom).sum())
            # Longest 0-opp span overlapping core
            ih = np.flatnonzero(hom)
            op = th[ih] != al[ih]
            cuts = np.concatenate([[0], np.flatnonzero(op) + 1, [len(ih)]])
            best = (0.0, 0, 0, 0)
            for a_c, b_c in zip(cuts[:-1], cuts[1:]):
                if b_c - a_c < 10: continue
                plo, phi = int(w_pos[ih[a_c]]), int(w_pos[ih[b_c - 1]])
                if phi >= lo and plo <= hi:
                    lcm = float(w_cm[ih[b_c - 1]] - w_cm[ih[a_c]])
                    if lcm > best[0]:
                        best = (lcm, plo, phi, int(b_c - a_c))
            print(f"  Medieval GP>=0.99 {tnm:14s}: core_opp={opp_c}/{n_hc} | 0opp_span={best[0]:.2f} cM ({best[1]:,}-{best[2]:,}, {best[3]} hom SNPs)")
            extra_rows.append({"locus_id": lid, "entity_type": "Medieval_GP99", "entity_id": tnm,
                               "pop": "Medieval", "core_conflicts": opp_c, "core_n": n_hc,
                               "unbroken_cm": round(best[0], 2), "span_bp": f"{best[1]}-{best[2]}"})

        # Check extra Behar carriers (e.g., sephardic6tur, sephardic10tur, Morocco_Jew_12)
        bim_w = bim[(bim["chr"] == chrom) & (bim["bp"] >= lo - 5_000_000) & (bim["bp"] <= hi + 5_000_000)]
        kh_raw = read_plink_bed_subset(Path(f"{KH_PREF}.bed"), len(fam), bim_w.index.to_numpy())
        kh_w = np.full((len(w_pos), len(fam)), -1, dtype=np.int8)
        for k, (_, row) in enumerate(bim_w.iterrows()):
            i = p2i.get(int(row["bp"]))
            if i is None: continue
            a1, a2 = str(row["a1"]), str(row["a2"])
            r_b, a_b = w_ref[i], w_alt[i]
            if (a1, a2) in AMBIG or (r_b, a_b) in AMBIG: continue
            g = kh_raw[k]
            if (a1 == a_b and a2 == r_b) or (COMP.get(a1) == a_b and COMP.get(a2) == r_b):
                kh_w[i] = g
            elif (a1 == r_b and a2 == a_b) or (COMP.get(a1) == r_b and COMP.get(a2) == a_b):
                kh_w[i] = np.where(g >= 0, 2 - g, -1)
        kh_v = (kh_w >= 0).sum(axis=1) > (len(fam) * 0.9)
        for bnm in beh_extra:
            bi = int(np.where(kh_orig == bnm)[0][0])
            gb = kh_w[:, bi]
            hom = kh_v & ((gb == 0) | (gb == 2))
            al = np.where(gb == 2, 1, 0)
            opp_c = int((th[core & hom] != al[core & hom]).sum())
            n_hc = int((core & hom).sum())
            ih = np.flatnonzero(hom)
            op = th[ih] != al[ih]
            cuts = np.concatenate([[0], np.flatnonzero(op) + 1, [len(ih)]])
            best = (0.0, 0, 0, 0)
            for a_c, b_c in zip(cuts[:-1], cuts[1:]):
                if b_c - a_c < 5: continue
                plo, phi = int(w_pos[ih[a_c]]), int(w_pos[ih[b_c - 1]])
                if phi >= lo and plo <= hi:
                    lcm = float(w_cm[ih[b_c - 1]] - w_cm[ih[a_c]])
                    if lcm > best[0]:
                        best = (lcm, plo, phi, int(b_c - a_c))
            print(f"  Behar diploid    {bnm:14s}: core_opp={opp_c}/{n_hc} | 0opp_span={best[0]:.2f} cM ({best[1]:,}-{best[2]:,}, {best[3]} hom SNPs)")
            extra_rows.append({"locus_id": lid, "entity_type": "Behar_diploid", "entity_id": bnm,
                               "pop": "Behar", "core_conflicts": opp_c, "core_n": n_hc,
                               "unbroken_cm": round(best[0], 2), "span_bp": f"{best[1]}-{best[2]}"})

    check_locus("L1_chr2q37_interior", 2, 237_577_306, 240_217_115, "HG01191", 0,
                ["ROQ2", "ROQ4", "I14739.AG"], [], ["ItalyJew7", "Morocco_Jew_14", "Morocco_Jew_6"])
    check_locus("L3_chr3q11_interior", 3, 93_973_213, 103_300_000, "HG01979", 1,
                ["ROQ2", "I13870.AG", "I14737.AG"], ["HG02236", "HG01271"], ["sephardic6tur"])
    check_locus("L4_chr7q31_interior", 7, 123_000_000, 130_500_000, "HG01136", 1,
                ["ROQ3", "ROQ4"], ["HG01528"], ["sephardic10tur", "Morocco_Jew_12"])
    check_locus("L2_chr1q31_overlap", 1, 192_912_108, 194_571_756, "HG01174", 1,
                ["ROQ2", "ROQ13", "ROQ4"], ["HG01070", "HG01365"], [])

    pd.DataFrame(extra_rows).to_csv(out_dir / "loci_extended_carriers.tsv", sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()
    run_gse21248(args.out_dir, args.work_dir)
    run_interior_and_extra_checks(args.out_dir)


if __name__ == "__main__":
    main()
