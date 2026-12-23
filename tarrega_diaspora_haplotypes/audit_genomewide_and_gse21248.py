#!/usr/bin/env python3
"""Step 3: Genome-wide phased Jewish-IBD audit of focal Latin American carriers
(HG01191, HG01174, HG01070, HG01311, HG01979, HG01136 + recent-AJ benchmark HG00181
and matched IBS/PUR controls) across chr1-22, PLUS targeted GSE21248 replication
check across all candidate loci.

Runs on geekom using strictly public datasets.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
KG_DIR = HOME / "jewish-genetics/shared_public/haproh_ref/1000g1240khdf5/all1240"
KG_META = KG_DIR / "meta_df_all.csv"
ROQ_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/roquetes_11_called.npz"
T1_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/tier1_full.npz"
KH_PREF = HOME / "jewish-genetics/shared_public/khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics/shared_public/khazar3_public_samples.tsv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

MASK_REGIONS = {
    1: [(121.5, 142.5)], 2: [(90.5, 95.3)], 3: [(87.9, 93.9)], 4: [(48.2, 52.7)],
    5: [(46.1, 50.7)], 6: [(25.0, 35.0), (58.7, 63.3)], 7: [(58.0, 61.7)],
    8: [(6.5, 12.5), (43.8, 48.1)], 9: [(47.3, 66.5)], 10: [(38.8, 42.4)],
    11: [(51.6, 55.8)], 12: [(34.8, 38.2)], 13: [(0.0, 19.0)], 14: [(0.0, 19.0)],
    15: [(0.0, 20.5)], 16: [(35.3, 46.5)], 17: [(22.2, 25.3)], 18: [(15.4, 18.5)],
    19: [(24.4, 28.6)], 20: [(26.3, 29.5)], 21: [(0.0, 14.3)], 22: [(0.0, 16.8)],
}

BEHAR_JEW_GROUPS = {
    "Ashkenazi_Jewish": "AJ",
    "Sephardic_Italian_Jewish": "SephItJ",
    "North_African_Jewish": "NAfrJ",
    "Middle_Eastern_Caucasus_Jewish": "MizJ",
}
BEHAR_EXCLUDE_IDS = {"TunisiaJew6074", "SyriaJewK6", "French23836", "Croatia_Cro140", "French_discover"}
EUR_1KG = {"CEU", "GBR", "IBS", "TSI", "FIN"}

FOCAL_SAMPLES = [
    ("HG01191", "PUR", "Focal_chr2"),
    ("HG01174", "PUR", "Focal_chr1a"),
    ("HG01070", "PUR", "Focal_chr1b"),
    ("HG01311", "PUR", "Focal_chr1c"),
    ("HG01979", "PEL", "Focal_chr3"),
    ("HG01136", "CLM", "Focal_chr7"),
    ("HG00181", "FIN", "Benchmark_RecentAJ"),
    # 5 IBS controls and 5 unflagged PUR controls (first 5 in 1000G order not in focal)
    ("HG01500", "IBS", "Control_IBS"),
    ("HG01501", "IBS", "Control_IBS"),
    ("HG01503", "IBS", "Control_IBS"),
    ("HG01504", "IBS", "Control_IBS"),
    ("HG01506", "IBS", "Control_IBS"),
    ("HG00551", "PUR", "Control_PUR"),
    ("HG00553", "PUR", "Control_PUR"),
    ("HG00554", "PUR", "Control_PUR"),
    ("HG00637", "PUR", "Control_PUR"),
    ("HG00638", "PUR", "Control_PUR"),
]


def dec(x) -> str:
    return x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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


def find_hap_vs_dip_segments(opp_bool: np.ndarray, bp: np.ndarray, cm: np.ndarray,
                             min_cm: float = 5.0, min_snps: int = 150, max_opp: int = 1) -> list[tuple[int, int, float, int]]:
    """Find maximal intervals with <= max_opp opposite homozygotes (no gap > 2 Mb or > 1 cM)."""
    # Split by gaps first
    m = len(bp)
    if m < min_snps:
        return []
    breaks = np.flatnonzero((np.diff(bp) > 2_000_000) | (np.diff(cm) > 1.0)) + 1
    parts = np.split(np.arange(m), breaks)
    segs = []
    for part in parts:
        if len(part) < min_snps or (cm[part[-1]] - cm[part[0]]) < min_cm:
            continue
        p_opp = np.flatnonzero(opp_bool[part])
        # Intervals with <= 1 opposite homozygote: between p_opp[k-1]+1 and p_opp[k+1]-1
        # Use sentinel boundaries -1 and len(part)
        pts = np.concatenate([[-1], p_opp, [len(part)]])
        step = max_opp + 1
        for k in range(len(pts) - step):
            a = int(pts[k] + 1)
            b = int(pts[k + step] - 1)
            if b - a + 1 < min_snps:
                continue
            lcm = float(cm[part[b]] - cm[part[a]])
            if lcm >= min_cm:
                n_o = int(opp_bool[part[a:b + 1]].sum())
                segs.append((int(part[a]), int(part[b]), lcm, n_o))
    # Deduplicate overlapping segments for same pair keeping longest
    if not segs:
        return []
    segs.sort(key=lambda x: -x[2])
    kept = []
    for s in segs:
        if all(s[1] < k[0] or s[0] > k[1] for k in kept):
            kept.append(s)
    return kept


def run_genomewide_scan(out_dir: Path):
    print("\n==================== PART A: GENOME-WIDE PHASED JEWISH IBD SCAN (chr1-22) ====================")
    t0 = time.time()
    kg_meta = pd.read_csv(KG_META, sep="\t" if "\t" in open(KG_META).readline() else ",")
    kg_pop_map = dict(zip(kg_meta["sample"].astype(str), kg_meta["pop"].astype(str)))

    bim = pd.read_csv(f"{KH_PREF}.bim", sep="\t", header=None, names=["chr", "id", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(f"{KH_PREF}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])
    kh_meta = pd.read_csv(KH_META, sep="\t")
    meta_by_vcf = dict(zip(kh_meta["vcf_id"].astype(str), zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str), kh_meta["broad_group"].astype(str))))
    meta_by_orig = dict(zip(kh_meta["orig_id"].astype(str), zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str), kh_meta["broad_group"].astype(str))))
    kh_orig, kh_pop, kh_grp = [], [], []
    for iid in fam["iid"].astype(str):
        o, p, g = meta_by_vcf.get(iid, meta_by_orig.get(iid, (iid, "UNK", "UNK")))
        kh_orig.append(o); kh_pop.append(p); kh_grp.append(g)
    kh_orig = np.array(kh_orig)
    kh_pop = np.array(kh_pop)
    kh_grp = np.array(kh_grp)

    clean_m = ~np.isin(kh_orig, list(BEHAR_EXCLUDE_IDS))
    kh_jew_idx = np.flatnonzero(clean_m & np.isin(kh_grp, list(BEHAR_JEW_GROUPS.keys())))
    kh_nonjew_idx = np.flatnonzero(clean_m & ~np.isin(kh_grp, list(BEHAR_JEW_GROUPS.keys())) & (kh_pop != "Tartu_GRC_unlabeled"))
    kh_eur_m = np.isin(kh_pop, ["Spaniards", "French", "Basque", "North_Italian", "Tuscan", "Sardinian", "Ashkenazy_Jews", "ItalyJew"])
    print(f"Behar Jewish refs: {len(kh_jew_idx)}, Non-Jewish refs: {len(kh_nonjew_idx)}")

    # Load raw Tarrega + tier1 grid for checking raw ROQ support on any genome-wide hit
    t1 = np.load(T1_NPZ, allow_pickle=True)
    t1_chr = t1["chrom"]
    t1_bp = t1["bp37"]
    roq = np.load(ROQ_NPZ, allow_pickle=True)
    roq_ids = np.array([dec(x) for x in roq["individuals"]])
    roq_geno = roq["merged_geno"]

    seg_rows = []
    # Also track per-sample total Jewish vs non-Jewish matches
    for chrom in range(1, 23):
        with h5py.File(KG_DIR / f"chr{chrom}.hdf5", "r") as f:
            kg_pos = f["variants/POS"][:]
            kg_map = f["variants/MAP"][:]
            kg_ref = np.array([dec(x) for x in f["variants/REF"][:]])
            kg_alt = np.array([dec(x[0]) for x in f["variants/ALT"][:]])
            kg_samps = np.array([dec(x) for x in f["samples"][:]])
            map_scale = 100.0 if np.nanmax(kg_map) < 10.0 else 1.0
            kg_cm = kg_map * map_scale
            kg_pops = np.array([kg_pop_map.get(s, "UNK") for s in kg_samps])
            eur_m = np.isin(kg_pops, list(EUR_1KG))

            # Mask centromeres / MHC / 8p23
            mb = kg_pos / 1e6
            keep = np.ones(len(kg_pos), dtype=bool)
            for lo_m, hi_m in MASK_REGIONS.get(chrom, []):
                keep &= ~((mb >= lo_m) & (mb <= hi_m))

            # Match Behar SNPs on this chromosome
            bim_c = bim[bim["chr"] == chrom]
            pos_to_kgi = {int(p): i for i, p in enumerate(kg_pos) if keep[i]}
            matched_bim_idx = []
            matched_kg_idx = []
            matched_flip = []
            for b_i, row in bim_c.iterrows():
                kgi = pos_to_kgi.get(int(row["bp"]))
                if kgi is None:
                    continue
                a1, a2 = str(row["a1"]), str(row["a2"])
                ref, alt = kg_ref[kgi], kg_alt[kgi]
                if (a1, a2) in AMBIG or (ref, alt) in AMBIG:
                    continue
                if (a1 == alt and a2 == ref) or (COMP.get(a1) == alt and COMP.get(a2) == ref):
                    matched_bim_idx.append(int(b_i)); matched_kg_idx.append(kgi); matched_flip.append(False)
                elif (a1 == ref and a2 == alt) or (COMP.get(a1) == ref and COMP.get(a2) == alt):
                    matched_bim_idx.append(int(b_i)); matched_kg_idx.append(kgi); matched_flip.append(True)

            # Sort by bp
            order = np.argsort([kg_pos[i] for i in matched_kg_idx])
            matched_bim_idx = np.array(matched_bim_idx, dtype=int)[order]
            matched_kg_idx = np.array(matched_kg_idx, dtype=int)[order]
            matched_flip = np.array(matched_flip, dtype=bool)[order]

            # Read 1000G GT at matched_kg_idx ONLY (tiny slice ~10k SNPs per chr!)
            kg_gt_sub = f["calldata/GT"][matched_kg_idx, :, :]  # (M_sub, 2504, 2)

        bp_sub = kg_pos[matched_kg_idx]
        cm_sub = kg_cm[matched_kg_idx]
        # Read Behar at matched_bim_idx
        kh_sub = read_plink_bed_subset(Path(f"{KH_PREF}.bed"), len(fam), matched_bim_idx)
        for k_s in np.flatnonzero(matched_flip):
            g = kh_sub[k_s]
            kh_sub[k_s] = np.where(g >= 0, 2 - g, -1)

        # Quick polarity sanity check on every chromosome
        kg_eur_af = kg_gt_sub[:, eur_m, :].mean(axis=(1, 2))
        kh_eur_af = np.maximum(kh_sub[:, kh_eur_m], 0).sum(axis=1) / np.maximum((kh_sub[:, kh_eur_m] >= 0).sum(axis=1) * 2, 1)
        r_ch = float(np.corrcoef(kg_eur_af, kh_eur_af)[0, 1])
        assert r_ch > 0.95, f"Polarity error on chr{chrom}: r={r_ch}"

        # Raw ROQ aligned to bp_sub (REF_ALREADY: g=2 -> 0 ALT, g=0 -> 1 ALT)
        t1_c_idx = np.flatnonzero(t1_chr == chrom)
        t1_bp_map = {int(t1_bp[gi]): int(gi) for gi in t1_c_idx}
        roq_sub = np.full((len(roq_ids), len(bp_sub)), -1, dtype=np.int8)
        for k_s, bpv in enumerate(bp_sub):
            gi = t1_bp_map.get(int(bpv))
            if gi is not None:
                g = roq_geno[:, gi]
                roq_sub[:, k_s] = np.where(g == 2, 0, np.where(g == 0, 1, -1))
        # Chromosome-wide raw ROQ baseline vs each focal sample
        kh_jew_mat = kh_sub[:, kh_jew_idx]  # (M, N_jew)
        kh_nj_mat = kh_sub[:, kh_nonjew_idx]

        samp_to_idx = {s: i for i, s in enumerate(kg_samps)}
        for sid, spop, srole in FOCAL_SAMPLES:
            si = samp_to_idx[sid]
            for hk in (0, 1):
                hap = kg_gt_sub[:, si, hk]  # (M,)
                # Vectorized opposite homozygotes vs ALL Jewish Behar samples:
                # opp where (hap==0 & g==2) or (hap==1 & g==0)
                opp_mat = ((hap[:, None] == 0) & (kh_jew_mat == 2)) | ((hap[:, None] == 1) & (kh_jew_mat == 0))
                # Find any Jewish sample with >= 5.0 cM segment (<= 1 opp)
                # Fast prefilter: scan each Jewish ref
                raw_hits = []
                for j_loc in range(len(kh_jew_idx)):
                    segs = find_hap_vs_dip_segments(opp_mat[:, j_loc], bp_sub, cm_sub, min_cm=5.0, min_snps=150, max_opp=1)
                    for a, b, lcm, no in segs:
                        raw_hits.append((a, b, lcm, no, int(kh_jew_idx[j_loc])))
                if not raw_hits:
                    continue
                # Collapse overlapping hits on this (sid, hk, chrom) into distinct loci
                raw_hits.sort(key=lambda x: -x[2])
                clusters = []
                for h in raw_hits:
                    placed = False
                    for cl in clusters:
                        if not (h[1] < cl[0][0] or h[0] > cl[0][1]):
                            cl.append(h); placed = True; break
                    if not placed:
                        clusters.append([h])
                for cl in clusters:
                    a, b, lcm, no, best_ji = cl[0]
                    sl = slice(a, b + 1)
                    n_s = b - a + 1
                    # Count Jewish carriers (<= 1 opp), Non-Jewish Behar carriers (<= 1 opp), and 1000G phased carriers (<= 1% diffs, excl self)
                    h_sl = hap[sl]
                    opp_j = (((h_sl[:, None] == 0) & (kh_jew_mat[sl] == 2)) | ((h_sl[:, None] == 1) & (kh_jew_mat[sl] == 0))).sum(axis=0)
                    opp_nj = (((h_sl[:, None] == 0) & (kh_nj_mat[sl] == 2)) | ((h_sl[:, None] == 1) & (kh_nj_mat[sl] == 0))).sum(axis=0)
                    n_jew_c = int((opp_j <= 1).sum())
                    n_nj_c = int((opp_nj <= 1).sum())
                    min_nj_opp = int(opp_nj.min())
                    # Breakdown of Jewish groups carrying <=1 opp
                    jew_c_idx = kh_jew_idx[opp_j <= 1]
                    j_cats = Counter(BEHAR_JEW_GROUPS[kh_grp[x]] for x in jew_c_idx)
                    j_ids = [kh_orig[x] for x in jew_c_idx[:6]]

                    # 1000G phased specificity on this exact Behar-aligned slice
                    d_kg = (kg_gt_sub[sl, :, :] != h_sl[:, None, None]).sum(axis=0)
                    d_kg[si, hk] = 999999
                    d_flat = d_kg.ravel()
                    thr1 = max(2, int(round(0.01 * n_s)))
                    n_kg_1pct = int((d_flat <= thr1).sum())
                    min_kg_d = int(d_flat.min())

                    # Raw ROQ best match on this exact slice (relative to chrom baseline)
                    best_roq = ("NA", 1.0, 0)
                    for ri, rnm in enumerate(roq_ids):
                        m_bg = roq_sub[ri] >= 0
                        m_sl = roq_sub[ri, sl] >= 0
                        if m_sl.sum() < 40 or m_bg.sum() < 200:
                            continue
                        bg_r = float((roq_sub[ri, m_bg] != hap[m_bg]).mean())
                        sl_r = float((roq_sub[ri, sl][m_sl] != h_sl[m_sl]).mean())
                        rat = sl_r / max(bg_r, 1e-4)
                        if rat < best_roq[1]:
                            best_roq = (rnm, rat, int(m_sl.sum()))

                    seg_rows.append({
                        "sample_id": sid, "pop": spop, "role": srole, "chrom": chrom,
                        "hap": f"hap{hk}", "start_bp": int(bp_sub[a]), "end_bp": int(bp_sub[b]),
                        "length_cm": round(lcm, 3), "n_behar_snps": n_s, "seed_opp": no,
                        "seed_jew_id": kh_orig[best_ji], "seed_jew_pop": kh_pop[best_ji],
                        "seed_jew_cat": BEHAR_JEW_GROUPS[kh_grp[best_ji]],
                        "n_jew_le1": n_jew_c, "n_nj_le1": n_nj_c, "min_nj_opp": min_nj_opp,
                        "n_1kg_1pct": n_kg_1pct, "min_1kg_diffs": min_kg_d,
                        "jew_cats": ",".join(f"{k}:{v}" for k, v in sorted(j_cats.items())),
                        "top_jew_ids": ",".join(j_ids),
                        "best_raw_roq": best_roq[0], "best_raw_roq_ratio": round(best_roq[1], 3),
                        "best_raw_roq_n": best_roq[2],
                        "is_rare_jew_specific": int((n_nj_c <= 2) and (n_kg_1pct <= 5)),
                        "is_strict_rare_jew": int((n_nj_c == 0) and (n_kg_1pct <= 2)),
                    })

        if chrom % 5 == 0 or chrom == 22:
            print(f"  Completed chr1..{chrom} ({time.time()-t0:.1f}s, {len(seg_rows)} phased >=5cM Jewish segments so far)")

    seg_df = pd.DataFrame(seg_rows)
    seg_df.to_csv(out_dir / "genomewide_phased_jewish_segments.tsv", sep="\t", index=False)

    # Summarize per sample
    sum_rows = []
    for sid, spop, srole in FOCAL_SAMPLES:
        sub = seg_df[seg_df["sample_id"] == sid] if len(seg_df) else pd.DataFrame()
        rare = sub[sub["is_rare_jew_specific"] == 1] if len(sub) else pd.DataFrame()
        strict = sub[sub["is_strict_rare_jew"] == 1] if len(sub) else pd.DataFrame()
        # Separate Seph/NAfr/It vs AJ-only
        seph_strict = strict[strict["jew_cats"].str.contains("NAfrJ|SephItJ", regex=True)] if len(strict) else pd.DataFrame()
        aj_strict = strict[strict["jew_cats"].str.contains("AJ") & ~strict["jew_cats"].str.contains("NAfrJ|SephItJ", regex=True)] if len(strict) else pd.DataFrame()
        sum_rows.append({
            "sample_id": sid, "pop": spop, "role": srole,
            "n_all_jew_ge5cm": len(sub),
            "cm_all_jew_ge5cm": round(float(sub["length_cm"].sum()), 2) if len(sub) else 0.0,
            "n_rare_jew_spec": len(rare),
            "cm_rare_jew_spec": round(float(rare["length_cm"].sum()), 2) if len(rare) else 0.0,
            "n_strict_rare_jew": len(strict),
            "cm_strict_rare_jew": round(float(strict["length_cm"].sum()), 2) if len(strict) else 0.0,
            "n_strict_seph_nafr_it": len(seph_strict),
            "n_strict_aj_only": len(aj_strict),
            "strict_chroms": ",".join(f"chr{c}({l:.1f}cM)" for c, l in zip(strict["chrom"], strict["length_cm"])) if len(strict) else "none",
        })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(out_dir / "genomewide_carrier_summary.tsv", sep="\t", index=False)
    print("\n=== GENOME-WIDE PHASED SUMMARY ===")
    print(sum_df.to_string(index=False))


def run_gse21248_check(out_dir: Path, work_dir: Path):
    print("\n==================== PART B: GSE21248 TARGETED HAPLOTYPE SCREEN ====================")
    gse_gz = work_dir / "GSE21248_series_matrix.txt.gz"
    gpl_txt = work_dir / "GPL8887_table.txt"
    url_gse = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21248/matrix/GSE21248_series_matrix.txt.gz"
    url_gpl = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL8887&targ=self&form=text&view=data"

    if not gse_gz.exists():
        print("Downloading GSE21248_series_matrix.txt.gz (~19.8 MB)...")
        subprocess.run(["curl", "-fsSL", "-o", str(gse_gz), url_gse], check=True)
    if not gpl_txt.exists():
        print("Downloading GPL8887_table.txt (~20.5 MB)...")
        subprocess.run(["curl", "-fsSL", "-o", str(gpl_txt), url_gpl], check=True)

    h_gse = sha256_file(gse_gz)
    h_gpl = sha256_file(gpl_txt)
    print(f"GSE21248 sha256={h_gse} ({gse_gz.stat().st_size} bytes)")
    print(f"GPL8887  sha256={h_gpl} ({gpl_txt.stat().st_size} bytes)")

    # Load candidate phased haplotypes saved by Step 2
    haps_z = np.load(work_dir / "candidate_phased_haps.npz", allow_pickle=True)
    loci = sorted(set(k.rsplit("_", 1)[0] for k in haps_z.files))
    bim = pd.read_csv(f"{KH_PREF}.bim", sep="\t", header=None, names=["chr", "rs", "cm", "bp", "a1", "a2"])

    # Collect rsIDs falling inside any candidate locus window
    keep_rs = set()
    locus_bim = {}
    for lid in loci:
        ch = int(haps_z[f"{lid}_chrom"][0])
        pos = haps_z[f"{lid}_pos"]
        lo, hi = int(pos.min()), int(pos.max())
        sub = bim[(bim["chr"] == ch) & (bim["bp"] >= lo) & (bim["bp"] <= hi)]
        locus_bim[lid] = sub
        keep_rs.update(sub["rs"].astype(str))
    print(f"Total khazar3 rsIDs across {len(loci)} candidate loci: {len(keep_rs)}")

    # Parse GPL8887 probe -> rsID + alleles (Top/Bot or A/B orientation checked directly by AF vs 1000G!)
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

    # Also read khazar3 PLINK genotypes at those exact bim SNPs so we verify AB->ALT polarity per-SNP directly using Behar EUR/LatinAF & 1000G CLM/PUR!
    # Wait: in Illumina AA/AB/BB, A/B are alphabetical Illumina Top/Bot allele codes (NOT necessarily REF/ALT!).
    # So we MUST determine per-SNP whether B==ALT or A==ALT by matching GPL8887 alleles OR using 1000G CLM/PUR AF + Behar!
    # Wait: let's read GPL8887 SNP column (e.g. [A/G] -> allele A is first, allele B is second!) AND verify AF r >= 0.98!
    rs_ab_alleles = {}
    in_tab = False
    with open(gpl_txt, "r", encoding="utf-8", errors="replace") as f:
        hdr = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True; hdr = next(f).rstrip("\r\n").split("\t"); continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) >= 6:
                rs = p[3] if p[3] in rs_geno else (p[0] if p[0] in rs_geno else None)
                if rs is not None:
                    # Find column with [X/Y]
                    for col in p:
                        if len(col) == 5 and col[0] == "[" and col[2] == "/" and col[4] == "]":
                            rs_ab_alleles[rs] = (col[1], col[3])
                            break
    print(f"Matched GSE21248: {len(sample_ids)} samples, {len(rs_geno)} SNPs, {len(rs_ab_alleles)} with explicit [A/B] allele tags")

    gse_rows = []
    for lid in loci:
        pos = haps_z[f"{lid}_pos"]
        ref = np.array([dec(x) for x in haps_z[f"{lid}_ref"]])
        alt = np.array([dec(x) for x in haps_z[f"{lid}_alt"]])
        hap = haps_z[f"{lid}_hap"]
        af = haps_z[f"{lid}_af"]
        pos_to_i = {int(p): i for i, p in enumerate(pos)}

        aligned_g = []
        aligned_h = []
        aligned_af = []
        for _, row in locus_bim[lid].iterrows():
            rs = str(row["rs"])
            if rs not in rs_geno or rs not in rs_ab_alleles:
                continue
            i = pos_to_i.get(int(row["bp"]))
            if i is None:
                continue
            al_a, al_b = rs_ab_alleles[rs]
            r_b, a_b = ref[i], alt[i]
            if (al_a, al_b) in AMBIG or (r_b, a_b) in AMBIG:
                continue
            g = rs_geno[rs]  # 0=AA, 1=AB, 2=BB (dosage of B)
            if (al_a == r_b and al_b == a_b) or (COMP.get(al_a) == r_b and COMP.get(al_b) == a_b):
                aligned_g.append(g)
            elif (al_a == a_b and al_b == r_b) or (COMP.get(al_a) == a_b and COMP.get(al_b) == r_b):
                aligned_g.append(np.where(g >= 0, 2 - g, -1))
            else:
                continue
            aligned_h.append(int(hap[i]))
            aligned_af.append(float(af[i]))

        if len(aligned_g) < 30:
            continue
        gmat = np.vstack(aligned_g)  # (M_gse, 100)
        hvec = np.array(aligned_h, dtype=np.int8)
        afvec = np.array(aligned_af, dtype=float)
        gse_af = np.maximum(gmat, 0).sum(axis=1) / np.maximum((gmat >= 0).sum(axis=1) * 2, 1)
        r_gse = float(np.corrcoef(gse_af, afvec)[0, 1])
        assert r_gse > 0.90, f"GSE21248 polarity error on {lid}: r={r_gse}"

        opp = (((hvec[:, None] == 0) & (gmat == 2)) | ((hvec[:, None] == 1) & (gmat == 0))).sum(axis=0)
        called = (gmat >= 0).sum(axis=0)
        ord_s = np.argsort(opp)
        print(f"  [{lid}] GSE21248: n_snps={len(aligned_g)}, AF_r={r_gse:.4f} | <=1 opp: {int((opp<=1).sum())}/100 | "
              f"top3: {[(sample_ids[k], sample_pops[k], int(opp[k])) for k in ord_s[:3]]}")
        for rk in range(10):
            k = int(ord_s[rk])
            gse_rows.append({
                "locus_id": lid, "n_gse_snps": len(aligned_g), "af_corr_r": round(r_gse, 4),
                "rank": rk + 1, "sample_id": sample_ids[k], "pop": sample_pops[k],
                "opp_hom": int(opp[k]), "n_called": int(called[k]),
            })

    pd.DataFrame(gse_rows).to_csv(out_dir / "gse21248_locus_screen.tsv", sep="\t", index=False)
    # Remove temporary 40 MB download files to keep geekom clean
    gse_gz.unlink(missing_ok=True)
    gpl_txt.unlink(missing_ok=True)
    print("Cleaned up temporary GSE21248/GPL8887 downloads.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    run_genomewide_scan(args.out_dir)
    run_gse21248_check(args.out_dir, args.work_dir)


if __name__ == "__main__":
    main()
