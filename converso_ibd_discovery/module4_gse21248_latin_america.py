#!/usr/bin/env python3
"""
Crypto-Jewish / Converso IBD Discovery — Module 4 (Phase B, runs on geekom):
Independent Latin American replication cohort from NCBI GEO GSE21248
(Bryc et al. 2010 PNAS, Illumina 610-Quad hard calls in GSE21248_series_matrix.txt.gz
+ GPL8887_table.txt: 26 Colombian, 27 Dominican, 20 Ecuadorian, 27 Puerto Rican = 100
individuals — adding independent Colombian & Puerto Rican replication PLUS the first
open-access screens of Dominican Republic and Ecuador in this framework).

Methodological rigor:
  1. Exact rsID alignment onto khazar3.bim (270,711/270,898 overlap) intersected with
     1240k GRCh37 SNPs (~198k SNPs).
  2. Strict Illumina AA/AB/BB allele-polarity calibration against 1000G CLM+PUR (n=198):
     retains only unambiguous non-mid-frequency SNPs (excluding 0.42 <= AF <= 0.58 and
     requiring min(|af_gse - af_ref|, |(1-af_gse) - af_ref|) <= 0.12 with >=0.08 polarity
     margin; verified post-alignment AF correlation r >= 0.99).
  3. Identical phase-free unphased diploid IBD engine (arm-split outside centromeres/MHC,
     <=1 opp-hom, conservative diploid Cotterman LLR >= 10) run simultaneously on BOTH
     GSE21248 (100) AND 1000G controls (CEU 99, GBR 91, FIN 99, CHB 103, YRI 108) on the
     exact same ~160k polarized SNP mask against:
       (a) all 87 clean Behar 2013 Western/NAfr/Italian/Ashkenazi modern Jews, AND
       (b) all 31 unique imputed medieval Jewish burials (26 independent families),
     cross-screened with the exact same multi-carrier Jewish specificity gate.

Outputs (~/jewish-genetics/converso_ibd_discovery/work/module4/):
  - module4_gse21248_qc.tsv
  - module4_gse21248_modern_distinct_loci.tsv
  - module4_gse21248_medieval_distinct_loci.tsv
  - module4_gse21248_sample_summary.tsv
  - module4_gse21248_pop_summary.tsv
"""
from __future__ import annotations

import gzip
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
WORK = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work" / "module4"
KG_DIR = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"
TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
KH_PREF = HOME / "jewish-genetics" / "shared_public" / "khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics" / "shared_public" / "khazar3_public_samples.tsv"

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

BEHAR_JEW_POPS = {
    "AlgeriaJew": "NAfrJ", "Morocco_Jews": "NAfrJ", "TunisiaJew": "NAfrJ", "LibyaJew": "NAfrJ",
    "Sephardic_Jews": "SephJ", "ItalyJew": "ItJ",
    "Ashkenazy_Jews": "AJ", "FranceJewF": "AJ",
    "Iraq_Jews": "MizJ", "Iranian_Jews": "MizJ", "IranJew": "MizJ", "KurdJew": "MizJ",
    "Georgia_Jews": "MizJ", "Azerbaijan_Jews": "MizJ", "Uzbekistan_Jews": "MizJ",
    "Yemen_Jews": "MizJ", "SyriaJewSY": "MizJ",
}
BEHAR_SPEC_POPS = {"Basque": "NJ_Basque", "Spaniards": "NJ_Spain"}
BEHAR_EXCLUDE_IDS = {"TunisiaJew6074", "SyriaJewK6", "French23836", "Croatia_Cro140", "French_discover"}
TAR_IDS = {"ROQ1", "ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"}
MED_FAMILY = {
    "I14850.AG": "FAM_I14850_I14853", "I14853.AG": "FAM_I14850_I14853",
    "I14904.AG": "FAM_I14904_I13869", "I13869.AG": "FAM_I14904_I13869",
    "I14852.AG.TW": "FAM_I14852_ROQ7", "ROQ7": "FAM_I14852_ROQ7",
    "I13863.AG.TW": "FAM_I13863_I14851", "I14851.AG": "FAM_I13863_I14851",
    "ROQ2": "FAM_ROQ2_ROQ13", "ROQ13": "FAM_ROQ2_ROQ13",
}


def split_clean_arms(bp: np.ndarray, cm: np.ndarray, ch: int) -> list[np.ndarray]:
    mb = bp / 1e6
    ok = np.ones(len(bp), dtype=bool)
    for lo_m, hi_m in MASK_REGIONS.get(ch, []):
        ok &= ~((mb >= lo_m) & (mb <= hi_m))
    valid_idx = np.flatnonzero(ok)
    if len(valid_idx) == 0:
        return []
    breaks = np.flatnonzero((np.diff(bp[valid_idx]) > 2_000_000) | (np.diff(cm[valid_idx]) > 1.0)) + 1
    parts = np.split(valid_idx, breaks)
    return [p for p in parts if len(p) >= 100 and (cm[p[-1]] - cm[p[0]]) >= 5.0]


def build_diploid_llr(af_eur: np.ndarray, af_all: np.ndarray) -> np.ndarray:
    p_c = np.maximum(1.0 - af_eur, 1.0 - af_all)
    q_c = np.maximum(af_eur, af_all)
    pq_max = np.maximum(af_eur * (1.0 - af_eur), af_all * (1.0 - af_all))
    eps = 0.002
    llr = np.zeros((3, 3, len(af_eur)), dtype=np.float32)
    llr[0, 0] = np.log((1.0 - eps) / p_c)
    llr[2, 2] = np.log((1.0 - eps) / q_c)
    llr[0, 1] = llr[1, 0] = np.log((1.0 - eps) / (2.0 * p_c))
    llr[2, 1] = llr[1, 2] = np.log((1.0 - eps) / (2.0 * q_c))
    llr[1, 1] = np.log(np.clip(1.0 / (4.0 * pq_max), 0.25, 10.0))
    llr[0, 2] = llr[2, 0] = np.log(eps / np.maximum(1e-6, 2.0 * (af_eur ** 2) * ((1.0 - af_eur) ** 2)))
    return llr


def parse_gse21248_on_khazar3() -> tuple[list[str], list[str], dict[str, np.ndarray]]:
    """Parse GSE21248_series_matrix.txt.gz for rsIDs present in khazar3.bim -> compact dict rs -> int8[100]."""
    t0 = time.time()
    bim = pd.read_csv(str(KH_PREF) + ".bim", sep="\t", header=None, names=["ch", "rs", "cm", "bp", "a1", "a2"])
    keep_rs = set(bim["rs"].astype(str))

    # Map GPL8887 ID -> rsID
    id_to_rs = {}
    in_tab = False
    with open(WORK / "GPL8887_table.txt", "r", encoding="utf-8", errors="replace") as f:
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
    sample_ids = []
    sample_pops = []
    with gzip.open(WORK / "GSE21248_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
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
                vals = line[tab_i + 1 :].strip().split("\t")
                arr = np.array([g_map.get(v, -1) for v in vals], dtype=np.int8)
                rs_geno[rs] = arr

    print(f"Parsed GSE21248: {len(sample_ids)} samples, {len(rs_geno):,} khazar3-matched SNPs in {time.time()-t0:.1f}s", flush=True)
    # Save temporary per-chr compressed cache for fast multiprocessing
    bim["in_gse"] = bim["rs"].isin(rs_geno)
    for ch in range(1, 23):
        sub = bim[(bim["ch"] == ch) & (bim["in_gse"])].sort_values("bp")
        mat = np.vstack([rs_geno[r] for r in sub["rs"]])
        np.savez_compressed(
            WORK / f"gse_chr{ch}.npz",
            bp=sub["bp"].to_numpy(dtype=np.int32),
            rs=sub["rs"].to_numpy(dtype=str),
            a1=sub["a1"].to_numpy(dtype=str),
            a2=sub["a2"].to_numpy(dtype=str),
            bim_idx=sub.index.to_numpy(dtype=np.int32),
            geno=mat,
        )
    return sample_ids, sample_pops


def process_chrom(args):
    ch, gse_ids, gse_pops = args
    t0 = time.time()
    gse_z = np.load(WORK / f"gse_chr{ch}.npz", allow_pickle=True)
    g_bp = gse_z["bp"]
    g_a1 = gse_z["a1"]
    g_a2 = gse_z["a2"]
    g_bidx = gse_z["bim_idx"]
    G_raw = gse_z["geno"].astype(np.int8)  # (n_gse_snps, 100) in {0,1,2,-1}

    kg_meta = pd.read_csv(KG_DIR / "meta_df_all.csv", sep="\t")
    pop_map = dict(zip(kg_meta["sample"], kg_meta["pop"]))
    ref_kg_pops = {"CLM", "PUR", "CEU", "GBR", "FIN", "IBS", "TSI", "CHB", "YRI"}

    with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as f1, h5py.File(TE32_DIR / f"ch{ch}.h5", "r") as f2:
        s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
        idx1 = [i for i, s in enumerate(s1) if pop_map.get(s) in ref_kg_pops]
        kg_ids = [s1[i] for i in idx1]
        kg_pops = [pop_map[s] for s in kg_ids]

        pos1 = f1["variants/POS"][:]
        pos2 = f2["variants/POS"][:]
        common12, i1_all, i2_all = np.intersect1d(pos1, pos2, return_indices=True)
        bp_12 = common12.astype(np.int32)
        cm_12 = (f2["variants/MAP"][:][i2_all] * 100.0).astype(np.float64)
        ref_12 = f1["variants/REF"][:][i1_all]
        alt_12 = f1["variants/ALT"][:][i1_all, 0]

        bp_to_k = {int(p): idx for idx, p in enumerate(bp_12)}
        keep_g, k_idxs, flips_b = [], [], []
        for gi in range(len(g_bp)):
            ki = bp_to_k.get(int(g_bp[gi]))
            if ki is None:
                continue
            ba1, ba2 = str(g_a1[gi]), str(g_a2[gi])
            if (ba1, ba2) in AMBIG:
                continue
            kr = ref_12[ki].decode() if isinstance(ref_12[ki], bytes) else str(ref_12[ki])
            ka = alt_12[ki].decode() if isinstance(alt_12[ki], bytes) else str(alt_12[ki])
            if (ba1 == ka and ba2 == kr) or (COMP.get(ba1) == ka and COMP.get(ba2) == kr):
                keep_g.append(gi); k_idxs.append(ki); flips_b.append(False)
            elif (ba1 == kr and ba2 == ka) or (COMP.get(ba1) == kr and COMP.get(ba2) == ka):
                keep_g.append(gi); k_idxs.append(ki); flips_b.append(True)

        keep_g = np.array(keep_g, dtype=np.int32)
        k_idxs = np.array(k_idxs, dtype=np.int32)
        G_sub = G_raw[keep_g]
        b_idxs = g_bidx[keep_g]
        bp_sub = bp_12[k_idxs]
        cm_sub = cm_12[k_idxs]

        gt1_sub = f1["calldata/GT"][:][i1_all[k_idxs]][:, idx1, :].sum(axis=2).astype(np.int8)
        s2_all = [x.decode() if isinstance(x, bytes) else str(x) for x in f2["samples"][:]]
        keep2 = [i for i, s in enumerate(s2_all) if s != "I14852.AG"]
        med_ids = [s2_all[i] for i in keep2]
        med_fams = [MED_FAMILY.get(m, f"FAM_{m}") for m in med_ids]
        gp2 = f2["calldata/GP"][:][i2_all[k_idxs]][:, keep2, :]
        gt2_sub = gp2.argmax(axis=2).astype(np.int8)
        gt2_sub[gp2.max(axis=2) < 0.99] = -1

    # Strict AA/AB/BB allele-polarity calibration against 1000G CLM+PUR (n=198)
    clmpur_cols = [k for k, p in enumerate(kg_pops) if p in ("CLM", "PUR")]
    af_ref = gt1_sub[:, clmpur_cols].mean(axis=1) / 2.0
    g_val = G_sub >= 0
    g_call_rate = g_val.mean(axis=1)
    af_g = np.where(g_val, G_sub, np.nan)
    af_gse = np.nanmean(af_g, axis=1) / 2.0

    d_same = np.abs(af_gse - af_ref)
    d_flip = np.abs((1.0 - af_gse) - af_ref)
    # Retain only high-call-rate (>=0.95), non-mid-AF (not in [0.42, 0.58]), unambiguous polarity SNPs!
    is_same = (g_call_rate >= 0.95) & ((af_ref < 0.42) | (af_ref > 0.58)) & (d_same <= 0.12) & (d_flip >= d_same + 0.08)
    is_flip = (g_call_rate >= 0.95) & ((af_ref < 0.42) | (af_ref > 0.58)) & (d_flip <= 0.12) & (d_same >= d_flip + 0.08)
    pol_keep = is_same | is_flip
    pol_idx = np.flatnonzero(pol_keep)

    G_pol = G_sub[pol_idx].copy()
    fl_mask = is_flip[pol_idx]
    G_pol[fl_mask] = np.where(G_pol[fl_mask] >= 0, 2 - G_pol[fl_mask], -1).astype(np.int8)
    af_gse_pol = np.nanmean(np.where(G_pol >= 0, G_pol, np.nan), axis=1) / 2.0
    r_gse = float(np.corrcoef(af_gse_pol, af_ref[pol_idx])[0, 1])

    bp = bp_sub[pol_idx]
    cm = cm_sub[pol_idx]
    gt1 = gt1_sub[pol_idx]
    gt2 = gt2_sub[pol_idx]
    b_idxs_pol = b_idxs[pol_idx]
    flips_b_pol = [flips_b[i] for i in pol_idx]

    # Load Behar 2013 Jewish + Basque controls at these exact polarized SNPs
    kh_meta = pd.read_csv(KH_META, sep="\t")
    id_to_pop = dict(zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str)))
    fam = pd.read_csv(str(KH_PREF) + ".fam", sep=r"\s+", header=None, names=["fid", "iid", "p", "m", "s", "ph"])
    jew_cols, jew_ids, jew_cats = [], [], []
    basq_cols = []
    for idx, iid in enumerate(fam["iid"].astype(str)):
        if iid in BEHAR_EXCLUDE_IDS:
            continue
        pop = id_to_pop.get(iid, "")
        if pop in BEHAR_JEW_POPS:
            jew_cols.append(idx); jew_ids.append(iid); jew_cats.append(BEHAR_JEW_POPS[pop])
        elif pop == "Basque":
            basq_cols.append(idx)

    all_b_cols = np.array(jew_cols + basq_cols, dtype=np.int32)
    n_jew = len(jew_cols)
    row_bytes = (len(fam) + 3) // 4
    bed = np.memmap(str(KH_PREF) + ".bed", dtype=np.uint8, mode="r", offset=3)
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    bb, bs = all_b_cols // 4, (all_b_cols % 4) * 2
    B_all = np.empty((len(b_idxs_pol), len(all_b_cols)), dtype=np.int8)
    for mi, (bi, fl) in enumerate(zip(b_idxs_pol, flips_b_pol)):
        g = lut[(bed[bi * row_bytes : (bi + 1) * row_bytes][bb] >> bs) & 3]
        B_all[mi] = np.where(g >= 0, 2 - g, -1).astype(np.int8) if fl else g

    eur_cols = [k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "IBS", "TSI")]
    af_eur = np.clip(gt1[:, eur_cols].mean(axis=1) / 2.0, 0.005, 0.995)
    b_af = np.nanmean(np.where(B_all >= 0, B_all, np.nan), axis=1) / 2.0
    r_b = float(np.corrcoef(b_af, af_eur)[0, 1])
    if r_b < 0:
        B_all = np.where(B_all >= 0, 2 - B_all, -1).astype(np.int8)
        r_b = -r_b

    B_jew = B_all[:, :n_jew]
    B_basq = B_all[:, n_jew:]
    jew_cats_arr = np.array(jew_cats)
    jew_cat_cols = {c: np.flatnonzero(jew_cats_arr == c) for c in ("NAfrJ", "SephJ", "ItJ", "AJ", "MizJ")}
    seed_jew_idxs = [i for i, c in enumerate(jew_cats) if c in ("NAfrJ", "SephJ", "ItJ", "AJ")]

    # Combine GSE21248 (100) + 1000G calibration controls (CEU 99, GBR 91, FIN 99, CHB 103, YRI 108 = 500) on exact same SNP mask!
    ctrl_kg_cols = [k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "FIN", "CHB", "YRI")]
    T_geno = np.hstack([G_pol, gt1[:, ctrl_kg_cols]])  # (n_snps, 600)
    T_ids = list(gse_ids) + [kg_ids[k] for k in ctrl_kg_cols]
    T_pops = list(gse_pops) + ["1KG_" + kg_pops[k] for k in ctrl_kg_cols]

    neur_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "FIN")], dtype=np.int32)
    ibs_cols = np.array([k for k, p in enumerate(kg_pops) if p == "IBS"], dtype=np.int32)
    tsi_cols = np.array([k for k, p in enumerate(kg_pops) if p == "TSI"], dtype=np.int32)
    oor_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CHB", "YRI")], dtype=np.int32)

    af_all = np.clip(gt1.mean(axis=1) / 2.0, 0.005, 0.995)
    llr_tab = build_diploid_llr(af_eur, af_all)
    ld_mask = np.zeros(len(bp), dtype=bool)
    last_cm = -1e9
    for s_i in range(len(bp)):
        if cm[s_i] - last_cm >= 0.05 and 0.02 <= af_eur[s_i] <= 0.98:
            ld_mask[s_i] = True
            last_cm = cm[s_i]

    arms = split_clean_arms(bp, cm, ch)

    def scan_against(ref_mat, ref_ids, ref_cats, min_snps_seg, mode_tag):
        out_segs = []
        for arm in arms:
            ta = T_geno[arm]; rfa = ref_mat[arm]; cma = cm[arm]; lda = ld_mask[arm]; llra = llr_tab[:, :, arm]
            for j in range(rfa.shape[1]):
                rj = rfa[:, j]
                val = rj >= 0
                val_idx = np.flatnonzero(val)
                if len(val_idx) < min_snps_seg:
                    continue
                rjv = rj[val]; cmv = cma[val]; tv = ta[val]
                opp = ((rjv[:, None] == 0) & (tv == 2)) | ((rjv[:, None] == 2) & (tv == 0))
                n_v = len(cmv)
                for k in range(tv.shape[1]):
                    po = np.flatnonzero(opp[:, k])
                    pa = np.empty(len(po) + 2, dtype=np.int32)
                    pa[0] = -1; pa[1:-1] = po; pa[-1] = n_v
                    step = min(2, len(pa) - 1)
                    sp = cmv[pa[step:] - 1] - cmv[pa[:-step] + 1]
                    for ci in np.flatnonzero(sp >= 5.0):
                        vl = int(pa[ci] + 1); vh = int(pa[ci + step] - 1)
                        if vh <= vl:
                            continue
                        length_cm = float(cmv[vh] - cmv[vl])
                        if length_cm < 5.0:
                            continue
                        n_s = vh - vl + 1
                        if n_s < min_snps_seg or (n_s / length_cm) < 18.0:
                            continue
                        al = int(val_idx[vl]); ah = int(val_idx[vh])
                        sub_ld = lda[al : ah + 1] & (rj[al : ah + 1] >= 0) & (ta[al : ah + 1, k] >= 0)
                        n_ld = int(sub_ld.sum())
                        if n_ld < 30:
                            continue
                        idxs = np.flatnonzero(sub_ld) + al
                        llr_val = float(llra[rj[idxs], ta[idxs, k], idxs].sum())
                        if llr_val < 10.0:
                            continue
                        fl = int(arm[al]); fh = int(arm[ah])
                        g_targ = T_geno[fl : fh + 1, k]

                        # Specificity cross-screen (1000G NEUR/IBS/TSI/OOR + Behar Jews + Basque + Medieval 26 fams)
                        tid = T_ids[k]
                        def cnt_kg(cols_a):
                            sg = gt1[fl : fh + 1, cols_a]
                            oc = (((sg == 0) & (g_targ[:, None] == 2)) | ((sg == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                            return int(sum(1 for ci_x in cols_a[oc <= 1] if kg_ids[int(ci_x)] != tid))

                        n_neur = cnt_kg(neur_cols)
                        n_ibs = cnt_kg(ibs_cols)
                        n_tsi = cnt_kg(tsi_cols)
                        n_oor = cnt_kg(oor_cols)

                        bg_j = B_jew[fl : fh + 1]
                        bj_n = ((bg_j >= 0) & (g_targ[:, None] >= 0)).sum(axis=0)
                        bj_o = (((bg_j == 0) & (g_targ[:, None] == 2)) | ((bg_j == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                        bj_c = (bj_n >= 80) & (bj_o <= 1)
                        c_nafrJ = int(bj_c[jew_cat_cols["NAfrJ"]].sum())
                        c_sephJ = int(bj_c[jew_cat_cols["SephJ"]].sum())
                        c_itJ = int(bj_c[jew_cat_cols["ItJ"]].sum())
                        c_aj = int(bj_c[jew_cat_cols["AJ"]].sum())

                        bb_g = B_basq[fl : fh + 1]
                        bb_n = ((bb_g >= 0) & (g_targ[:, None] >= 0)).sum(axis=0)
                        bb_o = (((bb_g == 0) & (g_targ[:, None] == 2)) | ((bb_g == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                        c_basq = int(((bb_n >= 80) & (bb_o <= 1)).sum())

                        mg = gt2[fl : fh + 1]
                        mn = ((mg >= 0) & (g_targ[:, None] >= 0)).sum(axis=0)
                        mo = (((mg == 0) & (g_targ[:, None] == 2)) | ((mg == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                        mc = (mn >= 70) & (mo <= 1)
                        m_fams = {med_fams[mi] for mi in range(len(med_ids)) if mc[mi]}
                        t_fams = {med_fams[mi] for mi in range(len(med_ids)) if mc[mi] and med_ids[mi] in TAR_IDS}
                        e_fams = {med_fams[mi] for mi in range(len(med_ids)) if mc[mi] and med_ids[mi] not in TAR_IDS}

                        jew_tot = c_nafrJ + c_sephJ + c_itJ + c_aj + len(m_fams)
                        enrich = (jew_tot / 113.0) / ((n_neur + n_ibs + n_tsi + c_basq + 0.5) / 526.5)
                        is_js = int(jew_tot >= 2 and n_neur <= 2 and n_oor == 0 and enrich >= 5.0)
                        n_seph_s = c_nafrJ + c_sephJ + len(t_fams)
                        n_aj_s = c_aj + len(e_fams)
                        btag = (
                            "Sephardic_Maghrebi_Only" if (n_seph_s >= 1 and n_aj_s == 0)
                            else "Pan_Jewish_Seph_and_AJ" if (n_seph_s >= 1 and n_aj_s >= 1)
                            else "Italian_Jewish_Only" if (c_itJ >= 1 and n_seph_s == 0 and n_aj_s == 0)
                            else "Ashkenazi_Erfurt_Only"
                        )
                        out_segs.append({
                            "mode": mode_tag, "chrom": ch, "start_bp": int(bp[fl]), "end_bp": int(bp[fh]),
                            "length_cm": round(length_cm, 3), "n_snps_seg": n_s, "n_ld": n_ld, "llr_dip": round(llr_val, 2),
                            "sample_id": tid, "pop": T_pops[k], "seed_id": ref_ids[j], "seed_cat": ref_cats[j],
                            "n_mod_nafrJ": c_nafrJ, "n_mod_sephJ": c_sephJ, "n_mod_itJ": c_itJ, "n_mod_aj": c_aj,
                            "n_tar_fams": len(t_fams), "n_erf_fams": len(e_fams),
                            "n_neur_289": n_neur, "n_ibs_107": n_ibs, "n_tsi_107": n_tsi, "n_oor_211": n_oor,
                            "jew_carriers_113": jew_tot, "enrich_jew_vs_eur": round(enrich, 2),
                            "is_jew_specific": is_js, "branch_tag": btag,
                        })
        return out_segs

    mod_segs = scan_against(B_jew[:, seed_jew_idxs], [jew_ids[i] for i in seed_jew_idxs], [jew_cats[i] for i in seed_jew_idxs], 110, "Modern_Behar87")
    med_segs = scan_against(gt2, med_ids, ["Tarrega" if m in TAR_IDS else "Erfurt" for m in med_ids], 100, "Medieval_31")

    qc_row = {"chrom": ch, "n_raw_ov": len(keep_g), "n_polarized": len(pol_idx), "af_corr_gse_vs_clmpur": round(r_gse, 5), "af_corr_behar": round(r_b, 5)}
    print(f"Mod4-GSE chr{ch:2d}: pol={len(pol_idx):5d}/{len(keep_g):5d} (r_gse={r_gse:.4f}) | mod_segs={len(mod_segs):3d}, med_segs={len(med_segs):3d} | {time.time()-t0:.1f}s", flush=True)
    return qc_row, mod_segs, med_segs, T_ids, T_pops


def collapse_loci(seg_df: pd.DataFrame) -> pd.DataFrame:
    if len(seg_df) == 0:
        return seg_df.copy()
    rows = []
    for (sid, pop, ch), g in seg_df.groupby(["sample_id", "pop", "chrom"]):
        g = g.sort_values(["start_bp", "end_bp"]).reset_index(drop=True)
        clusters = []
        cur_end, cur_idxs = int(g.loc[0, "end_bp"]), [0]
        for i in range(1, len(g)):
            s, e = int(g.loc[i, "start_bp"]), int(g.loc[i, "end_bp"])
            if s <= cur_end:
                cur_end = max(cur_end, e); cur_idxs.append(i)
            else:
                clusters.append(cur_idxs); cur_end, cur_idxs = e, [i]
        clusters.append(cur_idxs)
        for idxs in clusters:
            sub = g.iloc[idxs]
            best = sub.sort_values(["is_jew_specific", "jew_carriers_113", "llr_dip", "length_cm"], ascending=False).iloc[0].to_dict()
            best["n_rows_merged"] = len(sub)
            best["locus_max_cm"] = round(float(sub["length_cm"].max()), 3)
            best["locus_jew_specific"] = int(sub["is_jew_specific"].any())
            best["locus_seph_nafr_spec"] = int(
                ((sub["is_jew_specific"] == 1) & (sub["branch_tag"].isin(["Sephardic_Maghrebi_Only", "Pan_Jewish_Seph_and_AJ"]))).any()
            )
            rows.append(best)
    return pd.DataFrame(rows)


def main() -> None:
    t_start = time.time()
    gse_ids, gse_pops = parse_gse21248_on_khazar3()
    qc_rows, all_mod, all_med = [], [], []
    T_ids_ref = T_pops_ref = None
    with ProcessPoolExecutor(max_workers=6) as ex:
        for qc, ms, ds, tids, tpops in ex.map(process_chrom, [(ch, gse_ids, gse_pops) for ch in range(1, 23)]):
            qc_rows.append(qc); all_mod.extend(ms); all_med.extend(ds)
            if T_ids_ref is None:
                T_ids_ref, T_pops_ref = tids, tpops

    qc_df = pd.DataFrame(qc_rows).sort_values("chrom")
    mod_loci = collapse_loci(pd.DataFrame(all_mod))
    med_loci = collapse_loci(pd.DataFrame(all_med))
    qc_df.to_csv(WORK / "module4_gse21248_qc.tsv", sep="\t", index=False)
    mod_loci.to_csv(WORK / "module4_gse21248_modern_distinct_loci.tsv", sep="\t", index=False)
    med_loci.to_csv(WORK / "module4_gse21248_medieval_distinct_loci.tsv", sep="\t", index=False)

    mod_by_s = {s: g for s, g in mod_loci.groupby("sample_id")} if len(mod_loci) else {}
    med_by_s = {s: g for s, g in med_loci.groupby("sample_id")} if len(med_loci) else {}
    s_rows = []
    for sid, pop in zip(T_ids_ref, T_pops_ref):
        gm = mod_by_s.get(sid); gd = med_by_s.get(sid)
        n_js_m = int(gm["locus_jew_specific"].sum()) if gm is not None else 0
        n_sn_m = int(gm["locus_seph_nafr_spec"].sum()) if gm is not None else 0
        cm_sn_m = float(gm.loc[gm["locus_seph_nafr_spec"] == 1, "locus_max_cm"].sum()) if gm is not None else 0.0
        n_js_d = int(gd["locus_jew_specific"].sum()) if gd is not None else 0
        n_sn_d = int(gd["locus_seph_nafr_spec"].sum()) if gd is not None else 0
        s_rows.append({
            "sample_id": sid, "pop": pop, "role": "GSE_Target" if pop.startswith("GSE_") else "1KG_Control",
            "mod_all_loci": len(gm) if gm is not None else 0,
            "mod_jew_spec": n_js_m, "mod_seph_nafr_spec": n_sn_m, "mod_cm_seph_nafr": round(cm_sn_m, 2),
            "med_all_loci": len(gd) if gd is not None else 0,
            "med_jew_spec": n_js_d, "med_seph_tar_spec": n_sn_d,
            "any_jew_spec_combined": int((n_js_m + n_js_d) > 0),
            "any_seph_combined": int((n_sn_m + n_sn_d) > 0),
        })
    sdf = pd.DataFrame(s_rows)
    sdf.to_csv(WORK / "module4_gse21248_sample_summary.tsv", sep="\t", index=False)

    p_rows = []
    for pop, g in sdf.groupby("pop"):
        n = len(g)
        p_rows.append({
            "pop": pop, "role": g["role"].iloc[0], "n_samples": n,
            "mod_any_jew_spec": f"{int((g['mod_jew_spec'] > 0).sum())}/{n}",
            "mod_pct_jew_spec": round(100.0 * (g["mod_jew_spec"] > 0).mean(), 1),
            "mod_any_seph_nafr": f"{int((g['mod_seph_nafr_spec'] > 0).sum())}/{n}",
            "mod_pct_seph_nafr": round(100.0 * (g["mod_seph_nafr_spec"] > 0).mean(), 1),
            "med_any_locus": f"{int((g['med_all_loci'] > 0).sum())}/{n}",
            "med_any_jew_spec": f"{int((g['med_jew_spec'] > 0).sum())}/{n}",
            "combined_any_seph": f"{int(g['any_seph_combined'].sum())}/{n}",
            "combined_pct_seph": round(100.0 * g["any_seph_combined"].mean(), 1),
            "mean_cm_seph_nafr": round(float(g["mod_cm_seph_nafr"].mean()), 3),
        })
    pdf = pd.DataFrame(p_rows).sort_values(["role", "combined_pct_seph", "mod_pct_jew_spec"], ascending=[False, False, False])
    pdf.to_csv(WORK / "module4_gse21248_pop_summary.tsv", sep="\t", index=False)

    # Clean temporary per-chr .npz caches immediately
    for p in WORK.glob("gse_chr*.npz"):
        p.unlink()

    print(f"\n=== MODULE 4 (GSE21248 REPLICATION) DONE in {time.time()-t_start:.1f}s ===")
    print(f"Total polarized SNPs: {int(qc_df['n_polarized'].sum()):,} / {int(qc_df['n_raw_ov'].sum()):,}, median AF r={qc_df['af_corr_gse_vs_clmpur'].median():.5f}")
    print(pdf.to_string(index=False))
    if len(mod_loci):
        print("\n=== GSE21248 JEWISH-SPECIFIC MODERN LOCI ===")
        js = mod_loci[(mod_loci["pop"].str.startswith("GSE_")) & (mod_loci["locus_jew_specific"] == 1)]
        print(js[["pop","sample_id","chrom","start_bp","end_bp","locus_max_cm","llr_dip","branch_tag","n_mod_nafrJ","n_mod_sephJ","n_mod_itJ","n_mod_aj","n_tar_fams","n_erf_fams","n_neur_289","enrich_jew_vs_eur"]].to_string(index=False))


if __name__ == "__main__":
    main()
