#!/usr/bin/env python3
"""
Crypto-Jewish / Converso IBD Discovery — Module 1 (Phase-Free Diploid Engine, runs on geekom):
Strictly phase-free unphased diploid IBD scan of all 1,218 1000 Genomes Phase 3 WGS
genomes on the 1240k GRCh37 grid (targets: CLM 94, PUR 104, MXL 64, PEL 85, IBS 107,
TSI 107; controls: CEU 99, GBR 91, FIN 99, ACB 96, ASW 61, CHB 103, YRI 108) against
all 31 unique imputed medieval Jewish burials (26 independent family blocks: 7 Tarrega
[6 families] + 24 Erfurt [20 families]) plus Stage 4e/4f's 9 verified medieval hubs.

Key methodological safeguards:
  1. Strictly phase-free diploid IBS0 (<=1 opposite homozygote) + conservative LD-thinned
     (>=0.05 cM) diploid Cotterman IBD1 LLR (>=10 at >=5 cM; >=14 at >=8 cM), eliminating
     1000G trio/admixture phasing-switch asymmetry across TSI/GBR/FIN vs. CLM/PUR/IBS.
  2. Explicit chromosome arm splitting at every GRCh37 centromere/MHC/chr8p23 masked
     interval and at any >1.0 cM genetic map gap (zero centromere-spanning segments).
  3. Independent family-block counting (collapsing close kin I14850+I14853, I14904+I13869,
     I14852+ROQ7, I13863+I14851, ROQ2+ROQ13 into 26 medieval family blocks).
  4. Exact unphased diploid cross-screen of every verified >=5 cM locus against:
     - all 26 medieval Jewish families (Tarrega vs. Erfurt),
     - all 146 clean Behar 2013 modern Jewish genomes (NAfrJ, SephJ, ItJ, AJ, MizJ),
     - all 289 1000G Northern Europeans (CEU+GBR+FIN), 107 IBS, 107 TSI, 211 CHB+YRI,
     - Behar non-Jewish Basque (24), Spaniards (12), Maghreb/Arabia (77), Levant (177).

Outputs (~/jewish-genetics/converso_ibd_discovery/work/module1/):
  - module1_1000g_medieval_segments.tsv
  - module1_1000g_distinct_loci.tsv
  - module1_1000g_sample_summary.tsv
  - module1_1000g_pop_summary.tsv
  - module1_1000g_9hub_carriers.tsv
"""
from __future__ import annotations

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
WORK = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work" / "module1"
WORK.mkdir(parents=True, exist_ok=True)

KG_DIR = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"
TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
KH_PREF = HOME / "jewish-genetics" / "shared_public" / "khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics" / "shared_public" / "khazar3_public_samples.tsv"

TARGET_POPS = {"CLM", "PUR", "MXL", "PEL", "IBS", "TSI"}
CTRL_POPS = {"CEU", "GBR", "FIN", "ACB", "ASW", "CHB", "YRI"}
KEEP_POPS = TARGET_POPS | CTRL_POPS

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

TAR_IBE = {"ROQ2", "ROQ3", "ROQ13"}
TAR_WEST = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
ERF_EU = {
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.AG",
    "I14847.AG", "I14897.AG.TW", "I14904.AG", "I13870.AG",
}

# 26 independent medieval family blocks (collapsing 1st-4th degree close kin inside te32)
MED_FAMILY = {
    "I14850.AG": "FAM_I14850_I14853", "I14853.AG": "FAM_I14850_I14853",
    "I14904.AG": "FAM_I14904_I13869", "I13869.AG": "FAM_I14904_I13869",
    "I14852.AG.TW": "FAM_I14852_ROQ7", "ROQ7": "FAM_I14852_ROQ7",
    "I13863.AG.TW": "FAM_I13863_I14851", "I14851.AG": "FAM_I13863_I14851",
    "ROQ2": "FAM_ROQ2_ROQ13", "ROQ13": "FAM_ROQ2_ROQ13",
}

HUBS_9 = [
    ("H_chr4p_A", 4, 8_380_000, 14_900_000, ["I14741.AG.TW", "I14903.AG", "ROQ7"]),
    ("H_chr4p_B", 4, 11_290_000, 15_960_000, ["I14903.AG", "I13861.AG", "ROQ2"]),
    ("H_chr4p_D", 4, 19_840_000, 29_420_000, ["I14851.AG", "ROQ1", "ROQ4"]),
    ("H_chr9_anchor", 9, 82_120_000, 88_700_000, ["I14904.AG", "I13869.AG"]),
    ("H_chr10", 10, 79_258_451, 92_472_343, ["ROQ4", "I13862.AG", "I14738.AG"]),
    ("H_chr12", 12, 83_440_000, 94_190_000, ["I14852.AG.TW", "ROQ4", "ROQ7"]),
    ("H_chr14", 14, 43_930_000, 58_050_000, ["I13863.AG.TW", "ROQ7", "I14851.AG"]),
    ("H_chr18_MEEU", 18, 69_970_000, 72_200_000, ["I13861.AG", "I13865.AG", "I14739.AG", "I14903.AG", "I14897.AG.TW"]),
    ("H_chr22_Erf", 22, 27_970_000, 39_170_000, ["I13862.AG", "I13866.AG", "I14847.AG"]),
]

BEHAR_CLEAN_GROUPS = {
    "AlgeriaJew": "NAfrJ", "Morocco_Jews": "NAfrJ", "TunisiaJew": "NAfrJ", "LibyaJew": "NAfrJ",
    "Sephardic_Jews": "SephJ", "ItalyJew": "ItJ",
    "Ashkenazy_Jews": "AJ", "FranceJewF": "AJ",
    "Iraq_Jews": "MizJ", "Iranian_Jews": "MizJ", "IranJew": "MizJ", "KurdJew": "MizJ",
    "Georgia_Jews": "MizJ", "Azerbaijan_Jews": "MizJ", "Uzbekistan_Jews": "MizJ",
    "Yemen_Jews": "MizJ", "SyriaJewSY": "MizJ",
    "Basque": "NJ_Basque", "Spaniards": "NJ_Spain",
    "Moroccans": "NJ_NAfr", "Mozabite": "NJ_NAfr", "Egyptans": "NJ_NAfr", "Saudis": "NJ_NAfr", "Yemenese": "NJ_NAfr",
    "Palestinian": "NJ_Lev", "Druze": "NJ_Lev", "Bedouin": "NJ_Lev", "Syrians": "NJ_Lev", "Jordanians": "NJ_Lev", "Lebanese": "NJ_Lev",
}
BEHAR_EXCLUDE_IDS = {"TunisiaJew6074", "SyriaJewK6", "French23836", "Croatia_Cro140", "French_discover"}


def med_stratum(mid: str) -> str:
    if mid in TAR_IBE:
        return "Tarrega_Iberian"
    if mid in TAR_WEST:
        return "Tarrega_West"
    if mid in ERF_EU:
        return "Erfurt_EU"
    return "Erfurt_ME"


def split_clean_arms(bp: np.ndarray, cm: np.ndarray, ch: int) -> list[np.ndarray]:
    """Return contiguous index slices strictly outside MASK_REGIONS and split at any >1.0 cM or >2.0 Mb gap."""
    mb = bp / 1e6
    ok = np.ones(len(bp), dtype=bool)
    for lo_m, hi_m in MASK_REGIONS.get(ch, []):
        ok &= ~((mb >= lo_m) & (mb <= hi_m))
    valid_idx = np.flatnonzero(ok)
    if len(valid_idx) == 0:
        return []
    # Split whenever physical jump > 2.0 Mb (covers every masked centromere/MHC) or genetic jump > 1.0 cM
    d_bp = np.diff(bp[valid_idx])
    d_cm = np.diff(cm[valid_idx])
    breaks = np.flatnonzero((d_bp > 2_000_000) | (d_cm > 1.0)) + 1
    parts = np.split(valid_idx, breaks)
    return [p for p in parts if len(p) >= 200 and (cm[p[-1]] - cm[p[0]]) >= 5.0]


def load_behar_chr(ch: int, kg_pos: np.ndarray, kg_ref: np.ndarray, kg_alt: np.ndarray):
    meta = pd.read_csv(KH_META, sep="\t")
    fam = pd.read_csv(str(KH_PREF) + ".fam", sep=r"\s+", header=None, names=["fid", "iid", "p", "m", "s", "ph"])
    id_to_pop = dict(zip(meta["orig_id"].astype(str), meta["fine_pop"].astype(str)))

    keep_cols, keep_cats = [], []
    for idx, iid in enumerate(fam["iid"].astype(str)):
        if iid in BEHAR_EXCLUDE_IDS:
            continue
        cat = BEHAR_CLEAN_GROUPS.get(id_to_pop.get(iid, ""))
        if cat is not None:
            keep_cols.append(idx)
            keep_cats.append(cat)

    bim = pd.read_csv(str(KH_PREF) + ".bim", sep="\t", header=None, names=["ch", "rs", "cm", "bp", "a1", "a2"])
    b_ch = bim[bim["ch"] == ch]
    kg_map = {int(p): i for i, p in enumerate(kg_pos)}

    bim_idxs, kg_idxs, flips = [], [], []
    for b_idx, r in b_ch.iterrows():
        ki = kg_map.get(int(r.bp))
        if ki is None:
            continue
        ba1, ba2 = str(r.a1), str(r.a2)
        if (ba1, ba2) in AMBIG:
            continue
        kr = kg_ref[ki].decode() if isinstance(kg_ref[ki], bytes) else str(kg_ref[ki])
        ka = kg_alt[ki].decode() if isinstance(kg_alt[ki], bytes) else str(kg_alt[ki])
        if (ba1 == ka and ba2 == kr) or (COMP.get(ba1) == ka and COMP.get(ba2) == kr):
            bim_idxs.append(b_idx)
            kg_idxs.append(ki)
            flips.append(False)
        elif (ba1 == kr and ba2 == ka) or (COMP.get(ba1) == kr and COMP.get(ba2) == ka):
            bim_idxs.append(b_idx)
            kg_idxs.append(ki)
            flips.append(True)

    order = np.argsort(kg_idxs)
    bim_idxs = [bim_idxs[o] for o in order]
    kg_idxs = np.array([kg_idxs[o] for o in order], dtype=np.int32)
    flips = [flips[o] for o in order]

    row_bytes = (len(fam) + 3) // 4
    bed = np.memmap(str(KH_PREF) + ".bed", dtype=np.uint8, mode="r", offset=3)
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    kc = np.array(keep_cols, dtype=np.int32)
    b_byte, b_sh = kc // 4, (kc % 4) * 2
    G = np.empty((len(bim_idxs), len(keep_cols)), dtype=np.int8)
    for mi, (bi, fl) in enumerate(zip(bim_idxs, flips)):
        g = lut[(bed[bi * row_bytes : (bi + 1) * row_bytes][b_byte] >> b_sh) & 3]
        G[mi] = np.where(g >= 0, 2 - g, -1).astype(np.int8) if fl else g
    return kg_idxs, G, np.array(keep_cats)


def build_diploid_llr(af_eur: np.ndarray, af_all: np.ndarray) -> np.ndarray:
    """Strictly conservative diploid Cotterman IBD1 log-likelihood ratio table (3x3xN)."""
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


def process_chrom(ch: int):
    t0 = time.time()
    meta = pd.read_csv(KG_DIR / "meta_df_all.csv", sep="\t")
    pop_map = dict(zip(meta["sample"], meta["pop"]))

    with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as f1, h5py.File(TE32_DIR / f"ch{ch}.h5", "r") as f2:
        s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
        idx1 = [i for i, s in enumerate(s1) if pop_map.get(s) in KEEP_POPS]
        kg_ids = [s1[i] for i in idx1]
        kg_pops = [pop_map[s] for s in kg_ids]

        pos1 = f1["variants/POS"][:]
        pos2 = f2["variants/POS"][:]
        common, i1, i2 = np.intersect1d(pos1, pos2, return_indices=True)
        bp = common.astype(np.int32)
        cm = (f2["variants/MAP"][:][i2] * 100.0).astype(np.float64)
        ref = f1["variants/REF"][:][i1]
        alt = f1["variants/ALT"][:][i1, 0]

        gt1_dip = f1["calldata/GT"][:][i1][:, idx1, :].sum(axis=2).astype(np.int8)

        s2_all = [x.decode() if isinstance(x, bytes) else str(x) for x in f2["samples"][:]]
        keep2 = [i for i, s in enumerate(s2_all) if s != "I14852.AG"]
        med_ids = [s2_all[i] for i in keep2]
        med_strata = [med_stratum(m) for m in med_ids]
        med_fams = [MED_FAMILY.get(m, f"FAM_{m}") for m in med_ids]
        gp2 = f2["calldata/GP"][:][i2][:, keep2, :]
        gt2 = gp2.argmax(axis=2).astype(np.int8)
        gt2[gp2.max(axis=2) < 0.99] = -1

    eur_cols = [k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "IBS", "TSI")]
    neur_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "FIN")], dtype=np.int32)
    ibs_cols = np.array([k for k, p in enumerate(kg_pops) if p == "IBS"], dtype=np.int32)
    tsi_cols = np.array([k for k, p in enumerate(kg_pops) if p == "TSI"], dtype=np.int32)
    oor_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CHB", "YRI")], dtype=np.int32)

    af_eur = np.clip(gt1_dip[:, eur_cols].mean(axis=1) / 2.0, 0.005, 0.995)
    af_all = np.clip(gt1_dip.mean(axis=1) / 2.0, 0.005, 0.995)
    llr_tab = build_diploid_llr(af_eur, af_all)

    ld_mask = np.zeros(len(bp), dtype=bool)
    last_cm = -1e9
    for s_i in range(len(bp)):
        if cm[s_i] - last_cm >= 0.05 and 0.02 <= af_eur[s_i] <= 0.98:
            ld_mask[s_i] = True
            last_cm = cm[s_i]

    b_kg_idx, B_geno, B_cats = load_behar_chr(ch, bp, ref, alt)
    b_af = np.nanmean(np.where(B_geno >= 0, B_geno, np.nan), axis=1) / 2.0
    ok_b = np.isfinite(b_af)
    b_corr = float(np.corrcoef(b_af[ok_b], af_eur[b_kg_idx[ok_b]])[0, 1])
    if b_corr < 0:
        B_geno = np.where(B_geno >= 0, 2 - B_geno, -1).astype(np.int8)
        b_af = np.nanmean(np.where(B_geno >= 0, B_geno, np.nan), axis=1) / 2.0
        b_corr = float(np.corrcoef(b_af[ok_b], af_eur[b_kg_idx[ok_b]])[0, 1])
    b_cat_cols = {c: np.flatnonzero(B_cats == c) for c in set(B_cats)}

    arms = split_clean_arms(bp, cm, ch)
    segs = []

    for arm in arms:
        g1a = gt1_dip[arm]
        g2a = gt2[arm]
        cma = cm[arm]
        bpa = bp[arm]
        lda = ld_mask[arm]
        llra = llr_tab[:, :, arm]

        for j, mid in enumerate(med_ids):
            mj = g2a[:, j]
            val = mj >= 0
            val_idx = np.flatnonzero(val)
            if len(val_idx) < 400:
                continue
            mjv = mj[val]
            cmv = cma[val]
            g1v = g1a[val]
            opp = ((mjv[:, None] == 0) & (g1v == 2)) | ((mjv[:, None] == 2) & (g1v == 0))
            n_v = len(cmv)

            for k in range(g1v.shape[1]):
                po = np.flatnonzero(opp[:, k])
                pa = np.empty(len(po) + 2, dtype=np.int32)
                pa[0] = -1
                pa[1:-1] = po
                pa[-1] = n_v
                step = min(2, len(pa) - 1)  # <= 1 opposite homozygote!
                sp = cmv[pa[step:] - 1] - cmv[pa[:-step] + 1]
                cands = np.flatnonzero(sp >= 5.0)
                if len(cands) == 0:
                    continue

                cand_recs = []
                for ci in cands:
                    vl = int(pa[ci] + 1)
                    vh = int(pa[ci + step] - 1)
                    if vh <= vl:
                        continue
                    length_cm = float(cmv[vh] - cmv[vl])
                    if length_cm < 5.0:
                        continue
                    n_snps_seg = vh - vl + 1
                    if n_snps_seg < 400 or (n_snps_seg / length_cm) < 80.0:
                        continue
                    al = int(val_idx[vl])
                    ah = int(val_idx[vh])
                    sub_ld = lda[al : ah + 1] & (mj[al : ah + 1] >= 0)
                    n_ld = int(sub_ld.sum())
                    if n_ld < 40:
                        continue
                    idxs = np.flatnonzero(sub_ld) + al
                    llr_val = float(llra[mj[idxs], g1a[idxs, k], idxs].sum())
                    if llr_val < 10.0:
                        continue
                    n_opp = int(opp[vl : vh + 1, k].sum())
                    cand_recs.append((llr_val, al, ah, length_cm, n_snps_seg, n_opp, n_ld))

                if not cand_recs:
                    continue
                cand_recs.sort(key=lambda x: (-x[0], -(x[2] - x[1])))
                kept = []
                for rec in cand_recs:
                    _, al, ah, *_ = rec
                    if any(not (ah < kl or al > kh) for _, kl, kh, *_ in kept):
                        continue
                    kept.append(rec)

                sid = kg_ids[k]
                spop = kg_pops[k]
                for llr_val, al, ah, length_cm, n_snps_seg, n_opp, n_ld in kept:
                    fl = int(arm[al])
                    fh = int(arm[ah])
                    g_targ = gt1_dip[fl : fh + 1, k]

                    # Cross-screen against all 31 medieval burials (count independent families!)
                    m_seg = gt2[fl : fh + 1]
                    m_called = (m_seg >= 0).sum(axis=0)
                    m_opp = (((m_seg == 0) & (g_targ[:, None] == 2)) | ((m_seg == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                    # Compatible with target if <=1 opp-hom (or <=0.0025 if >1000 SNPs)
                    m_comp = (m_called >= 300) & ((m_opp <= 1) | ((m_called >= 800) & (m_opp / np.maximum(1, m_called) <= 0.0025)))
                    matched_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi]}
                    tar_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi] and med_strata[mi].startswith("Tarrega")}
                    erf_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi] and med_strata[mi].startswith("Erfurt")}
                    n_tar_m = int(sum(m_comp[mi] for mi in range(len(med_ids)) if med_strata[mi].startswith("Tarrega")))
                    n_erf_m = int(sum(m_comp[mi] for mi in range(len(med_ids)) if med_strata[mi].startswith("Erfurt")))
                    n_med_fams = len(matched_fams)

                    # Cross-screen against 1000G unphased controls (strictly identical <=1 opp-hom gate!)
                    def count_kg_dip(cols_arr: np.ndarray, excl: int) -> int:
                        sub_g = gt1_dip[fl : fh + 1, cols_arr]
                        opp_c = (((sub_g == 0) & (g_targ[:, None] == 2)) | ((sub_g == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                        hit_cols = cols_arr[opp_c <= 1]
                        return int(sum(1 for c in hit_cols if int(c) != excl))

                    n_neur = count_kg_dip(neur_cols, k)
                    n_ibs_other = count_kg_dip(ibs_cols, k)
                    n_tsi_other = count_kg_dip(tsi_cols, k)
                    n_oor = count_kg_dip(oor_cols, k)

                    # Cross-screen against Behar 2013 modern Jewish + non-Jewish specificity panels
                    bl = int(np.searchsorted(b_kg_idx, fl, side="left"))
                    br = int(np.searchsorted(b_kg_idx, fh, side="right"))
                    b_ov = br - bl
                    bc = {c: 0 for c in ("NAfrJ", "SephJ", "ItJ", "AJ", "MizJ", "NJ_Basque", "NJ_Spain", "NJ_NAfr", "NJ_Lev")}
                    if b_ov >= 60:
                        gt_b = gt1_dip[b_kg_idx[bl:br], k]
                        bg = B_geno[bl:br]
                        bn = (bg >= 0).sum(axis=0)
                        bo = (((bg == 0) & (gt_b[:, None] == 2)) | ((bg == 2) & (gt_b[:, None] == 0))).sum(axis=0)
                        b_comp = (bn >= 50) & (bo <= 1)
                        for cn in bc:
                            cc = b_cat_cols.get(cn)
                            if cc is not None and len(cc) > 0:
                                bc[cn] = int(b_comp[cc].sum())

                    n_mod_wjew = bc["NAfrJ"] + bc["SephJ"] + bc["ItJ"] + bc["AJ"]
                    n_mod_seph_nafr = bc["NAfrJ"] + bc["SephJ"]
                    # Total independent Jewish carriers: 26 medieval families + 87 modern Western/NAfr/AJ Behar = 113
                    jew_tot = n_med_fams + n_mod_wjew
                    jew_rate = jew_tot / 113.0
                    # Non-Jewish European/Iberian denominator: 289 NEUR + 106 IBS + 107 TSI + 24 Basque = 526
                    nj_eur_tot = n_neur + n_ibs_other + n_tsi_other + bc["NJ_Basque"]
                    nj_eur_rate = (nj_eur_tot + 0.5) / 526.5
                    enrich = jew_rate / nj_eur_rate

                    # Pre-registered strict Jewish-specific multi-carrier cluster gate:
                    # (>=2 independent Jewish carriers across medieval families + modern Jews)
                    # AND (NEUR <= 2/289) AND (OOR == 0) AND (enrich >= 5.0x)
                    is_jew_spec = int(
                        (jew_tot >= 2)
                        and (n_neur <= 2)
                        and (n_oor == 0)
                        and (enrich >= 5.0)
                    )
                    # Converso/Sephardic-linked Jewish-specific: carries Tarrega OR modern NAfr/Sephardic Jew
                    is_seph_tar_spec = int(
                        is_jew_spec == 1
                        and ((len(tar_fams) >= 1) or (n_mod_seph_nafr >= 1))
                    )

                    segs.append({
                        "chrom": ch,
                        "start_bp": int(bp[fl]),
                        "end_bp": int(bp[fh]),
                        "start_cm": round(float(cm[fl]), 3),
                        "end_cm": round(float(cm[fh]), 3),
                        "length_cm": round(length_cm, 3),
                        "n_snps_seg": n_snps_seg,
                        "n_opp_dip": n_opp,
                        "n_ld": n_ld,
                        "llr_dip": round(llr_val, 2),
                        "pass8": int(length_cm >= 8.0 and llr_val >= 14.0),
                        "sample_id": sid,
                        "pop": spop,
                        "med_id": mid,
                        "med_stratum": med_strata[j],
                        "n_med_fams": n_med_fams,
                        "n_tar_fams": len(tar_fams),
                        "n_erf_fams": len(erf_fams),
                        "n_tar_med": n_tar_m,
                        "n_erf_med": n_erf_m,
                        "b_snps_ov": b_ov,
                        "n_mod_nafrJ": bc["NAfrJ"],
                        "n_mod_sephJ": bc["SephJ"],
                        "n_mod_itJ": bc["ItJ"],
                        "n_mod_aj": bc["AJ"],
                        "n_mod_mizJ": bc["MizJ"],
                        "n_neur_289": n_neur,
                        "n_ibs_other": n_ibs_other,
                        "n_tsi_other": n_tsi_other,
                        "n_oor_211": n_oor,
                        "n_nj_basque": bc["NJ_Basque"],
                        "n_nj_nafr": bc["NJ_NAfr"],
                        "n_nj_lev": bc["NJ_Lev"],
                        "jew_carriers_113": jew_tot,
                        "enrich_jew_vs_eur": round(enrich, 2),
                        "is_jew_specific": is_jew_spec,
                        "is_seph_tar_specific": is_seph_tar_spec,
                    })

    # Unphased diploid 9-hub screen across all 1,218 1000G genomes
    hub_hits = []
    med_id_to_col = {m: i for i, m in enumerate(med_ids)}
    for hub_id, hch, hlo, hhi, founders in HUBS_9:
        if hch != ch:
            continue
        idxs_h = np.flatnonzero((bp >= hlo) & (bp <= hhi))
        if len(idxs_h) < 100:
            continue
        f_cols = [med_id_to_col[f] for f in founders if f in med_id_to_col]
        fg = gt2[idxs_h][:, f_cols]
        has_0 = (fg == 0).any(axis=1)
        has_2 = (fg == 2).any(axis=1)
        pin_0 = has_0 & (~has_2)
        pin_1 = has_2 & (~has_0)
        pinned = pin_0 | pin_1
        if pinned.sum() < 100:
            continue
        pin_idx = idxs_h[pinned]
        pin_al = np.where(pin_1[pinned], 1, 0).astype(np.int8)
        cm_pin = cm[pin_idx]
        G_pin = gt1_dip[pin_idx]
        # Diploid incompatibility: pinned=0 & G==2, OR pinned=1 & G==0
        incomp = ((pin_al[:, None] == 0) & (G_pin == 2)) | ((pin_al[:, None] == 1) & (G_pin == 0))
        n_pin = len(pin_idx)
        for k in range(G_pin.shape[1]):
            n_inc = int(incomp[:, k].sum())
            rate = n_inc / n_pin
            po = np.flatnonzero(incomp[:, k])
            pa = np.empty(len(po) + 2, dtype=np.int32)
            pa[0] = -1
            pa[1:-1] = po
            pa[-1] = n_pin
            if len(pa) <= 2:
                max_cm = float(cm_pin[-1] - cm_pin[0])
                max_snps = n_pin
            else:
                sp = cm_pin[pa[2:] - 1] - cm_pin[pa[:-2] + 1]
                bi = int(np.argmax(sp))
                max_cm = float(sp[bi])
                max_snps = int((pa[bi + 2] - 1) - (pa[bi] + 1) + 1)
            if rate <= 0.01 or (max_cm >= 5.0 and max_snps >= 250):
                hub_hits.append({
                    "hub_id": hub_id, "chrom": ch, "sample_id": kg_ids[k], "pop": kg_pops[k],
                    "n_pinned": n_pin, "n_incomp": n_inc, "incomp_rate": round(rate, 5),
                    "max_compat_cm": round(max_cm, 2), "max_compat_snps": max_snps,
                    "hit_class": "full_core" if rate <= 0.01 else "sub_tract_ge5cM",
                })

    print(f"Mod1-Dip chr{ch:2d}: {len(bp):6d} SNPs ({len(arms)} arms, Behar r={b_corr:.4f}) | segs={len(segs):4d} | hubs={len(hub_hits):2d} | {time.time()-t0:.1f}s", flush=True)
    return segs, hub_hits, kg_ids, kg_pops


def collapse_distinct_loci(seg_df: pd.DataFrame) -> pd.DataFrame:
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
                cur_end = max(cur_end, e)
                cur_idxs.append(i)
            else:
                clusters.append(cur_idxs)
                cur_end, cur_idxs = e, [i]
        clusters.append(cur_idxs)
        for idxs in clusters:
            sub = g.iloc[idxs]
            best = sub.sort_values(["is_jew_specific", "jew_carriers_113", "llr_dip", "length_cm"], ascending=False).iloc[0].to_dict()
            best["n_med_rows_merged"] = len(sub)
            best["med_ids_matched"] = ",".join(sorted(set(sub["med_id"])))
            best["any_tar_match"] = int(sub["med_stratum"].str.startswith("Tarrega").any() or best["n_tar_med"] > 0)
            best["any_erf_match"] = int(sub["med_stratum"].str.startswith("Erfurt").any() or best["n_erf_med"] > 0)
            best["locus_max_cm"] = round(float(sub["length_cm"].max()), 3)
            best["locus_pass8"] = int(sub["pass8"].any())
            best["locus_jew_specific"] = int(sub["is_jew_specific"].any())
            best["locus_seph_tar_specific"] = int(sub["is_seph_tar_specific"].any())
            rows.append(best)
    return pd.DataFrame(rows)


def main() -> None:
    t_start = time.time()
    all_segs, all_hubs = [], []
    kg_ids_ref = kg_pops_ref = None
    with ProcessPoolExecutor(max_workers=6) as ex:
        for segs, hubs, kids, kpops in ex.map(process_chrom, range(1, 23)):
            all_segs.extend(segs)
            all_hubs.extend(hubs)
            if kg_ids_ref is None:
                kg_ids_ref, kg_pops_ref = kids, kpops

    seg_df = pd.DataFrame(all_segs)
    hub_df = pd.DataFrame(all_hubs)
    loci_df = collapse_distinct_loci(seg_df)

    seg_df.to_csv(WORK / "module1_1000g_medieval_segments.tsv", sep="\t", index=False)
    loci_df.to_csv(WORK / "module1_1000g_distinct_loci.tsv", sep="\t", index=False)
    hub_df.to_csv(WORK / "module1_1000g_9hub_carriers.tsv", sep="\t", index=False)

    loci_by_s = {sid: g for sid, g in loci_df.groupby("sample_id")} if len(loci_df) else {}
    seg_by_s = {sid: g for sid, g in seg_df.groupby("sample_id")} if len(seg_df) else {}
    hub_by_s = {sid: g for sid, g in hub_df.groupby("sample_id")} if len(hub_df) else {}

    samp_rows = []
    for sid, pop in zip(kg_ids_ref, kg_pops_ref):
        gl = loci_by_s.get(sid)
        gs = seg_by_s.get(sid)
        gh = hub_by_s.get(sid)
        n_loci = len(gl) if gl is not None else 0
        n_jspec = int(gl["locus_jew_specific"].sum()) if gl is not None else 0
        n_stspec = int(gl["locus_seph_tar_specific"].sum()) if gl is not None else 0
        cm_jspec = float(gl.loc[gl["locus_jew_specific"] == 1, "locus_max_cm"].sum()) if gl is not None else 0.0
        cm_stspec = float(gl.loc[gl["locus_seph_tar_specific"] == 1, "locus_max_cm"].sum()) if gl is not None else 0.0
        tar_cm5 = float(gs.loc[gs["med_stratum"].str.startswith("Tarrega"), "length_cm"].sum()) / 7.0 if gs is not None else 0.0
        tar_ibe5 = float(gs.loc[gs["med_stratum"] == "Tarrega_Iberian", "length_cm"].sum()) / 3.0 if gs is not None else 0.0
        tar_west5 = float(gs.loc[gs["med_stratum"] == "Tarrega_West", "length_cm"].sum()) / 4.0 if gs is not None else 0.0
        erf_cm5 = float(gs.loc[gs["med_stratum"].str.startswith("Erfurt"), "length_cm"].sum()) / 24.0 if gs is not None else 0.0
        n_hub = len(gh) if gh is not None else 0
        n_hub_full = int((gh["hit_class"] == "full_core").sum()) if gh is not None else 0
        samp_rows.append({
            "sample_id": sid, "pop": pop, "role": "Target" if pop in TARGET_POPS else "Control",
            "n_med_loci": n_loci, "n_jew_spec_loci": n_jspec, "cm_jew_spec": round(cm_jspec, 2),
            "n_seph_tar_spec_loci": n_stspec, "cm_seph_tar_spec": round(cm_stspec, 2),
            "tar_mean_cm5": round(tar_cm5, 3), "tar_ibe_mean_cm5": round(tar_ibe5, 3),
            "tar_west_mean_cm5": round(tar_west5, 3), "erf_mean_cm5": round(erf_cm5, 3),
            "n_hub_hits": n_hub, "n_hub_full": n_hub_full,
        })
    samp_df = pd.DataFrame(samp_rows)
    samp_df.to_csv(WORK / "module1_1000g_sample_summary.tsv", sep="\t", index=False)

    pop_rows = []
    for pop, g in samp_df.groupby("pop"):
        n = len(g)
        pop_rows.append({
            "pop": pop, "role": g["role"].iloc[0], "n_samples": n,
            "any_med_locus": f"{int((g['n_med_loci'] > 0).sum())}/{n}",
            "any_jew_spec": f"{int((g['n_jew_spec_loci'] > 0).sum())}/{n}",
            "pct_jew_spec": round(100.0 * (g["n_jew_spec_loci"] > 0).mean(), 1),
            "ge2_jew_spec": f"{int((g['n_jew_spec_loci'] >= 2).sum())}/{n}",
            "any_seph_tar_spec": f"{int((g['n_seph_tar_spec_loci'] > 0).sum())}/{n}",
            "pct_seph_tar_spec": round(100.0 * (g["n_seph_tar_spec_loci"] > 0).mean(), 1),
            "mean_cm_jew_spec": round(float(g["cm_jew_spec"].mean()), 3),
            "tar_mean_cm5": round(float(g["tar_mean_cm5"].mean()), 3),
            "tar_ibe_mean_cm5": round(float(g["tar_ibe_mean_cm5"].mean()), 3),
            "tar_west_mean_cm5": round(float(g["tar_west_mean_cm5"].mean()), 3),
            "erf_mean_cm5": round(float(g["erf_mean_cm5"].mean()), 3),
            "hub_any": f"{int((g['n_hub_hits'] > 0).sum())}/{n}",
            "hub_full": f"{int((g['n_hub_full'] > 0).sum())}/{n}",
        })
    pop_df = pd.DataFrame(pop_rows).sort_values(["role", "pct_jew_spec", "tar_mean_cm5"], ascending=[False, False, False])
    pop_df.to_csv(WORK / "module1_1000g_pop_summary.tsv", sep="\t", index=False)

    print(f"\n=== MODULE 1 (PHASE-FREE DIPLOID) DONE in {time.time()-t_start:.1f}s ===")
    print(pop_df.to_string(index=False))
    print(f"\n=== 9-HUB HITS (n={len(hub_df)}) ===")
    if len(hub_df):
        print(hub_df.sort_values(["hit_class", "incomp_rate"]).head(30).to_string(index=False))


if __name__ == "__main__":
    main()
