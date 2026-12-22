#!/usr/bin/env python3
"""
Crypto-Jewish / Converso IBD Discovery — Module 2 (Phase-Free Diploid Engine, runs on geekom):
Strictly phase-free unphased diploid IBD scan of all 1,218 1000 Genomes Phase 3 WGS
genomes (targets: CLM 94, PUR 104, MXL 64, PEL 85, IBS 107, TSI 107; controls:
CEU 99, GBR 91, FIN 99, ACB 96, ASW 61, CHB 103, YRI 108) directly against all
87 clean Behar 2013 Western Med / North African / Italian / Ashkenazi modern Jewish
genomes (31 NAfrJ, 19 SephJ, 10 ItJ, 27 AJ/French; ZERO GLIMPSE2 imputation, ZERO
1000G phasing bias!) across ~200k overlapping 1240k x khazar3 GRCh37 SNPs.

Every verified >=5.0 cM (<=1 opp-hom, LLR>=10) diploid locus is immediately
cross-screened using identical unphased diploid <=1 opp-hom criteria against:
  - all 146 clean Behar 2013 modern Jewish genomes (NAfrJ, SephJ, ItJ, AJ, MizJ),
  - all 26 independent medieval Jewish families (7 Tarrega + 24 Erfurt),
  - all 289 1000G Northern Europeans (CEU+GBR+FIN), 107 IBS, 107 TSI, 211 CHB+YRI,
  - Behar non-Jewish Basque (24), Spaniards (12), Maghreb/Arabia (77), Levant (177).

Outputs (~/jewish-genetics/converso_ibd_discovery/work/module2/):
  - module2_1000g_modern_jew_segments.tsv
  - module2_1000g_modern_distinct_loci.tsv
  - module2_1000g_sample_summary.tsv
  - module2_1000g_pop_summary.tsv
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
WORK = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work" / "module2"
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

BEHAR_JEW_POPS = {
    "AlgeriaJew": "NAfrJ", "Morocco_Jews": "NAfrJ", "TunisiaJew": "NAfrJ", "LibyaJew": "NAfrJ",
    "Sephardic_Jews": "SephJ", "ItalyJew": "ItJ",
    "Ashkenazy_Jews": "AJ", "FranceJewF": "AJ",
    "Iraq_Jews": "MizJ", "Iranian_Jews": "MizJ", "IranJew": "MizJ", "KurdJew": "MizJ",
    "Georgia_Jews": "MizJ", "Azerbaijan_Jews": "MizJ", "Uzbekistan_Jews": "MizJ",
    "Yemen_Jews": "MizJ", "SyriaJewSY": "MizJ",
}
BEHAR_SPEC_POPS = {
    "Basque": "NJ_Basque", "Spaniards": "NJ_Spain",
    "Moroccans": "NJ_NAfr", "Mozabite": "NJ_NAfr", "Egyptans": "NJ_NAfr", "Saudis": "NJ_NAfr", "Yemenese": "NJ_NAfr",
    "Palestinian": "NJ_Lev", "Druze": "NJ_Lev", "Bedouin": "NJ_Lev", "Syrians": "NJ_Lev", "Jordanians": "NJ_Lev", "Lebanese": "NJ_Lev",
}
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
    return [p for p in parts if len(p) >= 120 and (cm[p[-1]] - cm[p[0]]) >= 5.0]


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


def process_chrom(ch: int):
    t0 = time.time()
    kg_meta = pd.read_csv(KG_DIR / "meta_df_all.csv", sep="\t")
    pop_map = dict(zip(kg_meta["sample"], kg_meta["pop"]))

    with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as f1, h5py.File(TE32_DIR / f"ch{ch}.h5", "r") as f2:
        s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
        idx1 = [i for i, s in enumerate(s1) if pop_map.get(s) in KEEP_POPS]
        kg_ids = [s1[i] for i in idx1]
        kg_pops = [pop_map[s] for s in kg_ids]

        pos1 = f1["variants/POS"][:]
        pos2 = f2["variants/POS"][:]
        common12, i1_all, i2_all = np.intersect1d(pos1, pos2, return_indices=True)
        bp_full = common12.astype(np.int32)
        cm_full = (f2["variants/MAP"][:][i2_all] * 100.0).astype(np.float64)
        ref_full = f1["variants/REF"][:][i1_all]
        alt_full = f1["variants/ALT"][:][i1_all, 0]

        bim = pd.read_csv(str(KH_PREF) + ".bim", sep="\t", header=None, names=["ch", "rs", "cm", "bp", "a1", "a2"])
        b_ch = bim[bim["ch"] == ch]
        bp_to_k = {int(p): idx for idx, p in enumerate(bp_full)}

        bim_idxs, k_idxs, flips = [], [], []
        for b_idx, r in b_ch.iterrows():
            ki = bp_to_k.get(int(r.bp))
            if ki is None:
                continue
            ba1, ba2 = str(r.a1), str(r.a2)
            if (ba1, ba2) in AMBIG:
                continue
            kr = ref_full[ki].decode() if isinstance(ref_full[ki], bytes) else str(ref_full[ki])
            ka = alt_full[ki].decode() if isinstance(alt_full[ki], bytes) else str(alt_full[ki])
            if (ba1 == ka and ba2 == kr) or (COMP.get(ba1) == ka and COMP.get(ba2) == kr):
                bim_idxs.append(b_idx); k_idxs.append(ki); flips.append(False)
            elif (ba1 == kr and ba2 == ka) or (COMP.get(ba1) == kr and COMP.get(ba2) == ka):
                bim_idxs.append(b_idx); k_idxs.append(ki); flips.append(True)

        order = np.argsort([bp_full[k] for k in k_idxs])
        bim_idxs = [bim_idxs[o] for o in order]
        k_idxs = np.array([k_idxs[o] for o in order], dtype=np.int32)
        flips = [flips[o] for o in order]

        bp = bp_full[k_idxs]
        cm = cm_full[k_idxs]
        gt1_dip = f1["calldata/GT"][:][i1_all[k_idxs]][:, idx1, :].sum(axis=2).astype(np.int8)

        s2_all = [x.decode() if isinstance(x, bytes) else str(x) for x in f2["samples"][:]]
        keep2 = [i for i, s in enumerate(s2_all) if s != "I14852.AG"]
        med_ids = [s2_all[i] for i in keep2]
        med_fams = [MED_FAMILY.get(m, f"FAM_{m}") for m in med_ids]
        gp2 = f2["calldata/GP"][:][i2_all[k_idxs]][:, keep2, :]
        gt2 = gp2.argmax(axis=2).astype(np.int8)
        gt2[gp2.max(axis=2) < 0.99] = -1

    kh_meta = pd.read_csv(KH_META, sep="\t")
    id_to_pop = dict(zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str)))
    fam = pd.read_csv(str(KH_PREF) + ".fam", sep=r"\s+", header=None, names=["fid", "iid", "p", "m", "s", "ph"])

    jew_cols, jew_ids, jew_cats = [], [], []
    spec_cols, spec_cats = [], []
    for idx, iid in enumerate(fam["iid"].astype(str)):
        if iid in BEHAR_EXCLUDE_IDS:
            continue
        pop = id_to_pop.get(iid, "")
        if pop in BEHAR_JEW_POPS:
            jew_cols.append(idx); jew_ids.append(iid); jew_cats.append(BEHAR_JEW_POPS[pop])
        elif pop in BEHAR_SPEC_POPS:
            spec_cols.append(idx); spec_cats.append(BEHAR_SPEC_POPS[pop])

    all_b_cols = np.array(jew_cols + spec_cols, dtype=np.int32)
    n_jew = len(jew_cols)
    row_bytes = (len(fam) + 3) // 4
    bed = np.memmap(str(KH_PREF) + ".bed", dtype=np.uint8, mode="r", offset=3)
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    b_byte, b_sh = all_b_cols // 4, (all_b_cols % 4) * 2
    B_all = np.empty((len(bim_idxs), len(all_b_cols)), dtype=np.int8)
    for mi, (bi, fl) in enumerate(zip(bim_idxs, flips)):
        g = lut[(bed[bi * row_bytes : (bi + 1) * row_bytes][b_byte] >> b_sh) & 3]
        B_all[mi] = np.where(g >= 0, 2 - g, -1).astype(np.int8) if fl else g

    eur_cols = [k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "IBS", "TSI")]
    af_eur = np.clip(gt1_dip[:, eur_cols].mean(axis=1) / 2.0, 0.005, 0.995)
    b_af = np.nanmean(np.where(B_all >= 0, B_all, np.nan), axis=1) / 2.0
    ok_b = np.isfinite(b_af)
    b_corr = float(np.corrcoef(b_af[ok_b], af_eur[ok_b])[0, 1])
    if b_corr < 0:
        B_all = np.where(B_all >= 0, 2 - B_all, -1).astype(np.int8)
        b_af = np.nanmean(np.where(B_all >= 0, B_all, np.nan), axis=1) / 2.0
        b_corr = float(np.corrcoef(b_af[ok_b], af_eur[ok_b])[0, 1])

    B_jew = B_all[:, :n_jew]
    B_spec = B_all[:, n_jew:]
    jew_cats_arr = np.array(jew_cats)
    spec_cats_arr = np.array(spec_cats)

    af_all = np.clip(gt1_dip.mean(axis=1) / 2.0, 0.005, 0.995)
    llr_tab = build_diploid_llr(af_eur, af_all)
    ld_mask = np.zeros(len(bp), dtype=bool)
    last_cm = -1e9
    for s_i in range(len(bp)):
        if cm[s_i] - last_cm >= 0.05 and 0.02 <= af_eur[s_i] <= 0.98:
            ld_mask[s_i] = True
            last_cm = cm[s_i]

    neur_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CEU", "GBR", "FIN")], dtype=np.int32)
    ibs_cols = np.array([k for k, p in enumerate(kg_pops) if p == "IBS"], dtype=np.int32)
    tsi_cols = np.array([k for k, p in enumerate(kg_pops) if p == "TSI"], dtype=np.int32)
    oor_cols = np.array([k for k, p in enumerate(kg_pops) if p in ("CHB", "YRI")], dtype=np.int32)

    jew_cat_cols = {c: np.flatnonzero(jew_cats_arr == c) for c in ("NAfrJ", "SephJ", "ItJ", "AJ", "MizJ")}
    spec_cat_cols = {c: np.flatnonzero(spec_cats_arr == c) for c in ("NJ_Basque", "NJ_Spain", "NJ_NAfr", "NJ_Lev")}
    seed_jew_idxs = [i for i, c in enumerate(jew_cats) if c in ("NAfrJ", "SephJ", "ItJ", "AJ")]

    arms = split_clean_arms(bp, cm, ch)
    segs = []

    for arm in arms:
        g1a = gt1_dip[arm]
        bja = B_jew[arm]
        cma = cm[arm]
        lda = ld_mask[arm]
        llra = llr_tab[:, :, arm]

        for j in seed_jew_idxs:
            bj = bja[:, j]
            val = bj >= 0
            val_idx = np.flatnonzero(val)
            if len(val_idx) < 150:
                continue
            bjv = bj[val]
            cmv = cma[val]
            g1v = g1a[val]
            opp = ((bjv[:, None] == 0) & (g1v == 2)) | ((bjv[:, None] == 2) & (g1v == 0))
            n_v = len(cmv)

            for k in range(g1v.shape[1]):
                po = np.flatnonzero(opp[:, k])
                pa = np.empty(len(po) + 2, dtype=np.int32)
                pa[0] = -1; pa[1:-1] = po; pa[-1] = n_v
                step = min(2, len(pa) - 1)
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
                    if n_snps_seg < 150 or (n_snps_seg / length_cm) < 25.0:
                        continue
                    al = int(val_idx[vl]); ah = int(val_idx[vh])
                    sub_ld = lda[al : ah + 1] & (bj[al : ah + 1] >= 0)
                    n_ld = int(sub_ld.sum())
                    if n_ld < 35:
                        continue
                    idxs = np.flatnonzero(sub_ld) + al
                    llr_val = float(llra[bj[idxs], g1a[idxs, k], idxs].sum())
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

                sid = kg_ids[k]; spop = kg_pops[k]
                for llr_val, al, ah, length_cm, n_snps_seg, n_opp, n_ld in kept:
                    fl = int(arm[al]); fh = int(arm[ah])
                    g_targ = gt1_dip[fl : fh + 1, k]

                    def count_kg_dip(cols_arr: np.ndarray, excl: int) -> int:
                        sub_g = gt1_dip[fl : fh + 1, cols_arr]
                        opp_c = (((sub_g == 0) & (g_targ[:, None] == 2)) | ((sub_g == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                        hit_cols = cols_arr[opp_c <= 1]
                        return int(sum(1 for c in hit_cols if int(c) != excl))

                    n_neur = count_kg_dip(neur_cols, k)
                    n_ibs_other = count_kg_dip(ibs_cols, k)
                    n_tsi_other = count_kg_dip(tsi_cols, k)
                    n_oor = count_kg_dip(oor_cols, k)

                    bg_j = B_jew[fl : fh + 1]
                    bj_n = (bg_j >= 0).sum(axis=0)
                    bj_o = (((bg_j == 0) & (g_targ[:, None] == 2)) | ((bg_j == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                    bj_comp = (bj_n >= 100) & (bj_o <= 1)
                    c_nafrJ = int(bj_comp[jew_cat_cols["NAfrJ"]].sum())
                    c_sephJ = int(bj_comp[jew_cat_cols["SephJ"]].sum())
                    c_itJ = int(bj_comp[jew_cat_cols["ItJ"]].sum())
                    c_aj = int(bj_comp[jew_cat_cols["AJ"]].sum())
                    c_mizJ = int(bj_comp[jew_cat_cols["MizJ"]].sum())

                    bg_s = B_spec[fl : fh + 1]
                    bs_n = (bg_s >= 0).sum(axis=0)
                    bs_o = (((bg_s == 0) & (g_targ[:, None] == 2)) | ((bg_s == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                    bs_comp = (bs_n >= 100) & (bs_o <= 1)
                    c_basq = int(bs_comp[spec_cat_cols["NJ_Basque"]].sum())
                    c_nj_nafr = int(bs_comp[spec_cat_cols["NJ_NAfr"]].sum())
                    c_nj_lev = int(bs_comp[spec_cat_cols["NJ_Lev"]].sum())

                    mg = gt2[fl : fh + 1]
                    mn = (mg >= 0).sum(axis=0)
                    mo = (((mg == 0) & (g_targ[:, None] == 2)) | ((mg == 2) & (g_targ[:, None] == 0))).sum(axis=0)
                    m_comp = (mn >= 80) & (mo <= 1)
                    matched_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi]}
                    tar_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi] and med_ids[mi] in TAR_IDS}
                    erf_fams = {med_fams[mi] for mi in range(len(med_ids)) if m_comp[mi] and med_ids[mi] not in TAR_IDS}

                    n_mod_wjew = c_nafrJ + c_sephJ + c_itJ + c_aj
                    jew_tot = n_mod_wjew + len(matched_fams)
                    jew_rate = jew_tot / 113.0
                    nj_eur_tot = n_neur + n_ibs_other + n_tsi_other + c_basq
                    nj_eur_rate = (nj_eur_tot + 0.5) / 526.5
                    enrich = jew_rate / nj_eur_rate

                    is_jew_spec = int(
                        (jew_tot >= 2)
                        and (n_neur <= 2)
                        and (n_oor == 0)
                        and (enrich >= 5.0)
                    )
                    n_seph_side = c_nafrJ + c_sephJ + len(tar_fams)
                    n_aj_side = c_aj + len(erf_fams)
                    branch_tag = (
                        "Sephardic_Maghrebi_Only" if (n_seph_side >= 1 and n_aj_side == 0)
                        else "Pan_Jewish_Seph_and_AJ" if (n_seph_side >= 1 and n_aj_side >= 1)
                        else "Italian_Jewish_Only" if (c_itJ >= 1 and n_seph_side == 0 and n_aj_side == 0)
                        else "Ashkenazi_Erfurt_Only"
                    )

                    segs.append({
                        "chrom": ch, "start_bp": int(bp[fl]), "end_bp": int(bp[fh]),
                        "length_cm": round(length_cm, 3), "n_snps_seg": n_snps_seg,
                        "n_opp_dip": n_opp, "n_ld": n_ld, "llr_dip": round(llr_val, 2),
                        "pass8": int(length_cm >= 8.0 and llr_val >= 14.0),
                        "sample_id": sid, "pop": spop,
                        "seed_jew_id": jew_ids[j], "seed_jew_cat": jew_cats[j],
                        "n_mod_nafrJ": c_nafrJ, "n_mod_sephJ": c_sephJ, "n_mod_itJ": c_itJ,
                        "n_mod_aj": c_aj, "n_mod_mizJ": c_mizJ,
                        "n_tar_fams": len(tar_fams), "n_erf_fams": len(erf_fams),
                        "n_neur_289": n_neur, "n_ibs_other": n_ibs_other, "n_tsi_other": n_tsi_other,
                        "n_oor_211": n_oor, "n_nj_basque": c_basq, "n_nj_nafr": c_nj_nafr, "n_nj_lev": c_nj_lev,
                        "jew_carriers_113": jew_tot, "enrich_jew_vs_eur": round(enrich, 2),
                        "is_jew_specific": is_jew_spec, "branch_tag": branch_tag,
                    })

    print(f"Mod2-Dip chr{ch:2d}: {len(bp):5d} SNPs ({len(arms)} arms, r={b_corr:.4f}) | segs={len(segs):4d} | {time.time()-t0:.1f}s", flush=True)
    return segs, kg_ids, kg_pops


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
            best["n_seed_rows_merged"] = len(sub)
            best["seed_cats_matched"] = ",".join(sorted(set(sub["seed_jew_cat"])))
            best["locus_max_cm"] = round(float(sub["length_cm"].max()), 3)
            best["locus_pass8"] = int(sub["pass8"].any())
            best["locus_jew_specific"] = int(sub["is_jew_specific"].any())
            best["locus_seph_nafr_spec"] = int(
                ((sub["is_jew_specific"] == 1) & (sub["branch_tag"].isin(["Sephardic_Maghrebi_Only", "Pan_Jewish_Seph_and_AJ"]))).any()
            )
            best["locus_seph_only_spec"] = int(
                ((sub["is_jew_specific"] == 1) & (sub["branch_tag"] == "Sephardic_Maghrebi_Only")).any()
            )
            best["locus_aj_only_spec"] = int(
                ((sub["is_jew_specific"] == 1) & (sub["branch_tag"] == "Ashkenazi_Erfurt_Only")).any()
            )
            rows.append(best)
    return pd.DataFrame(rows)


def main() -> None:
    t_start = time.time()
    all_segs = []
    kg_ids_ref = kg_pops_ref = None
    with ProcessPoolExecutor(max_workers=6) as ex:
        for segs, kids, kpops in ex.map(process_chrom, range(1, 23)):
            all_segs.extend(segs)
            if kg_ids_ref is None:
                kg_ids_ref, kg_pops_ref = kids, kpops

    seg_df = pd.DataFrame(all_segs)
    loci_df = collapse_loci(seg_df)
    seg_df.to_csv(WORK / "module2_1000g_modern_jew_segments.tsv", sep="\t", index=False)
    loci_df.to_csv(WORK / "module2_1000g_modern_distinct_loci.tsv", sep="\t", index=False)

    loci_by_s = {sid: g for sid, g in loci_df.groupby("sample_id")} if len(loci_df) else {}
    seg_by_s = {sid: g for sid, g in seg_df.groupby("sample_id")} if len(seg_df) else {}
    samp_rows = []
    for sid, pop in zip(kg_ids_ref, kg_pops_ref):
        gl = loci_by_s.get(sid)
        gs = seg_by_s.get(sid)
        n_all = len(gl) if gl is not None else 0
        n_js = int(gl["locus_jew_specific"].sum()) if gl is not None else 0
        cm_js = float(gl.loc[gl["locus_jew_specific"] == 1, "locus_max_cm"].sum()) if gl is not None else 0.0
        n_sn = int(gl["locus_seph_nafr_spec"].sum()) if gl is not None else 0
        cm_sn = float(gl.loc[gl["locus_seph_nafr_spec"] == 1, "locus_max_cm"].sum()) if gl is not None else 0.0
        n_so = int(gl["locus_seph_only_spec"].sum()) if gl is not None else 0
        n_ao = int(gl["locus_aj_only_spec"].sum()) if gl is not None else 0
        n_ge8 = int(((gl["locus_jew_specific"] == 1) & (gl["locus_pass8"] == 1)).sum()) if gl is not None else 0
        # Mean cM/pair across 31 NAfrJ, 19 SephJ, 10 ItJ, 27 AJ
        nafr_cm = float(gs.loc[gs["seed_jew_cat"] == "NAfrJ", "length_cm"].sum()) / 31.0 if gs is not None else 0.0
        seph_cm = float(gs.loc[gs["seed_jew_cat"] == "SephJ", "length_cm"].sum()) / 19.0 if gs is not None else 0.0
        it_cm = float(gs.loc[gs["seed_jew_cat"] == "ItJ", "length_cm"].sum()) / 10.0 if gs is not None else 0.0
        aj_cm = float(gs.loc[gs["seed_jew_cat"] == "AJ", "length_cm"].sum()) / 27.0 if gs is not None else 0.0
        samp_rows.append({
            "sample_id": sid, "pop": pop, "role": "Target" if pop in TARGET_POPS else "Control",
            "n_mod_jew_loci": n_all, "n_jew_spec_loci": n_js, "cm_jew_spec": round(cm_js, 2),
            "n_seph_nafr_spec": n_sn, "cm_seph_nafr_spec": round(cm_sn, 2),
            "n_seph_only_spec": n_so, "n_aj_only_spec": n_ao, "n_jew_spec_ge8": n_ge8,
            "nafrJ_mean_cm5": round(nafr_cm, 3), "sephJ_mean_cm5": round(seph_cm, 3),
            "itJ_mean_cm5": round(it_cm, 3), "aj_mean_cm5": round(aj_cm, 3),
        })
    samp_df = pd.DataFrame(samp_rows)
    samp_df.to_csv(WORK / "module2_1000g_sample_summary.tsv", sep="\t", index=False)

    pop_rows = []
    for pop, g in samp_df.groupby("pop"):
        n = len(g)
        pop_rows.append({
            "pop": pop, "role": g["role"].iloc[0], "n_samples": n,
            "any_mod_locus": f"{int((g['n_mod_jew_loci'] > 0).sum())}/{n}",
            "any_jew_spec": f"{int((g['n_jew_spec_loci'] > 0).sum())}/{n}",
            "pct_jew_spec": round(100.0 * (g["n_jew_spec_loci"] > 0).mean(), 1),
            "ge2_jew_spec": f"{int((g['n_jew_spec_loci'] >= 2).sum())}/{n}",
            "any_seph_nafr_spec": f"{int((g['n_seph_nafr_spec'] > 0).sum())}/{n}",
            "pct_seph_nafr_spec": round(100.0 * (g["n_seph_nafr_spec"] > 0).mean(), 1),
            "ge2_seph_nafr_spec": f"{int((g['n_seph_nafr_spec'] >= 2).sum())}/{n}",
            "mean_cm_seph_nafr": round(float(g["cm_seph_nafr_spec"].mean()), 3),
            "nafrJ_cm5": round(float(g["nafrJ_mean_cm5"].mean()), 3),
            "sephJ_cm5": round(float(g["sephJ_mean_cm5"].mean()), 3),
            "itJ_cm5": round(float(g["itJ_mean_cm5"].mean()), 3),
            "aj_cm5": round(float(g["aj_mean_cm5"].mean()), 3),
        })
    pop_df = pd.DataFrame(pop_rows).sort_values(["role", "pct_seph_nafr_spec", "mean_cm_seph_nafr"], ascending=[False, False, False])
    pop_df.to_csv(WORK / "module2_1000g_pop_summary.tsv", sep="\t", index=False)

    print(f"\n=== MODULE 2 (PHASE-FREE DIPLOID) DONE in {time.time()-t_start:.1f}s ===")
    print(pop_df.to_string(index=False))
    print("\n=== TOP 25 INDIVIDUALS BY SEPHARDIC/MAGHREBI-ENRICHED JEWISH-SPECIFIC LOCI ===")
    print(samp_df.sort_values(["n_seph_nafr_spec", "cm_seph_nafr_spec", "n_jew_spec_loci"], ascending=False).head(25).to_string(index=False))


if __name__ == "__main__":
    main()
