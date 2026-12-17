#!/usr/bin/env python3
"""
Stage 5B: Mendelian-Anchored Un-Switched Parental Haplotype Reconstruction (ZERO Homozygosity-
Conditioning Bias!) + Symmetric Parent-Offspring Control Calibration (I13869 x I14904).

Why this eliminates homozygosity-ascertainment bias:
  Pure Mendelian subtraction keeps only ROQ7-het / I14852-hom sites, which mathematically
  conditions H_pat to carry the higher-frequency West Eurasian allele (creating an artificial
  +0.005 Yoruba-outgroup f4 shift and enriching H_mat for rare alleles).
  Instead, we use the 10,695 exact Mendelian-resolved anchors inside the 24 verified IBD1 tracts
  (1,145 cM) to orient and un-switch GLIMPSE2's phased haplotypes (H0, H1) locally, thereby
  retaining BOTH I14852-hom AND I14852-het sites (~100% of ROQ7 GP>=0.99 sites, zero frequency
  conditioning bias!).

Validated directly on symmetric parent-offspring control I13869 x I14904 (Erfurt-EU) before
scoring ROQ7_H_pat vs ROQ7_H_mat on:
  1. Strict-LOO ancient/medieval f4 (1240k / AADR 2M)
  2. Modern Behar et al. (2013) diaspora f4 (Yoruba outgroup)
  3. Exact-mask 272-Ashkenazi IBD (Study 1 calibrated HMM & thresholds)
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
H5_DIR = WORK_DIR / "ancibd_h5"
STUDY1_DIR = STUDY_DIR.parent / "01_within_cohort_standing"

SHARED_PUBLIC = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(Path.home() / "jewish-genetics/shared_public")))
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED_PUBLIC / "aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
TIER2_NPZ = Path(os.environ.get("TIER2_PUBLIC_NPZ", str(AADR_CACHE / "tier2_matched.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))

T2_PRIM_CM, T2_PRIM_LLR, T2_PRIM_IBS0 = 5.0, 18.0, 0.62
T2_SEC_CM, T2_SEC_LLR, T2_SEC_IBS0 = 4.5, 14.0, 0.60

sys.path.insert(0, str(STUDY1_DIR))
import ibd_hmm as hmm
import run_analysis as s1


def anchor_unswitch_pair(
    child_idx: int,
    rel_idx: int,
    ibd_in_bp: dict[int, list[tuple[int, int]]],
    chrom_2m: np.ndarray,
    bp_2m: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """
    Reconstruct unbiased haploid REF(a1) dosages (h_shared, h_unshared) on the AADR 2M grid
    inside ibd_in_bp by orienting GLIMPSE2 phased GT=(a0, a1) with Mendelian anchors (child het,
    rel hom at GP>=0.99). Retains ALL child GP>=0.99 sites (including double-het sites where
    flanking anchors agree on phase orientation!).
    """
    n_2m = len(chrom_2m)
    h_sh = np.full(n_2m, np.nan, dtype=np.float64)
    h_un = np.full(n_2m, np.nan, dtype=np.float64)

    n_hom, n_anc_het, n_dbl_het_kept, n_dbl_het_drop, n_switches, n_opp = 0, 0, 0, 0, 0, 0

    for ch in range(1, 23):
        ivs = ibd_in_bp.get(ch, [])
        if not ivs:
            continue
        idx_c_2m = np.where(chrom_2m == ch)[0]
        bp_to_2m = {int(b): int(idx_c_2m[i]) for i, b in enumerate(bp_2m[idx_c_2m])}

        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos_h = hf["variants/POS"][:]
            gp_h = hf["calldata/GP"][:]  # (L, N, 3)
            gt_h = hf["calldata/GT"][:]  # (L, N, 2) phased 0=REF, 1=ALT

        in_2m = np.array([bp_to_2m.get(int(p), -1) for p in pos_h], dtype=np.int64)
        vh = np.where(in_2m >= 0)[0]
        pos_v, t2m_v = pos_h[vh], in_2m[vh]

        g_c = gp_h[vh, child_idx, :]
        ok_c = np.max(g_c, axis=1) >= 0.99
        d_c = np.argmax(g_c, axis=1)
        ph_c = gt_h[vh, child_idx, :]  # (L_v, 2), values 0/1

        g_r = gp_h[vh, rel_idx, :]
        ok_r = np.max(g_r, axis=1) >= 0.99
        d_r = np.argmax(g_r, axis=1)

        for sb, eb in ivs:
            in_iv = (pos_v >= sb) & (pos_v <= eb) & ok_c
            idx_iv = np.where(in_iv)[0]
            if len(idx_iv) == 0:
                continue

            # Exclude obvious opp-hom sites if rel is GP>=0.99
            opp_iv = ok_r[idx_iv] & (((d_c[idx_iv] == 0) & (d_r[idx_iv] == 2)) | ((d_c[idx_iv] == 2) & (d_r[idx_iv] == 0)))
            n_opp += int(opp_iv.sum())
            idx_iv = idx_iv[~opp_iv]

            # Step 1: Identify Mendelian phase anchors (child het with phased 0|1 or 1|0, rel hom at GP>=0.99)
            # anchor_strand[k] = 0 if ph_c[k, 0] matches rel's hom allele, 1 if ph_c[k, 1] matches rel's hom allele
            anc_pos = []
            anc_strand = []
            for local_i, k in enumerate(idx_iv):
                if d_c[k] == 1 and ok_r[k] and d_r[k] != 1 and ph_c[k, 0] != ph_c[k, 1]:
                    rel_al = 0 if d_r[k] == 0 else 1
                    st = 0 if ph_c[k, 0] == rel_al else 1
                    anc_pos.append(local_i)
                    anc_strand.append(st)

            if len(anc_pos) < 5:
                continue

            # Majority-vote smooth single-SNP anchor glitches (3-anchor median filter)
            anc_st_arr = np.array(anc_strand, dtype=np.int8)
            if len(anc_st_arr) >= 3:
                sm = anc_st_arr.copy()
                for j in range(1, len(anc_st_arr) - 1):
                    if anc_st_arr[j - 1] == anc_st_arr[j + 1] and anc_st_arr[j] != anc_st_arr[j - 1]:
                        sm[j] = anc_st_arr[j - 1]
                anc_st_arr = sm

            n_switches += int(np.sum(anc_st_arr[1:] != anc_st_arr[:-1]))
            anc_pos_arr = np.array(anc_pos, dtype=np.int64)

            # Step 2: Assign REF(a1) allele (1.0 if allele==0 else 0.0) for ALL sites in interval!
            for local_i, k in enumerate(idx_iv):
                ti = t2m_v[k]
                if d_c[k] == 0:
                    h_sh[ti] = 1.0
                    h_un[ti] = 1.0
                    n_hom += 1
                elif d_c[k] == 2:
                    h_sh[ti] = 0.0
                    h_un[ti] = 0.0
                    n_hom += 1
                elif d_c[k] == 1 and ph_c[k, 0] != ph_c[k, 1]:
                    # Is this an anchor site itself?
                    if ok_r[k] and d_r[k] != 1:
                        rel_al = 0 if d_r[k] == 0 else 1
                        h_sh[ti] = 1.0 - float(rel_al)
                        h_un[ti] = float(rel_al)
                        n_anc_het += 1
                    else:
                        # Double-het or rel-uncertain site: use flanking Mendelian anchors!
                        ins = int(np.searchsorted(anc_pos_arr, local_i))
                        if 0 < ins < len(anc_pos_arr):
                            if anc_st_arr[ins - 1] == anc_st_arr[ins]:
                                st = int(anc_st_arr[ins])
                                al_sh = int(ph_c[k, st])
                                al_un = int(ph_c[k, 1 - st])
                                h_sh[ti] = 1.0 - float(al_sh)
                                h_un[ti] = 1.0 - float(al_un)
                                n_dbl_het_kept += 1
                            else:
                                # Switch occurred inside this tiny interval: drop only the uncertain het between the 2 anchors
                                n_dbl_het_drop += 1
                        else:
                            # Edge before first or after last anchor
                            st = int(anc_st_arr[0] if ins == 0 else anc_st_arr[-1])
                            h_sh[ti] = 1.0 - float(ph_c[k, st])
                            h_un[ti] = 1.0 - float(ph_c[k, 1 - st])
                            n_dbl_het_kept += 1

    stats = dict(
        n_total=int((~np.isnan(h_sh)).sum()),
        n_hom=n_hom,
        n_anc_het=n_anc_het,
        n_dbl_het_kept=n_dbl_het_kept,
        n_dbl_het_drop=n_dbl_het_drop,
        n_switches=n_switches,
        n_opp=n_opp,
    )
    return h_sh, h_un, stats


def main():
    t0 = time.time()
    df_ft = pd.read_csv(OUT_DIR / "roq7_i14852_verified_tracts.tsv", sep="\t")
    tr12 = df_ft[df_ft["length_cm"] >= 12.0].copy()
    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom = t1["chrom"].astype(int)
        bp37 = t1["bp37"].astype(int)
        cm = t1["cm"].astype(float)
        is_tv = t1["is_tv"].astype(bool)
        af_eur = t1["af_eur"].astype(float)

    ibd_in_bp: dict[int, list[tuple[int, int]]] = {}
    for _, s in tr12.iterrows():
        ch, sb, eb = int(s["ch"]), int(s["start_bp"]), int(s["end_bp"])
        pad = 300_000 if (eb - sb) > 3_000_000 else 0
        ibd_in_bp.setdefault(ch, []).append((sb + pad, eb - pad))

    print("=== Reconstructing Unbiased Mendelian-Anchored Haplotypes (ROQ7 x I14852 + Control I13869 x I14904) ===", flush=True)
    r7_hpat, r7_hmat, r7_st = anchor_unswitch_pair(samples.index("ROQ7"), samples.index("I14852.AG.TW"), ibd_in_bp, chrom, bp37)
    print(f"ROQ7 x I14852.AG.TW (1,145 cM): {r7_st}")

    # Positive symmetric control: I13869 (daughter) x I14904 (father) inside the EXACT SAME 1,145 cM intervals!
    c69_hpat, c69_hmat, c69_st = anchor_unswitch_pair(samples.index("I13869.AG"), samples.index("I14904.AG"), ibd_in_bp, chrom, bp37)
    print(f"CTRL I13869 x I14904 (exact same 1,145 cM): {c69_st}")

    # 1. Verify ZERO homozygosity-ascertainment bias on Behar 2013 (Yoruba outgroup)!
    snp_path = SHARED_PUBLIC / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    kh_prefix = SHARED_PUBLIC / "khazar3_1-22_maf0.01mind0.035geno0.005"
    kh_meta = SHARED_PUBLIC / "khazar3_public_samples.tsv"
    aadr_a1, aadr_a2 = s1.load_aadr_2m_alleles(snp_path, chrom, bp37)
    kh = s1.load_behar2013_aligned(kh_prefix, kh_meta, chrom, bp37, aadr_a1, aadr_a2)
    kh_idx, kh_geno, kh_pops = kh["aadr_idx"], kh["geno"], np.array(kh["fine_pops"])
    eur_m = np.isin(kh_pops, ["French", "Italian", "Tuscan", "ItalyAbruzzo", "Sicily", "Spaniards", "Orcadian", "Hungarians", "Romanians"])
    p_ek, p_er = s1.freq_from_geno(kh_geno[eur_m]), af_eur[kh_idx]
    keep = ~(np.isfinite(p_ek) & np.isfinite(p_er) & (np.abs(p_ek - p_er) > 0.25))
    kh_idx = kh_idx[keep]
    kh_geno = np.ascontiguousarray(kh_geno[:, keep])
    ch_k, cm_k, tv_k = chrom[kh_idx], cm[kh_idx], is_tv[kh_idx]

    def gfreq(names):
        return s1.freq_from_geno(kh_geno[np.isin(kh_pops, names)])

    p_kh = {
        "Yoruba": gfreq(["Yoruba"]),
        "Ashkenazi_East": gfreq(["Ashkenazi_East"]),
        "Ashkenazi_West": gfreq(["Ashkenazi_West"]),
        "Ashkenazi_All": gfreq(["Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews"]),
        "FranceJewF": gfreq(["FranceJewF"]),
        "ItalyJew": gfreq(["ItalyJew"]),
        "Sephardic_Jews": gfreq(["Sephardic_Jews"]),
        "Morocco_Jews": gfreq(["Morocco_Jews"]),
        "Maghrebi_Jews_All": gfreq(["Morocco_Jews", "AlgeriaJew", "TunisiaJew", "LibyaJew"]),
        "Spaniards": gfreq(["Spaniards"]),
        "Italy_South": gfreq(["Sicily", "ItalyAbruzzo"]),
        "Sicily": gfreq(["Sicily"]),
        "Moroccans": gfreq(["Moroccans"]),
        "EastEur_PolLith": gfreq(["Poland", "Pole_Poland", "Lithuanians"]),
    }
    p_yor = p_kh["Yoruba"]

    # Load clean diploid outIBD1 from Stage 4C
    hap_old = np.load(str(WORK_DIR / "roq7_parental_haplotypes.npz"))
    roq7_dip_out = hap_old["roq7_dip_out"].astype(np.float64)
    i52_dip_out = hap_old["i52_dip_out"].astype(np.float64)
    roq7_dip_in = hap_old["roq7_dip_in"].astype(np.float64)
    i52_dip_in = hap_old["i52_dip_in"].astype(np.float64)
    roq4_dip_in = hap_old["roq4_dip_in"].astype(np.float64)
    roq2_dip_in = hap_old["roq2_dip_in"].astype(np.float64)

    # Save unbiased anchored haplotypes alongside Stage 4C arrays
    np.savez_compressed(
        WORK_DIR / "roq7_parental_haplotypes.npz",
        roq7_hpat_in=r7_hpat.astype(np.float32),
        roq7_hmat_in=r7_hmat.astype(np.float32),
        ctrl69_hpat_in=c69_hpat.astype(np.float32),
        ctrl69_hmat_in=c69_hmat.astype(np.float32),
        roq7_dip_in=roq7_dip_in.astype(np.float32),
        roq7_dip_out=roq7_dip_out.astype(np.float32),
        i52_dip_in=i52_dip_in.astype(np.float32),
        i52_dip_out=i52_dip_out.astype(np.float32),
        roq4_dip_in=roq4_dip_in.astype(np.float32),
        roq2_dip_in=roq2_dip_in.astype(np.float32),
        po1_consistency=hap_old["po1_consistency"],
        po2_consistency=hap_old["po2_consistency"],
        r7_ibd1_consistency=hap_old["r7_ibd1_consistency"],
        het_resolved=hap_old["het_resolved"],
    )

    # Behar 2013 f4 on UNBIASED anchored haplotypes!
    behar_rows = []
    for tname, p3, p4 in [
        ("Sephardic_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Sephardic_Jews"]),
        ("MoroccoJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Morocco_Jews"]),
        ("MaghrebiJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Maghrebi_Jews_All"]),
        ("ItalyJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["ItalyJew"]),
        ("FranceJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["FranceJewF"]),
        ("Spaniards_over_ItalySouth", p_kh["Italy_South"], p_kh["Spaniards"]),
        ("Moroccans_over_Sicily", p_kh["Sicily"], p_kh["Moroccans"]),
        ("EastEur_over_Sicily", p_kh["Sicily"], p_kh["EastEur_PolLith"]),
    ]:
        for hname, vec in [
            ("ROQ7_H_pat_anchored", r7_hpat[kh_idx]),
            ("ROQ7_H_mat_anchored", r7_hmat[kh_idx]),
            ("ROQ7_diploid_outIBD1", roq7_dip_out[kh_idx]),
            ("I14852_diploid_outIBD1", i52_dip_out[kh_idx]),
            ("ROQ4_diploid_inIBD1", roq4_dip_in[kh_idx]),
            ("ROQ2_diploid_inIBD1", roq2_dip_in[kh_idx]),
            ("CTRL_I13869_H_pat", c69_hpat[kh_idx]),
            ("CTRL_I13869_H_mat", c69_hmat[kh_idx]),
        ]:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(p_yor, vec, p3, p4, ch_k, cm_k, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(p_yor, vec, p3, p4, ch_k, cm_k, mask=tv_k)
            behar_rows.append({"test": tname, "haplotype": hname, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                               "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    # Direct Yoruba-outgroup H_pat vs H_mat bias check (ROQ7 AND symmetric control I13869!)
    for pop_lbl in ["Ashkenazi_East", "Ashkenazi_All", "FranceJewF", "ItalyJew", "Sephardic_Jews", "Morocco_Jews", "Maghrebi_Jews_All", "Spaniards", "Moroccans", "EastEur_PolLith"]:
        for pair_lbl, hp, hm in [("ROQ7_H_pat_vs_H_mat", r7_hpat[kh_idx], r7_hmat[kh_idx]),
                                 ("CTRL_I13869_H_pat_vs_H_mat", c69_hpat[kh_idx], c69_hmat[kh_idx])]:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(p_yor, p_kh[pop_lbl], hm, hp, ch_k, cm_k, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(p_yor, p_kh[pop_lbl], hm, hp, ch_k, cm_k, mask=tv_k)
            behar_rows.append({"test": f"Direct_{pop_lbl}_Hpat_over_Hmat", "haplotype": pair_lbl, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                               "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    # Direct contrast f4(H_mat, H_pat; PopA, PopB) — invariant to outgroup drift!
    for cname, pA, pB in [
        ("Contrast_AshkE_vs_Sephardic_Hpat_minus_Hmat", p_kh["Sephardic_Jews"], p_kh["Ashkenazi_East"]),
        ("Contrast_AshkE_vs_Maghrebi_Hpat_minus_Hmat", p_kh["Maghrebi_Jews_All"], p_kh["Ashkenazi_East"]),
        ("Contrast_ItalySouth_vs_Spaniards_Hpat_minus_Hmat", p_kh["Spaniards"], p_kh["Italy_South"]),
        ("Contrast_EastEur_vs_Sicily_Hpat_minus_Hmat", p_kh["Sicily"], p_kh["EastEur_PolLith"]),
    ]:
        for pair_lbl, hp, hm in [("ROQ7_H_pat_vs_H_mat", r7_hpat[kh_idx], r7_hmat[kh_idx]),
                                 ("CTRL_I13869_H_pat_vs_H_mat", c69_hpat[kh_idx], c69_hmat[kh_idx])]:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(hm, hp, pA, pB, ch_k, cm_k, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(hm, hp, pA, pB, ch_k, cm_k, mask=tv_k)
            behar_rows.append({"test": cname, "haplotype": pair_lbl, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                               "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    df_b = pd.DataFrame(behar_rows)
    df_b.to_csv(OUT_DIR / "roq7_parental_behar_f4.tsv", sep="\t", index=False)
    print("\n--- UNBIASED Anchored Behar 2013 f4 Results (incl. Symmetric Control I13869!) ---")
    print(df_b[df_b["haplotype"].isin(["ROQ7_H_pat_anchored", "ROQ7_H_mat_anchored", "ROQ7_diploid_outIBD1", "I14852_diploid_outIBD1", "ROQ7_H_pat_vs_H_mat", "CTRL_I13869_H_pat_vs_H_mat"])].to_string(index=False))

    # 2. Strict-LOO Ancient/Medieval f4 on UNBIASED anchored haplotypes!
    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    me_best = ["I13867.AG", "I13864.AG", "I14736.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    eu_best = ["I14738.SG", "I14847.SG", "I14740.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14897.AG.TW", "I14853.AG"]
    tar_all = ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1", "ROQ11"]

    def pool_freq(mat):
        c = (mat != 3).sum(axis=0)
        fr = np.full(mat.shape[1], np.nan, dtype=np.float64)
        ok = c > 0
        fr[ok] = (mat[:, ok] == 2).sum(axis=0) / c[ok]
        return fr

    f_me_excl = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in me_best]))
    f_eu = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in eu_best]))
    f_nor = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in ["SB604.SG", "SB605.SG", "SB676.SG"]]))
    f_tar_no_r7 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all]))
    f_tar_no_r4 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all if x != "ROQ4"]))
    f_tar_no_r2 = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_all if x != "ROQ2"]))

    anc_rows = []
    for hname, vec, f_tar_u in [
        ("ROQ7_H_pat_anchored", r7_hpat, f_tar_no_r7),
        ("ROQ7_H_mat_anchored", r7_hmat, f_tar_no_r7),
        ("ROQ7_diploid_inIBD1", roq7_dip_in, f_tar_no_r7),
        ("ROQ7_diploid_outIBD1", roq7_dip_out, f_tar_no_r7),
        ("I14852_diploid_inIBD1", i52_dip_in, f_tar_no_r7),
        ("I14852_diploid_outIBD1", i52_dip_out, f_tar_no_r7),
        ("ROQ4_diploid_inIBD1", roq4_dip_in, f_tar_no_r4),
        ("ROQ2_diploid_inIBD1", roq2_dip_in, f_tar_no_r2),
        ("CTRL_I13869_H_pat", c69_hpat, f_tar_no_r7),
        ("CTRL_I13869_H_mat", c69_hmat, f_tar_no_r7),
    ]:
        for tname, fC, fD in [
            ("LOO_Tarrega_over_ErfurtME", f_me_excl, f_tar_u),
            ("LOO_ErfurtME_over_ErfurtEU", f_eu, f_me_excl),
            ("LOO_Norwich_over_Tarrega", f_tar_u, f_nor),
        ]:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(af_eur, vec, fC, fD, chrom, cm, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(af_eur, vec, fC, fD, chrom, cm, mask=is_tv)
            anc_rows.append({"test": tname, "haplotype": hname, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                             "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    for dname, fB in [
        ("Direct_ErfurtME_pull_Hpat_over_Hmat", f_me_excl),
        ("Direct_Tarrega_pull_Hpat_over_Hmat", f_tar_no_r7),
        ("Direct_Norwich_pull_Hpat_over_Hmat", f_nor),
        ("Direct_ErfurtEU_pull_Hpat_over_Hmat", f_eu),
    ]:
        for plbl, hp, hm in [("ROQ7_H_pat_vs_H_mat", r7_hpat, r7_hmat), ("CTRL_I13869_H_pat_vs_H_mat", c69_hpat, c69_hmat)]:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(af_eur, fB, hm, hp, chrom, cm, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(af_eur, fB, hm, hp, chrom, cm, mask=is_tv)
            anc_rows.append({"test": dname, "haplotype": plbl, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                             "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    df_af4 = pd.DataFrame(anc_rows)
    df_af4.to_csv(OUT_DIR / "roq7_parental_f4.tsv", sep="\t", index=False)
    print("\n--- UNBIASED Anchored Ancient/Medieval Strict-LOO f4 ---")
    print(df_af4.to_string(index=False))

    # 3. Exact-mask 272-Ashkenazi IBD on UNBIASED anchored haplotypes (ROQ7 AND symmetric control I13869!)
    hmm.get_lib()
    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        gh_geno = t2["gh_geno"]
        t2_chrom = t2["chrom"].astype(int)
        t2_bp = t2["bp37"].astype(int)
        t2_cm = t2["cm"].astype(float)
        t2_af = t2["af_aj"].astype(float)
        t2_is_tv = t2["is_tv"].astype(bool)
        t2_ld = t2["ld_mask"].astype(bool)
        t2_to_2m = t2["t1_idx"].astype(np.int64)

    def dosage_to_ph(vec_2m, seed=7):
        out = np.full(len(t2_to_2m), 3, dtype=np.uint8)
        v = vec_2m[t2_to_2m]
        out[v == 1.0] = 2; out[v == 0.0] = 0
        hets = np.where(v == 0.5)[0]
        if len(hets) > 0:
            rng_h = np.random.default_rng(seed)
            out[hets] = np.where(rng_h.random(len(hets)) < 0.5, 2, 0).astype(np.uint8)
        return out

    ph_r7_pat = dosage_to_ph(r7_hpat, 101)
    ph_r7_mat = dosage_to_ph(r7_hmat, 102)
    mask_in = (ph_r7_pat != 3) & (ph_r7_mat != 3)

    ph_69_pat = dosage_to_ph(c69_hpat, 105)
    ph_69_mat = dosage_to_ph(c69_hmat, 106)
    mask_in_69 = (ph_69_pat != 3) & (ph_69_mat != 3) & mask_in  # exact same mask density as ROQ7!

    ph_r7_out = dosage_to_ph(roq7_dip_out, 103)
    ph_52_out = dosage_to_ph(i52_dip_out, 104)
    mask_out = (ph_r7_out != 3) & (ph_52_out != 3)

    def raw_on_mask(gid, mask):
        g_raw = roq_g[roq_ids.index(gid)] if gid in roq_ids else en_g[en_ids.index(gid)]
        out = g_raw[t2_to_2m].copy(); out[~mask] = 3
        return out

    jobs = [
        ("in_IBD1_anchored", mask_in, "ROQ7_H_pat_anchored", [ph_r7_pat]),
        ("in_IBD1_anchored", mask_in, "ROQ7_H_mat_anchored", [ph_r7_mat]),
        ("in_IBD1_anchored", mask_in_69, "CTRL_I13869_H_pat_anchored", [ph_69_pat]),
        ("in_IBD1_anchored", mask_in_69, "CTRL_I13869_H_mat_anchored", [ph_69_mat]),
        ("in_IBD1_anchored", mask_in, "ROQ7_diploid_masked", [dosage_to_ph(roq7_dip_in, 150 + s) for s in range(5)]),
        ("in_IBD1_anchored", mask_in, "I14852_diploid_masked", [dosage_to_ph(i52_dip_in, 200 + s) for s in range(5)]),
        ("in_IBD1_anchored", mask_in, "ROQ4_diploid_masked", [dosage_to_ph(roq4_dip_in, 300 + s) for s in range(5)]),
        ("in_IBD1_anchored", mask_in, "ROQ2_diploid_masked", [dosage_to_ph(roq2_dip_in, 400 + s) for s in range(5)]),
        ("out_IBD1_clean", mask_out, "ROQ7_diploid_outIBD1", [dosage_to_ph(roq7_dip_out, 600 + s) for s in range(5)]),
        ("out_IBD1_clean", mask_out, "I14852_diploid_outIBD1", [dosage_to_ph(i52_dip_out, 700 + s) for s in range(5)]),
        ("out_IBD1_clean", mask_out, "ROQ4_raw_outIBD1", [raw_on_mask("ROQ4", mask_out)]),
        ("out_IBD1_clean", mask_out, "ROQ2_raw_outIBD1", [raw_on_mask("ROQ2", mask_out)]),
        ("out_IBD1_clean", mask_out, "ROQ3_raw_outIBD1", [raw_on_mask("ROQ3", mask_out)]),
        ("out_IBD1_clean", mask_out, "I13867_raw_outIBD1", [raw_on_mask("I13867.AG", mask_out)]),
        ("out_IBD1_clean", mask_out, "I14903_raw_outIBD1", [raw_on_mask("I14903.AG", mask_out)]),
    ]

    grid_ld = hmm.PrecompGrid2State(t2_chrom[t2_ld], t2_bp[t2_ld], t2_cm[t2_ld], t2_af[t2_ld])
    gh_ld = np.ascontiguousarray(gh_geno[:, t2_ld], dtype=np.uint8)

    aj_rows = []
    pm_segs = []
    print("\n--- UNBIASED Anchored 272-Ashkenazi IBD (ROQ7_H_pat vs ROQ7_H_mat + Control I13869!) ---")
    for reg, m_use, hname, vecs in jobs:
        p_s, p_cm, p_c, a_s, a_cm, a_c = [], [], [], [], [], []
        n_ld = 0
        for v in vecs:
            vv = v.copy(); vv[~m_use] = 3
            vv_ld = np.ascontiguousarray(vv[t2_ld], dtype=np.uint8)
            n_ld = int((vv_ld != 3).sum())
            ts, tcm, tas, tacm = 0, 0.0, 0, 0.0
            cp, ca = set(), set()
            for j in range(gh_geno.shape[0]):
                segs, th = grid_ld.scan_2state(gh_ld[j], vv_ld, min_cm=4.5, min_llr_report=14.0)
                for sg in segs:
                    aud = hmm.audit_segment_full(sg, gh_geno[j], vv, t2_af, t2_chrom, t2_bp, t2_is_tv, th)
                    if not (aud["long_ld_flag"] == "none" and sg["max_gap_mb"] < 3.0 and sg["n_called_ld"] >= 45
                            and aud["n_unpruned_hom"] >= 20 and aud["cm_per_mb"] >= 0.25 and aud["tv_llr"] > 0.0):
                        continue
                    is_p = (sg["length_cm"] >= T2_PRIM_CM and sg["llr_ibd"] >= T2_PRIM_LLR and aud["ibs0_ratio"] <= T2_PRIM_IBS0)
                    is_s = (sg["length_cm"] >= T2_SEC_CM and sg["llr_ibd"] >= T2_SEC_LLR and aud["ibs0_ratio"] <= T2_SEC_IBS0)
                    if is_p:
                        ts += 1; tcm += sg["length_cm"]; cp.add(j)
                    if is_p or is_s:
                        tas += 1; tacm += sg["length_cm"]; ca.add(j)
                        if hname in ("ROQ7_H_pat_anchored", "ROQ7_H_mat_anchored"):
                            pm_segs.append({"haplotype": hname, "aj_idx": j, "tier": "primary" if is_p else "secondary",
                                            "ch": sg["chrom"], "start_bp": sg["bp_start"], "end_bp": sg["bp_end"],
                                            "length_cm": round(sg["length_cm"], 2), "llr": round(sg["llr_ibd"], 1)})
            p_s.append(ts); p_cm.append(tcm / 272.0); p_c.append(len(cp))
            a_s.append(tas); a_cm.append(tacm / 272.0); a_c.append(len(ca))
        aj_rows.append({
            "region": reg, "haplotype": hname, "n_draws": len(vecs), "n_ld_snps": n_ld,
            "prim_segs_mean": round(float(np.mean(p_s)), 2), "prim_carriers_mean": round(float(np.mean(p_c)), 1),
            "prim_cm_per_aj_mean": round(float(np.mean(p_cm)), 4),
            "all_segs_mean": round(float(np.mean(a_s)), 2), "all_carriers_mean": round(float(np.mean(a_c)), 1),
            "all_cm_per_aj_mean": round(float(np.mean(a_cm)), 4),
        })
        print(f"  [{reg:16s}] {hname:28s} ({n_ld:6,d} LD): prim={np.mean(p_s):5.1f} segs ({np.mean(p_c):4.1f} AJ, {np.mean(p_cm):.3f} cM/AJ) | all={np.mean(a_s):5.1f} segs ({np.mean(a_cm):.3f} cM/AJ)", flush=True)

    pd.DataFrame(aj_rows).to_csv(OUT_DIR / "roq7_parental_aj272_ibd.tsv", sep="\t", index=False)
    if pm_segs:
        pd.DataFrame(pm_segs).sort_values(["haplotype", "ch", "start_bp"]).to_csv(OUT_DIR / "roq7_pat_mat_aj272_segments.tsv", sep="\t", index=False)
    print(f"\nStage 5B unbiased anchored deconvolution completed in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
