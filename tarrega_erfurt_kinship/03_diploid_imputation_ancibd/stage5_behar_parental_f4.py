#!/usr/bin/env python3
"""
Stage 5: Modern Behar et al. (2013) Jewish Diaspora & Mediterranean f4 (Yoruba outgroup)
on ROQ7_H_pat vs ROQ7_H_mat (Mendelian-deconvolved inside 1,145 cM verified ROQ7 x I14852 IBD1)
and on ROQ7_diploid_outIBD1 vs I14852_diploid_outIBD1 vs ROQ4/ROQ2 comparators.

Strictly public datasets only (Behar et al. 2013 public PLINK panel + AADR v66.p1 public grid).
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
STUDY1_DIR = STUDY_DIR.parent / "01_within_cohort_standing"

SHARED_PUBLIC = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(Path.home() / "jewish-genetics/shared_public")))
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED_PUBLIC / "aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))

sys.path.insert(0, str(STUDY1_DIR))
import run_analysis as s1


def main():
    t0 = time.time()
    hap = np.load(str(WORK_DIR / "roq7_parental_haplotypes.npz"))
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom = t1["chrom"].astype(int)
        bp37 = t1["bp37"].astype(int)
        cm = t1["cm"].astype(float)
        is_tv = t1["is_tv"].astype(bool)
        af_eur = t1["af_eur"].astype(float)

    snp_path = SHARED_PUBLIC / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    kh_prefix = SHARED_PUBLIC / "khazar3_1-22_maf0.01mind0.035geno0.005"
    kh_meta = SHARED_PUBLIC / "khazar3_public_samples.tsv"

    aadr_a1, aadr_a2 = s1.load_aadr_2m_alleles(snp_path, chrom, bp37)
    kh = s1.load_behar2013_aligned(kh_prefix, kh_meta, chrom, bp37, aadr_a1, aadr_a2)
    kh_idx = kh["aadr_idx"]
    kh_geno = kh["geno"]
    kh_pops = np.array(kh["fine_pops"])

    # Exact Study 1 EUR allele-alignment & array-artifact QC filter
    eur_m = np.isin(kh_pops, ["French", "Italian", "Tuscan", "ItalyAbruzzo", "Sicily", "Spaniards", "Orcadian", "Hungarians", "Romanians"])
    p_eur_kh = s1.freq_from_geno(kh_geno[eur_m])
    p_eur_ref = af_eur[kh_idx]
    bad = np.isfinite(p_eur_kh) & np.isfinite(p_eur_ref) & (np.abs(p_eur_kh - p_eur_ref) > 0.25)
    keep = ~bad
    kh_idx = kh_idx[keep]
    kh_geno = np.ascontiguousarray(kh_geno[:, keep])
    p_eur_kh = p_eur_kh[keep]
    p_eur_ref = p_eur_ref[keep]
    ok_e = np.isfinite(p_eur_kh) & np.isfinite(p_eur_ref)
    r_eur = float(np.corrcoef(p_eur_kh[ok_e], p_eur_ref[ok_e])[0, 1])
    diff_eur = float(np.mean(p_eur_kh[ok_e] - p_eur_ref[ok_e]))
    assert r_eur > 0.992 and abs(diff_eur) < 0.005, f"EUR alignment gate failed: r={r_eur}, diff={diff_eur}"
    print(f"Behar 2013 aligned cleanly: {len(kh_idx):,} SNPs, EUR r={r_eur:.6f}, mean_diff={diff_eur:+.5f}", flush=True)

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

    targets = [
        ("ROQ7_H_pat_inIBD1", hap["roq7_hpat_in"].astype(np.float64)[kh_idx]),
        ("ROQ7_H_mat_inIBD1", hap["roq7_hmat_in"].astype(np.float64)[kh_idx]),
        ("ROQ7_diploid_inIBD1", hap["roq7_dip_in"].astype(np.float64)[kh_idx]),
        ("ROQ7_diploid_outIBD1", hap["roq7_dip_out"].astype(np.float64)[kh_idx]),
        ("I14852_diploid_inIBD1", hap["i52_dip_in"].astype(np.float64)[kh_idx]),
        ("I14852_diploid_outIBD1", hap["i52_dip_out"].astype(np.float64)[kh_idx]),
        ("ROQ4_diploid_inIBD1", hap["roq4_dip_in"].astype(np.float64)[kh_idx]),
        ("ROQ2_diploid_inIBD1", hap["roq2_dip_in"].astype(np.float64)[kh_idx]),
    ]
    axes = [
        ("Sephardic_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Sephardic_Jews"]),
        ("MoroccoJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Morocco_Jews"]),
        ("MaghrebiJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["Maghrebi_Jews_All"]),
        ("ItalyJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["ItalyJew"]),
        ("FranceJew_over_AshkE", p_kh["Ashkenazi_East"], p_kh["FranceJewF"]),
        ("Spaniards_over_ItalySouth", p_kh["Italy_South"], p_kh["Spaniards"]),
        ("Moroccans_over_Sicily", p_kh["Sicily"], p_kh["Moroccans"]),
        ("EastEur_over_Sicily", p_kh["Sicily"], p_kh["EastEur_PolLith"]),
    ]

    rows = []
    for tname, p3, p4 in axes:
        for hname, px in targets:
            ea, sa, za, na, _ = s1.compute_f4_jackknife(p_yor, px, p3, p4, ch_k, cm_k, mask=None)
            et, st, zt, nt, _ = s1.compute_f4_jackknife(p_yor, px, p3, p4, ch_k, cm_k, mask=tv_k)
            rows.append({"test": tname, "haplotype": hname, "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                         "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    # Direct head-to-head f4(Yoruba, Pop; ROQ7_H_mat, ROQ7_H_pat): positive => Pop pulls toward H_pat over H_mat!
    hpat = hap["roq7_hpat_in"].astype(np.float64)[kh_idx]
    hmat = hap["roq7_hmat_in"].astype(np.float64)[kh_idx]
    for pop_lbl in ["Ashkenazi_East", "Ashkenazi_West", "Ashkenazi_All", "FranceJewF", "ItalyJew", "Sephardic_Jews", "Morocco_Jews", "Maghrebi_Jews_All", "Spaniards", "Moroccans", "EastEur_PolLith"]:
        ea, sa, za, na, _ = s1.compute_f4_jackknife(p_yor, p_kh[pop_lbl], hmat, hpat, ch_k, cm_k, mask=None)
        et, st, zt, nt, _ = s1.compute_f4_jackknife(p_yor, p_kh[pop_lbl], hmat, hpat, ch_k, cm_k, mask=tv_k)
        rows.append({"test": f"Direct_{pop_lbl}_Hpat_over_Hmat", "haplotype": "ROQ7_H_pat_vs_H_mat", "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                     "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2)})

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "roq7_parental_behar_f4.tsv", sep="\t", index=False)
    print("\n--- Behar 2013 Parental-Side f4 Summary (Direct H_pat vs H_mat + Key Axes) ---")
    print(df[df["haplotype"].isin(["ROQ7_H_pat_vs_H_mat", "ROQ7_H_pat_inIBD1", "ROQ7_H_mat_inIBD1", "ROQ7_diploid_outIBD1", "I14852_diploid_outIBD1"])].to_string(index=False))
    print(f"\nCompleted Behar 2013 parental f4 in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
