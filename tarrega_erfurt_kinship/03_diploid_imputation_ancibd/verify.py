#!/usr/bin/env python3
"""Standalone verification suite for 03_diploid_imputation_ancibd (7 suites)."""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def load_tsv(name: str) -> list[dict]:
    p = OUT / name
    assert p.exists() and p.stat().st_size > 100, f"Missing or empty output: {p}"
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def suite1_public_boundary_and_inputs():
    inp = load_tsv("inputs.tsv")
    assert len(inp) >= 60, f"Expected >=60 public inputs in manifest, found {len(inp)}"
    for r in inp:
        assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0
    forbidden = re.compile(r"\b(child_wgs|child_arr|mom_arr|FAM_CHILD|FAM_MOTHER|Roz|Harry|dna-analysis|dna-phase)\b")
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(errors="ignore")
        m = forbidden.search(txt)
        assert m is None, f"Private token {m.group(0)} found in {p.name}"
    print(f"PASS Suite 1: Strict public-data boundary & {len(inp)}-entry SHA-256 manifest verified.")


def suite2_bam_qc_damage_and_uniparental():
    qc = load_tsv("bam_qc_damage.tsv")
    assert len(qc) == 32, f"Expected 32 BAM QC rows, found {len(qc)}"
    by_s = {r["sample_id"]: r for r in qc}
    # Empirical damage split: Erfurt UDG-half (pos2 <= 1.2%) vs Tarrega non-UDG (pos2 >= 3.5%)
    for r in qc:
        c2 = float(r["ct_5p_pos2_pct"])
        if r["cohort"] == "Tarrega_1348":
            assert c2 >= 3.5, f"Unexpected low non-UDG pos2 C->T for {r['sample_id']}: {c2}"
        else:
            assert c2 <= 1.2, f"Unexpected high UDG-half pos2 C->T for {r['sample_id']}: {c2}"
    assert by_s["ROQ7"]["sex_call"] == "M" and by_s["I14852.AG.TW"]["sex_call"] == "F"
    assert int(by_s["ROQ7"]["aut_mapped_reads"]) > 1_200_000

    uni = {(r["sample_id"], r["locus"]): r for r in load_tsv("uniparental_pileup.tsv")}
    assert int(uni[("ROQ7_vs_I14852.AG.TW", "MT_pairwise_diff")]["n_derived_vs_rcrs"]) == 14
    assert int(uni[("ROQ7_vs_I14852.AG", "MT_pairwise_diff")]["n_derived_vs_rcrs"]) == 12

    y_rows = [r for r in load_tsv("chry_derived_snps.tsv") if r["sample_id"] == "ROQ7"]
    n_e2 = sum(1 for r in y_rows if r["haplogroup"].startswith("E2"))
    assert n_e2 >= 30, f"Expected >=30 derived E2 ISOGG SNPs in ROQ7, found {n_e2}"
    print(f"PASS Suite 2: 32 BAM damage/sex calls, MT 14 fixed diffs, and ROQ7 Y-DNA E2 ({n_e2} derived SNPs) verified.")


def suite3_raw_bam_readv2_and_kin():
    kin = {(r["Pair"], r["mode"]): r for r in load_tsv("kin_official_results.tsv")}
    assert kin[("I14852.AG.TW_._I14852.AG", "all_snps")]["Relatedness"] == "Identical"
    assert kin[("I14904.AG_._I13869.AG", "all_snps")]["Relatedness"] == "Parent-Child"
    assert kin[("I14850.AG_._I14853.AG", "all_snps")]["Relatedness"] == "Parent-Child"
    assert kin[("I14852.AG.TW_._ROQ7", "all_snps_cross_p0")]["Relatedness"] == "Second Degree"
    assert kin[("I14852.AG.TW_._ROQ7", "tv_only_cross_p0")]["Relatedness"] == "Second Degree"
    assert kin[("I14852.AG.TW_._ROQ7", "all_snps")]["Relatedness"] == "Third Degree"
    assert float(kin[("I14852.AG.TW_._ROQ7", "all_snps_cross_p0")]["k2"]) == 0.0

    rv = {(r["PairIndividuals"], r["mode"]): r for r in load_tsv("readv2_results.tsv")}
    assert rv[("I14852.AG.TW,I14852.AG", "all_snps")]["Rel"] == "IdenticalTwins/SameIndividual"
    assert rv[("I14904.AG,I13869.AG", "all_snps")]["Rel"] == "First Degree"
    assert rv[("I14850.AG,I14853.AG", "all_snps")]["Rel"] == "First Degree"
    assert rv[("I14852.AG,ROQ7", "all_snps_cross_p0")]["Rel"] == "Second Degree"
    assert rv[("I14852.AG.TW,ROQ7", "all_snps_cross_p0")]["Rel"] == "Third Degree"
    assert 0.90 < float(rv[("I14852.AG.TW,ROQ7", "all_snps_cross_p0")]["P0_mean"]) < 0.92
    print("PASS Suite 3: Official raw-BAM KIN & READv2 controls and ROQ7 x I14852 boundary calls verified.")


def suite4_glimpse2_and_ancibd():
    iqc = {r["sample_id"]: r for r in load_tsv("imputation_qc.tsv")}
    assert len(iqc) == 32
    assert float(iqc["I14852.AG.TW"]["frac_gp99"]) > 0.83
    assert float(iqc["ROQ7"]["frac_gp99"]) > 0.65

    ap = {tuple(sorted((r["iid1"], r["iid2"]))): r for r in load_tsv("ancibd_pair_summary.tsv")}
    assert len(ap) == 496, f"Expected 496 pairs, found {len(ap)}"
    assert float(ap[("I14852.AG", "I14852.AG.TW")]["sum_ibd1_ge8"]) > 3450.0
    assert float(ap[("I13869.AG", "I14904.AG")]["sum_ibd1_ge8"]) > 3150.0
    assert float(ap[("I14850.AG", "I14853.AG")]["sum_ibd1_ge8"]) > 3100.0
    r7 = ap[("I14852.AG.TW", "ROQ7")]
    assert 770.0 < float(r7["sum_ibd1_ge8"]) < 800.0
    assert float(r7["sum_ibd2_ge8"]) == 0.0 and float(r7["sum_chrx_ge8"]) == 0.0
    assert float(ap[("I14852.AG", "ROQ7")]["sum_chrx_ge8"]) == 0.0
    print("PASS Suite 4: GLIMPSE2 imputation QC & 496-pair ancIBD positive controls / chrX=0 verified.")


def suite5_uhmm_raw_p0_and_pedigree_posterior():
    uh = {r["pair_label"]: r for r in load_tsv("uhmm_pair_summary.tsv")}
    assert float(uh["CTRL_IDENT_I14852"]["ibd2_ge5_cm"]) > 3500.0
    assert float(uh["CTRL_1ST_LOWCOV"]["ibd1_ge8_cm"]) > 3500.0 and float(uh["CTRL_1ST_LOWCOV"]["ibd2_ge5_cm"]) < 20.0
    assert float(uh["CTRL_1ST_HIGHCOV"]["ibd1_ge8_cm"]) > 3500.0
    f_tw = uh["FOCUS_ROQ7_x_I14852TW"]
    f_ag = uh["FOCUS_ROQ7_x_I14852AG"]
    assert 1160.0 < float(f_tw["ibd1_ge8_cm"]) < 1210.0 and int(f_tw["n_ge8"]) == 28
    assert 1200.0 < float(f_ag["ibd1_ge8_cm"]) < 1260.0
    assert float(f_tw["ibd2_ge5_cm"]) < 15.0

    # Sensitivity grid stability across 6 parameterizations
    sens = [r for r in load_tsv("roq7_i14852_uhmm_sensitivity.tsv") if r["pair"] == "ROQ7_x_I14852.AG.TW"]
    assert len(sens) == 6
    vals = [float(r["sum_ge8"]) for r in sens]
    assert min(vals) > 1140.0 and max(vals) < 1200.0

    # Imputation-free raw AADR 2M p0 verification
    ver = {(r["partition"], r["pair"]): r for r in load_tsv("roq7_i14852_uhmm_raw_p0_verify.tsv")}
    p_both = float(ver[("A_in_BOTH_ancIBD_and_uHMM", "ROQ7xI14852.TW")]["p0_all"])
    p_miss = float(ver[("B_in_uHMM_ONLY_missed_by_ancIBD", "ROQ7xI14852.TW")]["p0_all"])
    p_out = float(ver[("D_OUTSIDE_BOTH_ancIBD_and_uHMM", "ROQ7xI14852.TW")]["p0_all"])
    assert p_both < 0.132 and p_miss < 0.132 and p_out > 0.165, f"Raw p0 verification failed: {p_both}, {p_miss}, {p_out}"

    # Sex-specific Bayesian pedigree posterior
    post = load_tsv("roq7_i14852_pedigree_posterior.tsv")
    assert float(f_tw["ibd1_ge8_cm"]) == 1183.0
    # Stored probabilities use equal weights per pedigree. The synthesis gives
    # each degree equal weight, averaging over 3, 5 and 1 pedigrees respectively.
    for column, expected in (("post_1d_sum", 0.896), ("post_2d_sum_n", 0.933), ("post_4d_full", 0.962)):
        groups = [[float(r[column]) for r in post if r["pedigree_class"].startswith(d)]
                  for d in ("2nd_", "3rd_", "4th_")]
        assert [len(g) for g in groups] == [3, 5, 1] and len(post) == 9
        assert abs(sum(map(sum, groups)) - 1) < 0.0005
        means = [sum(g) / len(g) for g in groups]
        assert abs(means[1] / sum(means) - expected) < 0.0006 and means[2] == 0
    print(f"PASS Suite 5: uHMM (1,183.0 cM, 6-grid stable), raw AADR p0 ({p_miss:.4f} vs {p_out:.4f}), and equal-degree pedigree posteriors verified.")


def suite6_parental_deconvolution_h1_over_h2b():
    af4 = {(r["test"], r["haplotype"]): r for r in load_tsv("roq7_parental_f4.tsv")}
    bf4 = {(r["test"], r["haplotype"]): r for r in load_tsv("roq7_parental_behar_f4.tsv")}
    aj = {(r["region"], r["haplotype"]): r for r in load_tsv("roq7_parental_aj272_ibd.tsv")}

    # Direct H_pat vs H_mat contrasts show zero paternal Ashkenazi/Erfurt-ME excess (refuting H2b)
    assert abs(float(af4[("Direct_ErfurtME_pull_Hpat_over_Hmat", "ROQ7_H_pat_vs_H_mat")]["all_z"])) < 1.5
    assert abs(float(bf4[("Contrast_AshkE_vs_Maghrebi_Hpat_minus_Hmat", "ROQ7_H_pat_vs_H_mat")]["all_z"])) < 1.5
    assert abs(float(bf4[("Contrast_AshkE_vs_Sephardic_Hpat_minus_Hmat", "ROQ7_H_pat_vs_H_mat")]["all_z"])) < 1.5

    # Both H_pat and H_mat pull strongly Ashkenazi over Maghrebi; ROQ7_outIBD1 stays Erfurt-ME & Ashkenazi shifted
    assert float(bf4[("MaghrebiJew_over_AshkE", "ROQ7_H_pat_anchored")]["all_z"]) < -2.5
    assert float(bf4[("MaghrebiJew_over_AshkE", "ROQ7_H_mat_anchored")]["all_z"]) < -2.5
    assert float(bf4[("MaghrebiJew_over_AshkE", "ROQ7_diploid_outIBD1")]["all_z"]) < -4.0
    assert float(af4[("LOO_Tarrega_over_ErfurtME", "ROQ7_diploid_outIBD1")]["all_z"]) < -2.0
    assert float(af4[("LOO_ErfurtME_over_ErfurtEU", "ROQ7_diploid_outIBD1")]["all_z"]) > 2.5

    # 272-AJ IBD: symmetric control I13869 balanced; ROQ7_H_mat carries >= ROQ7_H_pat across >= 7 autosomes!
    c_pat = float(aj[("in_IBD1_anchored", "CTRL_I13869_H_pat_anchored")]["all_cm_per_aj_mean"])
    c_mat = float(aj[("in_IBD1_anchored", "CTRL_I13869_H_mat_anchored")]["all_cm_per_aj_mean"])
    assert 0.80 <= c_pat / c_mat <= 1.25, f"Symmetric control I13869 imbalanced: {c_pat} vs {c_mat}"
    r_pat = float(aj[("in_IBD1_anchored", "ROQ7_H_pat_anchored")]["all_cm_per_aj_mean"])
    r_mat = float(aj[("in_IBD1_anchored", "ROQ7_H_mat_anchored")]["all_cm_per_aj_mean"])
    assert r_pat > 0.80 and r_mat > 1.20 and r_mat > r_pat

    pm = load_tsv("roq7_pat_mat_aj272_segments.tsv")
    ch_pat = {int(r["ch"]) for r in pm if r["haplotype"] == "ROQ7_H_pat_anchored"}
    ch_mat = {int(r["ch"]) for r in pm if r["haplotype"] == "ROQ7_H_mat_anchored"}
    assert len(ch_pat) >= 7 and len(ch_mat) >= 8
    print(f"PASS Suite 6: Mendelian-anchored H1 over H2b verified (H_pat={r_pat:.3f} [{len(ch_pat)} chrs], H_mat={r_mat:.3f} [{len(ch_mat)} chrs] cM/AJ; ctrl={c_pat:.3f}/{c_mat:.3f}).")


def suite7_figures():
    for fn in (
        "fig1_diploid_ibd_karyogram_and_audit.pdf", "fig1_diploid_ibd_karyogram_and_audit.png",
        "fig2_pedigree_posterior_and_cross_method.pdf", "fig2_pedigree_posterior_and_cross_method.png",
        "fig3_parental_deconvolution_h1_vs_h2b.pdf", "fig3_parental_deconvolution_h1_vs_h2b.png",
    ):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 30_000, f"Missing or too small figure: {p}"
    print("PASS Suite 7: All 6 vector PDF and raster PNG figures verified.")


if __name__ == "__main__":
    suite1_public_boundary_and_inputs()
    suite2_bam_qc_damage_and_uniparental()
    suite3_raw_bam_readv2_and_kin()
    suite4_glimpse2_and_ancibd()
    suite5_uhmm_raw_p0_and_pedigree_posterior()
    suite6_parental_deconvolution_h1_over_h2b()
    suite7_figures()
    print("\nALL 7 VERIFICATION SUITES PASSED.")
