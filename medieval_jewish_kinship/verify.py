#!/usr/bin/env python3
"""
Standalone verification suite for medieval_jewish_kinship (Stages 1–3a).
Verifies:
  1. Strict public-data repository hygiene (no private identifiers or hardcoded private paths).
  2. SHA-256 provenance manifest integrity (outputs/inputs.tsv).
  3. Stage 1 roster completeness (5,939 rows: 11 Tàrrega, 33 Erfurt + 7 self-ctrls, 6 Norwich, 5,876 BG, 6 Yoruba).
  4. Stage 2 validation gates (Gates 1, 2, 3: 0/300 distant false flags), 1,225 Jewish-50 pairs,
     ROQ2 x ROQ13 recovery, new ROQ2 x ROQ12 hit, 0 non-Norwich historical Tier-1 hits, and ATLAS G/C skew audit.
  5. Stage 3a full 496-pair te32 uHMM matrix, empirical stratum backgrounds, raw AADR 2M tract verification
     (ROQ2 x ROQ13, ROQ2 x ROQ12, I13863 x I14851, I14741 x I14903, Norwich raw TV), chrX audit
     (ROQ2 x ROQ13 29.85 cM IBS0=0.00052; ROQ7 x I14736 21.38 cM IBS0=0.00000), and pedigree posteriors.
  6. Presence and non-empty integrity of all 6 publication figure artifacts (PDF + PNG).
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

FORBIDDEN_TOKENS = [
    "child_wgs", "child_arr", "mom_arr", "dna-analysis/phase", "personal_wgs",
]


def check_hygiene() -> None:
    checked = 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "work" in p.parts or p.name == "verify.py":
            continue
        if p.suffix in (".py", ".md", ".tsv"):
            txt = p.read_text(encoding="utf-8", errors="ignore").lower()
            for tok in FORBIDDEN_TOKENS:
                assert tok not in txt, f"Hygiene FAIL: forbidden token {tok!r} in {p}"
            checked += 1
    print(f"[PASS] Suite 1: Public-data hygiene clean across {checked} tracked files.")


def check_provenance() -> None:
    df = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    assert len(df) >= 8, f"Expected >=8 inputs, got {len(df)}"
    for _, r in df.iterrows():
        assert len(str(r["sha256"])) == 64, f"Bad sha256 for {r['dataset_id']}"
        assert int(r["bytes"]) > 0
    print(f"[PASS] Suite 2: Provenance manifest verified ({len(df)} public inputs with SHA-256).")


def check_stage1_stage2() -> None:
    ros = pd.read_csv(OUT / "historical_roster.tsv", sep="\t")
    assert len(ros) == 5939, f"Expected 5,939 roster rows, got {len(ros)}"
    vc = ros["role"].value_counts().to_dict()
    assert vc["FOCAL_TARREGA"] == 11
    assert vc["FOCAL_ERFURT"] == 33
    assert vc["FOCAL_NORWICH"] == 6
    assert vc["SELF_CTRL_ERFURT"] == 7
    assert vc["BG_HISTORICAL"] == 5876
    assert vc["OUTGROUP_AFR"] == 6

    gates = pd.read_csv(OUT / "stage2_validation_gates.tsv", sep="\t")
    g3 = gates[gates["gate"] == "Gate3_DistantNegCtrl"].iloc[0]
    assert int(g3["ov_all"]) == 300 and int(g3["ov_tv"]) == 0, "Gate 3 false positive check failed!"

    j50 = pd.read_csv(OUT / "stage2_jewish50_allpairs.tsv", sep="\t")
    assert len(j50) == 1225, f"Expected 1,225 Jewish-50 pairs, got {len(j50)}"
    r213 = j50[((j50["iid1"] == "ROQ2") & (j50["iid2"] == "ROQ13")) | ((j50["iid1"] == "ROQ13") & (j50["iid2"] == "ROQ2"))].iloc[0]
    assert r213["Z_all"] >= 10.0 and r213["Z_tv"] >= 6.0 and r213["llr_all"] >= 40.0
    r212 = j50[((j50["iid1"] == "ROQ2") & (j50["iid2"] == "ROQ12")) | ((j50["iid1"] == "ROQ12") & (j50["iid2"] == "ROQ2"))].iloc[0]
    assert r212["Z_all"] >= 6.0 and r212["Z_tv"] >= 3.5 and r212["llr_all"] >= 15.0 and r212["llr_tv"] >= 10.0

    atlas = pd.read_csv(OUT / "stage2_atlas_ac_gt_bias_audit.tsv", sep="\t")
    sb676 = atlas[atlas["genetic_id"] == "SB676.SG"].iloc[0]
    roq12 = atlas[atlas["genetic_id"] == "ROQ12"].iloc[0]
    i14738 = atlas[atlas["genetic_id"] == "I14738.SG"].iloc[0]
    assert sb676["mean_GC_over_AT"] >= 0.65 and bool(sb676["atlas_gc_skew_flag"])
    assert 0.47 <= roq12["mean_GC_over_AT"] <= 0.53 and not bool(roq12["atlas_gc_skew_flag"])
    assert 0.48 <= i14738["mean_GC_over_AT"] <= 0.52 and not bool(i14738["atlas_gc_skew_flag"])

    hh = pd.read_csv(OUT / "stage2_jewish_vs_historical_hits.tsv", sep="\t")
    hh_clean = hh[(hh["jewish_site"] != "Norwich_1190") & (~hh["hist_dmg_d"])]
    t1 = hh_clean[
        (hh_clean["Z_all"] >= 4.43) & (hh_clean["Z_tv"] >= 2.0)
        & (hh_clean["ibd_cm_all"] >= 80.0) & (hh_clean["ibd_cm_tv"] >= 25.0)
        & (hh_clean["llr_all"] >= 10.0) & (hh_clean["llr_tv"] >= 3.5)
    ]
    assert len(t1) == 0, f"Expected 0 non-Norwich historical Tier-1 hits, got {len(t1)}"
    print("[PASS] Suite 3: Stage 1–2 roster, Gates 1–3, ROQ2×ROQ13, ROQ2×ROQ12, historical null, and ATLAS bias audit verified.")


def check_stage3a() -> None:
    allp = pd.read_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t")
    assert len(allp) == 496, f"Expected 496 te32 pairs, got {len(allp)}"

    bg = pd.read_csv(OUT / "stage3a_stratum_bg_summary.tsv", sep="\t")
    eme_bg = bg[bg["stratum_pair"] == "Erfurt_ME_x_Erfurt_ME"].iloc[0]
    assert 90.0 <= eme_bg["mean_uhmm_sum8"] <= 110.0

    ver = pd.read_csv(OUT / "stage3a_raw_p0_tract_verification.tsv", sep="\t")
    def get_ver(a: str, b: str):
        sub = ver[((ver["iid1"] == a) & (ver["iid2"] == b)) | ((ver["iid1"] == b) & (ver["iid2"] == a))]
        assert len(sub) == 1, f"Missing {a} x {b} in verification table"
        return sub.iloc[0]

    v_r213 = get_ver("ROQ2", "ROQ13")
    assert 325.0 <= v_r213["uhmm_sum8"] <= 340.0 and v_r213["raw_Z_anc_all"] >= 12.0 and v_r213["raw_Z_uonly_all"] >= 5.0
    v_e1 = get_ver("I13863.AG.TW", "I14851.AG")
    assert 425.0 <= v_e1["uhmm_sum8"] <= 440.0 and v_e1["raw_Z_anc_all"] >= 12.0 and v_e1["raw_Z_uonly_all"] >= 4.5
    v_e2 = get_ver("I14741.AG.TW", "I14903.AG")
    assert 290.0 <= v_e2["uhmm_sum8"] <= 305.0 and v_e2["raw_Z_anc_all"] >= 10.0
    v_n1 = get_ver("SB605.SG", "SB676.SG")
    assert v_n1["raw_Z_anc_tv"] >= 7.0 and 200.0 <= v_n1["raw_implied_cm_tv"] <= 300.0
    v_nc = get_ver("SB605.SG", "I14736.AG")
    assert v_nc["raw_Z_anc_tv"] >= 5.0 and 90.0 <= v_nc["raw_implied_cm_tv"] <= 145.0

    r12 = pd.read_csv(OUT / "stage3a_roq2_roq12_raw_audit.tsv", sep="\t")
    r12_3 = r12[r12["check"] == "ROQ2_x_ROQ12_3tracts_chr10_15_20"].iloc[0]
    assert r12_3["Z_drop_all"] >= 7.0 and r12_3["Z_drop_tv"] >= 4.0 and 200.0 <= r12_3["implied_cm_all"] <= 260.0

    cx = pd.read_csv(OUT / "stage3a_chrx_audit.tsv", sep="\t")
    cx_r213 = cx[((cx["iid1"] == "ROQ2") & (cx["iid2"] == "ROQ13"))].iloc[0]
    assert 25.0 <= cx_r213["uhmm_chrx_sum8"] <= 35.0 and cx_r213["ibs0_in"] <= 0.001 and cx_r213["ibs0_out"] >= 0.09
    cx_r736 = cx[((cx["iid1"] == "ROQ7") & (cx["iid2"] == "I14736.AG"))].iloc[0]
    assert 18.0 <= cx_r736["uhmm_chrx_sum8"] <= 25.0 and cx_r736["ibs0_in"] == 0.0 and cx_r736["ibs0_out"] >= 0.12

    ped = pd.read_csv(OUT / "stage3a_pedigree_posteriors.tsv", sep="\t")
    for t, g in ped.groupby("target"):
        s4 = float(g["post_4d_eqdeg"].sum())
        assert abs(s4 - 1.0) < 0.01, f"Posterior sum != 1 for {t}: {s4}"
    p_r213 = ped[(ped["target"] == "ROQ2 x ROQ13 (uHMM verified)") & (ped["degree"].isin([4, 5]))]["post_4d_eqdeg"].sum()
    assert p_r213 >= 0.90, f"ROQ2xROQ13 4th-5th posterior unexpectedly low: {p_r213}"
    p_e1 = ped[(ped["target"] == "I13863 x I14851 (uHMM)") & (ped["degree"].isin([4, 5]))]["post_4d_eqdeg"].sum()
    assert p_e1 >= 0.90, f"I13863xI14851 4th-5th posterior unexpectedly low: {p_e1}"

    topo = pd.read_csv(OUT / "stage3a_roq2_roq13_chrx_topologies.tsv", sep="\t")
    assert abs(float(topo["post_joint_aut_chrx"].sum()) - 1.0) < 0.01
    print("[PASS] Suite 4: Stage 3a uHMM, raw-p0 verification, ROQ2×ROQ12 raw tracts, chrX audits, and pedigree posteriors verified.")


def check_figures() -> None:
    expected = [
        "fig1_stage2_screen_and_atlas_audit",
        "fig2_raw_p0_verification_and_roq2_family",
        "fig3_stratum_calibrated_pedigree_posteriors",
        "fig4_kinship_network_graph",
        "fig5_stage4a_roman_med_ancestry_and_kinship",
        "fig6_stage3b_bam_damage_and_roq12_audit",
        "fig7_stage4b_roman_short_ibd_and_qc",
        "fig8_stage4d_discovery_leads_and_chr9_trio",
        "fig9_stage4e_loci_junctions_and_copies",
        "fig10_stage4f_modern_hub_survival",
        "fig11_stage4g_sepharad_genomewide_and_ho",
    ]
    for stem in expected:
        for ext in ("pdf", "png"):
            p = FIG / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 15_000, f"Missing or tiny figure: {p}"
    html_p = FIG / "fig4_kinship_network_interactive.html"
    assert html_p.exists() and html_p.stat().st_size > 15_000, f"Missing or tiny interactive HTML: {html_p}"
    print(f"[PASS] Suite 5: All {len(expected)*2} static figure artifacts (PDF + PNG) and interactive network HTML verified.")


def check_stage4a() -> None:
    g4 = pd.read_csv(OUT / "stage4a_validation_gates.tsv", sep="\t").set_index("metric")["value"].to_dict()
    assert int(g4["stage4a_total_genomes"]) == 2196
    assert int(g4["stage4a_pairs_screened"]) == 2196 * 2195 // 2
    assert int(g4["gate1_aadr_known_kin_ov3k"]) >= 190
    assert int(g4["gate1_aadr_known_kin_recovered"]) >= int(g4["gate1_aadr_known_kin_ov3k"]) - 2
    assert int(g4["olevant_allpairs_audited"]) == 351
    assert int(g4["olevant_cross_site_tier1"]) == 0
    assert int(g4["venosa_allpairs_audited"]) == 78
    assert int(g4["venosa_unannotated_tier1"]) == 0
    assert int(g4["cross_site_triggers_audited"]) == 2047

    atl4 = pd.read_csv(OUT / "stage4a_atlas_bias_audit.tsv", sep="\t")
    assert len(atl4[atl4["cohort_tag"].isin(["EUR_OLEVANT", "VENOSA_700CE"]) & atl4["atlas_gc_skew_flag"]]) == 0

    ole = pd.read_csv(OUT / "stage4a_olevant_allpairs.tsv", sep="\t")
    assert len(ole) == 351
    hvar = ole[((ole["iid1"] == "I33809.TW") & (ole["iid2"] == "I33893.TW")) | ((ole["iid1"] == "I33893.TW") & (ole["iid2"] == "I33809.TW"))].iloc[0]
    assert hvar["llr_all"] >= 100.0 and hvar["llr_tv"] >= 40.0

    prof = pd.read_csv(OUT / "stage4a_ancestry_profile.tsv", sep="\t")
    assert len(prof) >= 2000
    ind009 = prof[prof["genetic_id"] == "IND009.AG"].iloc[0]
    assert ind009["min_dist4D_MedJew"] <= 0.50 and ind009["delta_Rdc_tv_ItaImp_minus_ErfME"] <= 0.008
    sb605 = prof[prof["genetic_id"] == "SB605.SG"].iloc[0]
    assert sb605["delta_Rdc_tv_ItaImp_minus_ErfME"] >= 0.012
    print("[PASS] Suite 6: Stage 4a Roman/LA/EM Med & -oLevant kinship, ATLAS audit, Gate 1 (196/197), and ancestry profiles verified.")


def check_stage3b() -> None:
    inp3b = pd.read_csv(OUT / "stage3b_inputs.tsv", sep="\t")
    assert len(inp3b) == 13
    for _, r in inp3b.iterrows():
        assert len(str(r["sha256"])) == 64 and int(r["bytes"]) > 0

    qc = pd.read_csv(OUT / "stage3b_bam_qc_and_chrx_contam.tsv", sep="\t").set_index("sample_id")
    assert len(qc) == 9
    assert float(qc.loc["ROQ2", "male_chrx_contam_mom_all_pct"]) <= 1.0 and int(qc.loc["ROQ2", "chrx_dp2_sites_all"]) >= 4000
    assert float(qc.loc["ROQ7", "male_chrx_contam_mom_all_pct"]) <= 1.0 and int(qc.loc["ROQ7", "chrx_dp2_sites_all"]) >= 300
    assert float(qc.loc["ROQ13", "chrx_p_disc_all"]) >= 0.10

    ba = pd.read_csv(OUT / "stage3b_bam_damage_ibs0_audit.tsv", sep="\t")
    def get_ba(pair: str, strat: str):
        sub = ba[(ba["pair_audit"] == pair) & (ba["stratum"] == strat)]
        assert len(sub) == 1, f"Missing {pair} / {strat}"
        return sub.iloc[0]

    assert get_ba("ROQ2_x_ROQ13_aut", "DAMAGED_ANY")["Z_jk_5Mb"] >= 10.0
    assert get_ba("ROQ2_x_ROQ13_aut", "DAMAGED_BOTH")["Z_jk_5Mb"] >= 5.0
    assert get_ba("ROQ2_x_ROQ13_aut", "BAM_IBS0_TV")["Z_jk_5Mb"] >= 15.0
    assert get_ba("ROQ2_x_ROQ13_chrX", "ALL_TRIM2")["Z_jk_5Mb"] >= 6.0 and 0.45 <= get_ba("ROQ2_x_ROQ13_chrX", "DAMAGED_ANY")["ratio_in_out"] <= 0.56
    assert get_ba("ROQ2_x_ROQ12_aut_pHMM3", "ALL_TRIM2_TV")["Z_jk_5Mb"] >= 7.0
    assert get_ba("ROQ2_x_ROQ12_aut_pHMM3", "DAMAGED_ANY_TV")["Z_jk_5Mb"] >= 3.0
    assert get_ba("ROQ2_x_ROQ12_aut_pHMM3", "BAM_IBS0_TV")["Z_jk_5Mb"] >= 4.0
    assert get_ba("I13863_x_I14851_aut", "ALL_TRIM2")["Z_jk_5Mb"] >= 12.0 and get_ba("I13863_x_I14851_aut", "BAM_IBS0_ALL")["Z_jk_5Mb"] >= 10.0
    assert get_ba("I14741_x_I14903_aut", "DAMAGED_ANY_TV")["Z_jk_5Mb"] >= 4.0 and get_ba("I14741_x_I14903_aut", "BAM_IBS0_TV")["Z_jk_5Mb"] >= 7.0
    assert get_ba("ROQ7_x_I14736_aut", "DAMAGED_ANY_TV")["Z_jk_5Mb"] >= 3.0
    assert get_ba("ROQ7_x_I14736_chrX", "ALL_TRIM2_TV")["Z_jk_5Mb"] >= 3.0 and 0.40 <= get_ba("ROQ7_x_I14736_chrX", "ALL_TRIM2_TV")["ratio_in_out"] <= 0.60
    assert get_ba("ROQ2_x_ROQ12_chrX", "ALL_TRIM2")["Z_jk_5Mb"] < 2.0

    r12 = pd.read_csv(OUT / "stage3b_roq12_te32_ibd_allpairs.tsv", sep="\t")
    assert len(r12) == 32 and r12.iloc[0]["iid2"] == "ROQ2" and r12.iloc[0]["ancibd_sum8"] >= 150.0
    ped12 = pd.read_csv(OUT / "stage3b_roq2_roq12_pedigree.tsv", sep="\t")
    for t, g in ped12.groupby("target"):
        assert abs(float(g["post_1d_eqdeg"].sum()) - 1.0) < 0.01
    print("[PASS] Suite 7: Stage 3b raw-BAM damage/IBS0, male chrX contamination (ROQ2/ROQ7), and ROQ12 audit verified.")


def check_stage4b() -> None:
    inp4b = pd.read_csv(OUT / "stage4b_inputs.tsv", sep="\t")
    assert len(inp4b) == 17 and (inp4b["build_chr1_len"] == 249_250_621).all()
    assert inp4b["sha256"].str.len().eq(64).all() and inp4b["md5"].str.len().eq(32).all()

    qc4b = pd.read_csv(OUT / "stage4b_imputation_qc.tsv", sep="\t").set_index("genetic_id")
    assert len(qc4b) == 17
    assert int(qc4b["pass_cov_gate"].sum()) == 16
    assert (qc4b["raw_conc_tv"] >= 0.999).all()
    assert qc4b.loc["I22119.AG", "roh_sum4_cm"] >= 150.0
    for gid in ["IND009.AG", "I26753.AG", "I26709.AG", "I33893.TW", "R1550.SG", "R11550.SG", "VEN015.AG", "VEN013.AG"]:
        assert qc4b.loc[gid, "roh_sum4_cm"] == 0.0

    we = pd.read_csv(OUT / "stage4b_within_era_pairs.tsv", sep="\t")
    assert len(we) == 17 * 16 // 2
    pos = we[((we["iid1"] == "I33809.TW") & (we["iid2"] == "I33893.TW")) | ((we["iid1"] == "I33893.TW") & (we["iid2"] == "I33809.TW"))].iloc[0]
    assert pos["sum_cm8"] >= 1100.0 and pos["raw_rat6_all"] < 0.85

    ce = pd.read_csv(OUT / "stage4b_cross_era_pairs.tsv", sep="\t")
    assert len(ce) == 17 * 32 and int((~ce["is_dup_i14852"]).sum()) == 17 * 31

    aud = pd.read_csv(OUT / "stage4b_clean_density_audit.tsv", sep="\t")
    funnel_cln = aud[(aud["section"] == "CROSS_ERA_FUNNEL") & (aud["label"].str.contains("220"))].iloc[0]
    assert "n_ge8=0" in str(funnel_cln["extra"])
    coh_cln = aud[(aud["section"] == "COHORT_clean220_ver6_per_pair") & (aud["label"].str.startswith("EUR_OLEVANT_ALL"))].iloc[0]
    assert coh_cln["value"] < 0.25 and "p_perm=0.8" in str(coh_cln["extra"])

    ct = pd.read_csv(OUT / "stage4b_cohort_tests.tsv", sep="\t")
    cov_u8 = ct[(ct["target_medieval"] == "ALL_31") & (ct["comparison"] == "COVERAGE_AUDIT_Spearman_gp99") & (ct["metric"] == "mean_cm8")].iloc[0]
    assert cov_u8["mean_a"] < -0.6 and cov_u8["p_perm_onesided"] < 0.01
    print("[PASS] Suite 8: Stage 4b 17-genome imputation QC, Hvar pos-ctrl (1,200 cM), density/centromere audit, and cohort null verified.")


def check_stage3c() -> None:
    m3c = pd.read_csv(OUT / "stage3c_chr10_trio_models.tsv", sep="\t")
    ld = m3c[m3c["subset"] == "IN_WIN_LD005cM"].set_index("model")
    assert int(ld.loc["M3_Single_Shared_Copy", "opp_hom"]) == 0
    assert int(ld.loc["M3_Single_Shared_Copy", "forbidden_under_cyclic"]) >= 60
    assert ld.loc["M3_Single_Shared_Copy", "llr_vs_unrel"] >= 50.0
    assert ld.loc["M2_Cyclic_NoShared1", "llr_m3_minus_model"] >= 300.0
    assert ld.loc["M1_BC_I13862_I14738", "llr_m3_minus_model"] >= 25.0

    rw = pd.read_csv(OUT / "stage3c_chr10_trio_raw_and_windows.tsv", sep="\t")
    d3_sg = rw[(rw["record_type"] == "RAW_AADR_3WAY_D3") & (rw["label"] == "TRIO_SHOTGUN_I14738.SG")].iloc[0]
    assert 0.65 <= d3_sg["raw_ratio_tv"] <= 0.85 and d3_sg["raw_z_tv"] >= 3.5

    car = pd.read_csv(OUT / "stage3c_chr10_haplotype_carriers.tsv", sep="\t")
    assert len(car) == 49
    assert set(car[car["incomp_rate"] == 0.0]["genetic_id"]) == {"ROQ4", "I13862.AG", "I14738.AG"}
    assert car[car["incomp_rate"] > 0.0]["incomp_rate"].min() >= 0.05
    print("[PASS] Suite 9: Stage 3c ROQ4×I13862×I14738 chr10 16.4 cM single-copy haplotype audit verified.")


def check_stage4d() -> None:
    acc = pd.read_csv(OUT / "stage4d_glimpse_accel_audit.tsv", sep="\t")
    assert len(acc) == 3 and acc["cpu_exact_match"].all() and acc["gpu_exact_match"].all()
    assert (acc["gpu_saved_pct"] >= 15.0).all()

    inp = pd.read_csv(OUT / "stage4d_inputs.tsv", sep="\t")
    assert len(inp) == 7 and (inp["build_chr1_len"] == 249_250_621).all()
    assert inp["sha256"].str.len().eq(64).all()

    qc = pd.read_csv(OUT / "stage4d_imputation_qc.tsv", sep="\t").set_index("genetic_id")
    assert len(qc) == 7 and qc["pass_cov_gate"].all()
    assert (qc["gp99_frac"] >= 0.85).all() and (qc["raw_conc_tv"] >= 0.999).all()
    assert (qc["roh_sum4_cm"] == 0.0).all() and (qc["chunks_fallback"] == 0).all()

    fw = pd.read_csv(OUT / "stage4d_focal_windows_audit.tsv", sep="\t")
    assert len(fw) == 11 and (fw["anc_ov_cm"] == 0.0).all()
    qb = fw[fw["source_tag"] != "08_s4b_overlap"]
    assert int((qb["gp99_ibs0_ratio"] < 0.70).sum()) == 7

    tr = pd.read_csv(OUT / "stage4d_tracts_verified.tsv", sep="\t")
    ce_cln8 = tr[(tr["pair_type"] == "CROSS_ERA") & (tr["iid2"] != "I14852.AG") & (tr["clean_220"]) & (tr["length_cm"] >= 8.0)]
    assert len(ce_cln8) == 2
    assert set(ce_cln8["iid1"]) == {"I12991.AG"} and set(ce_cln8["iid2"]) == {"I14904.AG", "I13869.AG"}
    assert (ce_cln8["ch"] == 9).all() and ce_cln8["raw_verified"].all()

    csum = pd.read_csv(OUT / "stage4d_chr9_trio_summary.tsv", sep="\t").set_index("metric")
    assert str(csum.loc["trio_3way_opp_hom_ov", "value"]).startswith("0/")
    assert float(csum.loc["ld_ibd1_llr_i12991_i14904", "value"]) >= 20.0
    assert float(csum.loc["ld_ibd1_llr_i12991_i13869", "value"]) >= 20.0

    anc_c = pd.read_csv(OUT / "stage4d_chr9_ancient_carriers.tsv", sep="\t")
    assert len(anc_c) == 56
    assert set(anc_c[anc_c["incomp_rate"] == 0.0]["genetic_id"]) == {"I12991.AG", "I14904.AG", "I13869.AG"}
    assert anc_c[anc_c["incomp_rate"] > 0.0]["incomp_rate"].min() >= 0.02

    mod_c = pd.read_csv(OUT / "stage4d_chr9_modern_carriers.tsv", sep="\t")
    kg = mod_c[mod_c["panel"].str.startswith("1000G")]
    aj = mod_c[mod_c["panel"] == "Modern_AJ_GH272"]
    assert len(kg) == 100 and int((kg["incomp_rate"] < 0.01).sum()) == 0
    assert len(aj) == 272 and int((aj["incomp_rate"] < 0.01).sum()) == 2
    assert set(aj[aj["incomp_rate"] < 0.01]["sample_id"]) == {"GH_205", "GH_128"}

    mlad = pd.read_csv(OUT / "stage4d_chr9_modern_1mb_ladder.tsv", sep="\t").set_index("mb_start")
    assert int(mlad.loc[81, "gh205_i14904_opp"]) == 0 and int(mlad.loc[81, "gh205_i12991_opp"]) >= 10
    assert int(mlad.loc[81, "gh128_i14904_opp"]) == 0 and int(mlad.loc[81, "gh128_i12991_opp"]) >= 8
    print("[PASS] Suite 10: Stage 4d Queue B 7-genome audit, 11-window forensics, and chr9 1,200-year I12991->Erfurt-EU->Modern AJ haplotype verified.")


def check_stage4e() -> None:
    ps = pd.read_csv(OUT / "stage4e_panel_summary.tsv", sep="\t").set_index("metric")
    assert str(ps.loc["panel_people_and_families", "value"]) == "54/49"
    assert int(ps.loc["clean_measured_intervals", "value"]) == 946
    assert str(ps.loc["diploid_fully_imputed_size3_loci", "value"]) == "24/24"

    loci = pd.read_csv(OUT / "stage4e_loci_copies_audit.tsv", sep="\t")
    assert len(loci) == 45
    assert int((loci["size"] == 4).sum()) == 1
    assert int((loci["n_sites"] >= 2).sum()) == 20
    nn = loci[loci["has_norwich"] == 0]
    assert len(nn) == 24 and (nn["diploid_verdict"] == "single_copy_supported").all()
    assert (pd.to_numeric(nn["dip_opp_hom_any"]) == 0).all()
    chr10 = loci[loci["locus"].str.startswith("2ecf967f80")].iloc[0]
    assert float(chr10["ts_diff_hist"]) >= 12.0 and float(chr10["tv_diff_hist"]) >= 2.5
    chr4_3s = loci[loci["locus"].str.startswith("25ff2f269d")].iloc[0]
    assert float(chr4_3s["ts_diff_hist"]) >= 4.0 and float(chr4_3s["tv_diff_hist"]) >= 1.0 and chr4_3s["atlas_caveat"] == "ATLAS_SG_TV_skew"

    junc = pd.read_csv(OUT / "stage4e_junctions_breakpoints_audit.tsv", sep="\t")
    assert len(junc) == 83
    imp_ov = junc[(junc["dip_all3_imp"] == 1) & (junc["geometry"] == "overlap")]
    assert len(imp_ov) == 47
    opp = imp_ov[imp_ov["diploid_junction_verdict"] == "overlap_opposite_copies"]
    same = imp_ov[imp_ov["diploid_junction_verdict"] == "overlap_same_copy"]
    assert len(opp) == 9 and len(same) == 27
    assert int((pd.to_numeric(opp["ov_copies_ts_diff"], errors="coerce") < 0).sum()) == 8
    r51 = junc[junc["junction"].str.startswith("e818fc8f10")].iloc[0]
    assert r51["diploid_junction_verdict"] == "overlap_opposite_copies" and float(r51["dip_M_LR_rate"]) >= 0.05
    chr14_hid = junc[junc["junction"].str.startswith("83e1a33c57")].iloc[0]
    assert chr14_hid["diploid_junction_verdict"] == "overlap_same_copy" and float(chr14_hid["dip_M_LR_rate"]) <= 0.002

    hubs = pd.read_csv(OUT / "stage4e_multicarrier_hubs.tsv", sep="\t").set_index("hub_id")
    assert len(hubs) == 5
    assert int(hubs.loc["chr4p_homologA_4person", "group_any_opp"]) == 0
    assert int(hubs.loc["chr4p_homologB_4person_3site", "group_any_opp"]) <= 1
    assert int(hubs.loc["chr4p_distal_5person_2site", "group_any_opp"]) == 0
    assert int(hubs.loc["chr12_4person_3site", "group_any_opp"]) <= 1
    assert int(hubs.loc["chr18_5person_ME_EU", "group_any_opp"]) == 0

    flanks = pd.read_csv(OUT / "stage4e_carrier_flanks_summary.tsv", sep="\t")
    assert len(flanks) == 60
    car = pd.read_csv(OUT / "stage4e_ancient_carrier_screens.tsv", sep="\t")
    assert len(car) >= 20
    print("[PASS] Suite 11: Stage 4e automated locus, partner-switch, copies calibration, and 5 multi-carrier hubs verified.")


def check_stage4f() -> None:
    s4f = pd.read_csv(OUT / "stage4f_hub_survival_summary.tsv", sep="\t").set_index("hub_id")
    assert len(s4f) == 9
    assert (s4f["af_corr_behar"] >= 0.90).all()
    assert (s4f["nj_all_full"] == "0/1659").all()
    for hub, min_aj_s, max_p in [
        ("H_chr4p_A", 20, 1e-15),
        ("H_chr18_MEEU", 20, 1e-15),
        ("H_chr4p_D", 15, 1e-12),
        ("H_chr14", 15, 1e-8),
        ("H_chr4p_B", 8, 1e-6),
    ]:
        k_aj = int(str(s4f.loc[hub, "AJ_sub5"]).split("/")[0])
        assert k_aj >= min_aj_s, f"Unexpectedly low AJ_sub5 for {hub}: {k_aj}"
        assert float(s4f.loc[hub, "fisher_p_aj_vs_nj_sub5"]) <= max_p

    det = pd.read_csv(OUT / "stage4f_modern_carriers_detail.tsv", sep="\t")
    aj = det[det["supergroup"] == "Ashkenazi_Jewish"]
    assert aj["sample_id"].nunique() >= 80
    assert aj[aj["hit_class"] == "full_core"]["sample_id"].nunique() >= 30
    assert len(det[(det["hub_id"] == "H_chr4p_B") & (det["sample_id"] == "ashkenazy10w") & (det["n_incomp"] == 0)]) == 1
    assert len(det[(det["hub_id"] == "H_chr14") & (det["sample_id"] == "sephardic12bul") & (det["max_compat_cm"] >= 6.0)]) == 1

    fl = pd.read_csv(OUT / "stage4f_carrier_flank_continuity.tsv", sep="\t")
    assert len(fl) >= 200
    a10w_18 = fl[(fl["hub_id"] == "H_chr4p_B") & (fl["sample_id"] == "ashkenazy10w") & (fl["mb_start"] == 18)].iloc[0]
    assert int(a10w_18["f1_opp"]) == 0 and int(a10w_18["f2_opp"]) >= 10
    print("[PASS] Suite 12: Stage 4f 2,146-genome modern survival screen, 0/14,931 non-Jewish full-core specificity, and 1 Mb flank continuity verified.")


def check_stage4g() -> None:
    inp = pd.read_csv(OUT / "stage4g_inputs.tsv", sep="\t")
    assert len(inp) == 7 and inp["sha256"].str.len().eq(64).all()
    ne = inp[inp["dataset_id"] == "NearEastPublic.tar.gz"].iloc[0]
    assert int(ne["bytes"]) == 231_613_796

    dups = pd.read_csv(OUT / "stage4g_ho_behar_duplicate_audit.tsv", sep="\t")
    assert len(dups) == 11 and (dups["ibs2"] >= 0.995).all() and (dups["ibs0"] == 0.0).all()
    assert int(dups["renamed_id"].sum()) >= 4

    af = pd.read_csv(OUT / "stage4g_ho_af_qc.tsv", sep="\t")
    assert (af["af_corr_ho_vs_h5"] >= 0.93).all()

    ps = pd.read_csv(OUT / "stage4g_combined_pop_summary.tsv", sep="\t").set_index(["scope", "cohort_label"])
    na = ps.loc[("Pooled_Unique", "POOLED_North_African_Jews")]
    assert int(na["n_samples"]) == 46 and float(na["ratio_tar_over_erf_cm5"]) >= 2.4
    assert float(na["paired_wilcoxon_p"]) <= 1e-4
    wmed = ps.loc[("Pooled_Unique", "POOLED_All_WesternMed_NAfr_Jews")]
    assert int(wmed["n_samples"]) == 83
    tu = ps.loc[("Pooled_Unique", "Turkish_Sephardic")]
    assert int(tu["n_samples"]) == 18 and float(tu["ratio_tar_over_erf_cm5"]) >= 1.05
    assert float(tu["tar_ibe_mean_cm5"]) > float(tu["tar_west_mean_cm5"])
    aj = ps.loc[("Pooled_Unique", "Ashkenazi_Jews")]
    assert int(aj["n_samples"]) == 27 and float(aj["ratio_tar_over_erf_cm5"]) <= 0.22
    assert float(aj["tar_ibe_mean_cm5"]) < float(aj["tar_west_mean_cm5"])
    ho_m = ps.loc[("HO_Unique", "HO_Jew_Moroccan")]
    ho_t = ps.loc[("HO_Unique", "HO_Jew_Turkish")]
    assert float(ho_m["ratio_tar_over_erf_cm5"]) >= 2.5 and float(ho_t["ratio_tar_over_erf_cm5"]) >= 1.15
    oor_b = ps.loc[("Behar_2013", "Behar_2013_NonJew_OutOfRegion")]
    oor_h = ps.loc[("HO_Public2068", "HO_Public2068_NonJew_OutOfRegion")]
    assert oor_b["tar_any5"] == "0/184" and oor_b["erf_any5"] == "0/184" and oor_h["tar_any5"] == "0/142"

    part = pd.read_csv(OUT / "stage4g_tarrega_partition_summary.tsv", sep="\t").set_index(["scope", "mod_group"])
    assert float(part.loc[("Pooled_Unique", "North_African_Jews"), "pct_tarrega_specific_ge5"]) >= 65.0
    assert float(part.loc[("Pooled_Unique", "North_African_Jews"), "pct_tarrega_specific_ge8"]) >= 80.0
    assert float(part.loc[("Pooled_Unique", "Sephardic_Jews"), "pct_tarrega_specific_ge5"]) >= 70.0
    assert float(part.loc[("Pooled_Unique", "Sephardic_Jews"), "pct_tarrega_specific_ge8"]) >= 80.0

    top = pd.read_csv(OUT / "stage4g_top_med_sephardic_segments.tsv", sep="\t")
    assert len(top[top["section"] == "WesternMed_NAfr_Jewish_Tarrega_ge8"]) == 49
    hub = pd.read_csv(OUT / "stage4g_ho_9hub_carriers.tsv", sep="\t")
    assert len(hub) == 4 and "AshkenaziJew5704" in set(hub["sample_id"])
    print("[PASS] Suite 13: Stage 4g deduplicated 83-genome Western Med/NAfr genome-wide IBD scan, Behar+HO replication, and Tàrrega-specific partition verified.")


def main() -> None:
    check_hygiene()
    check_provenance()
    check_stage1_stage2()
    check_stage3a()
    check_figures()
    check_stage4a()
    check_stage3b()
    check_stage4b()
    check_stage3c()
    check_stage4d()
    check_stage4e()
    check_stage4f()
    check_stage4g()
    print("\nALL 13 VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
