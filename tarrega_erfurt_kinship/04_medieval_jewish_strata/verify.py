#!/usr/bin/env python3
"""Standalone verification suite for Study 4 (04_medieval_jewish_strata)."""
from __future__ import annotations

import re
import sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

FORBIDDEN_TOKENS = [
    "dna-analysis", "dna-phase", "child_wgs", "child_arr", "mom_arr",
    "FAM_CHILD", "FAM_MOTHER", "phase7", "phase8", "phase6",
]


def check_suite_1_public_boundary_and_provenance():
    """Suite 1: Verify strict public-data boundary and SHA-256 provenance manifest."""
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(errors="ignore")
        for tok in FORBIDDEN_TOKENS:
            assert tok.lower() not in txt.lower(), f"Forbidden private token '{tok}' found in {p.name}"
    inp = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    assert len(inp) == 5, f"Expected 5 input checksum rows, got {len(inp)}"
    for h in inp["sha256"]:
        assert re.fullmatch(r"[0-9a-f]{64}", str(h)), f"Invalid SHA-256: {h}"
    roster = pd.read_csv(OUT / "aadr_source_roster.tsv", sep="\t")
    assert len(roster) == 467, f"Expected 467 AADR rows, got {len(roster)}"
    assert (~roster["assessment"].astype(str).str.contains("CRITICAL|Questionable", case=False)).all()
    print("[PASS] Suite 1: Public-data boundary, 5 SHA-256 checksums, and 467 Pass AADR rows verified.")


def check_suite_2_qpwave_cladality_and_ranks():
    """Suite 2: Verify Gate 2 capture-technology symmetry, pairwise cladality, and multi-group ranks."""
    qpw = pd.read_csv(OUT / "qpwave_pairwise.tsv", sep="\t")
    ranks = pd.read_csv(OUT / "qpwave_ranks.tsv", sep="\t")
    assert (qpw["exit_code"] == 0).all() and (ranks["exit_code"] == 0).all()

    # Gate 2: Erfurt_EU_SG_3 vs Erfurt_EU_AG_3 passes TV cleanly (>0.20)
    g2_tv = qpw[(qpw["left_pops"] == "Erfurt_EU_SG_3,Erfurt_EU_AG_3") & (qpw["snp_mode"] == "tv") & (qpw["right_set"] == "R22_highres")].iloc[0]
    assert g2_tv["r0_p"] > 0.20, f"Gate 2 TV failed: p={g2_tv['r0_p']}"

    # Core cladality & separation checks on R22_highres
    r22 = qpw[qpw["right_set"] == "R22_highres"]
    def get_p(lp, sm):
        return float(r22[(r22["left_pops"] == lp) & (r22["snp_mode"] == sm)]["r0_p"].iloc[0])

    assert get_p("Erfurt_ME_core,Erfurt_EU", "all") < 1e-40
    assert get_p("Erfurt_ME_core,Erfurt_EU", "tv") < 1e-15
    assert get_p("Tarrega_West,Erfurt_ME_core", "all") > 0.50
    assert get_p("Tarrega_West,Erfurt_ME_core", "tv") > 0.70
    assert get_p("Tarrega_West_noROQ7,Erfurt_I14852", "all") > 0.10
    assert get_p("Tarrega_West_noROQ7,Erfurt_I14852", "tv") > 0.30
    assert get_p("Tarrega_Iberian,Erfurt_ME_core", "all") < 0.05
    assert get_p("Tarrega_Iberian,Erfurt_ME_core", "tv") < 0.05
    assert get_p("Tarrega_Iberian,Tarrega_West", "all") > 0.40

    # Multi-group rank-1 passes for all 5 strata (zero kinship) on both all SNPs and TV
    r5_all = ranks[(ranks["job_id"].str.contains("RANK_5strata_nokin")) & (ranks["right_set"] == "R22_highres") & (ranks["snp_mode"] == "all")].iloc[0]
    r5_tv = ranks[(ranks["job_id"].str.contains("RANK_5strata_nokin")) & (ranks["right_set"] == "R22_highres") & (ranks["snp_mode"] == "tv")].iloc[0]
    assert r5_all["r0_p"] < 1e-40 and r5_all["r1_p"] > 0.15
    assert r5_tv["r0_p"] < 1e-14 and r5_tv["r1_p"] > 0.10
    print(f"[PASS] Suite 2: {len(qpw)} pairwise & {len(ranks)} multi-group official ADMIXTOOLS qpWave checks verified.")


def check_suite_3_qpadm_models_and_gate3():
    """Suite 3: Verify Gate 3 (Erfurt_EU), canonical 3-way, strict allsnps=NO, and TV replication."""
    qpa = pd.read_csv(OUT / "qpadm_models.tsv", sep="\t")
    qpi = pd.read_csv(OUT / "qpadm_tarrega_indiv.tsv", sep="\t")
    assert len(qpa) == 1168, f"Expected 1168 stratum qpAdm rows, got {len(qpa)}"
    assert len(qpi) == 84, f"Expected 84 individual Tarrega qpAdm rows, got {len(qpi)}"

    # Gate 3: Erfurt_EU passes HAN_4way_LevItaSlaHan on both all SNPs and TV
    eu_all = qpa[(qpa["target"] == "Erfurt_EU") & (qpa["model_name"] == "HAN_4way_LevItaSlaHan") & (qpa["snp_mode"] == "all")].iloc[0]
    eu_tv = qpa[(qpa["target"] == "Erfurt_EU") & (qpa["model_name"] == "HAN_4way_LevItaSlaHan") & (qpa["snp_mode"] == "tv")].iloc[0]
    assert eu_all["feasible"] and eu_all["p_value"] > 0.05 and 0.25 <= eu_all["w3"] <= 0.35 and 0.02 <= eu_all["w4"] <= 0.045
    assert eu_tv["feasible"] and eu_tv["p_value"] > 0.25 and 0.25 <= eu_tv["w3"] <= 0.38 and 0.02 <= eu_tv["w4"] <= 0.05

    # Canonical 3-way passing on Tarrega_Iberian, Tarrega_West, and STRICT Erfurt_ME_core
    ti = qpa[(qpa["target"] == "Tarrega_Iberian") & (qpa["model_name"] == "CANON_3way_LevIbeGua") & (qpa["snp_mode"] == "all")].iloc[0]
    tw = qpa[(qpa["target"] == "Tarrega_West") & (qpa["model_name"] == "CANON_3way_LevIbeGua") & (qpa["snp_mode"] == "all")].iloc[0]
    me_s = qpa[(qpa["target"] == "Erfurt_ME_core") & (qpa["model_name"] == "STRICT_3way_LevIbeGua") & (qpa["snp_mode"] == "all")].iloc[0]
    me_stv = qpa[(qpa["target"] == "Erfurt_ME_core") & (qpa["model_name"] == "STRICT_3way_LevIbeGua") & (qpa["snp_mode"] == "tv")].iloc[0]
    assert ti["feasible"] and ti["p_value"] > 0.50 and tw["feasible"] and tw["p_value"] > 0.30
    assert me_s["feasible"] and me_s["p_value"] > 0.10 and me_stv["feasible"] and me_stv["p_value"] > 0.35

    # All 7 imputed Tarrega individuals pass IND_3way_LevIbeGua (p >= 0.05)
    ind3 = qpi[(qpi["model_name"] == "IND_3way_LevIbeGua") & (qpi["snp_mode"] == "all")]
    assert len(ind3) == 7 and (ind3["p_value"] >= 0.05).all() and ind3["feasible"].all()
    print(f"[PASS] Suite 3: {len(qpa)} stratum & {len(qpi)} individual qpAdm models + Gate 3 verified.")


def check_suite_4_cross_stratum_ibd():
    """Suite 4: Verify 5x5 cross-stratum diploid ancIBD matrix."""
    ibd = pd.read_csv(OUT / "strata_cross_ancibd_matrix.tsv", sep="\t")
    assert len(ibd) == 14  # 5x5 upper triangle minus I14852 self (n=1)
    def get_ibd(a, b):
        m = ((ibd["stratum_A"] == a) & (ibd["stratum_B"] == b)) | ((ibd["stratum_A"] == b) & (ibd["stratum_B"] == a))
        return float(ibd[m]["mean_ibd1_ge8_bg"].iloc[0])

    assert get_ibd("Erfurt_ME_core", "Erfurt_ME_core") > 60.0
    assert 17.0 <= get_ibd("Tarrega_West", "Erfurt_ME_core") <= 18.5
    assert 17.0 <= get_ibd("Erfurt_I14852", "Erfurt_ME_core") <= 18.5
    assert get_ibd("Tarrega_Iberian", "Erfurt_ME_core") < 6.0
    assert get_ibd("Tarrega_Iberian", "Tarrega_West") < 4.0
    assert get_ibd("Tarrega_West", "Erfurt_ME_core") / get_ibd("Tarrega_Iberian", "Tarrega_West") > 5.0
    print("[PASS] Suite 4: 5x5 cross-stratum diploid ancIBD matrix verified.")


def check_suite_5_fst_f3_and_f4():
    """Suite 5: Verify disjoint Hudson F_ST, outgroup f3, and diagnostic f4 tables."""
    fst = pd.read_csv(OUT / "strata_fst_and_f3.tsv", sep="\t")
    f4 = pd.read_csv(OUT / "strata_diagnostic_f4.tsv", sep="\t")
    assert len(fst) == 20 and len(f4) >= 150
    # Ensure no self-overlapping subset pair (-0.74) remains
    assert (fst["fst_all"].dropna() > -0.02).all()

    def get_fst(a, b):
        m = ((fst["popA"] == a) & (fst["popB"] == b)) | ((fst["popA"] == b) & (fst["popB"] == a))
        return fst[m].iloc[0]

    r_wi = get_fst("Tarrega_Iberian", "Tarrega_West")
    assert r_wi["fst_all"] / r_wi["fst_all_se"] > 3.5 and r_wi["fst_tv"] / r_wi["fst_tv_se"] > 2.5
    r_ti_me = get_fst("Tarrega_Iberian", "Erfurt_ME_core")
    r_tw_me = get_fst("Tarrega_West", "Erfurt_ME_core")
    assert r_ti_me["fst_tv"] > 3.0 * r_tw_me["fst_tv"]
    print("[PASS] Suite 5: Disjoint Hudson F_ST, outgroup f3, and diagnostic f4 tables verified.")


def check_suite_6_stratified_roh_ne_and_all11():
    """Suite 6: Verify stratified hapROH MLE_ROH_Ne (cM units, non-overlapping CIs) and all-11 Tarrega classification."""
    roh = pd.read_csv(OUT / "strata_roh_ne_split_vs_pool.tsv", sep="\t")
    r420 = roh[roh["window"] == "4_20cM"].set_index("group")
    assert len(r420) == 9
    # Verify realistic Ne scale (not stuck at upper bound 250k!) and disjoint CIs
    assert (r420["ne_diploid_mle"] < 5000).all()
    assert r420.loc["Erfurt_ME_core (n=12)", "ne_ci_hi"] < r420.loc["Western_Bridge (ROQ4,5,7+I14852)", "ne_ci_lo"]
    assert r420.loc["Erfurt_ME_core (n=12)", "ne_ci_hi"] < r420.loc["Tarrega_West (ROQ4,5,7)", "ne_ci_lo"]

    cls = pd.read_csv(OUT / "tarrega_all11_classification.tsv", sep="\t")
    assert len(cls) == 11
    assert set(cls["tarrega_id"]) == {"ROQ4", "ROQ5", "ROQ7", "ROQ2", "ROQ3", "ROQ13", "ROQ1", "ROQ10", "ROQ11", "ROQ12", "ROQ15"}
    print("[PASS] Suite 6: Stratified hapROH MLE_ROH_Ne (disjoint CIs) and all-11 Tarrega classification verified.")


def check_suite_7_figures_and_docs():
    """Suite 7: Verify all 6 PDF/PNG figures and calibrated prose in README.md."""
    expected_figs = [
        "fig1_qpwave_cladality_and_strata_ibd.pdf",
        "fig1_qpwave_cladality_and_strata_ibd.png",
        "fig2_qpadm_four_strata_and_pool_bias.pdf",
        "fig2_qpadm_four_strata_and_pool_bias.png",
        "fig3_tarrega_all11_classification.pdf",
        "fig3_tarrega_all11_classification.png",
    ]
    for fn in expected_figs:
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 20_000, f"Missing or tiny figure: {p}"

    rd = (HERE / "README.md").read_text()
    assert "## Plain-English" not in rd
    for bad in (r"\bdecisively resolves\b", r"\bdirectly refutes\b", r"\bdecisively falsifies\b", r"\bproves\b", r"\beliminates\b"):
        assert not re.search(bad, rd, flags=re.I), f"Overstated phrase matching '{bad}' found in README.md"
    print("[PASS] Suite 7: All 6 PDF/PNG figures and calibrated README.md verified.")


def main():
    check_suite_1_public_boundary_and_provenance()
    check_suite_2_qpwave_cladality_and_ranks()
    check_suite_3_qpadm_models_and_gate3()
    check_suite_4_cross_stratum_ibd()
    check_suite_5_fst_f3_and_f4()
    check_suite_6_stratified_roh_ne_and_all11()
    check_suite_7_figures_and_docs()
    print("\nALL 7 STUDY 4 VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
