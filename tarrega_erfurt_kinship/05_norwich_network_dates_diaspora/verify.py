#!/usr/bin/env python3
"""
Standalone verification suite for Study 5 (05_norwich_network_dates_diaspora).
Audits provenance, privacy/style boundaries, Gate 1 (Norwich ATLAS BQ<30 fix & qpAdm),
Gate 2 (37-genome ancIBD/uHMM), Stage 2 (bilateral 272-AJ overlap & Behar 2013),
Stage 3 (DATES v4010 & IBD coalescence), Stage 4 (3-way triangulation & Y-DNA E2), and figures.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

FORBIDDEN_PRIV = [
    "child_wgs", "child_arr", "mom_arr", "FAM_CHILD", "FAM_MOTHER",
    "dna-analysis", "dna-phase",
]
FORBIDDEN_STYLE = [
    "plain-english", "plain english", "decisively resolves",
    "directly refutes", "proves ", "falsifies", "rules out", "eliminates ",
]


def suite_1_provenance_and_hygiene():
    inp = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    assert len(inp) == 5, f"Expected 5 Norwich BAMs in inputs.tsv, got {len(inp)}"
    for _, r in inp.iterrows():
        assert len(str(r["sha256"])) == 64 and int(r["bytes"]) > 500_000_000
    # Audit tracked text/markdown/tsv outputs for zero private tokens
    for p in list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        txt = p.read_text(errors="ignore")
        low = txt.lower()
        for tok in FORBIDDEN_PRIV:
            assert tok.lower() not in low, f"Private token '{tok}' found in {p.name}"
    # Audit README.md specifically for calibrated writing and no Plain-English headers
    readme_low = (HERE / "README.md").read_text().lower()
    for phrase in FORBIDDEN_STYLE:
        assert phrase not in readme_low, f"Uncalibrated/disallowed phrase '{phrase}' in README.md"
    print("[PASS] Suite 1: Provenance manifest (5 PRJEB55223 SHA-256s), privacy & style hygiene.")


def suite_2_gate1_norwich_recalibration():
    g = pd.read_csv(OUT / "norwich_damage_and_aadr_gate.tsv", sep="\t").set_index("sample_id")
    for s in ("SB605.SG", "SB676.SG", "SB696.SG", "SB606.SG"):
        assert g.loc[s, "aadr_ti_minus_tv"] < -0.045, f"{s} AADR bias check"
        assert abs(g.loc[s, "clean_ti_minus_tv"]) <= 0.005, f"{s} clean Ti-Tv gate failed"
        assert g.loc[s, "clean_p0_ctga"] >= 0.160, f"{s} clean C/T+G/A recovery failed"
        assert g.loc[s, "tv_conc_vs_aadr"] >= 0.91, f"{s} TV concordance check"
    qp = pd.read_csv(OUT / "norwich_clean_qpwave_qpadm.tsv", sep="\t")
    q_raw = qp[(qp["tool"] == "qpAdm") & (qp["target"] == "Norwich_AADR_raw") & (qp["model"] == "3way_LevIbeGua") & (qp["snp_mode"] == "all")].iloc[0]
    q_cln = qp[(qp["tool"] == "qpAdm") & (qp["target"] == "Norwich_clean") & (qp["model"] == "3way_LevIbeGua") & (qp["snp_mode"] == "all")].iloc[0]
    q_tv = qp[(qp["tool"] == "qpAdm") & (qp["target"] == "Norwich_clean") & (qp["model"] == "3way_LevIbeGua") & (qp["snp_mode"] == "tv")].iloc[0]
    assert q_raw["chisq"] > 300 and q_raw["p_value"] < 1e-50
    assert q_cln["p_value"] > 0.50 and q_tv["p_value"] > 0.30
    qpw_tw = qp[(qp["tool"] == "qpWave") & (qp["other_or_sources"] == "Tarrega_West") & (qp["model"] == "R22_highres") & (qp["snp_mode"] == "all")].iloc[0]
    qpw_eu = qp[(qp["tool"] == "qpWave") & (qp["other_or_sources"] == "Erfurt_EU") & (qp["model"] == "R22_highres") & (qp["snp_mode"] == "all")].iloc[0]
    assert qpw_tw["p_value"] > 0.50 and qpw_eu["p_value"] < 1e-15
    print("[PASS] Suite 2: Gate 1 (ATLAS BQ<30 C/T+G/A fix & clean Norwich all-SNP qpAdm/qpWave).")


def suite_3_3site_network_and_identity():
    qc = pd.read_csv(OUT / "norwich_imputation_qc.tsv", sep="\t").set_index("sample_id")
    assert qc.loc["SB605.SG", "frac_gp99"] > 0.99 and qc.loc["SB676.SG", "frac_gp99"] > 0.99
    uh = pd.read_csv(OUT / "uhmm_norwich_summary.tsv", sep="\t")
    id_pairs = uh[uh["uhmm_ibd2_ge5_cm"] > 3500.0]
    assert len(id_pairs) == 3, f"Expected 3 identical-genome pairs (SB605/SB606/SB671), got {len(id_pairs)}"
    m = pd.read_csv(OUT / "strata_6x6_ancibd_matrix.tsv", sep="\t")
    def get_m(a, b):
        sub = m[((m["stratum_A"] == a) & (m["stratum_B"] == b)) | ((m["stratum_A"] == b) & (m["stratum_B"] == a))]
        return float(sub.iloc[0]["mean_ibd1_ge8"])
    i52_nor = get_m("Erfurt_I14852", "Norwich_1190")
    tw_nor = get_m("Tarrega_West", "Norwich_1190")
    ti_nor = get_m("Tarrega_Iberian", "Norwich_1190")
    me_nor = get_m("Erfurt_ME_core", "Norwich_1190")
    pairs = pd.read_csv(OUT / "ancibd_3site_pair_summary.tsv", sep="\t")
    lengths = {frozenset((r.iid1, r.iid2)): r.sum_ibd1_ge8 for r in pairs.itertuples()}
    assert len(lengths) == len(pairs)
    west = ["ROQ4", "ROQ5", "ROQ7"]
    iberia = ["ROQ2", "ROQ3", "ROQ13"]
    norwich = ["SB605.SG", "SB676.SG", "SB696.SG"]
    def mean_cm(group1, group2):
        values = [lengths[frozenset((i, j))] for i in group1 for j in group2]
        return round(sum(values) / len(values), 2)
    assert i52_nor == mean_cm(["I14852.AG.TW"], norwich) == 58.01 and me_nor > 28
    assert tw_nor == mean_cm(west, norwich) == 27.48
    assert ti_nor == mean_cm(iberia, norwich) == 5.84
    assert get_m("Tarrega_West", "Tarrega_Iberian") == mean_cm(west, iberia) == 3.51
    assert mean_cm(west + ["ROQ1"], norwich) == 22.32
    print("[PASS] Suite 3: Norwich means from individual pairs, including both western samples and the separate within-Tàrrega comparison.")


def suite_4_modern_aj_and_behar():
    aj = pd.read_csv(OUT / "imputed38_aj272_ibd_summary.tsv", sep="\t").set_index("sample_id")
    assert len(aj) == 37
    assert aj.loc["SB605.SG", "cm_per_aj_ge8"] > 8.0 and aj.loc["ROQ7", "cm_per_aj_ge8"] > 4.0
    assert aj.loc["ROQ7", "cm_per_aj_ge8"] > 4.0 * aj.loc["ROQ2", "cm_per_aj_ge8"]
    ov = pd.read_csv(OUT / "roq7_i14852_aj272_overlap.tsv", sep="\t").set_index("comparison")
    assert ov.loc["ROQ7_vs_I14852_INSIDE_IBD1_ge8", "frac_co_A_in_B"] > 0.25
    assert ov.loc["ROQ7_vs_I14852_OUTSIDE_IBD1_ge8", "sum_cm_A"] > 800.0
    assert ov.loc["ROQ7_vs_I14852_OUTSIDE_IBD1_ge8", "exact_locus_co_A_in_B"] == 0
    assert ov.loc["CTRL_PO_I13869_vs_I14904_ge8", "frac_co_A_in_B"] > 0.35

    beh = pd.read_csv(OUT / "behar2013_strata_f3_f4.tsv", sep="\t")
    f3 = beh[(beh["stat_type"] == "f3_Yoruba") & (beh["axis_or_pop"].isin(["Ashkenazi_East","Ashkenazi_West","FranceJewF","ItalyJew","Sephardic_Jews","Morocco_Jews","SyriaJew","Iraq_Jews","IranJew","Yemen_Jews"]))]
    for st in ("Erfurt_ME_core", "Norwich_1190_clean", "Erfurt_I14852", "Western_Bridge"):
        top_pop = f3[f3["stratum"] == st].sort_values("all_est", ascending=False).iloc[0]["axis_or_pop"]
        assert top_pop == "FranceJewF", f"Expected FranceJewF #1 for {st}, got {top_pop}"
    f4 = beh[beh["stat_type"] == "f4_Yoruba"].pivot(index="stratum", columns="axis_or_pop", values="all_z")
    assert abs(f4.loc["Tarrega_Iberian", "AshkE_over_Seph"]) < 0.5
    assert f4.loc["Norwich_1190_clean", "AshkW_over_Seph"] > 4.0
    print("[PASS] Suite 4: Bilateral 272-AJ overlap & Behar 2013 global diaspora f3/f4.")


def suite_5_dates_and_ibd_chronology():
    dt = pd.read_csv(OUT / "dates_v4010_results.tsv", sep="\t").set_index("run_id")
    for rid in ("ErfME_MozDG_vs_FrDG", "TarPool_MozDG_vs_SpaDG", "TarIbe_MozDG_vs_SpaDG", "NorClean_MozDG_vs_FrDG"):
        assert dt.loc[rid, "nrmsd"] < 0.45 and dt.loc[rid, "z_score"] >= 2.90, f"DATES Med/NAf check failed for {rid}"
        assert -1000 <= dt.loc[rid, "est_year_ce"] <= 400
    assert dt.loc["ErfEU_Han_vs_FrenchDG", "nrmsd"] < 0.25 and 400 <= dt.loc["ErfEU_Han_vs_FrenchDG", "est_year_ce"] <= 900
    assert dt.loc["ErfEU_Slav_vs_ErfME", "nrmsd"] < 0.60 and 850 <= dt.loc["ErfEU_Slav_vs_ErfME", "est_year_ce"] <= 1200
    assert dt.loc["CTRL_ErfME_Slav", "nrmsd"] > 3.0 and dt.loc["CTRL_TarIbe_Slav", "nrmsd"] > 3.0
    ibd_t = pd.read_csv(OUT / "ibd_divergence_timing.tsv", sep="\t")
    assert len(ibd_t) >= 12
    print("[PASS] Suite 5: Official DATES v4010 multi-epoch chronology & IBD coalescence demography.")


def suite_6_triangulation_ydna_and_figures():
    tri = pd.read_csv(OUT / "roq7_triangulation_audit.tsv", sep="\t")
    assert (tri["parental_side_call"] == "PATERNAL_I14852_SHARED").sum() >= 2
    assert (tri["parental_side_call"] == "MATERNAL_UNSHARED").sum() >= 3
    m3 = tri[(tri["peer"] == "I13870.AG") & (tri["ch"] == 3)].iloc[0]
    assert m3["parental_side_call"] == "MATERNAL_UNSHARED" and m3["length_cm"] > 25.0
    e2m = pd.read_csv(OUT / "roq7_ydna_e2_markers.tsv", sep="\t")
    assert len(e2m) == 34 and int(e2m["is_tv"].sum()) == 10 and int(e2m["anc_reads"].sum()) == 0
    for stem in ("fig1_norwich_3site_network_and_gate1", "fig2_modern_diaspora_and_aj272_overlap", "fig3_chronology_dates_and_triangulation"):
        for ext in ("pdf", "png"):
            fp = FIG / f"{stem}.{ext}"
            assert fp.exists() and fp.stat().st_size > 20_000, f"Missing/tiny figure: {fp}"
    print("[PASS] Suite 6: 3-way ROQ7 haplotype triangulation, Y-DNA E2 audit, and all 6 PDF/PNG figures.")


def main():
    suite_1_provenance_and_hygiene()
    suite_2_gate1_norwich_recalibration()
    suite_3_3site_network_and_identity()
    suite_4_modern_aj_and_behar()
    suite_5_dates_and_ibd_chronology()
    suite_6_triangulation_ydna_and_figures()
    print("\nALL 6 STUDY 5 VERIFICATION SUITES PASSED CLEANLY.")


if __name__ == "__main__":
    main()
