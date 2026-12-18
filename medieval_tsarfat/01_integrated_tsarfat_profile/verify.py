#!/usr/bin/env python3
"""
Standalone verification suite for Medieval Tsarfat Study 01
(medieval_tsarfat/01_integrated_tsarfat_profile).

Audits all TSV outputs, recomputes exact Fisher tests, verifies SHA-256
provenance manifest format, confirms figure artifacts, checks numerical
consistency across stages, and enforces the strict public-data boundary
and calibrated peer-level prose rules.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

STUDY_DIR = Path(__file__).resolve().parent
TRACK_DIR = STUDY_DIR.parent
OUT = STUDY_DIR / "outputs"
FIG = STUDY_DIR / "figures"


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"VERIFY FAILED: {msg}")
    print(f"  [PASS] {msg}")


def main() -> None:
    print("=== Medieval Tsarfat Study 01 Verification Suite ===")

    # 1. Required compact TSV outputs & PDF/PNG figures
    req_tsv = [
        "inputs.tsv",
        "tsarfat_af_divergence_fst.tsv",
        "tsarfat_homogeneity_qpwave.tsv",
        "modern_jewish_4sphere_f4.tsv",
        "modern_jewish_4sphere_qpadm.tsv",
        "tsarfat_qpadm_proximal.tsv",
        "founder_drift_enrichment.tsv",
        "founder_drift_per_individual.tsv",
        "founder_drift_pure_aj_vs_medjew.tsv",
        "functional_and_founder_variants.tsv",
        "chr_ibd_landscape.tsv",
        "chr_ibd_correlations.tsv",
        "ibd_window_hotspots.tsv",
        "chrx_vs_autosome_audit.tsv",
        "tsarfat_haproh_ne.tsv",
        "uniparental_4sphere_repertoire.tsv",
        "uniparental_tests.tsv",
    ]
    for fn in req_tsv:
        p = OUT / fn
        check(p.exists() and p.stat().st_size > 100, f"Output exists & non-empty: outputs/{fn}")

    req_fig = [
        "fig1_tsarfat_homogeneity_and_modern_legacy.pdf",
        "fig1_tsarfat_homogeneity_and_modern_legacy.png",
        "fig2_founder_drift_and_functional_profile.pdf",
        "fig2_founder_drift_and_functional_profile.png",
        "fig3_ibd_landscape_chrx_roh_uniparental.pdf",
        "fig3_ibd_landscape_chrx_roh_uniparental.png",
    ]
    for fn in req_fig:
        p = FIG / fn
        check(p.exists() and p.stat().st_size > 15_000, f"Figure exists & non-empty: figures/{fn}")

    # 2. Provenance SHA-256 manifest
    df_in = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    check(len(df_in) >= 10, f"inputs.tsv records {len(df_in)} public inputs (>= 10)")
    check(df_in["sha256"].str.match(r"^[0-9a-f]{64}$").all(), "All SHA-256 digests are valid 64-hex strings")

    # 3. Stage 1: qpWave homogeneity (zero NaNs) + F_ST cladality-vs-drift dissociation + 4-sphere f4/qpAdm
    df_qpw = pd.read_csv(OUT / "tsarfat_homogeneity_qpwave.tsv", sep="\t")
    check(df_qpw["rank0_p"].notna().all(), f"All {len(df_qpw)} qpWave tests populated cleanly (0 NaNs)")
    qpw_i = df_qpw.set_index(["test_id", "snp_mode"])
    check(float(qpw_i.loc[("tsarfat_5_plus_Norwich_joint", "tv"), "rank0_p"]) >= 0.05,
          f"6-way Tsarfat+Norwich joint qpWave passes rank 0 (p={float(qpw_i.loc[('tsarfat_5_plus_Norwich_joint','tv'),'rank0_p']):.4f})")
    check(float(qpw_i.loc[("tsarfat_indiv_4unrel_ROQ_joint", "all"), "rank0_p"]) >= 0.05,
          f"4-way ROQ1,4,5,7 joint qpWave passes rank 0 (p={float(qpw_i.loc[('tsarfat_indiv_4unrel_ROQ_joint','all'),'rank0_p']):.4f})")
    check(float(qpw_i.loc[("Tsarfat4_ROQ_vs_Ashkenaz_ErfME", "all"), "rank0_p"]) >= 0.05,
          f"Tsarfat_4_ROQ vs Ashkenaz_ErfME deep-cladal (p={float(qpw_i.loc[('Tsarfat4_ROQ_vs_Ashkenaz_ErfME','all'),'rank0_p']):.4f})")
    check(float(qpw_i.loc[("All4_spheres_joint", "all"), "rank0_p"]) < 1e-10,
          f"All 4 spheres jointly reject rank 0 due to Knaan (p={float(qpw_i.loc[('All4_spheres_joint','all'),'rank0_p']):.2e})")
    check(float(qpw_i.loc[("All4_spheres_joint", "all"), "rank1_p"]) >= 0.05,
          f"All 4 spheres pass rank 1 (p={float(qpw_i.loc[('All4_spheres_joint','all'),'rank1_p']):.4f})")

    df_fst = pd.read_csv(OUT / "tsarfat_af_divergence_fst.tsv", sep="\t").set_index(["dataset", "snp_mode", "pop1", "pop2"])
    fst_ta_dip = float(df_fst.loc[("te32_diploid", "all", "Tsarfat_4_ROQ", "Ashkenaz_ErfME"), "fst"])
    fst_ta_raw = float(df_fst.loc[("raw_capture", "all", "Tsarfat_4_ROQ", "Ashkenaz_ErfME"), "fst"])
    check(0.004 < fst_ta_dip < 0.015 and 0.004 < fst_ta_raw < 0.015,
          f"Tsarfat_4_ROQ vs Ashkenaz F_ST concordant across diploid ({fst_ta_dip:.5f}) and raw ({fst_ta_raw:.5f})")

    df_f4 = pd.read_csv(OUT / "modern_jewish_4sphere_f4.tsv", sep="\t")
    raw_f4 = df_f4[(df_f4["dataset"] == "raw_capture") & (df_f4["sphere_A"] == "Ashkenaz_ErfME") & (df_f4["sphere_B"] == "Tsarfat_4_ROQ")].set_index("modern_target")
    check(float(raw_f4.loc["France_Jew", "all_z"]) < -3.0 and float(raw_f4.loc["Western_Ashkenazi", "all_z"]) < -3.0,
          f"Living France_Jew (Z={float(raw_f4.loc['France_Jew','all_z']):.2f}) & Western_AJ (Z={float(raw_f4.loc['Western_Ashkenazi','all_z']):.2f}) track Ashkenaz drift")
    check(abs(float(raw_f4.loc["Iraq_Jew", "all_z"])) < 2.0 and abs(float(raw_f4.loc["Yemen_Jew", "all_z"])) < 2.0,
          f"Mizrahi negative controls unbiased on raw_capture (Iraq Z={float(raw_f4.loc['Iraq_Jew','all_z']):.2f}, Yemen Z={float(raw_f4.loc['Yemen_Jew','all_z']):.2f})")

    df_qpa = pd.read_csv(OUT / "modern_jewish_4sphere_qpadm.tsv", sep="\t")
    qpa2 = df_qpa[(df_qpa["snp_mode"] == "all") & (df_qpa["n_sources"] == 2)].set_index(["target", "model_name"])
    check(float(qpa2.loc[("Eastern_Ashkenazi", "2way_Ashkenaz_Knaan"), "p_value"]) >= 0.05,
          f"Eastern_Ashkenazi 2-way Ashkenaz+Knaan passes (p={float(qpa2.loc[('Eastern_Ashkenazi','2way_Ashkenaz_Knaan'),'p_value']):.3f})")
    check(float(qpa2.loc[("Morocco_Jew", "2way_Sepharad_Moroccans"), "p_value"]) >= 0.05,
          f"Morocco_Jew 2-way Sepharad+Moroccans passes (p={float(qpa2.loc[('Morocco_Jew','2way_Sepharad_Moroccans'),'p_value']):.3f})")

    # 4. Stage 2: Founder-drift capture (TSI + pure MedJew) & functional INFO gate
    df_dr = pd.read_csv(OUT / "founder_drift_enrichment.tsv", sep="\t")
    dr15 = df_dr[(df_dr["ascertainment"] == "delta_ge_0.15") & (df_dr["snp_mode"] == "all")].set_index("group")
    check(float(dr15.loc["Ashkenaz_ErfME", "drift_capture_pct"]) > 100.0,
          f"Ashkenaz_ErfME TSI-baseline drift capture > 100% ({float(dr15.loc['Ashkenaz_ErfME','drift_capture_pct']):.2f}%)")
    check(float(dr15.loc["Tsarfat_4_ROQ", "drift_capture_pct"]) < 60.0,
          f"Tsarfat_4_ROQ TSI-baseline drift capture ({float(dr15.loc['Tsarfat_4_ROQ','drift_capture_pct']):.2f}%) sits well below Ashkenaz")
    diff_z = float(dr15.loc["DIFF:Ashkenaz_ErfME_minus_Tsarfat_4_ROQ", "drift_capture_pct"]) / float(dr15.loc["DIFF:Ashkenaz_ErfME_minus_Tsarfat_4_ROQ", "drift_capture_se_pct"])
    check(diff_z > 5.0, f"Ashkenaz minus Tsarfat_4_ROQ drift difference Z = {diff_z:.2f} (> 5.0)")
    check(abs(float(dr15.loc["TSI_heldout_ctrl", "drift_capture_pct"])) < 10.0,
          f"TSI held-out control near zero ({float(dr15.loc['TSI_heldout_ctrl','drift_capture_pct']):.2f}%)")

    df_ind = pd.read_csv(OUT / "founder_drift_per_individual.tsv", sep="\t")
    ind_a = df_ind[df_ind["snp_mode"] == "all"]
    max_tsar = float(ind_a[ind_a["sphere"] == "Tsarfat"]["drift_capture_pct"].max())
    min_ashk = float(ind_a[ind_a["sphere"] == "Ashkenaz_ErfME"]["drift_capture_pct"].min())
    check(max_tsar < min_ashk, f"Zero overlap between all 5 Tsarfat ({max_tsar:.2f}% max) and all 12 Ashkenaz ({min_ashk:.2f}% min)")

    df_pure = pd.read_csv(OUT / "founder_drift_pure_aj_vs_medjew.tsv", sep="\t")
    dp12 = df_pure[(df_pure["ascertainment"] == "medjew_delta_ge_0.12") & (df_pure["snp_mode"] == "all")].set_index("group")
    check(float(dp12.loc["Ashkenaz_ErfME", "pure_aj_drift_pct"]) > float(dp12.loc["Tsarfat_4_ROQ", "pure_aj_drift_pct"]) > float(dp12.loc["Sepharad_TarIbe", "pure_aj_drift_pct"]),
          f"Pure AJ-vs-MedJew drift preserves monotonic ordering: Ashkenaz ({float(dp12.loc['Ashkenaz_ErfME','pure_aj_drift_pct']):.1f}%) > Tsarfat_4_ROQ ({float(dp12.loc['Tsarfat_4_ROQ','pure_aj_drift_pct']):.1f}%) > Sepharad ({float(dp12.loc['Sepharad_TarIbe','pure_aj_drift_pct']):.1f}%)")

    df_var = pd.read_csv(OUT / "functional_and_founder_variants.tsv", sep="\t")
    hc_v = df_var[df_var["audit_tier"] == "HIGH_CONF_IMPUTED"]
    check((hc_v["glimpse2_info"] >= 0.40).all(), f"All {len(hc_v)} HIGH_CONF_IMPUTED variants satisfy INFO >= 0.40")

    # 5. Stage 3: chr1-22 IBD, chrX/A, unified hapROH Ne (incl. ROQ1), and uniparental Fisher tests
    df_chr = pd.read_csv(OUT / "chr_ibd_landscape.tsv", sep="\t")
    check(df_chr["ch"].nunique() == 22, "Chromosome IBD landscape covers all 22 autosomes")

    df_xa = pd.read_csv(OUT / "chrx_vs_autosome_audit.tsv", sep="\t")
    check((df_xa["n_snps_chrX"] > 10_000).all(), f"Non-PAR chrX audit exceeds 10,000 SNPs per test (min={int(df_xa['n_snps_chrX'].min()):,})")

    df_ne = pd.read_csv(OUT / "tsarfat_haproh_ne.tsv", sep="\t")
    ne4 = df_ne[df_ne["window"] == "4_20cM_primary"].set_index("group")
    ne_t5 = float(ne4.loc["Tsarfat_5_incl_ROQ1", "ne_diploid_mle"])
    ne_am = float(ne4.loc["Ashkenaz_ErfME_all12", "ne_diploid_mle"])
    check(ne_t5 > ne_am, f"Unified Tsarfat_5 (incl. ROQ1) hapROH N_e ({ne_t5:.0f}) exceeds Ashkenaz_ErfME ({ne_am:.0f})")

    # Independently recompute exact uniparental Fisher tests from raw catalog
    df_u = pd.read_csv(OUT / "uniparental_4sphere_repertoire.tsv", sep="\t")
    df_ut = pd.read_csv(OUT / "uniparental_tests.tsv", sep="\t").set_index("test_type")
    y = df_u.loc[(df_u.site == "Tarrega_1348") & (df_u.sex == "M")].set_index("sample_id")
    published = {"ROQ1": ("J2a", "J-Y31564"), "ROQ2": ("E1b1b", "E-CTS9507"),
                 "ROQ4": ("G1a", "G-PH1944"), "ROQ7": ("E2", "E-Y231455")}
    check(set(y.index) == set(published) and all(y.loc[i, "ydna_macro"] == macro
          and marker in y.loc[i, "ydna_terminal"] for i, (macro, marker) in published.items()),
          "Tàrrega paternal lineages match the published Table 3 markers")
    for row in df_ut.loc[["sphere_diversity"]].itertuples():
        if row.group1 == "Tsarfat_all9":
            check(row.ydna_macros == ",".join(sorted(df_u.loc[(df_u.sphere == "Tsarfat") &
                  (df_u.sex == "M"), "ydna_macro"])), "Six paternal lineages match the catalog")
    u_ts = df_u[df_u["sphere"] == "Tsarfat"]
    u_as = df_u[df_u["sphere"] == "Ashkenaz_ErfME"]
    _, p_k1a = stats.fisher_exact([[int(u_ts["is_K1a1b1a"].sum()), len(u_ts) - int(u_ts["is_K1a1b1a"].sum())],
                                   [int(u_as["is_K1a1b1a"].sum()), len(u_as) - int(u_as["is_K1a1b1a"].sum())]], alternative="two-sided")
    _, p_b4 = stats.fisher_exact([[int(u_ts["is_AJ_big4_mt"].sum()), len(u_ts) - int(u_ts["is_AJ_big4_mt"].sum())],
                                  [int(u_as["is_AJ_big4_mt"].sum()), len(u_as) - int(u_as["is_AJ_big4_mt"].sum())]], alternative="two-sided")
    check(abs(p_k1a - float(df_ut.loc["K1a1b1a_Tsarfat9_vs_Ashkenaz12", "fisher_p_two_sided"])) < 1e-5,
          f"Recomputed K1a1b1a Tsarfat (0/9) vs Ashkenaz (7/12) exact Fisher p={p_k1a:.5f}")
    check(abs(p_b4 - float(df_ut.loc["AJ_Big4_Tsarfat9_vs_Ashkenaz12", "fisher_p_two_sided"])) < 1e-5,
          f"Recomputed AJ Big-4 mtDNA Tsarfat (0/9) vs Ashkenaz (9/12) exact Fisher p={p_b4:.5f}")

    # 6. Strict public-data boundary & prose-calibration check across tracked files
    forbidden = ["child_wgs", "child_arr", "mom_arr", "/media/projectspace/dna-analysis", "Phase 6", "Phase 7", "Phase 8", "Plain-English"]
    overstated = re.compile(r"\b(decisively resolves|proves|falsifies|rules out|eliminates|directly refutes)\b", re.IGNORECASE)
    tracked = list(STUDY_DIR.glob("*.md")) + list(STUDY_DIR.glob("*.py")) + list(OUT.glob("*.tsv")) + [TRACK_DIR / "README.md", TRACK_DIR / "PLAN.md"]
    leaks = []
    for fp in tracked:
        if not fp.exists() or fp.name == "verify.py":
            continue
        txt = fp.read_text(encoding="utf-8")
        for bad in forbidden:
            if bad in txt:
                leaks.append(f"{fp.name}:{bad}")
        if fp.suffix == ".md":
            m = overstated.search(txt)
            if m:
                leaks.append(f"{fp.name}:overstated({m.group(0)})")
    check(len(leaks) == 0, f"Public-data boundary & prose calibration clean across {len(tracked)-1} files ({leaks})")

    print("\nALL 6 MEDIEVAL TSARFAT STUDY 01 VERIFICATION SUITES PASSED CLEANLY.")


if __name__ == "__main__":
    main()
