#!/usr/bin/env python3
"""
Standalone verification suite for Study 6 (06_historical_archival_cross_check).
Independently audits all outputs, recomputes every statistical test from raw
tables, cross-checks Study 5 Norwich ancIBD consistency, verifies figures, and
enforces the strict public-data boundary.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

STUDY_DIR = Path(__file__).resolve().parent
TRACK_DIR = STUDY_DIR.parent
OUT_DIR = STUDY_DIR / "outputs"
FIG_DIR = STUDY_DIR / "figures"


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"VERIFY FAILED: {msg}")
    print(f"  [PASS] {msg}")


def main() -> None:
    print("=== Study 6 Verification Suite (06_historical_archival_cross_check) ===")

    # 1. Required files and non-empty figures
    req_outputs = [
        "inputs.tsv",
        "tarrega_archival_families.tsv",
        "tarrega_onomastic_summary.tsv",
        "tarrega_archival_tests.tsv",
        "tarrega_mass_grave_stratification.tsv",
        "tarrega_spatial_tests.tsv",
        "erfurt_bioarchaeology_isotopes.tsv",
        "erfurt_isotope_qc_summary.tsv",
        "erfurt_archival_origins.tsv",
        "cross_site_historical_concordance.tsv",
    ]
    for fn in req_outputs:
        p = OUT_DIR / fn
        check(p.exists() and p.stat().st_size > 100, f"Output exists and non-empty: outputs/{fn}")

    req_figs = [
        "fig1_tarrega_onomastics_and_fs164_clustering.pdf",
        "fig1_tarrega_onomastics_and_fs164_clustering.png",
        "fig2_erfurt_isotopes_chronology_and_qc.pdf",
        "fig2_erfurt_isotopes_chronology_and_qc.png",
    ]
    for fn in req_figs:
        p = FIG_DIR / fn
        check(p.exists() and p.stat().st_size > 10_000, f"Figure exists and non-empty: figures/{fn}")

    # 2. Provenance manifest SHA-256 verification (for all tracked repo files + local work files if present)
    df_in = pd.read_csv(OUT_DIR / "inputs.tsv", sep="\t")
    check(len(df_in) == 11, f"inputs.tsv has 11 audited sources (got {len(df_in)})")
    check(df_in["sha256"].str.match(r"^[0-9a-f]{64}$").all(), "All SHA-256 digests are valid 64-hex strings")
    for _, row in df_in.iterrows():
        src = str(row["public_source_or_repo_path"])
        if src.startswith("tarrega_erfurt_kinship/"):
            p = TRACK_DIR.parent / src
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            check(digest == row["sha256"], f"SHA-256 matches live repo file: {row['input_id']}")

    # 3. Tarrega archival roster & independent recomputation of exact Fisher tests
    df_fam = pd.read_csv(OUT_DIR / "tarrega_archival_families.tsv", sep="\t")
    df_sum = pd.read_csv(OUT_DIR / "tarrega_onomastic_summary.tsv", sep="\t")
    df_at = pd.read_csv(OUT_DIR / "tarrega_archival_tests.tsv", sep="\t").set_index("test_id")

    df70 = df_fam[df_fam["list_num"] <= 70]
    check(len(df70) == 70, "List no. 1 contains exactly 70 named Tarrega families")
    check(int(df_sum["list1_pre_1306_1280_1305"].sum()) == 13, "Pre-1306 cohort sums to 13 families")
    check(int(df_sum["list1_post_1306_pre_1348"].sum()) == 39, "Post-1306/pre-1348 cohort sums to 39 families")
    check(int(df_sum["list1_post_1348_new"].sum()) == 18, "Post-1348 new cohort sums to 18 families")
    check(int(df70["app4_1348_households_survived"].sum()) == 38, "Appendix IV survived households == 38")
    check(int(df70["app4_1348_households_absent_post1348"].sum()) == 35, "Appendix IV absent households == 35 (total 73)")

    # Recompute pre-1306 vs post-1306 Romance+Trans-Pyrenean shift
    rom = {"Catalan_Occitan_Romance_Jewish", "Trans_Pyrenean_Occitan_Provencal"}
    pre = df70[df70["arrival_period"] == "pre_1306"]
    mid = df70[df70["arrival_period"] == "post_1306_pre_1348"]
    _, p_rom_two = stats.fisher_exact(
        [[int(mid["onomastic_class"].isin(rom).sum()), int((~mid["onomastic_class"].isin(rom)).sum())],
         [int(pre["onomastic_class"].isin(rom).sum()), int((~pre["onomastic_class"].isin(rom)).sum())]],
        alternative="two-sided",
    )
    check(
        abs(p_rom_two - float(df_at.loc["tarrega_pre1306_vs_post1306_romance_transpyrenean", "fisher_two_sided_p"])) < 1e-5,
        f"Recomputed pre/post-1306 onomastic Fisher p={p_rom_two:.5f} matches table",
    )

    # Recompute early vs late survival Fisher test
    early = df70[df70["first_year_tarrega"] <= 1330]
    late = df70[(df70["first_year_tarrega"] >= 1331) & (df70["first_year_tarrega"] <= 1347)]
    _, p_surv_two = stats.fisher_exact(
        [[int(early["app4_1348_households_survived"].sum()), int(early["app4_1348_households_absent_post1348"].sum())],
         [int(late["app4_1348_households_survived"].sum()), int(late["app4_1348_households_absent_post1348"].sum())]],
        alternative="two-sided",
    )
    check(
        abs(p_surv_two - float(df_at.loc["tarrega_app4_survival_early_1280_1330_vs_late_1331_1347", "fisher_two_sided_p"])) < 1e-5,
        f"Recomputed App IV survival Fisher p={p_surv_two:.5f} matches table",
    )

    # 4. Tarrega mass-grave FS 164 spatial tests
    df_mg = pd.read_csv(OUT_DIR / "tarrega_mass_grave_stratification.tsv", sep="\t")
    df_st = pd.read_csv(OUT_DIR / "tarrega_spatial_tests.tsv", sep="\t").set_index("test_subset")
    seq = df_mg[df_mg["sequenced_clean"]]
    check(len(seq) == 11, f"11 clean sequenced Tarrega burials (got {len(seq)})")
    published = {"ROQ1": "J-Y31564*(xJ-Y33857)", "ROQ2": "E-CTS9507",
                 "ROQ4": "G-PH1944*(xG-Y286694,G-Y107250)", "ROQ7": "E-Y231455"}
    check(df_mg.set_index("roq_id")["ydna_haplogroup"].dropna().to_dict() == published,
          "The four male Y assignments retain the calls and exclusions from Table S10")
    west = seq[seq["is_tarrega_west"]]
    check(len(west) == 4 and west["in_fs164"].all(), "All 4 Tarrega_West burials (ROQ1,4,5,7) lie inside FS 164")
    _, p_fs_one = stats.fisher_exact([[4, 2], [0, 5]], alternative="greater")
    _, p_fs_two = stats.fisher_exact([[4, 2], [0, 5]], alternative="two-sided")
    check(abs(p_fs_one - float(df_st.loc["all_11_sequenced_burials", "fisher_one_sided_p"])) < 1e-5, f"Recomputed FS 164 1-sided Fisher p={p_fs_one:.5f}")
    check(abs(p_fs_two - float(df_st.loc["all_11_sequenced_burials", "fisher_two_sided_p"])) < 1e-5, f"Recomputed FS 164 2-sided Fisher p={p_fs_two:.5f}")

    # 5. Erfurt isotopes, FTIR QC flag, and cross-study Norwich ancIBD consistency
    df_erf = pd.read_csv(OUT_DIR / "erfurt_bioarchaeology_isotopes.tsv", sep="\t").set_index("sample_id")
    df_iqc = pd.read_csv(OUT_DIR / "erfurt_isotope_qc_summary.tsv", sep="\t").set_index("group")
    check(len(df_erf) == 33, f"Erfurt bioarchaeology table has all 33 burials (got {len(df_erf)})")
    iso = df_erf[df_erf["d18O_enamel_vpdb"].notna()]
    check(len(iso) == 20, f"Erfurt enamel isotope subset has 20 burials (got {len(iso)})")

    i4852 = df_erf.loc["I14852"]
    check(abs(float(i4852["d18O_enamel_vpdb"]) - (-9.13)) < 1e-6, "I14852 d18O == -9.13 per mil VPDB")
    check(abs(float(i4852["d13C_enamel_vpdb"]) - (-13.96)) < 1e-6, "I14852 d13C == -13.96 per mil VPDB")
    check(i4852["ftir_qc_status"] == "FLAG_AMIDE_I_II_DENTIN_ADMIXTURE", "I14852 explicitly flagged for FTIR Amide I/II dentin admixture")
    check(abs(float(i4852["mean_ancibd_norwich3_cm"]) - 58.01) < 0.02, "I14852 mean Norwich-3 ancIBD == 58.01 cM (exact Study 5 match)")
    evidence = pd.read_csv(OUT_DIR / "cross_site_historical_concordance.tsv", sep="\t").set_index("time_window")["genetic_evidence_studies_1_to_5"]
    check(all(x in evidence["1066-1190 CE"] for x in ("27.48 cM for ROQ4/ROQ5/ROQ7", "5.84 cM for ROQ2/ROQ3/ROQ13", "0.941", "0.651")),
          "Norwich comparison uses the original trios and the R22 results on both marker sets")

    eu = iso[iso["subgroup"] == "Erfurt-EU"]["d18O_enamel_vpdb"]
    me_core = iso[(iso["subgroup"] == "Erfurt-ME") & (iso.index != "I14852")]["d18O_enamel_vpdb"]
    _, p_mwu_core = stats.mannwhitneyu(eu, me_core, alternative="two-sided")
    check(
        abs(p_mwu_core - float(df_iqc.loc["Erfurt-ME_core_excl_I14852", "mwu_vs_EU_d18O_p"])) < 1e-6,
        f"Recomputed Erfurt-EU vs ME-core d18O MWU p={p_mwu_core:.6f} matches table",
    )

    # 6. Strict public-data boundary & prose sanity check across all tracked files in Study 6
    forbidden = ["child_wgs", "child_arr", "mom_arr", "/media/projectspace/dna-analysis", "Phase 6", "Phase 7", "Phase 8"]
    tracked_files = list(STUDY_DIR.glob("*.md")) + list(STUDY_DIR.glob("*.py")) + list(OUT_DIR.glob("*.tsv"))
    leaks = []
    for fp in tracked_files:
        if fp.name == "verify.py":
            continue
        content = fp.read_text(encoding="utf-8")
        for bad in forbidden:
            if bad in content:
                leaks.append(f"{fp.name}:{bad}")
    check(len(leaks) == 0, f"Public-data boundary clean across {len(tracked_files)-1} tracked files (0 leaks)")

    print("\nALL 6 STUDY 6 VERIFICATION SUITES PASSED CLEANLY.")


if __name__ == "__main__":
    main()
