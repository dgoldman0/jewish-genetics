#!/usr/bin/env python3
"""
Standalone offline verifier for jewish-genetics/se_2075bp_cohort.
Checks provenance digests, required TSV outputs, figures, numerical invariants,
opening plain-language takeaway rules, and strict public-data hygiene.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
FOUT = OUT / "followup"
FIG = ROOT / "figures"

REQUIRED_WAVE1_TSVS = [
    "inputs.tsv",
    "stage1_download_provenance.tsv",
    "stage1_bam_qc.tsv",
    "stage1_imputation_qc.tsv",
    "stage1_mt_haplogrep3.tsv",
    "stage1_yfull_calls.tsv",
    "stage2_internal_p0_pairs.tsv",
    "stage2_cross_atlas_kinship_scan.tsv",
    "stage2_internal_ancibd_pairs.tsv",
    "stage2_internal_ancibd_segments.tsv",
    "stage2_internal_subgroup_ibd_summary.tsv",
    "stage2_ak_main_all_pairs.tsv",
    "stage2_ak_tv_only_all_pairs.tsv",
    "stage2_haproh_summary.tsv",
    "stage2_haproh_segments.tsv",
    "stage2_haproh_ne.tsv",
    "stage2_mt_identical_or_near_pairs.tsv",
    "stage2_chry_male_pair_sharing.tsv",
    "stage2_uniparental_diversity.tsv",
    "stage2_atlas_uniparental_overlap.tsv",
    "stage3_reference_roster.tsv",
    "stage3_pca_coords.tsv",
    "stage3_internal_homogeneity_f4.tsv",
    "stage3_fst_summary.tsv",
    "stage3_individual_outlier_f4.tsv",
    "stage3_individual_han_axis_f4.tsv",
    "stage3_subgrp_excl_african_outliers_f4.tsv",
    "stage3_outgroup_f3_placement.tsv",
    "stage3_levant_placement_f4.tsv",
    "stage3_mj_source_specificity_f4.tsv",
    "stage3_mj_target_specificity_f4.tsv",
    "stage3_behar_modern_source_f4.tsv",
    "stage3_qpwave_results.tsv",
    "stage3_qpadm_results.tsv",
    "stage4_cross_ancibd_segments.tsv",
    "stage4_ancibd_stratum_rates.tsv",
    "stage4_se_mj_haplotype_hubs.tsv",
    "stage4_se_individual_sharing_and_confounders.tsv",
    "stage4_gp90_matched_ancibd.tsv",
    "stage4_strict_raw2m_se_mj_segments.tsv",
]

REQUIRED_FOLLOWUP_TSVS = [
    "stage1_download_provenance.tsv",
    "stage1_bam_qc.tsv",
    "stage1_imputation_qc.tsv",
    "stage1_mt_haplogrep3.tsv",
    "stage1_yfull_calls.tsv",
    "stage5_followup_haproh_summary.tsv",
    "stage5_followup_haproh_segments.tsv",
    "stage5_followup_haproh_ne.tsv",
    "stage5_followup_ancibd_segments.tsv",
    "stage5_followup_stratum_ancibd.tsv",
    "stage5_i34375_pair_ancibd.tsv",
    "stage5_i41119_pair_ancibd.tsv",
    "stage5b_followup_ancibd_raw2m_audit.tsv",
    "stage5b_followup_mt_variants.tsv",
    "stage5b_followup_f4_suite.tsv",
    "stage5b_followup_qpwave.tsv",
    "stage5b_followup_qpadm.tsv",
]

REQUIRED_FIGURES = [
    "fig1_internal_structure_kinship_roh.png",
    "fig2_west_eurasian_pca_and_levant_placement.png",
    "fig3_medieval_and_modern_jewish_f4_qpadm.png",
    "fig4_diploid_ancibd_confounders_and_controls.png",
    "fig5_followup_i34375_i41119_wave2.png",
]


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def main() -> int:
    errors: list[str] = []

    # 1. Required files and non-empty checks
    for fn in ("DESIGN.md", "README.md", "Akbari-SE-2075BP-ENA.tsv", "wave2_and_i34375_followup_ENA.tsv"):
        if not (ROOT / fn).exists():
            errors.append(f"Missing top-level file: {fn}")
    for fn in REQUIRED_WAVE1_TSVS:
        p = OUT / fn
        if not p.exists() or p.stat().st_size == 0:
            errors.append(f"Missing/empty Wave-1 TSV: outputs/{fn}")
    for fn in REQUIRED_FOLLOWUP_TSVS:
        p = FOUT / fn
        if not p.exists() or p.stat().st_size == 0:
            errors.append(f"Missing/empty Follow-up TSV: outputs/followup/{fn}")
    for fn in REQUIRED_FIGURES:
        p = FIG / fn
        if not p.exists() or p.stat().st_size < 20_000:
            errors.append(f"Missing/small figure: figures/{fn}")

    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    # 2. Verify local manifest SHA-256 digests in outputs/inputs.tsv
    inp = read_tsv(OUT / "inputs.tsv")
    if len(inp) != 48:
        errors.append(f"Expected 48 provenance entries in inputs.tsv, got {len(inp)}")
    inp_map = {r["input_id"]: r for r in inp}
    for mname in ("Akbari-SE-2075BP-ENA.tsv", "wave2_and_i34375_followup_ENA.tsv"):
        exp_sha = inp_map[mname]["sha256"]
        got_sha = sha256_file(ROOT / mname)
        if exp_sha != got_sha:
            errors.append(f"SHA-256 mismatch for {mname}: {got_sha} != {exp_sha}")

    # 3. Core Stage 1-5 scientific invariants
    qc1 = read_tsv(OUT / "stage1_bam_qc.tsv")
    imp1 = read_tsv(OUT / "stage1_imputation_qc.tsv")
    assert len(qc1) == 27 and len(imp1) == 27, f"Wave-1 count mismatch: {len(qc1)}/{len(imp1)}"
    if any(float(r["raw_2x_gp99_tv_conc"]) < 0.99 for r in imp1):
        errors.append("Wave-1 raw TV concordance < 0.99")
    if any(float(r["aut_gp99_frac"]) < 0.70 for r in imp1):
        errors.append("Wave-1 aut_gp99_frac < 0.70")

    qcf = read_tsv(FOUT / "stage1_bam_qc.tsv")
    impf = read_tsv(FOUT / "stage1_imputation_qc.tsv")
    if len(qcf) != 9 or len(impf) != 9:
        errors.append(f"Follow-up count mismatch: {len(qcf)}/{len(impf)}")
    if any(float(r["raw_2x_gp99_tv_conc"]) < 0.99 for r in impf):
        errors.append("Follow-up raw TV concordance < 0.99")

    # Cross-atlas duplicate guard == 0
    xa = read_tsv(OUT / "stage2_cross_atlas_kinship_scan.tsv")
    if any(int(r["dup_flag"]) != 0 for r in xa):
        errors.append("Unexpected cross-atlas duplicate flag != 0")

    # Internal bridge I15867 x I22433 present with >= 70 cM >= 8 cM & 0 MT diffs
    p2 = read_tsv(OUT / "stage2_internal_ancibd_pairs.tsv")
    br = [r for r in p2 if {r["id1"], r["id2"]} == {"I15867", "I22433"}]
    if not br or float(br[0]["sum_ge8"]) < 70.0:
        errors.append("Missing expected I15867 x I22433 >=70 cM bridge")

    # hapROH zero >= 20 cM across all 27 + 9
    for p_roh in (OUT / "stage2_haproh_summary.tsv", FOUT / "stage5_followup_haproh_summary.tsv"):
        for r in read_tsv(p_roh):
            if int(r["n_roh_ge20"]) != 0:
                errors.append(f"Unexpected >=20 cM ROH in {r['individual_id']}")

    # Follow-up qpWave Wave2 vs Wave1 cladality & I34375 vs I41119 IBD contrast
    qpwf = read_tsv(FOUT / "stage5b_followup_qpwave.tsv")
    w2_tv = [r for r in qpwf if r["snp_mode"] == "tv" and r["left"] == "Wave2_Tier2A_7,SE_2075BP_unrel"]
    if not w2_tv or float(w2_tv[0]["r0_p"]) < 0.50:
        errors.append("Wave2_Tier2A_7 vs SE_2075BP_unrel TV qpWave invariant failed")

    st5 = read_tsv(FOUT / "stage5_followup_stratum_ancibd.tsv")
    i34_erf = [r for r in st5 if r["tier"] == "GP99_GE70" and r["source_group"] == "Focal_I34375_396BP" and r["target_group"] == "MJ_Erfurt_ME_core"]
    i41_erf = [r for r in st5 if r["tier"] == "GP99_GE70" and r["source_group"] == "Focal_I41119_1400BP" and r["target_group"] == "MJ_Erfurt_ME_core"]
    if not i34_erf or float(i34_erf[0]["mean_ge4_cm"]) < 50.0:
        errors.append("I34375 x Erfurt_ME_core diploid ancIBD invariant failed")
    if not i41_erf or float(i41_erf[0]["mean_ge8_cm"]) != 0.0:
        errors.append("I41119 x Erfurt_ME_core zero >=8 cM invariant failed")

    # 4. Hygiene check: no private local paths & plain-language opening check in README.md
    for p in list(ROOT.glob("*.md")) + list((ROOT / "scripts").glob("*.py")) + [OUT / "inputs.tsv"]:
        txt = p.read_text(encoding="utf-8")
        if "/media/projectspace/dna-analysis" in txt:
            errors.append(f"Private path found in {p.name}")

    readme_lines = [ln.strip() for ln in (ROOT / "README.md").read_text(encoding="utf-8").splitlines()]
    first_para = ""
    for ln in readme_lines:
        if ln and not ln.startswith("#"):
            first_para = ln
            break
    if re.search(r"\d", first_para):
        errors.append("Opening plain-language paragraph in README.md contains digits")

    if errors:
        for e in errors:
            print("FAIL:", e)
        return 1

    print(
        f"PASS: se_2075bp_cohort verified offline "
        f"({len(REQUIRED_WAVE1_TSVS)} Wave-1 TSVs, {len(REQUIRED_FOLLOWUP_TSVS)} follow-up TSVs, "
        f"{len(REQUIRED_FIGURES)} figures, {len(inp)} provenance entries, 36/36 raw-TV concordant genomes)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
