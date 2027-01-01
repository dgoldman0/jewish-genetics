#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/13_pattern_em_biographies."""
from __future__ import annotations

import csv
import re
from pathlib import Path

from review import verify_review

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

EXPECTED_TSVS = [
    "inputs.tsv",
    "validation_gates.tsv",
    "exp1a_em_corridor_census.tsv",
    "exp1a_em_vs_binary_recovery.tsv",
    "exp1a_individual_em_profile.tsv",
    "exp1a_mediterranean_time_slices.tsv",
    "exp1b_allrare_control.tsv",
    "exp1c_unsupervised_outliers.tsv",
    "exp2a_biography_summary.tsv",
    "exp2a_jewish_pattern_biographies.tsv",
    "exp2b_cis_coupling_clock.tsv",
    "exp3a_jewish_core_examples.tsv",
    "exp3a_jewish_core_regional_contrasts.tsv",
    "exp3a_jewish_ibd_core_precursors.tsv",
    "exp3b_cross_chrom_assortment.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"/home/[a-z0-9_.-]+/", re.I),
    re.compile(r"/Users/[a-z0-9_.-]+/", re.I),
    re.compile(r"/media/[a-z0-9_.-]+/", re.I),
    re.compile(r"/mnt/[a-z0-9_.-]+/", re.I),
    re.compile(r"\b(geekom|child_wgs|child_arr|mom_arr|dna-analysis|dna-phase8)\b", re.I),
    re.compile(r"\bPhase\s+[0-9]+\b"),
]

RATIFIED_ATLAS_SHA = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
BUNDLE_MANIFEST_SHA = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"


def load_tsv(name: str) -> list[dict[str, str]]:
    path = OUT / name
    assert path.is_file(), f"Missing output table: {path}"
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) > 0, f"Empty output table: {path}"
    return rows


def check_public_hygiene() -> int:
    checked = 0
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or path.name == "verify.py" or "work" in path.parts or "__pycache__" in path.parts:
            continue
        if path.suffix not in (".md", ".py", ".sh", ".tsv"):
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for pat in FORBIDDEN_PATTERNS:
            m = pat.search(text)
            assert m is None, f"Public-boundary violation ({pat.pattern}) in {path.relative_to(HERE)}: {m.group(0)!r}"
        checked += 1
    return checked


def main() -> None:
    for name in EXPECTED_TSVS:
        load_tsv(name)

    actual_out_files = sorted(p.name for p in OUT.iterdir() if p.is_file())
    assert actual_out_files == sorted(EXPECTED_TSVS), f"Unexpected files in outputs/: {actual_out_files}"

    # 1. Public input provenance manifest & digests
    inputs = {r["name"]: r for r in load_tsv("inputs.tsv")}
    assert len(inputs) == 9, f"Expected 9 input provenance entries, got {len(inputs)}"
    assert inputs["atlas-catalog/manifest.json"]["sha256"] == RATIFIED_ATLAS_SHA
    assert inputs["merged_45panel_tarrega/merge_manifest.tsv"]["sha256"] == BUNDLE_MANIFEST_SHA
    assert "pa=0.1.0" in inputs["software_versions"]["sha256"]
    assert "ak=0.5.0" in inputs["software_versions"]["sha256"]
    assert "gn=0.9.0" in inputs["software_versions"]["sha256"]
    for nm, r in inputs.items():
        assert not Path(r["source"]).is_absolute(), f"Absolute path in inputs.tsv source: {nm}"
        if nm != "software_versions":
            assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0, f"Bad digest/bytes for {nm}"

    # 2. Five archived implementation checks (see the dated design comparison)
    gates = {r["gate"]: r for r in load_tsv("validation_gates.tsv")}
    assert len(gates) == 5, f"Expected 5 validation gates, got {len(gates)}"
    for gname, rec in gates.items():
        assert rec["status"] == "PASS", f"Validation gate failed: {gname} -> {rec}"
    assert "clusters=3131" in gates["Gate0a_Atlas_And_Models"]["observed"]
    assert "j_ibd=278" in gates["Gate0a_Atlas_And_Models"]["observed"]
    assert "min_conc=1.000000" in gates["Gate0b_ExtraMedieval_Concordance"]["observed"]
    assert "pack_rt_mm=0" in gates["Gate0b_ExtraMedieval_Concordance"]["observed"]
    assert "MJ43_bin_50v100=0.0000" in gates["Gate0c_CoverageInvariance_MJ43"]["observed"]
    assert "overlap=0" in gates["Gate0d_CohortDisjointness"]["observed"]
    assert "n_all_rare=65451" in gates["Gate0e_AllRare_Parity"]["observed"]

    # 3. Module 1: Purged EM recovery, capture parity & time-sliced Mediterranean curves
    rec = {(r["corridor"], r["cohort"]): r for r in load_tsv("exp1a_em_vs_binary_recovery.tsv")}
    assert float(rec[("AFRO_MAGHREB", "Medieval_Jewish_AG_TW_36")]["em_p50_vs_binary_ratio"]) >= 4.0
    assert float(rec[("AFRO_MAGHREB", "Medieval_Jewish_AG_TW_36")]["loco_resid_p_vs_null"]) < 0.05
    assert float(rec[("AFRO_MAGHREB", "Medieval_Jewish_All43")]["loco_resid_p_vs_null"]) < 0.05
    assert float(rec[("SSA_WCS_SPEC", "Medieval_Jewish_AG_TW_36")]["em_p50_vs_binary_ratio"]) >= 4.0

    ts = {(r["corridor"], r["cohort"]): r for r in load_tsv("exp1a_mediterranean_time_slices.tsv")}
    assert float(ts[("AFRO_MAGHREB", "Medieval_Jewish_All43")]["em_vs_allrare_spearman_rho"]) > 0.90
    assert float(ts[("SSA_WCS_SPEC", "Medieval_Jewish_All43")]["em_vs_allrare_spearman_rho"]) > 0.80
    # Purged Eastern_EUR_Med sits at/below NW_EUR_Null on AllRare
    assert float(ts[("AFRO_MAGHREB", "Eastern_EUR_Med")]["allrare_rate"]) < float(ts[("AFRO_MAGHREB", "Med_NW_EUR_Null")]["allrare_rate"])
    # Mediterranean Roman-horizon step change & MJ above Pre-Roman / Punic / post-Roman Italy
    assert float(ts[("AFRO_MAGHREB", "Italy_Imperial")]["allrare_rate"]) > 1.5 * float(ts[("AFRO_MAGHREB", "Italy_PreRoman")]["allrare_rate"])
    assert float(ts[("AFRO_MAGHREB", "Medieval_Jewish_All43")]["allrare_rate"]) > 2.0 * float(ts[("AFRO_MAGHREB", "Punic_Core_Med")]["allrare_rate"])
    assert float(ts[("AFRO_MAGHREB", "Erfurt_ME")]["allrare_rate"]) > 2.0 * float(ts[("AFRO_MAGHREB", "Erfurt_EU")]["allrare_rate"])
    assert float(ts[("SSA_WCS_SPEC", "Medieval_Jewish_All43")]["allrare_rate"]) > 4.0 * float(ts[("SSA_WCS_SPEC", "Med_NW_EUR_Null")]["allrare_rate"])
    assert float(ts[("SSA_WCS_SPEC", "Medieval_Jewish_AG_TW_36")]["allrare_rate"]) > 4.0 * float(ts[("SSA_WCS_SPEC", "Med_NW_EUR_Null")]["allrare_rate"])

    ind_rows = load_tsv("exp1a_individual_em_profile.tsv")
    assert sum(1 for r in ind_rows if r["tier"] == "primary") == 43
    assert sum(1 for r in ind_rows if r["tier"] == "sparse") == 5
    assert len(load_tsv("exp1c_unsupervised_outliers.tsv")) == 50

    # 4. Module 2: Arrival biographies & two-scale cis-coupling clock
    bio_sum = {r["corridor"]: r for r in load_tsv("exp2a_biography_summary.tsv")}
    assert int(bio_sum["AFRO_MAGHREB"]["n_mj_carried_haps"]) == 23
    assert int(bio_sum["AFRO_MAGHREB"]["n_we_rising_p05"]) >= 6
    bio_all = load_tsv("exp2a_jewish_pattern_biographies.tsv")
    assert any(r["hap_id"] == "rcl_5a8dbeef2c50caaa:h1" and r["s10_pocket"] == "P06" and float(r["we_t_adj"]) > 4.5 for r in bio_all)

    clk = {(r["pattern_subset"], r["cohort"]): r for r in load_tsv("exp2b_cis_coupling_clock.tsv")}
    assert float(clk[("maghreb_africa_patterns", "SSA_WCS")]["meso_mean_dll"]) > 0.20
    assert float(clk[("maghreb_africa_patterns", "Medieval_Jewish_All43")]["meso_mean_dll"]) < 0.01
    assert float(clk[("maghreb_africa_patterns", "Medieval_Jewish_All43")]["micro_ll_rel_gain"]) > 0.15
    assert float(clk[("maghreb_africa_patterns", "Medieval_Jewish_AG_TW_36")]["micro_ll_rel_gain"]) > 0.15
    assert float(clk[("all_patterns", "Medieval_Jewish_All43")]["meso_mean_dll"]) > 0.01

    # 5. Module 3A: 216 / 278 Jewish ibd_clade cores paired on short_ld + 16 on rare_cluster
    prec = {(r["nested_scale"], r["core_subset"], r["disjoint_region"]): r for r in load_tsv("exp3a_jewish_ibd_core_precursors.tsv")}
    assert int(prec[("short_ld", "All_278_Jewish_Cores", "Levant_BA_IA")]["n_paired_cores"]) == 216
    assert int(prec[("short_ld", "Pure_MJ_Cores", "Maghreb_Core")]["n_paired_cores"]) == 198
    assert float(prec[("short_ld", "Pure_MJ_Cores", "Maghreb_Core")]["conf_ratio"]) > 2.5
    assert float(prec[("short_ld", "Pure_MJ_Cores", "Maghreb_Core")]["conf_wilcoxon_p"]) < 1e-5
    assert float(prec[("short_ld", "Pure_MJ_Cores", "SSA_All")]["conf_wilcoxon_p"]) > 0.10
    assert int(prec[("rare_cluster", "All_278_Jewish_Cores", "Italy_Imperial")]["n_paired_cores"]) == 16
    assert float(prec[("rare_cluster", "All_278_Jewish_Cores", "Pre1000_Levant_AegeanAnat")]["meanp_wilcoxon_p"]) < 0.02

    ct = {(r["core_subset"], r["region"], r["reference_region"]): r for r in load_tsv("exp3a_jewish_core_regional_contrasts.tsv")}
    assert float(ct[("Pure_MJ_Cores", "AegeanAnat_Rom_LateAnt", "Med_NW_EUR_Null")]["conf_wilcoxon_p"]) < 0.005
    assert float(ct[("Pure_MJ_Cores", "Italy_Imperial", "Med_NW_EUR_Null")]["conf_wilcoxon_p"]) < 0.02
    assert float(ct[("Pure_MJ_Cores", "Italy_LateAnt_Med", "Med_NW_EUR_Null")]["meanp_wilcoxon_p"]) < 0.05
    assert float(ct[("Erfurt_EU_Cores", "Italy_Imperial", "Eastern_EUR_Med")]["meanp_wilcoxon_p"]) < 0.001

    # 6. Module 3B: Cross-chromosome assortment clock & calibrated power
    assort = {(r["test_type"], r["corridor"], r["stratum"]): r for r in load_tsv("exp3b_cross_chrom_assortment.tsv")}
    # Positive controls strongly overdispersed
    for pos_c in ("Italy_Imperial", "Iberia_Islamic_HighMed", "Punic_oAfrica"):
        assert float(assort[("empirical_allrare", "AFRO_MAGHREB", pos_c)]["rod_resid"]) > 3.0
        assert float(assort[("empirical_allrare", "AFRO_MAGHREB", pos_c)]["perm_p_onesided_resid"]) <= 0.002
        assert float(assort[("empirical_allrare", "SSA_WCS_SPEC", pos_c)]["rod_resid"]) > 4.0
        assert float(assort[("empirical_allrare", "SSA_WCS_SPEC", pos_c)]["perm_p_onesided_resid"]) <= 0.002
    # Calibrated F1/F2/F3 detection power verified
    assert assort[("power_allrare_15pct_F1_q50", "AFRO_MAGHREB", "Medieval_Jewish_All43")]["perm_p_onesided_resid"] == "power=50/50"
    assert assort[("power_allrare_25pct_F3_q125", "SSA_WCS_SPEC", "Medieval_Jewish_All43")]["perm_p_onesided_resid"] == "power=50/50"
    # Within-stratum high-coverage medieval Jews show independent assortment
    assert float(assort[("empirical_allrare_hc", "SSA_WCS_SPEC", "WithinStratum_HC34")]["perm_p_onesided_resid"]) > 0.20
    assert float(assort[("empirical_allrare_hc", "MAGHREB_SPEC", "WithinStratum_HC34")]["perm_p_onesided_resid"]) > 0.20
    assert float(assort[("empirical_allrare_hc", "AFRO_MAGHREB", "WithinStratum_HC34")]["perm_p_onesided_resid"]) > 0.05
    assert float(assort[("empirical", "AFRO_MAGHREB", "Medieval_Jewish_All43")]["perm_p_onesided_resid"]) > 0.20

    # 7. Publication figures present and non-empty
    for fname in ("pattern_em_biographies.png", "pattern_em_biographies.pdf"):
        fp = FIG / fname
        assert fp.is_file() and fp.stat().st_size > 20_000, f"Missing or too small figure: {fp}"

    verify_review()
    n_checked = check_public_hygiene()
    print(f"PASS: Study 13 archive and recount agree ({len(EXPECTED_TSVS)} TSVs, 5 recorded checks, 216 paired Jewish cores, {n_checked} public-hygiene files clean).")


if __name__ == "__main__":
    main()
