#!/usr/bin/env python3
"""
Standalone offline verification script for akbari_jewish_sweep.
Verifies presence, non-emptiness, schema, exact denominator reconciliation,
calibration bounds, cross-table invariants, and generated figures without
requiring geekom or large binary genotype archives.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
SCRIPTS = HERE / "scripts"


def read_tsv(path: Path) -> list[dict]:
    assert path.is_file(), f"Missing required TSV: {path}"
    with path.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) > 0, f"Empty TSV: {path}"
    return rows


def main() -> int:
    # 1. Required docs, scripts, figures
    for req in [
        HERE / "DESIGN.md",
        HERE / "README.md",
        SCRIPTS / "01_audit_prior_screens.py",
        SCRIPTS / "02_prepare_bundles_and_anchors.py",
        SCRIPTS / "03_sweep_kinship_and_stage2.py",
        SCRIPTS / "04_affinity_fstats_and_se_clusters.py",
        SCRIPTS / "05_audit_i34375_and_sensitivity.py",
        SCRIPTS / "06_make_figures.py",
        FIG / "fig1_full_akbari_sweep_and_i34375.png",
        FIG / "fig2_se_clusters_and_wave2.png",
    ]:
        assert req.is_file() and req.stat().st_size > 0, f"Missing or empty required file: {req}"

    # Verify PNG magic headers
    for png in (FIG / "fig1_full_akbari_sweep_and_i34375.png", FIG / "fig2_se_clusters_and_wave2.png"):
        with png.open("rb") as f:
            assert f.read(8) == b"\x89PNG\r\n\x1a\n", f"Invalid PNG header: {png}"

    # 2. Inputs manifest SHA-256 format & count
    inputs = read_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 21, f"Expected 21 input records, got {len(inputs)}"
    for r in inputs:
        h = r["sha256"]
        assert len(h) == 64 and all(c in "0123456789abcdef" for c in h), f"Bad sha256 for {r['name']}"
        assert int(r["bytes"]) > 0, f"Non-positive bytes for {r['name']}"

    # 3. Prior Akbari screen audit invariants
    prior = read_tsv(OUT / "prior_akbari_screen_audit.tsv")
    prior_map = {r["source_file"]: r for r in prior}
    assert int(prior_map["joint_leads.tsv"]["total_rows"]) == 17554
    assert int(prior_map["joint_leads.tsv"]["medieval_jewish_38_hits"]) == 0
    assert int(prior_map["joint_leads.tsv"]["jewish_owned_88_hits"]) == 0
    assert int(prior_map["joint_leads.tsv"]["wave1_akbari_internal_hits"]) == 0
    assert int(prior_map["joint_leads.tsv"]["wave1_historical_hits"]) == 1
    assert int(prior_map["common_leads.tsv"]["wave1_akbari_internal_hits"]) == 0
    assert int(prior_map["native_leads.tsv"]["wave1_akbari_internal_hits"]) == 0
    read_tsv(OUT / "prior_akbari_jewish_panel_leads.tsv")
    read_tsv(OUT / "prior_akbari_wave1_leads.tsv")
    read_tsv(OUT / "prior_screen_subthreshold_tail.tsv")

    # 4. OOF-SVD calibration & pool denominator reconciliation
    cal = read_tsv(OUT / "kinship_calibration.tsv")
    assert len(cal) == 4
    for r in cal:
        assert abs(float(r["med_z"])) < 0.05, f"Calibration drift in {r}"

    denoms = read_tsv(OUT / "pool_denominators.tsv")
    assert len(denoms) == 5
    d_map = {(r["sweep"], r["pool"]): r for r in denoms}
    assert int(d_map[("sweep1_full_akbari", "mj_vs_full_akbari")]["tested_total"]) == 42 * 9426
    assert int(d_map[("sweep1_full_akbari", "mj_vs_full_akbari")]["held_pairs_separated"]) == 42 * 55
    assert int(d_map[("sweep2_se_local", "mj_vs_se")]["tested_total"]) == 42 * 2454
    assert int(d_map[("sweep2_se_local", "mj_vs_se")]["held_pairs_separated"]) == 42 * 4
    assert int(d_map[("sweep2_se_local", "wave1_vs_other_se")]["tested_total"]) == 27 * 2427
    assert int(d_map[("sweep2_se_local", "wave1_internal")]["tested_total"]) == 27 * 26 // 2
    for r in denoms:
        assert int(r["tested_total"]) == int(r["held_pairs_separated"]) + int(r["tested_nonheld"])
        assert int(r["assessable_nonheld"]) <= int(r["tested_nonheld"])

    val = read_tsv(OUT / "stage2_validation_summary.tsv")
    assert len(val) == sum(int(r["stage2_validated"]) for r in denoms) == 80
    assert sum(int(r["numerical_pass"]) for r in val) == 0
    read_tsv(OUT / "kinship_leads_ranked.tsv")

    # 5. Sweep 1 & Sweep 2 f-stats, SE atlas, Wave-2 candidates, focal I34375
    ref_f = read_tsv(OUT / "reference_anchor_fstats.tsv")
    ref_p = read_tsv(OUT / "reference_pca_and_axes.tsv")
    assert len(ref_f) == len(ref_p) == 30

    s1_cl = read_tsv(OUT / "sweep1_full_region_date_summary.tsv")
    s1_top = read_tsv(OUT / "sweep1_top_individuals_and_wave1.tsv")
    assert sum(1 for r in s1_top if r["wave1"] == "1") == 27

    se_cl = read_tsv(OUT / "sweep2_se_clusters_summary.tsv")
    se_ind = read_tsv(OUT / "sweep2_se_individuals_atlas.tsv")
    assert len(se_ind) == 2454
    assert sum(1 for r in se_ind if r["identity_held"] == "1") == 4
    assert sum(1 for r in se_ind if r["wave1"] == "1") == 27
    assert sum(1 for r in se_ind if r["tv_only_guard"] == "1") == 16
    assert sum(int(r["n"]) for r in se_cl if r["cluster_type"] == "se_ancestry_cluster") == 2450

    w2 = read_tsv(OUT / "wave2_expansion_candidates.tsv")
    w2_ids = [r["genetic_id"] for r in w2]
    assert len(w2_ids) == len(set(w2_ids)), "Duplicate genetic_id in wave2_expansion_candidates.tsv"
    assert all(r["wave1"] == "0" and r["identity_held"] == "0" for r in w2)
    assert "akbari4:I12682.AG.TW" in w2_ids
    rivals = read_tsv(OUT / "wave2_rival_clusters_ranked.tsv")
    assert len(rivals) >= 3

    i34_f = read_tsv(OUT / "focal_i34375_f4_audit.tsv")
    i34_r = read_tsv(OUT / "focal_i34375_mj_stratum_ratios.tsv")
    assert len(i34_f) == 58 and len(i34_r) == 8

    # 6. Check zero private local paths leaked into committed markdown or scripts
    forbidden = ["/media/projectspace/dna-analysis", "child_wgs", "child_arr", "mom_arr"]
    for txt_file in [HERE / "DESIGN.md", HERE / "README.md", *sorted(SCRIPTS.glob("*.py"))]:
        txt = txt_file.read_text(encoding="utf-8")
        for bad in forbidden:
            assert bad not in txt, f"Forbidden private string {bad!r} found in {txt_file}"

    print(
        f"PASS: akbari_jewish_sweep offline verification succeeded "
        f"(21 inputs, 19 TSVs, 2 PNGs, 80 Stage-2 runs, 2,454 SE profiles, {len(w2)} Wave-2 candidates)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
