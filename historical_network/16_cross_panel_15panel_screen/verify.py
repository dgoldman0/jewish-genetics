#!/usr/bin/env python3
"""Offline verification audit for Study 16 (16_cross_panel_15panel_screen)."""
from __future__ import annotations

import csv
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

BANNED_OVERCLAIM_RE = re.compile(
    r"\b(proves|proved|confirms|confirmed|verifies|verified_claim|demonstrates|establishes|"
    r"decisively|unambiguously|unequivocally|definitively|conclusively|rules out|eliminates|"
    r"cleanly|easily|sharply|flawless|spotless|100% precision|100% recall|0\.00% FPR)\b",
    re.IGNORECASE,
)

PRIVATE_MARKERS = ("FAM_CHILD", "FAM_MOTHER", "child_wgs", "child_arr", "mom_arr", "dna-analysis", "dna-phase8")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    require(p.is_file(), f"Missing output table: {p}")
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Provenance inputs.tsv & public-data hygiene
    inputs = read_tsv("inputs.tsv")
    require(len(inputs) == 16, f"Expected 16 input provenance rows, got {len(inputs)}")
    for r in inputs:
        require(len(r["sha256"]) == 64, f"Bad SHA-256 in inputs.tsv: {r}")
        require(int(r["size_bytes"]) > 0, f"Non-positive size in inputs.tsv: {r}")
        for pm in PRIVATE_MARKERS:
            require(pm not in str(r), f"Private marker {pm} leaked in inputs.tsv: {r}")

    # 2. Manifest invariants (3,723 = 30 roots + 3,693 disjoint targets across 18 partitions)
    manifest = read_tsv("cohort_manifest.tsv")
    require(len(manifest) == 3723, f"Expected 3,723 manifest rows, got {len(manifest)}")
    roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    targs = [r for r in manifest if r["is_jewish_root"] == "0"]
    require(len(roots) == 30 and len(targs) == 3693, "Root/target split mismatch")
    require(len({r["genetic_id"] for r in manifest}) == 3723, "Duplicate genetic_id in manifest")
    require(len({r["master_id"] for r in manifest}) == 3723, "Duplicate master_id in manifest")
    parts = {r["partition"] for r in targs}
    require(len(parts) == 18, f"Expected 18 disjoint target partitions, got {len(parts)}")

    # 3. Stage 1 lineage projection invariants
    root_inv = read_tsv("stage1_root_lineage_inventory.tsv")
    lin_matches = read_tsv("stage1_cross_panel_lineage_matches.tsv")
    tier_c = read_tsv("stage1_tier_c_priority_pairs.tsv")
    lin_sum = read_tsv("stage1_lineage_summary_by_panel.tsv")
    require(len(root_inv) == 30, f"Expected 30 root inventory rows, got {len(root_inv)}")
    require(len(lin_matches) == 998, f"Expected 998 lineage pair-system rows, got {len(lin_matches)}")
    require(len(tier_c) == 330, f"Expected 330 unique Tier-C pairs, got {len(tier_c)}")
    require(sum(int(r["total_pairs"]) for r in lin_sum) == 998, "Panel lineage summary total mismatch")
    dual = [r for r in tier_c if int(r["n_systems"]) >= 2]
    require(len(dual) == 1 and dual[0]["root_id"] == "I14904.AG" and dual[0]["target_id"] == "I15551.AG", "Dual-system match mismatch")
    rare_exact = [
        r for r in lin_matches
        if r["state"] in ("same_branch", "same_label") and int(r["shared_nonroot_carriers"]) <= 10
    ]
    require(len(rare_exact) == 14, f"Expected 14 rare exact matches, got {len(rare_exact)}")

    # 4. Gate 1 source integrity & allele polarity
    gate1 = read_tsv("stage2_gate1_source_integrity.tsv")
    require(len(gate1) == 6 and all(r["passed"] == "1" for r in gate1), f"Gate 1 failed: {gate1}")

    # 5. Stage 2 18-partition summary & controls
    ps = read_tsv("stage2_partition_summary.tsv")
    prov = read_tsv("stage2_run_provenance.tsv")
    ctrls = read_tsv("stage2_positive_controls.tsv")
    stab = read_tsv("stage2_stability_results.tsv")
    require(len(ps) == 18, f"Expected 18 partitions in summary, got {len(ps)}")
    tot_possible = sum(int(r["cross_possible"]) for r in ps)
    tot_scored = sum(int(r["cross_scored"]) for r in ps)
    require(tot_possible == 110790, f"Expected 110,790 possible pairs, got {tot_possible}")
    require(tot_scored == 110572, f"Expected 110,572 scored pairs, got {tot_scored}")
    require(sum(int(r["tier_a_triggers"]) for r in ps) == 0, "Unexpected Tier A trigger")
    require(sum(int(r["tier_b_relaxed"]) for r in ps) == 0, "Unexpected Tier B relaxed lead")
    require(sum(int(r["cross_stable_12cm"]) for r in ps) == 0, "Unexpected stable cross-panel link")
    require(sum(int(r["cross_hmm_coinc_12cm"]) for r in ps) == 1, "Expected exactly 1 HMM coincident lead (SB676 x I21850)")
    require(prov[0]["adaptive_kinship_version"] == "0.2.0", "Unexpected adaptive_kinship version")

    # Negative control (pacific)
    pac = next(r for r in ps if r["partition"] == "pacific")
    require(
        int(pac["cross_scored"]) == 3597
        and int(pac["tier_a_triggers"]) == 0
        and int(pac["tier_b_relaxed"]) == 0
        and int(pac["cross_hmm_coinc_12cm"]) == 0,
        f"Pacific negative control mismatch: {pac}",
    )

    # Positive controls (within-Jewish close & within-regional)
    for pair_key in (("I14850.AG", "I14853.AG"), ("I14852.AG.TW", "ROQ7")):
        sub = [r for r in stab if r["pair_role"] == "within_jewish_core" and tuple(sorted((r["id1"], r["id2"]))) == pair_key]
        require(len(sub) == 18, f"Expected 18 partition rows for {pair_key}, got {len(sub)}")
        require(all(int(r["trigger"]) == 1 for r in sub), f"Missed trigger on {pair_key}")
        require(all(r["hmm_coincident_12cm"] != "none" for r in sub), f"Missed HMM coinc on {pair_key}")
        west_eur = [r for r in sub if r["partition"] != "pacific"]
        require(all(r["evidence"] == "stable" for r in west_eur), f"Non-stable West Eurasian control on {pair_key}")

    reg_ctrls = [r for r in ctrls if r["control_group"] == "within_regional"]
    reg_trig = sum(int(r["triggered"]) for r in reg_ctrls)
    require(len(reg_ctrls) == 412 and reg_trig == 392, f"Regional control count mismatch: {reg_trig}/{len(reg_ctrls)}")

    # 6. Stage 3 independent rejection of SB676.SG x I21850.AG
    s3 = read_tsv("stage3_sb676_i21850_audit.tsv")
    require(len(s3) == 2, f"Expected 2 Stage 3 window rows, got {len(s3)}")
    for r in s3:
        require(r["verdict"] == "REJECTED_ARTIFACT", f"Unexpected Stage 3 verdict: {r}")
        require(int(r["forced_20seed_priority_votes"]) == 0, f"Unexpected priority votes: {r}")
        require(float(r["sb676_gp99_oh_rate"]) >= 0.07, f"Unexpected diploid OH rate: {r}")

    # 6b. Post-1000 CE Mediterranean addendum (31 distinct targets from 34 unpaneled AADR rows)
    add_roster = read_tsv("addendum_post1000_med_roster.tsv")
    add_lin = read_tsv("addendum_post1000_med_lineages.tsv")
    add_ctrl = read_tsv("addendum_post1000_med_controls.tsv")
    add_best = read_tsv("addendum_post1000_med_best_per_target.tsv")
    add_stab = read_tsv("addendum_post1000_med_stability_hmm.tsv")
    add_raw = read_tsv("addendum_post1000_med_raw_audit.tsv")
    add_prov = {r["key"]: r["value"] for r in read_tsv("addendum_post1000_med_provenance.tsv")}
    require(len(add_roster) == 31 and len(add_best) == 31, f"Expected 31 addendum targets, got {len(add_roster)}/{len(add_best)}")
    require(sum(1 for r in add_roster if r["master_in_17p"] == "0") == 26, "Expected 26 targets absent from 17-panel release")
    require(sum(1 for r in add_best if r["scoring_mode"] == "all_and_tv") == 23, "Expected 23 UDG-treated targets")
    require(sum(1 for r in add_best if r["scoring_mode"] == "tv_only_dsminus") == 8, "Expected 8 ds.minus targets")
    require(sum(int(r["triggered"]) for r in add_best) == 0, "Unexpected addendum cross-panel trigger")
    require(len(add_lin) == 19 and all(r["state"] not in ("same_branch", "same_label") for r in add_lin), "Unexpected addendum lineage count/state")
    require(len(add_ctrl) == 7 and sum(int(r["triggered"]) for r in add_ctrl) == 3, "Addendum control count mismatch")
    require(len(add_raw) == 1 and add_raw[0]["verdict"] == "REJECTED_ARTIFACT" and float(add_raw[0]["ratio_tv_vs_chr_bg"]) >= 0.98, "Addendum raw audit mismatch")
    require(add_prov["adaptive_kinship_version"] == "0.2.0" and int(add_prov["udg_pairs_scored"]) == 690 and int(add_prov["dsminus_tv_pairs_scored"]) == 240, "Addendum provenance mismatch")
    require(len(add_stab) >= 70, f"Unexpected addendum stability row count: {len(add_stab)}")

    # 6c. NW Europe, Nordic, and isolated eastern-Mediterranean outlier addendum (Stage 5)
    nw_ps = read_tsv("addendum_nw885_partition_summary.tsv")
    nw_lin = read_tsv("addendum_nw885_lineages_rare.tsv")
    nw_top = read_tsv("addendum_nw885_top_and_blind_controls.tsv")
    nw_aud = read_tsv("addendum_nw885_hmm_raw_and_diploid_audit.tsv")
    out_sum = read_tsv("addendum_outliers10_summary.tsv")
    out_aud = read_tsv("addendum_outliers10_hmm_raw_audit.tsv")
    s5_prov = {r["key"]: r["value"] for r in read_tsv("addendum_nw_outliers_provenance.tsv")}
    require(len(nw_ps) == 3, f"Expected 3 NW/Nordic partitions, got {len(nw_ps)}")
    require(sum(int(r["n_targets_total"]) for r in nw_ps) == 885, "Expected 885 NW/Nordic targets")
    require(sum(int(r["n_nonjew_targets"]) for r in nw_ps) == 880, "Expected 880 non-Jewish NW/Nordic targets")
    require(all(r["close_ctrls_trig"] == "2/2" for r in nw_ps), "Stage 5 close controls failed")
    require(sum(int(r["nonjew_udg_triggers"]) for r in nw_ps) == 0, "Unexpected non-Jewish UDG trigger in Stage 5")
    require(sum(int(r["nonjew_dsminus_tv_triggers"]) for r in nw_ps) == 0, "Unexpected non-Jewish ds.minus trigger in Stage 5")
    require(sum(int(r["validated_nonjew_links"]) for r in nw_ps) == 0, "Unexpected validated non-Jewish link in Stage 5")
    blind_nor = [r for r in nw_top if r["target_id"] == "SB604.SG" and float(r["hmm_coinc_ge8_cm"]) >= 150.0]
    require(len(blind_nor) == 2, f"Expected blind recovery of SB604.SG against both Norwich roots, got {len(blind_nor)}")
    nonjew_aud = [r for r in nw_aud if r["is_blind_jewish"] == "0"]
    require(len(nonjew_aud) == 2 and all(r["verdict"] == "REJECTED_ARTIFACT" for r in nonjew_aud), f"Stage 5 non-Jewish HMM audit mismatch: {nonjew_aud}")
    require(len(nw_lin) == 47 and int(s5_prov["nw885_nonjew_exact_mt_matches"]) == 5, "Stage 5 lineage counts mismatch")
    out_targs = [r for r in out_sum if r["row_type"] == "OUTLIER_TARGET"]
    require(len(out_targs) == 10 and sum(int(r["triggers"]) for r in out_targs) == 0, "Stage 5 outlier summary mismatch")
    require(len(out_aud) == 2 and all(r["verdict"] == "REJECTED_ARTIFACT" for r in out_aud), "Stage 5 outlier raw audit mismatch")
    require(s5_prov["outliers10_pairs_scored"] == "300" and s5_prov["outliers10_close_ctrls_trig"] == "2/2", "Stage 5 provenance mismatch")

    # 7. Check prose epistemic restraint & public hygiene across docs and scripts
    for doc_name in ("DESIGN.md", "README.md"):
        txt = (HERE / doc_name).read_text(encoding="utf-8")
        hits = BANNED_OVERCLAIM_RE.findall(txt)
        require(not hits, f"Overclaiming term(s) found in {doc_name}: {hits}")
        for pm in PRIVATE_MARKERS:
            require(pm not in txt, f"Private marker {pm} found in {doc_name}")
    for py_path in sorted(HERE.glob("*.py")):
        if py_path.name == "verify.py":
            continue
        txt = py_path.read_text(encoding="utf-8")
        for pm in PRIVATE_MARKERS:
            require(pm not in txt, f"Private marker {pm} found in {py_path.name}")

    print(
        f"VERIFIED Study 16: 3,723 profiles, 18 partitions, {tot_scored:,}/{tot_possible:,} cross-panel pairs scored, "
        f"998 lineage matches (330 Tier-C), 6/6 Gate-1 checks, 392/412 regional controls, 18/18 close Jewish controls, "
        f"2/2 Stage-3 windows rejected; Stage-4 post-1000 CE Mediterranean addendum (31 targets, 930 pairs) and "
        f"Stage-5 NW/Nordic + outlier addendum (880 non-Jewish NW/Nordic + 5 blind Jewish controls + 10 outliers) "
        f"verified -> 0 validated external autosomal cross-panel links."
    )


if __name__ == "__main__":
    main()
