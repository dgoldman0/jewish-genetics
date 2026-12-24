#!/usr/bin/env python3
"""Offline verifier for Study 17 (SB604.SG formal validation and 19-panel cross-panel screen)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

FORBIDDEN_STRINGS = (
    "dna-analysis", "dna-phase8", "child_wgs", "child_arr", "mom_arr",
    "/home/kir/dna", "/media/projectspace/dna-analysis",
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFY FAILED: {msg}")


def read_tsv(path: Path) -> list[dict]:
    require(path.is_file(), f"Missing output file: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Manifest & inputs provenance checks
    manifest = read_tsv(OUT / "cohort_manifest.tsv")
    require(len(manifest) == 6089, f"Expected 6,089 manifest rows, got {len(manifest)}")
    roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    targets = [r for r in manifest if r["is_jewish_root"] == "0"]
    require(len(roots) == 31, f"Expected 31 medieval Jewish roots, got {len(roots)}")
    require("SB604.SG" in {r["genetic_id"] for r in roots}, "SB604.SG missing from roots")
    require(len(targets) == 6058, f"Expected 6,058 non-root targets, got {len(targets)}")
    parts = {r["partition"] for r in targets}
    require(len(parts) == 25, f"Expected 25 disjoint target partitions, got {len(parts)}")

    inputs = read_tsv(OUT / "inputs.tsv")
    require(len(inputs) >= 24, f"Expected >=24 provenance rows in inputs.tsv, got {len(inputs)}")
    for r in inputs:
        require(len(r["sha256"]) == 64, f"Malformed SHA-256 in inputs.tsv: {r}")

    # 2. Stage 1: SB604.SG YFull, reserved checks, panels, and 3-way diploid audit
    s1 = json.loads((OUT / "sb604_stage1_summary.json").read_text(encoding="utf-8"))
    require(s1["yfull_terminal"] == "J-ZS4306", f"Unexpected YFull terminal: {s1['yfull_terminal']}")
    require(s1["gate1_s14_reproduced_segments"] == 128, "Study 14 Gate 1 parity count mismatch")
    require(s1["admitted_main"] == 33 and s1["admitted_exp8_only"] == 16, f"Unexpected SB604 admissions: {s1}")
    require(s1["main_total_links"] == 197 and s1["exp8_total_links"] == 367, f"Unexpected panel link totals: {s1}")

    ypath = read_tsv(OUT / "sb604_yfull_path.tsv")
    tip_rows = [r for r in ypath if r["role"] == "path" and r["branch"] == "J-ZS4306"]
    require(len(tip_rows) == 1 and int(tip_rows[0]["n_der_snps"]) == 10 and int(tip_rows[0]["n_anc_snps"]) == 0, "J-ZS4306 tip mismatch")
    child_rows = [r for r in ypath if r["role"] == "child_of_tip"]
    require(len(child_rows) == 3 and all(int(r["n_der_snps"]) == 0 and int(r["n_anc_snps"]) >= 1 for r in child_rows), "J-ZS4306 child negative controls failed")

    val_sum = read_tsv(OUT / "sb604_validation_summary.tsv")
    c_ge12 = next(r for r in val_sum if r["source_calls"] == "clean2m" and r["regime"] == "ge12")
    c_8_12 = next(r for r in val_sum if r["source_calls"] == "clean2m" and r["regime"] == "8_to_12")
    require(int(c_ge12["pass_both_hard0"]) == 33 and int(c_8_12["pass_both_clean_strict"]) == 16, "Validation summary mismatch")

    added = read_tsv(OUT / "sb604_added_segments.tsv")
    require(len(added) == 49, f"Expected 49 admitted SB604 segments, got {len(added)}")

    tri = read_tsv(OUT / "sb604_3way_diploid_loci.tsv")
    require(len(tri) == 26, f"Expected 26 3-way diploid checks, got {len(tri)}")
    chr14_tri = [r for r in tri if r["chrom"] == "14" and r["tier"] == "main_12cm"]
    require(len(chr14_tri) == 3 and all(int(r["c3_tv"]) == 0 and float(r["llr_1v2_bridge"]) > 500.0 for r in chr14_tri), "chr14 3-site diploid cluster check failed")

    # Verify candidate JSONL panels parse cleanly
    for fn, exp_links in (("jewish_norwich3_main_12cm.jsonl", 197), ("jewish_norwich3_exploratory_8cm.jsonl", 367)):
        recs = [json.loads(l) for l in (OUT / fn).read_text(encoding="utf-8").splitlines() if l.strip()]
        n_lk = sum(1 for r in recs if r["kind"] == "link")
        n_rt = sum(1 for r in recs if r["kind"] == "person" and r.get("root"))
        require(n_lk == exp_links and n_rt == 31, f"Panel {fn}: links={n_lk} (exp {exp_links}), roots={n_rt}")

    # 3. Stage 2: 19-panel lineage projection
    lin_inv = read_tsv(OUT / "stage2_root_lineage_inventory.tsv")
    require(len(lin_inv) == 31, f"Expected 31 roots in lineage inventory, got {len(lin_inv)}")
    lin_matches = read_tsv(OUT / "stage2_cross_panel_lineage_matches.tsv")
    require(len(lin_matches) == 1646, f"Expected 1,646 cross-panel lineage rows, got {len(lin_matches)}")
    tier_c = read_tsv(OUT / "stage2_tier_c_priority_pairs.tsv")
    require(len(tier_c) == 508, f"Expected 508 unique Tier-C pairs, got {len(tier_c)}")

    sb_r1549 = [r for r in lin_matches if r["root_id"] == "SB604.SG" and r["target_id"] == "R1549.SG" and r["system"] == "Y"]
    sb_i22254 = [r for r in lin_matches if r["root_id"] == "SB604.SG" and r["target_id"] == "I22254.AG" and r["system"] == "Y"]
    require(len(sb_r1549) == 1 and sb_r1549[0]["shared_node"] == "J-ZS4336" and int(sb_r1549[0]["shared_nonroot_carriers"]) == 1, "SB604 x R1549.SG J-ZS4336 match missing")
    require(len(sb_i22254) == 1 and sb_i22254[0]["shared_node"] == "J-Y15152" and int(sb_i22254[0]["shared_nonroot_carriers"]) == 1, "SB604 x I22254.AG J-Y15152 match missing")

    # 4. Stage 3: 25-partition AK screen & diploid OH audit
    g1 = read_tsv(OUT / "stage3_gate1_source_integrity.tsv")
    require(len(g1) == 6 and all(r["passed"] == "1" for r in g1), f"Stage 3 Gate 1 failed: {g1}")

    prov = read_tsv(OUT / "stage3_run_provenance.tsv")
    require(len(prov) == 1, "Expected 1 provenance row")
    pr = prov[0]
    require(int(pr["roots"]) == 31 and int(pr["partitions_run"]) == 25, f"Unexpected roots/partitions: {pr}")
    require(int(pr["total_cross_possible"]) == 187798 and int(pr["total_cross_scored"]) == 187443, f"Unexpected pair counts: {pr}")
    require(int(pr["total_tier_a"]) == 0 and int(pr["total_tier_b"]) == 0 and int(pr["total_tier_btv"]) == 1, f"Unexpected tier counts: {pr}")
    require(int(pr["total_cross_stable_12cm"]) == 0 and int(pr["total_cross_joint_12cm"]) == 0, f"Unexpected cross stable/joint: {pr}")
    require(int(pr["total_diploid_oh_audited"]) == 17 and int(pr["total_diploid_low_oh_candidates"]) == 0, f"Unexpected diploid OH totals: {pr}")

    part_sum = read_tsv(OUT / "stage3_partition_summary.tsv")
    require(len(part_sum) == 25, f"Expected 25 partition rows, got {len(part_sum)}")
    pac = next(r for r in part_sum if r["partition"] == "pacific")
    require(int(pac["tier_a_triggers"]) == 0 and int(pac["cross_hmm_coinc_12cm"]) == 0, "Pacific negative control failed")

    oh = read_tsv(OUT / "stage3_diploid_oh_audit.tsv")
    require(len(oh) == 17 and all(r["verdict"] == "REJECTED_HIGH_OH" for r in oh), "Diploid OH audit mismatch")

    # 5. Strict public-data hygiene across all committed text and script files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.name == "verify.py" or p.suffix not in (".md", ".tsv", ".json", ".jsonl", ".py"):
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for bad in FORBIDDEN_STRINGS:
            require(bad not in txt, f"Forbidden private string {bad!r} found in {p.relative_to(HERE)}")

    print(
        f"Study 17 verify PASSED: SB604.SG (J-ZS4306*, +33 main / +16 exp8 links, chr14 4-person 3-site single-copy) "
        f"+ 19-panel lineage projection (1,646 rows, 508 Tier-C, R1549.SG J-ZS4336 & I22254.AG J-Y15152) "
        f"+ 25-partition AK screen (187,443 scored pairs, 0 validated autosomal links, 17/17 diploid OH rejections)."
    )


if __name__ == "__main__":
    main()
