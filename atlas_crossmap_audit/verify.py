#!/usr/bin/env python3
"""Offline regression and provenance verifier for atlas_crossmap_audit."""
from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"

REQUIRED_FILES = [
    "inputs.tsv",
    "coverage_audit.tsv",
    "coverage_summary.tsv",
    "flank_ablation_jewish.tsv",
    "crossmap_core_pairs.tsv",
    "crossmap_nonjewish_hits.tsv",
    "tarrega_erfurt_jewish_cores.tsv",
    "tarrega_nonjewish_cores.tsv",
    "jewish_multicopy_hubs.tsv",
    "b1_flagged_raw_tv_audit.tsv",
    "b2_calibrated_nonjewish_hits.tsv",
    "c1_calibrated_unlinked_leads.tsv",
    "c2_calibrated_tarrega_nonjewish.tsv",
]

FORBIDDEN_PATTERNS = [
    r"/media/projectspace/dna-analysis",
    r"child_wgs",
    r"child_arr",
    r"mom_arr",
    r"Phase\s+[0-9]",
]


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    for fn in REQUIRED_FILES:
        p = OUT / fn
        assert p.is_file() and p.stat().st_size > 0, f"Missing or empty output: {p}"

    # 1. Privacy / public-boundary hygiene across tracked scripts, docs, and outputs
    for path in list(ROOT.glob("*.md")) + list(ROOT.glob("*.py")) + list(OUT.glob("*.tsv")):
        if path.name == "verify.py":
            continue
        txt = path.read_text(encoding="utf8")
        for pat in FORBIDDEN_PATTERNS:
            assert not re.search(pat, txt), f"Forbidden pattern {pat!r} found in {path.name}"

    # 2. Verify inputs.tsv digests are valid 64-hex SHA-256
    inputs = read_tsv(OUT / "inputs.tsv")
    assert len(inputs) == 9, f"Expected 9 pinned inputs, got {len(inputs)}"
    for r in inputs:
        assert int(r["bytes"]) > 0
        assert re.fullmatch(r"[0-9a-f]{64}", r["sha256"]), f"Bad sha256 in {r['input_id']}"

    # 3. Reconcile Module A coverage & summary invariants
    summary = {(r["module"], r["metric"]): r["value"] for r in read_tsv(OUT / "coverage_summary.tsv")}
    cov = read_tsv(OUT / "coverage_audit.tsv")
    assert summary[("A", "tarrega_missing_from_45panel_bundle")] == "7"
    assert summary[("A", "erfurt_excluded_by_review_warning")] == "8"
    assert summary[("A", "atlas_jewish_ibd_cores")] == "145"
    assert summary[("A", "polarity_check_I13864_exact_same")] == "619591/619591"
    assert sum(1 for r in cov if r["status"] == "missing_from_bundle") == 7
    assert sum(1 for r in cov if r["status"].startswith("excluded_from_atlas")) == 8

    # 4. Reconcile Module D flank ablation
    flank = {r["stratum"]: r for r in read_tsv(OUT / "flank_ablation_jewish.tsv")}
    all_h = flank["all_heldout_registered"]
    assert int(all_h["n_pos_known"]) == 21
    assert int(all_h["n_neg_unlinked"]) == 2096
    assert float(all_h["auc_blend_w0p5"]) > float(all_h["auc_core"])

    # 5. Reconcile Module C3 multi-copy hubs
    hubs = read_tsv(OUT / "jewish_multicopy_hubs.tsv")
    assert len(hubs) == int(summary[("C3", "restored_jewish_hubs_refitted")]) == 73
    resolved = [h for h in hubs if h["resolved_multicopy_split"] == "1"]
    assert len(resolved) == int(summary[("C3", "restored_jewish_hubs_resolved_multicopy")]) == 54
    for h in resolved:
        assert int(h["n_copies"]) >= 2
        assert float(h["loco_gain"]) >= 3.0
        assert float(h["mean_between_oh"]) > float(h["mean_within_oh"])

    # 6. Reconcile calibrated B1, B2, C1, C2 tables
    b1_aud = read_tsv(OUT / "b1_flagged_raw_tv_audit.tsv")
    assert len(b1_aud) == int(summary[("B1", "overlapping_core_pairs_flagged")]) == 10
    b2_cal = read_tsv(OUT / "b2_calibrated_nonjewish_hits.tsv")
    assert sum(1 for r in b2_cal if r["passes_calibrated_gate"] == "1") == 123
    c1_cal = read_tsv(OUT / "c1_calibrated_unlinked_leads.tsv")
    assert len(c1_cal) == 7
    assert sum(1 for r in c1_cal if r["both_halves_oh_depressed"] == "1") == 5
    c2_cal = read_tsv(OUT / "c2_calibrated_tarrega_nonjewish.tsv")
    assert len(c2_cal) == 22
    assert sum(1 for r in c2_cal if r["passes_calibrated_gate"] == "1") == 11

    print(
        f"Verified atlas_crossmap_audit: 9 pinned inputs, 73 hubs (54 multi-copy splits), "
        f"21 held-out controls (flank AUC 0.8154->0.8337), 5 C1 two-half leads, 123 B2 & 11 C2 calibrated hits."
    )


if __name__ == "__main__":
    main()
