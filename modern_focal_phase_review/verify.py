#!/usr/bin/env python3
"""Offline verifier for modern_focal_phase_review (Track 1)."""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

REQUIRED_FILES = [
    HERE / "DESIGN.md",
    HERE / "README.md",
    HERE / "run_phase_review.py",
    HERE / "verify.py",
    OUT / "inputs.tsv",
    OUT / "polarity_audits.tsv",
    OUT / "phase_review_results.tsv",
    OUT / "phase_review_summary.tsv",
    OUT / "f3_raw_diagnostics.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"dna-analysis", re.IGNORECASE),
    re.compile(r"child_wgs", re.IGNORECASE),
    re.compile(r"child_arr", re.IGNORECASE),
    re.compile(r"mom_arr", re.IGNORECASE),
    re.compile(r"(?<!1000 Genomes )(?<!1000G )\bPhase\s+\d+\b"),
]


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    errors: list[str] = []

    for fp in REQUIRED_FILES:
        if not fp.exists() or fp.stat().st_size == 0:
            errors.append(f"Missing or empty required file: {fp}")

    if errors:
        for e in errors:
            print(f"[FAIL] {e}", file=sys.stderr)
        return 1

    # 1. Privacy / naming hygiene across tracked text files
    for fp in [HERE / "DESIGN.md", HERE / "README.md", HERE / "run_phase_review.py"] + sorted(OUT.glob("*.tsv")):
        text = fp.read_text(encoding="utf8")
        for pat in FORBIDDEN_PATTERNS:
            if pat.search(text):
                errors.append(f"Forbidden pattern {pat.pattern!r} matched in {fp.name}")

    # 2. inputs.tsv SHA-256 & byte-size check
    inputs = load_tsv(OUT / "inputs.tsv")
    if len(inputs) < 8:
        errors.append(f"Expected >= 8 input digests in inputs.tsv, got {len(inputs)}")
    hex64 = re.compile(r"^[0-9a-f]{64}$")
    for r in inputs:
        if not hex64.match(r["sha256"]):
            errors.append(f"Invalid SHA-256 in inputs.tsv for {r['input_id']}: {r['sha256']}")
        if int(r["bytes"]) <= 0:
            errors.append(f"Non-positive byte size in inputs.tsv for {r['input_id']}")

    # 3. polarity_audits.tsv check
    pol = load_tsv(OUT / "polarity_audits.tsv")
    if len(pol) != 5:
        errors.append(f"Expected 5 polarity audits, got {len(pol)}")

    # 4. Exact row counts & posterior key completeness
    res = load_tsv(OUT / "phase_review_results.tsv")
    summ = load_tsv(OUT / "phase_review_summary.tsv")
    diag = load_tsv(OUT / "f3_raw_diagnostics.tsv")
    if len(res) != 658:
        errors.append(f"Expected 658 phase_review_results rows, got {len(res)}")
    if len(summ) != 322:
        errors.append(f"Expected 322 phase_review_summary rows, got {len(summ)}")
    if len(diag) != 14:
        errors.append(f"Expected 14 f3_raw_diagnostics rows, got {len(diag)}")

    required_cols = {"sp_p_pe", "sp_p_bnd", "sp_tv_p_shared", "fh_tv_p_shared", "sw_ci_cm"}
    missing_cols = required_cols - set(res[0].keys())
    if missing_cols:
        errors.append(f"Missing expected columns in phase_review_results.tsv: {sorted(missing_cols)}")

    # 5. Control invariants: zero false positive continuous/phase_error event calls on negative controls
    neg_roles = {"neg_control", "neg_mod_control", "neg_opp_control"}
    neg_fp = [
        r for r in res
        if r["case_role"] in neg_roles and r["event_label"] in ("continuous", "phase_error")
    ]
    if neg_fp:
        errors.append(f"Unexpected false positive on {len(neg_fp)} negative control rows: {[r['case_id'] for r in neg_fp[:5]]}")

    # 6. Key reproducible target invariants
    by_id_cfg = {(r["family"], r["case_id"], r["window_label"], r["config"]): r for r in summ}
    for key, expect_ev in [
        (("F3_tarrega_1000g", "L2a_chr1_HG01174_ROQ2_ROQ13_PSS", "chr1_187.75_194.22Mb_1240k", "default_uncal"), "continuous"),
        (("F3_tarrega_1000g", "L2a_chr1_HG01174_ROQ2_ROQ13_PSS", "chr1_187.75_194.22Mb_1240k", "study40_replay"), "continuous"),
        (("F3_tarrega_1000g", "L2b_chr1_HG01070_ROQ2_ROQ13_PSS", "chr1_192.52_198.75Mb_1240k", "default_uncal"), "phase_error"),
        (("F3_tarrega_1000g", "L2b_chr1_HG01070_ROQ2_ROQ13_PSS", "chr1_192.52_198.75Mb_1240k", "study40_replay"), "phase_error"),
        (("F3_tarrega_1000g", "L3_chr3_HG01979_ROQ2_I13870_PSS", "chr3_93.97_103.84Mb_1240k", "default_uncal"), "continuous"),
        (("F3_tarrega_1000g", "L3_chr3_HG01979_ROQ2_I13870_PSS", "chr3_93.97_103.84Mb_1240k", "study40_replay"), "continuous"),
        (("F3_tarrega_1000g", "L1_chr2_HG01191_ItalyJew7_MoroccoJew14_ROQ2_PDDS", "chr2_237.58_240.22Mb_behar", "study40_replay"), "continuous"),
    ]:
        row = by_id_cfg.get(key)
        if row is None or row["event_labels"] != expect_ev:
            errors.append(f"Invariant mismatch for {key}: got {row['event_labels'] if row else None}, expected {expect_ev}")

    # Verify chr15 core fh_map uninterrupted across all 18 runs
    chr15_core = [
        r for r in res
        if r["family"] == "F2_chr15" and r["case_role"] == "target" and "_core_" in r["window_label"]
    ]
    if len(chr15_core) != 18 or any(r["fh_map"] not in ("continuous", "phase_error") for r in chr15_core):
        errors.append("chr15_core fh_map invariant failed (expected 18/18 continuous or phase_error)")

    # Verify chr15 positive control fh recovery >= 14/15 in both configs
    for cfg in ("default_uncal", "study40_replay"):
        c15_pos = [
            r for r in res
            if r["family"] == "F2_chr15" and r["case_role"] == "pos_control" and r["config"] == cfg
        ]
        rec = sum(1 for r in c15_pos if r["fh_map"] in ("continuous", "phase_error"))
        if len(c15_pos) != 15 or rec < 14:
            errors.append(f"chr15 pos_control fh recovery too low for {cfg}: {rec}/{len(c15_pos)}")

    if errors:
        for e in errors:
            print(f"[FAIL] {e}", file=sys.stderr)
        return 1

    print(
        f"[PASS] modern_focal_phase_review verified: {len(res)} result rows, "
        f"{len(summ)} grouped cases, {len(diag)} F3 diagnostics, {len(inputs)} input digests, "
        "0 negative-control false positives."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
