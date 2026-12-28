#!/usr/bin/env python3
"""Offline integrity and public-boundary verifier for pattern_atlas_v3_benchmark."""
from __future__ import annotations

import csv
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"

EXPECTED_FILES = {
    "inputs.tsv": 10,
    "polarity_gates.tsv": 3,
    "bench_v3_a0_pattern_census.tsv": 16,
    "bench_v3_a1_rarepair_separation.tsv": 48,
    "bench_v3_a2_localcombo_separation.tsv": 48,
    "bench_v3_b1_broad_recovery.tsv": 15,
    "bench_v3_b2_splithalf_power.tsv": 48,
    "bench_v3_b3_study11_attribution.tsv": 36,
    "bench_v3_c1_medieval_founder_recovery.tsv": 54,
    "bench_v3_c1_medieval_rarepair_hits.tsv": 8,
    "bench_v3_c2_afro_corridor.tsv": 60,
    "bench_v3_c3_cold_genomewide_rediscovery.tsv": 10,
}

FORBIDDEN_PATTERNS = [
    re.compile(r"/media/projectspace/dna-analysis"),
    re.compile(r"/home/kir/"),
    re.compile(r"\bchild_wgs\b"),
    re.compile(r"\bchild_arr\b"),
    re.compile(r"\bmom_arr\b"),
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    for req in ("DESIGN.md", "README.md", "run_v3_benchmark.py"):
        require((ROOT / req).is_file(), f"Missing {req}")

    # 1. Verify expected output tables and exact row counts
    for fname, expected_rows in EXPECTED_FILES.items():
        p = OUT / fname
        require(p.is_file(), f"Missing output {fname}")
        rows = read_tsv(p)
        require(len(rows) == expected_rows, f"{fname}: expected {expected_rows} rows, got {len(rows)}")

    # 2. Verify all 3 Module 0 gates passed (including bit-exact projections.zip parity)
    gates = {r["gate"]: r for r in read_tsv(OUT / "polarity_gates.tsv")}
    require(len(gates) == 3, f"Expected 3 gates, got {len(gates)}")
    for gname, g in gates.items():
        require(g["status"] == "PASS", f"Gate failed: {gname} ({g['observed']})")
    require("rp_mm=0/14283072" in gates["GateV3_0b_ProjectionsZip_Parity"]["observed"], "Unexpected parity count")

    # 3. Verify inputs.tsv digests & toolkit versions
    inputs = {r["name"]: r for r in read_tsv(OUT / "inputs.tsv")}
    require("atlas-catalog-v3/manifest.json" in inputs, "Missing atlas-catalog-v3 manifest pin")
    require(inputs["atlas-catalog-v3/manifest.json"]["sha256"].startswith("7cec8bea"), "Unexpected v3 manifest digest")
    require("merged_45panel_tarrega/merge_manifest.tsv" in inputs, "Missing bundle pin")
    tv = inputs["toolkit_versions"]["sha256"]
    require("0.2.0" in tv and "0.5.0" in tv and "0.9.0" in tv, "Unexpected toolkit versions")

    # 4. Cross-check headline summary counts across A1, A2, C1, C3
    a1 = read_tsv(OUT / "bench_v3_a1_rarepair_separation.tsv")
    s_gt_j = sum(1 for r in a1 if float(r["rp_single_rg_auc"]) > float(r["rp_joint_rg_auc"]))
    require(s_gt_j == 43, f"Expected RP_SingleRg > RP_JointRg on 43/48 evaluations, got {s_gt_j}")

    a2 = read_tsv(OUT / "bench_v3_a2_localcombo_separation.tsv")
    snp_gt_p = sum(1 for r in a2 if float(r["lc_snp_rg_auc"]) > float(r["lc_product_auc"]))
    add_gt_b = sum(1 for r in a2 if float(r["lc_additive_auc"]) > float(r["lc_binary_auc"]))
    require(snp_gt_p == 47, f"Expected LC_SingleSNP > LC_Product on 47/48 evaluations, got {snp_gt_p}")
    require(add_gt_b == 44, f"Expected LC_Additive > LC_Binary on 44/48 evaluations, got {add_gt_b}")

    c1 = read_tsv(OUT / "bench_v3_c1_medieval_founder_recovery.tsv")
    c1_comm_rs = [float(r["c1_med_recovery_auc"]) for r in c1 if r["model"] == "CommonTV_Plus_RPSingle"]
    require(abs(sum(c1_comm_rs) / len(c1_comm_rs) - 0.9328) < 0.001, "Unexpected C1 CommonTV+RPSingle mean AUC")

    c3 = {r["method"]: r for r in read_tsv(OUT / "bench_v3_c3_cold_genomewide_rediscovery.tsv")}
    require(c3["CommonTV_Plus_RareSingle_LLR"]["median_rank"] == "10.0", "Unexpected C3 median rank")
    require(c3["CommonTV_Plus_RareSingle_LLR"]["top10_recall"] == "6/12", "Unexpected C3 top-10 recall")

    # 5. Public-data boundary check across all tracked files
    for p in sorted(list(ROOT.glob("*.md")) + list(ROOT.glob("*.py")) + list(OUT.glob("*.tsv"))):
        if p.name == "verify.py":
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        for pat in FORBIDDEN_PATTERNS:
            require(pat.search(text) is None, f"Forbidden private pattern {pat.pattern!r} in {p.name}")

    print(f"PASS: verified {len(EXPECTED_FILES)} tables, 3/3 Module 0 gates (0/14,283,072 parity mismatches), headline counts, and public-data boundary.")


if __name__ == "__main__":
    main()
