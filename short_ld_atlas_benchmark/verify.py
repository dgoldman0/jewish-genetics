#!/usr/bin/env python3
"""Offline integrity and public-boundary verifier for short_ld_atlas_benchmark."""
from __future__ import annotations

import csv
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"

EXPECTED_FILES = {
    "inputs.tsv": 10,
    "polarity_gates.tsv": 6,
    "bench_a_template_census.tsv": 8,
    "bench_a_ancient_separation.tsv": 24,
    "bench_a_per_locus.tsv": 384,
    "bench_b1_broad_recovery.tsv": 11,
    "bench_b2_splithalf_power.tsv": 72,
    "bench_b3_study11_attribution.tsv": 248,
    "bench_c1_medieval_afro_recovery.tsv": 24,
    "bench_c2_afro_regional_origins.tsv": 48,
    "bench_c3_catalog_v3_jewish_cores.tsv": 20,
    "v2_vs_v3_replay_delta.tsv": 137,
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
    require((ROOT / "DESIGN.md").is_file(), "Missing DESIGN.md")
    require((ROOT / "README.md").is_file(), "Missing README.md")
    require((ROOT / "run_benchmark.py").is_file(), "Missing run_benchmark.py")

    # 1. Verify expected output tables and exact row counts
    for fname, min_rows in EXPECTED_FILES.items():
        p = OUT / fname
        require(p.is_file(), f"Missing output {fname}")
        rows = read_tsv(p)
        require(len(rows) == min_rows, f"{fname}: expected {min_rows} rows, got {len(rows)}")

    # 2. Verify all Module 0 polarity and alignment gates passed
    gates = read_tsv(OUT / "polarity_gates.tsv")
    require(len(gates) == 6, f"Expected 6 gates, got {len(gates)}")
    for g in gates:
        require(g["status"] == "PASS", f"Gate failed: {g['gate']} ({g['observed']})")

    # 3. Verify inputs.tsv digests & toolkit version pins
    inputs = {r["name"]: r for r in read_tsv(OUT / "inputs.tsv")}
    require("atlas-catalog-v3/manifest.json" in inputs, "Missing atlas-catalog-v3 manifest pin")
    require(inputs["atlas-catalog-v3/manifest.json"]["sha256"].startswith("7cec8bea"), "Unexpected atlas-catalog-v3 manifest digest")
    require("merged_45panel_tarrega/merge_manifest.tsv" in inputs, "Missing bundle pin")
    require("toolkit_versions" in inputs and "0.5.0" in inputs["toolkit_versions"]["sha256"] and "0.2.0" in inputs["toolkit_versions"]["sha256"], "Missing toolkit version pin")

    # 4. Cross-check headline summary counts
    ba = read_tsv(OUT / "bench_a_ancient_separation.tsv")
    m1_beats_m2 = sum(1 for r in ba if float(r["m1_nb_auc"]) > float(r["m2_auc"]))
    require(m1_beats_m2 == 24, f"Expected M1_NB > M2 on 24/24 Benchmark A evaluations, got {m1_beats_m2}")

    bc3 = read_tsv(OUT / "bench_c3_catalog_v3_jewish_cores.tsv")
    require(sum(int(r["includes_verified_med_afr_carrier"]) for r in bc3) == 0, "Unexpected C3 carrier count")

    # 5. Public-data boundary check across all tracked text files
    for p in sorted(list(ROOT.glob("*.md")) + list(ROOT.glob("*.py")) + list(OUT.glob("*.tsv"))):
        if p.name == "verify.py":
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        for pat in FORBIDDEN_PATTERNS:
            require(pat.search(text) is None, f"Forbidden private pattern {pat.pattern!r} found in {p.name}")

    print(f"PASS: verified {len(EXPECTED_FILES)} tables, 6/6 Module 0 gates, headline counts, and public-data boundary.")


if __name__ == "__main__":
    main()
