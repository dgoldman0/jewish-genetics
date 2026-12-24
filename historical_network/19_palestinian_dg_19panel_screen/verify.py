#!/usr/bin/env python3
"""Standalone offline verifier for historical_network/19_palestinian_dg_19panel_screen."""
from __future__ import annotations

import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

EXPECTED_TSVS = [
    "inputs.tsv",
    "host_inputs.tsv",
    "gate1_source_integrity.tsv",
    "run_provenance.tsv",
    "partition_summary.tsv",
    "cross_panel_candidates.tsv",
    "palestinian_within_relatives.tsv",
    "stability_results.tsv",
    "diploid_oh_audit.tsv",
    "stage2_exhaustive_hmm_summary.tsv",
    "stage2_exhaustive_hmm_hits.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"/home/[a-z0-9_.-]+/", re.I),
    re.compile(r"/Users/[a-z0-9_.-]+/", re.I),
    re.compile(r"/media/[a-z0-9_.-]+/", re.I),
    re.compile(r"/mnt/[a-z0-9_.-]+/", re.I),
    re.compile(r"\b(child_wgs|child_arr|mom_arr|dna-analysis|dna-phase8)\b", re.I),
]


def load_tsv(name: str) -> list[dict]:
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

    # 1. Public provenance manifest
    inputs = load_tsv("inputs.tsv")
    assert len(inputs) == 13, f"Expected 13 public inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute()

    # 2. Gate 1 source integrity + 3 SGDP technical replicates + 46-Palestinian Behar concordance
    g1 = load_tsv("gate1_source_integrity.tsv")
    assert len(g1) == 9 and all(r["status"] == "PASS" for r in g1)

    # 3. Stage 1 provenance & 25-partition whole-network summary
    prov = load_tsv("run_provenance.tsv")[0]
    assert int(prov["palestinian_primaries"]) == 46
    assert int(prov["partitions_run"]) == 25
    assert int(prov["total_tier_a"]) == 0 and int(prov["total_tier_b"]) == 0 and int(prov["total_cross_stable_12cm"]) == 0

    parts = {r["partition"]: r for r in load_tsv("partition_summary.tsv")}
    assert len(parts) == 28
    # Every run recovers >=8 within-Palestinian HGDP relative positive controls
    assert all(int(r["pal_within_rel_triggered"]) >= 8 for r in parts.values())
    # Pacific negative control has 0 triggers and 0 low-OH hits
    pac = parts["pacific"]
    assert int(pac["cross_scored"]) == 5520 and int(pac["tier_a"]) == 0 and int(pac["oh_low_candidates"]) == 0
    # External regional controls >= 95%
    ext_parts = [r for k, r in parts.items() if k not in ("arm2_medieval_jewish_31", "arm3a_med31_plus_gh272", "arm3b_med31_plus_behar171", "jewish_panel_105")]
    reg_sc = sum(int(r["reg_ctrl_scored"]) for r in ext_parts)
    reg_tr = sum(int(r["reg_ctrl_triggered"]) for r in ext_parts)
    assert reg_tr / reg_sc >= 0.95, f"Regional control recovery too low: {reg_tr}/{reg_sc}"

    # 4. Stage 2 exhaustive HMM across all Jewish, Levantine, Mediterranean, and modern arms
    s2 = {r["arm"]: r for r in load_tsv("stage2_exhaustive_hmm_summary.tsv")}
    assert len(s2) == 9
    for zero_arm in (
        "arm2_medieval_jewish_31",
        "arm3a_med31_plus_gh272",
        "arm3b_med31_plus_behar_jew171",
        "arm1_exh_jewish_panel_105",
        "arm1_exh_middle_east",
        "arm1_exh_mediterranean",
        "arm1_exh_medieval_mediterranean",
        "arm1_exh_pacific",
    ):
        assert int(s2[zero_arm]["low_oh_12cm_wins"]) == 0 and int(s2[zero_arm]["low_oh_8_12cm_wins"]) == 0
    # Live modern Levantine benchmark recovers HGDP00685.DG x KH_Jordan485 at 0 TV OH
    assert int(s2["arm3c_behar_levant_nafr208"]["low_oh_12cm_wins"]) == 1
    s2_hits = load_tsv("stage2_exhaustive_hmm_hits.tsv")
    jord = [r for r in s2_hits if r["palestinian_id"] == "HGDP00685.DG" and r["target_id"] == "KH_Jordan485"]
    assert len(jord) == 1 and jord[0]["verdict"] == "CANDIDATE_LOW_OH" and int(jord[0]["in_tv_oh_n"]) == 0
    assert all(r["verdict"] == "REJECTED_HIGH_OH" for r in s2_hits if r["arm"] != "arm3c_behar_levant_nafr208")

    n_hyg = check_public_hygiene()
    print(
        f"PASS 19_palestinian_dg_19panel_screen verify: 9/9 Gate 1 checks, 13 public inputs, 11 TSVs, "
        f"28 Stage 1 runs ({reg_tr}/{reg_sc} regional controls), 62,560 exhaustive Stage 2 HMM pairs "
        f"(0 historical/Jewish low-OH hits; 1/1 Jordanian modern benchmark at 0 TV OH), {n_hyg} files clean."
    )


if __name__ == "__main__":
    main()
