#!/usr/bin/env python3
"""Standalone offline verification suite for Study 23 (23_sidon_and_levant_trios)."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"

REQUIRED_FILES = [
    "DESIGN.md",
    "README.md",
    "verify.py",
    "fetch_si45_lane1.py",
    "stage1a_trios_and_sidon_2m.py",
    "stage1b_offpanel_read_checks.py",
    "stage3_si45_pilot.py",
    "stage3_si45_align_and_impute.py",
    "stage3b_si45_ancibd_and_roh.py",
    "stage3c_si45_haproh.py",
    "stage3d_si45_highcov_and_trios.py",
]

REQUIRED_OUTPUTS = [
    "inputs.tsv",
    "stage1a_trio_samecopy_summary.tsv",
    "stage1a_trio_phase_review.tsv",
    "stage1a_sidon9_gw_summary.tsv",
    "stage1a_sidon9_raw2m_windows.tsv",
    "stage1a_sidon9_s22_hub_matches.tsv",
    "stage1b_bam_qc.tsv",
    "stage1b_offpanel_pair_tests.tsv",
    "stage1b_offpanel_ctrl_windows.tsv",
    "stage1b_offpanel_3way_compat.tsv",
    "stage3_si45_qc.json",
    "stage3b_positive_controls.tsv",
    "stage3b_si45_mj35_segments.tsv",
    "stage3b_si45_s52_segments.tsv",
    "stage3b_si45_stratum_rates.tsv",
    "stage3b_si45_s22_hub8_audit.tsv",
    "stage3b_si45_cross_site_overlaps.tsv",
    "stage3b_si45_roh.tsv",
    "stage3c_si45_haproh.tsv",
    "stage3d_si45_highcov_rates.tsv",
    "stage3d_si45_chr9_phase_review.tsv",
]

FORBIDDEN_PATTERNS = [
    "dna-analysis",
    "child_wgs",
    "child_arr",
    "mom_arr",
    "/media/projectspace/dna-analysis",
]


def read_tsv(name: str) -> list[dict[str, str]]:
    p = OUT / name
    assert p.exists(), f"Missing output: {p}"
    with p.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) > 0, f"Empty TSV: {p}"
    return rows


def main() -> None:
    # 1. File presence & strict public-data boundary check
    for fn in REQUIRED_FILES:
        p = STUDY / fn
        assert p.exists(), f"Missing study file: {p}"
    for fn in REQUIRED_OUTPUTS:
        p = OUT / fn
        assert p.exists(), f"Missing output file: {p}"

    for p in list(STUDY.glob("*.py")) + list(STUDY.glob("*.md")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.json")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in FORBIDDEN_PATTERNS:
            assert pat not in txt, f"Forbidden private reference {pat!r} in {p}"

    # 2. Provenance manifest SHA-256 check
    inp = read_tsv("inputs.tsv")
    assert len(inp) >= 20, f"Expected >=20 provenance rows, got {len(inp)}"
    hex64 = re.compile(r"^[0-9a-f]{64}$")
    for r in inp:
        assert int(r["size_bytes"]) > 0, f"Bad size in inputs.tsv: {r}"
        assert hex64.match(r["sha256"]), f"Bad sha256 in inputs.tsv: {r}"

    # 3. Track 1A trio controls & I14741 candidates
    s1a = {r["trio_id"]: r for r in read_tsv("stage1a_trio_samecopy_summary.tsv")}
    assert len(s1a) == 9, f"Expected 6 targets + 3 controls, got {len(s1a)}"
    assert int(s1a["C_neg_chr4"]["bridge_hetA"]) >= 100 and s1a["C_neg_chr4"]["same_strand_full"] == "0"
    assert int(s1a["C_neg_chr10"]["bridge_hetA"]) >= 200 and s1a["C_neg_chr10"]["same_strand_full"] == "0"
    assert s1a["T1_chr10_R3361"]["pass_s52_220"] == "0" and s1a["T1_chr10_R3361"]["same_strand_full"] == "0"
    assert int(s1a["T1_chr10_R3361"]["s22_overlap_pairs"]) >= 40
    assert s1a["T2_chr1_I11095"]["pass_s52_220"] == "0" and int(s1a["T2_chr1_I11095"]["kg_eur503_le1oh"]) >= 70

    pr1a = read_tsv("stage1a_trio_phase_review.tsv")
    t1_fl = [r for r in pr1a if r["trio_id"] == "T1_chr10_R3361" and r["win_tag"] == "flanked"]
    t2_fl = [r for r in pr1a if r["trio_id"] == "T2_chr1_I11095" and r["win_tag"] == "flanked"]
    assert len(t1_fl) == 6 and all(r["event_label"] == "background_subgroup" for r in t1_fl)
    assert len(t2_fl) == 6 and sum(r["event_label"] == "background_subgroup" for r in t2_fl) == 5
    cpos = [r for r in pr1a if r["trio_id"] == "C_pos_chr4"]
    assert max(float(r["fh_max_common"]) for r in cpos) >= 0.95

    # 4. Track 1B BAM identity & off-panel read checks
    qc1b = read_tsv("stage1b_bam_qc.tsv")
    assert len(qc1b) == 6
    for r in qc1b:
        assert float(r["id_check_pure_dp3_conc"]) >= 0.99, f"Low pure_dp3 conc: {r}"
    p1b = read_tsv("stage1b_offpanel_pair_tests.tsv")
    t1_leg = [r for r in p1b if r["trio_id"] == "T1_chr10_R3361" and r["pair"] == "R3361.SGxI14741.AG.TW"
              and r["trim_mode"] == "std_trim" and r["subset"] == "off_panel_all" and r["af_panel"] == "EUR"][0]
    assert float(t1_leg["llr"]) < 0.0 and float(t1_leg["mc_sens_95"]) >= 0.95
    t2_leg = [r for r in p1b if r["trio_id"] == "T2_chr1_I11095" and r["pair"] == "I11095.AGxSB605.SG"
              and r["trim_mode"] == "std_trim" and r["subset"] == "off_panel_all" and r["af_panel"] == "EUR"][0]
    assert float(t2_leg["llr"]) < 0.0 and float(t2_leg["mc_sens_95"]) >= 0.99

    # 5. Stage 3 SI-45.SG QC, positive controls, high-cov rates, and ROH
    qc3 = json.loads((OUT / "stage3_si45_qc.json").read_text())
    assert qc3["sample_id"] == "SI-45.SG" and qc3["passes_gp99_70pct"] is True
    assert qc3["aut_gp99_frac"] >= 0.85
    assert qc3["aadr_gp99_hom_tv_conc"] >= 0.999
    assert qc3["raw_sidon9_identity_rank"][0]["comparator_id"] == "SI-45.SG"

    ctrls = {r["pair"]: r for r in read_tsv("stage3b_positive_controls.tsv")}
    assert abs(float(ctrls["I14852.AG.TWxROQ7"]["total_cm"]) - 1149.53) < 0.1
    assert abs(float(ctrls["I11095.AGxI11094.AG"]["total_cm"]) - 2347.26) < 0.1

    hr = {(r["stratum"], r["cov_tier"]): r for r in read_tsv("stage3d_si45_highcov_rates.tsv")}
    assert int(hr[("All_MJ_34", "high_cov_ge70")]["n_inds"]) == 27
    assert int(hr[("All_MJ_34", "high_cov_ge70")]["segs_ge6cm_220"]) == 0
    assert int(hr[("Tarrega_1348", "high_cov_ge70")]["segs_ge220"]) == 0
    assert int(hr[("Norwich_1190", "high_cov_ge70")]["segs_ge220"]) == 0

    gproh = read_tsv("stage3b_si45_roh.tsv")[0]
    haproh = read_tsv("stage3c_si45_haproh.tsv")[0]
    assert 0.0 <= float(gproh["sum_ge4_cm"]) <= 20.0
    assert 0.0 <= float(haproh["sum_ge4_cm"]) <= 20.0

    print("verify.py PASS: all Study 23 outputs, controls, QC gates, and SHA-256 provenance verified.")


if __name__ == "__main__":
    main()
