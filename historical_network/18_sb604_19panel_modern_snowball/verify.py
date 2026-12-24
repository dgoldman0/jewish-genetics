#!/usr/bin/env python3
"""Offline verifier for Study 18 (SB604.SG 3-Norwich placement, 19-panel modern screen, and Stage 3 snowballing)."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
OUT = HERE / "outputs"

FORBIDDEN_SUBSTRINGS = (
    "dna-analysis",
    "dna-phase8",
    "child_wgs",
    "child_arr",
    "mom_arr",
    "/home/kir/dna",
)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFY FAILED: {msg}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    require(path.is_file(), f"Missing output file: {path}")
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Provenance manifest (inputs.tsv) SHA-256 verification for all repo-local inputs
    inp = read_tsv(OUT / "inputs.tsv")
    require(len(inp) == 18, f"Expected 18 provenance rows in inputs.tsv, got {len(inp)}")
    for r in inp:
        require(len(r["sha256"]) == 64, f"Bad SHA-256 in inputs.tsv: {r}")
        if r["location"] == "repo":
            p = REPO_ROOT / r["source"]
            require(p.is_file(), f"Missing repo input: {p}")
            require(p.stat().st_size == int(r["bytes"]), f"Size drift on {r['source']}")
            require(sha256_file(p) == r["sha256"], f"SHA-256 drift on {r['source']}")

    # 2. Gate 1 & Diploid Polarity QC
    g1 = read_tsv(OUT / "gate1_parity.tsv")
    require(len(g1) >= 13 and all(r["status"] == "PASS" for r in g1), "Gate 1 parity failures")
    ctrl_names = {r["check"] for r in g1}
    for exp_c in (
        "control_entries:I13863.AG.TW",
        "control_entries:ROQ4",
        "control_entries:SB605.SG",
        "control_entries:SB676.SG",
    ):
        require(exp_c in ctrl_names, f"Missing Gate 1 control: {exp_c}")

    pol = read_tsv(OUT / "diploid_polarity_qc.tsv")
    require(len(pol) == 22, f"Expected 22 autosomes in diploid_polarity_qc.tsv, got {len(pol)}")
    for r in pol:
        for col in ("i14903_hom_agree", "sb604_clean_hom_agree", "sb605_clean_hom_agree", "sb676_clean_hom_agree"):
            require(float(r[col]) >= 0.99, f"Polarity failure chr{r['chrom']} {col}={r[col]}")
        require(float(r["af_corr"]) >= 0.85, f"AF corr failure chr{r['chrom']}={r['af_corr']}")

    # 3. Stage 1A: SB604.SG & 3-Norwich direct entries, 3-way and 4-way diploid audits
    s604_c = read_tsv(OUT / "sb604_direct_entries_clean.tsv")
    s604_a = read_tsv(OUT / "sb604_direct_entries_aadr.tsv")
    nor3_c = read_tsv(OUT / "norwich3_direct_entries_clean.tsv")
    require(len(s604_c) == 93 and len(s604_a) == 81 and len(nor3_c) == 352,
            f"Entry counts mismatch: s604_c={len(s604_c)}, s604_a={len(s604_a)}, nor3_c={len(nor3_c)}")

    d3 = read_tsv(OUT / "sb604_direct_diploid_3way.tsv")
    require(len(d3) == 93, f"Expected 93 3-way rows, got {len(d3)}")
    aa3 = [r for r in d3 if r["grid"] == "AA"]
    bb3 = [r for r in d3 if r["grid"] == "BB"]
    require(len(aa3) == 11 and all(r["strong_3way"] == "0" and float(r["llr_1vs"]) < 0 for r in aa3),
            "Unexpected AA 3-way diploid pass on SB604.SG")
    require(len(bb3) == 82 and sum(1 for r in bb3 if r["strong_3way"] == "1") == 24,
            "Unexpected BB 3-way strong count on SB604.SG")

    d4 = read_tsv(OUT / "norwich3_direct_diploid_4way.tsv")
    dc_u = {(r["tier"], r["link_ref"], r["seed"]): r for r in d4 if r["is_direct_dual_carrier"] == "1"}
    require(len(dc_u) == 55, f"Expected 55 unique Norwich DC quartets in 4-way table, got {len(dc_u)}")
    sb604_dc = [r for r in dc_u.values() if r["involves_sb604"] == "1"]
    require(len(sb604_dc) == 9 and sum(1 for r in sb604_dc if r["strong_4way"] == "1") == 7,
            f"Unexpected SB604 4-way DC summary: total={len(sb604_dc)}")

    # 4. Stage 1B: 19-panel summary & cross-panel DC
    p19 = read_tsv(OUT / "panel19_modern_summary_by_panel.tsv")
    require(sum(int(r["n_profiles"]) for r in p19) == 6089, "19-panel total profiles != 6089")
    tot_entries = sum(int(r["total_jew_entries"]) + int(r["nonjew_entries"]) for r in p19)
    require(tot_entries == 111290, f"19-panel total qualifying entries {tot_entries} != 111290")
    j_root = next(r for r in p19 if r["panel"] == "jewish_roots_31")
    require(int(j_root["bray_entries"]) == 1775 and float(j_root["bray_entries_per_profile"]) > 57.0,
            "jewish_roots_31 summary mismatch")

    cdc = read_tsv(OUT / "panel19_dual_carrier_cross_panel.tsv")
    nonpac_jew = [r for r in cdc if r["network"] != "pacific" and r["jew_class"] != "NonJewish_Control"]
    require(len(nonpac_jew) == 2, f"Expected 2 non-Pacific Jewish cross-panel DC hits, got {len(nonpac_jew)}")

    # 5. Stage 2: Gate 3 parity, candidate JSONL panels, placement & calibration
    g3 = read_tsv(OUT / "stage2_gate3_parity.tsv")
    require(len(g3) == 3 and all(r["status"] == "PASS" for r in g3), "Gate 3 parity failed")

    for fn, exp_links in (
        ("jewish_norwich3_main_12cm_direct.jsonl", 197),
        ("jewish_norwich3_exploratory_8cm_direct.jsonl", 367),
    ):
        recs = [json.loads(l) for l in (OUT / fn).read_text(encoding="utf8").splitlines() if l.strip()]
        lks = [r for r in recs if r["kind"] == "link"]
        ents = [r for r in recs if r["kind"] == "entry"]
        require(len(lks) == exp_links and len(ents) == 1918,
                f"Panel {fn}: links={len(lks)} (exp {exp_links}), entries={len(ents)} (exp 1918)")
        require(len({(e["seed"], e["origin"]) for e in ents}) == 1918, f"Duplicate entry in {fn}")

    pl = {r["panel"]: r for r in read_tsv(OUT / "stage2_placement_comparison.tsv")}
    require(int(pl["norwich3_main_12cm_direct"]["with_extension"]) == 190, "main_12cm_direct reach mismatch")
    require(int(pl["norwich3_exploratory_8cm_direct"]["with_extension"]) == 267, "exp8_direct reach mismatch")

    dc_cal = read_tsv(OUT / "stage2_dual_carrier_calibration.tsv")
    exp8_n11 = next(
        r for r in dc_cal
        if r["panel"] == "norwich3_exploratory_8cm_direct"
        and r["blocks"] == "blocks_11" and r["scope"] == "norwich_quartets" and r["metric"] == "quartets"
    )
    require(int(exp8_n11["observed"]) == 55 and float(exp8_n11["p_value"]) <= 0.0002,
            f"Unexpected exp8 Norwich DC cal: {exp8_n11}")

    reach = read_tsv(OUT / "stage2_norwich3_participant_reach.tsv")
    r_exp_all = next(r for r in reach if r["panel"] == "norwich3_exploratory_8cm" and r["target"] == "NORWICH_3_ALL")
    require(int(r_exp_all["direct_bray"]) == 305 and int(r_exp_all["union_bray"]) == 326,
            f"Unexpected 3-Norwich reach: {r_exp_all}")

    # 6. Stage 3A-3D snowballing & audit checks
    s3a_sum = read_tsv(OUT / "stage3a_backward_summary.tsv")
    all_3a = [r for r in s3a_sum if r["target_panel"] == "ALL_NONROOT_PANELS"]
    require(sum(int(r["tested"]) for r in all_3a) == 69916, "Stage 3A total tested != 69916")
    require(sum(int(r["paths"]) for r in all_3a) == 1230, "Stage 3A total paths != 1230")
    require(sum(int(r["oh_supported"]) for r in all_3a) == 0, "Stage 3A oh_supported != 0")

    s3b_l = read_tsv(OUT / "stage3b_consensus_loci.tsv")
    require(len(s3b_l) == 66 and all(r["template_ok"] == "1" for r in s3b_l), "Stage 3B loci != 66/66 ok")
    s3b_h = read_tsv(OUT / "stage3b_consensus_snowball_hits.tsv")
    rc_sup = sum(1 for r in s3b_h if r["hit_role"] == "jewish_root_ctrl" and r["oh_verdict"] == "SUPPORTED_LOW_OH")
    nr_sup = sum(1 for r in s3b_h if r["hit_role"] == "nonroot_candidate" and r["oh_verdict"] == "SUPPORTED_LOW_OH")
    require(rc_sup == 16 and nr_sup == 81, f"Stage 3B SUPPORTED_LOW_OH mismatch: rc={rc_sup}, nr={nr_sup}")

    s3c = read_tsv(OUT / "stage3c_external_dc_audit.tsv")
    require(len(s3c) == 2 and all(r["verdict"] == "BACKGROUND_LEVEL_MISMATCH" for r in s3c),
            "Stage 3C audit mismatch")

    s3d = read_tsv(OUT / "stage3d_candidate_continuity_audit.tsv")
    nr_cont = [r for r in s3d if r["hit_role"] == "nonroot_candidate" and r["continuity_verdict"] == "CONTINUOUS_ALL_CARRIER_TRACT"]
    require(len(nr_cont) == 0, f"Unexpected Stage 3D non-root continuous tract count: {len(nr_cont)}")

    s3d_spec = read_tsv(OUT / "stage3d_top_lead_specificity.tsv")
    i30_row = next(r for r in s3d_spec if r["audit_group"] == "chr8_122_132_consensus_rank" and r["target_id"] == "I30932.TW")
    require(int(i30_row["rank_or_seed"]) == 5 and int(i30_row["total_tested"]) == 4735,
            f"Unexpected I30932.TW rank row: {i30_row}")

    # 7. Public-data hygiene scan across all tracked study files
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.name == "verify.py" or "work" in p.relative_to(HERE).parts:
            continue
        if p.suffix not in (".md", ".tsv", ".json", ".jsonl", ".py"):
            continue
        txt = p.read_text(encoding="utf8", errors="replace")
        for bad in FORBIDDEN_SUBSTRINGS:
            require(bad not in txt, f"Forbidden private string '{bad}' found in {p.relative_to(HERE)}")

    print("Study 18 verify.py PASSED (all Gate 1-4 checks, 19-panel screen, 3-Norwich calibration, Stage 3 snowball audits, and hygiene checks).")


if __name__ == "__main__":
    main()
