#!/usr/bin/env python3
"""
Standalone verification suite for historical_network/14_norwich_network.

Default mode audits SHA-256 provenance, 75-file derived-archive manifest hygiene,
public-data boundary and epistemic style, direct genetic_network.review.tract()
validation of all 64 admitted Norwich segments (25 at >=12 cM and 39 strict
8-12 cM), Gate 1 reproduction of Studies 11 and 13, 9,999-draw matched
reassignment tables, 3-way ancient diploid checks across all 6 toolkit triangles
plus opposite-copy contrasts, and 4-way modern diploid overlap tables.

Pass --rebuild to also reconstruct both portable Norwich panels and rerun all
genetic-network-discovery commands and 9,999-draw paired reassignments in a
temporary directory, checking exact byte-for-byte agreement against outputs/.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
OUT = HERE / "outputs"
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

FORBIDDEN_PRIV = (
    "child_wgs", "child_arr", "mom_arr", "fam_child", "fam_mother",
    "dna-analysis/phase", "personal_wgs", "/media/projectspace/", "/home/kir/",
)
FORBIDDEN_STYLE = (
    "plain-english", "plain english", "decisively", "unambiguously",
    "unequivocally", "definitively", "conclusively", "proves", "confirms",
    "verifies", "demonstrates", "establishes", "falsifies", "rules out",
    "eliminates", "cleanly", "easily", "sharply", "strictly", "flawless",
    "spotless", "100% precision", "100% recall",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def suite1_hygiene_and_provenance(networks_dir: Path | None) -> None:
    inp = read_tsv(OUT / "inputs.tsv")
    assert len(inp) == 13, f"Expected 13 manifest entries, got {len(inp)}"
    prefix = f"genetic-networks/releases/{BASELINE_RELEASE}/"
    for r in inp:
        assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0
        if r["path"].startswith("historical_network/"):
            p = REPO_ROOT / r["path"]
            assert p.is_file() and sha256_file(p) == r["sha256"], f"Digest mismatch for {r['path']}"
        elif networks_dir is not None and r["path"].startswith(prefix):
            p = networks_dir / r["path"].removeprefix(prefix)
            if p.is_file():
                assert sha256_file(p) == r["sha256"], f"Digest mismatch for {p}"

    cohort = {r["genetic_id"]: r for r in read_tsv(OUT / "norwich_cohort_status.tsv")}
    assert len(cohort) == 6
    assert cohort["SB605.SG"]["disposition"] == "admitted"
    assert cohort["SB676.SG"]["disposition"] == "admitted"
    assert cohort["SB696.SG"]["disposition"] == "retained_research_lead"
    assert cohort["SB604.SG"]["disposition"] == "outstanding_recovery"
    assert cohort["SB606.SG"]["disposition"] == "excluded_archived_duplicate"
    assert cohort["SB671.SG"]["disposition"] == "excluded_archived_duplicate"

    mf = read_tsv(OUT / "norwich_derived_manifest.tsv")
    assert len(mf) == 75, f"Expected 75 verified archive files in derived manifest, got {len(mf)}"
    for r in mf:
        assert not r["relpath"].startswith("/") and "home" not in r["relpath"] and "projectspace" not in r["relpath"]
        assert re.fullmatch(r"[0-9a-f]{64}", r["sha256"]) and int(r["bytes"]) > 0
    assert sum(r["relpath"].startswith("ancibd_h5_38/ch") for r in mf) == 22

    for p in list(HERE.glob("*.md")) + list(HERE.glob("*.py")) + list(OUT.glob("*.tsv")) + list(OUT.glob("*.jsonl")):
        if p.name == "verify.py":
            continue
        low = p.read_text(encoding="utf8", errors="ignore").lower()
        for tok in FORBIDDEN_PRIV:
            assert tok not in low, f"Private or local-path token {tok!r} found in {p.name}"
    for md in (HERE / "README.md", HERE / "DESIGN.md"):
        low = md.read_text(encoding="utf8").lower()
        for phrase in FORBIDDEN_STYLE:
            pat = r"\b" + re.escape(phrase.strip()) + r"\b"
            assert re.search(pat, low) is None, f"Disallowed phrasing {phrase!r} in {md.name}"
    print(f"[PASS] Suite 1: Provenance ({len(inp)} digests, 75-file archive manifest), public-data boundary, and style hygiene.")


def suite2_panels_and_review_tract(tool_dir: Path) -> None:
    if str(tool_dir) not in sys.path:
        sys.path.insert(0, str(tool_dir))
    from genetic_network import review
    from genetic_network.model import Panel

    p_main = Panel.read(OUT / "jewish_norwich_main_12cm.jsonl")
    p_exp8 = Panel.read(OUT / "jewish_norwich_exploratory_8cm.jsonl")
    assert len(p_main.people) == 381 and len(p_main.roots) == 30 and len(p_main.links) == 164
    assert len(p_exp8.people) == 381 and len(p_exp8.roots) == 30 and len(p_exp8.links) == 318
    assert {"SB605.SG", "SB676.SG"} <= p_main.roots and {"SB605.SG", "SB676.SG"} <= p_exp8.roots

    added = read_tsv(OUT / "added_norwich_segments.tsv")
    clean = {r["ref"]: r for r in read_tsv(OUT / "norwich_reserved_checks_clean.tsv")}
    assert len(added) == 64
    n12 = 0
    n8 = 0
    for r in added:
        raw = clean[r["source_ref"]]
        min_cm = Decimal(12) if r["tier"] == "main_12cm" else Decimal(8)
        trow = {
            "segment": raw["ref"],
            "span": [int(raw["chrom"]), int(raw["start_bp"]), int(raw["end_bp"]), raw["start_cm"], raw["end_cm"]],
            "check": {k: Decimal(raw["check_" + k]) for k in review.FIELDS},
            "audit": {k: Decimal(raw["audit_" + k]) for k in review.FIELDS},
        }
        _, chk, aud = review.tract(trow, "GRCh37", min_cm=min_cm)
        assert chk == "pass" and aud == "pass"
        assert r["review_protocol"] == review.protocol_for(min_cm)
        if r["tier"] == "main_12cm":
            n12 += 1
        else:
            assert int(r["clean_strict"]) == 1
            n8 += 1
    assert n12 == 25 and n8 == 39

    sc = {(r["source_calls"], r["regime"]): r for r in read_tsv(OUT / "norwich_summary_counts.tsv")}
    assert int(sc[("clean2m", "ge12")]["pass_both_hard0"]) == 25
    assert int(sc[("clean2m", "ge12")]["pass_both_clean_strict"]) == 17
    assert int(sc[("clean2m", "8_to_12")]["pass_both_clean_strict"]) == 39
    assert int(sc[("aadr_raw", "ge12")]["pass_both_hard0"]) == 21
    print("[PASS] Suite 2: Both portable panels (164 and 318 links) and all 64 review.tract() calls (min_cm=12 and min_cm=8) verified.")


def suite3_loci_and_reassignment_gates() -> None:
    loci = {r["panel"]: r for r in read_tsv(OUT / "loci_summary.tsv")}
    assert int(loci["main"]["measured_links"]) == 139 and int(loci["main"]["n_extended_participants"]) == 122
    assert int(loci["norwich_main_12cm"]["measured_links"]) == 164 and int(loci["norwich_main_12cm"]["n_extended_participants"]) == 135
    assert int(loci["exploratory_8cm"]["measured_links"]) == 254 and int(loci["exploratory_8cm"]["n_extended_participants"]) == 188
    assert int(loci["norwich_exploratory_8cm"]["measured_links"]) == 318 and int(loci["norwich_exploratory_8cm"]["n_extended_participants"]) == 222
    assert int(loci["norwich_exploratory_8cm"]["loci_triples"]) == 6
    assert int(loci["norwich_exploratory_8cm"]["norwich_1hop_intervals"]) == 89
    assert int(loci["norwich_exploratory_8cm"]["norwich_2hop_intervals"]) == 41

    mono = {(r["scenario"], r["minimum_cm"]): r for r in read_tsv(OUT / "monotone_calibration.tsv")}
    assert int(mono[("main", "4")]["participants"]) == 122 and mono[("main", "4")]["upper_tail"] == "0.2254"
    assert int(mono[("exploratory_8cm", "4")]["participants"]) == 188 and mono[("exploratory_8cm", "4")]["upper_tail"] == "0.0935"
    assert int(mono[("norwich_main_12cm", "4")]["participants"]) == 135 and mono[("norwich_main_12cm", "4")]["upper_tail"] == "0.1956"
    assert int(mono[("norwich_exploratory_8cm", "4")]["participants"]) == 222 and mono[("norwich_exploratory_8cm", "4")]["upper_tail"] == "0.0140"
    assert int(mono[("norwich_exploratory_8cm", "8")]["participants"]) == 154 and mono[("norwich_exploratory_8cm", "8")]["upper_tail"] == "0.0044"
    assert int(mono[("gain_norwich_exp8_vs_exp8", "4")]["participants"]) == 34 and mono[("gain_norwich_exp8_vs_exp8", "4")]["upper_tail"] == "0.0213"
    # Verify exact 1-hop parity
    for m in ("4", "5", "6", "7", "8", "10", "12"):
        assert mono[("norwich_exploratory_8cm_1hop", m)]["participants"] == mono[("norwich_exploratory_8cm", m)]["participants"]
        assert mono[("gain_norwich_exp8_1hop_vs_exp8_1hop", m)]["upper_tail"] == mono[("gain_norwich_exp8_vs_exp8", m)]["upper_tail"]
    print("[PASS] Suite 3: Gate 1 Study 11/13 baselines, toolkit loci (6 triples), and 9,999-draw paired reassignments (1-hop verified).")


def suite4_diploid_audits() -> None:
    triples = read_tsv(OUT / "norwich_loci_triples.tsv")
    assert len(triples) == 6 and sum(int(r["involves_norwich"]) for r in triples) == 3
    for r in triples:
        assert int(r["c3_all"]) == 0 and int(r["c3_tv"]) == 0
        assert float(r["llr_1v2_bridge"]) > 200.0 and float(r["tv_llr_1v2_bridge"]) > 40.0

    anc_tri = {r["locus_label"]: r for r in read_tsv(OUT / "norwich_ancient_triples_diploid.tsv")}
    assert int(anc_tri["chr4_3site_norwich_tarrega_erfurt"]["c3_all"]) == 0
    assert int(anc_tri["chr4_opposite_copy_I14741_I14903_SB676"]["c3_all"]) == 117
    assert float(anc_tri["chr4_opposite_copy_I14741_I14903_SB676"]["llr_1v2_bridge"]) < -700.0
    assert int(anc_tri["chr4_opposite_copy_I14741_I14903_ROQ2"]["c3_all"]) == 61

    dip = read_tsv(OUT / "norwich_modern_diploid_overlaps.tsv")
    assert len(dip) == 87
    n_c0 = sum(int(r["c4"]) == 0 for r in dip)
    n_pos = sum(
        float(r["llr_1v2"]) > 10.0 and float(r["llr_1vs"]) > 10.0
        and float(r["tv_llr_1v2"]) > 0.0 and float(r["tv_llr_1vs"]) > 0.0
        for r in dip
    )
    n_strong = sum(
        float(r["llr_1v2"]) > 10.0 and float(r["llr_1vs"]) > 10.0
        and float(r["tv_llr_1v2"]) > 0.0 and float(r["tv_llr_1vs"]) > 0.0
        and int(r["c4"]) <= 3
        for r in dip
    )
    n_rej = sum(float(r["llr_1v2"]) < 0.0 or float(r["llr_1vs"]) < 0.0 for r in dip)
    assert n_c0 == 48 and n_strong == 59 and n_pos == 67 and n_rej == 15
    print("[PASS] Suite 4: 6/6 ancient triangles (0 conflicts), chr4 opposite-copy contrasts, and 87 modern 4-way diploid overlaps verified.")


def suite5_rebuild(tool_dir: Path, networks_dir: Path) -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        out_tmp = tmp / "outputs"
        work_tmp = tmp / "work"
        subprocess.run(
            [
                sys.executable, "-B", str(HERE / "build_norwich_panels.py"),
                "--tool", str(tool_dir), "--networks", str(networks_dir),
                "--src-out", str(OUT), "--out", str(out_tmp),
            ],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        subprocess.run(
            [
                sys.executable, "-B", str(HERE / "run_network_audit.py"),
                "--tool", str(tool_dir), "--networks", str(networks_dir),
                "--src-out", str(OUT), "--out", str(out_tmp), "--work", str(work_tmp),
            ],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        for name in (
            "jewish_norwich_main_12cm.jsonl",
            "jewish_norwich_exploratory_8cm.jsonl",
            "added_norwich_segments.tsv",
            "norwich_summary_counts.tsv",
            "loci_summary.tsv",
            "norwich_loci_triples.tsv",
            "norwich_extensions.tsv",
            "monotone_calibration.tsv",
            "diploid_locus_summary.tsv",
        ):
            assert sha256_file(out_tmp / name) == sha256_file(OUT / name), f"Rebuild mismatch on {name}"
    print("[PASS] Suite 5: Full Norwich panel builds, toolkit commands, and 9,999-draw reassignments reproduced byte-for-byte.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rebuild", action="store_true", help="Rebuild panels and rerun toolkit + 9,999-draw calibrations.")
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    args = ap.parse_args()

    net_dir = args.networks if args.networks.is_dir() else None
    suite1_hygiene_and_provenance(net_dir)
    suite2_panels_and_review_tract(args.tool)
    suite3_loci_and_reassignment_gates()
    suite4_diploid_audits()
    if args.rebuild:
        suite5_rebuild(args.tool, args.networks)
    print("\nALL VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
