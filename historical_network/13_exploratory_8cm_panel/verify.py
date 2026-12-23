#!/usr/bin/env python3
"""
Standalone verification suite for historical_network/13_exploratory_8cm_panel.

Default mode audits provenance, public-data hygiene, Gate 1 baseline reproduction
against Studies 11 and 14, all 110 calibrated 8-12 cM additions, reassignment tables,
and diploid single-copy results across all 35 quartets.

Pass --rebuild to also rebuild exploratory_8cm.jsonl and rerun all toolkit and
9,999-draw matched-reassignment calculations in a temporary directory, checking
exact table agreement against outputs/.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
OUT = HERE / "outputs"
S14_OUT = REPO_ROOT / "modern_placement" / "14_dual_carrier_placement" / "outputs"
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

FORBIDDEN_PRIV = (
    "child_wgs", "child_arr", "mom_arr", "fam_child", "fam_mother",
    "dna-analysis/phase", "personal_wgs",
)
FORBIDDEN_STYLE = (
    "plain-english", "plain english", "decisively", "unambiguously",
    "unequivocally", "definitively", "conclusively", "proves ", "falsifies",
    "rules out", "eliminates ", "100% precision", "100% recall",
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
    assert len(inp) >= 7, f"Expected >=7 manifest entries, got {len(inp)}"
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

    for p in list(HERE.glob("*.md")) + list(HERE.glob("*.py")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        low = p.read_text(encoding="utf8", errors="ignore").lower()
        for tok in FORBIDDEN_PRIV:
            assert tok not in low, f"Private token {tok!r} found in {p.name}"
    for md in (HERE / "README.md", HERE / "DESIGN.md"):
        low = md.read_text(encoding="utf8").lower()
        for phrase in FORBIDDEN_STYLE:
            pat = r"\b" + re.escape(phrase.strip()) + r"\b"
            assert re.search(pat, low) is None, f"Disallowed phrasing {phrase!r} in {md.name}"
    print(f"[PASS] Suite 1: Provenance ({len(inp)} SHA-256 digests), public-data boundary, and style hygiene.")


def suite2_panel_and_added_segments() -> None:
    added = read_tsv(OUT / "added_8cm_segments.tsv")
    assert len(added) == 110, f"Expected 110 added 8-12 cM segments, got {len(added)}"
    pairs = {tuple(sorted((r["a"], r["b"]))) for r in added}
    new_pairs = {tuple(sorted((r["a"], r["b"]))) for r in added if r["pair_status_vs_main"] == "new_pair"}
    new_te = {pk for pk in new_pairs if (pk[0].startswith("ROQ") ^ pk[1].startswith("ROQ"))}
    assert len(pairs) == 80 and len(new_pairs) == 48 and len(new_te) == 8

    loci = {r["panel"]: r for r in read_tsv(OUT / "loci_summary.tsv")}
    assert int(loci["main"]["measured_links"]) == 139
    assert int(loci["exploratory_base"]["measured_links"]) == 144
    assert int(loci["exploratory_8cm"]["measured_links"]) == 254
    assert int(loci["main"]["n_extended_participants"]) == 122
    assert int(loci["exploratory_base"]["n_extended_participants"]) == 125
    assert int(loci["exploratory_8cm"]["n_extended_participants"]) == 188
    assert int(loci["exploratory_8cm"]["loci_triples"]) == 3
    assert int(loci["exploratory_8cm"]["junctions_2cm"]) == 31
    print("[PASS] Suite 2: Expanded panel (254 links: 144 + 110 calibrated 8-12 cM across 80 pairs, 48 new, 8 Tàrrega-Erfurt).")


def suite3_reassignment_gates() -> None:
    mono = {(r["scenario"], r["minimum_cm"]): r for r in read_tsv(OUT / "monotone_calibration.tsv")}
    assert int(mono[("main", "4")]["participants"]) == 122 and mono[("main", "4")]["upper_tail"] == "0.2254"
    assert int(mono[("exploratory_base", "4")]["participants"]) == 125
    assert int(mono[("exploratory_8cm", "4")]["participants"]) == 188 and mono[("exploratory_8cm", "4")]["upper_tail"] == "0.0935"
    assert int(mono[("exploratory_8cm", "8")]["participants"]) == 126 and mono[("exploratory_8cm", "8")]["upper_tail"] == "0.0290"
    assert int(mono[("gain_8cm_vs_main", "4")]["participants"]) == 66 and mono[("gain_8cm_vs_main", "4")]["upper_tail"] == "0.0921"
    assert int(mono[("gain_8cm_vs_exp_base", "4")]["participants"]) == 63 and mono[("gain_8cm_vs_exp_base", "4")]["upper_tail"] == "0.0830"

    undir = {(r["arm"], r["holdout"], r["minimum_cm"]): r for r in read_tsv(OUT / "undirected_calibration.tsv")}
    assert int(undir[("main", "full", "4")]["participants"]) == 192 and undir[("main", "full", "4")]["upper_tail"] == "0.0445"
    assert int(undir[("exploratory_8cm", "full", "4")]["participants"]) == 251 and undir[("exploratory_8cm", "full", "4")]["upper_tail"] == "0.0198"
    assert int(undir[("gain_8cm_vs_main", "full", "4")]["participants"]) == 59 and undir[("gain_8cm_vs_main", "full", "4")]["upper_tail"] == "0.4177"

    dc = {(r["arm"], r["scenario"]): r for r in read_tsv(OUT / "dual_carrier_sensitivity.tsv")}
    assert int(dc[("main", "full_4cm")]["obs_trios"]) == 16 and dc[("main", "full_4cm")]["trios_p"] == "0.0002"
    assert int(dc[("exploratory_8cm", "full_4cm")]["obs_trios"]) == 35 and int(dc[("exploratory_8cm", "full_4cm")]["obs_loci"]) == 11
    assert int(dc[("exploratory_8cm", "full_4cm")]["obs_participants"]) == 41 and dc[("exploratory_8cm", "full_4cm")]["trios_p"] == "0.0001"
    assert int(dc[("gain_8cm_vs_main", "full_4cm")]["obs_trios"]) == 19 and dc[("gain_8cm_vs_main", "full_4cm")]["trios_p"] == "0.0007"
    assert int(dc[("gain_8cm_vs_main", "full_4cm")]["obs_participants"]) == 18 and dc[("gain_8cm_vs_main", "full_4cm")]["participants_p"] == "0.0007"
    assert int(dc[("exploratory_8cm", "holdout_I14903_all")]["obs_trios"]) == 16 and int(dc[("exploratory_8cm", "holdout_I14903_all")]["obs_loci"]) == 7
    assert dc[("exploratory_8cm", "holdout_I14903_all")]["loci_p"] == "0.0004"
    assert int(dc[("gain_8cm_vs_main", "holdout_I14903_all")]["obs_loci"]) == 4 and dc[("gain_8cm_vs_main", "holdout_I14903_all")]["loci_p"] == "0.0111"
    print("[PASS] Suite 3: Gate 1 exact Study 11/14 baselines and all paired 9,999-draw calibrations verified.")


def suite4_diploid_audit() -> None:
    pol = read_tsv(OUT / "polarity.tsv")
    assert len(pol) == 8
    for r in pol:
        assert float(r["i14903_agreement"]) >= 0.997
        assert float(r["af_correlation"]) >= 0.88

    trios = read_tsv(OUT / "dual_carrier_trios.tsv")
    dip = read_tsv(OUT / "diploid.tsv")
    car = read_tsv(OUT / "carriers.tsv")
    assert len(trios) == len(dip) == 35
    assert len(car) == 14

    s14 = {(r["seed"], r["medieval_a"], r["medieval_b"]): r for r in read_tsv(S14_OUT / "diploid.tsv")}
    n_main = 0
    n_new = 0
    for r in dip:
        assert int(r["ibs0_ab"]) == 0, f"Unexpected medieval IBS0 in {r['seed']}"
        k = (r["seed"], r["medieval_a"], r["medieval_b"])
        if k in s14:
            for col, val in s14[k].items():
                assert r[col] == val, f"Study 14 mismatch {k} {col}: {r[col]} vs {val}"
            n_main += 1
        else:
            assert float(r["llr_1v2"]) > 40.0 and float(r["llr_1vs"]) > 25.0
            assert float(r["tv_llr_1v2"]) > 9.0 and float(r["tv_llr_1vs"]) > 3.0
            assert float(r["longest_zero_conflict_cm"]) >= 5.8
            n_new += 1
    assert n_main == 16 and n_new == 19
    print("[PASS] Suite 4: Polarity gate, 16/16 Study 14 diploid reproduction, and 19/19 new 8-12 cM quartets verified (all-site + TV).")


def suite5_rebuild(tool_dir: Path, networks_dir: Path) -> None:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        out_tmp = tmp / "outputs"
        work_tmp = tmp / "work"
        subprocess.run(
            [
                sys.executable, "-B", str(HERE / "build_panel.py"),
                "--tool", str(tool_dir), "--networks", str(networks_dir), "--out", str(out_tmp),
            ],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        subprocess.run(
            [
                sys.executable, "-B", str(HERE / "run_calibration.py"),
                "--tool", str(tool_dir), "--networks", str(networks_dir),
                "--out", str(out_tmp), "--work", str(work_tmp),
            ],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        for name in (
            "exploratory_8cm.jsonl",
            "added_8cm_segments.tsv",
            "loci_summary.tsv",
            "monotone_calibration.tsv",
            "undirected_calibration.tsv",
            "dual_carrier_trios.tsv",
            "dual_carrier_sensitivity.tsv",
            "new_monotone_extensions.tsv",
        ):
            assert sha256_file(out_tmp / name) == sha256_file(OUT / name), f"Rebuild mismatch on {name}"
    print("[PASS] Suite 5: Full panel build, toolkit commands, and 9,999-draw reassignments reproduced byte-for-byte.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rebuild", action="store_true", help="Rebuild panel and rerun toolkit + 9,999-draw calibrations.")
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    args = ap.parse_args()

    net_dir = args.networks if args.networks.is_dir() else None
    suite1_hygiene_and_provenance(net_dir)
    suite2_panel_and_added_segments()
    suite3_reassignment_gates()
    suite4_diploid_audit()
    if args.rebuild:
        suite5_rebuild(args.tool, args.networks)
    print("\nALL VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
