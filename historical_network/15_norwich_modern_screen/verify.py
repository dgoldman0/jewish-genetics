#!/usr/bin/env python3
"""Offline verifier (with --rebuild Stage 2 replay) for Study 15: 15_norwich_modern_screen."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

REQUIRED = [
    "inputs.tsv",
    "gate1_parity.tsv",
    "norwich_direct_entries_clean.tsv",
    "norwich_direct_entries_aadr.tsv",
    "clean_vs_aadr_audit.tsv",
    "norwich_cohort_enrichment.tsv",
    "diploid_polarity_qc.tsv",
    "norwich_direct_diploid_3way.tsv",
    "norwich_direct_diploid_4way.tsv",
    "norwich_main_12cm_direct.jsonl",
    "norwich_exploratory_8cm_direct.jsonl",
    "placement_comparison.tsv",
    "monotone_calibration_direct.tsv",
    "norwich_direct_extensions.tsv",
    "dual_carrier_norwich_quartets.tsv",
    "dual_carrier_calibration.tsv",
    "norwich_participant_reach.tsv",
]

STAGE2_OUTPUTS = [
    "norwich_main_12cm_direct.jsonl",
    "norwich_exploratory_8cm_direct.jsonl",
    "placement_comparison.tsv",
    "monotone_calibration_direct.tsv",
    "norwich_direct_extensions.tsv",
    "dual_carrier_norwich_quartets.tsv",
    "dual_carrier_calibration.tsv",
    "norwich_participant_reach.tsv",
    "inputs.tsv",
]

BANNED_OVERCLAIM_RE = re.compile(
    r"\b(proves|proved|confirms|confirmed|verifies|demonstrates|establishes|decisively|"
    r"unambiguously|unequivocally|definitively|conclusively|rules out|eliminates|"
    r"cleanly|sharply|flawless|spotless)\b",
    re.IGNORECASE,
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(rebuild: bool = False) -> None:
    if not __debug__:
        sys.exit("Run with assertions enabled")

    # 1. File presence, public-data hygiene, markdown links, and epistemic restraint
    for fname in REQUIRED:
        p = OUT / fname
        assert p.is_file() and p.stat().st_size > 0, f"Missing or empty output: {p}"

    for md in sorted(HERE.glob("*.md")):
        txt = md.read_text(encoding="utf8")
        m = BANNED_OVERCLAIM_RE.search(txt)
        assert m is None, f"Overclaiming term '{m.group(0)}' in {md.name}"
        for link in re.findall(r"\]\(([^)]+)\)", txt):
            if "://" not in link and not link.startswith("file://"):
                target = (HERE / link.split("#")[0]).resolve()
                assert target.exists(), f"Broken link in {md.name}: {link}"

    inp = {r["source"]: r["sha256"] for r in read_tsv(OUT / "inputs.tsv")}
    assert inp["study/DESIGN.md"] == sha256_file(HERE / "DESIGN.md")

    # 2. Gate 1 parity & chromosome polarity checks
    g1 = read_tsv(OUT / "gate1_parity.tsv")
    assert len(g1) == 11 and all(r["status"] == "PASS" for r in g1), len(g1)
    g1_map = {r["check"]: r for r in g1}
    assert "127/127" in g1_map["control_entries:I13863.AG.TW"]["observed"] or "127 exact seeds" in g1_map["control_entries:I13863.AG.TW"]["observed"]
    assert "60 exact seeds" in g1_map["control_entries:ROQ4"]["observed"]

    pol = read_tsv(OUT / "diploid_polarity_qc.tsv")
    assert len(pol) == 22
    for r in pol:
        assert float(r["i14903_hom_agree"]) >= 0.99, r
        assert float(r["sb605_clean_hom_agree"]) >= 0.99, r
        assert float(r["sb676_clean_hom_agree"]) >= 0.99, r
        assert float(r["af_corr"]) >= 0.85, r

    # 3. Stage 1 entry counts, cohort specificity, and 3-way/4-way diploid invariants
    clean = read_tsv(OUT / "norwich_direct_entries_clean.tsv")
    aadr = read_tsv(OUT / "norwich_direct_entries_aadr.tsv")
    assert len(clean) == 259, len(clean)
    assert sum(r["id"] == "SB605.SG" for r in clean) == 104
    assert sum(r["id"] == "SB676.SG" for r in clean) == 155
    assert len(aadr) == 161, len(aadr)

    d3 = read_tsv(OUT / "norwich_direct_diploid_3way.tsv")
    assert len(d3) == 259
    aa_3 = [r for r in d3 if r["grid"] == "AA"]
    bb_3 = [r for r in d3 if r["grid"] == "BB"]
    assert len(aa_3) == 21 and sum(r["strong_3way"] == "1" for r in aa_3) == 0
    assert all(float(r["llr_1vs"]) < 0 for r in aa_3)
    assert len(bb_3) == 238 and sum(r["strong_3way"] == "1" for r in bb_3) == 87

    d4 = read_tsv(OUT / "norwich_direct_diploid_4way.tsv")
    seen_dc = set()
    dc_uniq = []
    for r in d4:
        if r["is_direct_dual_carrier"] != "1":
            continue
        k = (r["tier"], r["seed"], tuple(sorted((r["norwich"], r["linked_medieval"]))), r["link_ref"])
        if k not in seen_dc:
            seen_dc.add(k)
            dc_uniq.append(r)
    assert len(dc_uniq) == 46, len(dc_uniq)
    assert sum(int(r["c4_all"]) == 0 for r in dc_uniq) == 43
    assert sum(r["strong_4way"] == "1" for r in dc_uniq) == 44
    assert sum(float(r["llr_1v2"]) < 0 for r in dc_uniq) == 0

    # 4. Stage 2 Gate 2 baselines, placement gains, and dual-carrier matched reassignments
    pl = {r["panel"]: r for r in read_tsv(OUT / "placement_comparison.tsv")}
    assert int(pl["norwich_main_12cm"]["with_extension"]) == 135
    assert int(pl["norwich_main_12cm_direct"]["with_extension"]) == 141
    assert int(pl["norwich_exploratory_8cm"]["with_extension"]) == 222
    assert int(pl["norwich_exploratory_8cm_direct"]["with_extension"]) == 231

    dc_cal = {(r["panel"], r["blocks"], r["scope"], r["metric"]): r for r in read_tsv(OUT / "dual_carrier_calibration.tsv")}
    r10 = dc_cal[("norwich_exploratory_8cm_direct", "blocks_10", "norwich_quartets", "quartets")]
    r11 = dc_cal[("norwich_exploratory_8cm_direct", "blocks_11", "norwich_quartets", "quartets")]
    assert int(r10["observed"]) == 46 and float(r10["p_value"]) <= 0.001
    assert int(r11["observed"]) == 46 and float(r11["p_value"]) == 0.0001

    reach = {(r["panel"], r["target"]): r for r in read_tsv(OUT / "norwich_participant_reach.tsv")}
    assert int(reach[("norwich_exploratory_8cm", "ALL")]["union_participants_connected_to_norwich"]) == 311
    assert int(reach[("norwich_exploratory_8cm", "ALL")]["direct_only_new"]) == 229

    # 5. Optional Stage 2 full byte-for-byte --rebuild verification
    if rebuild:
        with TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            tmp_out = tmp_p / "outputs"
            tmp_work = tmp_p / "work"
            tmp_out.mkdir()
            # Copy Stage 1 input needed by Stage 2
            (tmp_out / "norwich_direct_entries_clean.tsv").write_bytes((OUT / "norwich_direct_entries_clean.tsv").read_bytes())
            subprocess.run(
                [sys.executable, "-B", str(HERE / "stage2_placement_and_calibration.py"),
                 "--out", str(tmp_out), "--work", str(tmp_work)],
                check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
            for fname in STAGE2_OUTPUTS:
                h_ref = sha256_file(OUT / fname)
                h_new = sha256_file(tmp_out / fname)
                assert h_ref == h_new, f"Rebuild digest mismatch on {fname}: {h_ref} != {h_new}"

    print(
        f"PASS: 15_norwich_modern_screen verified ({len(REQUIRED)} outputs, "
        f"clean=259 [BB=238, AA=21 (0/21 diploid)], 46 unique DC quartets "
        f"[43/46 c4=0, 11-block p=0.0001], exp8 reach 222->231, union=311"
        f"{', --rebuild byte-identical' if rebuild else ''})"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rebuild", action="store_true")
    verify(rebuild=ap.parse_args().rebuild)
