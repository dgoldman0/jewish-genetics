#!/usr/bin/env python3
"""Verify Study 20 tracked outputs against live genetic_network.concordance replay."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from run import (
    EXPL_PANEL,
    HERE,
    MAIN_PANEL,
    OUT,
    REPO,
    STUDY18_CAL,
    STUDY18_DIP4,
    compute_all,
    file_sha256,
    read_tsv,
)


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def verify(tool_dir: Path) -> None:
    inputs = {r["input_id"]: r for r in read_tsv(OUT / "inputs.tsv")}
    expected_paths = {
        "norwich_release_panel.jsonl": MAIN_PANEL,
        "norwich_release_exploratory.jsonl": EXPL_PANEL,
        "study18_stage2_dual_carrier_calibration.tsv": STUDY18_CAL,
        "study18_norwich3_direct_diploid_4way.tsv": STUDY18_DIP4,
        "blocks_11_perm_norwich3.tsv": OUT / "blocks_11_perm_norwich3.tsv",
        "blocks_10_fixed_norwich3.tsv": OUT / "blocks_10_fixed_norwich3.tsv",
    }
    for key, path in expected_paths.items():
        require(key in inputs, f"Missing {key} in inputs.tsv")
        require(file_sha256(path) == inputs[key]["sha256"], f"SHA-256 mismatch on {key}")
        require(path.stat().st_size == int(inputs[key]["size_bytes"]), f"Size mismatch on {key}")

    with TemporaryDirectory() as td:
        replay_dir = Path(td)
        compute_all(tool_dir, replay_dir)
        files = [
            "blocks_11_perm_norwich3.tsv",
            "blocks_10_fixed_norwich3.tsv",
            "sensitivity.tsv",
            "loci.tsv",
            "locus_community_summary.tsv",
            "trios_main.tsv",
            "trios_exploratory.tsv",
            "norwich_diploid_crosscheck.tsv",
            "study18_parity.tsv",
        ]
        for fname in files:
            tracked = (OUT / fname).read_bytes()
            replayed = (replay_dir / fname).read_bytes()
            require(tracked == replayed, f"Byte mismatch between tracked and replayed {fname}")

    parity = read_tsv(OUT / "study18_parity.tsv")
    require(len(parity) == 8 and all(r["exact_match"] == "1" for r in parity), "Study 18 parity failed")

    dip = read_tsv(OUT / "norwich_diploid_crosscheck.tsv")
    main_d = [r for r in dip if r["panel"] == "main"]
    expl_d = [r for r in dip if r["panel"] == "exploratory"]
    require(len(main_d) == 11 and all(r["dip4_matched"] == "1" for r in main_d), "Main Norwich diploid rows")
    require(len(expl_d) == 55 and all(r["dip4_matched"] == "1" for r in expl_d), "Exploratory Norwich diploid rows")
    main_pos = sum(float(r["dip4_llr_1v2"]) > 0 and float(r["dip4_llr_1vs"]) > 0 for r in main_d)
    expl_pos = sum(float(r["dip4_llr_1v2"]) > 0 and float(r["dip4_llr_1vs"]) > 0 for r in expl_d)
    require(main_pos == 10 and expl_pos == 53, f"Unexpected diploid positive counts: {main_pos}, {expl_pos}")

    print(
        f"Study 20 verified: 9/9 output TSVs bit-identical on live genetic_network.concordance replay, "
        f"Study 18 parity 8/8, Norwich 4-way diploid positive LLR {main_pos}/11 main and {expl_pos}/55 exploratory."
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--tool",
        type=Path,
        default=REPO.parent / "genetic-network-discovery",
        help="Path to genetic-network-discovery checkout",
    )
    args = ap.parse_args(argv)
    verify(args.tool)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
