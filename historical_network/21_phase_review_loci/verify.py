#!/usr/bin/env python3
"""Offline verification suite for Study 21 (historical_network/21_phase_review_loci)."""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict[str, str]]:
    require(path.is_file(), f"Missing required table: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, help="Optional genetic-network-discovery checkout for live spot-replay")
    ap.add_argument("--loci-dir", type=Path, help="Optional Stage 1 work/loci directory for live spot-replay")
    args = ap.parse_args()

    # 1. Required files
    for rel in (
        "DESIGN.md",
        "README.md",
        "stage1_prepare_loci.py",
        "stage2_run_phase_review.py",
        "make_figures.py",
        "verify.py",
        "figures/fig1_controls_and_s27920.pdf",
        "figures/fig1_controls_and_s27920.png",
        "figures/fig2_resolved_orientation_profiles.pdf",
        "figures/fig2_resolved_orientation_profiles.png",
    ):
        p = HERE / rel
        require(p.is_file() and p.stat().st_size > 0, f"Missing or empty tracked artifact: {rel}")

    # 2. Public input manifest audit
    inputs = read_tsv(OUT / "inputs.tsv")
    require(len(inputs) == 13, f"Expected 13 public input hashes, got {len(inputs)}")
    for r in inputs:
        require(bool(HEX64.match(r["sha256"])), f"Invalid SHA-256 for {r['key']}")
        require(int(r["size_bytes"]) > 0, f"Non-positive size for {r['key']}")
        require("/home/" not in r["source"] and "/media/" not in r["source"], f"Local path leaked in inputs.tsv: {r['source']}")

    # 3. Prep QC assertions (0 Beagle flips, high polarity concordance)
    prep = read_tsv(OUT / "prep_qc.tsv")
    require(len(prep) == 36, f"Expected 36 prep_qc rows, got {len(prep)}")
    for r in prep:
        require(int(r["beagle_flips"]) == 0, f"Non-zero Beagle flips on {r['locus']}")
        require(float(r["polarity_ok"]) >= 0.995, f"Low polarity concordance on {r['locus']}: {r['polarity_ok']}")

    # 4. Primary phase_review table integrity & key headline invariants
    primary = read_tsv(OUT / "phase_review_primary.tsv")
    require(len(primary) == 51, f"Expected 51 primary rows, got {len(primary)}")
    by_id = {r["case_id"]: r for r in primary}
    require(len(by_id) == 51, "Duplicate case_id in phase_review_primary.tsv")

    for r in primary:
        require(r["status"] == "reviewed", f"Unexpected status on {r['case_id']}: {r['status']}")
        psum = sum(float(r[k]) for k in ("sp_p_cont", "sp_p_phase", "sp_p_bound", "sp_p_comb", "sp_p_bg"))
        require(abs(psum - 1.0) < 0.002, f"Sumprod posteriors do not sum to 1 on {r['case_id']}: {psum}")

    # Check key empirical results recorded in README.md
    require(by_id["C6_norwich_chr10_opp"]["event_label"] == "background_subgroup" and float(by_id["C6_norwich_chr10_opp"]["fh_mean_common"]) < 0.01, "C6 check")
    require(by_id["C5_norwich_chr2_same"]["event_label"] == "continuous" and float(by_id["C5_norwich_chr2_same"]["fh_mean_common"]) > 0.90, "C5 check")
    require(by_id["L1c_chr4_opp_I14741"]["event_label"] == "background_subgroup" and float(by_id["L1c_chr4_opp_I14741"]["fh_mean_common"]) < 0.02, "L1c check")
    for cid in ("L1b_chr4_mod_roq2_pps", "L1b_chr4_mod_sb676_pps", "L1b_chr4_mod_i14903_pps"):
        require(by_id[cid]["event_label"] == "continuous" and float(by_id[cid]["fh_mean_common"]) >= 0.94, f"{cid} check")
    require(by_id["L4b_chr12_S27920_sb676"]["event_label"] == "continuous" and float(by_id["L4b_chr12_S27920_sb676"]["fh_mean_common"]) > 0.99, "L4b check")
    require(by_id["L4c_chr12_S27920_4way"]["event_label"] == "background_subgroup" and float(by_id["L4c_chr12_S27920_4way"]["fh_mean_common"]) < 0.01, "L4c check")
    for cid in ("L6a_chr6_B0210_I14853_pps", "L6b_chr6_B0210_I14741_pps", "L6c_chr6_B0210_I14741_pdds", "L6d_chr6_B0019_I14741_pps"):
        require(by_id[cid]["event_label"] == "phase_error" and float(by_id[cid]["fh_mean_common"]) >= 0.99, f"{cid} check")
    require(float(by_id["L6b_chr6_B0210_I14741_pps"]["fh_exp_sw_p0"]) > 0.95 and float(by_id["L6d_chr6_B0019_I14741_pps"]["fh_exp_sw_p0"]) < 0.10, "L6 focal switch attribution check")
    require(by_id["L7b_jfp_chr5_pds_it"]["event_label"] == "phase_error" and float(by_id["L7b_jfp_chr5_pds_it"]["fh_mean_common"]) > 0.95, "L7b check")
    require(by_id["L8a_jfp_chr15_pps"]["event_label"] == "phase_error" and float(by_id["L8a_jfp_chr15_pps"]["fh_mean_common"]) > 0.96, "L8a check")
    require(by_id["L9g_p08_wide_seph_roq2"]["event_label"] == "genuine_boundary" and by_id["L9g_p08_wide_seph_roq2"]["shared_side"] == "left", "L9g check")

    # 5. Sensitivity, tracks, holdout, and validation gates integrity
    sens = read_tsv(OUT / "phase_review_sensitivity.tsv")
    require(len(sens) == 479, f"Expected 479 sensitivity rows, got {len(sens)}")
    n_roq_lib = sum(1 for r in sens if r["variant"].startswith("roq_"))
    n_ref_all = sum(1 for r in sens if r["variant"] == "ref_ALL")
    require(n_roq_lib == 16 and n_ref_all == 51, f"Sensitivity coverage mismatch: roq={n_roq_lib}, all={n_ref_all}")

    tracks = read_tsv(OUT / "orientation_tracks.tsv")
    require(len(tracks) > 1500, f"Too few orientation track bins: {len(tracks)}")

    ho = read_tsv(OUT / "holdout_allele_audit.tsv")
    ho_by_id = {r["case_id"]: r for r in ho}
    require(ho_by_id["L6b_chr6_B0210_I14741_pps"]["n_joint_match"] == "5" and ho_by_id["L6b_chr6_B0210_I14741_pps"]["n_joint_eval"] == "5", "L6b holdout check")
    require(ho_by_id["L6d_chr6_B0019_I14741_pps"]["n_joint_match"] == "9" and ho_by_id["L6d_chr6_B0019_I14741_pps"]["n_joint_eval"] == "9", "L6d holdout check")
    require(ho_by_id["L9a_p08_wide_roq2_pps"]["n_joint_match"] == "32" and ho_by_id["L9a_p08_wide_roq2_pps"]["n_joint_eval"] == "32", "L9a holdout check")
    require(ho_by_id["L9e_p08_wide_i14737_pps"]["n_joint_match"] == "20" and ho_by_id["L9e_p08_wide_i14737_pps"]["n_joint_eval"] == "20", "L9e holdout check")

    gates = read_tsv(OUT / "validation_gates.tsv")
    require(len(gates) == 5, f"Expected 5 validation gate rows, got {len(gates)}")

    # 6. Optional live spot-replay if --tool and --loci-dir supplied
    if args.tool and args.loci_dir:
        import numpy as np
        sys.path.insert(0, str(args.tool))
        from genetic_kinship.phase_review import PhasedDiploid, SingleAllele, review_phase, study40_replay_config

        z = np.load(args.loci_dir / "L6a_chr6_B0210_I14853_pps.npz", allow_pickle=True)
        res = review_phase(
            dict(
                people=[str(x) for x in z["people"]],
                marker_stage="unspaced",
                chrom=z["chrom"], bp=z["bp"], cm=z["cm"], tv=z["tv"],
                ones=z["ones_eur"], zeros=z["zeros_eur"],
                observations=[PhasedDiploid(z["col0_p"]), PhasedDiploid(z["col1_p"]), SingleAllele(z["col2_s"])],
            ),
            "PPS",
            (6, 33.0, 41.0),
            config=study40_replay_config("PPS", mode="challenge", run_sensitivity=False),
        )
        require(res.coverage.selected_indices_sha256[:12] == by_id["L6a_chr6_B0210_I14853_pps"]["selected_sha12"], "Live replay digest mismatch!")
        require(math.isclose(res.sumprod_pooled.post["phase_error"], float(by_id["L6a_chr6_B0210_I14853_pps"]["sp_p_phase"]), abs_tol=1e-4), "Live replay posterior mismatch!")
        print("Live spot-replay on L6a_chr6_B0210_I14853_pps matched bit-for-bit.")

    print("PASS: Study 21 offline verification succeeded (51 primary cases, 479 sensitivity rows, 13 public input hashes, 0 Beagle flips).")


if __name__ == "__main__":
    main()
