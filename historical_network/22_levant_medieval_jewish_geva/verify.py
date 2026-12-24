#!/usr/bin/env python3
"""Offline verification suite for Study 22 (historical_network/22_levant_medieval_jewish_geva)."""
from __future__ import annotations

import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
HEX64 = re.compile(r"^[0-9a-f]{64}$")

PRIVACY_RE = re.compile(
    r"dna-phase|dna-analysis|FAM_|YOU_|ROZ_|HARRY|/home/|/media/|dgoldman|\bkir\b",
    re.IGNORECASE,
)
BANNED_CERTAINTY_RE = re.compile(
    r"\b(proves|confirms|verifies|demonstrates|establishes|decisively|"
    r"unambiguously|unequivocally|definitively|conclusively|rules\s+out|"
    r"eliminates|cleanly|easily|sharply|strictly|flawless|spotless)\b",
    re.IGNORECASE,
)

TARGET_HUBS = {
    "CL09_R3473_129Mb",
    "CL17_R3473_60Mb",
    "CL02_R12229_192Mb",
    "CL05_I20703_164Mb",
    "CL04_R3359_31Mb",
    "CL13_R3473_112Mb",
    "CL02_I11095_236Mb",
    "CL06_R3359_100Mb",
}


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_tsv(path: Path) -> list[dict[str, str]]:
    require(path.is_file(), f"Missing required table: {path}")
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    # 1. Tracked artifacts & outputs existence
    required_files = [
        "DESIGN.md",
        "README.md",
        "stage1_levant_mj35_ancibd_screen.py",
        "stage2_geva_and_gamma_dating.py",
        "verify.py",
        "outputs/inputs.tsv",
        "outputs/stage1_sample_qc.tsv",
        "outputs/stage1_positive_controls.tsv",
        "outputs/stage1_levant_mj35_segments.tsv",
        "outputs/stage1_multicarrier_clusters.tsv",
        "outputs/stage1_cluster_carriers.tsv",
        "outputs/stage1_cluster_mj_extensions.tsv",
        "outputs/stage2_geva_controls.tsv",
        "outputs/stage2_candidate_tag_snps.tsv",
        "outputs/stage2_geva_ages.tsv",
        "outputs/stage2_geva_repeatability.tsv",
        "outputs/stage2_hgdp_core_mutations.tsv",
        "outputs/stage2_gamma_recombination_bounds.tsv",
    ]
    for rel in required_files:
        p = HERE / rel
        require(p.is_file() and p.stat().st_size > 0, f"Missing or empty tracked artifact: {rel}")

    # 2. Masked provenance manifest audit
    inputs = read_tsv(OUT / "inputs.tsv")
    require(len(inputs) == 15, f"Expected 15 public input hashes, got {len(inputs)}")
    for r in inputs:
        require(bool(HEX64.match(r["sha256"])), f"Invalid SHA-256 for {r['key']}")
        require(int(r["size_bytes"]) > 0, f"Non-positive size for {r['key']}")
        require(not PRIVACY_RE.search(r["source"] + " " + r["filename"]), f"Path/privacy leak in inputs.tsv: {r['key']}")

    # 3. Stage 1 checks
    ctrls1 = {r["control"]: r for r in read_tsv(OUT / "stage1_positive_controls.tsv")}
    require(len(ctrls1) == 3, f"Expected 3 Stage 1 positive controls, got {len(ctrls1)}")
    require(float(ctrls1["I14852TW_x_ROQ7_tarrega_erfurt"]["sum_cm_ge4"]) >= 1100.0, "ROQ7 x I14852TW control below threshold")
    require(float(ctrls1["I11095_x_I11094_ottoman_close_rel"]["sum_cm_ge4"]) >= 2000.0, "I11095 x I11094 control below threshold")
    require(float(ctrls1["I20705_x_I20703_soqotra_rel"]["sum_cm_ge4"]) >= 150.0, "I20705 x I20703 control below threshold")

    qc = read_tsv(OUT / "stage1_sample_qc.tsv")
    require(len(qc) == 45, f"Expected 45 sample QC rows, got {len(qc)}")
    n_low_qc = sum(float(r["aut_gp99_frac"]) < 0.70 for r in qc)
    require(n_low_qc == 9, f"Expected 9 low-GP99 samples (<0.70), got {n_low_qc}")

    segs = read_tsv(OUT / "stage1_levant_mj35_segments.tsv")
    require(len(segs) == 1776, f"Expected 1,776 raw Stage 1 segments, got {len(segs)}")
    n_dense = sum(r["dense_clean"] == "1" for r in segs)
    n_euch = sum(r["euchromatic_clean"] == "1" for r in segs)
    require(n_dense == 248 and n_euch == 231, f"Unexpected dense/euch counts: {n_dense}/{n_euch}")

    clusters = read_tsv(OUT / "stage1_multicarrier_clusters.tsv")
    require(len(clusters) == 71, f"Expected 71 clusters, got {len(clusters)}")
    cids = {r["cluster_id"] for r in clusters}
    require(TARGET_HUBS.issubset(cids), f"Missing target hubs in clusters: {TARGET_HUBS - cids}")

    carriers = read_tsv(OUT / "stage1_cluster_carriers.tsv")
    exts = read_tsv(OUT / "stage1_cluster_mj_extensions.tsv")
    require(len(carriers) >= 1000 and len(exts) >= 1000, f"Unexpected carrier/extension counts: {len(carriers)}/{len(exts)}")

    # 4. Stage 2 msprime controls monotonicity
    ctrls2 = read_tsv(OUT / "stage2_geva_controls.tsv")
    require(len(ctrls2) == 18, f"Expected 18 msprime control rows, got {len(ctrls2)}")
    for clock in ("M", "R", "J"):
        for filt in ("0", "1"):
            vals = [
                float(r["median_gen"])
                for r in sorted(
                    (x for x in ctrls2 if x["clock"] == clock and x["filtered"] == filt),
                    key=lambda z: int(z["target_bin_gen"]),
                )
            ]
            require(len(vals) == 3 and vals[0] < vals[1] < vals[2], f"Non-monotonic msprime control for {clock} filt={filt}: {vals}")

    # 5. Stage 2 repeatability (100% bit-for-bit SHA-256 match)
    reps = read_tsv(OUT / "stage2_geva_repeatability.tsv")
    require(len(reps) == 32, f"Expected 32 GEVA repeatability checks, got {len(reps)}")
    for r in reps:
        require(r["exact_match"] == "1", f"Non-deterministic GEVA run: {r['cluster_id']} {r['run_tag']}")
        require(bool(HEX64.match(r["sites_sha256"])) and bool(HEX64.match(r["pairs_sha256"])), f"Invalid GEVA SHA-256: {r['run_tag']}")

    # 6. Stage 2 tag SNPs & GEVA ages
    tags = read_tsv(OUT / "stage2_candidate_tag_snps.tsv")
    require(len(tags) == 56, f"Expected 56 candidate tag SNPs, got {len(tags)}")
    sel_tags = [t for t in tags if t["selected_for_geva"] == "1"]
    require(len(sel_tags) == 29, f"Expected 29 selected GEVA tag SNPs, got {len(sel_tags)}")
    for t in sel_tags:
        require(int(t["ac_afr_global"]) == 0 and int(t["ac_eas_global"]) == 0, f"Non-zero AFR/EAS count on selected SNP {t['rsid']}")
        require(float(t["strict_specificity"]) >= 0.50, f"Low specificity on selected SNP {t['rsid']}: {t['strict_specificity']}")
        require(int(t["n_alt_in_strict_carriers"]) >= 2, f"Too few strict carriers on {t['rsid']}")

    ages = read_tsv(OUT / "stage2_geva_ages.tsv")
    require(len(ages) == 294, f"Expected 294 GEVA age rows, got {len(ages)}")
    for r in ages:
        require(float(r["median_yr"]) > 0.0 and float(r["mode_yr"]) > 0.0, f"Invalid GEVA age on {r['cluster_id']} {r['pos_bp']}")

    # 7. Stage 2 tiled 30x WGS core mutation audit
    muts = read_tsv(OUT / "stage2_hgdp_core_mutations.tsv")
    require(len(muts) == 8, f"Expected 8 HGDP core-mut rows, got {len(muts)}")
    require({r["cluster_id"] for r in muts} == TARGET_HUBS, "Mismatch in HGDP core-mut target hubs")
    for r in muts:
        if int(r["n_strict_pairs"]) > 0:
            require(
                float(r["wgs_oh_median_strict"]) < float(r["wgs_oh_median_bg"]),
                f"Expected strict-carrier WGS OH below background on {r['cluster_id']}",
            )

    # 8. Stage 2 Gamma recombination bounds
    gam = read_tsv(OUT / "stage2_gamma_recombination_bounds.tsv")
    require(len(gam) == 24, f"Expected 24 Gamma rows (8 hubs x 3 arm sets), got {len(gam)}")
    require({r["cluster_id"] for r in gam} == TARGET_HUBS, "Mismatch in Gamma target hubs")

    # 9. Zero privacy/path leaks across tracked text files & zero banned certainty modifiers in docs
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or p.name == "verify.py" or "__pycache__" in p.parts:
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        m = PRIVACY_RE.search(txt)
        if m is not None:
            raise AssertionError(f"Privacy/path leak '{m.group(0)}' found in {p.relative_to(HERE)}")
        if p.name in ("README.md", "DESIGN.md"):
            mb = BANNED_CERTAINTY_RE.search(txt)
            if mb is not None:
                raise AssertionError(f"Banned certainty/booster term '{mb.group(0)}' found in {p.name}")

    print(
        "Study 22 verify.py PASSED: "
        f"{len(inputs)} input hashes, {len(segs)} Stage-1 segs ({n_euch} euch), {len(clusters)} clusters, "
        f"{len(sel_tags)}/{len(tags)} strict GEVA tag SNPs, {len(ages)} GEVA rows, "
        f"{len(reps)}/{len(reps)} exact SHA-256 repeats, {len(muts)} tiled WGS audits, {len(gam)} Gamma bounds, "
        "0 privacy/style leaks."
    )


if __name__ == "__main__":
    main()
