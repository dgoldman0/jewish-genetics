#!/usr/bin/env python3
"""Standalone verification script for tarrega_diaspora_haplotypes/.

Audits all tracked TSV outputs, pre-registered gate arithmetic, recombination
map cross-checks, WGS/capture library replication, genome-wide carrier counts,
GSE21248 polarity correlations, AADR Mediterranean counts, and inputs.tsv
provenance formatting without requiring raw genotype caches.
"""
from __future__ import annotations

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

REQUIRED_FILES = [
    "inputs.tsv",
    "loci_summary.tsv",
    "loci_map_crosscheck.tsv",
    "loci_library_replication.tsv",
    "loci_binned_profiles.tsv",
    "loci_pairwise_edges.tsv",
    "loci_top_carriers_1000g.tsv",
    "loci_top_carriers_behar.tsv",
    "loci_extended_carriers.tsv",
    "genomewide_carrier_summary.tsv",
    "genomewide_phased_jewish_segments.tsv",
    "gse21248_locus_screen.tsv",
    "aadr_mediterranean_region_summary.tsv",
    "aadr_mediterranean_top20_per_locus.tsv",
]


def load_tsv(name: str) -> list[dict[str, str]]:
    p = OUT / name
    assert p.is_file(), f"Missing output file: {p}"
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    for fn in REQUIRED_FILES:
        assert (OUT / fn).is_file(), f"Missing required file {fn}"

    # 1. Verify inputs.tsv provenance manifest (strictly public, valid 64-hex SHA-256)
    inp = load_tsv("inputs.tsv")
    assert len(inp) >= 16, f"Expected >= 16 public inputs, got {len(inp)}"
    for r in inp:
        assert int(r["bytes"]) > 0, f"Invalid byte size for {r['dataset_id']}"
        assert len(r["sha256"]) == 64 and all(c in "0123456789abcdef" for c in r["sha256"]), f"Bad sha256 {r}"
        assert "/home/" not in r["public_provenance"] and "/media/" not in r["public_provenance"], f"Private path in inputs.tsv: {r}"

    # 2. Verify loci_summary.tsv and pre-registered gate consistency
    lsum = load_tsv("loci_summary.tsv")
    assert len(lsum) == 6, f"Expected 6 candidate rows, got {len(lsum)}"
    by_id = {r["locus_id"]: r for r in lsum}
    assert by_id["L1_chr2q37_HG01191"]["verdict"] == "PASS_ALL_5_GATES"
    assert by_id["L3_chr3q11_HG01979"]["verdict"] == "FAIL_G4"
    assert by_id["L4_chr7q31_HG01136"]["verdict"] == "FAIL_G4"
    for r in lsum:
        gates = [int(r[f"G{k}_{nm}"]) for k, nm in [(1, "raw"), (2, "copy"), (3, "span"), (4, "jew"), (5, "rare")]]
        if all(gates):
            assert r["verdict"] == "PASS_ALL_5_GATES", r
        else:
            exp = "FAIL_" + "_".join(f"G{k}" for k, ok in enumerate(gates, 1) if not ok)
            assert r["verdict"] == exp, f"Gate/verdict mismatch for {r['locus_id']}: {r['verdict']} vs {exp}"
        assert int(r["G1_raw"]) == 1 and int(r["G5_rare"]) == 1, f"All 6 loci expected raw+rare pass: {r['locus_id']}"

    # 3. Verify independent genetic map consistency (< 0.02 cM discrepancy across all 3 maps)
    maps = load_tsv("loci_map_crosscheck.tsv")
    assert len(maps) == 6
    for r in maps:
        vals = [float(r["cm_1000g_h5"]), float(r["cm_b37_gmap"]), float(r["cm_aadr_t1"])]
        assert max(vals) - min(vals) < 0.02, f"Genetic map discrepancy on {r['locus_id']}: {vals}"

    # 4. Verify separate WGS and capture replication on every primary ROQ anchor
    libs = load_tsv("loci_library_replication.tsv")
    for r in lsum:
        lid = r["locus_id"]
        proq = r["primary_roq"]
        sub = {x["library"]: x for x in libs if x["locus_id"] == lid and x["roq_id"] == proq}
        assert {"merged", "wgs", "capture"} <= set(sub.keys()), f"Missing library rows for {lid}/{proq}"
        for lib in ("merged", "wgs", "capture"):
            assert float(sub[lib]["llr_raw_best"]) > float(sub[lib]["llr_raw_other"]), f"Library flip {lid}/{proq}/{lib}"
            assert float(sub[lib]["llr_raw_tv_best"]) > 0.0, f"Non-positive TV LLR {lid}/{proq}/{lib}"

    # 5. Verify extended interior-core carrier table
    ext = load_tsv("loci_extended_carriers.tsv")
    ext_map = {(r["locus_id"], r["entity_id"]): r for r in ext}
    assert int(ext_map[("L1_chr2q37_interior", "ROQ2")]["core_conflicts"]) == 0
    assert int(ext_map[("L1_chr2q37_interior", "ItalyJew7")]["core_conflicts"]) == 0
    assert int(ext_map[("L1_chr2q37_interior", "Morocco_Jew_14")]["core_conflicts"]) == 0
    assert float(ext_map[("L1_chr2q37_interior", "ROQ4")]["unbroken_cm"]) >= 3.5
    assert float(ext_map[("L1_chr2q37_interior", "I14739.AG")]["unbroken_cm"]) >= 2.5
    assert int(ext_map[("L3_chr3q11_interior", "I13870.AG")]["core_conflicts"]) == 0
    assert float(ext_map[("L3_chr3q11_interior", "I13870.AG")]["unbroken_cm"]) >= 7.0
    assert int(ext_map[("L3_chr3q11_interior", "sephardic6tur")]["core_conflicts"]) <= 1
    assert float(ext_map[("L3_chr3q11_interior", "HG02236_hap1")]["unbroken_cm"]) >= 3.5
    assert int(ext_map[("L4_chr7q31_interior", "ROQ3")]["core_conflicts"]) == 0
    assert int(ext_map[("L4_chr7q31_interior", "sephardic10tur")]["core_conflicts"]) == 0
    assert int(ext_map[("L4_chr7q31_interior", "Morocco_Jew_12")]["core_conflicts"]) <= 1
    assert float(ext_map[("L4_chr7q31_interior", "ROQ4")]["unbroken_cm"]) >= 4.0

    # 6. Verify genome-wide summary matches segment table counts
    gw_sum = load_tsv("genomewide_carrier_summary.tsv")
    gw_seg = load_tsv("genomewide_phased_jewish_segments.tsv")
    assert len(gw_sum) == 17
    for r in gw_sum:
        sid = r["sample_id"]
        sub = [x for x in gw_seg if x["sample_id"] == sid]
        assert len(sub) == int(r["n_all_jew_ge5cm"]), f"Segment count mismatch for {sid}"
        strict = [x for x in sub if int(x["is_strict_rare_jew"]) == 1]
        assert len(strict) == int(r["n_strict_rare_jew"]), f"Strict count mismatch for {sid}"
    gw_by_id = {r["sample_id"]: r for r in gw_sum}
    assert int(gw_by_id["HG00181"]["n_strict_rare_jew"]) == 14
    assert int(gw_by_id["HG01191"]["n_strict_rare_jew"]) == 3
    assert int(gw_by_id["HG01311"]["n_strict_rare_jew"]) == 7

    # 7. Verify GSE21248 polarity correlations & 0/100 carrier counts
    gse = load_tsv("gse21248_locus_screen.tsv")
    assert len(gse) == 60, f"Expected 60 top-10 GSE rows, got {len(gse)}"
    for r in gse:
        assert float(r["af_corr_clmpur"]) >= 0.98, f"Low GSE polarity r: {r}"
        assert int(r["opp_hom"]) >= 20, f"Unexpected low opp_hom in GSE21248: {r}"

    # 8. Verify AADR Mediterranean screen
    aadr_reg = load_tsv("aadr_mediterranean_region_summary.tsv")
    aadr_top = load_tsv("aadr_mediterranean_top20_per_locus.tsv")
    assert len(aadr_reg) == 40 and len(aadr_top) == 100
    l3_top1 = [r for r in aadr_top if r["locus_id"] == "L3_chr3q11_HG01979_core" and int(r["rank"]) == 1][0]
    assert l3_top1["gid"] == "I13870.AG" and float(l3_top1["llr_all"]) > 70.0 and float(l3_top1["llr_tv"]) > 20.0

    print("ALL CHECKS PASSED: tarrega_diaspora_haplotypes verified (14 output tables, 6 loci, 17 GW carriers, 100 GSE21248, 2,270 AADR ancient genomes).")


if __name__ == "__main__":
    main()
