#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/09_afro_mediterranean_haplotypes."""
from __future__ import annotations

import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

EXPECTED_TSVS = [
    "inputs.tsv",
    "validation_gates.tsv",
    "exp_a_genome_enrichment.tsv",
    "exp_a_top_loci_22chr.tsv",
    "exp_b_diaspora_ibs0_summary.tsv",
    "exp_b_top_ibs0_individuals.tsv",
    "exp_b_chr3_afrenrich_gh272_vs_eur.tsv",
    "exp_c_tile_polarity_archaic.tsv",
    "exp_d_hgdp_controls.tsv",
    "exp_d_region_summary.tsv",
    "exp_d_panel19_summary.tsv",
    "exp_d_network19_top50.tsv",
    "exp_d_ancient_global_carriers.tsv",
    "exp_d_medieval_jewish_phased.tsv",
    "exp_d_roq13_public_comparison.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"/home/[a-z0-9_.-]+/", re.I),
    re.compile(r"/Users/[a-z0-9_.-]+/", re.I),
    re.compile(r"/media/[a-z0-9_.-]+/", re.I),
    re.compile(r"/mnt/[a-z0-9_.-]+/", re.I),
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

    # 1. Public input provenance manifest
    inputs = load_tsv("inputs.tsv")
    assert len(inputs) == 20, f"Expected 20 public inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute() and "/home/" not in r["source"]

    # 2. Validation gates
    gates = {r["gate"]: r for r in load_tsv("validation_gates.tsv")}
    assert len(gates) == 4, f"Expected 4 validation gates, got {len(gates)}"
    for gname, rec in gates.items():
        assert rec["status"] == "PASS", f"Validation gate failed: {gname} -> {rec}"

    # 3. Experiment A genome-wide enrichment
    exp_a = {r["metric"]: r for r in load_tsv("exp_a_genome_enrichment.tsv")}
    assert int(exp_a["n_afr_enriched_eur_rare_snps"]["gh_272"]) == 5019
    assert int(exp_a["n_afr_enriched_eur_rare_tv"]["gh_272"]) == 968
    assert float(exp_a["mean_afr_allele_rate_all"]["gh_272"]) > 0.010
    assert float(exp_a["mean_afr_allele_rate_all"]["eur_1kg_all"]) < 0.0035
    assert float(exp_a["mean_afr_allele_rate_all"]["mwu_p"]) < 1e-40
    assert float(exp_a["mean_afr_allele_rate_tv"]["mwu_p"]) < 1e-40
    assert float(exp_a["gh272_vs_tsi_all_p"]["mwu_p"]) < 1e-25
    assert int(exp_a["distinct_4mb_pockets_ge4"]["gh_272"]) >= 200
    loci = load_tsv("exp_a_top_loci_22chr.tsv")
    assert len(loci) == 50
    assert max(int(r["gh272_carriers_ge4"]) for r in loci) >= 25

    # 4. Experiment B array-complete IBS0 vs HGDP00672.DG + chr3 AFR05 burden
    ibs0 = {(r["cohort"], r["population"]): r for r in load_tsv("exp_b_diaspora_ibs0_summary.tsv")}
    sard = ibs0[("Behar_khazar3", "Sardinian")]
    assert int(sard["n_intact_46_52_oh_le1p5pct"]) == 1 and int(sard["min_oh_46_52"]) == 0
    gh = ibs0[("GH_272", "Ashkenazi_GH272")]
    assert int(gh["n_samples"]) == 272 and int(gh["n_intact_46_52_oh_le1p5pct"]) == 0
    assert float(gh["ub95_intact_46_52_pct"]) <= 1.20
    bray = ibs0[("Bray_467", "Ashkenazi_Bray467")]
    assert int(bray["n_samples"]) == 467 and int(bray["n_intact_46_52_oh_le1p5pct"]) == 0
    assert float(bray["ub95_intact_46_52_pct"]) <= 0.70

    top_ibs0 = load_tsv("exp_b_top_ibs0_individuals.tsv")
    assert top_ibs0[0]["sample_id"] == "HGDP00672" and int(top_ibs0[0]["oh_46_52"]) == 0

    c3_b = {r["cohort"]: r for r in load_tsv("exp_b_chr3_afrenrich_gh272_vs_eur.tsv") if r["row_type"] == "cohort_summary"}
    assert float(c3_b["GH_272"]["afr05_allele_rate"]) > float(c3_b["1000G_EUR"]["afr05_allele_rate"])
    assert float(c3_b["GH_272"]["mwu_p_vs_eur"]) < 0.05

    # 5. Experiment C 1-Mb archaic polarity across chr3:44-53 Mb
    tiles = {int(r["mb_start"]): r for r in load_tsv("exp_c_tile_polarity_archaic.tsv")}
    assert len(tiles) == 9
    for mb in range(44, 53):
        assert float(tiles[mb]["sardinian_hgdp00672_het_rate"]) == 0.0
    for mb in (46, 47, 48, 49, 50):
        for col in ("altai_nean", "tianyuan", "ust_ishim", "taforalt"):
            assert float(tiles[mb][col]) == 0.0, f"Expected 0.0 archaic fraction in {mb}-{mb+1}Mb {col}"
    assert float(tiles[44]["chimp"]) >= 0.30 and float(tiles[52]["altai_nean"]) >= 0.50

    # 6. Experiment D HGDP anchors, 19-panel network, ancient global, and 35 phased medieval Jews
    hgdp = {r["sample"]: r for r in load_tsv("exp_d_hgdp_controls.tsv")}
    assert len(hgdp) == 4 and all(r["status"] == "PASS" for r in hgdp.values())
    assert float(hgdp["HGDP00672.DG"]["sard_core_draw_frac"]) == 1.0

    p19 = load_tsv("exp_d_panel19_summary.tsv")
    assert len(p19) == 19
    assert sum(int(r["n_full_44_52"]) + int(r["n_core_46_52"]) for r in p19) == 0

    anc = {r["genetic_id"]: r for r in load_tsv("exp_d_ancient_global_carriers.tsv")}
    assert "I22852.AG" in anc and float(anc["I22852.AG"]["draw_frac_core"]) >= 0.35

    med = load_tsv("exp_d_medieval_jewish_phased.tsv")
    assert len(med) == 35 and med[0]["sample"] == "ROQ13"
    roq_tiles = {int(r["mb_start"]): r for r in load_tsv("exp_d_roq13_public_comparison.tsv")}
    assert float(roq_tiles[49]["eq_sardinian_hgdp00672"]) == 1.0 and int(roq_tiles[49]["n_sard_hom_snps"]) >= 160
    assert float(roq_tiles[50]["eq_tunisia_4000bce_i22852"]) >= 0.95
    assert roq_tiles[51]["roq13_clade_diag_hits"] == "11/13"

    # 7. Figures and public-only hygiene
    png = FIG / "afro_med_haplotypes.png"
    pdf = FIG / "afro_med_haplotypes.pdf"
    assert png.is_file() and png.stat().st_size > 50_000
    assert pdf.is_file() and pdf.stat().st_size > 20_000
    n_hygiene = check_public_hygiene()

    print(
        f"PASS 09_afro_mediterranean_haplotypes verify: 4/4 gates, 20 public inputs, 15 TSVs, "
        f"19 panels, 35 medieval phased genomes, 2 figures, {n_hygiene} files clean of private markers."
    )


if __name__ == "__main__":
    main()
