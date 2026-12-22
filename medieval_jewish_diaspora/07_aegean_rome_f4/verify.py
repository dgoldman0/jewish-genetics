#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/07_aegean_rome_f4."""
from __future__ import annotations

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def load_tsv(name: str) -> list[dict]:
    path = OUT / name
    assert path.is_file(), f"Missing output table: {path}"
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    inputs = load_tsv("inputs.tsv")
    assert len(inputs) == 11, f"Expected 11 public input records, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute() and "/home/" not in r["source"]

    qc = {r["check"]: float(r["pearson_r"]) for r in load_tsv("allele_qc.tsv")}
    assert qc["Behar_Sardinian_vs_AADR_Sardinian"] > 0.99
    assert qc["Behar_Han_vs_AADR_Han"] > 0.99
    assert qc["Behar_Palestinian_vs_AADR_Palestinian"] > 0.99
    assert qc["GH_272_vs_af_eur"] > 0.97

    roster = load_tsv("roster.tsv")
    assert len(roster) > 400
    groups = {r["group"] for r in roster}
    for req in ("Italy_Imperial_Rome", "Anatolia_ImperialRoman", "Anatolia_ImperialRoman_noCedit",
                "Anatolia_West_Aegean_RomanByz", "Anatolia_SE_Mesopotamia", "Aegean_Classical_Greek",
                "Erfurt_ME", "Erfurt_EU", "Norwich_1190"):
        assert req in groups, f"Missing group {req}"

    core = load_tsv("f4_core.tsv")
    by_k = {(r["outgroup"], r["target"], r["ref_y"], r["ref_z"]): r for r in core}

    # Check pooled Cedit-driven spike and its collapse upon excluding Cedit (I4529, I4531)
    r_pool = by_k[("Han", "Erfurt_ME", "Anatolia_ImperialRoman", "Italy_Imperial_Rome")]
    r_noced = by_k[("Han", "Erfurt_ME", "Anatolia_ImperialRoman_noCedit", "Italy_Imperial_Rome")]
    assert float(r_pool["z_all"]) > 8.0 and float(r_pool["z_tv"]) > 5.0
    assert abs(float(r_noced["z_all"])) < 2.0 and abs(float(r_noced["z_tv"])) < 2.0

    # Check West Aegean / Classical Greek equivalence with Imperial Rome on GH_272 & Erfurt_ME
    for target in ("Erfurt_ME", "GH_272", "Behar_ItalyJew"):
        r_cg = by_k[("Han", target, "Aegean_Classical_Greek", "Italy_Imperial_Rome")]
        assert abs(float(r_cg["z_tv"])) < 2.0, f"Unexpected Classical Greek TV Z for {target}: {r_cg}"
        r_wa = by_k[("Han", target, "Anatolia_West_Aegean_RomanByz", "Italy_Imperial_Rome")]
        assert abs(float(r_wa["z_tv"])) < 2.5, f"Unexpected West Aegean TV Z for {target}: {r_wa}"

    # Check Cedit outlier individuals in per-individual diagnostic
    inds = {r["master_id"]: r for r in load_tsv("f4_anatolia_individuals.tsv")}
    assert float(inds["I4529"]["han_aff_z_all"]) > 8.0
    assert float(inds["I4531"]["han_aff_z_all"]) > 8.0

    # Check controls table (Slavic shift in modern Greece, paired assay controls)
    ctrls = load_tsv("f4_controls.tsv")
    slav = [r for r in ctrls if r["control_type"] == "slavic_control" and r["Y"] == "PreSlavic_Aegean_Anatolia_Pool"][0]
    assert float(slav["z_all"]) > 6.0 and float(slav["z_tv"]) > 4.0
    pair_tests = [r for r in ctrls if r["control_type"] == "assay_pair_test"]
    assert len(pair_tests) == 7
    assert all(abs(float(r["z_all"])) < 2.0 and abs(float(r["z_tv"])) < 2.0 for r in pair_tests)

    # Check LOO table
    loo = load_tsv("f4_loo_leverage.tsv")
    assert len(loo) > 100
    i4529_loo = [r for r in loo if r["dropped_group"] == "Anatolia_ImperialRoman" and r["dropped_id"] == "I4529.SG"][0]
    assert float(i4529_loo["z_all"]) < 3.5

    # Check figures exist
    assert (FIG / "aegean_rome_f4.png").is_file() and (FIG / "aegean_rome_f4.png").stat().st_size > 20000
    assert (FIG / "aegean_rome_f4.pdf").is_file() and (FIG / "aegean_rome_f4.pdf").stat().st_size > 10000

    print(f"PASS 07_aegean_rome_f4 verify: {len(core)} core f4 rows, {len(ctrls)} controls, {len(loo)} LOO rows, {len(inds)} Anatolian individuals.")


if __name__ == "__main__":
    main()
