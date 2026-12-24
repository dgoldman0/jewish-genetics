#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/10_afro_med_ancient_origins."""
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
    "exp1_pockets_founder_archaic.tsv",
    "exp2_medieval_jewish_pockets.tsv",
    "exp2b_medieval_cross_site_sharing.tsv",
    "exp3_khazar3_diaspora_pockets.tsv",
    "exp3_khazar3_diaspora_summary.tsv",
    "exp3b_khazar3_med_hap_matches.tsv",
    "exp4_ancient_corridor_summary.tsv",
    "exp4_ancient_top_carriers.tsv",
    "exp4b_founder_source_affinity.tsv",
    "exp4b_founder_top_matches.tsv",
    "exp5_chr3p21_subblock_ancient.tsv",
    "exp5_r70_affinity.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"/home/[a-z0-9_.-]+/", re.I),
    re.compile(r"/Users/[a-z0-9_.-]+/", re.I),
    re.compile(r"/media/[a-z0-9_.-]+/", re.I),
    re.compile(r"/mnt/[a-z0-9_.-]+/", re.I),
    re.compile(r"\b(child_wgs|child_arr|mom_arr|dna-analysis|dna-phase8)\b", re.I),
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
    assert len(inputs) == 25, f"Expected 25 public inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute()

    # 2. Validation gates
    gates = {r["gate"]: r for r in load_tsv("validation_gates.tsv")}
    assert len(gates) == 3, f"Expected 3 validation gates, got {len(gates)}"
    for gname, rec in gates.items():
        assert rec["status"] == "PASS", f"Validation gate failed: {gname} -> {rec}"

    # 3. Experiment 1: 20 pockets, zero Neanderthal excess, human-derived African carriage
    e1 = {r["pocket"]: r for r in load_tsv("exp1_pockets_founder_archaic.tsv")}
    assert len(e1) == 20, f"Expected 20 pockets, got {len(e1)}"
    for pid, r in e1.items():
        assert float(r["nean_excess_over_chimp"]) < 0.05, f"Unexpected Nean excess in {pid}"
        assert int(r["strict_derived_snps"]) >= 25
        assert float(r["gh_car_der_hits_mean"]) >= 1.0 and float(r["gh_non_der_hits_mean"]) == 0.0

    # 4. Experiment 2 & 2b: 5 core-verified medieval founder pockets + Norwich/Tarrega/Erfurt cross-site identity
    e2 = load_tsv("exp2_medieval_jewish_pockets.tsv")
    core_pockets = sorted({r["pocket"] for r in e2 if int(r["core_founder_match"]) == 1})
    assert core_pockets == ["P02", "P04", "P07", "P08", "P14"], f"Unexpected core pockets: {core_pockets}"
    e2b = {(r["pocket"], r["sample_a"], r["sample_b"]): r for r in load_tsv("exp2b_medieval_cross_site_sharing.tsv")}
    assert float(e2b[("P08", "I14737.AG(h1)", "ROQ2(h0)")]["best_2mb_match"]) == 1.0
    assert float(e2b[("P14", "I13865.AG(h0)", "SB605.SG(h0)")]["best_2mb_match"]) >= 0.995

    # 5. Experiment 3 & 3b: pan-Jewish diaspora elevation over NonJew_Europe + Turkish Sephardi P08 match
    e3s = {r["diaspora_group"]: r for r in load_tsv("exp3_khazar3_diaspora_summary.tsv")}
    eur_der = float(e3s["NonJew_Europe"]["pooled_strict_der_rate"])
    for jg in ("Jew_Ashkenazi", "Jew_Italian", "Jew_Sephardi_West", "Jew_NorthAfrican", "Jew_Mizrahi_Mesopotamian", "Jew_Yemenite"):
        assert float(e3s[jg]["pooled_strict_der_rate"]) > 3.5 * eur_der, f"{jg} not >3.5x NonJew_Europe"
    e3b = load_tsv("exp3b_khazar3_med_hap_matches.tsv")
    assert any(r["pocket"] == "P08" and r["kh_iid"] == "sephardic6tur" and int(r["kh_oh_count"]) == 0 for r in e3b)

    # 6. Experiment 4 & 4b: Medieval_Jewish above non-African ancient Eurasian corridors + P02/P08 modern source matches
    e4c = load_tsv("exp4_ancient_corridor_summary.tsv")
    med_draws = [float(r["mean_draw_all"]) for r in e4c if r["corridor"] == "Medieval_Jewish"]
    eur_draws = [float(r["mean_draw_all"]) for r in e4c if r["corridor"] == "Central_North_East_Europe"]
    assert sum(med_draws) / len(med_draws) > 2.5 * (sum(eur_draws) / len(eur_draws))
    e4b_m = load_tsv("exp4b_founder_top_matches.tsv")
    assert any(r["pocket"] == "P02" and r["genetic_id"] == "HG02861.DG" and float(r["core_mis_ratio"]) < 0.10 for r in e4b_m)
    assert any(r["pocket"] == "P08" and r["genetic_id"] == "HG02236.DG" and float(r["core_mis_ratio"]) == 0.0 for r in e4b_m)

    # 7. Experiment 5: chr3p21.31 I22852.AG #1 on ROQ13 49-52Mb + R70.SG clade affinity
    e5 = [r for r in load_tsv("exp5_chr3p21_subblock_ancient.tsv") if r["subblock"] == "ROQ13_49_52Mb"]
    assert e5[0]["genetic_id"] == "I22852.AG" and float(e5[0]["roq13_car_mis_ratio"]) < 0.50
    r70 = {r["reference"]: r for r in load_tsv("exp5_r70_affinity.tsv")}
    assert float(r70["HGDP00672.DG_Sardinian"]["clade_match_frac"]) == 1.0
    assert float(r70["I22852.AG_Tunisia_3914BCE"]["clade_match_frac"]) >= 0.80
    assert float(r70["KPN015.AG_Denmark_1050CE"]["clade_match_frac"]) == 0.0

    # 8. Figures and public-only hygiene
    png = FIG / "afro_med_ancient_origins.png"
    pdf = FIG / "afro_med_ancient_origins.pdf"
    assert png.is_file() and png.stat().st_size > 50_000
    assert pdf.is_file() and pdf.stat().st_size > 20_000
    n_hygiene = check_public_hygiene()

    print(
        f"PASS 10_afro_med_ancient_origins verify: 3/3 gates, 25 public inputs, 14 TSVs, "
        f"5 medieval founder pockets (Norwich/Tarrega/Erfurt), 2 figures, {n_hygiene} files clean of private markers."
    )


if __name__ == "__main__":
    main()
