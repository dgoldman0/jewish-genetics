#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/08_silk_road_af_calibration."""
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
    assert len(inputs) == 9, f"Expected 9 public inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute() and "/home/" not in r["source"]

    roster = load_tsv("ancient_roster.tsv")
    assert len(roster) == 300, f"Expected 300 stratified ancient comparators, got {len(roster)}"

    mod = load_tsv("window_summary_modern.tsv")
    assert len(mod) == 372, f"Expected 372 modern rows (272 GH + 100 1KG), got {len(mod)}"

    enrich = {(r["comparison"], r["metric"]): r for r in load_tsv("group_enrichment.tsv")}
    r_g10 = enrich[("GH_272_vs_1KG_CEU_TSI", "windows_ge10_all")]
    assert float(r_g10["frac_gt0_a"]) > 0.50 and float(r_g10["frac_gt0_b"]) < 0.05
    assert float(r_g10["mwu_p_greater"]) < 1e-15
    r_tv = enrich[("GH_272_vs_1KG_CEU_TSI", "windows_ge5_tv")]
    assert float(r_tv["mwu_p_greater"]) < 1e-10
    r_erf = enrich[("Erfurt_EU_vs_Erfurt_ME_ge300k", "windows_ge10_full")]
    assert float(r_erf["mean_a"]) > float(r_erf["mean_b"]) and float(r_erf["mwu_p_greater"]) < 0.05

    summ = {(r["focal_group"], r["anc_stratum"]): r for r in load_tsv("af_inflation_summary.tsv")}
    for st in ("Americas_NegCtrl", "EastSEAsia_NegCtrl", "Xiongnu_Steppe"):
        row = summ[("GH_Top25_EAS", st)]
        assert int(row["n_hits_eur_ge18"]) >= 50
        assert float(row["collapse_frac"]) >= 0.90, f"Unexpected collapse_frac for {st}: {row}"
    row_av = summ[("GH_Top25_EAS", "Avar_Steppe")]
    assert float(row_av["collapse_frac"]) >= 0.80

    # Erfurt-EU vs Erfurt-ME out-of-region contrast
    assert int(summ[("Erfurt_EU_Top10", "Americas_NegCtrl")]["n_hits_eur_ge18"]) >= 8
    assert int(summ[("Erfurt_ME_Top10", "Americas_NegCtrl")]["n_hits_eur_ge18"]) == 0
    assert int(summ[("Erfurt_ME_Top10", "EastSEAsia_NegCtrl")]["n_hits_eur_ge18"]) == 0

    # Positive control specificity: 0/250 genuine medieval-modern Jewish IBD hits >= +10 EAS window
    pos = load_tsv("positive_control_segments.tsv")
    assert len(pos) >= 200
    n_eas10 = sum(1 for r in pos if float(r["focal_eas_win_llr"]) >= 10.0)
    assert n_eas10 == 0, f"Expected 0 genuine medieval Jewish segments in EAS>=10 windows, got {n_eas10}"

    assert (FIG / "silk_road_af_calibration.png").is_file() and (FIG / "silk_road_af_calibration.png").stat().st_size > 20000
    assert (FIG / "silk_road_af_calibration.pdf").is_file() and (FIG / "silk_road_af_calibration.pdf").stat().st_size > 10000

    print(f"PASS 08_silk_road_af_calibration verify: 372 modern, 300 ancient, {len(load_tsv('af_inflation_segments.tsv'))} AF-inflation segs, {len(pos)} positive controls.")


if __name__ == "__main__":
    main()
