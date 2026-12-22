#!/usr/bin/env python3
"""Standalone offline verifier for mediterranean_diaspora_sweep."""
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
    assert len(inputs) == 13, f"Expected 13 public inputs, got {len(inputs)}"
    for r in inputs:
        assert len(r["sha256"]) == 64 and int(r["size_bytes"]) > 0
        assert not Path(r["source"]).is_absolute() and "/home/" not in r["source"]

    roster = load_tsv("mediterranean_roster.tsv")
    assert len(roster) == 681, f"Expected 681 Mediterranean burials, got {len(roster)}"

    reg = {r["region"]: r for r in load_tsv("pillar1_region_summary.tsv")}
    assert len(reg) == 5
    assert sum(int(r["n_burials"]) for r in reg.values()) == 681
    assert sum(int(r["loci_verified_enriched"]) for r in reg.values()) == 0
    assert float(reg["Anatolia_Aegean"]["agg_fisher_p"]) < 1e-3

    bench = load_tsv("pillar1_medieval_benchmark.tsv")
    assert len(bench) == 50
    assert sum(int(r["gh_segs_ge20"]) for r in bench) > 2000
    assert sum(int(r["eur_segs_ge20"]) for r in bench) == 0

    audit = load_tsv("behar_aj_ibd_audit.tsv")
    assert len(audit) == 1774, f"Expected 1,774 Behar/Tartu audited rows, got {len(audit)}"
    by_id = {r["orig_id"]: r for r in audit}
    assert by_id["TunisiaJew6074"]["audit_flag"] == "non_aj_jew_admixed_ge10cM"
    assert by_id["HGDP00520"]["audit_flag"] == "nonjew_aj_admixed_ge2cM"
    assert by_id["HGDP00521"]["audit_flag"] == "nonjew_aj_admixed_ge2cM"
    assert by_id["Croatia_Cro198"]["audit_flag"] == "nonjew_aj_admixed_ge2cM"
    for fid in ("FranceJewF38", "FranceJewF39", "FranceJewF48", "FranceJewF50", "FranceJewF58", "FranceJewF59"):
        assert by_id[fid]["audit_flag"] == "ashkenazi_french_cohort" and float(by_id[fid]["mean_cm_per_aj"]) > 25.0

    grc = load_tsv("behar_grc_classification.tsv")
    assert len(grc) == 43, f"Expected 43 GRC plate classifications, got {len(grc)}"
    grc_by_id = {r["orig_id"]: r for r in grc}
    assert grc_by_id["GRC12118117"]["top1_ibd_pop"] == "FranceJewF" and float(grc_by_id["GRC12118117"]["mean_cm_per_aj"]) > 25.0
    assert grc_by_id["GRC12118105"]["top1_ibd_pop"] == "Druze" and float(grc_by_id["GRC12118105"]["top1_sum_cm"]) > 4000.0

    branches = {r["fine_pop"]: r for r in load_tsv("pillar3_branch_summary.tsv")}
    top4 = [r["fine_pop"] for r in load_tsv("pillar3_branch_summary.tsv")[:4]]
    assert set(top4) == {"FranceJewF", "Ashkenazy_Jews", "ItalyJew", "Sephardic_Jews"}, f"Unexpected top4 branches: {top4}"
    assert int(branches["Yoruba"]["clean_tv_ibs0_hits"]) == 0
    assert int(branches["BiakaPygmy"]["clean_tv_ibs0_hits"]) == 0
    assert int(branches["Mandenka"]["clean_tv_ibs0_hits"]) == 0

    assert (FIG / "mediterranean_diaspora_sweep.png").is_file() and (FIG / "mediterranean_diaspora_sweep.png").stat().st_size > 20000
    assert (FIG / "mediterranean_diaspora_sweep.pdf").is_file() and (FIG / "mediterranean_diaspora_sweep.pdf").stat().st_size > 10000

    print(f"PASS mediterranean_diaspora_sweep verify: 681 Med burials, 50 benchmarks, 1,774 Behar audited, 43 GRC decoded, {len(load_tsv('pillar3_diaspora_bridges.tsv'))} bridge records.")


if __name__ == "__main__":
    main()
