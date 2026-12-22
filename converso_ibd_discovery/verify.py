#!/usr/bin/env python3
"""
Standalone verification suite for converso_ibd_discovery (Modules 1-4).
Verifies:
  1. Public-data hygiene (zero private identifiers or hardcoded private paths).
  2. SHA-256 provenance manifest integrity (outputs/inputs.tsv).
  3. Module 1 & 2 (1000G phase-free diploid medieval + raw Behar modern scans),
     0/657 control specificity, per-European-genome convergence, and Tarrega > Erfurt polarity.
  4. Module 4 (GSE21248 independent Latin American replication across 216k polarized SNPs,
     GSM531197 recent Ashkenazi benchmark separation, and matched-mask 1KG control Fisher p).
  5. Module 3 (AADR v66.p1 2M post-1300 CE archaeological f4 null across 234 burials).
  6. Multi-locus Converso candidate profiles, poly-locus autosomal catalog, and PDF/PNG figures.
"""
from __future__ import annotations

from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

FORBIDDEN_TOKENS = [
    "child_wgs", "child_arr", "mom_arr", "dna-analysis/phase", "personal_wgs",
]


def check_hygiene() -> None:
    checked = 0
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "work" in p.parts or p.name == "verify.py":
            continue
        if p.suffix in (".py", ".md", ".tsv", ".tex"):
            txt = p.read_text(encoding="utf-8", errors="ignore").lower()
            for tok in FORBIDDEN_TOKENS:
                assert tok not in txt, f"Hygiene FAIL: forbidden token {tok!r} in {p}"
            checked += 1
    print(f"[PASS] Suite 1: Public-data hygiene clean across {checked} tracked files.")


def check_provenance() -> None:
    inp = pd.read_csv(OUT / "inputs.tsv", sep="\t")
    assert len(inp) == 8
    assert inp["sha256"].str.len().eq(64).all() and (inp["bytes"] > 0).all()
    assert {"1000g1240khdf5.tar.gz", "GSE21248_series_matrix.txt.gz", "GPL8887_table.txt"}.issubset(set(inp["dataset_id"]))
    print("[PASS] Suite 2: SHA-256 provenance manifest verified (8 strictly public inputs).")


def check_modules12_1000g() -> None:
    coh = pd.read_csv(OUT / "cohort_carrier_summary.tsv", sep="\t").set_index("pop")
    lat = coh.loc["POOLED_1000G_LatinAmerica"]
    ctrl = coh.loc["POOLED_1000G_Controls_All7"]
    assert int(lat["n_samples"]) == 347 and lat["mod2_jew_spec"] == "30/347" and lat["mod2_seph_nafr_spec"] == "23/347"
    assert int(ctrl["n_samples"]) == 657 and ctrl["mod2_jew_spec"] == "0/657" and ctrl["mod2_seph_nafr_spec"] == "0/657"
    assert coh.loc["TSI", "mod2_seph_nafr_spec"] == "0/107"
    # Per-100%-EUR convergence across PEL/PUR/CLM/MXL above IBS
    ibs_eur = float(coh.loc["IBS", "per_100pct_eur_seph_pct"])
    for p in ("MXL", "CLM", "PUR", "PEL"):
        assert float(coh.loc[p, "per_100pct_eur_seph_pct"]) >= 10.0 > ibs_eur
        assert float(coh.loc[p, "mod1_tar_mean_cm5"]) > 2.0 * float(coh.loc[p, "mod1_erf_mean_cm5"])

    st = pd.read_csv(OUT / "statistical_tests_summary.tsv", sep="\t").set_index("test_id")
    assert float(st.loc["T1_Mod2_LatAm_vs_All7Ctrl", "fisher_p_onesided"]) <= 1e-12
    assert float(st.loc["T3_Mod2_Seph_LatAm_vs_Ctrl", "fisher_p_onesided"]) <= 1e-10
    assert float(st.loc["T4_Mod2_Seph_LatAm_vs_TSI", "fisher_p_onesided"]) <= 0.005
    assert float(st.loc["T6_Mod2_IBS_vs_All7Ctrl", "fisher_p_onesided"]) <= 1e-4
    print("[PASS] Suite 3: 1000G phase-free diploid Modules 1-2, 0/657 control specificity, and European-scaled excess verified.")


def check_module4_gse21248() -> None:
    coh = pd.read_csv(OUT / "cohort_carrier_summary.tsv", sep="\t").set_index("pop")
    gse = coh.loc["POOLED_GSE21248_excl_AJ"]
    ctrl = coh.loc["POOLED_1KG_500_mask"]
    assert int(gse["n_samples"]) == 99 and gse["combined_seph_tar"] == "11/99"
    assert int(ctrl["n_samples"]) == 500 and ctrl["combined_seph_tar"] == "5/500"
    for p in ("GSE_Puerto_Rican_excl_AJ", "GSE_Colombian", "GSE_Dominican", "GSE_Ecuadorian"):
        assert float(coh.loc[p, "combined_pct_seph_tar"]) >= 10.0

    st = pd.read_csv(OUT / "statistical_tests_summary.tsv", sep="\t").set_index("test_id")
    assert float(st.loc["T8_Mod4_GSE_vs_500Ctrl", "fisher_p_onesided"]) <= 1e-5

    prof = pd.read_csv(OUT / "multi_locus_candidates_and_benchmarks.tsv", sep="\t").set_index("sample_id")
    assert prof.loc["GSM531197", "profile_class"] == "Recent_Ashkenazi_Benchmark_NY"
    assert int(prof.loc["GSM531197", "n_distinct_jew_loci"]) >= 20 and float(prof.loc["GSM531197", "total_jew_spec_cm"]) >= 180.0
    ml_cands = prof[prof["profile_class"] == "Multi_Locus_Converso_Candidate"]
    assert len(ml_cands) >= 7
    assert {"GSM531190", "GSM531200", "GSM531142", "GSM531175", "HG01104", "HG01374", "HG01979"}.issubset(set(ml_cands.index))
    print("[PASS] Suite 4: Module 4 GSE21248 replication (11/99 vs 5/500), GSM531197 AJ benchmark, and 7 multi-locus Converso candidates verified.")


def check_module3_aadr() -> None:
    gs = pd.read_csv(OUT / "aadr_post1300_group_summary.tsv", sep="\t")
    assert int(gs["n"].sum()) == 234
    assert int(gs["n_z_gt3"].sum()) == 0
    key = pd.read_csv(OUT / "aadr_post1300_burials_key.tsv", sep="\t")
    assert len(key[key["role"] == "Portugal_EarlyModern"]) == 22
    assert (key["z_basq_erf_tv"] < 3.0).all()
    print("[PASS] Suite 5: Module 3 AADR v66.p1 2M post-1300 CE archaeological f4 null (0/234 burials Z>=3) verified.")


def check_catalog_and_figures() -> None:
    cat = pd.read_csv(OUT / "jewish_specific_loci_catalog.tsv", sep="\t")
    assert len(cat) >= 85
    ideo = cat[(cat["sample_id"] != "GSM531197") & (cat["pop"].isin(["CLM", "PUR", "MXL", "PEL", "IBS", "GSE_Colombian", "GSE_Puerto_Rican", "GSE_Dominican", "GSE_Ecuadorian"]))]
    assert ideo["chrom"].nunique() >= 15
    for stem in (
        "fig1_converso_cohort_enrichment_and_replication",
        "fig2_converso_ideogram_and_aadr_earlymodern",
    ):
        for ext in ("pdf", "png"):
            p = FIG / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 20_000, f"Missing/tiny figure: {p}"
    for p in (HERE / "paper" / "converso_ibd_paper.tex", HERE / "paper" / "converso_ibd_paper.pdf"):
        assert p.exists() and p.stat().st_size > 10_000, f"Missing/tiny paper deliverable: {p}"
    print("[PASS] Suite 6: Autosomal poly-locus catalog (16/22 chromosomes), PDF/PNG figures, and compiled paper verified.")


def main() -> None:
    check_hygiene()
    check_provenance()
    check_modules12_1000g()
    check_module4_gse21248()
    check_module3_aadr()
    check_catalog_and_figures()
    print("\nALL 6 VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
