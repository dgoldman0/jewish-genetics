#!/usr/bin/env python3
"""Standalone offline verifier for medieval_jewish_diaspora/12_maghrebi_african_corridors."""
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
    "exp1a_rarepair_corridor_census.tsv",
    "exp1a_medieval_rarepair_hits.tsv",
    "exp1b_transversion_panel_census.tsv",
    "exp1b_cemetery_stratum_rates.tsv",
    "exp1b_individual_corridor_profile.tsv",
    "exp1c_cold_genomewide_pockets.tsv",
    "exp2a_multicopy_clusters.tsv",
    "exp2a_pairwise_raw_tv.tsv",
    "exp2b_phase_review.tsv",
    "exp2b_raw_tv_diagnostics.tsv",
]

FORBIDDEN_PATTERNS = [
    re.compile(r"/home/[a-z0-9_.-]+/", re.I),
    re.compile(r"/Users/[a-z0-9_.-]+/", re.I),
    re.compile(r"/media/[a-z0-9_.-]+/", re.I),
    re.compile(r"/mnt/[a-z0-9_.-]+/", re.I),
    re.compile(r"\b(geekom|child_wgs|child_arr|mom_arr|dna-analysis|dna-phase8)\b", re.I),
]

RATIFIED_ATLAS_SHA = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
BUNDLE_MANIFEST_SHA = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"


def load_tsv(name: str) -> list[dict[str, str]]:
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

    # Ensure no stray temporary files exist in outputs/
    actual_out_files = sorted(p.name for p in OUT.iterdir() if p.is_file())
    assert actual_out_files == sorted(EXPECTED_TSVS), f"Unexpected files in outputs/: {actual_out_files}"

    # 1. Public input provenance manifest & ratified atlas-catalog digest
    inputs = {r["name"]: r for r in load_tsv("inputs.tsv")}
    assert len(inputs) == 21, f"Expected 21 input provenance entries, got {len(inputs)}"
    assert inputs["atlas-catalog/manifest.json"]["sha256"] == RATIFIED_ATLAS_SHA
    assert inputs["merged_45panel_tarrega/merge_manifest.tsv"]["sha256"] == BUNDLE_MANIFEST_SHA
    assert "pa=0.1.0" in inputs["software_versions"]["sha256"]
    assert "gk=0.2.6" in inputs["software_versions"]["sha256"]
    for nm, r in inputs.items():
        assert not Path(r["source"]).is_absolute(), f"Absolute path in inputs.tsv source: {nm}"
        if nm != "software_versions":
            assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0, f"Bad digest/bytes for {nm}"

    # 2. Five pre-registered validation gates
    gates = {r["gate"]: r for r in load_tsv("validation_gates.tsv")}
    assert len(gates) == 5, f"Expected 5 validation gates, got {len(gates)}"
    for gname, rec in gates.items():
        assert rec["status"] == "PASS", f"Validation gate failed: {gname} -> {rec}"
    assert "pa=0.1.0" in gates["Gate0a_RatifiedAtlas_Verify"]["observed"]
    assert "manifest=91f503e7c065" in gates["Gate0a_RatifiedAtlas_Verify"]["observed"]
    assert "0/2630400 mismatches" in gates["Gate0e_RarePair_ProjectionsParity"]["observed"]

    # 3. Module 1A: ratified atlas rare_pair census across 5 sensitivity tracks
    e1a = {(r["track"], r["corridor_tag"]): r for r in load_tsv("exp1a_rarepair_corridor_census.tsv")}
    assert len(e1a) == 25, f"Expected 25 track x corridor rows, got {len(e1a)}"
    assert int(e1a[("all_vertices", "MAGHREB_SPEC")]["mj_hits"]) == 13
    assert float(e1a[("all_vertices", "MAGHREB_SPEC")]["fisher_p_vs_Med_NW_EUR_Null"]) < 0.01
    assert float(e1a[("unique_4mb_loci", "MAGHREB_SPEC")]["fisher_p_vs_Med_NW_EUR_Null"]) < 0.005
    assert float(e1a[("excl_chr16p11_SB676", "SSA_BROAD")]["fisher_p_vs_Med_NW_EUR_Null"]) < 1e-6
    assert float(e1a[("AG_TW_capture_only", "SSA_BROAD")]["fisher_p_vs_Med_NW_EUR_Null"]) < 1e-6
    assert float(e1a[("AG_TW_capture_only", "SSA_BROAD")]["fisher_p_vs_Roman_Italy"]) < 0.05
    assert float(e1a[("non_neanderthal", "SSA_BROAD")]["fisher_p_vs_Med_NW_EUR_Null"]) < 1e-10
    hits = load_tsv("exp1a_medieval_rarepair_hits.tsv")
    assert len(hits) == 197, f"Expected 197 carried medieval rare_pair hits, got {len(hits)}"

    # 4. Module 1B: orthogonal transversion panels & strict non-Maghrebi SSA orthogonality
    e1b_panels = {r["panel"]: r for r in load_tsv("exp1b_transversion_panel_census.tsv")}
    assert len(e1b_panels) == 7
    for ssa_p in ("TV_SSA_WCS_Der", "TV_SSA_East_Nubia_Der", "TV_SSA_Broad_Der"):
        assert float(e1b_panels[ssa_p]["mean_Maghreb_Core"]) == 0.0
        assert float(e1b_panels[ssa_p]["mean_Chimp"]) == 0.0
        assert float(e1b_panels[ssa_p]["mean_Altai"]) == 0.0
        assert float(e1b_panels[ssa_p]["mean_Vindija"]) == 0.0

    e1b = {(r["panel"], r["group"]): r for r in load_tsv("exp1b_cemetery_stratum_rates.tsv")}
    # Indigenous Maghrebi elevated in All43 and stronger in AG/TW capture-only
    assert float(e1b[("TV_Maghreb_Indig_5x", "Medieval_Jewish_All43")]["ratio_vs_NW_Null"]) > 3.5
    assert float(e1b[("TV_Maghreb_Indig_5x", "Medieval_Jewish_AG_TW_Only")]["ratio_vs_NW_Null"]) > 4.0
    assert float(e1b[("TV_Maghreb_Indig_5x", "Medieval_Jewish_AG_TW_Only")]["mwu_p_gt_Levant_MiddleEast"]) < 0.01
    assert float(e1b[("TV_Maghreb_Indig_5x_Der", "Medieval_Jewish_AG_TW_Only")]["mwu_p_gt_Roman_Italy"]) < 0.01
    # Strictly non-Maghrebi SSA_WCS elevated above NW Europe and Roman Italy
    assert float(e1b[("TV_SSA_WCS_Der", "Medieval_Jewish_All43")]["ratio_vs_NW_Null"]) > 8.5
    assert float(e1b[("TV_SSA_WCS_Der", "Medieval_Jewish_All43")]["mwu_p_gt_Roman_Italy"]) < 0.02
    # Stratum contrast: Erfurt_ME > Erfurt_EU on Afro-Maghrebi & SSA_Broad
    assert float(e1b[("TV_Afro_Maghreb_Der", "Erfurt_ME_14")]["rate"]) > 2.0 * float(e1b[("TV_Afro_Maghreb_Der", "Erfurt_EU_11")]["rate"])
    assert float(e1b[("TV_SSA_Broad_Der", "Erfurt_ME_14")]["rate"]) > 4.0 * float(e1b[("TV_SSA_Broad_Der", "Erfurt_EU_11")]["rate"])

    ind_prof = load_tsv("exp1b_individual_corridor_profile.tsv")
    assert sum(1 for r in ind_prof if r["tier"] == "primary") == 43
    assert sum(1 for r in ind_prof if r["tier"] == "sparse") == 5

    # 5. Module 1C: cold genome-wide pockets (40 rows, P07 #1/694 + chr16p11 + chr4:150Mb)
    e1c = load_tsv("exp1c_cold_genomewide_pockets.tsv")
    assert len(e1c) == 40
    assert any(r["s10_pocket"] == "P07" and r["burial"] == "I14852.AG.TW" and r["cold_rank_in_burial"] == "1/694" for r in e1c)
    assert any(r["chrom"] == "16" and r["mb_start"] == "32" and r["burial"] == "SB676.SG" for r in e1c)
    assert any(r["chrom"] == "4" and r["mb_start"] == "148" and r["burial"] == "I14740.SG" for r in e1c)

    # 6. Module 2A: raw-transversion fit_multicopy_cluster splits
    e2a = {r["locus"]: r for r in load_tsv("exp2a_multicopy_clusters.tsv")}
    assert len(e2a) == 12
    assert int(e2a["P04_chr8_32_36Mb"]["n_copies"]) == 3 and float(e2a["P04_chr8_32_36Mb"]["loco_gain"]) > 15.0
    assert "SB676.SG" in e2a["P04_chr8_32_36Mb"]["copy_partition"]
    assert "C2(I13863.AG.TW,I18193.AG)" in e2a["P04_chr8_32_36Mb"]["copy_partition"]
    assert int(e2a["P07_chr3_28_32Mb"]["n_copies"]) == 2 and float(e2a["P07_chr3_28_32Mb"]["loco_gain"]) > 7.0
    assert int(e2a["P14_chr8_14_16Mb"]["n_copies"]) == 2 and float(e2a["P14_chr8_14_16Mb"]["loco_gain"]) > 6.0
    assert int(e2a["chr3p21_46_52Mb"]["n_copies"]) == 2 and float(e2a["chr3p21_46_52Mb"]["loco_gain"]) > 5.0
    assert int(e2a["chr3p21_49_52Mb"]["n_copies"]) == 2 and "ROQ13" in e2a["chr3p21_49_52Mb"]["copy_partition"].split("|")[0]
    assert int(e2a["NOVEL_chr16p11_32_36Mb"]["n_copies"]) == 2 and float(e2a["NOVEL_chr16p11_32_36Mb"]["loco_gain"]) > 4.0
    assert int(e2a["NOVEL_chr13_96_100Mb"]["n_copies"]) == 2 and "C1(ROQ2,I13867.AG)" in e2a["NOVEL_chr13_96_100Mb"]["copy_partition"]

    # 7. Module 2B: modern-focal phase_review (190 runs, 0 negative-control false positives)
    e2b = load_tsv("exp2b_phase_review.tsv")
    assert len(e2b) == 190, f"Expected 190 phase_review rows, got {len(e2b)}"
    neg_rows = [r for r in e2b if r["case_role"].startswith("neg_")]
    assert len(neg_rows) == 76, f"Expected 76 negative-control rows (38 per config), got {len(neg_rows)}"
    neg_fp = [r for r in neg_rows if r["event_label"] in ("continuous", "phase_error")]
    assert len(neg_fp) == 0, f"Negative-control false positives detected: {neg_fp}"

    s40 = {(r["locus"], r["window_label"], r["case_id"]): r for r in e2b if r["config"] == "study40_replay"}
    assert s40[("P08", "chr3_96_100Mb", "P08_HG02236_ROQ2_I14737.AG_PSS")]["event_label"] == "continuous"
    assert s40[("P08", "chr3_94_102Mb_flanks", "P08_HG02236_ROQ2_I14737.AG_PSS")]["event_label"] == "continuous"
    assert s40[("P08", "chr3_96_100Mb_behar", "P08_behar_HG01979_sephardic6tur_ROQ2_PDS")]["event_label"] == "continuous"
    assert s40[("P08", "chr3_96_100Mb_behar", "P08_behar_HG02236_sephardic6tur_ROQ2_PDS")]["event_label"] == "continuous"
    assert s40[("P04", "chr8_32_36Mb", "P04_HG01623_SB676.SG_I22866.AG_PSS")]["event_label"] == "continuous"
    assert s40[("P04", "chr8_32_36Mb", "P04_HG01630_SB676.SG_I22866.AG_PSS")]["event_label"] == "phase_error"
    assert s40[("P04", "chr8_32_36Mb", "P04_HG01188_I13863.AG.TW_I18193.AG_PSS")]["event_label"] == "background_subgroup"
    assert s40[("chr3p21", "chr3_46_48Mb", "chr3p21_chr3_46_48Mb_HGDP00672.DG_I22852.AG_KPN015.AG_PSS")]["event_label"] == "background_subgroup"
    assert s40[("NOVEL_chr4_150Mb", "chr4_149_152.5Mb", "chr4_150Mb_HG01047_I14740.SG_I14847.SG_PSS")]["event_label"] == "background_subgroup"

    # 8. Figures and public-only hygiene
    png = FIG / "maghrebi_african_corridors.png"
    pdf = FIG / "maghrebi_african_corridors.pdf"
    assert png.is_file() and png.stat().st_size > 100_000
    assert pdf.is_file() and pdf.stat().st_size > 20_000
    n_hygiene = check_public_hygiene()

    print(
        f"PASS 12_maghrebi_african_corridors verify: 5/5 gates, 21 public inputs (ratified pattern_atlas 0.1.0 / 91f503e7), "
        f"12 TSVs, 197 rare_pair hits, 7 orthogonal TV panels, 12 Exp2A loci, 190 Exp2B runs (0/76 neg-ctrl FP), "
        f"2 figures, {n_hygiene} files clean of private markers."
    )


if __name__ == "__main__":
    main()
