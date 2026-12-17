"""Standalone verification suite for 01_within_cohort_standing."""
from __future__ import annotations

import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"

BEST_ME = {
    "I13867.AG", "I14852.AG.TW", "I14736.AG", "I13864.AG", "I14741.AG.TW",
    "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG",
    "I13870.AG", "I13861.AG", "I14739.AG",
}


def load_tsv(name: str) -> list[dict]:
    p = OUT / name
    assert p.exists() and p.stat().st_size > 100, f"Missing or empty output: {p}"
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def suite1_public_boundary_and_inputs():
    inp = load_tsv("inputs.tsv")
    assert len(inp) == 10, f"Expected 10 public inputs, found {len(inp)}"
    for r in inp:
        assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0
    forbidden = re.compile(r"\b(child_wgs|child_arr|mom_arr|FAM_CHILD|FAM_MOTHER|Roz|Harry)\b")
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(errors="ignore")
        m = forbidden.search(txt)
        assert m is None, f"Private token {m.group(0)} found in {p.name}"
    print("PASS Suite 1: Public-data boundary & 10-entry SHA-256 manifest verified.")


def suite2_downsampled_ibd():
    rows = load_tsv("downsampled_aj272_ibd.tsv")
    # Exact full-coverage reproduction for Tàrrega
    full = {r["genetic_id"]: r for r in rows if r["mode"] == "full"}
    expected_roq = {"ROQ4": 80, "ROQ2": 44, "ROQ3": 28, "ROQ7": 12, "ROQ13": 5, "ROQ5": 0, "ROQ1": 1}
    for gid, exp in expected_roq.items():
        got = int(round(float(full[gid]["prim_segs_mean"])))
        assert got == exp, f"Full IBD mismatch for {gid}: {got} != {exp}"

    # At ds_50k: ROQ7 is #1 in Tàrrega, I14852.AG.TW is dead last in Erfurt-ME, and both match ~1.29 cM/AJ
    ds50 = [r for r in rows if r["mode"] == "ds_50k"]
    tar50 = sorted([r for r in ds50 if r["subgroup"] == "Tarrega_1348"], key=lambda r: -float(r["all_cm_per_aj_mean"]))
    me50 = sorted([r for r in ds50 if r["subgroup"] == "Erfurt_ME" and r["genetic_id"] in BEST_ME], key=lambda r: float(r["all_cm_per_aj_mean"]))
    assert tar50[0]["genetic_id"] == "ROQ7", f"Expected ROQ7 #1 at ds_50k, got {tar50[0]['genetic_id']}"
    assert me50[0]["genetic_id"] == "I14852.AG.TW", f"Expected I14852.AG.TW lowest in Erfurt-ME at ds_50k, got {me50[0]['genetic_id']}"
    v_roq7 = float(tar50[0]["all_cm_per_aj_mean"])
    v_i52 = float(me50[0]["all_cm_per_aj_mean"])
    assert abs(v_roq7 - v_i52) < 0.02, f"ROQ7 ({v_roq7}) and I14852 ({v_i52}) diverged at ds_50k"

    # At ds_40k and ds_65k: I14852.AG.TW remains lowest in Erfurt-ME, ROQ7 #1 in Tàrrega at ds_40k
    ds40_tar = sorted([r for r in rows if r["mode"] == "ds_40k" and r["subgroup"] == "Tarrega_1348"], key=lambda r: -float(r["all_cm_per_aj_mean"]))
    ds40_me = sorted([r for r in rows if r["mode"] == "ds_40k" and r["subgroup"] == "Erfurt_ME" and r["genetic_id"] in BEST_ME], key=lambda r: float(r["all_cm_per_aj_mean"]))
    ds65_me = sorted([r for r in rows if r["mode"] == "ds_65k" and r["subgroup"] == "Erfurt_ME" and r["genetic_id"] in BEST_ME], key=lambda r: float(r["all_cm_per_aj_mean"]))
    assert ds40_tar[0]["genetic_id"] == "ROQ7"
    assert ds40_me[0]["genetic_id"] == "I14852.AG.TW"
    assert ds65_me[0]["genetic_id"] == "I14852.AG.TW"

    # Capture vs shotgun invariance gate at ds_65k
    ds65_map = {r["genetic_id"]: float(r["all_cm_per_aj_mean"]) for r in rows if r["mode"] == "ds_65k"}
    for iid in ("I14738", "I14740", "I14847"):
        diff = abs(ds65_map[f"{iid}.AG"] - ds65_map[f"{iid}.SG"])
        assert diff < 0.30, f"AG vs SG drift for {iid} at ds_65k: {diff}"
    print(f"PASS Suite 2: Downsampled 272-AJ IBD verified (ds_50k ROQ7={v_roq7:.3f}, I14852={v_i52:.3f} cM/AJ; AG-vs-SG diff < 0.30).")


def suite3_ancient_f4():
    rows = load_tsv("f4_ancient_axes.tsv")
    by_t = {}
    for r in rows:
        by_t.setdefault(r["test"], []).append(r)

    # ROQ7 #1 in Tàrrega on LOO_ErfurtME_over_ErfurtEU and dead last on LOO_Tarrega_over_ErfurtME
    tar_me = sorted(
        [r for r in by_t["LOO_ErfurtME_over_ErfurtEU"] if r["site"] == "Tarrega" and r["subgroup"] != "Cohort" and int(r["snps_2m"]) >= 200_000],
        key=lambda r: -float(r["all_f4"]),
    )
    assert tar_me[0]["genetic_id"] == "ROQ7" and float(tar_me[0]["all_z"]) > 4.5 and float(tar_me[0]["tv_z"]) > 3.0

    tar_vs_me = sorted(
        [r for r in by_t["LOO_Tarrega_over_ErfurtME"] if r["site"] == "Tarrega" and r["subgroup"] != "Cohort" and int(r["snps_2m"]) >= 200_000],
        key=lambda r: float(r["all_f4"]),
    )
    assert tar_vs_me[0]["genetic_id"] == "ROQ7" and float(tar_vs_me[0]["all_f4"]) < 0.0 and float(tar_vs_me[0]["tv_f4"]) < 0.0

    # I14852 #1 across all 3 libraries in Erfurt-ME on LOO_Tarrega_over_ErfurtME; all other 12 Erfurt-ME have Z < -3.5
    me_vs_tar = sorted(
        [r for r in by_t["LOO_Tarrega_over_ErfurtME"] if r["genetic_id"] in (BEST_ME | {"I14852.AG", "I14852.TW"})],
        key=lambda r: -float(r["all_f4"]),
    )
    assert {r["genetic_id"] for r in me_vs_tar[:3]} == {"I14852.AG", "I14852.TW", "I14852.AG.TW"}
    for r in me_vs_tar[3:]:
        assert float(r["all_z"]) < -3.5, f"Unexpected non-negative Erfurt-ME peer: {r['genetic_id']} Z={r['all_z']}"

    # I14852 dead last in Erfurt-ME on LOO_ErfurtME_over_ErfurtEU (all SNPs)
    me_eu = sorted([r for r in by_t["LOO_ErfurtME_over_ErfurtEU"] if r["genetic_id"] in BEST_ME], key=lambda r: float(r["all_f4"]))
    assert me_eu[0]["genetic_id"] == "I14852.AG.TW"
    print("PASS Suite 3: Leave-one-out ancient/medieval f4 rankings & cross-library consistency verified.")


def suite4_modern_f4():
    rows = load_tsv("f4_modern_diaspora.tsv")
    by_t = {}
    for r in rows:
        by_t.setdefault(r["test"], []).append(r)

    for test_name in ("Sephardic_over_AshkE", "MoroccoJew_over_AshkE", "MaghrebiJew_over_AshkE"):
        me = sorted([r for r in by_t[test_name] if r["genetic_id"] in BEST_ME], key=lambda r: -float(r["all_f4"]))
        assert me[0]["genetic_id"] == "I14852.AG.TW", f"Expected I14852 #1 in Erfurt-ME on {test_name}, got {me[0]['genetic_id']}"

    tar_magh = sorted(
        [r for r in by_t["MaghrebiJew_over_AshkE"] if r["site"] == "Tarrega" and r["subgroup"] != "Cohort" and int(r["snps_2m"]) >= 200_000],
        key=lambda r: float(r["all_f4"]),
    )
    assert tar_magh[0]["genetic_id"] == "ROQ7"
    print("PASS Suite 4: Modern Behar 2013 (Yoruba outgroup) diaspora f4 rankings verified.")


def suite5_centrality_and_pca():
    p0 = load_tsv("p0_centrality.tsv")
    tar_p0 = sorted([r for r in p0 if r["subgroup"] == "Tarrega_1348" and int(r["snps_2m"]) >= 200_000], key=lambda r: -float(r["own_group_mean_p0_tv"]))
    assert tar_p0[0]["genetic_id"] == "ROQ7"
    assert float(tar_p0[0]["mean_p0_tv_to_ErfurtME_excl"]) < float(tar_p0[0]["own_group_mean_p0_tv"])

    i52_p0 = {r["genetic_id"]: r for r in p0 if r["indiv_id"] == "I14852"}
    assert float(i52_p0["I14852.AG.TW"]["mean_p0_tv_to_Tarrega_excl"]) < float(i52_p0["I14852.AG.TW"]["own_group_mean_p0_tv"])

    med_pca = [r for r in load_tsv("pca_med_jewish.tsv") if r["sample_type"] == "ancient_projected" and r["proj_mode"] == "all_snps" and int(r["n_snps_used"]) >= 30_000]
    tar_pc3 = sorted([r for r in med_pca if r["site"] == "Tarrega"], key=lambda r: -float(r["PC3"]))
    me_pc3 = sorted([r for r in med_pca if r["genetic_id"] in BEST_ME], key=lambda r: float(r["PC3"]))
    assert tar_pc3[0]["genetic_id"] == "ROQ7"
    assert me_pc3[0]["genetic_id"] == "I14852.AG.TW"

    we_pca = {r["genetic_id"]: (float(r["PC1"]), float(r["PC2"])) for r in load_tsv("pca_west_eurasian.tsv") if r["sample_type"] == "ancient_projected" and r["proj_mode"] == "all_snps"}
    d_we = ((we_pca["ROQ7"][0] - we_pca["I14852.AG.TW"][0]) ** 2 + (we_pca["ROQ7"][1] - we_pca["I14852.AG.TW"][1]) ** 2) ** 0.5
    assert d_we < 2.0, f"Unexpected West Eurasian PC1-2 distance: {d_we}"
    print(f"PASS Suite 5: P0 centrality and projected PCA gates verified (West Eurasian PC1-2 ROQ7<->I14852 = {d_we:.3f}).")


def suite6_figures():
    for fn in ("fig1_mirror_standing.pdf", "fig1_mirror_standing.png", "fig2_pca_and_centrality.pdf", "fig2_pca_and_centrality.png"):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 20_000, f"Missing or too small figure: {p}"
    print("PASS Suite 6: All vector PDF and raster PNG figures verified.")


if __name__ == "__main__":
    suite1_public_boundary_and_inputs()
    suite2_downsampled_ibd()
    suite3_ancient_f4()
    suite4_modern_f4()
    suite5_centrality_and_pca()
    suite6_figures()
    print("\nALL 6 VERIFICATION SUITES PASSED.")
