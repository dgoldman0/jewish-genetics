"""Standalone verification suite for 02_hap_roh_bottleneck."""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def load_tsv(name: str) -> list[dict]:
    p = OUT / name
    assert p.exists() and p.stat().st_size > 100, f"Missing or empty output: {p}"
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def suite1_public_boundary_and_inputs():
    inp = load_tsv("inputs.tsv")
    assert len(inp) == 5, f"Expected 5 public inputs, found {len(inp)}"
    for r in inp:
        assert len(r["sha256"]) == 64 and int(r["bytes"]) > 0
    forbidden = re.compile(r"\b(child_wgs|child_arr|mom_arr|FAM_CHILD|FAM_MOTHER|Roz|Harry)\b")
    for p in list(HERE.glob("*.py")) + list(HERE.glob("*.md")) + list(OUT.glob("*.tsv")):
        if p.name == "verify.py":
            continue
        txt = p.read_text(errors="ignore")
        m = forbidden.search(txt)
        assert m is None, f"Private token {m.group(0)} found in {p.name}"
    print("PASS Suite 1: Public-data boundary & 5-entry SHA-256 manifest verified.")


def suite2_aadr_calibration_and_replicates():
    rows = load_tsv("haproh_summary.tsv")
    assert len(rows) == 53, f"Expected 53 primary+replicate rows, found {len(rows)}"
    by_gid = {r["genetic_id"]: r for r in rows}

    # Gate 1: AADR v66.p1 published ROH > 20 cM calibration across Erfurt + Norwich
    pub_x, got_y = [], []
    zero_fp = 0
    for r in rows:
        try:
            v_pub = float(r["aadr_roh20"])
        except ValueError:
            continue
        v_got = float(r["sum_roh_ge20"])
        pub_x.append(v_pub)
        got_y.append(v_got)
        if v_pub == 0.0 and v_got > 0.0:
            zero_fp += 1
    corr = float(np.corrcoef(pub_x, got_y)[0, 1])
    assert len(pub_x) == 33 and corr > 0.98, f"AADR ROH>20 calibration failed: n={len(pub_x)}, r={corr:.4f}"
    assert zero_fp == 0, f"Found {zero_fp} false-positive >=20 cM calls on AADR 0 cM genomes"
    assert abs(float(by_gid["I14738.SG"]["sum_roh_ge20"]) - 46.37) < 0.2
    assert float(by_gid["I14852.AG.TW"]["sum_roh_ge20"]) == 0.0

    # Gate 2: Technical replicate concordance (.AG vs .SG and .TW vs .AG.TW)
    for a, b, tol in [
        ("I14738.AG", "I14738.SG", 4.0),
        ("I14740.AG", "I14740.SG", 3.0),
        ("I14847.AG", "I14847.SG", 3.0),
        ("I14852.TW", "I14852.AG.TW", 6.0),
        ("I13863.TW", "I13863.AG.TW", 8.0),
        ("I14741.TW", "I14741.AG.TW", 1.0),
    ]:
        diff = abs(float(by_gid[a]["sum_roh_4_20"]) - float(by_gid[b]["sum_roh_4_20"]))
        assert diff < tol, f"Replicate mismatch {a} vs {b}: diff={diff:.2f} >= {tol}"
    print(f"PASS Suite 2: AADR ROH>20 calibration (n=33, r={corr:.4f}, 0 FP) & technical replicates verified.")


def suite3_controls_and_cohorts():
    rows = [r for r in load_tsv("haproh_summary.tsv") if r["is_primary"] == "True"]
    assert len(rows) == 44, f"Expected 44 primary rows, found {len(rows)}"
    by_c = {}
    for r in rows:
        by_c.setdefault(r["cohort"], []).append(r)

    ctrl = [float(r["sum_roh_4_20"]) for r in by_c["Medieval_Europe_Control"]]
    tar = [float(r["sum_roh_4_20"]) for r in by_c["Tarrega_1348"]]
    eu = [float(r["sum_roh_4_20"]) for r in by_c["Erfurt_EU"]]
    me = [float(r["sum_roh_4_20"]) for r in by_c["Erfurt_ME"]]
    nor = [float(r["sum_roh_4_20"]) for r in by_c["Norwich_1190"]]

    assert len(ctrl) == 10 and np.mean(ctrl) < 2.5 and sum(v == 0.0 for v in ctrl) == 8
    assert np.mean(ctrl) < np.mean(tar) < np.mean(eu) < np.mean(me) < np.mean(nor)

    by_gid = {r["genetic_id"]: r for r in rows}
    roq7_420 = float(by_gid["ROQ7"]["sum_roh_4_20"])
    i52_420 = float(by_gid["I14852.AG.TW"]["sum_roh_4_20"])
    assert 10.0 < roq7_420 < 15.0 and float(by_gid["ROQ7"]["sum_roh_8_12"]) == 0.0 and float(by_gid["ROQ7"]["sum_roh_12_20"]) == 0.0
    assert 24.0 < i52_420 < 30.0 and float(by_gid["I14852.AG.TW"]["sum_roh_ge20"]) == 0.0
    print(f"PASS Suite 3: Cohort ordering verified (Ctrl={np.mean(ctrl):.2f} < Tar={np.mean(tar):.2f} < EU={np.mean(eu):.2f} < ME={np.mean(me):.2f} < Nor={np.mean(nor):.2f} cM; ROQ7={roq7_420:.2f}, I14852={i52_420:.2f}).")


def suite4_downsampling_and_segments():
    ds = load_tsv("haproh_downsampled_sensitivity.tsv")
    assert len(ds) == 9, f"Expected 9 downsampled benchmarks, found {len(ds)}"
    rets = [float(r["retention_4_20"]) for r in ds]
    med_ret = float(np.median(rets))
    mean_ret = float(np.mean(rets))
    assert 0.85 <= med_ret <= 1.10 and 0.85 <= mean_ret <= 1.10, f"Unexpected retention: med={med_ret}, mean={mean_ret}"
    for r in ds:
        assert int(r["ds_n_snps_1240k"]) == 273311

    segs = load_tsv("haproh_segments.tsv")
    assert len(segs) >= 180
    for s in segs:
        assert int(s["start_bp"]) > 0 and int(s["end_bp"]) > int(s["start_bp"])
        assert float(s["length_cm"]) >= 4.0
    print(f"PASS Suite 4: ROQ7-depth downsampling (median retention={med_ret:.3f}, mean={mean_ret:.3f}) & {len(segs)} GRCh37 ROH segments verified.")


def suite5_ne_estimates():
    ne = {(r["group"], r["roh_window"]): r for r in load_tsv("haproh_ne_estimates.tsv")}
    tar = ne[("Tarrega_all_7", "4_20cM")]
    me_excl = ne[("Erfurt_ME_excl_I14852_12", "4_20cM")]
    eu = ne[("Erfurt_EU_all_11", "4_20cM")]
    nor = ne[("Norwich_1190_3", "4_20cM")]
    ctrl = ne[("Medieval_Europe_Control_10", "4_20cM")]

    # Strict ordering and non-overlapping 95% CIs between Erfurt-ME_excl and Tarrega, and Tarrega vs Med Europe
    assert float(nor["ne_diploid_mle"]) < float(me_excl["ne_diploid_mle"]) < float(eu["ne_diploid_mle"]) < float(tar["ne_diploid_mle"]) < float(ctrl["ne_diploid_mle"])
    assert float(me_excl["ne_diploid_ci_hi"]) < float(tar["ne_diploid_ci_lo"]), "Expected non-overlapping 95% CIs for Erfurt-ME_excl vs Tarrega"
    assert float(tar["ne_diploid_ci_hi"]) < float(ctrl["ne_diploid_ci_lo"]), "Expected non-overlapping 95% CIs for Tarrega vs Med Europe"
    print(f"PASS Suite 5: MLE_ROH_Ne ordering & non-overlapping 95% CIs verified (ME_excl={me_excl['ne_diploid_mle']}, Tar={tar['ne_diploid_mle']}, Ctrl={ctrl['ne_diploid_mle']}).")


def suite6_figures():
    for fn in (
        "fig1_haproh_stacked_bars.pdf", "fig1_haproh_stacked_bars.png",
        "fig2_roh_vs_ibd_and_validation.pdf", "fig2_roh_vs_ibd_and_validation.png",
    ):
        p = FIG / fn
        assert p.exists() and p.stat().st_size > 25_000, f"Missing or too small figure: {p}"
    print("PASS Suite 6: All vector PDF and raster PNG figures verified.")


if __name__ == "__main__":
    suite1_public_boundary_and_inputs()
    suite2_aadr_calibration_and_replicates()
    suite3_controls_and_cohorts()
    suite4_downsampling_and_segments()
    suite5_ne_estimates()
    suite6_figures()
    print("\nALL 6 VERIFICATION SUITES PASSED.")
