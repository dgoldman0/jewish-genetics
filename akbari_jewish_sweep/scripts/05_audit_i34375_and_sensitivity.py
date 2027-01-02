#!/usr/bin/env python3
"""
Focused 5 cM block-jackknife & mismatch-stratum audit for:
  1. akbari4:I34375.TW (SE, mean_bp=396, M, 10.99x, mt=K1a9) — the #1 pairwise mismatch
     hit against Erfurt_ME_core in both Sweep 1 and Sweep 2, #1/9,371 on Italy_IA-controlled
     Erfurt_ME specificity, and sole K1a9 carrier in Akbari (n=9,426).
  2. Assay sensitivity checks: Norwich_1190_clean vs Norwich_1190_AADR and
     Erfurt_EU (all 11) vs Erfurt_EU_cap (8 capture-only) across key SE clusters.
  3. Stratum-level OOF-SVD mismatch profile of I34375.TW across all 42 MJ individuals.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np

from adaptive_kinship.bundle import read_bundle


_BYTE_LUT = np.stack([
    (np.arange(256, dtype=np.uint8) >> 6) & 3,
    (np.arange(256, dtype=np.uint8) >> 4) & 3,
    (np.arange(256, dtype=np.uint8) >> 2) & 3,
    np.arange(256, dtype=np.uint8) & 3,
], axis=1)


def weighted_block_jackknife(S: np.ndarray, M: np.ndarray) -> tuple[float, float, float, int]:
    S64 = S.astype(np.float64)
    M64 = M.astype(np.float64)
    m_tot = float(M64.sum())
    s_tot = float(S64.sum())
    vb = M64 > 0
    g = int(vb.sum())
    if g < 2 or m_tot <= 0:
        return np.nan, np.nan, np.nan, 0
    theta = s_tot / m_tot
    m_loo = m_tot - M64[vb]
    s_loo = s_tot - S64[vb]
    t_loo = s_loo / m_loo
    h = m_tot / M64[vb]
    t_j = g * theta - float(np.sum((1.0 - M64[vb] / m_tot) * t_loo))
    pseudo = h * theta - (h - 1.0) * t_loo
    ok = h > 1.0
    var_j = float(np.sum(((pseudo[ok] - t_j) ** 2) / (h[ok] - 1.0))) / g
    se = float(np.sqrt(max(var_j, 0.0)))
    z = theta / se if se > 0 else np.nan
    return theta, se, z, int(round(m_tot))


def f4_ind_vs_pops(
    g_ind: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    p_out: np.ndarray,
    mask_extra: np.ndarray,
    block_ids: np.ndarray,
) -> tuple[float, float, float, int]:
    """f4(Ind, Out; A, B) = (p_Ind - p_Out) * (p_A - p_B). Positive => Ind closer to A than B."""
    v = (g_ind != 3) & np.isfinite(p_a) & np.isfinite(p_b) & np.isfinite(p_out) & mask_extra
    p_i = (g_ind == 2).astype(np.float64)
    val = np.where(v, (p_i - p_out) * (p_a - p_b), 0.0)
    B = int(block_ids.max()) + 1
    S = np.bincount(block_ids, weights=val, minlength=B)
    M = np.bincount(block_ids, weights=v.astype(np.float64), minlength=B)
    return weighted_block_jackknife(S, M)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture-panel", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    ref = np.load(args.work_dir / "reference_alleles.npz", allow_pickle=True)
    obs_idx = ref["obs_idx"]
    is_tv = ref["is_tv_obs"]
    is_unambig = ref["is_unambig_obs"]
    block_ids = ref["block_ids_obs"]
    pop_names = [str(x) for x in ref["pop_names"]]
    pm = {n: i for i, n in enumerate(pop_names)}
    P = ref["pop_p"]

    ak = read_bundle(args.capture_panel)
    gid_to_i = {r["genetic_id"]: i for i, r in enumerate(ak.rows)}
    i34375 = gid_to_i["akbari4:I34375.TW"]
    g34 = _BYTE_LUT[ak.packed[i34375]].ravel()[obs_idx]

    tests = [
        # Compare I34375.TW affinity for Erfurt_ME_core vs every comparator (Han & Mbuti outgroups)
        ("Erfurt_ME_core", "Europe_Medieval_Ref", "Han_DG", False),
        ("Erfurt_ME_core", "Italy_IA_Etruscan", "Han_DG", False),
        ("Erfurt_ME_core", "Italy_Roman_AG", "Han_DG", False),
        ("Erfurt_ME_core", "Anatolia_Byz", "Han_DG", False),
        ("Erfurt_ME_core", "Anatolia_IA_Hell", "Han_DG", False),
        ("Erfurt_ME_core", "Wave1_SE_27", "Han_DG", False),
        ("Erfurt_ME_core", "Levant_MLBA", "Han_DG", False),
        ("Erfurt_ME_core", "Druze_DG", "Han_DG", False),
        ("Erfurt_ME_core", "Palestinian_DG", "Han_DG", False),
        ("Erfurt_ME_core", "Italian_North_DG", "Han_DG", False),
        ("Erfurt_ME_core", "Erfurt_EU", "Han_DG", False),
        ("Erfurt_ME_core", "Erfurt_EU_cap", "Han_DG", False),
        ("Erfurt_ME_core", "Tarrega_West", "Han_DG", True),
        ("Erfurt_ME_core", "Tarrega_Iberian", "Han_DG", True),
        ("Erfurt_ME_core", "Norwich_1190_clean", "Han_DG", True),
        ("Erfurt_I14852", "Europe_Medieval_Ref", "Han_DG", False),
        ("Erfurt_EU", "Europe_Medieval_Ref", "Han_DG", False),
        ("Erfurt_EU_cap", "Europe_Medieval_Ref", "Han_DG", False),
        ("Tarrega_West", "Europe_Medieval_Ref", "Han_DG", True),
        ("Tarrega_Iberian", "Europe_Medieval_Ref", "Han_DG", True),
        ("Norwich_1190_clean", "Europe_Medieval_Ref", "Han_DG", True),
        ("Norwich_1190_AADR", "Europe_Medieval_Ref", "Han_DG", False),
        ("Erfurt_ME_core", "Europe_Medieval_Ref", "Mbuti_DG", False),
        ("Erfurt_ME_core", "Italy_IA_Etruscan", "Mbuti_DG", False),
        ("Erfurt_ME_core", "Anatolia_Byz", "Mbuti_DG", False),
        ("Erfurt_ME_core", "Wave1_SE_27", "Mbuti_DG", False),
        ("Erfurt_ME_core", "Erfurt_EU", "Mbuti_DG", False),
        ("Erfurt_ME_core", "Tarrega_West", "Mbuti_DG", True),
        ("Erfurt_ME_core", "Norwich_1190_clean", "Mbuti_DG", True),
    ]

    rows = []
    for pop_a, pop_b, out_p, need_unambig in tests:
        for mode, tv_flag in [("all", False), ("tv", True)]:
            m = np.ones(len(obs_idx), dtype=bool)
            if tv_flag:
                m &= is_tv
            if need_unambig:
                m &= is_unambig
            est, se, z, n_snps = f4_ind_vs_pops(g34, P[pm[pop_a]], P[pm[pop_b]], P[pm[out_p]], m, block_ids)
            rows.append(dict(
                target="akbari4:I34375.TW",
                outgroup=out_p,
                pop_a=pop_a,
                pop_b=pop_b,
                mode=mode,
                n_snps=n_snps,
                f4=f"{est:+.6f}",
                se=f"{se:.6f}",
                z=f"{z:+.2f}",
            ))
            if mode == "tv" or out_p == "Han_DG":
                print(f"  f4(I34375, {out_p:8s}; {pop_a:18s}, {pop_b:20s}) [{mode:3s}] = {est:+.6f} +/- {se:.6f} (Z={z:+6.2f}, M={n_snps:,})")

    out_p = args.out_dir / "focal_i34375_f4_audit.tsv"
    with out_p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Also summarize I34375.TW's SE-local OOF-SVD r_all across all 42 MJ individuals by stratum!
    emb = np.load(args.work_dir / "fit_se_mj" / "embedding.npz", allow_pickle=True)
    gids_se = [str(x) for x in emb["genetic_id"]]
    r_all_se = emb["r_all"]
    se_panel = {}
    with (args.work_dir / "bundle_se_mj" / "panel.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            se_panel[r["genetic_id"]] = r
    idx34 = gids_se.index("akbari4:I34375.TW")
    by_strat: dict[str, list[tuple[str, float]]] = {}
    for j, g in enumerate(gids_se):
        rp = se_panel[g]
        if rp["source_group"] == "medieval_jewish":
            by_strat.setdefault(rp["stratum"], []).append((g, float(r_all_se[idx34, j])))

    print("\n=== akbari4:I34375.TW SE-LOCAL r_all PROFILE ACROSS ALL 42 MEDIEVAL JEWISH INDIVIDUALS ===")
    strat_rows = []
    for st, vals in sorted(by_strat.items()):
        arr = np.array([v[1] for v in vals])
        min_g, min_r = min(vals, key=lambda x: x[1])
        print(f"  {st:16s} n={len(vals):2d}: median r_all={np.median(arr):.5f}, mean={np.mean(arr):.5f}, min={min_r:.5f} ({min_g}), max={np.max(arr):.5f}")
        strat_rows.append(dict(
            target="akbari4:I34375.TW", stratum=st, n=len(vals),
            median_r_all=f"{np.median(arr):.5f}", mean_r_all=f"{np.mean(arr):.5f}",
            min_r_all=f"{min_r:.5f}", min_partner=min_g, max_r_all=f"{np.max(arr):.5f}",
        ))
    out_s = args.out_dir / "focal_i34375_mj_stratum_ratios.tsv"
    with out_s.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(strat_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(strat_rows)
    print("Wrote focal I34375 audit tables.", flush=True)


if __name__ == "__main__":
    main()
