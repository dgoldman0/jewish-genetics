#!/usr/bin/env python3
"""
Run structure-adjusted OOF-SVD kinship sweeps and Stage-2 validation:
  1. Sweep 2 (SE-local basis, N = 2,496 = 2,454 SE + 42 MJ; basis = 2,170 unrelated non-held SE):
     - MJ_42 x SE_2454 (102,900 non-held + 168 held pairs)
     - Wave1_27 x SE_2454 (65,529 non-held external + 108 held external + 351 Wave1 internal)
  2. Sweep 1 (Full Akbari basis, N = 9,468 = 9,426 Akbari + 42 MJ; basis = 7,876 unrelated non-held Akbari):
     - MJ_42 x Akbari_9426 (393,582 non-held + 2,310 held pairs)
     - Wave1_27 x non-SE Akbari (187,137 non-held + 1,377 held pairs)
  3. Native Stage-2 validation (tools.stage2_validate, --workers 4, local peers, 4-way pHMM,
     6-class substitution balance, 135-pair peer null, pedigree_model, genetic_kinship --loco)
     on all qualifying leads (z_all >= 4.0 & z_tv >= 2.0, ov_all >= 20k, ov_tv >= 4k)
     plus top cross-era MJ leads and top SE-local Wave-1 leads.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

import adaptive_kinship
import genetic_kinship
import genetic_network
from tools import prescreen_global as pg


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def run_oof_fit(bundle_dir: Path, fit_dir: Path, label: str, rank: int = 25) -> tuple[list[dict], dict]:
    t0 = time.monotonic()
    fit_dir.mkdir(parents=True, exist_ok=True)
    rows, smap, G, digests, het = pg.load_packed_bundle(bundle_dir, het_policy="reject")
    assert het == 0, f"Unexpected het profiles in {label}: {het}"
    basis = np.array([i for i, r in enumerate(rows) if r["basis"] == "1"], dtype=np.int64)
    ids = [r["genetic_id"] for r in rows]
    print(f"[{label}] Fitting OOF-SVD: G={G.shape}, basis={len(basis)}, tv={int(smap.tv.sum())}", flush=True)

    fit = pg.fit_oof_svd(
        G, smap,
        basis_idx=basis,
        rank=rank,
        seed=42,
        emb_seed=99,
        cal_seed=777,
    )
    del G
    assert fit["basis_mode"] == "reference_projection"
    print(f"[{label}] Done OOF-SVD in {time.monotonic() - t0:.1f}s | cal={fit['calibration']}", flush=True)

    np.savez(
        fit_dir / "embedding.npz",
        genetic_id=np.array(ids),
        embedding=fit["embedding"],
        r_all=fit["r_all"],
        snp_sha256=digests["markers.snp"],
        panel_sha256=digests["panel.npz"],
        roster_sha256=digests["panel.tsv"],
        stage2_fit=1,
        het_policy="reject",
        seed=42,
        exclude_regions=False,  # bundle markers are already pre-filtered to 704,968 active sites
        primary_only=True,
        rank=rank,
        basis_profiles=len(basis),
    )
    return rows, fit


def extract_bipartite_pool(
    rows: list[dict],
    fit: dict,
    idx_a: list[int],
    idx_b: list[int],
    pool_name: str,
    sweep_name: str,
    *,
    symmetric: bool = False,
    min_ov_all: int = 20_000,
    min_ov_tv: int = 4_000,
    min_z_all: float = 4.0,
    min_z_tv: float = 2.0,
    top_k: int = 60,
) -> tuple[dict, list[dict]]:
    """Reconcile exact denominators and return qualifying + top-k ranked pairs."""
    ov_all = fit["ov_all"]
    ov_tv = fit["ov_tv"]
    r_all = fit["r_all"]
    r_tv = fit["r_tv"]
    z_all = fit["z_all"]
    z_tv = fit["z_tv"]

    tested = 0
    held_excl = 0
    assessable = 0
    tv_guarded_assess = 0
    nominated_nonheld = 0
    nominated_nonheld_clean = 0
    nominated_held = 0

    cand_list = []
    held_hits = []
    idx_b_arr = np.array(idx_b, dtype=np.int64)
    b_held_arr = np.array([rows[j]["identity_held"] == "1" for j in idx_b], dtype=bool)
    b_tv_arr = np.array([rows[j]["tv_only_guard"] == "1" for j in idx_b], dtype=bool)

    for pos_a, i in enumerate(idx_a):
        ra = rows[i]
        a_held = ra["identity_held"] == "1"
        a_tv = ra["tv_only_guard"] == "1"
        if symmetric:
            # only j > i in idx_b
            sel = np.arange(pos_a + 1, len(idx_b), dtype=np.int64)
            if len(sel) == 0:
                continue
            js = idx_b_arr[sel]
            bh = b_held_arr[sel]
            bt = b_tv_arr[sel]
        else:
            js = idx_b_arr
            bh = b_held_arr
            bt = b_tv_arr

        tested += len(js)
        is_h = a_held | bh
        held_excl += int(is_h.sum())

        oa = ov_all[i, js]
        ot = ov_tv[i, js]
        za = z_all[i, js]
        zt = z_tv[i, js]
        ra_v = r_all[i, js]
        rt_v = r_tv[i, js]

        ok = (oa >= min_ov_all) & (ot >= min_ov_tv) & np.isfinite(za) & np.isfinite(zt)
        ok_nh = ok & (~is_h)
        assessable += int(ok_nh.sum())
        is_tvg = a_tv | bt
        tv_guarded_assess += int((ok_nh & is_tvg).sum())

        nom_nh = ok_nh & (za >= min_z_all) & (zt >= min_z_tv)
        nom_h = ok & is_h & (za >= min_z_all) & (zt >= min_z_tv)
        nominated_nonheld += int(nom_nh.sum())
        nominated_nonheld_clean += int((nom_nh & (~is_tvg)).sum())
        nominated_held += int(nom_h.sum())

        # Collect all nominated + high-scoring tail (z_all >= 3.0 & z_tv >= 1.5, or top per query)
        keep_idx = np.flatnonzero(ok_nh & (((za >= 3.2) & (zt >= 1.5)) | nom_nh))
        for k in keep_idx.tolist():
            j = int(js[k])
            cand_list.append((
                int(nom_nh[k]), float(za[k]), float(zt[k]), float(ra_v[k]), float(rt_v[k]),
                int(oa[k]), int(ot[k]), i, j, 0,
            ))
        # Also keep top 3 per query row regardless of threshold if cand_list is small
        if len(keep_idx) == 0 and ok_nh.any():
            ok_pos = np.flatnonzero(ok_nh)
            best_k = ok_pos[int(np.argmax(za[ok_pos]))]
            j = int(js[best_k])
            cand_list.append((
                0, float(za[best_k]), float(zt[best_k]), float(ra_v[best_k]), float(rt_v[best_k]),
                int(oa[best_k]), int(ot[best_k]), i, j, 0,
            ))
        # Record held hits separately
        for k in np.flatnonzero(nom_h).tolist():
            j = int(js[k])
            held_hits.append((
                1, float(za[k]), float(zt[k]), float(ra_v[k]), float(rt_v[k]),
                int(oa[k]), int(ot[k]), i, j, 1,
            ))

    cand_list.sort(key=lambda x: (-x[0], -x[1], -x[2]))
    held_hits.sort(key=lambda x: (-x[1], -x[2]))
    # Keep all nominated non-held + top_k overall + held hits
    n_keep = max(top_k, nominated_nonheld)
    selected = cand_list[:n_keep] + held_hits[:20]

    lead_rows: list[dict] = []
    for rank_i, item in enumerate(selected, 1):
        qual, za_v, zt_v, ra_v, rt_v, oa_v, ot_v, i, j, hflag = item
        ri, rj = rows[i], rows[j]
        lead_rows.append(dict(
            sweep=sweep_name,
            pool=pool_name,
            rank=rank_i,
            qualifies=qual,
            identity_held=hflag,
            a=ri["genetic_id"],
            a_stratum=ri["stratum"],
            a_region=ri["region"],
            a_mean_bp=ri["mean_bp"],
            a_tv_guard=ri["tv_only_guard"],
            b=rj["genetic_id"],
            b_stratum=rj["stratum"],
            b_region=rj["region"],
            b_mean_bp=rj["mean_bp"],
            b_sex=rj["sex"],
            b_mt=rj["mt"],
            b_unrelated=rj["unrelated_set"],
            b_wave1=rj["wave1"],
            b_tv_guard=rj["tv_only_guard"],
            ov_all=oa_v,
            ov_tv=ot_v,
            r_all=f"{ra_v:.5f}",
            r_tv=f"{rt_v:.5f}",
            z_all=f"{za_v:.3f}",
            z_tv=f"{zt_v:.3f}",
        ))

    denom = dict(
        sweep=sweep_name,
        pool=pool_name,
        tested_total=tested,
        held_pairs_separated=held_excl,
        tested_nonheld=tested - held_excl,
        assessable_nonheld=assessable,
        assessable_nonheld_tv_guarded=tv_guarded_assess,
        nominated_nonheld=nominated_nonheld,
        nominated_nonheld_clean_udg=nominated_nonheld_clean,
        nominated_held=nominated_held,
    )
    return denom, lead_rows


def run_stage2_batch(
    bundle_dir: Path,
    emb_npz: Path,
    out_dir: Path,
    pairs: list[tuple[str, str]],
    workers: int = 4,
    peer_min_ratio: float = 0.94,
) -> Path | None:
    if not pairs:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    pairs_tsv = out_dir / "targets.tsv"
    with pairs_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["a", "b"])
        for a, b in pairs:
            w.writerow([a, b])

    val_out = out_dir / "stage2"
    if val_out.exists():
        import shutil
        shutil.rmtree(val_out)

    cmd = [
        sys.executable, "-m", "tools.stage2_validate",
        "--bundle", str(bundle_dir),
        "--embedding", str(emb_npz),
        "--pairs-tsv", str(pairs_tsv),
        "--out", str(val_out),
        "--het-policy", "reject",
        "--no-region-exclusions",  # bundle markers are already pre-filtered to 704,968
        "--peer-k", "30",
        "--peer-min-snps", "200000",
        "--peer-min-ratio", str(peer_min_ratio),
        "--peer-exclude-col", "source_group=medieval_jewish",
        "--peer-exclude-col", "tv_only_guard=1",
        "--peer-exclude-col", "identity_held=1",
        "--peer-exclude-col", "unrelated_set=0",
        "--null-peers", "15",
        "--min-cm", "8.0",
        "--with-pedigree-model",
        "--with-genetic-kinship",
        "--loco",
        "--workers", str(workers),
    ]
    print("Running Stage-2:", " ".join(cmd), flush=True)
    t0 = time.monotonic()
    s2_env = dict(os.environ)
    s2_env["OPENBLAS_NUM_THREADS"] = "1"
    s2_env["OMP_NUM_THREADS"] = "1"
    s2_env["MKL_NUM_THREADS"] = "1"
    subprocess.run(cmd, check=True, env=s2_env)
    print(f"Stage-2 finished ({len(pairs)} pairs) in {time.monotonic() - t0:.1f}s", flush=True)
    return val_out / "validation_summary.tsv"


def select_stage2_pairs(leads: list[dict], max_nonqual: int = 25, max_total: int = 40) -> list[tuple[str, str]]:
    """Select all qualifying non-held leads (preferring UDG-clean + top TV) + top cross-era tail."""
    seen: set[tuple[str, str]] = set()
    chosen: list[tuple[str, str]] = []
    # First: all qualifying clean-UDG non-held leads (up to max_total)
    for r in leads:
        if r["identity_held"] == 1:
            continue
        if r["qualifies"] == 1 and r["a_tv_guard"] == "0" and r["b_tv_guard"] == "0":
            k = tuple(sorted((r["a"], r["b"])))
            if k not in seen:
                seen.add(k)
                chosen.append((r["a"], r["b"]))
            if len(chosen) >= max_total:
                return chosen
    # Second: qualifying tv-guarded leads (e.g. Norwich_clean or non-UDG Akbari)
    for r in leads:
        if r["identity_held"] == 1:
            continue
        if r["qualifies"] == 1:
            k = tuple(sorted((r["a"], r["b"])))
            if k not in seen:
                seen.add(k)
                chosen.append((r["a"], r["b"]))
            if len(chosen) >= max_total:
                return chosen
    # Third: top ranked leads (preferring z_tv >= 1.5, ensuring at least max_nonqual total)
    for r in leads:
        if r["identity_held"] == 1:
            continue
        if len(chosen) >= max_nonqual:
            break
        k = tuple(sorted((r["a"], r["b"])))
        if k not in seen:
            seen.add(k)
            chosen.append((r["a"], r["b"]))
    return chosen


def parse_stage2_results(val_dir: Path, sweep_name: str, pool_name: str) -> tuple[list[dict], list[dict]]:
    sum_path = val_dir / "stage2" / "validation_summary.tsv"
    tracts_path = val_dir / "stage2" / "tracts.tsv"
    if not sum_path.exists():
        return [], []
    out_sum = []
    with sum_path.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            # Apply pre-registered numerical pass gate
            long4 = float(r.get("longest_4way_cm", 0) or 0)
            z_all0 = int(r.get("zero_null_tracts_all", 0) or 0)
            z_tv0 = int(r.get("zero_null_tracts_tv", 0) or 0)
            sub_ok = int(r.get("common_4way_sub_both6", 0) or 0) >= 5 or int(r.get("genome_sub_both6", 0) or 0) >= 5
            gk_tv = r.get("gk_best_tv", "unrelated")
            loco_tv = r.get("loco_tv", "0/22")
            stable_tv = int(gk_tv != "unrelated" and loco_tv == "22/22")
            num_pass = int(long4 >= 12.0 and z_all0 >= 1 and z_tv0 >= 1 and sub_ok and stable_tv == 1)
            row = dict(sweep=sweep_name, pool=pool_name, numerical_pass=num_pass, stable_tv=stable_tv)
            row.update(r)
            out_sum.append(row)

    out_tracts = []
    if tracts_path.exists():
        with tracts_path.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                row = dict(sweep=sweep_name, pool=pool_name)
                row.update(r)
                out_tracts.append(row)
    return out_sum, out_tracts


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-full-fit", action="store_true")
    args = ap.parse_args()

    print(
        f"Toolkit versions: adaptive_kinship={adaptive_kinship.__version__}, "
        f"genetic_kinship={genetic_kinship.__version__}, "
        f"genetic_network={genetic_network.__version__}",
        flush=True,
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cal_rows: list[dict] = []
    denom_rows: list[dict] = []
    all_lead_rows: list[dict] = []
    val_sum_rows: list[dict] = []
    val_tract_rows: list[dict] = []

    # =========================================================================
    # SWEEP 2: SE-LOCAL OOF-SVD (2,454 SE + 42 MJ = 2,496; basis = 2,170 SE)
    # =========================================================================
    se_bundle = args.work_dir / "bundle_se_mj"
    se_fit_dir = args.work_dir / "fit_se_mj"
    se_rows, se_fit = run_oof_fit(se_bundle, se_fit_dir, "sweep2_se_local", rank=25)
    for c in se_fit["calibration"]:
        cal_rows.append(dict(sweep="sweep2_se_local", profiles=len(se_rows), basis=se_fit["basis_profiles"], **c))

    se_mj_idx = [i for i, r in enumerate(se_rows) if r["source_group"] == "medieval_jewish"]
    se_ak_idx = [i for i, r in enumerate(se_rows) if r["source_group"] == "akbari_capture"]
    se_w1_idx = [i for i, r in enumerate(se_rows) if r["wave1"] == "1"]
    se_other_idx = [i for i, r in enumerate(se_rows) if r["source_group"] == "akbari_capture" and r["wave1"] == "0"]
    assert len(se_mj_idx) == 42 and len(se_ak_idx) == 2454 and len(se_w1_idx) == 27 and len(se_other_idx) == 2427

    d_mj_se, l_mj_se = extract_bipartite_pool(se_rows, se_fit, se_mj_idx, se_ak_idx, "mj_vs_se", "sweep2_se_local", top_k=60)
    d_w1_ext, l_w1_ext = extract_bipartite_pool(se_rows, se_fit, se_w1_idx, se_other_idx, "wave1_vs_other_se", "sweep2_se_local", top_k=60)
    d_w1_int, l_w1_int = extract_bipartite_pool(se_rows, se_fit, se_w1_idx, se_w1_idx, "wave1_internal", "sweep2_se_local", symmetric=True, top_k=30)
    denom_rows.extend([d_mj_se, d_w1_ext, d_w1_int])
    all_lead_rows.extend(l_mj_se + l_w1_ext + l_w1_int)

    # Save SE-local top Wave1 internal/external & MJ leads immediately
    print(f"[Sweep2 SE-local] MJ x SE: nominated={d_mj_se['nominated_nonheld']} (clean={d_mj_se['nominated_nonheld_clean_udg']})", flush=True)
    print(f"[Sweep2 SE-local] Wave1 x other SE: nominated={d_w1_ext['nominated_nonheld']} (clean={d_w1_ext['nominated_nonheld_clean_udg']})", flush=True)
    print(f"[Sweep2 SE-local] Wave1 internal: nominated={d_w1_int['nominated_nonheld']}", flush=True)

    # Release large SE fit matrices before Stage-2
    del se_fit

    # Stage-2 validation on SE-local leads (MJ x SE, Wave1 x other SE, Wave1 internal top 5)
    s2_mj_se_pairs = select_stage2_pairs(l_mj_se, max_nonqual=25, max_total=35)
    s2_w1_ext_pairs = select_stage2_pairs(l_w1_ext, max_nonqual=20, max_total=35)
    s2_w1_int_pairs = select_stage2_pairs(l_w1_int, max_nonqual=5, max_total=10)

    for tag, pool_label, plist in [
        ("val_se_mj", "mj_vs_se", s2_mj_se_pairs),
        ("val_se_w1_ext", "wave1_vs_other_se", s2_w1_ext_pairs),
        ("val_se_w1_int", "wave1_internal", s2_w1_int_pairs),
    ]:
        vdir = args.work_dir / tag
        run_stage2_batch(se_bundle, se_fit_dir / "embedding.npz", vdir, plist, workers=args.workers)
        vs, vt = parse_stage2_results(vdir, "sweep2_se_local", pool_label)
        val_sum_rows.extend(vs)
        val_tract_rows.extend(vt)

    # =========================================================================
    # SWEEP 1: FULL AKBARI OOF-SVD (9,426 Akbari + 42 MJ = 9,468; basis = 7,876)
    # =========================================================================
    if not args.skip_full_fit:
        full_bundle = args.work_dir / "bundle_full_mj"
        full_fit_dir = args.work_dir / "fit_full_mj"
        full_rows, full_fit = run_oof_fit(full_bundle, full_fit_dir, "sweep1_full_akbari", rank=25)
        for c in full_fit["calibration"]:
            cal_rows.append(dict(sweep="sweep1_full_akbari", profiles=len(full_rows), basis=full_fit["basis_profiles"], **c))

        f_mj_idx = [i for i, r in enumerate(full_rows) if r["source_group"] == "medieval_jewish"]
        f_ak_idx = [i for i, r in enumerate(full_rows) if r["source_group"] == "akbari_capture"]
        f_w1_idx = [i for i, r in enumerate(full_rows) if r["wave1"] == "1"]
        f_nonse_idx = [i for i, r in enumerate(full_rows) if r["source_group"] == "akbari_capture" and r["region"] != "SE"]
        assert len(f_mj_idx) == 42 and len(f_ak_idx) == 9426 and len(f_w1_idx) == 27

        d_mj_full, l_mj_full = extract_bipartite_pool(full_rows, full_fit, f_mj_idx, f_ak_idx, "mj_vs_full_akbari", "sweep1_full_akbari", top_k=80)
        d_w1_nonse, l_w1_nonse = extract_bipartite_pool(full_rows, full_fit, f_w1_idx, f_nonse_idx, "wave1_vs_nonse_akbari", "sweep1_full_akbari", top_k=40)
        denom_rows.extend([d_mj_full, d_w1_nonse])
        all_lead_rows.extend(l_mj_full + l_w1_nonse)

        print(f"[Sweep1 Full Akbari] MJ x Full: nominated={d_mj_full['nominated_nonheld']} (clean={d_mj_full['nominated_nonheld_clean_udg']})", flush=True)
        print(f"[Sweep1 Full Akbari] Wave1 x non-SE: nominated={d_w1_nonse['nominated_nonheld']} (clean={d_w1_nonse['nominated_nonheld_clean_udg']})", flush=True)
        del full_fit

        # Stage-2 validation on Full Akbari MJ leads + any qualifying Wave1 x non-SE leads
        s2_mj_full_pairs = select_stage2_pairs(l_mj_full, max_nonqual=25, max_total=35)
        vdir_f = args.work_dir / "val_full_mj"
        run_stage2_batch(full_bundle, full_fit_dir / "embedding.npz", vdir_f, s2_mj_full_pairs, workers=args.workers)
        vs, vt = parse_stage2_results(vdir_f, "sweep1_full_akbari", "mj_vs_full_akbari")
        val_sum_rows.extend(vs)
        val_tract_rows.extend(vt)

        s2_w1_nonse_pairs = select_stage2_pairs(l_w1_nonse, max_nonqual=5, max_total=15)
        vdir_wn = args.work_dir / "val_full_w1_nonse"
        run_stage2_batch(full_bundle, full_fit_dir / "embedding.npz", vdir_wn, s2_w1_nonse_pairs, workers=args.workers)
        vs, vt = parse_stage2_results(vdir_wn, "sweep1_full_akbari", "wave1_vs_nonse_akbari")
        val_sum_rows.extend(vs)
        val_tract_rows.extend(vt)

    # Reconcile validation counts into pool denominators
    val_counts: dict[tuple[str, str], tuple[int, int]] = {}
    for r in val_sum_rows:
        k = (r["sweep"], r["pool"])
        nv, npass = val_counts.get(k, (0, 0))
        val_counts[k] = (nv + 1, npass + int(r["numerical_pass"]))
    for d in denom_rows:
        nv, npass = val_counts.get((d["sweep"], d["pool"]), (0, 0))
        d["stage2_validated"] = nv
        d["stage2_numerical_pass"] = npass

    write_tsv(args.out_dir / "kinship_calibration.tsv", list(cal_rows[0].keys()), cal_rows)
    write_tsv(args.out_dir / "pool_denominators.tsv", list(denom_rows[0].keys()), denom_rows)
    write_tsv(args.out_dir / "kinship_leads_ranked.tsv", list(all_lead_rows[0].keys()), all_lead_rows)
    if val_sum_rows:
        # Union of all keys preserving order
        vfields: list[str] = []
        for r in val_sum_rows:
            for k in r.keys():
                if k not in vfields:
                    vfields.append(k)
        write_tsv(args.out_dir / "stage2_validation_summary.tsv", vfields, val_sum_rows)
    if val_tract_rows:
        tfields: list[str] = []
        for r in val_tract_rows:
            for k in r.keys():
                if k not in tfields:
                    tfields.append(k)
        write_tsv(args.out_dir / "stage2_tracts.tsv", tfields, val_tract_rows)

    print("Wrote all kinship & Stage-2 outputs to", args.out_dir, flush=True)


if __name__ == "__main__":
    main()
