#!/usr/bin/env python3
"""Calibrated addendum screen for Track 3 (Section 5 of DESIGN.md).

Evaluates:
  1. Direct contributor-to-contributor raw TV OH verification on all 10 flagged B1 core pairs.
  2. Empirically calibrated Module B2 (14,392 non-Jewish x 145 Jewish cores at core_llr >= 1.50)
     with per-half OH checks, hotspot audit, and LOCO PC1..PC10 checks.
  3. Empirically calibrated Module C2 (11 Tàrrega x 14,166 non-Jewish cores at core_llr >= 1.50)
     with Mediterranean/European peer checks and per-half OH verification.
  4. Empirically calibrated Module C1 unlinked medieval Jewish leads (core_llr >= 1.00, top 0.5%
     non-Jewish tail, per-half OH verification, separating Hvar controls I33809/I33893).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from adaptive_kinship.baselines import fit_loco_pca_suite, project_pca_ridge
from adaptive_kinship.packed import load_tv_map, unpack_dosage
from genetic_network.identity import Registry

from run_audit import (
    MED_PANELS,
    load_markers_full,
    make_core_blocks,
    read_tsv,
    score_targets_on_core,
    unpack_packed_rows,
    write_tsv,
)

HVAR_MIDS = {"I33809", "I33893"}


def compute_half_oh_vs_contributors(
    target_chr_dos: np.ndarray,
    contrib_chr_dos: np.ndarray,
    tv_bps: np.ndarray,
    bp0: int,
    bp1: int,
) -> dict:
    """Compute full-core and per-half OH rates/ratios against best fit contributor."""
    mid_bp = (bp0 + bp1) // 2
    in_mask = (tv_bps >= bp0) & (tv_bps <= bp1)
    h1_mask = (tv_bps >= bp0) & (tv_bps <= mid_bp)
    h2_mask = (tv_bps > mid_bp) & (tv_bps <= bp1)
    out_mask = ~in_mask

    best = None
    t_in = target_chr_dos[in_mask]
    t_h1 = target_chr_dos[h1_mask]
    t_h2 = target_chr_dos[h2_mask]
    t_out = target_chr_dos[out_mask]

    for ci in range(contrib_chr_dos.shape[0]):
        c_in = contrib_chr_dos[ci, in_mask]
        both_in = ((t_in == 0) | (t_in == 2)) & ((c_in == 0) | (c_in == 2))
        n_in = int(both_in.sum())
        if n_in < 40:
            continue
        oh_in = int((t_in[both_in] != c_in[both_in]).sum())

        c_out = contrib_chr_dos[ci, out_mask]
        both_out = ((t_out == 0) | (t_out == 2)) & ((c_out == 0) | (c_out == 2))
        n_out = int(both_out.sum())
        if n_out < 100:
            continue
        oh_out = int((t_out[both_out] != c_out[both_out]).sum())
        r_out = max(oh_out / n_out, 1e-6)
        r_in = oh_in / n_in
        ratio = r_in / r_out

        c_h1 = contrib_chr_dos[ci, h1_mask]
        b_h1 = ((t_h1 == 0) | (t_h1 == 2)) & ((c_h1 == 0) | (c_h1 == 2))
        n_h1 = int(b_h1.sum())
        oh_h1 = int((t_h1[b_h1] != c_h1[b_h1]).sum()) if n_h1 else 0
        r_h1 = (oh_h1 / n_h1) / r_out if n_h1 >= 15 else float("nan")

        c_h2 = contrib_chr_dos[ci, h2_mask]
        b_h2 = ((t_h2 == 0) | (t_h2 == 2)) & ((c_h2 == 0) | (c_h2 == 2))
        n_h2 = int(b_h2.sum())
        oh_h2 = int((t_h2[b_h2] != c_h2[b_h2]).sum()) if n_h2 else 0
        r_h2 = (oh_h2 / n_h2) / r_out if n_h2 >= 15 else float("nan")

        cand = {
            "ci": ci,
            "oh_in": oh_in,
            "n_in": n_in,
            "oh_out_rate": r_out,
            "oh_ratio": ratio,
            "oh_h1": oh_h1,
            "n_h1": n_h1,
            "oh_h1_ratio": r_h1,
            "oh_h2": oh_h2,
            "n_h2": n_h2,
            "oh_h2_ratio": r_h2,
        }
        if best is None or cand["oh_ratio"] < best["oh_ratio"]:
            best = cand
    if best is None:
        return {
            "ci": -1,
            "oh_in": -1,
            "n_in": 0,
            "oh_out_rate": float("nan"),
            "oh_ratio": float("nan"),
            "oh_h1": -1,
            "n_h1": 0,
            "oh_h1_ratio": float("nan"),
            "oh_h2": -1,
            "n_h2": 0,
            "oh_h2_ratio": float("nan"),
        }
    return best


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--expected-collection", required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--atlas-store", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--tarrega-map-npz", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir = args.out_dir
    registry = Registry(args.release_dir, collection=args.expected_collection)

    reg_people = {}
    jewish_prim_links = []
    with (args.release_dir / "merged.jsonl").open("r", encoding="utf8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                reg_people[rec["id"]] = rec
            elif rec.get("kind") == "link" and (
                rec.get("map_id") == "grch37_jewish_imputed" or rec.get("network") == "jewish"
            ):
                jewish_prim_links.append(rec)
    jewish_exp_links = []
    with (args.release_dir / "alternatives" / "jewish-exploratory.jsonl").open("r", encoding="utf8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "link":
                jewish_exp_links.append(rec)

    panel_rows = read_tsv(args.panel_dir / "panel.tsv")
    gid_to_row = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}
    sel_all = registry.screen([(r["genetic_id"], r["master_id"]) for r in panel_rows])
    screened_indices = np.asarray(sel_all.indices, dtype=np.int64)

    markers = load_markers_full(args.panel_dir / "markers.snp")
    n_markers = markers["n_markers"]
    chrom_arr = markers["chrom"]
    cm_arr = markers["cm"]
    bp_arr = markers["bp"]
    tv_arr = markers["is_tv"]
    chr_tv_cols = {c: np.flatnonzero((chrom_arr == c) & tv_arr) for c in range(1, 23)}

    store = args.atlas_store
    store_people = {}
    with gzip.open(store / "person_registry.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            store_people[r["person_id"]] = r

    ibd_vertices = {}
    jewish_vids, nonjewish_vids = [], []
    with gzip.open(store / "pattern_vertices.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            if r["builder"] == "ibd_clade":
                ibd_vertices[r["vertex_id"]] = r
                if "grch37_jewish_imputed" in r.get("metadata", {}).get("source_maps", []):
                    jewish_vids.append(r["vertex_id"])
                else:
                    nonjewish_vids.append(r["vertex_id"])

    inc_by_vtx = defaultdict(list)
    with gzip.open(store / "person_pattern_incidences.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("supported"):
                inc_by_vtx[r["vertex_id"]].append(r["person_id"])

    mid_to_panel_row = {}
    for i in screened_indices:
        r = panel_rows[i]
        mid_to_panel_row[r["master_id"]] = (int(i), r)
    # Also map excluded Erfurt warning rows
    j_focus = sorted(
        {pid for pid, p in reg_people.items() if p.get("root") and "jewish" in (p.get("root_in") or [])}
        | {l[k] for l in jewish_prim_links + jewish_exp_links for k in ("a", "b")}
    )
    jewish_focus_mids = {reg_people[g].get("master_id", g) for g in j_focus}
    for g in j_focus:
        if g in gid_to_row:
            idx = gid_to_row[g]
            mid_to_panel_row[panel_rows[idx]["master_id"]] = (idx, panel_rows[idx])

    bundle_npz = np.load(args.panel_dir / "panel.npz", allow_pickle=False)
    packed_mat = bundle_npz["packed_mat"]
    prof_npz = np.load(store / "profiles.npz", allow_pickle=False)

    # Tàrrega mapped onto 1,243,531 grid
    tmap = np.load(args.tarrega_map_npz, allow_pickle=False)
    pos_map = markers["pos_map"]
    map_to_bundle = np.asarray(
        [pos_map[(c, b)] for c, b in zip(tmap["chrom"].tolist(), tmap["bp37"].tolist())],
        dtype=np.int64,
    )
    roq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    roq_ids = [str(x) for x in roq_npz["individuals"].tolist()]
    roq_dos_full = np.full((len(roq_ids), n_markers), 3, dtype=np.uint8)
    roq_dos_full[:, map_to_bundle] = roq_npz["merged_geno"]

    # =========================================================================
    # 1. Direct Contributor-to-Contributor Raw TV OH Verification on 10 Flagged B1 Pairs
    # =========================================================================
    b1_in = read_tsv(out_dir / "crossmap_core_pairs.tsv")
    b1_flagged = [r for r in b1_in if r["flagged"] == "1"]
    b1_ver_rows = []
    for r in b1_flagged:
        jvid, nvid = r["jewish_vid"], r["nonjewish_vid"]
        c = int(r["chrom"])
        jv, nv = ibd_vertices[jvid], ibd_vertices[nvid]
        jcols = prof_npz[f"{jv['profile_digest']}__cols"]
        ncols = prof_npz[f"{nv['profile_digest']}__cols"]
        ov_bp0 = max(int(bp_arr[jcols[0]]), int(bp_arr[ncols[0]]))
        ov_bp1 = min(int(bp_arr[jcols[-1]]), int(bp_arr[ncols[-1]]))
        jmids = inc_by_vtx[jvid]
        nmids = inc_by_vtx[nvid]
        jrows = [mid_to_panel_row[m][0] for m in jmids if m in mid_to_panel_row]
        nrows = [mid_to_panel_row[m][0] for m in nmids if m in mid_to_panel_row]
        tv_cols_c = chr_tv_cols[c]
        tv_bps_c = bp_arr[tv_cols_c]
        jdos = unpack_dosage(packed_mat, np.asarray(jrows, dtype=np.int64), tv_cols_c)
        ndos = unpack_dosage(packed_mat, np.asarray(nrows, dtype=np.int64), tv_cols_c)
        is_hvar_only = int(set(jmids).issubset(HVAR_MIDS))

        best_pair = None
        all_ratios = []
        for ji, jm in enumerate(jmids):
            if jm not in mid_to_panel_row:
                continue
            for ni, nm in enumerate(nmids):
                if nm not in mid_to_panel_row:
                    continue
                res = compute_half_oh_vs_contributors(ndos[ni], jdos[ji : ji + 1], tv_bps_c, ov_bp0, ov_bp1)
                if not math.isnan(res["oh_ratio"]):
                    all_ratios.append(res["oh_ratio"])
                    if best_pair is None or res["oh_ratio"] < best_pair[0]["oh_ratio"]:
                        best_pair = (res, jm, nm)
        bp_res, bjm, bnm = best_pair if best_pair else ({}, "", "")
        b1_ver_rows.append(
            {
                "jewish_vid": jvid,
                "nonjewish_vid": nvid,
                "chrom": c,
                "ov_cm": r["ov_cm"],
                "ov_bp_span": f"{ov_bp0}-{ov_bp1}",
                "weighted_cosine": r["weighted_cosine"],
                "shared_interior_sld": r["shared_interior_sld"],
                "is_hvar_control_core": is_hvar_only,
                "nonjewish_panels": r["nonjewish_panels"],
                "jewish_contributors": ",".join(jmids),
                "nonjewish_contributors": ",".join(nmids[:6]),
                "n_contributor_pairs": len(all_ratios),
                "median_pair_oh_ratio": f"{float(np.median(all_ratios)):.4f}" if all_ratios else "NA",
                "best_pair": f"{bjm}x{bnm}",
                "best_oh_in": bp_res.get("oh_in", -1),
                "best_n_in": bp_res.get("n_in", 0),
                "best_oh_ratio": f"{bp_res['oh_ratio']:.4f}" if bp_res and not math.isnan(bp_res["oh_ratio"]) else "NA",
                "best_h1_ratio": f"{bp_res['oh_h1_ratio']:.4f}" if bp_res and not math.isnan(bp_res["oh_h1_ratio"]) else "NA",
                "best_h2_ratio": f"{bp_res['oh_h2_ratio']:.4f}" if bp_res and not math.isnan(bp_res["oh_h2_ratio"]) else "NA",
            }
        )
    write_tsv(
        out_dir / "b1_flagged_raw_tv_audit.tsv",
        [
            "jewish_vid",
            "nonjewish_vid",
            "chrom",
            "ov_cm",
            "ov_bp_span",
            "weighted_cosine",
            "shared_interior_sld",
            "is_hvar_control_core",
            "nonjewish_panels",
            "jewish_contributors",
            "nonjewish_contributors",
            "n_contributor_pairs",
            "median_pair_oh_ratio",
            "best_pair",
            "best_oh_in",
            "best_n_in",
            "best_oh_ratio",
            "best_h1_ratio",
            "best_h2_ratio",
        ],
        b1_ver_rows,
    )
    print(f"[Calibrated B1] audited {len(b1_ver_rows)} flagged core pairs")

    # =========================================================================
    # 2. Empirically Calibrated Module B2 (core_llr >= 1.50, h1 > 0.25, h2 > 0.25)
    # =========================================================================
    nj_screened_rows = np.asarray(
        [i for i in screened_indices if panel_rows[i]["master_id"] not in jewish_focus_mids],
        dtype=np.int64,
    )
    nj_owning_panels = [panel_rows[i]["owning_panel"] or "unknown" for i in nj_screened_rows]
    panel_to_local = defaultdict(list)
    for li, op in enumerate(nj_owning_panels):
        panel_to_local[op].append(li)
    panel_to_local = {k: np.asarray(v, dtype=np.int64) for k, v in panel_to_local.items()}

    j_cores_by_chr = defaultdict(list)
    for jvid in jewish_vids:
        j_cores_by_chr[ibd_vertices[jvid]["chrom"]].append(jvid)

    b2_cal_rows = []
    b2_hotspot_ge15 = {}
    b2_raw_ge15 = 0
    b2_assessable = 0

    for chrom in sorted(j_cores_by_chr.keys()):
        vids_c = j_cores_by_chr[chrom]
        tv_cols_c = chr_tv_cols[chrom]
        tv_bps_c = bp_arr[tv_cols_c]
        u_set = set(tv_cols_c.tolist())
        fit_r_set = set()
        for jvid in vids_c:
            jv = ibd_vertices[jvid]
            u_set.update(prof_npz[f"{jv['profile_digest']}__cols"].tolist())
            for fm in inc_by_vtx[jvid]:
                if fm in mid_to_panel_row:
                    fit_r_set.add(mid_to_panel_row[fm][0])
        u_cols = np.asarray(sorted(u_set), dtype=np.int64)
        col_to_u = {int(c): i for i, c in enumerate(u_cols.tolist())}
        tv_u_idx = np.asarray([col_to_u[int(c)] for c in tv_cols_c.tolist()], dtype=np.int64)

        nj_dos_u = unpack_dosage(packed_mat, nj_screened_rows, u_cols)
        fit_rows_sorted = np.asarray(sorted(fit_r_set), dtype=np.int64)
        fit_row_to_loc = {int(r): i for i, r in enumerate(fit_rows_sorted.tolist())}
        fit_dos_u = unpack_dosage(packed_mat, fit_rows_sorted, u_cols)

        for jvid in vids_c:
            jv = ibd_vertices[jvid]
            pd = jv["profile_digest"]
            cols = prof_npz[f"{pd}__cols"]
            p2_h1 = prof_npz[f"{pd}__p2_h1"]
            p2_h0 = prof_npz[f"{pd}__p2_h0"]
            mu = prof_npz[f"{pd}__mu"]
            ll2 = np.log(np.clip(p2_h1, 1e-12, 1.0) / np.clip(p2_h0, 1e-12, 1.0))
            ll0 = np.log(np.clip(1.0 - p2_h1, 1e-12, 1.0) / np.clip(1.0 - p2_h0, 1e-12, 1.0))
            is_rare = (mu < 0.05) | (mu > 0.95)
            block, n_blocks = make_core_blocks(cm_arr[cols])
            cu = np.asarray([col_to_u[int(c)] for c in cols.tolist()], dtype=np.int64)

            c_llr, h1, h2, n_obs, n_h1, n_h2 = score_targets_on_core(
                nj_dos_u[:, cu], ll2, ll0, block, n_blocks, is_rare
            )
            assess = (n_obs >= 100) & (n_h1 >= 40) & (n_h2 >= 40)
            b2_assessable += int(assess.sum())
            pass_mask = assess & (c_llr >= 1.50) & (h1 > 0.25) & (h2 > 0.25)
            n_pass_v = int(pass_mask.sum())
            b2_hotspot_ge15[jvid] = n_pass_v
            b2_raw_ge15 += n_pass_v
            if n_pass_v == 0:
                continue

            jmids = inc_by_vtx[jvid]
            is_hvar_only = int(set(jmids).issubset(HVAR_MIDS))
            is_hotspot = int(n_pass_v > 5)
            bp0, bp1 = int(bp_arr[cols[0]]), int(bp_arr[cols[-1]])
            contrib_locs = [fit_row_to_loc[mid_to_panel_row[fm][0]] for fm in jmids if fm in mid_to_panel_row]
            contrib_chr_tv = fit_dos_u[contrib_locs][:, tv_u_idx]

            # Record all passing rows on non-hotspot cores (and top-2 on hotspots for audit)
            cand_idx = np.flatnonzero(pass_mask)
            if is_hotspot:
                order = np.argsort(-c_llr[cand_idx])
                cand_idx = cand_idx[order[:2]]

            for li in cand_idx.tolist():
                op = nj_owning_panels[li]
                peer_idx = panel_to_local[op]
                peer_ass = peer_idx[assess[peer_idx]]
                peer_rank = int((c_llr[peer_ass] > c_llr[li]).sum()) + 1
                peer_n = int(len(peer_ass))
                oh = compute_half_oh_vs_contributors(nj_dos_u[li, tv_u_idx], contrib_chr_tv, tv_bps_c, bp0, bp1)
                best_cmid = jmids[oh["ci"]] if 0 <= oh["ci"] < len(jmids) else ""
                pr = panel_rows[nj_screened_rows[li]]
                passes_gate = int(
                    (not is_hotspot)
                    and (not is_hvar_only)
                    and (not math.isnan(oh["oh_ratio"]))
                    and oh["n_in"] >= 50
                    and oh["oh_ratio"] <= 0.70
                    and (not math.isnan(oh["oh_h1_ratio"]))
                    and oh["oh_h1_ratio"] <= 0.80
                    and (not math.isnan(oh["oh_h2_ratio"]))
                    and oh["oh_h2_ratio"] <= 0.80
                    and (peer_rank <= 2 or (peer_n >= 100 and peer_rank / peer_n <= 0.01))
                )
                b2_cal_rows.append(
                    {
                        "jewish_vid": jvid,
                        "is_hvar_control_core": is_hvar_only,
                        "chrom": chrom,
                        "start_cm": f"{jv['start_cm']:.1f}",
                        "end_cm": f"{jv['end_cm']:.1f}",
                        "bp_span": f"{bp0}-{bp1}",
                        "fit_contributors": ",".join(jmids),
                        "core_pass_count_ge1p5": n_pass_v,
                        "is_hotspot": is_hotspot,
                        "target_gid": pr["genetic_id"],
                        "target_master": pr["master_id"],
                        "owning_panel": op,
                        "is_med_panel": int(op in MED_PANELS),
                        "country": pr["country"],
                        "site": pr["site"],
                        "mean_ce": pr["mean_ce"],
                        "udg": pr["udg"],
                        "n_obs_tv": int(n_obs[li]),
                        "core_llr": f"{c_llr[li]:.3f}",
                        "half1_llr": f"{h1[li]:.3f}",
                        "half2_llr": f"{h2[li]:.3f}",
                        "peer_rank": peer_rank,
                        "peer_n": peer_n,
                        "best_contrib": best_cmid,
                        "oh_in": oh["oh_in"],
                        "oh_n": oh["n_in"],
                        "oh_ratio": f"{oh['oh_ratio']:.4f}" if not math.isnan(oh["oh_ratio"]) else "NA",
                        "oh_h1_ratio": f"{oh['oh_h1_ratio']:.4f}" if not math.isnan(oh["oh_h1_ratio"]) else "NA",
                        "oh_h2_ratio": f"{oh['oh_h2_ratio']:.4f}" if not math.isnan(oh["oh_h2_ratio"]) else "NA",
                        "passes_calibrated_gate": passes_gate,
                        "global_row_idx": int(nj_screened_rows[li]),
                    }
                )

    b2_cal_pass = [r for r in b2_cal_rows if r["passes_calibrated_gate"] == 1]
    if b2_cal_pass:
        ref_mids = {pid for pid, p in store_people.items() if p["split_role"] == "reference"}
        ref_rows = np.asarray(
            [i for i in screened_indices if panel_rows[i]["master_id"] in ref_mids],
            dtype=np.int64,
        )
        tv_map = load_tv_map(args.panel_dir / "markers.snp")
        pass_chroms = sorted({r["chrom"] for r in b2_cal_pass})
        suite = fit_loco_pca_suite(packed_mat, tv_map, ref_rows, pass_chroms)
        pass_row_set = sorted({r["global_row_idx"] for r in b2_cal_pass})
        j_fit_rows = sorted(
            {mid_to_panel_row[m][0] for r in b2_cal_pass for m in r["fit_contributors"].split(",") if m in mid_to_panel_row}
        )
        proj_rows = np.asarray(sorted(set(pass_row_set) | set(j_fit_rows)), dtype=np.int64)
        proj_map = {int(r): i for i, r in enumerate(proj_rows.tolist())}
        for ch in pass_chroms:
            coords, cov = project_pca_ridge(packed_mat, proj_rows, suite[ch])
            for r in b2_cal_pass:
                if r["chrom"] != ch:
                    continue
                ti = proj_map[r["global_row_idx"]]
                j_coords = [
                    coords[proj_map[mid_to_panel_row[m][0]]]
                    for m in r["fit_contributors"].split(",")
                    if m in mid_to_panel_row
                ]
                dist = float(np.linalg.norm(coords[ti] - np.mean(j_coords, axis=0)))
                r["loco_pc_dist_to_jewish"] = f"{dist:.3f}"
                r["loco_pc_cov"] = f"{float(cov[ti]):.3f}"
    for r in b2_cal_rows:
        r.setdefault("loco_pc_dist_to_jewish", "NA")
        r.setdefault("loco_pc_cov", "NA")
        r.pop("global_row_idx", None)

    b2_cal_rows.sort(
        key=lambda r: (r["passes_calibrated_gate"], -r["is_hotspot"], -r["is_hvar_control_core"], float(r["core_llr"])),
        reverse=True,
    )
    write_tsv(
        out_dir / "b2_calibrated_nonjewish_hits.tsv",
        [
            "jewish_vid",
            "is_hvar_control_core",
            "chrom",
            "start_cm",
            "end_cm",
            "bp_span",
            "fit_contributors",
            "core_pass_count_ge1p5",
            "is_hotspot",
            "target_gid",
            "target_master",
            "owning_panel",
            "is_med_panel",
            "country",
            "site",
            "mean_ce",
            "udg",
            "n_obs_tv",
            "core_llr",
            "half1_llr",
            "half2_llr",
            "peer_rank",
            "peer_n",
            "best_contrib",
            "oh_in",
            "oh_n",
            "oh_ratio",
            "oh_h1_ratio",
            "oh_h2_ratio",
            "loco_pc_dist_to_jewish",
            "loco_pc_cov",
            "passes_calibrated_gate",
        ],
        b2_cal_rows,
    )
    print(
        f"[Calibrated B2] raw_ge1.5={b2_raw_ge15} hotspots={sum(1 for v in b2_hotspot_ge15.values() if v > 5)} "
        f"saved={len(b2_cal_rows)} passes_full_gate={len(b2_cal_pass)}"
    )

    # =========================================================================
    # 3. Empirically Calibrated Module C2 (11 Tàrrega x 14,166 non-Jewish cores at >= 1.50)
    # =========================================================================
    med_peer_rows = np.asarray(
        [
            i
            for i in nj_screened_rows
            if panel_rows[i]["owning_panel"]
            in {"roman_iberia", "roman_italy", "roman_anatolia", "medieval_mediterranean"}
        ][:120],
        dtype=np.int64,
    )
    c2_prelim = []
    for nvid in nonjewish_vids:
        nv = ibd_vertices[nvid]
        pd = nv["profile_digest"]
        cols = prof_npz[f"{pd}__cols"]
        p2_h1 = prof_npz[f"{pd}__p2_h1"]
        p2_h0 = prof_npz[f"{pd}__p2_h0"]
        mu = prof_npz[f"{pd}__mu"]
        ll2 = np.log(np.clip(p2_h1, 1e-12, 1.0) / np.clip(p2_h0, 1e-12, 1.0))
        ll0 = np.log(np.clip(1.0 - p2_h1, 1e-12, 1.0) / np.clip(1.0 - p2_h0, 1e-12, 1.0))
        is_rare = (mu < 0.05) | (mu > 0.95)
        block, n_blocks = make_core_blocks(cm_arr[cols])
        c_llr, h1, h2, n_obs, n_h1, n_h2 = score_targets_on_core(
            roq_dos_full[:, cols], ll2, ll0, block, n_blocks, is_rare
        )
        hit_idx = np.flatnonzero((n_obs >= 100) & (n_h1 >= 40) & (n_h2 >= 40) & (c_llr >= 1.50) & (h1 > 0.25) & (h2 > 0.25))
        for ti in hit_idx.tolist():
            c2_prelim.append((nvid, ti, int(n_obs[ti]), float(c_llr[ti]), float(h1[ti]), float(h2[ti]), cols, ll2, ll0, block, n_blocks, is_rare))

    c2_by_chr = defaultdict(list)
    for item in c2_prelim:
        c2_by_chr[ibd_vertices[item[0]]["chrom"]].append(item)

    c2_cal_rows = []
    for chrom, items in sorted(c2_by_chr.items()):
        tv_cols_c = chr_tv_cols[chrom]
        tv_bps_c = bp_arr[tv_cols_c]
        u_set = set(tv_cols_c.tolist())
        fit_r_set = set()
        for item in items:
            u_set.update(item[6].tolist())
            for fm in inc_by_vtx[item[0]]:
                if fm in mid_to_panel_row:
                    fit_r_set.add(mid_to_panel_row[fm][0])
        u_cols = np.asarray(sorted(u_set), dtype=np.int64)
        col_to_u = {int(c): i for i, c in enumerate(u_cols.tolist())}
        tv_u_idx = np.asarray([col_to_u[int(c)] for c in tv_cols_c.tolist()], dtype=np.int64)
        fit_rows_sorted = np.asarray(sorted(fit_r_set), dtype=np.int64)
        fit_row_to_loc = {int(r): i for i, r in enumerate(fit_rows_sorted.tolist())}
        fit_dos_u = unpack_dosage(packed_mat, fit_rows_sorted, u_cols)
        peer_dos_u = unpack_dosage(packed_mat, med_peer_rows, u_cols)
        roq_u = roq_dos_full[:, u_cols]

        for nvid, ti, n_obs_i, cllr_i, h1_i, h2_i, cols, ll2, ll0, block, n_blocks, is_rare in items:
            nv = ibd_vertices[nvid]
            cu = np.asarray([col_to_u[int(c)] for c in cols.tolist()], dtype=np.int64)
            p_llr, p_h1, p_h2, p_nobs, p_nh1, p_nh2 = score_targets_on_core(
                peer_dos_u[:, cu], ll2, ll0, block, n_blocks, is_rare
            )
            p_ass = (p_nobs >= 100) & (p_nh1 >= 40) & (p_nh2 >= 40)
            p_pass_n = int((p_ass & (p_llr >= 1.50) & (p_h1 > 0.25) & (p_h2 > 0.25)).sum())
            p_rank = int((p_llr[p_ass] > cllr_i).sum()) + 1
            p_n = int(p_ass.sum())

            nmids = inc_by_vtx[nvid]
            contrib_locs = [fit_row_to_loc[mid_to_panel_row[fm][0]] for fm in nmids if fm in mid_to_panel_row]
            bp0, bp1 = int(bp_arr[cols[0]]), int(bp_arr[cols[-1]])
            oh = compute_half_oh_vs_contributors(roq_u[ti, tv_u_idx], fit_dos_u[contrib_locs][:, tv_u_idx], tv_bps_c, bp0, bp1)
            best_cmid = nmids[oh["ci"]] if 0 <= oh["ci"] < len(nmids) else ""
            n_panels = sorted(
                {
                    mid_to_panel_row[m][1]["owning_panel"]
                    for m in nmids
                    if m in mid_to_panel_row and mid_to_panel_row[m][1]["owning_panel"]
                }
            )
            is_hotspot = int(p_pass_n > 5)
            passes_c2 = int(
                (not is_hotspot)
                and (not math.isnan(oh["oh_ratio"]))
                and oh["n_in"] >= 50
                and oh["oh_ratio"] <= 0.70
                and (not math.isnan(oh["oh_h1_ratio"]))
                and oh["oh_h1_ratio"] <= 0.80
                and (not math.isnan(oh["oh_h2_ratio"]))
                and oh["oh_h2_ratio"] <= 0.80
                and (p_rank <= 2 or (p_n >= 100 and p_rank / p_n <= 0.01))
            )
            c2_cal_rows.append(
                {
                    "tarrega_id": roq_ids[ti],
                    "nonjewish_vid": nvid,
                    "chrom": chrom,
                    "start_cm": f"{nv['start_cm']:.1f}",
                    "end_cm": f"{nv['end_cm']:.1f}",
                    "bp_span": f"{bp0}-{bp1}",
                    "nonjewish_source_maps": ",".join(nv["metadata"]["source_maps"]),
                    "nonjewish_panels": ",".join(n_panels),
                    "is_med_panel": int(bool(set(n_panels) & MED_PANELS)),
                    "fit_contributors": ",".join(nmids[:8]),
                    "n_obs_tv": n_obs_i,
                    "core_llr": f"{cllr_i:.3f}",
                    "half1_llr": f"{h1_i:.3f}",
                    "half2_llr": f"{h2_i:.3f}",
                    "med_peer_rank": p_rank,
                    "med_peer_n": p_n,
                    "med_peer_pass_ge1p5": p_pass_n,
                    "is_hotspot": is_hotspot,
                    "best_contrib": best_cmid,
                    "oh_in": oh["oh_in"],
                    "oh_n": oh["n_in"],
                    "oh_ratio": f"{oh['oh_ratio']:.4f}" if not math.isnan(oh["oh_ratio"]) else "NA",
                    "oh_h1_ratio": f"{oh['oh_h1_ratio']:.4f}" if not math.isnan(oh["oh_h1_ratio"]) else "NA",
                    "oh_h2_ratio": f"{oh['oh_h2_ratio']:.4f}" if not math.isnan(oh["oh_h2_ratio"]) else "NA",
                    "passes_calibrated_gate": passes_c2,
                }
            )

    c2_cal_rows.sort(key=lambda r: (r["passes_calibrated_gate"], -r["is_hotspot"], float(r["core_llr"])), reverse=True)
    write_tsv(
        out_dir / "c2_calibrated_tarrega_nonjewish.tsv",
        [
            "tarrega_id",
            "nonjewish_vid",
            "chrom",
            "start_cm",
            "end_cm",
            "bp_span",
            "nonjewish_source_maps",
            "nonjewish_panels",
            "is_med_panel",
            "fit_contributors",
            "n_obs_tv",
            "core_llr",
            "half1_llr",
            "half2_llr",
            "med_peer_rank",
            "med_peer_n",
            "med_peer_pass_ge1p5",
            "is_hotspot",
            "best_contrib",
            "oh_in",
            "oh_n",
            "oh_ratio",
            "oh_h1_ratio",
            "oh_h2_ratio",
            "passes_calibrated_gate",
        ],
        c2_cal_rows,
    )
    print(
        f"[Calibrated C2] raw_ge1.5={len(c2_prelim)} vetted={len(c2_cal_rows)} "
        f"passes_full_gate={sum(r['passes_calibrated_gate'] for r in c2_cal_rows)}"
    )

    # =========================================================================
    # 4. Empirically Calibrated Module C1 Unlinked Medieval Jewish Leads
    # =========================================================================
    c1_in = read_tsv(out_dir / "tarrega_erfurt_jewish_cores.tsv")
    c1_lead_cands = []
    roq_idx_map = {rid: i for i, rid in enumerate(roq_ids)}
    for r in c1_in:
        if r["known_link_class"] != "unlinked":
            continue
        fit_mids = r["fit_contributors"].split(",")
        if set(fit_mids).issubset(HVAR_MIDS):
            continue
        n_obs = int(r["n_obs_tv"])
        cllr = float(r["core_llr"])
        h1 = float(r["half1_llr"])
        h2 = float(r["half2_llr"])
        nj_ge = int(r["nj_ge_count"])
        nj_n = max(1, int(r["nj_assessable"]))
        oh_r = float(r["oh_ratio"]) if r["oh_ratio"] != "NA" else 9.9
        if n_obs >= 40 and cllr >= 1.00 and h1 > 0.15 and h2 > 0.15 and (nj_ge / nj_n <= 0.005) and oh_r <= 0.75:
            c1_lead_cands.append(r)

    # Compute exact per-half OH rates on every calibrated C1 lead
    c1_cal_rows = []
    c1_by_chr = defaultdict(list)
    for r in c1_lead_cands:
        c1_by_chr[int(r["chrom"])].append(r)

    for chrom, items in sorted(c1_by_chr.items()):
        tv_cols_c = chr_tv_cols[chrom]
        tv_bps_c = bp_arr[tv_cols_c]
        need_rows = set()
        for r in items:
            tm = r["target_master"]
            if tm not in roq_idx_map and tm in mid_to_panel_row:
                need_rows.add(mid_to_panel_row[tm][0])
            for fm in r["fit_contributors"].split(","):
                if fm in mid_to_panel_row:
                    need_rows.add(mid_to_panel_row[fm][0])
        need_sorted = np.asarray(sorted(need_rows), dtype=np.int64)
        row_loc = {int(x): i for i, x in enumerate(need_sorted.tolist())}
        dos_chr = unpack_dosage(packed_mat, need_sorted, tv_cols_c)

        for r in items:
            tm = r["target_master"]
            t_dos = (
                roq_dos_full[roq_idx_map[tm], tv_cols_c]
                if tm in roq_idx_map
                else dos_chr[row_loc[mid_to_panel_row[tm][0]]]
            )
            fmids = r["fit_contributors"].split(",")
            flocs = [row_loc[mid_to_panel_row[fm][0]] for fm in fmids if fm in mid_to_panel_row]
            bp0, bp1 = [int(x) for x in r["bp_span"].split("-")]
            oh = compute_half_oh_vs_contributors(t_dos, dos_chr[flocs], tv_bps_c, bp0, bp1)
            best_cmid = fmids[oh["ci"]] if 0 <= oh["ci"] < len(fmids) else ""
            tier = "standard" if int(r["n_obs_tv"]) >= 80 else "sparse_tier"
            both_halves_oh = int(
                (not math.isnan(oh["oh_h1_ratio"]))
                and oh["oh_h1_ratio"] <= 0.80
                and (not math.isnan(oh["oh_h2_ratio"]))
                and oh["oh_h2_ratio"] <= 0.80
                and oh["oh_ratio"] <= 0.72
            )
            out_r = dict(r)
            out_r.update(
                {
                    "calibrated_tier": tier,
                    "best_contrib_recheck": best_cmid,
                    "oh_h1": oh["oh_h1"],
                    "oh_n_h1": oh["n_h1"],
                    "oh_h1_ratio": f"{oh['oh_h1_ratio']:.4f}" if not math.isnan(oh["oh_h1_ratio"]) else "NA",
                    "oh_h2": oh["oh_h2"],
                    "oh_n_h2": oh["n_h2"],
                    "oh_h2_ratio": f"{oh['oh_h2_ratio']:.4f}" if not math.isnan(oh["oh_h2_ratio"]) else "NA",
                    "both_halves_oh_depressed": both_halves_oh,
                }
            )
            c1_cal_rows.append(out_r)

    c1_cal_rows.sort(
        key=lambda r: (r["both_halves_oh_depressed"], float(r["core_llr"])),
        reverse=True,
    )
    c1_fields = list(c1_in[0].keys()) + [
        "calibrated_tier",
        "best_contrib_recheck",
        "oh_h1",
        "oh_n_h1",
        "oh_h1_ratio",
        "oh_h2",
        "oh_n_h2",
        "oh_h2_ratio",
        "both_halves_oh_depressed",
    ]
    write_tsv(out_dir / "c1_calibrated_unlinked_leads.tsv", c1_fields, c1_cal_rows)
    print(
        f"[Calibrated C1] unlinked leads={len(c1_cal_rows)} both_halves_oh_depressed="
        f"{sum(r['both_halves_oh_depressed'] for r in c1_cal_rows)} in {time.time() - t0:.1f}s"
    )


if __name__ == "__main__":
    main()
