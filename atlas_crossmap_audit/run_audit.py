#!/usr/bin/env python3
"""Track 3: atlas-catalog-v1 cross-map Jewish/Mediterranean audit & Tàrrega bridge.

Implements pre-registered Modules A, B, C, and D from DESIGN.md using read-only
verified public inputs (genetic-networks release, 45-panel shared genotype bundle,
atlas-catalog-v1 store, and public PRJEB107193 Tàrrega single-allele calls).
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import adaptive_kinship
import genetic_kinship
import genetic_network
import pattern_atlas
from adaptive_kinship.baselines import fit_loco_pca_suite, project_pca_ridge
from adaptive_kinship.packed import load_tv_map, unpack_dosage
from genetic_kinship.reconstruction.haplotype import (
    block_reduce,
    fit_multicopy_cluster,
    pair_llr_matrix,
)
from genetic_network.identity import Registry
from pattern_atlas.models.short_ld import evidence_probs, single_draws


MED_PANELS = {
    "roman_italy",
    "roman_iberia",
    "roman_anatolia",
    "roman_balkans",
    "punic_greek_med",
    "aegean_anatolia_ba",
    "medieval_mediterranean",
    "mediterranean",
    "middle_east",
    "maghreb_canaries",
    "nubia_kulubnarti",
    "anatolia_levant_early_neolithic",
    "balkans_adriatic_ia",
    "south_caucasus",
    "lake_sevan",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def unpack_packed_rows(packed_mat: np.ndarray, row_indices: np.ndarray, n_markers: int) -> np.ndarray:
    """Unpack selected rows of 2-bit packed_mat (high bits first) -> uint8 (R, M)."""
    sub = packed_mat[row_indices]
    out = np.empty((sub.shape[0], sub.shape[1] * 4), dtype=np.uint8)
    out[:, 0::4] = (sub >> 6) & 3
    out[:, 1::4] = (sub >> 4) & 3
    out[:, 2::4] = (sub >> 2) & 3
    out[:, 3::4] = sub & 3
    return out[:, :n_markers]


def compute_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    pos = scores[labels == 1]
    neg = scores[labels == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    # Mann-Whitney U via sorting (handles ties accurately)
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty_like(order, dtype=np.float64)
    s_sorted = scores[order]
    n = len(scores)
    i = 0
    while i < n:
        j = i + 1
        while j < n and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    n_pos = float(len(pos))
    n_neg = float(len(neg))
    u = float(ranks[labels == 1].sum()) - n_pos * (n_pos + 1.0) / 2.0
    return u / (n_pos * n_neg)


def load_markers_full(snp_path: Path) -> dict:
    chroms, cms, bps, a1s, a2s, is_tv = [], [], [], [], [], []
    tv_pairs = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
    with snp_path.open("r", encoding="utf8") as f:
        for line in f:
            p = line.split()
            chroms.append(int(p[1]))
            cms.append(float(p[2]) * 100.0)
            bps.append(int(p[3]))
            a1, a2 = p[4].upper(), p[5].upper()
            a1s.append(a1)
            a2s.append(a2)
            is_tv.append((a1, a2) in tv_pairs)
    chrom_arr = np.asarray(chroms, dtype=np.int16)
    cm_arr = np.asarray(cms, dtype=np.float64)
    bp_arr = np.asarray(bps, dtype=np.int64)
    tv_arr = np.asarray(is_tv, dtype=bool)
    pos_map = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(chroms, bps))}
    return {
        "chrom": chrom_arr,
        "cm": cm_arr,
        "bp": bp_arr,
        "is_tv": tv_arr,
        "pos_map": pos_map,
        "n_markers": len(chroms),
    }


def make_core_blocks(cm_vals: np.ndarray) -> tuple[np.ndarray, int]:
    """Group sorted core marker cM positions into contiguous 1-cM integer blocks."""
    if cm_vals.size == 0:
        return np.zeros(0, dtype=np.int64), 0
    b_raw = np.floor(cm_vals - cm_vals[0]).astype(np.int64)
    uniq = np.unique(b_raw)
    # Compact block IDs 0..n_blocks-1 matching block_reduce contract
    remap = np.searchsorted(uniq, b_raw)
    return remap.astype(np.int64), int(len(uniq))


def score_targets_on_core(
    target_dos: np.ndarray,
    ll2: np.ndarray,
    ll0: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    is_rare: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute (core_llr, half1_llr, half2_llr, n_obs, n_obs_h1, n_obs_h2) for target_dos (N, M)."""
    obs = (target_dos == 0) | (target_dos == 2)
    n_obs = obs.sum(axis=1).astype(np.int64)
    m_llr = np.where(target_dos == 2, ll2[None, :], np.where(target_dos == 0, ll0[None, :], 0.0))
    b_llr = block_reduce(m_llr, block, n_blocks, is_rare=is_rare)
    core_llr = b_llr.sum(axis=1)
    mid = max(1, n_blocks // 2)
    h1_llr = b_llr[:, :mid].sum(axis=1)
    h2_llr = b_llr[:, mid:].sum(axis=1) if mid < n_blocks else np.zeros(len(target_dos), dtype=np.float64)
    h1_mask = block < mid
    n_h1 = obs[:, h1_mask].sum(axis=1).astype(np.int64)
    n_h2 = obs[:, ~h1_mask].sum(axis=1).astype(np.int64)
    return core_llr, h1_llr, h2_llr, n_obs, n_h1, n_h2


def score_short_ld_template(target_dos: np.ndarray, p_ref: np.ndarray, seq: np.ndarray) -> np.ndarray:
    """Compute per-target LLR (0.0 when n_obs < 6) for one 0.5 cM short_ld template."""
    draws = single_draws(target_dos)  # (N, M): 0, 1, -1
    n_obs = (draws >= 0).sum(axis=1)
    bg, lo, hi = evidence_probs(p_ref)
    q = np.clip(lo + (hi - lo) * seq, 1e-6, 1.0 - 1e-6)
    ll1 = np.log(q / bg)
    ll0 = np.log((1.0 - q) / (1.0 - bg))
    llr = np.where(draws == 1, ll1[None, :], np.where(draws == 0, ll0[None, :], 0.0)).sum(axis=1)
    return np.where(n_obs >= 6, llr, 0.0)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--expected-collection", required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--atlas-store", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--tarrega-map-npz", type=Path, required=True)
    ap.add_argument("--review-dir", type=Path, required=True)
    ap.add_argument("--search-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"[versions] genetic_network={genetic_network.__version__} "
        f"genetic_kinship={genetic_kinship.__version__} "
        f"adaptive_kinship={adaptive_kinship.__version__} "
        f"pattern_atlas={getattr(pattern_atlas, '__version__', 'unknown')}"
    )

    # 1. Verify registry + identity screen
    registry = Registry(args.release_dir, collection=args.expected_collection)
    print(f"[registry] collection={registry.collection[:12]} release={registry.release[:12]} held={len(registry.held)} dropped={len(registry.dropped)}")

    # Load merged.jsonl people & links + jewish-exploratory.jsonl
    reg_people = {}
    jewish_prim_links = []
    with (args.release_dir / "merged.jsonl").open("r", encoding="utf8") as f:
        for line in f:
            rec = json.loads(line)
            k = rec.get("kind")
            if k == "person":
                reg_people[rec["id"]] = rec
            elif k == "link" and (rec.get("map_id") == "grch37_jewish_imputed" or rec.get("network") == "jewish"):
                jewish_prim_links.append(rec)

    jewish_exp_links = []
    exp_path = args.release_dir / "alternatives" / "jewish-exploratory.jsonl"
    with exp_path.open("r", encoding="utf8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "link":
                jewish_exp_links.append(rec)

    # Load bundle panel.tsv & markers.snp & packed_mat
    panel_rows = read_tsv(args.panel_dir / "panel.tsv")
    gid_to_row = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}
    mid_to_rows = defaultdict(list)
    for i, r in enumerate(panel_rows):
        mid_to_rows[r["master_id"]].append(i)

    # Identity screen across full panel.tsv using Discovery Registry
    profiles_arg = [(r["genetic_id"], r["master_id"]) for r in panel_rows]
    sel_all = registry.screen(profiles_arg)
    screened_indices = np.asarray(sel_all.indices, dtype=np.int64)
    screened_set = set(screened_indices.tolist())
    print(f"[identity] panel={len(panel_rows)} screened_keep={len(screened_indices)} reasons={dict(Counter(sel_all.reasons))}")

    markers = load_markers_full(args.panel_dir / "markers.snp")
    n_markers = markers["n_markers"]
    chrom_arr = markers["chrom"]
    cm_arr = markers["cm"]
    bp_arr = markers["bp"]
    tv_arr = markers["is_tv"]

    # Load atlas-catalog-v1 tables
    store = args.atlas_store
    store_people = {}
    with gzip.open(store / "person_registry.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            store_people[r["person_id"]] = r

    blocks = {}
    with gzip.open(store / "evidence_blocks.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            blocks[r["block_id"]] = r

    ibd_vertices = {}
    short_vertices = {}
    jewish_vids = []
    nonjewish_vids = []
    with gzip.open(store / "pattern_vertices.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            if r["builder"] == "ibd_clade":
                ibd_vertices[r["vertex_id"]] = r
                if "grch37_jewish_imputed" in r.get("metadata", {}).get("source_maps", []):
                    jewish_vids.append(r["vertex_id"])
                else:
                    nonjewish_vids.append(r["vertex_id"])
            elif r["builder"] == "short_ld":
                short_vertices[r["vertex_id"]] = r

    inc_by_vtx = defaultdict(list)
    with gzip.open(store / "person_pattern_incidences.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("supported"):
                inc_by_vtx[r["vertex_id"]].append(r["person_id"])

    # Load cross-scale edges for ibd_clade vertices
    contains_by_vtx = defaultdict(list)
    flank_l_by_vtx = defaultdict(list)
    flank_r_by_vtx = defaultdict(list)
    with gzip.open(store / "pattern_edges.jsonl.gz", "rt", encoding="utf8") as f:
        for line in f:
            e = json.loads(line)
            rel = e["relation"]
            src, dst = e["src_vertex_id"], e["dst_vertex_id"]
            eff = float(e.get("effect_size", 0.0) or 0.0)
            if rel == "contains_scale":
                contains_by_vtx[src].append((dst, eff))
            elif rel == "flank_short_ld_left":
                flank_l_by_vtx[src].append((dst, eff))
            elif rel == "flank_short_ld_right":
                flank_r_by_vtx[src].append((dst, eff))

    print(
        f"[atlas] jewish_ibd={len(jewish_vids)} nonjewish_ibd={len(nonjewish_vids)} "
        f"short_ld={len(short_vertices)} people={len(store_people)}"
    )

    # Load packed_mat from merged_45panel/panel.npz
    t_load = time.time()
    bundle_npz = np.load(args.panel_dir / "panel.npz", allow_pickle=False)
    packed_mat = bundle_npz["packed_mat"]
    print(f"[bundle] loaded packed_mat shape={packed_mat.shape} in {time.time() - t_load:.1f}s")

    # Load public Tàrrega calls and verify exact SNP alignment + I13864.AG polarity
    tmap = np.load(args.tarrega_map_npz, allow_pickle=False)
    t_chr = tmap["chrom"]
    t_bp = tmap["bp37"]
    t_anc_ids = tmap["anc_ids"].tolist()
    i13864_t = tmap["anc_geno"][t_anc_ids.index("I13864.AG")]

    map_to_bundle = np.empty(len(t_chr), dtype=np.int64)
    missing_snps = 0
    pos_map = markers["pos_map"]
    for idx_t, (c, b) in enumerate(zip(t_chr.tolist(), t_bp.tolist())):
        col = pos_map.get((c, b), -1)
        map_to_bundle[idx_t] = col
        if col < 0:
            missing_snps += 1
    if missing_snps != 0:
        raise RuntimeError(f"Tàrrega SNP map had {missing_snps} unmatched SNPs against merged_45panel")

    # Polarity assertion via I13864.AG
    i13864_b_row = gid_to_row["I13864.AG"]
    i13864_b = unpack_packed_rows(packed_mat, np.array([i13864_b_row], dtype=np.int64), n_markers)[0]
    i13864_b_sub = i13864_b[map_to_bundle]
    both_hom = ((i13864_t == 0) | (i13864_t == 2)) & ((i13864_b_sub == 0) | (i13864_b_sub == 2))
    n_pol = int(both_hom.sum())
    n_same = int((i13864_t[both_hom] == i13864_b_sub[both_hom]).sum())
    pol_rate = n_same / max(1, n_pol)
    print(f"[polarity] I13864.AG shared hom TV+TS={n_pol} exact_same={n_same} ({pol_rate:.6f})")
    if pol_rate < 0.9999:
        raise RuntimeError(f"Polarity mismatch on I13864.AG: {pol_rate}")

    roq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    roq_ids = [str(x) for x in roq_npz["individuals"].tolist()]
    roq_raw = roq_npz["merged_geno"]  # (11, 1145078) uint8 in {0, 2, 3}
    # Project onto full 1,243,531 marker grid (3 = missing for non-overlapping 98,453 SNPs)
    roq_dos_full = np.full((len(roq_ids), n_markers), 3, dtype=np.uint8)
    roq_dos_full[:, map_to_bundle] = roq_raw

    # =========================================================================
    # MODULE A: Coverage & Representation Audit
    # =========================================================================
    j_roots = sorted(
        {pid for pid, p in reg_people.items() if p.get("root") and "jewish" in (p.get("root_in") or [])}
    )
    j_linked_ids = sorted({l[k] for l in jewish_prim_links for k in ("a", "b")})
    j_exp_ids = sorted({l[k] for l in jewish_exp_links for k in ("a", "b")})
    all_jewish_focus = sorted(set(j_roots) | set(j_linked_ids) | set(j_exp_ids))

    # Map master_id -> primary genetic_id in merged.jsonl
    mid_to_reg_gid = {}
    for gid, rec in reg_people.items():
        if rec.get("master_id"):
            mid_to_reg_gid[rec["master_id"]] = gid

    prim_link_counts = Counter()
    exp_link_counts = Counter()
    for l in jewish_prim_links:
        prim_link_counts[l["a"]] += 1
        prim_link_counts[l["b"]] += 1
    for l in jewish_exp_links:
        exp_link_counts[l["a"]] += 1
        exp_link_counts[l["b"]] += 1

    atlas_core_counts = Counter()
    for vid in jewish_vids:
        for mid in inc_by_vtx[vid]:
            atlas_core_counts[mid] += 1

    cov_rows = []
    excluded_erfurt_gids = []
    missing_tarrega_gids = []
    in_atlas_jewish_mids = set()
    for gid in all_jewish_focus:
        rec = reg_people.get(gid, {})
        mid = rec.get("master_id", gid)
        in_bundle = gid in gid_to_row
        sr = store_people.get(mid, {}).get("split_role", "EXCLUDED")
        rev = rec.get("review", "")
        if not in_bundle:
            status = "missing_from_bundle"
            if gid.startswith("ROQ"):
                missing_tarrega_gids.append(gid)
        elif sr == "EXCLUDED":
            status = f"excluded_from_atlas ({rev})"
            if rev == "warning":
                excluded_erfurt_gids.append(gid)
        else:
            status = f"in_atlas ({sr})"
            in_atlas_jewish_mids.add(mid)
        cov_rows.append(
            {
                "genetic_id": gid,
                "master_id": mid,
                "site": rec.get("site", ""),
                "is_jewish_root": int(gid in j_roots),
                "review": rev,
                "in_merged_45panel": int(in_bundle),
                "atlas_split_role": sr,
                "status": status,
                "n_primary_links": prim_link_counts[gid],
                "n_exploratory_links": exp_link_counts[gid],
                "n_atlas_jewish_cores": atlas_core_counts[mid],
            }
        )
    # Also add the 4 unpaneled Tàrrega profiles in roquetes_11_called.npz
    for rid in roq_ids:
        if rid not in reg_people:
            cov_rows.append(
                {
                    "genetic_id": rid,
                    "master_id": rid,
                    "site": "Tarrega_LesRoquetes (unpaneled PRJEB107193)",
                    "is_jewish_root": 0,
                    "review": "unpaneled_tarrega",
                    "in_merged_45panel": 0,
                    "atlas_split_role": "UNPANELED",
                    "status": "unpaneled_tarrega_npz",
                    "n_primary_links": 0,
                    "n_exploratory_links": 0,
                    "n_atlas_jewish_cores": 0,
                }
            )
    write_tsv(
        out_dir / "coverage_audit.tsv",
        [
            "genetic_id",
            "master_id",
            "site",
            "is_jewish_root",
            "review",
            "in_merged_45panel",
            "atlas_split_role",
            "status",
            "n_primary_links",
            "n_exploratory_links",
            "n_atlas_jewish_cores",
        ],
        cov_rows,
    )
    print(
        f"[Module A] focus={len(all_jewish_focus)} missing_tarrega={len(missing_tarrega_gids)} "
        f"excluded_warning_erfurt={len(excluded_erfurt_gids)} in_atlas={len(in_atlas_jewish_mids)}"
    )

    # Load profiles.npz once
    t_prof = time.time()
    prof_npz = np.load(store / "profiles.npz", allow_pickle=False)
    print(f"[atlas] opened profiles.npz ({len(prof_npz.files)} arrays) in {time.time() - t_prof:.1f}s")

    # Pre-cache all 145 Jewish core profiles & linked short_ld templates
    def load_core_profile(vid: str) -> dict:
        v = ibd_vertices[vid]
        pd = v["profile_digest"]
        cols = prof_npz[f"{pd}__cols"]
        p2_h1 = prof_npz[f"{pd}__p2_h1"]
        p2_h0 = prof_npz[f"{pd}__p2_h0"]
        mu = prof_npz[f"{pd}__mu"]
        ll2 = np.log(np.clip(p2_h1, 1e-12, 1.0) / np.clip(p2_h0, 1e-12, 1.0))
        ll0 = np.log(np.clip(1.0 - p2_h1, 1e-12, 1.0) / np.clip(1.0 - p2_h0, 1e-12, 1.0))
        is_rare = (mu < 0.05) | (mu > 0.95)
        block, n_blocks = make_core_blocks(cm_arr[cols])
        return {
            "vid": vid,
            "v": v,
            "cols": cols,
            "p2_h1": p2_h1,
            "p2_h0": p2_h0,
            "mu": mu,
            "ll2": ll2,
            "ll0": ll0,
            "is_rare": is_rare,
            "block": block,
            "n_blocks": n_blocks,
            "bp_start": int(bp_arr[cols[0]]),
            "bp_end": int(bp_arr[cols[-1]]),
            "fit_mids": inc_by_vtx[vid],
        }

    jewish_cores = {vid: load_core_profile(vid) for vid in jewish_vids}

    # Cache all short_ld templates linked to any Jewish core
    needed_sld = set()
    for vid in jewish_vids:
        for dst, _ in contains_by_vtx[vid] + flank_l_by_vtx[vid] + flank_r_by_vtx[vid]:
            needed_sld.add(dst)
    sld_cache = {}
    for svid in needed_sld:
        pd = short_vertices[svid]["profile_digest"]
        sld_cache[svid] = (
            prof_npz[f"{pd}__cols"],
            prof_npz[f"{pd}__p_ref"],
            prof_npz[f"{pd}__seq"],
        )

    # Map master_id -> panel.tsv row & owning_panel
    mid_to_panel_row = {}
    for i in screened_indices:
        r = panel_rows[i]
        mid_to_panel_row[r["master_id"]] = (int(i), r)
    # Also include excluded Erfurt warning rows for direct lookup
    for gid in excluded_erfurt_gids:
        idx = gid_to_row[gid]
        r = panel_rows[idx]
        mid_to_panel_row[r["master_id"]] = (idx, r)

    # =========================================================================
    # MODULE B1: Cross-Map Core-to-Core Pattern Similarity (8,399 overlaps)
    # =========================================================================
    nj_by_chr = defaultdict(list)
    for vid in nonjewish_vids:
        nj_by_chr[ibd_vertices[vid]["chrom"]].append(vid)

    b1_rows = []
    b1_tested = 0
    b1_assessable = 0
    b1_flagged = 0
    for jvid in jewish_vids:
        jc = jewish_cores[jvid]
        jv = jc["v"]
        j_chr = jv["chrom"]
        j_s, j_e = jv["start_cm"], jv["end_cm"]
        j_col_map = {int(c): i for i, c in enumerate(jc["cols"].tolist())}
        j_cont = {dst for dst, _ in contains_by_vtx[jvid]}
        j_flnk = {dst for dst, _ in flank_l_by_vtx[jvid] + flank_r_by_vtx[jvid]}
        for nvid in nj_by_chr[j_chr]:
            nv = ibd_vertices[nvid]
            ov_cm = min(j_e, nv["end_cm"]) - max(j_s, nv["start_cm"])
            if ov_cm < 4.0:
                continue
            b1_tested += 1
            pd = nv["profile_digest"]
            n_cols = prof_npz[f"{pd}__cols"]
            # Intersect marker columns
            j_idx_list, n_idx_list = [], []
            for ni, col in enumerate(n_cols.tolist()):
                ji = j_col_map.get(col)
                if ji is not None:
                    j_idx_list.append(ji)
                    n_idx_list.append(ni)
            n_shared = len(j_idx_list)
            if n_shared < 50:
                continue
            b1_assessable += 1
            ji_arr = np.asarray(j_idx_list, dtype=np.int64)
            ni_arr = np.asarray(n_idx_list, dtype=np.int64)
            n_p1 = prof_npz[f"{pd}__p2_h1"][ni_arr]
            j_p1 = jc["p2_h1"][ji_arr]
            mu_s = jc["mu"][ji_arr]
            sd_s = np.sqrt(np.clip(mu_s * (1.0 - mu_s), 1e-6, 0.25))
            vj = (j_p1 - mu_s) / sd_s
            vn = (n_p1 - mu_s) / sd_s
            denom = float(np.linalg.norm(vj) * np.linalg.norm(vn))
            cos_sim = float(np.dot(vj, vn) / denom) if denom > 1e-12 else 0.0
            # Expected symmetric cross-core LLR per marker
            exp_llr_j2n = float(
                np.sum(n_p1 * jc["ll2"][ji_arr] + (1.0 - n_p1) * jc["ll0"][ji_arr])
            )
            n_cont = {dst for dst, _ in contains_by_vtx[nvid]}
            n_flnk = {dst for dst, _ in flank_l_by_vtx[nvid] + flank_r_by_vtx[nvid]}
            sh_cont = len(j_cont & n_cont)
            sh_flnk = len(j_flnk & n_flnk)
            n_mids = inc_by_vtx[nvid]
            n_panels = sorted(
                {
                    mid_to_panel_row[m][1]["owning_panel"]
                    for m in n_mids
                    if m in mid_to_panel_row and mid_to_panel_row[m][1]["owning_panel"]
                }
            )
            is_med = int(bool(set(n_panels) & MED_PANELS))
            flagged = int((n_shared >= 100 and cos_sim >= 0.50) or (sh_cont >= 2 and cos_sim >= 0.35))
            if flagged:
                b1_flagged += 1
            if flagged or (cos_sim >= 0.30 and n_shared >= 100) or (is_med and cos_sim >= 0.25):
                b1_rows.append(
                    {
                        "jewish_vid": jvid,
                        "nonjewish_vid": nvid,
                        "chrom": j_chr,
                        "ov_cm": f"{ov_cm:.2f}",
                        "jewish_span_cm": f"{j_s:.1f}-{j_e:.1f}",
                        "nonjewish_span_cm": f"{nv['start_cm']:.1f}-{nv['end_cm']:.1f}",
                        "n_shared_tv": n_shared,
                        "weighted_cosine": f"{cos_sim:.4f}",
                        "exp_cross_llr": f"{exp_llr_j2n:.2f}",
                        "shared_interior_sld": sh_cont,
                        "shared_flank_sld": sh_flnk,
                        "is_med_panel": is_med,
                        "nonjewish_source_maps": ",".join(nv["metadata"]["source_maps"]),
                        "nonjewish_panels": ",".join(n_panels),
                        "jewish_contributors": ",".join(jc["fit_mids"]),
                        "nonjewish_contributors": ",".join(n_mids[:8]),
                        "flagged": flagged,
                    }
                )
    b1_rows.sort(key=lambda r: float(r["weighted_cosine"]), reverse=True)
    write_tsv(
        out_dir / "crossmap_core_pairs.tsv",
        [
            "jewish_vid",
            "nonjewish_vid",
            "chrom",
            "ov_cm",
            "jewish_span_cm",
            "nonjewish_span_cm",
            "n_shared_tv",
            "weighted_cosine",
            "exp_cross_llr",
            "shared_interior_sld",
            "shared_flank_sld",
            "is_med_panel",
            "nonjewish_source_maps",
            "nonjewish_panels",
            "jewish_contributors",
            "nonjewish_contributors",
            "flagged",
        ],
        b1_rows,
    )
    print(f"[Module B1] tested={b1_tested} assessable={b1_assessable} flagged={b1_flagged} saved_top={len(b1_rows)}")

    # Helper for direct opposing-homozygote ratio on a chromosome's transversions
    chr_tv_cols = {c: np.flatnonzero((chrom_arr == c) & tv_arr) for c in range(1, 23)}

    def compute_oh_vs_contributors(
        target_chr_dos: np.ndarray,
        contrib_chr_dos: np.ndarray,
        in_mask: np.ndarray,
    ) -> tuple[float, int, int, float, int]:
        """Compute best (lowest) OH ratio across contributors on chromosome TVs."""
        out_mask = ~in_mask
        best_ratio = float("nan")
        best_in_oh = -1
        best_in_n = 0
        best_out_rate = float("nan")
        best_ci = -1
        t_in = target_chr_dos[in_mask]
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
            r_in = oh_in / n_in
            r_out = max(oh_out / n_out, 1e-6)
            ratio = r_in / r_out
            if math.isnan(best_ratio) or ratio < best_ratio:
                best_ratio = ratio
                best_in_oh = oh_in
                best_in_n = n_in
                best_out_rate = r_out
                best_ci = ci
        return best_ratio, best_in_oh, best_in_n, best_out_rate, best_ci

    # Build lookup of known primary & exploratory links between any pair of master_ids
    known_links_by_pair = defaultdict(list)
    for tier, link_list in [("known_primary", jewish_prim_links), ("known_exploratory", jewish_exp_links)]:
        for l in link_list:
            ma = reg_people.get(l["a"], {}).get("master_id", l["a"])
            mb = reg_people.get(l["b"], {}).get("master_id", l["b"])
            c, bp0, bp1 = int(l["span"][0]), int(l["span"][1]), int(l["span"][2])
            known_links_by_pair[tuple(sorted((ma, mb)))].append((tier, c, bp0, bp1, l.get("ref", "")))

    def check_known_link(target_mid: str, fit_mids: list[str], chrom: int, bp0: int, bp1: int) -> tuple[str, str]:
        best_tier = "unlinked"
        best_ref = ""
        for fm in fit_mids:
            for tier, c, l0, l1, ref in known_links_by_pair.get(tuple(sorted((target_mid, fm))), []):
                if c != chrom:
                    continue
                # Physical overlap >= 2 Mb or >= 40% of core bp span
                ov = min(bp1, l1) - max(bp0, l0)
                if ov >= min(2_000_000, int(0.4 * (bp1 - bp0))):
                    if tier == "known_primary" or best_tier == "unlinked":
                        best_tier = tier
                        best_ref = f"{fm}:{ref}"
        return best_tier, best_ref

    # Load prior review tables for C1 cross-referencing
    prior_win_pairs = defaultdict(list)
    win_idx_path = args.review_dir / "window_index.tsv"
    if win_idx_path.exists():
        for r in read_tsv(win_idx_path):
            pair = tuple(sorted((r.get("a", "").split(".")[0], r.get("b", "").split(".")[0])))
            prior_win_pairs[pair].append(f"chr{r.get('chrom')}:{r.get('outcome', r.get('status', ''))}")

    indirect_pairs = set()
    ind_path = args.search_dir / "indirect.tsv"
    if ind_path.exists():
        for r in read_tsv(ind_path):
            pa = r.get("a", r.get("person_a", "")).split(".")[0]
            pb = r.get("b", r.get("person_b", "")).split(".")[0]
            if pa and pb:
                indirect_pairs.add(tuple(sorted((pa, pb))))

    # =========================================================================
    # MODULE B2: Score all ~14.3k non-Jewish screened genomes on 145 Jewish cores
    # =========================================================================
    jewish_root_mids = {reg_people[g].get("master_id", g) for g in all_jewish_focus}
    nj_screened_rows = np.array(
        [i for i in screened_indices if panel_rows[i]["master_id"] not in jewish_root_mids],
        dtype=np.int64,
    )
    nj_owning_panels = [panel_rows[i]["owning_panel"] or "unknown" for i in nj_screened_rows]
    panel_to_local_idx = defaultdict(list)
    for li, op in enumerate(nj_owning_panels):
        panel_to_local_idx[op].append(li)
    panel_to_local_idx = {k: np.asarray(v, dtype=np.int64) for k, v in panel_to_local_idx.items()}

    # Group Jewish cores by chromosome so we only unpack needed columns per chromosome!
    j_cores_by_chr = defaultdict(list)
    for jvid in jewish_vids:
        j_cores_by_chr[jewish_cores[jvid]["v"]["chrom"]].append(jvid)

    b2_hotspot_vids = set()
    b2_candidates = []
    b2_total_tests = 0
    b2_assessable_tests = 0
    b2_raw_pass = 0
    b2_hotspot_counts = {}

    # Also prepare C1 targets (11 Tàrrega + 8 excluded Erfurt)
    ex_erfurt_rows = np.array([gid_to_row[g] for g in excluded_erfurt_gids], dtype=np.int64)
    ex_erfurt_mids = [panel_rows[i]["master_id"] for i in ex_erfurt_rows]
    c1_ids = roq_ids + excluded_erfurt_gids
    c1_mids = roq_ids + ex_erfurt_mids
    c1_groups = [
        ("tarrega_registered" if g in missing_tarrega_gids else "tarrega_unpaneled") for g in roq_ids
    ] + ["erfurt_warning"] * len(excluded_erfurt_gids)

    c1_rows = []
    t_b2 = time.time()
    for chrom in sorted(j_cores_by_chr.keys()):
        vids_c = j_cores_by_chr[chrom]
        # Gather union of all TV cols on this chrom for OH checks + all core/flank cols
        tv_cols_c = chr_tv_cols[chrom]
        extra_cols = set(tv_cols_c.tolist())
        for jvid in vids_c:
            extra_cols.update(jewish_cores[jvid]["cols"].tolist())
            for dst, _ in flank_l_by_vtx[jvid] + flank_r_by_vtx[jvid]:
                extra_cols.update(sld_cache[dst][0].tolist())
        union_cols = np.asarray(sorted(extra_cols), dtype=np.int64)
        col_to_u = {int(c): i for i, c in enumerate(union_cols.tolist())}
        tv_u_idx = np.asarray([col_to_u[int(c)] for c in tv_cols_c.tolist()], dtype=np.int64)

        # Unpack non-Jewish rows + excluded Erfurt rows + core fit contributors on union_cols!
        fit_row_set = set()
        for jvid in vids_c:
            for fm in jewish_cores[jvid]["fit_mids"]:
                if fm in mid_to_panel_row:
                    fit_row_set.add(mid_to_panel_row[fm][0])
        # Unpack chromosome bytes directly via unpack_dosage for speed & low RAM
        nj_dos_u = unpack_dosage(packed_mat, nj_screened_rows, union_cols)
        ex_dos_u = unpack_dosage(packed_mat, ex_erfurt_rows, union_cols)
        roq_dos_u = roq_dos_full[:, union_cols]
        c1_dos_u = np.vstack([roq_dos_u, ex_dos_u])

        fit_rows_sorted = np.asarray(sorted(fit_row_set), dtype=np.int64)
        fit_row_to_loc = {int(r): i for i, r in enumerate(fit_rows_sorted.tolist())}
        fit_dos_u = unpack_dosage(packed_mat, fit_rows_sorted, union_cols)

        # Cache flank short_ld LLR vectors per svid on this chromosome
        flank_nj_cache = {}
        flank_c1_cache = {}

        def get_flank_scores(jvid: str, dos_u: np.ndarray, cache: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            def side_score(edge_list):
                if not edge_list:
                    return np.zeros(len(dos_u), dtype=np.float64)
                tot = np.zeros(len(dos_u), dtype=np.float64)
                wsum = 0.0
                for svid, eff in edge_list:
                    if eff <= 0.0:
                        continue
                    if svid not in cache:
                        scols, p_ref, seq = sld_cache[svid]
                        su = np.asarray([col_to_u[int(c)] for c in scols.tolist()], dtype=np.int64)
                        cache[svid] = score_short_ld_template(dos_u[:, su], p_ref, seq)
                    tot += eff * np.maximum(0.0, cache[svid])
                    wsum += eff
                return tot / max(wsum, 1.0) if wsum > 0 else tot

            fl = side_score(flank_l_by_vtx[jvid])
            fr = side_score(flank_r_by_vtx[jvid])
            return fl, fr, np.maximum(0.0, fl) + np.maximum(0.0, fr)

        for jvid in vids_c:
            jc = jewish_cores[jvid]
            cu = np.asarray([col_to_u[int(c)] for c in jc["cols"].tolist()], dtype=np.int64)
            # Score non-Jewish screened genomes
            c_llr, h1, h2, n_obs, n_h1, n_h2 = score_targets_on_core(
                nj_dos_u[:, cu], jc["ll2"], jc["ll0"], jc["block"], jc["n_blocks"], jc["is_rare"]
            )
            b2_total_tests += len(nj_screened_rows)
            assess = (n_obs >= 100) & (n_h1 >= 40) & (n_h2 >= 40)
            b2_assessable_tests += int(assess.sum())
            pass_mask = assess & (c_llr >= 12.0) & (h1 > 2.0) & (h2 > 2.0)
            n_pass_v = int(pass_mask.sum())
            b2_hotspot_counts[jvid] = n_pass_v
            if n_pass_v > 5:
                b2_hotspot_vids.add(jvid)
            b2_raw_pass += n_pass_v

            # Prepare contributor chr TV dosages for OH checks
            contrib_locs = [fit_row_to_loc[mid_to_panel_row[fm][0]] for fm in jc["fit_mids"] if fm in mid_to_panel_row]
            contrib_chr_tv = fit_dos_u[contrib_locs][:, tv_u_idx]
            in_tv_mask = (bp_arr[tv_cols_c] >= jc["bp_start"]) & (bp_arr[tv_cols_c] <= jc["bp_end"])

            # Compute flanking scores for C1 (always) and for B2 passing candidates (or top-3 non-hotspot)
            fl_c1, fr_c1, fg_c1 = get_flank_scores(jvid, c1_dos_u, flank_c1_cache)
            c1_llr, c1_h1, c1_h2, c1_nobs, c1_nh1, c1_nh2 = score_targets_on_core(
                c1_dos_u[:, cu], jc["ll2"], jc["ll0"], jc["block"], jc["n_blocks"], jc["is_rare"]
            )
            for ti in range(len(c1_ids)):
                known_tier, known_ref = check_known_link(
                    c1_mids[ti], jc["fit_mids"], chrom, jc["bp_start"], jc["bp_end"]
                )
                oh_ratio, oh_in, oh_n, oh_out_rate, best_ci = compute_oh_vs_contributors(
                    c1_dos_u[ti, tv_u_idx], contrib_chr_tv, in_tv_mask
                )
                best_cmid = jc["fit_mids"][best_ci] if 0 <= best_ci < len(jc["fit_mids"]) else ""
                # Check prior reviews & indirect status vs fit contributors
                ind_hit = any(tuple(sorted((c1_mids[ti], fm))) in indirect_pairs for fm in jc["fit_mids"])
                prior_notes = []
                for fm in jc["fit_mids"]:
                    prior_notes.extend(prior_win_pairs.get(tuple(sorted((c1_mids[ti], fm))), []))
                is_lead = int(
                    known_tier == "unlinked"
                    and c1_nobs[ti] >= 40
                    and c1_llr[ti] >= 8.0
                    and c1_h1[ti] > 1.0
                    and c1_h2[ti] > 1.0
                    and (not math.isnan(oh_ratio))
                    and oh_ratio <= 0.65
                )
                lead_tier = (
                    "none"
                    if not is_lead
                    else ("standard" if c1_nobs[ti] >= 80 else "sparse_tier")
                )
                # Compute percentile among non-Jewish assessable targets
                nj_ass_scores = c_llr[assess]
                nj_ge = int((nj_ass_scores >= c1_llr[ti]).sum()) if len(nj_ass_scores) else -1
                c1_rows.append(
                    {
                        "target_id": c1_ids[ti],
                        "target_master": c1_mids[ti],
                        "target_group": c1_groups[ti],
                        "jewish_vid": jvid,
                        "chrom": chrom,
                        "start_cm": f"{jc['v']['start_cm']:.1f}",
                        "end_cm": f"{jc['v']['end_cm']:.1f}",
                        "bp_span": f"{jc['bp_start']}-{jc['bp_end']}",
                        "core_tier": jc["v"]["metadata"]["core_tier"],
                        "has_exploratory": int(jc["v"]["metadata"]["has_exploratory"]),
                        "fit_contributors": ",".join(jc["fit_mids"]),
                        "n_obs_tv": int(c1_nobs[ti]),
                        "n_obs_h1": int(c1_nh1[ti]),
                        "n_obs_h2": int(c1_nh2[ti]),
                        "core_llr": f"{c1_llr[ti]:.3f}",
                        "half1_llr": f"{c1_h1[ti]:.3f}",
                        "half2_llr": f"{c1_h2[ti]:.3f}",
                        "flank_left": f"{fl_c1[ti]:.3f}",
                        "flank_right": f"{fr_c1[ti]:.3f}",
                        "flank_gated": f"{fg_c1[ti]:.3f}",
                        "best_contrib": best_cmid,
                        "oh_in": oh_in,
                        "oh_n": oh_n,
                        "oh_out_rate": f"{oh_out_rate:.4f}" if not math.isnan(oh_out_rate) else "NA",
                        "oh_ratio": f"{oh_ratio:.4f}" if not math.isnan(oh_ratio) else "NA",
                        "known_link_class": known_tier,
                        "known_link_ref": known_ref,
                        "is_indirect_v1_pair": int(ind_hit),
                        "prior_review_notes": ";".join(sorted(set(prior_notes))),
                        "nj_ge_count": nj_ge,
                        "nj_assessable": int(len(nj_ass_scores)),
                        "is_hotspot_core": int(jvid in b2_hotspot_vids),
                        "unlinked_lead_tier": lead_tier,
                    }
                )

            # Evaluate B2 non-Jewish passing candidates (plus top-1 per non-hotspot core if LLR >= 10)
            cand_idx = np.flatnonzero(pass_mask)
            if jvid not in b2_hotspot_vids and len(cand_idx) > 0:
                fl_nj, fr_nj, fg_nj = get_flank_scores(jvid, nj_dos_u, flank_nj_cache)
                for li in cand_idx.tolist():
                    op = nj_owning_panels[li]
                    peer_idx = panel_to_local_idx[op]
                    peer_ass = peer_idx[assess[peer_idx]]
                    peer_rank = int((c_llr[peer_ass] > c_llr[li]).sum()) + 1
                    peer_n = int(len(peer_ass))
                    oh_ratio, oh_in, oh_n, oh_out_rate, best_ci = compute_oh_vs_contributors(
                        nj_dos_u[li, tv_u_idx], contrib_chr_tv, in_tv_mask
                    )
                    best_cmid = jc["fit_mids"][best_ci] if 0 <= best_ci < len(jc["fit_mids"]) else ""
                    pr = panel_rows[nj_screened_rows[li]]
                    passes_gate = int(
                        (not math.isnan(oh_ratio))
                        and oh_ratio <= 0.70
                        and oh_n >= 50
                        and (peer_rank <= 2 or (peer_n >= 50 and peer_rank / peer_n <= 0.02))
                    )
                    b2_candidates.append(
                        {
                            "jewish_vid": jvid,
                            "chrom": chrom,
                            "start_cm": f"{jc['v']['start_cm']:.1f}",
                            "end_cm": f"{jc['v']['end_cm']:.1f}",
                            "bp_span": f"{jc['bp_start']}-{jc['bp_end']}",
                            "fit_contributors": ",".join(jc["fit_mids"]),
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
                            "flank_gated": f"{fg_nj[li]:.3f}",
                            "peer_rank": peer_rank,
                            "peer_n": peer_n,
                            "best_contrib": best_cmid,
                            "oh_in": oh_in,
                            "oh_n": oh_n,
                            "oh_out_rate": f"{oh_out_rate:.4f}" if not math.isnan(oh_out_rate) else "NA",
                            "oh_ratio": f"{oh_ratio:.4f}" if not math.isnan(oh_ratio) else "NA",
                            "passes_b2_gate": passes_gate,
                            "global_row_idx": int(nj_screened_rows[li]),
                        }
                    )

    print(
        f"[Module B2+C1] done in {time.time() - t_b2:.1f}s | B2 tests={b2_total_tests} "
        f"assessable={b2_assessable_tests} raw_pass={b2_raw_pass} hotspots={len(b2_hotspot_vids)} "
        f"nonhotspot_cands={len(b2_candidates)} gate_pass={sum(r['passes_b2_gate'] for r in b2_candidates)}"
    )

    # LOCO PC check on B2 passing candidates (using exact atlas reference split)
    b2_passing = [r for r in b2_candidates if r["passes_b2_gate"] == 1]
    if b2_passing:
        ref_mids = {pid for pid, p in store_people.items() if p["split_role"] == "reference"}
        ref_rows = np.asarray(
            [i for i in screened_indices if panel_rows[i]["master_id"] in ref_mids],
            dtype=np.int64,
        )
        # Load tv_map via adaptive_kinship.packed so LOCO PCA matches atlas exact conventions
        tv_map = load_tv_map(args.panel_dir / "markers.snp")
        pass_chroms = sorted({r["chrom"] for r in b2_passing})
        suite = fit_loco_pca_suite(packed_mat, tv_map, ref_rows, pass_chroms)
        # Project all screened targets + Jewish fit contributors on needed chroms to check PC distance
        pass_row_set = sorted({r["global_row_idx"] for r in b2_passing})
        jewish_fit_rows = sorted(
            {mid_to_panel_row[m][0] for r in b2_passing for m in r["fit_contributors"].split(",") if m in mid_to_panel_row}
        )
        proj_rows = np.asarray(sorted(set(pass_row_set) | set(jewish_fit_rows)), dtype=np.int64)
        proj_map = {int(r): i for i, r in enumerate(proj_rows.tolist())}
        for ch in pass_chroms:
            coords, cov = project_pca_ridge(packed_mat, proj_rows, suite[ch])
            for r in b2_passing:
                if r["chrom"] != ch:
                    continue
                ti = proj_map[r["global_row_idx"]]
                j_coords = [
                    coords[proj_map[mid_to_panel_row[m][0]]]
                    for m in r["fit_contributors"].split(",")
                    if m in mid_to_panel_row
                ]
                j_mean = np.mean(j_coords, axis=0)
                dist = float(np.linalg.norm(coords[ti] - j_mean))
                r["loco_pc_dist_to_jewish"] = f"{dist:.3f}"
                r["loco_pc_cov"] = f"{float(cov[ti]):.3f}"
    for r in b2_candidates:
        r.setdefault("loco_pc_dist_to_jewish", "NA")
        r.setdefault("loco_pc_cov", "NA")
        r.pop("global_row_idx", None)

    b2_candidates.sort(key=lambda r: (r["passes_b2_gate"], float(r["core_llr"])), reverse=True)
    write_tsv(
        out_dir / "crossmap_nonjewish_hits.tsv",
        [
            "jewish_vid",
            "chrom",
            "start_cm",
            "end_cm",
            "bp_span",
            "fit_contributors",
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
            "flank_gated",
            "peer_rank",
            "peer_n",
            "best_contrib",
            "oh_in",
            "oh_n",
            "oh_out_rate",
            "oh_ratio",
            "loco_pc_dist_to_jewish",
            "loco_pc_cov",
            "passes_b2_gate",
        ],
        b2_candidates,
    )

    c1_rows.sort(
        key=lambda r: (
            r["unlinked_lead_tier"] != "none",
            r["known_link_class"] != "unlinked",
            float(r["core_llr"]),
        ),
        reverse=True,
    )
    write_tsv(
        out_dir / "tarrega_erfurt_jewish_cores.tsv",
        [
            "target_id",
            "target_master",
            "target_group",
            "jewish_vid",
            "chrom",
            "start_cm",
            "end_cm",
            "bp_span",
            "core_tier",
            "has_exploratory",
            "fit_contributors",
            "n_obs_tv",
            "n_obs_h1",
            "n_obs_h2",
            "core_llr",
            "half1_llr",
            "half2_llr",
            "flank_left",
            "flank_right",
            "flank_gated",
            "best_contrib",
            "oh_in",
            "oh_n",
            "oh_out_rate",
            "oh_ratio",
            "known_link_class",
            "known_link_ref",
            "is_indirect_v1_pair",
            "prior_review_notes",
            "nj_ge_count",
            "nj_assessable",
            "is_hotspot_core",
            "unlinked_lead_tier",
        ],
        c1_rows,
    )

    # =========================================================================
    # MODULE D: Gated flanking short_ld ablation on held-out Jewish controls
    # =========================================================================
    heldout_reg = [r for r in c1_rows if r["target_group"] in ("tarrega_registered", "erfurt_warning")]
    d_rows = []
    for stratum_name, filt in [
        ("all_heldout_registered", lambda r: int(r["n_obs_tv"]) >= 40),
        ("high_cov_ge200", lambda r: int(r["n_obs_tv"]) >= 200),
        ("low_cov_40_199", lambda r: 40 <= int(r["n_obs_tv"]) < 200),
        ("tarrega_registered_only", lambda r: r["target_group"] == "tarrega_registered" and int(r["n_obs_tv"]) >= 40),
        ("erfurt_warning_only", lambda r: r["target_group"] == "erfurt_warning" and int(r["n_obs_tv"]) >= 40),
    ]:
        sub = [r for r in heldout_reg if filt(r)]
        y = np.asarray([1 if r["known_link_class"] != "unlinked" else 0 for r in sub], dtype=np.int64)
        sc_core = np.asarray([float(r["core_llr"]) for r in sub], dtype=np.float64)
        sc_flnk = np.asarray([float(r["flank_gated"]) for r in sub], dtype=np.float64)
        auc_core = compute_auc(sc_core, y)
        row_d = {
            "stratum": stratum_name,
            "n_pairs": len(sub),
            "n_pos_known": int(y.sum()),
            "n_neg_unlinked": int((y == 0).sum()),
            "auc_core": f"{auc_core:.4f}" if not math.isnan(auc_core) else "NA",
            "median_pos_core_llr": f"{float(np.median(sc_core[y == 1])):.3f}" if y.sum() else "NA",
            "median_neg_core_llr": f"{float(np.median(sc_core[y == 0])):.3f}" if (y == 0).sum() else "NA",
            "median_pos_flank": f"{float(np.median(sc_flnk[y == 1])):.3f}" if y.sum() else "NA",
            "median_neg_flank": f"{float(np.median(sc_flnk[y == 0])):.3f}" if (y == 0).sum() else "NA",
        }
        for w in (0.25, 0.5, 1.0):
            auc_w = compute_auc(sc_core + w * sc_flnk, y)
            tag = str(w).replace(".", "p")
            row_d[f"auc_blend_w{tag}"] = f"{auc_w:.4f}" if not math.isnan(auc_w) else "NA"
            row_d[f"delta_w{tag}"] = f"{(auc_w - auc_core):+.4f}" if not math.isnan(auc_w) else "NA"
        d_rows.append(row_d)
    write_tsv(
        out_dir / "flank_ablation_jewish.tsv",
        [
            "stratum",
            "n_pairs",
            "n_pos_known",
            "n_neg_unlinked",
            "auc_core",
            "auc_blend_w0p25",
            "delta_w0p25",
            "auc_blend_w0p5",
            "delta_w0p5",
            "auc_blend_w1p0",
            "delta_w1p0",
            "median_pos_core_llr",
            "median_neg_core_llr",
            "median_pos_flank",
            "median_neg_flank",
        ],
        d_rows,
    )
    print(f"[Module D] wrote flank ablation ({len(d_rows)} strata)")

    # =========================================================================
    # MODULE C2: Score 11 Tàrrega profiles against all 14,166 non-Jewish cores
    # =========================================================================
    t_c2 = time.time()
    c2_total = 0
    c2_assessable = 0
    c2_raw_hits = 0
    c2_candidates = []
    # Also prepare a 60-person Mediterranean/European reference cohort for C2 peer calibration
    med_peer_rows = np.asarray(
        [
            i
            for i in nj_screened_rows
            if panel_rows[i]["owning_panel"] in {"roman_iberia", "roman_italy", "roman_anatolia", "medieval_mediterranean"}
        ][:120],
        dtype=np.int64,
    )
    c2_prelim = []  # collect hits passing core_llr >= 12, h1 > 2, h2 > 2 before OH & peer check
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
        t_dos = roq_dos_full[:, cols]
        c_llr, h1, h2, n_obs, n_h1, n_h2 = score_targets_on_core(t_dos, ll2, ll0, block, n_blocks, is_rare)
        c2_total += len(roq_ids)
        assess = (n_obs >= 100) & (n_h1 >= 40) & (n_h2 >= 40)
        c2_assessable += int(assess.sum())
        hit_idx = np.flatnonzero(assess & (c_llr >= 12.0) & (h1 > 2.0) & (h2 > 2.0))
        for ti in hit_idx.tolist():
            c2_raw_hits += 1
            c2_prelim.append(
                (
                    nvid,
                    ti,
                    int(n_obs[ti]),
                    float(c_llr[ti]),
                    float(h1[ti]),
                    float(h2[ti]),
                    cols,
                    ll2,
                    ll0,
                    block,
                    n_blocks,
                    is_rare,
                )
            )
    print(f"[Module C2] scanned 11 Tàrrega x {len(nonjewish_vids)} cores in {time.time() - t_c2:.1f}s | assessable={c2_assessable} raw_hits={c2_raw_hits}")

    # Verify OH ratio + Med/Euro peer rank on all C2 preliminary hits
    c2_by_chr = defaultdict(list)
    for item in c2_prelim:
        c2_by_chr[ibd_vertices[item[0]]["chrom"]].append(item)

    for chrom, items in sorted(c2_by_chr.items()):
        tv_cols_c = chr_tv_cols[chrom]
        u_set = set(tv_cols_c.tolist())
        fit_r_set = set()
        for item in items:
            nvid = item[0]
            u_set.update(item[6].tolist())
            for fm in inc_by_vtx[nvid]:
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
            p_pass_n = int((p_ass & (p_llr >= 12.0) & (p_h1 > 2.0) & (p_h2 > 2.0)).sum())
            p_rank = int((p_llr[p_ass] > cllr_i).sum()) + 1
            p_n = int(p_ass.sum())

            n_mids = inc_by_vtx[nvid]
            contrib_locs = [fit_row_to_loc[mid_to_panel_row[fm][0]] for fm in n_mids if fm in mid_to_panel_row]
            bp0, bp1 = int(bp_arr[cols[0]]), int(bp_arr[cols[-1]])
            in_tv_mask = (bp_arr[tv_cols_c] >= bp0) & (bp_arr[tv_cols_c] <= bp1)
            oh_ratio, oh_in, oh_n, oh_out_rate, best_ci = compute_oh_vs_contributors(
                roq_u[ti, tv_u_idx], fit_dos_u[contrib_locs][:, tv_u_idx], in_tv_mask
            )
            best_cmid = n_mids[best_ci] if 0 <= best_ci < len(n_mids) else ""
            n_panels = sorted(
                {
                    mid_to_panel_row[m][1]["owning_panel"]
                    for m in n_mids
                    if m in mid_to_panel_row and mid_to_panel_row[m][1]["owning_panel"]
                }
            )
            is_hotspot = int(p_pass_n > 5)
            passes_c2 = int(
                (not is_hotspot)
                and (not math.isnan(oh_ratio))
                and oh_ratio <= 0.70
                and oh_n >= 50
                and (p_rank <= 2 or (p_n >= 50 and p_rank / p_n <= 0.02))
            )
            c2_candidates.append(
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
                    "fit_contributors": ",".join(n_mids[:8]),
                    "n_obs_tv": n_obs_i,
                    "core_llr": f"{cllr_i:.3f}",
                    "half1_llr": f"{h1_i:.3f}",
                    "half2_llr": f"{h2_i:.3f}",
                    "med_peer_rank": p_rank,
                    "med_peer_n": p_n,
                    "med_peer_pass_ge12": p_pass_n,
                    "is_hotspot": is_hotspot,
                    "best_contrib": best_cmid,
                    "oh_in": oh_in,
                    "oh_n": oh_n,
                    "oh_out_rate": f"{oh_out_rate:.4f}" if not math.isnan(oh_out_rate) else "NA",
                    "oh_ratio": f"{oh_ratio:.4f}" if not math.isnan(oh_ratio) else "NA",
                    "passes_c2_gate": passes_c2,
                }
            )

    c2_candidates.sort(key=lambda r: (r["passes_c2_gate"], -r["is_hotspot"], float(r["core_llr"])), reverse=True)
    write_tsv(
        out_dir / "tarrega_nonjewish_cores.tsv",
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
            "med_peer_pass_ge12",
            "is_hotspot",
            "best_contrib",
            "oh_in",
            "oh_n",
            "oh_out_rate",
            "oh_ratio",
            "passes_c2_gate",
        ],
        c2_candidates,
    )
    print(f"[Module C2] vetted={len(c2_candidates)} gate_pass={sum(r['passes_c2_gate'] for r in c2_candidates)}")

    # =========================================================================
    # MODULE C3: Restored Medieval Jewish Multi-Copy Hub Refit (fit_multicopy_cluster)
    # =========================================================================
    # Collect all Jewish links (primary + exploratory) projected to std cM via physical bp
    all_j_intervals = defaultdict(list)  # chrom -> list of (bp0, bp1, cm0, cm1, ma, mb, tier)
    chr_bp_slices = {}
    for c in range(1, 23):
        idx_c = np.flatnonzero(chrom_arr == c)
        chr_bp_slices[c] = (bp_arr[idx_c], cm_arr[idx_c])

    def bp_to_std_cm(c: int, bp0: int, bp1: int) -> tuple[float, float]:
        bps_c, cms_c = chr_bp_slices[c]
        lo = int(np.searchsorted(bps_c, bp0, side="left"))
        hi = int(np.searchsorted(bps_c, bp1, side="right")) - 1
        lo = max(0, min(lo, len(cms_c) - 1))
        hi = max(lo, min(hi, len(cms_c) - 1))
        return float(cms_c[lo]), float(cms_c[hi])

    for tier, link_list in [("primary", jewish_prim_links), ("exploratory", jewish_exp_links)]:
        for l in link_list:
            c, bp0, bp1 = int(l["span"][0]), int(l["span"][1]), int(l["span"][2])
            ma = reg_people.get(l["a"], {}).get("master_id", l["a"])
            mb = reg_people.get(l["b"], {}).get("master_id", l["b"])
            cm0, cm1 = bp_to_std_cm(c, bp0, bp1)
            all_j_intervals[c].append((bp0, bp1, cm0, cm1, ma, mb, tier))

    # Build overlapping 2-cM grid bins to find maximal >=6 cM hubs with >= 3 contributors (especially >= 4!)
    hub_candidates = []
    for c in range(1, 23):
        ivs = all_j_intervals[c]
        if not ivs:
            continue
        max_cm = max(x[3] for x in ivs)
        grid = np.arange(0.0, max_cm + 2.0, 2.0)
        # For each bin [g, g+2), collect active contributors
        bin_sets = []
        for g in grid:
            s = set()
            tiers = set()
            for bp0, bp1, cm0, cm1, ma, mb, tier in ivs:
                if cm0 <= g + 1.0 and cm1 >= g + 1.0:
                    s.add(ma)
                    s.add(mb)
                    tiers.add(tier)
            bin_sets.append((g, s, tiers))
        # Find contiguous runs of bins with >= 3 contributors spanning >= 6 cM
        i = 0
        while i < len(bin_sets):
            if len(bin_sets[i][1]) < 3:
                i += 1
                continue
            j = i
            while j < len(bin_sets) and len(bin_sets[j][1]) >= 3:
                j += 1
            span_cm = (j - i) * 2.0
            if span_cm >= 6.0:
                # Choose peak 6-12 cM core window maximizing contributor count * span
                best_win = None
                for w_bins in (6, 5, 4, 3):  # 12, 10, 8, 6 cM
                    if j - i < w_bins:
                        continue
                    for st in range(i, j - w_bins + 1):
                        # Contributors present across >= half of the bins in [st, st+w_bins)
                        cnts = Counter()
                        tset = set()
                        for b in range(st, st + w_bins):
                            for m in bin_sets[b][1]:
                                cnts[m] += 1
                            tset |= bin_sets[b][2]
                        core_m = sorted([m for m, ct in cnts.items() if ct >= math.ceil(w_bins * 0.5)])
                        if len(core_m) >= 3:
                            key = (len(core_m), w_bins)
                            if best_win is None or key > best_win[0]:
                                best_win = (key, bin_sets[st][0], bin_sets[st + w_bins - 1][0] + 2.0, core_m, sorted(tset))
                if best_win is not None:
                    _, s_cm, e_cm, core_m, tset = best_win
                    hub_candidates.append((c, s_cm, e_cm, core_m, ",".join(tset), "auto_restored_hub"))
            i = j

    # Add flagship pre-registered hubs explicitly so they are always reported cleanly
    flagship_hubs = [
        (6, 104.0, 113.0, ["I13865", "ROQ4", "R3359"], "flagship_chr6", "chr6_TellMasaikh_Tarrega_Erfurt"),
        (14, 42.0, 54.0, ["I14851", "ROQ7", "SB604"], "flagship_chr14", "chr14_Erfurt_Norwich_Tarrega"),
        (5, 62.0, 74.0, ["I13867", "I14903", "SB604", "SB676"], "flagship_chr5", "chr5_Erfurt_Norwich_4way"),
        (2, 138.0, 146.0, ["I14897", "SB604", "SB676"], "flagship_chr2", "chr2_Erfurt_Norwich_3way"),
        (3, 94.0, 104.0, ["I13869", "I14897", "SB604", "SB605"], "flagship_chr3", "chr3_Erfurt_Norwich_4way"),
    ]
    # Deduplicate by (chrom, start_cm, end_cm, tuple(members))
    seen_hubs = set()
    all_hubs = []
    for h in flagship_hubs + hub_candidates:
        key = (h[0], round(h[1], 1), round(h[2], 1), tuple(h[3]))
        if key not in seen_hubs:
            seen_hubs.add(key)
            all_hubs.append(h)

    # Compute exact reference split allele moments on TV markers (from atlas-catalog-v1 reference role!)
    ref_mids = {pid for pid, p in store_people.items() if p["split_role"] == "reference"}
    ref_rows = np.asarray(
        [i for i in screened_indices if panel_rows[i]["master_id"] in ref_mids],
        dtype=np.int64,
    )
    warn_mids = {panel_rows[gid_to_row[g]]["master_id"] for g in excluded_erfurt_gids}
    roq_idx_map = {rid: i for i, rid in enumerate(roq_ids)}

    # Also ensure R3359 is in mid_to_panel_row
    r3359_matches = [i for i, r in enumerate(panel_rows) if r["master_id"] == "R3359"]
    if r3359_matches:
        mid_to_panel_row["R3359"] = (r3359_matches[0], panel_rows[r3359_matches[0]])

    def get_dos_for_mids(mids: list[str], cols: np.ndarray) -> np.ndarray:
        out = np.full((len(mids), len(cols)), 3, dtype=np.uint8)
        b_rows = []
        b_pos = []
        for idx_m, m in enumerate(mids):
            if m in roq_idx_map:
                out[idx_m] = roq_dos_full[roq_idx_map[m], cols]
            elif m in mid_to_panel_row:
                b_rows.append(mid_to_panel_row[m][0])
                b_pos.append(idx_m)
        if b_rows:
            unp = unpack_dosage(packed_mat, np.asarray(b_rows, dtype=np.int64), cols)
            for p_i, u_row in zip(b_pos, unp):
                out[p_i] = u_row
        return out

    hub_rows = []
    for c, s_cm, e_cm, members, tiers, label in sorted(all_hubs, key=lambda x: (x[0], x[1])):
        # Select TV markers on GRCh37 excluding chr6 MHC (25-35 Mb) and chr8 inv (7-13 Mb) matching atlas
        mask = (chrom_arr == c) & tv_arr & (cm_arr >= s_cm) & (cm_arr <= e_cm)
        if c == 6:
            mask &= ~((bp_arr >= 25_000_000) & (bp_arr <= 35_000_000))
        if c == 8:
            mask &= ~((bp_arr >= 7_000_000) & (bp_arr <= 13_000_000))
        cols = np.flatnonzero(mask)
        if len(cols) < 50:
            continue
        # Estimate reference mu, var on atlas reference split (strictly disjoint from Jewish profiles!)
        ref_dos = unpack_dosage(packed_mat, ref_rows, cols)
        r_obs = (ref_dos == 0) | (ref_dos == 2)
        n_r = r_obs.sum(axis=0).astype(np.float64)
        k_r = (ref_dos == 2).sum(axis=0).astype(np.float64)
        valid_m = n_r >= 20
        cols = cols[valid_m]
        n_r = n_r[valid_m]
        k_r = k_r[valid_m]
        if len(cols) < 50:
            continue
        mu = (k_r + 0.5) / (n_r + 1.0)
        var = mu * (1.0 - mu) / (n_r + 2.0)
        is_rare = (mu < 0.05) | (mu > 0.95)
        block, n_blocks = make_core_blocks(cm_arr[cols])

        c_dos = get_dos_for_mids(members, cols)
        # Check coverage per member; keep members with >= 40 observed TVs
        obs_cnt = ((c_dos == 0) | (c_dos == 2)).sum(axis=1)
        keep_idx = np.flatnonzero(obs_cnt >= 40)
        if len(keep_idx) < 3:
            continue
        kept_m = [members[i] for i in keep_idx.tolist()]
        c_dos = c_dos[keep_idx]

        cl = fit_multicopy_cluster(c_dos, block, n_blocks, mu, var, is_rare)
        n_copies = len(cl.copies)
        # Compute pairwise raw TV OH rates within vs between fitted copies
        within_oh, between_oh = [], []
        pair_details = []
        for a in range(len(kept_m)):
            for b in range(a + 1, len(kept_m)):
                both = ((c_dos[a] == 0) | (c_dos[a] == 2)) & ((c_dos[b] == 0) | (c_dos[b] == 2))
                nb = int(both.sum())
                if nb < 30:
                    continue
                oh = int((c_dos[a, both] != c_dos[b, both]).sum())
                rate = oh / nb
                if cl.labels[a] == cl.labels[b]:
                    within_oh.append(rate)
                else:
                    between_oh.append(rate)
                pair_details.append(f"{kept_m[a]}-{kept_m[b]}:{oh}/{nb}({rate:.3f})")

        copy_groups = []
        for ci in range(n_copies):
            ms = [kept_m[i] for i in np.flatnonzero(cl.labels == ci).tolist()]
            copy_groups.append(f"C{ci}=({','.join(ms)})")

        # Sensitivity: drop review=warning Erfurt profiles if >= 4 clean remain
        clean_idx = [i for i, m in enumerate(kept_m) if m not in warn_mids]
        clean_copies = "NA"
        clean_loco = "NA"
        if len(clean_idx) >= 4 and len(clean_idx) < len(kept_m):
            cl_clean = fit_multicopy_cluster(c_dos[clean_idx], block, n_blocks, mu, var, is_rare)
            clean_copies = str(len(cl_clean.copies))
            clean_loco = f"{cl_clean.loco_gain:.2f}"

        resolved_split = int(
            n_copies >= 2
            and cl.loco_gain >= 3.0
            and bool(within_oh)
            and bool(between_oh)
            and (float(np.mean(between_oh)) > float(np.mean(within_oh)))
        )
        hub_rows.append(
            {
                "label": label,
                "chrom": c,
                "start_cm": f"{s_cm:.1f}",
                "end_cm": f"{e_cm:.1f}",
                "bp_span": f"{int(bp_arr[cols[0]])}-{int(bp_arr[cols[-1]])}",
                "n_tv_markers": len(cols),
                "link_tiers": tiers,
                "k_contributors": len(kept_m),
                "has_tarrega": int(any(m.startswith("ROQ") for m in kept_m)),
                "has_warning_erfurt": int(any(m in warn_mids for m in kept_m)),
                "n_copies": n_copies,
                "loco_gain": f"{cl.loco_gain:.2f}",
                "copy_assignments": " | ".join(copy_groups),
                "mean_within_oh": f"{float(np.mean(within_oh)):.4f}" if within_oh else "NA",
                "mean_between_oh": f"{float(np.mean(between_oh)):.4f}" if between_oh else "NA",
                "resolved_multicopy_split": resolved_split,
                "clean_no_warning_copies": clean_copies,
                "clean_no_warning_loco": clean_loco,
                "pairwise_tv_oh": "; ".join(pair_details[:12]),
            }
        )

    hub_rows.sort(
        key=lambda r: (r["resolved_multicopy_split"], r["n_copies"], float(r["loco_gain"]), r["k_contributors"]),
        reverse=True,
    )
    write_tsv(
        out_dir / "jewish_multicopy_hubs.tsv",
        [
            "label",
            "chrom",
            "start_cm",
            "end_cm",
            "bp_span",
            "n_tv_markers",
            "link_tiers",
            "k_contributors",
            "has_tarrega",
            "has_warning_erfurt",
            "n_copies",
            "loco_gain",
            "copy_assignments",
            "mean_within_oh",
            "mean_between_oh",
            "resolved_multicopy_split",
            "clean_no_warning_copies",
            "clean_no_warning_loco",
            "pairwise_tv_oh",
        ],
        hub_rows,
    )
    print(
        f"[Module C3] refitted {len(hub_rows)} restored hubs | resolved_multicopy_splits="
        f"{sum(r['resolved_multicopy_split'] for r in hub_rows)}"
    )

    # =========================================================================
    # Summary & Provenance Manifest
    # =========================================================================
    c1_pos_known = [r for r in c1_rows if r["known_link_class"] != "unlinked"]
    c1_unlinked_std = [r for r in c1_rows if r["unlinked_lead_tier"] == "standard"]
    c1_unlinked_sp = [r for r in c1_rows if r["unlinked_lead_tier"] == "sparse_tier"]

    summary_rows = [
        {"module": "A", "metric": "jewish_focus_individuals_in_registry", "value": len(all_jewish_focus)},
        {"module": "A", "metric": "tarrega_missing_from_45panel_bundle", "value": len(missing_tarrega_gids)},
        {"module": "A", "metric": "erfurt_excluded_by_review_warning", "value": len(excluded_erfurt_gids)},
        {"module": "A", "metric": "jewish_individuals_in_atlas_catalog_v1", "value": len(in_atlas_jewish_mids)},
        {"module": "A", "metric": "atlas_jewish_ibd_cores", "value": len(jewish_vids)},
        {"module": "A", "metric": "polarity_check_I13864_exact_same", "value": f"{n_same}/{n_pol}"},
        {"module": "B1", "metric": "overlapping_core_pairs_ge4cm", "value": b1_tested},
        {"module": "B1", "metric": "overlapping_core_pairs_assessable_ge50tv", "value": b1_assessable},
        {"module": "B1", "metric": "overlapping_core_pairs_flagged", "value": b1_flagged},
        {"module": "B2", "metric": "nonjewish_profiles_scored_x_145_cores", "value": b2_total_tests},
        {"module": "B2", "metric": "nonjewish_assessable_tests", "value": b2_assessable_tests},
        {"module": "B2", "metric": "jewish_hotspot_cores_gt5_nonjewish_ge12", "value": len(b2_hotspot_vids)},
        {"module": "B2", "metric": "nonjewish_candidates_passing_full_gate", "value": len(b2_passing)},
        {"module": "C1", "metric": "heldout_known_link_core_pairs", "value": len(c1_pos_known)},
        {"module": "C1", "metric": "unlinked_leads_standard_tier", "value": len(c1_unlinked_std)},
        {"module": "C1", "metric": "unlinked_leads_sparse_tier", "value": len(c1_unlinked_sp)},
        {"module": "C2", "metric": "tarrega_11_x_nonjewish_14166_total_tests", "value": c2_total},
        {"module": "C2", "metric": "tarrega_nonjewish_assessable_tests", "value": c2_assessable},
        {"module": "C2", "metric": "tarrega_nonjewish_raw_hits_ge12", "value": c2_raw_hits},
        {"module": "C2", "metric": "tarrega_nonjewish_passing_full_gate", "value": sum(r["passes_c2_gate"] for r in c2_candidates)},
        {"module": "C3", "metric": "restored_jewish_hubs_refitted", "value": len(hub_rows)},
        {"module": "C3", "metric": "restored_jewish_hubs_resolved_multicopy", "value": sum(r["resolved_multicopy_split"] for r in hub_rows)},
        {"module": "meta", "metric": "toolkit_versions", "value": f"gn={genetic_network.__version__};gk={genetic_kinship.__version__};ak={adaptive_kinship.__version__};pa={getattr(pattern_atlas, '__version__', '0.1.0')}"},
        {"module": "meta", "metric": "elapsed_sec", "value": f"{time.time() - t0:.1f}"},
    ]
    write_tsv(out_dir / "coverage_summary.tsv", ["module", "metric", "value"], summary_rows)

    # Record inputs.tsv with public identifiers, sizes, and SHA-256 checksums (zero private paths!)
    input_specs = [
        ("genetic-networks/5b5f6c49/checksums.tsv", args.release_dir / "checksums.tsv", "public_registry"),
        ("genetic-networks/5b5f6c49/merged.jsonl", args.release_dir / "merged.jsonl", "public_registry"),
        ("genetic-networks/5b5f6c49/alternatives/jewish-exploratory.jsonl", exp_path, "public_registry"),
        ("merged_45panel/panel.tsv", args.panel_dir / "panel.tsv", "shared_historical_bundle"),
        ("merged_45panel/markers.snp", args.panel_dir / "markers.snp", "shared_historical_bundle"),
        ("merged_45panel/merge_manifest.tsv", args.panel_dir / "merge_manifest.tsv", "shared_historical_bundle"),
        ("atlas-catalog-v1/store/manifest.json", store / "manifest.json", "genetic-pattern-atlas"),
        ("PRJEB107193/roquetes_11_called.npz", args.tarrega_npz, "ENA_PRJEB107193_public_calls"),
        ("AADR_v66p1_1145078_public_grid_ref", args.tarrega_map_npz, "AADR_v66p1_public_marker_coords"),
    ]
    in_rows = []
    for label, fp, source in input_specs:
        in_rows.append(
            {
                "input_id": label,
                "source": source,
                "bytes": fp.stat().st_size,
                "sha256": sha256_file(fp),
            }
        )
    write_tsv(out_dir / "inputs.tsv", ["input_id", "source", "bytes", "sha256"], in_rows)
    print(f"[DONE] wrote all Track 3 outputs to {out_dir} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
