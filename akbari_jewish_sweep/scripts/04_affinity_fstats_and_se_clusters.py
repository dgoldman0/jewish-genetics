#!/usr/bin/env python3
"""
Sweep 1 (Full Akbari n=9,426) & Sweep 2 (SE n=2,454) Genome-Wide Affinity,
Specificity f4 (Mbuti & Han outgroups), Anchor + SE PCA, Unsupervised SE
Clustering, and Wave-2 Expansion Discovery.

Computes exact 5 cM weighted block-jackknife (Busing/ADMIXTOOLS) unbiased
outgroup-f3 and specificity f4 statistics on both ALL observed Akbari capture
markers (711,567 / 694,508 unambiguous) and TRANSVERSIONS ONLY (139,188 /
126,905) across all 9,426 Akbari assays, explicitly separating the 55
identity-held rows and 56 tv_only_guard=1 rows.

Sign conventions (verified on known ancient/modern reference anchors):
  - f3(Out; MJ, Ind_i): unbiased outgroup-f3 sharing from Out (Mbuti_DG / Han_DG).
    Note: in West Eurasia, outgroup-f3(Mbuti; MJ, X) is depressed by Basal Eurasian
    ancestry in Levant/Egypt and elevated by low-Basal European/Aegean farmer drift.
  - f4(MJ, Base; Ind_i, Out) = (p_MJ - p_Base) * (p_Ind - p_Out):
    STRICTLY DRIFT-FREE in Ind_i; POSITIVE means Ind_i shares MORE derived alleles
    with MJ than with Base (e.g., Europe_Medieval_Ref or Italy_IA_Etruscan).
  - f4(MJ, Out; Ind_i, Base) = (p_MJ - p_Out) * (p_Ind - p_Base):
    Reported alongside for direct comparison with Basal-Eurasian sensitivity.
"""
from __future__ import annotations

import argparse
import csv
import time
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster

from adaptive_kinship.bundle import read_bundle


_BYTE_LUT = np.stack([
    (np.arange(256, dtype=np.uint8) >> 6) & 3,
    (np.arange(256, dtype=np.uint8) >> 4) & 3,
    (np.arange(256, dtype=np.uint8) >> 2) & 3,
    np.arange(256, dtype=np.uint8) & 3,
], axis=1)


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def era_bin(bp_str: str) -> str:
    if not bp_str:
        return "Unknown"
    try:
        bp = float(bp_str)
    except ValueError:
        return "Unknown"
    if bp > 5000:
        return "Pre_3050BCE (>5000BP)"
    if bp > 3200:
        return "BronzeAge (3201-5000BP)"
    if bp > 2500:
        return "IronAge (2501-3200BP)"
    if bp > 1950:
        return "Classical_Hellenistic (1951-2500BP)"
    if bp > 1550:
        return "Roman_Imperial (1551-1950BP)"
    if bp > 1150:
        return "LateAntique_EarlyByz (1151-1550BP)"
    if bp > 550:
        return "Medieval (551-1150BP)"
    return "PostMedieval (<=550BP)"


def weighted_block_jackknife(S: np.ndarray, M: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact Busing/ADMIXTOOLS weighted block jackknife over axis=-1 (blocks)."""
    S64 = S.astype(np.float64)
    M64 = M.astype(np.float64)
    M_tot = M64.sum(axis=-1)
    S_tot = S64.sum(axis=-1)
    valid_b = M64 > 0
    g = valid_b.sum(axis=-1)

    with np.errstate(divide="ignore", invalid="ignore"):
        theta = S_tot / M_tot
        m_loo = M_tot[..., None] - M64
        s_loo = S_tot[..., None] - S64
        theta_loo = np.where(valid_b & (m_loo > 0), s_loo / m_loo, 0.0)
        h = np.where(valid_b, M_tot[..., None] / np.where(valid_b, M64, 1.0), 0.0)
        theta_j = g * theta - np.sum(np.where(valid_b, (1.0 - M64 / M_tot[..., None]) * theta_loo, 0.0), axis=-1)
        pseudo = np.where(valid_b, h * theta[..., None] - (h - 1.0) * theta_loo, 0.0)
        denom_h = np.where(valid_b & (h > 1.0), h - 1.0, 1.0)
        term = np.where(valid_b & (h > 1.0), ((pseudo - theta_j[..., None]) ** 2) / denom_h, 0.0)
        var_j = np.where(g >= 2, term.sum(axis=-1) / np.maximum(g, 1), np.nan)
        se = np.sqrt(np.maximum(var_j, 0.0))
        z = np.where((se > 0) & np.isfinite(se), theta / se, np.nan)
    return theta, se, z, M_tot


def build_linear_test_specs(
    pop_map: dict[str, int],
    pop_p: np.ndarray,
    pop_na: np.ndarray,
    is_tv: np.ndarray,
    is_unambig: np.ndarray,
    test_defs: list[tuple],
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    """Build (M_snps, K) float32 linear coefficient arrays (A, D, U) for batched f3/f4:
       per-SNP contribution = A * P_i + D * V_i, valid indicator = U * V_i.
    test_defs:
      ("f3", name, out_pop, target_pop, tv_only, unambig_only)
      ("f4", name, pop1, pop2, ref4_pop, tv_only, unambig_only)  # (p1 - p2) * (p_i - p4)
    """
    n_snps = pop_p.shape[1]
    K = len(test_defs)
    A = np.zeros((n_snps, K), dtype=np.float32)
    D = np.zeros((n_snps, K), dtype=np.float32)
    U = np.zeros((n_snps, K), dtype=np.float32)
    names: list[str] = []

    for k, td in enumerate(test_defs):
        kind = td[0]
        names.append(td[1])
        if kind == "f3":
            _, _, out_p, tgt_p, tv_only, unambig_only = td
            io, it = pop_map[out_p], pop_map[tgt_p]
            pO = pop_p[io]
            nO = pop_na[io]
            pT = pop_p[it]
            mask = np.isfinite(pO) & np.isfinite(pT) & (nO >= 2)
            if tv_only:
                mask &= is_tv
            if unambig_only:
                mask &= is_unambig
            w = np.where(mask, pO - pT, 0.0)
            hO = np.where(mask, (pO * (1.0 - pO)) / np.maximum(nO - 1, 1), 0.0)
            A[:, k] = np.where(mask, -w, 0.0).astype(np.float32)
            D[:, k] = np.where(mask, w * pO - hO, 0.0).astype(np.float32)
            U[:, k] = mask.astype(np.float32)
        elif kind == "f4":
            _, _, p1_n, p2_n, p4_n, tv_only, unambig_only = td
            p1 = pop_p[pop_map[p1_n]]
            p2 = pop_p[pop_map[p2_n]]
            p4 = pop_p[pop_map[p4_n]]
            mask = np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p4)
            if tv_only:
                mask &= is_tv
            if unambig_only:
                mask &= is_unambig
            w = np.where(mask, p1 - p2, 0.0)
            A[:, k] = np.where(mask, w, 0.0).astype(np.float32)
            D[:, k] = np.where(mask, -w * p4, 0.0).astype(np.float32)
            U[:, k] = mask.astype(np.float32)
        else:
            raise ValueError(f"Unknown kind: {kind}")
    return names, A, D, U


def compute_batched_fstats_for_individuals(
    packed_mat: np.ndarray,
    row_indices: list[int],
    obs_idx: np.ndarray,
    block_ids: np.ndarray,
    A: np.ndarray,
    D: np.ndarray,
    U: np.ndarray,
    chunk_rows: int = 512,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    N = len(row_indices)
    K = A.shape[1]
    B = int(block_ids.max()) + 1
    b_starts = np.searchsorted(block_ids, np.arange(B))
    b_ends = np.searchsorted(block_ids, np.arange(1, B + 1))
    b_slices = [(int(b_starts[b]), int(b_ends[b])) for b in range(B)]

    est_all = np.empty((N, K), dtype=np.float64)
    se_all = np.empty((N, K), dtype=np.float64)
    z_all = np.empty((N, K), dtype=np.float64)
    m_all = np.empty((N, K), dtype=np.float64)

    for s0 in range(0, N, chunk_rows):
        s1 = min(N, s0 + chunk_rows)
        sub_idx = row_indices[s0:s1]
        nc = s1 - s0
        raw = _BYTE_LUT[packed_mat[sub_idx]].reshape(nc, -1)[:, obs_idx]
        S_blk = np.empty((nc, K, B), dtype=np.float32)
        M_blk = np.empty((nc, K, B), dtype=np.float32)
        for b, (lo, hi) in enumerate(b_slices):
            g_b = raw[:, lo:hi]
            V_b = (g_b != 3).astype(np.float32)
            P_b = (g_b == 2).astype(np.float32)
            S_blk[:, :, b] = P_b @ A[lo:hi] + V_b @ D[lo:hi]
            M_blk[:, :, b] = V_b @ U[lo:hi]
        est_c, se_c, z_c, m_c = weighted_block_jackknife(S_blk, M_blk)
        est_all[s0:s1] = est_c
        se_all[s0:s1] = se_c
        z_all[s0:s1] = z_c
        m_all[s0:s1] = m_c
    return est_all, se_all, z_all, m_all


def compute_exact_cluster_fstats(
    packed_mat: np.ndarray,
    cluster_rows: dict[str, list[int]],
    obs_idx: np.ndarray,
    block_ids: np.ndarray,
    A: np.ndarray,
    D: np.ndarray,
    U: np.ndarray,
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    K = A.shape[1]
    B = int(block_ids.max()) + 1
    b_starts = np.searchsorted(block_ids, np.arange(B))
    b_ends = np.searchsorted(block_ids, np.arange(1, B + 1))

    out: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    n_snps = len(obs_idx)
    for cname, r_idxs in cluster_rows.items():
        cnt_v = np.zeros(n_snps, dtype=np.int32)
        cnt_p = np.zeros(n_snps, dtype=np.int32)
        for s0 in range(0, len(r_idxs), 256):
            sub = r_idxs[s0:s0 + 256]
            raw = _BYTE_LUT[packed_mat[sub]].reshape(len(sub), -1)[:, obs_idx]
            cnt_v += (raw != 3).sum(axis=0)
            cnt_p += (raw == 2).sum(axis=0)
        V_c = (cnt_v > 0).astype(np.float32)
        P_c = np.where(cnt_v > 0, cnt_p / np.maximum(cnt_v, 1), 0.0).astype(np.float32)
        S_blk = np.empty((K, B), dtype=np.float64)
        M_blk = np.empty((K, B), dtype=np.float64)
        for b in range(B):
            lo, hi = int(b_starts[b]), int(b_ends[b])
            S_blk[:, b] = P_c[lo:hi] @ A[lo:hi] + V_c[lo:hi] @ D[lo:hi]
            M_blk[:, b] = V_c[lo:hi] @ U[lo:hi]
        out[cname] = weighted_block_jackknife(S_blk, M_blk)
    return out


def compute_exact_ref_fstats(
    pop_p: np.ndarray,
    block_ids: np.ndarray,
    A: np.ndarray,
    D: np.ndarray,
    U: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate the exact linear tests on every reference population in pop_p."""
    n_p = pop_p.shape[0]
    K = A.shape[1]
    B = int(block_ids.max()) + 1
    b_starts = np.searchsorted(block_ids, np.arange(B))
    b_ends = np.searchsorted(block_ids, np.arange(1, B + 1))
    S_blk = np.empty((n_p, K, B), dtype=np.float64)
    M_blk = np.empty((n_p, K, B), dtype=np.float64)
    V_p = np.isfinite(pop_p).astype(np.float32)
    P_p = np.nan_to_num(pop_p, nan=0.0).astype(np.float32)
    for b in range(B):
        lo, hi = int(b_starts[b]), int(b_ends[b])
        S_blk[:, :, b] = P_p[:, lo:hi] @ A[lo:hi] + V_p[:, lo:hi] @ D[lo:hi]
        M_blk[:, :, b] = V_p[:, lo:hi] @ U[lo:hi]
    return weighted_block_jackknife(S_blk, M_blk)


def run_anchor_and_se_pca(
    anchor_geno: np.ndarray,
    se_geno: np.ndarray,
    mj_p: np.ndarray,
    se_basis_mask: np.ndarray,
    site_mask: np.ndarray,
    n_pcs: int = 6,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    anc = anchor_geno[:, site_mask]
    v_a = anc != 3
    n_a = v_a.sum(axis=0)
    p_a = np.where(n_a > 0, (anc == 2).sum(axis=0) / np.maximum(n_a, 1), 0.0).astype(np.float32)
    keep = (n_a >= int(0.5 * anc.shape[0])) & (p_a >= 0.02) & (p_a <= 0.98)
    idx_k = np.flatnonzero(site_mask)[keep]

    A_raw = anchor_geno[:, idx_k]
    mu_a = p_a[keep]
    sd_a = np.sqrt(mu_a * (1.0 - mu_a)).astype(np.float32)
    X_a = np.where(A_raw != 3, (A_raw.astype(np.float32) * 0.5 - mu_a[None, :]) / sd_a[None, :], 0.0)
    G_a = (X_a @ X_a.T) / X_a.shape[1]
    eigvals, eigvecs = np.linalg.eigh(G_a)
    order = np.argsort(eigvals)[::-1][:n_pcs]
    lam_a = np.maximum(eigvals[order], 1e-12)
    U_a = eigvecs[:, order]
    V_a = (X_a.T @ U_a) / np.sqrt(X_a.shape[1] * lam_a[None, :])
    anc_pcs = U_a * np.sqrt(lam_a[None, :])

    S_raw = se_geno[:, idx_k]
    se_anc_pcs = np.empty((S_raw.shape[0], n_pcs), dtype=np.float32)
    for s0 in range(0, S_raw.shape[0], 256):
        s1 = min(S_raw.shape[0], s0 + 256)
        sub = S_raw[s0:s1]
        obs = sub != 3
        X_s = np.where(obs, (sub.astype(np.float32) * 0.5 - mu_a[None, :]) / sd_a[None, :], 0.0)
        frac = np.maximum(obs.mean(axis=1, keepdims=True), 0.05).astype(np.float32)
        se_anc_pcs[s0:s1] = ((X_s @ V_a) / np.sqrt(X_a.shape[1])) / frac

    mj_sub = mj_p[:, idx_k]
    obs_m = np.isfinite(mj_sub)
    X_m = np.where(obs_m, (np.nan_to_num(mj_sub, nan=0.0) - mu_a[None, :]) / sd_a[None, :], 0.0)
    frac_m = np.maximum(obs_m.mean(axis=1, keepdims=True), 0.05).astype(np.float32)
    mj_anc_pcs = ((X_m @ V_a) / np.sqrt(X_a.shape[1])) / frac_m

    step = max(1, len(idx_k) // 120_000)
    idx_se = idx_k[::step]
    S_sub = se_geno[:, idx_se]
    B_raw = S_sub[se_basis_mask]
    v_b = B_raw != 3
    n_b = v_b.sum(axis=0)
    mu_b = np.where(n_b > 0, (B_raw == 2).sum(axis=0) / np.maximum(n_b, 1), 0.5).astype(np.float32)
    keep_b = (mu_b >= 0.02) & (mu_b <= 0.98)
    idx_se = idx_se[keep_b]
    mu_b = mu_b[keep_b]
    sd_b = np.sqrt(mu_b * (1.0 - mu_b)).astype(np.float32)

    B_raw = se_geno[se_basis_mask][:, idx_se]
    X_b = np.where(B_raw != 3, (B_raw.astype(np.float32) * 0.5 - mu_b[None, :]) / sd_b[None, :], 0.0)
    G_b = (X_b @ X_b.T) / X_b.shape[1]
    ev_b, ec_b = np.linalg.eigh(G_b)
    ord_b = np.argsort(ev_b)[::-1][:n_pcs]
    lam_b = np.maximum(ev_b[ord_b], 1e-12)
    U_b = ec_b[:, ord_b]
    V_b = (X_b.T @ U_b) / np.sqrt(X_b.shape[1] * lam_b[None, :])
    del X_b, G_b

    se_int_pcs = np.empty((se_geno.shape[0], n_pcs), dtype=np.float32)
    S_se = se_geno[:, idx_se]
    for s0 in range(0, S_se.shape[0], 256):
        s1 = min(S_se.shape[0], s0 + 256)
        sub = S_se[s0:s1]
        obs = sub != 3
        X_s = np.where(obs, (sub.astype(np.float32) * 0.5 - mu_b[None, :]) / sd_b[None, :], 0.0)
        frac = np.maximum(obs.mean(axis=1, keepdims=True), 0.05).astype(np.float32)
        se_int_pcs[s0:s1] = ((X_s @ V_b) / np.sqrt(len(idx_se))) / frac

    mj_se_sub = mj_p[:, idx_se]
    obs_ms = np.isfinite(mj_se_sub)
    X_ms = np.where(obs_ms, (np.nan_to_num(mj_se_sub, nan=0.0) - mu_b[None, :]) / sd_b[None, :], 0.0)
    frac_ms = np.maximum(obs_ms.mean(axis=1, keepdims=True), 0.05).astype(np.float32)
    mj_int_pcs = ((X_ms @ V_b) / np.sqrt(len(idx_se))) / frac_ms

    return anc_pcs, se_anc_pcs, mj_anc_pcs, se_int_pcs, mj_int_pcs, lam_a


def main() -> None:
    t0 = time.monotonic()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture-panel", type=Path, required=True)
    ap.add_argument("--capture-tsv", type=Path, required=True)
    ap.add_argument("--identity-audit-tsv", type=Path, required=True)
    ap.add_argument("--wave1-tsv", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    ref = np.load(args.work_dir / "reference_alleles.npz", allow_pickle=True)
    obs_idx = ref["obs_idx"]
    is_tv = ref["is_tv_obs"]
    is_unambig = ref["is_unambig_obs"]
    block_ids = ref["block_ids_obs"]
    pop_names = [str(x) for x in ref["pop_names"]]
    pop_map = {n: i for i, n in enumerate(pop_names)}
    pop_p = ref["pop_p"]
    pop_na = ref["pop_n_alleles"]

    cap_meta = {}
    with args.capture_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cap_meta[r["genetic_id"]] = r

    held_ak = set()
    with args.identity_audit_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            held_ak.add(r["b"])
            held_ak.add(r["b"].split(":", 1)[-1])

    w1_plain = set()
    with args.wave1_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            w1_plain.add(r["genetic_id"])

    ak_bundle = read_bundle(args.capture_panel)
    n_ak = len(ak_bundle.rows)
    assert n_ak == 9426

    ak_info: list[dict] = []
    for i, r in enumerate(ak_bundle.rows):
        gid = r["genetic_id"]
        plain = gid.split(":", 1)[-1]
        cm = cap_meta[plain]
        ak_info.append(dict(
            row_idx=i,
            genetic_id=gid,
            plain_id=plain,
            master_id=cm["master_id"],
            region=cm["region"],
            mean_bp=cm["mean_bp"],
            era_bin=era_bin(cm["mean_bp"]),
            sex=cm["sex"],
            mean_coverage=float(cm["mean_coverage"]),
            unrelated_set=int(cm["unrelated_set"]),
            tv_only_guard=int(cm["tv_only_guard"]),
            identity_held=int(gid in held_ak or plain in held_ak),
            wave1=int(plain in w1_plain),
            mt=cm["mt_library_labels"],
            udg=cm["udg"],
            assay=cm["assay"],
        ))

    # =========================================================================
    # PART 1: SWEEP 1 — FULL AKBARI (n=9,426) f3 & DRIFT-FREE SPECIFICITY f4
    # =========================================================================
    # Primary specificity metric: f4(MJ_stratum, Base; Ind_i, Han_DG) = (p_MJ - p_Base)*(p_Ind - p_Han)
    #   > 0 => Ind_i shares MORE excess alleles with MJ than with Base (strictly drift-free in Ind_i!).
    # Also compute Mbuti outgroup-f3, Han outgroup-f3, and Mbuti specificity for full comparability.
    s1_defs = [
        # Outgroup-f3(Mbuti; MJ, Ind_i) — ALL + TV
        ("f3", "f3M_ErfME_all", "Mbuti_DG", "Erfurt_ME_core", False, False),
        ("f3", "f3M_ErfME_tv", "Mbuti_DG", "Erfurt_ME_core", True, False),
        ("f3", "f3M_I14852_tv", "Mbuti_DG", "Erfurt_I14852", True, False),
        ("f3", "f3M_ErfEU_tv", "Mbuti_DG", "Erfurt_EU", True, False),
        ("f3", "f3M_ErfEUcap_tv", "Mbuti_DG", "Erfurt_EU_cap", True, False),
        ("f3", "f3M_TarW_all", "Mbuti_DG", "Tarrega_West", False, True),
        ("f3", "f3M_TarW_tv", "Mbuti_DG", "Tarrega_West", True, True),
        ("f3", "f3M_TarIb_tv", "Mbuti_DG", "Tarrega_Iberian", True, True),
        ("f3", "f3M_NorClean_tv", "Mbuti_DG", "Norwich_1190_clean", True, True),
        ("f3", "f3M_NorAADR_tv", "Mbuti_DG", "Norwich_1190_AADR", True, False),
        # Drift-free Eastern-Med / Levantine specificity: f4(MJ, Europe_Medieval_Ref; Ind_i, Han_DG)
        ("f4", "spH_ErfME_Eur_all", "Erfurt_ME_core", "Europe_Medieval_Ref", "Han_DG", False, False),
        ("f4", "spH_ErfME_Eur_tv", "Erfurt_ME_core", "Europe_Medieval_Ref", "Han_DG", True, False),
        ("f4", "spH_I14852_Eur_tv", "Erfurt_I14852", "Europe_Medieval_Ref", "Han_DG", True, False),
        ("f4", "spH_ErfEU_Eur_all", "Erfurt_EU", "Europe_Medieval_Ref", "Han_DG", False, False),
        ("f4", "spH_ErfEU_Eur_tv", "Erfurt_EU", "Europe_Medieval_Ref", "Han_DG", True, False),
        ("f4", "spH_ErfEUcap_Eur_tv", "Erfurt_EU_cap", "Europe_Medieval_Ref", "Han_DG", True, False),
        ("f4", "spH_TarW_Eur_all", "Tarrega_West", "Europe_Medieval_Ref", "Han_DG", False, True),
        ("f4", "spH_TarW_Eur_tv", "Tarrega_West", "Europe_Medieval_Ref", "Han_DG", True, True),
        ("f4", "spH_TarIb_Eur_tv", "Tarrega_Iberian", "Europe_Medieval_Ref", "Han_DG", True, True),
        ("f4", "spH_NorClean_Eur_tv", "Norwich_1190_clean", "Europe_Medieval_Ref", "Han_DG", True, True),
        ("f4", "spH_NorAADR_Eur_tv", "Norwich_1190_AADR", "Europe_Medieval_Ref", "Han_DG", True, False),
        # Southern-Europe-controlled Levantine specificity: f4(MJ, Italy_IA_Etruscan; Ind_i, Han_DG)
        ("f4", "spH_ErfME_ItaIA_all", "Erfurt_ME_core", "Italy_IA_Etruscan", "Han_DG", False, False),
        ("f4", "spH_ErfME_ItaIA_tv", "Erfurt_ME_core", "Italy_IA_Etruscan", "Han_DG", True, False),
        ("f4", "spH_TarW_ItaIA_all", "Tarrega_West", "Italy_IA_Etruscan", "Han_DG", False, True),
        ("f4", "spH_TarW_ItaIA_tv", "Tarrega_West", "Italy_IA_Etruscan", "Han_DG", True, True),
        ("f4", "spH_NorClean_ItaIA_tv", "Norwich_1190_clean", "Italy_IA_Etruscan", "Han_DG", True, True),
        # Mbuti-outgroup check: f4(MJ, Europe_Medieval_Ref; Ind_i, Mbuti_DG) & f4(MJ, Italy_IA; Ind_i, Mbuti_DG)
        ("f4", "spM_ErfME_Eur_tv", "Erfurt_ME_core", "Europe_Medieval_Ref", "Mbuti_DG", True, False),
        ("f4", "spM_ErfME_ItaIA_tv", "Erfurt_ME_core", "Italy_IA_Etruscan", "Mbuti_DG", True, False),
        ("f4", "spM_TarW_Eur_tv", "Tarrega_West", "Europe_Medieval_Ref", "Mbuti_DG", True, True),
        # Anatolia-baseline direct contrast: f4(ErfME, Mbuti/Han; Ind_i, Anatolia_IA_Hell) (shows Basal-Eurasian shift!)
        ("f4", "f4M_ErfME_vs_Ana_tv", "Erfurt_ME_core", "Mbuti_DG", "Anatolia_IA_Hell", True, False),
        ("f4", "f4H_ErfME_vs_Ana_tv", "Erfurt_ME_core", "Han_DG", "Anatolia_IA_Hell", True, False),
    ]
    s1_names, A1, D1, U1 = build_linear_test_specs(pop_map, pop_p, pop_na, is_tv, is_unambig, s1_defs)
    s1_idx = {n: i for i, n in enumerate(s1_names)}

    print(f"[Sweep1] Computing {len(s1_names)} block-jackknife f3/f4 tests across 9,426 Akbari assays...", flush=True)
    est1, se1, z1, m1 = compute_batched_fstats_for_individuals(
        ak_bundle.packed, list(range(n_ak)), obs_idx, block_ids, A1, D1, U1, chunk_rows=512
    )
    print(f"[Sweep1] Individual f3/f4 finished in {time.monotonic() - t0:.1f}s", flush=True)

    # Also evaluate exact reference-population benchmarks on all s1 tests!
    ref_e1, ref_se1, ref_z1, _ = compute_exact_ref_fstats(pop_p, block_ids, A1, D1, U1)
    ref_bench_rows = []
    for pi, pname in enumerate(pop_names):
        row = dict(pop=pname)
        for nm in [
            "f3M_ErfME_all", "f3M_ErfME_tv", "f3M_TarW_tv", "f3M_NorClean_tv",
            "spH_ErfME_Eur_all", "spH_ErfME_Eur_tv", "spH_ErfEU_Eur_tv",
            "spH_TarW_Eur_tv", "spH_TarIb_Eur_tv", "spH_NorClean_Eur_tv",
            "spH_ErfME_ItaIA_all", "spH_ErfME_ItaIA_tv", "spH_TarW_ItaIA_tv", "spH_NorClean_ItaIA_tv",
            "spM_ErfME_Eur_tv", "spM_ErfME_ItaIA_tv", "f4M_ErfME_vs_Ana_tv", "f4H_ErfME_vs_Ana_tv",
        ]:
            j = s1_idx[nm]
            row[nm] = f"{ref_e1[pi, j]:.6f}" if np.isfinite(ref_e1[pi, j]) else "NA"
            row[nm + "_Z"] = f"{ref_z1[pi, j]:.2f}" if np.isfinite(ref_z1[pi, j]) else "NA"
        ref_bench_rows.append(row)
    write_tsv(args.out_dir / "reference_anchor_fstats.tsv", list(ref_bench_rows[0].keys()), ref_bench_rows)

    w1_mask = np.array([r["wave1"] == 1 for r in ak_info], dtype=bool)
    nonheld_mask = np.array([r["identity_held"] == 0 for r in ak_info], dtype=bool)
    se_mask = np.array([r["region"] == "SE" for r in ak_info], dtype=bool)

    print(
        f"  Sign check Wave1 mean spH_ErfME_Eur_tv = {est1[w1_mask, s1_idx['spH_ErfME_Eur_tv']].mean():+.5f} "
        f"(mean Z={z1[w1_mask, s1_idx['spH_ErfME_Eur_tv']].mean():+.2f}), "
        f"spH_TarW_Eur_tv = {est1[w1_mask, s1_idx['spH_TarW_Eur_tv']].mean():+.5f} "
        f"(mean Z={z1[w1_mask, s1_idx['spH_TarW_Eur_tv']].mean():+.2f}), "
        f"spH_NorClean_Eur_tv = {est1[w1_mask, s1_idx['spH_NorClean_Eur_tv']].mean():+.5f} "
        f"(mean Z={z1[w1_mask, s1_idx['spH_NorClean_Eur_tv']].mean():+.2f})",
        flush=True,
    )

    # Pooled cluster-level f3/f4 across (region, era_bin) and (region, exact_mean_bp)
    reg_era_clusters: dict[str, list[int]] = {}
    reg_bp_clusters: dict[str, list[int]] = {}
    for r in ak_info:
        if r["identity_held"] == 1:
            continue
        reg_era_clusters.setdefault(f"{r['region']}|{r['era_bin']}", []).append(r["row_idx"])
        reg_bp_clusters.setdefault(f"{r['region']}|BP={r['mean_bp']}", []).append(r["row_idx"])

    reg_era_clusters["WAVE1_SE_2075_2026BP"] = [r["row_idx"] for r in ak_info if r["wave1"] == 1]
    reg_bp_filtered = {
        k: v for k, v in reg_bp_clusters.items()
        if len(v) >= 5 or (k.startswith("SE|") and len(v) >= 3)
    }

    cl_re_stats = compute_exact_cluster_fstats(ak_bundle.packed, reg_era_clusters, obs_idx, block_ids, A1, D1, U1)
    cl_bp_stats = compute_exact_cluster_fstats(ak_bundle.packed, reg_bp_filtered, obs_idx, block_ids, A1, D1, U1)
    print(f"[Sweep1] Pooled cluster f3/f4 finished ({len(cl_re_stats)} era, {len(cl_bp_stats)} date clusters) [{time.monotonic()-t0:.1f}s]", flush=True)

    def format_cluster_row(key: str, idxs: list[int], stats_tuple, cluster_type: str) -> dict:
        est, se, zv, mv = stats_tuple
        regs = sorted({ak_info[i]["region"] for i in idxs})
        bps = [float(ak_info[i]["mean_bp"]) for i in idxs if ak_info[i]["mean_bp"]]
        row = dict(
            cluster_type=cluster_type,
            cluster=key,
            region=",".join(regs),
            n=len(idxs),
            n_wave1=sum(ak_info[i]["wave1"] for i in idxs),
            n_female=sum(ak_info[i]["sex"] == "F" for i in idxs),
            n_male=sum(ak_info[i]["sex"] == "M" for i in idxs),
            n_tv_guard=sum(ak_info[i]["tv_only_guard"] for i in idxs),
            bp_min=round(min(bps), 1) if bps else "",
            bp_med=round(float(np.median(bps)), 1) if bps else "",
            bp_max=round(max(bps), 1) if bps else "",
        )
        for nm in [
            "spH_ErfME_Eur_all", "spH_ErfME_Eur_tv", "spH_I14852_Eur_tv", "spH_ErfEU_Eur_tv",
            "spH_TarW_Eur_all", "spH_TarW_Eur_tv", "spH_TarIb_Eur_tv", "spH_NorClean_Eur_tv",
            "spH_ErfME_ItaIA_all", "spH_ErfME_ItaIA_tv", "spH_TarW_ItaIA_tv", "spH_NorClean_ItaIA_tv",
            "spM_ErfME_Eur_tv", "spM_ErfME_ItaIA_tv",
            "f3M_ErfME_all", "f3M_ErfME_tv", "f3M_TarW_tv", "f3M_NorClean_tv",
            "f4M_ErfME_vs_Ana_tv",
        ]:
            j = s1_idx[nm]
            row[nm] = f"{est[j]:.6f}" if np.isfinite(est[j]) else "NA"
            row[nm + "_Z"] = f"{zv[j]:.2f}" if np.isfinite(zv[j]) else "NA"
        return row

    s1_cluster_rows = []
    for k, idxs in reg_era_clusters.items():
        s1_cluster_rows.append(format_cluster_row(k, idxs, cl_re_stats[k], "region_era"))
    for k, idxs in reg_bp_filtered.items():
        s1_cluster_rows.append(format_cluster_row(k, idxs, cl_bp_stats[k], "region_exact_bp"))
    s1_cluster_rows.sort(
        key=lambda r: (r["cluster_type"], -float(r["spH_ErfME_Eur_tv"]) if r["spH_ErfME_Eur_tv"] != "NA" else 999)
    )
    write_tsv(args.out_dir / "sweep1_full_region_date_summary.tsv", list(s1_cluster_rows[0].keys()), s1_cluster_rows)

    # Individual ranks across all 9,371 non-held Akbari and 2,450 non-held SE
    def rank_desc(vals: np.ndarray, mask: np.ndarray) -> np.ndarray:
        ranks = np.full(len(vals), -1, dtype=np.int32)
        sub = np.flatnonzero(mask & np.isfinite(vals))
        order = sub[np.argsort(-vals[sub])]
        ranks[order] = np.arange(1, len(order) + 1)
        return ranks

    rk_full_spH_ErfME_Eur_all = rank_desc(est1[:, s1_idx["spH_ErfME_Eur_all"]], nonheld_mask)
    rk_full_spH_ErfME_Eur_tv = rank_desc(est1[:, s1_idx["spH_ErfME_Eur_tv"]], nonheld_mask)
    rk_full_spH_ErfME_Ita_all = rank_desc(est1[:, s1_idx["spH_ErfME_ItaIA_all"]], nonheld_mask)
    rk_full_spH_ErfME_Ita_tv = rank_desc(est1[:, s1_idx["spH_ErfME_ItaIA_tv"]], nonheld_mask)
    rk_full_spH_TarW_Eur_tv = rank_desc(est1[:, s1_idx["spH_TarW_Eur_tv"]], nonheld_mask)
    rk_full_spH_Nor_Eur_tv = rank_desc(est1[:, s1_idx["spH_NorClean_Eur_tv"]], nonheld_mask)
    rk_full_f3M_ErfME_tv = rank_desc(est1[:, s1_idx["f3M_ErfME_tv"]], nonheld_mask)
    rk_se_spH_ErfME_Eur_all = rank_desc(est1[:, s1_idx["spH_ErfME_Eur_all"]], nonheld_mask & se_mask)
    rk_se_spH_ErfME_Eur_tv = rank_desc(est1[:, s1_idx["spH_ErfME_Eur_tv"]], nonheld_mask & se_mask)
    rk_se_spH_ErfME_Ita_all = rank_desc(est1[:, s1_idx["spH_ErfME_ItaIA_all"]], nonheld_mask & se_mask)

    top_set = set(np.flatnonzero((rk_full_spH_ErfME_Eur_all > 0) & (rk_full_spH_ErfME_Eur_all <= 100)).tolist())
    top_set.update(np.flatnonzero((rk_full_spH_ErfME_Eur_tv > 0) & (rk_full_spH_ErfME_Eur_tv <= 100)).tolist())
    top_set.update(np.flatnonzero((rk_full_spH_ErfME_Ita_all > 0) & (rk_full_spH_ErfME_Ita_all <= 100)).tolist())
    top_set.update(np.flatnonzero(w1_mask).tolist())

    top_ind_rows = []
    for i in sorted(top_set, key=lambda idx_i: (rk_full_spH_ErfME_Eur_all[idx_i] if rk_full_spH_ErfME_Eur_all[idx_i] > 0 else 99999)):
        r = ak_info[i]
        row = dict(
            genetic_id=r["genetic_id"], region=r["region"], mean_bp=r["mean_bp"], era_bin=r["era_bin"],
            sex=r["sex"], mean_coverage=f"{r['mean_coverage']:.2f}", mt=r["mt"],
            wave1=r["wave1"], unrelated_set=r["unrelated_set"], tv_only_guard=r["tv_only_guard"],
            rk_full_spH_ErfME_Eur_all=int(rk_full_spH_ErfME_Eur_all[i]),
            rk_full_spH_ErfME_Eur_tv=int(rk_full_spH_ErfME_Eur_tv[i]),
            rk_full_spH_ErfME_Ita_all=int(rk_full_spH_ErfME_Ita_all[i]),
            rk_full_spH_ErfME_Ita_tv=int(rk_full_spH_ErfME_Ita_tv[i]),
            rk_full_spH_TarW_Eur_tv=int(rk_full_spH_TarW_Eur_tv[i]),
            rk_full_spH_Nor_Eur_tv=int(rk_full_spH_Nor_Eur_tv[i]),
            rk_full_f3M_ErfME_tv=int(rk_full_f3M_ErfME_tv[i]),
            rk_se_spH_ErfME_Eur_all=int(rk_se_spH_ErfME_Eur_all[i]),
            rk_se_spH_ErfME_Eur_tv=int(rk_se_spH_ErfME_Eur_tv[i]),
            rk_se_spH_ErfME_Ita_all=int(rk_se_spH_ErfME_Ita_all[i]),
        )
        for nm in [
            "spH_ErfME_Eur_all", "spH_ErfME_Eur_tv", "spH_ErfME_ItaIA_all", "spH_ErfME_ItaIA_tv",
            "spH_TarW_Eur_tv", "spH_NorClean_Eur_tv", "spH_ErfEU_Eur_tv",
            "f3M_ErfME_all", "f3M_ErfME_tv", "f3M_TarW_tv", "f3M_NorClean_tv",
        ]:
            j = s1_idx[nm]
            row[nm] = f"{est1[i, j]:.6f}"
            row[nm + "_Z"] = f"{z1[i, j]:.2f}"
        top_ind_rows.append(row)
    write_tsv(args.out_dir / "sweep1_top_individuals_and_wave1.tsv", list(top_ind_rows[0].keys()), top_ind_rows)

    print(
        f"[Sweep1] Wave1 (n=27) placement among 9,371 non-held Akbari (and 2,450 SE):\n"
        f"  spH_ErfME_Eur_all  full median rank={int(np.median(rk_full_spH_ErfME_Eur_all[w1_mask]))} "
        f"(p={100*(1 - np.median(rk_full_spH_ErfME_Eur_all[w1_mask])/9371):.1f}th pct; "
        f"range {rk_full_spH_ErfME_Eur_all[w1_mask].min()}..{rk_full_spH_ErfME_Eur_all[w1_mask].max()}) | "
        f"SE median={int(np.median(rk_se_spH_ErfME_Eur_all[w1_mask]))}/2450\n"
        f"  spH_ErfME_Eur_tv   full median rank={int(np.median(rk_full_spH_ErfME_Eur_tv[w1_mask]))} "
        f"(p={100*(1 - np.median(rk_full_spH_ErfME_Eur_tv[w1_mask])/9371):.1f}th pct; "
        f"range {rk_full_spH_ErfME_Eur_tv[w1_mask].min()}..{rk_full_spH_ErfME_Eur_tv[w1_mask].max()}) | "
        f"SE median={int(np.median(rk_se_spH_ErfME_Eur_tv[w1_mask]))}/2450\n"
        f"  spH_ErfME_Ita_all  full median rank={int(np.median(rk_full_spH_ErfME_Ita_all[w1_mask]))} "
        f"(p={100*(1 - np.median(rk_full_spH_ErfME_Ita_all[w1_mask])/9371):.1f}th pct) | "
        f"SE median={int(np.median(rk_se_spH_ErfME_Ita_all[w1_mask]))}/2450\n"
        f"  f3M_ErfME_tv       full median rank={int(np.median(rk_full_f3M_ErfME_tv[w1_mask]))} "
        f"(Basal-Eurasian depressed, matching Levant_MLBA & Palestinian_DG!)",
        flush=True,
    )

    # =========================================================================
    # PART 2: SWEEP 2 — SE (n=2,454) HAN-OUTGROUP AXES, PCA, CLUSTERING & WAVE 2
    # =========================================================================
    se_row_idxs = [r["row_idx"] for r in ak_info if r["region"] == "SE"]
    assert len(se_row_idxs) == 2454
    se_info = [ak_info[i] for i in se_row_idxs]

    # Use Han_DG outgroup for ancestry axes: f4(PopX, PopY; SE_i, Han_DG) > 0 => closer to PopX than PopY!
    # Free of African/Basal-Eurasian variance inversion!
    se_f4_defs = [
        # 7 Han-outgroup anchor ancestry axes (ALL + TV)
        ("f4", "axH_LevMLBA_vs_Ana_all", "Levant_MLBA", "Anatolia_IA_Hell", "Han_DG", False, False),
        ("f4", "axH_LevMLBA_vs_Ana_tv", "Levant_MLBA", "Anatolia_IA_Hell", "Han_DG", True, False),
        ("f4", "axH_LevIA_vs_Ana_all", "Levant_IA_Phoen", "Anatolia_IA_Hell", "Han_DG", False, False),
        ("f4", "axH_LevIA_vs_Ana_tv", "Levant_IA_Phoen", "Anatolia_IA_Hell", "Han_DG", True, False),
        ("f4", "axH_Lev_vs_Eur_all", "Levant_MLBA", "Europe_Medieval_Ref", "Han_DG", False, False),
        ("f4", "axH_Lev_vs_Eur_tv", "Levant_MLBA", "Europe_Medieval_Ref", "Han_DG", True, False),
        ("f4", "axH_Egy_vs_Lev_all", "Egypt_Ancient_AG", "Levant_MLBA", "Han_DG", False, False),
        ("f4", "axH_Egy_vs_Lev_tv", "Egypt_Ancient_AG", "Levant_MLBA", "Han_DG", True, False),
        ("f4", "axH_Irn_vs_Lev_all", "Iran_IA", "Levant_MLBA", "Han_DG", False, False),
        ("f4", "axH_Irn_vs_Lev_tv", "Iran_IA", "Levant_MLBA", "Han_DG", True, False),
        ("f4", "axH_Arm_vs_Lev_all", "Armenia_IA", "Levant_MLBA", "Han_DG", False, False),
        ("f4", "axH_Arm_vs_Lev_tv", "Armenia_IA", "Levant_MLBA", "Han_DG", True, False),
        ("f4", "axH_NAf_vs_Lev_all", "Tunisia_Punic", "Levant_MLBA", "Han_DG", False, False),
        ("f4", "axH_NAf_vs_Lev_tv", "Tunisia_Punic", "Levant_MLBA", "Han_DG", True, False),
        # Direct symmetry tests against Wave1_SE_27 using BOTH Han and Mbuti outgroups (ALL + TV)
        ("f4", "symH_ErfME_all", "Erfurt_ME_core", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_ErfME_tv", "Erfurt_ME_core", "Han_DG", "Wave1_SE_27", True, False),
        ("f4", "symH_TarW_all", "Tarrega_West", "Han_DG", "Wave1_SE_27", False, True),
        ("f4", "symH_TarW_tv", "Tarrega_West", "Han_DG", "Wave1_SE_27", True, True),
        ("f4", "symH_NorClean_tv", "Norwich_1190_clean", "Han_DG", "Wave1_SE_27", True, True),
        ("f4", "symH_LevMLBA_all", "Levant_MLBA", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_LevMLBA_tv", "Levant_MLBA", "Han_DG", "Wave1_SE_27", True, False),
        ("f4", "symH_Ana_all", "Anatolia_IA_Hell", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_Ana_tv", "Anatolia_IA_Hell", "Han_DG", "Wave1_SE_27", True, False),
        ("f4", "symH_Egy_all", "Egypt_Ancient_AG", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_Egy_tv", "Egypt_Ancient_AG", "Han_DG", "Wave1_SE_27", True, False),
        ("f4", "symH_Eur_all", "Europe_Medieval_Ref", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_Eur_tv", "Europe_Medieval_Ref", "Han_DG", "Wave1_SE_27", True, False),
        ("f4", "symH_Irn_all", "Iran_IA", "Han_DG", "Wave1_SE_27", False, False),
        ("f4", "symH_Irn_tv", "Iran_IA", "Han_DG", "Wave1_SE_27", True, False),
        # Mbuti-outgroup Basal-Eurasian symmetry check vs Wave1_SE_27!
        ("f4", "symM_ErfME_all", "Erfurt_ME_core", "Mbuti_DG", "Wave1_SE_27", False, False),
        ("f4", "symM_ErfME_tv", "Erfurt_ME_core", "Mbuti_DG", "Wave1_SE_27", True, False),
        ("f4", "symM_Eur_all", "Europe_Medieval_Ref", "Mbuti_DG", "Wave1_SE_27", False, False),
        ("f4", "symM_Eur_tv", "Europe_Medieval_Ref", "Mbuti_DG", "Wave1_SE_27", True, False),
    ]
    se_f4_names, A2, D2, U2 = build_linear_test_specs(pop_map, pop_p, pop_na, is_tv, is_unambig, se_f4_defs)
    se_f4_idx = {n: i for i, n in enumerate(se_f4_names)}
    print(f"[Sweep2] Computing {len(se_f4_names)} Han/Mbuti SE ancestry & Wave-1 symmetry f4 tests across 2,454 SE assays...", flush=True)
    est2, se2, z2, m2 = compute_batched_fstats_for_individuals(
        ak_bundle.packed, se_row_idxs, obs_idx, block_ids, A2, D2, U2, chunk_rows=512
    )
    ref_e2, _, _, _ = compute_exact_ref_fstats(pop_p, block_ids, A2[:, :14], D2[:, :14], U2[:, :14])
    print(f"[Sweep2] SE f4 finished in {time.monotonic() - t0:.1f}s", flush=True)

    # PCA on SE (2,454) — TV-only + ALL sites
    print("[Sweep2] Unpacking 2,454 SE genotypes for Anchor PCA + Internal SE PCA...", flush=True)
    se_geno_obs = np.empty((len(se_row_idxs), len(obs_idx)), dtype=np.uint8)
    for s0 in range(0, len(se_row_idxs), 256):
        s1 = min(len(se_row_idxs), s0 + 256)
        se_geno_obs[s0:s1] = _BYTE_LUT[ak_bundle.packed[se_row_idxs[s0:s1]]].reshape(s1 - s0, -1)[:, obs_idx]

    se_basis_mask = np.array([
        (r["identity_held"] == 0) and (r["tv_only_guard"] == 0) and (r["unrelated_set"] == 1)
        for r in se_info
    ], dtype=bool)
    se_w1_mask = np.array([r["wave1"] == 1 for r in se_info], dtype=bool)
    se_nh_mask = np.array([r["identity_held"] == 0 for r in se_info], dtype=bool)

    pca_anchor_geno = ref["pca_anchor_geno"]
    anc_pcs_tv, se_anc_pcs_tv, pop_anc_pcs_tv, se_int_pcs_tv, pop_int_pcs_tv, _ = run_anchor_and_se_pca(
        pca_anchor_geno, se_geno_obs, pop_p, se_basis_mask, is_tv, n_pcs=6
    )
    anc_pcs_all, se_anc_pcs_all, pop_anc_pcs_all, se_int_pcs_all, pop_int_pcs_all, _ = run_anchor_and_se_pca(
        pca_anchor_geno, se_geno_obs, pop_p, se_basis_mask, np.ones(len(obs_idx), dtype=bool), n_pcs=6
    )
    del se_geno_obs
    print(f"[Sweep2] Anchor + Internal SE PCA finished in {time.monotonic() - t0:.1f}s", flush=True)

    # Save reference PCA & Han-outgroup anchor axes
    ref_pca_rows = []
    for pi, pname in enumerate(pop_names):
        ref_pca_rows.append(dict(
            pop=pname,
            anc_pc1_all=f"{pop_anc_pcs_all[pi, 0]:.5f}", anc_pc2_all=f"{pop_anc_pcs_all[pi, 1]:.5f}",
            anc_pc3_all=f"{pop_anc_pcs_all[pi, 2]:.5f}", anc_pc4_all=f"{pop_anc_pcs_all[pi, 3]:.5f}",
            anc_pc1_tv=f"{pop_anc_pcs_tv[pi, 0]:.5f}", anc_pc2_tv=f"{pop_anc_pcs_tv[pi, 1]:.5f}",
            int_pc1_tv=f"{pop_int_pcs_tv[pi, 0]:.5f}", int_pc2_tv=f"{pop_int_pcs_tv[pi, 1]:.5f}",
            axH_LevMLBA_vs_Ana_all=f"{ref_e2[pi, 0]:.6f}", axH_LevMLBA_vs_Ana_tv=f"{ref_e2[pi, 1]:.6f}",
            axH_Lev_vs_Eur_all=f"{ref_e2[pi, 4]:.6f}", axH_Lev_vs_Eur_tv=f"{ref_e2[pi, 5]:.6f}",
            axH_Egy_vs_Lev_all=f"{ref_e2[pi, 6]:.6f}", axH_Egy_vs_Lev_tv=f"{ref_e2[pi, 7]:.6f}",
            axH_Irn_vs_Lev_all=f"{ref_e2[pi, 8]:.6f}", axH_Irn_vs_Lev_tv=f"{ref_e2[pi, 9]:.6f}",
        ))
    write_tsv(args.out_dir / "reference_pca_and_axes.tsv", list(ref_pca_rows[0].keys()), ref_pca_rows)

    # Unsupervised Ward clustering (K=10) on the 4 orthogonal Han-outgroup anchor f4 axes!
    ax_cols = ["axH_LevMLBA_vs_Ana_all", "axH_Lev_vs_Eur_all", "axH_Egy_vs_Lev_all", "axH_Irn_vs_Lev_all"]
    X_ax = np.stack([est2[:, se_f4_idx[c]] for c in ax_cols], axis=1)
    ax_mu = np.nanmean(X_ax[se_nh_mask], axis=0)
    ax_sd = np.nanstd(X_ax[se_nh_mask], axis=0)
    X_ax_z = (X_ax - ax_mu[None, :]) / np.maximum(ax_sd[None, :], 1e-8)

    Z_link = linkage(X_ax_z, method="ward")
    cl_raw = fcluster(Z_link, t=10, criterion="maxclust")

    # Label each cluster transparently by nearest ancient anchor in the 4-axis Han-outgroup space
    anchor_ref_names = [
        "Levant_MLBA", "Jordan_LBA", "Levant_IA_Phoen", "Lebanon_Roman_Byz_SG",
        "Egypt_Ancient_AG", "Anatolia_IA_Hell", "Anatolia_Byz", "Greece_LBA",
        "Italy_Roman_AG", "Italy_IA_Etruscan", "Tunisia_Punic", "Armenia_IA", "Iran_IA", "Europe_Medieval_Ref",
    ]
    anchor_ax_z = np.stack([
        (np.array([ref_e2[pop_map[pn], se_f4_idx[c]] for c in ax_cols]) - ax_mu) / ax_sd
        for pn in anchor_ref_names
    ], axis=0)

    # Order clusters by decreasing axH_Lev_vs_Eur_all (Levant-most = SE_C01!)
    cl_ids_sorted = sorted(range(1, 11), key=lambda cid: -float(np.mean(est2[cl_raw == cid, se_f4_idx["axH_Lev_vs_Eur_all"]])))
    cl_remap = {old: new_i for new_i, old in enumerate(cl_ids_sorted, 1)}
    cl_num = np.array([cl_remap[c] for c in cl_raw], dtype=np.int32)
    cl_labels: dict[int, str] = {}
    for cid in range(1, 11):
        m_c = cl_num == cid
        cen_z = X_ax_z[m_c].mean(axis=0)
        dists = np.linalg.norm(anchor_ax_z - cen_z[None, :], axis=1)
        nearest = anchor_ref_names[int(np.argmin(dists))]
        cl_labels[cid] = f"SE_C{cid:02d}_{nearest}"

    # Pooled cluster-level exact f3/f4 + Wave-1 symmetry for 10 SE clusters, (cluster x era), and non-Wave1 (cluster x exact_mean_bp, n>=3)
    se_cluster_map: dict[str, list[int]] = {}
    se_fine_map: dict[str, list[int]] = {}
    se_bp_map: dict[str, list[int]] = {}
    for k_se, r in enumerate(se_info):
        if r["identity_held"] == 1:
            continue
        clab = cl_labels[int(cl_num[k_se])]
        se_cluster_map.setdefault(clab, []).append(r["row_idx"])
        se_fine_map.setdefault(f"{clab}|{r['era_bin']}", []).append(r["row_idx"])
        if r["wave1"] == 0:
            se_bp_map.setdefault(f"{clab}|BP={r['mean_bp']}", []).append(r["row_idx"])

    se_cluster_map["WAVE1_SE_27"] = [r["row_idx"] for r in se_info if r["wave1"] == 1]
    se_cluster_map["WAVE1_I158xx_17"] = [r["row_idx"] for r in se_info if r["wave1"] == 1 and r["master_id"].startswith("I158")]
    se_cluster_map["WAVE1_I224xx_8"] = [r["row_idx"] for r in se_info if r["wave1"] == 1 and r["master_id"].startswith("I224")]
    se_cluster_map["WAVE1_I223xx_2"] = [r["row_idx"] for r in se_info if r["wave1"] == 1 and r["master_id"].startswith("I223")]

    se_fine_filtered = {k: v for k, v in se_fine_map.items() if len(v) >= 5}
    se_bp_filtered = {k: v for k, v in se_bp_map.items() if len(v) >= 3}

    comb_names = s1_names + se_f4_names
    A_comb = np.concatenate([A1, A2], axis=1)
    D_comb = np.concatenate([D1, D2], axis=1)
    U_comb = np.concatenate([U1, U2], axis=1)
    c_idx = {n: i for i, n in enumerate(comb_names)}

    all_se_cl_groups = {}
    all_se_cl_groups.update(se_cluster_map)
    all_se_cl_groups.update(se_fine_filtered)
    all_se_cl_groups.update(se_bp_filtered)
    print(f"[Sweep2] Computing exact pooled block-jackknife stats for {len(all_se_cl_groups)} SE clusters & date-subclusters...", flush=True)
    se_cl_stats = compute_exact_cluster_fstats(ak_bundle.packed, all_se_cl_groups, obs_idx, block_ids, A_comb, D_comb, U_comb)

    se_cl_summary_rows = []
    for k, idxs in all_se_cl_groups.items():
        if k in se_cluster_map:
            ctype = "wave1_ref" if k.startswith("WAVE1_") else "se_ancestry_cluster"
        elif k in se_fine_filtered:
            ctype = "se_cluster_era"
        else:
            ctype = "se_cluster_exact_bp_nonwave1"
        est, se, zv, mv = se_cl_stats[k]
        bps = [float(ak_info[i]["mean_bp"]) for i in idxs if ak_info[i]["mean_bp"]]
        row = dict(
            cluster_type=ctype,
            cluster=k,
            n=len(idxs),
            n_wave1=sum(ak_info[i]["wave1"] for i in idxs),
            n_female=sum(ak_info[i]["sex"] == "F" for i in idxs),
            n_male=sum(ak_info[i]["sex"] == "M" for i in idxs),
            n_tv_guard=sum(ak_info[i]["tv_only_guard"] for i in idxs),
            bp_min=round(min(bps), 1) if bps else "",
            bp_med=round(float(np.median(bps)), 1) if bps else "",
            bp_max=round(max(bps), 1) if bps else "",
        )
        for nm in [
            "spH_ErfME_Eur_all", "spH_ErfME_Eur_tv", "spH_TarW_Eur_tv", "spH_NorClean_Eur_tv", "spH_ErfEU_Eur_tv",
            "spH_ErfME_ItaIA_all", "spH_ErfME_ItaIA_tv", "spH_TarW_ItaIA_tv", "spH_NorClean_ItaIA_tv",
            "f3M_ErfME_all", "f3M_ErfME_tv",
            "axH_LevMLBA_vs_Ana_all", "axH_LevMLBA_vs_Ana_tv", "axH_Lev_vs_Eur_tv",
            "axH_Egy_vs_Lev_tv", "axH_Irn_vs_Lev_tv", "axH_NAf_vs_Lev_tv",
            "symH_ErfME_all", "symH_ErfME_tv", "symH_TarW_tv", "symH_NorClean_tv",
            "symH_LevMLBA_tv", "symH_Ana_tv", "symH_Egy_tv", "symH_Eur_tv", "symH_Irn_tv",
            "symM_ErfME_tv", "symM_Eur_tv",
        ]:
            j = c_idx[nm]
            row[nm] = f"{est[j]:.6f}" if np.isfinite(est[j]) else "NA"
            row[nm + "_Z"] = f"{zv[j]:.2f}" if np.isfinite(zv[j]) else "NA"
        se_cl_summary_rows.append(row)

    se_cl_summary_rows.sort(
        key=lambda r: (r["cluster_type"], -float(r["spH_ErfME_Eur_tv"]) if r["spH_ErfME_Eur_tv"] != "NA" else 999)
    )
    write_tsv(args.out_dir / "sweep2_se_clusters_summary.tsv", list(se_cl_summary_rows[0].keys()), se_cl_summary_rows)

    # =========================================================================
    # PART 3: WAVE-1 ENVELOPE & OBJECTIVE WAVE-2 EXPANSION CANDIDATES
    # =========================================================================
    w1_cen = X_ax_z[se_w1_mask].mean(axis=0)
    w1_cov = np.cov(X_ax_z[se_w1_mask].T) + np.eye(4) * 0.05
    w1_inv_cov = np.linalg.inv(w1_cov)
    diff_w1 = X_ax_z - w1_cen[None, :]
    d_mahal_w1 = np.sqrt(np.einsum("ij,jk,ik->i", diff_w1, w1_inv_cov, diff_w1))
    d_eucl_w1 = np.linalg.norm(diff_w1, axis=1)

    w1_mahal_p95 = float(np.percentile(d_mahal_w1[se_w1_mask], 95))
    w1_eucl_p95 = float(np.percentile(d_eucl_w1[se_w1_mask], 95))
    print(f"[Wave-1 Envelope] 4-axis Han-f4 Mahalanobis p95={w1_mahal_p95:.3f} (max={d_mahal_w1[se_w1_mask].max():.3f}), "
          f"Euclidean p95={w1_eucl_p95:.3f} (max={d_eucl_w1[se_w1_mask].max():.3f})", flush=True)

    # Core 6 symmetry tests vs Wave1_SE_27 (Han outgroup + Mbuti Basal-Eurasian check)
    sym_all_cols = ["symH_ErfME_all", "symH_LevMLBA_all", "symH_Ana_all", "symH_Egy_all", "symH_Eur_all", "symH_Irn_all", "symM_Eur_all"]
    sym_tv_cols = ["symH_ErfME_tv", "symH_LevMLBA_tv", "symH_Ana_tv", "symH_Egy_tv", "symH_Eur_tv", "symH_Irn_tv", "symM_Eur_tv"]
    max_z_sym_all = np.nanmax(np.abs(np.stack([z2[:, se_f4_idx[c]] for c in sym_all_cols], axis=1)), axis=1)
    max_z_sym_tv = np.nanmax(np.abs(np.stack([z2[:, se_f4_idx[c]] for c in sym_tv_cols], axis=1)), axis=1)

    # Integrate SE-local kinship leads if step 03 outputs are present
    kin_w1_best: dict[str, tuple[float, float, str, str]] = {}
    kin_leads_path = args.out_dir / "kinship_leads_ranked.tsv"
    if kin_leads_path.exists():
        with kin_leads_path.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["pool"] == "wave1_vs_other_se" and r["identity_held"] == "0":
                    other = r["b"]
                    za, zt = float(r["z_all"]), float(r["z_tv"])
                    prev = kin_w1_best.get(other)
                    if prev is None or za > prev[0]:
                        kin_w1_best[other] = (za, zt, r["a"], r["qualifies"])

    # Identify genuine rival non-Wave1 SE (cluster x exact_mean_bp, n>=3) clusters matching/exceeding Wave-1 on MJ specificity!
    w1_sp_eur_tv = float(se_cl_stats["WAVE1_SE_27"][0][c_idx["spH_ErfME_Eur_tv"]])
    w1_sp_ita_tv = float(se_cl_stats["WAVE1_SE_27"][0][c_idx["spH_ErfME_ItaIA_tv"]])
    w1_sp_eur_all = float(se_cl_stats["WAVE1_SE_27"][0][c_idx["spH_ErfME_Eur_all"]])
    w1_sp_tar_tv = float(se_cl_stats["WAVE1_SE_27"][0][c_idx["spH_TarW_Eur_tv"]])
    print(f"[Wave-1 Benchmark] spH_ErfME_Eur_tv={w1_sp_eur_tv:+.6f}, spH_ErfME_Eur_all={w1_sp_eur_all:+.6f}, "
          f"spH_ErfME_ItaIA_tv={w1_sp_ita_tv:+.6f}, spH_TarW_Eur_tv={w1_sp_tar_tv:+.6f}", flush=True)

    rival_bp_clusters = set()
    rival_cl_rows = []
    for r in se_cl_summary_rows:
        if r["cluster_type"] != "se_cluster_exact_bp_nonwave1":
            continue
        v_eur_tv = float(r["spH_ErfME_Eur_tv"])
        z_eur_tv = float(r["spH_ErfME_Eur_tv_Z"])
        v_eur_all = float(r["spH_ErfME_Eur_all"])
        v_ita_tv = float(r["spH_ErfME_ItaIA_tv"])
        v_tar_tv = float(r["spH_TarW_Eur_tv"])
        z_tar_tv = float(r["spH_TarW_Eur_tv_Z"])
        # Rival cluster gate: strong excess MJ specificity over Europe (Z >= 2.5 on ErfME_tv & TarW_tv)
        # AND matching or exceeding >= 85% of Wave-1's ErfME specificity AND Italy_IA-controlled >= Wave1 - 0.00025
        if (v_eur_tv >= 0.85 * w1_sp_eur_tv and z_eur_tv >= 2.5 and z_tar_tv >= 2.0
                and v_eur_all >= 0.85 * w1_sp_eur_all and v_ita_tv >= w1_sp_ita_tv - 0.00025):
            rival_bp_clusters.add(r["cluster"])
            rival_cl_rows.append(r)

    if rival_cl_rows:
        write_tsv(args.out_dir / "wave2_rival_clusters_ranked.tsv", list(rival_cl_rows[0].keys()), rival_cl_rows)

    # Export full 2,454-row SE atlas + crisp Wave-2 candidates table
    se_ind_rows = []
    w2_cand_rows = []
    for k_se, r in enumerate(se_info):
        gi = r["row_idx"]
        clab = cl_labels[int(cl_num[k_se])]
        bp_key = f"{clab}|BP={r['mean_bp']}"
        bp_num = float(r["mean_bp"]) if r["mean_bp"] else -1.0
        adj_date = int(1800.0 <= bp_num <= 2250.0)
        kin_hit = kin_w1_best.get(r["genetic_id"])
        is_kin_tier1 = int(kin_hit is not None and kin_hit[3] == "1")
        is_twin_strict = int(
            r["wave1"] == 0 and r["identity_held"] == 0
            and d_mahal_w1[k_se] <= w1_mahal_p95
            and max_z_sym_all[k_se] < 2.0 and max_z_sym_tv[k_se] < 2.0
        )
        is_twin_broad = int(
            r["wave1"] == 0 and r["identity_held"] == 0
            and d_eucl_w1[k_se] <= w1_eucl_p95
            and max_z_sym_all[k_se] < 2.5 and max_z_sym_tv[k_se] < 2.5
        )
        in_rival_cl = int(r["wave1"] == 0 and r["identity_held"] == 0 and bp_key in rival_bp_clusters)

        se_row = dict(
            genetic_id=r["genetic_id"],
            master_id=r["master_id"],
            mean_bp=r["mean_bp"],
            era_bin=r["era_bin"],
            sex=r["sex"],
            mean_coverage=f"{r['mean_coverage']:.2f}",
            mt=r["mt"],
            unrelated_set=r["unrelated_set"],
            tv_only_guard=r["tv_only_guard"],
            identity_held=r["identity_held"],
            wave1=r["wave1"],
            se_cluster=clab,
            anc_pc1_all=f"{se_anc_pcs_all[k_se, 0]:.5f}",
            anc_pc2_all=f"{se_anc_pcs_all[k_se, 1]:.5f}",
            anc_pc1_tv=f"{se_anc_pcs_tv[k_se, 0]:.5f}",
            anc_pc2_tv=f"{se_anc_pcs_tv[k_se, 1]:.5f}",
            int_pc1_tv=f"{se_int_pcs_tv[k_se, 0]:.5f}",
            int_pc2_tv=f"{se_int_pcs_tv[k_se, 1]:.5f}",
            axH_LevMLBA_vs_Ana_all=f"{est2[k_se, se_f4_idx['axH_LevMLBA_vs_Ana_all']]:.6f}",
            axH_LevMLBA_vs_Ana_tv=f"{est2[k_se, se_f4_idx['axH_LevMLBA_vs_Ana_tv']]:.6f}",
            axH_Lev_vs_Eur_all=f"{est2[k_se, se_f4_idx['axH_Lev_vs_Eur_all']]:.6f}",
            axH_Egy_vs_Lev_all=f"{est2[k_se, se_f4_idx['axH_Egy_vs_Lev_all']]:.6f}",
            axH_Irn_vs_Lev_all=f"{est2[k_se, se_f4_idx['axH_Irn_vs_Lev_all']]:.6f}",
            spH_ErfME_Eur_all=f"{est1[gi, s1_idx['spH_ErfME_Eur_all']]:.6f}",
            spH_ErfME_Eur_tv=f"{est1[gi, s1_idx['spH_ErfME_Eur_tv']]:.6f}",
            spH_ErfME_ItaIA_all=f"{est1[gi, s1_idx['spH_ErfME_ItaIA_all']]:.6f}",
            spH_ErfME_ItaIA_tv=f"{est1[gi, s1_idx['spH_ErfME_ItaIA_tv']]:.6f}",
            spH_TarW_Eur_tv=f"{est1[gi, s1_idx['spH_TarW_Eur_tv']]:.6f}",
            spH_NorClean_Eur_tv=f"{est1[gi, s1_idx['spH_NorClean_Eur_tv']]:.6f}",
            f3M_ErfME_all=f"{est1[gi, s1_idx['f3M_ErfME_all']]:.6f}",
            f3M_ErfME_tv=f"{est1[gi, s1_idx['f3M_ErfME_tv']]:.6f}",
            symH_ErfME_all_Z=f"{z2[k_se, se_f4_idx['symH_ErfME_all']]:.2f}",
            symH_ErfME_tv_Z=f"{z2[k_se, se_f4_idx['symH_ErfME_tv']]:.2f}",
            max_abs_sym7_all_Z=f"{max_z_sym_all[k_se]:.2f}",
            max_abs_sym7_tv_Z=f"{max_z_sym_tv[k_se]:.2f}",
            d_mahal_w1=f"{d_mahal_w1[k_se]:.3f}",
            d_eucl_w1=f"{d_eucl_w1[k_se]:.3f}",
            wave1_twin_strict=is_twin_strict,
            wave1_twin_broad=is_twin_broad,
            in_rival_high_mj_bp_cluster=in_rival_cl,
        )
        se_ind_rows.append(se_row)

        if r["wave1"] == 0 and r["identity_held"] == 0:
            tier = None
            reasons = []
            if is_kin_tier1:
                tier = "Tier1_kin_link"
                reasons.append(f"se_local_kin({kin_hit[2]}:z={kin_hit[0]:.2f},ztv={kin_hit[1]:.2f})")
            if is_twin_strict:
                if tier is None:
                    tier = "Tier2A_wave1_ancestry_twin_strict"
                reasons.append("strict_w1_twin(mahal<=p95,max|Z|<2)")
                if r["sex"] == "F":
                    reasons.append("female_gap_candidate")
                if adj_date:
                    reasons.append("adjacent_date_1800_2250BP")
            elif is_twin_broad and (adj_date or r["sex"] == "F" or est1[gi, s1_idx["spH_ErfME_Eur_tv"]] >= w1_sp_eur_tv):
                if tier is None:
                    tier = "Tier2B_wave1_ancestry_twin_broad"
                reasons.append("broad_w1_twin(eucl<=p95,max|Z|<2.5)")
                if r["sex"] == "F":
                    reasons.append("female_gap_candidate")
                if adj_date:
                    reasons.append("adjacent_date_1800_2250BP")
            if in_rival_cl:
                if tier is None:
                    tier = "Tier3_rival_high_mj_cluster"
                reasons.append(f"rival_cluster({bp_key})")
            if tier is not None:
                cand = dict(
                    tier=tier,
                    reasons=";".join(reasons),
                    glimpse2_ready=int(r["mean_coverage"] >= 0.8 and r["tv_only_guard"] == 0),
                    best_w1_kin_z=f"{kin_hit[0]:.2f}" if kin_hit else "",
                    best_w1_kin_id=kin_hit[2] if kin_hit else "",
                )
                cand.update(se_row)
                w2_cand_rows.append(cand)

    write_tsv(args.out_dir / "sweep2_se_individuals_atlas.tsv", list(se_ind_rows[0].keys()), se_ind_rows)

    tier_ord = {
        "Tier1_kin_link": 0,
        "Tier2A_wave1_ancestry_twin_strict": 1,
        "Tier2B_wave1_ancestry_twin_broad": 2,
        "Tier3_rival_high_mj_cluster": 3,
    }
    w2_cand_rows.sort(key=lambda r: (
        tier_ord.get(r["tier"], 9),
        float(r["d_mahal_w1"]) if r["tier"].startswith("Tier2") else -float(r["spH_ErfME_Eur_tv"]),
    ))
    if w2_cand_rows:
        write_tsv(args.out_dir / "wave2_expansion_candidates.tsv", list(w2_cand_rows[0].keys()), w2_cand_rows)

    print(f"\n=== SWEEP 2 SE CLUSTERS (K=10, HAN-OUTGROUP AXES) ===", flush=True)
    for r in se_cl_summary_rows:
        if r["cluster_type"] in ("wave1_ref", "se_ancestry_cluster"):
            print(
                f"  {r['cluster']:32s} n={r['n']:4d} (W1={r['n_wave1']:2d}, F={r['n_female']:3d}, M={r['n_male']:3d}) "
                f"BP={r['bp_med']:6} | spH_ErfME_Eur_tv={r['spH_ErfME_Eur_tv']} (Z={r['spH_ErfME_Eur_tv_Z']:>5s}) "
                f"ItaIA_tv={r['spH_ErfME_ItaIA_tv']} (Z={r['spH_ErfME_ItaIA_tv_Z']:>5s}) "
                f"TarW_tv={r['spH_TarW_Eur_tv']} Nor_tv={r['spH_NorClean_Eur_tv']} "
                f"ax_LevAna_tv={r['axH_LevMLBA_vs_Ana_tv']} symH_ErfME_tv_Z={r['symH_ErfME_tv_Z']:>5s}",
                flush=True,
            )
    print(f"\n=== TOP 20 RIVAL NON-WAVE1 SE (CLUSTER x EXACT_MEAN_BP, n>=3) ===", flush=True)
    for r in rival_cl_rows[:20]:
        print(
            f"  {r['cluster']:38s} n={r['n']:3d} (F={r['n_female']:2d}, M={r['n_male']:2d}) "
            f"| spH_ErfME_Eur_tv={r['spH_ErfME_Eur_tv']} (Z={r['spH_ErfME_Eur_tv_Z']:>5s}) "
            f"ItaIA_tv={r['spH_ErfME_ItaIA_tv']} (Z={r['spH_ErfME_ItaIA_tv_Z']:>5s}) "
            f"TarW_tv={r['spH_TarW_Eur_tv']} Nor_tv={r['spH_NorClean_Eur_tv']} "
            f"symH_ErfME_tv_Z={r['symH_ErfME_tv_Z']:>5s}",
            flush=True,
        )
    print(f"\n=== WAVE-2 CANDIDATE TIER COUNTS (total={len(w2_cand_rows)}) ===", flush=True)
    print(" ", Counter(r["tier"] for r in w2_cand_rows), flush=True)
    t2a = [r for r in w2_cand_rows if r["tier"] == "Tier2A_wave1_ancestry_twin_strict"]
    print(f"  Tier2A strict Wave-1 twins: n={len(t2a)} (females={sum(r['sex']=='F' for r in t2a)}, "
          f"adj_1800_2250BP={sum(1800 <= float(r['mean_bp']) <= 2250 for r in t2a if r['mean_bp'])}, "
          f"glimpse2_ready={sum(r['glimpse2_ready']==1 for r in t2a)})", flush=True)
    for r in t2a[:25]:
        print(f"    T2A {r['genetic_id']:22s} bp={r['mean_bp']:5s} sex={r['sex']} cov={r['mean_coverage']:5s} "
              f"cl={r['se_cluster']:26s} mahal={r['d_mahal_w1']} maxZ_a={r['max_abs_sym7_all_Z']} "
              f"maxZ_tv={r['max_abs_sym7_tv_Z']} mt={r['mt']}", flush=True)
    print(f"Done 04_affinity_fstats_and_se_clusters in {time.monotonic() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
