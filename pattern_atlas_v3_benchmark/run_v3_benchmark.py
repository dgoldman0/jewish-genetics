#!/usr/bin/env python3
"""
Pattern-first benchmark of atlas-catalog-v3 (rare_pair, local_combination,
and projections.zip) against matched single-SNP and additive-part baselines
and exact LOCO PC1..PC10 across Study 11 (44 East Eurasian Ashkenazi windows)
and Study 10 (20 Afro-Mediterranean pockets + unimputed medieval Jewish burials).

Strictly public datasets only; all input paths supplied via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import time
from typing import Any
from zipfile import ZipFile

import numpy as np
from scipy.optimize import minimize

import adaptive_kinship
import genetic_kinship
import genetic_network
import pattern_atlas
from pattern_atlas.adapters.discovery import load_packed_panel, unpack_dosage
from pattern_atlas.models.baselines import auc_score, fit_logistic_ridge
from pattern_atlas.models.short_ld import (
    MIN_OBS_WINDOW,
    project_templates,
    single_draws,
)
from pattern_atlas.projections import MISSING as PROJ_MISSING, SCALE as PROJ_SCALE
from pattern_atlas.store import AtlasStore

SEED = 20261228
ERROR_RATE = 0.005
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {frozenset(("A", "T")), frozenset(("C", "G"))}

POCKETS = [
    ("P01", 10, 30, 34), ("P02",  2, 160, 164), ("P03", 21, 16, 20), ("P04",  8, 32, 36),
    ("P05", 22, 42, 46), ("P06",  1, 170, 174), ("P07",  3, 28, 32), ("P08",  3, 96, 100),
    ("P09", 22, 32, 36), ("P10", 20, 44, 48),  ("P11",  1, 206, 210), ("P12",  8,  2,  6),
    ("P13", 14, 30, 34), ("P14",  8, 12, 16),  ("P15", 20, 22, 26), ("P16",  8, 24, 28),
    ("P17", 10, 22, 26), ("P18", 12, 56, 60),  ("P19", 20, 52, 56), ("P20", 10, 114, 118),
]

MED_FOUNDER_CARRIERS = {
    "P02": {"I14739", "I13864"},
    "P04": {"I13863", "SB676"},
    "P07": {"I14852", "I13870"},
    "P08": {"ROQ2", "ROQ7", "I14737"},
    "P14": {"SB605", "I13865"},
    "P18": {"I14903"},
}
MED_PRIMARY_ANCHORS = {
    "P02": "I14739",
    "P04": "I13863",
    "P07": "I14852",
    "P08": "ROQ2",
    "P14": "SB605",
    "P18": "I14903",
}


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or (list(rows[0].keys()) if rows else ["empty"])
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fmt(x: float | None, digits: int = 5) -> str:
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "nan"
    return f"{x:.{digits}f}"


def project_templates_diploid(
    geno: np.ndarray,
    p_bg: np.ndarray,
    templates: np.ndarray,
    prior: np.ndarray,
    min_obs: int = 2,
    e: float = ERROR_RATE,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact 1-copy diploid likelihood projection onto K templates + background."""
    s = 1.0 - 2.0 * e
    pb = np.clip(e + s * p_bg, 1e-6, 1.0 - 1e-6)
    hk = np.clip(e + s * templates, 1e-6, 1.0 - 1e-6)
    p0_0 = (1.0 - pb) ** 2
    p0_1 = 2.0 * pb * (1.0 - pb)
    p0_2 = pb ** 2
    pk_0 = (1.0 - hk) * (1.0 - pb)[None, :]
    pk_1 = hk * (1.0 - pb)[None, :] + (1.0 - hk) * pb[None, :]
    pk_2 = hk * pb[None, :]
    l0 = np.log(np.clip(pk_0 / p0_0[None, :], 1e-12, 1e12))
    l1 = np.log(np.clip(pk_1 / p0_1[None, :], 1e-12, 1e12))
    l2 = np.log(np.clip(pk_2 / p0_2[None, :], 1e-12, 1e12))
    m0 = (geno == 0).astype(np.float64)
    m1 = (geno == 1).astype(np.float64)
    m2 = (geno == 2).astype(np.float64)
    n_obs = (geno <= 2).sum(axis=1)
    valid = n_obs >= min_obs
    ll = m0 @ l0.T + m1 @ l1.T + m2 @ l2.T
    log_w = np.column_stack([np.zeros(len(geno), dtype=np.float64), ll]) + np.log(np.clip(prior, 1e-12, 1.0))[None, :]
    log_w -= log_w.max(axis=1, keepdims=True)
    w = np.exp(log_w)
    w /= w.sum(axis=1, keepdims=True)
    resp = w[:, 1:].T
    resp[:, ~valid] = np.nan
    ll_t = ll.T
    ll_t[:, ~valid] = np.nan
    return resp, ll_t, valid, n_obs


def shuffle_within_groups(arr: np.ndarray, groups: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Independently permute rows within each stratum per column."""
    out = arr.copy()
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        if len(idx) < 2:
            continue
        sub = out[idx]
        for j in range(sub.shape[1]):
            sub[:, j] = sub[rng.permutation(len(idx)), j]
        out[idx] = sub
    return out


def make_ancestry_strata(groups: np.ndarray, pc1: np.ndarray, n_bins: int = 3, fold_ids: np.ndarray | None = None) -> np.ndarray:
    strata = np.zeros(len(groups), dtype=np.int64)
    sid = 0
    f_arr = np.zeros(len(groups), dtype=np.int64) if fold_ids is None else fold_ids
    for f in np.unique(f_arr):
        for g in np.unique(groups):
            idx = np.flatnonzero((f_arr == f) & (groups == g))
            if len(idx) == 0:
                continue
            b = min(n_bins, max(1, len(idx) // 4))
            if b <= 1:
                strata[idx] = sid
                sid += 1
            else:
                order = np.argsort(pc1[idx])
                for ch in np.array_split(idx[order], b):
                    strata[ch] = sid
                    sid += 1
    return strata


def residualize_matrix(Y: np.ndarray, X: np.ndarray, lam: float = 1e-3) -> np.ndarray:
    """Linearly project out [1, X[:, :k_use]] per column, capping PCs dynamically for small n."""
    Xf = X.astype(np.float64)
    out = np.full_like(Y, np.nan, dtype=np.float64)
    fin = np.isfinite(Y)
    if Y.shape[1] > 1 and np.all(fin == fin[:, :1]):
        ok = fin[:, 0]
        n_ok = int(ok.sum())
        if n_ok < 6:
            return out
        k_use = min(Xf.shape[1], max(2, (n_ok - 4) // 2))
        Xm = np.column_stack([np.ones(n_ok, dtype=np.float64), Xf[ok, :k_use]])
        gram = Xm.T @ Xm
        gram[1:, 1:] += lam * np.eye(k_use)
        beta = np.linalg.solve(gram, Xm.T @ Y[ok])
        out[ok] = Y[ok] - Xm @ beta
        return out
    for j in range(Y.shape[1]):
        ok = fin[:, j]
        n_ok = int(ok.sum())
        if n_ok < 6:
            continue
        k_use = min(Xf.shape[1], max(2, (n_ok - 4) // 2))
        Xm = np.column_stack([np.ones(n_ok, dtype=np.float64), Xf[ok, :k_use]])
        ym = Y[ok, j]
        gram = Xm.T @ Xm
        gram[1:, 1:] += lam * np.eye(k_use)
        beta = np.linalg.solve(gram, Xm.T @ ym)
        out[ok, j] = ym - Xm @ beta
    return out


def site_stratified_folds(sites: list[str], y: np.ndarray, n_folds: int = 5) -> list[np.ndarray]:
    site_to_idx: dict[tuple[int, str], list[int]] = defaultdict(list)
    for i, (s, yi) in enumerate(zip(sites, y)):
        site_to_idx[(int(yi), str(s))].append(i)
    fold_ids = np.zeros(len(y), dtype=np.int64)
    for cls in (0, 1):
        cls_sites = [(len(v), k[1], v) for k, v in site_to_idx.items() if k[0] == cls]
        cls_sites.sort(key=lambda t: (-t[0], t[1]))
        counts = [0] * n_folds
        for n_s, _, idxs in cls_sites:
            f = int(np.argmin(counts))
            for i in idxs:
                fold_ids[i] = f
            counts[f] += n_s
    return [np.flatnonzero(fold_ids == f) for f in range(n_folds)]


def logloss(y: np.ndarray, prob: np.ndarray) -> float:
    p = np.clip(prob, 1e-7, 1.0 - 1e-7)
    return float(-np.mean(y * np.log(p) + (1.0 - y) * np.log(1.0 - p)))


def fit_l2_logistic_lbfgs(X: np.ndarray, y: np.ndarray, lam: float = 10.0) -> tuple[float, np.ndarray]:
    """Exact L2-regularized logistic regression via L-BFGS-B in O(N*P) per iteration."""
    n, p = X.shape
    y_f = y.astype(np.float64)
    p_bar = float(np.clip(y_f.mean(), 1e-4, 1.0 - 1e-4))
    w0 = np.zeros(p + 1, dtype=np.float64)
    w0[0] = math.log(p_bar / (1.0 - p_bar))

    def obj_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        b = theta[0]
        w = theta[1:]
        z = b + X @ w
        # Stable log(1 + exp(z)) - y*z
        loss = float(np.sum(np.logaddexp(0.0, z) - y_f * z) + 0.5 * lam * np.dot(w, w))
        prob = 1.0 / (1.0 + np.exp(-np.clip(z, -35.0, 35.0)))
        diff = prob - y_f
        grad = np.empty_like(theta)
        grad[0] = float(diff.sum())
        grad[1:] = X.T @ diff + lam * w
        return loss, grad

    res = minimize(obj_grad, w0, jac=True, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-10})
    return float(res.x[0]), res.x[1:]


def fit_predict_ridge_cv(X: np.ndarray, y: np.ndarray, folds: list[np.ndarray], lam: float = 10.0) -> np.ndarray:
    """Out-of-fold L2 logistic log-odds with train-only mean imputation & scaling (O(N*P))."""
    N = len(y)
    oof = np.full(N, np.nan, dtype=np.float64)
    if X.shape[1] == 0:
        return oof
    for test_idx in folds:
        if len(test_idx) == 0:
            continue
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[test_idx] = False
        tr_idx = np.flatnonzero(tr_mask)
        if len(np.unique(y[tr_idx])) < 2:
            continue
        Xtr = X[tr_idx].astype(np.float64).copy()
        Xte = X[test_idx].astype(np.float64).copy()
        with np.errstate(all="ignore"):
            col_mean = np.nanmean(Xtr, axis=0)
        col_mean = np.where(np.isfinite(col_mean), col_mean, 0.0)
        tr_nan = ~np.isfinite(Xtr)
        te_nan = ~np.isfinite(Xte)
        if tr_nan.any():
            Xtr[tr_nan] = np.take(col_mean, np.where(tr_nan)[1])
        if te_nan.any():
            Xte[te_nan] = np.take(col_mean, np.where(te_nan)[1])
        col_std = Xtr.std(axis=0)
        keep = col_std > 1e-8
        if not keep.any():
            oof[test_idx] = 0.0
            continue
        Xtr_s = (Xtr[:, keep] - col_mean[keep]) / col_std[keep]
        Xte_s = (Xte[:, keep] - col_mean[keep]) / col_std[keep]
        # Scale penalty modestly when P is very large to stay well-conditioned
        eff_lam = lam * max(1.0, Xtr_s.shape[1] / 250.0)
        b, w = fit_l2_logistic_lbfgs(Xtr_s, y[tr_idx], lam=eff_lam)
        oof[test_idx] = np.clip(b + Xte_s @ w, -20.0, 20.0)
    return oof


def fit_predict_nb_cv(bin_mat: np.ndarray, y: np.ndarray, folds: list[np.ndarray], alpha: float = 0.5) -> np.ndarray:
    """Out-of-fold Bernoulli Naive-Bayes LLR on binary features in {0, 1, -1=missing}."""
    N = len(y)
    oof = np.full(N, np.nan, dtype=np.float64)
    if bin_mat.shape[1] == 0:
        return oof
    for test_idx in folds:
        if len(test_idx) == 0:
            continue
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[test_idx] = False
        tr_idx = np.flatnonzero(tr_mask)
        if len(np.unique(y[tr_idx])) < 2:
            continue
        d_tr = bin_mat[tr_idx]
        y_tr = y[tr_idx]
        m1 = y_tr == 1
        m0 = y_tr == 0
        c1_1 = (d_tr[m1] == 1).sum(axis=0)
        c1_n = (d_tr[m1] >= 0).sum(axis=0)
        c0_1 = (d_tr[m0] == 1).sum(axis=0)
        c0_n = (d_tr[m0] >= 0).sum(axis=0)
        p1 = (c1_1 + alpha) / (c1_n + 2.0 * alpha)
        p0 = (c0_1 + alpha) / (c0_n + 2.0 * alpha)
        l1 = np.log(p1 / p0)
        l0 = np.log((1.0 - p1) / (1.0 - p0))
        d_te = bin_mat[test_idx]
        scores = (d_te == 1).astype(np.float64) @ l1 + (d_te == 0).astype(np.float64) @ l0
        n_obs = (d_te >= 0).sum(axis=1)
        oof[test_idx] = np.where(n_obs > 0, scores / np.sqrt(np.maximum(n_obs, 1)), 0.0)
    return oof


def stacked_delta_ll(
    base_oof: np.ndarray,
    add_oof: np.ndarray,
    y: np.ndarray,
    folds: list[np.ndarray],
) -> float:
    """Incremental out-of-fold log-likelihood of [base_oof, add_oof] over [base_oof]."""
    ok = np.isfinite(base_oof) & np.isfinite(add_oof)
    if ok.sum() < 10 or len(np.unique(y[ok])) < 2:
        return math.nan
    N = len(y)
    p0 = np.full(N, np.nan)
    p1 = np.full(N, np.nan)
    for test_idx in folds:
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[test_idx] = False
        tr_idx = np.flatnonzero(tr_mask & ok)
        te_idx = np.array([i for i in test_idx if ok[i]], dtype=np.int64)
        if len(te_idx) == 0 or len(np.unique(y[tr_idx])) < 2:
            continue
        sb = max(float(np.std(base_oof[tr_idx])), 1e-8)
        mb = float(np.mean(base_oof[tr_idx]))
        sa = max(float(np.std(add_oof[tr_idx])), 1e-8)
        ma = float(np.mean(add_oof[tr_idx]))
        xb_tr = ((base_oof[tr_idx] - mb) / sb)[:, None]
        xb_te = ((base_oof[te_idx] - mb) / sb)[:, None]
        mod0 = fit_logistic_ridge(xb_tr, y[tr_idx].astype(np.float64), lam=0.5)
        p0[te_idx] = mod0.predict(xb_te)
        xa_tr = np.column_stack([xb_tr[:, 0], (add_oof[tr_idx] - ma) / sa])
        xa_te = np.column_stack([xb_te[:, 0], (add_oof[te_idx] - ma) / sa])
        mod1 = fit_logistic_ridge(xa_tr, y[tr_idx].astype(np.float64), lam=1.0)
        p1[te_idx] = mod1.predict(xa_te)
    ok2 = np.isfinite(p0) & np.isfinite(p1)
    return logloss(y[ok2], p0[ok2]) - logloss(y[ok2], p1[ok2]) if ok2.sum() >= 10 else math.nan


def eval_local_over_pca(
    local_oof: np.ndarray,
    pca_oof: np.ndarray,
    pcs: np.ndarray,
    y: np.ndarray,
    folds: list[np.ndarray],
) -> tuple[float, float, float]:
    ok = np.isfinite(local_oof) & np.isfinite(pca_oof)
    if ok.sum() < 10 or len(np.unique(y[ok])) < 2:
        return math.nan, math.nan, math.nan
    loc_auc = float(auc_score(y[ok].astype(np.float64), local_oof[ok]))
    dll = stacked_delta_ll(pca_oof, local_oof, y, folds)
    resid = residualize_matrix(local_oof[ok][:, None], pcs[ok])[:, 0]
    ok_r = np.isfinite(resid)
    res_auc = float(auc_score(y[ok][ok_r].astype(np.float64), resid[ok_r])) if ok_r.sum() >= 10 else math.nan
    return loc_auc, dll, res_auc


def exact_signflip_p(vals: np.ndarray) -> float:
    v = vals[np.isfinite(vals)]
    c = len(v)
    if c == 0:
        return 1.0
    obs = abs(float(v.mean()))
    if c <= 20:
        n_tot = 1 << c
        signs = (((np.arange(n_tot, dtype=np.uint32)[:, None] >> np.arange(c, dtype=np.uint32)[None, :]) & 1) * 2.0 - 1.0)
        means = np.abs((signs @ v) / c)
        return float((means >= obs - 1e-15).sum() / n_tot)
    rng = np.random.default_rng(SEED)
    signs = rng.choice([-1.0, 1.0], size=(50000, c))
    means = np.abs((signs @ v) / c)
    return float(((means >= obs - 1e-15).sum() + 1) / 50001)


def jackknife_summary(chr_vals: dict[int, float]) -> tuple[float, float, float, float, int]:
    arr = np.array([v for v in chr_vals.values() if np.isfinite(v)], dtype=np.float64)
    c = len(arr)
    if c < 2:
        m = float(arr[0]) if c == 1 else math.nan
        return m, math.nan, math.nan, 1.0, c
    m = float(arr.mean())
    loo = (arr.sum() - arr) / (c - 1)
    se = float(math.sqrt(((c - 1) / c) * np.sum((loo - loo.mean()) ** 2)))
    z = m / se if se > 1e-15 else math.nan
    p = exact_signflip_p(arr)
    return m, se, z, p, c


def read_khazar3_subset(
    prefix: Path,
    samples_tsv: Path,
    target_pos_to_a1a2: dict[tuple[int, int], tuple[int, str, str]],
) -> tuple[np.ndarray, list[str], list[str], np.ndarray]:
    fam_ids = [line.split()[1] for line in Path(str(prefix) + ".fam").open() if line.strip()]
    n_ind = len(fam_ids)
    id_to_pop = {}
    with samples_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            id_to_pop[r["orig_id"]] = r["fine_pop"]

    def _dgroup(fp: str) -> str:
        if fp == "Ashkenazy_Jews": return "Jew_Ashkenazi"
        if fp == "ItalyJew": return "Jew_Italian"
        if fp in ("Sephardic_Jews", "FranceJewF"): return "Jew_Sephardi_West"
        if fp in ("Morocco_Jews", "TunisiaJew", "LibyaJew", "AlgeriaJew"): return "Jew_NorthAfrican"
        if fp in ("Iraq_Jews", "IranJew", "Iranian_Jews", "KurdJew", "SyriaJewSY", "SyriaJewK", "Georgia_Jews", "Azerbaijan_Jews", "Uzbekistan_Jews"):
            return "Jew_Mizrahi"
        if fp == "Yemen_Jews": return "Jew_Yemenite"
        if fp == "Ethiopian_Jews": return "Jew_Ethiopian"
        if fp in ("Spain", "French", "Basque", "Hungarians", "Romanians", "Sweden", "Russians", "Orcadian", "Lithuanians", "Belorussian"):
            return "NonJew_Europe"
        return "Other"

    groups = [_dgroup(id_to_pop.get(sid, "")) for sid in fam_ids]
    hits = []
    with Path(str(prefix) + ".bim").open() as f:
        for bi, line in enumerate(f):
            p = line.split()
            c, bp, pa1, pa2 = int(p[0]), int(p[3]), p[4].upper(), p[5].upper()
            info = target_pos_to_a1a2.get((c, bp))
            if info is None:
                continue
            bcol, ba1, ba2 = info
            if frozenset((pa1, pa2)) in AMBIG or frozenset((ba1, ba2)) in AMBIG:
                continue
            if (pa1, pa2) == (ba1, ba2) or (COMP.get(pa1), COMP.get(pa2)) == (ba1, ba2):
                hits.append((bi, bcol, False))
            elif (pa2, pa1) == (ba1, ba2) or (COMP.get(pa2), COMP.get(pa1)) == (ba1, ba2):
                hits.append((bi, bcol, True))

    lut_same = np.array([2, 3, 1, 0], dtype=np.uint8)
    lut_flip = np.array([0, 3, 1, 2], dtype=np.uint8)
    bytes_per_snp = (n_ind + 3) // 4
    geno = np.full((n_ind, len(hits)), 3, dtype=np.uint8)
    with Path(str(prefix) + ".bed").open("rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01"
        for out_j, (bi, bcol, flip) in enumerate(hits):
            f.seek(3 + bi * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            codes = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            codes[0::4] = raw & 3
            codes[1::4] = (raw >> 2) & 3
            codes[2::4] = (raw >> 4) & 3
            codes[3::4] = (raw >> 6) & 3
            geno[:, out_j] = (lut_flip if flip else lut_same)[codes[:n_ind]]
    return geno, groups, fam_ids, np.array([h[1] for h in hits], dtype=np.int64)


def site_weighted_mean(mat: np.ndarray, sites: list[str], min_sites: int = 1) -> np.ndarray:
    """Compute equal-weight-per-site column means, ignoring NaNs."""
    site_map: dict[str, list[int]] = defaultdict(list)
    for i, s in enumerate(sites):
        site_map[s].append(i)
    s_means = []
    for idxs in site_map.values():
        sub = mat[idxs]
        with np.errstate(all="ignore"):
            sm = np.nanmean(sub, axis=0)
        s_means.append(sm)
    if len(s_means) < min_sites:
        return np.full(mat.shape[1], np.nan, dtype=np.float64)
    arr = np.stack(s_means, axis=0)
    with np.errstate(all="ignore"):
        out = np.nanmean(arr, axis=0)
    n_fin = np.isfinite(arr).sum(axis=0)
    out[n_fin < min_sites] = np.nan
    return out


def compute_rare_pair_matrix_pseudo(
    draws_unique: np.ndarray,
    col_to_u: dict[int, int],
    rp_list: list[dict[str, Any]],
) -> np.ndarray:
    """Return int8 (N, n_rp) in {-1=missing, 0=callable non-match, 1=joint match}."""
    N = draws_unique.shape[0]
    M = len(rp_list)
    if M == 0:
        return np.empty((N, 0), dtype=np.int8)
    ia = np.array([col_to_u[r["c0"]] for r in rp_list], dtype=np.int64)
    ib = np.array([col_to_u[r["c1"]] for r in rp_list], dtype=np.int64)
    da = np.array([r["d0"] for r in rp_list], dtype=np.int8)[None, :]
    db = np.array([r["d1"] for r in rp_list], dtype=np.int8)[None, :]
    ga = draws_unique[:, ia]
    gb = draws_unique[:, ib]
    obs = (ga >= 0) & (gb >= 0)
    hit = obs & (ga == da) & (gb == db)
    out = np.full((N, M), -1, dtype=np.int8)
    out[obs] = 0
    out[hit] = 1
    return out


def compute_rare_pair_matrix_diploid(
    geno_unique: np.ndarray,
    col_to_u: dict[int, int],
    rp_list: list[dict[str, Any]],
) -> np.ndarray:
    """Diploid minor co-carriage: int8 (N, n_rp) in {-1=missing, 0=non-match, 1=carries >=1 copy of both}."""
    N = geno_unique.shape[0]
    M = len(rp_list)
    if M == 0:
        return np.empty((N, 0), dtype=np.int8)
    ia = np.array([col_to_u[r["c0"]] for r in rp_list], dtype=np.int64)
    ib = np.array([col_to_u[r["c1"]] for r in rp_list], dtype=np.int64)
    da = np.array([r["d0"] for r in rp_list], dtype=np.int8)[None, :]
    db = np.array([r["d1"] for r in rp_list], dtype=np.int8)[None, :]
    ga = geno_unique[:, ia]
    gb = geno_unique[:, ib]
    obs = (ga <= 2) & (gb <= 2)
    ca = np.where(da == 1, ga >= 1, ga <= 1)
    cb = np.where(db == 1, gb >= 1, gb <= 1)
    hit = obs & ca & cb
    out = np.full((N, M), -1, dtype=np.int8)
    out[obs] = 0
    out[hit] = 1
    return out


def compute_rare_single_matrix_pseudo(
    draws_unique: np.ndarray,
    u_req_draw: np.ndarray,
) -> np.ndarray:
    """Return int8 (N, n_u) in {-1=missing, 0=non-minor, 1=minor} matching req_draw polarity."""
    obs = draws_unique >= 0
    hit = obs & (draws_unique == u_req_draw[None, :])
    out = np.full(draws_unique.shape, -1, dtype=np.int8)
    out[obs] = 0
    out[hit] = 1
    return out


def compute_rare_single_matrix_diploid(
    geno_unique: np.ndarray,
    u_req_draw: np.ndarray,
) -> np.ndarray:
    obs = geno_unique <= 2
    hit = obs & np.where(u_req_draw[None, :] == 1, geno_unique >= 1, geno_unique <= 1)
    out = np.full(geno_unique.shape, -1, dtype=np.int8)
    out[obs] = 0
    out[hit] = 1
    return out


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True, help="atlas-catalog-v3 store directory")
    ap.add_argument("--bundle", type=Path, required=True, help="14,478-row verified genotype bundle directory")
    ap.add_argument("--shared-public", type=Path, required=True, help="jewish-genetics/shared_public directory")
    ap.add_argument("--study11-dir", type=Path, required=True, help="Study 11 outputs/tables directory")
    ap.add_argument("--study11-selection", type=Path, required=True, help="Study 11 selection.npz path")
    ap.add_argument("--study10-outputs", type=Path, required=True, help="Study 10 outputs directory")
    ap.add_argument("--work-dir", type=Path, required=True, help="Cache dir holding loco_pcs_22chr.npz & aadr_ref_freqs.npz")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output TSV directory")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    versions = {
        "adaptive_kinship": getattr(adaptive_kinship, "__version__", "unknown"),
        "genetic_kinship": getattr(genetic_kinship, "__version__", "unknown"),
        "genetic_network": getattr(genetic_network, "__version__", "unknown"),
        "pattern_atlas": getattr(pattern_atlas, "__version__", "unknown"),
    }
    print("=== TOOLKIT VERSIONS ===", versions, flush=True)

    # ------------------------------------------------------------------
    # MODULE 0: LOAD ATLAS-CATALOG-V3, VERIFY PROJECTIONS PARITY & GATES
    # ------------------------------------------------------------------
    print(f"[{time.time()-t0:.1f}s] Loading and verifying AtlasStore ({args.store})...", flush=True)
    store = AtlasStore.load(args.store, verify_digests=True, load_profiles=True, load_incidences=False)
    assert store.projections is not None, "Expected projections.zip in atlas-catalog-v3"
    print(f"[{time.time()-t0:.1f}s] Verified {store.name}: {len(store.vertices)} vertices, {store.projections.rows} projection cells", flush=True)

    packed, _, _ = load_packed_panel(args.bundle)
    b_chrom, b_bp, b_cm, b_a1, b_a2 = [], [], [], [], []
    b_pos_to_col: dict[tuple[int, int], int] = {}
    with (args.bundle / "markers.snp").open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            c, cm, bp, a1, a2 = int(p[1]), float(p[2]) * 100.0, int(p[3]), p[4].upper(), p[5].upper()
            b_chrom.append(c); b_cm.append(cm); b_bp.append(bp); b_a1.append(a1); b_a2.append(a2)
            b_pos_to_col[(c, bp)] = idx
    b_chrom = np.array(b_chrom, dtype=np.int32)
    b_bp = np.array(b_bp, dtype=np.int64)
    b_cm = np.array(b_cm, dtype=np.float64)

    bundle_rows: list[dict[str, str]] = []
    gid_to_row: dict[str, int] = {}
    with (args.bundle / "panel.tsv").open() as f:
        for idx, r in enumerate(csv.DictReader(f, delimiter="\t")):
            bundle_rows.append(r)
            gid_to_row[r["genetic_id"]] = idx
    n_anc_bundle = len(bundle_rows)

    person_role = dict(store._person_role)
    row_role = [person_role.get(r["master_id"], "NOT_IN_ATLAS") for r in bundle_rows]

    # Map projections.zip people (13,152) -> bundle rows via genetic_id
    proj_people = store.projections.people
    n_proj = len(proj_people)
    proj_bundle_rows = np.array([gid_to_row[gid] for _, gid in proj_people], dtype=np.int64)
    proj_roles = np.array([store._person_role[pid] for pid, _ in proj_people])
    b_row_to_proj = {int(br): i for i, br in enumerate(proj_bundle_rows.tolist())}

    # Index all short_ld windows, rare_pair vertices, and local_combination vertices
    sld_win_map: dict[tuple[int, float, float], dict[str, Any]] = {}
    vid_to_sld_wk: dict[str, tuple[int, float, float]] = {}
    rp_all: list[dict[str, Any]] = []
    rp_by_vid: dict[str, dict[str, Any]] = {}
    lc_all: list[dict[str, Any]] = []

    for vid, v in store.vertices.items():
        if v.builder == "short_ld":
            wk = (int(v.chrom), float(v.start_cm), float(v.end_cm))
            vid_to_sld_wk[vid] = wk
            prof = store.profiles[v.profile_digest]
            if wk not in sld_win_map:
                cols = prof["cols"].astype(np.int64)
                sld_win_map[wk] = {
                    "chrom": int(v.chrom), "start_cm": float(v.start_cm), "end_cm": float(v.end_cm),
                    "bp_min": int(b_bp[cols].min()), "bp_max": int(b_bp[cols].max()),
                    "cols": cols, "p_ref": prof["p_ref"].astype(np.float64), "templates": [],
                }
            sld_win_map[wk]["templates"].append((
                int(v.metadata.get("template_rank", 0)), vid, float(v.eff_mass_fit), prof["seq"].astype(np.float64),
            ))
        elif v.builder == "rare_pair":
            m0, m1 = v.metadata["markers"]
            rec = {
                "vid": vid, "chrom": int(v.chrom), "start_cm": float(v.start_cm), "end_cm": float(v.end_cm),
                "c0": int(m0["col"]), "d0": int(m0["draw"]), "bp0": int(m0["bp"]), "p0": float(m0["p_ref"]),
                "c1": int(m1["col"]), "d1": int(m1["draw"]), "bp1": int(m1["bp"]), "p1": float(m1["p_ref"]),
                "bp_min": min(int(m0["bp"]), int(m1["bp"])), "bp_max": max(int(m0["bp"]), int(m1["bp"])),
                "n_fit": int(v.n_fit_carriers),
            }
            rp_all.append(rec)
            rp_by_vid[vid] = rec
    rp_all.sort(key=lambda r: (r["chrom"], r["bp_min"], r["vid"]))

    # Finalize short_ld windows + exact catalog prior
    cat_proj_rows = proj_bundle_rows[proj_roles == "catalog"]
    sld_windows: list[dict[str, Any]] = []
    wk_to_wi: dict[tuple[int, float, float], int] = {}
    vid_to_sld_pos: dict[str, tuple[int, int]] = {}  # vid -> (wi, rank_idx)
    for wi, wk in enumerate(sorted(sld_win_map.keys())):
        w = sld_win_map[wk]
        w["templates"].sort(key=lambda t: t[0])
        w["vids"] = [t[1] for t in w["templates"]]
        w["mass"] = np.array([t[2] for t in w["templates"]], dtype=np.float64)
        w["seq"] = np.stack([t[3] for t in w["templates"]], axis=0)
        w["k"] = len(w["vids"])
        cat_draws = single_draws(unpack_dosage(packed, cat_proj_rows, w["cols"]))
        n_valid_cat = int(((cat_draws >= 0).sum(axis=1) >= MIN_OBS_WINDOW).sum())
        bg_mass = max(0.0, float(n_valid_cat) - float(w["mass"].sum()))
        pi = np.r_[bg_mass, w["mass"]] + 1.0
        pi /= pi.sum()
        w["prior"] = pi
        del w["templates"]
        sld_windows.append(w)
        wk_to_wi[wk] = wi
        for rnk, vid in enumerate(w["vids"]):
            vid_to_sld_pos[vid] = (wi, rnk)

    for vid, v in store.vertices.items():
        if v.builder != "local_combination":
            continue
        parts = list(v.metadata["parts"])
        p_types = [store.vertices[p].builder for p in parts]
        bp_lo, bp_hi = 10**12, -1
        for p in parts:
            if p in vid_to_sld_pos:
                w = sld_windows[vid_to_sld_pos[p][0]]
                bp_lo, bp_hi = min(bp_lo, w["bp_min"]), max(bp_hi, w["bp_max"])
            else:
                rr = rp_by_vid[p]
                bp_lo, bp_hi = min(bp_lo, rr["bp_min"]), max(bp_hi, rr["bp_max"])
        lc_all.append({
            "vid": vid, "chrom": int(v.chrom), "start_cm": float(v.start_cm), "end_cm": float(v.end_cm),
            "bp_min": bp_lo, "bp_max": bp_hi, "parts": parts, "part_types": tuple(p_types),
            "n_parts": len(parts), "n_fit": int(v.n_fit_carriers),
        })
    lc_all.sort(key=lambda r: (r["chrom"], r["bp_min"], r["vid"]))
    print(f"[{time.time()-t0:.1f}s] Indexed {len(sld_windows)} short_ld, {len(rp_all)} rare_pair, {len(lc_all)} local_combination", flush=True)

    # Load Study 11 windows, selection.npz, and target-interval subsets
    with (args.study11_dir / "windows.tsv").open() as f:
        s11_wins = [r for r in csv.DictReader(f, delimiter="\t") if int(r["gh_n_ge10"]) >= 2]
    assert len(s11_wins) == 44
    sel_npz = np.load(args.study11_selection, allow_pickle=False)
    s11_carriers_all = sel_npz["carriers"].astype(bool)

    ee_ivs = [(int(r["rank"]), int(r["chrom"]), int(r["bp_start"]), int(r["bp_end"])) for r in s11_wins]
    am_ivs = [(pock, ch, mb0 * 1_000_000, mb1 * 1_000_000) for (pock, ch, mb0, mb1) in POCKETS]

    s11_rp_by_win: dict[int, list[int]] = defaultdict(list)
    s11_rp_set: set[int] = set()
    for ri, rp in enumerate(rp_all):
        for rank, ch, lo, hi in ee_ivs:
            if rp["chrom"] == ch and rp["bp_max"] >= lo and rp["bp_min"] <= hi:
                s11_rp_by_win[rank].append(ri)
                s11_rp_set.add(ri)
    s11_rp_idxs = sorted(s11_rp_set)

    s10_rp_by_pock: dict[str, list[int]] = defaultdict(list)
    s10_rp_set: set[int] = set()
    for ri, rp in enumerate(rp_all):
        for pock, ch, lo, hi in am_ivs:
            if rp["chrom"] == ch and rp["bp_max"] >= lo and rp["bp_min"] <= hi:
                s10_rp_by_pock[pock].append(ri)
                s10_rp_set.add(ri)
    s10_rp_idxs = sorted(s10_rp_set)

    s11_lc_by_win: dict[int, list[int]] = defaultdict(list)
    s11_lc_set: set[int] = set()
    for li, lc in enumerate(lc_all):
        for rank, ch, lo, hi in ee_ivs:
            if lc["chrom"] == ch and lc["bp_max"] >= lo and lc["bp_min"] <= hi:
                s11_lc_by_win[rank].append(li)
                s11_lc_set.add(li)
    s11_lc_idxs = sorted(s11_lc_set)

    s10_lc_by_pock: dict[str, list[int]] = defaultdict(list)
    s10_lc_set: set[int] = set()
    for li, lc in enumerate(lc_all):
        for pock, ch, lo, hi in am_ivs:
            if lc["chrom"] == ch and lc["bp_max"] >= lo and lc["bp_min"] <= hi:
                s10_lc_by_pock[pock].append(li)
                s10_lc_set.add(li)
    s10_lc_idxs = sorted(s10_lc_set)

    s11_sld_idxs = sorted({wi for wi, w in enumerate(sld_windows) for _, ch, lo, hi in ee_ivs if w["chrom"] == ch and w["bp_max"] >= lo and w["bp_min"] <= hi})
    s10_sld_by_pock = {pock: [wi for wi, w in enumerate(sld_windows) if w["chrom"] == ch and w["bp_max"] >= lo and w["bp_min"] <= hi] for pock, ch, lo, hi in am_ivs}
    s10_sld_idxs = sorted({wi for idxs in s10_sld_by_pock.values() for wi in idxs})

    print(f"  Target overlaps: EE(rp={len(s11_rp_idxs)}, lc={len(s11_lc_idxs)}, sld={len(s11_sld_idxs)}) | AM(rp={len(s10_rp_idxs)}, lc={len(s10_lc_idxs)}, sld={len(s10_sld_idxs)})", flush=True)

    # ------------------------------------------------------------------
    # GATE V3-0b: 100% BIT-EXACT PARITY WITH NATIVE projections.zip
    # ------------------------------------------------------------------
    gates: list[dict[str, Any]] = []
    gates.append(dict(
        gate="GateV3_0a_AtlasStore_v3_verify", status="PASS",
        observed=f"store={store.name},vertices={len(store.vertices)},proj_cells={store.projections.rows}",
        threshold="verify_digests=True,profile_cols_verified",
    ))

    # Build global unique rare_pair marker columns (8,425) and verify polarity consistency
    rp_col_req: dict[int, int] = {}
    rp_col_conflict = 0
    for rp in rp_all:
        for c, d in ((rp["c0"], rp["d0"]), (rp["c1"], rp["d1"])):
            if c in rp_col_req and rp_col_req[c] != d:
                rp_col_conflict += 1
            rp_col_req[c] = d
    all_rp_cols = np.array(sorted(rp_col_req.keys()), dtype=np.int64)
    rp_col_to_u = {int(c): i for i, c in enumerate(all_rp_cols.tolist())}
    all_rp_req_draw = np.array([rp_col_req[int(c)] for c in all_rp_cols.tolist()], dtype=np.int8)
    print(f"  Unique rare_pair marker cols: {len(all_rp_cols)} (polarity conflicts={rp_col_conflict})", flush=True)

    # Check exact projections.zip parity on all target rare_pairs + 100 global rare_pairs + 100 short_ld templates
    rng_gate = np.random.default_rng(SEED)
    test_rp_idxs = sorted(set(s11_rp_idxs) | set(s10_rp_idxs) | set(rng_gate.choice(len(rp_all), size=100, replace=False).tolist()))
    test_rp_list = [rp_all[i] for i in test_rp_idxs]
    test_cols = sorted({c for r in test_rp_list for c in (r["c0"], r["c1"])})
    tcol_to_i = {c: i for i, c in enumerate(test_cols)}
    draws_test = single_draws(unpack_dosage(packed, proj_bundle_rows, np.array(test_cols, dtype=np.int64)))
    calc_rp = compute_rare_pair_matrix_pseudo(draws_test, tcol_to_i, test_rp_list)

    rp_cells_checked = 0
    rp_mismatches = 0
    sld_cells_checked = 0
    sld_max_abs_err = 0.0
    with ZipFile(args.store / "projections.zip") as zf:
        loc = store.projections.location
        for j, r in enumerate(test_rp_list):
            gi, col_j = loc[r["vid"]]
            raw = np.frombuffer(zf.read(str(gi)), dtype="<u2")
            scores = raw[col_j * n_proj:(col_j + 1) * n_proj]
            expected = np.full(n_proj, -1, dtype=np.int8)
            expected[scores == 0] = 0
            expected[scores == PROJ_SCALE] = 1
            mm = int((calc_rp[:, j] != expected).sum())
            rp_mismatches += mm
            rp_cells_checked += n_proj

        # Check 100 random short_ld windows
        sample_wis = sorted(rng_gate.choice(len(sld_windows), size=100, replace=False).tolist())
        for wi in sample_wis:
            w = sld_windows[wi]
            dr = single_draws(unpack_dosage(packed, proj_bundle_rows, w["cols"]))
            resp, valid, _ = project_templates(dr, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
            for k_i, vid in enumerate(w["vids"]):
                gi, col_j = loc[vid]
                raw = np.frombuffer(zf.read(str(gi)), dtype="<u2")
                scores = raw[col_j * n_proj:(col_j + 1) * n_proj]
                proj_valid = scores != PROJ_MISSING
                if not np.array_equal(valid, proj_valid):
                    sld_max_abs_err = 1.0
                else:
                    calc_q = np.rint(PROJ_SCALE * resp[k_i, valid]).astype(np.int32)
                    diff = np.abs(calc_q - scores[valid].astype(np.int32))
                    if len(diff):
                        sld_max_abs_err = max(sld_max_abs_err, float(diff.max()) / PROJ_SCALE)
                sld_cells_checked += n_proj

    gates.append(dict(
        gate="GateV3_0b_ProjectionsZip_Parity",
        status="PASS" if (rp_mismatches == 0 and sld_max_abs_err <= 2.0 / PROJ_SCALE and rp_col_conflict == 0) else "FAIL",
        observed=f"rp_mm={rp_mismatches}/{rp_cells_checked},sld_max_err={sld_max_abs_err:.6f}({sld_cells_checked}),col_conflicts={rp_col_conflict}",
        threshold="rp_mm=0,sld_max_err<=0.000031,col_conflicts=0",
    ))

    # Load modern public arrays + AADR ref freqs + cached LOCO PCs
    t1_path = args.shared_public / "aadr_cache/tier1_full.npz"
    t2_path = args.shared_public / "aadr_cache/tier2_matched.npz"
    s1_path = args.shared_public / "aadr_cache/sim_donors_1kg.npz"
    bray_path = args.shared_public / "derived_calls/modern_arrays/BB_bray467_96k.npz"
    khaz_prefix = args.shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005"
    khaz_samples = args.shared_public / "khazar3_public_samples.tsv"

    with np.load(t1_path, allow_pickle=False) as z1:
        t1_chrom = z1["chrom"].astype(np.int32)
        t1_bp = z1["bp37"].astype(np.int64)
        t1_tv = z1["is_tv"].astype(bool)
        t1_anc_ids = [str(x) for x in z1["anc_ids"]]
        t1_i13864 = z1["anc_geno"][t1_anc_ids.index("I13864.AG")].astype(np.uint8)
    with np.load(t2_path, allow_pickle=False) as z2:
        t2_idx = z2["t1_idx"].astype(np.int64)
        t2_ld = z2["ld_mask"].astype(bool)
        gh_geno = z2["gh_geno"].astype(np.uint8)
    with np.load(s1_path, allow_pickle=False) as zs:
        eur1kg_geno_t1 = zs["geno"].astype(np.uint8)
    with np.load(bray_path, allow_pickle=False) as zb:
        bray_t1_idx = zb["loc"].astype(np.int64)
        bray_geno = zb["g"].astype(np.uint8)

    t1_to_bcol = np.array([b_pos_to_col.get((int(c), int(bp)), -1) for c, bp in zip(t1_chrom, t1_bp)], dtype=np.int64)
    bcol_to_t1 = {int(bc): i for i, bc in enumerate(t1_to_bcol.tolist())}
    gh_bcols = t1_to_bcol[t2_idx]
    bcol_to_gh = {int(bc): i for i, bc in enumerate(gh_bcols.tolist())}
    gh_is_res = ~t2_ld
    bray_bcols = t1_to_bcol[bray_t1_idx]
    bcol_to_bray = {int(bc): i for i, bc in enumerate(bray_bcols.tolist())}

    loco_pcs = np.load(args.work_dir / "loco_pcs_22chr.npz", allow_pickle=False)["pcs"]
    aadr_refs = dict(np.load(args.work_dir / "aadr_ref_freqs.npz", allow_pickle=False))

    # Gate V3-0c: I13864 polarity on all_rp_cols, Study 11 44/44, Study 10 5019/968/20
    r_i13864 = gid_to_row["I13864.AG"]
    rp_in_t1 = [int(c) for c in all_rp_cols.tolist() if int(c) in bcol_to_t1]
    g_t1_rp = t1_i13864[np.array([bcol_to_t1[c] for c in rp_in_t1], dtype=np.int64)]
    g_b_rp = unpack_dosage(packed, np.array([r_i13864]), np.array(rp_in_t1, dtype=np.int64))[0]
    both_hom = ((g_t1_rp == 0) | (g_t1_rp == 2)) & ((g_b_rp == 0) | (g_b_rp == 2))
    agree_rp = int((g_t1_rp[both_hom] == g_b_rp[both_hom]).sum())
    n_hom_rp = int(both_hom.sum())
    pct_rp = agree_rp / max(n_hom_rp, 1)

    s11_car_ok = all(int(s11_carriers_all[:, int(r["window"])].sum()) == int(r["gh_n_ge10"]) for r in s11_wins)

    gh_chrom = t1_chrom[t2_idx]; gh_bp = t1_bp[t2_idx]; gh_tv = t1_tv[t2_idx]
    p_ssa_gh = aadr_refs["p_ssa_gh"]; p_eur_gh = aadr_refs["p_eur_gh"]
    no_mhc = ~(((gh_chrom == 6) & (gh_bp >= 25_000_000) & (gh_bp <= 35_000_000)) |
               ((gh_chrom == 8) & (gh_bp >= 7_000_000) & (gh_bp <= 13_000_000)))
    a1_afr = (p_ssa_gh >= 0.15) & (p_eur_gh <= 0.01) & (p_ssa_gh / np.maximum(p_eur_gh, 0.0005) >= 20.0) & no_mhc
    a2_afr = ((1.0 - p_ssa_gh) >= 0.15) & ((1.0 - p_eur_gh) <= 0.01) & ((1.0 - p_ssa_gh) / np.maximum(1.0 - p_eur_gh, 0.0005) >= 20.0) & no_mhc
    afr_mask = a1_afr | a2_afr
    with (args.study10_outputs / "exp1_pockets_founder_archaic.tsv").open() as f:
        s10_exp1 = {r["pocket"]: r for r in csv.DictReader(f, delimiter="\t")}
    s10_gh_carriers: dict[str, np.ndarray] = {}
    pock_car_exact = 0
    for pock, ch, mb0, mb1 in POCKETS:
        lo, hi = mb0 * 1_000_000, mb1 * 1_000_000
        in_p = (gh_chrom == ch) & (gh_bp >= lo) & (gh_bp <= hi)
        gh_afr_ix = np.flatnonzero(in_p & afr_mask)
        gh_pol = a1_afr[gh_afr_ix]
        gg_sub = gh_geno[:, gh_afr_ix]
        hits = ((gg_sub != 3) & ((gh_pol[None, :] & (gg_sub >= 1)) | ((~gh_pol[None, :]) & (gg_sub <= 1)))).sum(axis=1)
        car = hits >= 4
        s10_gh_carriers[pock] = car
        if int(car.sum()) == int(s10_exp1[pock]["gh_carriers_ge4"]):
            pock_car_exact += 1

    # Read khazar3 strictly on constituent short_ld windows of Study 10 local_combinations (+ 1,000 extra sld cols)
    s10_lc_sld_wis = sorted({vid_to_sld_pos[p][0] for li in s10_lc_idxs for p in lc_all[li]["parts"] if p in vid_to_sld_pos})
    khaz_target_cols = sorted({int(c) for wi in s10_lc_sld_wis for c in sld_windows[wi]["cols"].tolist()} |
                              {int(c) for wi in range(0, len(sld_windows), 20) for c in sld_windows[wi]["cols"][:2].tolist()})
    khaz_pos_map = {(int(b_chrom[c]), int(b_bp[c])): (int(c), b_a1[c], b_a2[c]) for c in khaz_target_cols}
    khaz_geno, khaz_groups, khaz_ids, khaz_bcols = read_khazar3_subset(khaz_prefix, khaz_samples, khaz_pos_map)
    bcol_to_khaz = {int(bc): i for i, bc in enumerate(khaz_bcols.tolist())}
    aj_khaz_idx = np.array([i for i, g in enumerate(khaz_groups) if g == "Jew_Ashkenazi"], dtype=np.int64)
    ov_kg_kh, ov_kg_gh = [], []
    for ki, bc in enumerate(khaz_bcols.tolist()):
        if bc in bcol_to_gh:
            ov_kg_kh.append(ki); ov_kg_gh.append(bcol_to_gh[bc])
    p_kh_aj = np.nanmean(np.where(khaz_geno[aj_khaz_idx][:, ov_kg_kh] <= 2, khaz_geno[aj_khaz_idx][:, ov_kg_kh].astype(np.float64), np.nan), axis=0) / 2.0
    p_gh_ov = np.nanmean(np.where(gh_geno[:, ov_kg_gh] <= 2, gh_geno[:, ov_kg_gh].astype(np.float64), np.nan), axis=0) / 2.0
    ok_kg = np.isfinite(p_kh_aj) & np.isfinite(p_gh_ov)
    r_kg = float(np.corrcoef(p_kh_aj[ok_kg], p_gh_ov[ok_kg])[0, 1])

    gates.append(dict(
        gate="GateV3_0c_Polarity_and_StudyAnchors",
        status="PASS" if (pct_rp >= 0.995 and n_hom_rp >= 3000 and s11_car_ok and int(afr_mask.sum()) == 5019 and pock_car_exact == 20 and r_kg >= 0.97) else "FAIL",
        observed=f"I13864_rp={agree_rp}/{n_hom_rp}={pct_rp:.6f},s11={s11_car_ok},s10={int(afr_mask.sum())}/{pock_car_exact},khaz_rAJ={r_kg:.5f}",
        threshold=">=0.995,n>=3000,44/44,5019/20,r_AJ>=0.97",
    ))

    input_rows = [
        dict(name=f"{store.name}/manifest.json", source="genetic-pattern-atlas@a5f86e8", bytes=(args.store / "manifest.json").stat().st_size, sha256=sha256_file(args.store / "manifest.json")),
        dict(name="merged_45panel_tarrega/merge_manifest.tsv", source="genetic-networks@67aeb97", bytes=(args.bundle / "merge_manifest.tsv").stat().st_size, sha256=sha256_file(args.bundle / "merge_manifest.tsv")),
        dict(name="tier1_full.npz", source="AADR v66.p1 public subset", bytes=t1_path.stat().st_size, sha256=sha256_file(t1_path)),
        dict(name="tier2_matched.npz", source="Gladstein-Hammer GH_272 public subset", bytes=t2_path.stat().st_size, sha256=sha256_file(t2_path)),
        dict(name="sim_donors_1kg.npz", source="1000 Genomes Phase 3 CEU/TSI", bytes=s1_path.stat().st_size, sha256=sha256_file(s1_path)),
        dict(name="BB_bray467_96k.npz", source="Bray et al. GSE23636 (n=467)", bytes=bray_path.stat().st_size, sha256=sha256_file(bray_path)),
        dict(name="khazar3_public.bim", source="Behar et al. 2010/2013 (n=1,774)", bytes=Path(str(khaz_prefix) + ".bim").stat().st_size, sha256=sha256_file(Path(str(khaz_prefix) + ".bim"))),
        dict(name="study11_windows.tsv", source="jewish-genetics/11_east_eurasian_affinities", bytes=(args.study11_dir / "windows.tsv").stat().st_size, sha256=sha256_file(args.study11_dir / "windows.tsv")),
        dict(name="study10_exp1_pockets.tsv", source="jewish-genetics/10_afro_med_ancient_origins", bytes=(args.study10_outputs / "exp1_pockets_founder_archaic.tsv").stat().st_size, sha256=sha256_file(args.study10_outputs / "exp1_pockets_founder_archaic.tsv")),
        dict(name="toolkit_versions", source="runtime", bytes=0, sha256=json.dumps(versions, sort_keys=True)),
    ]
    write_tsv(args.out_dir / "inputs.tsv", input_rows)
    write_tsv(args.out_dir / "polarity_gates.tsv", gates)
    print("\n=== MODULE 0 GATES ===", flush=True)
    for g in gates:
        print(f"  {g['gate']:38s}: {g['status']} ({g['observed']})", flush=True)
    if any(g["status"] != "PASS" for g in gates):
        raise RuntimeError("Module 0 gate failed! Aborting.")

    # ------------------------------------------------------------------
    # BUILD ANCIENT COHORTS (EXACTLY MATCHING short_ld_atlas_benchmark)
    # ------------------------------------------------------------------
    with (args.study11_dir / "roster.tsv").open() as f:
        s11_roster_raw = list(csv.DictReader(f, delimiter="\t"))
    with (args.study11_dir / "low_coverage.tsv").open() as f:
        low_cov_gids = {r["genetic_id"] for r in csv.DictReader(f, delimiter="\t")}
    with (args.study11_dir / "date_review.tsv").open() as f:
        date_warn_gids = {r["genetic_id"] for r in csv.DictReader(f, delimiter="\t") if r.get("warning", "0") not in ("0", "", "no", "none", "False")}

    s11_elig = []
    for r in s11_roster_raw:
        if r["assay"] == "capture" and r["assessment"] == "Pass" and r["linked"] == "0" and r["aadr_dup"] == "0" and r["aadr_kin"] == "0":
            if r["genetic_id"] in low_cov_gids:
                continue
            row_i = gid_to_row.get(r["genetic_id"])
            if row_i is None:
                continue
            r2 = dict(r)
            r2["bundle_row"] = row_i
            r2["atlas_role"] = row_role[row_i]
            r2["site_key"] = r.get("site", r.get("locality", r["master_id"]))
            r2["mean_ce_f"] = float(r["mean_ce"])
            r2["date_span_f"] = float(r["date_span"])
            r2["date_warn"] = r["genetic_id"] in date_warn_gids
            s11_elig.append(r2)

    ee_by_reg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in s11_elig:
        ee_by_reg[r["region"]].append(r)
        if r["region"] == "Mongolia":
            ee_by_reg[r["subregion"]].append(r)

    def classify_afro_med_bundle(r: dict[str, str]) -> str | None:
        pan, ctry = r["owning_panel"], r["country"]
        if pan == "sub_saharan_africa":
            if ctry in ("Cameroon", "Democratic Republic of the Congo", "Saint Helena"): return "SSA_WestCentral"
            if ctry in ("Kenya", "Tanzania"): return "SSA_East"
            if ctry in ("South Africa", "Malawi"): return "SSA_South"
            return "SSA_Other"
        if pan == "swahili_coast": return "SSA_EastSwahili"
        if pan == "nubia_kulubnarti": return "Nubia_Kulubnarti"
        if pan == "maghreb_canaries": return "Maghreb_Canaries"
        if pan in ("punic_greek_med", "jewish,punic_greek_med"): return "Punic_Greek_Med"
        if pan == "middle_east": return "Middle_East"
        if pan in ("roman_iberia", "roman_italy"): return "Roman_Iberia_Italy"
        if pan == "medieval_nw_europe": return "Medieval_NW_Europe"
        return None

    am_cohorts: dict[str, list[int]] = defaultdict(list)
    seen_am_mid = set()
    for i, r in enumerate(bundle_rows):
        if r["role"] != "PRIMARY" or r["master_id"] in seen_am_mid:
            continue
        grp = classify_afro_med_bundle(r)
        if grp is not None:
            seen_am_mid.add(r["master_id"])
            am_cohorts[grp].append(i)
            if grp in ("SSA_WestCentral", "SSA_East", "SSA_South", "SSA_Other", "SSA_EastSwahili"):
                am_cohorts["SSA_All"].append(i)
            if grp in ("SSA_East", "SSA_EastSwahili"):
                am_cohorts["SSA_East_Combined"].append(i)

    def _rows_to_recs(rows: list[int], reg: str) -> list[dict[str, Any]]:
        return [{
            "bundle_row": i, "genetic_id": bundle_rows[i]["genetic_id"], "master_id": bundle_rows[i]["master_id"],
            "site_key": f"{bundle_rows[i]['country']}|{bundle_rows[i].get('locality', bundle_rows[i]['master_id'])}",
            "atlas_role": row_role[i], "region": reg,
        } for i in rows]

    # 39 medieval Jewish burials in bundle (identical to short_ld_atlas_benchmark for exact C1 parity)
    med_jew_rows = [i for i, r in enumerate(bundle_rows)
                    if r["role"] == "PRIMARY" and (
                        "Jewish" in r["country"] or "Jewish" in r["group"]
                        or r["master_id"].startswith(("ROQ", "SB60", "SB67", "SB69"))
                        or r["master_id"] in {"I13862","I13863","I13864","I13865","I13866","I13867","I13868","I13869","I13870",
                                              "I14736","I14737","I14738","I14739","I14740","I14741","I14847","I14850","I14851",
                                              "I14852","I14853","I14897","I14899","I14903","I14904","I16327"}
                    )]
    mj_uniq, seen_mj = [], set()
    for i in med_jew_rows:
        mid = bundle_rows[i]["master_id"]
        if mid not in seen_mj:
            seen_mj.add(mid)
            mj_uniq.append(i)
    med_jew_rows = mj_uniq
    gt_mids = {m for s in MED_FOUNDER_CARRIERS.values() for m in s}
    mj_mids = [bundle_rows[i]["master_id"] for i in med_jew_rows]
    assert gt_mids.issubset(set(mj_mids)), f"Missing GT carriers: {gt_mids - set(mj_mids)}"
    print(f"  Medieval Jewish burials in bundle: {len(med_jew_rows)} (all {len(gt_mids)} GT carriers present)", flush=True)

    # All needed bundle rows for ancient benchmarks + medieval Jewish burials
    needed_rows_set: set[int] = set(med_jew_rows)
    for recs in ee_by_reg.values():
        needed_rows_set.update(r["bundle_row"] for r in recs)
    for rows in am_cohorts.values():
        needed_rows_set.update(rows)
    needed_rows = np.array(sorted(needed_rows_set), dtype=np.int64)
    row_to_nidx = {int(r): i for i, r in enumerate(needed_rows.tolist())}
    print(f"  Active ancient + medieval rows: {len(needed_rows)}", flush=True)

    # Unpack ALL 8,425 unique rare_pair marker columns for needed_rows once!
    print(f"[{time.time()-t0:.1f}s] Extracting {len(all_rp_cols)} unique rare_pair columns for {len(needed_rows)} rows...", flush=True)
    rp_draws_u_anc = single_draws(unpack_dosage(packed, needed_rows, all_rp_cols))
    rp_single_anc = compute_rare_single_matrix_pseudo(rp_draws_u_anc, all_rp_req_draw)  # (N_need, 8425) int8
    rp_joint_anc = compute_rare_pair_matrix_pseudo(rp_draws_u_anc, rp_col_to_u, rp_all)  # (N_need, 7578) int8

    # Project constituent short_ld windows of ALL 935 local_combination vertices for needed_rows!
    lc_sld_wis = sorted({vid_to_sld_pos[p][0] for lc in lc_all for p in lc["parts"] if p in vid_to_sld_pos})
    print(f"[{time.time()-t0:.1f}s] Projecting {len(lc_sld_wis)} constituent short_ld windows for all {len(lc_all)} local_combinations...", flush=True)
    sld_post_anc: dict[int, np.ndarray] = {}  # wi -> (N_need, K) float64
    sld_draws_anc: dict[int, np.ndarray] = {}  # wi -> (N_need, M) int8
    for wi in sorted(set(lc_sld_wis) | set(s11_sld_idxs) | set(s10_sld_idxs)):
        w = sld_windows[wi]
        dr = single_draws(unpack_dosage(packed, needed_rows, w["cols"]))
        sld_draws_anc[wi] = dr
        resp, _, _ = project_templates(dr, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        sld_post_anc[wi] = resp.T

    # Build continuous product and native binary matrices for ALL 935 local_combination vertices on needed_rows!
    rp_vid_to_ri = {r["vid"]: i for i, r in enumerate(rp_all)}
    lc_prod_anc = np.full((len(needed_rows), len(lc_all)), np.nan, dtype=np.float64)
    lc_bin_anc = np.full((len(needed_rows), len(lc_all)), -1, dtype=np.int8)
    for li, lc in enumerate(lc_all):
        part_scores = []
        for p in lc["parts"]:
            if p in vid_to_sld_pos:
                wi, rnk = vid_to_sld_pos[p]
                part_scores.append(sld_post_anc[wi][:, rnk])
            else:
                ri = rp_vid_to_ri[p]
                col = rp_joint_anc[:, ri]
                part_scores.append(np.where(col >= 0, col.astype(np.float64), np.nan))
        stacked = np.stack(part_scores, axis=1)  # (N_need, n_parts)
        sup = np.all(np.isfinite(stacked), axis=1)
        prod_v = np.prod(stacked, axis=1)
        lc_prod_anc[sup, li] = prod_v[sup]
        hit = sup & np.all(stacked > 0.5, axis=1)
        lc_bin_anc[sup, li] = 0
        lc_bin_anc[hit, li] = 1

    # ------------------------------------------------------------------
    # BENCHMARK V3-A0: GENOME-WIDE & TARGET-LOCUS REGIONAL SPECIFICITY CENSUS
    # ------------------------------------------------------------------
    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARK V3-A0: Pattern Regional Specificity Census ===", flush=True)
    census_rows: list[dict[str, Any]] = []

    def run_pattern_census(
        family: str,
        scope: str,
        mat: np.ndarray,  # (N_need, P) float with NaN=missing
        chroms: list[int],
        reg_groups: dict[str, list[dict[str, Any]]],
        broad_pos: list[dict[str, Any]],
        broad_neg: list[dict[str, Any]],
    ) -> None:
        P = mat.shape[1]
        for split_name in ("non_catalog_heldout", "catalog_fit"):
            def _filt(recs):
                return [r for r in recs if (r["atlas_role"] != "catalog" if split_name == "non_catalog_heldout" else r["atlas_role"] == "catalog")]
            bpos = _filt(broad_pos); bneg = _filt(broad_neg)
            sub_f = {k: _filt(v) for k, v in reg_groups.items()}
            idx_b = np.array([row_to_nidx[r["bundle_row"]] for r in bpos + bneg], dtype=np.int64)
            y_b = np.array([1.0] * len(bpos) + [0.0] * len(bneg), dtype=np.float64)

            broad_aucs, broad_diffs, sub_res_aucs = [], [], []
            n_broad_pos_ge005 = 0; n_broad_auc_ge055 = 0; n_broad_auc_ge060 = 0
            n_sub_res_ge055 = 0; n_sub_res_ge060 = 0

            # Precompute sub-regional indices and per-chromosome LOCO PCs
            sub_names = [k for k, v in sub_f.items() if len(v) >= 8]
            all_sub_recs, sub_labels = [], []
            for si, sn in enumerate(sub_names):
                for r in sub_f[sn]:
                    all_sub_recs.append(r); sub_labels.append(si)
            idx_s = np.array([row_to_nidx[r["bundle_row"]] for r in all_sub_recs], dtype=np.int64)
            brow_s = np.array([r["bundle_row"] for r in all_sub_recs], dtype=np.int64)
            sub_labels_arr = np.array(sub_labels, dtype=np.int64)

            # Group columns by chrom so residualize_matrix runs vectorized per chrom!
            by_chr: dict[int, list[int]] = defaultdict(list)
            for j, c in enumerate(chroms):
                by_chr[c].append(j)

            for c, jlist in sorted(by_chr.items()):
                jarr = np.array(jlist, dtype=np.int64)
                # Broad enrichment
                Mb = mat[idx_b][:, jarr]
                m1 = Mb[:len(bpos)]; m0 = Mb[len(bpos):]
                for loc_j in range(len(jlist)):
                    v1 = m1[:, loc_j]; v0 = m0[:, loc_j]
                    ok1 = np.isfinite(v1); ok0 = np.isfinite(v0)
                    if ok1.sum() >= 10 and ok0.sum() >= 10:
                        diff = float(v1[ok1].mean() - v0[ok0].mean())
                        broad_diffs.append(abs(diff))
                        if abs(diff) >= 0.05:
                            n_broad_pos_ge005 += 1
                        vv = np.concatenate([v1[ok1], v0[ok0]])
                        yy = np.concatenate([np.ones(ok1.sum()), np.zeros(ok0.sum())])
                        if np.std(vv) > 1e-12:
                            a = float(auc_score(yy, vv))
                            a_sym = max(a, 1.0 - a)
                        else:
                            a_sym = 0.5
                        broad_aucs.append(a_sym)
                        if a_sym >= 0.55: n_broad_auc_ge055 += 1
                        if a_sym >= 0.60: n_broad_auc_ge060 += 1

                # Sub-regional LOCO-residualized AUC
                if len(sub_names) >= 2:
                    Ms = mat[idx_s][:, jarr]
                    Mres = residualize_matrix(Ms, loco_pcs[c - 1, brow_s])
                    for loc_j in range(len(jlist)):
                        vr = Mres[:, loc_j]
                        best_r = 0.5
                        for a_i in range(len(sub_names)):
                            for b_i in range(a_i + 1, len(sub_names)):
                                m = (sub_labels_arr == a_i) | (sub_labels_arr == b_i)
                                yy = (sub_labels_arr[m] == a_i).astype(np.float64)
                                vm = vr[m]
                                ok = np.isfinite(vm)
                                if ok.sum() >= 12 and len(np.unique(yy[ok])) == 2 and np.std(vm[ok]) > 1e-12:
                                    au = float(auc_score(yy[ok], vm[ok]))
                                    best_r = max(best_r, max(au, 1.0 - au))
                        sub_res_aucs.append(best_r)
                        if best_r >= 0.55: n_sub_res_ge055 += 1
                        if best_r >= 0.60: n_sub_res_ge060 += 1

            census_rows.append(dict(
                family=family, scope=scope, split=split_name, n_vertices=P,
                n_broad_eval=len(broad_aucs),
                broad_abs_diff_p90=fmt(float(np.percentile(broad_diffs, 90)) if broad_diffs else math.nan, 4),
                n_broad_abs_diff_ge005=n_broad_pos_ge005,
                broad_auc_median=fmt(float(np.median(broad_aucs)) if broad_aucs else math.nan, 4),
                broad_auc_p90=fmt(float(np.percentile(broad_aucs, 90)) if broad_aucs else math.nan, 4),
                n_broad_auc_ge055=n_broad_auc_ge055,
                n_broad_auc_ge060=n_broad_auc_ge060,
                subreg_locoresid_auc_median=fmt(float(np.median(sub_res_aucs)) if sub_res_aucs else math.nan, 4),
                subreg_locoresid_auc_p90=fmt(float(np.percentile(sub_res_aucs, 90)) if sub_res_aucs else math.nan, 4),
                n_subreg_locoresid_ge055=n_sub_res_ge055,
                n_subreg_locoresid_ge060=n_sub_res_ge060,
            ))

    rp_float_anc = np.where(rp_joint_anc >= 0, rp_joint_anc.astype(np.float64), np.nan)
    ee_broad_pos = ee_by_reg["Baikal"] + ee_by_reg["Northern_China"] + ee_by_reg["Mongolia_East"]
    ee_broad_neg = ee_by_reg["Western_Europe"]
    ee_sub = {"Baikal": ee_by_reg["Baikal"], "Northern_China": ee_by_reg["Northern_China"], "Mongolia_East": ee_by_reg["Mongolia_East"], "Mongolia_West": ee_by_reg["Mongolia_West"]}
    am_broad_pos = _rows_to_recs(am_cohorts["SSA_All"], "SSA")
    am_broad_neg = _rows_to_recs(am_cohorts["Medieval_NW_Europe"][:150], "EUR")
    am_sub = {
        "SSA_WCS": _rows_to_recs(am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], "WCS"),
        "SSA_East": _rows_to_recs(am_cohorts["SSA_East_Combined"], "East"),
        "Nubia": _rows_to_recs(am_cohorts["Nubia_Kulubnarti"], "Nubia"),
        "Maghreb": _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb"),
    }

    run_pattern_census("rare_pair", "Global_EE_contrast", rp_float_anc, [r["chrom"] for r in rp_all], ee_sub, ee_broad_pos, ee_broad_neg)
    run_pattern_census("rare_pair", "Study11_EE_606", rp_float_anc[:, s11_rp_idxs], [rp_all[i]["chrom"] for i in s11_rp_idxs], ee_sub, ee_broad_pos, ee_broad_neg)
    run_pattern_census("rare_pair", "Global_AM_contrast", rp_float_anc, [r["chrom"] for r in rp_all], am_sub, am_broad_pos, am_broad_neg)
    run_pattern_census("rare_pair", "Study10_AM_405", rp_float_anc[:, s10_rp_idxs], [rp_all[i]["chrom"] for i in s10_rp_idxs], am_sub, am_broad_pos, am_broad_neg)

    run_pattern_census("local_combination_prod", "Global_EE_contrast", lc_prod_anc, [r["chrom"] for r in lc_all], ee_sub, ee_broad_pos, ee_broad_neg)
    run_pattern_census("local_combination_prod", "Study11_EE_85", lc_prod_anc[:, s11_lc_idxs], [lc_all[i]["chrom"] for i in s11_lc_idxs], ee_sub, ee_broad_pos, ee_broad_neg)
    run_pattern_census("local_combination_prod", "Global_AM_contrast", lc_prod_anc, [r["chrom"] for r in lc_all], am_sub, am_broad_pos, am_broad_neg)
    run_pattern_census("local_combination_prod", "Study10_AM_45", lc_prod_anc[:, s10_lc_idxs], [lc_all[i]["chrom"] for i in s10_lc_idxs], am_sub, am_broad_pos, am_broad_neg)

    write_tsv(args.out_dir / "bench_v3_a0_pattern_census.tsv", census_rows)
    for r in census_rows:
        if r["split"] == "non_catalog_heldout":
            print(f"  [A0 {r['family']:22s} | {r['scope']:18s}] n={r['n_vertices']:4d} | broad_AUC_p90={r['broad_auc_p90']} (n>=0.60:{r['n_broad_auc_ge060']:4d}, |diff|>=0.05:{r['n_broad_abs_diff_ge005']:4d}) | sub_LOCO_p90={r['subreg_locoresid_auc_p90']} (n>=0.60:{r['n_subreg_locoresid_ge060']:3d})", flush=True)

    # ------------------------------------------------------------------
    # BENCHMARKS V3-A1 (rare_pair) & V3-A2 (local_combination): PURE ANCIENT SEPARATION
    # ------------------------------------------------------------------
    bench_a_pairs = [
        ("EastEurasia", "Baikal_vs_NorthernChina", ee_by_reg["Baikal"], ee_by_reg["Northern_China"], s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("EastEurasia", "Baikal_vs_Mongolia", ee_by_reg["Baikal"], ee_by_reg["Mongolia"], s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("EastEurasia", "Mongolia_vs_NorthernChina", ee_by_reg["Mongolia"], ee_by_reg["Northern_China"], s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("EastEurasia", "MongoliaEast_vs_NorthernChina", ee_by_reg["Mongolia_East"], ee_by_reg["Northern_China"], s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("EastEurasia", "MongoliaEast_vs_MongoliaWest", ee_by_reg["Mongolia_East"], ee_by_reg["Mongolia_West"], s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("EastEurasia", "EastEurasia_vs_WestEurope_Control", ee_broad_pos, ee_broad_neg, s11_rp_idxs, s11_lc_idxs, s11_sld_idxs),
        ("AfroMed", "SSA_WestCentral_vs_SSA_EastSwahili", _rows_to_recs(am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], "SSA_WCS"), _rows_to_recs(am_cohorts["SSA_East_Combined"], "SSA_East"), s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
        ("AfroMed", "SSA_All_vs_NubiaKulubnarti", _rows_to_recs(am_cohorts["SSA_All"], "SSA"), _rows_to_recs(am_cohorts["Nubia_Kulubnarti"], "Nubia"), s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
        ("AfroMed", "SSA_All_vs_MaghrebCanaries", _rows_to_recs(am_cohorts["SSA_All"], "SSA"), _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb"), s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
        ("AfroMed", "MaghrebCanaries_vs_PunicGreekMed", _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb"), _rows_to_recs(am_cohorts["Punic_Greek_Med"], "Punic"), s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
        ("AfroMed", "PunicGreekMed_vs_RomanIberiaItaly", _rows_to_recs(am_cohorts["Punic_Greek_Med"], "Punic"), _rows_to_recs(am_cohorts["Roman_Iberia_Italy"], "Roman"), s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
        ("AfroMed", "SSA_All_vs_MedievalNWEurope_Control", am_broad_pos, am_broad_neg, s10_rp_idxs, s10_lc_idxs, s10_sld_idxs),
    ]

    # Pre-index unique rare_pair columns & commonTV draws for target domains
    def domain_rp_meta(rp_idxs: list[int]) -> tuple[list[dict[str, Any]], np.ndarray, dict[int, int], np.ndarray]:
        sub_rp = [rp_all[i] for i in rp_idxs]
        u_cols = np.array(sorted({c for r in sub_rp for c in (r["c0"], r["c1"])}), dtype=np.int64)
        u_pos = np.array([rp_col_to_u[int(c)] for c in u_cols.tolist()], dtype=np.int64)
        local_map = {int(c): i for i, c in enumerate(u_cols.tolist())}
        return sub_rp, u_pos, local_map, all_rp_req_draw[u_pos]

    ee_rp_meta = domain_rp_meta(s11_rp_idxs)
    am_rp_meta = domain_rp_meta(s10_rp_idxs)
    gl_rp_meta = (rp_all, np.arange(len(all_rp_cols), dtype=np.int64), rp_col_to_u, all_rp_req_draw)

    rng_shuf = np.random.default_rng(SEED + 11)
    a1_rows: list[dict[str, Any]] = []
    a2_rows: list[dict[str, Any]] = []

    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARKS V3-A1 (rare_pair) & V3-A2 (local_combination) ===", flush=True)
    for domain, pair_name, recs_a, recs_b, targ_rp_idxs, targ_lc_idxs, targ_sld_idxs in bench_a_pairs:
        # Build CommonTV draws matrix for target domain once per pair
        common_draws_dom = np.hstack([sld_draws_anc[wi] for wi in targ_sld_idxs])  # (N_need, M_common)

        for split_mode in ("all_cv", "non_catalog_heldout"):
            ra = recs_a if split_mode == "all_cv" else [r for r in recs_a if r["atlas_role"] != "catalog"]
            rb = recs_b if split_mode == "all_cv" else [r for r in recs_b if r["atlas_role"] != "catalog"]
            if len(ra) < 12 or len(rb) < 12:
                continue
            recs = ra + rb
            y = np.array([1] * len(ra) + [0] * len(rb), dtype=np.int64)
            sites = [r.get("site_key", r.get("site", str(i))) for i, r in enumerate(recs)]
            nidxs = np.array([row_to_nidx[r["bundle_row"]] for r in recs], dtype=np.int64)
            brows = np.array([r["bundle_row"] for r in recs], dtype=np.int64)
            folds = site_stratified_folds(sites, y, n_folds=5)
            fold_id_arr = np.zeros(len(y), dtype=np.int64)
            for fi, te in enumerate(folds):
                fold_id_arr[te] = fi
            pcs_mean = loco_pcs[:, brows, :].mean(axis=0)  # (N, 10)
            oof_pca = fit_predict_ridge_cv(pcs_mean, y, folds, lam=2.0)
            pca_auc = float(auc_score(y.astype(np.float64), oof_pca))
            sh_strata = make_ancestry_strata(y, pcs_mean[:, 0], n_bins=3, fold_ids=fold_id_arr)

            # CommonTV baseline on target windows
            X_comm = np.where(common_draws_dom[nidxs] >= 0, common_draws_dom[nidxs].astype(np.float64), np.nan)
            oof_comm = fit_predict_ridge_cv(X_comm, y, folds, lam=10.0)
            comm_auc, comm_dll, comm_res = eval_local_over_pca(oof_comm, oof_pca, pcs_mean, y, folds)

            # --- V3-A1: rare_pair (Target domain AND Genome-wide) ---
            for scope_lbl, rp_idxs_use, meta_use in (
                ("target_loci", targ_rp_idxs, ee_rp_meta if domain == "EastEurasia" else am_rp_meta),
                ("genome_wide", list(range(len(rp_all))), gl_rp_meta),
            ):
                sub_rp, u_pos, local_map, req_u = meta_use
                B_single = rp_single_anc[nidxs][:, u_pos]
                B_joint = rp_joint_anc[nidxs][:, rp_idxs_use]
                X_single = np.where(B_single >= 0, B_single.astype(np.float64), np.nan)
                X_joint = np.where(B_joint >= 0, B_joint.astype(np.float64), np.nan)

                oof_s_nb = fit_predict_nb_cv(B_single, y, folds, alpha=0.5)
                oof_j_nb = fit_predict_nb_cv(B_joint, y, folds, alpha=0.5)
                oof_s_rg = fit_predict_ridge_cv(X_single, y, folds, lam=10.0)
                oof_j_rg = fit_predict_ridge_cv(X_joint, y, folds, lam=10.0)
                oof_comb_rg = fit_predict_ridge_cv(np.hstack([X_single, X_joint]), y, folds, lam=10.0)

                s_nb_auc, s_nb_dll, s_nb_res = eval_local_over_pca(oof_s_nb, oof_pca, pcs_mean, y, folds)
                j_nb_auc, j_nb_dll, j_nb_res = eval_local_over_pca(oof_j_nb, oof_pca, pcs_mean, y, folds)
                s_rg_auc, s_rg_dll, s_rg_res = eval_local_over_pca(oof_s_rg, oof_pca, pcs_mean, y, folds)
                j_rg_auc, j_rg_dll, j_rg_res = eval_local_over_pca(oof_j_rg, oof_pca, pcs_mean, y, folds)
                cb_rg_auc, cb_rg_dll, cb_rg_res = eval_local_over_pca(oof_comb_rg, oof_pca, pcs_mean, y, folds)

                dll_j_over_s_rg = stacked_delta_ll(oof_s_rg, oof_j_rg, y, folds)
                dll_j_over_s_nb = stacked_delta_ll(oof_s_nb, oof_j_nb, y, folds)

                # Within-fold PC1-stratified marker-shuffle LD ablation (5 reps for genome_wide, 10 for target)
                n_rep = 10 if scope_lbl == "target_loci" else 4
                dr_u = rp_draws_u_anc[nidxs][:, u_pos]
                sh_aucs_nb, sh_aucs_rg = [], []
                for _ in range(n_rep):
                    dr_sh = shuffle_within_groups(dr_u, sh_strata, rng_shuf)
                    Bj_sh = compute_rare_pair_matrix_pseudo(dr_sh, local_map, sub_rp)
                    sh_nb = fit_predict_nb_cv(Bj_sh, y, folds, alpha=0.5)
                    ok = np.isfinite(sh_nb)
                    if ok.sum() >= 10:
                        sh_aucs_nb.append(float(auc_score(y[ok].astype(np.float64), sh_nb[ok])))
                    if scope_lbl == "target_loci":
                        sh_rg = fit_predict_ridge_cv(np.where(Bj_sh >= 0, Bj_sh.astype(np.float64), np.nan), y, folds, lam=10.0)
                        ok2 = np.isfinite(sh_rg)
                        if ok2.sum() >= 10:
                            sh_aucs_rg.append(float(auc_score(y[ok2].astype(np.float64), sh_rg[ok2])))

                # Target-loci CommonTV + RarePair integration
                c_plus_s_auc, c_plus_j_auc = math.nan, math.nan
                dll_rps_over_comm, dll_rpj_over_comm = math.nan, math.nan
                if scope_lbl == "target_loci":
                    oof_cs = fit_predict_ridge_cv(np.hstack([X_comm, X_single]), y, folds, lam=10.0)
                    oof_cj = fit_predict_ridge_cv(np.hstack([X_comm, X_joint]), y, folds, lam=10.0)
                    c_plus_s_auc = float(auc_score(y.astype(np.float64), oof_cs))
                    c_plus_j_auc = float(auc_score(y.astype(np.float64), oof_cj))
                    dll_rps_over_comm = stacked_delta_ll(oof_comm, oof_s_rg, y, folds)
                    dll_rpj_over_comm = stacked_delta_ll(oof_comm, oof_j_rg, y, folds)

                a1_rows.append(dict(
                    domain=domain, pair=pair_name, split=split_mode, scope=scope_lbl,
                    n_a=len(ra), n_b=len(rb), n_pairs=len(rp_idxs_use), n_unique_snps=len(u_pos),
                    m0_pca_auc=fmt(pca_auc, 4),
                    rp_single_nb_auc=fmt(s_nb_auc, 4), rp_joint_nb_auc=fmt(j_nb_auc, 4),
                    rp_shuf_nb_auc=fmt(float(np.mean(sh_aucs_nb)) if sh_aucs_nb else math.nan, 4),
                    rp_single_rg_auc=fmt(s_rg_auc, 4), rp_joint_rg_auc=fmt(j_rg_auc, 4),
                    rp_comb_rg_auc=fmt(cb_rg_auc, 4),
                    rp_shuf_rg_auc=fmt(float(np.mean(sh_aucs_rg)) if sh_aucs_rg else math.nan, 4),
                    delta_ll_joint_over_single_nb=fmt(dll_j_over_s_nb, 5),
                    delta_ll_joint_over_single_rg=fmt(dll_j_over_s_rg, 5),
                    rp_single_rg_dll_pca=fmt(s_rg_dll, 5), rp_joint_rg_dll_pca=fmt(j_rg_dll, 5),
                    rp_single_rg_res_auc=fmt(s_rg_res, 4), rp_joint_rg_res_auc=fmt(j_rg_res, 4),
                    commontv_rg_auc=fmt(comm_auc, 4) if scope_lbl == "target_loci" else "nan",
                    commontv_plus_rpsingle_auc=fmt(c_plus_s_auc, 4),
                    commontv_plus_rpjoint_auc=fmt(c_plus_j_auc, 4),
                    dll_rpsingle_over_commontv=fmt(dll_rps_over_comm, 5),
                    dll_rpjoint_over_commontv=fmt(dll_rpj_over_comm, 5),
                ))

            # --- V3-A2: local_combination (Target domain AND Genome-wide) ---
            for scope_lbl, lc_idxs_use in (
                ("target_loci", targ_lc_idxs),
                ("genome_wide", list(range(len(lc_all)))),
            ):
                # Constituent parts (deduplicated) and constituent window SNPs (deduplicated)
                part_vids = sorted({p for li in lc_idxs_use for p in lc_all[li]["parts"]})
                # Build additive part matrix (N, n_parts)
                add_cols = []
                part_to_col_idx: dict[str, int] = {}
                part_win_id: list[str] = []  # window grouping for independent window shuffle
                part_snp_draws = []
                seen_sld_wi_snps: set[int] = set()
                seen_rp_cols_snps: set[int] = set()
                for pv in part_vids:
                    part_to_col_idx[pv] = len(add_cols)
                    if pv in vid_to_sld_pos:
                        wi, rnk = vid_to_sld_pos[pv]
                        add_cols.append(sld_post_anc[wi][nidxs, rnk])
                        part_win_id.append(f"sld_{wi}")
                        if wi not in seen_sld_wi_snps:
                            seen_sld_wi_snps.add(wi)
                            part_snp_draws.append(sld_draws_anc[wi][nidxs])
                    else:
                        ri = rp_vid_to_ri[pv]
                        col = rp_joint_anc[nidxs, ri]
                        add_cols.append(np.where(col >= 0, col.astype(np.float64), np.nan))
                        part_win_id.append(f"rp_{ri}")
                        rr = rp_all[ri]
                        for c_rp in (rr["c0"], rr["c1"]):
                            if c_rp not in seen_rp_cols_snps:
                                seen_rp_cols_snps.add(c_rp)
                                part_snp_draws.append(rp_draws_u_anc[nidxs, rp_col_to_u[c_rp]][:, None])
                X_add = np.column_stack(add_cols) if add_cols else np.empty((len(y), 0))
                D_lc_snp = np.hstack(part_snp_draws) if part_snp_draws else np.empty((len(y), 0), dtype=np.int8)
                X_lc_snp = np.where(D_lc_snp >= 0, D_lc_snp.astype(np.float64), np.nan)
                X_lc_prod = lc_prod_anc[nidxs][:, lc_idxs_use]
                B_lc_bin = lc_bin_anc[nidxs][:, lc_idxs_use]
                X_lc_bin = np.where(B_lc_bin >= 0, B_lc_bin.astype(np.float64), np.nan)

                oof_lc_bin = fit_predict_ridge_cv(X_lc_bin, y, folds, lam=10.0)
                oof_lc_prod = fit_predict_ridge_cv(X_lc_prod, y, folds, lam=10.0)
                oof_lc_add = fit_predict_ridge_cv(X_add, y, folds, lam=10.0)
                oof_lc_comb = fit_predict_ridge_cv(np.hstack([X_add, X_lc_prod]), y, folds, lam=10.0)
                oof_lc_snp_nb = fit_predict_nb_cv(D_lc_snp, y, folds, alpha=1.0)
                oof_lc_snp_rg = fit_predict_ridge_cv(X_lc_snp, y, folds, lam=10.0)

                lb_auc, lb_dll, lb_res = eval_local_over_pca(oof_lc_bin, oof_pca, pcs_mean, y, folds)
                lp_auc, lp_dll, lp_res = eval_local_over_pca(oof_lc_prod, oof_pca, pcs_mean, y, folds)
                la_auc, la_dll, la_res = eval_local_over_pca(oof_lc_add, oof_pca, pcs_mean, y, folds)
                lc_cb_auc, lc_cb_dll, lc_cb_res = eval_local_over_pca(oof_lc_comb, oof_pca, pcs_mean, y, folds)
                ls_nb_auc, _, _ = eval_local_over_pca(oof_lc_snp_nb, oof_pca, pcs_mean, y, folds)
                ls_rg_auc, ls_rg_dll, ls_rg_res = eval_local_over_pca(oof_lc_snp_rg, oof_pca, pcs_mean, y, folds)
                dll_prod_over_add = stacked_delta_ll(oof_lc_add, oof_lc_prod, y, folds)
                dll_bin_over_add = stacked_delta_ll(oof_lc_add, oof_lc_bin, y, folds)

                # Independent window shuffle (shuffles each distinct window across individuals within sh_strata, breaking cross-window 1-2 cM LD while preserving single-window posteriors!)
                uniq_wins = sorted(set(part_win_id))
                n_rep = 10 if scope_lbl == "target_loci" else 5
                sh_prod_aucs, sh_bin_aucs = [], []
                for _ in range(n_rep):
                    win_perm: dict[str, np.ndarray] = {}
                    for wid in uniq_wins:
                        perm = np.arange(len(y), dtype=np.int64)
                        for g in np.unique(sh_strata):
                            idx_g = np.flatnonzero(sh_strata == g)
                            if len(idx_g) > 1:
                                perm[idx_g] = rng_shuf.permutation(idx_g)
                        win_perm[wid] = perm
                    # Recompute shuffled products & binary matches
                    X_sh_p = np.full_like(X_lc_prod, np.nan)
                    X_sh_b = np.full_like(X_lc_bin, np.nan)
                    for out_j, li in enumerate(lc_idxs_use):
                        pts = lc_all[li]["parts"]
                        cols_p = [X_add[win_perm[part_win_id[part_to_col_idx[pv]]], part_to_col_idx[pv]] for pv in pts]
                        st = np.stack(cols_p, axis=1)
                        sup = np.all(np.isfinite(st), axis=1)
                        X_sh_p[sup, out_j] = np.prod(st[sup], axis=1)
                        X_sh_b[sup, out_j] = np.all(st[sup] > 0.5, axis=1).astype(np.float64)
                    sp_oof = fit_predict_ridge_cv(X_sh_p, y, folds, lam=10.0)
                    sb_oof = fit_predict_ridge_cv(X_sh_b, y, folds, lam=10.0)
                    if np.isfinite(sp_oof).sum() >= 10:
                        sh_prod_aucs.append(float(auc_score(y[np.isfinite(sp_oof)].astype(np.float64), sp_oof[np.isfinite(sp_oof)])))
                    if np.isfinite(sb_oof).sum() >= 10:
                        sh_bin_aucs.append(float(auc_score(y[np.isfinite(sb_oof)].astype(np.float64), sb_oof[np.isfinite(sb_oof)])))

                a2_rows.append(dict(
                    domain=domain, pair=pair_name, split=split_mode, scope=scope_lbl,
                    n_a=len(ra), n_b=len(rb), n_combos=len(lc_idxs_use), n_parts=len(part_vids), n_snps=D_lc_snp.shape[1],
                    m0_pca_auc=fmt(pca_auc, 4),
                    lc_binary_auc=fmt(lb_auc, 4), lc_product_auc=fmt(lp_auc, 4),
                    lc_shuf_binary_auc=fmt(float(np.mean(sh_bin_aucs)) if sh_bin_aucs else math.nan, 4),
                    lc_shuf_product_auc=fmt(float(np.mean(sh_prod_aucs)) if sh_prod_aucs else math.nan, 4),
                    lc_additive_auc=fmt(la_auc, 4), lc_combined_auc=fmt(lc_cb_auc, 4),
                    lc_snp_nb_auc=fmt(ls_nb_auc, 4), lc_snp_rg_auc=fmt(ls_rg_auc, 4),
                    delta_ll_prod_over_add=fmt(dll_prod_over_add, 5),
                    delta_ll_bin_over_add=fmt(dll_bin_over_add, 5),
                    lc_product_dll_pca=fmt(lp_dll, 5), lc_additive_dll_pca=fmt(la_dll, 5),
                    lc_product_res_auc=fmt(lp_res, 4), lc_additive_res_auc=fmt(la_res, 4),
                    lc_snp_rg_res_auc=fmt(ls_rg_res, 4),
                ))

        # Concise progress summary per pair
        r1 = [r for r in a1_rows if r["pair"] == pair_name and r["split"] == "non_catalog_heldout" and r["scope"] == "target_loci"]
        r2 = [r for r in a2_rows if r["pair"] == pair_name and r["split"] == "non_catalog_heldout" and r["scope"] == "target_loci"]
        if r1 and r2:
            print(f"  [A1/A2 {pair_name:34s} | heldout target] RP: S={r1[0]['rp_single_rg_auc']} J={r1[0]['rp_joint_rg_auc']} Sh={r1[0]['rp_shuf_rg_auc']} (dLL={r1[0]['delta_ll_joint_over_single_rg']}) | LC: Add={r2[0]['lc_additive_auc']} Prod={r2[0]['lc_product_auc']} Bin={r2[0]['lc_binary_auc']} ShP={r2[0]['lc_shuf_product_auc']} SNP={r2[0]['lc_snp_rg_auc']}", flush=True)

    write_tsv(args.out_dir / "bench_v3_a1_rarepair_separation.tsv", a1_rows)
    write_tsv(args.out_dir / "bench_v3_a2_localcombo_separation.tsv", a2_rows)

    # ------------------------------------------------------------------
    # BENCHMARK V3-B: STUDY 11 EAST EURASIAN ASHKENAZI ATTRIBUTION
    # ------------------------------------------------------------------
    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARK V3-B (Study 11 East Eurasian: local_combination & 1240K rare_pair) ===", flush=True)
    # Precompute diploid projections for GH_272, GH_res, and Bray_467 on all constituent short_ld windows of Study 11 local_combinations
    s11_lc_sld_wis = sorted({vid_to_sld_pos[p][0] for li in s11_lc_idxs for p in lc_all[li]["parts"] if p in vid_to_sld_pos})
    gh_lc_sld_all: dict[int, np.ndarray] = {}
    gh_lc_sld_res: dict[int, np.ndarray] = {}
    bray_lc_sld: dict[int, np.ndarray] = {}
    gh_lc_geno_all: dict[int, np.ndarray] = {}
    gh_lc_geno_res: dict[int, np.ndarray] = {}
    bray_lc_geno: dict[int, np.ndarray] = {}
    for wi in s11_lc_sld_wis:
        w = sld_windows[wi]; cols = w["cols"]
        gp_a = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_gh]
        gi_a = [bcol_to_gh[int(cols[j])] for j in gp_a]
        Ga = np.full((272, len(cols)), 3, dtype=np.uint8)
        if gp_a: Ga[:, gp_a] = gh_geno[:, gi_a]
        gh_lc_geno_all[wi] = Ga
        ra, _, _, _ = project_templates_diploid(Ga, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        gh_lc_sld_all[wi] = ra.T

        gp_r = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_gh and gh_is_res[bcol_to_gh[int(c)]]]
        gi_r = [bcol_to_gh[int(cols[j])] for j in gp_r]
        Gr = np.full((272, len(cols)), 3, dtype=np.uint8)
        if gp_r: Gr[:, gp_r] = gh_geno[:, gi_r]
        gh_lc_geno_res[wi] = Gr
        rr, _, _, _ = project_templates_diploid(Gr, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        gh_lc_sld_res[wi] = rr.T

        bp_b = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_bray]
        bi_b = [bcol_to_bray[int(cols[j])] for j in bp_b]
        Gb = np.full((467, len(cols)), 3, dtype=np.uint8)
        if bp_b: Gb[:, bp_b] = bray_geno[:, bi_b]
        bray_lc_geno[wi] = Gb
        rb, _, _, _ = project_templates_diploid(Gb, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        bray_lc_sld[wi] = rb.T

    # Call Bray_467 carriers per Study 11 window using Study 08 discovery non-TV SNPs (matching short_ld_atlas_benchmark)
    p_eas_gh = aadr_refs["p_eas_gh"]
    p_aj_gh = np.nanmean(np.where(gh_geno <= 2, gh_geno.astype(np.float64), np.nan), axis=0) / 2.0
    p_eur_1kg_gh = np.nanmean(np.where(eur1kg_geno_t1[:, t2_idx] <= 2, eur1kg_geno_t1[:, t2_idx].astype(np.float64), np.nan), axis=0) / 2.0
    gh_eas_diff = p_eas_gh - p_eur_1kg_gh
    bray_win_carriers: dict[int, np.ndarray] = {}
    for r in s11_wins:
        rank = int(r["rank"]); ch = int(r["chrom"]); lo = int(r["bp_start"]); hi = int(r["bp_end"])
        in_w = (gh_chrom == ch) & (gh_bp >= lo) & (gh_bp <= hi) & t2_ld & (~gh_tv)
        cands = [gi for gi in np.flatnonzero(in_w).tolist() if int(gh_bcols[gi]) in bcol_to_bray and np.isfinite(gh_eas_diff[gi]) and abs(gh_eas_diff[gi]) >= 0.15]
        if len(cands) < 3:
            bray_win_carriers[rank] = np.zeros(467, dtype=bool)
            continue
        b_ix = np.array([bcol_to_bray[int(gh_bcols[gi])] for gi in cands], dtype=np.int64)
        wt = np.array([gh_eas_diff[gi] for gi in cands], dtype=np.float64)
        Gsub = np.where(bray_geno[:, b_ix] <= 2, bray_geno[:, b_ix].astype(np.float64) / 2.0, np.nan)
        sc = np.nanmean((Gsub - p_aj_gh[cands][None, :]) * wt[None, :], axis=1)
        med = float(np.nanmedian(sc)); mad = float(np.nanmedian(np.abs(sc - med))) * 1.4826
        bray_win_carriers[rank] = np.isfinite(sc) & (sc >= med + max(3.0 * mad, 0.02))

    def build_modern_lc(sld_dict: dict[int, np.ndarray], geno_dict: dict[int, np.ndarray], n_mod: int, li: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (prod (N,), bin (N,), parts_mat (N, n_parts)) for local_combination li on a modern cohort."""
        pts = lc_all[li]["parts"]
        cols = []
        for pv in pts:
            if pv in vid_to_sld_pos:
                wi, rnk = vid_to_sld_pos[pv]
                cols.append(sld_dict[wi][:, rnk])
            else:
                # rare_pair part inside mixed local_combination: abstain if not typed
                cols.append(np.full(n_mod, np.nan, dtype=np.float64))
        st = np.stack(cols, axis=1)
        sup = np.all(np.isfinite(st), axis=1)
        prod_v = np.full(n_mod, np.nan, dtype=np.float64)
        bin_v = np.full(n_mod, np.nan, dtype=np.float64)
        prod_v[sup] = np.prod(st[sup], axis=1)
        bin_v[sup] = np.all(st[sup] > 0.5, axis=1).astype(np.float64)
        return prod_v, bin_v, st

    # V3-B1: Broad East Eurasian signal recovery across the 28 windows containing Study 11 local_combinations
    ee_pos_nidx = np.array([row_to_nidx[r["bundle_row"]] for r in ee_broad_pos], dtype=np.int64)
    ee_neg_nidx = np.array([row_to_nidx[r["bundle_row"]] for r in ee_broad_neg], dtype=np.int64)
    b1_rows: list[dict[str, Any]] = []
    for mod_lbl, sld_d, geno_d, n_mod, get_car in (
        ("GH_all", gh_lc_sld_all, gh_lc_geno_all, 272, lambda r: s11_carriers_all[:, int(r["window"])]),
        ("GH_res", gh_lc_sld_res, gh_lc_geno_res, 272, lambda r: s11_carriers_all[:, int(r["window"])]),
        ("Bray_467", bray_lc_sld, bray_lc_geno, 467, lambda r: bray_win_carriers[int(r["rank"])]),
    ):
        for mname in ("LC_Product", "LC_Binary", "LC_Additive", "LC_SingleSNP", "LC_SHUFFLE"):
            chr_acc: dict[int, list[float]] = defaultdict(list)
            for r in s11_wins:
                rank = int(r["rank"]); ch = int(r["chrom"])
                lis = s11_lc_by_win.get(rank, [])
                if not lis:
                    continue
                car = get_car(r)
                if car.sum() < 2 or (~car).sum() < 5:
                    continue
                w_sc = []
                for li in lis:
                    lc = lc_all[li]
                    if any(p not in vid_to_sld_pos for p in lc["parts"]):
                        continue
                    mp, mb, mst = build_modern_lc(sld_d, geno_d, n_mod, li)
                    if mname == "LC_Product":
                        dA = float(np.nanmean(lc_prod_anc[ee_pos_nidx, li]) - np.nanmean(lc_prod_anc[ee_neg_nidx, li]))
                        dM = float(np.nanmean(mp[car]) - np.nanmean(mp[~car]))
                        if np.isfinite(dA) and np.isfinite(dM): w_sc.append(dA * dM)
                    elif mname == "LC_Binary":
                        ab = np.where(lc_bin_anc[:, li] >= 0, lc_bin_anc[:, li].astype(np.float64), np.nan)
                        dA = float(np.nanmean(ab[ee_pos_nidx]) - np.nanmean(ab[ee_neg_nidx]))
                        dM = float(np.nanmean(mb[car]) - np.nanmean(mb[~car]))
                        if np.isfinite(dA) and np.isfinite(dM): w_sc.append(dA * dM)
                    elif mname == "LC_Additive":
                        part_s = []
                        for pi_k, pv in enumerate(lc["parts"]):
                            wi, rnk = vid_to_sld_pos[pv]
                            dA = float(np.nanmean(sld_post_anc[wi][ee_pos_nidx, rnk]) - np.nanmean(sld_post_anc[wi][ee_neg_nidx, rnk]))
                            dM = float(np.nanmean(mst[car, pi_k]) - np.nanmean(mst[~car, pi_k]))
                            if np.isfinite(dA) and np.isfinite(dM): part_s.append(dA * dM)
                        if part_s: w_sc.append(float(np.mean(part_s)))
                    elif mname == "LC_SingleSNP":
                        snp_s = []
                        for pv in lc["parts"]:
                            wi, _ = vid_to_sld_pos[pv]
                            dr = sld_draws_anc[wi]
                            pA = np.nanmean(np.where(dr[ee_pos_nidx] >= 0, dr[ee_pos_nidx].astype(np.float64), np.nan), axis=0)
                            pB = np.nanmean(np.where(dr[ee_neg_nidx] >= 0, dr[ee_neg_nidx].astype(np.float64), np.nan), axis=0)
                            Gm = np.where(geno_d[wi] <= 2, geno_d[wi].astype(np.float64) / 2.0, np.nan)
                            dM = np.nanmean(Gm[car], axis=0) - np.nanmean(Gm[~car], axis=0)
                            ok = np.isfinite(pA) & np.isfinite(pB) & np.isfinite(dM)
                            if ok.any(): snp_s.append(float(np.mean((pA[ok] - pB[ok]) * dM[ok])))
                        if snp_s: w_sc.append(float(np.mean(snp_s)))
                    elif mname == "LC_SHUFFLE":
                        # Shuffle each part across individuals within carrier/non-carrier & ancient pos/neg
                        sh_vals = []
                        for _ in range(5):
                            a_p, a_n, m_c, m_nc = [], [], [], []
                            for pi_k, pv in enumerate(lc["parts"]):
                                wi, rnk = vid_to_sld_pos[pv]
                                a_p.append(sld_post_anc[wi][rng_shuf.permutation(ee_pos_nidx), rnk])
                                a_n.append(sld_post_anc[wi][rng_shuf.permutation(ee_neg_nidx), rnk])
                                c_idx = np.flatnonzero(car); nc_idx = np.flatnonzero(~car)
                                m_c.append(mst[rng_shuf.permutation(c_idx), pi_k])
                                m_nc.append(mst[rng_shuf.permutation(nc_idx), pi_k])
                            dA = float(np.nanmean(np.prod(np.stack(a_p, axis=1), axis=1)) - np.nanmean(np.prod(np.stack(a_n, axis=1), axis=1)))
                            dM = float(np.nanmean(np.prod(np.stack(m_c, axis=1), axis=1)) - np.nanmean(np.prod(np.stack(m_nc, axis=1), axis=1)))
                            if np.isfinite(dA) and np.isfinite(dM): sh_vals.append(dA * dM)
                        if sh_vals: w_sc.append(float(np.mean(sh_vals)))
                if w_sc:
                    chr_acc[ch].append(float(np.mean(w_sc)))
            chr_means = {c: float(np.mean(v)) for c, v in chr_acc.items()}
            m, se, z, p, nc = jackknife_summary(chr_means)
            b1_rows.append(dict(modern_cohort=mod_lbl, model=mname, n_chr=nc, n_win=sum(len(v) for v in chr_acc.values()),
                                mean=fmt(m, 6), jk_se=fmt(se, 6), z=fmt(z, 3), signflip_p=fmt(p, 5)))
        sub = [x for x in b1_rows if x["modern_cohort"] == mod_lbl]
        print(f"  [V3-B1 {mod_lbl:8s}] " + " | ".join(f"{x['model']}:Z={x['z']}" for x in sub), flush=True)
    write_tsv(args.out_dir / "bench_v3_b1_broad_recovery.tsv", b1_rows)

    # V3-B2: Full-1240K split-half ancient-donor power calibration (20 site splits × 6 EE comparisons)
    # Tests BOTH rare_pair (diploid co-carriage vs single rare SNP) AND local_combination (diploid product/binary vs additive vs single SNP)!
    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARK V3-B2: Full-1240K Split-Half Power (rare_pair & local_combination) ===", flush=True)
    b2_specs = [
        ("Baikal", "Mongolia", "3000-1001 BCE", -3000, -1001),
        ("Baikal", "Northern_China", "3000-1001 BCE", -3000, -1001),
        ("Mongolia", "Northern_China", "3000-1001 BCE", -3000, -1001),
        ("Mongolia", "Northern_China", "1000 BCE-399 CE", -1000, 399),
        ("Mongolia_East", "Northern_China", "1000 BCE-399 CE", -1000, 399),
        ("Mongolia_East", "Mongolia_West", "1000 BCE-399 CE", -1000, 399),
    ]
    # Pre-extract CEU/TSI 1000G background haplotypes on all Study 11 rare_pair & local_combination markers
    _, ee_u_pos, ee_local_map, ee_req_u = ee_rp_meta
    ee_u_cols = all_rp_cols[ee_u_pos]
    eur_bg_rp = np.full((100, len(ee_u_cols)), 3, dtype=np.uint8)
    for j, c in enumerate(ee_u_cols.tolist()):
        if c in bcol_to_t1:
            eur_bg_rp[:, j] = eur1kg_geno_t1[:, bcol_to_t1[c]]
    eur_bg_sld: dict[int, np.ndarray] = {}
    for wi in s11_lc_sld_wis:
        cols = sld_windows[wi]["cols"]
        G = np.full((100, len(cols)), 3, dtype=np.uint8)
        for j, c in enumerate(cols.tolist()):
            if c in bcol_to_t1:
                G[:, j] = eur1kg_geno_t1[:, bcol_to_t1[c]]
        eur_bg_sld[wi] = G

    def blend_het_diploid(donor_draws: np.ndarray, bg_geno: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        """Blend pseudohaploid donor draws (N_c, M) in {-1,0,1} with 1 random allele from bg_geno (100, M)."""
        nc, M = donor_draws.shape
        out = np.full((nc, M), 3, dtype=np.uint8)
        bg_i = rng.integers(0, len(bg_geno), size=nc)
        bg = bg_geno[bg_i]
        # Draw 1 allele from diploid bg: 0->0, 2->1, 1->Bernoulli(0.5)
        bg_a = np.where(bg == 2, 1, np.where(bg == 0, 0, (rng.random((nc, M)) < 0.5).astype(np.int8)))
        ok = (donor_draws >= 0) & (bg <= 2)
        out[ok] = (donor_draws[ok] + bg_a[ok]).astype(np.uint8)
        return out

    b2_rows: list[dict[str, Any]] = []
    rng_b2 = np.random.default_rng(SEED + 202)
    for reg_a, reg_b, era_lbl, y0, y1 in b2_specs:
        ra = [r for r in ee_by_reg[reg_a] if y0 <= r["mean_ce_f"] <= y1]
        rb = [r for r in ee_by_reg[reg_b] if y0 <= r["mean_ce_f"] <= y1]
        sites_a = sorted({r["site_key"] for r in ra})
        sites_b = sorted({r["site_key"] for r in rb})
        if len(sites_a) < 4 or len(sites_b) < 4:
            continue

        models_b2 = ("RP_Joint", "RP_SingleSNP", "RP_SHUFFLE", "LC_Product", "LC_Binary", "LC_Additive", "LC_SingleSNP", "LC_SHUFFLE")
        z_acc: dict[str, list[float]] = {m: [] for m in models_b2}
        dir_ok: dict[str, int] = {m: 0 for m in models_b2}
        sig_ok: dict[str, int] = {m: 0 for m in models_b2}

        for sp_i in range(20):
            pa = rng_b2.permutation(sites_a); pb = rng_b2.permutation(sites_b)
            sa1, sa2 = set(pa[:len(pa)//2]), set(pa[len(pa)//2:])
            sb1, sb2 = set(pb[:len(pb)//2]), set(pb[len(pb)//2:])
            a1 = [r for r in ra if r["site_key"] in sa1]; a2 = [r for r in ra if r["site_key"] in sa2]
            b1 = [r for r in rb if r["site_key"] in sb1]; b2 = [r for r in rb if r["site_key"] in sb2]
            if min(len(a1), len(a2), len(b1), len(b2)) < 4:
                continue

            # H2 ancient contrasts (site-weighted) for rare_pair, rare_single, and local_combination!
            n_a2 = np.array([row_to_nidx[r["bundle_row"]] for r in a2], dtype=np.int64)
            n_b2 = np.array([row_to_nidx[r["bundle_row"]] for r in b2], dtype=np.int64)
            st_a2 = [r["site_key"] for r in a2]; st_b2 = [r["site_key"] for r in b2]

            # Rare-pair H2 differences
            rp_j_a2 = np.where(rp_joint_anc[n_a2][:, s11_rp_idxs] >= 0, rp_joint_anc[n_a2][:, s11_rp_idxs].astype(np.float64), np.nan)
            rp_j_b2 = np.where(rp_joint_anc[n_b2][:, s11_rp_idxs] >= 0, rp_joint_anc[n_b2][:, s11_rp_idxs].astype(np.float64), np.nan)
            dA_rp_j = site_weighted_mean(rp_j_a2, st_a2) - site_weighted_mean(rp_j_b2, st_b2)

            rp_s_a2 = np.where(rp_single_anc[n_a2][:, ee_u_pos] >= 0, rp_single_anc[n_a2][:, ee_u_pos].astype(np.float64), np.nan)
            rp_s_b2 = np.where(rp_single_anc[n_b2][:, ee_u_pos] >= 0, rp_single_anc[n_b2][:, ee_u_pos].astype(np.float64), np.nan)
            dA_rp_s = site_weighted_mean(rp_s_a2, st_a2) - site_weighted_mean(rp_s_b2, st_b2)

            # Shuffled H2 rare_pair diff
            ab2_dr = rp_draws_u_anc[np.r_[n_a2, n_b2]][:, ee_u_pos]
            ab2_dr_sh = shuffle_within_groups(ab2_dr, np.array([1]*len(a2) + [0]*len(b2)), rng_b2)
            rp_sh_h2 = compute_rare_pair_matrix_pseudo(ab2_dr_sh, ee_local_map, ee_rp_meta[0])
            rp_sh_f = np.where(rp_sh_h2 >= 0, rp_sh_h2.astype(np.float64), np.nan)
            dA_rp_sh = site_weighted_mean(rp_sh_f[:len(a2)], st_a2) - site_weighted_mean(rp_sh_f[len(a2):], st_b2)

            # Local-combination H2 differences
            dA_lc_p = site_weighted_mean(lc_prod_anc[n_a2][:, s11_lc_idxs], st_a2) - site_weighted_mean(lc_prod_anc[n_b2][:, s11_lc_idxs], st_b2)
            ab_bin = np.where(lc_bin_anc[:, s11_lc_idxs] >= 0, lc_bin_anc[:, s11_lc_idxs].astype(np.float64), np.nan)
            dA_lc_b = site_weighted_mean(ab_bin[n_a2], st_a2) - site_weighted_mean(ab_bin[n_b2], st_b2)
            dA_sld_post: dict[int, np.ndarray] = {}
            dA_sld_snp: dict[int, np.ndarray] = {}
            for wi in s11_lc_sld_wis:
                dA_sld_post[wi] = site_weighted_mean(sld_post_anc[wi][n_a2], st_a2) - site_weighted_mean(sld_post_anc[wi][n_b2], st_b2)
                dr_a = np.where(sld_draws_anc[wi][n_a2] >= 0, sld_draws_anc[wi][n_a2].astype(np.float64), np.nan)
                dr_b = np.where(sld_draws_anc[wi][n_b2] >= 0, sld_draws_anc[wi][n_b2].astype(np.float64), np.nan)
                dA_sld_snp[wi] = site_weighted_mean(dr_a, st_a2) - site_weighted_mean(dr_b, st_b2)

            # Evaluate BOTH directions (donor from A1 -> expect positive Z; donor from B1 -> expect negative Z, flip sign!)
            for sign_dir, donors in ((1.0, a1), (-1.0, b1)):
                d_nidx = np.array([row_to_nidx[r["bundle_row"]] for r in donors], dtype=np.int64)
                n_car = min(20, max(8, len(d_nidx)))
                pick = rng_b2.choice(d_nidx, size=n_car, replace=True)
                # Blend heterozygous diploid carriers vs pure EUR background non-carriers (n=50)
                G_car_rp = blend_het_diploid(rp_draws_u_anc[pick][:, ee_u_pos], eur_bg_rp, rng_b2)
                G_nc_rp = eur_bg_rp[:50]
                B_car_j = compute_rare_pair_matrix_diploid(G_car_rp, ee_local_map, ee_rp_meta[0])
                B_nc_j = compute_rare_pair_matrix_diploid(G_nc_rp, ee_local_map, ee_rp_meta[0])
                dM_rp_j = np.nanmean(np.where(B_car_j >= 0, B_car_j.astype(np.float64), np.nan), axis=0) - np.nanmean(np.where(B_nc_j >= 0, B_nc_j.astype(np.float64), np.nan), axis=0)

                B_car_s = compute_rare_single_matrix_diploid(G_car_rp, ee_req_u)
                B_nc_s = compute_rare_single_matrix_diploid(G_nc_rp, ee_req_u)
                dM_rp_s = np.nanmean(np.where(B_car_s >= 0, B_car_s.astype(np.float64), np.nan), axis=0) - np.nanmean(np.where(B_nc_s >= 0, B_nc_s.astype(np.float64), np.nan), axis=0)

                G_car_sh = shuffle_within_groups(G_car_rp, np.zeros(n_car, dtype=np.int64), rng_b2)
                B_car_sh = compute_rare_pair_matrix_diploid(G_car_sh, ee_local_map, ee_rp_meta[0])
                dM_rp_sh = np.nanmean(np.where(B_car_sh >= 0, B_car_sh.astype(np.float64), np.nan), axis=0) - np.nanmean(np.where(B_nc_j >= 0, B_nc_j.astype(np.float64), np.nan), axis=0)

                # Aggregate rare_pair scores by chromosome across Study 11's 44 windows
                chr_rp: dict[str, dict[int, list[float]]] = {m: defaultdict(list) for m in ("RP_Joint", "RP_SingleSNP", "RP_SHUFFLE")}
                ri_to_s11_pos = {ri: k for k, ri in enumerate(s11_rp_idxs)}
                for r in s11_wins:
                    rank = int(r["rank"]); ch = int(r["chrom"])
                    ris = s11_rp_by_win.get(rank, [])
                    if not ris:
                        continue
                    kpos = [ri_to_s11_pos[ri] for ri in ris]
                    ok_j = np.isfinite(dA_rp_j[kpos]) & np.isfinite(dM_rp_j[kpos])
                    if ok_j.any(): chr_rp["RP_Joint"][ch].append(float(np.mean(dA_rp_j[kpos][ok_j] * dM_rp_j[kpos][ok_j])))
                    ok_sh = np.isfinite(dA_rp_sh[kpos]) & np.isfinite(dM_rp_sh[kpos])
                    if ok_sh.any(): chr_rp["RP_SHUFFLE"][ch].append(float(np.mean(dA_rp_sh[kpos][ok_sh] * dM_rp_sh[kpos][ok_sh])))
                    u_w = sorted({ee_local_map[c] for ri in ris for c in (rp_all[ri]["c0"], rp_all[ri]["c1"])})
                    ok_s = np.isfinite(dA_rp_s[u_w]) & np.isfinite(dM_rp_s[u_w])
                    if ok_s.any(): chr_rp["RP_SingleSNP"][ch].append(float(np.mean(dA_rp_s[u_w][ok_s] * dM_rp_s[u_w][ok_s])))

                # Blend heterozygous carriers on Study 11 local_combination short_ld windows
                car_sld_post: dict[int, np.ndarray] = {}
                nc_sld_post: dict[int, np.ndarray] = {}
                car_sld_snp_diff: dict[int, np.ndarray] = {}
                for wi in s11_lc_sld_wis:
                    w = sld_windows[wi]
                    Gc = blend_het_diploid(sld_draws_anc[wi][pick], eur_bg_sld[wi], rng_b2)
                    Gn = eur_bg_sld[wi][:50]
                    rc, _, _, _ = project_templates_diploid(Gc, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                    rn, _, _, _ = project_templates_diploid(Gn, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                    car_sld_post[wi] = rc.T; nc_sld_post[wi] = rn.T
                    car_sld_snp_diff[wi] = np.nanmean(np.where(Gc <= 2, Gc.astype(np.float64) / 2.0, np.nan), axis=0) - np.nanmean(np.where(Gn <= 2, Gn.astype(np.float64) / 2.0, np.nan), axis=0)

                li_to_s11_pos = {li: k for k, li in enumerate(s11_lc_idxs)}
                chr_lc: dict[str, dict[int, list[float]]] = {m: defaultdict(list) for m in ("LC_Product", "LC_Binary", "LC_Additive", "LC_SingleSNP", "LC_SHUFFLE")}
                for r in s11_wins:
                    rank = int(r["rank"]); ch = int(r["chrom"])
                    lis = s11_lc_by_win.get(rank, [])
                    if not lis:
                        continue
                    sp_p, sp_b, sp_a, sp_s, sp_sh = [], [], [], [], []
                    for li in lis:
                        lc = lc_all[li]
                        if any(p not in vid_to_sld_pos for p in lc["parts"]):
                            continue
                        k_li = li_to_s11_pos[li]
                        c_cols = [car_sld_post[vid_to_sld_pos[p][0]][:, vid_to_sld_pos[p][1]] for p in lc["parts"]]
                        n_cols = [nc_sld_post[vid_to_sld_pos[p][0]][:, vid_to_sld_pos[p][1]] for p in lc["parts"]]
                        cs = np.stack(c_cols, axis=1); ns = np.stack(n_cols, axis=1)
                        dM_p = float(np.nanmean(np.prod(cs, axis=1)) - np.nanmean(np.prod(ns, axis=1)))
                        dM_b = float(np.nanmean(np.all(cs > 0.5, axis=1)) - np.nanmean(np.all(ns > 0.5, axis=1)))
                        if np.isfinite(dA_lc_p[k_li]) and np.isfinite(dM_p): sp_p.append(dA_lc_p[k_li] * dM_p)
                        if np.isfinite(dA_lc_b[k_li]) and np.isfinite(dM_b): sp_b.append(dA_lc_b[k_li] * dM_b)
                        # Shuffle parts independently
                        cs_sh = np.stack([c[rng_b2.permutation(len(c))] for c in c_cols], axis=1)
                        ns_sh = np.stack([c[rng_b2.permutation(len(c))] for c in n_cols], axis=1)
                        dM_sh = float(np.nanmean(np.prod(cs_sh, axis=1)) - np.nanmean(np.prod(ns_sh, axis=1)))
                        if np.isfinite(dA_lc_p[k_li]) and np.isfinite(dM_sh): sp_sh.append(dA_lc_p[k_li] * dM_sh)
                        # Additive parts
                        pa_l, ps_l = [], []
                        for p in lc["parts"]:
                            wi, rnk = vid_to_sld_pos[p]
                            dMp = float(np.nanmean(car_sld_post[wi][:, rnk]) - np.nanmean(nc_sld_post[wi][:, rnk]))
                            if np.isfinite(dA_sld_post[wi][rnk]) and np.isfinite(dMp): pa_l.append(dA_sld_post[wi][rnk] * dMp)
                            ok_sn = np.isfinite(dA_sld_snp[wi]) & np.isfinite(car_sld_snp_diff[wi])
                            if ok_sn.any(): ps_l.append(float(np.mean(dA_sld_snp[wi][ok_sn] * car_sld_snp_diff[wi][ok_sn])))
                        if pa_l: sp_a.append(float(np.mean(pa_l)))
                        if ps_l: sp_s.append(float(np.mean(ps_l)))
                    if sp_p: chr_lc["LC_Product"][ch].append(float(np.mean(sp_p)))
                    if sp_b: chr_lc["LC_Binary"][ch].append(float(np.mean(sp_b)))
                    if sp_a: chr_lc["LC_Additive"][ch].append(float(np.mean(sp_a)))
                    if sp_s: chr_lc["LC_SingleSNP"][ch].append(float(np.mean(sp_s)))
                    if sp_sh: chr_lc["LC_SHUFFLE"][ch].append(float(np.mean(sp_sh)))

                for m, ch_d in list(chr_rp.items()) + list(chr_lc.items()):
                    ch_m = {c: float(np.mean(v)) for c, v in ch_d.items()}
                    _, _, z, p, _ = jackknife_summary(ch_m)
                    if np.isfinite(z):
                        zs = sign_dir * z
                        z_acc[m].append(zs)
                        if zs > 0: dir_ok[m] += 1
                        if zs > 0 and p < 0.05: sig_ok[m] += 1

        for m in models_b2:
            zs = z_acc[m]
            b2_rows.append(dict(
                comparison=f"{reg_a}_vs_{reg_b}", era=era_lbl, model=m,
                n_eval=len(zs),
                mean_signed_z=fmt(float(np.mean(zs)) if zs else math.nan, 3),
                median_signed_z=fmt(float(np.median(zs)) if zs else math.nan, 3),
                dir_recovery_rate=fmt(dir_ok[m] / max(len(zs), 1), 3),
                power_p05=fmt(sig_ok[m] / max(len(zs), 1), 3),
            ))
        print(f"  [V3-B2 {reg_a}_vs_{reg_b} ({era_lbl})] RP_J={np.mean(z_acc['RP_Joint']):.2f} RP_S={np.mean(z_acc['RP_SingleSNP']):.2f} RP_Sh={np.mean(z_acc['RP_SHUFFLE']):.2f} | LC_P={np.mean(z_acc['LC_Product']):.2f} LC_B={np.mean(z_acc['LC_Binary']):.2f} LC_Add={np.mean(z_acc['LC_Additive']):.2f} LC_SNP={np.mean(z_acc['LC_SingleSNP']):.2f}", flush=True)
    write_tsv(args.out_dir / "bench_v3_b2_splithalf_power.tsv", b2_rows)

    # V3-B3: Real Study 11 Ashkenazi & Medieval Jewish attribution (GH_272, Bray_467, Medieval 1240K)
    b3_rows: list[dict[str, Any]] = []
    mj_nidx = np.array([row_to_nidx[i] for i in med_jew_rows], dtype=np.int64)
    for reg_a, reg_b, era_lbl, y0, y1 in b2_specs:
        ra = [r for r in ee_by_reg[reg_a] if y0 <= r["mean_ce_f"] <= y1]
        rb = [r for r in ee_by_reg[reg_b] if y0 <= r["mean_ce_f"] <= y1]
        if len(ra) < 5 or len(rb) < 5:
            continue
        n_a = np.array([row_to_nidx[r["bundle_row"]] for r in ra], dtype=np.int64)
        n_b = np.array([row_to_nidx[r["bundle_row"]] for r in rb], dtype=np.int64)
        st_a = [r["site_key"] for r in ra]; st_b = [r["site_key"] for r in rb]
        dA_lc_p = site_weighted_mean(lc_prod_anc[n_a][:, s11_lc_idxs], st_a) - site_weighted_mean(lc_prod_anc[n_b][:, s11_lc_idxs], st_b)
        dA_sld_p = {wi: site_weighted_mean(sld_post_anc[wi][n_a], st_a) - site_weighted_mean(sld_post_anc[wi][n_b], st_b) for wi in s11_lc_sld_wis}
        dA_sld_s = {wi: site_weighted_mean(np.where(sld_draws_anc[wi][n_a] >= 0, sld_draws_anc[wi][n_a].astype(np.float64), np.nan), st_a) -
                        site_weighted_mean(np.where(sld_draws_anc[wi][n_b] >= 0, sld_draws_anc[wi][n_b].astype(np.float64), np.nan), st_b) for wi in s11_lc_sld_wis}
        li_to_s11_pos = {li: k for k, li in enumerate(s11_lc_idxs)}
        for mod_lbl, sld_d, geno_d, n_mod, get_car in (
            ("GH_all", gh_lc_sld_all, gh_lc_geno_all, 272, lambda r: s11_carriers_all[:, int(r["window"])]),
            ("Bray_467", bray_lc_sld, bray_lc_geno, 467, lambda r: bray_win_carriers[int(r["rank"])]),
        ):
            for mname in ("LC_Product", "LC_Additive", "LC_SingleSNP"):
                chr_acc: dict[int, list[float]] = defaultdict(list)
                for r in s11_wins:
                    rank = int(r["rank"]); ch = int(r["chrom"])
                    lis = s11_lc_by_win.get(rank, [])
                    car = get_car(r)
                    if not lis or car.sum() < 2 or (~car).sum() < 5:
                        continue
                    w_sc = []
                    for li in lis:
                        lc = lc_all[li]
                        if any(p not in vid_to_sld_pos for p in lc["parts"]):
                            continue
                        mp, _, mst = build_modern_lc(sld_d, geno_d, n_mod, li)
                        if mname == "LC_Product":
                            dA = dA_lc_p[li_to_s11_pos[li]]
                            dM = float(np.nanmean(mp[car]) - np.nanmean(mp[~car]))
                            if np.isfinite(dA) and np.isfinite(dM): w_sc.append(dA * dM)
                        elif mname == "LC_Additive":
                            ps = []
                            for pi_k, p in enumerate(lc["parts"]):
                                wi, rnk = vid_to_sld_pos[p]
                                dM = float(np.nanmean(mst[car, pi_k]) - np.nanmean(mst[~car, pi_k]))
                                if np.isfinite(dA_sld_p[wi][rnk]) and np.isfinite(dM): ps.append(dA_sld_p[wi][rnk] * dM)
                            if ps: w_sc.append(float(np.mean(ps)))
                        elif mname == "LC_SingleSNP":
                            ss = []
                            for p in lc["parts"]:
                                wi, _ = vid_to_sld_pos[p]
                                Gm = np.where(geno_d[wi] <= 2, geno_d[wi].astype(np.float64) / 2.0, np.nan)
                                dM = np.nanmean(Gm[car], axis=0) - np.nanmean(Gm[~car], axis=0)
                                ok = np.isfinite(dA_sld_s[wi]) & np.isfinite(dM)
                                if ok.any(): ss.append(float(np.mean(dA_sld_s[wi][ok] * dM[ok])))
                            if ss: w_sc.append(float(np.mean(ss)))
                    if w_sc:
                        chr_acc[ch].append(float(np.mean(w_sc)))
                m, se, z, p, nc = jackknife_summary({c: float(np.mean(v)) for c, v in chr_acc.items()})
                b3_rows.append(dict(comparison=f"{reg_a}_vs_{reg_b}", era=era_lbl, modern_cohort=mod_lbl, model=mname,
                                    n_chr=nc, mean=fmt(m, 6), jk_se=fmt(se, 6), z=fmt(z, 3), signflip_p=fmt(p, 5)))
    write_tsv(args.out_dir / "bench_v3_b3_study11_attribution.tsv", b3_rows)

    # ------------------------------------------------------------------
    # BENCHMARK V3-C: STUDY 10 AFRO-MEDITERRANEAN & COLD DE NOVO REDISCOVERY
    # ------------------------------------------------------------------
    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARK V3-C (Study 10 Afro-Med & Cold Medieval Founder Recovery) ===", flush=True)
    ssa_nidx = np.array([row_to_nidx[i] for i in am_cohorts["SSA_All"]], dtype=np.int64)
    eur_nidx = np.array([row_to_nidx[i] for i in am_cohorts["Medieval_NW_Europe"][:150]], dtype=np.int64)
    ssa_wcs_nidx = np.array([row_to_nidx[i] for i in am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"]], dtype=np.int64)
    ssa_e_nidx = np.array([row_to_nidx[i] for i in am_cohorts["SSA_East_Combined"]], dtype=np.int64)
    nub_nidx = np.array([row_to_nidx[i] for i in am_cohorts["Nubia_Kulubnarti"]], dtype=np.int64)
    mag_nidx = np.array([row_to_nidx[i] for i in am_cohorts["Maghreb_Canaries"]], dtype=np.int64)
    pun_nidx = np.array([row_to_nidx[i] for i in am_cohorts["Punic_Greek_Med"]], dtype=np.int64)

    # V3-C1: Unimputed 32 medieval Jewish burials across the 6 verified medieval African founder pockets
    c1_rows: list[dict[str, Any]] = []
    c1_hits: list[dict[str, Any]] = []
    c1_models = ("RP_Joint", "RP_SingleSNP", "RP_SHUFFLE", "LC_Product", "LC_Binary", "LC_Additive", "CommonTV_SingleSNP", "CommonTV_Plus_RPSingle", "CommonTV_Plus_RPJoint")

    # Precompute Bayesian LLR per column for rare_pair and rare_single from SSA_All vs Medieval_NW_Europe
    def bern_llr_weights(bin_mat: np.ndarray, pos_i: np.ndarray, neg_i: np.ndarray, alpha: float = 0.5) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        p1_c = (bin_mat[pos_i] == 1).sum(axis=0); p1_n = (bin_mat[pos_i] >= 0).sum(axis=0)
        p0_c = (bin_mat[neg_i] == 1).sum(axis=0); p0_n = (bin_mat[neg_i] >= 0).sum(axis=0)
        pS = (p1_c + alpha) / (p1_n + 2.0 * alpha)
        pE = (p0_c + alpha) / (p0_n + 2.0 * alpha)
        # 1-copy SSA + 1-copy EUR mixture vs pure EUR on haploid draw
        qS = np.clip(0.5 * pS + 0.5 * pE, 1e-4, 1.0 - 1e-4)
        qE = np.clip(pE, 1e-4, 1.0 - 1e-4)
        l1 = np.log(qS / qE)
        l0 = np.log((1.0 - qS) / (1.0 - qE))
        return l1, l0, pS, pE

    rp_j_l1, rp_j_l0, rp_j_pS, rp_j_pE = bern_llr_weights(rp_joint_anc, ssa_nidx, eur_nidx, alpha=0.5)
    rp_s_l1, rp_s_l0, rp_s_pS, rp_s_pE = bern_llr_weights(rp_single_anc, ssa_nidx, eur_nidx, alpha=0.5)

    for pock in ("P02", "P04", "P07", "P08", "P14", "P18"):
        y_mj = np.array([1.0 if m in MED_FOUNDER_CARRIERS[pock] else 0.0 for m in mj_mids], dtype=np.float64)
        ris = s10_rp_by_pock.get(pock, [])
        lis = s10_lc_by_pock.get(pock, [])
        wis = s10_sld_by_pock[pock]
        u_pock = sorted({rp_col_to_u[c] for ri in ris for c in (rp_all[ri]["c0"], rp_all[ri]["c1"])})

        # Compute CommonTV LLR on this pocket
        sc_comm = np.zeros(len(mj_mids), dtype=np.float64)
        for wi in wis:
            dr = sld_draws_anc[wi]
            l1, l0, _, _ = bern_llr_weights(dr, ssa_nidx, eur_nidx, alpha=0.5)
            dmj = dr[mj_nidx]
            sc_comm += (dmj == 1) @ l1 + (dmj == 0) @ l0

        # RP_Joint LLR
        B_mj_j = rp_joint_anc[mj_nidx][:, ris]
        sc_rp_j = (B_mj_j == 1) @ rp_j_l1[ris] + (B_mj_j == 0) @ rp_j_l0[ris] if ris else np.zeros(len(mj_mids))

        # RP_SingleSNP LLR (deduplicated unique rare markers in pocket)
        B_mj_s = rp_single_anc[mj_nidx][:, u_pock]
        sc_rp_s = (B_mj_s == 1) @ rp_s_l1[u_pock] + (B_mj_s == 0) @ rp_s_l0[u_pock] if u_pock else np.zeros(len(mj_mids))

        # RP_SHUFFLE (5 reps shuffling SSA/EUR & MJ within non-carrier/carrier? Better: shuffle SSA/EUR within group to preserve AFs and test LD!)
        sh_rp_aucs = []
        if ris:
            sub_rp_p = [rp_all[ri] for ri in ris]
            lmap_p = {int(all_rp_cols[u]): k for k, u in enumerate(u_pock)}
            dr_se = rp_draws_u_anc[np.r_[ssa_nidx, eur_nidx]][:, u_pock]
            dr_mj = rp_draws_u_anc[mj_nidx][:, u_pock]
            for _ in range(10):
                dr_se_sh = shuffle_within_groups(dr_se, np.array([1]*len(ssa_nidx) + [0]*len(eur_nidx)), rng_shuf)
                Bj_se_sh = compute_rare_pair_matrix_pseudo(dr_se_sh, lmap_p, sub_rp_p)
                sl1, sl0, _, _ = bern_llr_weights(Bj_se_sh, np.arange(len(ssa_nidx)), np.arange(len(ssa_nidx), len(ssa_nidx) + len(eur_nidx)), alpha=0.5)
                dr_mj_sh = shuffle_within_groups(dr_mj, y_mj.astype(np.int64), rng_shuf)
                Bj_mj_sh = compute_rare_pair_matrix_pseudo(dr_mj_sh, lmap_p, sub_rp_p)
                sc_sh = (Bj_mj_sh == 1) @ sl1 + (Bj_mj_sh == 0) @ sl0
                sh_rp_aucs.append(float(auc_score(y_mj, sc_sh)))

        # LC_Product, LC_Binary, LC_Additive
        sc_lc_p = np.zeros(len(mj_mids), dtype=np.float64)
        sc_lc_b = np.zeros(len(mj_mids), dtype=np.float64)
        sc_lc_a = np.zeros(len(mj_mids), dtype=np.float64)
        if lis:
            dA_p = np.nanmean(lc_prod_anc[ssa_nidx][:, lis], axis=0) - np.nanmean(lc_prod_anc[eur_nidx][:, lis], axis=0)
            ok = np.isfinite(dA_p)
            if ok.any():
                sc_lc_p = np.nan_to_num(lc_prod_anc[mj_nidx][:, lis][:, ok], nan=0.0) @ dA_p[ok]
            bl1, bl0, _, _ = bern_llr_weights(lc_bin_anc[:, lis], ssa_nidx, eur_nidx, alpha=0.5)
            Bmj_lc = lc_bin_anc[mj_nidx][:, lis]
            sc_lc_b = (Bmj_lc == 1) @ bl1 + (Bmj_lc == 0) @ bl0
            # Additive constituent parts
            p_vids_p = sorted({p for li in lis for p in lc_all[li]["parts"] if p in vid_to_sld_pos})
            for pv in p_vids_p:
                wi, rnk = vid_to_sld_pos[pv]
                dA_w = float(np.nanmean(sld_post_anc[wi][ssa_nidx, rnk]) - np.nanmean(sld_post_anc[wi][eur_nidx, rnk]))
                if np.isfinite(dA_w):
                    sc_lc_a += np.nan_to_num(sld_post_anc[wi][mj_nidx, rnk], nan=0.0) * dA_w

        scores_map = {
            "RP_Joint": (sc_rp_j, len(ris)),
            "RP_SingleSNP": (sc_rp_s, len(u_pock)),
            "LC_Product": (sc_lc_p, len(lis)),
            "LC_Binary": (sc_lc_b, len(lis)),
            "LC_Additive": (sc_lc_a, len(lis)),
            "CommonTV_SingleSNP": (sc_comm, len(wis)),
            "CommonTV_Plus_RPSingle": (sc_comm + sc_rp_s, len(wis) + len(u_pock)),
            "CommonTV_Plus_RPJoint": (sc_comm + sc_rp_j, len(wis) + len(ris)),
        }
        for mname in c1_models:
            if mname == "RP_SHUFFLE":
                auc_v = float(np.mean(sh_rp_aucs)) if sh_rp_aucs else math.nan
                c1_rows.append(dict(pocket=pock, model=mname, n_features=len(ris), n_carriers=int(y_mj.sum()), n_total=len(y_mj),
                                    c1_med_recovery_auc=fmt(auc_v, 4), true_ranks="shuffle_mean"))
                continue
            sc, nf = scores_map[mname]
            auc_v = float(auc_score(y_mj, sc)) if (nf > 0 and np.std(sc) > 1e-12) else (0.5 if nf > 0 else math.nan)
            order = np.argsort(-sc)
            ranks_t = sorted(int(np.where(order == i)[0][0]) + 1 for i in np.flatnonzero(y_mj == 1))
            c1_rows.append(dict(pocket=pock, model=mname, n_features=nf, n_carriers=int(y_mj.sum()), n_total=len(y_mj),
                                c1_med_recovery_auc=fmt(auc_v, 4), true_ranks=",".join(map(str, ranks_t)) if nf > 0 else "none"))

        # Audit specific SSA-enriched rare_pairs carried by verified medieval carriers in this pocket!
        for mj_i, mid in enumerate(mj_mids):
            if mid not in MED_FOUNDER_CARRIERS[pock]:
                continue
            for ri in ris:
                if rp_joint_anc[mj_nidx[mj_i], ri] == 1 and (rp_j_pS[ri] - rp_j_pE[ri]) >= 0.02:
                    def _rate(nidx_g):
                        col = rp_joint_anc[nidx_g, ri]
                        c_n = int((col >= 0).sum()); c_1 = int((col == 1).sum())
                        return f"{c_1}/{c_n}"
                    rp = rp_all[ri]
                    c1_hits.append(dict(
                        pocket=pock, medieval_carrier=mid, vertex_id=rp["vid"], chrom=rp["chrom"],
                        bp0=rp["bp0"], bp1=rp["bp1"], span_kb=fmt(abs(rp["bp1"] - rp["bp0"]) / 1000.0, 1),
                        n_fit_catalog=rp["n_fit"],
                        ssa_all=f"{rp_j_pS[ri]:.4f}", eur_nw=f"{rp_j_pE[ri]:.4f}",
                        ssa_wcs=_rate(ssa_wcs_nidx), ssa_east=_rate(ssa_e_nidx),
                        nubia=_rate(nub_nidx), maghreb=_rate(mag_nidx), punic=_rate(pun_nidx), eur_ctl=_rate(eur_nidx),
                    ))

    write_tsv(args.out_dir / "bench_v3_c1_medieval_founder_recovery.tsv", c1_rows)
    write_tsv(args.out_dir / "bench_v3_c1_medieval_rarepair_hits.tsv", c1_hits)
    for mname in c1_models:
        vals = [float(r["c1_med_recovery_auc"]) for r in c1_rows if r["model"] == mname and r["c1_med_recovery_auc"] != "nan"]
        print(f"  [V3-C1 Med Founder Recovery | {mname:22s}] mean AUC={np.mean(vals):.4f} across {len(vals)}/6 pockets", flush=True)
    print(f"  [V3-C1 Medieval SSA-enriched rare_pair hits]: {len(c1_hits)} carried hits across verified medieval carriers", flush=True)

    # V3-C2: Afro-Med corridor attribution on GH_272 & Behar/khazar3 using local_combination (40 callable across 13 pockets)
    gh_s10_sld: dict[int, np.ndarray] = {}
    gh_s10_geno: dict[int, np.ndarray] = {}
    kh_s10_sld: dict[int, np.ndarray] = {}
    kh_s10_geno: dict[int, np.ndarray] = {}
    for wi in s10_lc_sld_wis:
        w = sld_windows[wi]; cols = w["cols"]
        gp = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_gh]
        gi = [bcol_to_gh[int(cols[j])] for j in gp]
        Gg = np.full((272, len(cols)), 3, dtype=np.uint8)
        if gp: Gg[:, gp] = gh_geno[:, gi]
        gh_s10_geno[wi] = Gg
        rg, _, _, _ = project_templates_diploid(Gg, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        gh_s10_sld[wi] = rg.T

        kp = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_khaz]
        ki = [bcol_to_khaz[int(cols[j])] for j in kp]
        Gk = np.full((len(khaz_ids), len(cols)), 3, dtype=np.uint8)
        if kp: Gk[:, kp] = khaz_geno[:, ki]
        kh_s10_geno[wi] = Gk
        rk, _, _, _ = project_templates_diploid(Gk, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        kh_s10_sld[wi] = rk.T

    c2_pairs = [
        ("SSA_WestCentral_vs_SSA_EastSwahili", am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], am_cohorts["SSA_East_Combined"]),
        ("SSA_All_vs_NubiaKulubnarti", am_cohorts["SSA_All"], am_cohorts["Nubia_Kulubnarti"]),
        ("SSA_All_vs_MaghrebCanaries", am_cohorts["SSA_All"], am_cohorts["Maghreb_Canaries"]),
        ("MaghrebCanaries_vs_PunicGreekMed", am_cohorts["Maghreb_Canaries"], am_cohorts["Punic_Greek_Med"]),
        ("PunicGreekMed_vs_RomanIberiaItaly", am_cohorts["Punic_Greek_Med"], am_cohorts["Roman_Iberia_Italy"]),
        ("SSA_All_vs_MedievalNWEurope_PosCtrl", am_cohorts["SSA_All"], am_cohorts["Medieval_NW_Europe"][:150]),
    ]
    kh_jew_idx = np.array([i for i, g in enumerate(khaz_groups) if g in ("Jew_Yemenite", "Jew_Sephardi_West", "Jew_NorthAfrican", "Jew_Ashkenazi", "Jew_Italian", "Jew_Mizrahi")], dtype=np.int64)
    kh_eur_idx = np.array([i for i, g in enumerate(khaz_groups) if g == "NonJew_Europe"], dtype=np.int64)
    c2_rows: list[dict[str, Any]] = []
    for pname, rows_a, rows_b in c2_pairs:
        nidx_a = np.array([row_to_nidx[i] for i in rows_a], dtype=np.int64)
        nidx_b = np.array([row_to_nidx[i] for i in rows_b], dtype=np.int64)
        brows_ab = np.array(rows_a + rows_b, dtype=np.int64)
        na = len(rows_a)
        for adj in ("raw", "loco_pca"):
            for mname in ("LC_Product", "LC_Binary", "LC_Additive", "LC_SingleSNP", "LC_SHUFFLE"):
                pock_gh, pock_kh = [], []
                for pock, ch, _, _ in POCKETS:
                    lis = [li for li in s10_lc_by_pock.get(pock, []) if all(p in vid_to_sld_pos for p in lc_all[li]["parts"])]
                    if not lis:
                        continue
                    car = s10_gh_carriers[pock]
                    w_gh, w_kh = [], []
                    for li in lis:
                        lc = lc_all[li]
                        mp_g, mb_g, mst_g = build_modern_lc(gh_s10_sld, gh_s10_geno, 272, li)
                        mp_k, mb_k, mst_k = build_modern_lc(kh_s10_sld, kh_s10_geno, len(khaz_ids), li)
                        if mname in ("LC_Product", "LC_Binary"):
                            anc_v = lc_prod_anc[np.r_[nidx_a, nidx_b], li:li+1] if mname == "LC_Product" else np.where(lc_bin_anc[np.r_[nidx_a, nidx_b], li:li+1] >= 0, lc_bin_anc[np.r_[nidx_a, nidx_b], li:li+1].astype(np.float64), np.nan)
                            if adj == "loco_pca":
                                anc_v = residualize_matrix(anc_v, loco_pcs[ch - 1, brows_ab])
                            dA = float(np.nanmean(anc_v[:na, 0]) - np.nanmean(anc_v[na:, 0]))
                            mg_v = mp_g if mname == "LC_Product" else mb_g
                            mk_v = mp_k if mname == "LC_Product" else mb_k
                            dMg = float(np.nanmean(mg_v[car]) - np.nanmean(mg_v[~car]))
                            dMk = float(np.nanmean(mk_v[kh_jew_idx]) - np.nanmean(mk_v[kh_eur_idx]))
                            if np.isfinite(dA) and np.isfinite(dMg): w_gh.append(dA * dMg)
                            if np.isfinite(dA) and np.isfinite(dMk): w_kh.append(dA * dMk)
                        elif mname == "LC_Additive":
                            pg_l, pk_l = [], []
                            for pi_k, p in enumerate(lc["parts"]):
                                wi, rnk = vid_to_sld_pos[p]
                                av = sld_post_anc[wi][np.r_[nidx_a, nidx_b], rnk:rnk+1]
                                if adj == "loco_pca": av = residualize_matrix(av, loco_pcs[ch - 1, brows_ab])
                                dA = float(np.nanmean(av[:na, 0]) - np.nanmean(av[na:, 0]))
                                dMg = float(np.nanmean(mst_g[car, pi_k]) - np.nanmean(mst_g[~car, pi_k]))
                                dMk = float(np.nanmean(mst_k[kh_jew_idx, pi_k]) - np.nanmean(mst_k[kh_eur_idx, pi_k]))
                                if np.isfinite(dA) and np.isfinite(dMg): pg_l.append(dA * dMg)
                                if np.isfinite(dA) and np.isfinite(dMk): pk_l.append(dA * dMk)
                            if pg_l: w_gh.append(float(np.mean(pg_l)))
                            if pk_l: w_kh.append(float(np.mean(pk_l)))
                        elif mname == "LC_SingleSNP":
                            sg_l, sk_l = [], []
                            for p in lc["parts"]:
                                wi, _ = vid_to_sld_pos[p]
                                dr = sld_draws_anc[wi][np.r_[nidx_a, nidx_b]]
                                mat = np.where(dr >= 0, dr.astype(np.float64), np.nan)
                                if adj == "loco_pca": mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                                dA = np.nanmean(mat[:na], axis=0) - np.nanmean(mat[na:], axis=0)
                                Gg = np.where(gh_s10_geno[wi] <= 2, gh_s10_geno[wi].astype(np.float64) / 2.0, np.nan)
                                dMg = np.nanmean(Gg[car], axis=0) - np.nanmean(Gg[~car], axis=0)
                                ok = np.isfinite(dA) & np.isfinite(dMg)
                                if ok.any(): sg_l.append(float(np.mean(dA[ok] * dMg[ok])))
                                Gk = np.where(kh_s10_geno[wi] <= 2, kh_s10_geno[wi].astype(np.float64) / 2.0, np.nan)
                                dMk = np.nanmean(Gk[kh_jew_idx], axis=0) - np.nanmean(Gk[kh_eur_idx], axis=0)
                                ok2 = np.isfinite(dA) & np.isfinite(dMk)
                                if ok2.any(): sk_l.append(float(np.mean(dA[ok2] * dMk[ok2])))
                            if sg_l: w_gh.append(float(np.mean(sg_l)))
                            if sk_l: w_kh.append(float(np.mean(sk_l)))
                        elif mname == "LC_SHUFFLE":
                            a_p, a_n, m_c, m_nc = [], [], [], []
                            for pi_k, p in enumerate(lc["parts"]):
                                wi, rnk = vid_to_sld_pos[p]
                                a_p.append(sld_post_anc[wi][rng_shuf.permutation(nidx_a), rnk])
                                a_n.append(sld_post_anc[wi][rng_shuf.permutation(nidx_b), rnk])
                                c_i = np.flatnonzero(car); nc_i = np.flatnonzero(~car)
                                m_c.append(mst_g[rng_shuf.permutation(c_i), pi_k])
                                m_nc.append(mst_g[rng_shuf.permutation(nc_i), pi_k])
                            av = np.concatenate([np.prod(np.stack(a_p, axis=1), axis=1), np.prod(np.stack(a_n, axis=1), axis=1)])[:, None]
                            if adj == "loco_pca": av = residualize_matrix(av, loco_pcs[ch - 1, brows_ab])
                            dA = float(np.nanmean(av[:na, 0]) - np.nanmean(av[na:, 0]))
                            dMg = float(np.nanmean(np.prod(np.stack(m_c, axis=1), axis=1)) - np.nanmean(np.prod(np.stack(m_nc, axis=1), axis=1)))
                            if np.isfinite(dA) and np.isfinite(dMg): w_gh.append(dA * dMg)
                    if w_gh: pock_gh.append(float(np.mean(w_gh)))
                    if w_kh: pock_kh.append(float(np.mean(w_kh)))
                vg = np.array(pock_gh, dtype=np.float64); vk = np.array(pock_kh, dtype=np.float64)
                mg = float(vg.mean()) if len(vg) else math.nan
                seg = float(vg.std(ddof=1) / math.sqrt(len(vg))) if len(vg) >= 2 else math.nan
                zg = mg / seg if (seg and seg > 1e-15) else math.nan
                pg = exact_signflip_p(vg) if len(vg) else 1.0
                mk = float(vk.mean()) if len(vk) else math.nan
                sek = float(vk.std(ddof=1) / math.sqrt(len(vk))) if len(vk) >= 2 else math.nan
                zk = mk / sek if (sek and sek > 1e-15) else math.nan
                c2_rows.append(dict(comparison=pname, adjustment=adj, model=mname, n_pockets=len(vg),
                                    gh_mean=fmt(mg, 6), gh_se=fmt(seg, 6), gh_z=fmt(zg, 3), gh_signflip_p=fmt(pg, 5), khazar_jew_vs_eur_z=fmt(zk, 3)))
    write_tsv(args.out_dir / "bench_v3_c2_afro_corridor.tsv", c2_rows)

    # V3-C3: COLD DE NOVO GENOME-WIDE POCKET REDISCOVERY ON UNIMPUTED MEDIEVAL JEWISH BURIALS!
    # Rank ALL 7,578 rare_pairs vs ALL 8,425 single rare SNPs vs ALL 935 local_combinations vs ALL 13,801 short_ld templates
    # strictly by ancient SSA_All vs Medieval_NW_Europe enrichment (ZERO knowledge of P01-P20!), then bin genome into non-overlapping 4-Mb windows
    # matching P01-P20's 4-Mb grid (chr, mb//4 * 4 .. +4 Mb) and evaluate cold pocket-level AUC, top-5 / top-20 recall across the 11 verified medieval carrier instances!
    print(f"\n[{time.time()-t0:.1f}s] === BENCHMARK V3-C3: Cold De Novo Genome-Wide Pocket Rediscovery (32 Unimputed Medieval Burials) ===", flush=True)
    # Build 4-Mb genome bins (each P01-P20 is an exact 4-Mb bin!)
    pock_bins = {(ch, mb0 * 1_000_000, mb1 * 1_000_000): pock for (pock, ch, mb0, mb1) in POCKETS}
    # Use a universal 4-Mb tiling aligned to POCKETS (even Mb starts: 0-4, 4-8, ... or 2-6, 6-10 — note POCKETS are ALL even Mb multiples: 2, 12, 16, 20, 22, 24, 28, 30, 32, 42, 44, 52, 56, 96, 114, 160, 170, 206 -> step 2 Mb windows of width 4 Mb, or non-overlapping 4-Mb bins shifted per chrom to include every verified pocket cleanly!)
    # Even cleaner: partition each chromosome into non-overlapping 4-Mb windows anchored at the pocket's start_mb % 4 (note: P02=160%4=0, P04=32%4=0, P07=28%4=0, P08=96%4=0, P14=12%4=0, P18=56%4=0 -> ALL SIX verified medieval pockets are EXACT multiples of 4 Mb: [4k, 4k+4) Mb!!)
    assert all((mb0 % 4 == 0 and mb1 == mb0 + 4) for p, _, mb0, mb1 in POCKETS if p in MED_FOUNDER_CARRIERS), "Expected 4-Mb aligned verified pockets"
    # Build exact non-overlapping 4-Mb bins across chr 1..22!
    chr_max_bp = {c: int(b_bp[b_chrom == c].max()) for c in range(1, 23)}
    all_4mb_bins = []
    bin_to_idx: dict[tuple[int, int], int] = {}
    for c in range(1, 23):
        for mb0 in range(0, chr_max_bp[c] // 1_000_000 + 1, 4):
            bin_to_idx[(c, mb0)] = len(all_4mb_bins)
            all_4mb_bins.append((c, mb0))
    n_bins = len(all_4mb_bins)
    print(f"  Genome-wide 4-Mb non-overlapping grid: {n_bins} bins across 22 autosomes (all 6 verified medieval pockets are exact bins)", flush=True)

    # Map features to 4-Mb bin index:
    rp_bin = np.array([bin_to_idx[(r["chrom"], ((r["bp0"] + r["bp1"]) // 2 // 1_000_000 // 4) * 4)] for r in rp_all], dtype=np.int64)
    rs_bin = np.array([bin_to_idx[(int(b_chrom[c]), (int(b_bp[c]) // 1_000_000 // 4) * 4)] for c in all_rp_cols.tolist()], dtype=np.int64)
    lc_bin_idx = np.array([bin_to_idx[(r["chrom"], ((r["bp_min"] + r["bp_max"]) // 2 // 1_000_000 // 4) * 4)] for r in lc_all], dtype=np.int64)

    # Also compute SSA vs EUR weights for ALL 3,660 short_ld windows (using projections.zip for fast exact scores on ssa_nidx & eur_nidx, and direct unpack on 32 medieval burials!)
    # Wait: even faster, unpack & project all 3,660 short_ld windows only for ssa_nidx + eur_nidx + mj_nidx (~315 rows total -> ~2 seconds!)
    c3_sub_rows = np.unique(np.r_[needed_rows[ssa_nidx], needed_rows[eur_nidx], needed_rows[mj_nidx]])
    c3_rmap = {int(r): i for i, r in enumerate(c3_sub_rows.tolist())}
    c3_ssa = np.array([c3_rmap[int(needed_rows[i])] for i in ssa_nidx], dtype=np.int64)
    c3_eur = np.array([c3_rmap[int(needed_rows[i])] for i in eur_nidx], dtype=np.int64)
    c3_mj = np.array([c3_rmap[int(needed_rows[i])] for i in mj_nidx], dtype=np.int64)

    sld_bin_scores_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    comm_bin_scores_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    for wi, w in enumerate(sld_windows):
        b_i = bin_to_idx[(w["chrom"], ((w["bp_min"] + w["bp_max"]) // 2 // 1_000_000 // 4) * 4)]
        dr = single_draws(unpack_dosage(packed, c3_sub_rows, w["cols"]))
        # CommonTV LLR
        cl1, cl0, _, _ = bern_llr_weights(dr, c3_ssa, c3_eur, alpha=0.5)
        dmj = dr[c3_mj]
        comm_bin_scores_mj[:, b_i] += (dmj == 1) @ cl1 + (dmj == 0) @ cl0
        # short_ld template SSA - EUR dot product
        resp, _, _ = project_templates(dr, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        R = resp.T
        dA = np.nanmean(R[c3_ssa], axis=0) - np.nanmean(R[c3_eur], axis=0)
        ok = np.isfinite(dA)
        if ok.any():
            sld_bin_scores_mj[:, b_i] += np.nan_to_num(R[c3_mj][:, ok], nan=0.0) @ dA[ok]

    # RarePair, RareSingle, LocalCombo genome-wide 4-Mb bin scores on the 32 medieval burials!
    rp_j_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    rp_s_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    lc_p_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    lc_b_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)

    # Positive-tail only for rare_pair/rare_single? No, exact Bayesian LLR (l1 for match, l0 for non-match) — AND also report carry-only SSA-excess (`pS - pE >= 0.05`) so we test both LLR and sparse rare-hit alerting!
    rp_j_hit_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)
    rp_s_hit_bin_mj = np.zeros((len(mj_mids), n_bins), dtype=np.float64)

    mj_rp_j_llr = np.where(rp_joint_anc[mj_nidx] == 1, rp_j_l1[None, :], np.where(rp_joint_anc[mj_nidx] == 0, rp_j_l0[None, :], 0.0))
    mj_rp_s_llr = np.where(rp_single_anc[mj_nidx] == 1, rp_s_l1[None, :], np.where(rp_single_anc[mj_nidx] == 0, rp_s_l0[None, :], 0.0))
    rp_j_ssa_wt = np.maximum(0.0, rp_j_pS - rp_j_pE) * ((rp_j_pS - rp_j_pE) >= 0.05)
    rp_s_ssa_wt = np.maximum(0.0, rp_s_pS - rp_s_pE) * ((rp_s_pS - rp_s_pE) >= 0.05)
    mj_rp_j_hit = (rp_joint_anc[mj_nidx] == 1).astype(np.float64) * rp_j_ssa_wt[None, :]
    mj_rp_s_hit = (rp_single_anc[mj_nidx] == 1).astype(np.float64) * rp_s_ssa_wt[None, :]

    for j, bi in enumerate(rp_bin.tolist()):
        rp_j_bin_mj[:, bi] += mj_rp_j_llr[:, j]
        rp_j_hit_bin_mj[:, bi] += mj_rp_j_hit[:, j]
    for j, bi in enumerate(rs_bin.tolist()):
        rp_s_bin_mj[:, bi] += mj_rp_s_llr[:, j]
        rp_s_hit_bin_mj[:, bi] += mj_rp_s_hit[:, j]

    lc_dA_all = np.nanmean(lc_prod_anc[ssa_nidx], axis=0) - np.nanmean(lc_prod_anc[eur_nidx], axis=0)
    lc_bl1, lc_bl0, _, _ = bern_llr_weights(lc_bin_anc, ssa_nidx, eur_nidx, alpha=0.5)
    for j, bi in enumerate(lc_bin_idx.tolist()):
        if np.isfinite(lc_dA_all[j]):
            lc_p_bin_mj[:, bi] += np.nan_to_num(lc_prod_anc[mj_nidx, j], nan=0.0) * lc_dA_all[j]
        col = lc_bin_anc[mj_nidx, j]
        lc_b_bin_mj[:, bi] += np.where(col == 1, lc_bl1[j], np.where(col == 0, lc_bl0[j], 0.0))

    # Evaluate cold genome-wide rediscovery across the 11 verified (medieval_person, 4-Mb pocket) instances!
    pock_to_bin = {pock: bin_to_idx[(ch, mb0)] for (pock, ch, mb0, _) in POCKETS if pock in MED_FOUNDER_CARRIERS}
    c3_methods = [
        ("CommonTV_LLR", comm_bin_scores_mj),
        ("ShortLD_v3_Dot", sld_bin_scores_mj),
        ("RarePair_LLR", rp_j_bin_mj),
        ("RareSingle_LLR", rp_s_bin_mj),
        ("RarePair_SSA_Hits", rp_j_hit_bin_mj),
        ("RareSingle_SSA_Hits", rp_s_hit_bin_mj),
        ("LocalCombo_Product", lc_p_bin_mj),
        ("LocalCombo_Binary", lc_b_bin_mj),
        ("CommonTV_Plus_RareSingle_LLR", comm_bin_scores_mj + rp_s_bin_mj),
        ("CommonTV_Plus_RarePair_LLR", comm_bin_scores_mj + rp_j_bin_mj),
    ]
    c3_rows: list[dict[str, Any]] = []
    for mname, mat_b in c3_methods:
        ranks_11, pcts_11 = [], []
        top10_hits, top25_hits, top50_hits = 0, 0, 0
        # Also evaluate per-person binary AUC across all n_bins (target pocket = 1, all other bins = 0)
        aucs_11 = []
        for pock, mids_set in sorted(MED_FOUNDER_CARRIERS.items()):
            t_bi = pock_to_bin[pock]
            for mid in sorted(mids_set):
                mi = mj_mids.index(mid)
                sc_vec = mat_b[mi]
                val_t = sc_vec[t_bi]
                # Tie-safe mid-rank (1 = best)
                n_greater = int((sc_vec > val_t).sum())
                n_equal = int((sc_vec == val_t).sum())
                rank = n_greater + 0.5 * (n_equal + 1)
                ranks_11.append(rank)
                pcts_11.append(rank / n_bins)
                if rank <= 10: top10_hits += 1
                if rank <= 25: top25_hits += 1
                if rank <= 50: top50_hits += 1
                y_bin = np.zeros(n_bins, dtype=np.float64); y_bin[t_bi] = 1.0
                aucs_11.append(float(auc_score(y_bin, sc_vec)))
        c3_rows.append(dict(
            method=mname, n_genome_bins=n_bins, n_verified_instances=len(ranks_11),
            median_rank=fmt(float(np.median(ranks_11)), 1),
            mean_rank=fmt(float(np.mean(ranks_11)), 1),
            mean_genomewide_auc=fmt(float(np.mean(aucs_11)), 4),
            top10_recall=f"{top10_hits}/{len(ranks_11)}",
            top25_recall=f"{top25_hits}/{len(ranks_11)}",
            top50_recall=f"{top50_hits}/{len(ranks_11)}",
            ranks=",".join(f"{r:.0f}" for r in ranks_11),
        ))
        print(f"  [V3-C3 Cold Rediscovery | {mname:28s}] med_rank={np.median(ranks_11):5.1f}/{n_bins} | mean_AUC={np.mean(aucs_11):.4f} | top10={top10_hits}/{len(ranks_11)} top25={top25_hits}/{len(ranks_11)} top50={top50_hits}/{len(ranks_11)}", flush=True)
    write_tsv(args.out_dir / "bench_v3_c3_cold_genomewide_rediscovery.tsv", c3_rows)

    print(f"\n[{time.time()-t0:.1f}s] ALL V3 PATTERN-FIRST BENCHMARKS COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
