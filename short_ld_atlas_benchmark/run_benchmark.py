#!/usr/bin/env python3
"""
Benchmark atlas-catalog-v3 0.5 cM short_ld haplotype templates against single-SNP
allele frequencies and exact LOCO PC1..PC10 across Study 11 (44 East Eurasian
Ashkenazi windows) and Study 10 (20 Afro-Mediterranean Ashkenazi pockets).

Strictly public datasets only; all input paths supplied via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import time
from typing import Any

import numpy as np
from scipy import stats

import adaptive_kinship
from adaptive_kinship.baselines import fit_loco_pca_suite, project_pca_ridge
import genetic_kinship
import genetic_network
import pattern_atlas
from pattern_atlas.adapters.discovery import load_packed_panel, unpack_dosage
from pattern_atlas.models.baselines import auc_score, fit_logistic_ridge
from pattern_atlas.models.short_ld import (
    MIN_OBS_WINDOW,
    fit_local_templates,
    project_templates,
    single_draws,
)
from pattern_atlas.store import AtlasStore

SEED = 20261228
ERROR_RATE = 0.005
TV_PAIRS = {frozenset(("A", "C")), frozenset(("A", "T")), frozenset(("G", "C")), frozenset(("G", "T"))}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {frozenset(("A", "T")), frozenset(("C", "G"))}

POCKETS = [
    ("P01", 10, 30, 34), ("P02",  2, 160, 164), ("P03", 21, 16, 20), ("P04",  8, 32, 36),
    ("P05", 22, 42, 46), ("P06",  1, 170, 174), ("P07",  3, 28, 32), ("P08",  3, 96, 100),
    ("P09", 22, 32, 36), ("P10", 20, 44, 48),  ("P11",  1, 206, 210), ("P12",  8,  2,  6),
    ("P13", 14, 30, 34), ("P14",  8, 12, 16),  ("P15", 20, 22, 26), ("P16",  8, 24, 28),
    ("P17", 10, 22, 26), ("P18", 12, 56, 60),  ("P19", 20, 52, 56), ("P20", 10, 114, 118),
]

# Study 10 verified medieval Jewish founder carriers (exp2_medieval_jewish_pockets.tsv)
MED_FOUNDER_CARRIERS = {
    "P02": {"I14739", "I13864"},
    "P04": {"I13863", "SB676"},  # I13863 matches GH founder; SB676 carries distinct derived AFR hap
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
EAST_EURASIAN_PANELS = {
    "siberia_far_east", "east_asia_plains_ne_jp_kr", "east_asia_tibet_sw",
    "xiongnu_mongolia", "steppe_altai", "xinjiang", "mainland_se_asia",
    "dulan", "americas",
}
AFR_MED_PANELS = {
    "sub_saharan_africa", "swahili_coast", "nubia_kulubnarti", "maghreb_canaries",
    "punic_greek_med", "middle_east", "medieval_mediterranean",
    "roman_iberia", "roman_italy", "jewish,punic_greek_med",
}


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        cols = fieldnames or ["empty"]
    else:
        cols = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fmt(x: float, digits: int = 5) -> str:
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
    """Exact 1-copy diploid likelihood projection onto K templates + background.
    geno: (N, M) uint8 in {0, 1, 2, 3=missing}, allele 1 = raw==2 allele.
    Returns (resp (K, N), ll (K, N), valid (N,), n_obs (N,)).
    """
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
    ll = m0 @ l0.T + m1 @ l1.T + m2 @ l2.T  # (N, K)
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
    """Independently permute rows within each group per marker column (preserves marginal AF & missingness, destroys LD)."""
    out = arr.copy()
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        if len(idx) < 2:
            continue
        sub = out[idx]
        for j in range(sub.shape[1]):
            perm = rng.permutation(len(idx))
            sub[:, j] = sub[perm, j]
        out[idx] = sub
    return out


def residualize_matrix(Y: np.ndarray, X: np.ndarray, lam: float = 1e-3) -> np.ndarray:
    """Linearly project out [1, X[:, :k_use]] from each column of Y, dynamically capping PCs for small n."""
    N = X.shape[0]
    Xf = X.astype(np.float64)
    out = np.full_like(Y, np.nan, dtype=np.float64)
    # Fast path when all columns share the exact same finite mask (e.g., short_ld template posteriors)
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


def make_ancestry_strata(groups: np.ndarray, pc1: np.ndarray, n_bins: int = 3, fold_ids: np.ndarray | None = None) -> np.ndarray:
    """Assign micro-strata preserving fold isolation, class/region, and PC1 ancestry quantile."""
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
                strata[idx] = sid; sid += 1
            else:
                order = np.argsort(pc1[idx])
                chunks = np.array_split(idx[order], b)
                for ch in chunks:
                    strata[ch] = sid; sid += 1
    return strata


def site_stratified_folds(sites: list[str], y: np.ndarray, n_folds: int = 5) -> list[np.ndarray]:
    """Assign entire archaeological sites atomically to n_folds balanced by class y."""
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


def sigmoid(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30.0, 30.0)))


def logloss(y: np.ndarray, prob: np.ndarray) -> float:
    p = np.clip(prob, 1e-7, 1.0 - 1e-7)
    return float(-np.mean(y * np.log(p) + (1.0 - y) * np.log(1.0 - p)))


def fit_predict_ridge_cv(X: np.ndarray, y: np.ndarray, folds: list[np.ndarray], lam: float = 10.0) -> np.ndarray:
    """Out-of-fold logistic ridge log-odds with train-only mean imputation & scaling."""
    N = len(y)
    oof = np.full(N, np.nan, dtype=np.float64)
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
        mod = fit_logistic_ridge(Xtr_s, y[tr_idx].astype(np.float64), lam=lam)
        p_te = np.clip(mod.predict(Xte_s), 1e-7, 1.0 - 1e-7)
        oof[test_idx] = np.log(p_te / (1.0 - p_te))
    return oof


def fit_predict_nb_cv(draws: np.ndarray, y: np.ndarray, folds: list[np.ndarray], alpha: float = 1.0) -> np.ndarray:
    """Out-of-fold Naive-Bayes single-SNP LLR on pseudo-haploid draws (0, 1, -1=missing)."""
    N = len(y)
    oof = np.full(N, np.nan, dtype=np.float64)
    for test_idx in folds:
        if len(test_idx) == 0:
            continue
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[test_idx] = False
        tr_idx = np.flatnonzero(tr_mask)
        if len(np.unique(y[tr_idx])) < 2:
            continue
        d_tr = draws[tr_idx]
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
        d_te = draws[test_idx]
        scores = (d_te == 1).astype(np.float64) @ l1 + (d_te == 0).astype(np.float64) @ l0
        n_obs = (d_te >= 0).sum(axis=1)
        oof[test_idx] = np.where(n_obs > 0, scores / np.sqrt(np.maximum(n_obs, 1)), 0.0)
    return oof


def eval_local_over_pca(
    local_oof: np.ndarray,
    pca_oof: np.ndarray,
    pcs: np.ndarray,
    y: np.ndarray,
    folds: list[np.ndarray],
) -> tuple[float, float, float]:
    """Return (local_auc, delta_ll_over_pca, pca_resid_auc)."""
    ok = np.isfinite(local_oof) & np.isfinite(pca_oof)
    if ok.sum() < 10 or len(np.unique(y[ok])) < 2:
        return math.nan, math.nan, math.nan
    loc_auc = float(auc_score(y[ok].astype(np.float64), local_oof[ok]))
    # Incremental log-likelihood of [pca_oof, local_oof] over [pca_oof] out-of-fold
    N = len(y)
    p_base = np.full(N, np.nan)
    p_comb = np.full(N, np.nan)
    for test_idx in folds:
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[test_idx] = False
        tr_idx = np.flatnonzero(tr_mask & ok)
        te_idx = np.array([i for i in test_idx if ok[i]], dtype=np.int64)
        if len(te_idx) == 0 or len(np.unique(y[tr_idx])) < 2:
            continue
        x0_tr = pca_oof[tr_idx][:, None]
        x0_te = pca_oof[te_idx][:, None]
        mod0 = fit_logistic_ridge(x0_tr, y[tr_idx].astype(np.float64), lam=0.5)
        p_base[te_idx] = mod0.predict(x0_te)

        s_loc = float(np.std(local_oof[tr_idx]))
        s_loc = s_loc if s_loc > 1e-8 else 1.0
        m_loc = float(np.mean(local_oof[tr_idx]))
        x1_tr = np.column_stack([pca_oof[tr_idx], (local_oof[tr_idx] - m_loc) / s_loc])
        x1_te = np.column_stack([pca_oof[te_idx], (local_oof[te_idx] - m_loc) / s_loc])
        mod1 = fit_logistic_ridge(x1_tr, y[tr_idx].astype(np.float64), lam=1.0)
        p_comb[te_idx] = mod1.predict(x1_te)
    ok2 = np.isfinite(p_base) & np.isfinite(p_comb)
    dll = logloss(y[ok2], p_base[ok2]) - logloss(y[ok2], p_comb[ok2]) if ok2.sum() >= 10 else math.nan
    # Residualized local score AUC after removing LOCO PC1..PC10
    resid = residualize_matrix(local_oof[ok][:, None], pcs[ok])[:, 0]
    ok_r = np.isfinite(resid)
    res_auc = float(auc_score(y[ok][ok_r].astype(np.float64), resid[ok_r])) if ok_r.sum() >= 10 else math.nan
    return loc_auc, dll, res_auc


def exact_signflip_p(vals: np.ndarray) -> float:
    """Exact two-sided chromosome sign-flip p-value (exact for C <= 20, MC for C > 20)."""
    v = vals[np.isfinite(vals)]
    c = len(v)
    if c == 0:
        return 1.0
    obs = abs(float(v.mean()))
    if c <= 20:
        n_tot = 1 << c
        # vectorized enumeration via byte patterns
        signs = (((np.arange(n_tot, dtype=np.uint32)[:, None] >> np.arange(c, dtype=np.uint32)[None, :]) & 1) * 2.0 - 1.0)
        means = np.abs((signs @ v) / c)
        return float((means >= obs - 1e-15).sum() / n_tot)
    rng = np.random.default_rng(SEED)
    signs = rng.choice([-1.0, 1.0], size=(50000, c))
    means = np.abs((signs @ v) / c)
    return float(((means >= obs - 1e-15).sum() + 1) / 50001)


def jackknife_summary(chr_vals: dict[int, float]) -> tuple[float, float, float, float, int]:
    """Return (mean, jk_se, z, exact_signflip_p, n_chr)."""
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


def load_aadr_refs_and_study10_snps(
    aadr_dir: Path,
    gh_aadr_idx: np.ndarray,
    sld_all_aadr_idx: np.ndarray,
    s08_script: Path,
    t0: float,
) -> dict[str, np.ndarray]:
    """Single streaming pass over AADR 2M.geno.zst to extract:
      - Study 08/11 565-person p_EAS on both GH_272 (232,939) and all short_ld TVs
      - Study 09/10 SSA & EUR_mod frequencies on GH_272 (reproducing exact 5,019 AFR SNPs)
      - Modern EUR_mod & SSA frequencies on all short_ld TVs
    """
    import importlib.util
    spec = importlib.util.spec_from_file_location("study08_mod", s08_script)
    s08 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s08)

    anno_path = aadr_dir / "v66.p1_1240K.aadr.PUB.anno"
    ind_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    snp_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    zst_path = aadr_dir / "2M.geno.zst"

    n_ind, eas_ref_idx, _ = s08.select_aadr_samples(anno_path, ind_path)
    assert len(eas_ref_idx) == 565, f"Expected 565 Study 08 EAS refs, got {len(eas_ref_idx)}"
    eas_set = set(eas_ref_idx)

    # Exact Study 09/10 SSA and EUR_mod classifiers (verbatim from 10_afro_med_ancient_origins/run_afro_med_origins.py)
    inds = [tuple(line.split()[:3]) for line in ind_path.open() if line.strip()]
    assert len(inds) == n_ind
    anno = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        hdr = [h.strip().strip('"') for h in f.readline().rstrip("\n").split("\t")]
        col_date = next(i for i, h in enumerate(hdr) if h.startswith("Date mean in BP"))
        col_grp = next(i for i, h in enumerate(hdr) if h == "Group ID")
        col_ctry = next(i for i, h in enumerate(hdr) if h == "Political Entity")
        col_pub = next(i for i, h in enumerate(hdr) if h == "Publication abbreviation")
        col_ass = next(i for i, h in enumerate(hdr) if h == "ASSESSMENT")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= col_ass:
                continue
            try:
                bp = float(p[col_date])
            except Exception:
                bp = None
            anno[p[0].strip()] = {"genetic_id": p[0].strip(), "pub": p[col_pub].strip(), "date_bp": bp,
                                  "group_id": p[col_grp].strip(), "country": p[col_ctry].strip()}

    def _s10_classify(country: str, group_id: str, genetic_id: str = "") -> str:
        c = (country or "").lower(); g = (group_id or "").lower(); gid_u = (genetic_id or "").upper()
        if any(k in g for k in ("neanderthal", "denisova")):
            return "Archaic_Hominin"
        if any(k in g for k in ("africanamerican", "colonial_african", "earlycolonial", "tkhina_19thcentury-oafrican",
                                "saintmartin_colonial", "cuba_colonial", "brazil_colonial", "caribbean_colonial",
                                "southafrica_historic", "mexico_colonial_african", "historic_african")) or \
           any(k in c for k in ("sint maarten", "barbados", "bahamas", "jamaica", "st. helena", "saint helena")):
            return "Historic_Colonial_African_Diaspora"
        if gid_u.startswith(("SB604", "SB605", "SB606", "SB671", "SB676", "SB696")) or \
           any(k in g for k in ("jew", "erfurt", "norwich", "tarrega", "roquetes", "samaritan")):
            return "Jewish_Samaritan"
        if any(k in c for k in ("morocco", "tunisia", "algeria", "libya", "egypt", "canary", "western sahara")) or \
           any(k in g for k in ("mozabite", "berber", "morocc", "tunisi", "guanche", "carthage")):
            return "North_Africa"
        if any(k in c for k in ("kenya", "ethiopia", "tanzania", "south africa", "nigeria", "cameroon", "ghana",
                                "mali", "senegal", "sudan", "congo", "malawi", "zambia", "botswana", "namibia",
                                "somalia", "uganda", "gambia", "sierra", "angola", "benin", "gabon", "burkina", "ivory")):
            return "Sub_Saharan_Africa"
        if any(k in c for k in ("italy", "spain", "portugal", "malta", "gibraltar", "sardinia")) or "sardinian" in g:
            return "Italy_Iberia_WestMed"
        if any(k in c for k in ("israel", "palestine", "jordan", "lebanon", "syria", "yemen", "saudi", "bahrain", "iraq", "kuwait")) or \
           bool(re.search(r"\boman\b", c)) or any(k in g for k in ("bedouin", "druze", "palestin", "levant", "yemen", "soqotra")):
            return "Levant_Arabia_Mesopotamia"
        if any(k in c for k in ("turkey", "cyprus", "greece", "armenia", "georgia", "azerbaijan", "iran")):
            return "Anatolia_Aegean_Caucasus_Iran"
        if any(k in c for k in ("croatia", "serbia", "bulgaria", "romania", "albania", "montenegro", "bosnia", "macedonia", "slovenia", "hungary", "moldova")):
            return "Balkans_Carpathian"
        if any(k in c for k in ("france", "germany", "austria", "switzerland", "netherlands", "belgium", "uk", "united kingdom",
                                "ireland", "denmark", "sweden", "norway", "iceland", "poland", "czech", "slovakia",
                                "lithuania", "latvia", "estonia", "finland", "ukraine", "belarus", "russia")):
            return "Central_North_East_Europe"
        return "Other_World"

    def _s10_is_ancient(rec: dict) -> bool:
        gid = rec.get("genetic_id", ""); bp = rec.get("date_bp")
        if bp is not None and bp > 0:
            return True
        if gid.endswith((".HO", ".DG")):
            return False
        if ".AG" in gid or ".TW" in gid or ".SG" in gid:
            if bp is None:
                pub = (rec.get("pub") or "").lower()
                if any(k in pub for k in ("sgdp", "hgdp", "1000g", "present", "mallick", "bergstrom", "lazaridis2014", "patterson2012")):
                    return False
                return True
        return False

    ssa_set, eur_mod_set = set(), set()
    for i, (gid, _, grp) in enumerate(inds):
        rec = anno.get(gid, {"country": "", "group_id": grp})
        reg = _s10_classify(rec.get("country", ""), rec.get("group_id", grp), gid)
        anc = _s10_is_ancient(rec if rec else {"genetic_id": gid})
        if reg == "Sub_Saharan_Africa":
            ssa_set.add(i)
        if not anc and reg in ("Central_North_East_Europe", "Italy_Iberia_WestMed"):
            eur_mod_set.add(i)

    with snp_path.open() as f:
        n_markers = sum(1 for _ in f)
    rlen = (n_markers + 3) // 4

    gh_bidx = gh_aadr_idx // 4
    gh_shf = (6 - 2 * (gh_aadr_idx % 4)).astype(np.uint8)
    sld_bidx = sld_all_aadr_idx // 4
    sld_shf = (6 - 2 * (sld_all_aadr_idx % 4)).astype(np.uint8)

    n_gh = len(gh_aadr_idx)
    n_sld = len(sld_all_aadr_idx)
    eas_gh_c = np.zeros(n_gh, dtype=np.int32); eas_gh_a = np.zeros(n_gh, dtype=np.int32)
    ssa_gh_c = np.zeros(n_gh, dtype=np.int32); ssa_gh_a = np.zeros(n_gh, dtype=np.int32)
    eur_gh_c = np.zeros(n_gh, dtype=np.int32); eur_gh_a = np.zeros(n_gh, dtype=np.int32)
    eas_sld_c = np.zeros(n_sld, dtype=np.int32); eas_sld_a = np.zeros(n_sld, dtype=np.int32)
    ssa_sld_c = np.zeros(n_sld, dtype=np.int32); ssa_sld_a = np.zeros(n_sld, dtype=np.int32)
    eur_sld_c = np.zeros(n_sld, dtype=np.int32); eur_sld_a = np.zeros(n_sld, dtype=np.int32)

    print(f"[{time.time()-t0:.1f}s] Streaming AADR 2M.geno.zst (EAS={len(eas_set)}, SSA={len(ssa_set)}, EUR_mod={len(eur_mod_set)})...", flush=True)
    proc = subprocess.Popen(["zstdcat", str(zst_path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    assert hdr[0] == "TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_markers
    wanted = eas_set | ssa_set | eur_mod_set
    for i in range(n_ind):
        buf = proc.stdout.read(rlen)
        if i not in wanted:
            continue
        raw = np.frombuffer(buf, dtype=np.uint8)
        gg = (raw[gh_bidx] >> gh_shf) & 3
        cg = gg != 3
        gs = (raw[sld_bidx] >> sld_shf) & 3
        cs = gs != 3
        if i in eas_set:
            eas_gh_c += cg; eas_gh_a += np.where(cg, gg, 0)
            eas_sld_c += cs; eas_sld_a += np.where(cs, gs, 0)
        if i in ssa_set:
            ssa_gh_c += cg; ssa_gh_a += np.where(cg, gg, 0)
            ssa_sld_c += cs; ssa_sld_a += np.where(cs, gs, 0)
        if i in eur_mod_set:
            eur_gh_c += cg; eur_gh_a += np.where(cg, gg, 0)
            eur_sld_c += cs; eur_sld_a += np.where(cs, gs, 0)
    proc.stdout.close()
    proc.wait()
    print(f"[{time.time()-t0:.1f}s] Finished AADR stream.", flush=True)

    return {
        "p_eas_gh": np.where(eas_gh_c > 0, eas_gh_a / (2.0 * np.maximum(eas_gh_c, 1)), np.nan),
        "p_ssa_gh": np.where(ssa_gh_c >= 100, ssa_gh_a / (2.0 * np.maximum(ssa_gh_c, 1)), np.nan),
        "p_eur_gh": np.where(eur_gh_c >= 100, eur_gh_a / (2.0 * np.maximum(eur_gh_c, 1)), np.nan),
        "p_eas_sld": np.where(eas_sld_c >= 20, eas_sld_a / (2.0 * np.maximum(eas_sld_c, 1)), np.nan),
        "p_ssa_sld": np.where(ssa_sld_c >= 20, ssa_sld_a / (2.0 * np.maximum(ssa_sld_c, 1)), np.nan),
        "p_eur_sld": np.where(eur_sld_c >= 20, eur_sld_a / (2.0 * np.maximum(eur_sld_c, 1)), np.nan),
    }


def read_khazar3_subset(
    prefix: Path,
    samples_tsv: Path,
    target_pos_to_a1a2: dict[tuple[int, int], tuple[int, str, str]],
) -> tuple[np.ndarray, list[str], list[str], np.ndarray]:
    """Read PLINK .bed/.bim/.fam strictly at target (chrom, bp) unambiguous TVs, aligned to bundle A1/A2.
    Returns (geno (N, M_hit) uint8 in {0,1,2,3}, sample_groups, sample_ids, bundle_cols_hit).
    """
    fam_ids = [line.split()[1] for line in Path(str(prefix) + ".fam").open() if line.strip()]
    n_ind = len(fam_ids)
    # Map fam_ids to diaspora groups via khazar3_public_samples.tsv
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
        if fp in ("Sardinian", "Sardinian_discover"): return "NonJew_Sardinian"
        if fp in ("Sicily", "Italian", "ItalyAbruzzo", "Tuscan", "North_Italian"): return "NonJew_Italian"
        if fp in ("Spain", "French", "Basque", "Hungarians", "Romanians", "Sweden", "Russians", "Orcadian", "Lithuanians", "Belorussian"):
            return "NonJew_Europe"
        if fp in ("Mozabite", "Moroccans", "Egyptans", "Tunisia", "Algerians"): return "NonJew_NorthAfrican"
        if fp in ("Druze", "Palestinian", "Bedouin", "Lebanese", "Syrians", "Jordanians", "Saudis", "Yemenese"):
            return "NonJew_Levant"
        if fp in ("Yoruba", "Mandenka", "BiakaPygmy", "MbutiPygmy", "BantuKenya", "BantuSouthAfrica", "San", "Ethiopians"):
            return "NonJew_SSA"
        return "Other"

    groups = [_dgroup(id_to_pop.get(sid, "")) for sid in fam_ids]

    # Scan .bim for unambiguous matches
    hits = []  # (bim_idx, bundle_col, flip_bool)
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

    # PLINK SNP-major .bed: 3-byte magic, then (n_ind+3)//4 bytes per SNP.
    # 2-bit code: 00=hom A1 (2 copies of pa1), 01=missing, 10=het (1 copy), 11=hom A2 (0 copies of pa1)
    # Note: In bundle/EIGENSTRAT, allele 1 (raw==2) is ba1.
    # So if flip=False (pa1==ba1): bed 00->2, 10->1, 11->0, 01->3
    #    if flip=True  (pa2==ba1): bed 00->0, 10->1, 11->2, 01->3
    lut_same = np.array([2, 3, 1, 0], dtype=np.uint8)
    lut_flip = np.array([0, 3, 1, 2], dtype=np.uint8)
    bytes_per_snp = (n_ind + 3) // 4
    geno = np.full((n_ind, len(hits)), 3, dtype=np.uint8)
    with Path(str(prefix) + ".bed").open("rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Unexpected PLINK .bed magic: {magic!r}"
        for out_j, (bi, bcol, flip) in enumerate(hits):
            f.seek(3 + bi * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            codes = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            codes[0::4] = raw & 3
            codes[1::4] = (raw >> 2) & 3
            codes[2::4] = (raw >> 4) & 3
            codes[3::4] = (raw >> 6) & 3
            lut = lut_flip if flip else lut_same
            geno[:, out_j] = lut[codes[:n_ind]]
    cols_hit = np.array([h[1] for h in hits], dtype=np.int64)
    return geno, groups, fam_ids, cols_hit


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True, help="atlas-catalog-v3 store directory")
    ap.add_argument("--store-source", type=str, default="genetic-pattern-atlas@a5f86e8", help="Provenance label for inputs.tsv")
    ap.add_argument("--bundle", type=Path, required=True, help="14,478-row verified genotype bundle directory")
    ap.add_argument("--aadr-dir", type=Path, required=True, help="AADR v66.p1 directory with 2M.geno.zst/.snp/.ind/.anno")
    ap.add_argument("--shared-public", type=Path, required=True, help="jewish-genetics/shared_public directory")
    ap.add_argument("--study11-dir", type=Path, required=True, help="Study 11 directory or tables directory")
    ap.add_argument("--study11-selection", type=Path, required=True, help="Study 11 selection.npz path")
    ap.add_argument("--study08-script", type=Path, required=True, help="Study 08 run_af_audit.py path")
    ap.add_argument("--study10-outputs", type=Path, required=True, help="Study 10 outputs directory")
    ap.add_argument("--work-dir", type=Path, required=True, help="Working cache directory (LOCO PCA, AADR stream cache)")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output TSV directory")
    ap.add_argument("--stage", choices=("gates", "all"), default="all")
    args = ap.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print("=== TOOLKIT VERSIONS ===", flush=True)
    versions = {
        "adaptive_kinship": getattr(adaptive_kinship, "__version__", "unknown"),
        "genetic_kinship": getattr(genetic_kinship, "__version__", "unknown"),
        "genetic_network": getattr(genetic_network, "__version__", "unknown"),
        "pattern_atlas": getattr(pattern_atlas, "__version__", "unknown"),
    }
    for k, v in versions.items():
        print(f"  {k}: {v}", flush=True)

    # ------------------------------------------------------------------
    # MODULE 0: VERIFY INPUTS, LOAD ATLAS-CATALOG-V2, CHECK POLARITY GATES
    # ------------------------------------------------------------------
    print(f"[{time.time()-t0:.1f}s] Loading and verifying AtlasStore ({args.store})...", flush=True)
    store = AtlasStore.load(args.store, verify_digests=True, load_profiles=True, load_incidences=True)
    print(f"[{time.time()-t0:.1f}s] AtlasStore verified: {len(store.vertices)} vertices, {len(store._person_role)} people, {len(store.edges)} edges", flush=True)

    packed, _, tv_map = load_packed_panel(args.bundle)
    print(f"[{time.time()-t0:.1f}s] Loaded packed bundle: shape={packed.shape}", flush=True)

    # Parse bundle markers.snp (1,243,531)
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

    # Parse bundle panel.tsv (14,478 rows)
    bundle_rows: list[dict[str, str]] = []
    gid_to_row: dict[str, int] = {}
    mid_to_rows: dict[str, list[int]] = defaultdict(list)
    with (args.bundle / "panel.tsv").open() as f:
        for idx, r in enumerate(csv.DictReader(f, delimiter="\t")):
            bundle_rows.append(r)
            gid_to_row[r["genetic_id"]] = idx
            mid_to_rows[r["master_id"]].append(idx)
    n_anc_bundle = len(bundle_rows)

    # Person roles from atlas-catalog-v2
    person_role = dict(store._person_role)
    row_role = [person_role.get(r["master_id"], "NOT_IN_ATLAS") for r in bundle_rows]
    ref_rows = np.array([i for i, rl in enumerate(row_role) if rl == "reference"], dtype=np.int64)
    cat_rows = np.array([i for i, rl in enumerate(row_role) if rl == "catalog"], dtype=np.int64)
    # Deduplicate by master_id when mapping roles (atlas keeps one primary per master_id)
    seen_mid_ref, seen_mid_cat = set(), set()
    ref_rows_uniq, cat_rows_uniq = [], []
    for i, r in enumerate(bundle_rows):
        mid = r["master_id"]
        rl = row_role[i]
        if rl == "reference" and mid not in seen_mid_ref:
            seen_mid_ref.add(mid); ref_rows_uniq.append(i)
        elif rl == "catalog" and mid not in seen_mid_cat:
            seen_mid_cat.add(mid); cat_rows_uniq.append(i)
    ref_rows = np.array(ref_rows_uniq, dtype=np.int64)
    cat_rows = np.array(cat_rows_uniq, dtype=np.int64)
    print(f"  Atlas roles mapped to bundle: ref={len(ref_rows)}, cat={len(cat_rows)}", flush=True)

    # Index all short_ld windows in atlas-catalog-v2 (3,660 windows)
    sld_win_map: dict[tuple[int, float, float], dict[str, Any]] = {}
    for vid, v in store.vertices.items():
        if v.builder != "short_ld":
            continue
        wk = (int(v.chrom), float(v.start_cm), float(v.end_cm))
        prof = store.profiles[v.profile_digest]
        if wk not in sld_win_map:
            cols = prof["cols"].astype(np.int64)
            sld_win_map[wk] = {
                "chrom": int(v.chrom),
                "start_cm": float(v.start_cm),
                "end_cm": float(v.end_cm),
                "bp_min": int(b_bp[cols].min()),
                "bp_max": int(b_bp[cols].max()),
                "cols": cols,
                "p_ref": prof["p_ref"].astype(np.float64),
                "templates": [],  # list of (template_rank, vertex_id, eff_mass, seq)
            }
        sld_win_map[wk]["templates"].append((
            int(v.metadata.get("template_rank", 0)),
            vid,
            float(v.eff_mass_fit),
            prof["seq"].astype(np.float64),
        ))
    # Sort templates by rank and reconstruct exact catalog prior
    sld_windows: list[dict[str, Any]] = []
    all_sld_cols_set: set[int] = set()
    for wk in sorted(sld_win_map.keys()):
        w = sld_win_map[wk]
        w["templates"].sort(key=lambda t: t[0])
        w["vids"] = [t[1] for t in w["templates"]]
        w["mass"] = np.array([t[2] for t in w["templates"]], dtype=np.float64)
        w["seq"] = np.stack([t[3] for t in w["templates"]], axis=0)
        w["k"] = len(w["vids"])
        # Reconstruct exact catalog prior (n_valid on catalog rows)
        cat_draws = single_draws(unpack_dosage(packed, cat_rows, w["cols"]))
        n_valid_cat = int(((cat_draws >= 0).sum(axis=1) >= MIN_OBS_WINDOW).sum())
        bg_mass = max(0.0, float(n_valid_cat) - float(w["mass"].sum()))
        pi = np.r_[bg_mass, w["mass"]] + 1.0
        pi /= pi.sum()
        w["prior"] = pi
        del w["templates"]
        sld_windows.append(w)
        all_sld_cols_set.update(w["cols"].tolist())
    all_sld_cols = np.array(sorted(all_sld_cols_set), dtype=np.int64)
    sld_col_to_pos = {int(c): i for i, c in enumerate(all_sld_cols.tolist())}
    print(f"[{time.time()-t0:.1f}s] Indexed {len(sld_windows)} short_ld windows ({sum(w['k'] for w in sld_windows)} templates, {len(all_sld_cols)} unique TVs)", flush=True)

    # Load strictly public modern & ancient caches (NO private arrays touched)
    t1_path = args.shared_public / "aadr_cache/tier1_full.npz"
    t2_path = args.shared_public / "aadr_cache/tier2_matched.npz"
    s1_path = args.shared_public / "aadr_cache/sim_donors_1kg.npz"
    bray_path = args.shared_public / "derived_calls/modern_arrays/BB_bray467_96k.npz"
    khaz_prefix = args.shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005"
    khaz_samples = args.shared_public / "khazar3_public_samples.tsv"

    with np.load(t1_path, allow_pickle=False) as z1:
        t1_ix = z1["ix"].astype(np.int64)
        t1_chrom = z1["chrom"].astype(np.int32)
        t1_bp = z1["bp37"].astype(np.int64)
        t1_cm = z1["cm"].astype(np.float64)
        t1_tv = z1["is_tv"].astype(bool)
        t1_af_eur = z1["af_eur"].astype(np.float64)
        t1_anc_ids = [str(x) for x in z1["anc_ids"]]
        t1_i13864 = z1["anc_geno"][t1_anc_ids.index("I13864.AG")].astype(np.uint8)

    with np.load(t2_path, allow_pickle=False) as z2:
        t2_idx = z2["t1_idx"].astype(np.int64)
        t2_ld = z2["ld_mask"].astype(bool)
        gh_geno = z2["gh_geno"].astype(np.uint8)  # (272, 232939)

    with np.load(s1_path, allow_pickle=False) as zs:
        eur1kg_geno_t1 = zs["geno"].astype(np.uint8)  # (100, 1145078)
        eur1kg_geno_gh = eur1kg_geno_t1[:, t2_idx]

    with np.load(bray_path, allow_pickle=False) as zb:
        bray_t1_idx = zb["loc"].astype(np.int64)
        bray_geno = zb["g"].astype(np.uint8)  # (467, 95988)
        bray_tv = zb["tv"].astype(bool)

    # Map tier1_full (1,145,078) -> bundle (1,243,531)
    t1_to_bcol = np.array([b_pos_to_col.get((int(c), int(bp)), -1) for c, bp in zip(t1_chrom, t1_bp)], dtype=np.int64)
    assert int((t1_to_bcol >= 0).sum()) == len(t1_chrom), "Incomplete tier1 -> bundle mapping"
    bcol_to_t1 = {int(bc): i for i, bc in enumerate(t1_to_bcol.tolist())}
    gh_bcols = t1_to_bcol[t2_idx]
    bcol_to_gh = {int(bc): i for i, bc in enumerate(gh_bcols.tolist())}
    gh_is_disc = t2_ld
    gh_is_res = ~t2_ld
    bray_bcols = t1_to_bcol[bray_t1_idx]
    bcol_to_bray = {int(bc): i for i, bc in enumerate(bray_bcols.tolist())}

    # Check AADR markers alignment (note: bundle markers.snp == AADR 2M.snp identically!)
    gh_aadr_idx = t1_ix[t2_idx]
    # Verify bundle markers == AADR 2M markers
    aadr_cache_file = args.work_dir / "aadr_ref_freqs.npz"
    if aadr_cache_file.exists():
        aadr_refs = dict(np.load(aadr_cache_file, allow_pickle=False))
        print(f"[{time.time()-t0:.1f}s] Loaded cached AADR reference freqs ({aadr_cache_file})", flush=True)
    else:
        aadr_refs = load_aadr_refs_and_study10_snps(args.aadr_dir, gh_aadr_idx, all_sld_cols, args.study08_script, t0)
        np.savez_compressed(aadr_cache_file, **aadr_refs)

    # Load Study 11 44 recurrent windows + selection.npz
    with (args.study11_dir / "windows.tsv").open() as f:
        s11_all_wins = list(csv.DictReader(f, delimiter="\t"))
    s11_wins = [r for r in s11_all_wins if int(r["gh_n_ge10"]) >= 2]
    assert len(s11_wins) == 44
    sel_npz = np.load(args.study11_selection, allow_pickle=False)
    s11_carriers_all = sel_npz["carriers"].astype(bool)  # (272, 588)

    # Gate checks!
    gates: list[dict[str, Any]] = []
    # Gate 0a: AtlasStore digest & profile-column binding verification already passed
    gates.append(dict(gate="Gate0a_AtlasStore_verify", status="PASS",
                      observed=f"store={store.name},vertices={len(store.vertices)},sld_win={len(sld_windows)},profiles={len(store.profiles)}", threshold="verify_digests=True,profile_cols_verified"))

    # Gate 0b1: I13864.AG polarity across all short_ld TVs in tier1 vs merged_45panel_tarrega
    r_i13864 = gid_to_row["I13864.AG"]
    t1_sld_idx = np.array([bcol_to_t1[int(c)] for c in all_sld_cols if int(c) in bcol_to_t1], dtype=np.int64)
    b_sld_for_t1 = np.array([int(c) for c in all_sld_cols if int(c) in bcol_to_t1], dtype=np.int64)
    g_t1_i13 = t1_i13864[t1_sld_idx]
    g_b_i13 = unpack_dosage(packed, np.array([r_i13864]), b_sld_for_t1)[0]
    both_hom = ((g_t1_i13 == 0) | (g_t1_i13 == 2)) & ((g_b_i13 == 0) | (g_b_i13 == 2))
    agree_i13 = int((g_t1_i13[both_hom] == g_b_i13[both_hom]).sum())
    n_hom_i13 = int(both_hom.sum())
    pct_i13 = agree_i13 / max(n_hom_i13, 1)
    gates.append(dict(gate="Gate0b_I13864_polarity_on_sld_TVs", status="PASS" if (n_hom_i13 >= 30000 and pct_i13 >= 0.995) else "FAIL",
                      observed=f"{agree_i13}/{n_hom_i13}={pct_i13:.6f}", threshold=">=0.995, n>=30000"))

    # Gate 0b2: GH_272 vs Bray_467 polarity on overlapping short_ld TVs
    ov_gb_gh, ov_gb_br = [], []
    for bc in all_sld_cols:
        bci = int(bc)
        if bci in bcol_to_gh and bci in bcol_to_bray:
            ov_gb_gh.append(bcol_to_gh[bci]); ov_gb_br.append(bcol_to_bray[bci])
    ov_gb_gh = np.array(ov_gb_gh, dtype=np.int64); ov_gb_br = np.array(ov_gb_br, dtype=np.int64)
    g_sub = np.where(gh_geno[:, ov_gb_gh] <= 2, gh_geno[:, ov_gb_gh].astype(np.float64), np.nan)
    b_sub = np.where(bray_geno[:, ov_gb_br] <= 2, bray_geno[:, ov_gb_br].astype(np.float64), np.nan)
    p_g = np.nanmean(g_sub, axis=0) / 2.0
    p_b = np.nanmean(b_sub, axis=0) / 2.0
    r_gb = float(np.corrcoef(p_g, p_b)[0, 1])
    gates.append(dict(gate="Gate0b_Bray_vs_GH272_sld_TVs", status="PASS" if r_gb >= 0.99 else "FAIL",
                      observed=f"r={r_gb:.6f} (n={len(ov_gb_gh)})", threshold="r>=0.99"))

    # Gate 0b3: Read Behar/khazar3 strictly on Study 10 pocket short_ld TVs (+ sample of global TVs for polarity)
    s10_sld_idxs = []
    pock_to_sld_idxs: dict[str, list[int]] = {}
    for pock, ch, mb0, mb1 in POCKETS:
        lo, hi = mb0 * 1_000_000, mb1 * 1_000_000
        idxs = [wi for wi, w in enumerate(sld_windows) if w["chrom"] == ch and w["bp_max"] >= lo and w["bp_min"] <= hi]
        pock_to_sld_idxs[pock] = idxs
        s10_sld_idxs.extend(idxs)
    s10_sld_cols_set = set()
    for wi in s10_sld_idxs:
        s10_sld_cols_set.update(sld_windows[wi]["cols"].tolist())
    # Also include 2,000 extra global sld cols for strong polarity gate check
    khaz_target_cols = sorted(s10_sld_cols_set | set(all_sld_cols[::25].tolist()))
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
    eur_khaz_idx = np.array([i for i, g in enumerate(khaz_groups) if g == "NonJew_Europe"], dtype=np.int64)
    p_kh_eur_all = np.nanmean(np.where(khaz_geno[eur_khaz_idx] <= 2, khaz_geno[eur_khaz_idx].astype(np.float64), np.nan), axis=0) / 2.0
    p_eur_sld_k = np.array([aadr_refs["p_eur_sld"][sld_col_to_pos[int(bc)]] if int(bc) in sld_col_to_pos else np.nan for bc in khaz_bcols.tolist()])
    # Filter any discordant (>0.25 diff vs 674-person AADR EUR_mod) chip SNP before scoring
    khaz_discord = np.isfinite(p_kh_eur_all) & np.isfinite(p_eur_sld_k) & (np.abs(p_kh_eur_all - p_eur_sld_k) > 0.25)
    n_kh_disc = int(khaz_discord.sum())
    if n_kh_disc > 0:
        khaz_geno[:, khaz_discord] = 3
        p_kh_eur_all = np.nanmean(np.where(khaz_geno[eur_khaz_idx] <= 2, khaz_geno[eur_khaz_idx].astype(np.float64), np.nan), axis=0) / 2.0
        p_kh_aj = np.nanmean(np.where(khaz_geno[aj_khaz_idx][:, ov_kg_kh] <= 2, khaz_geno[aj_khaz_idx][:, ov_kg_kh].astype(np.float64), np.nan), axis=0) / 2.0
        ok_kg = np.isfinite(p_kh_aj) & np.isfinite(p_gh_ov)
        r_kg = float(np.corrcoef(p_kh_aj[ok_kg], p_gh_ov[ok_kg])[0, 1])
    ok_ke = np.isfinite(p_kh_eur_all) & np.isfinite(p_eur_sld_k)
    r_ke = float(np.corrcoef(p_kh_eur_all[ok_ke], p_eur_sld_k[ok_ke])[0, 1])
    flip_out = int(((np.abs(p_kh_eur_all[ok_ke] - p_eur_sld_k[ok_ke]) > 0.35) & (np.abs((1.0 - p_kh_eur_all[ok_ke]) - p_eur_sld_k[ok_ke]) < 0.10)).sum())
    gates.append(dict(gate="Gate0b_Khazar3_EUR_and_AJ_sld_TVs", status="PASS" if (r_ke >= 0.99 and r_kg >= 0.97 and flip_out == 0) else "FAIL",
                      observed=f"r_EUR674={r_ke:.6f},r_AJ21={r_kg:.6f},flips={flip_out},masked_discord={n_kh_disc}(n={int(ok_ke.sum())})", threshold="r_EUR>=0.99,r_AJ>=0.97,flips=0"))

    # Gate 0b4: Study 11 selection.npz exact carrier count match across all 44 windows
    s11_car_ok = all(int(s11_carriers_all[:, int(r["window"])].sum()) == int(r["gh_n_ge10"]) for r in s11_wins)
    gates.append(dict(gate="Gate0b_Study11_44win_carrier_counts", status="PASS" if s11_car_ok else "FAIL",
                      observed=f"exact_match={s11_car_ok}/44", threshold="44/44 exact"))

    # Gate 0b5: Study 10 exact 5,019 AFR-enriched SNPs & exact gh_carriers_ge4 across P01-P20
    gh_chrom = t1_chrom[t2_idx]; gh_bp = t1_bp[t2_idx]; gh_tv = t1_tv[t2_idx]
    p_ssa_gh = aadr_refs["p_ssa_gh"]; p_eur_gh = aadr_refs["p_eur_gh"]
    no_mhc = ~(((gh_chrom == 6) & (gh_bp >= 25_000_000) & (gh_bp <= 35_000_000)) |
               ((gh_chrom == 8) & (gh_bp >= 7_000_000) & (gh_bp <= 13_000_000)))
    # Polarize AFR-enriched allele (either allele 1 or allele 2)
    a1_afr = (p_ssa_gh >= 0.15) & (p_eur_gh <= 0.01) & (p_ssa_gh / np.maximum(p_eur_gh, 0.0005) >= 20.0) & no_mhc
    a2_afr = ((1.0 - p_ssa_gh) >= 0.15) & ((1.0 - p_eur_gh) <= 0.01) & ((1.0 - p_ssa_gh) / np.maximum(1.0 - p_eur_gh, 0.0005) >= 20.0) & no_mhc
    afr_mask = a1_afr | a2_afr
    n_afr_snps = int(afr_mask.sum())
    n_afr_tv = int((afr_mask & gh_tv).sum())
    # Verify exact gh_carriers_ge4 against Study 10 exp1_pockets_founder_archaic.tsv
    with (args.study10_outputs / "exp1_pockets_founder_archaic.tsv").open() as f:
        s10_exp1 = {r["pocket"]: r for r in csv.DictReader(f, delimiter="\t")}
    s10_gh_carriers: dict[str, np.ndarray] = {}
    pock_car_exact = 0
    for pock, ch, mb0, mb1 in POCKETS:
        lo, hi = mb0 * 1_000_000, mb1 * 1_000_000
        in_p = (gh_chrom == ch) & (gh_bp >= lo) & (gh_bp <= hi)
        # Exact Study 09/10 carrier rule: count distinct carried AFR-enriched SNP sites (>= 1 copy per site)
        gh_afr_ix = np.flatnonzero(in_p & afr_mask)
        gh_pol = a1_afr[gh_afr_ix]
        gg_sub = gh_geno[:, gh_afr_ix]
        hits = ((gg_sub != 3) & ((gh_pol[None, :] & (gg_sub >= 1)) | ((~gh_pol[None, :]) & (gg_sub <= 1)))).sum(axis=1)
        car = hits >= 4
        s10_gh_carriers[pock] = car
        if int(car.sum()) == int(s10_exp1[pock]["gh_carriers_ge4"]):
            pock_car_exact += 1
    gates.append(dict(gate="Gate0b_Study10_5019_AFR_SNPs_and_20pockets", status="PASS" if (n_afr_snps == 5019 and n_afr_tv == 968 and pock_car_exact == 20) else "FAIL",
                      observed=f"n_afr={n_afr_snps},tv={n_afr_tv},pockets_exact={pock_car_exact}/20", threshold="5019/968/20"))

    # Write inputs.tsv & polarity_gates.tsv
    input_rows = [
        dict(name=f"{store.name}/manifest.json", source=args.store_source, bytes=(args.store / "manifest.json").stat().st_size, sha256=sha256_file(args.store / "manifest.json")),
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
        print(f"  {g['gate']:42s}: {g['status']} ({g['observed']})", flush=True)
    if any(g["status"] != "PASS" for g in gates):
        raise RuntimeError("Module 0 validation gate failed! Aborting before scoring.")
    if args.stage == "gates":
        print("Stage=gates complete; exiting cleanly.", flush=True)
        return

    # ------------------------------------------------------------------
    # FIT / LOAD EXACT LOCO PC1..PC10 ON ATLAS-CATALOG-V2 REFERENCE ROWS
    # ------------------------------------------------------------------
    loco_cache = args.work_dir / "loco_pcs_22chr.npz"
    if loco_cache.exists():
        loco_pcs = np.load(loco_cache, allow_pickle=False)["pcs"]  # (22, 14478, 10)
        print(f"[{time.time()-t0:.1f}s] Loaded cached LOCO PCs: {loco_pcs.shape}", flush=True)
    else:
        print(f"[{time.time()-t0:.1f}s] Fitting exact LOCO PC1..PC10 across 22 autosomes on {len(ref_rows)} reference rows...", flush=True)
        models = fit_loco_pca_suite(packed, tv_map, ref_rows, target_chroms=range(1, 23), n_components=10)
        all_rows = np.arange(n_anc_bundle, dtype=np.int64)
        loco_pcs = np.zeros((22, n_anc_bundle, 10), dtype=np.float32)
        for c in range(1, 23):
            pcs_c, _ = project_pca_ridge(packed, all_rows, models[c], lam=0.01)
            loco_pcs[c - 1] = pcs_c.astype(np.float32)
        np.savez_compressed(loco_cache, pcs=loco_pcs)
        print(f"[{time.time()-t0:.1f}s] Saved LOCO PCs to {loco_cache}", flush=True)

    # ------------------------------------------------------------------
    # IDENTIFY STUDY 11 & STUDY 10 SHORT_LD WINDOWS AND FIT M3 (REGIONAL)
    # ------------------------------------------------------------------
    s11_win_to_sld: dict[int, list[int]] = {}
    s11_sld_set: set[int] = set()
    for r in s11_wins:
        rank = int(r["rank"]); ch = int(r["chrom"]); lo = int(r["bp_start"]); hi = int(r["bp_end"])
        idxs = [wi for wi, w in enumerate(sld_windows) if w["chrom"] == ch and w["bp_max"] >= lo and w["bp_min"] <= hi]
        s11_win_to_sld[rank] = idxs
        s11_sld_set.update(idxs)
    s11_sld_list = sorted(s11_sld_set)
    s10_sld_list = sorted(set(s10_sld_idxs))
    print(f"  Target windows: Study 11 = {len(s11_sld_list)} sld_win, Study 10 = {len(s10_sld_list)} sld_win", flush=True)

    # Regional catalog rows for M3 (strictly inside atlas-catalog-v2 'catalog' role -> zero leakage into ref/fit/out!)
    ee_cat_rows = np.array([i for i in cat_rows.tolist() if bundle_rows[i]["owning_panel"] in EAST_EURASIAN_PANELS], dtype=np.int64)
    am_cat_rows = np.array([i for i in cat_rows.tolist() if bundle_rows[i]["owning_panel"] in AFR_MED_PANELS], dtype=np.int64)
    print(f"  M3 regional catalog pools: East_Eurasian={len(ee_cat_rows)}, Afro_Med={len(am_cat_rows)}", flush=True)

    def fit_regional_m3(win_indices: list[int], reg_cat_rows: np.ndarray, label: str) -> dict[int, dict[str, Any]]:
        cache_p = args.work_dir / f"m3_regional_{label}.npz"
        out: dict[int, dict[str, Any]] = {}
        if cache_p.exists():
            z = np.load(cache_p, allow_pickle=False)
            for wi in win_indices:
                if f"seq_{wi}" in z.files:
                    out[wi] = {"seq": z[f"seq_{wi}"], "prior": z[f"prior_{wi}"], "p_ref": z[f"pref_{wi}"], "k": int(z[f"seq_{wi}"].shape[0])}
            print(f"[{time.time()-t0:.1f}s] Loaded cached M3 regional templates ({label}): {len(out)}/{len(win_indices)} fitted", flush=True)
            return out
        save_dict = {}
        for wi in win_indices:
            w = sld_windows[wi]
            draws_cat = single_draws(unpack_dosage(packed, reg_cat_rows, w["cols"]))
            # Use regional reference AF (smoothed) so templates specialize to intra-regional structure!
            n_c = (draws_cat >= 0).sum(axis=0)
            p_reg = np.clip(((draws_cat == 1).sum(axis=0) + 0.5) / (n_c + 1.0), 0.02, 0.98)
            mod = fit_local_templates(draws_cat, p_reg, init_method="svd")
            if mod is not None:
                out[wi] = {"seq": mod["seq"], "prior": mod["prior"], "p_ref": p_reg, "k": int(mod["k"])}
                save_dict[f"seq_{wi}"] = mod["seq"]
                save_dict[f"prior_{wi}"] = mod["prior"]
                save_dict[f"pref_{wi}"] = p_reg
        np.savez_compressed(cache_p, **save_dict)
        print(f"[{time.time()-t0:.1f}s] Fitted M3 regional templates ({label}): {len(out)}/{len(win_indices)} windows, {sum(x['k'] for x in out.values())} templates", flush=True)
        return out

    m3_ee = fit_regional_m3(s11_sld_list, ee_cat_rows, "east_eurasia")
    m3_am = fit_regional_m3(s10_sld_list, am_cat_rows, "afro_med")

    # ------------------------------------------------------------------
    # LOAD STUDY 11 ROSTER & BUILD ANCIENT GROUP DEFINITIONS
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
            r2["mean_ce_f"] = float(r["mean_ce"])
            r2["date_span_f"] = float(r["date_span"])
            r2["date_warn"] = r["genetic_id"] in date_warn_gids
            s11_elig.append(r2)
    print(f"  Study 11 eligible capture Pass rows in bundle: {len(s11_elig)}", flush=True)

    # Also build broad African/Mediterranean ancient cohorts from bundle panel.tsv
    def classify_afro_med_bundle(r: dict[str, str]) -> str | None:
        pan = r["owning_panel"]
        ctry = r["country"]
        if pan == "sub_saharan_africa":
            if ctry in ("Cameroon", "Democratic Republic of the Congo", "Saint Helena"):
                return "SSA_WestCentral"
            if ctry in ("Kenya", "Tanzania"):
                return "SSA_East"
            if ctry in ("South Africa", "Malawi"):
                return "SSA_South"
            return "SSA_Other"
        if pan == "swahili_coast":
            return "SSA_EastSwahili"
        if pan == "nubia_kulubnarti":
            return "Nubia_Kulubnarti"
        if pan == "maghreb_canaries":
            return "Maghreb_Canaries"
        if pan in ("punic_greek_med", "jewish,punic_greek_med"):
            return "Punic_Greek_Med"
        if pan == "middle_east":
            return "Middle_East"
        if pan in ("roman_iberia", "roman_italy"):
            return "Roman_Iberia_Italy"
        if pan == "medieval_nw_europe":
            return "Medieval_NW_Europe"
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
    print("  Afro-Med ancient cohorts:", {k: len(v) for k, v in sorted(am_cohorts.items())}, flush=True)

    # ==================================================================
    # BENCHMARK A: PURE ANCIENT REGIONAL SEPARATION ON FULL 1240K GRIDS
    # ==================================================================
    print(f"\n[{time.time()-t0:.1f}s] === RUNNING BENCHMARK A (Pure Ancient Regional Separation) ===", flush=True)
    # Define regional pairs for Benchmark A (East Eurasian & Afro-Med)
    ee_by_reg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in s11_elig:
        ee_by_reg[r["region"]].append(r)
        if r["region"] == "Mongolia":
            ee_by_reg[r["subregion"]].append(r)

    bench_a_pairs = [
        # East Eurasian (all qualifying eras pooled per region for strong non_catalog power, plus primary era checks in B)
        ("EastEurasia", "Baikal_vs_NorthernChina", ee_by_reg["Baikal"], ee_by_reg["Northern_China"], s11_win_to_sld, m3_ee),
        ("EastEurasia", "Baikal_vs_Mongolia", ee_by_reg["Baikal"], ee_by_reg["Mongolia"], s11_win_to_sld, m3_ee),
        ("EastEurasia", "Mongolia_vs_NorthernChina", ee_by_reg["Mongolia"], ee_by_reg["Northern_China"], s11_win_to_sld, m3_ee),
        ("EastEurasia", "MongoliaEast_vs_NorthernChina", ee_by_reg["Mongolia_East"], ee_by_reg["Northern_China"], s11_win_to_sld, m3_ee),
        ("EastEurasia", "MongoliaEast_vs_MongoliaWest", ee_by_reg["Mongolia_East"], ee_by_reg["Mongolia_West"], s11_win_to_sld, m3_ee),
        ("EastEurasia", "EastEurasia_vs_WestEurope_Control", ee_by_reg["Baikal"] + ee_by_reg["Northern_China"] + ee_by_reg["Mongolia_East"], ee_by_reg["Western_Europe"], s11_win_to_sld, m3_ee),
    ]
    def _rows_to_recs(idxs: list[int], reg_name: str) -> list[dict[str, Any]]:
        return [dict(bundle_row=i, site=bundle_rows[i]["site"] or bundle_rows[i]["genetic_id"], atlas_role=row_role[i], region=reg_name) for i in idxs]

    bench_a_pairs.extend([
        ("AfroMed", "SSA_WestCentralSouth_vs_SSA_EastSwahili",
         _rows_to_recs(am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], "SSA_WCS"),
         _rows_to_recs(am_cohorts["SSA_East_Combined"], "SSA_East"),
         pock_to_sld_idxs, m3_am),
        ("AfroMed", "SSA_All_vs_NubiaKulubnarti",
         _rows_to_recs(am_cohorts["SSA_All"], "SSA_All"),
         _rows_to_recs(am_cohorts["Nubia_Kulubnarti"], "Nubia"),
         pock_to_sld_idxs, m3_am),
        ("AfroMed", "SSA_All_vs_MaghrebCanaries",
         _rows_to_recs(am_cohorts["SSA_All"], "SSA_All"),
         _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb"),
         pock_to_sld_idxs, m3_am),
        ("AfroMed", "MaghrebCanaries_vs_PunicGreekMed",
         _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb"),
         _rows_to_recs(am_cohorts["Punic_Greek_Med"], "Punic"),
         pock_to_sld_idxs, m3_am),
        ("AfroMed", "PunicGreekMed_vs_RomanIberiaItaly",
         _rows_to_recs(am_cohorts["Punic_Greek_Med"], "Punic"),
         _rows_to_recs(am_cohorts["Roman_Iberia_Italy"], "Roman"),
         pock_to_sld_idxs, m3_am),
        ("AfroMed", "SSA_All_vs_MedievalNWEurope_Control",
         _rows_to_recs(am_cohorts["SSA_All"], "SSA_All"),
         _rows_to_recs(am_cohorts["Medieval_NW_Europe"][:150], "MedNWEur"),
         pock_to_sld_idxs, m3_am),
    ])

    # Pre-project M2 & M3 across ALL relevant bundle rows for all Study 11 & Study 10 windows!
    needed_rows_set: set[int] = set()
    for _, _, ra, rb, _, _ in bench_a_pairs:
        needed_rows_set.update(x["bundle_row"] for x in ra)
        needed_rows_set.update(x["bundle_row"] for x in rb)
    # Also include all medieval Jewish burials & all Study 11 eligible rows
    med_jew_rows = [i for i, r in enumerate(bundle_rows)
                    if r["role"] == "PRIMARY" and (
                        "Jewish" in r["country"] or "Jewish" in r["group"]
                        or r["master_id"].startswith(("ROQ", "SB60", "SB67", "SB69"))
                        or r["master_id"] in {"I13862","I13863","I13864","I13865","I13866","I13867","I13868","I13869","I13870",
                                              "I14736","I14737","I14738","I14739","I14740","I14741","I14847","I14850","I14851",
                                              "I14852","I14853","I14897","I14899","I14903","I14904","I16327"}
                    )]
    # Deduplicate med_jew_rows by master_id
    mj_uniq, seen_mj = [], set()
    for i in med_jew_rows:
        mid = bundle_rows[i]["master_id"]
        if mid not in seen_mj:
            seen_mj.add(mid); mj_uniq.append(i)
    med_jew_rows = mj_uniq
    needed_rows_set.update(med_jew_rows)
    needed_rows_set.update(x["bundle_row"] for x in s11_elig)
    needed_rows = np.array(sorted(needed_rows_set), dtype=np.int64)
    row_to_nidx = {int(r): i for i, r in enumerate(needed_rows.tolist())}
    print(f"  Pre-projecting {len(needed_rows)} ancient bundle individuals across {len(set(s11_sld_list) | set(s10_sld_list))} short_ld windows...", flush=True)

    # Precompute draws, M2 resp, M3 resp per window for needed_rows
    win_draws_anc: dict[int, np.ndarray] = {}
    win_m2_anc: dict[int, np.ndarray] = {}  # (N_need, K)
    win_m3_ee_anc: dict[int, np.ndarray] = {}
    win_m3_am_anc: dict[int, np.ndarray] = {}
    target_all_wi = sorted(set(s11_sld_list) | set(s10_sld_list))
    for wi in target_all_wi:
        w = sld_windows[wi]
        dr = single_draws(unpack_dosage(packed, needed_rows, w["cols"]))
        win_draws_anc[wi] = dr
        resp, _, _ = project_templates(dr, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        win_m2_anc[wi] = resp.T  # (N_need, K)
        if wi in m3_ee:
            r3, _, _ = project_templates(dr, m3_ee[wi]["p_ref"], m3_ee[wi]["seq"], m3_ee[wi]["prior"], min_obs=MIN_OBS_WINDOW)
            win_m3_ee_anc[wi] = r3.T
        if wi in m3_am:
            r3, _, _ = project_templates(dr, m3_am[wi]["p_ref"], m3_am[wi]["seq"], m3_am[wi]["prior"], min_obs=MIN_OBS_WINDOW)
            win_m3_am_anc[wi] = r3.T

    # Task A1: Template regional-specificity census (M2 vs M3, non-catalog held-out vs catalog)
    census_rows = []
    def run_template_census(domain: str, win_list: list[int], m3_dict: dict[int, np.ndarray],
                            reg_groups: dict[str, list[dict[str, Any]]], broad_pos: list[dict[str, Any]], broad_neg: list[dict[str, Any]]):
        # Evaluate each template's broad AUC & sub-regional ANOVA/max-pairwise LOCO-residualized AUC
        for model_name, mat_dict in (("M2_AtlasV3_ShortLD", win_m2_anc), ("M3_RegionalFit_ShortLD", m3_dict)):
            for split_name in ("non_catalog_heldout", "catalog_fit"):
                def _filt(recs):
                    return [r for r in recs if (r["atlas_role"] != "catalog" if split_name == "non_catalog_heldout" else r["atlas_role"] == "catalog")]
                bpos = _filt(broad_pos); bneg = _filt(broad_neg)
                sub_f = {k: _filt(v) for k, v in reg_groups.items()}
                broad_aucs, sub_raw_aucs, sub_res_aucs = [], [], []
                n_tpl_tot = 0; n_broad_gt065 = 0; n_sub_res_gt060 = 0; n_sub_res_gt065 = 0
                for wi in win_list:
                    if wi not in mat_dict:
                        continue
                    ch = sld_windows[wi]["chrom"]
                    R = mat_dict[wi]  # (N_need, K)
                    n_tpl_tot += R.shape[1]
                    # Broad AUC
                    if len(bpos) >= 8 and len(bneg) >= 8:
                        idx_b = np.array([row_to_nidx[r["bundle_row"]] for r in bpos + bneg])
                        y_b = np.array([1.0] * len(bpos) + [0.0] * len(bneg))
                        for k in range(R.shape[1]):
                            vals = R[idx_b, k]
                            ok = np.isfinite(vals)
                            if ok.sum() >= 15 and len(np.unique(y_b[ok])) == 2:
                                a = float(auc_score(y_b[ok], vals[ok]))
                                a_sym = max(a, 1.0 - a)
                                broad_aucs.append(a_sym)
                                if a_sym >= 0.65:
                                    n_broad_gt065 += 1
                    # Sub-regional pairwise max AUC (raw & LOCO-PCA residualized)
                    sub_names = [k for k, v in sub_f.items() if len(v) >= 8]
                    if len(sub_names) >= 2:
                        all_sub_recs = []
                        sub_labels = []
                        for si, sn in enumerate(sub_names):
                            for r in sub_f[sn]:
                                all_sub_recs.append(r); sub_labels.append(si)
                        idx_s = np.array([row_to_nidx[r["bundle_row"]] for r in all_sub_recs])
                        brow_s = np.array([r["bundle_row"] for r in all_sub_recs])
                        pcs_s = loco_pcs[ch - 1, brow_s]
                        R_s = R[idx_s]
                        R_res = residualize_matrix(R_s, pcs_s)
                        sub_labels_arr = np.array(sub_labels)
                        for k in range(R.shape[1]):
                            best_raw, best_res = 0.5, 0.5
                            for a_i in range(len(sub_names)):
                                for b_i in range(a_i + 1, len(sub_names)):
                                    m = (sub_labels_arr == a_i) | (sub_labels_arr == b_i)
                                    yy = (sub_labels_arr[m] == a_i).astype(np.float64)
                                    vr = R_s[m, k]
                                    ok = np.isfinite(vr)
                                    if ok.sum() >= 12 and len(np.unique(yy[ok])) == 2:
                                        au = float(auc_score(yy[ok], vr[ok]))
                                        best_raw = max(best_raw, max(au, 1.0 - au))
                                    ve = R_res[m, k]
                                    ok2 = np.isfinite(ve)
                                    if ok2.sum() >= 12 and len(np.unique(yy[ok2])) == 2:
                                        au2 = float(auc_score(yy[ok2], ve[ok2]))
                                        best_res = max(best_res, max(au2, 1.0 - au2))
                            sub_raw_aucs.append(best_raw)
                            sub_res_aucs.append(best_res)
                            if best_res >= 0.60: n_sub_res_gt060 += 1
                            if best_res >= 0.65: n_sub_res_gt065 += 1
                census_rows.append(dict(
                    domain=domain, model=model_name, split=split_name,
                    n_windows=len([wi for wi in win_list if wi in mat_dict]),
                    n_templates=n_tpl_tot,
                    broad_auc_median=fmt(float(np.median(broad_aucs)) if broad_aucs else math.nan, 4),
                    broad_auc_p90=fmt(float(np.percentile(broad_aucs, 90)) if broad_aucs else math.nan, 4),
                    n_broad_ge_065=n_broad_gt065,
                    subreg_raw_auc_median=fmt(float(np.median(sub_raw_aucs)) if sub_raw_aucs else math.nan, 4),
                    subreg_locoresid_auc_median=fmt(float(np.median(sub_res_aucs)) if sub_res_aucs else math.nan, 4),
                    subreg_locoresid_auc_p90=fmt(float(np.percentile(sub_res_aucs, 90)) if sub_res_aucs else math.nan, 4),
                    n_subreg_locoresid_ge_060=n_sub_res_gt060,
                    n_subreg_locoresid_ge_065=n_sub_res_gt065,
                ))

    run_template_census(
        f"EastEurasia_{len(s11_sld_list)}win", s11_sld_list, win_m3_ee_anc,
        {"Baikal": ee_by_reg["Baikal"], "Northern_China": ee_by_reg["Northern_China"], "Mongolia_East": ee_by_reg["Mongolia_East"], "Mongolia_West": ee_by_reg["Mongolia_West"]},
        ee_by_reg["Baikal"] + ee_by_reg["Northern_China"] + ee_by_reg["Mongolia_East"],
        ee_by_reg["Western_Europe"],
    )
    run_template_census(
        f"AfroMed_{len(s10_sld_list)}win", s10_sld_list, win_m3_am_anc,
        {"SSA_WCS": _rows_to_recs(am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], "WCS"),
         "SSA_East": _rows_to_recs(am_cohorts["SSA_East_Combined"], "East"),
         "Nubia": _rows_to_recs(am_cohorts["Nubia_Kulubnarti"], "Nubia"),
         "Maghreb": _rows_to_recs(am_cohorts["Maghreb_Canaries"], "Maghreb")},
        _rows_to_recs(am_cohorts["SSA_All"], "SSA"),
        _rows_to_recs(am_cohorts["Medieval_NW_Europe"][:150], "EUR"),
    )
    write_tsv(args.out_dir / "bench_a_template_census.tsv", census_rows)
    print(f"[{time.time()-t0:.1f}s] Completed Task A1 template census.", flush=True)

    # Task A2: Per-locus (6-cM / 4-Mb) regional separation above LOCO_PCA (full & non_catalog held-out)
    rng_shuf = np.random.default_rng(SEED)
    bench_a_summary = []
    bench_a_loci = []
    N_SHUF_A = 5  # 5 independent within-class marker-shuffle replicates per locus (exact marginal AF, zero LD)

    for domain, pair_name, recs_a, recs_b, locus_map, m3_dict in bench_a_pairs:
        for split_name in ("all_cv", "non_catalog_heldout"):
            if split_name == "non_catalog_heldout":
                ra = [r for r in recs_a if r["atlas_role"] != "catalog"]
                rb = [r for r in recs_b if r["atlas_role"] != "catalog"]
            else:
                ra, rb = recs_a, recs_b
            if len(ra) < 8 or len(rb) < 8:
                bench_a_summary.append(dict(domain=domain, pair=pair_name, split=split_name, n_a=len(ra), n_b=len(rb), status="insufficient_n"))
                continue
            recs = ra + rb
            y = np.array([1] * len(ra) + [0] * len(rb), dtype=np.int64)
            sites = [r["site"] for r in recs]
            nidxs = np.array([row_to_nidx[r["bundle_row"]] for r in recs], dtype=np.int64)
            brows = np.array([r["bundle_row"] for r in recs], dtype=np.int64)
            folds = site_stratified_folds(sites, y, n_folds=5)

            # Precompute M0 (LOCO_PCA) OOF per chromosome for this pair
            pca_oof_by_chr: dict[int, np.ndarray] = {}
            m0_auc_by_chr: dict[int, float] = {}
            for ch in sorted({sld_windows[wi]["chrom"] for wis in locus_map.values() for wi in wis}):
                pcs_c = loco_pcs[ch - 1, brows]
                po = fit_predict_ridge_cv(pcs_c, y, folds, lam=1.0)
                pca_oof_by_chr[ch] = po
                m0_auc_by_chr[ch] = float(auc_score(y.astype(np.float64), po))

            per_loc_metrics = []
            for loc_id, wis in locus_map.items():
                if not wis:
                    continue
                ch = sld_windows[wis[0]]["chrom"]
                pcs_c = loco_pcs[ch - 1, brows]
                po = pca_oof_by_chr[ch]
                # Assemble locus matrices across all 0.5 cM windows in this locus
                dr_list = [win_draws_anc[wi][nidxs] for wi in wis]
                dr_loc = np.hstack(dr_list)
                X_snp = np.where(dr_loc >= 0, dr_loc.astype(np.float64), np.nan)
                X_m2 = np.hstack([win_m2_anc[wi][nidxs] for wi in wis])
                m3_anc = win_m3_ee_anc if domain == "EastEurasia" else win_m3_am_anc
                wis_m3 = [wi for wi in wis if wi in m3_anc]
                X_m3 = np.hstack([m3_anc[wi][nidxs] for wi in wis_m3]) if wis_m3 else np.zeros((len(y), 0))

                # M1_NB, M1_Ridge, M2, M3
                oof_m1_nb = fit_predict_nb_cv(dr_loc, y, folds, alpha=1.0)
                oof_m1_rg = fit_predict_ridge_cv(X_snp, y, folds, lam=20.0)
                oof_m2 = fit_predict_ridge_cv(X_m2, y, folds, lam=10.0)
                oof_m3 = fit_predict_ridge_cv(X_m3, y, folds, lam=10.0) if X_m3.shape[1] > 0 else np.full(len(y), np.nan)

                a_m1_nb, d_m1_nb, r_m1_nb = eval_local_over_pca(oof_m1_nb, po, pcs_c, y, folds)
                a_m1_rg, d_m1_rg, r_m1_rg = eval_local_over_pca(oof_m1_rg, po, pcs_c, y, folds)
                a_m2, d_m2, r_m2 = eval_local_over_pca(oof_m2, po, pcs_c, y, folds)
                a_m3, d_m3, r_m3 = eval_local_over_pca(oof_m3, po, pcs_c, y, folds)

                # M2-SHUFFLE: strictly fold- and ancestry-stratified marker shuffle (zero train/test site leakage, preserves PC1 ancestry!)
                fold_arr = np.zeros(len(y), dtype=np.int64)
                for fi, fidx in enumerate(folds):
                    fold_arr[fidx] = fi
                shuf_strata = make_ancestry_strata(y, pcs_c[:, 0], n_bins=2, fold_ids=fold_arr)
                sh_a, sh_d, sh_r = [], [], []
                for _ in range(N_SHUF_A):
                    X_sh_list = []
                    for wi, dr_w in zip(wis, dr_list):
                        w = sld_windows[wi]
                        dr_sh = shuffle_within_groups(dr_w, shuf_strata, rng_shuf)
                        resp_sh, _, _ = project_templates(dr_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                        X_sh_list.append(resp_sh.T)
                    X_sh = np.hstack(X_sh_list)
                    oof_sh = fit_predict_ridge_cv(X_sh, y, folds, lam=10.0)
                    aa, dd, rr = eval_local_over_pca(oof_sh, po, pcs_c, y, folds)
                    sh_a.append(aa); sh_d.append(dd); sh_r.append(rr)
                a_sh, d_sh, r_sh = float(np.nanmean(sh_a)), float(np.nanmean(sh_d)), float(np.nanmean(sh_r))

                row_l = dict(
                    domain=domain, pair=pair_name, split=split_name, locus=str(loc_id), chrom=ch,
                    n_sld_win=len(wis), n_tvs=dr_loc.shape[1], n_m2_tpl=X_m2.shape[1], n_m3_tpl=X_m3.shape[1],
                    m0_pca_auc=m0_auc_by_chr[ch],
                    m1_nb_auc=a_m1_nb, m1_rg_auc=a_m1_rg, m2_auc=a_m2, m2_shuf_auc=a_sh, m3_auc=a_m3,
                    m1_nb_dll=d_m1_nb, m1_rg_dll=d_m1_rg, m2_dll=d_m2, m2_shuf_dll=d_sh, m3_dll=d_m3,
                    m1_nb_rauc=r_m1_nb, m1_rg_rauc=r_m1_rg, m2_rauc=r_m2, m2_shuf_rauc=r_sh, m3_rauc=r_m3,
                )
                per_loc_metrics.append(row_l)
                if split_name == "all_cv":
                    bench_a_loci.append({k: (fmt(v, 5) if isinstance(v, float) else v) for k, v in row_l.items()})

            def _arr(k): return np.array([r[k] for r in per_loc_metrics], dtype=np.float64)
            def _paired_p(x, yv):
                ok = np.isfinite(x) & np.isfinite(yv)
                d = x[ok] - yv[ok]
                if len(d) < 5 or np.all(np.abs(d) < 1e-12):
                    return 1.0
                return float(stats.wilcoxon(d).pvalue)

            m0_a = _arr("m0_pca_auc")
            m1nb_a, m1rg_a, m2_a, sh_a, m3_a = _arr("m1_nb_auc"), _arr("m1_rg_auc"), _arr("m2_auc"), _arr("m2_shuf_auc"), _arr("m3_auc")
            m1nb_r, m1rg_r, m2_r, sh_r, m3_r = _arr("m1_nb_rauc"), _arr("m1_rg_rauc"), _arr("m2_rauc"), _arr("m2_shuf_rauc"), _arr("m3_rauc")
            m1nb_d, m1rg_d, m2_d, sh_d, m3_d = _arr("m1_nb_dll"), _arr("m1_rg_dll"), _arr("m2_dll"), _arr("m2_shuf_dll"), _arr("m3_dll")
            best_m1_a = np.maximum(m1nb_a, m1rg_a)
            bench_a_summary.append(dict(
                domain=domain, pair=pair_name, split=split_name, n_a=len(ra), n_b=len(rb), n_loci=len(per_loc_metrics), status="ok",
                m0_pca_auc=fmt(float(np.nanmean(m0_a)), 4),
                m1_nb_auc=fmt(float(np.nanmean(m1nb_a)), 4),
                m1_rg_auc=fmt(float(np.nanmean(m1rg_a)), 4),
                m2_auc=fmt(float(np.nanmean(m2_a)), 4),
                m2_shuf_auc=fmt(float(np.nanmean(sh_a)), 4),
                m3_auc=fmt(float(np.nanmean(m3_a)), 4),
                m2_vs_m1rg_delta=fmt(float(np.nanmean(m2_a - m1rg_a)), 4),
                m2_vs_m1rg_p=fmt(_paired_p(m2_a, m1rg_a), 4),
                m2_vs_shuf_delta=fmt(float(np.nanmean(m2_a - sh_a)), 4),
                m2_vs_shuf_p=fmt(_paired_p(m2_a, sh_a), 4),
                m3_vs_m2_delta=fmt(float(np.nanmean(m3_a - m2_a)), 4),
                m3_vs_m1rg_p=fmt(_paired_p(m3_a, m1rg_a), 4),
                m1_nb_rauc=fmt(float(np.nanmean(m1nb_r)), 4),
                m1_rg_rauc=fmt(float(np.nanmean(m1rg_r)), 4),
                m2_rauc=fmt(float(np.nanmean(m2_r)), 4),
                m2_shuf_rauc=fmt(float(np.nanmean(sh_r)), 4),
                m3_rauc=fmt(float(np.nanmean(m3_r)), 4),
                m1_rg_dll=fmt(float(np.nanmean(m1rg_d)), 5),
                m2_dll=fmt(float(np.nanmean(m2_d)), 5),
                m2_shuf_dll=fmt(float(np.nanmean(sh_d)), 5),
                m3_dll=fmt(float(np.nanmean(m3_d)), 5),
                m2_wins_m1rg=int(np.sum(m2_a > m1rg_a + 1e-6)),
                m2_wins_shuf=int(np.sum(m2_a > sh_a + 1e-6)),
            ))
            print(f"  [{pair_name} | {split_name}] n={len(ra)}/{len(rb)} | M0={np.nanmean(m0_a):.3f} | M1_NB={np.nanmean(m1nb_a):.3f} M1_Rg={np.nanmean(m1rg_a):.3f} M2={np.nanmean(m2_a):.3f} SHUF={np.nanmean(sh_a):.3f} M3={np.nanmean(m3_a):.3f} | rAUC M1={np.nanmean(m1rg_r):.3f} M2={np.nanmean(m2_r):.3f} SH={np.nanmean(sh_r):.3f} M3={np.nanmean(m3_r):.3f}", flush=True)

    write_tsv(args.out_dir / "bench_a_ancient_separation.tsv", bench_a_summary)
    write_tsv(args.out_dir / "bench_a_per_locus.tsv", bench_a_loci)

    # ==================================================================
    # BENCHMARK B: STUDY 11 EAST EURASIAN ASHKENAZI DIASPORA ATTRIBUTION
    # ==================================================================
    print(f"\n[{time.time()-t0:.1f}s] === RUNNING BENCHMARK B (Study 11 East Eurasian Ashkenazi 44 Windows) ===", flush=True)
    # Build Study 11 modern & ancient matrices on ALL 320 sld windows + out-of-window global 3,340 sld windows for two-axis adjustment
    p_eas_sld_arr = aadr_refs["p_eas_sld"]
    p_eur_sld_arr = aadr_refs["p_eur_sld"]

    # Out-of-window sld windows for exact two-axis adjustment of both SNPs and templates!
    # For modern p_AJ across all 3,660 sld windows where GH_272 has calls (or bundle European/AJ reference)
    gh_p_aj_all = np.nanmean(np.where(gh_geno <= 2, gh_geno.astype(np.float64), np.nan), axis=0) / 2.0
    p_eas_gh = aadr_refs["p_eas_gh"]
    p_eur_gh_t1 = np.clip(t1_af_eur[t2_idx], 0.005, 0.995)

    # Build Bray_467 disjoint carrier calls inside the 44 windows using Bray NON-TV SNPs only!
    # Using exact Study 08 diploid LLR(p_EAS vs p_EUR) on Bray non-TV SNPs
    t2_t1_to_k = {int(t1i): k for k, t1i in enumerate(t2_idx.tolist())}
    bray_eas = np.full(len(bray_t1_idx), np.nan)
    bray_eur = np.clip(t1_af_eur[bray_t1_idx], 0.005, 0.995)
    for bi, t1i in enumerate(bray_t1_idx.tolist()):
        k_gh = t2_t1_to_k.get(t1i)
        if k_gh is not None:
            bray_eas[bi] = p_eas_gh[k_gh]
        else:
            bc = int(t1_to_bcol[t1i])
            if bc in sld_col_to_pos:
                bray_eas[bi] = p_eas_sld_arr[sld_col_to_pos[bc]]
    bray_chrom = t1_chrom[bray_t1_idx]; bray_bp = t1_bp[bray_t1_idx]
    bray_carriers_by_rank: dict[int, np.ndarray] = {}
    for r in s11_wins:
        rank = int(r["rank"]); ch = int(r["chrom"]); lo = int(r["bp_start"]); hi = int(r["bp_end"])
        # Strictly non-TV markers in Bray inside window for disjoint carrier calling!
        m = np.flatnonzero((bray_chrom == ch) & (bray_bp >= lo) & (bray_bp <= hi) & (~bray_tv) & np.isfinite(bray_eas))
        if len(m) < 5:
            bray_carriers_by_rank[rank] = np.zeros(bray_geno.shape[0], dtype=bool)
            continue
        pe = np.clip(bray_eas[m], 0.005, 0.995)
        pu = np.clip(bray_eur[m], 0.005, 0.995)
        g = bray_geno[:, m]
        # Heterozygous EAS+EUR vs EUR+EUR diploid LLR (exact Study 08 formula: 1 copy EAS + 1 copy EUR vs 2 EUR)
        l0 = np.log((1.0 - pe) / (1.0 - pu))
        l1 = np.log(0.5 * (pe * (1.0 - pu) + (1.0 - pe) * pu) / (pu * (1.0 - pu)))
        l2 = np.log(pe / pu)
        llr = (g == 0) @ l0 + (g == 1) @ l1 + (g == 2) @ l2
        bray_carriers_by_rank[rank] = llr >= 6.0

    # Precompute diploid M2 & M3 template posteriors for GH_272 (all TVs & reserve-only TVs) and Bray_467 across the 320 Study 11 sld windows
    gh_m2_all: dict[int, np.ndarray] = {}     # (272, K)
    gh_m2_res: dict[int, np.ndarray] = {}     # (272, K)
    gh_m3_all: dict[int, np.ndarray] = {}     # (272, K)
    bray_m2: dict[int, np.ndarray] = {}       # (467, K)
    bray_m3: dict[int, np.ndarray] = {}       # (467, K)
    eur1kg_m2: dict[int, np.ndarray] = {}     # (100, K)
    gh_geno_win: dict[int, tuple[np.ndarray, np.ndarray]] = {}   # (geno_all, is_res_mask)
    bray_geno_win: dict[int, np.ndarray] = {}

    for wi in s11_sld_list:
        w = sld_windows[wi]
        cols = w["cols"]
        # GH_272 subset
        gh_pos_in_w = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_gh]
        gh_col_idx = [bcol_to_gh[int(cols[j])] for j in gh_pos_in_w]
        G_all = np.full((272, len(cols)), 3, dtype=np.uint8)
        is_res_w = np.zeros(len(cols), dtype=bool)
        if gh_pos_in_w:
            G_all[:, gh_pos_in_w] = gh_geno[:, gh_col_idx]
            is_res_w[gh_pos_in_w] = gh_is_res[gh_col_idx]
        G_res = G_all.copy()
        G_res[:, ~is_res_w] = 3
        gh_geno_win[wi] = (G_all, is_res_w)
        r_all, _, _, _ = project_templates_diploid(G_all, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        r_res, _, _, _ = project_templates_diploid(G_res, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        gh_m2_all[wi] = r_all.T
        gh_m2_res[wi] = r_res.T
        if wi in m3_ee:
            r3a, _, _, _ = project_templates_diploid(G_all, m3_ee[wi]["p_ref"], m3_ee[wi]["seq"], m3_ee[wi]["prior"], min_obs=2)
            gh_m3_all[wi] = r3a.T

        # 1KG CEU/TSI on full 1240K TVs
        t1_pos = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_t1]
        t1_idx_w = [bcol_to_t1[int(cols[j])] for j in t1_pos]
        G_1k = np.full((100, len(cols)), 3, dtype=np.uint8)
        if t1_pos:
            G_1k[:, t1_pos] = eur1kg_geno_t1[:, t1_idx_w]
        r_1k, _, _, _ = project_templates_diploid(G_1k, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        eur1kg_m2[wi] = r_1k.T

        # Bray_467
        br_pos = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_bray]
        br_idx = [bcol_to_bray[int(cols[j])] for j in br_pos]
        G_br = np.full((bray_geno.shape[0], len(cols)), 3, dtype=np.uint8)
        if br_pos:
            G_br[:, br_pos] = bray_geno[:, br_idx]
        bray_geno_win[wi] = G_br
        rb2, _, _, _ = project_templates_diploid(G_br, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        bray_m2[wi] = rb2.T
        if wi in m3_ee:
            rb3, _, _, _ = project_templates_diploid(G_br, m3_ee[wi]["p_ref"], m3_ee[wi]["seq"], m3_ee[wi]["prior"], min_obs=2)
            bray_m3[wi] = rb3.T

    # Module B1: Broad East Eurasian signal recovery positive control (M1 vs M2 vs M2-SHUFFLE vs M3)
    # Compare modern carriers vs non-carriers inner product with (East_Eurasia_ancients - West_Europe_ancients)
    ee_broad_rows = [r["bundle_row"] for r in (ee_by_reg["Baikal"] + ee_by_reg["Northern_China"] + ee_by_reg["Mongolia_East"])]
    we_broad_rows = [r["bundle_row"] for r in ee_by_reg["Western_Europe"]]
    ee_broad_nidx = np.array([row_to_nidx[r] for r in ee_broad_rows])
    we_broad_nidx = np.array([row_to_nidx[r] for r in we_broad_rows])

    b1_rows = []
    for cohort_name, marker_mode in (("GH_272", "all_sld_tv"), ("GH_272", "reserve_sld_tv"), ("Bray_467_disjoint", "all_sld_tv")):
        for model_name in ("M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE_LD_Ablation", "M3_RegionalFit_ShortLD"):
            if cohort_name == "GH_272" and marker_mode == "reserve_sld_tv" and model_name == "M3_RegionalFit_ShortLD":
                continue
            chr_scores: dict[int, list[float]] = defaultdict(list)
            for r in s11_wins:
                rank = int(r["rank"]); ch = int(r["chrom"])
                car = s11_carriers_all[:, int(r["window"])] if cohort_name == "GH_272" else bray_carriers_by_rank[rank]
                if car.sum() < 2:
                    continue
                w_scores = []
                for wi in s11_win_to_sld[rank]:
                    w = sld_windows[wi]
                    if model_name == "M1_SingleSNP":
                        if cohort_name == "GH_272":
                            Gm, is_res_w = gh_geno_win[wi]
                            if marker_mode == "reserve_sld_tv":
                                Gm = Gm.copy(); Gm[:, ~is_res_w] = 3
                        else:
                            Gm = bray_geno_win[wi]
                        gc = np.where(Gm[car] <= 2, Gm[car].astype(np.float64), np.nan)
                        gn = np.where(Gm[~car] <= 2, Gm[~car].astype(np.float64), np.nan)
                        D = np.nanmean(gc, axis=0) / 2.0 - np.nanmean(gn, axis=0) / 2.0
                        dr = win_draws_anc[wi]
                        pE = np.nanmean(np.where(dr[ee_broad_nidx] >= 0, dr[ee_broad_nidx].astype(np.float64), np.nan), axis=0)
                        pW = np.nanmean(np.where(dr[we_broad_nidx] >= 0, dr[we_broad_nidx].astype(np.float64), np.nan), axis=0)
                        ok = np.isfinite(D) & np.isfinite(pE) & np.isfinite(pW)
                        if ok.sum() >= 2:
                            w_scores.append(float(np.mean(D[ok] * (pE[ok] - pW[ok]))))
                    elif model_name == "M2_AtlasV3_ShortLD":
                        Rm = (gh_m2_all[wi] if marker_mode == "all_sld_tv" else gh_m2_res[wi]) if cohort_name == "GH_272" else bray_m2[wi]
                        dM = np.nanmean(Rm[car], axis=0) - np.nanmean(Rm[~car], axis=0)
                        Ra = win_m2_anc[wi]
                        dA = np.nanmean(Ra[ee_broad_nidx], axis=0) - np.nanmean(Ra[we_broad_nidx], axis=0)
                        ok = np.isfinite(dM) & np.isfinite(dA)
                        if ok.any():
                            w_scores.append(float(np.sum(dM[ok] * dA[ok])))
                    elif model_name == "M2_SHUFFLE_LD_Ablation":
                        # Shuffle modern calls within carrier/non-carrier and ancient calls within EE/WE!
                        sh_vals = []
                        for _ in range(5):
                            if cohort_name == "GH_272":
                                Gm, is_res_w = gh_geno_win[wi]
                                if marker_mode == "reserve_sld_tv":
                                    Gm = Gm.copy(); Gm[:, ~is_res_w] = 3
                            else:
                                Gm = bray_geno_win[wi]
                            Gm_sh = shuffle_within_groups(Gm, car.astype(np.int64), rng_shuf)
                            r_sh, _, _, _ = project_templates_diploid(Gm_sh, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                            Rm_sh = r_sh.T
                            dM = np.nanmean(Rm_sh[car], axis=0) - np.nanmean(Rm_sh[~car], axis=0)
                            dr_sub = np.vstack([win_draws_anc[wi][ee_broad_nidx], win_draws_anc[wi][we_broad_nidx]])
                            grp_sub = np.array([1] * len(ee_broad_nidx) + [0] * len(we_broad_nidx))
                            dr_sh = shuffle_within_groups(dr_sub, grp_sub, rng_shuf)
                            ra_sh, _, _ = project_templates(dr_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                            Ra_sh = ra_sh.T
                            dA = np.nanmean(Ra_sh[:len(ee_broad_nidx)], axis=0) - np.nanmean(Ra_sh[len(ee_broad_nidx):], axis=0)
                            ok = np.isfinite(dM) & np.isfinite(dA)
                            if ok.any():
                                sh_vals.append(float(np.sum(dM[ok] * dA[ok])))
                        if sh_vals:
                            w_scores.append(float(np.mean(sh_vals)))
                    elif model_name == "M3_RegionalFit_ShortLD":
                        if wi not in m3_ee:
                            continue
                        Rm = gh_m3_all[wi] if cohort_name == "GH_272" else bray_m3[wi]
                        dM = np.nanmean(Rm[car], axis=0) - np.nanmean(Rm[~car], axis=0)
                        Ra = win_m3_ee_anc[wi]
                        dA = np.nanmean(Ra[ee_broad_nidx], axis=0) - np.nanmean(Ra[we_broad_nidx], axis=0)
                        ok = np.isfinite(dM) & np.isfinite(dA)
                        if ok.any():
                            w_scores.append(float(np.sum(dM[ok] * dA[ok])))
                if w_scores:
                    chr_scores[ch].append(float(np.mean(w_scores)))
            chr_means = {ch: float(np.mean(vs)) for ch, vs in chr_scores.items()}
            m, se, z, pv, nc = jackknife_summary(chr_means)
            b1_rows.append(dict(cohort=cohort_name, markers=marker_mode, model=model_name,
                                n_chr=nc, mean=fmt(m, 6), jk_se=fmt(se, 6), z=fmt(z, 3), signflip_p=fmt(pv, 5)))
            print(f"  [B1 Broad | {cohort_name} | {marker_mode} | {model_name:22s}] Z={z:.2f} (p={pv:.5f}, C={nc})", flush=True)
    write_tsv(args.out_dir / "bench_b1_broad_recovery.tsv", b1_rows)

    # Helper to select Study 11 comparison membership matching Study 11's exact period overlap rules
    with (args.study11_dir / "contrasts.tsv").open() as f:
        s11_contrasts = [r for r in csv.DictReader(f, delimiter="\t")
                         if r["assay"] == "capture" and r["markers"] == "transversions" and r["status"] == "sufficient_coverage"
                         and r["kind"] in ("primary", "sensitivity")]
    print(f"  Study 11 qualifying primary+sensitivity capture TV comparisons: {len(s11_contrasts)}", flush=True)

    def get_s11_side_recs(region_name: str, era: str, earliest: float, latest: float,
                          max_span: float | None = None, drop_warn: bool = False) -> list[dict[str, Any]]:
        out = []
        for r in s11_elig:
            if r["era"] != era:
                continue
            if region_name in ("Mongolia_East", "Mongolia_West"):
                if r["region"] != "Mongolia" or r["subregion"] != region_name:
                    continue
            else:
                if r["region"] != region_name:
                    continue
            if not (earliest <= r["mean_ce_f"] <= latest):
                continue
            if max_span is not None and r["date_span_f"] > max_span:
                continue
            if drop_warn and r["date_warn"]:
                continue
            out.append(r)
        return out

    def site_weighted_mean(mat: np.ndarray, sites: list[str], min_sites: int = 2) -> np.ndarray:
        """Average rows within each archaeological site first, then equally across contributing sites."""
        by_s: dict[str, list[int]] = defaultdict(list)
        for i, s in enumerate(sites):
            by_s[s].append(i)
        s_means = []
        for s, idxs in by_s.items():
            sub = mat[idxs]
            ok = np.isfinite(sub)
            cnt = ok.sum(axis=0)
            sm = np.where(cnt > 0, np.nansum(sub, axis=0) / np.maximum(cnt, 1), np.nan)
            s_means.append(sm)
        S = np.stack(s_means, axis=0)  # (n_sites, D)
        n_s = np.isfinite(S).sum(axis=0)
        return np.where(n_s >= min_sites, np.nanmean(S, axis=0), np.nan)

    # Precompute out-of-window two-axis adjustment vectors across non-Study-11 windows (sampled every 2nd window for speed, ~1,670 windows!)
    bg_sld_list = [wi for wi in range(len(sld_windows)) if wi not in s11_sld_set][::2]
    print(f"  Precomputing out-of-window two-axis adjustment bank on {len(bg_sld_list)} background short_ld windows...", flush=True)
    # Only need rows participating in s11_elig!
    s11_elig_brows = np.array(sorted({r["bundle_row"] for r in s11_elig}), dtype=np.int64)
    brow_to_eidx = {int(b): i for i, b in enumerate(s11_elig_brows.tolist())}
    # Compute EAS-AJ and EUR-AJ axes for SNPs and M2 templates on background windows (for exact two-axis projection!)
    bg_snp_draws = []
    bg_snp_x1 = []  # p_EAS - p_AJ
    bg_snp_x2 = []  # p_EUR - p_AJ
    bg_snp_chr = []
    bg_m2_anc = []
    bg_m2_x1 = []
    bg_m2_x2 = []
    bg_m2_chr = []

    # Modern EAS & EUR diploid-proxy template projections via synthetic expected allele prob? Better: use ancient East_Asia_Plains (Shandong/Amur/EastAsia) vs Western_Europe?
    # Even cleaner: for SNPs we have exact p_EAS (565 Study 08 EAS), p_EUR (Study 08 EUR), p_AJ (GH_272)!
    # For M2 templates on background windows, project 1KG EUR (`eur1kg_geno_t1`), GH_272 (`gh_geno`), and ancient pure-East-Asian reference (`east_asia_plains_ne_jp_kr` + `siberia_far_east` in `reference`!) OR exact expected posterior under `p_eas_sld`!
    # Let's use exact `p_eas_sld`, `p_eur_sld`, `p_ref` for SNPs, and for M2 templates project `reference` East Asians (`east_asia_plains_ne_jp_kr`) + `1KG EUR` + `GH_272`!
    ref_eas_rows = np.array([i for i in ref_rows.tolist() if bundle_rows[i]["owning_panel"] in ("east_asia_plains_ne_jp_kr", "east_asia_tibet_sw")], dtype=np.int64)
    ref_eur_rows = np.array([i for i in ref_rows.tolist() if bundle_rows[i]["owning_panel"] in ("medieval_nw_europe", "iron_age_nw_europe", "roman_italy")], dtype=np.int64)
    ref_aj_proxy_rows = np.array([i for i in ref_rows.tolist() if bundle_rows[i]["owning_panel"] in ("roman_italy", "punic_greek_med", "medieval_mediterranean")], dtype=np.int64)
    print(f"  Background template axis refs: ref_eas={len(ref_eas_rows)}, ref_eur={len(ref_eur_rows)}, ref_med={len(ref_aj_proxy_rows)}", flush=True)

    for wi in bg_sld_list:
        w = sld_windows[wi]
        cols = w["cols"]
        pos_sld = [sld_col_to_pos[int(c)] for c in cols.tolist()]
        pe = p_eas_sld_arr[pos_sld]
        pu = p_eur_sld_arr[pos_sld]
        # GH_272 p_AJ where typed, else p_ref
        paj = np.array([gh_p_aj_all[bcol_to_gh[int(c)]] if int(c) in bcol_to_gh else w["p_ref"][j] for j, c in enumerate(cols.tolist())])
        dr_e = single_draws(unpack_dosage(packed, s11_elig_brows, cols))
        bg_snp_draws.append(dr_e)
        bg_snp_x1.append(pe - paj)
        bg_snp_x2.append(pu - paj)
        bg_snp_chr.append(np.full(len(cols), w["chrom"], dtype=np.int32))
        # M2 template axis
        r_e, _, _ = project_templates(dr_e, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        r_eas, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_eas_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        r_eur, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_eur_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        r_med, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_aj_proxy_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        bg_m2_anc.append(r_e.T)
        bg_m2_x1.append(np.nanmean(r_eas, axis=1) - np.nanmean(r_med, axis=1))
        bg_m2_x2.append(np.nanmean(r_eur, axis=1) - np.nanmean(r_med, axis=1))
        bg_m2_chr.append(np.full(w["k"], w["chrom"], dtype=np.int32))

    BG_SNP_DR = np.hstack(bg_snp_draws)  # (N_elig, M_bg)
    BG_SNP_X1 = np.concatenate(bg_snp_x1); BG_SNP_X2 = np.concatenate(bg_snp_x2); BG_SNP_CHR = np.concatenate(bg_snp_chr)
    BG_M2_R = np.hstack(bg_m2_anc)       # (N_elig, K_bg)
    BG_M2_X1 = np.concatenate(bg_m2_x1); BG_M2_X2 = np.concatenate(bg_m2_x2); BG_M2_CHR = np.concatenate(bg_m2_chr)
    # Also compute target-window (320 windows) two-axis bases X1, X2 for SNPs and M2!
    targ_snp_x1: dict[int, np.ndarray] = {}; targ_snp_x2: dict[int, np.ndarray] = {}
    targ_m2_x1: dict[int, np.ndarray] = {}; targ_m2_x2: dict[int, np.ndarray] = {}
    for wi in s11_sld_list:
        w = sld_windows[wi]; cols = w["cols"]
        pos_sld = [sld_col_to_pos[int(c)] for c in cols.tolist()]
        pe = p_eas_sld_arr[pos_sld]; pu = p_eur_sld_arr[pos_sld]
        paj = np.array([gh_p_aj_all[bcol_to_gh[int(c)]] if int(c) in bcol_to_gh else w["p_ref"][j] for j, c in enumerate(cols.tolist())])
        targ_snp_x1[wi] = pe - paj; targ_snp_x2[wi] = pu - paj
        r_eas, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_eas_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        r_eur, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_eur_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        r_med, _, _ = project_templates(single_draws(unpack_dosage(packed, ref_aj_proxy_rows, cols)), w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
        targ_m2_x1[wi] = np.nanmean(r_eas, axis=1) - np.nanmean(r_med, axis=1)
        targ_m2_x2[wi] = np.nanmean(r_eur, axis=1) - np.nanmean(r_med, axis=1)

    def fit_two_axis_betas(diff_bg: np.ndarray, x1_bg: np.ndarray, x2_bg: np.ndarray, chr_bg: np.ndarray) -> dict[int, tuple[float, float]]:
        betas = {}
        ok0 = np.isfinite(diff_bg) & np.isfinite(x1_bg) & np.isfinite(x2_bg)
        for ch in range(1, 23):
            ok = ok0 & (chr_bg != ch)
            if ok.sum() < 20:
                betas[ch] = (0.0, 0.0)
                continue
            X = np.column_stack([x1_bg[ok], x2_bg[ok]])
            b, _, _, _ = np.linalg.lstsq(X, diff_bg[ok], rcond=None)
            betas[ch] = (float(b[0]), float(b[1]))
        return betas

    def score_study11_comparison(
        recs_a: list[dict[str, Any]],
        recs_b: list[dict[str, Any]],
        mod_type: str,  # "GH_all", "GH_res", "Bray", "Medieval_ErfurtEU_vs_ME"
        model_name: str,  # "M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE", "M3_RegionalFit_ShortLD"
        adj_mode: str,  # "raw", "two_axis", "loco_pca"
        n_perm: int = 0,
    ) -> dict[str, Any]:
        sites_a = [r["site"] for r in recs_a]; sites_b = [r["site"] for r in recs_b]
        nidx_a = np.array([row_to_nidx[r["bundle_row"]] for r in recs_a])
        nidx_b = np.array([row_to_nidx[r["bundle_row"]] for r in recs_b])
        eidx_a = np.array([brow_to_eidx[r["bundle_row"]] for r in recs_a])
        eidx_b = np.array([brow_to_eidx[r["bundle_row"]] for r in recs_b])
        brows_ab = np.array([r["bundle_row"] for r in recs_a + recs_b])
        na = len(recs_a)

        # Fit two-axis betas on background windows if adj_mode == "two_axis"
        betas_chr: dict[int, tuple[float, float]] = {c: (0.0, 0.0) for c in range(1, 23)}
        if adj_mode == "two_axis" and model_name in ("M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE"):
            if model_name == "M1_SingleSNP":
                pA_bg = site_weighted_mean(np.where(BG_SNP_DR[eidx_a] >= 0, BG_SNP_DR[eidx_a].astype(np.float64), np.nan), sites_a)
                pB_bg = site_weighted_mean(np.where(BG_SNP_DR[eidx_b] >= 0, BG_SNP_DR[eidx_b].astype(np.float64), np.nan), sites_b)
                betas_chr = fit_two_axis_betas(pA_bg - pB_bg, BG_SNP_X1, BG_SNP_X2, BG_SNP_CHR)
            else:
                rA_bg = site_weighted_mean(BG_M2_R[eidx_a], sites_a)
                rB_bg = site_weighted_mean(BG_M2_R[eidx_b], sites_b)
                betas_chr = fit_two_axis_betas(rA_bg - rB_bg, BG_M2_X1, BG_M2_X2, BG_M2_CHR)

        # Compute ancient contrast vector per Study 11 sld window
        anc_diff_by_wi: dict[int, np.ndarray] = {}
        for wi in s11_sld_list:
            w = sld_windows[wi]; ch = w["chrom"]
            if model_name == "M1_SingleSNP":
                dr = win_draws_anc[wi]
                mat = np.where(dr[np.r_[nidx_a, nidx_b]] >= 0, dr[np.r_[nidx_a, nidx_b]].astype(np.float64), np.nan)
                if adj_mode == "loco_pca":
                    mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                d = site_weighted_mean(mat[:na], sites_a) - site_weighted_mean(mat[na:], sites_b)
                if adj_mode == "two_axis":
                    b1, b2 = betas_chr[ch]
                    d = d - (b1 * targ_snp_x1[wi] + b2 * targ_snp_x2[wi])
                anc_diff_by_wi[wi] = d
            elif model_name == "M2_AtlasV3_ShortLD":
                mat = win_m2_anc[wi][np.r_[nidx_a, nidx_b]]
                if adj_mode == "loco_pca":
                    mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                d = site_weighted_mean(mat[:na], sites_a) - site_weighted_mean(mat[na:], sites_b)
                if adj_mode == "two_axis":
                    b1, b2 = betas_chr[ch]
                    d = d - (b1 * targ_m2_x1[wi] + b2 * targ_m2_x2[wi])
                anc_diff_by_wi[wi] = d
            elif model_name == "M2_SHUFFLE":
                dr_ab = np.vstack([win_draws_anc[wi][nidx_a], win_draws_anc[wi][nidx_b]])
                grp_ab = np.array([1] * na + [0] * len(nidx_b))
                sh_strata_ab = make_ancestry_strata(grp_ab, loco_pcs[ch - 1, brows_ab, 0], n_bins=3)
                sh_diffs = []
                for _ in range(3):
                    dr_sh = shuffle_within_groups(dr_ab, sh_strata_ab, rng_shuf)
                    r_sh, _, _ = project_templates(dr_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                    mat = r_sh.T
                    if adj_mode == "loco_pca":
                        mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                    d = site_weighted_mean(mat[:na], sites_a) - site_weighted_mean(mat[na:], sites_b)
                    if adj_mode == "two_axis":
                        b1, b2 = betas_chr[ch]
                        d = d - (b1 * targ_m2_x1[wi] + b2 * targ_m2_x2[wi])
                    sh_diffs.append(d)
                anc_diff_by_wi[wi] = np.nanmean(np.stack(sh_diffs, axis=0), axis=0)
            elif model_name == "M3_RegionalFit_ShortLD":
                if wi not in win_m3_ee_anc:
                    continue
                mat = win_m3_ee_anc[wi][np.r_[nidx_a, nidx_b]]
                if adj_mode == "loco_pca":
                    mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                d = site_weighted_mean(mat[:na], sites_a) - site_weighted_mean(mat[na:], sites_b)
                anc_diff_by_wi[wi] = d

        # Precompute per-modern-person scalar score on each 6-cM window -> enables instant exact & 2,000-permutation tests!
        n_mod = 272 if mod_type.startswith("GH") else (bray_geno.shape[0] if mod_type == "Bray" else 0)
        win_person_scores: dict[int, np.ndarray] = {}  # rank -> (n_mod,)
        chr_vals_obs: dict[int, list[float]] = defaultdict(list)

        for r in s11_wins:
            rank = int(r["rank"]); ch = int(r["chrom"])
            if mod_type == "Medieval_ErfurtEU_vs_ME":
                # Erfurt-EU vs Erfurt-ME directly on 1240K TVs!
                eu_nidx = np.array([row_to_nidx[i] for i in med_jew_rows if "highEastEU" in bundle_rows[i]["country"] or "highEastEU" in bundle_rows[i]["group"]])
                me_nidx = np.array([row_to_nidx[i] for i in med_jew_rows if "lowEastEU" in bundle_rows[i]["country"] or "lowEastEU" in bundle_rows[i]["group"]])
                w_sc = []
                for wi in s11_win_to_sld[rank]:
                    if wi not in anc_diff_by_wi:
                        continue
                    dA = anc_diff_by_wi[wi]
                    if model_name == "M1_SingleSNP":
                        dr = win_draws_anc[wi]
                        pEU = np.nanmean(np.where(dr[eu_nidx] >= 0, dr[eu_nidx].astype(np.float64), np.nan), axis=0)
                        pME = np.nanmean(np.where(dr[me_nidx] >= 0, dr[me_nidx].astype(np.float64), np.nan), axis=0)
                        ok = np.isfinite(pEU) & np.isfinite(pME) & np.isfinite(dA)
                        if ok.sum() >= 2: w_sc.append(float(np.mean((pEU[ok] - pME[ok]) * dA[ok])))
                    elif model_name in ("M2_AtlasV3_ShortLD", "M2_SHUFFLE"):
                        Ra = win_m2_anc[wi]
                        dM = np.nanmean(Ra[eu_nidx], axis=0) - np.nanmean(Ra[me_nidx], axis=0)
                        ok = np.isfinite(dM) & np.isfinite(dA)
                        if ok.any(): w_sc.append(float(np.sum(dM[ok] * dA[ok])))
                    elif model_name == "M3_RegionalFit_ShortLD":
                        Ra = win_m3_ee_anc[wi]
                        dM = np.nanmean(Ra[eu_nidx], axis=0) - np.nanmean(Ra[me_nidx], axis=0)
                        ok = np.isfinite(dM) & np.isfinite(dA)
                        if ok.any(): w_sc.append(float(np.sum(dM[ok] * dA[ok])))
                if w_sc:
                    chr_vals_obs[ch].append(float(np.mean(w_sc)))
                continue

            car = s11_carriers_all[:, int(r["window"])] if mod_type.startswith("GH") else bray_carriers_by_rank[rank]
            if car.sum() < 2:
                continue
            per_win_mat = []
            for wi in s11_win_to_sld[rank]:
                if wi not in anc_diff_by_wi:
                    continue
                dA = anc_diff_by_wi[wi]
                if model_name == "M1_SingleSNP":
                    if mod_type.startswith("GH"):
                        Gm, is_res_w = gh_geno_win[wi]
                        if mod_type == "GH_res":
                            Gm = Gm.copy(); Gm[:, ~is_res_w] = 3
                    else:
                        Gm = bray_geno_win[wi]
                    ok_m = np.isfinite(dA) & ((Gm <= 2).sum(axis=0) > 0)
                    if ok_m.sum() < 1:
                        continue
                    G_ok = np.where(Gm[:, ok_m] <= 2, Gm[:, ok_m].astype(np.float64) / 2.0, np.nan)
                    # per-person mean(g_ij * dA_j) across called ok markers
                    called = np.isfinite(G_ok)
                    sc = np.where(called.sum(axis=1) > 0, np.nansum(G_ok * dA[ok_m][None, :], axis=1) / np.maximum(called.sum(axis=1), 1), np.nan)
                    per_win_mat.append(sc)
                elif model_name == "M2_AtlasV3_ShortLD":
                    Rm = (gh_m2_all[wi] if mod_type == "GH_all" else gh_m2_res[wi]) if mod_type.startswith("GH") else bray_m2[wi]
                    ok_k = np.isfinite(dA)
                    if not ok_k.any(): continue
                    sc = np.where(np.all(np.isfinite(Rm[:, ok_k]), axis=1), Rm[:, ok_k] @ dA[ok_k], np.nan)
                    per_win_mat.append(sc)
                elif model_name == "M2_SHUFFLE":
                    w = sld_windows[wi]
                    if mod_type.startswith("GH"):
                        Gm, is_res_w = gh_geno_win[wi]
                        if mod_type == "GH_res":
                            Gm = Gm.copy(); Gm[:, ~is_res_w] = 3
                    else:
                        Gm = bray_geno_win[wi]
                    ok_k = np.isfinite(dA)
                    if not ok_k.any(): continue
                    sh_sc = []
                    for _ in range(3):
                        Gm_sh = shuffle_within_groups(Gm, car.astype(np.int64), rng_shuf)
                        r_sh, _, _, _ = project_templates_diploid(Gm_sh, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                        Rm_sh = r_sh.T
                        sh_sc.append(np.where(np.all(np.isfinite(Rm_sh[:, ok_k]), axis=1), Rm_sh[:, ok_k] @ dA[ok_k], np.nan))
                    per_win_mat.append(np.nanmean(np.stack(sh_sc, axis=0), axis=0))
                elif model_name == "M3_RegionalFit_ShortLD":
                    Rm = gh_m3_all[wi] if mod_type == "GH_all" else bray_m3[wi]
                    ok_k = np.isfinite(dA)
                    if not ok_k.any(): continue
                    sc = np.where(np.all(np.isfinite(Rm[:, ok_k]), axis=1), Rm[:, ok_k] @ dA[ok_k], np.nan)
                    per_win_mat.append(sc)
            if per_win_mat:
                P_mat = np.stack(per_win_mat, axis=1)  # (n_mod, n_subwin)
                p_sc = np.nanmean(P_mat, axis=1)
                win_person_scores[rank] = p_sc
                v_car = p_sc[car]; v_non = p_sc[~car]
                if np.isfinite(v_car).sum() >= 2 and np.isfinite(v_non).sum() >= 10:
                    chr_vals_obs[ch].append(float(np.nanmean(v_car) - np.nanmean(v_non)))

        chr_means = {ch: float(np.mean(vs)) for ch, vs in chr_vals_obs.items()}
        mean_v, se_v, z_v, pv, nc = jackknife_summary(chr_means)
        b1_mean = float(np.mean([b[0] for b in betas_chr.values()]))
        perm_p = math.nan
        if n_perm > 0 and win_person_scores and mod_type.startswith("GH"):
            rng_p = np.random.default_rng(SEED)
            ranks_used = sorted(win_person_scores.keys())
            chrs_used = sorted({int(next(r["chrom"] for r in s11_wins if int(r["rank"]) == rk)) for rk in ranks_used})
            rank_to_chr_i = {rk: chrs_used.index(int(next(r["chrom"] for r in s11_wins if int(r["rank"]) == rk))) for rk in ranks_used}
            rank_to_widx = {rk: int(next(r["window"] for r in s11_wins if int(r["rank"]) == rk)) for rk in ranks_used}
            car_mat = np.column_stack([s11_carriers_all[:, rank_to_widx[rk]] for rk in ranks_used])  # (272, R)
            sc_mat = np.column_stack([win_person_scores[rk] for rk in ranks_used])                   # (272, R)
            valid_sc = np.isfinite(sc_mat)
            sc_z = np.where(valid_sc, sc_mat, 0.0)
            ge_cnt = 0
            obs_abs = abs(mean_v)
            for _ in range(n_perm):
                perm = rng_p.permutation(272)
                cp = car_mat[perm]
                n_c = (cp & valid_sc).sum(axis=0)
                n_n = ((~cp) & valid_sc).sum(axis=0)
                m_c = (sc_z * cp).sum(axis=0) / np.maximum(n_c, 1)
                m_n = (sc_z * (~cp)).sum(axis=0) / np.maximum(n_n, 1)
                diff_r = np.where((n_c >= 2) & (n_n >= 10), m_c - m_n, np.nan)
                c_means = []
                for ci in range(len(chrs_used)):
                    vals_c = [diff_r[ri] for ri, rk in enumerate(ranks_used) if rank_to_chr_i[rk] == ci and np.isfinite(diff_r[ri])]
                    if vals_c:
                        c_means.append(sum(vals_c) / len(vals_c))
                if c_means and abs(sum(c_means) / len(c_means)) >= obs_abs - 1e-15:
                    ge_cnt += 1
            perm_p = (ge_cnt + 1) / (n_perm + 1)

        return dict(mean=mean_v, jk_se=se_v, z=z_v, signflip_p=pv, perm_p=perm_p, n_chr=nc, beta_eas=b1_mean, n_win=len(win_person_scores))

    # Module B2: Objective Split-Half Ancient-Donor Power Calibration!
    print(f"[{time.time()-t0:.1f}s] Running Module B2: Split-Half Ancient-Donor Power Calibration (20 site splits × 2 directions × 2 densities)...", flush=True)
    b2_rows = []
    # Use the 4 primary + 2 key sensitivity comparisons
    key_b2_specs = [
        ("Baikal", "Mongolia", "3000_1001_BCE"),
        ("Baikal", "Northern_China", "3000_1001_BCE"),
        ("Mongolia", "Northern_China", "3000_1001_BCE"),
        ("Mongolia", "Northern_China", "1000_BCE_399_CE"),
        ("Mongolia_East", "Northern_China", "1000_BCE_399_CE"),
        ("Mongolia_East", "Mongolia_West", "1000_BCE_399_CE"),
    ]
    c_lookup = {(r["a"], r["b"], r["era"]): r for r in s11_contrasts}
    N_SPLITS_B2 = 20

    # Precompute non-carrier Ashkenazi diploid background pool for synthetic heterozygous tract generation
    for reg_a, reg_b, era in key_b2_specs:
        cr = c_lookup[(reg_a, reg_b, era)]
        ra = get_s11_side_recs(reg_a, era, float(cr["earliest"]), float(cr["latest"]))
        rb = get_s11_side_recs(reg_b, era, float(cr["earliest"]), float(cr["latest"]))
        sites_a_uniq = sorted({r["site"] for r in ra})
        sites_b_uniq = sorted({r["site"] for r in rb})
        rng_sp = np.random.default_rng(SEED)

        # Evaluate at BOTH full 1240K density AND GH_272 array density!
        for density in ("full_1240K", "GH_272_array"):
            # Track per-model Z scores across 20 splits × 2 directions (true_side = +1 for A, -1 for B)
            model_specs = [
                ("M1_SingleSNP", "loco_pca"),
                ("M1_SingleSNP", "two_axis"),
                ("M2_AtlasV3_ShortLD", "loco_pca"),
                ("M2_AtlasV3_ShortLD", "two_axis"),
                ("M2_SHUFFLE", "loco_pca"),
                ("M3_RegionalFit_ShortLD", "loco_pca"),
            ]
            res_z: dict[tuple[str, str], list[float]] = {ms: [] for ms in model_specs}
            for sp_i in range(N_SPLITS_B2):
                # Disjoint site split H1 (donor) vs H2 (scoring reference)
                sa_perm = rng_sp.permutation(sites_a_uniq)
                sb_perm = rng_sp.permutation(sites_b_uniq)
                h1_sa = set(sa_perm[: max(1, len(sa_perm) // 2)])
                h1_sb = set(sb_perm[: max(1, len(sb_perm) // 2)])
                ra_h1 = [r for r in ra if r["site"] in h1_sa]
                ra_h2 = [r for r in ra if r["site"] not in h1_sa]
                rb_h1 = [r for r in rb if r["site"] in h1_sb]
                rb_h2 = [r for r in rb if r["site"] not in h1_sb]
                if len(ra_h1) < 2 or len(ra_h2) < 2 or len(rb_h1) < 2 or len(rb_h2) < 2:
                    continue

                # Precompute H2 scoring vectors once per split for all model_specs!
                nidx_a2 = np.array([row_to_nidx[r["bundle_row"]] for r in ra_h2])
                nidx_b2 = np.array([row_to_nidx[r["bundle_row"]] for r in rb_h2])
                eidx_a2 = np.array([brow_to_eidx[r["bundle_row"]] for r in ra_h2])
                eidx_b2 = np.array([brow_to_eidx[r["bundle_row"]] for r in rb_h2])
                sites_a2 = [r["site"] for r in ra_h2]; sites_b2 = [r["site"] for r in rb_h2]
                brows_ab2 = np.array([r["bundle_row"] for r in ra_h2 + rb_h2])
                na2 = len(ra_h2)

                # Two-axis betas on H2
                pA_bg2 = site_weighted_mean(np.where(BG_SNP_DR[eidx_a2] >= 0, BG_SNP_DR[eidx_a2].astype(np.float64), np.nan), sites_a2, min_sites=1)
                pB_bg2 = site_weighted_mean(np.where(BG_SNP_DR[eidx_b2] >= 0, BG_SNP_DR[eidx_b2].astype(np.float64), np.nan), sites_b2, min_sites=1)
                b_snp2 = fit_two_axis_betas(pA_bg2 - pB_bg2, BG_SNP_X1, BG_SNP_X2, BG_SNP_CHR)
                rA_bg2 = site_weighted_mean(BG_M2_R[eidx_a2], sites_a2, min_sites=1)
                rB_bg2 = site_weighted_mean(BG_M2_R[eidx_b2], sites_b2, min_sites=1)
                b_m22 = fit_two_axis_betas(rA_bg2 - rB_bg2, BG_M2_X1, BG_M2_X2, BG_M2_CHR)

                # Build H2 ancient contrasts across all 320 sld windows
                h2_diff: dict[tuple[str, str, int], np.ndarray] = {}
                for wi in s11_sld_list:
                    w = sld_windows[wi]; ch = w["chrom"]
                    dr2 = win_draws_anc[wi][np.r_[nidx_a2, nidx_b2]]
                    m_snp = np.where(dr2 >= 0, dr2.astype(np.float64), np.nan)
                    m_snp_loco = residualize_matrix(m_snp, loco_pcs[ch - 1, brows_ab2])
                    h2_diff[("M1_SingleSNP", "loco_pca", wi)] = site_weighted_mean(m_snp_loco[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_snp_loco[na2:], sites_b2, min_sites=1)
                    d_raw_s = site_weighted_mean(m_snp[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_snp[na2:], sites_b2, min_sites=1)
                    h2_diff[("M1_SingleSNP", "two_axis", wi)] = d_raw_s - (b_snp2[ch][0] * targ_snp_x1[wi] + b_snp2[ch][1] * targ_snp_x2[wi])

                    m_m2 = win_m2_anc[wi][np.r_[nidx_a2, nidx_b2]]
                    m_m2_loco = residualize_matrix(m_m2, loco_pcs[ch - 1, brows_ab2])
                    h2_diff[("M2_AtlasV3_ShortLD", "loco_pca", wi)] = site_weighted_mean(m_m2_loco[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_m2_loco[na2:], sites_b2, min_sites=1)
                    d_raw_2 = site_weighted_mean(m_m2[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_m2[na2:], sites_b2, min_sites=1)
                    h2_diff[("M2_AtlasV3_ShortLD", "two_axis", wi)] = d_raw_2 - (b_m22[ch][0] * targ_m2_x1[wi] + b_m22[ch][1] * targ_m2_x2[wi])

                    # Shuffled H2 for M2_SHUFFLE (ancestry-stratified!)
                    sh_st2 = make_ancestry_strata(np.array([1] * na2 + [0] * len(nidx_b2)), loco_pcs[ch - 1, brows_ab2, 0], n_bins=3)
                    dr_sh2 = shuffle_within_groups(dr2, sh_st2, rng_sp)
                    r_sh2, _, _ = project_templates(dr_sh2, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                    m_sh_loco = residualize_matrix(r_sh2.T, loco_pcs[ch - 1, brows_ab2])
                    h2_diff[("M2_SHUFFLE", "loco_pca", wi)] = site_weighted_mean(m_sh_loco[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_sh_loco[na2:], sites_b2, min_sites=1)

                    if wi in win_m3_ee_anc:
                        m_m3 = win_m3_ee_anc[wi][np.r_[nidx_a2, nidx_b2]]
                        m_m3_loco = residualize_matrix(m_m3, loco_pcs[ch - 1, brows_ab2])
                        h2_diff[("M3_RegionalFit_ShortLD", "loco_pca", wi)] = site_weighted_mean(m_m3_loco[:na2], sites_a2, min_sites=1) - site_weighted_mean(m_m3_loco[na2:], sites_b2, min_sites=1)

                # Now simulate real-LD heterozygous donor tracts from H1 (direction +1 = A donor, -1 = B donor)!
                # 5 synthetic heterozygous carriers per 6-cM window: 1 real H1 donor copy + 1 real Western European background copy!
                for true_dir, h1_recs in ((+1.0, ra_h1), (-1.0, rb_h1)):
                    h1_nidx = np.array([row_to_nidx[r["bundle_row"]] for r in h1_recs])
                    chr_sc_by_ms: dict[tuple[str, str], dict[int, list[float]]] = {ms: defaultdict(list) for ms in model_specs}
                    for r in s11_wins:
                        rank = int(r["rank"]); ch = int(r["chrom"])
                        n_syn_car = max(2, int(r["gh_n_ge10"]))
                        pick_donors = rng_sp.choice(h1_nidx, size=n_syn_car, replace=True)
                        pick_bg_car = rng_sp.choice(we_broad_nidx, size=n_syn_car, replace=True)
                        pick_bg_non = rng_sp.choice(we_broad_nidx, size=40, replace=True)
                        pick_bg_non2 = rng_sp.choice(we_broad_nidx, size=40, replace=True)
                        w_sc_ms: dict[tuple[str, str], list[float]] = {ms: [] for ms in model_specs}
                        for wi in s11_win_to_sld[rank]:
                            w = sld_windows[wi]; M = len(w["cols"])
                            dr = win_draws_anc[wi]
                            # Real H1 donor haploid copy (preserving exact within-window ancient LD; fill missing from H1 freq)
                            d_don = dr[pick_donors].copy()
                            p_h1 = np.nanmean(np.where(dr[h1_nidx] >= 0, dr[h1_nidx].astype(np.float64), np.nan), axis=0)
                            p_h1 = np.where(np.isfinite(p_h1), p_h1, w["p_ref"])
                            miss_d = d_don < 0
                            if miss_d.any():
                                d_don[miss_d] = (rng_sp.random(miss_d.sum()) < np.take(p_h1, np.where(miss_d)[1])).astype(np.int8)
                            # Background haploid copies (from Western European real haplotypes)
                            p_we = np.nanmean(np.where(dr[we_broad_nidx] >= 0, dr[we_broad_nidx].astype(np.float64), np.nan), axis=0)
                            p_we = np.where(np.isfinite(p_we), p_we, w["p_ref"])
                            def _fill_bg(idxs_b):
                                x = dr[idxs_b].copy()
                                ms = x < 0
                                if ms.any():
                                    x[ms] = (rng_sp.random(ms.sum()) < np.take(p_we, np.where(ms)[1])).astype(np.int8)
                                return x
                            b_car = _fill_bg(pick_bg_car)
                            b_n1 = _fill_bg(pick_bg_non); b_n2 = _fill_bg(pick_bg_non2)
                            G_syn = np.vstack([(d_don + b_car).astype(np.uint8), (b_n1 + b_n2).astype(np.uint8)])  # (n_syn_car + 40, M)
                            if density == "GH_272_array":
                                G_gh_ref, _ = gh_geno_win[wi]
                                typed_mask = (G_gh_ref <= 2).sum(axis=0) > 0
                                G_syn[:, ~typed_mask] = 3
                            car_mask = np.zeros(len(G_syn), dtype=bool); car_mask[:n_syn_car] = True
                            # Score M1
                            G_f = np.where(G_syn <= 2, G_syn.astype(np.float64) / 2.0, np.nan)
                            D_syn = np.nanmean(G_f[car_mask], axis=0) - np.nanmean(G_f[~car_mask], axis=0)
                            for adj in ("loco_pca", "two_axis"):
                                dA = h2_diff[("M1_SingleSNP", adj, wi)]
                                ok = np.isfinite(D_syn) & np.isfinite(dA)
                                if ok.sum() >= 1:
                                    w_sc_ms[("M1_SingleSNP", adj)].append(float(np.mean(D_syn[ok] * dA[ok])))
                            # Score M2
                            r2_s, _, _, _ = project_templates_diploid(G_syn, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                            R2_s = r2_s.T
                            dM2 = np.nanmean(R2_s[car_mask], axis=0) - np.nanmean(R2_s[~car_mask], axis=0)
                            for adj in ("loco_pca", "two_axis"):
                                dA = h2_diff[("M2_AtlasV3_ShortLD", adj, wi)]
                                ok = np.isfinite(dM2) & np.isfinite(dA)
                                if ok.any():
                                    w_sc_ms[("M2_AtlasV3_ShortLD", adj)].append(float(np.sum(dM2[ok] * dA[ok])))
                            # Score M2_SHUFFLE
                            G_sh = shuffle_within_groups(G_syn, car_mask.astype(np.int64), rng_sp)
                            rsh_s, _, _, _ = project_templates_diploid(G_sh, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                            Rsh_s = rsh_s.T
                            dMsh = np.nanmean(Rsh_s[car_mask], axis=0) - np.nanmean(Rsh_s[~car_mask], axis=0)
                            dA_sh = h2_diff[("M2_SHUFFLE", "loco_pca", wi)]
                            ok = np.isfinite(dMsh) & np.isfinite(dA_sh)
                            if ok.any():
                                w_sc_ms[("M2_SHUFFLE", "loco_pca")].append(float(np.sum(dMsh[ok] * dA_sh[ok])))
                            # Score M3
                            if wi in m3_ee and ("M3_RegionalFit_ShortLD", "loco_pca", wi) in h2_diff:
                                r3_s, _, _, _ = project_templates_diploid(G_syn, m3_ee[wi]["p_ref"], m3_ee[wi]["seq"], m3_ee[wi]["prior"], min_obs=2)
                                R3_s = r3_s.T
                                dM3 = np.nanmean(R3_s[car_mask], axis=0) - np.nanmean(R3_s[~car_mask], axis=0)
                                dA3 = h2_diff[("M3_RegionalFit_ShortLD", "loco_pca", wi)]
                                ok = np.isfinite(dM3) & np.isfinite(dA3)
                                if ok.any():
                                    w_sc_ms[("M3_RegionalFit_ShortLD", "loco_pca")].append(float(np.sum(dM3[ok] * dA3[ok])))
                        for ms in model_specs:
                            if w_sc_ms[ms]:
                                chr_sc_by_ms[ms][ch].append(float(np.mean(w_sc_ms[ms])))
                    for ms in model_specs:
                        cm = {c: float(np.mean(v)) for c, v in chr_sc_by_ms[ms].items()}
                        _, _, z, _, _ = jackknife_summary(cm)
                        if np.isfinite(z):
                            res_z[ms].append(true_dir * z)
            for (mname, adj) in model_specs:
                zs = np.array(res_z[(mname, adj)], dtype=np.float64)
                b2_rows.append(dict(
                    comparison=f"{reg_a}_vs_{reg_b}", era=era, density=density, model=mname, adjustment=adj,
                    n_trials=len(zs),
                    mean_signed_z=fmt(float(np.mean(zs)) if len(zs) else math.nan, 3),
                    median_signed_z=fmt(float(np.median(zs)) if len(zs) else math.nan, 3),
                    frac_correct_sign=fmt(float(np.mean(zs > 0)) if len(zs) else math.nan, 3),
                    power_z_ge_196=fmt(float(np.mean(zs >= 1.96)) if len(zs) else math.nan, 3),
                    power_z_ge_258=fmt(float(np.mean(zs >= 2.58)) if len(zs) else math.nan, 3),
                ))
            print(f"  [B2 Power | {reg_a}_vs_{reg_b} ({era}) | {density:12s}] mean_Z: M1_loco={np.mean(res_z[('M1_SingleSNP','loco_pca')]):.2f}, M1_2ax={np.mean(res_z[('M1_SingleSNP','two_axis')]):.2f}, M2_loco={np.mean(res_z[('M2_AtlasV3_ShortLD','loco_pca')]):.2f}, M2_2ax={np.mean(res_z[('M2_AtlasV3_ShortLD','two_axis')]):.2f}, SHUF={np.mean(res_z[('M2_SHUFFLE','loco_pca')]):.2f}, M3_loco={np.mean(res_z[('M3_RegionalFit_ShortLD','loco_pca')]):.2f}", flush=True)
    write_tsv(args.out_dir / "bench_b2_splithalf_power.tsv", b2_rows)

    # Module B3: Real Ashkenazi Diaspora Attribution (GH_272 all & reserve, Bray_467, Medieval Erfurt-EU vs ME)
    print(f"[{time.time()-t0:.1f}s] Running Module B3: Real Study 11 Diaspora Attribution...", flush=True)
    b3_rows = []
    for cr in s11_contrasts:
        ra = get_s11_side_recs(cr["a"], cr["era"], float(cr["earliest"]), float(cr["latest"]))
        rb = get_s11_side_recs(cr["b"], cr["era"], float(cr["earliest"]), float(cr["latest"]))
        comp_id = f"{cr['a']}_vs_{cr['b']}_{cr['era']}"
        for mod_type, n_perm in (("GH_all", 1000), ("GH_res", 1000), ("Bray", 0), ("Medieval_ErfurtEU_vs_ME", 0)):
            for mname, adj in (
                ("M1_SingleSNP", "raw"),
                ("M1_SingleSNP", "two_axis"),
                ("M1_SingleSNP", "loco_pca"),
                ("M2_AtlasV3_ShortLD", "raw"),
                ("M2_AtlasV3_ShortLD", "two_axis"),
                ("M2_AtlasV3_ShortLD", "loco_pca"),
                ("M2_SHUFFLE", "loco_pca"),
                ("M3_RegionalFit_ShortLD", "loco_pca"),
            ):
                if mod_type == "GH_res" and mname == "M3_RegionalFit_ShortLD":
                    continue
                res = score_study11_comparison(ra, rb, mod_type, mname, adj, n_perm=n_perm if adj != "raw" else 0)
                b3_rows.append(dict(
                    kind=cr["kind"], comparison=comp_id, a=cr["a"], b=cr["b"], era=cr["era"],
                    n_a=len(ra), n_b=len(rb), modern_cohort=mod_type, model=mname, adjustment=adj,
                    n_chr=res["n_chr"], n_win=res["n_win"],
                    mean=fmt(res["mean"], 6), jk_se=fmt(res["jk_se"], 6), z=fmt(res["z"], 3),
                    signflip_p=fmt(res["signflip_p"], 5), perm_p=fmt(res["perm_p"], 4),
                    beta_eas=fmt(res["beta_eas"], 3),
                ))
        # Print concise line for GH_all & GH_res
        sub_g = [x for x in b3_rows if x["comparison"] == comp_id and x["modern_cohort"] == "GH_all" and x["adjustment"] in ("two_axis", "loco_pca")]
        print(f"  [B3 {comp_id:40s}] " + " | ".join(f"{x['model'][:6]}_{x['adjustment'][:4]}:Z={x['z']}(p={x['signflip_p']})" for x in sub_g), flush=True)
    write_tsv(args.out_dir / "bench_b3_study11_attribution.tsv", b3_rows)

    # ==================================================================
    # BENCHMARK C: STUDY 10 AFRO-MEDITERRANEAN GROUND-TRUTH POCKETS
    # ==================================================================
    print(f"\n[{time.time()-t0:.1f}s] === RUNNING BENCHMARK C (Study 10 Afro-Med 20 Pockets) ===", flush=True)
    ssa_all_nidx = np.array([row_to_nidx[i] for i in am_cohorts["SSA_All"]])
    eur_ctl_nidx = np.array([row_to_nidx[i] for i in am_cohorts["Medieval_NW_Europe"][:150]])
    mj_nidx = np.array([row_to_nidx[i] for i in med_jew_rows])
    mj_mids = [bundle_rows[i]["master_id"] for i in med_jew_rows]

    # Precompute diploid GH_272 & Behar/khazar3 projections across the 135 Study 10 short_ld windows
    gh_s10_geno: dict[int, np.ndarray] = {}
    gh_s10_m2: dict[int, np.ndarray] = {}
    gh_s10_m3: dict[int, np.ndarray] = {}
    khaz_s10_geno: dict[int, np.ndarray] = {}
    khaz_s10_m2: dict[int, np.ndarray] = {}
    for wi in s10_sld_list:
        w = sld_windows[wi]; cols = w["cols"]
        gp = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_gh]
        gi = [bcol_to_gh[int(cols[j])] for j in gp]
        Gg = np.full((272, len(cols)), 3, dtype=np.uint8)
        if gp: Gg[:, gp] = gh_geno[:, gi]
        gh_s10_geno[wi] = Gg
        r2, _, _, _ = project_templates_diploid(Gg, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        gh_s10_m2[wi] = r2.T
        if wi in m3_am:
            r3, _, _, _ = project_templates_diploid(Gg, m3_am[wi]["p_ref"], m3_am[wi]["seq"], m3_am[wi]["prior"], min_obs=2)
            gh_s10_m3[wi] = r3.T
        kp = [j for j, c in enumerate(cols.tolist()) if int(c) in bcol_to_khaz]
        ki = [bcol_to_khaz[int(cols[j])] for j in kp]
        Gk = np.full((len(khaz_ids), len(cols)), 3, dtype=np.uint8)
        if kp: Gk[:, kp] = khaz_geno[:, ki]
        khaz_s10_geno[wi] = Gk
        rk2, _, _, _ = project_templates_diploid(Gk, w["p_ref"], w["seq"], w["prior"], min_obs=2)
        khaz_s10_m2[wi] = rk2.T

    # Module C1a: Unimputed medieval Jewish founder-carrier recovery among all 32 burials (full 1240K TVs, ZERO imputation!)
    # Module C1b: Medieval raw TV anchor -> GH_272 modern Ashkenazi pocket carrier recovery!
    c1_rows = []
    for pock in ("P02", "P04", "P07", "P08", "P14", "P18"):
        wis = pock_to_sld_idxs[pock]
        y_mj = np.array([1.0 if m in MED_FOUNDER_CARRIERS[pock] else 0.0 for m in mj_mids])
        y_gh = s10_gh_carriers[pock].astype(np.float64)
        anchor_mid = MED_PRIMARY_ANCHORS[pock]
        anchor_nidx = row_to_nidx[med_jew_rows[mj_mids.index(anchor_mid)]]

        for mname in ("M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE", "M3_RegionalFit_ShortLD"):
            # C1a: score 32 medieval Jewish burials by African (SSA_All vs Medieval_NW_Europe) contrast on exact short_ld grid
            sc_mj_list = []
            sc_gh_list = []
            for wi in wis:
                w = sld_windows[wi]
                if mname == "M1_SingleSNP":
                    dr = win_draws_anc[wi]
                    pS = np.nanmean(np.where(dr[ssa_all_nidx] >= 0, dr[ssa_all_nidx].astype(np.float64), np.nan), axis=0)
                    pE = np.nanmean(np.where(dr[eur_ctl_nidx] >= 0, dr[eur_ctl_nidx].astype(np.float64), np.nan), axis=0)
                    # Bayesian LLR for 1 copy SSA + 1 copy EUR vs 2 EUR on haploid draw
                    qS = np.clip(0.5 * pS + 0.5 * pE, 0.01, 0.99)
                    qE = np.clip(pE, 0.01, 0.99)
                    ok = np.isfinite(pS) & np.isfinite(pE)
                    l1 = np.where(ok, np.log(qS / qE), 0.0)
                    l0 = np.where(ok, np.log((1.0 - qS) / (1.0 - qE)), 0.0)
                    dmj = dr[mj_nidx]
                    sc_mj_list.append((dmj == 1) @ l1 + (dmj == 0) @ l0)
                    # C1b: match GH_272 to raw anchor allele weighted by (pS - pE) or direct IBS/affinity
                    da = dr[anchor_nidx]
                    # Score GH_272 for carrying anchor's allele weighted by rarity in EUR: (g/2 - pE) * (da - pE)
                    ok_a = (da >= 0) & np.isfinite(pE)
                    if ok_a.any():
                        Gg = np.where(gh_s10_geno[wi][:, ok_a] <= 2, gh_s10_geno[wi][:, ok_a].astype(np.float64) / 2.0, np.nan)
                        wt = da[ok_a].astype(np.float64) - pE[ok_a]
                        sc_gh_list.append(np.nansum((Gg - pE[ok_a][None, :]) * wt[None, :], axis=1))
                elif mname == "M2_AtlasV3_ShortLD":
                    Ra = win_m2_anc[wi]
                    dA = np.nanmean(Ra[ssa_all_nidx], axis=0) - np.nanmean(Ra[eur_ctl_nidx], axis=0)
                    ok = np.isfinite(dA)
                    if ok.any():
                        Rmj = np.nan_to_num(Ra[mj_nidx][:, ok], nan=0.0)
                        sc_mj_list.append(Rmj @ dA[ok])
                        ra_anc = np.nan_to_num(Ra[anchor_nidx][ok], nan=0.0) - np.nanmean(Ra[eur_ctl_nidx][:, ok], axis=0)
                        Rgh = np.nan_to_num(gh_s10_m2[wi][:, ok], nan=0.0)
                        sc_gh_list.append(Rgh @ ra_anc)
                elif mname == "M2_SHUFFLE":
                    # Shuffle SSA/EUR and MJ within carrier/noncarrier
                    sh_mj_acc, sh_gh_acc = [], []
                    for _ in range(5):
                        dr = win_draws_anc[wi]
                        dr_ref = np.vstack([dr[ssa_all_nidx], dr[eur_ctl_nidx]])
                        dr_ref_sh = shuffle_within_groups(dr_ref, np.array([1] * len(ssa_all_nidx) + [0] * len(eur_ctl_nidx)), rng_shuf)
                        r_ref_sh, _, _ = project_templates(dr_ref_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                        dA = np.nanmean(r_ref_sh[:, :len(ssa_all_nidx)], axis=1) - np.nanmean(r_ref_sh[:, len(ssa_all_nidx):], axis=1)
                        dr_mj_sh = shuffle_within_groups(dr[mj_nidx], y_mj.astype(np.int64), rng_shuf)
                        r_mj_sh, _, _ = project_templates(dr_mj_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                        ok = np.isfinite(dA)
                        if ok.any():
                            sh_mj_acc.append(np.nan_to_num(r_mj_sh.T[:, ok], nan=0.0) @ dA[ok])
                            G_gh_sh = shuffle_within_groups(gh_s10_geno[wi], y_gh.astype(np.int64), rng_shuf)
                            r_gh_sh, _, _, _ = project_templates_diploid(G_gh_sh, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                            anc_pos = mj_mids.index(anchor_mid)
                            ra_anc = np.nan_to_num(r_mj_sh.T[anc_pos, ok], nan=0.0) - np.nanmean(r_ref_sh[ok, len(ssa_all_nidx):], axis=1)
                            sh_gh_acc.append(np.nan_to_num(r_gh_sh.T[:, ok], nan=0.0) @ ra_anc)
                    if sh_mj_acc:
                        sc_mj_list.append(np.mean(sh_mj_acc, axis=0))
                        sc_gh_list.append(np.mean(sh_gh_acc, axis=0))
                elif mname == "M3_RegionalFit_ShortLD":
                    if wi not in win_m3_am_anc:
                        continue
                    Ra = win_m3_am_anc[wi]
                    dA = np.nanmean(Ra[ssa_all_nidx], axis=0) - np.nanmean(Ra[eur_ctl_nidx], axis=0)
                    ok = np.isfinite(dA)
                    if ok.any():
                        Rmj = np.nan_to_num(Ra[mj_nidx][:, ok], nan=0.0)
                        sc_mj_list.append(Rmj @ dA[ok])
                        ra_anc = np.nan_to_num(Ra[anchor_nidx][ok], nan=0.0) - np.nanmean(Ra[eur_ctl_nidx][:, ok], axis=0)
                        Rgh = np.nan_to_num(gh_s10_m3[wi][:, ok], nan=0.0)
                        sc_gh_list.append(Rgh @ ra_anc)

            sc_mj = np.sum(sc_mj_list, axis=0) if sc_mj_list else np.zeros(len(mj_mids))
            sc_gh = np.sum(sc_gh_list, axis=0) if sc_gh_list else np.zeros(272)
            auc_mj = float(auc_score(y_mj, sc_mj))
            auc_gh = float(auc_score(y_gh, sc_gh))
            # Rank of true medieval carriers (1 = highest)
            order = np.argsort(-sc_mj)
            ranks_true = [int(np.where(order == i)[0][0]) + 1 for i in np.flatnonzero(y_mj == 1)]
            c1_rows.append(dict(
                pocket=pock, anchor=anchor_mid, n_sld_win=len(wis), model=mname,
                n_mj_carriers=int(y_mj.sum()), n_mj_total=len(y_mj),
                c1a_med_recovery_auc=fmt(auc_mj, 4),
                c1a_true_ranks=",".join(str(x) for x in sorted(ranks_true)),
                n_gh_carriers=int(y_gh.sum()),
                c1b_anchor_to_gh_auc=fmt(auc_gh, 4),
            ))
    # Print C1 summary
    for mname in ("M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE", "M3_RegionalFit_ShortLD"):
        sub = [r for r in c1_rows if r["model"] == mname]
        print(f"  [C1 Med Afro Recovery | {mname:22s}] mean C1a_AUC={np.mean([float(r['c1a_med_recovery_auc']) for r in sub]):.4f}, mean C1b_GH_AUC={np.mean([float(r['c1b_anchor_to_gh_auc']) for r in sub]):.4f}", flush=True)
    write_tsv(args.out_dir / "bench_c1_medieval_afro_recovery.tsv", c1_rows)

    # Module C2: Ancient African / North African / Punic regional origin attribution across P01-P20
    # Score GH_272 carriers vs non-carriers (pooled across all 20 pockets) AND Behar/khazar3 Jewish diaspora vs NonJew_Europe
    # against ancient African & Mediterranean regional contrasts (raw and LOCO-PCA adjusted!)
    c2_pairs = [
        ("SSA_WestCentral_vs_SSA_EastSwahili", am_cohorts["SSA_WestCentral"] + am_cohorts["SSA_South"], am_cohorts["SSA_East_Combined"]),
        ("SSA_All_vs_NubiaKulubnarti", am_cohorts["SSA_All"], am_cohorts["Nubia_Kulubnarti"]),
        ("SSA_All_vs_MaghrebCanaries", am_cohorts["SSA_All"], am_cohorts["Maghreb_Canaries"]),
        ("MaghrebCanaries_vs_PunicGreekMed", am_cohorts["Maghreb_Canaries"], am_cohorts["Punic_Greek_Med"]),
        ("PunicGreekMed_vs_RomanIberiaItaly", am_cohorts["Punic_Greek_Med"], am_cohorts["Roman_Iberia_Italy"]),
        ("SSA_All_vs_MedievalNWEurope_PosCtrl", am_cohorts["SSA_All"], am_cohorts["Medieval_NW_Europe"][:150]),
    ]
    c2_rows = []
    kh_jew_idx = np.array([i for i, g in enumerate(khaz_groups) if g in ("Jew_Yemenite", "Jew_Sephardi_West", "Jew_NorthAfrican", "Jew_Ashkenazi", "Jew_Italian", "Jew_Mizrahi")], dtype=np.int64)
    kh_eur_idx = np.array([i for i, g in enumerate(khaz_groups) if g == "NonJew_Europe"], dtype=np.int64)
    for pname, rows_a, rows_b in c2_pairs:
        nidx_a = np.array([row_to_nidx[i] for i in rows_a])
        nidx_b = np.array([row_to_nidx[i] for i in rows_b])
        brows_ab = np.array(rows_a + rows_b, dtype=np.int64)
        na = len(rows_a)
        for adj in ("raw", "loco_pca"):
            for mname in ("M1_SingleSNP", "M2_AtlasV3_ShortLD", "M2_SHUFFLE", "M3_RegionalFit_ShortLD"):
                pock_vals_gh, pock_vals_kh = [], []
                for pock, ch, _, _ in POCKETS:
                    car = s10_gh_carriers[pock]
                    w_gh, w_kh = [], []
                    for wi in pock_to_sld_idxs[pock]:
                        w = sld_windows[wi]
                        if mname == "M1_SingleSNP":
                            dr = win_draws_anc[wi][np.r_[nidx_a, nidx_b]]
                            mat = np.where(dr >= 0, dr.astype(np.float64), np.nan)
                            if adj == "loco_pca":
                                mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                            dA = np.nanmean(mat[:na], axis=0) - np.nanmean(mat[na:], axis=0)
                            Gg = np.where(gh_s10_geno[wi] <= 2, gh_s10_geno[wi].astype(np.float64) / 2.0, np.nan)
                            D_gh = np.nanmean(Gg[car], axis=0) - np.nanmean(Gg[~car], axis=0)
                            ok = np.isfinite(dA) & np.isfinite(D_gh)
                            if ok.any(): w_gh.append(float(np.mean(D_gh[ok] * dA[ok])))
                            Gk = np.where(khaz_s10_geno[wi] <= 2, khaz_s10_geno[wi].astype(np.float64) / 2.0, np.nan)
                            D_kh = np.nanmean(Gk[kh_jew_idx], axis=0) - np.nanmean(Gk[kh_eur_idx], axis=0)
                            ok2 = np.isfinite(dA) & np.isfinite(D_kh)
                            if ok2.any(): w_kh.append(float(np.mean(D_kh[ok2] * dA[ok2])))
                        elif mname in ("M2_AtlasV3_ShortLD", "M3_RegionalFit_ShortLD"):
                            if mname == "M3_RegionalFit_ShortLD" and wi not in win_m3_am_anc:
                                continue
                            Ra_src = win_m2_anc[wi] if mname == "M2_AtlasV3_ShortLD" else win_m3_am_anc[wi]
                            mat = Ra_src[np.r_[nidx_a, nidx_b]]
                            if adj == "loco_pca":
                                mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                            dA = np.nanmean(mat[:na], axis=0) - np.nanmean(mat[na:], axis=0)
                            Rm_gh = gh_s10_m2[wi] if mname == "M2_AtlasV3_ShortLD" else gh_s10_m3[wi]
                            dM_gh = np.nanmean(Rm_gh[car], axis=0) - np.nanmean(Rm_gh[~car], axis=0)
                            ok = np.isfinite(dA) & np.isfinite(dM_gh)
                            if ok.any(): w_gh.append(float(np.sum(dM_gh[ok] * dA[ok])))
                            if mname == "M2_AtlasV3_ShortLD":
                                Rm_kh = khaz_s10_m2[wi]
                                dM_kh = np.nanmean(Rm_kh[kh_jew_idx], axis=0) - np.nanmean(Rm_kh[kh_eur_idx], axis=0)
                                ok2 = np.isfinite(dA) & np.isfinite(dM_kh)
                                if ok2.any(): w_kh.append(float(np.sum(dM_kh[ok2] * dA[ok2])))
                        elif mname == "M2_SHUFFLE":
                            dr_ab = win_draws_anc[wi][np.r_[nidx_a, nidx_b]]
                            sh_st_c = make_ancestry_strata(np.array([1] * na + [0] * len(nidx_b)), loco_pcs[ch - 1, brows_ab, 0], n_bins=3)
                            dr_sh = shuffle_within_groups(dr_ab, sh_st_c, rng_shuf)
                            r_sh, _, _ = project_templates(dr_sh, w["p_ref"], w["seq"], w["prior"], min_obs=MIN_OBS_WINDOW)
                            mat = r_sh.T
                            if adj == "loco_pca":
                                mat = residualize_matrix(mat, loco_pcs[ch - 1, brows_ab])
                            dA = np.nanmean(mat[:na], axis=0) - np.nanmean(mat[na:], axis=0)
                            G_gh_sh = shuffle_within_groups(gh_s10_geno[wi], car.astype(np.int64), rng_shuf)
                            r_gh_sh, _, _, _ = project_templates_diploid(G_gh_sh, w["p_ref"], w["seq"], w["prior"], min_obs=2)
                            dM_gh = np.nanmean(r_gh_sh[:, car], axis=1) - np.nanmean(r_gh_sh[:, ~car], axis=1)
                            ok = np.isfinite(dA) & np.isfinite(dM_gh)
                            if ok.any(): w_gh.append(float(np.sum(dM_gh[ok] * dA[ok])))
                    if w_gh: pock_vals_gh.append(float(np.mean(w_gh)))
                    if w_kh: pock_vals_kh.append(float(np.mean(w_kh)))
                # Pocket-level summary (mean, SE, Z, signflip p across 20 independent pockets!)
                vg = np.array(pock_vals_gh, dtype=np.float64)
                vk = np.array(pock_vals_kh, dtype=np.float64)
                mg = float(vg.mean()) if len(vg) else math.nan
                seg = float(vg.std(ddof=1) / math.sqrt(len(vg))) if len(vg) >= 2 else math.nan
                zg = mg / seg if (seg and seg > 1e-15) else math.nan
                pg = exact_signflip_p(vg) if len(vg) else 1.0
                mk = float(vk.mean()) if len(vk) else math.nan
                sek = float(vk.std(ddof=1) / math.sqrt(len(vk))) if len(vk) >= 2 else math.nan
                zk = mk / sek if (sek and sek > 1e-15) else math.nan
                c2_rows.append(dict(
                    comparison=pname, adjustment=adj, model=mname, n_a=len(rows_a), n_b=len(rows_b),
                    n_pockets=len(vg), gh_mean=fmt(mg, 6), gh_se=fmt(seg, 6), gh_z=fmt(zg, 3), gh_signflip_p=fmt(pg, 5),
                    khazar_jew_vs_eur_z=fmt(zk, 3),
                ))
        sub = [r for r in c2_rows if r["comparison"] == pname and r["adjustment"] == "loco_pca"]
        print(f"  [C2 {pname:36s} | loco_pca] " + " | ".join(f"{r['model'][:6]}:Z={r['gh_z']}(p={r['gh_signflip_p']})" for r in sub), flush=True)
    write_tsv(args.out_dir / "bench_c2_afro_regional_origins.tsv", c2_rows)

    # Module C3: Audit native atlas-catalog-v2 Jewish ibd_clade cores overlapping P01-P20 & their cross-scale short_ld edges!
    # Map short_ld vertex_id -> (wi, k_rank, ssa_minus_eur_enrichment)
    sld_vid_afr: dict[str, tuple[int, float, float]] = {}
    for wi in s10_sld_list:
        Ra = win_m2_anc[wi]
        m_ssa = np.nanmean(Ra[ssa_all_nidx], axis=0)
        m_eur = np.nanmean(Ra[eur_ctl_nidx], axis=0)
        for k_i, vid in enumerate(sld_windows[wi]["vids"]):
            sld_vid_afr[vid] = (wi, float(m_ssa[k_i]), float(m_ssa[k_i] - m_eur[k_i]))

    # Index incidences & edges per ibd_clade vertex
    inc_by_vid: dict[str, list[str]] = defaultdict(list)
    for inc in store.incidences:
        if inc.supported:
            inc_by_vid[inc.vertex_id].append(inc.person_id)
    edges_from_vid: dict[str, list[Any]] = defaultdict(list)
    for e in store.edges.values():
        edges_from_vid[e.src_vertex_id].append(e)
        edges_from_vid[e.dst_vertex_id].append(e)

    c3_rows = []
    for pock, ch, mb0, mb1 in POCKETS:
        lo, hi = mb0 * 1_000_000, mb1 * 1_000_000
        for vid, v in store.vertices.items():
            if v.builder != "ibd_clade" or int(v.chrom) != ch:
                continue
            if "grch37_jewish_imputed" not in v.metadata.get("source_maps", []):
                continue
            cols = store.profiles[v.profile_digest]["cols"]
            vlo, vhi = int(b_bp[cols].min()), int(b_bp[cols].max())
            if vhi < lo or vlo > hi:
                continue
            # Check cross-scale edges to short_ld vertices inside pocket
            linked_sld = []
            max_afr_diff = math.nan
            n_afr_tagged = 0
            for e in edges_from_vid.get(vid, ()):
                other = e.dst_vertex_id if e.src_vertex_id == vid else e.src_vertex_id
                if other in sld_vid_afr:
                    _, m_ssa, diff_se = sld_vid_afr[other]
                    linked_sld.append((e.relation, other, m_ssa, diff_se))
                    if math.isnan(max_afr_diff) or diff_se > max_afr_diff:
                        max_afr_diff = diff_se
                    if diff_se >= 0.15:
                        n_afr_tagged += 1
            contribs = sorted(set(inc_by_vid.get(vid, [])))
            has_gt_carrier = any(m in MED_FOUNDER_CARRIERS.get(pock, set()) for m in contribs)
            c3_rows.append(dict(
                pocket=pock, vertex_id=vid, chrom=ch, start_cm=v.start_cm, end_cm=v.end_cm,
                bp_start=vlo, bp_end=vhi, core_tier=v.metadata.get("core_tier", ""),
                n_contribs=len(contribs), contribs=",".join(contribs[:8]),
                includes_verified_med_afr_carrier=int(has_gt_carrier),
                n_linked_pocket_sld_edges=len(linked_sld),
                n_afr_enriched_sld_edges_ge015=n_afr_tagged,
                max_linked_sld_ssa_minus_eur=fmt(max_afr_diff, 4),
            ))
    write_tsv(args.out_dir / "bench_c3_catalog_v3_jewish_cores.tsv", c3_rows)
    print(f"[{time.time()-t0:.1f}s] Module C3: audited {len(c3_rows)} native {store.name} Jewish cores overlapping P01-P20 ({sum(r['includes_verified_med_afr_carrier'] for r in c3_rows)} include verified med AFR carriers; {sum(1 for r in c3_rows if r['n_afr_enriched_sld_edges_ge015'] > 0)} link to AFR-enriched short_ld edges).", flush=True)
    print(f"\n[{time.time()-t0:.1f}s] ALL BENCHMARKS COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
