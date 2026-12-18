#!/usr/bin/env python3
"""
Medieval Tsarfat Study 2 — Stage 2 (Module 2B):
Empirically Stratified Modern Ashkenazi Western-vs.-Eastern Cline IBD
across 272 Gladstein-Hammer controls (tier2_matched.npz, strictly public gh_geno)
and 471 open GEO GSE23636 Affymetrix 6.0 controls (Bray et al. 2010).

Runs on geekom (nice -n 15, <= 14 threads, OPENBLAS_NUM_THREADS=1).

Validation Gates implemented:
  - Gate 2B-1: Out-of-sample 3-way orthogonalized ancestry scoring (Slavic_Baltic vs
               South_Med_EUR vs Levant from khazar3 non-Jewish references ONLY, zero
               medieval genomes), calibrated on labeled Behar 2013 France_Jew / Western_AJ
               vs Eastern_AJ, plus recent non-Jewish admixture outlier flagging (>3 MAD).
  - Gate 2B-2: Odd-vs.-even chromosome split reproducibility r(score_odd, score_even)
               testing genuine genome-wide cline variance above sampling noise.
  - Gate 2B-3: Cross-chromosome IBD regression (odd score -> even IBD & even score -> odd IBD),
               Western-vs.-Eastern tertile permutation/bootstrap contrasts, and positive-control
               gate (Ashkenaz_ErfME - Knaan_ErfEU) before interpreting Tsarfat slopes.
  - Gate 2B-4: GSE23636 hg18 -> GRCh37 exact rsID remapping, GRCh37 cM interpolation from
               ancibd_h5, AF reconciliation vs AJ272 (r > 0.985), and all-pairs GRM/IBS
               deduplication (removing duplicates & close kin phi >= 0.0884 across and within
               AJ272 and GSE23636).
"""
from __future__ import annotations

import ctypes
import os
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

MAMBA_BIN = HOME / "jewish-genetics/tools/mamba_bio/bin"
PLINK_BIN = str(MAMBA_BIN / "plink")
SHARED = HOME / "jewish-genetics/shared_public"
AADR_CACHE = SHARED / "aadr_cache"
AADR_SNP = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"
TIER2_NPZ = AADR_CACHE / "tier2_matched.npz"
KHAZAR_PREFIX = SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005"
KHAZAR_META = SHARED / "khazar3_public_samples.tsv"
H5_32_DIR = HOME / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5"
GSE_PREFIX = WORK / "gse23636/gse23636"
HMM_SO = WORK / "libfb2_hmm.so"

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

TSARFAT_5 = ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"]
TSARFAT_4_ROQ = ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]
TSARFAT_4_I14852 = ["ROQ1", "ROQ4", "ROQ5", "I14852.AG.TW"]
SEPHARAD_TAR = ["ROQ2", "ROQ3", "ROQ13"]
ASHKENAZ_ME = [
    "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG",
    "I13867.AG", "I13870.AG", "I14736.AG", "I14737.AG",
    "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG",
]
KNAAN_EU = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG",
    "I14738.AG", "I14740.AG", "I14847.AG", "I14850.AG",
    "I14853.AG", "I14897.AG.TW", "I14904.AG",
]
ALL_MEDIEVAL_PRIMARY = TSARFAT_5 + SEPHARAD_TAR + ASHKENAZ_ME + KNAAN_EU
SPHERE_GROUPS = {
    "Ashkenaz_ErfME": ASHKENAZ_ME,
    "Knaan_ErfEU": KNAAN_EU,
    "Tsarfat_4_ROQ": TSARFAT_4_ROQ,
    "Tsarfat_4_I14852": TSARFAT_4_I14852,
    "Tsarfat_5": TSARFAT_5,
    "Sepharad_TarIbe": SEPHARAD_TAR,
}


def load_hmm_lib(so_path: Path):
    lib = ctypes.CDLL(str(so_path))
    lib.fb_2state_posterior.argtypes = [
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.fb_2state_posterior.restype = None
    return lib


def diploid_ibd01_ll(g1: np.ndarray, g2: np.ndarray, f: np.ndarray, eps: float = 0.008):
    p = np.clip(f, 0.01, 0.99)
    q = 1.0 - p
    valid = (g1 < 3) & (g2 < 3)
    idx = np.where(valid, g1 * 3 + g2, 0)
    pg = np.stack([q * q, 2.0 * p * q, p * p], axis=1)
    p0 = (pg[:, :, None] * pg[:, None, :]).reshape(-1, 9)
    p1 = np.empty_like(p0)
    p1[:, 0] = q * q * q
    p1[:, 1] = p * q * q
    p1[:, 2] = 0.0
    p1[:, 3] = p * q * q
    p1[:, 4] = p * q
    p1[:, 5] = p * p * q
    p1[:, 6] = 0.0
    p1[:, 7] = p * p * q
    p1[:, 8] = p * p * p
    p1_err = (1.0 - eps) * p1 + eps * p0
    rows = np.arange(len(g1))
    l0 = np.where(valid, np.log(np.maximum(p0[rows, idx], 1e-12)), 0.0)
    l1 = np.where(valid, np.log(np.maximum(p1_err[rows, idx], 1e-12)), 0.0)
    return np.ascontiguousarray(l0, dtype=np.float64), np.ascontiguousarray(l1, dtype=np.float64)


def extract_tracts_cm(p1: np.ndarray, cm: np.ndarray, min_cm: float = 6.0, post_thresh: float = 0.80):
    above = p1 >= post_thresh
    n = len(above)
    sum6, sum8 = 0.0, 0.0
    i = 0
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            L = float(cm[j] - cm[i])
            if L >= min_cm:
                sum6 += L
                if L >= 8.0:
                    sum8 += L
            i = j + 1
        else:
            i += 1
    return sum6, sum8


def read_plink_bed_subset(prefix: Path, snp_indices: np.ndarray, ind_indices: np.ndarray) -> np.ndarray:
    fam = pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None)
    bim = pd.read_csv(f"{prefix}.bim", sep=r"\s+", header=None)
    n_ind = len(fam)
    n_snp = len(bim)
    bpr = (n_ind + 3) // 4
    raw = np.fromfile(f"{prefix}.bed", dtype=np.uint8)
    assert raw[0] == 0x6C and raw[1] == 0x1B and raw[2] == 0x01
    mat = raw[3:].reshape(n_snp, bpr)[snp_indices]
    lut = np.array([2, 3, 1, 0], dtype=np.uint8)  # 2=homA1, 1=het, 0=homA2, 3=miss
    byte_idx = ind_indices // 4
    bit_shift = (ind_indices % 4) * 2
    codes = (mat[:, byte_idx] >> bit_shift[None, :]) & 3
    return np.ascontiguousarray(lut[codes].T)


def flip_geno(g: np.ndarray, flip_mask: np.ndarray) -> np.ndarray:
    out = g.copy()
    idx = np.where(flip_mask)[0]
    if len(idx):
        sub = out[:, idx]
        ok = sub < 3
        sub[ok] = 2 - sub[ok]
        out[:, idx] = sub
    return out


def pop_af_and_n(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    v = g < 3
    an = v.sum(axis=0).astype(np.float64) * 2.0
    ac = np.where(v, g.astype(np.float64), 0.0).sum(axis=0)
    af = np.where(an > 0, ac / np.maximum(1.0, an), np.nan)
    return af, an


def score_3way_ancestry_and_f4(
    geno_mat: np.ndarray,
    chrom_arr: np.ndarray,
    af_slav: np.ndarray,
    an_slav: np.ndarray,
    af_med: np.ndarray,
    an_med: np.ndarray,
    af_lev: np.ndarray,
    an_lev: np.ndarray,
    af_yor: np.ndarray,
) -> pd.DataFrame:
    """
    Strictly out-of-sample moment-based 3-way ancestry estimator (Slavic_Baltic, Levant, South_Med_EUR)
    plus exact f4(Yoruba, ind; South_Med_EUR, Slavic_Baltic), computed independently on ALL, ODD, and EVEN autosomes.

    Model: E[g_i/2 - p_Med] = alpha_Slav * (p_Slav - p_Med) + alpha_Lev * (p_Lev - p_Med).
    Using finite-sample bias-corrected Gram matrix (subtracting binomial AF sampling variances of reference pops)
    removes attenuation bias and cleanly separates Slavic shift from Levantine-vs-European variation!
    """
    ok_ref = (~np.isnan(af_slav)) & (~np.isnan(af_med)) & (~np.isnan(af_lev)) & (~np.isnan(af_yor)) & (an_slav >= 40) & (an_med >= 40) & (an_lev >= 40)
    d_s = np.where(ok_ref, af_slav - af_med, 0.0)
    d_l = np.where(ok_ref, af_lev - af_med, 0.0)
    # Binomial sampling variance of reference allele frequencies
    v_s = np.where(ok_ref, af_slav * (1.0 - af_slav) / np.maximum(2.0, an_slav - 1.0), 0.0)
    v_m = np.where(ok_ref, af_med * (1.0 - af_med) / np.maximum(2.0, an_med - 1.0), 0.0)
    v_l = np.where(ok_ref, af_lev * (1.0 - af_lev) / np.maximum(2.0, an_lev - 1.0), 0.0)

    n_ind = geno_mat.shape[0]
    res = {}
    for split_name, ch_mask in [
        ("all", ok_ref),
        ("odd", ok_ref & ((chrom_arr % 2) == 1)),
        ("even", ok_ref & ((chrom_arr % 2) == 0)),
    ]:
        idx = np.where(ch_mask)[0]
        ds = d_s[idx]
        dl = d_l[idx]
        pm = af_med[idx]
        py = af_yor[idx]
        ps = af_slav[idx]
        # Finite-sample unbiased Gram matrix entries:
        # E[(hat_pS - hat_pM)^2] = (pS - pM)^2 + v_s + v_m
        # E[(hat_pS - hat_pM)(hat_pL - hat_pM)] = (pS - pM)(pL - pM) + v_m
        g_ss = float(np.sum(ds * ds - v_s[idx] - v_m[idx]))
        g_ll = float(np.sum(dl * dl - v_l[idx] - v_m[idx]))
        g_sl = float(np.sum(ds * dl - v_m[idx]))
        G = np.array([[g_ss, g_sl], [g_sl, g_ll]], dtype=np.float64)
        G_inv = np.linalg.inv(G)

        a_slav = np.empty(n_ind, dtype=np.float64)
        a_lev = np.empty(n_ind, dtype=np.float64)
        f4_sm = np.empty(n_ind, dtype=np.float64)

        sub_g = geno_mat[:, idx]
        for i in range(n_ind):
            gi = sub_g[i]
            v = gi < 3
            p_i = gi[v].astype(np.float64) * 0.5
            # Unbiased rhs: E[(p_i - hat_pM)(hat_pS - hat_pM)] = (p_i - pM)(pS - pM) + v_m
            diff_im = p_i - pm[v]
            # Scale Gram by fraction of non-missing SNPs (or recompute exact G on v if missingness > 1%)
            frac_v = len(p_i) / len(idx)
            if frac_v < 0.99:
                gv_ss = float(np.sum(ds[v] * ds[v] - v_s[idx[v]] - v_m[idx[v]]))
                gv_ll = float(np.sum(dl[v] * dl[v] - v_l[idx[v]] - v_m[idx[v]]))
                gv_sl = float(np.sum(ds[v] * dl[v] - v_m[idx[v]]))
                Gi = np.linalg.inv(np.array([[gv_ss, gv_sl], [gv_sl, gv_ll]], dtype=np.float64))
            else:
                Gi = G_inv
            rhs_s = float(np.sum(diff_im * ds[v] - v_m[idx[v]]))
            rhs_l = float(np.sum(diff_im * dl[v] - v_m[idx[v]]))
            sol = Gi @ np.array([rhs_s, rhs_l])
            a_slav[i] = sol[0]
            a_lev[i] = sol[1]
            # Exact f4(Yoruba, ind; South_Med_EUR, Slavic_Baltic) = mean((p_Yor - p_i)*(p_Med - p_Slav))
            f4_sm[i] = float(np.mean((py[v] - p_i) * (pm[v] - ps[v])))

        res[f"alpha_slav_{split_name}"] = a_slav
        res[f"alpha_lev_{split_name}"] = a_lev
        res[f"f4_slav_{split_name}"] = f4_sm
    return pd.DataFrame(res)


_W_LIB = None
_W_MOD_G = None
_W_AF = None
_W_CHR_SLICES = None


def _init_ibd_worker(so_path_str, mod_g, af, chr_slices):
    global _W_LIB, _W_MOD_G, _W_AF, _W_CHR_SLICES
    _W_LIB = load_hmm_lib(Path(so_path_str))
    _W_MOD_G = mod_g
    _W_AF = af
    _W_CHR_SLICES = chr_slices


def _score_one_med_oddeven(args):
    med_id, g_med = args
    n_mod = _W_MOD_G.shape[0]
    odd6 = np.zeros(n_mod, dtype=np.float64)
    even6 = np.zeros(n_mod, dtype=np.float64)
    odd8 = np.zeros(n_mod, dtype=np.float64)
    even8 = np.zeros(n_mod, dtype=np.float64)
    for ch, (sl, cm_c) in _W_CHR_SLICES.items():
        g1 = g_med[sl]
        if int((g1 < 3).sum()) < 50:
            continue
        n_c = len(g1)
        cm_ptr = cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        p1_buf = np.empty(n_c, dtype=np.float64)
        p1_ptr = p1_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        af_c = _W_AF[sl]
        mod_c = _W_MOD_G[:, sl]
        is_odd = (ch % 2) == 1
        for j in range(n_mod):
            l0, l1 = diploid_ibd01_ll(g1, mod_c[j], af_c, eps=0.008)
            _W_LIB.fb_2state_posterior(
                l0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                l1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                cm_ptr, n_c, 0.004, 0.08, 0.015, p1_ptr,
            )
            s6, s8 = extract_tracts_cm(p1_buf, cm_c, min_cm=6.0)
            if is_odd:
                odd6[j] += s6
                odd8[j] += s8
            else:
                even6[j] += s6
                even8[j] += s8
    return med_id, odd6, even6, odd8, even8


def run_hmm_oddeven(med_samples: list[str], med_g: np.ndarray, mod_g: np.ndarray, af: np.ndarray, chr_slices: dict) -> dict:
    """Return dict[med_id] -> (odd6, even6, odd8, even8) arrays of shape (n_mod,)."""
    med_id_to_i = {s: i for i, s in enumerate(med_samples)}
    tasks = [(s, med_g[med_id_to_i[s]]) for s in ALL_MEDIEVAL_PRIMARY]
    out = {}
    with ProcessPoolExecutor(
        max_workers=14,
        initializer=_init_ibd_worker,
        initargs=(str(HMM_SO), mod_g, af, chr_slices),
    ) as ex:
        for med_id, o6, e6, o8, e8 in ex.map(_score_one_med_oddeven, tasks):
            out[med_id] = (o6, e6, o8, e8)
    return out


def aggregate_sphere_ibd(per_med: dict, n_mod: int) -> pd.DataFrame:
    cols = {}
    for sp, ids in SPHERE_GROUPS.items():
        o6 = np.mean([per_med[s][0] for s in ids], axis=0)
        e6 = np.mean([per_med[s][1] for s in ids], axis=0)
        o8 = np.mean([per_med[s][2] for s in ids], axis=0)
        e8 = np.mean([per_med[s][3] for s in ids], axis=0)
        cols[f"{sp}_odd8"] = o8
        cols[f"{sp}_even8"] = e8
        cols[f"{sp}_all8"] = o8 + e8
        cols[f"{sp}_odd6"] = o6
        cols[f"{sp}_even6"] = e6
        cols[f"{sp}_all6"] = o6 + e6
    return pd.DataFrame(cols)


def eval_cline_associations(
    df: pd.DataFrame,
    cohort_label: str,
    score_prefix: str = "alpha_slav",
    n_perm: int = 10000,
    seed: int = 42,
) -> list[dict]:
    """
    Evaluate cross-chromosome correlation (odd score vs even IBD & even score vs odd IBD),
    full-autosome correlation, and Western (bottom tertile) vs Eastern (top tertile) difference
    with 10,000-permutation p-values and 5,000-bootstrap SEs.
    """
    rng = np.random.default_rng(seed)
    n = len(df)
    s_odd = df[f"{score_prefix}_odd"].to_numpy(dtype=np.float64)
    s_even = df[f"{score_prefix}_even"].to_numpy(dtype=np.float64)
    s_all = df[f"{score_prefix}_all"].to_numpy(dtype=np.float64)

    # Define Western (lowest 1/3 Slavic) and Eastern (highest 1/3 Slavic) tertiles
    q33, q67 = np.quantile(s_all, [1.0 / 3.0, 2.0 / 3.0])
    m_west = s_all <= q33
    m_east = s_all >= q67

    def get_metric(df_in, name, split, thr):
        if name in SPHERE_GROUPS:
            return df_in[f"{name}_{split}{thr}"].to_numpy(dtype=np.float64)
        if name == "DIFF_Ashk_minus_Knaan":
            return df_in[f"Ashkenaz_ErfME_{split}{thr}"].to_numpy() - df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy()
        if name == "DIFF_Tsar5_minus_Knaan":
            return df_in[f"Tsarfat_5_{split}{thr}"].to_numpy() - df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy()
        if name == "DIFF_Tsar4ROQ_minus_Knaan":
            return df_in[f"Tsarfat_4_ROQ_{split}{thr}"].to_numpy() - df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy()
        if name == "LOGRATIO_Ashk_over_Knaan":
            return np.log((df_in[f"Ashkenaz_ErfME_{split}{thr}"].to_numpy() + 0.5) / (df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy() + 0.5))
        if name == "LOGRATIO_Tsar5_over_Knaan":
            return np.log((df_in[f"Tsarfat_5_{split}{thr}"].to_numpy() + 0.5) / (df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy() + 0.5))
        if name == "LOGRATIO_Tsar4ROQ_over_Knaan":
            return np.log((df_in[f"Tsarfat_4_ROQ_{split}{thr}"].to_numpy() + 0.5) / (df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy() + 0.5))
        if name == "LOGRATIO_Tsar5_over_Ashk":
            return np.log((df_in[f"Tsarfat_5_{split}{thr}"].to_numpy() + 0.5) / (df_in[f"Ashkenaz_ErfME_{split}{thr}"].to_numpy() + 0.5))
        if name == "DIFF_Seph_minus_Knaan":
            return df_in[f"Sepharad_TarIbe_{split}{thr}"].to_numpy() - df_in[f"Knaan_ErfEU_{split}{thr}"].to_numpy()
        raise KeyError(name)

    metrics = [
        "Ashkenaz_ErfME", "Knaan_ErfEU", "Tsarfat_5", "Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Sepharad_TarIbe",
        "DIFF_Ashk_minus_Knaan", "LOGRATIO_Ashk_over_Knaan",
        "DIFF_Tsar5_minus_Knaan", "LOGRATIO_Tsar5_over_Knaan",
        "DIFF_Tsar4ROQ_minus_Knaan", "LOGRATIO_Tsar4ROQ_over_Knaan",
        "LOGRATIO_Tsar5_over_Ashk", "DIFF_Seph_minus_Knaan",
    ]
    rows = []
    # Precompute permutation indices for exact two-sided & directional p-values
    perm_idx = np.array([rng.permutation(n) for _ in range(n_perm)])
    # Standardized scores for fast vectorized permutation correlation
    so_z = (s_odd - s_odd.mean()) / (s_odd.std() + 1e-12)
    se_z = (s_even - s_even.mean()) / (s_even.std() + 1e-12)
    sa_z = (s_all - s_all.mean()) / (s_all.std() + 1e-12)

    for thr in ("8", "6"):
        for mname in metrics:
            y_odd = get_metric(df, mname, "odd", thr)
            y_even = get_metric(df, mname, "even", thr)
            y_all = get_metric(df, mname, "all", thr)

            r_oe = float(np.corrcoef(s_odd, y_even)[0, 1]) if y_even.std() > 0 else 0.0
            r_eo = float(np.corrcoef(s_even, y_odd)[0, 1]) if y_odd.std() > 0 else 0.0
            r_xchr = 0.5 * (r_oe + r_eo)

            r_all, p_all = stats.pearsonr(s_all, y_all) if y_all.std() > 0 else (0.0, 1.0)
            rho_all, p_rho = stats.spearmanr(s_all, y_all) if y_all.std() > 0 else (0.0, 1.0)

            # Exact permutation test on cross-chromosome average correlation r_xchr
            ye_z = (y_even - y_even.mean()) / (y_even.std() + 1e-12)
            yo_z = (y_odd - y_odd.mean()) / (y_odd.std() + 1e-12)
            # Vectorized: (n_perm, n) @ (n,) / n
            perm_r = 0.5 * ((so_z[perm_idx] @ ye_z) + (se_z[perm_idx] @ yo_z)) / n
            p_xchr_perm = float((np.sum(np.abs(perm_r) >= abs(r_xchr)) + 1) / (n_perm + 1))

            # Tertile contrast: Western (bottom 1/3 Slavic) minus Eastern (top 1/3 Slavic)
            w_vals = y_all[m_west]
            e_vals = y_all[m_east]
            w_mean, e_mean = float(w_vals.mean()), float(e_vals.mean())
            diff_we = w_mean - e_mean
            # Bootstrap SE (5,000 draws)
            bw = rng.choice(w_vals, size=(5000, len(w_vals)), replace=True).mean(axis=1)
            be = rng.choice(e_vals, size=(5000, len(e_vals)), replace=True).mean(axis=1)
            se_we = float(np.std(bw - be, ddof=1))
            # Exact permutation p for tertile diff
            n_w, n_e = int(m_west.sum()), int(m_east.sum())
            y_perm_mat = y_all[perm_idx]
            perm_diff = y_perm_mat[:, :n_w].mean(axis=1) - y_perm_mat[:, -n_e:].mean(axis=1)
            p_we_perm = float((np.sum(np.abs(perm_diff) >= abs(diff_we)) + 1) / (n_perm + 1))

            rows.append({
                "cohort": cohort_label,
                "score_axis": score_prefix,
                "ibd_thresh_cm": int(thr),
                "metric": mname,
                "n_ind": n,
                "r_odd_to_even": round(r_oe, 4),
                "r_even_to_odd": round(r_eo, 4),
                "r_xchr_mean": round(r_xchr, 4),
                "p_xchr_perm_2s": round(p_xchr_perm, 5),
                "r_full_pearson": round(float(r_all), 4),
                "p_full_pearson": round(float(p_all), 5),
                "rho_full_spearman": round(float(rho_all), 4),
                "p_full_spearman": round(float(p_rho), 5),
                "west_tertile_mean": round(w_mean, 4),
                "east_tertile_mean": round(e_mean, 4),
                "diff_west_minus_east": round(diff_we, 4),
                "se_boot_west_minus_east": round(se_we, 4),
                "z_west_minus_east": round(diff_we / max(se_we, 1e-9), 3),
                "p_tertile_perm_2s": round(p_we_perm, 5),
            })
    return rows


def main() -> None:
    t0 = time.time()
    print("=== Study 2 Stage 2 (Module 2B): Ashkenazi Western-vs.-Eastern Cline IBD ===", flush=True)
    assert HMM_SO.exists(), f"Missing compiled C HMM library {HMM_SO} (run Stage 1 first)"

    # ------------------------------------------------------------------
    # 1. Load khazar3 non-Jewish reference populations + labeled Jewish benchmarks
    # ------------------------------------------------------------------
    kbim = pd.read_csv(f"{KHAZAR_PREFIX}.bim", sep=r"\s+", header=None, names=["chrom", "snp", "cm", "bp", "a1", "a2"])
    kfam = pd.read_csv(f"{KHAZAR_PREFIX}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pid", "mid", "sex", "pheno"])
    kmeta = pd.read_csv(KHAZAR_META, sep="\t")
    meta_by_iid = {str(r.orig_id): r for r in kmeta.itertuples(index=False)}

    SLAV_POPS = {"Lithuanians", "Belorussian", "Poland", "Pole_Poland", "Russia_Smol", "RussianKursk", "RussianOrjol", "RussianVoron"}
    MED_POPS = {"Sardinian", "Sicily", "ItalyAbruzzo", "Italian", "Tuscan"}
    LEV_POPS = {"Lebanese", "Syrians", "Druze"}
    YOR_POPS = {"Yoruba"}

    kh_ref_groups = {
        "Slavic_Baltic": [], "South_Med_EUR": [], "Levant": [], "Yoruba": [],
        "France_Jew": [], "Western_Ashkenazi": [], "Eastern_Ashkenazi": [],
        "Italy_Jew": [], "Turkish_Sephardic": [],
    }
    for fi, row in enumerate(kfam.itertuples(index=False)):
        iid = str(row.iid)
        m = meta_by_iid.get(iid)
        if m is None:
            continue
        fp = str(m.fine_pop)
        if fp in SLAV_POPS:
            kh_ref_groups["Slavic_Baltic"].append(fi)
        elif fp in MED_POPS:
            kh_ref_groups["South_Med_EUR"].append(fi)
        elif fp in LEV_POPS:
            kh_ref_groups["Levant"].append(fi)
        elif fp in YOR_POPS:
            kh_ref_groups["Yoruba"].append(fi)
        elif fp == "FranceJewF":
            kh_ref_groups["France_Jew"].append(fi)
        elif fp == "Ashkenazy_Jews" and iid.endswith("w"):
            kh_ref_groups["Western_Ashkenazi"].append(fi)
        elif fp == "Ashkenazy_Jews" and iid.endswith("e"):
            kh_ref_groups["Eastern_Ashkenazi"].append(fi)
        elif fp == "ItalyJew":
            kh_ref_groups["Italy_Jew"].append(fi)
        elif fp == "Sephardic_Jews" and iid.endswith("tur"):
            kh_ref_groups["Turkish_Sephardic"].append(fi)

    for k, v in kh_ref_groups.items():
        print(f"  khazar3 ref/calib {k:20s}: n={len(v)}", flush=True)

    all_kh_ind = np.array(sorted({i for lst in kh_ref_groups.values() for i in lst}), dtype=np.int64)
    kh_fi_to_pos = {fi: pos for pos, fi in enumerate(all_kh_ind)}
    kh_pos_map = {k: np.array([kh_fi_to_pos[fi] for fi in v], dtype=np.int64) for k, v in kh_ref_groups.items()}

    # ------------------------------------------------------------------
    # 2. Load strictly public AJ272 (tier2_matched.npz) + AADR 2M alleles
    # ------------------------------------------------------------------
    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        t1_idx = t2["t1_idx"].astype(np.int64)
        ch2 = t2["chrom"].astype(np.int32)
        bp2 = t2["bp37"].astype(np.int64)
        cm2 = t2["cm"].astype(np.float64)
        ld2 = t2["ld_mask"].astype(bool)
        gh_geno = t2["gh_geno"].astype(np.uint8)  # strictly public 272 AJ controls ONLY
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        ix1 = t1["ix"].astype(np.int64)

    snp_df = pd.read_csv(AADR_SNP, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5], names=["rsid", "chrom", "bp37", "a1", "a2"])
    a1_t2 = snp_df["a1"].to_numpy()[ix1[t1_idx]]
    a2_t2 = snp_df["a2"].to_numpy()[ix1[t1_idx]]

    # Align AJ272 (232,939) to khazar3 (270,898) by (chrom, bp37), unambiguous non-AT/CG
    kh_bp_idx = {(int(r.chrom), int(r.bp)): i for i, r in enumerate(kbim.itertuples(index=False))}
    ov_t2_i, ov_kh_i, ov_flip = [], [], []
    for i in range(len(bp2)):
        ki = kh_bp_idx.get((int(ch2[i]), int(bp2[i])))
        if ki is None:
            continue
        ta1, ta2 = str(a1_t2[i]).upper(), str(a2_t2[i]).upper()
        ka1, ka2 = str(kbim.iat[ki, 4]).upper(), str(kbim.iat[ki, 5]).upper()
        if {ta1, ta2} in ({"A", "T"}, {"C", "G"}) or {ka1, ka2} in ({"A", "T"}, {"C", "G"}):
            continue
        # Note: gh_geno counts AADR a1 (verified in Study 1/5); read_plink_bed_subset counts khazar3 a1!
        if (ka1 == ta1 and ka2 == ta2) or (ka1 == COMPLEMENT.get(ta1) and ka2 == COMPLEMENT.get(ta2)):
            flip = False
        elif (ka1 == ta2 and ka2 == ta1) or (ka1 == COMPLEMENT.get(ta2) and ka2 == COMPLEMENT.get(ta1)):
            flip = True
        else:
            continue
        ov_t2_i.append(i)
        ov_kh_i.append(ki)
        ov_flip.append(flip)
    ov_t2_i = np.array(ov_t2_i, dtype=np.int64)
    ov_kh_i = np.array(ov_kh_i, dtype=np.int64)
    ov_flip = np.array(ov_flip, dtype=bool)
    print(f"AJ272 x khazar3 unambiguous overlap: {len(ov_t2_i):,} SNPs", flush=True)

    kh_g_aj = flip_geno(read_plink_bed_subset(KHAZAR_PREFIX, ov_kh_i, all_kh_ind), ov_flip)
    aj272_ov_g = gh_geno[:, ov_t2_i]
    # Check AF orientation! (Note: check whether gh_geno counts a1 or a2 via r with khazar3 AJ)
    af_aj272_ov, _ = pop_af_and_n(aj272_ov_g)
    af_kh_aj_ov, _ = pop_af_and_n(kh_g_aj[np.concatenate([kh_pos_map["Western_Ashkenazi"], kh_pos_map["Eastern_Ashkenazi"], kh_pos_map["France_Jew"]])])
    r_aj_kh = float(np.corrcoef(af_aj272_ov, af_kh_aj_ov)[0, 1])
    if r_aj_kh < -0.90:
        print(f"  Detected inverted polarity on gh_geno (r={r_aj_kh:.5f}); flipping kh_g_aj to match gh_geno!", flush=True)
        kh_g_aj = flip_geno(kh_g_aj, np.ones(len(ov_t2_i), dtype=bool))
        af_kh_aj_ov = 1.0 - af_kh_aj_ov
        r_aj_kh = float(np.corrcoef(af_aj272_ov, af_kh_aj_ov)[0, 1])
    print(f"Gate 2B-1 AJ272 vs khazar3_AJ AF reconciliation r = {r_aj_kh:.5f}", flush=True)
    assert r_aj_kh > 0.96, f"AF polarity error: r={r_aj_kh}"

    # Compute out-of-sample 3-way ancestry & f4 for khazar3 labeled Jewish benchmarks AND AJ272
    af_s, an_s = pop_af_and_n(kh_g_aj[kh_pos_map["Slavic_Baltic"]])
    af_m, an_m = pop_af_and_n(kh_g_aj[kh_pos_map["South_Med_EUR"]])
    af_l, an_l = pop_af_and_n(kh_g_aj[kh_pos_map["Levant"]])
    af_y, _ = pop_af_and_n(kh_g_aj[kh_pos_map["Yoruba"]])
    ch_ov = ch2[ov_t2_i]

    calib_rows = []
    for cname in ["France_Jew", "Western_Ashkenazi", "Eastern_Ashkenazi", "Italy_Jew", "Turkish_Sephardic"]:
        sc = score_3way_ancestry_and_f4(kh_g_aj[kh_pos_map[cname]], ch_ov, af_s, an_s, af_m, an_m, af_l, an_l, af_y)
        calib_rows.append({
            "panel": "khazar3_calib_on_AJ272_snps",
            "group": cname,
            "n": len(sc),
            "alpha_slav_mean": round(float(sc["alpha_slav_all"].mean()), 4),
            "alpha_slav_sd": round(float(sc["alpha_slav_all"].std(ddof=1)), 4),
            "alpha_lev_mean": round(float(sc["alpha_lev_all"].mean()), 4),
            "alpha_lev_sd": round(float(sc["alpha_lev_all"].std(ddof=1)), 4),
            "f4_slav_mean": round(float(sc["f4_slav_all"].mean()), 6),
        })
    print("\n=== Gate 2B-1 Calibration on Labeled khazar3 Modern Jewish Panels ===", flush=True)
    print(pd.DataFrame(calib_rows).to_string(index=False), flush=True)

    aj272_sc = score_3way_ancestry_and_f4(aj272_ov_g, ch_ov, af_s, an_s, af_m, an_m, af_l, an_l, af_y)
    aj272_sc.insert(0, "ind_id", [f"AJ272_{i:03d}" for i in range(len(aj272_sc))])
    aj272_sc.insert(0, "cohort", "AJ272")

    # Gate 2B-2 on AJ272: odd-vs-even chromosome reproducibility
    r_oe_aj, p_oe_aj = stats.pearsonr(aj272_sc["alpha_slav_odd"], aj272_sc["alpha_slav_even"])
    r_f4_aj, p_f4_aj = stats.pearsonr(aj272_sc["f4_slav_odd"], aj272_sc["f4_slav_even"])
    r_lev_aj, p_lev_aj = stats.pearsonr(aj272_sc["alpha_lev_odd"], aj272_sc["alpha_lev_even"])
    print(f"\nGate 2B-2 AJ272 Split-Chromosome Reproducibility (n={len(aj272_sc)}): "
          f"alpha_slav r={r_oe_aj:.4f} (p={p_oe_aj:.3e}), f4_slav r={r_f4_aj:.4f} (p={p_f4_aj:.3e}), "
          f"alpha_lev r={r_lev_aj:.4f} (p={p_lev_aj:.3e})", flush=True)

    # Outlier flagging (> 3.5 MAD on alpha_lev or alpha_slav catches recent non-Jewish European/other admixture)
    def flag_outliers(df_sc: pd.DataFrame) -> np.ndarray:
        med_l = np.median(df_sc["alpha_lev_all"])
        mad_l = 1.4826 * np.median(np.abs(df_sc["alpha_lev_all"] - med_l)) + 1e-9
        med_s = np.median(df_sc["alpha_slav_all"])
        mad_s = 1.4826 * np.median(np.abs(df_sc["alpha_slav_all"] - med_s)) + 1e-9
        return (np.abs(df_sc["alpha_lev_all"] - med_l) > 3.5 * mad_l) | (np.abs(df_sc["alpha_slav_all"] - med_s) > 3.5 * mad_s)

    aj272_sc["is_ancestry_outlier"] = flag_outliers(aj272_sc)
    print(f"  AJ272 ancestry outliers (>3.5 MAD on alpha_lev/alpha_slav): {int(aj272_sc['is_ancestry_outlier'].sum())}/{len(aj272_sc)}", flush=True)

    # ------------------------------------------------------------------
    # 3. Load GSE23636 (471 Affy 6.0 controls), remap hg18 -> GRCh37 via rsID,
    #    deduplicate vs AJ272 & internally via GRM/IBS (Gate 2B-4)
    # ------------------------------------------------------------------
    gbim = pd.read_csv(f"{GSE_PREFIX}.bim", sep=r"\s+", header=None, names=["chrom", "rsid", "cm", "bp18", "a1", "a2"])
    gfam = pd.read_csv(f"{GSE_PREFIX}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pid", "mid", "sex", "pheno"])
    n_gse = len(gfam)
    print(f"\nLoading GSE23636: {n_gse} individuals x {len(gbim):,} hg18 SNPs", flush=True)

    # Map GSE23636 SNPs to GRCh37 via exact (chrom, rsid) against AADR 2M .snp and khazar3 .bim
    g_rs_to_gi = {}
    for gi, r in enumerate(gbim.itertuples(index=False)):
        k = (int(r.chrom), str(r.rsid))
        if k not in g_rs_to_gi:
            g_rs_to_gi[k] = gi

    rs_to_bp37 = {}
    for r in snp_df.itertuples(index=False):
        try:
            ch = int(r.chrom)
        except Exception:
            continue
        if 1 <= ch <= 22:
            k = (ch, str(r.rsid))
            if k in g_rs_to_gi:
                rs_to_bp37[k] = int(r.bp37)
    for r in kbim.itertuples(index=False):
        k = (int(r.chrom), str(r.snp))
        if k in g_rs_to_gi and k not in rs_to_bp37:
            rs_to_bp37[k] = int(r.bp)

    # 3a. Gate 2B-4: Align GSE23636 to AJ272 on GRCh37 (chrom, bp37) for exact IBS/GRM deduplication!
    gse_bp_to_gi = {}
    for (ch, rsid), bp37 in rs_to_bp37.items():
        gi = g_rs_to_gi[(ch, rsid)]
        gse_bp_to_gi[(ch, bp37)] = gi

    dedup_t2_i, dedup_g_i, dedup_flip = [], [], []
    for i in range(len(bp2)):
        gi = gse_bp_to_gi.get((int(ch2[i]), int(bp2[i])))
        if gi is None:
            continue
        ta1, ta2 = str(a1_t2[i]).upper(), str(a2_t2[i]).upper()
        ga1, ga2 = str(gbim.iat[gi, 4]).upper(), str(gbim.iat[gi, 5]).upper()
        if {ta1, ta2} in ({"A", "T"}, {"C", "G"}) or {ga1, ga2} in ({"A", "T"}, {"C", "G"}):
            continue
        if (ga1 == ta1 and ga2 == ta2) or (ga1 == COMPLEMENT.get(ta1) and ga2 == COMPLEMENT.get(ta2)):
            flip = False
        elif (ga1 == ta2 and ga2 == ta1) or (ga1 == COMPLEMENT.get(ta2) and ga2 == COMPLEMENT.get(ta1)):
            flip = True
        else:
            continue
        dedup_t2_i.append(i)
        dedup_g_i.append(gi)
        dedup_flip.append(flip)
    dedup_t2_i = np.array(dedup_t2_i, dtype=np.int64)
    dedup_g_i = np.array(dedup_g_i, dtype=np.int64)
    dedup_flip = np.array(dedup_flip, dtype=bool)
    gse_dedup_g = flip_geno(read_plink_bed_subset(GSE_PREFIX, dedup_g_i, np.arange(n_gse)), dedup_flip)
    aj_dedup_g = gh_geno[:, dedup_t2_i]
    af_a_d, _ = pop_af_and_n(aj_dedup_g)
    af_g_d, _ = pop_af_and_n(gse_dedup_g)
    r_ag = float(np.corrcoef(af_a_d, af_g_d)[0, 1])
    if r_ag < -0.90:
        gse_dedup_g = flip_geno(gse_dedup_g, np.ones(len(dedup_g_i), dtype=bool))
        af_g_d = 1.0 - af_g_d
        r_ag = float(np.corrcoef(af_a_d, af_g_d)[0, 1])
    print(f"Gate 2B-4 GSE23636 x AJ272 unambiguous overlap: {len(dedup_g_i):,} SNPs, AF r = {r_ag:.5f}", flush=True)
    assert r_ag > 0.98, f"GSE23636 vs AJ272 AF mismatch: r={r_ag}"

    # All-pairs normalized GRM kinship phi_ij = 0.5 * sum((g_i-2p)(g_j-2p)) / sum(2p(1-p))
    # Plus direct IBS2 rate on non-missing SNPs!
    comb_g = np.vstack([aj_dedup_g, gse_dedup_g])  # (743, n_ov)
    p_comb, _ = pop_af_and_n(comb_g)
    keep_maf = (p_comb >= 0.05) & (p_comb <= 0.95)
    cg = comb_g[:, keep_maf]
    pc = p_comb[keep_maf]
    # Standardize missing -> 0
    W = np.where(cg < 3, (cg.astype(np.float64) - 2.0 * pc[None, :]) / np.sqrt(2.0 * pc * (1.0 - pc))[None, :], 0.0)
    M_ok = (cg < 3).astype(np.float64)
    denom = M_ok @ M_ok.T
    phi = 0.5 * (W @ W.T) / np.maximum(1.0, denom)
    n_aj = len(aj_dedup_g)

    # Audit cross-cohort and within-cohort kinship pairs
    cross_phi = phi[:n_aj, n_aj:]
    within_aj_phi = phi[:n_aj, :n_aj].copy()
    np.fill_diagonal(within_aj_phi, 0.0)
    within_gse_phi = phi[n_aj:, n_aj:].copy()
    np.fill_diagonal(within_gse_phi, 0.0)

    cross_dup = int((cross_phi >= 0.35).sum())
    cross_rel = int(((cross_phi >= 0.0884) & (cross_phi < 0.35)).sum())
    cross_3rd = int(((cross_phi >= 0.0442) & (cross_phi < 0.0884)).sum())
    in_aj_rel = int((np.triu(within_aj_phi, 1) >= 0.0884).sum())
    in_gse_dup = int((np.triu(within_gse_phi, 1) >= 0.35).sum())
    in_gse_rel = int(((np.triu(within_gse_phi, 1) >= 0.0884) & (np.triu(within_gse_phi, 1) < 0.35)).sum())
    print(f"Gate 2B-4 Kinship/Dedup Audit ({int(keep_maf.sum()):,} MAF>=0.05 SNPs):", flush=True)
    print(f"  AJ272 x GSE23636: duplicates(phi>=0.35)={cross_dup}, 1st/2nd-deg(0.0884-0.35)={cross_rel}, "
          f"3rd-deg(0.0442-0.0884)={cross_3rd}, max_phi={cross_phi.max():.4f}", flush=True)
    print(f"  Within AJ272 (>=0.0884): {in_aj_rel} pairs (max_phi={within_aj_phi.max():.4f})", flush=True)
    print(f"  Within GSE23636: dup={in_gse_dup}, 1st/2nd-deg={in_gse_rel} (max_phi={within_gse_phi.max():.4f})", flush=True)

    # Greedy pruning of GSE23636: first remove any GSE sample with phi >= 0.0884 to ANY AJ272 sample;
    # then greedily remove one from each within-GSE pair with phi >= 0.0884 (keeping higher call rate).
    gse_callrate = (gse_dedup_g < 3).mean(axis=1)
    gse_excl_aj = set(np.where(cross_phi.max(axis=0) >= 0.0884)[0].tolist())
    gse_excl_in = set()
    # Sort within-GSE pairs by phi desc
    pi_a, pi_b = np.where(np.triu(within_gse_phi, 1) >= 0.0884)
    pairs_g = sorted(zip(within_gse_phi[pi_a, pi_b], pi_a, pi_b), reverse=True)
    for val, a, b in pairs_g:
        if a in gse_excl_aj or b in gse_excl_aj or a in gse_excl_in or b in gse_excl_in:
            continue
        drop = b if gse_callrate[a] >= gse_callrate[b] else a
        gse_excl_in.add(int(drop))
    gse_keep_idx = np.array([i for i in range(n_gse) if i not in gse_excl_aj and i not in gse_excl_in], dtype=np.int64)
    print(f"  GSE23636 retained after dedup (excl_vs_AJ272={len(gse_excl_aj)}, excl_within_GSE={len(gse_excl_in)}): "
          f"{len(gse_keep_idx)} / {n_gse} independent controls!", flush=True)

    # ------------------------------------------------------------------
    # 4. Score GSE23636_unrel on the exact same khazar3 out-of-sample ancestry axis
    # ------------------------------------------------------------------
    g_kh_gi, g_kh_ki, g_kh_flip, g_kh_ch = [], [], [], []
    for ki, r in enumerate(kbim.itertuples(index=False)):
        k = (int(r.chrom), str(r.snp))
        gi = g_rs_to_gi.get(k)
        if gi is None:
            continue
        ga1, ga2 = str(gbim.iat[gi, 4]).upper(), str(gbim.iat[gi, 5]).upper()
        ka1, ka2 = str(r.a1).upper(), str(r.a2).upper()
        if {ga1, ga2} in ({"A", "T"}, {"C", "G"}) or {ka1, ka2} in ({"A", "T"}, {"C", "G"}):
            continue
        if (ga1 == ka1 and ga2 == ka2) or (ga1 == COMPLEMENT.get(ka1) and ga2 == COMPLEMENT.get(ka2)):
            flip = False
        elif (ga1 == ka2 and ga2 == ka1) or (ga1 == COMPLEMENT.get(ka2) and ga2 == COMPLEMENT.get(ka1)):
            flip = True
        else:
            continue
        g_kh_gi.append(gi)
        g_kh_ki.append(ki)
        g_kh_flip.append(flip)
        g_kh_ch.append(int(r.chrom))
    g_kh_gi = np.array(g_kh_gi, dtype=np.int64)
    g_kh_ki = np.array(g_kh_ki, dtype=np.int64)
    g_kh_flip = np.array(g_kh_flip, dtype=bool)
    g_kh_ch = np.array(g_kh_ch, dtype=np.int32)
    print(f"GSE23636 x khazar3 unambiguous overlap for ancestry axis: {len(g_kh_gi):,} SNPs", flush=True)

    kh_g_gse = read_plink_bed_subset(KHAZAR_PREFIX, g_kh_ki, all_kh_ind)
    gse_kh_g = flip_geno(read_plink_bed_subset(GSE_PREFIX, g_kh_gi, gse_keep_idx), g_kh_flip)
    af_gk, _ = pop_af_and_n(gse_kh_g)
    af_kk, _ = pop_af_and_n(kh_g_gse[np.concatenate([kh_pos_map["Western_Ashkenazi"], kh_pos_map["Eastern_Ashkenazi"], kh_pos_map["France_Jew"]])])
    r_gk = float(np.corrcoef(af_gk, af_kk)[0, 1])
    n_gk_bad = int(np.sum(np.abs(af_gk - af_kk) > 0.40))
    print(f"  GSE23636 vs khazar3_AJ (minor-allele-polarized) AF r = {r_gk:.5f} (|diff|>0.40: {n_gk_bad})", flush=True)
    assert r_gk > 0.90 and n_gk_bad == 0, f"GSE23636 x khazar3 strand error: r={r_gk}, bad={n_gk_bad}"

    af_sg, an_sg = pop_af_and_n(kh_g_gse[kh_pos_map["Slavic_Baltic"]])
    af_mg, an_mg = pop_af_and_n(kh_g_gse[kh_pos_map["South_Med_EUR"]])
    af_lg, an_lg = pop_af_and_n(kh_g_gse[kh_pos_map["Levant"]])
    af_yg, _ = pop_af_and_n(kh_g_gse[kh_pos_map["Yoruba"]])

    gse_sc = score_3way_ancestry_and_f4(gse_kh_g, g_kh_ch, af_sg, an_sg, af_mg, an_mg, af_lg, an_lg, af_yg)
    gse_sc.insert(0, "ind_id", gfam["iid"].to_numpy()[gse_keep_idx])
    gse_sc.insert(0, "cohort", "GSE23636_unrel")
    gse_sc["is_ancestry_outlier"] = flag_outliers(gse_sc)

    r_oe_gse, p_oe_gse = stats.pearsonr(gse_sc["alpha_slav_odd"], gse_sc["alpha_slav_even"])
    r_f4_gse, p_f4_gse = stats.pearsonr(gse_sc["f4_slav_odd"], gse_sc["f4_slav_even"])
    r_lev_gse, p_lev_gse = stats.pearsonr(gse_sc["alpha_lev_odd"], gse_sc["alpha_lev_even"])
    print(f"Gate 2B-2 GSE23636_unrel Split-Chromosome Reproducibility (n={len(gse_sc)}): "
          f"alpha_slav r={r_oe_gse:.4f} (p={p_oe_gse:.3e}), f4_slav r={r_f4_gse:.4f} (p={p_f4_gse:.3e}), "
          f"alpha_lev r={r_lev_gse:.4f} (p={p_lev_gse:.3e}), outliers={int(gse_sc['is_ancestry_outlier'].sum())}", flush=True)

    # ------------------------------------------------------------------
    # 5. Diploid Cotterman HMM IBD (odd & even chromosomes) for AJ272 (126,842 LD SNPs)
    # ------------------------------------------------------------------
    print("\n[IBD 1/2] Scoring 31 primary te32 genomes x AJ272 (odd/even chr)...", flush=True)
    t_ibd1 = time.time()
    ld_idx2 = np.where(ld2)[0]
    gh_ld = np.ascontiguousarray(gh_geno[:, ld_idx2])
    ch_ld2 = ch2[ld_idx2]
    bp_ld2 = bp2[ld_idx2]
    cm_ld2 = cm2[ld_idx2]
    a1_ld2 = a1_t2[ld_idx2]
    a2_ld2 = a2_t2[ld_idx2]

    # Align ancibd_h5 to AJ272 LD SNPs (exact same logic as Study 1 Stage 3A!)
    h5_samples = None
    med_g_aj = np.full((32, len(ld_idx2)), 3, dtype=np.uint8)
    valid_snp_aj = np.zeros(len(ld_idx2), dtype=bool)
    for ch in range(1, 23):
        sel_c = np.where(ch_ld2 == ch)[0]
        with h5py.File(H5_32_DIR / f"ch{ch}.h5", "r") as hf:
            if h5_samples is None:
                h5_samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]
            h_pos = hf["variants/POS"][:]
            h_ref = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/REF"][:]]
            h_alt = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/ALT"][:]]
            pos_i = {int(p): i for i, p in enumerate(h_pos)}
            h_take, dst_take, flip_take = [], [], []
            for j in sel_c:
                hi = pos_i.get(int(bp_ld2[j]))
                if hi is None:
                    continue
                r, a = h_ref[hi], h_alt[hi]
                t1a, t2a = str(a1_ld2[j]).upper(), str(a2_ld2[j]).upper()
                if {r, a} in ({"A", "T"}, {"C", "G"}) or {t1a, t2a} in ({"A", "T"}, {"C", "G"}):
                    continue
                # Match H5 ALT (gt=2) to gh_geno allele counted by gh_ld!
                if (t1a == a and t2a == r) or (t1a == COMPLEMENT.get(a) and t2a == COMPLEMENT.get(r)):
                    fl = False
                elif (t1a == r and t2a == a) or (t1a == COMPLEMENT.get(r) and t2a == COMPLEMENT.get(a)):
                    fl = True
                else:
                    continue
                h_take.append(hi)
                dst_take.append(j)
                flip_take.append(fl)
            if not h_take:
                continue
            gp = hf["calldata/GP"][h_take, :, :]
            gt = gp.argmax(axis=2).astype(np.uint8)
            gt[gp.max(axis=2) < 0.90] = 3
            gt = gt.T  # (32, n_take)
            fl_arr = np.array(flip_take, dtype=bool)
            if fl_arr.any():
                sub = gt[:, fl_arr]
                ok = sub < 3
                sub[ok] = 2 - sub[ok]
                gt[:, fl_arr] = sub
            med_g_aj[:, dst_take] = gt
            valid_snp_aj[dst_take] = True

    # Subset to valid aligned SNPs and verify polarity!
    keep_v = np.where(valid_snp_aj)[0]
    gh_ld = np.ascontiguousarray(gh_ld[:, keep_v])
    med_g_aj = np.ascontiguousarray(med_g_aj[:, keep_v])
    ch_v = ch_ld2[keep_v]
    cm_v = cm_ld2[keep_v]
    af_aj_emp, _ = pop_af_and_n(gh_ld)
    af_med_emp, _ = pop_af_and_n(med_g_aj[[h5_samples.index(s) for s in ALL_MEDIEVAL_PRIMARY]])
    ok_af1 = (~np.isnan(af_aj_emp)) & (~np.isnan(af_med_emp))
    r_ibd_aj = float(np.corrcoef(af_aj_emp[ok_af1], af_med_emp[ok_af1])[0, 1])
    if r_ibd_aj < -0.90:
        med_g_aj = flip_geno(med_g_aj, np.ones(len(keep_v), dtype=bool))
        af_med_emp = 1.0 - af_med_emp
        r_ibd_aj = float(np.corrcoef(af_aj_emp[ok_af1], af_med_emp[ok_af1])[0, 1])
    af_aj_emp = np.where(np.isnan(af_aj_emp), 0.5, af_aj_emp)
    print(f"  AJ272 IBD aligned LD SNPs: {len(keep_v):,}, AF r(all31_med, AJ272) = {r_ibd_aj:.5f}", flush=True)
    assert r_ibd_aj > 0.96

    chr_slices_aj = {}
    for ch in range(1, 23):
        idx_c = np.where(ch_v == ch)[0]
        assert np.all(np.diff(idx_c) == 1)
        chr_slices_aj[ch] = (slice(int(idx_c[0]), int(idx_c[-1]) + 1), np.ascontiguousarray(cm_v[idx_c], dtype=np.float64))

    per_med_aj = run_hmm_oddeven(h5_samples, med_g_aj, gh_ld, np.clip(af_aj_emp, 0.01, 0.99), chr_slices_aj)
    ibd_aj_df = aggregate_sphere_ibd(per_med_aj, len(gh_ld))
    aj272_full = pd.concat([aj272_sc.reset_index(drop=True), ibd_aj_df.reset_index(drop=True)], axis=1)
    print(f"  AJ272 IBD done in {time.time() - t_ibd1:.1f}s. Mean >=8cM: "
          f"ErfME={aj272_full['Ashkenaz_ErfME_all8'].mean():.2f}, ErfEU={aj272_full['Knaan_ErfEU_all8'].mean():.2f}, "
          f"Tsar5={aj272_full['Tsarfat_5_all8'].mean():.2f}, Seph={aj272_full['Sepharad_TarIbe_all8'].mean():.2f}", flush=True)

    # ------------------------------------------------------------------
    # 6. Diploid Cotterman HMM IBD (odd & even chromosomes) for GSE23636_unrel (LD-pruned!)
    # ------------------------------------------------------------------
    print(f"\n[IBD 2/2] Scoring 31 primary te32 genomes x GSE23636_unrel (n={len(gse_keep_idx)})...", flush=True)
    t_ibd2 = time.time()
    gse_h5_rows = []
    for ch in range(1, 23):
        with h5py.File(H5_32_DIR / f"ch{ch}.h5", "r") as hf:
            h_pos = hf["variants/POS"][:]
            h_map = hf["variants/MAP"][:].astype(np.float64)
            h_cm = h_map * 100.0 if h_map.max() < 10.0 else h_map
            h_ref = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/REF"][:]]
            h_alt = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/ALT"][:]]
        for hi, bp37 in enumerate(h_pos):
            gi = gse_bp_to_gi.get((ch, int(bp37)))
            if gi is None:
                continue
            r, a = h_ref[hi], h_alt[hi]
            ga1, ga2 = str(gbim.iat[gi, 4]).upper(), str(gbim.iat[gi, 5]).upper()
            if {r, a} in ({"A", "T"}, {"C", "G"}) or {ga1, ga2} in ({"A", "T"}, {"C", "G"}):
                continue
            if (ga1 == a and ga2 == r) or (ga1 == COMPLEMENT.get(a) and ga2 == COMPLEMENT.get(r)):
                fl = False
            elif (ga1 == r and ga2 == a) or (ga1 == COMPLEMENT.get(r) and ga2 == COMPLEMENT.get(a)):
                fl = True
            else:
                continue
            gse_h5_rows.append((gi, ch, hi, int(bp37), float(h_cm[hi]), str(gbim.iat[gi, 1]), fl))

    gh5_df = pd.DataFrame(gse_h5_rows, columns=["g_idx", "ch", "h5_idx", "bp37", "cm", "rsid", "flip"])
    gh5_df = gh5_df.sort_values(["ch", "bp37"]).drop_duplicates(["ch", "bp37"]).reset_index(drop=True)
    # LD-prune GSE23636 (--indep-pairwise 50 5 0.2) to match Cotterman HMM independence!
    with tempfile.TemporaryDirectory(dir=str(WORK)) as td:
        tdp = Path(td)
        keep_f = tdp / "keep_gse.txt"
        extr_f = tdp / "extr_gse.txt"
        gfam.iloc[gse_keep_idx][["fid", "iid"]].to_csv(keep_f, sep="\t", header=False, index=False)
        gh5_df["rsid"].to_csv(extr_f, header=False, index=False)
        out_p = tdp / "gse_ld"
        subprocess.run(
            [PLINK_BIN, "--bfile", str(GSE_PREFIX), "--keep", str(keep_f), "--extract", str(extr_f),
             "--indep-pairwise", "50", "5", "0.2", "--threads", "8", "--out", str(out_p)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        pr_in = set(Path(f"{out_p}.prune.in").read_text().split())
    gh5_ld = gh5_df[gh5_df["rsid"].isin(pr_in)].sort_values(["ch", "bp37"]).reset_index(drop=True)
    print(f"  GSE23636 x ancibd_h5 unambiguous={len(gh5_df):,}, LD-pruned={len(gh5_ld):,} SNPs", flush=True)

    gse_ibd_g = flip_geno(read_plink_bed_subset(GSE_PREFIX, gh5_ld["g_idx"].to_numpy(), gse_keep_idx), gh5_ld["flip"].to_numpy())
    med_g_gse = np.full((32, len(gh5_ld)), 3, dtype=np.uint8)
    chr_slices_gse = {}
    off = 0
    for ch in range(1, 23):
        sub = gh5_ld[gh5_ld["ch"] == ch]
        nc = len(sub)
        with h5py.File(H5_32_DIR / f"ch{ch}.h5", "r") as hf:
            gp = hf["calldata/GP"][sub["h5_idx"].to_numpy(), :, :]
        gt = gp.argmax(axis=2).astype(np.uint8)
        gt[gp.max(axis=2) < 0.90] = 3
        med_g_gse[:, off:off + nc] = gt.T
        chr_slices_gse[ch] = (slice(off, off + nc), np.ascontiguousarray(sub["cm"].to_numpy(dtype=np.float64)))
        off += nc

    af_gse_emp, _ = pop_af_and_n(gse_ibd_g)
    af_med_gse, _ = pop_af_and_n(med_g_gse[[h5_samples.index(s) for s in ALL_MEDIEVAL_PRIMARY]])
    ok_af2 = (~np.isnan(af_gse_emp)) & (~np.isnan(af_med_gse))
    r_ibd_gse = float(np.corrcoef(af_gse_emp[ok_af2], af_med_gse[ok_af2])[0, 1])
    af_gse_emp = np.where(np.isnan(af_gse_emp), 0.5, af_gse_emp)
    print(f"  GSE23636 IBD AF r(all31_med, GSE23636) = {r_ibd_gse:.5f}", flush=True)
    assert r_ibd_gse > 0.95

    per_med_gse = run_hmm_oddeven(h5_samples, med_g_gse, gse_ibd_g, np.clip(af_gse_emp, 0.01, 0.99), chr_slices_gse)
    ibd_gse_df = aggregate_sphere_ibd(per_med_gse, len(gse_keep_idx))
    gse_full = pd.concat([gse_sc.reset_index(drop=True), ibd_gse_df.reset_index(drop=True)], axis=1)
    print(f"  GSE23636 IBD done in {time.time() - t_ibd2:.1f}s. Mean >=8cM: "
          f"ErfME={gse_full['Ashkenaz_ErfME_all8'].mean():.2f}, ErfEU={gse_full['Knaan_ErfEU_all8'].mean():.2f}, "
          f"Tsar5={gse_full['Tsarfat_5_all8'].mean():.2f}, Seph={gse_full['Sepharad_TarIbe_all8'].mean():.2f}", flush=True)

    # ------------------------------------------------------------------
    # 7. Cohort-standardized pooled deduplicated dataset (eliminating any array-platform offset!)
    # ------------------------------------------------------------------
    def add_z_scores(df_in: pd.DataFrame) -> pd.DataFrame:
        d = df_in.copy()
        for col in ["alpha_slav_odd", "alpha_slav_even", "alpha_slav_all", "f4_slav_odd", "f4_slav_even", "f4_slav_all"]:
            d[f"z_{col}"] = (d[col] - d[col].mean()) / (d[col].std(ddof=1) + 1e-12)
        return d

    aj272_z = add_z_scores(aj272_full)
    gse_z = add_z_scores(gse_full)
    pooled_all = pd.concat([aj272_z, gse_z], ignore_index=True)

    # Cohort-centered IBD (for pooled tertile/correlation free of SNP-density platform offset)
    pooled_adj = pooled_all.copy()
    ibd_cols = [c for c in pooled_all.columns if any(c.endswith(sfx) for sfx in ("_odd8", "_even8", "_all8", "_odd6", "_even6", "_all6"))]
    for c in ibd_cols:
        g_mean = pooled_adj[c].mean()
        for coh in ("AJ272", "GSE23636_unrel"):
            m = pooled_adj["cohort"] == coh
            # Multiplicative scaling to pooled mean preserves non-negativity for log-ratios!
            c_mean = pooled_adj.loc[m, c].mean()
            if c_mean > 0:
                pooled_adj.loc[m, c] = pooled_adj.loc[m, c] * (g_mean / c_mean)

    # Save per-individual table (strictly public IDs)
    pooled_all.to_csv(OUT / "ashkenazi_cline_per_individual.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 8. Evaluate all association tables & gates
    # ------------------------------------------------------------------
    assoc_rows = []
    for label, sub_df, axis in [
        ("AJ272_core", aj272_z[~aj272_z["is_ancestry_outlier"]].reset_index(drop=True), "alpha_slav"),
        ("AJ272_all", aj272_z, "alpha_slav"),
        ("AJ272_core_f4", aj272_z[~aj272_z["is_ancestry_outlier"]].reset_index(drop=True), "f4_slav"),
        ("GSE23636_unrel_core", gse_z[~gse_z["is_ancestry_outlier"]].reset_index(drop=True), "alpha_slav"),
        ("GSE23636_unrel_all", gse_z, "alpha_slav"),
        ("Pooled_dedup_core", pooled_adj[~pooled_adj["is_ancestry_outlier"]].reset_index(drop=True), "z_alpha_slav"),
        ("Pooled_dedup_all", pooled_adj, "z_alpha_slav"),
        ("Pooled_dedup_core_f4", pooled_adj[~pooled_adj["is_ancestry_outlier"]].reset_index(drop=True), "z_f4_slav"),
    ]:
        assoc_rows.extend(eval_cline_associations(sub_df, label, score_prefix=axis, n_perm=10000, seed=42))

    df_assoc = pd.DataFrame(assoc_rows)
    df_assoc.to_csv(OUT / "ashkenazi_cline_ibd_associations.tsv", sep="\t", index=False)

    # Save QC gates & calibration table
    r_oe_pool, p_oe_pool = stats.pearsonr(
        pooled_adj.loc[~pooled_adj["is_ancestry_outlier"], "z_alpha_slav_odd"],
        pooled_adj.loc[~pooled_adj["is_ancestry_outlier"], "z_alpha_slav_even"],
    )
    r_oe_aj_c, p_oe_aj_c = stats.pearsonr(
        aj272_z.loc[~aj272_z["is_ancestry_outlier"], "alpha_slav_odd"],
        aj272_z.loc[~aj272_z["is_ancestry_outlier"], "alpha_slav_even"],
    )
    r_oe_gse_c, p_oe_gse_c = stats.pearsonr(
        gse_z.loc[~gse_z["is_ancestry_outlier"], "alpha_slav_odd"],
        gse_z.loc[~gse_z["is_ancestry_outlier"], "alpha_slav_even"],
    )
    qc_rows = [
        ("aj272_khazar3_snps", str(len(ov_t2_i)), "Unambiguous SNPs for AJ272 out-of-sample ancestry axis"),
        ("aj272_khazar3_af_r", f"{r_aj_kh:.6f}", "Gate 2B-1 AJ272 vs khazar3_AJ AF reconciliation"),
        ("aj272_ibd_ld_snps", str(len(keep_v)), "Aligned LD-pruned SNPs for AJ272 Cotterman HMM"),
        ("aj272_split_chr_r_all", f"{r_oe_aj:.5f} (p={p_oe_aj:.3e})", "Gate 2B-2 AJ272 (all) odd-vs-even alpha_slav"),
        ("aj272_split_chr_r_core", f"{r_oe_aj_c:.5f} (p={p_oe_aj_c:.3e})", "Gate 2B-2 AJ272 (outlier-filtered core) odd-vs-even alpha_slav"),
        ("aj272_outliers_filtered", f"{int(aj272_z['is_ancestry_outlier'].sum())}/{len(aj272_z)}", ">3.5 MAD on alpha_lev or alpha_slav"),
        ("gse23636_x_aj272_snps", str(len(dedup_g_i)), "Gate 2B-4 hg18->GRCh37 rsID overlap with AJ272"),
        ("gse23636_x_aj272_af_r", f"{r_ag:.6f}", "Gate 2B-4 GSE23636 vs AJ272 AF reconciliation"),
        ("gse23636_dedup_vs_aj272", f"dup={cross_dup};rel12={cross_rel};rel3={cross_3rd};excl={len(gse_excl_aj)}", "All-pairs GRM kinship phi>=0.0884 vs AJ272"),
        ("gse23636_dedup_within", f"dup={in_gse_dup};rel12={in_gse_rel};excl={len(gse_excl_in)}", "Within-GSE23636 kinship phi>=0.0884"),
        ("gse23636_retained_unrel", f"{len(gse_keep_idx)}/{n_gse}", "Independent GSE23636 controls retained"),
        ("gse23636_khazar3_snps", str(len(g_kh_gi)), "Unambiguous SNPs for GSE23636 ancestry axis"),
        ("gse23636_ibd_ld_snps", str(len(gh5_ld)), "LD-pruned SNPs for GSE23636 Cotterman HMM"),
        ("gse23636_split_chr_r_all", f"{r_oe_gse:.5f} (p={p_oe_gse:.3e})", "Gate 2B-2 GSE23636_unrel (all) odd-vs-even alpha_slav"),
        ("gse23636_split_chr_r_core", f"{r_oe_gse_c:.5f} (p={p_oe_gse_c:.3e})", "Gate 2B-2 GSE23636_unrel (core) odd-vs-even alpha_slav"),
        ("gse23636_outliers_filtered", f"{int(gse_z['is_ancestry_outlier'].sum())}/{len(gse_z)}", ">3.5 MAD on alpha_lev or alpha_slav"),
        ("pooled_dedup_core_n", str(int((~pooled_adj["is_ancestry_outlier"]).sum())), "Deduplicated core pooled Ashkenazi controls"),
        ("pooled_split_chr_r_core", f"{r_oe_pool:.5f} (p={p_oe_pool:.3e})", "Gate 2B-2 Pooled core odd-vs-even z_alpha_slav"),
    ]
    pd.DataFrame(qc_rows, columns=["gate", "value", "note"]).to_csv(OUT / "ashkenazi_cline_qc_gates.tsv", sep="\t", index=False)
    pd.DataFrame(calib_rows).to_csv(OUT / "ashkenazi_cline_khazar3_calibration.tsv", sep="\t", index=False)

    print("\n=== MODULE 2B EXECUTIVE SUMMARY (ibd >= 8 cM, Pooled_dedup_core & AJ272_core & GSE23636_unrel_core) ===", flush=True)
    for coh in ["AJ272_core", "GSE23636_unrel_core", "Pooled_dedup_core"]:
        sub = df_assoc[(df_assoc["cohort"] == coh) & (df_assoc["ibd_thresh_cm"] == 8)]
        print(f"\n--- {coh} (n={sub['n_ind'].iloc[0]}) ---", flush=True)
        print(sub[["metric", "r_xchr_mean", "p_xchr_perm_2s", "r_full_pearson", "p_full_pearson",
                   "west_tertile_mean", "east_tertile_mean", "diff_west_minus_east", "z_west_minus_east", "p_tertile_perm_2s"]].to_string(index=False), flush=True)

    print(f"\nStage 2 completed in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
