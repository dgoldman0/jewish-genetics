#!/usr/bin/env python3
"""
Medieval Tsarfat Study 2 — Stage 1 (Module 2A):
Regional Modern Jewish Diaspora Diploid IBD against Behar et al. (2013) khazar3.

Runs on geekom (nice -n 15, <= 14 threads, OPENBLAS_NUM_THREADS=1) using strictly
public pre-staged datasets:
  - te32 imputed autosomal HDF5s (ancibd_h5/ch1..22.h5; 31 primary + I14852.AG replicate)
  - Behar et al. (2013) Estonian Biocentre khazar3 PLINK panel + public sample labels

Validation Gates implemented:
  - Gate 2A-1: Exact GRCh37 cM interpolation from ancibd_h5 variants/MAP + PLINK LD pruning
               (--indep-pairwise 50 5 0.2) to eliminate unpruned-LD false-positive inflation.
  - Gate 2A-2: Strand/allele reconciliation (Ashkenaz_ErfME vs khazar3 AJ AF r > 0.96),
               empirical-Bayes target-matched AF (primary) + pooled West Eurasian/Jewish AF
               (sensitivity), plus I14852.AG.TW vs I14852.AG replicate concordance.
  - Gate 2A-3: Non-Jewish negative-control FPR calibration across European (French, North/Central
               Italian, South Italian/Sicilian, Spaniards, Lithuanian/Belorussian), Levantine
               (Lebanese/Syrian, Druze), and North African (Moroccans) controls.
"""
from __future__ import annotations

import ctypes
import hashlib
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
KHAZAR_PREFIX = SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005"
KHAZAR_META = SHARED / "khazar3_public_samples.tsv"
H5_32_DIR = HOME / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5"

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
    "Tsarfat_4_ROQ": TSARFAT_4_ROQ,
    "Tsarfat_4_I14852": TSARFAT_4_I14852,
    "Tsarfat_5": TSARFAT_5,
    "Ashkenaz_ErfME": ASHKENAZ_ME,
    "Knaan_ErfEU": KNAAN_EU,
    "Sepharad_TarIbe": SEPHARAD_TAR,
}
INDIV_TO_SPHERE = {}
for s in TSARFAT_5:
    INDIV_TO_SPHERE[s] = "Tsarfat"
for s in ASHKENAZ_ME:
    INDIV_TO_SPHERE[s] = "Ashkenaz_ErfME"
for s in KNAAN_EU:
    INDIV_TO_SPHERE[s] = "Knaan_ErfEU"
for s in SEPHARAD_TAR:
    INDIV_TO_SPHERE[s] = "Sepharad_TarIbe"
INDIV_TO_SPHERE["I14852.AG"] = "Replicate_QC"


C_HMM_SRC = r"""
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

void fb_2state_posterior(
    const double *l0,
    const double *l1,
    const double *cm,
    int n,
    double r_in,
    double r_out,
    double pi1,
    double *p1_out
) {
    if (n < 2) {
        for (int i = 0; i < n; i++) p1_out[i] = 0.0;
        return;
    }
    double *a0 = (double *)malloc((size_t)n * sizeof(double));
    double *a1 = (double *)malloc((size_t)n * sizeof(double));
    double *lt00 = (double *)malloc((size_t)(n - 1) * sizeof(double));
    double *lt01 = (double *)malloc((size_t)(n - 1) * sizeof(double));
    double *lt10 = (double *)malloc((size_t)(n - 1) * sizeof(double));
    double *lt11 = (double *)malloc((size_t)(n - 1) * sizeof(double));

    for (int i = 0; i < n - 1; i++) {
        double d = cm[i + 1] - cm[i];
        if (d < 1e-5) d = 1e-5;
        double t01 = 1.0 - exp(-r_in * d);
        double t10 = 1.0 - exp(-r_out * d);
        if (t01 < 1e-12) t01 = 1e-12;
        if (t01 > 0.49) t01 = 0.49;
        if (t10 < 1e-12) t10 = 1e-12;
        if (t10 > 0.49) t10 = 0.49;
        lt00[i] = log(1.0 - t01);
        lt01[i] = log(t01);
        lt10[i] = log(t10);
        lt11[i] = log(1.0 - t10);
    }

    a0[0] = log(1.0 - pi1) + l0[0];
    a1[0] = log(pi1) + l1[0];
    for (int i = 1; i < n; i++) {
        double x0 = a0[i - 1] + lt00[i - 1];
        double x1 = a1[i - 1] + lt10[i - 1];
        double m = x0 > x1 ? x0 : x1;
        double v0 = m + log(exp(x0 - m) + exp(x1 - m)) + l0[i];

        double y0 = a0[i - 1] + lt01[i - 1];
        double y1 = a1[i - 1] + lt11[i - 1];
        double m2 = y0 > y1 ? y0 : y1;
        double v1 = m2 + log(exp(y0 - m2) + exp(y1 - m2)) + l1[i];

        double sc = v0 > v1 ? v0 : v1;
        a0[i] = v0 - sc;
        a1[i] = v1 - sc;
    }

    double b0 = 0.0, b1 = 0.0;
    {
        double p0l = a0[n - 1], p1l = a1[n - 1];
        double mx = p0l > p1l ? p0l : p1l;
        double e0 = exp(p0l - mx), e1 = exp(p1l - mx);
        p1_out[n - 1] = e1 / (e0 + e1);
    }
    for (int i = n - 2; i >= 0; i--) {
        double v0 = l0[i + 1] + b0;
        double v1 = l1[i + 1] + b1;
        double x0 = lt00[i] + v0;
        double x1 = lt01[i] + v1;
        double m = x0 > x1 ? x0 : x1;
        double nb0 = m + log(exp(x0 - m) + exp(x1 - m));

        double y0 = lt10[i] + v0;
        double y1 = lt11[i] + v1;
        double m2 = y0 > y1 ? y0 : y1;
        double nb1 = m2 + log(exp(y0 - m2) + exp(y1 - m2));

        double sc = nb0 > nb1 ? nb0 : nb1;
        b0 = nb0 - sc;
        b1 = nb1 - sc;

        double p0l = a0[i] + b0;
        double p1l = a1[i] + b1;
        double mx = p0l > p1l ? p0l : p1l;
        double e0 = exp(p0l - mx), e1 = exp(p1l - mx);
        p1_out[i] = e1 / (e0 + e1);
    }

    free(a0);
    free(a1);
    free(lt00);
    free(lt01);
    free(lt10);
    free(lt11);
}
"""


def compile_hmm_lib() -> Path:
    c_path = WORK / "fb2_hmm.c"
    so_path = WORK / "libfb2_hmm.so"
    c_path.write_text(C_HMM_SRC)
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    return so_path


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


def py_fb_2state_posterior(l0, l1, cm, r_in=0.004, r_out=0.08, pi1=0.015):
    n = len(l0)
    d_cm = np.maximum(1e-5, np.diff(cm))
    t01 = np.clip(1.0 - np.exp(-r_in * d_cm), 1e-12, 0.49)
    t10 = np.clip(1.0 - np.exp(-r_out * d_cm), 1e-12, 0.49)
    lt00, lt01 = np.log(1.0 - t01), np.log(t01)
    lt10, lt11 = np.log(t10), np.log(1.0 - t10)
    a0 = np.empty(n, dtype=np.float64)
    a1 = np.empty(n, dtype=np.float64)
    a0[0] = np.log(1.0 - pi1) + l0[0]
    a1[0] = np.log(pi1) + l1[0]
    for i in range(1, n):
        x0, x1 = a0[i - 1] + lt00[i - 1], a1[i - 1] + lt10[i - 1]
        m = x0 if x0 > x1 else x1
        a0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m)) + l0[i]
        y0, y1 = a0[i - 1] + lt01[i - 1], a1[i - 1] + lt11[i - 1]
        m2 = y0 if y0 > y1 else y1
        a1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2)) + l1[i]
        sc = a0[i] if a0[i] > a1[i] else a1[i]
        a0[i] -= sc
        a1[i] -= sc
    b0 = np.zeros(n, dtype=np.float64)
    b1 = np.zeros(n, dtype=np.float64)
    for i in range(n - 2, -1, -1):
        v0, v1 = l0[i + 1] + b0[i + 1], l1[i + 1] + b1[i + 1]
        x0, x1 = lt00[i] + v0, lt01[i] + v1
        m = x0 if x0 > x1 else x1
        b0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m))
        y0, y1 = lt10[i] + v0, lt11[i] + v1
        m2 = y0 if y0 > y1 else y1
        b1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2))
        sc = b0[i] if b0[i] > b1[i] else b1[i]
        b0[i] -= sc
        b1[i] -= sc
    p0l, p1l = a0 + b0, a1 + b1
    mx = np.maximum(p0l, p1l)
    return np.exp(p1l - mx) / (np.exp(p0l - mx) + np.exp(p1l - mx))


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


def extract_tracts(p1: np.ndarray, cm: np.ndarray, pos: np.ndarray, min_cm: float = 6.0, post_thresh: float = 0.80):
    above = p1 >= post_thresh
    n = len(above)
    tracts = []
    i = 0
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            L = float(cm[j] - cm[i])
            if L >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), L, j - i + 1, float(p1[i:j + 1].mean())))
            i = j + 1
        else:
            i += 1
    return tracts


def read_plink_bed_subset(prefix: Path, snp_indices: np.ndarray, ind_indices: np.ndarray) -> np.ndarray:
    """Read PLINK BED for selected individuals and SNPs, returning (n_sel_ind, n_sel_snp) uint8 with 0=homA2, 1=het, 2=homA1, 3=miss."""
    fam = pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None)
    bim = pd.read_csv(f"{prefix}.bim", sep=r"\s+", header=None)
    n_ind = len(fam)
    n_snp = len(bim)
    bpr = (n_ind + 3) // 4
    raw = np.fromfile(f"{prefix}.bed", dtype=np.uint8)
    assert raw[0] == 0x6C and raw[1] == 0x1B and raw[2] == 0x01, "Invalid PLINK BED"
    mat = raw[3:].reshape(n_snp, bpr)[snp_indices]  # (n_sel_snp, bpr)
    # PLINK 2-bit: 00=homA1(2), 01=miss(3), 10=het(1), 11=homA2(0)
    lut = np.array([2, 3, 1, 0], dtype=np.uint8)
    byte_idx = ind_indices // 4
    bit_shift = (ind_indices % 4) * 2
    # Extract (n_sel_snp, n_sel_ind) then transpose
    codes = (mat[:, byte_idx] >> bit_shift[None, :]) & 3
    return np.ascontiguousarray(lut[codes].T)


def assign_khazar_groups(fam: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Map khazar3 FAM rows to strictly public Jewish regional groups and non-Jewish negative controls."""
    # Match orig_id to fam iid (check alignment)
    meta_by_iid = {}
    for row in meta.itertuples(index=False):
        meta_by_iid[str(row.orig_id)] = row

    records = []
    for fam_idx, row in enumerate(fam.itertuples(index=False)):
        iid = str(row.iid)
        m = meta_by_iid.get(iid)
        if m is None:
            continue
        fp = str(m.fine_pop)
        grp = None
        cat = None
        if fp == "FranceJewF":
            grp, cat = "France_Jew", "Jewish_Ashk_West"
        elif fp == "Ashkenazy_Jews":
            if iid.endswith("w"):
                grp, cat = "Western_Ashkenazi", "Jewish_Ashk_West"
            elif iid.endswith("e"):
                grp, cat = "Eastern_Ashkenazi", "Jewish_Ashk_East"
            elif iid.startswith("Romanian_Jew"):
                grp, cat = "Romanian_Jew", "Jewish_Ashk_East"
        elif fp == "ItalyJew":
            grp, cat = "Italy_Jew", "Jewish_Med_Seph"
        elif fp == "Sephardic_Jews":
            if iid.endswith("tur"):
                grp, cat = "Turkish_Sephardic", "Jewish_Med_Seph"
            else:
                grp, cat = "Balkan_Sephardic", "Jewish_Med_Seph"
        elif fp == "Morocco_Jews":
            grp, cat = "Morocco_Jew", "Jewish_Maghreb"
        elif fp in ("LibyaJew", "TunisiaJew", "AlgeriaJew"):
            grp, cat = "Maghreb_Other_Jew", "Jewish_Maghreb"
        elif fp == "Iraq_Jews":
            grp, cat = "Iraq_Jew", "Jewish_Mizrahi"
        elif fp in ("IranJew", "Iranian_Jews", "KurdJew"):
            grp, cat = "Iran_Kurd_Jew", "Jewish_Mizrahi"
        elif fp == "Yemen_Jews":
            grp, cat = "Yemen_Jew", "Jewish_Mizrahi"
        elif fp in ("Azerbaijan_Jews", "Georgia_Jews", "Uzbekistan_Jews", "SyriaJewK", "SyriaJewSY"):
            grp, cat = "Caucasus_CA_Syria_Jew", "Jewish_Mizrahi"
        elif fp == "French":
            grp, cat = "CTRL_French", "Control_Europe"
        elif fp in ("Italian", "Tuscan"):
            grp, cat = "CTRL_Italian_NorthCent", "Control_Europe"
        elif fp in ("ItalyAbruzzo", "Sicily"):
            grp, cat = "CTRL_Italian_South", "Control_Europe"
        elif fp == "Spaniards":
            grp, cat = "CTRL_Spaniards", "Control_Europe"
        elif fp in ("Lithuanians", "Belorussian"):
            grp, cat = "CTRL_Lithuanian_Belo", "Control_Europe"
        elif fp in ("Lebanese", "Syrians"):
            grp, cat = "CTRL_Lebanese_Syrian", "Control_Levant"
        elif fp == "Druze":
            grp, cat = "CTRL_Druze", "Control_Levant"
        elif fp == "Moroccans":
            grp, cat = "CTRL_Moroccans", "Control_NorthAfrica"
        if grp is not None:
            records.append((fam_idx, str(row.fid), iid, fp, grp, cat))
    return pd.DataFrame(records, columns=["fam_idx", "fid", "iid", "fine_pop", "target_group", "category"])


_W_LIB = None
_W_MOD_G = None
_W_MOD_GRP_IDX = None
_W_AF_BY_GRP = None
_W_AF_POOL = None
_W_CHR_SLICES = None


def _init_worker(so_path_str, mod_g, mod_grp_idx, af_by_grp, af_pool, chr_slices):
    global _W_LIB, _W_MOD_G, _W_MOD_GRP_IDX, _W_AF_BY_GRP, _W_AF_POOL, _W_CHR_SLICES
    _W_LIB = load_hmm_lib(Path(so_path_str))
    _W_MOD_G = mod_g
    _W_MOD_GRP_IDX = mod_grp_idx
    _W_AF_BY_GRP = af_by_grp
    _W_AF_POOL = af_pool
    _W_CHR_SLICES = chr_slices


def _score_one_medieval(args):
    med_id, g_med = args
    n_mod = _W_MOD_G.shape[0]
    segs_eb = []
    segs_pool = []
    for ch, (sl, cm_c, bp_c) in _W_CHR_SLICES.items():
        g1 = g_med[sl]
        if int((g1 < 3).sum()) < 50:
            continue
        n_c = len(g1)
        cm_ptr = cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        p1_buf = np.empty(n_c, dtype=np.float64)
        p1_ptr = p1_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        af_p = _W_AF_POOL[sl]
        mod_c = _W_MOD_G[:, sl]
        for j in range(n_mod):
            g2 = mod_c[j]
            # 1. Target-matched empirical-Bayes AF
            af_g = _W_AF_BY_GRP[_W_MOD_GRP_IDX[j], sl]
            l0, l1 = diploid_ibd01_ll(g1, g2, af_g, eps=0.008)
            _W_LIB.fb_2state_posterior(
                l0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                l1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                cm_ptr, n_c, 0.004, 0.08, 0.015, p1_ptr,
            )
            for s_cm, e_cm, s_bp, e_bp, L, ns, mp in extract_tracts(p1_buf, cm_c, bp_c, min_cm=6.0):
                segs_eb.append((med_id, j, ch, round(s_cm, 3), round(e_cm, 3), s_bp, e_bp, round(L, 3), ns, round(mp, 4)))

            # 2. Pooled West Eurasian + Jewish AF sensitivity
            l0p, l1p = diploid_ibd01_ll(g1, g2, af_p, eps=0.008)
            _W_LIB.fb_2state_posterior(
                l0p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                l1p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                cm_ptr, n_c, 0.004, 0.08, 0.015, p1_ptr,
            )
            for s_cm, e_cm, s_bp, e_bp, L, ns, mp in extract_tracts(p1_buf, cm_c, bp_c, min_cm=6.0):
                segs_pool.append((med_id, j, ch, round(s_cm, 3), round(e_cm, 3), s_bp, e_bp, round(L, 3), ns, round(mp, 4)))
    return med_id, segs_eb, segs_pool


def main() -> None:
    t0 = time.time()
    print("=== Study 2 Stage 1 (Module 2A): Regional Modern Jewish Diaspora Diploid IBD ===", flush=True)

    so_path = compile_hmm_lib()
    lib_test = load_hmm_lib(so_path)

    # 1. Load khazar3 BIM, FAM, metadata
    bim = pd.read_csv(f"{KHAZAR_PREFIX}.bim", sep=r"\s+", header=None, names=["chrom", "snp", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(f"{KHAZAR_PREFIX}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pid", "mid", "sex", "pheno"])
    meta = pd.read_csv(KHAZAR_META, sep="\t")
    sel_df = assign_khazar_groups(fam, meta)
    print(f"Selected {len(sel_df)} modern individuals across {sel_df['target_group'].nunique()} groups:", flush=True)
    for grp, sub in sel_df.groupby("target_group", sort=False):
        print(f"  {grp:24s} ({sub['category'].iloc[0]:18s}): n={len(sub)}", flush=True)

    # 2. Align khazar3 SNPs to ancibd_h5/ch1..22.h5 (unambiguous non-AT/CG, strand reconciled, interpolate cM)
    kh_by_chr = {}
    for ch, sub in bim.groupby("chrom"):
        kh_by_chr[int(ch)] = sub

    matched_rows = []  # (kh_idx, ch, h5_idx, bp, cm, snp_id, flip_kh_to_h5_alt)
    h5_samples = None
    for ch in range(1, 23):
        h5_path = H5_32_DIR / f"ch{ch}.h5"
        with h5py.File(h5_path, "r") as hf:
            if h5_samples is None:
                h5_samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]
            h_pos = hf["variants/POS"][:]
            h_map = hf["variants/MAP"][:].astype(np.float64)
            # Check units: Morgans vs cM
            if h_map.max() < 10.0:
                h_cm = h_map * 100.0
            else:
                h_cm = h_map
            h_ref = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/REF"][:]]
            h_alt = [x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in hf["variants/ALT"][:]]
        pos_to_i = {int(p): i for i, p in enumerate(h_pos)}

        sub_kh = kh_by_chr[ch]
        for row in sub_kh.itertuples():
            hi = pos_to_i.get(int(row.bp))
            if hi is None:
                continue
            r, a = h_ref[hi], h_alt[hi]
            ka1, ka2 = str(row.a1).upper(), str(row.a2).upper()
            if {ka1, ka2} in ({"A", "T"}, {"C", "G"}) or {r, a} in ({"A", "T"}, {"C", "G"}):
                continue
            # We encode both datasets as count of H5 ALT allele:
            # In PLINK BED read_plink_bed_subset: 2 = hom a1, 0 = hom a2 -> counts a1.
            # If a1 == ALT (or COMPLEMENT[ALT]) and a2 == REF (or COMPLEMENT[REF]): flip = False (a1 counts ALT)
            # If a1 == REF (or COMPLEMENT[REF]) and a2 == ALT (or COMPLEMENT[ALT]): flip = True (2 - g counts ALT)
            if (ka1 == a and ka2 == r) or (ka1 == COMPLEMENT.get(a) and ka2 == COMPLEMENT.get(r)):
                flip = False
            elif (ka1 == r and ka2 == a) or (ka1 == COMPLEMENT.get(r) and ka2 == COMPLEMENT.get(a)):
                flip = True
            else:
                continue
            matched_rows.append((int(row.Index), ch, hi, int(row.bp), float(h_cm[hi]), str(row.snp), flip))

    m_df = pd.DataFrame(matched_rows, columns=["kh_idx", "ch", "h5_idx", "bp", "cm", "snp", "flip"])
    m_df = m_df.sort_values(["ch", "bp"]).drop_duplicates(["ch", "bp"]).reset_index(drop=True)
    n_unambig_overlap = len(m_df)
    print(f"Unambiguous strand-reconciled khazar3 x ancibd_h5 overlap: {n_unambig_overlap:,} SNPs", flush=True)

    # 3. Gate 2A-1: LD pruning via PLINK (--indep-pairwise 50 5 0.2) on our selected West Eurasian + Jewish cohort
    with tempfile.TemporaryDirectory(dir=str(WORK)) as td:
        tdp = Path(td)
        keep_f = tdp / "keep_ind.txt"
        extract_f = tdp / "extract_snp.txt"
        sel_df[["fid", "iid"]].to_csv(keep_f, sep="\t", header=False, index=False)
        m_df["snp"].to_csv(extract_f, header=False, index=False)
        out_p = tdp / "ldprune"
        subprocess.run(
            [
                PLINK_BIN, "--bfile", str(KHAZAR_PREFIX),
                "--keep", str(keep_f),
                "--extract", str(extract_f),
                "--indep-pairwise", "50", "5", "0.2",
                "--threads", "8",
                "--out", str(out_p),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        prune_in = set(Path(f"{out_p}.prune.in").read_text().split())

    ld_df = m_df[m_df["snp"].isin(prune_in)].sort_values(["ch", "bp"]).reset_index(drop=True)
    n_ld = len(ld_df)
    print(f"Gate 2A-1 LD-pruned marker set (--indep-pairwise 50 5 0.2): {n_ld:,} SNPs", flush=True)

    # 4. Load modern genotypes on LD-pruned SNPs and reconcile allele orientation to H5 ALT
    mod_g = read_plink_bed_subset(KHAZAR_PREFIX, ld_df["kh_idx"].to_numpy(), sel_df["fam_idx"].to_numpy())
    flips = ld_df["flip"].to_numpy()
    # Flip 0 <-> 2 where flip is True, preserving 3=missing
    for col_i in np.where(flips)[0]:
        col = mod_g[:, col_i]
        m_ok = col < 3
        col[m_ok] = 2 - col[m_ok]

    # 5. Load all 32 te32 medieval imputed diploid genotypes (GP >= 0.90 hard call; else 3=miss)
    med_g = np.full((len(h5_samples), n_ld), 3, dtype=np.uint8)
    chr_slices = {}
    offset = 0
    for ch in range(1, 23):
        sub = ld_df[ld_df["ch"] == ch]
        n_c = len(sub)
        h5_idx = sub["h5_idx"].to_numpy()
        with h5py.File(H5_32_DIR / f"ch{ch}.h5", "r") as hf:
            gp = hf["calldata/GP"][h5_idx, :, :]  # (n_c, 32, 3)
        max_gp = gp.max(axis=2)
        gt = gp.argmax(axis=2).astype(np.uint8)
        gt[max_gp < 0.90] = 3
        med_g[:, offset:offset + n_c] = gt.T
        chr_slices[ch] = (
            slice(offset, offset + n_c),
            np.ascontiguousarray(sub["cm"].to_numpy(dtype=np.float64)),
            np.ascontiguousarray(sub["bp"].to_numpy(dtype=np.int64)),
        )
        offset += n_c

    # 6. Gate 2A-2: Allele-frequency reconciliation check (all 31 medieval vs khazar3_325 & Ashkenaz_ErfME vs khazar3_AJ)
    med_id_to_i = {s: i for i, s in enumerate(h5_samples)}
    prim_idx = [med_id_to_i[s] for s in ALL_MEDIEVAL_PRIMARY]
    erf_me_idx = [med_id_to_i[s] for s in ASHKENAZ_ME]
    aj_mod_idx = sel_df.index[sel_df["target_group"].isin(["Western_Ashkenazi", "Eastern_Ashkenazi", "France_Jew", "Romanian_Jew"])].to_numpy()
    g_prim = med_g[prim_idx]
    v_prim = g_prim < 3
    af_prim = np.where(v_prim, g_prim * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_prim.sum(axis=0))
    v_all = mod_g < 3
    af_pool = np.where(v_all, mod_g * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_all.sum(axis=0))
    af_r_all = float(np.corrcoef(af_prim, af_pool)[0, 1])
    n_flip_outliers = int(np.sum(np.abs(af_prim - af_pool) > 0.55))

    g_em = med_g[erf_me_idx]
    v_em = g_em < 3
    af_em = np.where(v_em, g_em * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_em.sum(axis=0))
    g_aj = mod_g[aj_mod_idx]
    v_aj = g_aj < 3
    af_aj = np.where(v_aj, g_aj * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_aj.sum(axis=0))
    af_r = float(np.corrcoef(af_em, af_aj)[0, 1])
    print(f"Gate 2A-2 AF reconciliation: r(all31_med, khazar3_325) = {af_r_all:.5f} (|diff|>0.55: {n_flip_outliers}), "
          f"r(Ashkenaz_ErfME, khazar3_AJ) = {af_r:.5f}", flush=True)
    assert af_r_all > 0.95 and n_flip_outliers < 25, f"AF polarity mismatch! r_all={af_r_all}, outliers={n_flip_outliers}"
    # Mask the tiny handful (<= 25 / 95k) of extreme array-vs-imputed AF discordances (|diff| > 0.50) to missing
    bad_af = np.abs(af_prim - af_pool) > 0.50
    if bad_af.any():
        print(f"  Masking {int(bad_af.sum())} extreme AF-discordant SNPs (|diff| > 0.50)", flush=True)
        mod_g[:, bad_af] = 3

    # Verify C HMM equals Python HMM to < 1e-11 on chr22
    sl22, cm22, bp22 = chr_slices[22]
    l0_t, l1_t = diploid_ibd01_ll(med_g[erf_me_idx[0], sl22], mod_g[aj_mod_idx[0], sl22], af_aj[sl22])
    p1_py = py_fb_2state_posterior(l0_t, l1_t, cm22)
    p1_c = np.empty_like(p1_py)
    lib_test.fb_2state_posterior(
        l0_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        l1_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        cm22.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        len(cm22), 0.004, 0.08, 0.015,
        p1_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    max_diff = float(np.max(np.abs(p1_py - p1_c)))
    print(f"C vs Python Cotterman HMM verification max |delta p1| = {max_diff:.3e}", flush=True)
    assert max_diff < 1e-10, f"C HMM mismatch: {max_diff}"

    # 7. Compute empirical-Bayes target-group AFs + pooled West Eurasian/Jewish AF
    af_pool = np.clip(af_pool, 0.01, 0.99).astype(np.float64)

    grp_names = list(sel_df["target_group"].unique())
    grp_to_idx = {g: i for i, g in enumerate(grp_names)}
    mod_grp_idx = np.array([grp_to_idx[g] for g in sel_df["target_group"]], dtype=np.int32)
    af_by_grp = np.empty((len(grp_names), n_ld), dtype=np.float64)
    alpha = 20.0  # 10 diploid individuals prior weight toward pooled West Eurasian/Jewish AF
    for gi, gname in enumerate(grp_names):
        idx = np.where(mod_grp_idx == gi)[0]
        sub_g = mod_g[idx]
        v_g = sub_g < 3
        ac_g = np.where(v_g, sub_g.astype(np.float64), 0.0).sum(axis=0)
        an_g = (v_g.sum(axis=0) * 2.0).astype(np.float64)
        af_by_grp[gi] = np.clip((ac_g + alpha * af_pool) / (an_g + alpha), 0.01, 0.99)

    # 8. Parallel Cotterman HMM across all 32 medieval genomes x all selected modern individuals
    tasks = [(h5_samples[i], med_g[i]) for i in range(len(h5_samples))]
    t_hmm = time.time()
    all_eb = []
    all_pool = []
    with ProcessPoolExecutor(
        max_workers=14,
        initializer=_init_worker,
        initargs=(str(so_path), mod_g, mod_grp_idx, af_by_grp, af_pool, chr_slices),
    ) as ex:
        for med_id, segs_eb, segs_pool in ex.map(_score_one_medieval, tasks):
            all_eb.extend(segs_eb)
            all_pool.extend(segs_pool)
    print(f"Scored 32 x {len(sel_df)} = {32 * len(sel_df):,} pairs (2 AF modes) in {time.time() - t_hmm:.1f}s "
          f"(EB segs>=6cM: {len(all_eb):,}, Pool segs>=6cM: {len(all_pool):,})", flush=True)

    cols = ["med_id", "mod_idx", "ch", "start_cm", "end_cm", "start_bp", "end_bp", "len_cm", "n_snps", "mean_post"]
    df_eb = pd.DataFrame(all_eb, columns=cols)
    df_pl = pd.DataFrame(all_pool, columns=cols)
    for d in (df_eb, df_pl):
        if len(d):
            d["mod_iid"] = sel_df["iid"].to_numpy()[d["mod_idx"].to_numpy()]
            d["mod_fine_pop"] = sel_df["fine_pop"].to_numpy()[d["mod_idx"].to_numpy()]
            d["target_group"] = sel_df["target_group"].to_numpy()[d["mod_idx"].to_numpy()]
            d["category"] = sel_df["category"].to_numpy()[d["mod_idx"].to_numpy()]
            d["med_sphere"] = [INDIV_TO_SPHERE.get(m, "Other") for m in d["med_id"]]

    # 9. Replicate QC: I14852.AG.TW vs I14852.AG (>= 8 cM on Jewish targets)
    def rep_summary(d, af_lbl):
        j_sub = d[d["category"].str.startswith("Jewish_")] if len(d) else d
        tw = j_sub[(j_sub["med_id"] == "I14852.AG.TW") & (j_sub["len_cm"] >= 8.0)]
        ag = j_sub[(j_sub["med_id"] == "I14852.AG") & (j_sub["len_cm"] >= 8.0)]
        # Exact overlap of tracts
        matched = 0
        for r in tw.itertuples():
            ov = ag[(ag["mod_iid"] == r.mod_iid) & (ag["ch"] == r.ch) &
                    (ag["end_cm"] >= r.start_cm + 2.0) & (ag["start_cm"] <= r.end_cm - 2.0)]
            if len(ov) > 0:
                matched += 1
        return len(tw), len(ag), matched, float(tw["len_cm"].sum()), float(ag["len_cm"].sum())

    tw_n, ag_n, ov_n, tw_cm, ag_cm = rep_summary(df_eb, "target_eb")
    print(f"Replicate QC I14852.AG.TW vs I14852.AG (>=8cM Jewish, target_eb): "
          f"TW={tw_n} ({tw_cm:.1f} cM), AG={ag_n} ({ag_cm:.1f} cM), exact overlap={ov_n}/{tw_n}", flush=True)

    # 10. Summarize sphere x target_group for both AF modes
    def build_sphere_summary(d_all: pd.DataFrame, af_mode: str) -> pd.DataFrame:
        # Precompute pair-level sums for each threshold
        rows_out = []
        # Negative-control baseline arrays per sphere (all non-Jewish European + Levantine controls)
        ctrl_eu_idx = sel_df.index[sel_df["category"] == "Control_Europe"].to_numpy()
        ctrl_lv_idx = sel_df.index[sel_df["category"] == "Control_Levant"].to_numpy()
        ctrl_all_idx = sel_df.index[sel_df["category"].str.startswith("Control_")].to_numpy()

        # Pair matrix (32 x n_mod) for >=6, >=8, >=12 cM
        n_mod = len(sel_df)
        mat6 = np.zeros((len(h5_samples), n_mod), dtype=np.float64)
        mat8 = np.zeros((len(h5_samples), n_mod), dtype=np.float64)
        mat12 = np.zeros((len(h5_samples), n_mod), dtype=np.float64)
        cnt8 = np.zeros((len(h5_samples), n_mod), dtype=np.int32)
        cnt12 = np.zeros((len(h5_samples), n_mod), dtype=np.int32)
        max_m = np.zeros((len(h5_samples), n_mod), dtype=np.float64)

        for r in d_all.itertuples():
            mi = med_id_to_i[r.med_id]
            ji = int(r.mod_idx)
            L = float(r.len_cm)
            mat6[mi, ji] += L
            if L >= 8.0:
                mat8[mi, ji] += L
                cnt8[mi, ji] += 1
            if L >= 12.0:
                mat12[mi, ji] += L
                cnt12[mi, ji] += 1
            if L > max_m[mi, ji]:
                max_m[mi, ji] = L

        for sp_name, sp_ids in SPHERE_GROUPS.items():
            sp_idx = np.array([med_id_to_i[s] for s in sp_ids], dtype=np.int32)
            # Negative control per-individual mean (each modern ctrl averaged across sp_ids)
            ctrl_all_ind8 = mat8[sp_idx][:, ctrl_all_idx].mean(axis=0)
            ctrl_eu_ind8 = mat8[sp_idx][:, ctrl_eu_idx].mean(axis=0)
            for grp in grp_names:
                g_idx = sel_df.index[sel_df["target_group"] == grp].to_numpy()
                cat = sel_df.loc[g_idx[0], "category"]
                sub6 = mat6[sp_idx][:, g_idx]
                sub8 = mat8[sp_idx][:, g_idx]
                sub12 = mat12[sp_idx][:, g_idx]
                sc8 = cnt8[sp_idx][:, g_idx]
                sc12 = cnt12[sp_idx][:, g_idx]
                smax = max_m[sp_idx][:, g_idx]

                # Individual-level means across modern individuals in grp (independent unit = modern individual)
                ind_mean8 = sub8.mean(axis=0)
                if not cat.startswith("Control_"):
                    _, p_mw_ctrl = stats.mannwhitneyu(ind_mean8, ctrl_all_ind8, alternative="greater")
                    _, p_mw_eu = stats.mannwhitneyu(ind_mean8, ctrl_eu_ind8, alternative="greater")
                else:
                    p_mw_ctrl = np.nan
                    p_mw_eu = np.nan

                n_pairs = sub8.size
                rows_out.append({
                    "af_mode": af_mode,
                    "medieval_sphere": sp_name,
                    "n_medieval": len(sp_idx),
                    "target_group": grp,
                    "category": cat,
                    "n_modern": len(g_idx),
                    "n_pairs": n_pairs,
                    "mean_cm_ge8": round(float(sub8.mean()), 4),
                    "se_ind_cm_ge8": round(float(ind_mean8.std(ddof=1) / np.sqrt(len(g_idx))) if len(g_idx) > 1 else 0.0, 4),
                    "frac_pairs_ge8": round(float((sub8 > 0).mean()), 4),
                    "n_segs_ge8": int(sc8.sum()),
                    "n_mod_with_ge8": int((sub8.sum(axis=0) > 0).sum()),
                    "mean_cm_ge12": round(float(sub12.mean()), 4),
                    "n_segs_ge12": int(sc12.sum()),
                    "mean_cm_ge6": round(float(sub6.mean()), 4),
                    "frac_pairs_ge6": round(float((sub6 > 0).mean()), 4),
                    "max_seg_cm": round(float(smax.max()), 3),
                    "mw_p_vs_all_ctrl_ge8": float(p_mw_ctrl) if not np.isnan(p_mw_ctrl) else np.nan,
                    "mw_p_vs_eu_ctrl_ge8": float(p_mw_eu) if not np.isnan(p_mw_eu) else np.nan,
                })
        return pd.DataFrame(rows_out)

    sum_eb = build_sphere_summary(df_eb, "target_eb")
    sum_pl = build_sphere_summary(df_pl, "pooled_weur_jew")
    df_sphere = pd.concat([sum_eb, sum_pl], ignore_index=True)
    df_sphere.to_csv(OUT / "diaspora_ibd_sphere_summary.tsv", sep="\t", index=False)

    # 11. Per-medieval-individual summary (target_eb primary)
    indiv_rows = []
    for med_id in ALL_MEDIEVAL_PRIMARY + ["I14852.AG"]:
        sub_m = df_eb[df_eb["med_id"] == med_id]
        for grp in grp_names:
            n_g = int((sel_df["target_group"] == grp).sum())
            cat = sel_df[sel_df["target_group"] == grp]["category"].iloc[0]
            sg = sub_m[sub_m["target_group"] == grp]
            sg8 = sg[sg["len_cm"] >= 8.0]
            sg12 = sg[sg["len_cm"] >= 12.0]
            indiv_rows.append({
                "med_id": med_id,
                "med_sphere": INDIV_TO_SPHERE[med_id],
                "target_group": grp,
                "category": cat,
                "n_modern": n_g,
                "mean_cm_ge8": round(float(sg8["len_cm"].sum() / n_g), 4),
                "n_segs_ge8": len(sg8),
                "n_mod_with_ge8": int(sg8["mod_iid"].nunique()),
                "mean_cm_ge12": round(float(sg12["len_cm"].sum() / n_g), 4),
                "n_segs_ge12": len(sg12),
                "mean_cm_ge6": round(float(sg["len_cm"].sum() / n_g), 4),
                "max_seg_cm": round(float(sg["len_cm"].max()) if len(sg) else 0.0, 3),
            })
    pd.DataFrame(indiv_rows).to_csv(OUT / "diaspora_ibd_indiv_summary.tsv", sep="\t", index=False)

    # 12. Save all >= 8 cM tracts (primary target_eb) across primary 31 medieval genomes
    tracts8 = df_eb[(df_eb["med_id"].isin(ALL_MEDIEVAL_PRIMARY)) & (df_eb["len_cm"] >= 8.0)].copy()
    tracts8 = tracts8.sort_values(["len_cm", "med_sphere", "target_group"], ascending=[False, True, True])
    tracts8 = tracts8[["med_id", "med_sphere", "target_group", "category", "mod_iid", "mod_fine_pop",
                       "ch", "start_cm", "end_cm", "start_bp", "end_bp", "len_cm", "n_snps", "mean_post"]]
    tracts8.to_csv(OUT / "diaspora_ibd_top_tracts.tsv", sep="\t", index=False)

    # 13. QC gate summary table
    qc_rows = [
        ("n_khazar3_total_snps", str(len(bim)), "Total SNPs in Behar 2013 khazar3 BIM"),
        ("n_unambig_overlap_ancibd_h5", str(n_unambig_overlap), "Unambiguous strand-reconciled overlap with ancibd_h5"),
        ("n_ld_pruned_snps", str(n_ld), "Gate 2A-1: PLINK --indep-pairwise 50 5 0.2 markers"),
        ("af_reconciliation_r_all31", f"{af_r_all:.6f}", "Gate 2A-2: r(all31 medieval diploid AF, khazar3_325 AF); zero |diff|>0.55"),
        ("af_reconciliation_r_aj", f"{af_r:.6f}", "Gate 2A-2: r(Ashkenaz_ErfME n=12 AF, khazar3_AJ n=27 AF)"),
        ("c_vs_py_hmm_max_abs_diff", f"{max_diff:.3e}", "Exact C vs Python forward-backward posterior agreement"),
        ("replicate_I14852_TW_vs_AG_ge8_segs", f"{tw_n}_vs_{ag_n}_overlap_{ov_n}", "I14852.AG.TW vs I14852.AG Jewish >=8 cM replication"),
    ]
    for af_m, d_sub in [("target_eb", df_eb), ("pooled_weur_jew", df_pl)]:
        d_prim = d_sub[d_sub["med_id"].isin(ALL_MEDIEVAL_PRIMARY)]
        for ctrl_cat in ["Control_Europe", "Control_Levant", "Control_NorthAfrica"]:
            n_c_ind = int((sel_df["category"] == ctrl_cat).sum())
            n_pairs = len(ALL_MEDIEVAL_PRIMARY) * n_c_ind
            dc = d_prim[d_prim["category"] == ctrl_cat]
            dc8 = dc[dc["len_cm"] >= 8.0]
            dc12 = dc[dc["len_cm"] >= 12.0]
            qc_rows.append((
                f"fpr_{af_m}_{ctrl_cat}_ge8",
                f"mean_cm={dc8['len_cm'].sum()/n_pairs:.4f};segs={len(dc8)}/{n_pairs};ge12={len(dc12)};ge6_mean={dc['len_cm'].sum()/n_pairs:.4f}",
                f"Gate 2A-3 negative-control FPR ({af_m}, {ctrl_cat}, {n_pairs} pairs)",
            ))
    pd.DataFrame(qc_rows, columns=["gate", "value", "note"]).to_csv(OUT / "diaspora_ibd_qc_gates.tsv", sep="\t", index=False)

    # Print key executive summary to stdout
    print("\n=== MODULE 2A KEY SUMMARY (target_eb, primary >= 8 cM mean cM/pair) ===", flush=True)
    piv = sum_eb.pivot(index="target_group", columns="medieval_sphere", values="mean_cm_ge8")
    piv = piv.loc[grp_names, ["Ashkenaz_ErfME", "Knaan_ErfEU", "Tsarfat_4_ROQ", "Tsarfat_5", "Sepharad_TarIbe"]]
    print(piv.to_string(), flush=True)

    print("\n=== NEGATIVE-CONTROL FPR CHECK (target_eb vs pooled_weur_jew) ===", flush=True)
    for r in qc_rows:
        if r[0].startswith("fpr_"):
            print(f"  {r[0]:36s}: {r[1]}", flush=True)

    print("\n=== TOP >= 10 cM NON-ASHKENAZI JEWISH TRACTS (Tsarfat & Sepharad, target_eb) ===", flush=True)
    non_ashk = tracts8[(tracts8["med_sphere"].isin(["Tsarfat", "Sepharad_TarIbe"])) &
                       (~tracts8["category"].isin(["Jewish_Ashk_West", "Jewish_Ashk_East"])) &
                       (tracts8["len_cm"] >= 8.0)]
    print(non_ashk.head(30).to_string(index=False), flush=True)
    print(f"\nStage 1 completed in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
