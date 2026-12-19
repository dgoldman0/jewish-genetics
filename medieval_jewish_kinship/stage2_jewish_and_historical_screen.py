#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 2 (on geekom):
Ascertainment-invariant double-centered R_dc + variance-stabilized Z_all/Z_tv +
C-accelerated LD-thinned pseudo-haploid IBD1 HMM + allele-sharing symmetry screen across:
  1. All 1,225 pairs among the 50 focal medieval Jewish individuals
     (11 Tàrrega + 33 Erfurt + 6 Norwich, including all 14 un-imputed burials).
  2. All ~294,000 focal Jewish x historical AADR v66.p1 cross-pairs
     (500 BCE – 1850 CE West Eurasia, North Africa & Near East, n ~ 5,876).
  3. Validation Gates 0, 1 (7 Erfurt tech duplicates + Norwich archive triplet),
     2 (annotated Erfurt/cross-site kin controls), and 3 (300 distant non-Jewish controls).
  4. Unannotated medieval Jewish-profile screen across all historical AADR genomes
     (>= 50k SNPs) using transversion f4 contrasts and top-peer TV R_dc / pHMM sharing,
     with Norwich (labeled England_Medieval in AADR) as built-in positive control.
"""
from __future__ import annotations

import collections
import csv
import ctypes
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

NPZ_PATH = Path(os.environ.get("HIST_NPZ", str(WORK / "medieval_jewish_and_hist_2m.npz")))
ROSTER_PATH = Path(os.environ.get("HIST_ROSTER", str(OUT / "historical_roster.tsv")))

MIN_HS = 0.02
LD_THIN_CM = 0.035
STITCH_GAP_CM = 2.0
N_REF_PANEL = 500
N_NEG_CTRL = 300

C_HMM_SRC = r"""
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

double phmm_chr_hs(
    int n,
    const double *cm,
    const float *d,
    const float *hs,
    double scale,
    double lam01,
    double lam10,
    double pi1,
    float *post1_out
) {
    if (n <= 0) return 0.0;

    double *a0 = (double *)malloc((size_t)n * sizeof(double));
    double *a1 = (double *)malloc((size_t)n * sizeof(double));
    double *em0_arr = (double *)malloc((size_t)n * sizeof(double));
    double *em1_arr = (double *)malloc((size_t)n * sizeof(double));
    if (!a0 || !a1 || !em0_arr || !em1_arr) {
        free(a0); free(a1); free(em0_arr); free(em1_arr);
        return 0.0;
    }

    double ll_ibd0 = 0.0;
    double ll_hmm = 0.0;

    for (int i = 0; i < n; ++i) {
        double e0 = scale * (double)hs[i];
        if (e0 < 0.005) e0 = 0.005;
        if (e0 > 0.495) e0 = 0.495;
        double e1 = 0.75 * e0;

        float di = d[i];
        double em0, em1;
        if (di > 0.75f) {
            em0 = log(e0);
            em1 = log(e1);
        } else if (di < 0.25f) {
            em0 = log(1.0 - e0);
            em1 = log(1.0 - e1);
        } else {
            em0 = 0.5 * (log(e0) + log(1.0 - e0));
            em1 = 0.5 * (log(e1) + log(1.0 - e1));
        }
        em0_arr[i] = em0;
        em1_arr[i] = em1;
        ll_ibd0 += em0;

        if (i == 0) {
            double p0 = log(1.0 - pi1) + em0;
            double p1 = log(pi1) + em1;
            double mx = (p0 > p1) ? p0 : p1;
            double s0 = exp(p0 - mx), s1 = exp(p1 - mx);
            double z = s0 + s1;
            a0[0] = s0 / z;
            a1[0] = s1 / z;
            ll_hmm += mx + log(z);
        } else {
            double dm = (cm[i] - cm[i - 1]) * 0.01;
            if (dm < 1e-6) dm = 1e-6;
            if (dm > 0.5) dm = 0.5;
            double t01 = 1.0 - exp(-lam01 * dm);
            double t10 = 1.0 - exp(-lam10 * dm);
            if (t01 < 1e-12) t01 = 1e-12;
            if (t10 < 1e-12) t10 = 1e-12;
            double t00 = 1.0 - t01;
            double t11 = 1.0 - t10;

            double f0 = a0[i - 1] * t00 + a1[i - 1] * t10;
            double f1 = a0[i - 1] * t01 + a1[i - 1] * t11;
            double lp0 = log(f0) + em0;
            double lp1 = log(f1) + em1;
            double mx = (lp0 > lp1) ? lp0 : lp1;
            double s0 = exp(lp0 - mx), s1 = exp(lp1 - mx);
            double z = s0 + s1;
            a0[i] = s0 / z;
            a1[i] = s1 / z;
            ll_hmm += mx + log(z);
        }
    }

    double b0 = 1.0, b1 = 1.0;
    post1_out[n - 1] = (float)a1[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        double dm = (cm[i + 1] - cm[i]) * 0.01;
        if (dm < 1e-6) dm = 1e-6;
        if (dm > 0.5) dm = 0.5;
        double t01 = 1.0 - exp(-lam01 * dm);
        double t10 = 1.0 - exp(-lam10 * dm);
        if (t01 < 1e-12) t01 = 1e-12;
        if (t10 < 1e-12) t10 = 1e-12;
        double t00 = 1.0 - t01;
        double t11 = 1.0 - t10;

        double em0 = em0_arr[i + 1], em1 = em1_arr[i + 1];
        double mx = (em0 > em1) ? em0 : em1;
        double e0v = exp(em0 - mx), e1v = exp(em1 - mx);

        double nb0 = t00 * e0v * b0 + t01 * e1v * b1;
        double nb1 = t10 * e0v * b0 + t11 * e1v * b1;
        double bz = nb0 + nb1;
        if (bz > 0.0) { b0 = nb0 / bz; b1 = nb1 / bz; }
        double p0 = a0[i] * b0;
        double p1 = a1[i] * b1;
        double pz = p0 + p1;
        post1_out[i] = (pz > 0.0) ? (float)(p1 / pz) : 0.0f;
    }

    free(a0); free(a1); free(em0_arr); free(em1_arr);
    return ll_hmm - ll_ibd0;
}

int greedy_thin_cm(int n, const double *cm, double min_gap_cm, int *keep_idx_out) {
    if (n <= 0) return 0;
    int m = 0;
    double last = -1e9;
    for (int i = 0; i < n; ++i) {
        if (cm[i] - last >= min_gap_cm) {
            keep_idx_out[m++] = i;
            last = cm[i];
        }
    }
    return m;
}
"""


def compile_hmm() -> ctypes.CDLL:
    c_path = WORK / "phmm_chr_mjk.c"
    so_path = WORK / "libphmm_chr_mjk.so"
    c_path.write_text(C_HMM_SRC)
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    lib = ctypes.CDLL(str(so_path))
    lib.phmm_chr_hs.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_float),
    ]
    lib.phmm_chr_hs.restype = ctypes.c_double
    lib.greedy_thin_cm.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.greedy_thin_cm.restype = ctypes.c_int
    return lib


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    if any(math.isnan(x) for x in (lat1, lon1, lat2, lon2)):
        return float("nan")
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp * 0.5) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl * 0.5) ** 2
    return 2.0 * r * math.asin(min(1.0, math.sqrt(a)))


def alt_ref_k1(ga: np.ndarray, gb: np.ndarray, f: np.ndarray) -> tuple[float, float]:
    denom = float(np.sum(f * (1.0 - f)))
    if denom < 1e-6:
        return 0.0, 0.0
    k1_alt = 2.0 * (float(np.sum((ga == 2) & (gb == 2))) - float(np.sum(f * f))) / denom
    k1_ref = 2.0 * (float(np.sum((ga == 0) & (gb == 0))) - float(np.sum((1.0 - f) * (1.0 - f)))) / denom
    return k1_alt, k1_ref


def extract_stitched_tracts(
    c: int,
    mode: str,
    cm_c: np.ndarray,
    bp_c: np.ndarray,
    d_c: np.ndarray,
    ga_c: np.ndarray,
    gb_c: np.ndarray,
    f_c: np.ndarray,
    hs_c: np.ndarray,
    post1: np.ndarray,
    sc: float,
    min_cm: float,
    min_snps: int,
    min_llr: float,
) -> list[dict]:
    n = cm_c.size
    raw_runs: list[tuple[int, int]] = []
    in_run = False
    rs = 0
    for k in range(n + 1):
        st = (post1[k] >= 0.50) if k < n else False
        if st and not in_run:
            in_run = True
            rs = k
        elif (not st) and in_run:
            in_run = False
            raw_runs.append((rs, k - 1))
    if not raw_runs:
        return []

    merged: list[tuple[int, int]] = [raw_runs[0]]
    for rs, re in raw_runs[1:]:
        prs, pre = merged[-1]
        if float(cm_c[rs] - cm_c[pre]) <= STITCH_GAP_CM:
            merged[-1] = (prs, re)
        else:
            merged.append((rs, re))

    e0_v = np.clip(sc * hs_c.astype(np.float64), 0.005, 0.495)
    e1_v = 0.75 * e0_v
    tracts = []
    for rs, re in merged:
        length = float(cm_c[re] - cm_c[rs])
        ns = re - rs + 1
        if length < min_cm or ns < min_snps:
            continue
        seg_d = d_c[rs : re + 1].astype(np.float64)
        seg_e0 = e0_v[rs : re + 1]
        seg_e1 = e1_v[rs : re + 1]
        obs_r = float(seg_d.sum() / max(1e-6, seg_e0.sum()))
        t_llr = float(
            np.sum(
                seg_d * (np.log(seg_e1) - np.log(seg_e0))
                + (1.0 - seg_d) * (np.log(1.0 - seg_e1) - np.log(1.0 - seg_e0))
            )
        )
        mean_p1 = float(post1[rs : re + 1].mean())
        k1a, k1r = alt_ref_k1(ga_c[rs : re + 1], gb_c[rs : re + 1], f_c[rs : re + 1])
        if t_llr >= min_llr and mean_p1 >= 0.65:
            tracts.append({
                "mode": mode,
                "chrom": c,
                "start_bp": int(bp_c[rs]),
                "end_bp": int(bp_c[re]),
                "start_cm": round(float(cm_c[rs]), 2),
                "end_cm": round(float(cm_c[re]), 2),
                "len_cm": round(length, 2),
                "n_snps": ns,
                "obs_R": round(obs_r, 4),
                "k1_alt": round(k1a, 3),
                "k1_ref": round(k1r, 3),
                "scale_bg": round(sc, 4),
                "tract_llr": round(t_llr, 2),
                "mean_post1": round(mean_p1, 4),
            })
    return tracts


def run_pair_hmm(
    lib: ctypes.CDLL,
    gi: np.ndarray,
    gj: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    cm_arr: np.ndarray,
    bp_arr: np.ndarray,
    f_arr: np.ndarray,
    hs_arr: np.ndarray,
    is_tv: np.ndarray,
    scale_all: float,
    scale_tv: float,
    ov_tv_total: int,
    lam01: float = 0.35,
    lam10: float = 3.5,
    pi1: float = 0.04,
) -> tuple[dict, list[dict]]:
    min_snps_tv = max(6, min(14, int(ov_tv_total // 400)))
    res = {}
    all_tracts = []

    m_all = (gi != 3) & (gj != 3)
    k1a_gw_all, k1r_gw_all = alt_ref_k1(gi[m_all], gj[m_all], f_arr[m_all])
    m_tv = m_all & is_tv
    k1a_gw_tv, k1r_gw_tv = alt_ref_k1(gi[m_tv], gj[m_tv], f_arr[m_tv])
    res["k1_alt_gw_all"] = round(k1a_gw_all, 4)
    res["k1_ref_gw_all"] = round(k1r_gw_all, 4)
    res["k1_alt_gw_tv"] = round(k1a_gw_tv, 4)
    res["k1_ref_gw_tv"] = round(k1r_gw_tv, 4)

    for mode, tv_only, sc, min_cm, min_snps, min_llr in [
        ("all", False, scale_all, 12.0, 30, 5.0),
        ("tv", True, scale_tv, 12.0, min_snps_tv, 3.0),
    ]:
        total_llr = 0.0
        total_ibd_cm = 0.0
        max_tract_cm = 0.0
        n_tracts = 0
        post_ibd_cm = 0.0
        chr_ibd_fracs = []
        tr_ga, tr_gb, tr_f = [], [], []

        for c, s, e in chr_slices:
            a = gi[s:e]
            b = gj[s:e]
            mask = (a != 3) & (b != 3)
            if tv_only:
                mask &= is_tv[s:e]
            idx = np.flatnonzero(mask)
            n0 = int(idx.size)
            if n0 < 15:
                continue
            cm_full = np.ascontiguousarray(cm_arr[s:e][idx], dtype=np.float64)
            keep_buf = np.empty(n0, dtype=np.int32)
            n = int(
                lib.greedy_thin_cm(
                    n0,
                    cm_full.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    float(LD_THIN_CM),
                    keep_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                )
            )
            if n < 15:
                continue
            kidx = idx[keep_buf[:n]]
            cm_c = np.ascontiguousarray(cm_arr[s:e][kidx], dtype=np.float64)
            bp_c = bp_arr[s:e][kidx]
            f_c = f_arr[s:e][kidx]
            hs_c = np.ascontiguousarray(hs_arr[s:e][kidx], dtype=np.float32)
            ga_c = a[kidx]
            gb_c = b[kidx]
            xa = ga_c.astype(np.float32) * 0.5
            xb = gb_c.astype(np.float32) * 0.5
            d_c = np.ascontiguousarray(xa + xb - 2.0 * xa * xb, dtype=np.float32)

            post1 = np.empty(n, dtype=np.float32)
            llr_c = float(
                lib.phmm_chr_hs(
                    n,
                    cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    d_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    hs_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    float(sc),
                    float(lam01),
                    float(lam10),
                    float(pi1),
                    post1.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                )
            )
            total_llr += llr_c
            if n > 1:
                dcm = np.diff(cm_c)
                chr_len = float(cm_c[-1] - cm_c[0])
                p_cm = float(np.sum(dcm * 0.5 * (post1[:-1] + post1[1:])))
                post_ibd_cm += p_cm
                if chr_len >= 20.0:
                    chr_ibd_fracs.append(p_cm / chr_len)

            trs = extract_stitched_tracts(
                c, mode, cm_c, bp_c, d_c, ga_c, gb_c, f_c, hs_c, post1, sc, min_cm, min_snps, min_llr
            )
            for tr in trs:
                n_tracts += 1
                total_ibd_cm += tr["len_cm"]
                if tr["len_cm"] > max_tract_cm:
                    max_tract_cm = tr["len_cm"]
                all_tracts.append(tr)
                in_tr = (cm_c >= tr["start_cm"] - 1e-6) & (cm_c <= tr["end_cm"] + 1e-6)
                tr_ga.append(ga_c[in_tr])
                tr_gb.append(gb_c[in_tr])
                tr_f.append(f_c[in_tr])

        if tr_ga:
            tk1a, tk1r = alt_ref_k1(np.concatenate(tr_ga), np.concatenate(tr_gb), np.concatenate(tr_f))
        else:
            tk1a, tk1r = 0.0, 0.0

        res[f"llr_{mode}"] = round(total_llr, 2)
        res[f"ibd_cm_{mode}"] = round(total_ibd_cm, 2)
        res[f"post_cm_{mode}"] = round(post_ibd_cm, 2)
        res[f"max_tract_{mode}"] = round(max_tract_cm, 2)
        res[f"n_tracts_{mode}"] = n_tracts
        res[f"tract_k1_alt_{mode}"] = round(tk1a, 3)
        res[f"tract_k1_ref_{mode}"] = round(tk1r, 3)
        if mode == "tv":
            res["min_chr_post1_tv"] = round(min(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
            res["max_chr_post1_tv"] = round(max(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
    return res, all_tracts


def pairwise_block_R(
    G: np.ndarray,
    H_s: np.ndarray,
    is_tv: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    rows_a: np.ndarray,
    rows_b: np.ndarray,
    keep_chr: bool = False,
):
    """Exact heterozygosity-normalized mismatch between rows_a (Na) and rows_b (Nb)."""
    na, nb = rows_a.size, rows_b.size
    ov_all = np.zeros((na, nb), dtype=np.float32)
    mis_all = np.zeros((na, nb), dtype=np.float32)
    exp_all = np.zeros((na, nb), dtype=np.float32)
    ov_tv = np.zeros((na, nb), dtype=np.float32)
    mis_tv = np.zeros((na, nb), dtype=np.float32)
    exp_tv = np.zeros((na, nb), dtype=np.float32)
    R_chr_all = np.full((22, na, nb), np.nan, dtype=np.float32) if keep_chr else None
    R_chr_tv = np.full((22, na, nb), np.nan, dtype=np.float32) if keep_chr else None

    for ci, (c, s, e) in enumerate(chr_slices):
        Ga = G[rows_a, s:e]
        Gb = G[rows_b, s:e]
        Hc = H_s[s:e]
        Ma = (Ga != 3).astype(np.float32)
        Mb = (Gb != 3).astype(np.float32)
        Xa = np.where(Ga != 3, Ga.astype(np.float32) * 0.5, 0.0).astype(np.float32)
        Xb = np.where(Gb != 3, Gb.astype(np.float32) * 0.5, 0.0).astype(np.float32)

        ov_c = Ma @ Mb.T
        mis_c = (Xa @ Mb.T) + (Ma @ Xb.T) - 2.0 * (Xa @ Xb.T)
        np.maximum(mis_c, 0.0, out=mis_c)
        exp_c = (Ma * Hc[None, :]) @ Mb.T
        ov_all += ov_c
        mis_all += mis_c
        exp_all += exp_c
        if keep_chr:
            with np.errstate(divide="ignore", invalid="ignore"):
                R_chr_all[ci] = np.where(exp_c >= 30.0, mis_c / exp_c, np.nan)

        tv_c = is_tv[s:e]
        Mat, Mbt, Xat, Xbt, Ht = Ma[:, tv_c], Mb[:, tv_c], Xa[:, tv_c], Xb[:, tv_c], Hc[tv_c]
        ov_ct = Mat @ Mbt.T
        mis_ct = (Xat @ Mbt.T) + (Mat @ Xbt.T) - 2.0 * (Xat @ Xbt.T)
        np.maximum(mis_ct, 0.0, out=mis_ct)
        exp_ct = (Mat * Ht[None, :]) @ Mbt.T
        ov_tv += ov_ct
        mis_tv += mis_ct
        exp_tv += exp_ct
        if keep_chr:
            with np.errstate(divide="ignore", invalid="ignore"):
                R_chr_tv[ci] = np.where(exp_ct >= 10.0, mis_ct / exp_ct, np.nan)

    with np.errstate(divide="ignore", invalid="ignore"):
        R_all = np.where(exp_all > 0, mis_all / exp_all, np.nan)
        R_tv = np.where(exp_tv > 0, mis_tv / exp_tv, np.nan)
    return ov_all, exp_all, R_all, ov_tv, exp_tv, R_tv, R_chr_all, R_chr_tv


def main() -> None:
    t0 = time.time()
    print("=== Stage 2: Medieval Jewish + Historical AADR v66.p1 (500 BCE–1850 CE) Kinship & Profile Screen ===", flush=True)
    lib = compile_hmm()

    roster = []
    with ROSTER_PATH.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            r["idx"] = int(r["idx"])
            r["snps_1240k"] = int(r["snps_1240k"])
            r["date_ce"] = float(r["date_ce"])
            try:
                r["lat_f"] = float(r["lat"])
            except Exception:
                r["lat_f"] = float("nan")
            try:
                r["lon_f"] = float(r["lon"])
            except Exception:
                r["lon_f"] = float("nan")
            r["is_dmg_restricted"] = "_d." in r["genetic_id"] or r["genetic_id"].endswith("_d")
            roster.append(r)
    n_ind = len(roster)
    gid_to_idx = {r["genetic_id"]: r["idx"] for r in roster}

    focal_idx = np.array([r["idx"] for r in roster if r["role"].startswith("FOCAL_")], dtype=np.int64)
    self_idx = np.array([r["idx"] for r in roster if r["role"] == "SELF_CTRL_ERFURT"], dtype=np.int64)
    focal_plus_self = np.concatenate([focal_idx, self_idx])
    bg_idx = np.array([r["idx"] for r in roster if r["role"] == "BG_HISTORICAL"], dtype=np.int64)
    out_idx = np.array([r["idx"] for r in roster if r["role"] == "OUTGROUP_AFR"], dtype=np.int64)
    print(
        f"Roster: {n_ind:,} total ({focal_idx.size} focal Jewish, {self_idx.size} Erfurt self-ctrls, "
        f"{bg_idx.size:,} historical BG, {out_idx.size} Yoruba.DG)",
        flush=True,
    )

    # 1. Unpack packed_mat and mask MHC (chr6:25-35Mb) & chr8p23 (chr8:7-13Mb)
    with np.load(str(NPZ_PATH), allow_pickle=True) as z:
        packed = z["packed_mat"]
        gids_npz = [str(x) for x in z["genetic_id"]]
        chr_raw = z["chrom"].astype(np.int16)
        bp_raw = z["bp37"].astype(np.int32)
        cm_raw = z["cm"].astype(np.float64) * 100.0
        tv_raw = z["is_tv"].astype(bool)
    assert len(gids_npz) == n_ind and all(gids_npz[i] == roster[i]["genetic_id"] for i in range(n_ind))

    # Check whether cm_raw is already in cM or Morgans (max chr1 ~286 cM vs ~2.86 M)
    if float(np.max(cm_raw)) > 1000.0:
        cm_raw = cm_raw / 100.0  # was already in cM!
    print(f"Genetic map range check: chr1 max = {float(cm_raw[chr_raw == 1].max()):.2f} cM", flush=True)
    assert 200.0 < float(cm_raw[chr_raw == 1].max()) < 350.0, "Unexpected cM scale!"

    keep_mask = ~(
        ((chr_raw == 6) & (bp_raw >= 25_000_000) & (bp_raw <= 35_000_000))
        | ((chr_raw == 8) & (bp_raw >= 7_000_000) & (bp_raw <= 13_000_000))
    )
    n_grid = chr_raw.size
    rlen = packed.shape[1]
    G_unp = np.empty((n_ind, int(keep_mask.sum())), dtype=np.uint8)
    buf = np.empty(rlen * 4, dtype=np.uint8)
    km_idx = np.flatnonzero(keep_mask)
    for i in range(n_ind):
        b = packed[i]
        buf[0::4] = (b >> 6) & 3
        buf[1::4] = (b >> 4) & 3
        buf[2::4] = (b >> 2) & 3
        buf[3::4] = b & 3
        G_unp[i] = buf[km_idx]
    del packed, buf

    # Compute unbiased polymorphic SNP H_s across BG_HISTORICAL
    Gbg = G_unp[bg_idx]
    n_call = (Gbg != 3).sum(axis=0)
    alt_cnt = (Gbg == 2).sum(axis=0).astype(np.float64) + 0.5 * (Gbg == 1).sum(axis=0).astype(np.float64)
    f_raw = np.where(n_call >= 50, alt_cnt / np.maximum(1, n_call), np.nan)
    H_raw = 2.0 * f_raw * (1.0 - f_raw)
    keep_snp = (~np.isnan(H_raw)) & (H_raw >= MIN_HS)

    G = np.ascontiguousarray(G_unp[:, keep_snp])
    del G_unp, Gbg
    aut_chr = chr_raw[keep_mask][keep_snp]
    aut_bp = bp_raw[keep_mask][keep_snp]
    aut_cm = cm_raw[keep_mask][keep_snp]
    aut_tv = tv_raw[keep_mask][keep_snp]
    f_s = f_raw[keep_snp].astype(np.float64)
    H_s = H_raw[keep_snp].astype(np.float32)
    print(f"Retained polymorphic SNPs (H_s>={MIN_HS}, MHC/8p23 masked): {H_s.size:,} (TV: {int(aut_tv.sum()):,}) in {time.time() - t0:.1f}s", flush=True)

    chr_slices = []
    for c in range(1, 23):
        pos = np.flatnonzero(aut_chr == c)
        assert pos.size > 0 and pos[-1] - pos[0] + 1 == pos.size
        chr_slices.append((c, int(pos[0]), int(pos[-1]) + 1))

    # 2. Build geographically stratified 500-individual non-Jewish historical reference panel for double-centering
    rng = np.random.default_rng(2026)
    by_cnt = collections.defaultdict(list)
    for idx in bg_idx:
        r = roster[idx]
        if r["snps_1240k"] >= 250_000 and not r["is_dmg_restricted"] and not math.isnan(r["lat_f"]):
            by_cnt[r["country"]].append(int(idx))
    ref_list = []
    # Round-robin stratified sample up to 25 per country for balanced West Eurasian/Med/NE coverage
    for cnt in sorted(by_cnt.keys()):
        arr = by_cnt[cnt]
        rng.shuffle(arr)
        ref_list.extend(arr[:22])
    rng.shuffle(ref_list)
    ref_idx = np.sort(np.array(ref_list[:N_REF_PANEL], dtype=np.int64))
    print(f"Selected {ref_idx.size} geographically stratified non-Jewish historical reference genomes ({len(by_cnt)} countries)", flush=True)

    # Compute ALL (n_ind) x REF (500) R_all and R_tv for unbiased individual baselines b[i]
    t1 = time.time()
    all_idx = np.arange(n_ind, dtype=np.int64)
    ov_ar, exp_ar, R_ar, ov_tr, exp_tr, R_tr, _, _ = pairwise_block_R(G, H_s, aut_tv, chr_slices, all_idx, ref_idx, keep_chr=False)
    # Mask self-matches and same-country matches inside ref baseline where possible
    ref_cnt = np.array([roster[i]["country"] for i in ref_idx])
    ref_loc = np.array([roster[i]["locality"] for i in ref_idx])
    ba = np.empty(n_ind, dtype=np.float64)
    bt = np.empty(n_ind, dtype=np.float64)
    for i in range(n_ind):
        not_self = (ref_idx != i) & (ref_loc != roster[i]["locality"])
        ma = not_self & (ov_ar[i] >= 3_000) & np.isfinite(R_ar[i])
        mt = not_self & (ov_tr[i] >= 600) & np.isfinite(R_tr[i])
        ba[i] = float(np.median(R_ar[i, ma])) if ma.sum() >= 20 else np.nan
        bt[i] = float(np.median(R_tr[i, mt])) if mt.sum() >= 20 else np.nan
    med_ba = float(np.nanmedian(ba[ref_idx]))
    med_bt = float(np.nanmedian(bt[ref_idx]))
    ba = np.where(np.isfinite(ba), ba, med_ba)
    bt = np.where(np.isfinite(bt), bt, med_bt)
    print(f"Computed unbiased double-centering baselines across {n_ind:,} genomes in {time.time() - t1:.1f}s (med_ba={med_ba:.4f}, med_bt={med_bt:.4f})", flush=True)

    # 3. Calibrate variance-stabilized Z_all and Z_tv on REF x REF distant pairs (>=1,000 km)
    t2 = time.time()
    ov_rr, exp_rr, R_rr, ov_rr_t, exp_rr_t, R_rr_t, _, _ = pairwise_block_R(G, H_s, aut_tv, chr_slices, ref_idx, ref_idx, keep_chr=False)
    Rdc_rr_a = R_rr / ((ba[ref_idx, None] * ba[None, ref_idx]) / med_ba)
    Rdc_rr_t = R_rr_t / ((bt[ref_idx, None] * bt[None, ref_idx]) / med_bt)

    dist_pairs_a, dist_pairs_t = [], []
    neg_pool = []
    nr = ref_idx.size
    for a in range(nr):
        ra = roster[ref_idx[a]]
        for b in range(a + 1, nr):
            rb = roster[ref_idx[b]]
            dkm = haversine_km(ra["lat_f"], ra["lon_f"], rb["lat_f"], rb["lon_f"])
            if not (dkm >= 1000.0):
                continue
            if ov_rr[a, b] >= 10_000 and np.isfinite(Rdc_rr_a[a, b]):
                dist_pairs_a.append((Rdc_rr_a[a, b], exp_rr[a, b]))
            if ov_rr_t[a, b] >= 2_000 and np.isfinite(Rdc_rr_t[a, b]):
                dist_pairs_t.append((Rdc_rr_t[a, b], exp_rr_t[a, b]))
                if ov_rr[a, b] >= 10_000:
                    neg_pool.append((int(ref_idx[a]), int(ref_idx[b]), float(Rdc_rr_a[a, b]), float(Rdc_rr_t[a, b]), float(exp_rr[a, b]), float(exp_rr_t[a, b]), int(ov_rr[a, b]), int(ov_rr_t[a, b]), dkm))

    arr_da = np.array(dist_pairs_a, dtype=np.float64)
    arr_dt = np.array(dist_pairs_t, dtype=np.float64)
    # Fit variance-stabilized SE: sqrt(c_shot / exp + c_floor) matching empirical distant dispersion
    # Use standard form: se = scale * sqrt(1.0 / exp + floor_var) calibrated across empirical distant pairs
    # First estimate floor_var from high-overlap distant pairs (top quartile of exp)
    q75_a = np.percentile(arr_da[:, 1], 75)
    q75_t = np.percentile(arr_dt[:, 1], 75)
    hi_a = arr_da[arr_da[:, 1] >= q75_a, 0]
    hi_t = arr_dt[arr_dt[:, 1] >= q75_t, 0]
    med_da = float(np.median(arr_da[:, 0]))
    med_dt = float(np.median(arr_dt[:, 0]))
    mad_hi_a = 1.4826 * float(np.median(np.abs(hi_a - np.median(hi_a))))
    mad_hi_t = 1.4826 * float(np.median(np.abs(hi_t - np.median(hi_t))))
    floor_a = max(1e-5, mad_hi_a ** 2 - 1.0 / float(np.median(arr_da[arr_da[:, 1] >= q75_a, 1])))
    floor_t = max(1e-5, mad_hi_t ** 2 - 1.0 / float(np.median(arr_dt[arr_dt[:, 1] >= q75_t, 1])))

    def raw_se(exp_v: np.ndarray, floor_v: float) -> np.ndarray:
        return np.sqrt(1.0 / np.maximum(exp_v, 1.0) + floor_v)

    z0_a = (med_da - arr_da[:, 0]) / raw_se(arr_da[:, 1], floor_a)
    z0_t = (med_dt - arr_dt[:, 0]) / raw_se(arr_dt[:, 1], floor_t)
    c_cal_a = 1.4826 * float(np.median(np.abs(z0_a - np.median(z0_a))))
    c_cal_t = 1.4826 * float(np.median(np.abs(z0_t - np.median(z0_t))))
    print(
        f"Distant baseline calibration ({len(arr_da):,} pairs >=1,000 km): "
        f"med_Rdc_all={med_da:.4f} (floor_sd={math.sqrt(floor_a):.4f}, cal={c_cal_a:.3f}), "
        f"med_Rdc_tv={med_dt:.4f} (floor_sd={math.sqrt(floor_t):.4f}, cal={c_cal_t:.3f})",
        flush=True,
    )

    def calc_z_all(rdc: np.ndarray, exp_v: np.ndarray) -> np.ndarray:
        return (med_da - rdc) / (c_cal_a * raw_se(exp_v, floor_a))

    def calc_z_tv(rdc: np.ndarray, exp_v: np.ndarray) -> np.ndarray:
        return (med_dt - rdc) / (c_cal_t * raw_se(exp_v, floor_t))

    # 4. Exact focal_plus_self (57) x ALL (5,939) R_all, R_tv, and 22-chr R_chr
    t3 = time.time()
    ov_fa, exp_fa, R_fa, ov_ft, exp_ft, R_ft, R_chr_fa, R_chr_ft = pairwise_block_R(
        G, H_s, aut_tv, chr_slices, focal_plus_self, all_idx, keep_chr=True
    )
    esc_a = (ba[focal_plus_self, None] * ba[None, all_idx]) / med_ba
    esc_t = (bt[focal_plus_self, None] * bt[None, all_idx]) / med_bt
    Rdc_fa = R_fa / esc_a
    Rdc_ft = R_ft / esc_t
    Z_fa = calc_z_all(Rdc_fa, exp_fa)
    Z_ft = calc_z_tv(Rdc_ft, exp_ft)

    # 3-chr TV drop score (immune to genome-wide population drift!)
    # For each pair, subtract pair's own median across 22 chrs, sum 3 deepest negative deviations
    chr_dc_ft = R_chr_ft / esc_t[None, :, :]
    chr_med_ft = np.nanmedian(chr_dc_ft, axis=0)
    chr_dev_ft = chr_dc_ft - chr_med_ft[None, :, :]
    # Replace nan with 0 for sorting 3 deepest drops
    dev_sort = np.sort(np.where(np.isfinite(chr_dev_ft), chr_dev_ft, 0.0), axis=0)
    drop3_tv = -(dev_sort[0] + dev_sort[1] + dev_sort[2])
    print(f"Computed exact 57 x {n_ind:,} R_dc/Z/22-chr matrices in {time.time() - t3:.1f}s", flush=True)

    # Helper to compute p85-clamped HMM background scale for any pair (i, j)
    focal_pos_map = {int(g): k for k, g in enumerate(focal_plus_self)}

    def pair_hmm_scales(gi_idx: int, gj_idx: int, esc_all_v: float, esc_tv_v: float) -> tuple[float, float]:
        if gi_idx in focal_pos_map:
            fi = focal_pos_map[gi_idx]
            ca = R_chr_fa[:, fi, gj_idx]
            ct = R_chr_ft[:, fi, gj_idx]
            va = ca[np.isfinite(ca)]
            vt = ct[np.isfinite(ct)]
            sc_a = max(0.95 * esc_all_v, float(np.percentile(va, 85))) if va.size >= 8 else esc_all_v
            sc_t = max(0.95 * esc_tv_v, float(np.percentile(vt, 85))) if vt.size >= 8 else esc_tv_v
            return sc_a, sc_t
        return esc_all_v, esc_tv_v

    # 5. Validation Gate 1 (7 Erfurt tech duplicates + Norwich SB605/SB606/SB671 archive triplet)
    gate_rows = []
    g1_pairs = []
    for s_idx in self_idx:
        mid = roster[s_idx]["master_id"]
        p_match = [int(f) for f in focal_idx if roster[f]["master_id"] == mid]
        if p_match:
            g1_pairs.append((p_match[0], int(s_idx), "ERFURT_TECH_DUP"))
    for a_gid, b_gid in [("SB605.SG", "SB606.SG"), ("SB605.SG", "SB671.SG"), ("SB606.SG", "SB671.SG")]:
        g1_pairs.append((gid_to_idx[a_gid], gid_to_idx[b_gid], "NORWICH_ARCHIVE_TRIPLET"))

    g1_rdc_tv = []
    for ia, ib, lbl in g1_pairs:
        fa = focal_pos_map[ia]
        rdca, rdct = float(Rdc_fa[fa, ib]), float(Rdc_ft[fa, ib])
        za, zt = float(Z_fa[fa, ib]), float(Z_ft[fa, ib])
        g1_rdc_tv.append(rdct)
        gate_rows.append({
            "gate": "Gate1_Duplicates", "label": lbl,
            "iid1": roster[ia]["genetic_id"], "iid2": roster[ib]["genetic_id"],
            "ov_all": int(ov_fa[fa, ib]), "ov_tv": int(ov_ft[fa, ib]),
            "Rdc_all": round(rdca, 4), "Rdc_tv": round(rdct, 4),
            "Z_all": round(za, 2), "Z_tv": round(zt, 2),
            "ibd_cm_all": "", "ibd_cm_tv": "", "llr_all": "", "llr_tv": "",
        })
    print(f"Gate 1 ({len(g1_pairs)} duplicate pairs): median Rdc_tv = {np.median(g1_rdc_tv):.4f} (range {min(g1_rdc_tv):.4f}–{max(g1_rdc_tv):.4f})", flush=True)

    # 6. ALL 1,225 pairs among the 50 focal medieval Jewish individuals
    t4 = time.time()
    j50_rows = []
    j50_tracts = []
    n_f = focal_idx.size
    known_kin_set = {
        tuple(sorted(p)) for p in [
            ("I14904", "I13869"), ("I14850", "I14853"), ("I14850", "I14898"),
            ("I14853", "I14898"), ("I14855", "I14848"), ("I14855", "I14854"),
            ("I14848", "I14854"), ("ROQ7", "I14852"),
        ]
    }
    for a in range(n_f):
        ia = int(focal_idx[a])
        ra = roster[ia]
        fa = focal_pos_map[ia]
        for b in range(a + 1, n_f):
            ib = int(focal_idx[b])
            rb = roster[ib]
            ova = int(ov_fa[fa, ib])
            ovt = int(ov_ft[fa, ib])
            rdca = float(Rdc_fa[fa, ib])
            rdct = float(Rdc_ft[fa, ib])
            za = float(Z_fa[fa, ib])
            zt = float(Z_ft[fa, ib])
            d3 = float(drop3_tv[fa, ib])
            is_norw = (ra["site_tag"] == "Norwich_1190") or (rb["site_tag"] == "Norwich_1190")
            pair_site = f"{ra['site_tag']}_x_{rb['site_tag']}" if ra["site_tag"] <= rb["site_tag"] else f"{rb['site_tag']}_x_{ra['site_tag']}"
            pair_key = tuple(sorted((ra["master_id"], rb["master_id"])))

            hmm_res = {
                "llr_all": 0.0, "ibd_cm_all": 0.0, "post_cm_all": 0.0, "max_tract_all": 0.0, "n_tracts_all": 0,
                "llr_tv": 0.0, "ibd_cm_tv": 0.0, "post_cm_tv": 0.0, "max_tract_tv": 0.0, "n_tracts_tv": 0,
                "k1_alt_gw_all": 0.0, "k1_ref_gw_all": 0.0, "k1_alt_gw_tv": 0.0, "k1_ref_gw_tv": 0.0,
                "tract_k1_alt_all": 0.0, "tract_k1_ref_all": 0.0, "tract_k1_alt_tv": 0.0, "tract_k1_ref_tv": 0.0,
                "min_chr_post1_tv": 0.0, "max_chr_post1_tv": 0.0,
            }
            if ova >= 3_000 and ovt >= 600:
                sc_a, sc_t = pair_hmm_scales(ia, ib, float(esc_a[fa, ib]), float(esc_t[fa, ib]))
                hmm_res, trs = run_pair_hmm(
                    lib, G[ia], G[ib], chr_slices, aut_cm, aut_bp, f_s, H_s, aut_tv, sc_a, sc_t, ovt
                )
                for tr in trs:
                    tr["iid1"] = ra["genetic_id"]
                    tr["iid2"] = rb["genetic_id"]
                    tr["pair_site"] = pair_site
                    j50_tracts.append(tr)

            row_out = {
                "iid1": ra["genetic_id"], "mid1": ra["master_id"], "site1": ra["site_tag"], "snps1": ra["snps_1240k"], "sex1": ra["sex"], "mt1": ra["mt_haplo"],
                "iid2": rb["genetic_id"], "mid2": rb["master_id"], "site2": rb["site_tag"], "snps2": rb["snps_1240k"], "sex2": rb["sex"], "mt2": rb["mt_haplo"],
                "pair_site": pair_site, "norwich_tv_gated": is_norw, "known_control": pair_key in known_kin_set,
                "ov_all": ova, "ov_tv": ovt,
                "Rdc_all": round(rdca, 4) if np.isfinite(rdca) else np.nan,
                "Rdc_tv": round(rdct, 4) if np.isfinite(rdct) else np.nan,
                "Z_all": round(za, 2) if np.isfinite(za) else np.nan,
                "Z_tv": round(zt, 2) if np.isfinite(zt) else np.nan,
                "drop3_tv": round(d3, 4),
                **hmm_res,
            }
            j50_rows.append(row_out)

            if pair_key in known_kin_set:
                gate_rows.append({
                    "gate": "Gate2_KnownKin", "label": pair_site,
                    "iid1": ra["genetic_id"], "iid2": rb["genetic_id"],
                    "ov_all": ova, "ov_tv": ovt,
                    "Rdc_all": round(rdca, 4), "Rdc_tv": round(rdct, 4),
                    "Z_all": round(za, 2), "Z_tv": round(zt, 2),
                    "ibd_cm_all": hmm_res["ibd_cm_all"], "ibd_cm_tv": hmm_res["ibd_cm_tv"],
                    "llr_all": hmm_res["llr_all"], "llr_tv": hmm_res["llr_tv"],
                })

    j50_rows.sort(key=lambda r: (-(r["Z_tv"] if isinstance(r["Z_tv"], (int, float)) and np.isfinite(r["Z_tv"]) else -999)))
    with (OUT / "stage2_jewish50_allpairs.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(j50_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(j50_rows)
    if j50_tracts:
        with (OUT / "stage2_jewish50_phmm_tracts.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(j50_tracts[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(j50_tracts)
    print(f"Completed all {len(j50_rows):,} Jewish-50 pairs ({len(j50_tracts):,} pHMM tracts) in {time.time() - t4:.1f}s", flush=True)

    # 7. Focal Jewish (50) x BG_HISTORICAL (~5,876) cross-pair screen
    t5 = time.time()
    bg_mask = np.zeros(n_ind, dtype=bool)
    bg_mask[bg_idx] = True
    cand_pairs = []  # (ia, ib, trigger)
    cand_seen = set()

    # Collect Z_tv rankings and drop3 rankings across ~294k cross-pairs
    bg_scores = []
    for a in range(n_f):
        ia = int(focal_idx[a])
        ra = roster[ia]
        fa = focal_pos_map[ia]
        is_norw = ra["site_tag"] == "Norwich_1190"
        for ib in bg_idx:
            ib = int(ib)
            ova = int(ov_fa[fa, ib])
            ovt = int(ov_ft[fa, ib])
            if ova < 3_000 or ovt < 600:
                continue
            za = float(Z_fa[fa, ib])
            zt = float(Z_ft[fa, ib])
            rdct = float(Rdc_ft[fa, ib])
            d3 = float(drop3_tv[fa, ib])
            trig = []
            if (not is_norw) and za >= 4.0 and zt >= 2.0:
                trig.append("ZALL4_ZTV2")
            if zt >= 4.0:
                trig.append("ZTV4")
            if rdct <= 0.90 and zt >= 2.5:
                trig.append("LOW_RDCTV")
            if trig:
                cand_pairs.append((ia, ib, "+".join(trig)))
                cand_seen.add((ia, ib))
            bg_scores.append((zt, d3, ia, ib))

    # Also add top 120 by Z_tv and top 120 by drop3_tv (for low-degree/distant sensitivity check)
    bg_scores.sort(key=lambda x: -x[0])
    for zt, d3, ia, ib in bg_scores[:120]:
        if (ia, ib) not in cand_seen:
            cand_pairs.append((ia, ib, "TOP120_ZTV"))
            cand_seen.add((ia, ib))
    bg_scores.sort(key=lambda x: -x[1])
    for zt, d3, ia, ib in bg_scores[:120]:
        if (ia, ib) not in cand_seen:
            cand_pairs.append((ia, ib, "TOP120_DROP3"))
            cand_seen.add((ia, ib))

    print(f"Queued {len(cand_pairs):,} focal-Jewish x historical-AADR candidate pairs out of {len(bg_scores):,} tested cross-pairs", flush=True)
    hist_hits = []
    for ia, ib, trig in cand_pairs:
        ra, rb = roster[ia], roster[ib]
        fa = focal_pos_map[ia]
        ova, ovt = int(ov_fa[fa, ib]), int(ov_ft[fa, ib])
        sc_a, sc_t = pair_hmm_scales(ia, ib, float(esc_a[fa, ib]), float(esc_t[fa, ib]))
        hmm_res, _ = run_pair_hmm(lib, G[ia], G[ib], chr_slices, aut_cm, aut_bp, f_s, H_s, aut_tv, sc_a, sc_t, ovt)
        dkm = haversine_km(ra["lat_f"], ra["lon_f"], rb["lat_f"], rb["lon_f"])
        hist_hits.append({
            "trigger": trig,
            "jewish_id": ra["genetic_id"], "jewish_site": ra["site_tag"], "jewish_snps": ra["snps_1240k"],
            "hist_id": rb["genetic_id"], "hist_mid": rb["master_id"], "hist_country": rb["country"],
            "hist_group": rb["group_id"], "hist_locality": rb["locality"], "hist_date_ce": rb["date_ce"],
            "hist_pub": rb["pub"], "hist_snps": rb["snps_1240k"], "hist_sex": rb["sex"],
            "hist_mt": rb["mt_haplo"], "hist_y": rb["y_haplo"], "hist_dmg_d": rb["is_dmg_restricted"],
            "dist_km": round(dkm, 1) if np.isfinite(dkm) else np.nan,
            "ov_all": ova, "ov_tv": ovt,
            "Rdc_all": round(float(Rdc_fa[fa, ib]), 4), "Rdc_tv": round(float(Rdc_ft[fa, ib]), 4),
            "Z_all": round(float(Z_fa[fa, ib]), 2), "Z_tv": round(float(Z_ft[fa, ib]), 2),
            "drop3_tv": round(float(drop3_tv[fa, ib]), 4),
            **hmm_res,
        })
    hist_hits.sort(key=lambda r: (-r["llr_tv"], -r["Z_tv"]))
    if hist_hits:
        with (OUT / "stage2_jewish_vs_historical_hits.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(hist_hits[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(hist_hits)
    print(f"Completed {len(hist_hits):,} focal x historical pHMM audits in {time.time() - t5:.1f}s", flush=True)

    # 8. Gate 3: 300 random distant non-Jewish negative controls
    rng.shuffle(neg_pool)
    neg_sel = neg_pool[:N_NEG_CTRL]
    n_neg_t1 = 0
    max_neg_za, max_neg_zt, max_neg_llra, max_neg_llrt = -99.0, -99.0, -99.0, -99.0
    for ia, ib, rdca, rdct, expa, expt, ova, ovt, dkm in neg_sel:
        za = float(calc_z_all(np.array([rdca]), np.array([expa]))[0])
        zt = float(calc_z_tv(np.array([rdct]), np.array([expt]))[0])
        sc_a = float((ba[ia] * ba[ib]) / med_ba)
        sc_t = float((bt[ia] * bt[ib]) / med_bt)
        hres, _ = run_pair_hmm(lib, G[ia], G[ib], chr_slices, aut_cm, aut_bp, f_s, H_s, aut_tv, sc_a, sc_t, ovt)
        max_neg_za = max(max_neg_za, za)
        max_neg_zt = max(max_neg_zt, zt)
        max_neg_llra = max(max_neg_llra, hres["llr_all"])
        max_neg_llrt = max(max_neg_llrt, hres["llr_tv"])
        if za >= 4.5 and zt >= 2.0 and hres["ibd_cm_all"] >= 80.0 and hres["ibd_cm_tv"] >= 25.0 and hres["llr_all"] >= 10.0 and hres["llr_tv"] >= 3.5:
            n_neg_t1 += 1
    gate_rows.append({
        "gate": "Gate3_DistantNegCtrl", "label": f"n={len(neg_sel)}_flagged={n_neg_t1}",
        "iid1": f"max_Zall={max_neg_za:.2f}", "iid2": f"max_Ztv={max_neg_zt:.2f}",
        "ov_all": len(neg_sel), "ov_tv": n_neg_t1,
        "Rdc_all": "", "Rdc_tv": "",
        "Z_all": round(max_neg_za, 2), "Z_tv": round(max_neg_zt, 2),
        "ibd_cm_all": "", "ibd_cm_tv": "",
        "llr_all": round(max_neg_llra, 2), "llr_tv": round(max_neg_llrt, 2),
    })
    print(f"Gate 3 ({len(neg_sel)} distant neg controls): {n_neg_t1}/{len(neg_sel)} Tier-1 flagged (max Z_all={max_neg_za:.2f}, Z_tv={max_neg_zt:.2f}, LLR_all={max_neg_llra:.2f}, LLR_tv={max_neg_llrt:.2f})", flush=True)

    with (OUT / "stage2_validation_gates.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(gate_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(gate_rows)

    # 9. Unannotated Medieval Jewish-Profile Discovery Screen across ALL historical genomes (>=50k SNPs)
    # Using strictly TRANSVERSIONS (100% immune to Norwich ATLAS & UDG artifacts)
    t6 = time.time()
    print("Running transversion unannotated Jewish-profile screen across all historical AADR genomes...", flush=True)
    tv_idx = np.flatnonzero(aut_tv)
    chr_tv = aut_chr[tv_idx]
    bp_tv = aut_bp[tv_idx]
    # 5 Mb block IDs for fast jackknife SE
    blk_id = (chr_tv.astype(np.int64) * 1000) + (bp_tv // 5_000_000)
    uniq_blk, blk_inv = np.unique(blk_id, return_inverse=True)
    n_blk = uniq_blk.size

    def pop_af_tv(idxs: np.ndarray) -> np.ndarray:
        sub = G[idxs][:, tv_idx]
        m = sub != 3
        cnt = m.sum(axis=0)
        s = np.where(m, sub.astype(np.float64) * 0.5, 0.0).sum(axis=0)
        return np.where(cnt >= 2, s / np.maximum(1, cnt), np.nan)

    # Reference populations for diagnostic f4:
    # P1 = Yoruba.DG
    # P3a = Non-Jewish Medieval NW/Central Europe (Germany/England/France/Netherlands, 600-1500 CE, >=300k SNPs)
    # P3b = Ancient Roman/Byzantine Levant & Anatolia (Lebanon/Israel/Syria/Jordan/Turkey, 0-1400 CE, >=200k SNPs)
    # P3c = Medieval Iberian Christian (Spain_Medieval non-Islamic, 600-1500 CE)
    # P4a = Erfurt_ME_core (12 individuals)
    # P4b = Tarrega_Iberian (ROQ2, ROQ3, ROQ13)
    erf_me_gids = {"I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG",
                   "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG"}
    erf_me_idx = np.array([gid_to_idx[g] for g in sorted(erf_me_gids) if g in gid_to_idx], dtype=np.int64)
    tar_ibe_idx = np.array([gid_to_idx[g] for g in ("ROQ2", "ROQ3", "ROQ13")], dtype=np.int64)
    tar_west_idx = np.array([gid_to_idx[g] for g in ("ROQ1", "ROQ4", "ROQ5", "ROQ7")], dtype=np.int64)
    norw_3_idx = np.array([gid_to_idx[g] for g in ("SB604.SG", "SB605.SG", "SB676.SG")], dtype=np.int64)

    nw_eu_idx = np.array([
        int(i) for i in bg_idx
        if roster[i]["country"] in ("Germany", "United Kingdom", "France", "Netherlands")
        and 600 <= roster[i]["date_ce"] <= 1500
        and roster[i]["snps_1240k"] >= 300_000
        and "-o" not in roster[i]["group_id"].lower()
        and not roster[i]["is_dmg_restricted"]
    ][:60], dtype=np.int64)
    levant_idx = np.array([
        int(i) for i in bg_idx
        if roster[i]["country"] in ("Lebanon", "Israel", "Jordan", "Syria")
        and -200 <= roster[i]["date_ce"] <= 1400
        and roster[i]["snps_1240k"] >= 150_000
    ][:40], dtype=np.int64)
    ita_imp_idx = np.array([
        int(i) for i in bg_idx
        if roster[i]["country"] == "Italy"
        and -100 <= roster[i]["date_ce"] <= 600
        and roster[i]["snps_1240k"] >= 200_000
    ][:50], dtype=np.int64)

    p_yri = pop_af_tv(out_idx)
    p_nweu = pop_af_tv(nw_eu_idx)
    p_lev = pop_af_tv(levant_idx)
    p_ita = pop_af_tv(ita_imp_idx)
    p_eme = pop_af_tv(erf_me_idx)
    p_tibe = pop_af_tv(tar_ibe_idx)

    # Precompute f4 term vectors: f4(YRI, X; C, D) = mean((p_yri - p_X) * (p_C - p_D))
    # Note: positive => X shares MORE drift with D than C!
    d_nweu_eme = p_nweu - p_eme
    d_lev_eme = p_lev - p_eme
    d_ita_eme = p_ita - p_eme
    d_nweu_tibe = p_nweu - p_tibe

    # Focal row indices inside focal_plus_self for Erfurt_ME, Tarrega_West, Norwich_3
    fpos_eme = np.array([focal_pos_map[int(i)] for i in erf_me_idx], dtype=np.int64)
    fpos_tw = np.array([focal_pos_map[int(i)] for i in tar_west_idx], dtype=np.int64)
    fpos_n3 = np.array([focal_pos_map[int(i)] for i in norw_3_idx], dtype=np.int64)

    def fast_f4_jk(gx_tv: np.ndarray, diff_cd: np.ndarray) -> tuple[float, float, int]:
        ok = (gx_tv != 3) & np.isfinite(p_yri) & np.isfinite(diff_cd)
        n_ok = int(ok.sum())
        if n_ok < 5000:
            return float("nan"), float("nan"), n_ok
        px = gx_tv[ok].astype(np.float64) * 0.5
        val = (p_yri[ok] - px) * diff_cd[ok]
        b = blk_inv[ok]
        bsum = np.bincount(b, weights=val, minlength=n_blk)
        bcnt = np.bincount(b, minlength=n_blk)
        valid_b = bcnt > 0
        bsum = bsum[valid_b]
        bcnt = bcnt[valid_b].astype(np.float64)
        tot_s = float(bsum.sum())
        tot_n = float(bcnt.sum())
        est = tot_s / tot_n
        nb = bsum.size
        if nb < 10:
            return est, float("nan"), n_ok
        loo = (tot_s - bsum) / np.maximum(1.0, tot_n - bcnt)
        # Weighted block jackknife variance (Busing et al. 1999)
        m_j = bcnt
        h_j = tot_n / m_j
        theta_j = h_j * est - (h_j - 1.0) * loo
        var_jk = float(np.mean((theta_j - est) ** 2 / np.maximum(1.0, h_j - 1.0)))
        se = math.sqrt(max(var_jk, 1e-18))
        return est, est / se, n_ok

    # Screen all focal + BG_HISTORICAL genomes with >= 50k SNPs in Europe (non-NearEast/non-NorthAfrica)
    eu_countries = {
        "Spain", "Portugal", "France", "United Kingdom", "Ireland", "Germany", "Poland",
        "Czechia", "Slovakia", "Austria", "Switzerland", "Italy", "Greece", "Hungary",
        "Netherlands", "Belgium", "Denmark", "Sweden", "Norway", "Iceland", "Lithuania",
        "Latvia", "Estonia", "Finland", "Russia", "Ukraine", "Belarus", "Romania",
        "Bulgaria", "Serbia", "Croatia", "Slovenia", "Bosnia", "Bosnia and Herzegovina",
        "Albania", "North Macedonia", "Montenegro", "Moldova", "Malta", "Luxembourg",
    }
    prof_rows = []
    eval_prof_idx = [int(i) for i in np.concatenate([focal_idx, bg_idx]) if roster[i]["snps_1240k"] >= 50_000 and roster[i]["country"] in eu_countries]
    for i in eval_prof_idx:
        r = roster[i]
        # Exclude self from focal mean Rdc_tv
        rdc_eme = Rdc_ft[fpos_eme, i]
        if i in erf_me_idx:
            rdc_eme = rdc_eme[erf_me_idx != i]
        mean_rdc_eme = float(np.nanmean(rdc_eme))
        mean_rdc_tw = float(np.nanmean(Rdc_ft[fpos_tw, i][tar_west_idx != i])) if i in tar_west_idx else float(np.nanmean(Rdc_ft[fpos_tw, i]))
        mean_rdc_n3 = float(np.nanmean(Rdc_ft[fpos_n3, i][norw_3_idx != i])) if i in norw_3_idx else float(np.nanmean(Rdc_ft[fpos_n3, i]))
        # Max Z_tv against any non-self focal Jewish individual
        z_j = Z_ft[:n_f, i].copy()
        if i in focal_pos_map and focal_pos_map[i] < n_f:
            z_j[focal_pos_map[i]] = np.nan
        max_ztv_j = float(np.nanmax(z_j)) if np.any(np.isfinite(z_j)) else float("nan")
        best_j_pos = int(np.nanargmax(z_j)) if np.any(np.isfinite(z_j)) else -1
        best_j_id = roster[int(focal_idx[best_j_pos])]["genetic_id"] if best_j_pos >= 0 else ""

        gx_tv = G[i, tv_idx]
        f4_ne, z_ne, n_tv = fast_f4_jk(gx_tv, d_nweu_eme)
        f4_le, z_le, _ = fast_f4_jk(gx_tv, d_lev_eme)
        f4_ie, z_ie, _ = fast_f4_jk(gx_tv, d_ita_eme)
        f4_nt, z_nt, _ = fast_f4_jk(gx_tv, d_nweu_tibe)

        prof_rows.append({
            "genetic_id": r["genetic_id"], "role": r["role"], "country": r["country"],
            "group_id": r["group_id"], "locality": r["locality"], "date_ce": r["date_ce"],
            "pub": r["pub"], "snps_1240k": r["snps_1240k"], "sex": r["sex"],
            "mt_haplo": r["mt_haplo"], "y_haplo": r["y_haplo"],
            "n_tv_f4": n_tv,
            "f4_NWEu_vs_ErfME": round(f4_ne, 6) if np.isfinite(f4_ne) else np.nan,
            "Z_NWEu_vs_ErfME": round(z_ne, 2) if np.isfinite(z_ne) else np.nan,
            "f4_Lev_vs_ErfME": round(f4_le, 6) if np.isfinite(f4_le) else np.nan,
            "Z_Lev_vs_ErfME": round(z_le, 2) if np.isfinite(z_le) else np.nan,
            "f4_ItaImp_vs_ErfME": round(f4_ie, 6) if np.isfinite(f4_ie) else np.nan,
            "Z_ItaImp_vs_ErfME": round(z_ie, 2) if np.isfinite(z_ie) else np.nan,
            "Z_NWEu_vs_TarIbe": round(z_nt, 2) if np.isfinite(z_nt) else np.nan,
            "mean_Rdc_tv_ErfME": round(mean_rdc_eme, 4),
            "mean_Rdc_tv_TarWest": round(mean_rdc_tw, 4),
            "mean_Rdc_tv_Norw3": round(mean_rdc_n3, 4),
            "max_Ztv_to_Jewish50": round(max_ztv_j, 2) if np.isfinite(max_ztv_j) else np.nan,
            "best_Jewish50_match": best_j_id,
        })

    # Sort by Erfurt-ME founder-drift specificity (mean_Rdc_tv_ErfME ascending, weighted with Z_ItaImp_vs_ErfME)
    # Actually save full table sorted by Z_ItaImp_vs_ErfME descending (highlights founder-drift above generic Roman/Italian Med!)
    prof_rows.sort(key=lambda r: (-(r["Z_ItaImp_vs_ErfME"] if np.isfinite(r["Z_ItaImp_vs_ErfME"]) else -999), r["mean_Rdc_tv_ErfME"]))
    with (OUT / "stage2_unannotated_jewish_profile_screen.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(prof_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(prof_rows)
    print(f"Completed unannotated Jewish-profile screen across {len(prof_rows):,} European historical genomes in {time.time() - t6:.1f}s", flush=True)
    print(f"=== Stage 2 DONE in {time.time() - t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
