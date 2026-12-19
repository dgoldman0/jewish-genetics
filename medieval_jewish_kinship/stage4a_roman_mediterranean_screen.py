#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4a (zero downloads, on geekom):
Roman, Late Antique, & Early Medieval Mediterranean / -oLevant Within-Era Kinship & Ancestry Screen.

Uses the already-extracted AADR v66.p1 2M genotype archive (work/medieval_jewish_and_hist_2m.npz)
and exact Stage 2 SNP mask, 500-genome double-centering reference baseline, and >=1,000 km
variance-stabilized Z calibration to run:
  1. Full-cohort ATLAS G/C-over-A/T base-calling skew & hg19 ref-bias audit across all 2,196
     Classical/Hellenistic/Roman/Late Antique (500 BCE–500 CE) + Early Medieval Mediterranean &
     -oLevant/Venosa (501–850 CE) genomes (outputs/stage4a_atlas_bias_audit.tsv).
  2. All-vs-all within-era kinship matrix (2,196 x 2,196 = 2,410,110 unordered pairs) with
     Stage 4a Gate 1 positive-control verification on AADR-annotated known relatives,
     complete pHMM + raw inside/outside tract Z audits for:
       - All 351 pairs among the 27 European -oLevant outliers (outputs/stage4a_olevant_allpairs.tsv)
       - All 78 pairs among the 13 ~700-725 CE Venosa burials (outputs/stage4a_venosa_allpairs.tsv)
       - All elevated -oLevant/Venosa x Stage4a cross-pairs (outputs/stage4a_olevant_venosa_hits.tsv)
       - All cross-site kinship candidates across the 2,196-genome panel (outputs/stage4a_cross_site_kinship_hits.tsv)
       - All elevated within-site Mediterranean/Near Eastern/Balkan/Iberian kin (outputs/stage4a_med_within_site_kin.tsv)
  3. Transversion ancestry-space profiling (4 orthogonal 5 Mb block-jackknife f4 axes +
     50/50 Italy_IA+Levant vs Erfurt_ME founder-bottleneck drift test + reference-anchored
     transversion PCA + leave-one-out R_dc,tv affinities) across all focal medieval Jewish
     genomes and Stage 4a genomes (outputs/stage4a_ancestry_profile.tsv), plus ranked Stage 4b
     clean-BAM diploid imputation candidates (outputs/stage4a_stage4b_candidates.tsv).
"""
from __future__ import annotations

import collections
import csv
import ctypes
import math
import os
import re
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
AADR_2M_SNP = Path(
    os.environ.get(
        "AADR_2M_SNP",
        str(HERE.parent / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"),
    )
)
TIER1_NPZ = Path(
    os.environ.get(
        "TIER1_PUBLIC_NPZ",
        str(HERE.parent / "shared_public" / "aadr_cache" / "tier1_full.npz"),
    )
)

MIN_HS = 0.02
LD_THIN_CM = 0.035
STITCH_GAP_CM = 2.0
N_REF_PANEL = 500
ATLAS_GC_THRESH = 0.545

MED_EM_COUNTRIES = {
    "Italy", "Spain", "Portugal", "France", "Croatia", "Serbia", "Greece",
    "Turkey", "Lebanon", "Syria", "Israel", "Jordan", "Egypt", "Tunisia",
    "Algeria", "Morocco", "Libya", "Cyprus", "Malta", "Bosnia",
    "Bosnia and Herzegovina", "Albania", "North Macedonia", "Montenegro", "Slovenia",
}
MED_CORE_COUNTRIES = MED_EM_COUNTRIES | {"Austria", "Germany", "United Kingdom"}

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
    so_path = WORK / "libphmm_chr_mjk.so"
    if not so_path.exists():
        c_path = WORK / "phmm_chr_mjk.c"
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


def block_jk_diff_z(m_in: np.ndarray, m_out: np.ndarray, diff_arr: np.ndarray, blk_arr: np.ndarray):
    n_in, n_out = int(m_in.sum()), int(m_out.sum())
    if n_in < 30 or n_out < 100:
        return (
            float(diff_arr[m_in].mean()) if n_in > 0 else float("nan"),
            float(diff_arr[m_out].mean()) if n_out > 0 else float("nan"),
            float("nan"),
            float("nan"),
        )
    p_in = float(diff_arr[m_in].mean())
    p_out = float(diff_arr[m_out].mean())
    rat = p_in / p_out if p_out > 0 else float("nan")
    use = m_in | m_out
    blks = blk_arr[use]
    uniq, inv = np.unique(blks, return_inverse=True)
    nb = uniq.size
    in_u, out_u = m_in[use], m_out[use]
    d_u = diff_arr[use].astype(np.float64)
    in_n = np.bincount(inv, weights=in_u.astype(np.float64), minlength=nb)
    in_s = np.bincount(inv, weights=np.where(in_u, d_u, 0.0), minlength=nb)
    out_n = np.bincount(inv, weights=out_u.astype(np.float64), minlength=nb)
    out_s = np.bincount(inv, weights=np.where(out_u, d_u, 0.0), minlength=nb)
    tin, tis = float(in_n.sum()), float(in_s.sum())
    ton, tos = float(out_n.sum()), float(out_s.sum())
    est = (tos / ton) - (tis / tin)
    loo = []
    for k in range(nb):
        ni, no = tin - in_n[k], ton - out_n[k]
        if ni > 0 and no > 0:
            loo.append(((tos - out_s[k]) / no) - ((tis - in_s[k]) / ni))
    loo = np.array(loo, dtype=np.float64)
    if loo.size < 5:
        return p_in, p_out, rat, float("nan")
    var_jk = ((loo.size - 1.0) / loo.size) * float(np.sum((loo - np.mean(loo)) ** 2))
    return p_in, p_out, rat, est / math.sqrt(max(var_jk, 1e-12))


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
    for rs, re_ in raw_runs[1:]:
        prs, pre = merged[-1]
        if float(cm_c[rs] - cm_c[pre]) <= STITCH_GAP_CM:
            merged[-1] = (prs, re_)
        else:
            merged.append((rs, re_))

    e0_v = np.clip(sc * hs_c.astype(np.float64), 0.005, 0.495)
    e1_v = 0.75 * e0_v
    tracts = []
    for rs, re_ in merged:
        length = float(cm_c[re_] - cm_c[rs])
        ns = re_ - rs + 1
        if length < min_cm or ns < min_snps:
            continue
        seg_d = d_c[rs : re_ + 1].astype(np.float64)
        seg_e0 = e0_v[rs : re_ + 1]
        seg_e1 = e1_v[rs : re_ + 1]
        obs_r = float(seg_d.sum() / max(1e-6, seg_e0.sum()))
        t_llr = float(
            np.sum(
                seg_d * (np.log(seg_e1) - np.log(seg_e0))
                + (1.0 - seg_d) * (np.log(1.0 - seg_e1) - np.log(1.0 - seg_e0))
            )
        )
        mean_p1 = float(post1[rs : re_ + 1].mean())
        k1a, k1r = alt_ref_k1(ga_c[rs : re_ + 1], gb_c[rs : re_ + 1], f_c[rs : re_ + 1])
        if t_llr >= min_llr and mean_p1 >= 0.65:
            tracts.append({
                "mode": mode,
                "chrom": c,
                "start_bp": int(bp_c[rs]),
                "end_bp": int(bp_c[re_]),
                "start_cm": round(float(cm_c[rs]), 2),
                "end_cm": round(float(cm_c[re_]), 2),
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


def compute_pair_chr_scales(
    gi: np.ndarray,
    gj: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    hs_arr: np.ndarray,
    is_tv: np.ndarray,
    esc_all: float,
    esc_tv: float,
) -> tuple[float, float, float]:
    """Compute per-chromosome R_chr for pair (gi, gj) -> p85-clamped HMM scales + drop3_tv."""
    r_chr_a = []
    r_chr_t = []
    for _, s, e in chr_slices:
        a = gi[s:e]
        b = gj[s:e]
        m = (a != 3) & (b != 3)
        if m.sum() >= 50:
            xa = a[m].astype(np.float32) * 0.5
            xb = b[m].astype(np.float32) * 0.5
            d = xa + xb - 2.0 * xa * xb
            hc = hs_arr[s:e][m]
            exp_c = float(hc.sum())
            if exp_c >= 30.0:
                r_chr_a.append(float(d.sum()) / exp_c)
        mt = m & is_tv[s:e]
        if mt.sum() >= 15:
            xa = a[mt].astype(np.float32) * 0.5
            xb = b[mt].astype(np.float32) * 0.5
            d = xa + xb - 2.0 * xa * xb
            hc = hs_arr[s:e][mt]
            exp_ct = float(hc.sum())
            if exp_ct >= 10.0:
                r_chr_t.append(float(d.sum()) / exp_ct)
    sc_a = max(0.95 * esc_all, float(np.percentile(r_chr_a, 85))) if len(r_chr_a) >= 8 else esc_all
    sc_t = max(0.95 * esc_tv, float(np.percentile(r_chr_t, 85))) if len(r_chr_t) >= 8 else esc_tv
    if len(r_chr_t) >= 6 and esc_tv > 0:
        dc = np.array(r_chr_t, dtype=np.float64) / esc_tv
        dev = np.sort(dc - np.median(dc))
        drop3 = float(-(dev[0] + dev[1] + dev[2]))
    else:
        drop3 = 0.0
    return sc_a, sc_t, drop3


def run_pair_hmm_with_raw_audit(
    lib: ctypes.CDLL,
    gi: np.ndarray,
    gj: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    aut_chr: np.ndarray,
    cm_arr: np.ndarray,
    bp_arr: np.ndarray,
    blk_arr: np.ndarray,
    f_arr: np.ndarray,
    hs_arr: np.ndarray,
    is_tv: np.ndarray,
    esc_all: float,
    esc_tv: float,
    ov_tv_total: int,
    lam01: float = 0.35,
    lam10: float = 3.5,
    pi1: float = 0.04,
) -> tuple[dict, list[dict]]:
    sc_a, sc_t, drop3_tv = compute_pair_chr_scales(gi, gj, chr_slices, hs_arr, is_tv, esc_all, esc_tv)
    min_snps_tv = max(6, min(14, int(ov_tv_total // 400)))
    res = {"drop3_tv": round(drop3_tv, 4)}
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
        ("all", False, sc_a, 12.0, 30, 5.0),
        ("tv", True, sc_t, 12.0, min_snps_tv, 3.0),
    ]:
        total_llr = 0.0
        total_ibd_cm = 0.0
        max_tract_cm = 0.0
        n_tracts = 0
        post_ibd_cm = 0.0
        chr_ibd_fracs = []
        tr_ga, tr_gb, tr_f = [], [], []
        mode_tracts = []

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
                mode_tracts.append(tr)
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

        # Spatial concentration check: raw inside-vs-outside tract mismatch ratio & 5 Mb block-JK Z
        if mode_tracts:
            in_mask = np.zeros(gi.size, dtype=bool)
            for tr in mode_tracts:
                c = tr["chrom"]
                in_mask |= (aut_chr == c) & (bp_arr >= tr["start_bp"]) & (bp_arr <= tr["end_bp"])
            base_m = m_tv if tv_only else m_all
            m_in = base_m & in_mask
            m_out = base_m & (~in_mask)
            # Compute mismatch only on base_m sites for speed
            sub_idx = np.flatnonzero(base_m)
            xa = gi[sub_idx].astype(np.float32) * 0.5
            xb = gj[sub_idx].astype(np.float32) * 0.5
            d_sub = xa + xb - 2.0 * xa * xb
            in_sub = in_mask[sub_idx]
            _, _, rat_io, z_io = block_jk_diff_z(in_sub, ~in_sub, d_sub, blk_arr[sub_idx])
            res[f"raw_in_out_ratio_{mode}"] = round(rat_io, 4) if np.isfinite(rat_io) else np.nan
            res[f"raw_in_out_Z_{mode}"] = round(z_io, 2) if np.isfinite(z_io) else np.nan
        else:
            res[f"raw_in_out_ratio_{mode}"] = np.nan
            res[f"raw_in_out_Z_{mode}"] = np.nan

    return res, all_tracts


def pairwise_block_R(
    G: np.ndarray,
    H_s: np.ndarray,
    is_tv: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    rows_a: np.ndarray,
    rows_b: np.ndarray,
):
    na, nb = rows_a.size, rows_b.size
    ov_all = np.zeros((na, nb), dtype=np.float32)
    mis_all = np.zeros((na, nb), dtype=np.float32)
    exp_all = np.zeros((na, nb), dtype=np.float32)
    ov_tv = np.zeros((na, nb), dtype=np.float32)
    mis_tv = np.zeros((na, nb), dtype=np.float32)
    exp_tv = np.zeros((na, nb), dtype=np.float32)

    for _, s, e in chr_slices:
        Ga = G[rows_a, s:e]
        Gb = G[rows_b, s:e]
        Hc = H_s[s:e]
        Ma = (Ga != 3).astype(np.float32)
        Mb = (Gb != 3).astype(np.float32)
        Xa = np.where(Ga != 3, Ga.astype(np.float32) * 0.5, 0.0).astype(np.float32)
        Xb = np.where(Gb != 3, Gb.astype(np.float32) * 0.5, 0.0).astype(np.float32)

        ov_all += Ma @ Mb.T
        mis_c = (Xa @ Mb.T) + (Ma @ Xb.T) - 2.0 * (Xa @ Xb.T)
        np.maximum(mis_c, 0.0, out=mis_c)
        mis_all += mis_c
        exp_all += (Ma * Hc[None, :]) @ Mb.T

        tv_c = is_tv[s:e]
        Mat, Mbt, Xat, Xbt, Ht = Ma[:, tv_c], Mb[:, tv_c], Xa[:, tv_c], Xb[:, tv_c], Hc[tv_c]
        ov_tv += Mat @ Mbt.T
        mis_ct = (Xat @ Mbt.T) + (Mat @ Xbt.T) - 2.0 * (Xat @ Xbt.T)
        np.maximum(mis_ct, 0.0, out=mis_ct)
        mis_tv += mis_ct
        exp_tv += (Mat * Ht[None, :]) @ Mbt.T

    with np.errstate(divide="ignore", invalid="ignore"):
        R_all = np.where(exp_all > 0, mis_all / exp_all, np.nan)
        R_tv = np.where(exp_tv > 0, mis_tv / exp_tv, np.nan)
    return ov_all, exp_all, R_all, ov_tv, exp_tv, R_tv


def classify_cohort(r: dict) -> str:
    gid = r["genetic_id"]
    grp = r["group_id"].lower()
    cnt = r["country"]
    ce = r["date_ce"]
    if r["role"].startswith("FOCAL_"):
        return r["site_tag"]
    if "olevant" in grp:
        return "EUR_OLEVANT"
    if gid.startswith("VEN") or "venosa" in r["locality"].lower():
        return "VENOSA_700CE"
    if cnt == "Italy":
        return "ROMAN_ITALY" if ce <= 500 else "EM_ITALY"
    if cnt in ("Spain", "Portugal"):
        return "ROMAN_IBERIA" if ce <= 500 else "EM_IBERIA"
    if cnt == "Tunisia":
        return "PUNIC_TUNISIA"
    if cnt in ("Algeria", "Morocco", "Libya", "Egypt"):
        return "NORTH_AFRICA"
    if cnt in ("Lebanon", "Syria", "Israel", "Jordan", "Cyprus"):
        return "LEVANT_ROMAN_EM"
    if cnt == "Turkey":
        return "ANATOLIA_ROMAN_EM"
    if cnt in ("Croatia", "Serbia", "Greece", "Slovenia", "North Macedonia", "Bulgaria", "Romania", "Bosnia", "Bosnia and Herzegovina", "Albania", "Montenegro"):
        return "BALKAN_ROMAN_EM"
    if cnt in ("France", "Austria", "Germany", "Switzerland", "Belgium", "Netherlands", "United Kingdom"):
        return "WEST_CENTRAL_ROMAN_EM"
    return "OTHER_EURASIA_500BCE_500CE"


def aadr_mentions_id(rel_str: str, token: str) -> bool:
    """Exact token match for an AADR Master/Genetic ID inside aadr_family_rel."""
    if not rel_str or rel_str in ("..", "n/a (no relatives detected)", "n/a") or not token:
        return False
    return re.search(rf"(?:^|[^A-Za-z0-9_-]){re.escape(token)}(?:$|[^A-Za-z0-9_-])", rel_str) is not None


def main() -> None:
    t0 = time.time()
    print("=== Stage 4a: Roman, Late Antique & Early Medieval Mediterranean / -oLevant Screen ===", flush=True)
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
            r["is_olevant"] = "olevant" in r["group_id"].lower()
            r["is_venosa"] = r["genetic_id"].startswith("VEN") or ("venosa" in r["locality"].lower())
            r["cohort_tag"] = classify_cohort(r)
            r["rel_raw"] = r.get("aadr_family_rel", "")
            r["gid_base"] = r["genetic_id"].split(".")[0]
            roster.append(r)

    n_ind = len(roster)
    gid_to_idx = {r["genetic_id"]: r["idx"] for r in roster}
    focal_idx = np.array([r["idx"] for r in roster if r["role"].startswith("FOCAL_")], dtype=np.int64)
    bg_idx = np.array([r["idx"] for r in roster if r["role"] == "BG_HISTORICAL"], dtype=np.int64)
    out_idx = np.array([r["idx"] for r in roster if r["role"] == "OUTGROUP_AFR"], dtype=np.int64)

    # Select Stage 4a union cohort:
    # All 1,983 BG_HISTORICAL (-500..500 CE) + 213 Early Medieval (501..850 CE) Med/NearEast/-oLevant/Venosa
    s4a_list = []
    for idx in bg_idx:
        r = roster[int(idx)]
        ce = r["date_ce"]
        g = r["group_id"].lower()
        keep = False
        if -500.0 <= ce <= 500.0:
            keep = True
        elif 500.0 < ce <= 850.0:
            if r["country"] in MED_EM_COUNTRIES:
                keep = True
            elif any(k in g for k in ("olevant", "levant", "punic", "mediterranean", "jew", "venosa", "anatolia", "neareast")):
                keep = True
        elif r["is_olevant"]:
            keep = True
        if keep:
            s4a_list.append(int(idx))
    s4a_idx = np.array(sorted(s4a_list), dtype=np.int64)
    n4a = s4a_idx.size
    s4a_pos = {int(g): k for k, g in enumerate(s4a_idx)}
    olevant_idx = np.array([int(i) for i in s4a_idx if roster[int(i)]["is_olevant"]], dtype=np.int64)
    venosa_idx = np.array([int(i) for i in s4a_idx if roster[int(i)]["is_venosa"]], dtype=np.int64)
    print(
        f"Stage 4a target cohort: {n4a:,} genomes "
        f"({sum(1 for i in s4a_idx if -500 <= roster[int(i)]['date_ce'] <= 500):,} 500 BCE–500 CE + "
        f"{sum(1 for i in s4a_idx if roster[int(i)]['date_ce'] > 500):,} 501–850 CE; "
        f"{olevant_idx.size} -oLevant, {venosa_idx.size} Venosa)",
        flush=True,
    )

    # 1. Load packed genotypes & apply exact Stage 2 SNP filter
    with np.load(str(NPZ_PATH), allow_pickle=True) as z:
        packed = z["packed_mat"]
        gids_npz = [str(x) for x in z["genetic_id"]]
        chr_raw = z["chrom"].astype(np.int16)
        bp_raw = z["bp37"].astype(np.int32)
        cm_raw = z["cm"].astype(np.float64) * 100.0
        tv_raw = z["is_tv"].astype(bool)
        af_eur_raw = z["af_eur"].astype(np.float64)
    assert len(gids_npz) == n_ind and all(gids_npz[i] == roster[i]["genetic_id"] for i in range(n_ind))
    if float(np.max(cm_raw)) > 1000.0:
        cm_raw = cm_raw / 100.0

    # --- Forensic Module 1: ATLAS G/C-over-A/T skew & ref-bias audit on raw mid-AF TVs ---
    t_atlas = time.time()
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        grid_ix = t1["ix"].astype(np.int64)
    mid_tv = np.flatnonzero(tv_raw & (af_eur_raw >= 0.40) & (af_eur_raw <= 0.60))
    ix_need = set(int(grid_ix[j]) for j in mid_tv)
    snp_alleles = {}
    with AADR_2M_SNP.open("r", encoding="utf-8") as f:
        for sidx, line in enumerate(f):
            if sidx in ix_need:
                p = line.split()
                snp_alleles[sidx] = (p[4], p[5])  # A1=2, A2=0
    ac_idx, ac_a1_c, gt_idx, gt_a1_g = [], [], [], []
    for j in mid_tv:
        a1, a2 = snp_alleles[int(grid_ix[j])]
        pair = {a1, a2}
        if pair == {"A", "C"}:
            ac_idx.append(j)
            ac_a1_c.append(a1 == "C")
        elif pair == {"G", "T"}:
            gt_idx.append(j)
            gt_a1_g.append(a1 == "G")
    ac_idx = np.array(ac_idx, dtype=np.int64)
    ac_a1_c = np.array(ac_a1_c, dtype=bool)
    gt_idx = np.array(gt_idx, dtype=np.int64)
    gt_a1_g = np.array(gt_a1_g, dtype=bool)

    rlen = packed.shape[1]
    buf = np.empty(rlen * 4, dtype=np.uint8)
    atlas_map = {}
    atlas_rows = []
    audit_indices = np.concatenate([focal_idx, s4a_idx])
    for idx in audit_indices:
        idx = int(idx)
        b = packed[idx]
        buf[0::4] = (b >> 6) & 3
        buf[1::4] = (b >> 4) & 3
        buf[2::4] = (b >> 2) & 3
        buf[3::4] = b & 3

        g_ac = buf[ac_idx]
        m_ac = (g_ac == 0) | (g_ac == 2)
        n_ac = int(m_ac.sum())
        c_frac = float(np.where(ac_a1_c[m_ac], g_ac[m_ac] == 2, g_ac[m_ac] == 0).mean()) if n_ac >= 50 else float("nan")

        g_gt = buf[gt_idx]
        m_gt = (g_gt == 0) | (g_gt == 2)
        n_gt = int(m_gt.sum())
        g_frac = float(np.where(gt_a1_g[m_gt], g_gt[m_gt] == 2, g_gt[m_gt] == 0).mean()) if n_gt >= 50 else float("nan")

        g_mid = buf[mid_tv]
        m_mid = (g_mid == 0) | (g_mid == 2)
        ref_frac = float((g_mid[m_mid] == 0).mean()) if int(m_mid.sum()) >= 100 else float("nan")

        mean_gc = 0.5 * (c_frac + g_frac) if (np.isfinite(c_frac) and np.isfinite(g_frac)) else float("nan")
        skew_flag = bool(np.isfinite(mean_gc) and mean_gc >= ATLAS_GC_THRESH)
        r = roster[idx]
        rec = {
            "genetic_id": r["genetic_id"],
            "role": r["role"],
            "cohort_tag": r["cohort_tag"],
            "country": r["country"],
            "group_id": r["group_id"],
            "date_ce": r["date_ce"],
            "pub": r["pub"],
            "data_type": r["data_type"],
            "udg": r["udg"],
            "snps_1240k": r["snps_1240k"],
            "n_ac_mid": n_ac,
            "c_frac_ac": round(c_frac, 4) if np.isfinite(c_frac) else np.nan,
            "n_gt_mid": n_gt,
            "g_frac_gt": round(g_frac, 4) if np.isfinite(g_frac) else np.nan,
            "mean_GC_over_AT": round(mean_gc, 4) if np.isfinite(mean_gc) else np.nan,
            "ref_frac_mid_tv": round(ref_frac, 4) if np.isfinite(ref_frac) else np.nan,
            "atlas_gc_skew_flag": skew_flag,
        }
        atlas_map[idx] = rec
        atlas_rows.append(rec)

    atlas_rows.sort(key=lambda x: -(x["mean_GC_over_AT"] if np.isfinite(x["mean_GC_over_AT"]) else -1.0))
    with (OUT / "stage4a_atlas_bias_audit.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(atlas_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(atlas_rows)

    n_skew_4a = sum(1 for i in s4a_idx if atlas_map[int(i)]["atlas_gc_skew_flag"])
    skew_by_pub = collections.Counter(
        (atlas_map[int(i)]["pub"], atlas_map[int(i)]["data_type"])
        for i in s4a_idx
        if atlas_map[int(i)]["atlas_gc_skew_flag"]
    )
    print(
        f"ATLAS G/C-over-A/T audit done in {time.time() - t_atlas:.1f}s: "
        f"{n_skew_4a}/{n4a} Stage 4a genomes flagged (mean_GC_over_AT >= {ATLAS_GC_THRESH}); "
        f"top flagged pubs: {skew_by_pub.most_common(6)}",
        flush=True,
    )

    # Unpack full matrix on MHC/8p23-masked grid (identical to Stage 2)
    keep_mask = ~(
        ((chr_raw == 6) & (bp_raw >= 25_000_000) & (bp_raw <= 35_000_000))
        | ((chr_raw == 8) & (bp_raw >= 7_000_000) & (bp_raw <= 13_000_000))
    )
    km_idx = np.flatnonzero(keep_mask)
    G_unp = np.empty((n_ind, km_idx.size), dtype=np.uint8)
    for i in range(n_ind):
        b = packed[i]
        buf[0::4] = (b >> 6) & 3
        buf[1::4] = (b >> 4) & 3
        buf[2::4] = (b >> 2) & 3
        buf[3::4] = b & 3
        G_unp[i] = buf[km_idx]
    del packed, buf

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
    blk_arr = (aut_chr.astype(np.int64) * 1000) + (aut_bp // 5_000_000)

    chr_slices = []
    for c in range(1, 23):
        pos = np.flatnonzero(aut_chr == c)
        chr_slices.append((c, int(pos[0]), int(pos[-1]) + 1))
    print(f"Unpacked {n_ind:,} x {H_s.size:,} SNPs (TV: {int(aut_tv.sum()):,}) in {time.time() - t0:.1f}s", flush=True)

    # 2. Exact Stage 2 500-genome stratified reference panel + double-centering baselines + >=1,000 km calibration
    rng = np.random.default_rng(2026)
    by_cnt = collections.defaultdict(list)
    for idx in bg_idx:
        r = roster[int(idx)]
        if r["snps_1240k"] >= 250_000 and not r["is_dmg_restricted"] and not math.isnan(r["lat_f"]):
            by_cnt[r["country"]].append(int(idx))
    ref_list = []
    for cnt in sorted(by_cnt.keys()):
        arr = by_cnt[cnt]
        rng.shuffle(arr)
        ref_list.extend(arr[:22])
    rng.shuffle(ref_list)
    ref_idx = np.sort(np.array(ref_list[:N_REF_PANEL], dtype=np.int64))

    t1 = time.time()
    all_idx = np.arange(n_ind, dtype=np.int64)
    ov_ar, exp_ar, R_ar, ov_tr, exp_tr, R_tr = pairwise_block_R(G, H_s, aut_tv, chr_slices, all_idx, ref_idx)
    ref_loc = np.array([roster[int(i)]["locality"] for i in ref_idx])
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

    ov_rr, exp_rr, R_rr, ov_rr_t, exp_rr_t, R_rr_t = pairwise_block_R(G, H_s, aut_tv, chr_slices, ref_idx, ref_idx)
    Rdc_rr_a = R_rr / ((ba[ref_idx, None] * ba[None, ref_idx]) / med_ba)
    Rdc_rr_t = R_rr_t / ((bt[ref_idx, None] * bt[None, ref_idx]) / med_bt)
    dist_a, dist_t = [], []
    nr = ref_idx.size
    for a in range(nr):
        ra = roster[int(ref_idx[a])]
        for b in range(a + 1, nr):
            rb = roster[int(ref_idx[b])]
            dkm = haversine_km(ra["lat_f"], ra["lon_f"], rb["lat_f"], rb["lon_f"])
            if not (dkm >= 1000.0):
                continue
            if ov_rr[a, b] >= 10_000 and np.isfinite(Rdc_rr_a[a, b]):
                dist_a.append((Rdc_rr_a[a, b], exp_rr[a, b]))
            if ov_rr_t[a, b] >= 2_000 and np.isfinite(Rdc_rr_t[a, b]):
                dist_t.append((Rdc_rr_t[a, b], exp_rr_t[a, b]))
    arr_da = np.array(dist_a, dtype=np.float64)
    arr_dt = np.array(dist_t, dtype=np.float64)
    q75_a, q75_t = np.percentile(arr_da[:, 1], 75), np.percentile(arr_dt[:, 1], 75)
    hi_a, hi_t = arr_da[arr_da[:, 1] >= q75_a, 0], arr_dt[arr_dt[:, 1] >= q75_t, 0]
    med_da, med_dt = float(np.median(arr_da[:, 0])), float(np.median(arr_dt[:, 0]))
    mad_hi_a = 1.4826 * float(np.median(np.abs(hi_a - np.median(hi_a))))
    mad_hi_t = 1.4826 * float(np.median(np.abs(hi_t - np.median(hi_t))))
    floor_a = max(1e-5, mad_hi_a ** 2 - 1.0 / float(np.median(arr_da[arr_da[:, 1] >= q75_a, 1])))
    floor_t = max(1e-5, mad_hi_t ** 2 - 1.0 / float(np.median(arr_dt[arr_dt[:, 1] >= q75_t, 1])))
    raw_se = lambda exp_v, fv: np.sqrt(1.0 / np.maximum(exp_v, 1.0) + fv)
    z0_a = (med_da - arr_da[:, 0]) / raw_se(arr_da[:, 1], floor_a)
    z0_t = (med_dt - arr_dt[:, 0]) / raw_se(arr_dt[:, 1], floor_t)
    c_cal_a = 1.4826 * float(np.median(np.abs(z0_a - np.median(z0_a))))
    c_cal_t = 1.4826 * float(np.median(np.abs(z0_t - np.median(z0_t))))
    print(
        f"Stage 2 baseline reproduced in {time.time() - t1:.1f}s: "
        f"med_Rdc_all={med_da:.4f} (cal={c_cal_a:.3f}), med_Rdc_tv={med_dt:.4f} (cal={c_cal_t:.3f})",
        flush=True,
    )

    calc_z_all = lambda rdc, exp_v: (med_da - rdc) / (c_cal_a * raw_se(exp_v, floor_a))
    calc_z_tv = lambda rdc, exp_v: (med_dt - rdc) / (c_cal_t * raw_se(exp_v, floor_t))

    # 3. Full All-vs-All 2,196 x 2,196 Kinship Matrix
    t2 = time.time()
    print(f"Computing exact {n4a:,} x {n4a:,} all-vs-all R_all and R_tv matrices...", flush=True)
    ov_a, exp_a, R_a, ov_t, exp_t, R_t = pairwise_block_R(G, H_s, aut_tv, chr_slices, s4a_idx, s4a_idx)
    esc_a = (ba[s4a_idx, None] * ba[None, s4a_idx]) / med_ba
    esc_t = (bt[s4a_idx, None] * bt[None, s4a_idx]) / med_bt
    Rdc_a = R_a / esc_a
    Rdc_t = R_t / esc_t
    Z_a = calc_z_all(Rdc_a, exp_a)
    Z_t = calc_z_tv(Rdc_t, exp_t)
    print(f"Computed {n4a * (n4a - 1) // 2:,} pairwise Stage 4a scores in {time.time() - t2:.1f}s", flush=True)

    # Precompute geographic distance and metadata arrays for fast vectorized filtering
    lats = np.array([roster[int(i)]["lat_f"] for i in s4a_idx], dtype=np.float64)
    lons = np.array([roster[int(i)]["lon_f"] for i in s4a_idx], dtype=np.float64)
    locs = [roster[int(i)]["locality"] for i in s4a_idx]
    cnts = [roster[int(i)]["country"] for i in s4a_idx]
    is_ole = np.array([roster[int(i)]["is_olevant"] for i in s4a_idx], dtype=bool)
    is_ven = np.array([roster[int(i)]["is_venosa"] for i in s4a_idx], dtype=bool)
    is_skew = np.array([atlas_map[int(i)]["atlas_gc_skew_flag"] for i in s4a_idx], dtype=bool)
    is_dmg = np.array([roster[int(i)]["is_dmg_restricted"] for i in s4a_idx], dtype=bool)
    mids = [roster[int(i)]["master_id"] for i in s4a_idx]
    gids_4a = [roster[int(i)]["genetic_id"] for i in s4a_idx]
    gbases_4a = [roster[int(i)]["gid_base"] for i in s4a_idx]
    rel_raws = [roster[int(i)]["rel_raw"] for i in s4a_idx]

    # Precompute exact AADR-annotated known relative pairs inside s4a_idx
    aadr_known_pairs: set[tuple[int, int]] = set()
    for p in range(n4a):
        rp = rel_raws[p]
        if not rp or rp in ("..", "n/a (no relatives detected)", "n/a"):
            continue
        for q in range(n4a):
            if p == q:
                continue
            if (
                aadr_mentions_id(rp, mids[q])
                or aadr_mentions_id(rp, gbases_4a[q])
                or aadr_mentions_id(rp, gids_4a[q])
            ):
                aadr_known_pairs.add((min(p, q), max(p, q)))

    def is_aadr_known_rel(p: int, q: int) -> bool:
        return (min(p, q), max(p, q)) in aadr_known_pairs

    # Stage 4a Gate 1: check recovery on AADR-annotated known relatives inside s4a_idx
    gate_known_tot = len(aadr_known_pairs)
    gate_known_ov = 0
    gate_known_rec = 0
    for p, q in sorted(aadr_known_pairs):
        if ov_a[p, q] >= 3_000 and ov_t[p, q] >= 600:
            gate_known_ov += 1
            if Z_a[p, q] >= 4.5 and Z_t[p, q] >= 2.5:
                gate_known_rec += 1
    print(
        f"Stage 4a Gate 1 (AADR-annotated within-era known kin): "
        f"{gate_known_rec}/{gate_known_ov} with >=3k SNPs recovered at Z_all>=4.5 & Z_tv>=2.5 "
        f"(total annotated pairs in cohort: {gate_known_tot})",
        flush=True,
    )

    def build_pair_row(p: int, q: int, run_hmm: bool = True, tag: str = "") -> dict:
        ia, ib = int(s4a_idx[p]), int(s4a_idx[q])
        ra, rb = roster[ia], roster[ib]
        dkm = haversine_km(ra["lat_f"], ra["lon_f"], rb["lat_f"], rb["lon_f"])
        same_loc = (ra["locality"] == rb["locality"]) or (np.isfinite(dkm) and dkm < 25.0)
        ova, ovt = int(ov_a[p, q]), int(ov_t[p, q])
        rdca, rdct = float(Rdc_a[p, q]), float(Rdc_t[p, q])
        za, zt = float(Z_a[p, q]), float(Z_t[p, q])
        both_skew = bool(is_skew[p] and is_skew[q])
        any_skew = bool(is_skew[p] or is_skew[q])
        known_rel = is_aadr_known_rel(p, q)
        hmm_res = {
            "drop3_tv": 0.0,
            "llr_all": 0.0, "ibd_cm_all": 0.0, "post_cm_all": 0.0, "max_tract_all": 0.0, "n_tracts_all": 0,
            "llr_tv": 0.0, "ibd_cm_tv": 0.0, "post_cm_tv": 0.0, "max_tract_tv": 0.0, "n_tracts_tv": 0,
            "k1_alt_gw_all": 0.0, "k1_ref_gw_all": 0.0, "k1_alt_gw_tv": 0.0, "k1_ref_gw_tv": 0.0,
            "tract_k1_alt_all": 0.0, "tract_k1_ref_all": 0.0, "tract_k1_alt_tv": 0.0, "tract_k1_ref_tv": 0.0,
            "min_chr_post1_tv": 0.0, "max_chr_post1_tv": 0.0,
            "raw_in_out_ratio_all": np.nan, "raw_in_out_Z_all": np.nan,
            "raw_in_out_ratio_tv": np.nan, "raw_in_out_Z_tv": np.nan,
        }
        if run_hmm and ova >= 3_000 and ovt >= 600:
            hmm_res, _ = run_pair_hmm_with_raw_audit(
                lib, G[ia], G[ib], chr_slices, aut_chr, aut_cm, aut_bp, blk_arr,
                f_s, H_s, aut_tv, float(esc_a[p, q]), float(esc_t[p, q]), ovt
            )
        return {
            "category": tag,
            "iid1": ra["genetic_id"], "mid1": ra["master_id"], "cohort1": ra["cohort_tag"],
            "country1": ra["country"], "group1": ra["group_id"], "locality1": ra["locality"],
            "date1": ra["date_ce"], "snps1": ra["snps_1240k"], "sex1": ra["sex"], "mt1": ra["mt_haplo"], "y1": ra["y_haplo"],
            "iid2": rb["genetic_id"], "mid2": rb["master_id"], "cohort2": rb["cohort_tag"],
            "country2": rb["country"], "group2": rb["group_id"], "locality2": rb["locality"],
            "date2": rb["date_ce"], "snps2": rb["snps_1240k"], "sex2": rb["sex"], "mt2": rb["mt_haplo"], "y2": rb["y_haplo"],
            "same_site": same_loc,
            "dist_km": round(dkm, 1) if np.isfinite(dkm) else np.nan,
            "date_diff_yr": round(abs(ra["date_ce"] - rb["date_ce"]), 1),
            "aadr_known_rel": known_rel,
            "both_atlas_skew": both_skew,
            "any_atlas_skew": any_skew,
            "any_dmg_d": bool(is_dmg[p] or is_dmg[q]),
            "ov_all": ova, "ov_tv": ovt,
            "Rdc_all": round(rdca, 4) if np.isfinite(rdca) else np.nan,
            "Rdc_tv": round(rdct, 4) if np.isfinite(rdct) else np.nan,
            "Z_all": round(za, 2) if np.isfinite(za) else np.nan,
            "Z_tv": round(zt, 2) if np.isfinite(zt) else np.nan,
            **hmm_res,
        }

    # 3a. ALL 351 pairs among the 27 European -oLevant outliers
    t3 = time.time()
    ole_pos = [s4a_pos[int(i)] for i in olevant_idx]
    ole_rows = []
    for a in range(len(ole_pos)):
        for b in range(a + 1, len(ole_pos)):
            p, q = ole_pos[a], ole_pos[b]
            ole_rows.append(build_pair_row(p, q, run_hmm=True, tag="OLEVANT_ALLPAIRS"))
    ole_rows.sort(key=lambda r: (-(r["llr_tv"]), -(r["Z_tv"] if np.isfinite(r["Z_tv"]) else -999)))
    with (OUT / "stage4a_olevant_allpairs.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ole_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ole_rows)
    print(f"Completed all {len(ole_rows)} -oLevant x -oLevant pairs in {time.time() - t3:.1f}s", flush=True)

    # 3b. ALL 78 pairs among the 13 Venosa burials
    t3b = time.time()
    ven_pos = [s4a_pos[int(i)] for i in venosa_idx]
    ven_rows = []
    for a in range(len(ven_pos)):
        for b in range(a + 1, len(ven_pos)):
            p, q = ven_pos[a], ven_pos[b]
            ven_rows.append(build_pair_row(p, q, run_hmm=True, tag="VENOSA_ALLPAIRS"))
    ven_rows.sort(key=lambda r: (-(r["llr_all"]), -(r["Z_all"] if np.isfinite(r["Z_all"]) else -999)))
    with (OUT / "stage4a_venosa_allpairs.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ven_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ven_rows)
    print(f"Completed all {len(ven_rows)} Venosa x Venosa pairs in {time.time() - t3b:.1f}s", flush=True)

    # 3c. Elevated -oLevant/Venosa x ALL Stage 4a pairs
    t3c = time.time()
    ov_cand = []
    ov_seen = set()
    focal4a_pos = sorted(set(ole_pos + ven_pos))
    for p in focal4a_pos:
        for q in range(n4a):
            if p == q:
                continue
            key = (min(p, q), max(p, q))
            if key in ov_seen:
                continue
            if ov_a[p, q] < 3_000 or ov_t[p, q] < 600:
                continue
            za, zt, rdct = float(Z_a[p, q]), float(Z_t[p, q]), float(Rdc_t[p, q])
            if (za >= 4.0 and zt >= 2.0) or (zt >= 3.8) or (rdct <= 0.92 and zt >= 2.5):
                tag = "OLEVANT_X_4A" if (is_ole[p] or is_ole[q]) else "VENOSA_X_4A"
                if (is_ole[p] and is_ven[q]) or (is_ven[p] and is_ole[q]):
                    tag = "OLEVANT_X_VENOSA"
                ov_cand.append((zt, za, key[0], key[1], tag))
                ov_seen.add(key)
    ov_cand.sort(key=lambda x: (-x[0], -x[1]))
    # Guard against ATLAS skew explosion: keep all non-both-skew + top 60 both-skew
    ov_run = []
    n_bskew = 0
    for zt, za, p, q, tag in ov_cand:
        if is_skew[p] and is_skew[q]:
            if n_bskew >= 60:
                continue
            n_bskew += 1
        ov_run.append((p, q, tag))
    ov_rows = [build_pair_row(p, q, run_hmm=True, tag=tag) for p, q, tag in ov_run]
    ov_rows.sort(key=lambda r: (-(r["llr_tv"]), -(r["Z_tv"] if np.isfinite(r["Z_tv"]) else -999)))
    if ov_rows:
        with (OUT / "stage4a_olevant_venosa_hits.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(ov_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(ov_rows)
    print(f"Completed {len(ov_rows)} -oLevant/Venosa x Stage4a candidate audits (from {len(ov_cand)} triggers) in {time.time() - t3c:.1f}s", flush=True)

    # 3d. Full 2,196 x 2,196 Cross-Site & Focal-Mediterranean Within-Site Kinship Screen (vectorized trigger scan)
    t3d = time.time()
    tri_mask = np.triu(np.ones((n4a, n4a), dtype=bool), k=1)
    ok_ov = (ov_a >= 3_000) & (ov_t >= 600) & tri_mask
    trig_cross = ok_ov & (
        ((Z_a >= 4.5) & (Z_t >= 2.5))
        | (Z_t >= 4.3)
        | ((Rdc_t <= 0.90) & (Z_t >= 3.0))
    )
    pi_arr, qi_arr = np.nonzero(trig_cross)
    cross_cands = []
    within_med_cands = []
    med_cohort_tags = {
        "EUR_OLEVANT", "VENOSA_700CE", "ROMAN_ITALY", "EM_ITALY", "ROMAN_IBERIA", "EM_IBERIA",
        "PUNIC_TUNISIA", "NORTH_AFRICA", "LEVANT_ROMAN_EM", "ANATOLIA_ROMAN_EM", "BALKAN_ROMAN_EM",
    }
    cohorts_4a = [roster[int(i)]["cohort_tag"] for i in s4a_idx]

    for p, q in zip(pi_arr.tolist(), qi_arr.tolist()):
        dkm = haversine_km(lats[p], lons[p], lats[q], lons[q])
        same_loc = (locs[p] == locs[q]) or (np.isfinite(dkm) and dkm < 25.0)
        za, zt = float(Z_a[p, q]), float(Z_t[p, q])
        if not same_loc:
            cross_cands.append((zt, za, p, q, bool(is_skew[p] and is_skew[q])))
        else:
            if (cohorts_4a[p] in med_cohort_tags or cohorts_4a[q] in med_cohort_tags) and ((za >= 5.0 and zt >= 3.0) or zt >= 4.5):
                within_med_cands.append((zt, za, p, q, bool(is_skew[p] and is_skew[q])))

    cross_cands.sort(key=lambda x: (-x[0], -x[1]))
    within_med_cands.sort(key=lambda x: (-x[0], -x[1]))
    print(
        f"Vectorized scan found {len(cross_cands):,} cross-site triggers "
        f"({sum(1 for x in cross_cands if not x[4]):,} non-both-ATLAS) and "
        f"{len(within_med_cands):,} focal-Med within-site triggers "
        f"({sum(1 for x in within_med_cands if not x[4]):,} non-both-ATLAS)",
        flush=True,
    )

    # Audit 100% of ALL non-both-ATLAS cross-site triggers (exhaustive, zero truncation!) + top 40 both-ATLAS
    cross_run = []
    n_c_skew = 0
    for zt, za, p, q, bs in cross_cands:
        if bs:
            if n_c_skew < 40:
                cross_run.append((p, q, "CROSS_SITE_BOTH_ATLAS"))
                n_c_skew += 1
        else:
            cross_run.append((p, q, "CROSS_SITE_CLEAN"))
    cross_rows = [build_pair_row(p, q, run_hmm=True, tag=tag) for p, q, tag in cross_run]
    cross_rows.sort(key=lambda r: (-(r["llr_all"]), -(r["llr_tv"]), -(r["Z_tv"] if np.isfinite(r["Z_tv"]) else -999)))
    if cross_rows:
        with (OUT / "stage4a_cross_site_kinship_hits.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(cross_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(cross_rows)

    # Run pHMM on all focal-Med within-site hits (cap at 500 clean + 30 both-ATLAS)
    wmed_run = []
    n_w_clean, n_w_skew = 0, 0
    for zt, za, p, q, bs in within_med_cands:
        if bs:
            if n_w_skew < 30:
                wmed_run.append((p, q, "MED_WITHIN_BOTH_ATLAS"))
                n_w_skew += 1
        else:
            if n_w_clean < 500:
                wmed_run.append((p, q, "MED_WITHIN_CLEAN"))
                n_w_clean += 1
    wmed_rows = [build_pair_row(p, q, run_hmm=True, tag=tag) for p, q, tag in wmed_run]
    wmed_rows.sort(key=lambda r: (-(r["llr_tv"]), -(r["Z_tv"] if np.isfinite(r["Z_tv"]) else -999)))
    if wmed_rows:
        with (OUT / "stage4a_med_within_site_kin.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(wmed_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(wmed_rows)
    print(f"Completed {len(cross_rows)} cross-site & {len(wmed_rows)} focal-Med within-site pHMM audits in {time.time() - t3d:.1f}s", flush=True)

    # 4. Transversion Ancestry-Space Profiling (4 orthogonal f4 axes + Founder-Drift Test + Reference-Projected TV PCA)
    t4 = time.time()
    print("Running Stage 4a transversion f4 ancestry profiling, founder-drift separation, and TV PCA...", flush=True)
    tv_idx = np.flatnonzero(aut_tv)
    chr_tv = aut_chr[tv_idx]
    bp_tv = aut_bp[tv_idx]
    blk_id = (chr_tv.astype(np.int64) * 1000) + (bp_tv // 5_000_000)
    uniq_blk, blk_inv = np.unique(blk_id, return_inverse=True)
    n_blk = uniq_blk.size

    def pop_af_tv(idxs: np.ndarray, exclude_idx: int = -1) -> np.ndarray:
        if exclude_idx >= 0:
            idxs = idxs[idxs != exclude_idx]
        sub = G[idxs][:, tv_idx]
        m = sub != 3
        cnt = m.sum(axis=0)
        s = np.where(m, sub.astype(np.float64) * 0.5, 0.0).sum(axis=0)
        return np.where(cnt >= 2, s / np.maximum(1, cnt), np.nan)

    def is_clean_anchor(i: int) -> bool:
        if i in atlas_map and atlas_map[i]["atlas_gc_skew_flag"]:
            return False
        return not roster[i]["is_dmg_restricted"]

    erf_me_gids = {
        "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG",
        "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG",
    }
    erf_me_idx = np.array([gid_to_idx[g] for g in sorted(erf_me_gids) if g in gid_to_idx], dtype=np.int64)
    tar_west_idx = np.array([gid_to_idx[g] for g in ("ROQ1", "ROQ4", "ROQ5", "ROQ7")], dtype=np.int64)
    tar_ibe_idx = np.array([gid_to_idx[g] for g in ("ROQ2", "ROQ3", "ROQ13")], dtype=np.int64)
    norw_3_idx = np.array([gid_to_idx[g] for g in ("SB604.SG", "SB605.SG", "SB676.SG")], dtype=np.int64)

    nw_eu_idx = np.array([
        int(i) for i in bg_idx
        if roster[int(i)]["country"] in ("Germany", "United Kingdom", "France", "Netherlands")
        and 600 <= roster[int(i)]["date_ce"] <= 1500
        and roster[int(i)]["snps_1240k"] >= 300_000
        and "-o" not in roster[int(i)]["group_id"].lower()
        and is_clean_anchor(int(i))
    ][:60], dtype=np.int64)

    ita_ia_idx = np.array([
        int(i) for i in s4a_idx
        if roster[int(i)]["country"] == "Italy"
        and -500 <= roster[int(i)]["date_ce"] <= -50
        and not roster[int(i)]["is_olevant"]
        and "-o" not in roster[int(i)]["group_id"].lower()
        and "punic" not in roster[int(i)]["group_id"].lower()
        and "sardinia" not in roster[int(i)]["group_id"].lower()
        and roster[int(i)]["snps_1240k"] >= 200_000
        and is_clean_anchor(int(i))
    ][:40], dtype=np.int64)

    ita_imp_idx = np.array([
        int(i) for i in s4a_idx
        if roster[int(i)]["country"] == "Italy"
        and 0 <= roster[int(i)]["date_ce"] <= 500
        and not roster[int(i)]["is_olevant"]
        and roster[int(i)]["snps_1240k"] >= 250_000
        and is_clean_anchor(int(i))
    ][:50], dtype=np.int64)

    lev_idx = np.array([
        int(i) for i in s4a_idx
        if roster[int(i)]["country"] in ("Lebanon", "Syria")
        and -500 <= roster[int(i)]["date_ce"] <= 850
        and "-o" not in roster[int(i)]["group_id"].lower()
        and roster[int(i)]["snps_1240k"] >= 150_000
        and is_clean_anchor(int(i))
    ], dtype=np.int64)

    anat_idx = np.array([
        int(i) for i in s4a_idx
        if roster[int(i)]["country"] == "Turkey"
        and -500 <= roster[int(i)]["date_ce"] <= 850
        and "-o" not in roster[int(i)]["group_id"].lower()
        and roster[int(i)]["snps_1240k"] >= 200_000
        and is_clean_anchor(int(i))
    ][:40], dtype=np.int64)

    naf_idx = np.array([
        int(i) for i in bg_idx
        if (
            roster[int(i)]["country"] in ("Algeria", "Morocco", "Canary Islands")
            or "guanche" in roster[int(i)]["group_id"].lower()
            or "punic-oafrica" in roster[int(i)]["group_id"].lower()
        )
        and roster[int(i)]["snps_1240k"] >= 150_000
        and is_clean_anchor(int(i))
    ], dtype=np.int64)

    print(
        f"Clean TV f4 anchors: NWEU={nw_eu_idx.size}, ITA_IA={ita_ia_idx.size}, ITA_IMP={ita_imp_idx.size}, "
        f"LEV={lev_idx.size}, ANAT={anat_idx.size}, NAF={naf_idx.size}, ERF_ME={erf_me_idx.size}",
        flush=True,
    )

    p_yri = pop_af_tv(out_idx)
    p_nweu = pop_af_tv(nw_eu_idx)
    p_itaia = pop_af_tv(ita_ia_idx)
    p_lev = pop_af_tv(lev_idx)
    p_anat = pop_af_tv(anat_idx)
    p_naf = pop_af_tv(naf_idx)
    p_eme = pop_af_tv(erf_me_idx)
    p_mix5050 = 0.5 * p_itaia + 0.5 * p_lev

    d_nweu_lev = p_nweu - p_lev
    d_itaia_lev = p_itaia - p_lev
    d_anat_lev = p_anat - p_lev
    d_lev_naf = p_lev - p_naf
    d_mix_eme = p_mix5050 - p_eme

    # Reference-anchored transversion PCA on clean high-coverage anchors (diverse geographic strata)
    pca_anchor_idx = np.unique(np.concatenate([
        nw_eu_idx[:35], ita_ia_idx[:30], ita_imp_idx[:30], lev_idx, anat_idx[:30], naf_idx,
        np.array([
            int(i) for i in s4a_idx
            if roster[int(i)]["country"] in ("Spain", "Portugal", "Croatia", "Serbia", "Tunisia")
            and roster[int(i)]["snps_1240k"] >= 350_000
            and is_clean_anchor(int(i))
            and not roster[int(i)]["is_olevant"]
        ][:60], dtype=np.int64),
    ]))
    G_pca = G[pca_anchor_idx][:, tv_idx]
    m_pca = (G_pca != 3)
    call_rate = m_pca.mean(axis=0)
    ok_cr = call_rate >= 0.70
    mu_pca = np.full(call_rate.size, np.nan, dtype=np.float64)
    g_ok = G_pca[:, ok_cr]
    m_ok = m_pca[:, ok_cr]
    mu_pca[ok_cr] = np.where(m_ok, g_ok.astype(np.float64) * 0.5, 0.0).sum(axis=0) / np.maximum(1, m_ok.sum(axis=0))
    sd_pca = np.sqrt(np.maximum(1e-6, mu_pca * (1.0 - mu_pca)))
    ok_pca_snp = ok_cr & np.isfinite(mu_pca) & (mu_pca >= 0.05) & (mu_pca <= 0.95)
    pca_snps = np.flatnonzero(ok_pca_snp)
    X_anc = np.where(m_pca[:, pca_snps], (G_pca[:, pca_snps].astype(np.float64) * 0.5 - mu_pca[pca_snps]) / sd_pca[pca_snps], 0.0)
    U_p, S_p, Vt_p = np.linalg.svd(X_anc, full_matrices=False)
    # Orient PC1 so LEV > NWEU and PC2 so NAF > LEV
    V3 = Vt_p[:3].T.copy()  # (n_pca_snps, 3)
    # Check signs on anchors
    def project_tv_pca(gx_tv: np.ndarray) -> tuple[float, float, float]:
        g_sub = gx_tv[pca_snps]
        m = g_sub != 3
        nm = int(m.sum())
        if nm < 2_000:
            return float("nan"), float("nan"), float("nan")
        z = (g_sub[m].astype(np.float64) * 0.5 - mu_pca[pca_snps][m]) / sd_pca[pca_snps][m]
        Vm = V3[m]
        # Least-squares shrinkage-free projection on observed SNPs (handles missingness without origin pull!)
        Gmat = Vm.T @ Vm + 1e-4 * np.eye(3)
        coords = np.linalg.solve(Gmat, Vm.T @ z)
        return float(coords[0]), float(coords[1]), float(coords[2])

    # Sign orientation using anchor centroids
    c_nweu = np.nanmean([project_tv_pca(G[int(i), tv_idx]) for i in nw_eu_idx[:15]], axis=0)
    c_lev = np.nanmean([project_tv_pca(G[int(i), tv_idx]) for i in lev_idx], axis=0)
    c_naf = np.nanmean([project_tv_pca(G[int(i), tv_idx]) for i in naf_idx], axis=0)
    if c_lev[0] < c_nweu[0]:
        V3[:, 0] *= -1.0
    if c_naf[1] < c_lev[1]:
        V3[:, 1] *= -1.0

    # Precompute focal Jewish x Stage4a+Focal Rdc_tv affinities for quick lookup
    eval_idx_set = set(int(i) for i in focal_idx)
    for i in s4a_idx:
        r = roster[int(i)]
        if r["snps_1240k"] >= 50_000 or r["is_olevant"] or r["is_venosa"]:
            eval_idx_set.add(int(i))
    eval_idx = np.array(sorted(eval_idx_set), dtype=np.int64)

    jew_groups = np.unique(np.concatenate([erf_me_idx, tar_west_idx, tar_ibe_idx, norw_3_idx, ita_imp_idx[:20], lev_idx]))
    _, _, _, _, _, R_ej_t = pairwise_block_R(G, H_s, aut_tv, chr_slices, eval_idx, jew_groups)
    Rdc_ej_t = R_ej_t / ((bt[eval_idx, None] * bt[None, jew_groups]) / med_bt)
    jg_pos = {int(g): k for k, g in enumerate(jew_groups)}

    def mean_rdc_to(row_k: int, self_i: int, grp_idxs: np.ndarray) -> float:
        cols = [jg_pos[int(g)] for g in grp_idxs if int(g) != self_i]
        vals = Rdc_ej_t[row_k, cols]
        return float(np.nanmean(vals)) if np.any(np.isfinite(vals)) else float("nan")

    def fast_f4_jk(gx_tv: np.ndarray, diff_cd: np.ndarray) -> tuple[float, float, int]:
        ok = (gx_tv != 3) & np.isfinite(p_yri) & np.isfinite(diff_cd)
        n_ok = int(ok.sum())
        if n_ok < 3_000:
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
        h_j = tot_n / bcnt
        theta_j = h_j * est - (h_j - 1.0) * loo
        var_jk = float(np.mean((theta_j - est) ** 2 / np.maximum(1.0, h_j - 1.0)))
        se = math.sqrt(max(var_jk, 1e-18))
        return est, est / se, n_ok

    # Leave-one-out handling when evaluating an anchor member itself
    anchor_sets = {
        "nweu": set(int(x) for x in nw_eu_idx),
        "itaia": set(int(x) for x in ita_ia_idx),
        "lev": set(int(x) for x in lev_idx),
        "anat": set(int(x) for x in anat_idx),
        "naf": set(int(x) for x in naf_idx),
        "eme": set(int(x) for x in erf_me_idx),
    }

    prof_rows = []
    for ek, i in enumerate(eval_idx.tolist()):
        r = roster[i]
        gx_tv = G[i, tv_idx]
        # Leave-one-out diffs if i is in any anchor
        dn = (pop_af_tv(nw_eu_idx, i) - pop_af_tv(lev_idx, i)) if (i in anchor_sets["nweu"] or i in anchor_sets["lev"]) else d_nweu_lev
        di = (pop_af_tv(ita_ia_idx, i) - pop_af_tv(lev_idx, i)) if (i in anchor_sets["itaia"] or i in anchor_sets["lev"]) else d_itaia_lev
        da = (pop_af_tv(anat_idx, i) - pop_af_tv(lev_idx, i)) if (i in anchor_sets["anat"] or i in anchor_sets["lev"]) else d_anat_lev
        df = (pop_af_tv(lev_idx, i) - pop_af_tv(naf_idx, i)) if (i in anchor_sets["lev"] or i in anchor_sets["naf"]) else d_lev_naf
        if i in anchor_sets["itaia"] or i in anchor_sets["lev"] or i in anchor_sets["eme"]:
            dm = (0.5 * pop_af_tv(ita_ia_idx, i) + 0.5 * pop_af_tv(lev_idx, i)) - pop_af_tv(erf_me_idx, i)
        else:
            dm = d_mix_eme

        f1, z1, n_tv = fast_f4_jk(gx_tv, dn)
        f2, z2, _ = fast_f4_jk(gx_tv, di)
        f3, z3, _ = fast_f4_jk(gx_tv, da)
        f4, z4, _ = fast_f4_jk(gx_tv, df)
        f5, z5, _ = fast_f4_jk(gx_tv, dm)
        pc1, pc2, pc3 = project_tv_pca(gx_tv)
        atl = atlas_map.get(i, {})
        prof_rows.append({
            "idx": i,
            "genetic_id": r["genetic_id"],
            "role": r["role"],
            "cohort_tag": r["cohort_tag"],
            "country": r["country"],
            "group_id": r["group_id"],
            "locality": r["locality"],
            "date_ce": r["date_ce"],
            "pub": r["pub"],
            "data_type": r["data_type"],
            "snps_1240k": r["snps_1240k"],
            "sex": r["sex"],
            "mt_haplo": r["mt_haplo"],
            "y_haplo": r["y_haplo"],
            "ena_link": r["ena_link"],
            "atlas_gc_skew_flag": atl.get("atlas_gc_skew_flag", False),
            "mean_GC_over_AT": atl.get("mean_GC_over_AT", np.nan),
            "n_tv_f4": n_tv,
            "f4_NWEU_vs_LEV": round(f1, 6) if np.isfinite(f1) else np.nan,
            "Z_NWEU_vs_LEV": round(z1, 2) if np.isfinite(z1) else np.nan,
            "f4_ITAIA_vs_LEV": round(f2, 6) if np.isfinite(f2) else np.nan,
            "Z_ITAIA_vs_LEV": round(z2, 2) if np.isfinite(z2) else np.nan,
            "f4_ANAT_vs_LEV": round(f3, 6) if np.isfinite(f3) else np.nan,
            "Z_ANAT_vs_LEV": round(z3, 2) if np.isfinite(z3) else np.nan,
            "f4_LEV_vs_NAF": round(f4, 6) if np.isfinite(f4) else np.nan,
            "Z_LEV_vs_NAF": round(z4, 2) if np.isfinite(z4) else np.nan,
            "f4_MIX5050_vs_ERFME": round(f5, 6) if np.isfinite(f5) else np.nan,
            "Z_MIX5050_vs_ERFME": round(z5, 2) if np.isfinite(z5) else np.nan,
            "tv_PC1": round(pc1, 4) if np.isfinite(pc1) else np.nan,
            "tv_PC2": round(pc2, 4) if np.isfinite(pc2) else np.nan,
            "tv_PC3": round(pc3, 4) if np.isfinite(pc3) else np.nan,
            "Rdc_tv_ErfME": round(mean_rdc_to(ek, i, erf_me_idx), 4),
            "Rdc_tv_TarWest": round(mean_rdc_to(ek, i, tar_west_idx), 4),
            "Rdc_tv_TarIbe": round(mean_rdc_to(ek, i, tar_ibe_idx), 4),
            "Rdc_tv_ItaImp": round(mean_rdc_to(ek, i, ita_imp_idx[:20]), 4),
            "Rdc_tv_Levant": round(mean_rdc_to(ek, i, lev_idx), 4),
            "delta_Rdc_tv_ItaImp_minus_ErfME": round(mean_rdc_to(ek, i, ita_imp_idx[:20]) - mean_rdc_to(ek, i, erf_me_idx), 4),
        })

    # Compute standardized 4D f4 ancestry-space distance to medieval Jewish centroids
    f4_cols = ["f4_NWEU_vs_LEV", "f4_ITAIA_vs_LEV", "f4_ANAT_vs_LEV", "f4_LEV_vs_NAF"]
    Fmat = np.array([[r[c] for c in f4_cols] for r in prof_rows], dtype=np.float64)
    col_sd = np.nanstd(Fmat, axis=0)
    col_sd = np.where(col_sd > 1e-9, col_sd, 1.0)
    Fz = Fmat / col_sd[None, :]

    def centroid_of(id_set: set[str]) -> np.ndarray:
        sel = [k for k, r in enumerate(prof_rows) if r["genetic_id"] in id_set and np.all(np.isfinite(Fz[k]))]
        return np.mean(Fz[sel], axis=0)

    c_eme = centroid_of(erf_me_gids)
    c_tw = centroid_of({"ROQ1", "ROQ4", "ROQ5", "ROQ7"})
    c_ti = centroid_of({"ROQ2", "ROQ3", "ROQ13"})
    c_norw = centroid_of({"SB604.SG", "SB605.SG", "SB676.SG"})

    for k, r in enumerate(prof_rows):
        if np.all(np.isfinite(Fz[k])):
            d_eme = float(np.linalg.norm(Fz[k] - c_eme))
            d_tw = float(np.linalg.norm(Fz[k] - c_tw))
            d_ti = float(np.linalg.norm(Fz[k] - c_ti))
            d_nw = float(np.linalg.norm(Fz[k] - c_norw))
            r["dist4D_ErfME"] = round(d_eme, 4)
            r["dist4D_TarWest"] = round(d_tw, 4)
            r["dist4D_TarIbe"] = round(d_ti, 4)
            r["dist4D_Norwich"] = round(d_nw, 4)
            r["min_dist4D_MedJew"] = round(min(d_eme, d_tw, d_ti, d_nw), 4)
        else:
            for c in ("dist4D_ErfME", "dist4D_TarWest", "dist4D_TarIbe", "dist4D_Norwich", "min_dist4D_MedJew"):
                r[c] = np.nan
        r.pop("idx", None)

    prof_rows.sort(key=lambda r: (r["min_dist4D_MedJew"] if np.isfinite(r["min_dist4D_MedJew"]) else 999.0))
    with (OUT / "stage4a_ancestry_profile.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(prof_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(prof_rows)

    # 5. Stage 4b Candidate Prioritization Table (high-coverage >=400k Roman/Late Antique/EM Med & -oLevant & Venosa)
    s4b_rows = [
        r for r in prof_rows
        if r["role"] == "BG_HISTORICAL"
        and r["snps_1240k"] >= 400_000
        and np.isfinite(r["min_dist4D_MedJew"])
        and (r["cohort_tag"] in ("EUR_OLEVANT", "VENOSA_700CE") or r["min_dist4D_MedJew"] <= 1.25)
    ]
    with (OUT / "stage4a_stage4b_candidates.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(s4b_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(s4b_rows)

    # 6. Write Stage 4a validation gate & cohort audit summary
    n_ole_cross_t1 = sum(
        1 for r in ole_rows
        if (not r["same_site"]) and r["llr_all"] >= 10.0 and r["llr_tv"] >= 3.5 and r["ibd_cm_all"] >= 80.0 and r["ibd_cm_tv"] >= 25.0
    )
    n_ven_unannot_t1 = sum(
        1 for r in ven_rows
        if (not r["aadr_known_rel"]) and r["llr_all"] >= 10.0 and r["llr_tv"] >= 3.5 and r["ibd_cm_all"] >= 80.0 and r["ibd_cm_tv"] >= 25.0
    )
    n_cross_t1 = sum(
        1 for r in cross_rows
        if r["llr_all"] >= 10.0 and r["llr_tv"] >= 3.5 and r["ibd_cm_all"] >= 80.0 and r["ibd_cm_tv"] >= 25.0
    )
    n_wmed_unannot_t1 = sum(
        1 for r in wmed_rows
        if (not r["aadr_known_rel"]) and r["llr_all"] >= 15.0 and r["llr_tv"] >= 4.0 and r["ibd_cm_all"] >= 80.0 and r["ibd_cm_tv"] >= 25.0
    )
    gate_summary = [
        {"metric": "stage4a_total_genomes", "value": n4a, "note": "1,983 (500 BCE–500 CE) + 213 (501–850 CE Med/-oLevant/Venosa)"},
        {"metric": "stage4a_pairs_screened", "value": n4a * (n4a - 1) // 2, "note": "Exact all-vs-all double-centered R_dc,all & R_dc,tv"},
        {"metric": "atlas_gc_skew_flagged_4a", "value": n_skew_4a, "note": f"mean_GC_over_AT >= {ATLAS_GC_THRESH} (0 -oLevant, 0 Venosa)"},
        {"metric": "gate1_aadr_known_kin_total", "value": gate_known_tot, "note": "Exact token-matched AADR aadr_family_rel pairs inside Stage 4a"},
        {"metric": "gate1_aadr_known_kin_ov3k", "value": gate_known_ov, "note": "AADR known kin pairs with ov_all >= 3,000 & ov_tv >= 600"},
        {"metric": "gate1_aadr_known_kin_recovered", "value": gate_known_rec, "note": "Recovered at Z_all >= 4.5 & Z_tv >= 2.5"},
        {"metric": "olevant_allpairs_audited", "value": len(ole_rows), "note": "All 27x26/2 pairs among European -oLevant outliers"},
        {"metric": "olevant_cross_site_tier1", "value": n_ole_cross_t1, "note": "Cross-site -oLevant x -oLevant Tier-1 pHMM hits"},
        {"metric": "venosa_allpairs_audited", "value": len(ven_rows), "note": "All 13x12/2 pairs among ~700-725 CE Venosa burials"},
        {"metric": "venosa_unannotated_tier1", "value": n_ven_unannot_t1, "note": "Unannotated Venosa within-site Tier-1 hits"},
        {"metric": "cross_site_triggers_audited", "value": len(cross_rows), "note": "100% of non-both-ATLAS cross-site triggers across 2.41M pairs"},
        {"metric": "cross_site_tier1_total", "value": n_cross_t1, "note": "All cross-site Tier-1 hits (incl. Hunnic/Steppe & Med)"},
        {"metric": "med_within_site_unannot_tier1", "value": n_wmed_unannot_t1, "note": "Unannotated focal-Med within-site kin (LLR_all>=15, LLR_tv>=4)"},
        {"metric": "ancestry_profiles_scored", "value": len(prof_rows), "note": "Focal Jewish + Stage 4a genomes profiled on 4D TV f4 + TV PCA"},
        {"metric": "stage4b_candidates_ranked", "value": len(s4b_rows), "note": "High-coverage (>=400k SNPs) Roman/LA/EM Med & -oLevant candidates"},
    ]
    with (OUT / "stage4a_validation_gates.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["metric", "value", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(gate_summary)

    print(
        f"Completed ancestry profiling ({len(prof_rows):,} genomes) & Stage 4b candidate ranking ({len(s4b_rows)} rows) "
        f"in {time.time() - t4:.1f}s",
        flush=True,
    )
    print(f"=== Stage 4a DONE in {time.time() - t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
