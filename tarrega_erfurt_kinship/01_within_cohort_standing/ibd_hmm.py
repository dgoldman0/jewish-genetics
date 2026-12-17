"""Clean Python wrapper for standalone 2-state diploid-vs-ancient IBD HMM."""
from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
WORK.mkdir(parents=True, exist_ok=True)

LONG_LD_REGIONS = [
    (2, 130_000_000, 142_000_000, "LCT_2q21"),
    (6, 25_000_000, 36_000_000, "MHC_HLA"),
    (6, 55_000_000, 68_000_000, "chr6_centromere"),
    (8, 7_000_000, 14_000_000, "inv_8p23.1"),
    (17, 40_000_000, 46_000_000, "inv_17q21.31"),
]

_LIB = None


class SegOut2(ctypes.Structure):
    _fields_ = [
        ("chrom", ctypes.c_int),
        ("idx_start", ctypes.c_int),
        ("idx_end", ctypes.c_int),
        ("bp_start", ctypes.c_int),
        ("bp_end", ctypes.c_int),
        ("n_hmm_snps", ctypes.c_int),
        ("n_called_ld", ctypes.c_int),
        ("cm_start", ctypes.c_double),
        ("cm_end", ctypes.c_double),
        ("length_cm", ctypes.c_double),
        ("max_gap_mb", ctypes.c_double),
        ("peak_post", ctypes.c_double),
        ("mean_post", ctypes.c_double),
        ("llr_ibd", ctypes.c_double),
    ]


def get_lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is not None:
        return _LIB
    c_src = HERE / "ibd_hmm_2state.c"
    so_path = WORK / "libibd_hmm_2state.so"
    if not so_path.exists() or so_path.stat().st_mtime < c_src.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(c_src), "-o", str(so_path), "-lm"],
            check=True,
        )
    lib = ctypes.CDLL(str(so_path))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    dp = ctypes.POINTER(ctypes.c_double)
    sp = ctypes.POINTER(SegOut2)

    lib.estimate_bg_theta_c.argtypes = [
        ctypes.c_int, u8p, u8p, dp, i32p, ctypes.c_int, ctypes.c_double, ctypes.c_double,
    ]
    lib.estimate_bg_theta_c.restype = ctypes.c_double

    lib.scan_2state_genome_c.argtypes = [
        ctypes.c_int, i32p, i32p, dp, dp, dp, dp, dp, dp, u8p, u8p,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        sp, ctypes.c_int,
    ]
    lib.scan_2state_genome_c.restype = ctypes.c_int
    _LIB = lib
    return lib


def check_long_ld(chrom: int, bp_start: int, bp_end: int) -> str:
    hits = []
    seg_len = max(1, bp_end - bp_start)
    for c, lo, hi, name in LONG_LD_REGIONS:
        if c == chrom:
            ov = max(0, min(bp_end, hi) - max(bp_start, lo))
            if ov > 0 and (ov / seg_len >= 0.25 or ov >= 3_000_000):
                hits.append(name)
    return ",".join(hits) if hits else "none"


class PrecompGrid2State:
    def __init__(
        self,
        chrom: np.ndarray,
        bp: np.ndarray,
        cm: np.ndarray,
        af: np.ndarray,
        r_enter: float = 0.06,
        r_exit: float = 12.5,
    ):
        n = len(chrom)
        self.n = n
        self.chrom = np.ascontiguousarray(chrom, dtype=np.int8)
        self.bp = np.ascontiguousarray(bp, dtype=np.int32)
        self.cm = np.ascontiguousarray(cm, dtype=np.float64)
        self.af = np.ascontiguousarray(af, dtype=np.float64)
        self.p_clip = np.ascontiguousarray(np.clip(self.af, 1e-4, 1.0 - 1e-4), dtype=np.float64)

        chr_off = np.zeros(23, dtype=np.int32)
        pos = 0
        for c in range(1, 23):
            idx = np.where(self.chrom == c)[0]
            if idx.size > 0:
                assert int(idx[0]) == pos and int(idx[-1]) == pos + idx.size - 1
            chr_off[c - 1] = pos
            pos += idx.size
        assert pos == n
        chr_off[22] = n
        self.chr_off = np.ascontiguousarray(chr_off, dtype=np.int32)

        raw_blk = self.chrom.astype(np.int64) * 1000 + (self.cm // 10.0).astype(np.int64)
        _, inv = np.unique(raw_blk, return_inverse=True)
        self.blk_id = np.ascontiguousarray(inv, dtype=np.int32)
        self.n_blks = int(inv.max()) + 1 if n > 0 else 0

        self.t00 = np.ones(n, dtype=np.float64)
        self.t01 = np.zeros(n, dtype=np.float64)
        self.t10 = np.zeros(n, dtype=np.float64)
        self.t11 = np.ones(n, dtype=np.float64)
        for c in range(22):
            off, end = int(chr_off[c]), int(chr_off[c + 1])
            if end - off <= 1:
                continue
            d = np.maximum(0.0, (self.cm[off + 1:end] - self.cm[off:end - 1]) / 100.0)
            t01 = 1.0 - np.exp(-r_enter * d)
            t10 = 1.0 - np.exp(-r_exit * d)
            self.t01[off + 1:end] = t01
            self.t00[off + 1:end] = 1.0 - t01
            self.t10[off + 1:end] = t10
            self.t11[off + 1:end] = 1.0 - t10

        self._seg_buf = (SegOut2 * 512)()
        self._lib = get_lib()

    def scan_2state(
        self,
        g_mod: np.ndarray,
        a_anc: np.ndarray,
        eps: float = 0.015,
        pi1: float = 0.005,
        post_thresh: float = 0.50,
        merge_gap_cm: float = 0.5,
        min_cm: float = 4.5,
        min_llr_report: float = 14.0,
    ) -> tuple[list[dict], float]:
        u8p = ctypes.POINTER(ctypes.c_uint8)
        i32p = ctypes.POINTER(ctypes.c_int32)
        dp = ctypes.POINTER(ctypes.c_double)
        gm = np.ascontiguousarray(g_mod, dtype=np.uint8)
        aa = np.ascontiguousarray(a_anc, dtype=np.uint8)
        theta = float(self._lib.estimate_bg_theta_c(
            self.n, gm.ctypes.data_as(u8p), aa.ctypes.data_as(u8p),
            self.af.ctypes.data_as(dp), self.blk_id.ctypes.data_as(i32p),
            self.n_blks, eps, 0.08,
        ))
        n_s = self._lib.scan_2state_genome_c(
            self.n, self.chr_off.ctypes.data_as(i32p),
            self.bp.ctypes.data_as(i32p), self.cm.ctypes.data_as(dp), self.p_clip.ctypes.data_as(dp),
            self.t00.ctypes.data_as(dp), self.t01.ctypes.data_as(dp),
            self.t10.ctypes.data_as(dp), self.t11.ctypes.data_as(dp),
            gm.ctypes.data_as(u8p), aa.ctypes.data_as(u8p),
            eps, theta, pi1, post_thresh, merge_gap_cm, min_cm, min_llr_report,
            self._seg_buf, 512,
        )
        assert n_s >= 0
        segs = []
        for i in range(n_s):
            o = self._seg_buf[i]
            segs.append(dict(
                chrom=int(o.chrom), bp_start=int(o.bp_start), bp_end=int(o.bp_end),
                cm_start=float(o.cm_start), cm_end=float(o.cm_end), length_cm=float(o.length_cm),
                n_called_ld=int(o.n_called_ld), max_gap_mb=float(o.max_gap_mb),
                llr_ibd=float(o.llr_ibd),
            ))
        return segs, theta


def audit_segment_full(
    seg: dict,
    g_mod_full: np.ndarray,
    a_anc_full: np.ndarray,
    af_full: np.ndarray,
    chrom_full: np.ndarray,
    bp_full: np.ndarray,
    is_tv_full: np.ndarray,
    theta: float,
    eps: float = 0.015,
) -> dict:
    c, lo, hi = seg["chrom"], seg["bp_start"], seg["bp_end"]
    in_seg = (chrom_full == c) & (bp_full >= lo) & (bp_full <= hi)
    hom_all = ((g_mod_full == 0) | (g_mod_full == 2)) & (a_anc_full < 3)
    bg_rate = float((hom_all & (g_mod_full != a_anc_full)).sum()) / max(1, int(hom_all.sum()))
    hom_seg = hom_all & in_seg
    n_hom = int(hom_seg.sum())
    seg_rate = float((hom_seg & (g_mod_full != a_anc_full)).sum()) / max(1, n_hom)
    ibs0_ratio = seg_rate / bg_rate if (bg_rate > 0 and n_hom >= 20) else np.nan

    idx_s = np.where(in_seg)[0]
    g_v, a_v, af_v = g_mod_full[idx_s], a_anc_full[idx_s], af_full[idx_s]
    p = np.clip(af_v.astype(np.float64), 1e-4, 1.0 - 1e-4)
    q = 1.0 - p
    valid = (g_v < 3) & (a_v < 3)
    e0 = np.ones(len(g_v), dtype=np.float64)
    e1 = np.ones(len(g_v), dtype=np.float64)
    u1 = (a_v == 2)
    p_bg_u = np.where(u1, (1.0 - eps) * p + eps * q, (1.0 - eps) * q + eps * p)
    base = (1.0 - theta) * p_bg_u
    p0_s = theta * (1.0 - eps) + base
    p0_d = theta * eps + base
    p1_s = 0.5 * (1.0 - eps) + 0.5 * p0_s
    p1_d = 0.5 * eps + 0.5 * p0_d
    hom = valid & ((g_v == 0) | (g_v == 2))
    if np.any(hom):
        same = (u1 == (g_v == 2))
        e0[hom] = np.where(same, p0_s, p0_d)[hom]
        e1[hom] = np.where(same, p1_s, p1_d)[hom]
    het = valid & (g_v == 1)
    if np.any(het):
        e0[het] = 0.5 * (p0_s[het] + p0_d[het])
        e1[het] = 0.5 * (p1_s[het] + p1_d[het])
    tv_s = is_tv_full[idx_s]
    tv_llr = float(np.log(e1[tv_s] / e0[tv_s]).sum())
    span_mb = max(0.01, (hi - lo) / 1e6)
    return dict(
        n_unpruned_hom=n_hom,
        ibs0_ratio=round(ibs0_ratio, 4) if np.isfinite(ibs0_ratio) else 9.99,
        tv_llr=round(tv_llr, 2),
        cm_per_mb=round(seg["length_cm"] / span_mb, 3),
        long_ld_flag=check_long_ld(c, lo, hi),
    )
