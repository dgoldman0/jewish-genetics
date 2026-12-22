#!/usr/bin/env python3
"""Track 1 / Pillars 2 & 3:
- Pillar 2: Empirical diploid-diploid Ashkenazi-IBD audit across all 1,774 Behar/Tartu (khazar3) samples
  against 272 public GH_272 Ashkenazi controls (using compiled C Cotterman IBD1 HMM), classifying the
  43 unlabeled GRC12118082-129 plate IDs, 6 FranceJewF, and Ashkenazi-admixed reference outliers.
- Pillar 3: Pan-diaspora medieval Jewish (50 burials) + top blind Pillar 1 ancient Mediterranean
  anchors scanned against all 1,774 Behar/Tartu samples with strict outlier filtering, transversion
  replication, and out-of-region negative-control benchmarking.
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import ctypes
import hashlib
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
WORK = HERE / "work"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

UNAMBIG = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
LONG_LD_REGIONS = [
    (2, 130_000_000, 142_000_000),
    (6, 25_000_000, 36_000_000),
    (6, 55_000_000, 68_000_000),
    (8, 7_000_000, 14_000_000),
    (17, 40_000_000, 46_000_000),
]
STRICT_NEG_POPS = {"Han", "Japanese", "Yoruba", "BiakaPygmy", "Mandenka"}
NON_AJ_DISTANT_JEW_GROUPS = {"North_African_Jewish", "Middle_Eastern_Caucasus_Jewish", "Other_Jewish_Diaspora"}
NON_AJ_JEW_GROUPS = {"Sephardic_Italian_Jewish", "North_African_Jewish", "Middle_Eastern_Caucasus_Jewish", "Other_Jewish_Diaspora"}


def sha256_file(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    sz = 0
    with path.open("rb") as f:
        while True:
            ch = f.read(1 << 20)
            if not ch:
                break
            sz += len(ch)
            h.update(ch)
    return sz, h.hexdigest()


def build_dip_lib(c_src: Path, so_path: Path) -> ctypes.CDLL:
    if not so_path.exists() or so_path.stat().st_mtime < c_src.stat().st_mtime:
        subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(c_src), "-lm", "-o", str(so_path)], check=True)
    lib = ctypes.CDLL(str(so_path))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.precompute_dip_ratios.argtypes = [ctypes.c_int, dp, ctypes.c_double, dp]
    lib.scan_diploid_pair_summary.argtypes = [
        ctypes.c_int, i32p, i32p, dp, u8p, dp, dp, dp, dp, dp, u8p, u8p,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        dp, dp, ip,
    ]
    return lib


def load_behar_aligned_geno(
    behar_prefix: Path, behar_samples_tsv: Path,
    t1_chr: np.ndarray, t1_bp: np.ndarray, a1: np.ndarray, a2: np.ndarray,
) -> tuple[list[dict], np.ndarray, np.ndarray]:
    """Load all 1,774 Behar/Tartu genotypes aligned to AADR 2M 1,145,078 grid (encoding 0,1,2=A1 copies, 3=miss)."""
    t0 = time.time()
    bim_path = Path(str(behar_prefix) + ".bim")
    fam_path = Path(str(behar_prefix) + ".fam")
    bed_path = Path(str(behar_prefix) + ".bed")

    pos_map = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(t1_chr, t1_bp))}
    bim_src, t1_dst, flip_flag = [], [], []
    n_bim = 0
    with bim_path.open() as f:
        for i, line in enumerate(f):
            n_bim += 1
            c_s, _rs, _cm, bp_s, b1, b2 = line.split()
            idx = pos_map.get((int(c_s), int(bp_s)))
            if idx is None or (b1, b2) not in UNAMBIG:
                continue
            r1, r2 = str(a1[idx]), str(a2[idx])
            if b1 == r1 and b2 == r2:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(False)
            elif b1 == r2 and b2 == r1:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(True)
            elif COMP.get(b1) == r1 and COMP.get(b2) == r2:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(False)
            elif COMP.get(b1) == r2 and COMP.get(b2) == r1:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(True)

    # Sort strictly by t1_dst so chromosomes/positions are monotonic!
    order = np.argsort(t1_dst)
    bim_src_arr = np.array(bim_src, dtype=np.int64)[order]
    t1_dst_arr = np.array(t1_dst, dtype=np.int64)[order]
    flip_arr = np.array(flip_flag, dtype=bool)[order]

    fam_iids = [line.split()[1] for line in fam_path.open() if line.strip()]
    n_fam = len(fam_iids)
    meta_by_oid = {}
    with behar_samples_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta_by_oid[r["orig_id"].strip()] = r
    sample_meta = []
    for i, iid in enumerate(fam_iids):
        r = meta_by_oid.get(iid, dict(orig_id=iid, vcf_id=iid, source="unknown", fine_pop="unknown", broad_group="unknown"))
        sample_meta.append(dict(
            fam_idx=i, orig_id=iid, vcf_id=r["vcf_id"], source=r["source"],
            fine_pop=r["fine_pop"], broad_group=r["broad_group"],
        ))

    # Decode PLINK BED into (n_fam, n_matched) uint8 EIGENSTRAT encoding:
    # PLINK 2-bit: 0 -> 2 (hom A1), 1 -> 3 (missing), 2 -> 1 (het), 3 -> 0 (hom A2)
    LUT_NORM = np.array([2, 3, 1, 0], dtype=np.uint8)
    LUT_FLIP = np.array([0, 3, 1, 2], dtype=np.uint8)

    bytes_per_snp = (n_fam + 3) // 4
    bed = np.memmap(bed_path, dtype=np.uint8, mode="r")
    assert bed[0] == 0x6C and bed[1] == 0x1B and bed[2] == 0x01
    mat = bed[3:].reshape(n_bim, bytes_per_snp)

    n_m = len(bim_src_arr)
    geno = np.empty((n_fam, n_m), dtype=np.uint8)
    b_idx = np.arange(n_fam, dtype=np.int64) // 4
    b_shf = ((np.arange(n_fam, dtype=np.int64) % 4) * 2).astype(np.uint8)

    chunk = 8192
    for s0 in range(0, n_m, chunk):
        s1 = min(n_m, s0 + chunk)
        sub = mat[bim_src_arr[s0:s1]][:, b_idx]
        codes = (sub >> b_shf[None, :]) & 3  # (take, n_fam)
        fl = flip_arr[s0:s1]
        out_chunk = np.where(fl[:, None], LUT_FLIP[codes], LUT_NORM[codes])
        geno[:, s0:s1] = out_chunk.T

    print(f"Loaded Behar/Tartu matrix: {geno.shape} aligned SNPs in {time.time()-t0:.1f}s")
    return sample_meta, t1_dst_arr, geno


# Worker globals for Pillar 2 diploid HMM
_D = {}


def _init_dip_worker(so_path, n_snp, chr_off, bp, cm, ld_excl, t00, t01, t10, t11, ratio_lut, behar_g, gh_g):
    lib = build_dip_lib(HERE / "diploid_ibd_hmm.c", so_path)
    _D["lib"] = lib
    _D["n_snp"] = n_snp
    _D["chr_off"] = chr_off
    _D["bp"] = bp
    _D["cm"] = cm
    _D["ld_excl"] = ld_excl
    _D["t00"] = t00; _D["t01"] = t01; _D["t10"] = t10; _D["t11"] = t11
    _D["ratio_lut"] = ratio_lut
    _D["behar_g"] = behar_g
    _D["gh_g"] = gh_g


def _run_dip_chunk(fam_indices: list[int]) -> list[tuple]:
    lib = _D["lib"]
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    dp = ctypes.POINTER(ctypes.c_double)

    n_snp = _D["n_snp"]
    chr_off_p = _D["chr_off"].ctypes.data_as(i32p)
    bp_p = _D["bp"].ctypes.data_as(i32p)
    cm_p = _D["cm"].ctypes.data_as(dp)
    ld_p = _D["ld_excl"].ctypes.data_as(u8p)
    t00_p = _D["t00"].ctypes.data_as(dp)
    t01_p = _D["t01"].ctypes.data_as(dp)
    t10_p = _D["t10"].ctypes.data_as(dp)
    t11_p = _D["t11"].ctypes.data_as(dp)
    lut_p = _D["ratio_lut"].ctypes.data_as(dp)
    behar_g = _D["behar_g"]
    gh_g = _D["gh_g"]
    n_gh = gh_g.shape[0]
    gh_ptrs = [gh_g[j].ctypes.data_as(u8p) for j in range(n_gh)]

    tot_cm_c = ctypes.c_double()
    max_cm_c = ctypes.c_double()
    n_seg_c = ctypes.c_int()

    results = []
    for fi in fam_indices:
        g1_p = behar_g[fi].ctypes.data_as(u8p)
        sum_cm = 0.0
        best_cm = 0.0
        n_pairs_hit = 0
        total_segs = 0
        for j in range(n_gh):
            lib.scan_diploid_pair_summary(
                n_snp, chr_off_p, bp_p, cm_p, ld_p, t00_p, t01_p, t10_p, t11_p, lut_p,
                g1_p, gh_ptrs[j],
                0.005, 0.50, 0.5, 4.0, 16.0, 3.0,
                ctypes.byref(tot_cm_c), ctypes.byref(max_cm_c), ctypes.byref(n_seg_c),
            )
            tc = tot_cm_c.value
            if tc > 0.0:
                sum_cm += tc
                n_pairs_hit += 1
                total_segs += n_seg_c.value
                if max_cm_c.value > best_cm:
                    best_cm = max_cm_c.value
        results.append((fi, sum_cm / n_gh, best_cm, n_pairs_hit, total_segs))
    return results


# Worker globals for Pillar 3 ancient x Behar scan
_P3 = {}


def _init_p3_worker(chrom, bp, cm, af_eur, behar_ld, hmm_dir):
    sys.path.insert(0, str(hmm_dir))
    import ibd_hmm
    _P3["grid"] = ibd_hmm.PrecompGrid2State(chrom, bp, cm, af_eur)
    _P3["check_ld"] = ibd_hmm.check_long_ld
    _P3["behar_ld"] = behar_ld


def _scan_p3_ancient(task):
    anc_pos, anc_id, anc_cat, anc_ld = task
    grid = _P3["grid"]
    check_ld = _P3["check_ld"]
    behar_ld = _P3["behar_ld"]
    n_b = behar_ld.shape[0]
    hits = []
    for bi in range(n_b):
        segs, _ = grid.scan_2state(behar_ld[bi], anc_ld, min_cm=5.0, min_llr_report=18.0)
        for s in segs:
            if s["length_cm"] >= 5.0 and s["max_gap_mb"] < 3.0 and check_ld(s["chrom"], s["bp_start"], s["bp_end"]) == "none":
                hits.append((
                    anc_pos, anc_id, anc_cat, bi,
                    s["chrom"], s["bp_start"], s["bp_end"],
                    round(s["cm_start"], 3), round(s["cm_end"], 3), round(s["length_cm"], 3),
                    round(s["llr_ibd"], 3), s["n_called_ld"], round(s["max_gap_mb"], 3),
                ))
    return hits


def compute_tv_llr(g_mod: np.ndarray, a_anc: np.ndarray, af: np.ndarray, tv_mask: np.ndarray, eps: float = 0.015) -> tuple[float, int]:
    ok = tv_mask & (g_mod < 3) & ((a_anc == 0) | (a_anc == 2))
    n = int(ok.sum())
    if n == 0:
        return 0.0, 0
    g = g_mod[ok]; a = a_anc[ok]; p = np.clip(af[ok], 0.005, 0.995)
    q = 1.0 - p
    pa = np.where(a == 2, p, q)
    e0 = (1.0 - eps) * pa + eps * (1.0 - pa)
    p_copy = np.where(g == 0, np.where(a == 0, 1.0 - eps, eps), np.where(g == 2, np.where(a == 2, 1.0 - eps, eps), 0.5))
    e1 = 0.5 * p_copy + 0.5 * e0
    return float(np.sum(np.log(e1 / e0))), n


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--behar-prefix", type=Path, required=True)
    ap.add_argument("--behar-samples", type=Path, required=True)
    ap.add_argument("--hmm-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    args = ap.parse_args()

    t_start = time.time()
    sys.path.insert(0, str(args.hmm_dir))
    import ibd_hmm
    ibd_hmm.get_lib()

    so_dip = WORK / "libdiploid_ibd_hmm.so"
    dip_lib = build_dip_lib(HERE / "diploid_ibd_hmm.c", so_dip)

    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    anno_path = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"
    geno_path = args.aadr_dir / "2M.geno.zst"
    tier1_path = args.cache_dir / "tier1_full.npz"
    tier2_path = args.cache_dir / "tier2_matched.npz"
    sim_path = args.cache_dir / "sim_donors_1kg.npz"
    en_path = args.cache_dir / "erfurt_norwich_50_aut.npz"
    roq_path = args.cache_dir / "roquetes_11_called.npz"

    with np.load(tier1_path, allow_pickle=True) as t1:
        t1_ix = t1["ix"].astype(np.int64)
        t1_chr = t1["chrom"].astype(np.int8)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_cm = t1["cm"].astype(np.float64)
        t1_tv = t1["is_tv"].astype(bool)
        t1_af_eur = np.clip(t1["af_eur"].astype(np.float64), 0.005, 0.995)
        t1_ld = t1["ld_mask"].astype(bool)

    a1_all, a2_all = [], []
    with snp_path.open() as f:
        for line in f:
            p = line.split()
            a1_all.append(p[4]); a2_all.append(p[5])
    n_snp_2m = len(a1_all)
    a1 = np.array(a1_all, dtype="<U1")[t1_ix]
    a2 = np.array(a2_all, dtype="<U1")[t1_ix]

    # Load all 1,774 Behar/Tartu aligned onto 1.15M grid
    sample_meta, b_t1_dst, behar_geno = load_behar_aligned_geno(
        args.behar_prefix, args.behar_samples, t1_chr, t1_bp, a1, a2,
    )

    # Load strictly public GH_272 array
    with np.load(tier2_path, allow_pickle=True) as t2:
        t2_idx = t2["t1_idx"].astype(np.int64)
        gh_geno = t2["gh_geno"].astype(np.uint8)

    # Intersect Behar/Tartu with GH_272 on t1_ld SNPs for Pillar 2 diploid audit
    t2_map = {int(ix): pos for pos, ix in enumerate(t2_idx)}
    ov_b_cols, ov_g_cols, ov_t1 = [], [], []
    for bi, t1i in enumerate(b_t1_dst):
        gi = t2_map.get(int(t1i))
        if gi is not None and t1_ld[t1i]:
            ov_b_cols.append(bi); ov_g_cols.append(gi); ov_t1.append(int(t1i))
    ov_b_cols = np.array(ov_b_cols, dtype=np.int64)
    ov_g_cols = np.array(ov_g_cols, dtype=np.int64)
    ov_t1 = np.array(ov_t1, dtype=np.int64)

    p2_chr = t1_chr[ov_t1]
    p2_bp = t1_bp[ov_t1]
    p2_cm = t1_cm[ov_t1]
    p2_af = np.ascontiguousarray(t1_af_eur[ov_t1], dtype=np.float64)
    n_p2 = len(ov_t1)

    p2_behar = np.ascontiguousarray(behar_geno[:, ov_b_cols], dtype=np.uint8)
    p2_gh = np.ascontiguousarray(gh_geno[:, ov_g_cols], dtype=np.uint8)

    # Build chromosome offsets, transition arrays, long-LD exclusion mask, and Cotterman ratio LUT
    chr_off = np.zeros(23, dtype=np.int32)
    pos = 0
    for c in range(1, 23):
        idx = np.where(p2_chr == c)[0]
        if idx.size > 0:
            assert int(idx[0]) == pos and int(idx[-1]) == pos + idx.size - 1
        chr_off[c - 1] = pos
        pos += idx.size
    chr_off[22] = n_p2
    ld_excl = np.zeros(n_p2, dtype=np.uint8)
    for c, lo, hi in LONG_LD_REGIONS:
        ld_excl |= ((p2_chr == c) & (p2_bp >= lo) & (p2_bp <= hi)).astype(np.uint8)

    t00 = np.ones(n_p2, dtype=np.float64); t01 = np.zeros(n_p2, dtype=np.float64)
    t10 = np.zeros(n_p2, dtype=np.float64); t11 = np.ones(n_p2, dtype=np.float64)
    r_enter, r_exit = 0.06, 12.5
    for c in range(22):
        off, end = int(chr_off[c]), int(chr_off[c + 1])
        if end - off <= 1:
            continue
        d = np.maximum(0.0, (p2_cm[off + 1:end] - p2_cm[off:end - 1]) / 100.0)
        x01 = 1.0 - np.exp(-r_enter * d)
        x10 = 1.0 - np.exp(-r_exit * d)
        t01[off + 1:end] = x01; t00[off + 1:end] = 1.0 - x01
        t10[off + 1:end] = x10; t11[off + 1:end] = 1.0 - x10

    ratio_lut = np.empty(9 * n_p2, dtype=np.float64)
    dip_lib.precompute_dip_ratios(
        n_p2, p2_af.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        0.015, ratio_lut.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )

    print(f"=== Pillar 2: Scanning {p2_behar.shape[0]} Behar/Tartu x {p2_gh.shape[0]} GH_272 ({p2_behar.shape[0]*p2_gh.shape[0]:,} diploid pairs) on {n_p2:,} LD SNPs ===")
    t_p2 = time.time()
    n_fam = p2_behar.shape[0]
    chunks = [list(range(i, min(n_fam, i + 32))) for i in range(0, n_fam, 32)]
    p2_res = {}
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_dip_worker,
        initargs=(so_dip, n_p2, chr_off, p2_bp, p2_cm, ld_excl, t00, t01, t10, t11, ratio_lut, p2_behar, p2_gh),
    ) as ex:
        for chunk_out in ex.map(_run_dip_chunk, chunks):
            for fi, mean_cm, max_cm, n_hit, n_seg in chunk_out:
                p2_res[fi] = (mean_cm, max_cm, n_hit, n_seg)
    print(f"Pillar 2 finished in {time.time()-t_p2:.1f}s")

    # Classify audit flags (Sephardic/Italian Jews naturally share ~10-25 cM/AJ; flag extreme >=35 cM/AJ separately)
    audit_rows = []
    flagged_set = set()
    grc_indices = []
    for m in sample_meta:
        fi = m["fam_idx"]
        mean_cm, max_cm, n_hit, n_seg = p2_res[fi]
        fp, bg = m["fine_pop"], m["broad_group"]
        if bg == "Unlabeled_Tartu_GRC_Batch" or m["orig_id"].startswith("GRC"):
            flag = "unlabeled_grc_batch"
            flagged_set.add(fi)
            grc_indices.append(fi)
        elif fp == "FranceJewF":
            flag = "ashkenazi_french_cohort"
        elif bg == "Ashkenazi_Jewish":
            flag = "ashkenazi_reference"
        elif bg in NON_AJ_DISTANT_JEW_GROUPS and mean_cm >= 10.0:
            flag = "non_aj_jew_admixed_ge10cM"
            flagged_set.add(fi)
        elif bg == "Sephardic_Italian_Jewish" and mean_cm >= 35.0:
            flag = "sephardic_italian_aj_range_ge35cM"
            flagged_set.add(fi)
        elif bg not in NON_AJ_JEW_GROUPS and bg not in ("Ashkenazi_Jewish", "Ashkenazi_French_Jewish") and mean_cm >= 2.0:
            flag = "nonjew_aj_admixed_ge2cM"
            flagged_set.add(fi)
        else:
            flag = "clean"
        audit_rows.append(dict(
            orig_id=m["orig_id"], vcf_id=m["vcf_id"], source=m["source"],
            broad_group=bg, fine_pop=fp,
            mean_cm_per_aj=f"{mean_cm:.4f}", max_cm_aj=f"{max_cm:.2f}",
            n_aj_ge4cm=n_hit, frac_aj_ge4cm=f"{n_hit/p2_gh.shape[0]:.4f}",
            total_segs_ge4cm=n_seg, audit_flag=flag,
        ))
    audit_rows.sort(key=lambda r: (-float(r["mean_cm_per_aj"]), r["orig_id"]))
    with (OUT / "behar_aj_ibd_audit.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    flagged_rows = [
        r for r in audit_rows
        if r["audit_flag"] in ("non_aj_jew_admixed_ge10cM", "sephardic_italian_aj_range_ge35cM", "nonjew_aj_admixed_ge2cM", "ashkenazi_french_cohort")
    ]
    with (OUT / "behar_flagged_outliers.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(flagged_rows)

    # Classify the 43 unlabeled GRC12118082-129 plate IDs directly by diploid IBD against all labeled Behar/Tartu samples!
    labeled_idx = [m["fam_idx"] for m in sample_meta if m["fam_idx"] not in set(grc_indices)]
    pop_to_labeled = collections.defaultdict(list)
    for li in labeled_idx:
        fp = sample_meta[li]["fine_pop"]
        if fp not in ("Tartu_unlabeled_a39", "unknown"):
            pop_to_labeled[fp].append(li)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int32)
    dp = ctypes.POINTER(ctypes.c_double)
    chr_off_p = chr_off.ctypes.data_as(i32p)
    bp_p = p2_bp.ctypes.data_as(i32p)
    cm_p = p2_cm.ctypes.data_as(dp)
    ld_p = ld_excl.ctypes.data_as(u8p)
    t00_p = t00.ctypes.data_as(dp); t01_p = t01.ctypes.data_as(dp)
    t10_p = t10.ctypes.data_as(dp); t11_p = t11.ctypes.data_as(dp)
    lut_p = ratio_lut.ctypes.data_as(dp)
    behar_ptrs = [p2_behar[k].ctypes.data_as(u8p) for k in range(n_fam)]
    tot_c, max_c, nseg_c = ctypes.c_double(), ctypes.c_double(), ctypes.c_int()

    grc_rows = []
    for fi in grc_indices:
        g1_p = behar_ptrs[fi]
        pop_sum = collections.defaultdict(float)
        pop_cnt = collections.Counter()
        best_ind = ("none", "none", 0.0)
        for li in labeled_idx:
            dip_lib.scan_diploid_pair_summary(
                n_p2, chr_off_p, bp_p, cm_p, ld_p, t00_p, t01_p, t10_p, t11_p, lut_p,
                g1_p, behar_ptrs[li],
                0.005, 0.50, 0.5, 4.0, 16.0, 3.0,
                ctypes.byref(tot_c), ctypes.byref(max_c), ctypes.byref(nseg_c),
            )
            tc = tot_c.value
            fp = sample_meta[li]["fine_pop"]
            pop_sum[fp] += tc
            pop_cnt[fp] += 1
            if tc > best_ind[2]:
                best_ind = (sample_meta[li]["orig_id"], fp, tc)
        pop_means = sorted(
            [(pop_sum[fp] / cnt, pop_sum[fp], fp, cnt) for fp, cnt in pop_cnt.items() if cnt >= 2],
            reverse=True,
        )
        mean_cm, max_cm, n_hit, _ = p2_res[fi]
        grc_rows.append(dict(
            orig_id=sample_meta[fi]["orig_id"],
            mean_cm_per_aj=f"{mean_cm:.3f}", max_cm_aj=f"{max_cm:.2f}", n_aj_ge4cm=n_hit,
            top1_ibd_pop=pop_means[0][2], top1_mean_cm=f"{pop_means[0][0]:.2f}", top1_sum_cm=f"{pop_means[0][1]:.1f}",
            top2_ibd_pop=pop_means[1][2], top2_mean_cm=f"{pop_means[1][0]:.2f}",
            top_partner_id=best_ind[0], top_partner_pop=best_ind[1], top_partner_cm=f"{best_ind[2]:.1f}",
        ))
    grc_rows.sort(key=lambda r: -float(r["mean_cm_per_aj"]))
    with (OUT / "behar_grc_classification.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(grc_rows)

    # === PILLAR 3: Pan-Diaspora Medieval Jewish (50) + Top Blind Pillar 1 Med Anchors x 1,774 Behar/Tartu ===
    # Project Behar onto t1_ld SNPs (100% aligned to AADR 2M)
    p3_mask = t1_ld[b_t1_dst]
    p3_t1_idx = b_t1_dst[p3_mask]
    p3_chr = t1_chr[p3_t1_idx]
    p3_bp = t1_bp[p3_t1_idx]
    p3_cm = t1_cm[p3_t1_idx]
    p3_tv = t1_tv[p3_t1_idx]
    p3_af = t1_af_eur[p3_t1_idx]
    behar_p3_ld = np.ascontiguousarray(behar_geno[:, p3_mask], dtype=np.uint8)

    # Load 50 medieval Jewish burials + top Pillar 1 anchors (incl. R80.SG if in top anchors)
    p3_anc_meta = []
    p3_anc_u_list = []   # on full Behar overlap (b_t1_dst) for unpruned raw IBS0
    p3_anc_ld_list = []  # on p3_t1_idx
    seen_e = set()
    with np.load(en_path, allow_pickle=True) as en:
        en_ids = [str(x) for x in en["genetic_id"]]
        en_site = [str(x) for x in en["site"]]
        en_grp = [str(x) for x in en["group"]]
        en_g = en["aut_geno"].astype(np.uint8)
        en_called = (en_g != 3).sum(axis=1)
        for i in np.argsort(-en_called):
            base = en_ids[i].split(".")[0]
            if base in seen_e:
                continue
            seen_e.add(base)
            p3_anc_meta.append(dict(anc_id=en_ids[i], anc_cat=en_site[i], anc_group=en_grp[i]))
            p3_anc_u_list.append(en_g[i, b_t1_dst])
            p3_anc_ld_list.append(en_g[i, p3_t1_idx])
    with np.load(roq_path, allow_pickle=True) as rq:
        rq_ids = [str(x) for x in rq["individuals"]]
        rq_g = rq["merged_geno"].astype(np.uint8)
        for i, rid in enumerate(rq_ids):
            p3_anc_meta.append(dict(anc_id=rid, anc_cat="Tarrega", anc_group="Spain_Tarrega_1348_Jewish"))
            p3_anc_u_list.append(rq_g[i, b_t1_dst])
            p3_anc_ld_list.append(rq_g[i, p3_t1_idx])

    # Load top blind Mediterranean anchors from Pillar 1
    top_anc_ids = []
    top_path = OUT / "pillar1_top_anchors.tsv"
    if top_path.is_file():
        with top_path.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                top_anc_ids.append(r["anc_id"].strip())
    if top_anc_ids:
        ind_to_idx = {line.split()[0]: idx for idx, line in enumerate(ind_path.open()) if line.strip()}
        wanted = {ind_to_idx[aid]: aid for aid in top_anc_ids if aid in ind_to_idx}
        n_ind_total = len(ind_to_idx)
        proc = subprocess.Popen(["zstd", "-dc", str(geno_path)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
        hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
        rlen_2m = (int(hdr[2]) + 3) // 4
        unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)
        extracted = {}
        for i in range(n_ind_total):
            buf = proc.stdout.read(rlen_2m)
            if i in wanted:
                b = np.frombuffer(buf, dtype=np.uint8)
                unpack_buf[0::4] = (b >> 6) & 3
                unpack_buf[1::4] = (b >> 4) & 3
                unpack_buf[2::4] = (b >> 2) & 3
                unpack_buf[3::4] = b & 3
                extracted[wanted[i]] = unpack_buf[t1_ix].copy()
        proc.stdout.close()
        proc.wait()
        for aid in top_anc_ids:
            if aid in extracted:
                p3_anc_meta.append(dict(anc_id=aid, anc_cat="Ancient_Med_Blind", anc_group="Blind_Pillar1_Anchor"))
                p3_anc_u_list.append(extracted[aid][b_t1_dst])
                p3_anc_ld_list.append(extracted[aid][p3_t1_idx])

    p3_tasks = [
        (pos, m["anc_id"], m["anc_cat"], np.ascontiguousarray(p3_anc_ld_list[pos], dtype=np.uint8))
        for pos, m in enumerate(p3_anc_meta)
    ]
    print(f"=== Pillar 3: Scanning {len(p3_tasks)} ancient anchors x {behar_p3_ld.shape[0]} Behar/Tartu ({len(p3_tasks)*behar_p3_ld.shape[0]:,} pairs) on {len(p3_chr):,} LD SNPs ===")
    t_p3 = time.time()
    p3_raw_hits = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_p3_worker,
        initargs=(p3_chr, p3_bp, p3_cm, p3_af, behar_p3_ld, args.hmm_dir),
    ) as ex:
        for hits in ex.map(_scan_p3_ancient, p3_tasks):
            p3_raw_hits.extend(hits)
    print(f"Pillar 3 HMM scan finished in {time.time()-t_p3:.1f}s: {len(p3_raw_hits):,} hits >= 5 cM, LLR >= 20")

    b_chr_u = t1_chr[b_t1_dst]
    b_bp_u = t1_bp[b_t1_dst]

    # Verify transversions + unpruned raw IBS0 on every hit and classify clean vs outlier-flagged
    audit_by_oid = {r["orig_id"]: r for r in audit_rows}
    bridge_rows = []
    branch_counts = collections.defaultdict(lambda: dict(n_samples=0, clean_hits=0, clean_tv_hits=0, max_llr=0.0))
    for m in sample_meta:
        ar = audit_by_oid[m["orig_id"]]
        if ar["audit_flag"] in ("clean", "ashkenazi_reference", "ashkenazi_french_cohort"):
            branch_counts[(m["broad_group"], m["fine_pop"])]["n_samples"] += 1

    for h in p3_raw_hits:
        anc_pos, anc_id, anc_cat, bi, c, b0, b1, cm0, cm1, lcm, llr, n_ld, mgap = h
        sm = sample_meta[bi]
        ar = audit_by_oid[sm["orig_id"]]
        in_ld = (p3_chr == c) & (p3_bp >= b0) & (p3_bp <= b1)
        in_u = (b_chr_u == c) & (b_bp_u >= b0) & (b_bp_u <= b1)
        tv_llr, n_tv = compute_tv_llr(behar_p3_ld[bi, in_ld], p3_anc_ld_list[anc_pos][in_ld], p3_af[in_ld], p3_tv[in_ld])
        g_u = behar_geno[bi, in_u]
        a_u = p3_anc_u_list[anc_pos][in_u]
        hom_both = ((g_u == 0) | (g_u == 2)) & ((a_u == 0) | (a_u == 2))
        n_hom = int(hom_both.sum())
        n_ibs0 = int((((g_u == 0) & (a_u == 2)) | ((g_u == 2) & (a_u == 0))).sum())
        ibs0_r = n_ibs0 / max(1, n_hom)
        # For pseudo-haploid ancient vs diploid modern IBD1, expected hom-discordance is ~0.12-0.16 (half of ~0.28 background),
        # whereas genuine diploid-diploid IBD1 has ~0.00-0.03; require TV_LLR >= 3.0 and pseudo-haploid IBS0 <= 0.17.
        is_clean = ar["audit_flag"] in ("clean", "ashkenazi_reference", "ashkenazi_french_cohort")
        tv_pass = (tv_llr >= 3.0 and ibs0_r <= 0.17)
        if is_clean and anc_cat != "Ancient_Med_Blind":
            bc = branch_counts[(sm["broad_group"], sm["fine_pop"])]
            bc["clean_hits"] += 1
            if tv_pass:
                bc["clean_tv_hits"] += 1
            if llr > bc["max_llr"]:
                bc["max_llr"] = llr
        # Keep non-Ashkenazi diaspora + Ancient_Med_Blind hits + out-of-region controls + top Ashkenazi examples
        if sm["broad_group"] in NON_AJ_JEW_GROUPS or anc_cat == "Ancient_Med_Blind" or sm["fine_pop"] in STRICT_NEG_POPS or (sm["broad_group"] in ("Ashkenazi_Jewish", "Ashkenazi_French_Jewish") and llr >= 28.0):
            bridge_rows.append(dict(
                anc_id=anc_id, anc_cat=anc_cat, modern_id=sm["orig_id"],
                broad_group=sm["broad_group"], fine_pop=sm["fine_pop"],
                modern_mean_cm_aj=ar["mean_cm_per_aj"], audit_flag=ar["audit_flag"],
                chrom=c, bp_start=b0, bp_end=b1, length_cm=lcm, llr_eur=llr,
                tv_llr=round(tv_llr, 2), n_tv=n_tv, raw_ibs0_n=n_ibs0, raw_hom_n=n_hom,
                raw_ibs0_rate=f"{ibs0_r:.5f}", tv_ibs0_pass=int(tv_pass),
            ))
    bridge_rows.sort(key=lambda r: (-int(r["audit_flag"] in ("clean", "ashkenazi_reference", "ashkenazi_french_cohort")), -r["llr_eur"]))
    with (OUT / "pillar3_diaspora_bridges.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bridge_rows[0].keys()) if bridge_rows else ["anc_id"], delimiter="\t")
        w.writeheader()
        w.writerows(bridge_rows)

    # Branch-level summary for 50 medieval Jewish burials x clean Behar/Tartu populations
    n_med_jew = sum(1 for m in p3_anc_meta if m["anc_cat"] != "Ancient_Med_Blind")
    branch_rows = []
    for (bg, fp), d in sorted(branch_counts.items()):
        if d["n_samples"] == 0:
            continue
        n_pairs = n_med_jew * d["n_samples"]
        branch_rows.append(dict(
            broad_group=bg, fine_pop=fp, clean_n=d["n_samples"], med_jew_pairs=n_pairs,
            clean_hits_ge20=d["clean_hits"], rate_per_1k=f"{1000.0*d['clean_hits']/n_pairs:.3f}",
            clean_tv_ibs0_hits=d["clean_tv_hits"], tv_rate_per_1k=f"{1000.0*d['clean_tv_hits']/n_pairs:.3f}",
            max_llr=f"{d['max_llr']:.2f}",
        ))
    branch_rows.sort(key=lambda r: (-float(r["tv_rate_per_1k"]), -int(r["clean_tv_ibs0_hits"])))
    with (OUT / "pillar3_branch_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(branch_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(branch_rows)

    # Full public input provenance manifest for Track 1
    manifest = [
        ("v66.p1_2M_compatibility.aadr.patch.PUB.snp", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", snp_path),
        ("v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", ind_path),
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", anno_path),
        ("2M.geno.zst", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", geno_path),
        ("tier1_full.npz (public SNP grid, ld_mask, af_eur only)", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", tier1_path),
        ("tier2_matched.npz (public gh_geno, ld_mask, af_aj only)", "Gladstein-Hammer public Ashkenazi panel (n=272)", tier2_path),
        ("sim_donors_1kg.npz", "1000 Genomes Phase 3 CEU/TSI public donors (n=100)", sim_path),
        ("erfurt_norwich_50_aut.npz", "Erfurt PRJEB53475/PRJEB106907 & Norwich PRJEB55223 public extract", en_path),
        ("roquetes_11_called.npz", "Tàrrega 1348 CE PRJEB107193 (Pallarés-Viña et al. 2026)", roq_path),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.bed", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".bed")),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.bim", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".bim")),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.fam", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".fam")),
        ("khazar3_public_samples.tsv", "Behar et al. 2010 GSE21478 / Tartu public sample map", args.behar_samples),
    ]
    with (OUT / "inputs.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["source", "accession", "size_bytes", "sha256"], delimiter="\t")
        w.writeheader()
        for label, acc, path in manifest:
            sz, dig = sha256_file(path)
            w.writerow(dict(source=label, accession=acc, size_bytes=sz, sha256=dig))

    print(f"Pillars 2 & 3 complete in {time.time()-t_start:.1f}s: {len(audit_rows)} Behar audited, {len(grc_rows)} GRC classified, {len(bridge_rows)} bridge records.")


if __name__ == "__main__":
    main()
