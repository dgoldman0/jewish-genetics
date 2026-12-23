#!/usr/bin/env python3
"""
Stage 2 of Study 5 (runs on geekom):
  Part 2A: Exact unphased diploid Cotterman (IBD0/IBD1) HMM across all 38 imputed medieval Jewish
           genomes (6 Norwich + 7 Tàrrega + 25 Erfurt) x 272 public Gladstein-Hammer living
           Ashkenazi controls (134,042 LD SNPs in tier2_matched.npz, strictly public gh_geno only!).
           Tests per-stratum modern AJ sharing AND exact segment/control-level overlap between
           ROQ7 (inside vs outside ROQ7xI14852 IBD1, plus ROQ7_H_pat vs ROQ7_H_mat) and I14852.
  Part 2B: Behar et al. (2013) global Jewish diaspora outgroup-f3 and f4 profile (154,998 SNPs,
           Yoruba outgroup) across all 6 medieval Jewish strata including clean damage-masked Norwich.
"""
from __future__ import annotations

import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
SHARED = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(HOME / "jewish-genetics/shared_public")))
DERIVED_NOR = SHARED / "derived_calls" / "norwich_prjeb55223"
H5_38_DIR = WORK / "ancibd_h5_38" if (WORK / "ancibd_h5_38").exists() else (DERIVED_NOR / "ancibd_h5_38")
NOR_CLEAN_2M_NPZ = WORK / "norwich6_clean_2m.npz" if (WORK / "norwich6_clean_2m.npz").exists() else (DERIVED_NOR / "norwich6_clean_2m.npz")
STUDY1_DIR = HERE.parent / "01_within_cohort_standing"
STUDY3_DIR = HERE.parent / "03_diploid_imputation_ancibd"
STUDY3_WORK = STUDY3_DIR / "work"
STUDY3_OUT = STUDY3_DIR / "outputs"

AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED / "aadr_cache")))
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"
TIER2_NPZ = AADR_CACHE / "tier2_matched.npz"
ROQ_NPZ = AADR_CACHE / "roquetes_11_called.npz"
EN_NPZ = AADR_CACHE / "erfurt_norwich_50_aut.npz"

sys.path.insert(0, str(STUDY1_DIR))
sys.path.insert(0, str(STUDY3_DIR))
import run_analysis as s1
import stage4c_uhmm_pedigree_and_full_deconv as s4c


# --- Fast exact 2-state diploid (IBD0 vs IBD1) Cotterman Forward-Backward HMM for medieval x modern AJ ---
def diploid_ibd01_ll(g1: np.ndarray, g2: np.ndarray, f: np.ndarray, eps: float = 0.008) -> tuple[np.ndarray, np.ndarray]:
    """Exact Cotterman log-likelihoods (ll0, ll1) for two diploid genotypes in {0,1,2} (3=miss) at allele freq f (alt=1 freq).
    Note: g counts allele1 (2=hom_ref/a1, 0=hom_alt/a2); symmetric in f <-> 1-f as long as p = P(allele counted by g)!"""
    p = np.clip(f, 0.01, 0.99)
    q = 1.0 - p
    # Precompute 3x3 exact Cotterman genotype-pair probabilities P(g1, g2 | IBD0) and P(g1, g2 | IBD1)
    # With genotyping error floor eps mixed with IBD0 (prevents single-SNP genotyping errors from shattering tracts!)
    valid = (g1 < 3) & (g2 < 3)
    idx = np.where(valid, g1 * 3 + g2, 0)

    # P(g1 | p): [q^2, 2pq, p^2]
    pg = np.stack([q * q, 2.0 * p * q, p * p], axis=1)  # (N, 3)
    # IBD0: P(g1)*P(g2)
    p0 = (pg[:, :, None] * pg[:, None, :]).reshape(-1, 9)
    # IBD1: exact Cotterman conditional P(g1, g2 | k1=1):
    # (0,0): q^3; (0,1): p q^2; (0,2): 0
    # (1,0): p q^2; (1,1): p q (p+q) = p q; (1,2): p^2 q
    # (2,0): 0; (2,1): p^2 q; (2,2): p^3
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

    n = len(g1)
    rows = np.arange(n)
    l0 = np.where(valid, np.log(np.maximum(p0[rows, idx], 1e-12)), 0.0)
    l1 = np.where(valid, np.log(np.maximum(p1_err[rows, idx], 1e-12)), 0.0)
    return l0, l1


def fb_2state_tracts(l0: np.ndarray, l1: np.ndarray, cm: np.ndarray, pos: np.ndarray,
                     r_in: float = 0.005, r_out: float = 0.08, pi1: float = 0.02, min_cm: float = 6.0):
    """Exact 2-state log-space Forward-Backward along one chromosome (cm in cM) returning tracts >= min_cm."""
    n = len(l0)
    if n < 20:
        return []
    d_cm = np.maximum(1e-5, np.diff(cm))
    # Transition probs per cM step: P(0->1) = 1 - exp(-r_in * d_cm), P(1->0) = 1 - exp(-r_out * d_cm)
    t01 = np.clip(1.0 - np.exp(-r_in * d_cm), 1e-12, 0.49)
    t10 = np.clip(1.0 - np.exp(-r_out * d_cm), 1e-12, 0.49)
    lt00 = np.log(1.0 - t01); lt01 = np.log(t01)
    lt10 = np.log(t10);       lt11 = np.log(1.0 - t10)

    # Forward pass (2 states in log space)
    a0 = np.empty(n, dtype=np.float64)
    a1 = np.empty(n, dtype=np.float64)
    a0[0] = np.log(1.0 - pi1) + l0[0]
    a1[0] = np.log(pi1) + l1[0]
    for i in range(1, n):
        # logsumexp inline
        x0, x1 = a0[i - 1] + lt00[i - 1], a1[i - 1] + lt10[i - 1]
        m = x0 if x0 > x1 else x1
        a0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m)) + l0[i]
        y0, y1 = a0[i - 1] + lt01[i - 1], a1[i - 1] + lt11[i - 1]
        m2 = y0 if y0 > y1 else y1
        a1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2)) + l1[i]
        # Rescale to prevent drift
        sc = a0[i] if a0[i] > a1[i] else a1[i]
        a0[i] -= sc; a1[i] -= sc

    # Backward pass
    b0 = np.zeros(n, dtype=np.float64)
    b1 = np.zeros(n, dtype=np.float64)
    for i in range(n - 2, -1, -1):
        v0 = l0[i + 1] + b0[i + 1]
        v1 = l1[i + 1] + b1[i + 1]
        x0, x1 = lt00[i] + v0, lt01[i] + v1
        m = x0 if x0 > x1 else x1
        b0[i] = m + np.log(np.exp(x0 - m) + np.exp(x1 - m))
        y0, y1 = lt10[i] + v0, lt11[i] + v1
        m2 = y0 if y0 > y1 else y1
        b1[i] = m2 + np.log(np.exp(y0 - m2) + np.exp(y1 - m2))
        sc = b0[i] if b0[i] > b1[i] else b1[i]
        b0[i] -= sc; b1[i] -= sc

    # Posterior P(IBD1)
    p0_log = a0 + b0
    p1_log = a1 + b1
    mx = np.maximum(p0_log, p1_log)
    p1 = np.exp(p1_log - mx) / (np.exp(p0_log - mx) + np.exp(p1_log - mx))

    # Extract contiguous tracts with P(IBD1) >= 0.80 & length >= min_cm
    above = p1 >= 0.80
    tracts = []
    i = 0
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            L = float(cm[j] - cm[i])
            if L >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), L))
            i = j + 1
        else:
            i += 1
    return tracts


# Global worker state for fast multiprocessing across 38 medieval samples!
_G_GH = None
_G_AF = None
_G_CHR_SLICES = None


def _init_worker(gh_ld, af_ld, chr_slices):
    global _G_GH, _G_AF, _G_CHR_SLICES
    _G_GH = gh_ld
    _G_AF = af_ld
    _G_CHR_SLICES = chr_slices


def _score_one_medieval(args: tuple) -> tuple[str, list[tuple]]:
    sid, g_med = args
    segs = []
    n_aj = _G_GH.shape[0]
    for ch, (sl, cm_c, bp_c) in _G_CHR_SLICES.items():
        g1 = g_med[sl]
        af_c = _G_AF[sl]
        # Pre-check called fraction on chr
        if (g1 < 3).sum() < 50:
            continue
        gh_c = _G_GH[:, sl]
        for j in range(n_aj):
            l0, l1 = diploid_ibd01_ll(g1, gh_c[j], af_c, eps=0.008)
            trs = fb_2state_tracts(l0, l1, cm_c, bp_c, r_in=0.004, r_out=0.08, pi1=0.015, min_cm=6.0)
            for s_cm, e_cm, s_bp, e_bp, L in trs:
                segs.append((sid, j, ch, round(s_cm, 2), round(e_cm, 2), s_bp, e_bp, round(L, 2)))
    return sid, segs


def run_part2a_imputed38_aj272():
    print("=== PART 2A: Imputed Diploid 38 Medieval Genomes x 272 Living Ashkenazi Controls ===", flush=True)
    t0 = time.time()
    # Load STRICTLY PUBLIC arrays only from tier2_matched.npz!
    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        t1_idx = t2["t1_idx"].astype(np.int64)
        ch2 = t2["chrom"].astype(int)
        bp2 = t2["bp37"].astype(int)
        cm2 = t2["cm"].astype(np.float64)
        af_aj = t2["af_aj"].astype(np.float64)
        ld_mask = t2["ld_mask"].astype(bool)
        gh_geno = t2["gh_geno"].astype(np.uint8)  # (272, 232939), 2=hom_a1, 1=het, 0=hom_a2, 3=miss

    # Load AADR 2M alleles to align HDF5 REF/ALT -> AADR a1/a2 exactly!
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        ch1 = t1["chrom"].astype(int)
        bp1 = t1["bp37"].astype(int)
    aadr_a1, aadr_a2 = s1.load_aadr_2m_alleles(SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp", ch1, bp1)
    a1_t2 = aadr_a1[t1_idx]
    a2_t2 = aadr_a2[t1_idx]

    # Map HDF5 38 imputed diploid genotypes (GP >= 0.90) onto LD-masked tier2 SNPs!
    ld_idx = np.where(ld_mask)[0]
    n_ld = len(ld_idx)
    gh_ld = np.ascontiguousarray(gh_geno[:, ld_idx])
    ch_ld = ch2[ld_idx]; bp_ld = bp2[ld_idx]; cm_ld = cm2[ld_idx]
    a1_ld = a1_t2[ld_idx]; a2_ld = a2_t2[ld_idx]
    # Empirical freq of allele counted by gh_geno (g/2 mean across 272 AJ controls!)
    v_gh = gh_ld < 3
    p_aj_emp = np.where(v_gh, gh_ld * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_gh.sum(axis=0))

    with h5py.File(str(H5_38_DIR / "ch22.h5"), "r") as f22:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f22["samples"][:]]
    ns = len(samples)
    med_geno_ld = np.full((ns, n_ld), 3, dtype=np.uint8)

    matched_tot = 0
    for ch in range(1, 23):
        m_c = np.where(ch_ld == ch)[0]
        bp_map = {int(bp_ld[k]): k for k in m_c}
        with h5py.File(str(H5_38_DIR / f"ch{ch}.h5"), "r") as hf:
            h_pos = hf["variants/POS"][:]
            h_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/REF"][:]])
            h_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/ALT"][:]])
            h_gp = hf["calldata/GP"][:]  # (n_var, 38, 3) -> P(0/0=hom_ref), P(0/1), P(1/1=hom_alt)
        for vi, p_bp in enumerate(h_pos):
            k = bp_map.get(int(p_bp))
            if k is None:
                continue
            r_b, al_b = h_ref[vi], h_alt[vi]
            a1, a2 = a1_ld[k], a2_ld[k]
            gp_v = h_gp[vi]  # (38, 3)
            mg = gp_v.max(axis=1)
            gt_alt_cnt = gp_v.argmax(axis=1).astype(np.uint8)  # 0=hom_ref, 1=het, 2=hom_alt
            if r_b == a1 and al_b == a2:
                # AADR g counts a1 (= REF), so g = 2 - gt_alt_cnt
                g_al = 2 - gt_alt_cnt
            elif r_b == a2 and al_b == a1:
                # AADR g counts a1 (= ALT), so g = gt_alt_cnt
                g_al = gt_alt_cnt
            else:
                continue
            g_al = np.where(mg >= 0.90, g_al, 3).astype(np.uint8)
            med_geno_ld[:, k] = g_al
            matched_tot += 1

    # Hard allele-orientation gate: check correlation across all 25 Erfurt individuals (~50 haplotypes) vs 272-AJ!
    erf_mask = np.array([s.startswith("I1") for s in samples])
    sub_erf = med_geno_ld[erf_mask]
    v_erf = sub_erf < 3
    p_erf = np.where(v_erf, sub_erf * 0.5, 0.0).sum(axis=0) / np.maximum(1, v_erf.sum(axis=0))
    ok = (v_erf.sum(axis=0) >= 15) & np.isfinite(p_aj_emp)
    r_al = float(np.corrcoef(p_erf[ok], p_aj_emp[ok])[0, 1])
    print(f"Aligned {matched_tot:,}/{n_ld:,} LD SNPs onto {ns} imputed diploid genomes (Erfurt n={int(erf_mask.sum())} vs 272-AJ allele freq r={r_al:.6f}).", flush=True)
    assert r_al > 0.96, f"Allele alignment gate failed: r={r_al}"

    # Verify per-chr slices for worker pool
    chr_slices = {}
    for ch in range(1, 23):
        sl = np.where(ch_ld == ch)[0]
        chr_slices[ch] = (sl, cm_ld[sl], bp_ld[sl])

    print(f"Running exact diploid Cotterman IBD HMM across 38 medieval x 272 AJ controls ({38*272:,} pairs) on 12 cores...", flush=True)
    jobs = [(samples[i], med_geno_ld[i]) for i in range(ns)]
    all_segs = []
    with ProcessPoolExecutor(max_workers=12, initializer=_init_worker, initargs=(gh_ld, p_aj_emp, chr_slices)) as ex:
        for sid, segs in ex.map(_score_one_medieval, jobs):
            all_segs.extend(segs)

    df_seg = pd.DataFrame(all_segs, columns=["sample_id", "aj_idx", "ch", "start_cm", "end_cm", "start_bp", "end_bp", "length_cm"])
    df_seg.to_csv(WORK / "imputed38_aj272_segments.tsv", sep="\t", index=False)
    print(f"Called {len(df_seg):,} diploid IBD segments (>=6 cM) in {time.time()-t0:.1f}s.", flush=True)

    # Cohort / stratum map
    s3_p = pd.read_csv(STUDY3_OUT / "ancibd_pair_summary.tsv", sep="\t")
    c3 = {}
    for _, r in s3_p.iterrows():
        c3[r["iid1"]] = r["cohort1"]; c3[r["iid2"]] = r["cohort2"]
    def get_st(s):
        if s in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if s in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if s == "ROQ1": return "Tarrega_ROQ1"
        if s == "I14852.AG.TW": return "Erfurt_I14852"
        if s == "I14852.AG": return "Erfurt_I14852_rep"
        if s in ("SB604.SG", "SB605.SG", "SB676.SG"): return "Norwich_highcov"
        if s.startswith("SB"): return "Norwich_sisters"
        return "Erfurt_ME_core" if c3.get(s) == "Erfurt_ME" else "Erfurt_EU"

    # Per-individual summary table
    sum_rows = []
    for i, s in enumerate(samples):
        sub = df_seg[df_seg["sample_id"] == s]
        s8 = sub[sub["length_cm"] >= 8.0]
        s10 = sub[sub["length_cm"] >= 10.0]
        s12 = sub[sub["length_cm"] >= 12.0]
        s15 = sub[sub["length_cm"] >= 15.0]
        sum_rows.append({
            "sample_id": s, "stratum": get_st(s),
            "n_ld_called": int((med_geno_ld[i] < 3).sum()),
            "n_seg_ge6": len(sub), "cm_per_aj_ge6": round(float(sub["length_cm"].sum()) / 272.0, 3),
            "n_seg_ge8": len(s8), "cm_per_aj_ge8": round(float(s8["length_cm"].sum()) / 272.0, 3),
            "n_aj_matched_ge8": int(s8["aj_idx"].nunique()),
            "n_seg_ge10": len(s10), "n_seg_ge12": len(s12), "n_seg_ge15": len(s15),
            "max_seg_cm": round(float(sub["length_cm"].max()), 2) if len(sub) else 0.0,
        })
    df_sum = pd.DataFrame(sum_rows).sort_values(["stratum", "cm_per_aj_ge8"], ascending=[True, False])
    df_sum.to_csv(OUT / "imputed38_aj272_ibd_summary.tsv", sep="\t", index=False)
    print("\n--- Imputed Diploid Modern 272-AJ IBD Summary by Stratum (mean cm_per_aj >= 8 cM) ---")
    print(df_sum.groupby("stratum")[["cm_per_aj_ge6", "cm_per_aj_ge8", "n_aj_matched_ge8", "n_seg_ge12", "n_seg_ge15"]].mean().round(2).to_string())
    print("\n--- Key Individual Standings (ROQ*, I14852*, SB*) ---")
    print(df_sum[df_sum["sample_id"].str.match(r"^(ROQ|I14852|SB)")].to_string(index=False))

    # --- EXACT SEGMENT-LEVEL & CONTROL-LEVEL OVERLAP: ROQ7 vs I14852 (inside vs outside 1,183 cM IBD1!) ---
    vt = pd.read_csv(STUDY3_OUT / "roq7_i14852_verified_tracts.tsv", sep="\t")
    def in_r7_i52_frac(ch, s, e):
        sub = vt[vt["ch"] == ch]
        ov = 0.0
        for _, r in sub.iterrows():
            lo = max(s, float(r["start_cm"])); hi = min(e, float(r["end_cm"]))
            if hi > lo:
                ov += hi - lo
        return ov / max(1e-6, e - s)

    s_r7 = df_seg[(df_seg["sample_id"] == "ROQ7") & (df_seg["length_cm"] >= 8.0)].copy()
    s_52 = df_seg[(df_seg["sample_id"] == "I14852.AG.TW") & (df_seg["length_cm"] >= 8.0)].copy()
    s_r7["in_ibd1"] = [in_r7_i52_frac(int(r["ch"]), float(r["start_cm"]), float(r["end_cm"])) >= 0.5 for _, r in s_r7.iterrows()]
    s_52["in_ibd1"] = [in_r7_i52_frac(int(r["ch"]), float(r["start_cm"]), float(r["end_cm"])) >= 0.5 for _, r in s_52.iterrows()]

    def exact_locus_co_match(df_a, df_b):
        """Count segments in df_a where df_b matches the EXACT SAME aj_idx on the SAME chr with >=4 cM overlap."""
        n_co = 0
        for _, ra in df_a.iterrows():
            sub = df_b[(df_b["aj_idx"] == ra["aj_idx"]) & (df_b["ch"] == ra["ch"])]
            hit = False
            for _, rb in sub.iterrows():
                if min(ra["end_cm"], rb["end_cm"]) - max(ra["start_cm"], rb["start_cm"]) >= 4.0:
                    hit = True
                    break
            if hit:
                n_co += 1
        return n_co

    # Compute overlap stats for ROQ7 vs I14852 (inside IBD1, outside IBD1, and total) + empirical pair benchmarks!
    ov_rows = []
    for label, da, db in [
        ("ROQ7_vs_I14852_ALL_ge8", s_r7, s_52),
        ("ROQ7_vs_I14852_INSIDE_IBD1_ge8", s_r7[s_r7["in_ibd1"]], s_52[s_52["in_ibd1"]]),
        ("ROQ7_vs_I14852_OUTSIDE_IBD1_ge8", s_r7[~s_r7["in_ibd1"]], s_52[~s_52["in_ibd1"]]),
        ("ROQ7_vs_I14852_ALL_ge12", s_r7[s_r7["length_cm"] >= 12.0], s_52[s_52["length_cm"] >= 12.0]),
        ("ROQ7_vs_I14852_OUTSIDE_IBD1_ge12", s_r7[(~s_r7["in_ibd1"]) & (s_r7["length_cm"] >= 12.0)], s_52[(~s_52["in_ibd1"]) & (s_52["length_cm"] >= 12.0)]),
    ]:
        set_a = set(da["aj_idx"]); set_b = set(db["aj_idx"])
        co_a = exact_locus_co_match(da, db)
        co_b = exact_locus_co_match(db, da)
        jacc = len(set_a & set_b) / max(1, len(set_a | set_b))
        ov_rows.append({
            "comparison": label, "n_seg_A": len(da), "n_seg_B": len(db),
            "sum_cm_A": round(float(da["length_cm"].sum()), 1), "sum_cm_B": round(float(db["length_cm"].sum()), 1),
            "n_aj_A": len(set_a), "n_aj_B": len(set_b), "n_aj_both": len(set_a & set_b),
            "aj_jaccard": round(jacc, 4),
            "exact_locus_co_A_in_B": co_a, "frac_co_A_in_B": round(co_a / max(1, len(da)), 4),
            "exact_locus_co_B_in_A": co_b, "frac_co_B_in_A": round(co_b / max(1, len(db)), 4),
        })

    # Add benchmark controls: PO pair I13869xI14904, unrelated ROQ4xI14852, unrelated Erfurt_ME pair I13867xI14736, SB604xI14852, SB604xROQ7!
    for lbl, a_id, b_id in [
        ("CTRL_PO_I13869_vs_I14904_ge8", "I13869.AG", "I14904.AG"),
        ("CTRL_UNREL_ROQ4_vs_I14852_ge8", "ROQ4", "I14852.AG.TW"),
        ("CTRL_UNREL_ROQ4_vs_ROQ7_ge8", "ROQ4", "ROQ7"),
        ("CTRL_ME_I13867_vs_I14736_ge8", "I13867.AG", "I14736.AG"),
        ("NORWICH_SB605_vs_ROQ7_ge8", "SB605.SG", "ROQ7"),
        ("NORWICH_SB676_vs_ROQ7_ge8", "SB676.SG", "ROQ7"),
        ("NORWICH_SB605_vs_I14852_ge8", "SB605.SG", "I14852.AG.TW"),
        ("NORWICH_SB676_vs_I14852_ge8", "SB676.SG", "I14852.AG.TW"),
    ]:
        da = df_seg[(df_seg["sample_id"] == a_id) & (df_seg["length_cm"] >= 8.0)]
        db = df_seg[(df_seg["sample_id"] == b_id) & (df_seg["length_cm"] >= 8.0)]
        set_a = set(da["aj_idx"]); set_b = set(db["aj_idx"])
        co_a = exact_locus_co_match(da, db)
        co_b = exact_locus_co_match(db, da)
        jacc = len(set_a & set_b) / max(1, len(set_a | set_b))
        ov_rows.append({
            "comparison": lbl, "n_seg_A": len(da), "n_seg_B": len(db),
            "sum_cm_A": round(float(da["length_cm"].sum()), 1), "sum_cm_B": round(float(db["length_cm"].sum()), 1),
            "n_aj_A": len(set_a), "n_aj_B": len(set_b), "n_aj_both": len(set_a & set_b),
            "aj_jaccard": round(jacc, 4),
            "exact_locus_co_A_in_B": co_a, "frac_co_A_in_B": round(co_a / max(1, len(da)), 4),
            "exact_locus_co_B_in_A": co_b, "frac_co_B_in_A": round(co_b / max(1, len(db)), 4),
        })

    df_ov = pd.DataFrame(ov_rows)
    df_ov.to_csv(OUT / "roq7_i14852_aj272_overlap.tsv", sep="\t", index=False)
    print("\n--- ROQ7 vs I14852 Modern 272-AJ Exact-Locus & Control-Level Overlap ---")
    print(df_ov.to_string(index=False))


def run_part2b_behar2013_strata():
    print("\n=== PART 2B: Behar 2013 Global Jewish Diaspora Profile Across All 6 Medieval Strata ===", flush=True)
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom = t1["chrom"].astype(int)
        bp37 = t1["bp37"].astype(int)
        cm = t1["cm"].astype(float)
        is_tv = t1["is_tv"].astype(bool)
        af_eur = t1["af_eur"].astype(float)

    aadr_a1, aadr_a2 = s1.load_aadr_2m_alleles(SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp", chrom, bp37)
    kh = s1.load_behar2013_aligned(
        SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005",
        SHARED / "khazar3_public_samples.tsv",
        chrom, bp37, aadr_a1, aadr_a2,
    )
    kh_idx = kh["aadr_idx"]; kh_geno = kh["geno"]; kh_pops = np.array(kh["fine_pops"])
    eur_m = np.isin(kh_pops, ["French", "Italian", "Tuscan", "ItalyAbruzzo", "Sicily", "Spaniards", "Orcadian", "Hungarians", "Romanians"])
    p_eur_kh = s1.freq_from_geno(kh_geno[eur_m])
    p_eur_ref = af_eur[kh_idx]
    keep = ~(np.isfinite(p_eur_kh) & np.isfinite(p_eur_ref) & (np.abs(p_eur_kh - p_eur_ref) > 0.25))
    kh_idx = kh_idx[keep]
    kh_geno = np.ascontiguousarray(kh_geno[:, keep])
    ch_k, bp_k, tv_k = chrom[kh_idx], bp37[kh_idx], is_tv[kh_idx]

    def gfreq(names):
        return s1.freq_from_geno(kh_geno[np.isin(kh_pops, names)])

    p_yor = gfreq(["Yoruba"])
    modern_pops = {
        "Ashkenazi_East": gfreq(["Ashkenazi_East"]),
        "Ashkenazi_West": gfreq(["Ashkenazi_West"]),
        "Ashkenazi_All": gfreq(["Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews"]),
        "FranceJewF": gfreq(["FranceJewF"]),
        "ItalyJew": gfreq(["ItalyJew"]),
        "Sephardic_Jews": gfreq(["Sephardic_Jews"]),
        "Morocco_Jews": gfreq(["Morocco_Jews"]),
        "Maghrebi_Jews_All": gfreq(["Morocco_Jews", "AlgeriaJew", "TunisiaJew", "LibyaJew"]),
        "SyriaJew": gfreq(["SyriaJewK", "SyriaJewSY"]),
        "Iraq_Jews": gfreq(["Iraq_Jews"]),
        "IranJew": gfreq(["IranJew", "Iranian_Jews"]),
        "Yemen_Jews": gfreq(["Yemen_Jews"]),
        "Sicily": gfreq(["Sicily"]),
        "Italian": gfreq(["Italian"]),
        "Spaniards": gfreq(["Spaniards"]),
        "French": gfreq(["French"]),
        "Poland": gfreq(["Poland", "Pole_Poland"]),
    }

    # Assemble all 6 medieval strata allele frequencies on exact kh_idx (using CLEAN damage-masked Norwich!)
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    r_ids = [str(x) for x in roq["individuals"]]; r_g = roq["merged_geno"][:, kh_idx]
    en = np.load(str(EN_NPZ), allow_pickle=True)
    e_ids = [str(x) for x in en["genetic_id"]]; e_g = en["aut_geno"][:, kh_idx]
    nor = np.load(str(NOR_CLEAN_2M_NPZ), allow_pickle=True)
    n_ids = [str(x) for x in nor["genetic_id"]]; n_g = nor["geno"][:, kh_idx]

    def pf_mat(mat):
        v = mat < 3
        ns = v.sum(axis=0)
        out = np.full(mat.shape[1], np.nan, dtype=np.float64)
        ok = ns > 0
        out[ok] = np.where(v[:, ok], mat[:, ok] * 0.5, 0.0).sum(axis=0) / ns[ok]
        return out

    me_core_ids = ["I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW",
                   "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    eu_ids = ["I14738.SG", "I14740.SG", "I14847.SG", "I13862.AG", "I14904.AG", "I13866.AG",
              "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG"]

    strata_p = {
        "Tarrega_Iberian": pf_mat(r_g[[r_ids.index(x) for x in ("ROQ2", "ROQ3", "ROQ13")]]),
        "Tarrega_West": pf_mat(r_g[[r_ids.index(x) for x in ("ROQ4", "ROQ5", "ROQ7")]]),
        "Tarrega_West_noROQ7": pf_mat(r_g[[r_ids.index(x) for x in ("ROQ4", "ROQ5")]]),
        "Tarrega_ROQ1": pf_mat(r_g[[r_ids.index("ROQ1")]]),
        "Erfurt_I14852": pf_mat(e_g[[e_ids.index("I14852.AG.TW")]]),
        "Western_Bridge": pf_mat(np.vstack([r_g[[r_ids.index(x) for x in ("ROQ4", "ROQ5", "ROQ7")]], e_g[[e_ids.index("I14852.AG.TW")]]])),
        "Erfurt_ME_core": pf_mat(e_g[[e_ids.index(x) for x in me_core_ids]]),
        "Erfurt_EU": pf_mat(e_g[[e_ids.index(x) for x in eu_ids]]),
        "Norwich_1190_clean": pf_mat(n_g[[n_ids.index(x) for x in ("SB605.SG", "SB676.SG", "SB696.SG")]]),
        "Norwich_1190_AADR_raw": pf_mat(e_g[[e_ids.index(x) for x in ("SB605.SG", "SB676.SG", "SB696.SG")]]),
    }

    # Block-jackknife outgroup f3(Yoruba; Stratum, Modern_Pop) AND diagnostic diaspora f4(Yoruba, Stratum; ModA, ModB)!
    rows = []
    for st_name, p_st in strata_p.items():
        for m_name, p_m in modern_pops.items():
            # f3(Yor; st, m) = f4(Yor, st; Yor, m)
            ea, sa, za, na = s4c.block_jackknife_f4(p_yor, p_st, p_yor, p_m, ch_k, bp_k)
            et, st_se, zt, nt = s4c.block_jackknife_f4(p_yor[tv_k], p_st[tv_k], p_yor[tv_k], p_m[tv_k], ch_k[tv_k], bp_k[tv_k])
            rows.append({
                "stat_type": "f3_Yoruba", "stratum": st_name, "axis_or_pop": m_name,
                "all_n": na, "all_est": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                "tv_n": nt, "tv_est": round(et, 6), "tv_se": round(st_se, 6), "tv_z": round(zt, 2),
            })

    # Direct diaspora f4 axes: f4(Yoruba, Stratum; PopC, PopD) (positive = closer to PopD!)
    axes = [
        ("AshkE_over_Seph", modern_pops["Sephardic_Jews"], modern_pops["Ashkenazi_East"]),
        ("AshkW_over_Seph", modern_pops["Sephardic_Jews"], modern_pops["Ashkenazi_West"]),
        ("FranceJewF_over_Seph", modern_pops["Sephardic_Jews"], modern_pops["FranceJewF"]),
        ("AshkW_over_AshkE", modern_pops["Ashkenazi_East"], modern_pops["Ashkenazi_West"]),
        ("FranceJewF_over_AshkE", modern_pops["Ashkenazi_East"], modern_pops["FranceJewF"]),
        ("ItalyJew_over_AshkE", modern_pops["Ashkenazi_East"], modern_pops["ItalyJew"]),
        ("ItalyJew_over_Seph", modern_pops["Sephardic_Jews"], modern_pops["ItalyJew"]),
        ("AshkE_over_Maghrebi", modern_pops["Maghrebi_Jews_All"], modern_pops["Ashkenazi_East"]),
        ("Seph_over_Maghrebi", modern_pops["Maghrebi_Jews_All"], modern_pops["Sephardic_Jews"]),
        ("MoroccoJew_over_ItalyJew", modern_pops["ItalyJew"], modern_pops["Morocco_Jews"]),
    ]
    for st_name, p_st in strata_p.items():
        for ax, pC, pD in axes:
            ea, sa, za, na = s4c.block_jackknife_f4(p_yor, p_st, pC, pD, ch_k, bp_k)
            et, st_se, zt, nt = s4c.block_jackknife_f4(p_yor[tv_k], p_st[tv_k], pC[tv_k], pD[tv_k], ch_k[tv_k], bp_k[tv_k])
            rows.append({
                "stat_type": "f4_Yoruba", "stratum": st_name, "axis_or_pop": ax,
                "all_n": na, "all_est": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                "tv_n": nt, "tv_est": round(et, 6), "tv_se": round(st_se, 6), "tv_z": round(zt, 2),
            })

    df_b = pd.DataFrame(rows)
    df_b.to_csv(OUT / "behar2013_strata_f3_f4.tsv", sep="\t", index=False)

    print("\n--- Behar 2013 Diagnostic Diaspora f4 Z-scores Across All 6 Medieval Strata (All SNPs) ---")
    piv = df_b[df_b["stat_type"] == "f4_Yoruba"].pivot(index="stratum", columns="axis_or_pop", values="all_z")
    cols_show = ["AshkE_over_Seph", "AshkW_over_Seph", "FranceJewF_over_Seph", "AshkW_over_AshkE", "ItalyJew_over_AshkE", "AshkE_over_Maghrebi", "Seph_over_Maghrebi"]
    print(piv[cols_show].to_string())


def main():
    run_part2a_imputed38_aj272()
    run_part2b_behar2013_strata()


if __name__ == "__main__":
    main()
