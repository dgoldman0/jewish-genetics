#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 3a (Zero-Download, on geekom):
Uniform raw-genotype tract verification, unphased GP-Cotterman HMM across all 496 te32 pairs,
chrX compatibility & unphased HMM audit, Norwich raw-transversion tract audit, and
stratum-background-calibrated diploid Mendelian gene-dropping pedigree posteriors.

Outputs:
  - outputs/stage3a_te32_uhmm_allpairs.tsv
  - outputs/stage3a_stratum_bg_summary.tsv
  - outputs/stage3a_raw_p0_tract_verification.tsv
  - outputs/stage3a_candidate_tracts_detail.tsv
  - outputs/stage3a_chrx_audit.tsv
  - outputs/stage3a_pedigree_posteriors.tsv
  - outputs/stage3a_roq2_roq13_chrx_topologies.tsv
"""
from __future__ import annotations

import collections
import csv
import math
import os
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

REPO_ROOT = HERE.parent
STUDY3_DIR = REPO_ROOT / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd"
STUDY5_DIR = REPO_ROOT / "tarrega_erfurt_kinship" / "05_norwich_network_dates_diaspora"
H5_DIR = Path(os.environ.get("TE32_H5_DIR", str(STUDY3_DIR / "work" / "ancibd_h5")))

AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(REPO_ROOT / "shared_public" / "aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))

CHR_LEN_AVG = np.array([
    286.27, 268.84, 223.26, 214.54, 204.09, 192.04, 187.22, 168.00,
    166.36, 181.14, 158.22, 174.68, 125.71, 120.20, 141.86, 134.04,
    128.49, 117.71, 107.73, 108.27, 62.79, 74.11,
], dtype=np.float64)
CHRX_LEN_CM = 180.0
MALE_XO_SCALE = 0.767
FEMALE_XO_SCALE = 1.233

STRATUM_MAP = {
    "ROQ1": "Tarrega_West", "ROQ4": "Tarrega_West", "ROQ5": "Tarrega_West", "ROQ7": "Tarrega_West",
    "ROQ2": "Tarrega_Iberian", "ROQ3": "Tarrega_Iberian", "ROQ13": "Tarrega_Iberian",
    "I14852.AG.TW": "Erfurt_I14852", "I14852.AG": "Erfurt_I14852_dup",
    "SB605.SG": "Norwich_1190", "SB676.SG": "Norwich_1190", "SB696.SG": "Norwich_1190",
    "SB606.SG": "Norwich_dup", "SB671.SG": "Norwich_dup", "SB604.SG": "Norwich_1190",
}

SEX_MAP = {
    "ROQ1": "M", "ROQ2": "M", "ROQ3": "F", "ROQ4": "M", "ROQ5": "F", "ROQ7": "M", "ROQ13": "F",
    "SB604.SG": "M", "SB605.SG": "F", "SB606.SG": "F", "SB671.SG": "F", "SB676.SG": "M", "SB696.SG": "M",
}


def cotterman_loglik(gp1: np.ndarray, gp2: np.ndarray, f: np.ndarray, eps: float = 0.005) -> np.ndarray:
    p = np.clip(f, 0.02, 0.98)
    q = 1.0 - p
    g0, g1, g2 = q * q, 2.0 * p * q, p * p
    G = np.stack([g0, g1, g2], axis=1)
    P0 = G[:, :, None] * G[:, None, :]
    P1 = np.zeros_like(P0)
    P1[:, 0, 0] = q ** 3
    P1[:, 0, 1] = P1[:, 1, 0] = q * q * p
    P1[:, 1, 1] = p * q
    P1[:, 1, 2] = P1[:, 2, 1] = p * p * q
    P1[:, 2, 2] = p ** 3
    P2 = np.zeros_like(P0)
    P2[:, 0, 0], P2[:, 1, 1], P2[:, 2, 2] = g0, g1, g2
    P1 = (1.0 - eps) * P1 + eps * P0
    P2 = (1.0 - eps) * P2 + eps * P0
    R1 = P1 / np.maximum(P0, 1e-12)
    R2 = P2 / np.maximum(P0, 1e-12)
    W = gp1[:, :, None] * gp2[:, None, :]
    bf1 = np.maximum(np.sum(W * R1, axis=(1, 2)), 1e-12)
    bf2 = np.maximum(np.sum(W * R2, axis=(1, 2)), 1e-12)
    return np.stack([np.zeros(len(f), dtype=np.float64), np.log(bf1), np.log(bf2)], axis=1)


def cotterman_loglik_chrx(gp1: np.ndarray, gp2: np.ndarray, sex1: str, sex2: str, f: np.ndarray, eps: float = 0.005) -> np.ndarray:
    """
    2-state (IBD0, IBD1) log-likelihood on non-PAR chrX accounting for male hemizygosity.
    GLIMPSE2 encodes haploid male X calls as homozygous diploid GP (GP0=1-p, GP1=0, GP2=p).
    """
    p = np.clip(f, 0.02, 0.98)
    q = 1.0 - p
    if sex1 == "M" and sex2 == "M":
        # Haploid x Haploid (0 or 2)
        p1_0, p1_2 = gp1[:, 0], gp1[:, 2]
        p2_0, p2_2 = gp2[:, 0], gp2[:, 2]
        w00 = p1_0 * p2_0
        w22 = p1_2 * p2_2
        w02 = p1_0 * p2_2 + p1_2 * p2_0
        # P(G|IBD0) = q^2 (00), p^2 (22), 2pq (02); P(G|IBD1) = q (00), p (22), 0 (02)
        r00 = ((1.0 - eps) * q + eps * q * q) / np.maximum(q * q, 1e-12)
        r22 = ((1.0 - eps) * p + eps * p * p) / np.maximum(p * p, 1e-12)
        r02 = eps
        bf1 = np.maximum(w00 * r00 + w22 * r22 + w02 * r02, 1e-12)
        return np.stack([np.zeros(len(f)), np.log(bf1)], axis=1)
    elif (sex1 == "M") != (sex2 == "M"):
        # Haploid male (gp_m: 0 or 2) x Diploid female (gp_f: 0, 1, 2)
        gpm, gpf = (gp1, gp2) if sex1 == "M" else (gp2, gp1)
        # P0(m in {0,2}, f in {0,1,2}):
        # (0,0): q^3, (0,1): 2q^2 p, (0,2): q p^2
        # (2,0): p q^2, (2,1): 2 p^2 q, (2,2): p^3
        # P1(m, f) (male allele shared with one of female's two alleles):
        # (0,0): q^2, (0,1): p q, (0,2): 0
        # (2,0): 0, (2,1): p q, (2,2): p^2
        r = np.zeros((len(f), 3, 3), dtype=np.float64)
        r[:, 0, 0] = ((1.0 - eps) * (q ** 2) + eps * (q ** 3)) / np.maximum(q ** 3, 1e-12)
        r[:, 0, 1] = ((1.0 - eps) * (p * q) + eps * (2.0 * q * q * p)) / np.maximum(2.0 * q * q * p, 1e-12)
        r[:, 0, 2] = eps
        r[:, 2, 0] = eps
        r[:, 2, 1] = ((1.0 - eps) * (p * q) + eps * (2.0 * p * p * q)) / np.maximum(2.0 * p * p * q, 1e-12)
        r[:, 2, 2] = ((1.0 - eps) * (p ** 2) + eps * (p ** 3)) / np.maximum(p ** 3, 1e-12)
        # Neutral weight for any residual GP1 on male
        r[:, 1, :] = 1.0
        W = gpm[:, :, None] * gpf[:, None, :]
        bf1 = np.maximum(np.sum(W * r, axis=(1, 2)), 1e-12)
        return np.stack([np.zeros(len(f)), np.log(bf1)], axis=1)
    else:
        ll3 = cotterman_loglik(gp1, gp2, f, eps=eps)
        return ll3[:, :2]


def forward_backward(ll: np.ndarray, d_m: np.ndarray, rate_out: float = 3.0, pi=None) -> np.ndarray:
    M, K = ll.shape
    if pi is None:
        pi_arr = np.array([0.75, 0.24, 0.01] if K == 3 else [0.85, 0.15], dtype=np.float64)
    else:
        pi_arr = np.array(pi, dtype=np.float64)
    log_pi = np.log(pi_arr)
    stay = np.exp(-rate_out * np.maximum(d_m, 1e-7))
    T = np.empty((M - 1, K, K), dtype=np.float64)
    for i in range(K):
        for j in range(K):
            T[:, i, j] = (stay if i == j else 0.0) + (1.0 - stay) * pi_arr[j]
    logT = np.log(np.maximum(T, 1e-15))
    alpha = np.empty((M, K), dtype=np.float64)
    a = log_pi + ll[0]
    m0 = np.max(a)
    alpha[0] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    for t in range(1, M):
        prev = alpha[t - 1][:, None] + logT[t - 1]
        mx = np.max(prev, axis=0)
        a = mx + np.log(np.sum(np.exp(prev - mx[None, :]), axis=0)) + ll[t]
        m0 = np.max(a)
        alpha[t] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    beta = np.zeros((M, K), dtype=np.float64)
    for t in range(M - 2, -1, -1):
        nxt = logT[t] + ll[t + 1][None, :] + beta[t + 1][None, :]
        mx = np.max(nxt, axis=1)
        b = mx + np.log(np.sum(np.exp(nxt - mx[:, None]), axis=1))
        beta[t] = b - np.max(b)
    lp = alpha + beta
    lp -= np.max(lp, axis=1, keepdims=True)
    p = np.exp(lp)
    p /= np.sum(p, axis=1, keepdims=True)
    return p


def extract_tracts(cm: np.ndarray, pos: np.ndarray, prob: np.ndarray, thresh: float = 0.5, min_cm: float = 8.0):
    above = prob >= thresh
    tracts = []
    i, n = 0, len(above)
    while i < n:
        if above[i]:
            j = i
            while j + 1 < n and above[j + 1]:
                j += 1
            length = float(cm[j] - cm[i])
            if length >= min_cm:
                tracts.append((float(cm[i]), float(cm[j]), int(pos[i]), int(pos[j]), length))
            i = j + 1
        else:
            i += 1
    return tracts


def block_jk_diff_z(m_in: np.ndarray, m_out: np.ndarray, diff_arr: np.ndarray, blk_arr: np.ndarray) -> tuple[float, float, float, float]:
    """Return (p0_in, p0_out, ratio, Z_drop) using 5 Mb block jackknife SE on (p0_out - p0_in)."""
    n_in = int(m_in.sum())
    n_out = int(m_out.sum())
    if n_in < 50 or n_out < 200:
        return (
            float(diff_arr[m_in].mean()) if n_in > 0 else float("nan"),
            float(diff_arr[m_out].mean()) if n_out > 0 else float("nan"),
            float("nan"),
            float("nan"),
        )
    p_in = float(diff_arr[m_in].mean())
    p_out = float(diff_arr[m_out].mean())
    ratio = p_in / p_out if p_out > 0 else float("nan")

    # Jackknife over 5 Mb blocks present in (m_in | m_out)
    use = m_in | m_out
    blks = blk_arr[use]
    uniq, inv = np.unique(blks, return_inverse=True)
    nb = uniq.size
    if nb < 10:
        se = math.sqrt(p_in * (1.0 - p_in) / n_in + p_out * (1.0 - p_out) / n_out)
        return p_in, p_out, ratio, (p_out - p_in) / max(se, 1e-9)

    in_u = m_in[use]
    out_u = m_out[use]
    d_u = diff_arr[use].astype(np.float64)
    in_n = np.bincount(inv, weights=in_u.astype(np.float64), minlength=nb)
    in_s = np.bincount(inv, weights=np.where(in_u, d_u, 0.0), minlength=nb)
    out_n = np.bincount(inv, weights=out_u.astype(np.float64), minlength=nb)
    out_s = np.bincount(inv, weights=np.where(out_u, d_u, 0.0), minlength=nb)

    tot_in_n, tot_in_s = float(in_n.sum()), float(in_s.sum())
    tot_out_n, tot_out_s = float(out_n.sum()), float(out_s.sum())
    est = (tot_out_s / tot_out_n) - (tot_in_s / tot_in_n)

    # Delete-one-block jackknife over blocks that contribute to either in or out
    loo_vals = []
    for k in range(nb):
        ni = tot_in_n - in_n[k]
        no = tot_out_n - out_n[k]
        if ni > 0 and no > 0:
            loo_vals.append(((tot_out_s - out_s[k]) / no) - ((tot_in_s - in_s[k]) / ni))
    loo = np.array(loo_vals, dtype=np.float64)
    m_b = loo.size
    if m_b < 5:
        return p_in, p_out, ratio, float("nan")
    var_jk = ((m_b - 1.0) / m_b) * float(np.sum((loo - np.mean(loo)) ** 2))
    se = math.sqrt(max(var_jk, 1e-12))
    return p_in, p_out, ratio, est / se


def main() -> None:
    t0 = time.time()
    print("=== Stage 3a: Full 496-Pair te32 uHMM, Raw AADR 2M Tract Audit, chrX Audit & Pedigree Posteriors ===", flush=True)

    # 1. Load metadata & raw AADR 2M genotype caches
    with (STUDY3_DIR / "outputs" / "bam_qc_damage.tsv").open() as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))
    cohort_map = {r["sample_id"]: r["cohort"] for r in qc_rows}
    for r in qc_rows:
        SEX_MAP[r["sample_id"]] = r["sex_call"]
        if r["sample_id"] not in STRATUM_MAP:
            STRATUM_MAP[r["sample_id"]] = r["cohort"]

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        c_2m = t1["chrom"].astype(np.int16)
        bp_2m = t1["bp37"].astype(np.int32)
        af_med_2m = t1["af_med"].astype(np.float64)
        is_tv_2m = t1["is_tv"].astype(bool)
    blk_2m = (c_2m.astype(np.int64) * 1000) + (bp_2m // 5_000_000)

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    raw_geno_map: dict[str, np.ndarray] = {}
    for i, gid in enumerate(en_ids):
        raw_geno_map[gid] = en_g[i]
    for i, rid in enumerate(roq_ids):
        raw_geno_map[rid] = roq_g[i]

    # Load ancIBD pair summaries and segment files
    df_anc3 = pd.read_csv(STUDY5_DIR / "outputs" / "ancibd_3site_pair_summary.tsv", sep="\t")
    anc_sum_map = {}
    for _, r in df_anc3.iterrows():
        k = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
        anc_sum_map[k] = r

    df_anc_te = pd.read_csv(STUDY3_DIR / "outputs" / "ancibd_segments.tsv", sep="\t")
    anc_segs_by_pair: dict[tuple[str, str], list[tuple[int, int, int, float, float, float]]] = collections.defaultdict(list)
    for _, r in df_anc_te.iterrows():
        if float(r["length_cm"]) < 8.0:
            continue
        k = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
        anc_segs_by_pair[k].append((int(r["ch"]), int(r["start_bp"]), int(r["end_bp"]), float(r["start_cm"]), float(r["end_cm"]), float(r["length_cm"])))

    df_anc_nw = pd.read_csv(STUDY5_DIR / "outputs" / "ancibd_norwich_segments.tsv", sep="\t")
    for _, r in df_anc_nw.iterrows():
        lcm = float(r["length_cm"])
        if lcm < 8.0:
            continue
        k = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
        anc_segs_by_pair[k].append((int(r["ch"]), int(r["StartBP"]), int(r["EndBP"]), float(r["StartM"]) * 100.0, float(r["EndM"]) * 100.0, lcm))

    # 2. Load all 22 thinned chromosomes from te32 ancibd_h5
    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]
    n_s = len(samples)
    print(f"Loaded te32 sample list ({n_s} samples); loading 22 autosomal H5s...", flush=True)

    chr_data = {}
    for ch in range(1, 23):
        idx_c = np.where(c_2m == ch)[0]
        bp_to_af = {int(b): float(1.0 - af) for b, af in zip(bp_2m[idx_c], af_med_2m[idx_c])}
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            gp = hf["calldata/GP"][:]
        af_ref = np.array([bp_to_af.get(int(p), np.nan) for p in pos], dtype=np.float64)
        idx_31 = [i for i, s in enumerate(samples) if s != "I14852.AG"]
        af_emp = np.mean(gp[:, idx_31, 1] + 2.0 * gp[:, idx_31, 2], axis=1) / 2.0
        af = np.where(np.isfinite(af_ref), af_ref, af_emp)
        keep = []
        last_cm = -1e9
        for k in range(len(cm)):
            if 0.05 <= af[k] <= 0.95 and (cm[k] - last_cm) >= 0.05:
                keep.append(k)
                last_cm = float(cm[k])
        keep = np.array(keep, dtype=np.int64)
        chr_data[ch] = {
            "pos_k": pos[keep], "cm_k": cm[keep], "af_k": af[keep], "af_emp_k": af_emp[keep],
            "gp_k": gp[keep].astype(np.float64), "d_m": np.diff(cm[keep]) / 100.0,
        }

    # 3. Run uHMM across ALL 496 pairs of te32 (~20s!)
    t1 = time.time()
    allpair_rows = []
    pair_uhmm_tracts: dict[tuple[str, str], list[tuple[int, float, float, int, int, float]]] = {}
    for ia in range(n_s):
        sa = samples[ia]
        sta = STRATUM_MAP[sa]
        for ib in range(ia + 1, n_s):
            sb = samples[ib]
            stb = STRATUM_MAP[sb]
            pkey = tuple(sorted((sa, sb)))
            stratum_pair = f"{sta}_x_{stb}" if sta <= stb else f"{stb}_x_{sta}"
            s8, n8, s12, n12, mx, post_cm, ibd2_5 = 0.0, 0, 0.0, 0, 0.0, 0.0, 0.0
            tr_list = []
            for ch in range(1, 23):
                cd = chr_data[ch]
                ll = cotterman_loglik(cd["gp_k"][:, ia, :], cd["gp_k"][:, ib, :], cd["af_k"], eps=0.005)
                post = forward_backward(ll, cd["d_m"], rate_out=3.0)
                p12 = post[:, 1] + post[:, 2]
                post_cm += float(np.sum(np.diff(cd["cm_k"]) * 0.5 * (p12[:-1] + p12[1:])))
                trs = extract_tracts(cd["cm_k"], cd["pos_k"], p12, thresh=0.5, min_cm=8.0)
                for sc, ec, sb_p, eb_p, l in trs:
                    s8 += l; n8 += 1
                    if l >= 12.0:
                        s12 += l; n12 += 1
                    if l > mx:
                        mx = l
                    tr_list.append((ch, sc, ec, sb_p, eb_p, l))
                trs2 = extract_tracts(cd["cm_k"], cd["pos_k"], post[:, 2], thresh=0.5, min_cm=5.0)
                ibd2_5 += sum(t[4] for t in trs2)

            pair_uhmm_tracts[pkey] = tr_list
            ar = anc_sum_map.get(pkey)
            anc8 = float(ar["sum_ibd1_ge8"]) if ar is not None else 0.0
            anc12 = float(ar["sum_ibd1_ge12"]) if ar is not None else 0.0
            ancmx = float(ar["max_ibd1_cm"]) if ar is not None else 0.0
            anc_n8 = int(ar["n_ibd1_ge8"]) if ar is not None else 0
            anc_x = float(ar["sum_chrx_ge8"]) if (ar is not None and pd.notna(ar["sum_chrx_ge8"])) else 0.0

            allpair_rows.append({
                "iid1": sa, "iid2": sb, "stratum1": sta, "stratum2": stb, "stratum_pair": stratum_pair,
                "sex1": SEX_MAP.get(sa, ""), "sex2": SEX_MAP.get(sb, ""),
                "ancibd_n8": anc_n8, "ancibd_sum8": round(anc8, 2), "ancibd_sum12": round(anc12, 2),
                "ancibd_max": round(ancmx, 2), "ancibd_chrx": round(anc_x, 2),
                "uhmm_n8": n8, "uhmm_sum8": round(s8, 2), "uhmm_n12": n12, "uhmm_sum12": round(s12, 2),
                "uhmm_max": round(mx, 2), "uhmm_post_cm": round(post_cm, 2), "uhmm_ibd2_ge5": round(ibd2_5, 2),
                "uhmm_over_ancibd": round(s8 / anc8, 3) if anc8 >= 10.0 else np.nan,
            })

    df_all = pd.DataFrame(allpair_rows).sort_values("uhmm_sum8", ascending=False)
    df_all.to_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t", index=False)
    print(f"Completed all {len(df_all)} te32 pairs uHMM in {time.time() - t1:.1f}s", flush=True)

    # 4. Stratum-specific empirical unrelated background summaries
    close_exclude = {
        tuple(sorted(p)) for p in [
            ("I14852.AG.TW", "I14852.AG"), ("I14904.AG", "I13869.AG"), ("I14850.AG", "I14853.AG"),
            ("ROQ7", "I14852.AG.TW"), ("ROQ7", "I14852.AG"), ("ROQ2", "ROQ13"),
            ("I13863.AG.TW", "I14851.AG"), ("I14741.AG.TW", "I14903.AG"),
        ]
    }
    bg_sum_rows = []
    stratum_bg_tracts: dict[str, list[list[float]]] = collections.defaultdict(list)
    for _, r in df_all.iterrows():
        if "dup" in str(r["stratum_pair"]):
            continue
        pkey = tuple(sorted((r["iid1"], r["iid2"])))
        if pkey in close_exclude:
            continue
        sp = r["stratum_pair"]
        tr_lens = [t[5] for t in pair_uhmm_tracts[pkey]]
        stratum_bg_tracts[sp].append(tr_lens)
    # Also pool all unrelated Tarrega pairs (Tarrega_Iberian + Tarrega_West + cross) for Tarrega_Iberian pedigree background (since ROQ2xROQ13 leaves only 2 Iberian pairs!)
    tar_all_bg = stratum_bg_tracts["Tarrega_Iberian_x_Tarrega_Iberian"] + stratum_bg_tracts["Tarrega_Iberian_x_Tarrega_West"] + stratum_bg_tracts["Tarrega_West_x_Tarrega_West"]
    stratum_bg_tracts["Tarrega_All_Unrel"] = tar_all_bg
    # Also pool Tarrega x Erfurt_ME (including I14852 excl ROQ7)
    stratum_bg_tracts["Tarrega_x_ErfurtME_Unrel"] = (
        stratum_bg_tracts["Erfurt_ME_x_Tarrega_West"]
        + stratum_bg_tracts["Erfurt_ME_x_Tarrega_Iberian"]
        + stratum_bg_tracts["Erfurt_I14852_x_Tarrega_West"]
        + stratum_bg_tracts["Erfurt_I14852_x_Tarrega_Iberian"]
    )

    for sp, tlists in sorted(stratum_bg_tracts.items()):
        sums8 = np.array([sum(x for x in tl if x >= 8.0) for tl in tlists], dtype=np.float64)
        sums12 = np.array([sum(x for x in tl if x >= 12.0) for tl in tlists], dtype=np.float64)
        n8s = np.array([sum(1 for x in tl if x >= 8.0) for tl in tlists], dtype=np.float64)
        mxs = np.array([max(tl) if tl else 0.0 for tl in tlists], dtype=np.float64)
        bg_sum_rows.append({
            "stratum_pair": sp, "n_pairs": len(tlists),
            "mean_uhmm_sum8": round(float(sums8.mean()), 2), "sd_uhmm_sum8": round(float(sums8.std()), 2),
            "median_uhmm_sum8": round(float(np.median(sums8)), 2), "p95_uhmm_sum8": round(float(np.percentile(sums8, 95)), 2),
            "max_uhmm_sum8": round(float(sums8.max()), 2),
            "mean_uhmm_sum12": round(float(sums12.mean()), 2),
            "mean_uhmm_n8": round(float(n8s.mean()), 2), "max_tract_cm": round(float(mxs.max()), 2),
        })
    pd.DataFrame(bg_sum_rows).to_csv(OUT / "stage3a_stratum_bg_summary.tsv", sep="\t", index=False)

    # 5. Select all focal candidate pairs (te32 + Norwich) for imputation-free raw AADR 2M p0 & GP IBS0 verification
    te32_candidates = [
        ("BENCH_1ST_HIGH", "I14904.AG", "I13869.AG"),
        ("BENCH_1ST_LOW", "I14850.AG", "I14853.AG"),
        ("BENCH_HEADLINE", "ROQ7", "I14852.AG.TW"),
        ("TARREGA_CAND", "ROQ2", "ROQ13"),
        ("ERFURT_ME_CAND", "I13863.AG.TW", "I14851.AG"),
        ("ERFURT_ME_CAND", "I14741.AG.TW", "I14903.AG"),
        ("ERFURT_ME_CAND", "I13863.AG.TW", "I13870.AG"),
        ("ERFURT_ME_CAND", "I13865.AG", "I13863.AG.TW"),
        ("ERFURT_ME_CAND", "I13863.AG.TW", "I14903.AG"),
        ("ERFURT_ME_CAND", "I13870.AG", "I14739.AG"),
        ("ERFURT_ME_CAND", "I14741.AG.TW", "I13863.AG.TW"),
        ("ERFURT_ME_CAND", "I13867.AG", "I13870.AG"),
        ("ERFURT_EU_CAND", "I14847.AG", "I13866.AG"),
        ("ERFURT_EU_CAND", "I14738.AG", "I13869.AG"),
        ("ERFURT_EU_CAND", "I13862.AG", "I14738.AG"),
        ("ERFURT_EU_CAND", "I14904.AG", "I13868.AG"),
        ("CROSS_SITE_CAND", "ROQ7", "I13870.AG"),
        ("CROSS_SITE_CAND", "ROQ7", "I14736.AG"),
        ("CROSS_SITE_CAND", "ROQ7", "I14741.AG.TW"),
    ]
    # Also dynamically add any other non-dup te32 pair with uhmm_sum8 >= 180 cM or uhmm_max >= 35 cM
    seen_te = {tuple(sorted((a, b))) for _, a, b in te32_candidates}
    for _, r in df_all.iterrows():
        if "dup" in str(r["stratum_pair"]):
            continue
        k = tuple(sorted((r["iid1"], r["iid2"])))
        if k not in seen_te and (r["uhmm_sum8"] >= 180.0 or r["uhmm_max"] >= 35.0):
            te32_candidates.append(("AUTO_HIGH_UHMM", r["iid1"], r["iid2"]))
            seen_te.add(k)

    norwich_candidates = [
        ("NORWICH_WITHIN", "SB696.SG", "SB676.SG"),
        ("NORWICH_WITHIN", "SB696.SG", "SB605.SG"),
        ("NORWICH_WITHIN", "SB605.SG", "SB676.SG"),
        ("NORWICH_CROSS", "SB605.SG", "I14736.AG"),
        ("NORWICH_CROSS", "SB676.SG", "I14852.AG.TW"),
        ("NORWICH_CROSS", "SB676.SG", "ROQ7"),
        ("NORWICH_CROSS", "SB676.SG", "I14853.AG"),
        ("NORWICH_CROSS", "SB696.SG", "I14853.AG"),
        ("NORWICH_CROSS", "SB676.SG", "I13867.AG"),
        ("NORWICH_CROSS", "SB696.SG", "I13864.AG"),
        ("NORWICH_CROSS", "SB696.SG", "ROQ7"),
        ("NORWICH_CROSS", "SB696.SG", "I14852.AG.TW"),
        ("NORWICH_CROSS", "SB605.SG", "I14852.AG.TW"),
    ]

    # Pre-load full unthinned GP for te32 candidate IBS0 checks (only 1 chr at a time to keep RAM tiny!)
    print(f"Auditing {len(te32_candidates)} te32 pairs + {len(norwich_candidates)} Norwich pairs on raw AADR 2M + GP IBS0...", flush=True)
    # Build per-pair GP IBS0 counts across all 22 chrs in one sweep of full H5s
    te_ibs0_in_uhmm = {tuple(sorted((a, b))): [0, 0] for _, a, b in te32_candidates}  # [n_gp99, n_opp]
    te_ibs0_out = {tuple(sorted((a, b))): [0, 0] for _, a, b in te32_candidates}
    tract_detail_rows = []

    # Map sample index for te32
    s_idx_map = {s: i for i, s in enumerate(samples)}
    # Also run empAF uHMM check for te32 candidates
    emp_af_sum8 = {}
    for _, sa, sb in te32_candidates:
        ia, ib = s_idx_map[sa], s_idx_map[sb]
        pkey = tuple(sorted((sa, sb)))
        es8 = 0.0
        for ch in range(1, 23):
            cd = chr_data[ch]
            ll = cotterman_loglik(cd["gp_k"][:, ia, :], cd["gp_k"][:, ib, :], cd["af_emp_k"], eps=0.005)
            post = forward_backward(ll, cd["d_m"], rate_out=3.0)
            es8 += sum(t[4] for t in extract_tracts(cd["cm_k"], cd["pos_k"], post[:, 1] + post[:, 2], thresh=0.5, min_cm=8.0))
        emp_af_sum8[pkey] = round(es8, 2)

    # Full-resolution H5 sweep for exact per-tract GP>=0.99 IBS0 on te32 candidates
    for ch in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos_full = hf["variants/POS"][:]
            gp_full = hf["calldata/GP"][:]
        gt_max = np.max(gp_full, axis=2) >= 0.99
        gt_arg = np.argmax(gp_full, axis=2)
        del gp_full
        for cat, sa, sb in te32_candidates:
            pkey = tuple(sorted((sa, sb)))
            ia, ib = s_idx_map[sa], s_idx_map[sb]
            ok_both = gt_max[:, ia] & gt_max[:, ib]
            opp = ok_both & (((gt_arg[:, ia] == 0) & (gt_arg[:, ib] == 2)) | ((gt_arg[:, ia] == 2) & (gt_arg[:, ib] == 0)))
            trs_ch = [t for t in pair_uhmm_tracts[pkey] if t[0] == ch]
            in_any = np.zeros(pos_full.size, dtype=bool)
            ga_raw = raw_geno_map[sa]
            gb_raw = raw_geno_map[sb]
            anc_ch = [t for t in anc_segs_by_pair[pkey] if t[0] == ch]
            for _, sc, ec, sb_p, eb_p, lcm in trs_ch:
                in_t = (pos_full >= sb_p) & (pos_full <= eb_p)
                in_any |= in_t
                nb = int((in_t & ok_both).sum())
                no = int((in_t & opp).sum())
                # Raw AADR 2M check inside this exact tract
                in_2m = (c_2m == ch) & (bp_2m >= sb_p) & (bp_2m <= eb_p) & (ga_raw < 3) & (gb_raw < 3)
                n2a = int(in_2m.sum())
                p0a = float(np.mean(ga_raw[in_2m] != gb_raw[in_2m])) if n2a > 0 else float("nan")
                in_2m_tv = in_2m & is_tv_2m
                n2t = int(in_2m_tv.sum())
                p0t = float(np.mean(ga_raw[in_2m_tv] != gb_raw[in_2m_tv])) if n2t > 0 else float("nan")
                anc_ov = sum(max(0.0, min(ec, a[4]) - max(sc, a[3])) for a in anc_ch)
                if cat in ("TARREGA_CAND", "ERFURT_ME_CAND", "ERFURT_EU_CAND", "CROSS_SITE_CAND", "BENCH_HEADLINE", "AUTO_HIGH_UHMM"):
                    tract_detail_rows.append({
                        "category": cat, "iid1": sa, "iid2": sb, "ch": ch,
                        "start_cm": round(sc, 2), "end_cm": round(ec, 2), "start_bp": sb_p, "end_bp": eb_p,
                        "length_cm": round(lcm, 2), "ancibd_overlap_cm": round(anc_ov, 2),
                        "n_gp99": nb, "n_opp_hom": no, "ibs0_rate": round(no / max(1, nb), 5),
                        "raw_n_all": n2a, "raw_p0_all": round(p0a, 4) if np.isfinite(p0a) else np.nan,
                        "raw_n_tv": n2t, "raw_p0_tv": round(p0t, 4) if np.isfinite(p0t) else np.nan,
                    })
            te_ibs0_in_uhmm[pkey][0] += int((in_any & ok_both).sum())
            te_ibs0_in_uhmm[pkey][1] += int((in_any & opp).sum())
            te_ibs0_out[pkey][0] += int(((~in_any) & ok_both).sum())
            te_ibs0_out[pkey][1] += int(((~in_any) & opp).sum())

    pd.DataFrame(tract_detail_rows).to_csv(OUT / "stage3a_candidate_tracts_detail.tsv", sep="\t", index=False)

    # Raw AADR 2M partition verification across ALL te32 + Norwich candidates
    df_uhmm_nw = pd.read_csv(STUDY5_DIR / "outputs" / "uhmm_norwich_summary.tsv", sep="\t")
    nw_uhmm_map = {}
    for _, r in df_uhmm_nw.iterrows():
        nw_uhmm_map[tuple(sorted((str(r["iid1"]), str(r["iid2"]))))] = float(r["uhmm_ibd1_ge8_cm"])

    verify_rows = []
    # te32 pairs
    for cat, sa, sb in te32_candidates:
        pkey = tuple(sorted((sa, sb)))
        ga_raw = raw_geno_map[sa]
        gb_raw = raw_geno_map[sb]
        valid = (ga_raw < 3) & (gb_raw < 3)
        diff = (ga_raw != gb_raw)

        in_anc = np.zeros(c_2m.size, dtype=bool)
        for ch, sb_p, eb_p, _, _, _ in anc_segs_by_pair[pkey]:
            in_anc |= (c_2m == ch) & (bp_2m >= sb_p) & (bp_2m <= eb_p)
        in_uhmm = np.zeros(c_2m.size, dtype=bool)
        for ch, _, _, sb_p, eb_p, _ in pair_uhmm_tracts[pkey]:
            in_uhmm |= (c_2m == ch) & (bp_2m >= sb_p) & (bp_2m <= eb_p)

        m_out_a = valid & (~in_anc) & (~in_uhmm)
        m_anc_a = valid & in_anc
        m_uonly_a = valid & in_uhmm & (~in_anc)
        m_uall_a = valid & in_uhmm

        p0_uall_a, p0_out_a, rat_uall_a, z_uall_a = block_jk_diff_z(m_uall_a, m_out_a, diff, blk_2m)
        p0_uonly_a, _, rat_uonly_a, z_uonly_a = block_jk_diff_z(m_uonly_a, m_out_a, diff, blk_2m)
        p0_anc_a, _, rat_anc_a, z_anc_a = block_jk_diff_z(m_anc_a, m_out_a, diff, blk_2m)

        p0_uall_t, p0_out_t, rat_uall_t, z_uall_t = block_jk_diff_z(m_uall_a & is_tv_2m, m_out_a & is_tv_2m, diff, blk_2m)
        p0_uonly_t, _, rat_uonly_t, z_uonly_t = block_jk_diff_z(m_uonly_a & is_tv_2m, m_out_a & is_tv_2m, diff, blk_2m)
        p0_anc_t, _, rat_anc_t, z_anc_t = block_jk_diff_z(m_anc_a & is_tv_2m, m_out_a & is_tv_2m, diff, blk_2m)

        # Imputation-free implied genome-wide IBD1 cM from raw p0_all and p0_tv:
        # E[p0_gw] = p0_out * (1 - 0.25 * k1)  =>  k1 = 4 * (1 - p0_gw / p0_out)
        p0_gw_a = float(diff[valid].mean())
        p0_gw_t = float(diff[valid & is_tv_2m].mean())
        tot_aut_cm = float(CHR_LEN_AVG.sum())
        implied_cm_a = 4.0 * (1.0 - p0_gw_a / p0_out_a) * tot_aut_cm if (np.isfinite(p0_out_a) and p0_out_a > 0) else float("nan")
        implied_cm_t = 4.0 * (1.0 - p0_gw_t / p0_out_t) * tot_aut_cm if (np.isfinite(p0_out_t) and p0_out_t > 0) else float("nan")

        r_all = df_all[((df_all["iid1"] == sa) & (df_all["iid2"] == sb)) | ((df_all["iid1"] == sb) & (df_all["iid2"] == sa))].iloc[0]
        ni_gp, no_gp = te_ibs0_in_uhmm[pkey]
        nio_gp, noo_gp = te_ibs0_out[pkey]

        verify_rows.append({
            "category": cat, "iid1": sa, "iid2": sb, "stratum_pair": r_all["stratum_pair"],
            "ancibd_sum8": r_all["ancibd_sum8"], "ancibd_max": r_all["ancibd_max"],
            "uhmm_sum8": r_all["uhmm_sum8"], "uhmm_max": r_all["uhmm_max"], "uhmm_empAF_sum8": emp_af_sum8[pkey],
            "ibs0_in_uhmm": round(no_gp / max(1, ni_gp), 5), "ibs0_out_uhmm": round(noo_gp / max(1, nio_gp), 5),
            "n_raw_anc": int(m_anc_a.sum()), "n_raw_uonly": int(m_uonly_a.sum()), "n_raw_out": int(m_out_a.sum()),
            "raw_p0_out_all": round(p0_out_a, 5) if np.isfinite(p0_out_a) else np.nan,
            "raw_rat_anc_all": round(rat_anc_a, 4) if np.isfinite(rat_anc_a) else np.nan,
            "raw_Z_anc_all": round(z_anc_a, 2) if np.isfinite(z_anc_a) else np.nan,
            "raw_rat_uonly_all": round(rat_uonly_a, 4) if np.isfinite(rat_uonly_a) else np.nan,
            "raw_Z_uonly_all": round(z_uonly_a, 2) if np.isfinite(z_uonly_a) else np.nan,
            "raw_rat_uall_all": round(rat_uall_a, 4) if np.isfinite(rat_uall_a) else np.nan,
            "raw_Z_uall_all": round(z_uall_a, 2) if np.isfinite(z_uall_a) else np.nan,
            "raw_p0_out_tv": round(p0_out_t, 5) if np.isfinite(p0_out_t) else np.nan,
            "raw_rat_anc_tv": round(rat_anc_t, 4) if np.isfinite(rat_anc_t) else np.nan,
            "raw_Z_anc_tv": round(z_anc_t, 2) if np.isfinite(z_anc_t) else np.nan,
            "raw_rat_uonly_tv": round(rat_uonly_t, 4) if np.isfinite(rat_uonly_t) else np.nan,
            "raw_Z_uonly_tv": round(z_uonly_t, 2) if np.isfinite(z_uonly_t) else np.nan,
            "raw_rat_uall_tv": round(rat_uall_t, 4) if np.isfinite(rat_uall_t) else np.nan,
            "raw_Z_uall_tv": round(z_uall_t, 2) if np.isfinite(z_uall_t) else np.nan,
            "raw_implied_cm_all": round(implied_cm_a, 1) if np.isfinite(implied_cm_a) else np.nan,
            "raw_implied_cm_tv": round(implied_cm_t, 1) if np.isfinite(implied_cm_t) else np.nan,
        })

    # Norwich pairs (strictly transversion-gated on AADR 2M raw calls!)
    for cat, sa, sb in norwich_candidates:
        pkey = tuple(sorted((sa, sb)))
        ga_raw = raw_geno_map[sa]
        gb_raw = raw_geno_map[sb]
        valid_tv = (ga_raw < 3) & (gb_raw < 3) & is_tv_2m
        diff = (ga_raw != gb_raw)
        in_anc = np.zeros(c_2m.size, dtype=bool)
        for ch, sb_p, eb_p, _, _, _ in anc_segs_by_pair[pkey]:
            in_anc |= (c_2m == ch) & (bp_2m >= sb_p) & (bp_2m <= eb_p)
        m_anc_t = valid_tv & in_anc
        m_out_t = valid_tv & (~in_anc)
        p0_anc_t, p0_out_t, rat_anc_t, z_anc_t = block_jk_diff_z(m_anc_t, m_out_t, diff, blk_2m)
        p0_gw_t = float(diff[valid_tv].mean())
        tot_aut_cm = float(CHR_LEN_AVG.sum())
        implied_cm_t = 4.0 * (1.0 - p0_gw_t / p0_out_t) * tot_aut_cm if (np.isfinite(p0_out_t) and p0_out_t > 0) else float("nan")
        ar = anc_sum_map.get(pkey)
        anc8 = float(ar["sum_ibd1_ge8"]) if ar is not None else 0.0
        ancmx = float(ar["max_ibd1_cm"]) if ar is not None else 0.0
        verify_rows.append({
            "category": cat, "iid1": sa, "iid2": sb, "stratum_pair": ar["pair_type"] if ar is not None else cat,
            "ancibd_sum8": round(anc8, 2), "ancibd_max": round(ancmx, 2),
            "uhmm_sum8": nw_uhmm_map.get(pkey, np.nan), "uhmm_max": np.nan, "uhmm_empAF_sum8": np.nan,
            "ibs0_in_uhmm": np.nan, "ibs0_out_uhmm": np.nan,
            "n_raw_anc": int(m_anc_t.sum()), "n_raw_uonly": 0, "n_raw_out": int(m_out_t.sum()),
            "raw_p0_out_all": np.nan, "raw_rat_anc_all": np.nan, "raw_Z_anc_all": np.nan,
            "raw_rat_uonly_all": np.nan, "raw_Z_uonly_all": np.nan, "raw_rat_uall_all": np.nan, "raw_Z_uall_all": np.nan,
            "raw_p0_out_tv": round(p0_out_t, 5) if np.isfinite(p0_out_t) else np.nan,
            "raw_rat_anc_tv": round(rat_anc_t, 4) if np.isfinite(rat_anc_t) else np.nan,
            "raw_Z_anc_tv": round(z_anc_t, 2) if np.isfinite(z_anc_t) else np.nan,
            "raw_rat_uonly_tv": np.nan, "raw_Z_uonly_tv": np.nan,
            "raw_rat_uall_tv": np.nan, "raw_Z_uall_tv": np.nan,
            "raw_implied_cm_all": np.nan,
            "raw_implied_cm_tv": round(implied_cm_t, 1) if np.isfinite(implied_cm_t) else np.nan,
        })

    df_ver = pd.DataFrame(verify_rows)
    df_ver.to_csv(OUT / "stage3a_raw_p0_tract_verification.tsv", sep="\t", index=False)
    print("Completed raw AADR 2M tract partition verification across all te32 & Norwich candidates.", flush=True)

    # 6. Direct chrX audit from te32/ancibd_h5/chX.h5
    print("Auditing chrX (non-PAR, XTR masked) on te32 candidates & controls...", flush=True)
    with h5py.File(str(H5_DIR / "chX.h5"), "r") as hf:
        x_pos = hf["variants/POS"][:]
        x_cm = hf["variants/MAP"][:] * 100.0
        x_af = hf["variants/AF_ALL"][:].astype(np.float64)
        x_gp = hf["calldata/GP"][:].astype(np.float64)
    # Exclude PAR1 (<2.70 Mb), PAR2 (>154.93 Mb), and XTR (88.4-92.4 Mb)
    x_clean = (x_pos >= 2_700_000) & (x_pos <= 154_930_000) & ~((x_pos >= 88_400_000) & (x_pos <= 92_400_000))
    x_pos = x_pos[x_clean]
    x_cm = x_cm[x_clean]
    x_af = x_af[x_clean]
    x_gp = x_gp[x_clean]
    # Thin >= 0.05 cM, AF in [0.05, 0.95] for unphased chrX HMM
    x_keep = []
    last_cm = -1e9
    for k in range(len(x_cm)):
        if 0.05 <= x_af[k] <= 0.95 and (x_cm[k] - last_cm) >= 0.05:
            x_keep.append(k)
            last_cm = float(x_cm[k])
    x_keep = np.array(x_keep, dtype=np.int64)
    x_dm = np.diff(x_cm[x_keep]) / 100.0
    x_gt_max = np.max(x_gp, axis=2) >= 0.99
    x_gt_arg = np.argmax(x_gp, axis=2)

    chrx_rows = []
    chrx_eval = list(te32_candidates) + [("TARREGA_CHRX_NOTE", "ROQ4", "ROQ7")]
    for cat, sa, sb in chrx_eval:
        ia, ib = s_idx_map[sa], s_idx_map[sb]
        sexa, sexb = SEX_MAP[sa], SEX_MAP[sb]
        llx = cotterman_loglik_chrx(x_gp[x_keep, ia, :], x_gp[x_keep, ib, :], sexa, sexb, x_af[x_keep], eps=0.005)
        postx = forward_backward(llx, x_dm, rate_out=3.0, pi=(0.85, 0.15))
        trsx = extract_tracts(x_cm[x_keep], x_pos[x_keep], postx[:, 1], thresh=0.5, min_cm=8.0)
        sx8 = sum(t[4] for t in trsx)
        mxx = max((t[4] for t in trsx), default=0.0)
        ok_b = x_gt_max[:, ia] & x_gt_max[:, ib]
        opp_x = ok_b & (((x_gt_arg[:, ia] == 0) & (x_gt_arg[:, ib] == 2)) | ((x_gt_arg[:, ia] == 2) & (x_gt_arg[:, ib] == 0)))
        in_x = np.zeros(x_pos.size, dtype=bool)
        tr_desc = []
        for sc, ec, sb_p, eb_p, lcm in trsx:
            in_t = (x_pos >= sb_p) & (x_pos <= eb_p)
            in_x |= in_t
            tr_desc.append(f"{sb_p/1e6:.1f}-{eb_p/1e6:.1f}Mb({lcm:.1f}cM)")
        ni_x, no_x = int((in_x & ok_b).sum()), int((in_x & opp_x).sum())
        nio_x, noo_x = int(((~in_x) & ok_b).sum()), int(((~in_x) & opp_x).sum())
        pkey = tuple(sorted((sa, sb)))
        ar = anc_sum_map.get(pkey)
        anc_x = float(ar["sum_chrx_ge8"]) if (ar is not None and pd.notna(ar["sum_chrx_ge8"])) else 0.0
        chrx_rows.append({
            "category": cat, "iid1": sa, "iid2": sb, "sex_pair": f"{sexa}x{sexb}",
            "ancibd_chrx_cm": round(anc_x, 2), "uhmm_chrx_sum8": round(sx8, 2),
            "uhmm_chrx_n8": len(trsx), "uhmm_chrx_max": round(mxx, 2),
            "n_gp99_in": ni_x, "ibs0_in": round(no_x / max(1, ni_x), 5) if ni_x > 0 else np.nan,
            "n_gp99_out": nio_x, "ibs0_out": round(noo_x / max(1, nio_x), 5) if nio_x > 0 else np.nan,
            "tracts": ";".join(tr_desc),
        })
    pd.DataFrame(chrx_rows).to_csv(OUT / "stage3a_chrx_audit.tsv", sep="\t", index=False)
    print("Completed chrX GP-Cotterman & IBS0 audit.", flush=True)

    # 7. Diploid Mendelian Gene-Dropping Pedigree Posteriors (Empirical Stratum Background, 15,000 reps/class)
    t2 = time.time()
    print("Running exact diploid Mendelian gene-dropping pedigree posteriors (15,000 reps/model)...", flush=True)
    rng = np.random.default_rng(202604)
    n_sim = 15_000
    aut_morgans = CHR_LEN_AVG / 100.0

    def drop_meiosis(h0, h1, L: float, xo_scale: float = 1.0):
        k = int(rng.poisson(L * xo_scale))
        cur = int(rng.integers(0, 2))
        if k == 0:
            return h0 if cur == 0 else h1
        cuts = np.sort(rng.uniform(0.0, L, size=k))
        out = []
        a = 0.0
        for b in list(cuts) + [L]:
            src = h0 if cur == 0 else h1
            for s, e, lab in src:
                if e <= a:
                    continue
                if s >= b:
                    break
                ns, ne = max(a, s), min(b, e)
                if out and out[-1][2] == lab and abs(out[-1][1] - ns) < 1e-12:
                    out[-1] = (out[-1][0], ne, lab)
                else:
                    out.append((ns, ne, lab))
            a = b
            cur ^= 1
        return out

    def descend(hap, steps: int, L: float, fresh_start: int, xo_scales=None):
        h = hap
        for s in range(steps):
            sc = xo_scales[s] if xo_scales is not None else 1.0
            h = drop_meiosis(h, [(0.0, L, fresh_start + s)], L, xo_scale=sc)
        return h

    def ibd1_segs_cm(ha, hb) -> list[float]:
        i, j = 0, 0
        segs = []
        cur_s, cur_e = None, None
        while i < len(ha) and j < len(hb):
            sa, ea, la = ha[i]
            sb, eb, lb = hb[j]
            ov_s, ov_e = max(sa, sb), min(ea, eb)
            if ov_e > ov_s and la == lb and la >= 0:
                if cur_e is not None and abs(ov_s - cur_e) < 1e-12:
                    cur_e = ov_e
                else:
                    if cur_s is not None:
                        segs.append((cur_e - cur_s) * 100.0)
                    cur_s, cur_e = ov_s, ov_e
            if ea <= eb:
                i += 1
            else:
                j += 1
        if cur_s is not None:
            segs.append((cur_e - cur_s) * 100.0)
        return segs

    models = [
        ("Degree_2_Half", 2, False, 0, 0),  # half-sib / grandparent-grandchild (exp = 1772.7 cM)
        ("Degree_3_Full", 3, True, 1, 1),   # 1st cousins (exp = 886.3 cM)
        ("Degree_3_Half", 3, False, 0, 1),  # half-avuncular / great-grandparent (exp = 886.3 cM)
        ("Degree_4_Full", 4, True, 1, 2),   # 1C1R (exp = 443.2 cM)
        ("Degree_4_Half", 4, False, 1, 1),  # half 1st cousins (exp = 443.2 cM)
        ("Degree_5_Full", 5, True, 2, 2),   # 2nd cousins (exp = 221.6 cM)
        ("Degree_5_Half", 5, False, 1, 2),  # half 1C1R (exp = 221.6 cM)
        ("Degree_6_Full", 6, True, 2, 3),   # 2C1R (exp = 110.8 cM)
        ("Degree_6_Half", 6, False, 2, 2),  # half 2nd cousins (exp = 110.8 cM)
        ("Degree_7_Full", 7, True, 3, 3),   # 3rd cousins (exp = 55.4 cM)
        ("Unrelated_Stratum_BG", 99, False, 0, 0),
    ]

    # Pre-simulate pure Mendelian signal per model (store list of segment lists per rep so we can add exact empirical stratum BG!)
    pure_sim = {}
    for mname, deg, is_full, stA, stB in models:
        if deg == 99:
            pure_sim[mname] = [[] for _ in range(n_sim)]
            continue
        rep_segs: list[list[float]] = [[] for _ in range(n_sim)]
        tot_cm = np.zeros(n_sim, dtype=np.float64)
        for cl in aut_morgans:
            f0, f1, m0, m1 = [(0.0, cl, 1)], [(0.0, cl, 2)], [(0.0, cl, 3)], [(0.0, cl, 4)]
            for si in range(n_sim):
                if is_full:
                    sibA_p = drop_meiosis(f0, f1, cl)
                    sibA_m = drop_meiosis(m0, m1, cl)
                    sibB_p = drop_meiosis(f0, f1, cl)
                    sibB_m = drop_meiosis(m0, m1, cl)
                    gA = drop_meiosis(sibA_p, sibA_m, cl)
                    gB = drop_meiosis(sibB_p, sibB_m, cl)
                    hA = descend(gA, stA - 1, cl, -100)
                    hB = descend(gB, stB - 1, cl, -200)
                else:
                    sibA_p = drop_meiosis(f0, f1, cl)
                    sibB_p = drop_meiosis(f0, f1, cl)
                    sibA_m = [(0.0, cl, -10)]
                    sibB_m = [(0.0, cl, -20)]
                    hA = sibA_p if stA == 0 else descend(drop_meiosis(sibA_p, sibA_m, cl), stA - 1, cl, -100)
                    hB = sibB_p if stB == 0 else descend(drop_meiosis(sibB_p, sibB_m, cl), stB - 1, cl, -200)
                for seg in ibd1_segs_cm(hA, hB):
                    tot_cm[si] += seg
                    if seg >= 8.0:
                        rep_segs[si].append(seg)
        exp_cm = float(CHR_LEN_AVG.sum()) * (2.0 ** (-(deg - 1)))
        obs_mean = float(tot_cm.mean())
        rel_err = abs(obs_mean - exp_cm) / exp_cm
        assert rel_err < 0.03, f"Gate 4 FAIL {mname}: {obs_mean:.1f} vs {exp_cm:.1f}"
        print(f"  Gate 4 PASS {mname:15s}: sim_mean={obs_mean:6.1f} cM (theory={exp_cm:6.1f}, err={rel_err*100:.2f}%)", flush=True)
        pure_sim[mname] = rep_segs

    # Evaluate focal candidate pairs against their exact empirical stratum background!
    ped_targets = [
        ("ROQ2 x ROQ13 (uHMM verified)", "ROQ2", "ROQ13", "Tarrega_All_Unrel", "uhmm"),
        ("ROQ2 x ROQ13 (ancIBD)", "ROQ2", "ROQ13", "Tarrega_All_Unrel", "ancibd"),
        ("I13863 x I14851 (uHMM)", "I13863.AG.TW", "I14851.AG", "Erfurt_ME_x_Erfurt_ME", "uhmm"),
        ("I13863 x I14851 (ancIBD)", "I13863.AG.TW", "I14851.AG", "Erfurt_ME_x_Erfurt_ME", "ancibd"),
        ("I14741 x I14903 (uHMM)", "I14741.AG.TW", "I14903.AG", "Erfurt_ME_x_Erfurt_ME", "uhmm"),
        ("I14741 x I14903 (ancIBD)", "I14741.AG.TW", "I14903.AG", "Erfurt_ME_x_Erfurt_ME", "ancibd"),
        ("I13863 x I13870 (uHMM)", "I13863.AG.TW", "I13870.AG", "Erfurt_ME_x_Erfurt_ME", "uhmm"),
        ("I14847 x I13866 (uHMM)", "I14847.AG", "I13866.AG", "Erfurt_EU_x_Erfurt_EU", "uhmm"),
        ("I14738 x I13869 (uHMM)", "I14738.AG", "I13869.AG", "Erfurt_EU_x_Erfurt_EU", "uhmm"),
        ("ROQ7 x I13870 (uHMM)", "ROQ7", "I13870.AG", "Tarrega_x_ErfurtME_Unrel", "uhmm"),
        ("ROQ7 x I14852 (uHMM bench)", "ROQ7", "I14852.AG.TW", "Tarrega_x_ErfurtME_Unrel", "uhmm"),
    ]
    # Also compute ancIBD-scale empirical stratum backgrounds for the ancIBD-mode rows!
    anc_bg_tracts: dict[str, list[list[float]]] = collections.defaultdict(list)
    for _, r in df_all.iterrows():
        if "dup" in str(r["stratum_pair"]):
            continue
        pkey = tuple(sorted((r["iid1"], r["iid2"])))
        if pkey in close_exclude:
            continue
        sp = r["stratum_pair"]
        anc_bg_tracts[sp].append([t[5] for t in anc_segs_by_pair[pkey]])
    anc_bg_tracts["Tarrega_All_Unrel"] = anc_bg_tracts["Tarrega_Iberian_x_Tarrega_Iberian"] + anc_bg_tracts["Tarrega_Iberian_x_Tarrega_West"] + anc_bg_tracts["Tarrega_West_x_Tarrega_West"]
    anc_bg_tracts["Tarrega_x_ErfurtME_Unrel"] = anc_bg_tracts["Erfurt_ME_x_Tarrega_West"] + anc_bg_tracts["Erfurt_ME_x_Tarrega_Iberian"] + anc_bg_tracts["Erfurt_I14852_x_Tarrega_West"] + anc_bg_tracts["Erfurt_I14852_x_Tarrega_Iberian"]

    bw4 = np.array([35.0, 28.0, 1.8, 10.0])
    bw1 = 35.0
    ped_rows = []
    for tlabel, sa, sb, bg_key, mode in ped_targets:
        pkey = tuple(sorted((sa, sb)))
        if mode == "uhmm":
            trs = [t[5] for t in pair_uhmm_tracts[pkey]]
            bg_pool = stratum_bg_tracts[bg_key]
        else:
            trs = [t[5] for t in anc_segs_by_pair[pkey]]
            bg_pool = anc_bg_tracts[bg_key]
        obs8 = sum(x for x in trs if x >= 8.0)
        obs12 = sum(x for x in trs if x >= 12.0)
        obsn12 = sum(1 for x in trs if x >= 12.0)
        obsmx = max(trs) if trs else 0.0
        obs_v = np.array([obs8, obs12, float(obsn12), obsmx])

        lik1_list, lik4_list, tmp_rows = [], [], []
        n_bg = len(bg_pool)
        bg_draw_idx = rng.integers(0, n_bg, size=n_sim)
        for mname, deg, _, _, _ in models:
            rsegs = pure_sim[mname]
            s8 = np.empty(n_sim, dtype=np.float64)
            s12 = np.empty(n_sim, dtype=np.float64)
            n12 = np.empty(n_sim, dtype=np.float64)
            mx = np.empty(n_sim, dtype=np.float64)
            for si in range(n_sim):
                comb = rsegs[si] + bg_pool[bg_draw_idx[si]]
                if comb:
                    a = np.array(comb, dtype=np.float64)
                    # Cap total at autosomal genome length
                    tot8 = min(float(CHR_LEN_AVG.sum()), float(a.sum()))
                    m12 = a >= 12.0
                    s8[si] = tot8
                    s12[si] = min(tot8, float(a[m12].sum()))
                    n12[si] = float(m12.sum())
                    mx[si] = float(a.max())
                else:
                    s8[si] = s12[si] = n12[si] = mx[si] = 0.0
            mat = np.column_stack([s8, s12, n12, mx])
            diff4 = (mat - obs_v[None, :]) / bw4[None, :]
            lk4 = float(np.mean(np.exp(-0.5 * np.sum(diff4 * diff4, axis=1))))
            lk1 = float(np.mean(np.exp(-0.5 * ((s8 - obs8) / bw1) ** 2)))
            lik1_list.append(lk1)
            lik4_list.append(lk4)
            tmp_rows.append({
                "target": tlabel, "bg_stratum": bg_key, "bg_mean_cm": round(float(np.mean([sum(x) for x in bg_pool])), 1),
                "obs_sum8": round(obs8, 1), "obs_sum12": round(obs12, 1), "obs_n12": obsn12, "obs_max": round(obsmx, 1),
                "model": mname, "degree": deg,
                "sim_med_sum8": round(float(np.median(s8)), 1),
                "sim_p05_p95_sum8": f"{np.percentile(s8, 5):.1f}-{np.percentile(s8, 95):.1f}",
                "sim_med_max": round(float(np.median(mx)), 1),
                "lk1": lk1, "lk4": lk4,
            })

        # Equal prior per DEGREE (average Full & Half within each degree, then normalize!)
        deg_l1 = collections.defaultdict(list)
        deg_l4 = collections.defaultdict(list)
        for r in tmp_rows:
            deg_l1[r["degree"]].append(r["lk1"])
            deg_l4[r["degree"]].append(r["lk4"])
        tot_flat1 = sum(lik1_list) or 1e-300
        tot_flat4 = sum(lik4_list) or 1e-300
        # Degree-prior-equalized weights: each model in degree d has prior 1/(n_models_in_d)
        deg_cnt = {d: len(v) for d, v in deg_l1.items()}
        tot_eq1 = sum(r["lk1"] / deg_cnt[r["degree"]] for r in tmp_rows) or 1e-300
        tot_eq4 = sum(r["lk4"] / deg_cnt[r["degree"]] for r in tmp_rows) or 1e-300
        for r in tmp_rows:
            r["post_1d_eqdeg"] = round((r["lk1"] / deg_cnt[r["degree"]]) / tot_eq1, 4)
            r["post_4d_eqdeg"] = round((r["lk4"] / deg_cnt[r["degree"]]) / tot_eq4, 4)
            r["post_4d_flat"] = round(r["lk4"] / tot_flat4, 4)
            del r["lk1"], r["lk4"]
            ped_rows.append(r)

    pd.DataFrame(ped_rows).to_csv(OUT / "stage3a_pedigree_posteriors.tsv", sep="\t", index=False)

    # 8. ROQ2 (Male, mt U4a2) x ROQ13 (Female, mt H1bo) explicit chrX-constrained topology analysis
    # For a Male (ROQ2) x Female (ROQ13) pair with distinct mtDNA:
    # - ROQ2 inherits his single X strictly from his mother (maternal meiosis, L_X = 180 cM)
    # - Any path carrying X IBD MUST enter through ROQ2's mother, have NO consecutive M->M steps,
    #   and distinct mtDNA excludes strictly matrilineal (all-F) shared-mother paths!
    # Simulate exact autosomal (sex-specific!) + chrX joint distributions for representative 3rd, 4th, 5th degree M x F topologies!
    print("Evaluating ROQ2 (M, U4a2) x ROQ13 (F, H1bo) joint autosomal + chrX sex-specific topologies...", flush=True)
    # Use ROQ2 x ROQ13 uHMM autosomal obs & chrX obs
    r2_13_aut = [t[5] for t in pair_uhmm_tracts[tuple(sorted(("ROQ2", "ROQ13")))]]
    r2_obs8, r2_obs12, r2_obsn12, r2_obsmx = sum(r2_13_aut), sum(x for x in r2_13_aut if x >= 12.0), sum(1 for x in r2_13_aut if x >= 12.0), max(r2_13_aut)
    r2_chrx_row = [r for r in chrx_rows if {r["iid1"], r["iid2"]} == {"ROQ2", "ROQ13"}][0]
    r2_obsx = float(r2_chrx_row["uhmm_chrx_sum8"]) if r2_chrx_row["uhmm_chrx_sum8"] > 0 else float(r2_chrx_row["ancibd_chrx_cm"])
    tar_bg_pool = stratum_bg_tracts["Tarrega_All_Unrel"]

    def sim_chrx_path(n_f_meioses: int, is_full_couple: bool, f_mrca_shares: bool, m_mrca_shares: bool, n_reps: int = 15_000):
        """
        Simulate exact chrX IBD1 (cM) between a Male (ROQ2, 1 X from his mother) and Female (ROQ13, 2 X's).
        On X, male->daughter transmits the intact X with 0 crossovers (xo_scale=0); female->child recombines with L=1.80 M.
        Specify simple effective number of female recombining meioses separating the two X copies and probability both trace to shared ancestor(s).
        """
        # Exact binomial/meiotic X transmission:
        # We pass explicit genealogy simulator per named topology below for zero ambiguity!
        return None

    def x_meiosis_f(h0, h1, L=1.80):
        return drop_meiosis(h0, h1, L, xo_scale=1.0)

    # Named M(ROQ2) x F(ROQ13) topologies compatible with distinct mtDNA (U4a2 != H1bo):
    # Note: strictly matrilineal paths (e.g. maternal 1st cousins via sisters, maternal great-aunt via mother's mother's sister)
    # share identical mtDNA and are EXCLUDED (flagged explicitly in table!).
    # Compatible X-sharing paths include:
    #  - Deg 3: Cross-sex 1st cousins (ROQ2's mother is sister of ROQ13's father -> distinct mtDNA! X passes mother->ROQ2 and father->ROQ13!)
    #  - Deg 3: Paternal-side great-uncle/aunt? No, ROQ2's X comes ONLY from ROQ2's mother! So ROQ2's side MUST start with ROQ2's mother (F).
    #    For distinct mtDNA, either the MRCA is a grandfather (male!) OR ROQ13's side passes through a male (e.g. ROQ13's father)!
    #  - Deg 4: 1C1R (ROQ2's mother's brother's child's child; or ROQ2's maternal aunt's son's daughter; or ROQ2's mother is 1st cousin of ROQ13's father!)
    #  - Deg 4: Half 1st cousins via shared maternal grandfather (ROQ2's mother & ROQ13's mother share a father -> distinct mtDNA! Both get intact X from grandfather -> high X sharing!)
    #  - Deg 4: Half 1st cousins via shared maternal grandmother? Only if ROQ13's connecting parent is male (father -> ROQ13), giving distinct mtDNA!
    #  - Deg 5: Full 2nd cousins (with at least one male on ROQ13's side or male MRCA, no M->M steps)
    #  - Deg 5: Half 1C1R (no M->M steps, distinct mtDNA)
    Lx = 1.80
    topo_specs = [
        ("Deg3_Full_1C_MaternalUncle", 3, "ROQ2's mother & ROQ13's father are full siblings (distinct mtDNA)"),
        ("Deg3_Half_MatHalfAunt_via_GF", 3, "ROQ2's mother & ROQ13 are paternal half-sisters (shared grandfather; distinct mtDNA)"),
        ("Deg4_Full_1C1R_ROQ13_via_F", 4, "ROQ2's mother's full sibling's son's daughter (ROQ13 via father; distinct mtDNA)"),
        ("Deg4_Full_1C1R_ROQ2_desc", 4, "ROQ13's father's sister's daughter's son (ROQ2; distinct mtDNA)"),
        ("Deg4_Half_1C_SharedGF", 4, "ROQ2's mother & ROQ13's mother are paternal half-sisters (shared GF; distinct mtDNA)"),
        ("Deg4_Half_1C_SharedGM_via_Pat", 4, "ROQ2's mother & ROQ13's father are maternal half-siblings (distinct mtDNA)"),
        ("Deg5_Full_2C_CrossSex", 5, "Full 2nd cousins entering via ROQ2's mother & ROQ13's father (distinct mtDNA)"),
        ("Deg5_Half_1C1R_CrossSex", 5, "Half 1C1R via ROQ2's mother & shared ancestor (distinct mtDNA)"),
    ]
    topo_rows = []
    # Map each topology to pure autosomal model + exact chrX simulation!
    topo_to_aut = {
        "Deg3_Full_1C_MaternalUncle": "Degree_3_Full",
        "Deg3_Half_MatHalfAunt_via_GF": "Degree_3_Half",
        "Deg4_Full_1C1R_ROQ13_via_F": "Degree_4_Full",
        "Deg4_Full_1C1R_ROQ2_desc": "Degree_4_Full",
        "Deg4_Half_1C_SharedGF": "Degree_4_Half",
        "Deg4_Half_1C_SharedGM_via_Pat": "Degree_4_Half",
        "Deg5_Full_2C_CrossSex": "Degree_5_Full",
        "Deg5_Half_1C1R_CrossSex": "Degree_5_Half",
    }
    bg_draw_r2 = rng.integers(0, len(tar_bg_pool), size=n_sim)
    for tname, deg, desc in topo_specs:
        # Simulate exact chrX IBD1 (cM) across n_sim reps
        x_ibd = np.zeros(n_sim, dtype=np.float64)
        gf_x = [(0.0, Lx, 1)]
        gm_x0, gm_x1 = [(0.0, Lx, 2)], [(0.0, Lx, 3)]
        u1 = [(0.0, Lx, -1)]
        u2 = [(0.0, Lx, -2)]
        u3 = [(0.0, Lx, -3)]
        for si in range(n_sim):
            if tname == "Deg3_Full_1C_MaternalUncle":
                # ROQ2's mother gets gf_x and recomb(gm_x0, gm_x1); ROQ2 gets recomb of mother's 2 Xs
                m2_a, m2_b = gf_x, x_meiosis_f(gm_x0, gm_x1)
                x_r2 = x_meiosis_f(m2_a, m2_b)
                # ROQ13's father gets recomb(gm_x0, gm_x1) ONLY (his father gave Y); passes intact to ROQ13!
                x_r13_p = x_meiosis_f(gm_x0, gm_x1)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, x_r13_p))
            elif tname == "Deg3_Half_MatHalfAunt_via_GF":
                # ROQ2's mother & ROQ13 both get intact gf_x from shared father!
                x_r2 = x_meiosis_f(gf_x, u1)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, gf_x))
            elif tname == "Deg4_Full_1C1R_ROQ13_via_F":
                # ROQ2's mother & sibling share GF+GM; sibling is F -> son gets recomb(sib_X) -> passes intact to ROQ13!
                x_r2 = x_meiosis_f(gf_x, x_meiosis_f(gm_x0, gm_x1))
                sib_a, sib_b = gf_x, x_meiosis_f(gm_x0, gm_x1)
                son_x = x_meiosis_f(sib_a, sib_b)  # intact to ROQ13
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, son_x))
            elif tname == "Deg4_Full_1C1R_ROQ2_desc":
                # ROQ13's father & ROQ2's maternal grandmother are full sibs; ROQ13 gets father's intact X (=recomb GM);
                # ROQ2's mat GM has (gf_x, recomb GM) -> ROQ2's mother gets recomb -> ROQ2 gets recomb(mother, u2)
                x_r13_p = x_meiosis_f(gm_x0, gm_x1)
                mgm_a, mgm_b = gf_x, x_meiosis_f(gm_x0, gm_x1)
                m_x = x_meiosis_f(mgm_a, mgm_b)
                x_r2 = x_meiosis_f(m_x, u2)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, x_r13_p))
            elif tname == "Deg4_Half_1C_SharedGF":
                # ROQ2's mother gets gf_x (+u1) -> x_r2; ROQ13's mother gets gf_x (+u2) -> ROQ13 gets recomb(gf_x, u2) on maternal X
                x_r2 = x_meiosis_f(gf_x, u1)
                x_r13_m = x_meiosis_f(gf_x, u2)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, x_r13_m))
            elif tname == "Deg4_Half_1C_SharedGM_via_Pat":
                # ROQ2's mother & ROQ13's father are maternal half-sibs (share GM)
                x_r2 = x_meiosis_f(x_meiosis_f(gm_x0, gm_x1), u1)
                x_r13_p = x_meiosis_f(gm_x0, gm_x1)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, x_r13_p))
            elif tname == "Deg5_Full_2C_CrossSex":
                # ROQ2's mat GM & ROQ13's pat GM are full sibs -> ROQ2's mother gets recomb -> ROQ2 gets recomb;
                # ROQ13's pat GM -> ROQ13's father gets recomb -> passes intact to ROQ13
                s1_a, s1_b = gf_x, x_meiosis_f(gm_x0, gm_x1)
                s2_a, s2_b = gf_x, x_meiosis_f(gm_x0, gm_x1)
                x_r2 = x_meiosis_f(x_meiosis_f(s1_a, s1_b), u1)
                x_r13_p = x_meiosis_f(s2_a, s2_b)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, x_r13_p))
            elif tname == "Deg5_Half_1C1R_CrossSex":
                # ROQ2's mat GM & ROQ13's father are paternal half-sibs? No, male gets no X from father -> maternal half-sibs!
                s1 = x_meiosis_f(gm_x0, gm_x1)
                s2 = x_meiosis_f(gm_x0, gm_x1)
                x_r2 = x_meiosis_f(x_meiosis_f(s1, u1), u2)
                x_ibd[si] = sum(ibd1_segs_cm(x_r2, s2))

        p_x_ge8 = float(np.mean(x_ibd >= 8.0))
        p_x_ge20 = float(np.mean(x_ibd >= 20.0))
        lk_x = float(np.mean(np.exp(-0.5 * ((x_ibd - r2_obsx) / 15.0) ** 2)))

        # Autosomal 4D likelihood from corresponding pure model + Tarrega BG
        rsegs = pure_sim[topo_to_aut[tname]]
        s8 = np.empty(n_sim); s12 = np.empty(n_sim); n12 = np.empty(n_sim); mx = np.empty(n_sim)
        for si in range(n_sim):
            comb = rsegs[si] + tar_bg_pool[bg_draw_r2[si]]
            if comb:
                a = np.array(comb, dtype=np.float64)
                s8[si] = min(float(CHR_LEN_AVG.sum()), float(a.sum()))
                m12 = a >= 12.0
                s12[si] = min(s8[si], float(a[m12].sum()))
                n12[si] = float(m12.sum())
                mx[si] = float(a.max())
            else:
                s8[si] = s12[si] = n12[si] = mx[si] = 0.0
        obs_v = np.array([r2_obs8, r2_obs12, float(r2_obsn12), r2_obsmx])
        mat = np.column_stack([s8, s12, n12, mx])
        diff4 = (mat - obs_v[None, :]) / bw4[None, :]
        lk_aut = float(np.mean(np.exp(-0.5 * np.sum(diff4 * diff4, axis=1))))

        topo_rows.append({
            "topology": tname, "degree": deg, "description": desc,
            "sim_aut_med_sum8": round(float(np.median(s8)), 1),
            "sim_chrx_mean_cm": round(float(x_ibd.mean()), 1),
            "sim_chrx_p_ge8": round(p_x_ge8, 4), "sim_chrx_p_ge20": round(p_x_ge20, 4),
            "lk_aut4d": lk_aut, "lk_chrx": lk_x, "lk_joint": lk_aut * lk_x,
        })
    tot_j = sum(r["lk_joint"] for r in topo_rows) or 1e-300
    tot_a = sum(r["lk_aut4d"] for r in topo_rows) or 1e-300
    for r in topo_rows:
        r["post_aut_only"] = round(r["lk_aut4d"] / tot_a, 4)
        r["post_joint_aut_chrx"] = round(r["lk_joint"] / tot_j, 4)
        del r["lk_aut4d"], r["lk_chrx"], r["lk_joint"]
    pd.DataFrame(topo_rows).to_csv(OUT / "stage3a_roq2_roq13_chrx_topologies.tsv", sep="\t", index=False)

    print(f"=== Stage 3a DONE in {time.time() - t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
