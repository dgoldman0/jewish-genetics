#!/usr/bin/env python3
"""
Exact Unphased Diploid GP-Integrated Cotterman (IBD0/IBD1/IBD2) HMM & Matched-Coverage IBS0 Diagnostic.
Tests whether ancIBD's 784.6 cM on ROQ7 x I14852.AG.TW reflects true 3rd-degree (~900 cM)
OR phasing-switch-error fragmentation/truncation of a true 2nd-degree (~1,400-1,750 cM) pair!

Uses full GLIMPSE2 genotype posteriors GP (completely immune to phasing switch errors)
on LD-pruned 1240k SNPs (spacing >= 0.05 cM), validated on:
  - Identical replicate: I14852.AG.TW x I14852.AG (expect ~3,540 cM IBD2)
  - 1st-degree low-cov:  I14850.AG x I14853.AG (expect ~3,540 cM IBD1, 0 cM IBD2)
  - 1st-degree high-cov: I14904.AG x I13869.AG (expect ~3,540 cM IBD1, 0 cM IBD2)
  - Matched-coverage unrelated ROQ7 x Erfurt-ME controls (I14736.AG, I13867.AG, I13864.AG, I14903.AG)
  - Independent imputation-FREE raw AADR 2M pseudo-haploid p0 verification inside vs outside called tracts!
"""
from __future__ import annotations

import os
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
H5_DIR = WORK_DIR / "ancibd_h5"

AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(Path.home() / "jewish-genetics/shared_public/aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))


def cotterman_loglik(gp1: np.ndarray, gp2: np.ndarray, f: np.ndarray, eps: float = 0.002) -> np.ndarray:
    """
    Compute exact log P(D1, D2 | IBD=k, f) for k in {0, 1, 2} at M SNPs using full diploid GP posteriors!
    gp1, gp2: (M, 3) genotype posterior probabilities for ALT dosage 0, 1, 2
    f: (M,) ALT allele frequency in [0.02, 0.98]
    Returns (M, 3) log-likelihoods for states [IBD0, IBD1, IBD2].
    Note: We incorporate genotyping/imputation error rate eps into the joint state table so single GP errors
    cannot kill a true IBD1/IBD2 tract.
    """
    p = np.clip(f, 0.02, 0.98)
    q = 1.0 - p

    # Marginal genotype frequencies under HWE: g0=q^2, g1=2pq, g2=p^2
    g0 = q * q
    g1 = 2.0 * p * q
    g2 = p * p
    G = np.stack([g0, g1, g2], axis=1)  # (M, 3)

    # Joint probabilities P(G1=a, G2=b | IBD=k), shape (M, 3, 3)
    # IBD0: G_a * G_b
    P0 = G[:, :, None] * G[:, None, :]

    # IBD1: share 1 allele IBD
    P1 = np.zeros_like(P0)
    P1[:, 0, 0] = q ** 3
    P1[:, 0, 1] = q * q * p
    P1[:, 1, 0] = q * q * p
    P1[:, 1, 1] = p * q * (p + q)  # = p*q
    P1[:, 1, 2] = p * p * q
    P1[:, 2, 1] = p * p * q
    P1[:, 2, 2] = p ** 3

    # IBD2: share 2 alleles IBD (G1 == G2)
    P2 = np.zeros_like(P0)
    P2[:, 0, 0] = g0
    P2[:, 1, 1] = g1
    P2[:, 2, 2] = g2

    # Smooth with small error mixture (1-eps)*Pk + eps*P0 for numerical robustness
    P1 = (1.0 - eps) * P1 + eps * P0
    P2 = (1.0 - eps) * P2 + eps * P0

    # GLIMPSE2 GP is posterior P(G | reads, ref) proportional to P(reads | G) * P(G | ref).
    # Divide out HWE prior G to convert GP -> approximate genotype likelihood GL (capped for stability),
    # OR even better: compute exact Bayes factor sum_{a,b} GP1[a]*GP2[b] * (P_k(a,b) / (G[a]*G[b]))!
    # Wait: verify algebra!
    # P(reads1, reads2 | IBD=k) / P(reads1, reads2 | IBD=0)
    #   = sum_{a,b} P(reads1|a) P(reads2|b) P_k(a,b) / (sum_a P(reads1|a) G[a] * sum_b P(reads2|b) G[b])
    #   = sum_{a,b} [P(reads1|a)G[a] / Z1] * [P(reads2|b)G[b] / Z2] * [P_k(a,b) / (G[a]*G[b])]
    #   = sum_{a,b} GP1[a] * GP2[b] * [P_k(a,b) / P_0(a,b)] !!
    # THAT IS MATHEMATICALLY EXACT!! No prior double-counting!!
    R0 = np.ones_like(P0)
    R1 = P1 / np.maximum(P0, 1e-12)
    R2 = P2 / np.maximum(P0, 1e-12)

    # Weight matrix W[m, a, b] = GP1[m, a] * GP2[m, b]
    W = gp1[:, :, None] * gp2[:, None, :]
    bf0 = np.ones(len(f), dtype=np.float64)
    bf1 = np.maximum(np.sum(W * R1, axis=(1, 2)), 1e-12)
    bf2 = np.maximum(np.sum(W * R2, axis=(1, 2)), 1e-12)

    ll = np.stack([np.log(bf0), np.log(bf1), np.log(bf2)], axis=1)
    return ll


def forward_backward_3state(ll: np.ndarray, d_m: np.ndarray, rate_out: float = 1.0, pi: tuple[float, float, float] = (0.75, 0.24, 0.01)) -> np.ndarray:
    """
    Exact 3-state (IBD0, IBD1, IBD2) Forward-Backward HMM in log-space along genetic distance d_m (Morgans).
    Transition matrix over distance d: exp(-rate * d) stays, else jumps to stationary distribution pi.
    Returns posterior probabilities (M, 3).
    """
    M = ll.shape[0]
    pi_arr = np.array(pi, dtype=np.float64)
    log_pi = np.log(pi_arr)

    # Precompute transition matrices (M-1, 3, 3) in log space
    stay = np.exp(-rate_out * np.maximum(d_m, 1e-7))  # (M-1,)
    T = np.empty((M - 1, 3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            T[:, i, j] = (stay if i == j else 0.0) + (1.0 - stay) * pi_arr[j]
    logT = np.log(np.maximum(T, 1e-15))

    # Forward pass
    alpha = np.empty((M, 3), dtype=np.float64)
    a = log_pi + ll[0]
    m0 = np.max(a)
    alpha[0] = a - (m0 + np.log(np.sum(np.exp(a - m0))))
    for t in range(1, M):
        # tmp[j] = logsumexp_i(alpha[t-1, i] + logT[t-1, i, j]) + ll[t, j]
        prev = alpha[t - 1][:, None] + logT[t - 1]  # (3, 3)
        mx = np.max(prev, axis=0)
        a = mx + np.log(np.sum(np.exp(prev - mx[None, :]), axis=0)) + ll[t]
        m0 = np.max(a)
        alpha[t] = a - (m0 + np.log(np.sum(np.exp(a - m0))))

    # Backward pass
    beta = np.zeros((M, 3), dtype=np.float64)
    for t in range(M - 2, -1, -1):
        nxt = logT[t] + ll[t + 1][None, :] + beta[t + 1][None, :]  # (3, 3)
        mx = np.max(nxt, axis=1)
        b = mx + np.log(np.sum(np.exp(nxt - mx[:, None]), axis=1))
        m0 = np.max(b)
        beta[t] = b - m0

    log_post = alpha + beta
    mx = np.max(log_post, axis=1, keepdims=True)
    post = np.exp(log_post - mx)
    post /= np.sum(post, axis=1, keepdims=True)
    return post


def extract_tracts(cm: np.ndarray, pos: np.ndarray, prob: np.ndarray, thresh: float = 0.5, min_cm: float = 5.0) -> list[tuple[float, float, int, int, float]]:
    above = prob >= thresh
    tracts = []
    i = 0
    n = len(above)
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


def main():
    t0 = time.time()
    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as hf:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["samples"][:]]

    # Compute allele frequencies across all 32 unique imputed medieval genomes (excluding I14852.AG duplicate)
    # plus compare against 1000G EUR/MED AF from tier1_full.npz!
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        c_2m = t1["chrom"].astype(int)
        bp_2m = t1["bp37"].astype(int)
        af_med_2m = t1["af_med"].astype(float)  # REF(a1) freq -> ALT freq = 1 - af_med_2m!
        is_tv_2m = t1["is_tv"].astype(bool)

    pairs = [
        ("ROQ7", "I14852.AG.TW", "FOCUS_ROQ7_x_I14852TW"),
        ("ROQ7", "I14852.AG", "FOCUS_ROQ7_x_I14852AG"),
        ("I14852.AG.TW", "I14852.AG", "CTRL_IDENT_I14852"),
        ("I14850.AG", "I14853.AG", "CTRL_1ST_LOWCOV"),
        ("I14904.AG", "I13869.AG", "CTRL_1ST_HIGHCOV"),
        ("ROQ2", "ROQ13", "CTRL_4TH_TARREGA"),
        ("I13863.AG.TW", "I14851.AG", "CTRL_4TH_ERFURTME"),
        ("ROQ7", "I14736.AG", "CTRL_UNREL_ROQ7_x_I14736_matchedGP"),
        ("ROQ7", "I13864.AG", "CTRL_UNREL_ROQ7_x_I13864"),
        ("ROQ7", "I13867.AG", "CTRL_UNREL_ROQ7_x_I13867"),
        ("ROQ7", "I14903.AG", "CTRL_UNREL_ROQ7_x_I14903"),
        ("ROQ4", "I14852.AG.TW", "CTRL_UNREL_ROQ4_x_I14852TW"),
        ("ROQ2", "I14852.AG.TW", "CTRL_UNREL_ROQ2_x_I14852TW"),
    ]
    pair_idx = [(samples.index(a), samples.index(b), a, b, lbl) for a, b, lbl in pairs]
    uniq_si = sorted({i for i, j, _, _, _ in pair_idx} | {j for i, j, _, _, _ in pair_idx})

    # Per-pair accumulators
    res = {lbl: {"ibd1_ge5_cm": 0.0, "ibd1_ge8_cm": 0.0, "ibd1_ge12_cm": 0.0, "n_ge8": 0, "n_ge12": 0,
                 "ibd2_ge5_cm": 0.0, "post_ibd1_cm": 0.0, "post_ibd2_cm": 0.0, "tot_cm": 0.0,
                 "ibs0_opp": 0, "ibs0_n": 0, "ibs0_lt10_cm": 0.0, "ibs0_lt15_cm": 0.0, "max_cm": 0.0}
           for _, _, _, _, lbl in pair_idx}
    focus_tracts = []  # (ch, s_cm, e_cm, s_bp, e_bp, len_cm)

    for ch in range(1, 23):
        idx_c = np.where(c_2m == ch)[0]
        bp_to_af = {int(b): float(1.0 - af) for b, af in zip(bp_2m[idx_c], af_med_2m[idx_c])}

        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            gp = hf["calldata/GP"][:]  # (L, N, 3)

        # Match ALT freq from Mediterranean/1000G ref (fallback to empirical cohort mean dosage)
        af_ref = np.array([bp_to_af.get(int(p), np.nan) for p in pos], dtype=np.float64)
        # Empirical ALT freq across 31 unique samples (exclude I14852.AG idx)
        idx_31 = [i for i, s in enumerate(samples) if s != "I14852.AG"]
        dos_31 = gp[:, idx_31, 1] + 2.0 * gp[:, idx_31, 2]
        af_emp = np.mean(dos_31, axis=1) / 2.0
        # Blend or prefer af_ref where available, clip [0.02, 0.98]
        af = np.where(np.isfinite(af_ref), af_ref, af_emp)

        # Compute matched-coverage 5-cM IBS0 stats on ALL SNPs first!
        gt_all, ok_all = {}, {}
        for si in uniq_si:
            g = gp[:, si, :]
            ok_all[si] = np.max(g, axis=1) >= 0.99
            gt_all[si] = np.argmax(g, axis=1)

        c_min, c_max = float(cm[0]), float(cm[-1])
        edges = np.arange(np.floor(c_min / 5.0) * 5.0, c_max + 5.0, 5.0)
        for w0, w1 in zip(edges[:-1], edges[1:]):
            in_w = (cm >= w0) & (cm < w1)
            if int(in_w.sum()) < 50:
                continue
            w_len = float(cm[in_w][-1] - cm[in_w][0])
            for ia, ib, _, _, lbl in pair_idx:
                both = in_w & ok_all[ia] & ok_all[ib]
                nb = int(both.sum())
                opp = int(np.sum(both & (((gt_all[ia] == 0) & (gt_all[ib] == 2)) | ((gt_all[ia] == 2) & (gt_all[ib] == 0)))))
                res[lbl]["ibs0_n"] += nb
                res[lbl]["ibs0_opp"] += opp
                if nb >= 100:
                    r = opp / nb
                    if r < 0.010:
                        res[lbl]["ibs0_lt10_cm"] += w_len
                    if r < 0.015:
                        res[lbl]["ibs0_lt15_cm"] += w_len

        # LD-thin by genetic distance (>= 0.05 cM between adjacent SNPs, and MAF >= 0.05) so HMM emissions are nearly independent!
        keep = []
        last_cm = -1e9
        for k in range(len(cm)):
            if 0.05 <= af[k] <= 0.95 and (cm[k] - last_cm) >= 0.05:
                keep.append(k)
                last_cm = float(cm[k])
        keep = np.array(keep, dtype=np.int64)
        cm_k = cm[keep]
        pos_k = pos[keep]
        af_k = af[keep]
        d_m = np.diff(cm_k) / 100.0
        # Interval weights for posterior cM integration
        w_cm = np.zeros(len(cm_k), dtype=np.float64)
        w_cm[1:-1] = 0.5 * (cm_k[2:] - cm_k[:-2])
        w_cm[0] = 0.5 * (cm_k[1] - cm_k[0])
        w_cm[-1] = 0.5 * (cm_k[-1] - cm_k[-2])
        chr_tot_cm = float(cm_k[-1] - cm_k[0])

        for ia, ib, a, b, lbl in pair_idx:
            gp1 = gp[keep, ia, :].astype(np.float64)
            gp2 = gp[keep, ib, :].astype(np.float64)
            ll = cotterman_loglik(gp1, gp2, af_k, eps=0.005)
            post = forward_backward_3state(ll, d_m, rate_out=3.0, pi=(0.75, 0.24, 0.01))
            p_ibd1 = post[:, 1] + post[:, 2]
            p_ibd2 = post[:, 2]

            res[lbl]["tot_cm"] += chr_tot_cm
            res[lbl]["post_ibd1_cm"] += float(np.sum(p_ibd1 * w_cm))
            res[lbl]["post_ibd2_cm"] += float(np.sum(p_ibd2 * w_cm))

            tr1 = extract_tracts(cm_k, pos_k, p_ibd1, thresh=0.5, min_cm=5.0)
            tr2 = extract_tracts(cm_k, pos_k, p_ibd2, thresh=0.5, min_cm=5.0)
            for sc, ec, sb, eb, l in tr1:
                res[lbl]["ibd1_ge5_cm"] += l
                if l >= 8.0:
                    res[lbl]["ibd1_ge8_cm"] += l
                    res[lbl]["n_ge8"] += 1
                if l >= 12.0:
                    res[lbl]["ibd1_ge12_cm"] += l
                    res[lbl]["n_ge12"] += 1
                if l > res[lbl]["max_cm"]:
                    res[lbl]["max_cm"] = l
                if lbl == "FOCUS_ROQ7_x_I14852TW":
                    focus_tracts.append((ch, sc, ec, sb, eb, l))
            for sc, ec, sb, eb, l in tr2:
                res[lbl]["ibd2_ge5_cm"] += l

    print("\n=== UNPHASED DIPLOID GP-COTTERMAN HMM + MATCHED-COVERAGE IBS0 SUMMARY ===")
    hdr = f"{'Pair Label':34s} | {'meanIBS0':>8s} | {'<1.0%cM':>7s} | {'<1.5%cM':>7s} | {'postIBD1':>8s} | {'IBD1>=8':>8s} ({'n':>2s}) | {'IBD1>=12':>8s} ({'n':>2s}) | {'max':>6s} | {'IBD2':>6s}"
    print(hdr)
    print("-" * len(hdr))
    sum_rows = []
    for _, _, a, b, lbl in pair_idx:
        r = res[lbl]
        mi = r["ibs0_opp"] / max(1, r["ibs0_n"])
        print(f"{lbl:34s} | {mi:8.5f} | {r['ibs0_lt10_cm']:7.1f} | {r['ibs0_lt15_cm']:7.1f} | {r['post_ibd1_cm']:8.1f} | {r['ibd1_ge8_cm']:8.1f} ({r['n_ge8']:2d}) | {r['ibd1_ge12_cm']:8.1f} ({r['n_ge12']:2d}) | {r['max_cm']:6.1f} | {r['ibd2_ge5_cm']:6.1f}")
        sum_rows.append({"pair_label": lbl, "iid1": a, "iid2": b, "mean_ibs0": round(mi, 5),
                         "cm_ibs0_lt10": round(r["ibs0_lt10_cm"], 1), "cm_ibs0_lt15": round(r["ibs0_lt15_cm"], 1),
                         "post_ibd1_cm": round(r["post_ibd1_cm"], 1), "ibd1_ge8_cm": round(r["ibd1_ge8_cm"], 1),
                         "n_ge8": r["n_ge8"], "ibd1_ge12_cm": round(r["ibd1_ge12_cm"], 1), "n_ge12": r["n_ge12"],
                         "max_cm": round(r["max_cm"], 1), "ibd2_ge5_cm": round(r["ibd2_ge5_cm"], 1)})
    pd.DataFrame(sum_rows).to_csv(OUT_DIR / "uhmm_pair_summary.tsv", sep="\t", index=False)

    # Save unphased HMM tracts for ROQ7 x I14852.AG.TW & verify with imputation-FREE raw AADR 2M p0!
    df_ft = pd.DataFrame(focus_tracts, columns=["ch", "start_cm", "end_cm", "start_bp", "end_bp", "length_cm"])
    df_ft.to_csv(OUT_DIR / "roq7_i14852_unphased_hmm_tracts.tsv", sep="\t", index=False)

    print(f"\nROQ7 x I14852.AG.TW Unphased Diploid HMM Tracts >= 8 cM ({len(df_ft[df_ft['length_cm']>=8])} tracts, sum = {df_ft[df_ft['length_cm']>=8]['length_cm'].sum():.1f} cM):")
    print(df_ft[df_ft["length_cm"] >= 8.0].to_string(index=False))

    # Independent imputation-FREE raw AADR 2M p0 verification inside vs outside these unphased HMM tracts AND ancIBD tracts!
    df_anc = pd.read_csv(OUT_DIR / "ancibd_segments.tsv", sep="\t")
    m_r7 = (((df_anc["iid1"] == "ROQ7") & (df_anc["iid2"] == "I14852.AG.TW")) | ((df_anc["iid2"] == "ROQ7") & (df_anc["iid1"] == "I14852.AG.TW"))) & (df_anc["length_cm"] >= 8.0)
    df_anc_r7 = df_anc[m_r7]

    in_anc = np.zeros(len(c_2m), dtype=bool)
    for _, s in df_anc_r7.iterrows():
        in_anc |= (c_2m == int(s["ch"])) & (bp_2m >= int(s["start_bp"])) & (bp_2m <= int(s["end_bp"]))

    in_uhmm = np.zeros(len(c_2m), dtype=bool)
    for _, s in df_ft[df_ft["length_cm"] >= 8.0].iterrows():
        in_uhmm |= (c_2m == int(s["ch"])) & (bp_2m >= int(s["start_bp"])) & (bp_2m <= int(s["end_bp"]))

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    g_r7 = roq_g[roq_ids.index("ROQ7")]
    g_52tw = en_g[en_ids.index("I14852.AG.TW")]
    g_52ag = en_g[en_ids.index("I14852.AG")]
    g_36 = en_g[en_ids.index("I14736.AG")]

    print("\n=== IMPUTATION-FREE RAW AADR 2M p0 VERIFICATION OF UNPHASED HMM TRACTS ===")
    parts = [
        ("A_in_BOTH_ancIBD_and_uHMM", in_anc & in_uhmm),
        ("B_in_uHMM_ONLY_missed_by_ancIBD", (~in_anc) & in_uhmm),
        ("C_in_ancIBD_ONLY", in_anc & (~in_uhmm)),
        ("D_OUTSIDE_BOTH_ancIBD_and_uHMM", (~in_anc) & (~in_uhmm)),
    ]
    v_rows = []
    for pname, pm in parts:
        for plbl, gx, gy in [("ROQ7xI14852.TW", g_r7, g_52tw), ("ROQ7xI14852.AG", g_r7, g_52ag), ("ROQ7xI14736(unrel)", g_r7, g_36)]:
            ok = pm & (gx < 3) & (gy < 3)
            okt = ok & is_tv_2m
            pa = float(np.mean(gx[ok] != gy[ok])) if ok.sum() > 0 else np.nan
            pt = float(np.mean(gx[okt] != gy[okt])) if okt.sum() > 0 else np.nan
            print(f"  {pname:32s} | {plbl:18s}: n_all={int(ok.sum()):6,d} p0_all={pa:.5f} | n_tv={int(okt.sum()):5,d} p0_tv={pt:.5f}")
            v_rows.append({"partition": pname, "pair": plbl, "n_all": int(ok.sum()), "p0_all": round(pa, 5), "n_tv": int(okt.sum()), "p0_tv": round(pt, 5)})
    pd.DataFrame(v_rows).to_csv(OUT_DIR / "roq7_i14852_uhmm_raw_p0_verify.tsv", sep="\t", index=False)
    print(f"\nCompleted in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
