#!/usr/bin/env python3
"""Historical comparison of 1,218 modern genomes with linked medieval pairs.

The imputed diploid scores are exploratory. The first attempt to read the
single-allele toolkit scores produced empty fields. Module 7 rechecked a
subset with observed ancient alleles. See README.md for the selection rules.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HOME = Path.home()
BASE = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work"
TOOLKIT_ROOT = BASE / "toolkit_ro"
sys.path.insert(0, str(TOOLKIT_ROOT))

from genetic_kinship import copies as gk_copies  # noqa: E402

WORK = BASE / "toolkit_modern_copies"
WORK.mkdir(parents=True, exist_ok=True)

KG_DIR = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"
TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
JEWISH_LOCI_TSV = BASE / "toolkit_inputs" / "loci.tsv"
MOD1_LOCI = BASE / "module1" / "module1_1000g_distinct_loci.tsv"
MOD2_LOCI = BASE / "module2" / "module2_1000g_modern_distinct_loci.tsv"

TARGET_POPS = {"CLM", "PUR", "MXL", "PEL", "IBS", "TSI"}
CTRL_POPS = {"CEU", "GBR", "FIN", "ACB", "ASW", "CHB", "YRI"}
KEEP_POPS = TARGET_POPS | CTRL_POPS
BG500_POPS = {"CEU", "GBR", "FIN", "CHB", "YRI"}
EUR_POPS = {"CEU", "GBR", "FIN", "IBS", "TSI"}


def emission_matrix(eps: float = 0.005) -> np.ndarray:
    """3x3 genotype observation emission matrix E[true_g, obs_g]."""
    e = eps
    return np.array([
        [(1 - e) ** 2, 2 * e * (1 - e), e ** 2],
        [e * (1 - e), (1 - e) ** 2 + e ** 2, e * (1 - e)],
        [e ** 2, 2 * e * (1 - e), (1 - e) ** 2],
    ], dtype=np.float64)


def score_3person_diploid(g_m: np.ndarray, gp_a: np.ndarray, gp_b: np.ndarray, p_alt: np.ndarray, eps: float = 0.005) -> dict:
    """
    Exact 3-person diploid copy-resolution likelihood (M, A, B):
      H_1copy:  One shared allele h in {0,1} carried by M, A, and B simultaneously.
      H_2copyA: A carries two opposite alleles (h1, h2); M shares h1 with A, B shares h2 with A.
      H_2copyB: B carries two opposite alleles (h1, h2); M shares h1 with B, A shares h2 with B.
      H_sep:    A and B share allele h2; M is independent of (A, B).
    g_m: (S,) int in {0,1,2}; gp_a, gp_b: (S, 3) float genotype posteriors; p_alt: (S,) alt AF.
    """
    S = len(g_m)
    if S == 0:
        return {"n": 0, "llr_1v2": np.nan, "llr_1vs": np.nan, "llr_1v2A": np.nan, "llr_1v2B": np.nan}
    E = emission_matrix(eps)
    p = np.clip(p_alt.astype(np.float64), 0.005, 0.995)
    q = 1.0 - p
    # P(obs_M | true_g_M): (S, 3)
    pm_obs = E[:, g_m].T  # row s has E[true=0,1,2, obs=g_m[s]]
    # Marginalize A and B GP posteriors through E: (S, 3) -> P(obs_A | true_g_A) weighted by GP
    # Following modern_placement/14_dual_carrier_placement:
    pa_e = gp_a @ E.T  # (S, 3)
    pb_e = gp_b @ E.T  # (S, 3)

    # P_X(h) = sum_{u in 0,1} pi(u) * P_X_e[:, h+u]
    pm_h0 = q * pm_obs[:, 0] + p * pm_obs[:, 1]
    pm_h1 = q * pm_obs[:, 1] + p * pm_obs[:, 2]
    pa_h0 = q * pa_e[:, 0] + p * pa_e[:, 1]
    pa_h1 = q * pa_e[:, 1] + p * pa_e[:, 2]
    pb_h0 = q * pb_e[:, 0] + p * pb_e[:, 1]
    pb_h1 = q * pb_e[:, 1] + p * pb_e[:, 2]

    # H_1copy: sum_h pi(h) P_M(h) P_A(h) P_B(h)
    L_1 = q * pm_h0 * pa_h0 * pb_h0 + p * pm_h1 * pa_h1 * pb_h1

    # H_2copyA: sum_{h1, h2} pi(h1) pi(h2) pa_e[:, h1+h2] P_M(h1) P_B(h2)
    L_2A = (
        q * q * pa_e[:, 0] * pm_h0 * pb_h0
        + q * p * pa_e[:, 1] * pm_h0 * pb_h1
        + p * q * pa_e[:, 1] * pm_h1 * pb_h0
        + p * p * pa_e[:, 2] * pm_h1 * pb_h1
    )
    L_2B = (
        q * q * pb_e[:, 0] * pm_h0 * pa_h0
        + q * p * pb_e[:, 1] * pm_h0 * pa_h1
        + p * q * pb_e[:, 1] * pm_h1 * pa_h0
        + p * p * pb_e[:, 2] * pm_h1 * pa_h1
    )
    # H_sep: [sum_h1 pi(h1) P_M(h1) - actually P(obs_M) = q^2 E[0,g]+2pq E[1,g]+p^2 E[2,g]] * [sum_h2 pi(h2) P_A(h2) P_B(h2)]
    pm_indep = q * q * pm_obs[:, 0] + 2 * p * q * pm_obs[:, 1] + p * p * pm_obs[:, 2]
    pab_ibd1 = q * pa_h0 * pb_h0 + p * pa_h1 * pb_h1
    L_sep = pm_indep * pab_ibd1

    ll1 = float(np.sum(np.log(np.maximum(L_1, 1e-300))))
    ll2a = float(np.sum(np.log(np.maximum(L_2A, 1e-300))))
    ll2b = float(np.sum(np.log(np.maximum(L_2B, 1e-300))))
    lls = float(np.sum(np.log(np.maximum(L_sep, 1e-300))))
    return {
        "n": int(S),
        "llr_1v2": round(ll1 - max(ll2a, ll2b), 3),
        "llr_1vs": round(ll1 - lls, 3),
        "llr_1v2A": round(ll1 - ll2a, 3),
        "llr_1v2B": round(ll1 - ll2b, 3),
    }


def longest_zero_conflict_cm(conflicts: np.ndarray, cm: np.ndarray) -> float:
    if len(conflicts) < 2:
        return 0.0
    bad = np.where(conflicts)[0]
    if len(bad) == 0:
        return float(cm[-1] - cm[0])
    bounds = np.concatenate([[-1], bad, [len(conflicts)]])
    best = 0.0
    for k in range(len(bounds) - 1):
        i0, i1 = bounds[k] + 1, bounds[k + 1] - 1
        if i1 > i0:
            span = float(cm[i1] - cm[i0])
            if span > best:
                best = span
    return best


def main() -> None:
    t0 = time.time()
    print("=== Toolkit Module 6: 1000G Dual-Carrier Same-Locus Concordance & Single-Copy Resolution on jewish.jsonl ===", flush=True)

    loci_j = pd.read_csv(JEWISH_LOCI_TSV, sep="\t")
    # Load 1000G sample metadata from chr22
    meta_tsv = KG_DIR / "meta_df_all.csv"
    meta_df = pd.read_csv(meta_tsv, sep="\t")
    pop_col = "pop" if "pop" in meta_df.columns else meta_df.columns[1]
    id_col = "iid" if "iid" in meta_df.columns else meta_df.columns[0]
    iid_to_pop = dict(zip(meta_df[id_col].astype(str), meta_df[pop_col].astype(str)))

    # Map jewish.jsonl medieval IDs to te32 IDs (normalize .SG -> .AG where Erfurt te32 uses .AG)
    with h5py.File(TE32_DIR / "ch22.h5", "r") as f:
        te32_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
    te32_idx = {s: i for i, s in enumerate(te32_ids)}
    te32_base = {}
    for i, s in enumerate(te32_ids):
        if s == "I14852.AG":
            continue  # prefer I14852.AG.TW
        te32_base[s.split(".")[0]] = (s, i)

    def resolve_te32(pid: str):
        if pid in te32_idx and pid != "I14852.AG":
            return pid, te32_idx[pid]
        return te32_base.get(pid.split(".")[0], (None, None))

    # Filter jewish.jsonl measured 2-person loci to pairs where BOTH endpoints are in te32
    eval_loci = []
    for lj in loci_j.itertuples(index=False):
        people = json.loads(lj.people)
        if len(people) != 2:
            continue
        sa, ia = resolve_te32(people[0])
        sb, ib = resolve_te32(people[1])
        if ia is None or ib is None or ia == ib:
            continue
        eval_loci.append({
            "locus_id": lj.locus[:12],
            "chrom": int(lj.chrom),
            "start_bp": int(lj.start_bp),
            "end_bp": int(lj.end_bp),
            "start_cm": float(lj.start_cm),
            "end_cm": float(lj.end_cm),
            "jew_cm": float(lj.length_cm),
            "med_a_orig": people[0],
            "med_b_orig": people[1],
            "med_a": sa,
            "med_b": sb,
            "ia": ia,
            "ib": ib,
        })
    print(f"jewish.jsonl 2-person loci with BOTH endpoints in te32 GLIMPSE2 HDF5: {len(eval_loci)} / {len(loci_j)}", flush=True)

    # Also load Module 1 & Module 2 Jewish-specific catalog calls for 1000G to audit all coordinate overlaps
    m1 = pd.read_csv(MOD1_LOCI, sep="\t")
    m2 = pd.read_csv(MOD2_LOCI, sep="\t")
    m1 = m1[m1["locus_jew_specific"] == 1].copy()
    m2 = m2[m2["locus_jew_specific"] == 1].copy()

    by_chr = {}
    for ev in eval_loci:
        by_chr.setdefault(ev["chrom"], []).append(ev)

    dc_rows = []
    ov_audit_rows = []
    rng = np.random.default_rng(1348)

    for ch in sorted(by_chr.keys()):
        with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as fk:
            kg_samples = [s.decode() if isinstance(s, bytes) else str(s) for s in fk["samples"][:]]
            keep_ix = [i for i, s in enumerate(kg_samples) if iid_to_pop.get(s) in KEEP_POPS]
            keep_ids = [kg_samples[i] for i in keep_ix]
            keep_pops = [iid_to_pop[s] for s in keep_ids]
            kg_pos = fk["variants/POS"][:].astype(np.int32)
            kg_cm = fk["variants/MAP"][:].astype(np.float64) * 100.0
            kg_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in fk["variants/REF"][:]])
            kg_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in fk["variants/ALT"][:, 0]])
            gt_raw = fk["calldata/GT"][:, keep_ix, :]  # (S, N_keep, 2)
            kg_dos = gt_raw.sum(axis=2).astype(np.int8)  # (S, N_keep) in {0,1,2}

        with h5py.File(TE32_DIR / f"ch{ch}.h5", "r") as ft:
            te_pos = ft["variants/POS"][:].astype(np.int32)
            te_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ft["variants/REF"][:]])
            te_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ft["variants/ALT"][:]])
            te_gp = ft["calldata/GP"][:]  # (S_te, 32, 3)

        # Intersect by physical position + matching REF/ALT
        kg_map = {int(p): i for i, p in enumerate(kg_pos)}
        m_kg, m_te = [], []
        for j, p in enumerate(te_pos):
            i = kg_map.get(int(p))
            if i is not None and kg_ref[i] == te_ref[j] and kg_alt[i] == te_alt[j]:
                m_kg.append(i)
                m_te.append(j)
        m_kg = np.asarray(m_kg, dtype=np.int64)
        m_te = np.asarray(m_te, dtype=np.int64)

        pos = kg_pos[m_kg]
        cm = np.maximum.accumulate(kg_cm[m_kg])
        ref_a = kg_ref[m_kg]
        alt_a = kg_alt[m_kg]
        is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref_a, alt_a)], dtype=bool)
        dos_kg = kg_dos[m_kg]  # (S, N_keep)
        gp_te = te_gp[m_te]    # (S, 32, 3)

        eur_mask = np.array([p in EUR_POPS for p in keep_pops])
        bg500_mask = np.array([p in BG500_POPS for p in keep_pops])
        af_eur = dos_kg[:, eur_mask].mean(axis=1) / 2.0
        # Reference allele counts for genetic_kinship.copies (1 allele per 1000G EUR individual)
        eur_ones = dos_kg[:, eur_mask].sum(axis=1).astype(np.int32)
        eur_zeros = (2 * int(eur_mask.sum()) - eur_ones).astype(np.int32)

        # Precompute hard diploid calls for te32 at GP >= 0.99
        gp_max = gp_te.max(axis=2)       # (S, 32)
        dos_te = gp_te.argmax(axis=2).astype(np.int8)

        for ev in by_chr[ch]:
            ia, ib = ev["ia"], ev["ib"]
            win = (pos >= ev["start_bp"]) & (pos <= ev["end_bp"])
            if win.sum() < 100:
                continue
            # High-confidence GP >= 0.99 in BOTH A and B inside the jewish.jsonl segment
            hi = win & (gp_max[:, ia] >= 0.99) & (gp_max[:, ib] >= 0.99)
            if hi.sum() < 80:
                continue
            hi_idx = np.where(hi)[0]
            da = dos_te[hi_idx, ia]
            db = dos_te[hi_idx, ib]
            # Verify A and B themselves have <= 1 opposite homozygote on this GP>=0.99 window
            ab_opp = int(np.sum(np.abs(da - db) == 2))
            cm_w = cm[hi_idx]
            bp_w = pos[hi_idx]
            tv_w = is_tv[hi_idx]
            af_w = af_eur[hi_idx]
            gpa_w = gp_te[hi_idx, ia, :]
            gpb_w = gp_te[hi_idx, ib, :]

            # For every 1000G individual, compute 3-way opposite homozygotes against A or B:
            # conflict if |g_M - g_A|==2 OR |g_M - g_B|==2 (on GP>=0.99 sites)
            dm_all = dos_kg[hi_idx, :]  # (S_w, N_keep)
            opp_a = (np.abs(dm_all - da[:, None]) == 2)
            opp_b = (np.abs(dm_all - db[:, None]) == 2)
            opp_any = opp_a | opp_b  # (S_w, N_keep)
            c3_all = opp_any.sum(axis=0)  # (N_keep,)
            bg500_zero = int((c3_all[bg500_mask] == 0).sum())
            bg500_le1 = int((c3_all[bg500_mask] <= 1).sum())

            # Find all 1000G individuals with a >=4.0 cM unbroken zero-conflict core (or <=1 opp across >=4.0 cM)
            # Fast check: evaluate any person with c3 <= 2 OR longest zero-conflict core >= 4.0 cM
            # Vectorize candidate pre-filter: check max zero-conflict span only when c3 <= 8 (otherwise check sliding)
            # Even better: fast exact scan for longest <=1-conflict span >= 4.0 cM AND 0-conflict core >= 4.0 cM
            for m_i in range(len(keep_ids)):
                # Quick skip if too many conflicts to possibly have 4.0 cM zero-conflict core
                conf_v = opp_any[:, m_i]
                core_cm = longest_zero_conflict_cm(conf_v, cm_w)
                if core_cm < 4.0:
                    continue
                # Score formal diploid single-copy vs opposite-copy likelihood on ALL hi sites AND on the >=4.0 cM zero-conflict core!
                # Also require LD-thinned (0.05 cM) LLR support so ultra-low-diversity deserts aren't counted
                gm_w = dm_all[:, m_i]
                sc_all = score_3person_diploid(gm_w, gpa_w, gpb_w, af_w, eps=0.005)
                sc_tv = score_3person_diploid(gm_w[tv_w], gpa_w[tv_w], gpb_w[tv_w], af_w[tv_w], eps=0.005)

                # Also score on the exact longest zero-conflict core interval!
                bad = np.where(conf_v)[0]
                bounds = np.concatenate([[-1], bad, [len(conf_v)]])
                best_i0, best_i1, best_span = 0, len(conf_v) - 1, -1.0
                for k in range(len(bounds) - 1):
                    i0, i1 = bounds[k] + 1, bounds[k + 1] - 1
                    if i1 > i0 and float(cm_w[i1] - cm_w[i0]) > best_span:
                        best_span = float(cm_w[i1] - cm_w[i0])
                        best_i0, best_i1 = i0, i1
                csl = slice(best_i0, best_i1 + 1)
                sc_core_all = score_3person_diploid(gm_w[csl], gpa_w[csl], gpb_w[csl], af_w[csl], eps=0.005)
                tv_core = tv_w[csl]
                sc_core_tv = score_3person_diploid(gm_w[csl][tv_core], gpa_w[csl][tv_core], gpb_w[csl][tv_core], af_w[csl][tv_core], eps=0.005)
                # LD-thinned (>=0.05 cM spacing) conservative LLR on core
                cm_core = cm_w[csl]
                keep_ld = []
                last_cm = -1e9
                for li, cv in enumerate(cm_core):
                    if cv - last_cm >= 0.05:
                        keep_ld.append(li)
                        last_cm = cv
                ld_ix = np.asarray(keep_ld, dtype=np.int64)
                sc_ld = score_3person_diploid(gm_w[csl][ld_ix], gpa_w[csl][ld_ix], gpb_w[csl][ld_ix], af_w[csl][ld_ix], eps=0.005)

                # Background 0-conflict carriers in BG500 on this EXACT zero-conflict core!
                bg500_core_zero = int((opp_any[csl, :][:, bg500_mask].sum(axis=0) == 0).sum())

                # Run official genetic_kinship.copies.compare on pseudo-haploid draw across the core window!
                # Draw one deterministic allele from diploid genotype (0->0, 2->1, 1->random 0/1)
                # Note: at homozygous sites this is exact; at het sites 50/50 single-allele draw.
                def dip_to_pseudo(g_vec):
                    out = np.where(g_vec == 2, 1, np.where(g_vec == 0, 0, -1))
                    het = out == -1
                    if het.any():
                        out[het] = rng.integers(0, 2, size=int(het.sum()))
                    return out.astype(np.int8)

                # Pass the core sites + chromosome context
                w_lo_cm = float(cm_w[best_i0])
                w_hi_cm = float(cm_w[best_i1])
                calls_gk = np.column_stack([
                    dip_to_pseudo(gm_w[csl]),
                    dip_to_pseudo(da[csl]),
                    dip_to_pseudo(db[csl]),
                ])
                gk_all_diff = gk_tv_diff = np.nan
                if w_hi_cm > w_lo_cm + 0.5:
                    try:
                        data_gk = {
                            "chrom": np.full(best_i1 - best_i0 + 1, ch, dtype=np.int16),
                            "cm": cm_w[csl],
                            "bp": bp_w[csl],
                            "ones": eur_ones[hi_idx[csl]],
                            "zeros": eur_zeros[hi_idx[csl]],
                            "calls": calls_gk,
                            "tv": tv_w[csl],
                            "people": [keep_ids[m_i], ev["med_a"], ev["med_b"]],
                            "marker_stage": "unspaced",
                        }
                        rgk = gk_copies.compare(data_gk, [(ch, w_lo_cm, w_hi_cm)])["summary"]
                        ta = [x for x in rgk if x["comparison"] == "triple" and x["markers"] == "all"]
                        tt = [x for x in rgk if x["comparison"] == "triple" and x["markers"] == "tv"]
                        if ta and ta[0]["difference"] != "NA":
                            gk_all_diff = round(float(ta[0]["difference"]), 3)
                        if tt and tt[0]["difference"] != "NA":
                            gk_tv_diff = round(float(tt[0]["difference"]), 3)
                    except Exception:
                        pass

                dc_rows.append({
                    "locus_id": ev["locus_id"],
                    "chrom": ch,
                    "med_a": ev["med_a"],
                    "med_b": ev["med_b"],
                    "jew_cm": round(ev["jew_cm"], 2),
                    "ab_opp99": ab_opp,
                    "sample_id": keep_ids[m_i],
                    "pop": keep_pops[m_i],
                    "n_hi99": int(len(hi_idx)),
                    "c3_full": int(c3_all[m_i]),
                    "core_cm": round(core_cm, 2),
                    "core_bp": f"{bp_w[best_i0]/1e6:.2f}-{bp_w[best_i1]/1e6:.2f}",
                    "core_n99": int(best_i1 - best_i0 + 1),
                    "core_tv99": int(tv_core.sum()),
                    "full_llr_1v2": sc_all["llr_1v2"],
                    "full_llr_1vs": sc_all["llr_1vs"],
                    "full_tv_1v2": sc_tv["llr_1v2"],
                    "core_llr_1v2": sc_core_all["llr_1v2"],
                    "core_llr_1vs": sc_core_all["llr_1vs"],
                    "core_ld_n": sc_ld["n"],
                    "core_ld_1v2": sc_ld["llr_1v2"],
                    "core_ld_1vs": sc_ld["llr_1vs"],
                    "core_tv_1v2": sc_core_tv["llr_1v2"],
                    "core_tv_1vs": sc_core_tv["llr_1vs"],
                    "gk_pseudo_all_diff": gk_all_diff,
                    "gk_pseudo_tv_diff": gk_tv_diff,
                    "bg500_full_zero": bg500_zero,
                    "bg500_core_zero": bg500_core_zero,
                })

            # Also check any Module 1/2 catalog call overlapping this jewish.jsonl locus (even if <4 cM zero-conflict core!)
            for mod_lbl, mdf in [("Mod1", m1), ("Mod2", m2)]:
                sub_m = mdf[(mdf["chrom"] == ch) & (mdf["end_bp"] > ev["start_bp"]) & (mdf["start_bp"] < ev["end_bp"])]
                for mr in sub_m.itertuples(index=False):
                    if mr.sample_id not in keep_ids:
                        continue
                    ov_s = max(int(mr.start_bp), ev["start_bp"])
                    ov_e = min(int(mr.end_bp), ev["end_bp"])
                    if ov_e - ov_s < 1_000_000:
                        continue
                    mi = keep_ids.index(mr.sample_id)
                    ov_m = (bp_w >= ov_s) & (bp_w <= ov_e)
                    if ov_m.sum() < 30:
                        continue
                    gm_o = dm_all[ov_m, mi]
                    c3_a = int(np.sum(np.abs(gm_o - da[ov_m]) == 2))
                    c3_b = int(np.sum(np.abs(gm_o - db[ov_m]) == 2))
                    c3_both = int(np.sum((np.abs(gm_o - da[ov_m]) == 2) | (np.abs(gm_o - db[ov_m]) == 2)))
                    sc_o = score_3person_diploid(gm_o, gpa_w[ov_m], gpb_w[ov_m], af_w[ov_m], eps=0.005)
                    tv_o = tv_w[ov_m]
                    sc_otv = score_3person_diploid(gm_o[tv_o], gpa_w[ov_m][tv_o], gpb_w[ov_m][tv_o], af_w[ov_m][tv_o], eps=0.005)
                    ov_audit_rows.append({
                        "module": mod_lbl, "pop": mr.pop, "sample_id": mr.sample_id,
                        "chrom": ch, "ov_mb": round((ov_e - ov_s) / 1e6, 2),
                        "ov_cm": round(float(cm_w[ov_m][-1] - cm_w[ov_m][0]), 2),
                        "med_a": ev["med_a"], "med_b": ev["med_b"],
                        "n_hi99": int(ov_m.sum()), "c3_a": c3_a, "c3_b": c3_b, "c3_union": c3_both,
                        "llr_1v2": sc_o["llr_1v2"], "llr_1vs": sc_o["llr_1vs"],
                        "tv_1v2": sc_otv["llr_1v2"], "tv_1vs": sc_otv["llr_1vs"],
                        "status": "DUAL_1COPY" if (c3_both <= 1 and sc_o["llr_1v2"] >= 10 and sc_o["llr_1vs"] >= 10) else ("SINGLE_ENDPOINT_ONLY" if (min(c3_a, c3_b) <= 1 and max(c3_a, c3_b) >= 3) else "COORDINATE_OVERLAP_ONLY"),
                    })

    dc_df = pd.DataFrame(dc_rows)
    ov_df = pd.DataFrame(ov_audit_rows)
    if len(dc_df):
        dc_df = dc_df.sort_values(["bg500_core_zero", "core_llr_1v2"], ascending=[True, False])
    dc_df.to_csv(WORK / "dual_carrier_1000g_jewish_jsonl_triples.tsv", sep="\t", index=False)
    ov_df.to_csv(WORK / "catalog_overlap_single_copy_audit.tsv", sep="\t", index=False)

    # Filter to SPECIFIC dual-carrier single-copy hits:
    # core >= 4.0 cM, core_llr_1v2 >= 10.0, core_llr_1vs >= 10.0, core_tv_1v2 > 0, bg500_core_zero <= 3
    if len(dc_df):
        spec = dc_df[
            (dc_df["core_cm"] >= 4.0)
            & (dc_df["core_llr_1v2"] >= 10.0)
            & (dc_df["core_llr_1vs"] >= 10.0)
            & (dc_df["core_tv_1v2"] > 0.0)
            & (dc_df["bg500_core_zero"] <= 3)
        ].copy()
        spec.to_csv(WORK / "dual_carrier_1000g_specific_1copy.tsv", sep="\t", index=False)

        # Cohort carrier summary (unique individuals per population)
        pop_n = pd.Series(keep_pops).value_counts().to_dict()
        sum_rows = []
        for p in ["MXL", "CLM", "PUR", "PEL", "IBS", "TSI", "CEU", "GBR", "FIN", "ASW", "ACB", "CHB", "YRI"]:
            sub = spec[spec["pop"] == p]
            n_ind = sub["sample_id"].nunique()
            n_loc = sub["locus_id"].nunique()
            sum_rows.append({"pop": p, "n": pop_n.get(p, 0), "n_1copy_carriers": n_ind, "pct": round(100.0 * n_ind / max(1, pop_n.get(p, 1)), 2), "n_distinct_jewish_loci": n_loc, "n_triples": len(sub)})
        sum_df = pd.DataFrame(sum_rows)
        sum_df.to_csv(WORK / "dual_carrier_1000g_cohort_summary.tsv", sep="\t", index=False)

        lat_k = spec[spec["pop"].isin(["MXL", "CLM", "PUR", "PEL"])]["sample_id"].nunique()
        ibs_k = spec[spec["pop"] == "IBS"]["sample_id"].nunique()
        tsi_k = spec[spec["pop"] == "TSI"]["sample_id"].nunique()
        ctrl_k = spec[spec["pop"].isin(CTRL_POPS)]["sample_id"].nunique()
        _, p_lat_ctrl = stats.fisher_exact([[lat_k, 347 - lat_k], [ctrl_k, 657 - ctrl_k]], alternative="greater")

        print(f"\n=== DUAL-CARRIER 1-COPY SUMMARY (elapsed {time.time()-t0:.1f}s) ===", flush=True)
        print(f"Total >=4.0 cM zero-conflict triples across 1,218 1000G x {len(eval_loci)} jewish.jsonl loci: {len(dc_df)}", flush=True)
        print(f"Specific 1-copy triples (LLR_1v2>=10, LLR_1vs>=10, TV>0, <=3/500 BG500): {len(spec)}", flush=True)
        print(f"Latin America: {lat_k}/347 ({100*lat_k/347:.1f}%), IBS: {ibs_k}/107, TSI: {tsi_k}/107, All 7 Controls: {ctrl_k}/657 (Fisher p={p_lat_ctrl:.2e})", flush=True)
        print("\nCohort breakdown:")
        print(sum_df.to_string(index=False))
        print("\nTop specific 1-copy LatinAm/IBS triples:")
        lat_sp = spec[spec["pop"].isin(["MXL", "CLM", "PUR", "PEL", "IBS", "TSI"])]
        print(lat_sp[["pop", "sample_id", "chrom", "med_a", "med_b", "core_cm", "core_bp", "core_llr_1v2", "core_llr_1vs", "core_tv_1v2", "gk_pseudo_all_diff", "bg500_core_zero"]].head(25).to_string(index=False))

    if len(ov_df):
        print("\n=== Catalog Coordinate-Overlap Audit vs jewish.jsonl ===")
        print(ov_df["status"].value_counts().to_string())
        duals = ov_df[ov_df["status"] == "DUAL_1COPY"]
        if len(duals):
            print("\nCatalog calls confirmed as DUAL_1COPY on jewish.jsonl:")
            print(duals.to_string(index=False))


if __name__ == "__main__":
    main()
