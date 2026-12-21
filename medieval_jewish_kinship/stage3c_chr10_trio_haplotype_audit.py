#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 3c (Zero-Download Audit on geekom):
Forensic 3-Way Single-Copy Haplotype Audit of ROQ4 (1348 CE Tàrrega West), I13862.AG (Erfurt-EU),
and I14738 (Erfurt-EU, both .AG capture & .SG shotgun) across chr10: 79,258,451-92,472,343
(102.03-118.43 cM, 16.40 cM overlap flagged by historical_network/06_replay).

Tests all 8 exact 3-individual Mendelian diploid sharing configurations (unrelated, 1-pair only,
2-pair opposite-copy hubs, cyclic 3-haplotype triangle with no common copy, and single shared
haplotype copy H*), checks phased haplotype identity in sliding windows across chr10:70-100 Mb,
verifies imputation-free raw AADR 2M pairwise & 3-way disagreement across both I14738.AG and
I14738.SG, and screens all 31 unique medieval te32 genomes + 17 Stage 4b genomes for H* carriers.

Outputs:
  - outputs/stage3c_chr10_trio_models.tsv
  - outputs/stage3c_chr10_trio_raw_and_windows.tsv
  - outputs/stage3c_chr10_haplotype_carriers.tsv
"""
from __future__ import annotations

import itertools
import math
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

TE32_H5_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
TE32_IBD_TSV = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "outputs" / "ancibd_segments_te32.tsv"
S4B_NPZ_DIR = WORK / "stage4b" / "imputed_npz"
S4B_QC_TSV = OUT / "stage4b_imputation_qc.tsv"
HIST_NPZ = WORK / "medieval_jewish_and_hist_2m.npz"
ROSTER_TSV = OUT / "historical_roster.tsv"

TARGET_CH = 10
WIN_SBP = 79_258_451
WIN_EBP = 92_472_343
TRIO = ("ROQ4", "I13862.AG", "I14738.AG")


def build_3way_emission_tables(p: np.ndarray, eps: float = 0.005) -> dict[str, np.ndarray]:
    """
    Exact 3-individual diploid genotype probabilities P(gA, gB, gC | model, p) with shape (M, 3, 3, 3)
    for all 8 canonical 3-person IBD1 sharing configurations (ignoring IBD2 since pairs are unrelated/distant):
      - M0_Unrelated:           (0,1), (2,3), (4,5)  [6 founder haps]
      - M1_AB_only:             (0,1), (0,2), (3,4)  [5 founder haps, ROQ4-I13862 only]
      - M1_AC_only:             (0,1), (2,3), (0,4)  [5 founder haps, ROQ4-I14738 only]
      - M1_BC_only:             (0,1), (2,3), (2,4)  [5 founder haps, I13862-I14738 only]
      - M2_Hub_A_opp_copies:    (0,1), (0,2), (1,3)  [4 founder haps, ROQ4 shares opp copies with B & C; B-C IBD0]
      - M2_Hub_B_opp_copies:    (0,1), (0,2), (2,3)  [4 founder haps, I13862 shares opp copies with A & C; A-C IBD0]
      - M2_Hub_C_opp_copies:    (0,2), (1,3), (0,1)  [4 founder haps, I14738 shares opp copies with A & B; A-B IBD0]
      - M2_Cyclic_3Haps_NoH1:   (0,1), (0,2), (1,2)  [3 founder haps, every pair IBD1, ZERO common copy!]
      - M3_Single_Shared_Copy:  (0,1), (0,2), (0,3)  [4 founder haps, ONE common copy H*=0 in all three!]
    Applies independent per-individual genotype error mixture (1-eps)*exact + eps*HWE to avoid -inf.
    """
    M = p.size
    q = 1.0 - p
    # Base HWE genotype distribution (M, 3)
    hwe = np.stack([q * q, 2.0 * p * q, p * p], axis=1)
    # Unrelated 3-way HWE (M, 3, 3, 3)
    P_unrel = hwe[:, :, None, None] * hwe[:, None, :, None] * hwe[:, None, None, :]

    specs = {
        "M0_Unrelated":          ((0, 1), (2, 3), (4, 5)),
        "M1_AB_ROQ4_I13862":     ((0, 1), (0, 2), (3, 4)),
        "M1_AC_ROQ4_I14738":     ((0, 1), (2, 3), (0, 4)),
        "M1_BC_I13862_I14738":   ((0, 1), (2, 3), (2, 4)),
        "M2_Hub_ROQ4_OppCopies": ((0, 1), (0, 2), (1, 3)),
        "M2_Hub_I13862_OppCop":  ((0, 1), (0, 2), (2, 3)),
        "M2_Hub_I14738_OppCop":  ((0, 2), (1, 3), (0, 1)),
        "M2_Cyclic_NoShared1":   ((0, 1), (0, 2), (1, 2)),
        "M3_Single_Shared_Copy": ((0, 1), (0, 2), (0, 3)),
    }

    out = {}
    for mname, ((a1, a2), (b1, b2), (c1, c2)) in specs.items():
        if mname == "M0_Unrelated":
            out[mname] = P_unrel
            continue
        k_haps = max(a1, a2, b1, b2, c1, c2) + 1
        P = np.zeros((M, 3, 3, 3), dtype=np.float64)
        for bits in itertools.product((0, 1), repeat=k_haps):
            n1 = sum(bits)
            n0 = k_haps - n1
            prob = (p ** n1) * (q ** n0)
            ga = bits[a1] + bits[a2]
            gb = bits[b1] + bits[b2]
            gc = bits[c1] + bits[c2]
            P[:, ga, gb, gc] += prob
        # Smooth with small genotyping error eps (per-site mixture with HWE, plus tiny floor)
        P_sm = (1.0 - eps) * P + eps * P_unrel
        out[mname] = np.maximum(P_sm, 1e-12)
    return out


def classify_3way_genotypes(ga: np.ndarray, gb: np.ndarray, gc: np.ndarray) -> dict[str, int]:
    """Classify 3-way diploid genotypes into exact Mendelian categories."""
    mn = np.minimum(np.minimum(ga, gb), gc)
    mx = np.maximum(np.maximum(ga, gb), gc)
    n_het = (ga == 1).astype(int) + (gb == 1).astype(int) + (gc == 1).astype(int)
    opp_hom = (mn == 0) & (mx == 2)
    same_3hom = ((ga == 0) & (gb == 0) & (gc == 0)) | ((ga == 2) & (gb == 2) & (gc == 2))
    two_hom_one_het = (~opp_hom) & (n_het == 1)
    one_hom_two_het = (~opp_hom) & (n_het == 2)
    all_3het = (n_het == 3)
    return {
        "n_sites": int(ga.size),
        "opp_hom": int(opp_hom.sum()),
        "same_3hom": int(same_3hom.sum()),
        "two_hom_one_het": int(two_hom_one_het.sum()),
        "one_hom_two_het": int(one_hom_two_het.sum()),
        "all_3het": int(all_3het.sum()),
        "forbidden_under_cyclic": int((two_hom_one_het | all_3het).sum()),
    }


def block_jk_ratio_z(in_mask: np.ndarray, out_mask: np.ndarray, diff: np.ndarray, blk: np.ndarray) -> tuple[int, int, float, float, float, float]:
    n_in, n_out = int(in_mask.sum()), int(out_mask.sum())
    if n_in < 10 or n_out < 50:
        return n_in, n_out, float("nan"), float("nan"), float("nan"), float("nan")
    p_in = float(diff[in_mask].mean())
    p_out = float(diff[out_mask].mean())
    rat = p_in / p_out if p_out > 0 else float("nan")
    use = in_mask | out_mask
    blks = blk[use]
    uniq, inv = np.unique(blks, return_inverse=True)
    nb = uniq.size
    if nb < 10:
        se = math.sqrt(max(1e-12, p_out * (1.0 - p_out) / n_in))
        return n_in, n_out, p_in, p_out, rat, (p_out - p_in) / se
    mi_u = in_mask[use].astype(np.float64)
    mo_u = out_mask[use].astype(np.float64)
    di_u = diff[use].astype(np.float64)
    in_n_b = np.bincount(inv, weights=mi_u, minlength=nb)
    in_d_b = np.bincount(inv, weights=mi_u * di_u, minlength=nb)
    out_n_b = np.bincount(inv, weights=mo_u, minlength=nb)
    out_d_b = np.bincount(inv, weights=mo_u * di_u, minlength=nb)
    tot_in_n, tot_in_d = in_n_b.sum(), in_d_b.sum()
    tot_out_n, tot_out_d = out_n_b.sum(), out_d_b.sum()
    est = []
    for k in range(nb):
        ni = tot_in_n - in_n_b[k]
        no = tot_out_n - out_n_b[k]
        if ni > 0 and no > 0:
            est.append((tot_out_d - out_d_b[k]) / no - (tot_in_d - in_d_b[k]) / ni)
    est_a = np.array(est, dtype=np.float64)
    m_est = est_a.mean()
    jk_var = (len(est_a) - 1.0) / len(est_a) * float(np.sum((est_a - m_est) ** 2))
    z = (p_out - p_in) / math.sqrt(max(jk_var, 1e-12))
    return n_in, n_out, p_in, p_out, rat, z


def main() -> None:
    print("=== Stage 3c: Forensic 3-Way Haplotype Audit of ROQ4 x I13862.AG x I14738 on chr10:79.26-92.47 Mb ===", flush=True)

    # 0. Check archived Study 3 ancIBD segments for the trio on chr10
    if TE32_IBD_TSV.exists():
        ibd = pd.read_csv(TE32_IBD_TSV, sep="\t")
        tset = set(TRIO)
        sub_ibd = ibd[(ibd["ch"] == TARGET_CH) & (ibd["iid1"].isin(tset)) & (ibd["iid2"].isin(tset))]
        print("\n[Archived Study 3 ancIBD segments on chr10 for ROQ4 / I13862.AG / I14738.AG]:", flush=True)
        for r in sub_ibd.itertuples(index=False):
            lcm = float(r.lengthM) * 100.0
            dens = float(r.length) / lcm if lcm > 0 else 0.0
            print(f"  {r.iid1} x {r.iid2}: {r.StartBP:,}-{r.EndBP:,} ({r.StartM*100:.2f}-{r.EndM*100:.2f} cM, L={lcm:.2f} cM, nSNPs={r.length}, {dens:.1f} SNPs/cM)", flush=True)

    # 1. Load chr10 + genome-wide outside baseline from te32 HDF5s
    with h5py.File(str(TE32_H5_DIR / f"ch{TARGET_CH}.h5"), "r") as f10:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in f10["samples"][:]]
        pos10 = f10["variants/POS"][:]
        cm10 = f10["variants/MAP"][:].astype(np.float64) * 100.0
        if float(cm10.max()) > 1000.0:
            cm10 /= 100.0
        af10 = f10["variants/AF_ALL"][:].astype(np.float64)
        ref10 = f10["variants/REF"][:].astype(str)
        alt10 = f10["variants/ALT"][:].astype(str)
        gt10 = f10["calldata/GT"][:]  # (N, 32, 2)
        gp10 = f10["calldata/GP"][:]  # (N, 32, 3)

    idx_map = {s: i for i, s in enumerate(s32)}
    iA, iB, iC = idx_map[TRIO[0]], idx_map[TRIO[1]], idx_map[TRIO[2]]
    tv_pairs = {"AC", "CA", "GT", "TG", "AT", "TA", "CG", "GC"}
    is_tv10 = np.array([(r + a) in tv_pairs for r, a in zip(ref10, alt10)], dtype=bool)

    in_win = (pos10 >= WIN_SBP) & (pos10 <= WIN_EBP)
    gp99_all3 = (np.max(gp10[:, iA, :], axis=1) >= 0.99) & (np.max(gp10[:, iB, :], axis=1) >= 0.99) & (np.max(gp10[:, iC, :], axis=1) >= 0.99)
    dosA = np.argmax(gp10[:, iA, :], axis=1)
    dosB = np.argmax(gp10[:, iB, :], axis=1)
    dosC = np.argmax(gp10[:, iC, :], axis=1)

    # Also collect genome-wide outside chr10 window baseline (chr1..22 excluding chr10:79.26-92.47 Mb)
    gw_ga, gw_gb, gw_gc, gw_af, gw_tv = [], [], [], [], []
    for ch in range(1, 23):
        with h5py.File(str(TE32_H5_DIR / f"ch{ch}.h5"), "r") as fc:
            pos_c = fc["variants/POS"][:]
            af_c = fc["variants/AF_ALL"][:].astype(np.float64)
            cm_c = fc["variants/MAP"][:].astype(np.float64) * 100.0
            if float(cm_c.max()) > 1000.0:
                cm_c /= 100.0
            ref_c = fc["variants/REF"][:].astype(str)
            alt_c = fc["variants/ALT"][:].astype(str)
            srt_idx = sorted([iA, iB, iC])
            gp_raw = fc["calldata/GP"][:, srt_idx, :]
            gp_c = np.stack([gp_raw[:, srt_idx.index(iA), :], gp_raw[:, srt_idx.index(iB), :], gp_raw[:, srt_idx.index(iC), :]], axis=1)
        m_ok = (np.max(gp_c[:, 0, :], axis=1) >= 0.99) & (np.max(gp_c[:, 1, :], axis=1) >= 0.99) & (np.max(gp_c[:, 2, :], axis=1) >= 0.99) & (af_c >= 0.05) & (af_c <= 0.95)
        if ch == TARGET_CH:
            m_ok &= ~((pos_c >= WIN_SBP - 5_000_000) & (pos_c <= WIN_EBP + 5_000_000))
        # LD-thin at >= 0.25 cM for quick clean outside baseline (~12k independent SNPs)
        idx_c = np.flatnonzero(m_ok)
        sel = []
        last = -1e9
        for k in idx_c:
            if cm_c[k] - last >= 0.25:
                sel.append(k)
                last = cm_c[k]
        if sel:
            sel_a = np.array(sel, dtype=np.int64)
            gw_ga.append(np.argmax(gp_c[sel_a, 0, :], axis=1))
            gw_gb.append(np.argmax(gp_c[sel_a, 1, :], axis=1))
            gw_gc.append(np.argmax(gp_c[sel_a, 2, :], axis=1))
            gw_af.append(af_c[sel_a])
            gw_tv.append(np.array([(ref_c[k] + alt_c[k]) in tv_pairs for k in sel_a], dtype=bool))

    gw_ga = np.concatenate(gw_ga); gw_gb = np.concatenate(gw_gb); gw_gc = np.concatenate(gw_gc)
    gw_af = np.concatenate(gw_af); gw_tv = np.concatenate(gw_tv)

    # Evaluate exact 3-way Mendelian contingency & 9-model LLRs on:
    # (a) ALL polymorphic (MAF>=0.05) GP>=0.99 sites inside chr10:79.26-92.47 Mb
    # (b) LD-thinned (>=0.05 cM) GP>=0.99 sites inside chr10:79.26-92.47 Mb (primary independent likelihood)
    # (c) Transversions only inside chr10:79.26-92.47 Mb
    # (d) Genome-wide outside baseline (LD-thinned >=0.25 cM)
    in_poly = in_win & gp99_all3 & (af10 >= 0.05) & (af10 <= 0.95)
    idx_in = np.flatnonzero(in_poly)
    sel_ld = []
    last = -1e9
    for k in idx_in:
        if cm10[k] - last >= 0.05:
            sel_ld.append(k)
            last = cm10[k]
    idx_in_ld = np.array(sel_ld, dtype=np.int64)
    idx_in_tv = np.flatnonzero(in_poly & is_tv10)

    model_rows = []
    subsets = [
        ("IN_WIN_ALL_POLY", dosA[idx_in], dosB[idx_in], dosC[idx_in], af10[idx_in]),
        ("IN_WIN_LD005cM",  dosA[idx_in_ld], dosB[idx_in_ld], dosC[idx_in_ld], af10[idx_in_ld]),
        ("IN_WIN_TV_POLY",  dosA[idx_in_tv], dosB[idx_in_tv], dosC[idx_in_tv], af10[idx_in_tv]),
        ("OUTSIDE_GW_LD",   gw_ga, gw_gb, gw_gc, gw_af),
    ]
    print("\n=== 1. 3-WAY DIPLOID CONTINGENCY & EXACT 9-MODEL LIKELIHOODS (GP>=0.99, MAF>=0.05) ===", flush=True)
    for sname, ga, gb, gc, af_s in subsets:
        cats = classify_3way_genotypes(ga, gb, gc)
        P_tab = build_3way_emission_tables(af_s, eps=0.005)
        lls = {}
        ar = np.arange(ga.size)
        for mname, P in P_tab.items():
            lls[mname] = float(np.sum(np.log(P[ar, ga, gb, gc])))
        ll0 = lls["M0_Unrelated"]
        best_m = max(lls, key=lls.get)
        # Posterior assuming uniform prior over 9 models (only meaningful on LD-thinned independent subset!)
        max_ll = max(lls.values())
        exps = {k: math.exp(max(-700.0, v - max_ll)) for k, v in lls.items()}
        zsum = sum(exps.values())
        print(
            f"  [{sname}] n={cats['n_sites']:,} | opp_hom={cats['opp_hom']} ({cats['opp_hom']/max(1,cats['n_sites'])*100:.2f}%) | "
            f"same3hom={cats['same_3hom']} | 2hom+1het={cats['two_hom_one_het']} | 1hom+2het={cats['one_hom_two_het']} | "
            f"all3het={cats['all_3het']} | forbidden_cyclic={cats['forbidden_under_cyclic']} ({cats['forbidden_under_cyclic']/max(1,cats['n_sites'])*100:.1f}%)",
            flush=True,
        )
        print(
            f"    LLR vs Unrel: M3_SingleCopy={lls['M3_Single_Shared_Copy']-ll0:+.1f} | "
            f"M2_Cyclic={lls['M2_Cyclic_NoShared1']-ll0:+.1f} | "
            f"M2_HubROQ4={lls['M2_Hub_ROQ4_OppCopies']-ll0:+.1f} | "
            f"M1_AB={lls['M1_AB_ROQ4_I13862']-ll0:+.1f} | M1_AC={lls['M1_AC_ROQ4_I14738']-ll0:+.1f} | M1_BC={lls['M1_BC_I13862_I14738']-ll0:+.1f} | "
            f"BEST={best_m}",
            flush=True,
        )
        for mname, ll in lls.items():
            model_rows.append({
                "subset": sname, "model": mname, **cats,
                "loglik": round(ll, 3), "llr_vs_unrel": round(ll - ll0, 3),
                "llr_m3_minus_model": round(lls["M3_Single_Shared_Copy"] - ll, 3),
                "post_uniform": round(exps[mname] / zsum, 6),
            })

    pd.DataFrame(model_rows).to_csv(OUT / "stage3c_chr10_trio_models.tsv", sep="\t", index=False)

    # 2. Phased haplotype identity across 2 cM sliding windows on chr10: 70-100 Mb (92-126 cM)
    # Check which phased hap of ROQ4 (h0 vs h1) matches I13862 (h0 vs h1) AND I14738 (h0 vs h1) simultaneously!
    rw_rows = []
    scan_mask = (pos10 >= 70_000_000) & (pos10 <= 100_000_000) & gp99_all3 & (af10 >= 0.05) & (af10 <= 0.95)
    cm_start = float(cm10[scan_mask].min())
    cm_end = float(cm10[scan_mask].max())
    print("\n=== 2. PHASED HAPLOTYPE COPY IDENTITY (2 cM WINDOWS ACROSS chr10:70-100 Mb) ===", flush=True)
    w_cm = math.floor(cm_start)
    while w_cm + 2.0 <= cm_end + 0.5:
        wm = scan_mask & (cm10 >= w_cm) & (cm10 < w_cm + 2.0)
        idx_w = np.flatnonzero(wm)
        if idx_w.size >= 40:
            ga, gb, gc = dosA[idx_w], dosB[idx_w], dosC[idx_w]
            # Phased haplotypes (0 or 1)
            ha = gt10[idx_w, iA, :]  # (k, 2)
            hb = gt10[idx_w, iB, :]
            hc = gt10[idx_w, iC, :]
            # Pairwise min haplotype mismatch & which hap of ROQ4 matches B vs C
            mm_ab = {(p, q): float((ha[:, p] != hb[:, q]).mean()) for p in (0, 1) for q in (0, 1)}
            mm_ac = {(p, q): float((ha[:, p] != hc[:, q]).mean()) for p in (0, 1) for q in (0, 1)}
            mm_bc = {(p, q): float((hb[:, p] != hc[:, q]).mean()) for p in (0, 1) for q in (0, 1)}
            best_ab = min(mm_ab, key=mm_ab.get)
            best_ac = min(mm_ac, key=mm_ac.get)
            best_bc = min(mm_bc, key=mm_bc.get)
            # Best 3-way single-copy phased match: min over (p,q,r) of max(ha_p!=hb_q, ha_p!=hc_r, hb_q!=hc_r)
            best3_mm = 1.0
            best3_trip = (0, 0, 0)
            for p in (0, 1):
                for q in (0, 1):
                    for r in (0, 1):
                        # Fraction of sites where all 3 phased alleles are NOT identical
                        d3_ph = float(((ha[:, p] != hb[:, q]) | (ha[:, p] != hc[:, r])).mean())
                        if d3_ph < best3_mm:
                            best3_mm = d3_ph
                            best3_trip = (p, q, r)
            # Check whether ROQ4 uses SAME phased copy for B and C (best_ab[0] == best_ac[0])
            same_roq4_copy = bool(best_ab[0] == best_ac[0] and best_ab[1] == best_bc[0] and best_ac[1] == best_bc[1])
            cats_w = classify_3way_genotypes(ga, gb, gc)
            # LD-thin 0.05 cM inside window for LLR
            sel_w = []
            lst = -1e9
            for j_i, k_i in enumerate(idx_w):
                if cm10[k_i] - lst >= 0.05:
                    sel_w.append(j_i)
                    lst = cm10[k_i]
            sw = np.array(sel_w, dtype=np.int64)
            Pt = build_3way_emission_tables(af10[idx_w[sw]], eps=0.005)
            ar_w = np.arange(sw.size)
            ll_m3 = float(np.sum(np.log(Pt["M3_Single_Shared_Copy"][ar_w, ga[sw], gb[sw], gc[sw]])))
            ll_m2c = float(np.sum(np.log(Pt["M2_Cyclic_NoShared1"][ar_w, ga[sw], gb[sw], gc[sw]])))
            ll_m0 = float(np.sum(np.log(Pt["M0_Unrelated"][ar_w, ga[sw], gb[sw], gc[sw]])))
            in_core = bool(pos10[idx_w[-1]] >= WIN_SBP and pos10[idx_w[0]] <= WIN_EBP)
            rw_rows.append({
                "record_type": "WINDOW_2CM",
                "label": f"chr10:{pos10[idx_w[0]]/1e6:.2f}-{pos10[idx_w[-1]]/1e6:.2f}Mb",
                "in_16cM_overlap": in_core,
                "start_cm": round(float(cm10[idx_w[0]]), 2), "end_cm": round(float(cm10[idx_w[-1]]), 2),
                "n_sites": int(idx_w.size), "opp_hom": cats_w["opp_hom"],
                "forbid_cyclic": cats_w["forbidden_under_cyclic"],
                "phased_mm_ab": round(mm_ab[best_ab], 4), "phased_mm_ac": round(mm_ac[best_ac], 4),
                "phased_mm_bc": round(mm_bc[best_bc], 4), "phased_3way_mm": round(best3_mm, 4),
                "phased_triplet": f"{best3_trip[0]}/{best3_trip[1]}/{best3_trip[2]}",
                "same_copy_consistent": same_roq4_copy,
                "llr_m3_vs_m0": round(ll_m3 - ll_m0, 2), "llr_m3_vs_cyclic": round(ll_m3 - ll_m2c, 2),
                "raw_ratio_all": np.nan, "raw_z_all": np.nan, "raw_ratio_tv": np.nan, "raw_z_tv": np.nan,
            })
            flag = "<<< IN 16.4cM" if in_core else ""
            print(
                f"  {cm10[idx_w[0]]:6.2f}-{cm10[idx_w[-1]]:6.2f} cM ({pos10[idx_w[0]]/1e6:5.2f}-{pos10[idx_w[-1]]/1e6:5.2f} Mb) | "
                f"n={idx_w.size:3d} opp={cats_w['opp_hom']:2d} | 3way_ph_mm={best3_mm:.4f} ({best3_trip}) same={str(same_roq4_copy):5s} | "
                f"LLR(M3/M0)={ll_m3-ll_m0:+6.1f} LLR(M3/Cyc)={ll_m3-ll_m2c:+6.1f} {flag}",
                flush=True,
            )
        w_cm += 2.0

    # 3. Imputation-free raw AADR 2M audit (BOTH I14738.AG capture AND I14738.SG shotgun!)
    print("\n=== 3. IMPUTATION-FREE RAW AADR 2M AUDIT (PAIRWISE & 3-WAY DISAGREEMENT D3) ===", flush=True)
    need_raw = ["ROQ4", "I13862.AG", "I14738.AG", "I14738.SG"]
    with np.load(str(HIST_NPZ), allow_pickle=True) as z:
        gids_all = [str(x) for x in z["genetic_id"]]
        gid_idx = {g: i for i, g in enumerate(gids_all)}
        packed = z["packed_mat"]
        a_chr = z["chrom"].astype(np.int16)
        a_bp = z["bp37"].astype(np.int32)
        a_tv = z["is_tv"].astype(bool)
        n_snp = a_chr.size
        buf = np.empty(packed.shape[1] * 4, dtype=np.uint8)
        raw_g = {}
        for g in need_raw:
            b = packed[gid_idx[g]]
            buf[0::4] = (b >> 6) & 3
            buf[1::4] = (b >> 4) & 3
            buf[2::4] = (b >> 2) & 3
            buf[3::4] = b & 3
            raw_g[g] = buf[:n_snp].copy()

    clean_m = ~(((a_chr == 6) & (a_bp >= 25_000_000) & (a_bp <= 35_000_000)) | ((a_chr == 8) & (a_bp >= 7_000_000) & (a_bp <= 13_000_000)))
    in_raw = (a_chr == TARGET_CH) & (a_bp >= WIN_SBP) & (a_bp <= WIN_EBP)
    out_raw = clean_m & (~((a_chr == TARGET_CH) & (a_bp >= WIN_SBP - 5_000_000) & (a_bp <= WIN_EBP + 5_000_000)))
    blk5 = a_chr.astype(np.int64) * 1000 + (a_bp // 5_000_000)

    pair_tests = [
        ("ROQ4", "I13862.AG"),
        ("ROQ4", "I14738.AG"),
        ("ROQ4", "I14738.SG"),
        ("I13862.AG", "I14738.AG"),
        ("I13862.AG", "I14738.SG"),
        ("I14738.AG", "I14738.SG"),  # self-replicate sanity check!
    ]
    for u, v in pair_tests:
        gu, gv = raw_g[u], raw_g[v]
        ok = ((gu == 0) | (gu == 2)) & ((gv == 0) | (gv == 2))
        diff = (gu != gv).astype(np.float64)
        na, _, pia, poa, ra, za = block_jk_ratio_z(in_raw & ok, out_raw & ok, diff, blk5)
        nt, _, pit, pot, rt, zt = block_jk_ratio_z(in_raw & ok & a_tv, out_raw & ok & a_tv, diff, blk5)
        print(f"  RAW PAIR {u:10s} x {v:10s} | ALL: n={na:4d}, rat={ra:.4f} (Z={za:+5.2f}) | TV: n={nt:3d}, rat={rt:.4f} (Z={zt:+5.2f})", flush=True)
        rw_rows.append({
            "record_type": "RAW_AADR_PAIR", "label": f"{u} x {v}", "in_16cM_overlap": True,
            "start_cm": 102.03, "end_cm": 118.43, "n_sites": na, "opp_hom": nt,
            "forbid_cyclic": np.nan, "phased_mm_ab": np.nan, "phased_mm_ac": np.nan,
            "phased_mm_bc": np.nan, "phased_3way_mm": np.nan, "phased_triplet": "",
            "same_copy_consistent": np.nan, "llr_m3_vs_m0": np.nan, "llr_m3_vs_cyclic": np.nan,
            "raw_ratio_all": round(ra, 4), "raw_z_all": round(za, 2),
            "raw_ratio_tv": round(rt, 4), "raw_z_tv": round(zt, 2),
        })

    # 3-way raw disagreement rate D3 (expected ratio = 0.75 under single-copy 3-way sharing!)
    for tag, c_id in [("TRIO_CAPTURE_I14738.AG", "I14738.AG"), ("TRIO_SHOTGUN_I14738.SG", "I14738.SG")]:
        g1, g2, g3 = raw_g["ROQ4"], raw_g["I13862.AG"], raw_g[c_id]
        ok3 = ((g1 == 0) | (g1 == 2)) & ((g2 == 0) | (g2 == 2)) & ((g3 == 0) | (g3 == 2))
        d3 = (~((g1 == g2) & (g2 == g3))).astype(np.float64)
        na, _, pia, poa, ra, za = block_jk_ratio_z(in_raw & ok3, out_raw & ok3, d3, blk5)
        nt, _, pit, pot, rt, zt = block_jk_ratio_z(in_raw & ok3 & a_tv, out_raw & ok3 & a_tv, d3, blk5)
        print(f"  RAW 3-WAY D3 {tag:22s} | ALL: n={na:4d}, rat={ra:.4f} (Z={za:+5.2f}) | TV: n={nt:3d}, rat={rt:.4f} (Z={zt:+5.2f})  [exp single-copy=0.750]", flush=True)
        rw_rows.append({
            "record_type": "RAW_AADR_3WAY_D3", "label": tag, "in_16cM_overlap": True,
            "start_cm": 102.03, "end_cm": 118.43, "n_sites": na, "opp_hom": nt,
            "forbid_cyclic": np.nan, "phased_mm_ab": np.nan, "phased_mm_ac": np.nan,
            "phased_mm_bc": np.nan, "phased_3way_mm": np.nan, "phased_triplet": "",
            "same_copy_consistent": np.nan, "llr_m3_vs_m0": np.nan, "llr_m3_vs_cyclic": np.nan,
            "raw_ratio_all": round(ra, 4), "raw_z_all": round(za, 2),
            "raw_ratio_tv": round(rt, 4), "raw_z_tv": round(zt, 2),
        })

    pd.DataFrame(rw_rows).to_csv(OUT / "stage3c_chr10_trio_raw_and_windows.tsv", sep="\t", index=False)

    # 4. Reconstruct consensus shared haplotype H* across chr10:79.26-92.47 Mb and screen ALL 31 te32 + 17 Stage 4b genomes!
    # At every GP>=0.99 site inside the 16.4 cM span where >=1 of (ROQ4, I13862, I14738) is homozygous (and no opp hom):
    # H* allele is unambiguously fixed (0 if any hom0, 1 if any hom2) -> purely unphased Mendelian reconstruction!
    in_h_mask = in_win & gp99_all3 & (af10 >= 0.05) & (af10 <= 0.95)
    idx_h = np.flatnonzero(in_h_mask)
    ga, gb, gc = dosA[idx_h], dosB[idx_h], dosC[idx_h]
    has0 = (ga == 0) | (gb == 0) | (gc == 0)
    has2 = (ga == 2) | (gb == 2) | (gc == 2)
    hstar_ok = (has0 ^ has2)  # unambiguously pinned by >=1 homozygote without contradiction
    idx_pin = idx_h[hstar_ok]
    hstar_allele = np.where(has2[hstar_ok], 1, 0)  # 0=REF, 1=ALT
    print(f"\n=== 4. CONSENSUS HAPLOTYPE H* SCREEN ACROSS 32 te32 + 17 Stage 4b GENOMES ({idx_pin.size:,} pinned polymorphic sites) ===", flush=True)

    roster = pd.read_csv(ROSTER_TSV, sep="\t").set_index("genetic_id")
    # Compute chr10 offset for Stage 4b .npz extraction
    off10 = 0
    for ch in range(1, TARGET_CH):
        with h5py.File(str(TE32_H5_DIR / f"ch{ch}.h5"), "r") as fc:
            off10 += int(fc["variants/POS"].size)
    n10 = int(pos10.size)

    # Split pinned span into 4 equal quarters (~4.1 cM each) to detect partial H* carriers too
    q_edges = np.linspace(0, idx_pin.size, 5, dtype=int)

    def score_vs_hstar(gp_sub: np.ndarray) -> dict:
        # gp_sub has shape (len(idx_pin), 3)
        c99 = np.max(gp_sub, axis=1) >= 0.99
        dos = np.argmax(gp_sub, axis=1)
        # Incompatible if person is homozygous for the OPPOSITE allele of H*!
        incomp = c99 & (((hstar_allele == 0) & (dos == 2)) | ((hstar_allele == 1) & (dos == 0)))
        n99 = int(c99.sum())
        n_inc = int(incomp.sum())
        q_inc = []
        for qi in range(4):
            s_q, e_q = q_edges[qi], q_edges[qi + 1]
            q_n = int(c99[s_q:e_q].sum())
            q_i = int(incomp[s_q:e_q].sum())
            q_inc.append(round(q_i / max(1, q_n), 5))
        return {
            "n_gp99_pinned": n99, "n_incomp_hstar": n_inc,
            "incomp_rate": round(n_inc / max(1, n99), 5),
            "q1_incomp": q_inc[0], "q2_incomp": q_inc[1], "q3_incomp": q_inc[2], "q4_incomp": q_inc[3],
            "min_quarter_incomp": min(q_inc),
        }

    carrier_rows = []
    for j, sid in enumerate(s32):
        grp = str(roster.loc[sid, "group_id"]) if sid in roster.index else "te32"
        sc = score_vs_hstar(gp10[idx_pin, j, :])
        carrier_rows.append({"genetic_id": sid, "dataset": "te32_medieval", "group_id": grp, **sc})

    s4b_qc = pd.read_csv(S4B_QC_TSV, sep="\t")
    for r in s4b_qc.itertuples(index=False):
        with np.load(str(S4B_NPZ_DIR / f"{r.genetic_id}.npz")) as z:
            gp_c10 = z["gp"][off10 : off10 + n10]
        sc = score_vs_hstar(gp_c10[idx_pin])
        carrier_rows.append({"genetic_id": r.genetic_id, "dataset": f"stage4b_{r.cohort}", "group_id": r.locality, **sc})

    cdf = pd.DataFrame(carrier_rows).sort_values("incomp_rate").reset_index(drop=True)
    cdf.to_csv(OUT / "stage3c_chr10_haplotype_carriers.tsv", sep="\t", index=False)
    print("Top 15 lowest-incompatibility genomes against consensus H* (0.000 = full carrier):", flush=True)
    print(cdf.head(15).to_string(index=False), flush=True)
    print("\nSummary of H* incompatibility outside the trio:", flush=True)
    non_trio = cdf[~cdf["genetic_id"].isin(set(TRIO))]
    print(f"  te32 non-trio median incomp_rate = {non_trio[non_trio['dataset']=='te32_medieval']['incomp_rate'].median():.4f} (min={non_trio[non_trio['dataset']=='te32_medieval']['incomp_rate'].min():.4f})", flush=True)
    print(f"  stage4b median incomp_rate       = {non_trio[non_trio['dataset']!='te32_medieval']['incomp_rate'].median():.4f} (min={non_trio[non_trio['dataset']!='te32_medieval']['incomp_rate'].min():.4f})", flush=True)


if __name__ == "__main__":
    main()
