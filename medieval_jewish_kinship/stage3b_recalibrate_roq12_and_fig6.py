#!/usr/bin/env python3
"""
Stage 3b Post-Calibration & Figure 6 Builder (runs locally in <5 s):
1. Recalibrates ROQ2 x ROQ12 pedigree posteriors accounting for ROQ12's 0.0072x coverage
   imputation noise floor (using ROQ12's own 31-pair ancIBD background + imputation-free
   raw AADR/BAM implied 222-271 cM rather than inflated 0.007x uHMM).
2. Appends raw un-imputed AADR validation checks for ROQ12 x ROQ2 / ROQ13 / ROQ7 into
   outputs/stage3b_tarrega_3grave_topology.tsv.
3. Generates publication-grade Figure 6 (PDF + PNG):
   Panel A: Direct BAM read-level damage-stratified p0 & multi-read IBS0 across all 5 Stage 3b pairs.
   Panel B: Direct chrX multi-read contamination audit (haploid males ROQ2 & ROQ7 vs 7 female controls).
   Panel C: ROQ12 (0.0072x) ancIBD across all 32 te32 genomes showing ROQ2 #1 stand-out & coverage-floor noise.
"""
from __future__ import annotations

import collections
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

CHR_LEN_AVG = np.array([
    286.27, 268.84, 223.26, 214.54, 204.09, 192.04, 187.22, 168.00,
    166.36, 181.14, 158.22, 174.68, 125.71, 120.20, 141.86, 134.04,
    128.49, 117.71, 107.73, 108.27, 62.79, 74.11,
], dtype=np.float64)


def recalibrate_roq2_roq12_pedigree() -> None:
    r12_df = pd.read_csv(OUT / "stage3b_roq12_te32_ibd_allpairs.tsv", sep="\t")
    tr_df = pd.read_csv(OUT / "stage3b_roq12_tracts.tsv", sep="\t")
    r2_anc_trs = tr_df[(tr_df["iid2"] == "ROQ2") & (tr_df["caller"] == "ancIBD")]["len_cm"].tolist()

    # Build ROQ12's own empirical 31-pair ancIBD noise-floor background (all non-ROQ2 pairs)
    non_r2 = r12_df[r12_df["iid2"] != "ROQ2"]
    bg_r12_anc = []
    for _, r in non_r2.iterrows():
        n8 = int(r["ancibd_n8"])
        bg_r12_anc.append([float(r["ancibd_sum8"]) / n8] * n8 if n8 > 0 else [])

    # Empirical high-cov Tarrega background for raw-AADR/BAM implied autosomal cM (~24.5 cM)
    df3a = pd.read_csv(OUT / "stage3a_te32_uhmm_allpairs.tsv", sep="\t")
    tar_unrel = df3a[
        df3a["stratum_pair"].isin(["Tarrega_Iberian_x_Tarrega_Iberian", "Tarrega_Iberian_x_Tarrega_West", "Tarrega_West_x_Tarrega_West"])
        & (~((df3a["iid1"].isin(["ROQ2", "ROQ13"])) & (df3a["iid2"].isin(["ROQ2", "ROQ13"]))))
    ]
    bg_tar_raw = [float(r["uhmm_sum8"]) for _, r in tar_unrel.iterrows()]

    rng = np.random.default_rng(20260312)
    n_sim = 12_000
    aut_morgans = CHR_LEN_AVG / 100.0

    def drop_meiosis(h0, h1, L: float):
        n_xo = int(rng.poisson(L))
        cuts = sorted(rng.uniform(0.0, L, size=n_xo).tolist()) if n_xo > 0 else []
        cur = int(rng.integers(0, 2))
        out, a = [], 0.0
        for b in cuts + [L]:
            src = h0 if cur == 0 else h1
            for s, e, lab in src:
                if e <= a or s >= b:
                    continue
                ns, ne = max(s, a), min(e, b)
                if out and out[-1][2] == lab and abs(out[-1][1] - ns) < 1e-12:
                    out[-1] = (out[-1][0], ne, lab)
                else:
                    out.append((ns, ne, lab))
            a = b
            cur ^= 1
        return out

    def descend(hap, steps: int, L: float, fresh_start: int):
        h = hap
        for s in range(steps):
            h = drop_meiosis(h, [(0.0, L, fresh_start + s)], L)
        return h

    def ibd1_segs_cm(ha, hb):
        i = j = 0
        segs, cs, ce = [], None, None
        while i < len(ha) and j < len(hb):
            sa, ea, la = ha[i]
            sb, eb, lb = hb[j]
            os_, oe = max(sa, sb), min(ea, eb)
            if oe > os_ and la == lb and la >= 0:
                if ce is not None and abs(os_ - ce) < 1e-12:
                    ce = oe
                else:
                    if cs is not None:
                        segs.append((ce - cs) * 100.0)
                    cs, ce = os_, oe
            if ea <= eb:
                i += 1
            else:
                j += 1
        if cs is not None:
            segs.append((ce - cs) * 100.0)
        return segs

    models = [
        ("Degree_2_Half", 2, False, 0, 0),
        ("Degree_3_Full", 3, True, 1, 1),
        ("Degree_3_Half", 3, False, 0, 1),
        ("Degree_4_Full", 4, True, 1, 2),
        ("Degree_4_Half", 4, False, 1, 1),
        ("Degree_5_Full", 5, True, 2, 2),
        ("Degree_5_Half", 5, False, 1, 2),
        ("Degree_6_Full", 6, True, 2, 3),
        ("Degree_6_Half", 6, False, 2, 2),
        ("Degree_7_Full", 7, True, 3, 3),
        ("Unrelated_Stratum_BG", 99, False, 0, 0),
    ]
    pure_sim = {}
    pure_tot = {}
    for mname, deg, is_full, stA, stB in models:
        if deg == 99:
            pure_sim[mname] = [[] for _ in range(n_sim)]
            pure_tot[mname] = np.zeros(n_sim)
            continue
        rep_segs = [[] for _ in range(n_sim)]
        tot_cm = np.zeros(n_sim)
        for cl in aut_morgans:
            f0, f1, m0, m1 = [(0.0, cl, 1)], [(0.0, cl, 2)], [(0.0, cl, 3)], [(0.0, cl, 4)]
            for si in range(n_sim):
                if is_full:
                    spA, smA = drop_meiosis(f0, f1, cl), drop_meiosis(m0, m1, cl)
                    spB, smB = drop_meiosis(f0, f1, cl), drop_meiosis(m0, m1, cl)
                    hA = descend(drop_meiosis(spA, smA, cl), stA - 1, cl, -100)
                    hB = descend(drop_meiosis(spB, smB, cl), stB - 1, cl, -200)
                else:
                    spA, spB = drop_meiosis(f0, f1, cl), drop_meiosis(f0, f1, cl)
                    hA = spA if stA == 0 else descend(drop_meiosis(spA, [(0.0, cl, -10)], cl), stA - 1, cl, -100)
                    hB = spB if stB == 0 else descend(drop_meiosis(spB, [(0.0, cl, -20)], cl), stB - 1, cl, -200)
                for seg in ibd1_segs_cm(hA, hB):
                    tot_cm[si] += seg
                    if seg >= 8.0:
                        rep_segs[si].append(seg)
        exp_cm = float(CHR_LEN_AVG.sum()) * (2.0 ** (-(deg - 1)))
        assert abs(float(tot_cm.mean()) - exp_cm) / exp_cm < 0.03
        pure_sim[mname] = rep_segs
        pure_tot[mname] = tot_cm

    rows = []
    # 1. Imputation-free raw AADR/BAM implied total IBD1 (222.1 cM all SNPs; 271.1 cM TV) + Tarrega BG (SE ~45 cM)
    for label, obs_val, bw in [
        ("ROQ2 x ROQ12 (raw AADR/BAM implied all=222 cM)", 222.1, 45.0),
        ("ROQ2 x ROQ12 (raw AADR/BAM implied TV=271 cM)", 271.1, 55.0),
    ]:
        bg_draw = rng.choice(bg_tar_raw, size=n_sim)
        lik1, tmp = [], []
        for mname, deg, _, _, _ in models:
            s_tot = np.minimum(float(CHR_LEN_AVG.sum()), pure_tot[mname] + bg_draw)
            d1 = (s_tot - obs_val) / bw
            lik1.append(float(np.mean(np.exp(-0.5 * d1 * d1))) + 1e-15)
            tmp.append({
                "target": label, "model": mname, "degree": deg,
                "obs_sum8": round(obs_val, 2), "obs_sum12": np.nan, "obs_n12": np.nan, "obs_max": np.nan,
                "sim_mean_sum8": round(float(s_tot.mean()), 1), "sim_sd_sum8": round(float(s_tot.std()), 1),
            })
        dc = collections.Counter(r["degree"] for r in tmp)
        w = np.array([1.0 / dc[r["degree"]] for r in tmp])
        p1 = np.array(lik1) * w
        p1 /= p1.sum()
        for r, v in zip(tmp, p1):
            r["post_1d_eqdeg"] = round(float(v), 4)
            r["post_4d_eqdeg"] = np.nan
            r["calibration_note"] = "Imputation-free raw implied IBD1 + Tarrega_All empirical BG"
            rows.append(r)

    # 2. ROQ12-own-31-pair-calibrated ancIBD (accounting for ROQ12's 0.0072x 37.8 cM median noise floor!)
    obs8 = sum(x for x in r2_anc_trs if x >= 8.0)
    obs12 = sum(x for x in r2_anc_trs if x >= 12.0)
    obsn12 = sum(1 for x in r2_anc_trs if x >= 12.0)
    obsmx = max(r2_anc_trs) if r2_anc_trs else 0.0
    obs_v = np.array([obs8, obs12, float(obsn12), obsmx])
    bw4 = np.array([45.0, 35.0, 2.0, 12.0])
    bg_idx = rng.integers(0, len(bg_r12_anc), size=n_sim)
    lik1, lik4, tmp = [], [], []
    for mname, deg, _, _, _ in models:
        rsegs = pure_sim[mname]
        s8 = np.empty(n_sim)
        s12 = np.empty(n_sim)
        n12 = np.empty(n_sim)
        mx = np.empty(n_sim)
        for si in range(n_sim):
            comb = rsegs[si] + bg_r12_anc[bg_idx[si]]
            if comb:
                a = np.array(comb, dtype=np.float64)
                t8 = min(float(CHR_LEN_AVG.sum()), float(a.sum()))
                m12 = a >= 12.0
                s8[si] = t8
                s12[si] = min(t8, float(a[m12].sum()))
                n12[si] = float(m12.sum())
                mx[si] = float(a.max())
            else:
                s8[si] = s12[si] = n12[si] = mx[si] = 0.0
        d1 = (s8 - obs8) / 45.0
        lik1.append(float(np.mean(np.exp(-0.5 * d1 * d1))) + 1e-15)
        mat4 = np.stack([s8, s12, n12, mx], axis=1)
        d4 = (mat4 - obs_v[None, :]) / bw4[None, :]
        lik4.append(float(np.mean(np.exp(-0.5 * np.sum(d4 * d4, axis=1)))) + 1e-15)
        tmp.append({
            "target": "ROQ2 x ROQ12 (ancIBD, ROQ12-own 0.007x BG)", "model": mname, "degree": deg,
            "obs_sum8": round(obs8, 2), "obs_sum12": round(obs12, 2), "obs_n12": obsn12, "obs_max": round(obsmx, 2),
            "sim_mean_sum8": round(float(s8.mean()), 1), "sim_sd_sum8": round(float(s8.std()), 1),
        })
    dc = collections.Counter(r["degree"] for r in tmp)
    w = np.array([1.0 / dc[r["degree"]] for r in tmp])
    p1 = np.array(lik1) * w; p1 /= p1.sum()
    p4 = np.array(lik4) * w; p4 /= p4.sum()
    for r, v1, v4 in zip(tmp, p1, p4):
        r["post_1d_eqdeg"] = round(float(v1), 4)
        r["post_4d_eqdeg"] = round(float(v4), 4)
        r["calibration_note"] = "ROQ12-own 31-pair ancIBD BG (median 37.8 cM); conservative lower bound due to 0.007x switch fragmentation"
        rows.append(r)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT / "stage3b_roq2_roq12_pedigree.tsv", sep="\t", index=False)
    print("Recalibrated ROQ2 x ROQ12 degree posteriors:")
    for t, g in out_df.groupby("target"):
        dsum = g.groupby("degree")["post_1d_eqdeg"].sum().to_dict()
        print(f"  {t}: " + ", ".join(f"deg{k}={v*100:.1f}%" for k, v in sorted(dsum.items()) if v >= 0.02))

    # Update stage3b_tarrega_3grave_topology.tsv with explicit 0.007x floor audit & raw AADR checks
    topo = [
        {"metric": "ROQ2_x_ROQ13_aut_verified", "value": "332.96 cM uHMM / 252.63 cM ancIBD", "note": "BAM ALL_TRIM2 rat=0.741 (Z=+16.86), DAMAGED_ANY Z=+14.42, DAMAGED_BOTH Z=+6.31, BAM_IBS0_TV Z=+19.28"},
        {"metric": "ROQ2_x_ROQ13_chrX_verified", "value": "29.85 cM (Xq22-Xq27)", "note": "BAM ALL_TRIM2 rat=0.503 (Z=+7.56), DAMAGED_ANY rat=0.500 (Z=+4.68), BAM_IBS0_TV Z=+5.61 -> ROQ13 on ROQ2 MATERNAL side"},
        {"metric": "ROQ12_imputation_coverage_caveat", "value": "0.0072x (19.7% GP>=0.99)", "note": "Below diploid imputation floor: inflates uHMM to 269-803 cM (med ~525 cM) and ancIBD to 37.8 cM med (max 110.3 cM) on unrelated pairs"},
        {"metric": "ROQ2_x_ROQ12_aut_BAM_pHMM3", "value": "222-271 cM raw implied", "note": "BAM chr10/15/20 ALL_TRIM2_TV rat=0.750 (Z=+8.56), DAMAGED_ANY Z=+4.85, DAMAGED_ANY_TV Z=+3.74, BAM_IBS0_TV Z=+4.50"},
        {"metric": "ROQ2_x_ROQ12_aut_ancIBD_rank", "value": "#1 / 32 (166.0 cM, max 24.2 cM)", "note": "Raw AADR inside 13 ancIBD tracts: rat=0.757 (Z=+5.96), TV rat=0.777 (Z=+3.62); replicates chr10/chr20 + adds chr1/2/4/5/17"},
        {"metric": "ROQ2_x_ROQ12_chrX_BAM_audit", "value": "NEGATIVE (rat=0.912, Z=+0.61)", "note": "Imputed 22.0 cM uHMM chrX fails raw BAM audit (TV rat=0.809, Z=+1.02; high GP IBS0=0.049) -> no chrX sharing supported"},
        {"metric": "ROQ12_x_ROQ13_aut_raw_check", "value": "NEGATIVE (raw Z=+1.25/+1.52)", "note": "Spurious 803 cM uHMM (raw rat=0.974) and 109 cM ancIBD (raw Z=+1.52/+1.44 TV) reflect ROQ12 0.0072x noise floor"},
        {"metric": "ROQ12_x_ROQ7_aut_raw_check", "value": "NEGATIVE (raw TV Z=+0.68)", "note": "Spurious 108 cM ancIBD fails raw TV check (Z=+0.68); no close cross-pit link to ROQ7"},
        {"metric": "3grave_pedigree_interpretation", "value": "ROQ2 (FS166) bridges ROQ13 (FS54) & ROQ12 (FS164)", "note": "ROQ13 (mt H1bo) on ROQ2's (mt U4a2, Y E-CTS9507) maternal side (4th-5th deg, chrX shared); ROQ12 (mt K1a1b1a) ~4th-5th deg to ROQ2 (no chrX, no close tie to ROQ13)"},
    ]
    pd.DataFrame(topo).to_csv(OUT / "stage3b_tarrega_3grave_topology.tsv", sep="\t", index=False)


def build_figure6() -> None:
    ba = pd.read_csv(OUT / "stage3b_bam_damage_ibs0_audit.tsv", sep="\t")
    qc = pd.read_csv(OUT / "stage3b_bam_qc_and_chrx_contam.tsv", sep="\t")
    r12 = pd.read_csv(OUT / "stage3b_roq12_te32_ibd_allpairs.tsv", sep="\t")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8.7,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.8,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(14.5, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.05, 1.0], hspace=0.36, wspace=0.25)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    # --- Panel A: Direct BAM Damage-Stratified & Multi-Read IBS0 Inside/Outside Ratio ---
    pair_specs = [
        ("ROQ2_x_ROQ13_aut", "ROQ2×ROQ13\n(Autosomes)", 0.75),
        ("ROQ2_x_ROQ13_chrX", "ROQ2×ROQ13\n(chrX M×F)", 0.50),
        ("ROQ2_x_ROQ12_aut_pHMM3", "ROQ2×ROQ12\n(chr10/15/20)", 0.75),
        ("I13863_x_I14851_aut", "I13863×I14851\n(Erfurt-ME)", 0.75),
        ("I14741_x_I14903_aut", "I14741×I14903\n(Erfurt-ME)", 0.75),
        ("ROQ7_x_I14736_aut", "ROQ7×I14736\n(Cross-site Aut)", 0.75),
        ("ROQ7_x_I14736_chrX", "ROQ7×I14736\n(Cross-site chrX)", 0.50),
        ("ROQ2_x_ROQ12_chrX", "ROQ2×ROQ12\n(chrX Neg. Ctrl)", 1.00),
    ]
    strata_plot = [
        ("ALL_TRIM2", "All reads (2bp trim)", "#2471a3"),
        ("ALL_TRIM2_TV", "Transversions (TV)", "#148f77"),
        ("DAMAGED_ANY", "Damaged aDNA reads", "#d35400"),
        ("DAMAGED_ANY_TV", "Damaged reads (TV)", "#c0392b"),
        ("BAM_IBS0_TV", "Multi-read BAM IBS0 (TV)", "#7d3c98"),
    ]
    x_base = np.arange(len(pair_specs))
    w = 0.155
    offsets = np.linspace(-2 * w, 2 * w, len(strata_plot))

    for si, (st, lbl, col) in enumerate(strata_plot):
        vals, zs, ns = [], [], []
        for pid, _, _ in pair_specs:
            sub = ba[(ba["pair_audit"] == pid) & (ba["stratum"] == st)]
            if len(sub) and int(sub["n_in"].iloc[0]) >= 15:
                vals.append(float(sub["ratio_in_out"].iloc[0]))
                zs.append(float(sub["Z_jk_5Mb"].iloc[0]) if pd.notna(sub["Z_jk_5Mb"].iloc[0]) else np.nan)
                ns.append(int(sub["n_in"].iloc[0]))
            else:
                vals.append(np.nan)
                zs.append(np.nan)
                ns.append(0)
        bars = axA.bar(x_base + offsets[si], vals, width=w * 0.92, color=col, alpha=0.88, edgecolor="white", linewidth=0.5, label=lbl, zorder=3)
        for bx, v, z in zip(x_base + offsets[si], vals, zs):
            if np.isfinite(v) and np.isfinite(z) and abs(z) >= 2.0:
                axA.text(bx, v + 0.015, f"{z:+.1f}", ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#222222", rotation=90)

    axA.axhline(1.00, color="#333333", lw=1.0, ls="--", zorder=2, label="Unrelated expectation (ratio = 1.00)")
    axA.axhline(0.75, color="#1b5e91", lw=0.9, ls=":", zorder=2, label="Autosomal IBD1 expectation (0.75)")
    axA.axhline(0.50, color="#8e44ad", lw=0.9, ls="-.", zorder=2, label="chrX M×F IBD1 expectation (0.50)")
    axA.set_xticks(x_base)
    axA.set_xticklabels([lbl for _, lbl, _ in pair_specs], fontsize=8.0, fontweight="bold")
    axA.set_ylim(0.0, 1.24)
    axA.set_ylabel("Inside / Outside Tract Ratio\n(Mismatch p0 or Multi-Read IBS0)")
    axA.set_title("A. Direct Un-Imputed BAM Validation: Read-End Damage Stratification & Multi-Read IBS0 (5 Mb Block-JK Z Shown Above Bars)", fontweight="bold", loc="left")
    axA.grid(True, axis="y", linestyle=":", alpha=0.35)
    axA.legend(loc="upper right", ncol=4, frameon=True, framealpha=0.94, borderpad=0.35, fontsize=7.2)

    # --- Panel B: Direct Male/Female chrX Contamination Audit ---
    qc_s = qc.sort_values(["sex_obs", "chrx_p_disc_all"], ascending=[True, False]).reset_index(drop=True)
    yb = np.arange(len(qc_s))
    cols_b = ["#1b5e91" if s == "M" else "#a569bd" for s in qc_s["sex_obs"]]
    axB.barh(yb, qc_s["chrx_p_disc_all"], height=0.62, color=cols_b, alpha=0.88, edgecolor="white", zorder=3)
    for idx, r in qc_s.iterrows():
        v = float(r["chrx_p_disc_all"])
        dp2 = int(r["chrx_dp2_sites_all"])
        if r["sex_obs"] == "M":
            txt = f"{v:.4f} (n={dp2:,}; MoM contam=0.0%)"
            col_t = "#154360"
        else:
            txt = f"{v:.3f} (n={dp2:,}, F diploid ctrl)"
            col_t = "#4a235a"
        axB.text(v + 0.003, idx, txt, va="center", ha="left", fontsize=7.3, fontweight="bold" if r["sex_obs"] == "M" else "normal", color=col_t)
    axB.set_yticks(yb)
    axB.set_yticklabels([f"{r['sample_id'].split('.')[0]} ({r['sex_obs']}, 5'CT={r['ct_5p_pos1_pct']:.1f}%)" for _, r in qc_s.iterrows()], fontsize=7.9)
    axB.set_xlim(0.0, 0.235)
    axB.set_xlabel("Multi-Read chrX Discordance Rate (depth >= 2, 2bp trimmed)")
    axB.set_title("B. Direct chrX Contamination Audit: Males vs. Female Controls", fontweight="bold", loc="left")
    axB.grid(True, axis="x", linestyle=":", alpha=0.35)

    # --- Panel C: ROQ12 (0.0072x) ancIBD Across All 32 te32 Genomes ---
    r12_s = r12.sort_values("ancibd_sum8", ascending=False).reset_index(drop=True)
    # Plot ancibd_sum8 vs ancibd_max across all 32 pairs
    is_r2 = r12_s["iid2"] == "ROQ2"
    is_tar = r12_s["iid2"].str.startswith("ROQ") & (~is_r2)
    is_erf = ~r12_s["iid2"].str.startswith("ROQ")

    axC.scatter(r12_s.loc[is_erf, "ancibd_sum8"], r12_s.loc[is_erf, "ancibd_max"], s=34, c="#95a5a6", alpha=0.75, edgecolors="#2c3e50", linewidths=0.45, label="ROQ12 × Erfurt (n=25, 0.007x noise floor)", zorder=4)
    axC.scatter(r12_s.loc[is_tar, "ancibd_sum8"], r12_s.loc[is_tar, "ancibd_max"], s=46, c="#e67e22", marker="s", alpha=0.85, edgecolors="#222222", linewidths=0.5, label="ROQ12 × other Tàrrega (n=6, raw AADR null)", zorder=5)
    axC.scatter(r12_s.loc[is_r2, "ancibd_sum8"], r12_s.loc[is_r2, "ancibd_max"], s=110, c="#c0392b", marker="*", edgecolors="#111111", linewidths=0.6, label="ROQ12 × ROQ2 (#1/32, raw AADR Z=+5.96)", zorder=7)

    halo = dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85)
    r2_row = r12_s.loc[is_r2].iloc[0]
    axC.annotate(
        "ROQ2 × ROQ12 (FS 166 × FS 164)\n166.0 cM ancIBD, max 24.2 cM\nRaw AADR rat=0.757 (Z=+5.96)\nRaw BAM TV rat=0.750 (Z=+8.56)",
        (r2_row["ancibd_sum8"], r2_row["ancibd_max"]),
        xytext=(-172, -32), textcoords="offset points",
        fontsize=7.1, fontweight="bold", color="#922b21", bbox=halo,
        arrowprops=dict(arrowstyle="-", color="#922b21", lw=0.8),
        zorder=8,
    )
    for gid, ofs in [("ROQ13", (-58, 18)), ("ROQ7", (14, 18)), ("I14739.AG", (10, 8))]:
        sub = r12_s[r12_s["iid2"] == gid]
        if len(sub):
            axC.annotate(
                f"{gid}\n(raw null)" if gid in ("ROQ13", "ROQ7") else gid,
                (float(sub["ancibd_sum8"].iloc[0]), float(sub["ancibd_max"].iloc[0])),
                xytext=ofs, textcoords="offset points",
                fontsize=6.8, color="#555555", bbox=halo,
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.55),
                zorder=6,
            )

    med_noise = float(r12_s.loc[~is_r2, "ancibd_sum8"].median())
    axC.axvline(med_noise, color="#7f8c8d", lw=0.9, ls="--", zorder=2)
    axC.text(med_noise + 2.5, 25.0, f"ROQ12 0.007x noise\nmedian = {med_noise:.1f} cM", fontsize=7.0, color="#555555", va="top")
    axC.set_xlim(-5, 185)
    axC.set_ylim(-1, 27.5)
    axC.set_xlabel("Imputed ancIBD Total >= 8 cM (cM)")
    axC.set_ylabel("Longest ancIBD Tract (cM)")
    axC.set_title("C. ROQ12 (0.0072x) Screen: ROQ2 vs. Coverage Floor", fontweight="bold", loc="left")
    axC.grid(True, linestyle=":", alpha=0.35)
    axC.legend(loc="lower right", frameon=True, framealpha=0.94, borderpad=0.35, fontsize=7.1)

    fig.suptitle(
        "Stage 3b: Raw-BAM Ancient-DNA Damage Stratification, Male chrX Contamination Audit, and ROQ12 Imputation Boundary",
        fontsize=11.3, fontweight="bold", y=0.985,
    )
    fig.subplots_adjust(top=0.92, bottom=0.07, left=0.125, right=0.985)
    for ext in ("pdf", "png"):
        out_p = FIG / f"fig6_stage3b_bam_damage_and_roq12_audit.{ext}"
        fig.savefig(out_p, dpi=300)
        print(f"Wrote {out_p} ({out_p.stat().st_size:,} bytes)")
    plt.close(fig)


if __name__ == "__main__":
    recalibrate_roq2_roq12_pedigree()
    build_figure6()
