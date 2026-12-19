#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4b Post-Audit & Figure 7:
Applies Ringbauer et al. (2024) ancIBD SNP-density (>=220 SNPs/cM) and GRCh37 centromere/MHC
masking across all Stage 4b tracts, exports outputs/stage4b_clean_density_audit.tsv,
and generates Figure 7 (figures/fig7_stage4b_roman_short_ibd_and_qc.{pdf,png}).
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

CENTROMERES_GRCH37 = {
    1: (121_535_434, 142_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 65_500_000),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 26_000_000),
    16: (35_335_801, 46_500_000), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 17_000_000),
    22: (13_000_000, 18_000_000),
}


def spans_centro_mhc(ch: int, s: int, e: int) -> bool:
    cs, ce = CENTROMERES_GRCH37[ch]
    if not (e < cs - 2_000_000 or s > ce + 2_000_000):
        return True
    if ch == 6 and not (e < 25_000_000 or s > 35_000_000):
        return True
    if ch == 8 and not (e < 7_000_000 or s > 13_000_000):
        return True
    return False


def perm_onesided(va: np.ndarray, vb: np.ndarray, n_perm: int = 20_000, seed: int = 42) -> tuple[float, float]:
    obs = float(va.mean() - vb.mean())
    comb = np.concatenate([va, vb])
    na = len(va)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        p = rng.permutation(comb)
        if float(p[:na].mean() - p[na:].mean()) >= obs - 1e-12:
            ge += 1
    p_perm = (ge + 1.0) / (n_perm + 1.0)
    try:
        _, p_mw = stats.mannwhitneyu(va, vb, alternative="greater")
        p_mw = float(p_mw)
    except ValueError:
        p_mw = float("nan")
    return p_perm, p_mw


def run_density_audit() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    qc = pd.read_csv(OUT / "stage4b_imputation_qc.tsv", sep="\t")
    tr = pd.read_csv(OUT / "stage4b_tracts_verified.tsv", sep="\t")
    tr["anc_snps_per_cm"] = tr["length"] / tr["length_cm"]
    tr["spans_centro_mhc"] = [spans_centro_mhc(int(r.ch), int(r.StartBP), int(r.EndBP)) for r in tr.itertuples(index=False)]
    tr["clean_220"] = (~tr["spans_centro_mhc"]) & (tr["anc_snps_per_cm"] >= 220.0)

    # Filter unique 31 medieval targets for cross-era
    ce = tr[(tr["pair_type"] == "CROSS_ERA") & (tr["iid2"] != "I14852.AG")].copy()
    pos = tr[(tr["pair_type"] == "WITHIN_4B") & (tr["iid1"].isin(["I33809.TW", "I33893.TW"])) & (tr["iid2"].isin(["I33809.TW", "I33893.TW"]))].copy()

    # Per-genome summary across all 17 genomes
    rows = []
    for r in qc.itertuples(index=False):
        gid = r.genetic_id
        s_all = ce[ce["iid1"] == gid]
        s_ver = s_all[s_all["raw_verified"]]
        s_cln = s_all[s_all["clean_220"]]
        s_clv = s_cln[s_cln["raw_verified"]]
        rows.append({
            "genetic_id": gid, "cohort": r.cohort, "assay": r.assay, "locality": r.locality,
            "date_ce": r.date_ce, "dist4d_medjew": r.dist4d_medjew, "gp99_frac": r.gp99_frac,
            "pass_cov_gate": bool(r.pass_cov_gate), "roh_sum4_cm": r.roh_sum4_cm,
            "unfilt_n6": len(s_all), "unfilt_cm6_per_pair": round(s_all["length_cm"].sum() / 31.0, 4),
            "unfilt_ver6_per_pair": round(s_ver["length_cm"].sum() / 31.0, 4),
            "unfilt_n8": int((s_all["length_cm"] >= 8.0).sum()),
            "unfilt_cm8_per_pair": round(s_all[s_all["length_cm"] >= 8.0]["length_cm"].sum() / 31.0, 4),
            "clean220_n6": len(s_cln), "clean220_cm6_per_pair": round(s_cln["length_cm"].sum() / 31.0, 4),
            "clean220_ver6_n": len(s_clv), "clean220_ver6_per_pair": round(s_clv["length_cm"].sum() / 31.0, 4),
            "clean220_n8": int((s_cln["length_cm"] >= 8.0).sum()),
            "clean220_ver8_n": int((s_clv["length_cm"] >= 8.0).sum()),
        })
    pg = pd.DataFrame(rows)

    # Summary audit table (pos ctrl, cross-era filtering funnel, and cohort tests on clean220)
    audit_rows = [
        {"section": "POS_CTRL_HVAR", "label": "I33809.TW x I33893.TW ancIBD >= 6 cM", "n_tracts": len(pos), "n_pass": int((pos["anc_snps_per_cm"] >= 220.0).sum()), "value": round(float(pos["anc_snps_per_cm"].median()), 1), "extra": f"sum6={pos['length_cm'].sum():.1f}cM, sum8={pos[pos['length_cm']>=8]['length_cm'].sum():.1f}cM, raw_ver={int(pos['raw_verified'].sum())}/{len(pos)}"},
        {"section": "CROSS_ERA_FUNNEL", "label": "All unfiltered ancIBD >= 6 cM (527 pairs)", "n_tracts": len(ce), "n_pass": int(ce["raw_verified"].sum()), "value": round(float(ce["anc_snps_per_cm"].median()), 1), "extra": f"n_ge8={int((ce['length_cm']>=8).sum())}, centro_mhc={int(ce['spans_centro_mhc'].sum())} ({ce['spans_centro_mhc'].mean()*100:.1f}%)"},
        {"section": "CROSS_ERA_FUNNEL", "label": "Pass Ringbauer >= 220 SNPs/cM & non-centromere (>= 6 cM)", "n_tracts": int(ce["clean_220"].sum()), "n_pass": int((ce["clean_220"] & ce["raw_verified"]).sum()), "value": round(float(ce.loc[ce["clean_220"], "anc_snps_per_cm"].median()), 1), "extra": f"n_ge8={int((ce['clean_220'] & (ce['length_cm']>=8)).sum())}, max_cm={float(ce.loc[ce['clean_220'], 'length_cm'].max()):.2f}"},
    ]
    pg_pass = pg[pg["pass_cov_gate"]].copy()
    rho_u8, p_u8 = stats.spearmanr(pg_pass["gp99_frac"], pg_pass["unfilt_cm8_per_pair"])
    rho_c6, p_c6 = stats.spearmanr(pg_pass["gp99_frac"], pg_pass["clean220_ver6_per_pair"])
    audit_rows.append({"section": "COV_AUDIT", "label": "Spearman(gp99, unfilt_cm8_per_pair), n=16", "n_tracts": 16, "n_pass": 0, "value": round(float(rho_u8), 4), "extra": f"p={p_u8:.4f}"})
    audit_rows.append({"section": "COV_AUDIT", "label": "Spearman(gp99, clean220_ver6_per_pair), n=16", "n_tracts": 16, "n_pass": 0, "value": round(float(rho_c6), 4), "extra": f"p={p_c6:.4f}"})

    for lbl, ma, mb in [
        ("EUR_OLEVANT_ALL (8) vs CTRL_ALL (6)", pg_pass["cohort"] == "EUR_OLEVANT", pg_pass["cohort"].isin(["CTRL_CAP", "CTRL_SG"])),
        ("EUR_OLEVANT_d4D<1 (6) vs CTRL_ALL (6)", (pg_pass["cohort"] == "EUR_OLEVANT") & (pg_pass["dist4d_medjew"] < 1.0), pg_pass["cohort"].isin(["CTRL_CAP", "CTRL_SG"])),
        ("VENOSA (2) vs CTRL_CAP (4)", pg_pass["cohort"] == "VENOSA", pg_pass["cohort"] == "CTRL_CAP"),
    ]:
        for met in ["unfilt_ver6_per_pair", "clean220_ver6_per_pair"]:
            va = pg_pass.loc[ma, met].to_numpy(dtype=np.float64)
            vb = pg_pass.loc[mb, met].to_numpy(dtype=np.float64)
            pp, pmw = perm_onesided(va, vb)
            audit_rows.append({
                "section": f"COHORT_{met}", "label": lbl,
                "n_tracts": int(len(va)), "n_pass": int(len(vb)),
                "value": round(float(va.mean()), 4),
                "extra": f"ctrl_mean={vb.mean():.4f}, diff={va.mean()-vb.mean():+.4f}, p_perm={pp:.4f}, p_mw={pmw:.4f}",
            })

    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(OUT / "stage4b_clean_density_audit.tsv", sep="\t", index=False)
    print(audit_df.to_string(index=False))
    return qc, tr, pg


def build_figure7(qc: pd.DataFrame, tr: pd.DataFrame, pg: pd.DataFrame) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8.6,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.7,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(14.8, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.05, 1.0], hspace=0.35, wspace=0.26)
    axA = fig.add_subplot(gs[:, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 1])

    # --- Panel A: Imputation Quality (GP>=0.99), Raw TV Concordance, & ROH Across All 17 Genomes ---
    order_map = {"EUR_OLEVANT": 0, "VENOSA": 1, "CTRL_CAP": 2, "CTRL_SG": 3}
    qc_s = qc.copy()
    qc_s["ord"] = qc_s["cohort"].map(order_map)
    qc_s = qc_s.sort_values(["ord", "gp99_frac"], ascending=[False, True]).reset_index(drop=True)
    col_map = {
        "EUR_OLEVANT": "#c0392b",
        "VENOSA": "#8e44ad",
        "CTRL_CAP": "#2980b9",
        "CTRL_SG": "#16a085",
    }
    ya = np.arange(len(qc_s))
    cols_a = [col_map[c] for c in qc_s["cohort"]]
    axA.barh(ya, qc_s["gp99_frac"] * 100.0, height=0.66, color=cols_a, alpha=0.88, edgecolor="white", zorder=3)
    axA.axvline(65.0, color="#222222", lw=1.0, ls="--", zorder=4, label="Pre-registered GP>=0.99 gate (65%)")

    for idx, r in qc_s.iterrows():
        pct = float(r["gp99_frac"]) * 100.0
        tv_c = float(r["raw_conc_tv"]) * 100.0
        roh = float(r["roh_sum4_cm"])
        roh_txt = f"ROH={roh:.0f}cM" if roh >= 4.0 else "ROH=0"
        star = " [d4D<1]" if (r["cohort"] == "EUR_OLEVANT" and r["dist4d_medjew"] < 1.0) else ""
        lbl_r = f"{pct:.1f}% | TV {tv_c:.2f}% | {roh_txt}{star}"
        x_txt = max(pct + 1.2, 66.5) if not r["pass_cov_gate"] else (pct + 1.0)
        axA.text(x_txt, idx, lbl_r, va="center", ha="left", fontsize=7.0,
                 fontweight="bold" if roh >= 40.0 or not r["pass_cov_gate"] else "normal",
                 color="#922b21" if roh >= 40.0 else ("#5d6d7e" if not r["pass_cov_gate"] else "#222222"))

    ylabs = []
    for _, r in qc_s.iterrows():
        loc_short = str(r["locality"]).replace("Italy_", "").replace("Croatia_", "").replace("Tunisia_", "").replace("Greece_", "").replace("Spain_", "").replace("Germany_", "").replace("France_", "").replace("_", " ")
        ylabs.append(f"{r['genetic_id']} ({loc_short})")
    axA.set_yticks(ya)
    axA.set_yticklabels(ylabs, fontsize=7.6)
    axA.set_ylim(-2.5, len(qc_s) - 0.3)
    axA.set_xlim(0, 154)
    axA.set_xlabel("Imputed Autosomal Sites with max(GP) >= 0.99 (%)")
    axA.set_title("A. Imputation Fidelity, Raw TV Concordance, & Diploid ROH", fontweight="bold", loc="left")
    axA.grid(True, axis="x", linestyle=":", alpha=0.35)

    from matplotlib.patches import Patch
    handles_a = [
        Patch(facecolor="#c0392b", alpha=0.88, label="European -oLevant (n=8; 6 inside MedJew 4D)"),
        Patch(facecolor="#8e44ad", alpha=0.88, label="Venosa 700 CE (n=2)"),
        Patch(facecolor="#2980b9", alpha=0.88, label="Matched Roman/Punic capture ctrls (n=5)"),
        Patch(facecolor="#16a085", alpha=0.88, label="Matched Roman shotgun ctrls (n=2)"),
    ]
    axA.legend(handles=handles_a, loc="lower center", ncol=2, frameon=True, framealpha=0.95, fontsize=6.7, columnspacing=0.9)

    # --- Panel B: Forensic ancIBD SNP Density vs Tract Length (Positive Ctrl vs Cross-Era) ---
    ce = tr[(tr["pair_type"] == "CROSS_ERA") & (tr["iid2"] != "I14852.AG")].copy()
    pos = tr[(tr["pair_type"] == "WITHIN_4B") & (tr["iid1"].isin(["I33809.TW", "I33893.TW"])) & (tr["iid2"].isin(["I33809.TW", "I33893.TW"]))].copy()

    ce_cen = ce[ce["spans_centro_mhc"]]
    ce_nc_lo = ce[(~ce["spans_centro_mhc"]) & (ce["anc_snps_per_cm"] < 220.0)]
    ce_cln = ce[ce["clean_220"]]

    axB.scatter(ce_cen["anc_snps_per_cm"], ce_cen["length_cm"], s=20, c="#bdc3c7", alpha=0.72, edgecolors="#7f8c8d", linewidths=0.35, label=f"Cross-era centromere/MHC (n={len(ce_cen)})", zorder=3)
    axB.scatter(ce_nc_lo["anc_snps_per_cm"], ce_nc_lo["length_cm"], s=24, c="#f39c12", alpha=0.78, edgecolors="#7e5109", linewidths=0.4, label=f"Cross-era sparse <220 SNPs/cM (n={len(ce_nc_lo)})", zorder=4)
    axB.scatter(ce_cln["anc_snps_per_cm"], ce_cln["length_cm"], s=44, c="#2980b9", marker="s", alpha=0.92, edgecolors="#154360", linewidths=0.55, label=f"Cross-era clean >=220 SNPs/cM (n={len(ce_cln)}, 0 >=8 cM)", zorder=6)
    axB.scatter(pos["anc_snps_per_cm"], pos["length_cm"], s=42, c="#27ae60", marker="^", alpha=0.90, edgecolors="#145a32", linewidths=0.5, label=f"Hvar pos. ctrl I33809×I33893 (n={len(pos)}, 1,200 cM)", zorder=5)

    axB.axvline(220.0, color="#c0392b", lw=1.1, ls="--", zorder=7)
    axB.axhline(8.0, color="#333333", lw=0.9, ls=":", zorder=7)
    axB.text(212, 69, "Ringbauer >=220\nSNPs/cM gate", fontsize=7.1, fontweight="bold", color="#922b21", ha="right", va="top")
    axB.annotate(
        "0 clean cross-era\ntracts >= 8 cM",
        xy=(465, 8.2), xytext=(475, 29),
        ha="center", va="center", fontsize=7.1, fontweight="bold", color="#154360",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#2980b9", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#2980b9", lw=0.9),
        zorder=8,
    )

    axB.set_xlim(0, 560)
    axB.set_ylim(0, 76)
    axB.set_xlabel("ancIBD Marker Density Inside Tract (1240k SNPs / cM)")
    axB.set_ylabel("Called ancIBD Tract Length (cM)")
    axB.set_title("B. Forensic SNP-Density & Centromere Audit (527 Cross-Era Pairs)", fontweight="bold", loc="left")
    axB.grid(True, linestyle=":", alpha=0.35)
    axB.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.8)

    # --- Panel C: Cohort Cross-Era Sharing Rate vs Matched Controls & Medieval Benchmark ---
    pg_pass = pg[pg["pass_cov_gate"]].copy()
    groups = [
        ("EUR -oLevant\nAll (n=8)", pg_pass[pg_pass["cohort"] == "EUR_OLEVANT"], "#c0392b"),
        ("EUR -oLevant\nd4D<1 (n=6)", pg_pass[(pg_pass["cohort"] == "EUR_OLEVANT") & (pg_pass["dist4d_medjew"] < 1.0)], "#e74c3c"),
        ("Venosa\n700 CE (n=2)", pg_pass[pg_pass["cohort"] == "VENOSA"], "#8e44ad"),
        ("Matched Roman/\nPunic Ctrl (n=6)", pg_pass[pg_pass["cohort"].isin(["CTRL_CAP", "CTRL_SG"])], "#2980b9"),
    ]
    x = np.arange(len(groups))
    w = 0.25
    u_ver6 = [float(g["unfilt_ver6_per_pair"].mean()) for _, g, _ in groups]
    c_ver6 = [float(g["clean220_ver6_per_pair"].mean()) for _, g, _ in groups]
    c_ver8 = [float(g["clean220_ver8_n"].mean()) for _, g, _ in groups]

    b1 = axC.bar(x - w, u_ver6, width=w * 0.92, color="#7f8c8d", alpha=0.85, edgecolor="white", label="Unfiltered raw-ver. >=6 cM", zorder=3)
    b2 = axC.bar(x,     c_ver6, width=w * 0.92, color="#1f618d", alpha=0.92, edgecolor="white", label="Clean >=220/cM raw-ver. >=6 cM", zorder=3)
    b3 = axC.bar(x + w, c_ver8, width=w * 0.92, color="#c0392b", alpha=0.90, edgecolor="white", label="Clean >=220/cM >=8 cM (all 0.00)", zorder=3)

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            axC.text(bar.get_x() + bar.get_width() / 2.0, h + 0.08, f"{h:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#222222")

    # Inset callout neatly in upper-right clear of upper-left compact legend
    axC.text(
        0.985, 0.96,
        "Medieval Jewish >=8 cM benchmark:\n"
        "• Norwich 1190 × Erfurt-ME: 31.2 cM\n"
        "• Norwich 1190 × Tàrrega-W: 27.5 cM\n"
        "• Stage 4b clean >=8 cM: 0.00 cM",
        transform=axC.transAxes, ha="right", va="top", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fef9e7", edgecolor="#b7950b", alpha=0.96),
        zorder=8,
    )

    axC.set_xticks(x)
    axC.set_xticklabels([lbl for lbl, _, _ in groups], fontsize=7.9, fontweight="bold")
    axC.set_ylim(0, 4.35)
    axC.set_ylabel("Mean Cross-Era IBD per Medieval Pair\n(cM/pair across 31 unique Tàrrega/Erfurt)")
    axC.set_title("C. Cross-Era Cohort Test vs. Matched Controls", fontweight="bold", loc="left")
    axC.grid(True, axis="y", linestyle=":", alpha=0.35)
    axC.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.7)

    fig.suptitle(
        "Stage 4b: Diploid Imputation & Short-IBD (6–12 cM) Cross-Era Bridge Test Across 17 Roman, Late Antique, & Early Medieval Genomes",
        fontsize=11.1, fontweight="bold", y=0.985,
    )
    fig.subplots_adjust(top=0.92, bottom=0.07, left=0.19, right=0.985)
    for ext in ("pdf", "png"):
        out_p = FIG / f"fig7_stage4b_roman_short_ibd_and_qc.{ext}"
        fig.savefig(out_p, dpi=300)
        print(f"Wrote {out_p} ({out_p.stat().st_size:,} bytes)")
    plt.close(fig)


if __name__ == "__main__":
    qc, tr, pg = run_density_audit()
    build_figure7(qc, tr, pg)
