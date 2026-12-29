#!/usr/bin/env python3
"""Generate publication-quality 4-panel summary figure for Study 13."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def load_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    ar_rows = {(r["corridor"], r["cohort"]): r for r in load_tsv("exp1b_allrare_control.tsv")}
    clock_rows = {(r["pattern_subset"], r["cohort"]): r for r in load_tsv("exp2b_cis_coupling_clock.tsv")}
    assort_rows = load_tsv("exp3b_cross_chrom_assortment.tsv")
    contrast_rows = load_tsv("exp3a_jewish_core_regional_contrasts.tsv")

    fig, axes = plt.subplots(2, 2, figsize=(17.0, 12.2), dpi=300)
    fig.subplots_adjust(left=0.062, right=0.978, top=0.895, bottom=0.065, wspace=0.36, hspace=0.36)

    C_AFRO = "#c95b1e"
    C_SSA = "#1c6b82"
    C_MAG = "#7a4988"
    C_MJ = "#8b1e3f"
    C_NULL = "#5d6d7e"

    # =========================================================================
    # PANEL A: Time-Sliced Mediterranean Curves (AFRO_MAGHREB & SSA_WCS_SPEC)
    # =========================================================================
    ax = axes[0, 0]
    ordered_cohorts = [
        ("Italy_PreRoman", "Italy\nPre-Rom"),
        ("Italy_Imperial", "Italy\nImperial"),
        ("Italy_LateAnt", "Italy\nLateAnt"),
        ("Italy_EarlyMed", "Italy\nEarlyMed"),
        ("Italy_HighLateMed", "Italy\nHighMed"),
        ("Iberia_PreRoman", "Iberia\nPre-Rom"),
        ("Iberia_Rom_LateAnt", "Iberia\nRom/LA"),
        ("Iberia_EarlyMed", "Iberia\nEarlyMed"),
        ("Iberia_Islamic_HighMed", "Iberia\nIsl/HighM"),
        ("Levant_Rom_Med", "Levant\nRom/Med"),
        ("AegeanAnat_PreRoman", "Aegean\nPre-Rom"),
        ("AegeanAnat_Rom_LateAnt", "Aegean\nRom/LA"),
        ("Punic_Core_Med", "Punic\nCore Med"),
        ("Med_NW_EUR_Null", "NW EUR\nNull"),
        ("Eastern_EUR_Med", "East EUR\nMed"),
    ]
    x = np.arange(len(ordered_cohorts), dtype=float)
    y_afro = np.array([float(ar_rows[("AFRO_MAGHREB", c)]["rate"]) * 1000.0 for c, _ in ordered_cohorts])
    e_afro = np.array([float(ar_rows[("AFRO_MAGHREB", c)]["jk_se"]) * 1960.0 for c, _ in ordered_cohorts])
    y_ssa = np.array([float(ar_rows[("SSA_WCS_SPEC", c)]["rate"]) * 1000.0 for c, _ in ordered_cohorts])
    e_ssa = np.array([float(ar_rows[("SSA_WCS_SPEC", c)]["jk_se"]) * 1960.0 for c, _ in ordered_cohorts])

    for s_i, e_i, bg in [(0, 4, "#f4f6f8"), (5, 8, "#fdf6f0"), (9, 9, "#f3f7f2"), (10, 11, "#f6f2f9")]:
        ax.axvspan(s_i - 0.45, e_i + 0.45, color=bg, alpha=0.75, zorder=0)

    for seg in (slice(0, 5), slice(5, 9), slice(10, 12)):
        ax.plot(x[seg], y_afro[seg], "-", color=C_AFRO, lw=1.6, alpha=0.75, zorder=2)
        ax.plot(x[seg], y_ssa[seg], "-", color=C_SSA, lw=1.6, alpha=0.75, zorder=2)

    ax.errorbar(x, y_afro, yerr=e_afro, fmt="o", color=C_AFRO, ms=5.5, elinewidth=1.2, capsize=2.5,
                label="AFRO_MAGHREB (1,741 AllRare TVs; EM r=0.94)", zorder=4)
    ax.errorbar(x, y_ssa, yerr=e_ssa, fmt="s", color=C_SSA, ms=5.0, elinewidth=1.2, capsize=2.5,
                label="SSA_WCS_SPEC (7,812 AllRare TVs; EM r=0.82)", zorder=4)

    mj_afro = float(ar_rows[("AFRO_MAGHREB", "Medieval_Jewish_All43")]["rate"]) * 1000.0
    mj_afro_me = float(ar_rows[("AFRO_MAGHREB", "Erfurt_ME")]["rate"]) * 1000.0
    mj_afro_eu = float(ar_rows[("AFRO_MAGHREB", "Erfurt_EU")]["rate"]) * 1000.0
    mj_afro_ag = float(ar_rows[("AFRO_MAGHREB", "Medieval_Jewish_AG_TW_36")]["rate"]) * 1000.0
    mj_ssa = float(ar_rows[("SSA_WCS_SPEC", "Medieval_Jewish_All43")]["rate"]) * 1000.0

    ax.axhline(mj_afro, color=C_AFRO, ls="--", lw=1.35, alpha=0.9, zorder=3)
    ax.axhspan(mj_afro_eu, mj_afro_me, color=C_AFRO, alpha=0.09, zorder=1)
    ax.axhline(mj_ssa, color=C_SSA, ls=":", lw=1.45, alpha=0.9, zorder=3)

    ax.text(14.45, mj_afro_me + 0.25, f"Erfurt-ME ({mj_afro_me:.1f}) / Tàrrega (7.6)",
            ha="right", va="bottom", fontsize=7.4, color=C_AFRO, fontweight="bold")
    ax.text(14.45, mj_afro - 0.16, f"MJ All43 ({mj_afro:.1f}) / AG·TW36 ({mj_afro_ag:.1f})",
            ha="right", va="top", fontsize=7.4, color=C_AFRO)
    ax.text(14.45, mj_ssa + 0.15, f"MJ All43 SSA_WCS ({mj_ssa:.2f})",
            ha="right", va="bottom", fontsize=7.4, color=C_SSA, fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in ordered_cohorts], rotation=40, ha="right", fontsize=7.5)
    ax.set_xlim(-0.6, len(ordered_cohorts) - 0.2)
    ax.set_ylim(0, 12.6)
    ax.set_ylabel("Purged AllRare minor allele rate (per 1,000 calls, ±95% JK CI)")
    ax.set_title("A. Time-Sliced Mediterranean Trajectories vs. Medieval Jewish Strata", pad=8)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#d0d7de")
    ax.grid(axis="y", ls=":", alpha=0.35)

    # =========================================================================
    # PANEL B: Cross-Chromosome Independent-Assortment Clock (Exp 3B)
    # =========================================================================
    ax = axes[0, 1]
    a_lookup = {(r["test_type"], r["corridor"], r["stratum"]): r for r in assort_rows}

    b_items = [
        ("Iberia Islamic/HighMed (n=55)", "empirical_allrare", "Iberia_Islamic_HighMed", "pos"),
        ("Punic oAfrica (n=14)", "empirical_allrare", "Punic_oAfrica", "pos"),
        ("Italy Imperial (n=87)", "empirical_allrare", "Italy_Imperial", "pos"),
        ("Sim: All43 + 15% F1 (q=50%)", "power_allrare_15pct_F1_q50", "Medieval_Jewish_All43", "sim"),
        ("Sim: All43 + 15% F2 (q=25%)", "power_allrare_15pct_F2_q25", "Medieval_Jewish_All43", "sim"),
        ("Sim: All43 + 25% F3 (q=12.5%)", "power_allrare_25pct_F3_q125", "Medieval_Jewish_All43", "sim"),
        ("MJ Within-Stratum HC34 (n=34)", "empirical_allrare_hc", "WithinStratum_HC34", "mj"),
        ("Erfurt High-Cov (n=24)", "empirical_allrare_hc", "Erfurt_HighCov24", "mj"),
        ("Tàrrega High-Cov (n=7)", "empirical_allrare_hc", "Tarrega_HighCov7", "mj"),
        ("MJ All43 (RareCluster EM, n=43)", "empirical", "Medieval_Jewish_All43", "mj"),
        ("Med NW Europe Null (n=250)", "empirical_allrare", "Med_NW_EUR_Null", "null"),
    ]
    y_pos = np.arange(len(b_items), dtype=float)[::-1]
    h = 0.34
    pill = dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.88)
    for yi, (lbl, ttype, strat, grp) in zip(y_pos, b_items):
        r_af = a_lookup[(ttype, "AFRO_MAGHREB", strat)]
        r_ss = a_lookup[(ttype, "SSA_WCS_SPEC", strat)]
        v_af = float(r_af["rod_resid"])
        v_ss = float(r_ss["rod_resid"])
        alpha_b = 0.88 if grp != "sim" else 0.48
        hatch_b = "///" if grp == "sim" else None

        ax.barh(yi + h / 2, v_af, height=h, color=C_AFRO, alpha=alpha_b, hatch=hatch_b, edgecolor="white", lw=0.6, zorder=3)
        ax.barh(yi - h / 2, v_ss, height=h, color=C_SSA, alpha=alpha_b, hatch=hatch_b, edgecolor="white", lw=0.6, zorder=3)

        if grp == "sim":
            p_af = r_af["perm_p_onesided_resid"].replace("power=", "pwr ")
            p_ss = r_ss["perm_p_onesided_resid"].replace("power=", "pwr ")
        else:
            pf_a = float(r_af["perm_p_onesided_resid"])
            pf_s = float(r_ss["perm_p_onesided_resid"])
            p_af = f"p={pf_a:.3f}" if pf_a >= 0.002 else "p=0.001"
            p_ss = f"p={pf_s:.3f}" if pf_s >= 0.002 else "p=0.001"
        tx_af = max(v_af + 0.14, 1.08) if v_af < 1.0 else v_af + 0.14
        tx_ss = max(v_ss + 0.14, 1.08) if v_ss < 1.0 else v_ss + 0.14
        ax.text(tx_af, yi + h / 2, f"{v_af:.2f} ({p_af})", va="center", ha="left", fontsize=6.9, color="#7d3610", bbox=pill, zorder=5)
        ax.text(tx_ss, yi - h / 2, f"{v_ss:.2f} ({p_ss})", va="center", ha="left", fontsize=6.9, color="#124a5c", bbox=pill, zorder=5)

    ax.axvline(1.0, color="#222222", ls="--", lw=1.2, zorder=4)
    ax.axhline(7.5, color="#bdc3c7", ls=":", lw=0.9)
    ax.axhline(4.5, color="#bdc3c7", ls=":", lw=0.9)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([x[0] for x in b_items], fontsize=7.9)
    ax.set_xlim(0, 11.6)
    ax.set_xlabel("Call-rate & assay-adjusted cross-chromosome overdispersion ($R_{\\mathrm{OD}}$; 1.0 = independent)")
    ax.set_title("B. Cross-Chromosome Assortment Clock & Calibrated Power (Exp 3B)", pad=8)
    leg_b = [
        Patch(facecolor=C_AFRO, alpha=0.88, label="AFRO_MAGHREB"),
        Patch(facecolor=C_SSA, alpha=0.88, label="SSA_WCS_SPEC"),
        Patch(facecolor="#888888", alpha=0.45, hatch="///", label="Calibrated F1–F3 power sims"),
    ]
    ax.legend(handles=leg_b, loc="lower right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#d0d7de")
    ax.grid(axis="x", ls=":", alpha=0.35)

    # =========================================================================
    # PANEL C: Two-Scale Cis-Coupling Clock (Exp 2B) — Clean Zoomed Y + SSA Callout
    # =========================================================================
    ax = axes[1, 0]
    c_cohorts_zoom = [
        ("Levant_BA_IA", "Levant BA/IA", "#2e7d32", "s", (8, 12)),
        ("Med_NW_EUR_Null", "NW EUR Null", C_NULL, "o", (-24, 16)),
        ("Medieval_Jewish_All43", "MJ All43", C_MJ, "*", (-52, -16)),
        ("Medieval_Jewish_AG_TW_36", "MJ AG·TW36", C_MJ, "^", (14, -18)),
        ("Iberia_Rom_LateAnt", "Iberia Rom/LA", "#d35400", "o", (-28, 17)),
        ("Iberia_Islamic_HighMed", "Iberia Isl/HighM", "#d35400", "D", (-14, -20)),
        ("Levant_Rom_Med", "Levant Rom/Med", "#2e7d32", "o", (14, 15)),
        ("Italy_Imperial", "Italy Imperial", "#34495e", "o", (8, -14)),
        ("Italy_LateAnt", "Italy LateAnt", "#34495e", "s", (-48, -22)),
        ("Maghreb_Core", "Maghreb Core", C_MAG, "D", (10, 12)),
    ]
    ax.axhline(0.0, color="#666666", ls="--", lw=1.0, zorder=1)
    ax.axvline(0.0, color="#666666", ls="--", lw=1.0, zorder=1)
    lbl_pill = dict(facecolor="white", alpha=0.86, edgecolor="none", pad=0.7)
    for cname, lbl, col, mk, (dx, dy) in c_cohorts_zoom:
        row = clock_rows[("maghreb_africa_patterns", cname)]
        xv = float(row["micro_ll_rel_gain"])
        yv = float(row["meso_mean_dll"])
        ye = float(row["meso_dll_jk_se"])
        msz = 11.0 if mk == "*" else 6.4
        ax.errorbar(xv, yv, yerr=ye, fmt=mk, color=col, ms=msz, elinewidth=1.15, capsize=2.5, zorder=4)
        ax.annotate(
            lbl, (xv, yv), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.4, color=col, fontweight="bold" if "MJ" in lbl else "normal",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.65),
            bbox=lbl_pill,
            zorder=6,
        )

    # Clean non-overlapping callout box for off-scale SSA_WCS source
    ssa_r = clock_rows[("maghreb_africa_patterns", "SSA_WCS")]
    ax.text(
        0.97, 0.94,
        f"Source benchmark (off-scale ↑):\nSSA_WCS (n=43)\n"
        f"Micro LOO LL gain = +{float(ssa_r['micro_ll_rel_gain']):.3f}\n"
        f"Meso 1–2.5 cM Δℓ = +{float(ssa_r['meso_mean_dll']):.3f} ± {float(ssa_r['meso_dll_jk_se']):.3f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.6, color="#0e4f63",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#eaf4f7", edgecolor=C_SSA, lw=1.0),
        zorder=6,
    )

    ax.set_xlim(-0.085, 0.39)
    ax.set_ylim(-0.028, 0.044)
    ax.set_xlabel("Microscale (<0.5 cM) RareCluster LOO log-loss relative gain")
    ax.set_ylabel("Mesoscale (1–2.5 cM) chain coupling $\\Delta\\ell$ (±1 JK SE)")
    ax.set_title("C. Two-Scale Cis-Coupling Clock on Purged African/Maghrebi Patterns (Exp 2B)", pad=8)
    ax.grid(ls=":", alpha=0.35)

    # Inset: Gate0c 50%-masking invariance
    ins = ax.inset_axes([0.055, 0.56, 0.42, 0.37])
    ins_labels = ["Binary\n50% mask", "EM $\\pi$\n50% mask", "EM post.\n50% mask"]
    ins_vals = [0.000, 1.024, 0.945]
    ins_cols = ["#b03a2e", "#1e8449", "#2874a6"]
    bars = ins.bar(np.arange(3), ins_vals, color=ins_cols, width=0.56, alpha=0.88, edgecolor="white")
    ins.axhline(1.0, color="#222222", ls="--", lw=0.9)
    for b, v in zip(bars, ins_vals):
        y_t = max(v + 0.05, 1.04) if 0.85 <= v <= 1.0 else v + 0.05
        ins.text(b.get_x() + b.get_width() / 2, y_t, f"{v:.2f}×", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ins.set_xticks(np.arange(3))
    ins.set_xticklabels(ins_labels, fontsize=6.7)
    ins.set_ylim(0, 1.35)
    ins.set_title("Gate0c: MJ43 50%-Masking Ratio", fontsize=7.4, fontweight="bold", pad=3)
    ins.set_facecolor("#fafbfc")
    ins.tick_params(axis="y", labelsize=6.7)

    # =========================================================================
    # PANEL D: 198 Shared Pure-MJ IBD Core Precursor Contrasts (Exp 3A)
    # =========================================================================
    ax = axes[1, 1]
    c_map = {(r["core_subset"], r["region"], r["reference_region"]): r for r in contrast_rows}
    d_regions = [
        ("AegeanAnat_Rom_LateAnt", "Aegean/Anatolia Rom–LateAnt"),
        ("AegeanAnat_Byz_Med", "Aegean/Anatolia Byz–Med"),
        ("AegeanAnat_PreRoman", "Aegean/Anatolia Pre-Roman"),
        ("Italy_Imperial", "Italy Imperial (100 BCE–300 CE)"),
        ("Italy_LateAnt_Med", "Italy LateAnt–Med"),
        ("Levant_Rom_Med", "Levant Roman–Med"),
        ("Levant_BA_IA", "Levant Bronze/Iron Age"),
        ("Punic_Core_Med", "Punic Core Med"),
        ("Italy_PreRoman", "Italy Pre-Roman"),
        ("Iberia_PreRoman", "Iberia Pre-Roman"),
        ("Med_NW_EUR_Null", "Med NW Europe Null"),
        ("Iberia_EarlyMed_Islamic", "Iberia EarlyMed–Islamic"),
        ("Iberia_Rom_LateAnt", "Iberia Rom–LateAnt"),
        ("Maghreb_Core", "Maghreb Core (2.58× vs ctrl)"),
        ("SSA_All", "Sub-Saharan Africa (1.18×, ns)"),
    ]
    y_d = np.arange(len(d_regions), dtype=float)[::-1]
    vals_pure, vals_me, vals_eu, stars = [], [], [], []
    for rcode, _ in d_regions:
        rp = c_map[("Pure_MJ_Cores", rcode, "Eastern_EUR_Med")]
        rme = c_map[("Erfurt_ME_Cores", rcode, "Eastern_EUR_Med")]
        reu = c_map[("Erfurt_EU_Cores", rcode, "Eastern_EUR_Med")]
        vals_pure.append(float(rp["meanp_dod"]) * 100.0)
        vals_me.append(float(rme["meanp_dod"]) * 100.0)
        vals_eu.append(float(reu["meanp_dod"]) * 100.0)
        if rcode != "Med_NW_EUR_Null":
            rnw = c_map[("Pure_MJ_Cores", rcode, "Med_NW_EUR_Null")]
            star = "†" if (float(rnw["conf_dod"]) > 0 and float(rnw["conf_wilcoxon_p"]) < 0.05) else ""
        else:
            star = ""
        stars.append(star)

    bar_cols = []
    for i, (rcode, _) in enumerate(d_regions):
        if rcode == "Med_NW_EUR_Null":
            bar_cols.append(C_NULL)
        elif rcode == "Maghreb_Core":
            bar_cols.append(C_AFRO)
        elif rcode == "SSA_All":
            bar_cols.append(C_SSA)
        else:
            bar_cols.append("#1b6ca8")

    ax.barh(y_d, vals_pure, height=0.58, color=bar_cols, alpha=0.82, edgecolor="white", lw=0.6,
            label="Pure MJ cores (n=198) vs. Eastern_EUR_Med", zorder=3)
    ax.scatter(vals_me, y_d + 0.14, color="#7b241c", s=24, marker="o", zorder=5, label="Erfurt-ME cores (n=78)")
    ax.scatter(vals_eu, y_d - 0.14, color="#117864", s=24, marker="^", zorder=5, label="Erfurt-EU cores (n=66)")
    ax.axvline(0.0, color="#222222", ls="--", lw=1.15, zorder=4)

    for yi, v, vme, veu, star in zip(y_d, vals_pure, vals_me, vals_eu, stars):
        if v >= 0:
            x_txt = max(v, vme, veu) + 0.25
            ax.text(x_txt, yi, f"{v:+.2f}%{star}", va="center", ha="left", fontsize=7.2, color="#1a252f")
        else:
            x_txt = min(v, vme, veu) - 0.25
            ax.text(x_txt, yi, f"{v:+.2f}%", va="center", ha="right", fontsize=7.2, color="#34495e")

    ax.set_yticks(y_d)
    ax.set_yticklabels([lbl for _, lbl in d_regions], fontsize=7.8)
    ax.set_xlim(-10.2, 4.4)
    ax.set_xlabel("Paired core-carried vs. control $\\Delta\\overline{P}$ relative to Eastern_EUR_Med (×100)")
    ax.set_title("D. 198 Shared Pure-MJ IBD Core Precursor Contrasts (short_ld; † p<0.05 > NW EUR)", pad=8)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#d0d7de", fontsize=7.5)
    ax.grid(axis="x", ls=":", alpha=0.35)

    fig.suptitle(
        "Study 13: Two-Copy EM Pattern Biographies, Mediterranean Trajectories, Assortment Clocks & 278 Jewish IBD Cores",
        fontsize=12.4, fontweight="bold", y=0.968,
    )
    fig.text(
        0.5, 0.938,
        "Ratified atlas-catalog (manifest 91f503e7) + 14,478-row bundle (8baa81f0) + 43 primary medieval Jewish burials (11 Tàrrega, 28 Erfurt, 4 Norwich); basal East-Eurasian/Paleolithic alleles purged",
        ha="center", fontsize=8.6, color="#444444",
    )

    out_png = FIG / "pattern_em_biographies.png"
    out_pdf = FIG / "pattern_em_biographies.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved {out_png} ({out_png.stat().st_size} bytes) and {out_pdf} ({out_pdf.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
