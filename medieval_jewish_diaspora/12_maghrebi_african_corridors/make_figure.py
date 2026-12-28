#!/usr/bin/env python3
"""Generate publication-quality 4-panel summary figure for Study 12 (12_maghrebi_african_corridors)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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
        "font.size": 8.5,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.5,
        "figure.dpi": 220,
    })

    e1a = load_tsv("exp1a_rarepair_corridor_census.tsv")
    e1b = load_tsv("exp1b_cemetery_stratum_rates.tsv")
    e2a = load_tsv("exp2a_multicopy_clusters.tsv")
    e2b = load_tsv("exp2b_phase_review.tsv")

    fig = plt.figure(figsize=(17.2, 12.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.08], width_ratios=[1.10, 1.0], hspace=0.34, wspace=0.46,
                          left=0.11, right=0.975, top=0.875, bottom=0.095)

    fig.suptitle(
        "Study 12: Orthogonal Maghrebi vs. Sub-Saharan African Corridors and Unimputed Local Copy Continuity",
        fontsize=13.0, fontweight="bold", y=0.972, color="#1a1a1a",
    )
    fig.text(
        0.5, 0.941,
        "Ratified pattern_atlas 0.1.0 (atlas-catalog 91f503e7)  |  14,478-row bundle (8baa81f0)  |  43 medieval Jewish burials (zero ancient imputation)",
        ha="center", va="center", fontsize=9.0, color="#555555",
    )

    # =========================================================================
    # PANEL A: Orthogonal Transversion Panels (Exp 1B — 3 sub-strips)
    # =========================================================================
    gs_a = gs[0, 0].subgridspec(1, 3, wspace=0.12)
    groups_a = [
        ("Medieval_Jewish_All43", "Medieval Jewish (n=43)", "#1f5aa6", True),
        ("Medieval_Jewish_AG_TW_Only", "MJ capture-only (n=36)", "#4a89dc", True),
        ("Tarrega_Iberian_3", "Tàrrega-Iberian (n=3)", "#c96f16", False),
        ("Erfurt_ME_14", "Erfurt-ME (n=13)", "#d9822b", False),
        ("Erfurt_EU_11", "Erfurt-EU (n=12)", "#7f8c8d", False),
        ("Roman_Iberia", "Roman Iberia (n=296)", "#5d9c59", False),
        ("Roman_Italy", "Roman Italy (n=187)", "#7eb678", False),
        ("Levant_MiddleEast", "Levant / ME (n=137)", "#8e6c88", False),
        ("Punic_Core_Med", "Punic Core Med (n=381)", "#a88ba3", False),
        ("Med_NW_EUR_Null", "NW Europe null (n=250)", "#555555", False),
    ]
    panels_a = [
        ("TV_Maghreb_Indig_5x", "Indigenous Maghrebi\n(62 TVs; 5x spec.)", 100.0, 2.6),
        ("TV_Afro_Maghreb_Der", "Afro-Maghrebi\n(70 human-der. TVs)", 100.0, 3.6),
        ("TV_SSA_WCS_Der", "SSA West/Cent./South\n(212 der. TVs; 0% Mag.)", 100.0, 0.85),
    ]
    e1b_map = {(r["panel"], r["group"]): r for r in e1b}
    y_pos_a = np.arange(len(groups_a))[::-1]

    for pi, (pname, ptitle, scale, xmax) in enumerate(panels_a):
        ax = fig.add_subplot(gs_a[0, pi])
        nw_rate = float(e1b_map[(pname, "Med_NW_EUR_Null")]["rate"]) * scale
        ax.axvline(nw_rate, color="#999999", linestyle="--", linewidth=0.9, zorder=1)
        ax.axhspan(len(groups_a) - 2.5, len(groups_a) - 0.5, color="#eef4fc", zorder=0)

        for yi, (gkey, glabel, col, is_bold) in enumerate(groups_a):
            y = y_pos_a[yi]
            rec = e1b_map[(pname, gkey)]
            rate = float(rec["rate"]) * scale
            se = float(rec["jk_se"]) * scale
            ax.errorbar(
                rate, y, xerr=se, fmt="o", color=col,
                markersize=6.2 if is_bold else 4.8,
                elinewidth=1.4 if is_bold else 1.0,
                capsize=2.2, zorder=3,
            )
            if gkey == "Medieval_Jewish_All43":
                ratio = float(rec["ratio_vs_NW_Null"])
                ax.text(
                    min(rate + se + 0.04 * xmax, xmax * 0.98), y,
                    f"{ratio:.1f}x", va="center", ha="left",
                    fontsize=7.3, fontweight="bold", color=col,
                )

        ax.set_title(ptitle, fontsize=8.6, fontweight="bold", pad=6)
        ax.set_xlim(-0.04 * xmax, xmax)
        ax.set_ylim(-0.7, len(groups_a) - 0.3)
        ax.grid(axis="x", linestyle=":", alpha=0.45)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlabel("Derived allele rate (%)", fontsize=7.8)
        if pi == 0:
            ax.set_yticks(y_pos_a)
            ax.set_yticklabels([g[1] for g in groups_a])
            for tick, g in zip(ax.get_yticklabels(), groups_a):
                if g[3]:
                    tick.set_fontweight("bold")
                    tick.set_color("#163f75")
            ax.text(-0.55, 1.08, "A", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom")
        else:
            ax.set_yticks(y_pos_a)
            ax.set_yticklabels([])

    # =========================================================================
    # PANEL B: Ratified atlas-catalog rare_pair Sensitivity Tracks (Exp 1A)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    corridors_b = [
        ("MAGHREB_SPEC", "Maghreb\nSpec.\n(n=111)"),
        ("AFRO_MAGHREB", "Afro-\nMaghreb\n(n=120)"),
        ("SSA_WCS_SPEC", "SSA WCS\nSpec.\n(n=649)"),
        ("SSA_EAST_NUBIA_SPEC", "SSA East/\nNubia\n(n=103)"),
        ("SSA_BROAD", "SSA\nBroad\n(n=523)"),
    ]
    tracks_b = [
        ("all_vertices", "MJ all vertices", "#1f5aa6"),
        ("unique_4mb_loci", "MJ unique 4-Mb bins", "#4a89dc"),
        ("excl_chr16p11_SB676", "MJ excl. chr16p11/SB676", "#e67e22"),
        ("AG_TW_capture_only", "MJ AG/TW capture-only", "#2ca02c"),
        ("non_neanderthal", "MJ non-Neanderthal", "#8e44ad"),
    ]
    e1a_map = {(r["track"], r["corridor_tag"]): r for r in e1a}
    x_b = np.arange(len(corridors_b))
    w_b = 0.145
    offsets = np.linspace(-2 * w_b, 2 * w_b, len(tracks_b))

    for ti, (tkey, tlabel, tcol) in enumerate(tracks_b):
        vals = [float(e1a_map[(tkey, c[0])]["mj_rate"]) * 100.0 for c in corridors_b]
        ax_b.bar(x_b + offsets[ti], vals, width=w_b * 0.92, color=tcol, alpha=0.88, label=tlabel, zorder=3)

    # Overlay NW Europe null & Levant & Roman Italy horizontal markers per corridor (from all_vertices)
    for ci, (ckey, _) in enumerate(corridors_b):
        r_all = e1a_map[("all_vertices", ckey)]
        nw_r = float(r_all["Med_NW_EUR_Null_rate"]) * 100.0
        lev_r = float(r_all["Levant_MiddleEast_rate"]) * 100.0
        it_r = float(r_all["Roman_Italy_rate"]) * 100.0
        ax_b.hlines(nw_r, ci - 0.38, ci + 0.38, colors="#222222", linestyles="--", linewidth=1.3, zorder=5,
                    label="NW Europe null (all vtx)" if ci == 0 else None)
        ax_b.plot(ci, lev_r, marker="D", markersize=4.6, color="#8e6c88", markeredgecolor="white", markeredgewidth=0.5, zorder=6,
                  label="Levant / ME" if ci == 0 else None)
        ax_b.plot(ci, it_r, marker="^", markersize=5.0, color="#2e7d32", markeredgecolor="white", markeredgewidth=0.5, zorder=6,
                  label="Roman Italy" if ci == 0 else None)

    ax_b.annotate(
        "AG/TW capture-only drops on\nMaghreb (7/13 tags use non-capture SNPs)",
        xy=(0 + offsets[3], 0.14), xytext=(-0.38, 1.40),
        fontsize=6.9, color="#1f6d1f",
        arrowprops=dict(arrowstyle="->", color="#1f6d1f", lw=0.9, connectionstyle="arc3,rad=-0.12"),
        bbox=dict(boxstyle="round,pad=0.22", fc="#f4fbf4", ec="#a5d6a7", lw=0.6),
    )

    ax_b.set_title("Ratified atlas-catalog rare_pair Carriage Across Sensitivity Tracks", fontsize=9.6, fontweight="bold", pad=10)
    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels([c[1] for c in corridors_b])
    ax_b.set_ylabel("Carried rare_pair rate (% of callable pairs)")
    ax_b.set_ylim(0, 1.66)
    ax_b.grid(axis="y", linestyle=":", alpha=0.45)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#dddddd", fontsize=7.0)
    ax_b.text(-0.10, 1.07, "B", transform=ax_b.transAxes, fontsize=13.5, fontweight="bold", va="bottom")

    # =========================================================================
    # PANEL C: Exp 2A Raw-Transversion Multi-Copy Decomposition (fit_multicopy_cluster)
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    locus_meta = [
        ("P04_chr8_32_36Mb", "P04 chr8:32–36 Mb", "C=3: SB676+6 Maghreb |\nI13863+I18193 | Lev/ROQ3", "#c0392b"),
        ("P07_chr3_28_32Mb", "P07 chr3:28–32 Mb", "C=2: I14852+I13870+mota+6 EastAfr | ctls", "#1f5aa6"),
        ("P14_chr8_14_16Mb", "P14 chr8:14–16 Mb", "C=2: SB605+I13865 | SB604+I13864", "#1f5aa6"),
        ("chr3p21_46_52Mb", "chr3p21 46–52 Mb", "C=2: I22852+R70+HGDP672/635/568 | ctl", "#2e7d32"),
        ("NOVEL_chr16p11_32_36Mb", "Novel chr16p11 32–36 Mb", "C=2: SB676+ROQ7+I14852+I14737+ROQ11", "#d35400"),
        ("NOVEL_chr13_96_100Mb", "Novel chr13:96–100 Mb", "C=2: ROQ2+I13867 | SB605+controls", "#d35400"),
        ("chr3p21_49_52Mb", "chr3p21 49–52 Mb", "C=2: I22852+ROQ13+HGDP635/568 | ctl", "#2e7d32"),
        ("P08_chr3_96_100Mb", "P08 chr3:96–100 Mb", "C=1 (het TV sparsity; resolved in 2B)", "#95a5a6"),
        ("NOVEL_chr4_149_152Mb", "Novel chr4:149–152.5 Mb", "C=1 (17.7 kb Maghreb tag; sub-cM)", "#95a5a6"),
        ("P02_chr2_160_164Mb", "P02 chr2:160–164 Mb", "C=1 (sparse raw TV overlap, k=4)", "#95a5a6"),
        ("P17_chr10_22_26Mb", "P17 chr10:22–26 Mb", "C=1 (no multi-copy TV split, k=6)", "#95a5a6"),
        ("chr3p21_46_48Mb", "chr3p21 46–48 Mb", "C=1 (0.59 cM sub-block; 158 TVs)", "#95a5a6"),
    ]
    e2a_map = {r["locus"]: r for r in e2a}
    y_c = np.arange(len(locus_meta))[::-1]
    gains_c = [float(e2a_map[m[0]]["loco_gain"]) for m in locus_meta]
    cols_c = [m[3] for m in locus_meta]

    bars_c = ax_c.barh(y_c, gains_c, height=0.66, color=cols_c, alpha=0.88, edgecolor="#333333", linewidth=0.5, zorder=3)
    for yi, (lkey, llabel, note, col) in enumerate(locus_meta):
        y = y_c[yi]
        g = gains_c[yi]
        ntv = int(e2a_map[lkey]["n_tv"])
        if g > 0:
            ax_c.text(g + 0.45, y, f"+{g:.2f} ({ntv} TVs)  {note}", va="center", ha="left", fontsize=7.0, color="#222222", linespacing=1.08)
        else:
            ax_c.text(0.45, y, f"0.00 ({ntv} TVs)  {note}", va="center", ha="left", fontsize=6.9, color="#666666")

    ax_c.set_title("Exp 2A: Raw-Transversion Multi-Copy Splits (fit_multicopy_cluster)", fontsize=9.6, fontweight="bold", pad=10)
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([m[1] for m in locus_meta])
    ax_c.set_xlabel("Leave-one-block-out log-likelihood gain (LOCO gain)")
    ax_c.set_xlim(0, 44.0)
    ax_c.grid(axis="x", linestyle=":", alpha=0.45)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.text(-0.18, 1.05, "C", transform=ax_c.transAxes, fontsize=13.5, fontweight="bold", va="bottom")

    # =========================================================================
    # PANEL D: Exp 2B Modern-Focal phase_review (0.2.6, study40_replay)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    s40 = {(r["locus"], r["window_label"], r["case_id"]): r for r in e2b if r["config"] == "study40_replay"}
    cases_d = [
        ("P08", "chr3_96_100Mb_behar", "P08_behar_HG01979_sephardic6tur_ROQ2_PDS", "P08: HG01979 + sephardic6tur + ROQ2 (PDS)"),
        ("P08", "chr3_96_100Mb", "P08_HG02236_HG01979_I14737.AG_PPS", "P08: HG02236 + HG01979 + I14737 (PPS)"),
        ("P08", "chr3_96_100Mb", "P08_HG02236_ROQ2_ROQ7_PSS", "P08: HG02236 + ROQ2 + ROQ7 (PSS)"),
        ("P08", "chr3_96_100Mb", "P08_HG02236_ROQ2_I14737.AG_PSS", "P08: HG02236 + ROQ2 + I14737 (PSS)"),
        ("P08", "chr3_94_102Mb_flanks", "P08_HG02236_ROQ2_I14737.AG_PSS", "P08 flanks: HG02236 + ROQ2 + I14737"),
        ("P08", "chr3_96_100Mb", "P08_HG02236_ROQ2_I13870.AG_PSS", "P08: HG02236 + ROQ2 + I13870 (PSS)"),
        ("P08", "chr3_94_102Mb_flanks", "P08_NA19138_ROQ2_I14737.AG_PSS", "P08 AFR donor: NA19138 (YRI) flanks"),
        ("P04", "chr8_32_36Mb", "P04_HG01623_SB676.SG_I22866.AG_PSS", "P04 Maghreb: HG01623 + SB676 + I22866"),
        ("P04", "chr8_32_36Mb", "P04_HG01630_SB676.SG_I22866.AG_PSS", "P04 Maghreb: HG01630 + SB676 + I22866"),
        ("P04", "chr8_32_36Mb", "P04_HG01188_I13863.AG.TW_SB676.SG_PSS", "P04 cross-copy: I13863 vs SB676"),
        ("P07", "chr3_28_32Mb", "P07_NA19440_I14852.AG.TW_I13870.AG_PSS", "P07 EastAfr: NA19440 + I14852 + I13870"),
        ("chr3p21", "chr3_46_48Mb", "chr3p21_chr3_46_48Mb_HGDP00672.DG_I22852.AG_R70.SG_PSS", "chr3p21: HGDP672 + I22852 + R70 (0.59 cM)"),
        ("chr3p21", "chr3_46_48Mb", "chr3p21_chr3_46_48Mb_HGDP00672.DG_I22852.AG_KPN015.AG_PSS", "chr3p21 neg: HGDP672 + I22852 + KPN015"),
        ("NOVEL_chr4_150Mb", "chr4_149_152.5Mb", "chr4_150Mb_HG01047_I14740.SG_I14847.SG_PSS", "Novel chr4:150Mb: I14740 + I14847 (3.5 Mb)"),
        ("P08", "chr3_96_100Mb", "P08_NA12878_ROQ2_I14737.AG_PSS", "Neg ctrl: NA12878 (CEU) on P08"),
        ("P08", "chr3_96_100Mb", "P08_HG02236_ROQ2_ROQ3_PSS", "Neg ctrl: ROQ3 (non-carrier) on P08"),
    ]
    y_d = np.arange(len(cases_d))[::-1]
    states = [
        ("sp_p_cont", "Continuous", "#1b7837"),
        ("sp_p_pe", "Phase error", "#7fbf7b"),
        ("sp_p_bnd", "Genuine boundary", "#fdae61"),
        ("sp_p_comb", "Combined", "#d95f02"),
        ("sp_p_bg", "Background subgroup", "#878787"),
    ]

    lefts = np.zeros(len(cases_d))
    for skey, slabel, scol in states:
        vals = np.array([float(s40[(c[0], c[1], c[2])][skey]) for c in cases_d])
        ax_d.barh(y_d, vals, left=lefts, height=0.68, color=scol, alpha=0.92, label=slabel, edgecolor="white", linewidth=0.35)
        lefts += vals

    # Annotate called event label on right margin
    for yi, (loc, win, cid, lbl) in enumerate(cases_d):
        rec = s40[(loc, win, cid)]
        ev = rec["event_label"]
        short_ev = {
            "continuous": "continuous",
            "phase_error": "phase_err",
            "genuine_boundary": "boundary",
            "combined": "combined",
            "background_subgroup": "background",
            "unresolved": "unresolved",
        }[ev]
        ev_col = "#145a29" if ev in ("continuous", "phase_error") else ("#555555" if ev == "background_subgroup" else "#8c510a")
        ax_d.text(1.015, y_d[yi], short_ev, va="center", ha="left", fontsize=6.9,
                  fontweight="bold" if ev in ("continuous", "phase_error") else "normal", color=ev_col)

    ax_d.set_title("Exp 2B: Modern-Focal phase_review (0.2.6, study40_replay; 0/38 neg-ctrl FP)", fontsize=9.4, fontweight="bold", pad=10)
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([c[3] for c in cases_d], fontsize=7.4)
    ax_d.set_xlim(0, 1.24)
    ax_d.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax_d.set_xlabel("Posterior probability across factored phase-review hypotheses")
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.45, -0.145), ncol=5, frameon=False, fontsize=7.5)
    ax_d.text(-0.22, 1.05, "D", transform=ax_d.transAxes, fontsize=13.5, fontweight="bold", va="bottom")

    png_path = FIG / "maghrebi_african_corridors.png"
    pdf_path = FIG / "maghrebi_african_corridors.pdf"
    fig.savefig(png_path, dpi=220)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} ({png_path.stat().st_size:,} bytes) and {pdf_path} ({pdf_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
