#!/usr/bin/env python3
"""Generate publication-quality summary figures for Study 21 (21_phase_review_loci)."""
from __future__ import annotations

import collections
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

EVENT_COLORS = {
    "continuous": "#1b7837",
    "phase_error": "#2166ac",
    "genuine_boundary": "#d95f02",
    "combined": "#7570b3",
    "background_subgroup": "#b2182b",
    "unresolved": "#737373",
}


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def make_fig1(primary: list[dict[str, str]], tracks: dict[str, list[dict[str, str]]]) -> None:
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    })
    fig = plt.figure(figsize=(12.2, 6.6), dpi=220)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.38)

    # Panel A: Controls & GLIMPSE2 vs modern focal comparison
    ax_a = fig.add_subplot(gs[0, 0])
    by_id = {r["case_id"]: r for r in primary}
    order = [
        ("C1_erf_mat_same_pds", "C1 Erfurt mother-kids (PDS, GLIMPSE2)"),
        ("C1_erf_mat_same_10", "C1 Erfurt mother-kids (PSS 10 cM, GLIMPSE2)"),
        ("C1b_erf_mat_same_5", "C1b Erfurt mother-kids (PSS 5 cM, 16 TV)"),
        ("C5_norwich_chr2_same", "C5 Norwich trio chr2 (+) (PSS, GLIMPSE2)"),
        ("C2_erf_mat_xover_20", "C2 Erfurt maternal xover (PSS, GLIMPSE2)"),
        ("C3_erf_mat_opp_10", "C3 Erfurt opp-mat siblings (PSS, GLIMPSE2)"),
        ("C4_erf_g45_opp", "C4 Erfurt grave 45 opp-copy (PSS, GLIMPSE2)"),
        ("C6_norwich_chr10_opp", "C6 Norwich trio chr10 (-) (PSS, GLIMPSE2)"),
        ("L1c_chr4_opp_I14741", "L1c chr4 I14741>I14903>SB676 (-)"),
        ("L1a_chr4_3site_anc", "L1a chr4 3-site (ancient GLIMPSE2 P0)"),
        ("L1b_chr4_mod_roq2_pps", "L1b chr4 B0411-B0265-ROQ2 (modern Beagle)"),
        ("L1b_chr4_mod_sb676_pps", "L1b chr4 B0411-B0265-SB676 (modern Beagle)"),
        ("L1b_chr4_mod_i14903_pps", "L1b chr4 B0411-B0265-I14903 (modern Beagle)"),
        ("L5_chr10_roq4", "L5 chr10 ROQ4-Erfurt (16.4 cM GLIMPSE2)"),
        ("L6a_chr6_B0210_I14853_pps", "L6a chr6 B0210-B0019-I14853 (modern)"),
    ]
    ys = np.arange(len(order))[::-1]
    vals = [float(by_id[k]["fh_mean_common"]) for k, _ in order]
    sws = [float(by_id[k]["fh_exp_sw_tot"]) for k, _ in order]
    cols = [EVENT_COLORS[by_id[k]["event_label"]] for k, _ in order]

    bars = ax_a.barh(ys, vals, color=cols, height=0.68, alpha=0.88, edgecolor="#222222", linewidth=0.4)
    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([lbl for _, lbl in order], fontsize=7.6)
    ax_a.set_xlim(0, 1.56)
    ax_a.set_xlabel("Unconstrained FHMM mean P(common copy)")
    ax_a.set_title("A. Controls & GLIMPSE2 vs. modern focal phasing", fontweight="bold", loc="left")
    ax_a.axvline(0.5, color="#cccccc", linestyle=":", linewidth=0.8)
    ax_a.axhline(5.5, color="#888888", linestyle="--", linewidth=0.7)

    for y, v, sw, (k, _) in zip(ys, vals, sws, order):
        ev = by_id[k]["event_label"].replace("background_subgroup", "bg_subgrp").replace("genuine_boundary", "boundary")
        ax_a.text(v + 0.015, y, f"{v:.2f} (sw={sw:.1f}, {ev})", va="center", ha="left", fontsize=6.8, color="#222222")

    # Legend placed cleanly below Panel A (never occluding bottom bar)
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=EVENT_COLORS[k], edgecolor="#222222", linewidth=0.4, label=k.replace("_", " "))
        for k in ("continuous", "phase_error", "combined", "genuine_boundary", "background_subgroup", "unresolved")
    ]
    ax_a.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.48, -0.12), frameon=True, facecolor="white", framealpha=0.95, fontsize=7.0, ncol=3)

    # Panel B: Surgical diagnosis of Study 20 S27920 (chr12:93-102.9 cM)
    gs_b = gs[0, 1].subgridspec(3, 1, hspace=0.38)
    s27_specs = [
        ("L4b_chr12_S27920_sb676", "B1. B0379 + B0425 + raw SB676.SG (PPS): continuous 0.77, fh_c=0.997", "#1b7837"),
        ("L4a_chr12_S27920_sb604", "B2. B0379 + B0425 + raw SB604.SG (PPS): unresolved (MAP cont 0.53)", "#737373"),
        ("L4c_chr12_S27920_4way", "B3. 4-way SB604.SG + B0379 + B0425 + raw SB676.SG (PDDS): bg_subgrp 0.93", "#b2182b"),
    ]
    for idx, (cid, title, col) in enumerate(s27_specs):
        ax = fig.add_subplot(gs_b[idx, 0])
        pts = tracks[cid]
        x = np.array([float(r["center_cm"]) for r in pts])
        c_fh = np.array([float(r["fh_common"]) for r in pts])
        o_fh = np.array([float(r["fh_orientable"]) for r in pts])
        h0 = np.array([float(r["fh_col0"]) if r["fh_col0"] != "NA" else np.nan for r in pts])
        ax.fill_between(x, 0, c_fh, color=col, alpha=0.18)
        ax.plot(x, c_fh, color=col, linewidth=1.8, label="FHMM P(common)")
        mask_o = o_fh >= 0.50
        if np.any(mask_o & np.isfinite(h0)):
            ax.plot(x[mask_o], h0[mask_o], color="#e66101", linestyle="--", linewidth=1.2, label="P0 copy col0")
        ax.set_ylim(-0.04, 1.08)
        ax.set_xlim(93.0, 102.9)
        ax.set_ylabel("Posterior")
        ax.set_title(title, fontsize=7.8, fontweight="bold", loc="left")
        if idx == 0:
            ax.legend(loc="center right", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.9)
        if idx == 2:
            ax.set_xlabel("Chromosome 12 genetic position (cM, GRCh37)")

    fig.subplots_adjust(left=0.26, right=0.98, top=0.93, bottom=0.09)
    fig.savefig(FIG / "fig1_controls_and_s27920.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig1_controls_and_s27920.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2(primary: list[dict[str, str]], tracks: dict[str, list[dict[str, str]]]) -> None:
    plt.rcParams.update({
        "font.size": 8.2,
        "axes.titlesize": 8.6,
        "axes.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    })
    by_id = {r["case_id"]: r for r in primary}
    fig, axes = plt.subplots(2, 3, figsize=(12.2, 6.8), dpi=220)

    def plot_single(ax, cid: str, title: str, xlabel: str, show_switch: bool = False, show_bound: bool = False):
        pts = tracks[cid]
        x = np.array([float(r["center_cm"]) for r in pts])
        c_fh = np.array([float(r["fh_common"]) for r in pts])
        o_fh = np.array([float(r["fh_orientable"]) for r in pts])
        h0 = np.array([float(r["fh_col0"]) if r["fh_col0"] != "NA" else np.nan for r in pts])
        ax.fill_between(x, 0, c_fh, color="#1f78b4", alpha=0.14)
        ax.plot(x, c_fh, color="#1f78b4", linewidth=1.8, label="FHMM P(common)")
        m = (o_fh >= 0.50) & np.isfinite(h0)
        if np.any(m):
            ax.plot(x[m], h0[m], color="#d95f02", linestyle="--", linewidth=1.4, label="P0 copy col0")
        row = by_id[cid]
        if show_switch and row["switch_map_cm"] != "NA":
            sm = float(row["switch_map_cm"])
            slo, shi = float(row["switch_ci_lo"]), float(row["switch_ci_hi"])
            ax.axvspan(slo, shi, color="#d95f02", alpha=0.14)
            ax.axvline(sm, color="#d95f02", linestyle=":", linewidth=1.2, label=f"Switch {sm:.2f} cM")
        if show_bound and row["bound_map_cm"] != "NA":
            bm = float(row["bound_map_cm"])
            blo, bhi = float(row["bound_ci_lo"]), float(row["bound_ci_hi"])
            ax.axvspan(blo, bhi, color="#7570b3", alpha=0.15)
            ax.axvline(bm, color="#7570b3", linestyle="-.", linewidth=1.2, label=f"Bound {bm:.2f} cM")
        ax.set_ylim(-0.04, 1.08)
        ax.set_title(title, fontweight="bold", loc="left")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Posterior")
        ax.legend(loc="best", fontsize=6.6, frameon=True, facecolor="white", framealpha=0.88)

    # 1. Erfurt chr6 B0210 (L6a)
    plot_single(
        axes[0, 0], "L6a_chr6_B0210_I14853_pps",
        "A. Erfurt chr6 B0210 + B0019 + raw I14853 (PPS)\nphase_error 0.95; switch at 36.57 cM (5/5 & 9/9 ho)",
        "chr6 genetic position (cM)", show_switch=True,
    )

    # 2. Study 06 chr5 (L7a)
    plot_single(
        axes[0, 1], "L7a_jfp_chr5_pps",
        "B. Study 06 chr5 ItalyJew3 + ashkenazy7e + I13864\nleft entry 151.94 cM + switch 152.82 cM",
        "chr5 genetic position (cM)", show_switch=True, show_bound=True,
    )

    # 3. Study 06 chr15 (L8a)
    plot_single(
        axes[0, 2], "L8a_jfp_chr15_pps",
        "C. Study 06 chr15 ItalyJew10 + ashkenazy9w + I13865\nphase_error 0.66 (fh_c=0.97; ashk9w switch ~95 cM)",
        "chr15 genetic position (cM)", show_switch=True,
    )

    # 4. chr4:20 3-community overlay (L1b ROQ2/SB676/I14903 vs L1c opp-copy)
    ax4 = axes[1, 0]
    overlay_chr4 = [
        ("L1b_chr4_mod_roq2_pps", "B0411+B0265+ROQ2 (0.998)", "#1b7837", "-"),
        ("L1b_chr4_mod_sb676_pps", "B0411+B0265+SB676 (0.998)", "#2166ac", "--"),
        ("L1b_chr4_mod_i14903_pps", "B0411+B0265+I14903 (0.940)", "#7570b3", "-."),
        ("L1c_chr4_opp_I14741", "I14903+I14741+SB676 (0.008)", "#b2182b", ":"),
    ]
    for cid, lbl, col, ls in overlay_chr4:
        pts = tracks[cid]
        x = np.array([float(r["center_cm"]) for r in pts])
        y = np.array([float(r["fh_common"]) for r in pts])
        ax4.plot(x, y, color=col, linestyle=ls, linewidth=1.7, label=lbl)
    ax4.set_ylim(-0.04, 1.08)
    ax4.set_xlim(25.0, 34.9)
    ax4.set_title("D. chr4:20 three-community hotspot vs. opp-copy\nModern-focal continuous across all 3 cemeteries", fontweight="bold", loc="left")
    ax4.set_xlabel("chr4 genetic position (cM)")
    ax4.set_ylabel("FHMM P(common)")
    ax4.legend(loc="center left", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.9)

    # 5. chr5:60 I14903 partial boundary (L3b) vs L3a
    ax5 = axes[1, 1]
    for cid, lbl, col, ls in [
        ("L3a_chr5_norwich_g45", "SB604+SB676+I13867 (bound 72.3)", "#1b7837", "-"),
        ("L3b_chr5_I14903_anc", "SB676+SB604+I14903 (bound 68.6)", "#d95f02", "-"),
        ("L3c_chr5_mod_sb676_pps", "B0127+B0159+SB676 (bound 70.4)", "#2166ac", "--"),
    ]:
        pts = tracks[cid]
        x = np.array([float(r["center_cm"]) for r in pts])
        y = np.array([float(r["fh_common"]) for r in pts])
        ax5.plot(x, y, color=col, linestyle=ls, linewidth=1.7, label=lbl)
    ax5.axvline(68.575, color="#d95f02", linestyle=":", linewidth=1.1)
    ax5.axvline(72.280, color="#1b7837", linestyle=":", linewidth=1.1)
    ax5.set_ylim(-0.04, 1.08)
    ax5.set_xlim(62.9, 75.2)
    ax5.set_title("E. chr5:60 Norwich-Erfurt sub-interval boundaries\nResolves I14903 partial core (~68.6-71.5 cM)", fontweight="bold", loc="left")
    ax5.set_xlabel("chr5 genetic position (cM)")
    ax5.set_ylabel("FHMM P(common)")
    ax5.legend(loc="lower left", fontsize=6.1, frameon=True, facecolor="white", framealpha=0.92)

    # 6. Afro-Mediterranean P08 (chr3:109.2-116.6 cM)
    ax6 = axes[1, 2]
    for cid, lbl, col, ls in [
        ("L9a_p08_wide_roq2_pps", "IBS+CLM+ROQ2 (PPS, 32/32 ho)", "#1b7837", "-"),
        ("L9e_p08_wide_i14737_pps", "IBS+CLM+I14737 (PPS, 20/20 ho)", "#7570b3", "--"),
        ("L9g_p08_wide_seph_roq2", "IBS+CLM+seph6tur+ROQ2 (PDDS)", "#d95f02", "-."),
    ]:
        pts = tracks[cid]
        x = np.array([float(r["center_cm"]) for r in pts])
        y = np.array([float(r["fh_common"]) for r in pts])
        ax6.plot(x, y, color=col, linestyle=ls, linewidth=1.7, label=lbl)
    ax6.axvline(109.710, color="#555555", linestyle=":", linewidth=1.0, label="96-100 Mb core")
    ax6.axvline(111.938, color="#555555", linestyle=":", linewidth=1.0)
    ax6.set_ylim(-0.04, 1.08)
    ax6.set_xlim(109.18, 116.57)
    ax6.set_title("F. Afro-Med P08 (chr3:94-106 Mb; 1000G phased)\nShared cliff boundary at 111.6-112.2 cM (~100.5 Mb)", fontweight="bold", loc="left")
    ax6.set_xlabel("chr3 genetic position (cM)")
    ax6.set_ylabel("FHMM P(common)")
    ax6.legend(loc="upper right", fontsize=6.2, frameon=True, facecolor="white", framealpha=0.9)

    fig.tight_layout(pad=1.2)
    fig.savefig(FIG / "fig2_resolved_orientation_profiles.pdf", bbox_inches="tight")
    fig.savefig(FIG / "fig2_resolved_orientation_profiles.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    primary = load_tsv(OUT / "phase_review_primary.tsv")
    tracks: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for r in load_tsv(OUT / "orientation_tracks.tsv"):
        tracks[r["case_id"]].append(r)
    make_fig1(primary, tracks)
    make_fig2(primary, tracks)
    print(f"Wrote figures to {FIG}")


if __name__ == "__main__":
    main()
