#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4d Modern Carrier Audit & Figure 8:
Screens H_chr9* (chr9: 82.12-88.70 Mb, reconstructed from I12991.AG x I14904.AG x I13869.AG)
against public 1000 Genomes CEU/TSI diploid donors (n=100) and public Gladstein-Hammer modern
Ashkenazi Jewish controls (n=272), maps exact 1 Mb diploid breakpoints of modern Ashkenazi
carriers against I12991.AG, I14904.AG, and I13869.AG, and generates Figure 8.

Run with public cache arguments once to generate outputs/stage4d_chr9_modern_*.tsv, or without
arguments to regenerate Figure 8 directly from committed outputs/stage4d_*.tsv tables.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
WORK = HERE / "work" / "stage4d"
FIG.mkdir(parents=True, exist_ok=True)


def run_modern_carrier_audit(donors_npz: Path, tier1_npz: Path, tier2_npz: Path) -> None:
    pinned = pd.read_csv(WORK / "h_chr9_pinned_codes.tsv", sep="\t")
    h_core = {int(r.bp37): int(r.h_chr9_aadr) for r in pinned.itertuples(index=False) if int(r.h_chr9_aadr) in (0, 2)}
    pad_map = {
        int(r.bp37): (float(r.cm), int(r.i12991_aadr), int(r.i14904_aadr), int(r.i13869_aadr))
        for r in pinned.itertuples(index=False)
    }

    # 1. Public 1000G CEU/TSI diploid donors (strictly public arrays only)
    with np.load(str(tier1_npz), allow_pickle=True) as t1:
        t1_chr = t1["chrom"].astype(np.int16)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_aids = [str(x) for x in t1["anc_ids"]]
        t1_anc = t1["anc_geno"]
    i14 = t1_aids.index("I14904.AG")
    idx9 = np.flatnonzero((t1_chr == 9) & (t1_bp >= 82_120_667) & (t1_bp <= 88_700_000))
    m_same = m_flip = 0
    for j in idx9:
        bp = int(t1_bp[j])
        if bp in h_core and t1_anc[i14, j] in (0, 2):
            if int(t1_anc[i14, j]) == h_core[bp]:
                m_same += 1
            else:
                m_flip += 1
    flip = m_flip > m_same

    with np.load(str(donors_npz), allow_pickle=True) as dz:
        d_geno = dz["geno"]
        d_ids = [str(x) for x in dz["ids"]]
        d_grp = [str(x) for x in dz["groups"]]

    sel_d, exp2_d = [], []
    for j in idx9:
        bp = int(t1_bp[j])
        if bp in h_core:
            c = (2 - h_core[bp]) if flip else h_core[bp]
            sel_d.append(j); exp2_d.append(c == 2)
    sel_d = np.array(sel_d, dtype=np.int64)
    exp2_d = np.array(exp2_d, dtype=bool)
    sub_d = d_geno[:, sel_d]
    inc_d = (exp2_d[None, :] & (sub_d == 0)) | ((~exp2_d[None, :]) & (sub_d == 2))
    cal_d = sub_d <= 2

    rows = []
    for k in range(len(d_ids)):
        nc = int(cal_d[k].sum())
        ni = int(inc_d[k].sum())
        rows.append({
            "sample_id": d_ids[k], "panel": f"1000G_{d_grp[k]}",
            "n_called": nc, "n_incomp": ni, "incomp_rate": round(ni / max(1, nc), 5),
        })

    # 2. Public Gladstein-Hammer 272 modern Ashkenazi Jewish controls (strictly public gh_geno only)
    with np.load(str(tier2_npz), allow_pickle=True) as t2:
        gh_geno = t2["gh_geno"]
        t2_chr = t2["chrom"].astype(np.int16)
        t2_bp = t2["bp37"].astype(np.int32)

    t2_idx9 = np.flatnonzero((t2_chr == 9) & (t2_bp >= 82_120_667) & (t2_bp <= 88_700_000))
    sel_g, exp2_g = [], []
    for j in t2_idx9:
        bp = int(t2_bp[j])
        if bp in h_core:
            c = (2 - h_core[bp]) if flip else h_core[bp]
            sel_g.append(j); exp2_g.append(c == 2)
    sel_g = np.array(sel_g, dtype=np.int64)
    exp2_g = np.array(exp2_g, dtype=bool)
    sub_g = gh_geno[:, sel_g]
    inc_g = (exp2_g[None, :] & (sub_g == 0)) | ((~exp2_g[None, :]) & (sub_g == 2))
    cal_g = sub_g <= 2

    for k in range(gh_geno.shape[0]):
        nc = int(cal_g[k].sum())
        ni = int(inc_g[k].sum())
        rows.append({
            "sample_id": f"GH_{k:03d}", "panel": "Modern_AJ_GH272",
            "n_called": nc, "n_incomp": ni, "incomp_rate": round(ni / max(1, nc), 5),
        })

    mdf = pd.DataFrame(rows).sort_values(["panel", "incomp_rate"]).reset_index(drop=True)
    mdf.to_csv(OUT / "stage4d_chr9_modern_carriers.tsv", sep="\t", index=False)

    # 3. 1 Mb diploid breakpoint ladder for top 2 modern AJ carriers (GH_205 & GH_128) across chr9: 80-95 Mb
    pad_idx = np.flatnonzero((t2_chr == 9) & (t2_bp >= 80_000_000) & (t2_bp <= 95_000_000))
    aligned = []
    for j in pad_idx:
        bp = int(t2_bp[j])
        if bp not in pad_map:
            continue
        cm_v, c12, c14, c13 = pad_map[bp]
        if flip:
            c12 = (2 - c12) if c12 <= 2 else 3
            c14 = (2 - c14) if c14 <= 2 else 3
            c13 = (2 - c13) if c13 <= 2 else 3
        aligned.append((bp, cm_v, int(gh_geno[205, j]), int(gh_geno[128, j]), c12, c14, c13))

    lrows = []
    for b0 in range(80, 95):
        sub = [x for x in aligned if b0 * 1_000_000 <= x[0] < (b0 + 1) * 1_000_000]
        if not sub:
            continue
        def ibs0_stat(a_idx: int, b_idx: int) -> tuple[int, int, float]:
            n = opp = 0
            for x in sub:
                u, v = x[a_idx], x[b_idx]
                if u <= 2 and v <= 2:
                    n += 1
                    if (u == 0 and v == 2) or (u == 2 and v == 0):
                        opp += 1
            return opp, n, round(opp / max(1, n), 5)

        o205_12, n205_12, r205_12 = ibs0_stat(2, 4)
        o205_14, n205_14, r205_14 = ibs0_stat(2, 5)
        o205_13, n205_13, r205_13 = ibs0_stat(2, 6)
        o128_12, n128_12, r128_12 = ibs0_stat(3, 4)
        o128_14, n128_14, r128_14 = ibs0_stat(3, 5)
        o128_13, n128_13, r128_13 = ibs0_stat(3, 6)
        lrows.append({
            "mb_start": b0, "mb_end": b0 + 1,
            "cm_start": round(sub[0][1], 2), "cm_end": round(sub[-1][1], 2),
            "gh205_i12991_opp": o205_12, "gh205_i12991_n": n205_12, "gh205_i12991_ibs0": r205_12,
            "gh205_i14904_opp": o205_14, "gh205_i14904_n": n205_14, "gh205_i14904_ibs0": r205_14,
            "gh205_i13869_opp": o205_13, "gh205_i13869_n": n205_13, "gh205_i13869_ibs0": r205_13,
            "gh128_i12991_opp": o128_12, "gh128_i12991_n": n128_12, "gh128_i12991_ibs0": r128_12,
            "gh128_i14904_opp": o128_14, "gh128_i14904_n": n128_14, "gh128_i14904_ibs0": r128_14,
            "gh128_i13869_opp": o128_13, "gh128_i13869_n": n128_13, "gh128_i13869_ibs0": r128_13,
        })
    pd.DataFrame(lrows).to_csv(OUT / "stage4d_chr9_modern_1mb_ladder.tsv", sep="\t", index=False)
    print(f"Wrote modern carriers ({len(mdf)} rows) and 1 Mb diploid breakpoint ladder ({len(lrows)} Mb bins).")


def build_figure8() -> None:
    fw = pd.read_csv(OUT / "stage4d_focal_windows_audit.tsv", sep="\t")
    tr = pd.read_csv(OUT / "stage4d_tracts_verified.tsv", sep="\t")
    lad = pd.read_csv(OUT / "stage4d_chr9_1cm_ladder.tsv", sep="\t")
    mlad = pd.read_csv(OUT / "stage4d_chr9_modern_1mb_ladder.tsv", sep="\t")
    anc_c = pd.read_csv(OUT / "stage4d_chr9_ancient_carriers.tsv", sep="\t")
    mod_c = pd.read_csv(OUT / "stage4d_chr9_modern_carriers.tsv", sep="\t")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8.6,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.8,
        "legend.fontsize": 7.2,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(15.0, 9.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.05, 1.0], hspace=0.36, wspace=0.25)
    axA = fig.add_subplot(gs[0, 0])
    axC = fig.add_subplot(gs[0, 1])
    axB = fig.add_subplot(gs[1, :])

    # --- Panel A: 11 Nominated Single-Window Pings vs Intact chr9 Diploid IBD ---
    q_b = fw[fw["source_tag"] != "08_s4b_overlap"]
    s4b = fw[fw["source_tag"] == "08_s4b_overlap"]
    chr9_hits = tr[(tr["iid1"] == "I12991.AG") & (tr["ch"] == 9) & (tr["clean_220"])].copy()

    axA.axvspan(6.0, 12.2, color="#eafaf1", alpha=0.75, zorder=1)
    axA.axvline(6.0, color="#1e8449", lw=1.0, ls="--", zorder=2)
    axA.axhline(1.0, color="#7f8c8d", lw=0.85, ls=":", zorder=2)

    axA.scatter(q_b["max_zero_ibs0_run_cm"], q_b["gp99_ibs0_ratio"], s=58, c="#2980b9", edgecolor="#154360", linewidths=0.7, zorder=4, label="Queue B nominated windows (n=8, 0 >=6 cM)")
    axA.scatter(s4b["max_zero_ibs0_run_cm"], s4b["gp99_ibs0_ratio"], s=56, c="#95a5a6", marker="s", edgecolor="#2c3e50", linewidths=0.7, zorder=4, label="Stage 4b review overlaps (n=3, 0 >=6 cM)")

    for r in chr9_hits.itertuples(index=False):
        ibs_rat = float(r.gp99_ibs0_in) / float(r.gp99_ibs0_out)
        axA.scatter([float(r.length_cm)], [ibs_rat], s=92, c="#c0392b", marker="*", edgecolor="#641e16", linewidths=0.7, zorder=6)

    axA.scatter([], [], s=92, c="#c0392b", marker="*", edgecolor="#641e16", linewidths=0.7, label="Clean chr9 IBD >=8 cM (I12991×I14904 / I13869)")

    # Non-overlapping curated callouts on Panel A
    label_offsets = {
        ("I33886.TW", "I14740.AG"): (0.18, -0.05, "left", "I33886×I14740 (chr12)"),
        ("I12991.AG", "I13866.AG"): (0.18, 0.03, "left", "I12991×I13866 (chr13, null)"),
        ("I20571.AG", "ROQ4"): (0.18, 0.01, "left", "I20571×ROQ4 (chr16)"),
        ("I33893.TW", "I13863.AG.TW"): (0.18, 0.02, "left", "I33893×I13863 (chr12)"),
        ("IND009.AG", "ROQ4"): (0.18, 0.02, "left", "IND009×ROQ4 (chr12)"),
    }
    for r in fw.itertuples(index=False):
        key = (r.lead_id, r.med_id)
        if key in label_offsets:
            dx, dy, ha, txt = label_offsets[key]
            axA.text(float(r.max_zero_ibs0_run_cm) + dx, float(r.gp99_ibs0_ratio) + dy, txt, fontsize=6.7, ha=ha, va="center", color="#222222")
    r267 = fw[(fw["lead_id"] == "I26752.AG") & (fw["med_id"] == "I14736.AG")].iloc[0]
    axA.annotate(
        "I26752×I14736 (chr1, directed)",
        xy=(float(r267["max_zero_ibs0_run_cm"]), float(r267["gp99_ibs0_ratio"])),
        xytext=(1.75, 0.28), ha="center", va="center", fontsize=6.7, color="#154360",
        arrowprops=dict(arrowstyle="->", color="#2980b9", lw=0.8),
    )

    axA.annotate(
        "I12991 × I14904 (10.57 cM)\nI12991 × I13869 (8.92 cM)\nchr9: 82.0–90.1 Mb (332 SNPs/cM)",
        xy=(9.75, 0.035), xytext=(8.85, 0.40),
        ha="center", va="center", fontsize=7.0, fontweight="bold", color="#78281f",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#c0392b", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#c0392b", lw=0.9),
        zorder=7,
    )
    axA.text(6.15, 0.90, "ancIBD >= 6 cM\nzone", fontsize=6.8, color="#1e8449", fontweight="bold", va="top")

    axA.set_xlim(0.2, 11.7)
    axA.set_ylim(-0.06, 1.24)
    axA.set_xlabel("Longest Contiguous 0-IBS0 Diploid Run or Clean ancIBD Tract (cM)")
    axA.set_ylabel("Window Diploid GP>=0.99 IBS0 / Genome-Wide IBS0")
    axA.set_title("A. Nominated Single-Window Pings (0/11 >=6 cM) vs. chr9 Intact IBD", fontweight="bold", loc="left")
    axA.grid(True, linestyle=":", alpha=0.35)
    axA.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.7)

    # --- Panel C: H_chr9* Carrier Specificity Across 428 Ancient & Modern Genomes ---
    trio_ids = {"I12991.AG", "I14904.AG", "I13869.AG"}
    trio_vals = anc_c[anc_c["genetic_id"].isin(trio_ids)]["incomp_rate"].to_numpy() * 100.0
    other_anc = anc_c[~anc_c["genetic_id"].isin(trio_ids)]["incomp_rate"].to_numpy() * 100.0
    kg_vals = mod_c[mod_c["panel"].str.startswith("1000G")]["incomp_rate"].to_numpy() * 100.0
    aj_vals = mod_c[mod_c["panel"] == "Modern_AJ_GH272"]["incomp_rate"].to_numpy() * 100.0

    cats = [
        ("chr9 Trio\n(n=3)", trio_vals, "#c0392b"),
        ("Other Imputed\nAncient (n=53)", other_anc, "#7f8c8d"),
        ("Modern 1000G\nCEU+TSI (n=100)", kg_vals, "#2980b9"),
        ("Modern AJ\nControls (n=272)", aj_vals, "#8e44ad"),
    ]
    rng = np.random.default_rng(7)
    for xi, (lbl, vals, col) in enumerate(cats):
        jit = rng.uniform(-0.22, 0.22, size=len(vals))
        hi = vals >= 1.5
        lo = vals < 1.5
        if hi.any():
            axC.scatter(xi + jit[hi], vals[hi], s=14, c=col, alpha=0.45, edgecolors="none", zorder=3)
            axC.plot([xi - 0.28, xi + 0.28], [np.median(vals), np.median(vals)], color="#111111", lw=1.6, zorder=5)
        if lo.any():
            axC.scatter(xi + jit[lo], vals[lo], s=58, c="#c0392b", marker="D", edgecolor="#641e16", linewidths=0.65, zorder=6)

    axC.axhline(1.5, color="#c0392b", lw=0.9, ls="--", alpha=0.75, zorder=2)
    axC.annotate(
        "GH_205: 0/557 (0.00%)\nGH_128: 2/558 (0.36%)\n(2/272 modern AJ vs 0/100 CEU+TSI)",
        xy=(2.98, 0.25), xytext=(1.42, 2.25),
        ha="center", va="center", fontsize=6.8, fontweight="bold", color="#5b2c6f",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#8e44ad", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#8e44ad", lw=0.9),
        zorder=7,
    )
    axC.set_xticks(range(len(cats)))
    axC.set_xticklabels([c[0] for c in cats], fontsize=7.6)
    axC.set_ylim(-0.9, 16.5)
    axC.set_ylabel("Opposite-Homozygote Incompatibility vs. H_chr9* (%)")
    axC.set_title("B. H_chr9* Carrier Specificity Across 428 Ancient & Modern Genomes", fontweight="bold", loc="left")
    axC.grid(True, axis="y", linestyle=":", alpha=0.35)

    # --- Panel B (Bottom Full-Width): Nested 1,200-Year Breakpoint Ladder on chr9 (80-95 Mb) ---
    # Plot ancient 1 cM bins mapped to midpoint Mb alongside modern 1 Mb bins
    x_anc = 0.5 * (lad["start_bp"].to_numpy() + lad["end_bp"].to_numpy()) / 1e6
    mask_anc = (x_anc >= 79.5) & (x_anc <= 94.5)
    xa = x_anc[mask_anc]
    y_12_14 = lad["i12991_i14904_ibs0"].to_numpy()[mask_anc] * 100.0
    y_12_13 = lad["i12991_i13869_ibs0"].to_numpy()[mask_anc] * 100.0

    xm = mlad["mb_start"].to_numpy() + 0.5
    y_205_12 = mlad["gh205_i12991_ibs0"].to_numpy() * 100.0
    y_205_14 = mlad["gh205_i14904_ibs0"].to_numpy() * 100.0

    axB.axvspan(82.02, 88.70, color="#fdebd0", alpha=0.55, zorder=1, label="Shared 4-era core: 82.0–88.7 Mb (8.9 cM; Slovakia 817 CE -> Erfurt 1344 CE -> Modern AJ)")
    axB.axvspan(81.00, 82.02, color="#e8daef", alpha=0.55, zorder=1, label="Erfurt-EU left flank: 81.0–82.0 Mb (GH_205/GH_128 match I14904/I13869 [0/76], diverge from I12991 [15/88])")
    axB.axvspan(88.70, 90.13, color="#d6eaf8", alpha=0.55, zorder=1, label="Father-only extension: 88.7–90.1 Mb (I14904 holds 1/590; daughter I13869 crosses over at 88.7 Mb)")

    axB.plot(xa, y_12_14, "-o", ms=4.5, lw=1.9, color="#c0392b", zorder=5, label="I12991 (817 CE Slovakia) × I14904 (Erfurt-EU father, 10.57 cM)")
    axB.plot(xa, y_12_13, "--^", ms=4.5, lw=1.6, color="#e67e22", zorder=4, label="I12991 (817 CE Slovakia) × I13869 (Erfurt-EU daughter, 8.92 cM)")
    axB.plot(xm, y_205_14, "-s", ms=4.5, lw=1.8, color="#6c3483", zorder=6, label="GH_205 (Modern AJ) × I14904 (0/76 in 81–82 Mb + 0/557 in 82–89 Mb)")
    axB.plot(xm, y_205_12, ":d", ms=4.5, lw=1.5, color="#1f618d", zorder=4, label="GH_205 (Modern AJ) × I12991 (15/88 [17%] in 81–82 Mb, then 0/606 in 82–89 Mb)")

    axB.axvline(82.02, color="#7d3c98", lw=0.95, ls="--", zorder=3)
    axB.axvline(88.70, color="#c0392b", lw=0.95, ls="--", zorder=3)
    axB.annotate("82.0 Mb junction\n(I12991 enters Erfurt-EU)", xy=(82.02, 16.5), xytext=(80.6, 22.8),
                 ha="center", va="center", fontsize=6.9, fontweight="bold", color="#5b2c6f",
                 arrowprops=dict(arrowstyle="->", color="#5b2c6f", lw=0.85))
    axB.annotate("88.7 Mb paternal crossover\n(I14904 -> I13869)", xy=(88.70, 7.2), xytext=(86.5, 16.5),
                 ha="center", va="center", fontsize=6.9, fontweight="bold", color="#922b21",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#c0392b", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=0.85))

    axB.set_xlim(79.6, 94.4)
    axB.set_ylim(-1.2, 33.0)
    axB.set_xlabel("Chromosome 9 Physical Position (GRCh37, Mb)")
    axB.set_ylabel("Diploid Opposite-Homozygote IBS0 (%)")
    axB.set_title("C. Chromosome 9 Nested Breakpoint Ladder: 817 CE Slovakia (I12991) -> 1344 CE Erfurt-EU Father/Daughter -> Living Ashkenazi Jews", fontweight="bold", loc="left")
    axB.grid(True, linestyle=":", alpha=0.35)
    axB.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=6.35, columnspacing=1.0)

    fig.suptitle(
        "Stage 4d Queue B Discovery-Lead Diploid Audit & chr9 1,200-Year Early Medieval Slovakia -> Erfurt-EU -> Modern Ashkenazi Haplotype",
        fontsize=11.0, fontweight="bold", y=0.985,
    )
    fig.subplots_adjust(top=0.92, bottom=0.07, left=0.06, right=0.98)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"fig8_stage4d_discovery_leads_and_chr9_trio.{ext}", dpi=220)
    plt.close(fig)
    print(f"Saved {FIG / 'fig8_stage4d_discovery_leads_and_chr9_trio.png'}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--donors-npz", type=Path, default=None)
    ap.add_argument("--tier1-npz", type=Path, default=None)
    ap.add_argument("--tier2-npz", type=Path, default=None)
    args = ap.parse_args()
    if args.donors_npz and args.tier1_npz and args.tier2_npz:
        run_modern_carrier_audit(args.donors_npz, args.tier1_npz, args.tier2_npz)
    build_figure8()


if __name__ == "__main__":
    main()
