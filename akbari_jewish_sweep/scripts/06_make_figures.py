#!/usr/bin/env python3
"""
Generate publication-quality summary figures strictly from tracked outputs/*.tsv:
  1. figures/fig1_full_akbari_sweep_and_i34375.png
  2. figures/fig2_se_clusters_and_wave2.png
"""
from __future__ import annotations

import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def make_fig1() -> None:
    s1_cl = read_tsv(OUT / "sweep1_full_region_date_summary.tsv")
    s1_top = read_tsv(OUT / "sweep1_top_individuals_and_wave1.tsv")
    se_cl = read_tsv(OUT / "sweep2_se_clusters_summary.tsv")
    ref_f = read_tsv(OUT / "reference_anchor_fstats.tsv")
    i34_f = read_tsv(OUT / "focal_i34375_f4_audit.tsv")

    fig, axes = plt.subplots(1, 2, figsize=(15.6, 6.4), dpi=200)
    plt.subplots_adjust(wspace=0.45, left=0.06, right=0.98, top=0.88, bottom=0.12)

    # --- Panel A: Full Akbari region x exact_bp clusters + Wave1 + I34375.TW ---
    ax = axes[0]
    reg_colors = {"SE": "#d95f02", "SW": "#1b9e77", "C": "#7570b3", "E": "#e7298a", "N": "#66a61e"}
    bp_rows = [r for r in s1_cl if r["cluster_type"] == "region_exact_bp"]
    for reg, col in reg_colors.items():
        sub = [r for r in bp_rows if r["region"] == reg and r["spH_ErfME_Eur_tv"] != "NA"]
        x = [float(r["spH_ErfME_Eur_tv"]) * 1e3 for r in sub]
        y = [float(r["spH_ErfME_ItaIA_tv"]) * 1e3 for r in sub]
        sz = [max(16, min(140, int(r["n"]) * 2.2)) for r in sub]
        ax.scatter(x, y, s=sz, c=col, alpha=0.55, edgecolors="white", linewidths=0.4, label=f"Akbari {reg} date clusters")

    # Overlay Wave1 individuals (small gold diamonds) and Wave1 pooled centroid
    w1_inds = [r for r in s1_top if r["wave1"] == "1"]
    ax.scatter(
        [float(r["spH_ErfME_Eur_tv"]) * 1e3 for r in w1_inds],
        [float(r["spH_ErfME_ItaIA_tv"]) * 1e3 for r in w1_inds],
        s=28, marker="D", c="#f4c430", edgecolors="#7a5200", linewidths=0.6, alpha=0.85,
        label="Wave 1 individuals (n=27)", zorder=5,
    )
    w1_cl = [r for r in s1_cl if r["cluster"] == "WAVE1_SE_2075_2026BP"][0]
    wx, wy = float(w1_cl["spH_ErfME_Eur_tv"]) * 1e3, float(w1_cl["spH_ErfME_ItaIA_tv"]) * 1e3
    ax.scatter([wx], [wy], s=140, marker="*", c="#ffcc00", edgecolors="black", linewidths=0.9, zorder=7, label="Wave 1 pooled (2075/2026 BP)")

    # Overlay akbari4:I34375.TW
    r34 = [r for r in s1_top if r["genetic_id"] == "akbari4:I34375.TW"][0]
    x34, y34 = float(r34["spH_ErfME_Eur_tv"]) * 1e3, float(r34["spH_ErfME_ItaIA_tv"]) * 1e3
    ax.scatter([x34], [y34], s=130, marker="s", c="#b2182b", edgecolors="black", linewidths=1.0, zorder=8, label="I34375.TW (SE 396 BP, K1a9)")
    ax.annotate(
        "I34375.TW\n(SE, 396 BP, K1a9)\n#1/9,371 Italy_IA-ctrl",
        xy=(x34, y34), xytext=(x34 - 1.55, y34 - 0.05),
        fontsize=8.2, fontweight="bold", color="#7f0000",
        arrowprops=dict(arrowstyle="->", color="#7f0000", lw=1.0),
    )
    ax.set_ylim(-2.30, 0.85)

    # Overlay key ancient reference anchors
    ref_by_name = {r["pop"]: r for r in ref_f}
    anchor_show = [
        ("Levant_MLBA", "Levant MLBA", (-0.15, -0.22)),
        ("Lebanon_Roman_Byz_SG", "Lebanon Rom/Byz", (0.06, -0.18)),
        ("Egypt_Ancient_AG", "Egypt Anc", (-0.42, 0.16)),
        ("Anatolia_Byz", "Anatolia Byz", (0.08, -0.18)),
        ("Italy_Roman_AG", "Italy Roman", (-0.52, 0.12)),
        ("Greece_LBA", "Greece LBA", (0.07, -0.14)),
    ]
    for pname, lbl, (dx, dy) in anchor_show:
        rr = ref_by_name[pname]
        rx, ry = float(rr["spH_ErfME_Eur_tv"]) * 1e3, float(rr["spH_ErfME_ItaIA_tv"]) * 1e3
        ax.scatter([rx], [ry], s=55, marker="^", c="black", zorder=6)
        ax.annotate(lbl, xy=(rx, ry), xytext=(rx + dx, ry + dy), fontsize=7.6, color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    ax.axhline(0.0, color="#999999", lw=0.8, ls="--")
    ax.axvline(0.0, color="#999999", lw=0.8, ls="--")
    ax.set_xlabel(r"$f_4(\mathrm{Erfurt\_ME}, \mathrm{Europe\_Med}; X, \mathrm{Han}) \times 10^3$ (TV)", fontsize=10)
    ax.set_ylabel(r"$f_4(\mathrm{Erfurt\_ME}, \mathrm{Italy\_IA}; X, \mathrm{Han}) \times 10^3$ (TV)", fontsize=10)
    ax.set_title("A. Full Akbari (9,371 non-held): Drift-Free Erfurt_ME Specificity", fontsize=11, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.5, framealpha=0.92, ncol=1)
    ax.grid(alpha=0.22)

    # --- Panel B: Transversion specificity across MJ strata for key clusters & anchors ---
    ax2 = axes[1]
    se_by_cl = {r["cluster"]: r for r in se_cl}
    s1_by_cl = {r["cluster"]: r for r in s1_cl}
    i34_map = {(r["pop_a"], r["pop_b"], r["outgroup"], r["mode"]): (float(r["f4"]), float(r["se"])) for r in i34_f}

    bar_specs = [
        ("I34375.TW (SE 396 BP, K1a9)", "i34375"),
        ("SE_C01 | 1800 BP (n=6, non-W1)", ("se", "SE_C01_Lebanon_Roman_Byz_SG|BP=1800")),
        ("SE | 1965 BP (n=3, 2F/1M)", ("s1", "SE|BP=1965")),
        ("SE_C01 | 1750 BP (n=8, non-W1)", ("se", "SE_C01_Lebanon_Roman_Byz_SG|BP=1750")),
        ("SE_C01 pooled (n=73, 20 W1)", ("se", "SE_C01_Lebanon_Roman_Byz_SG")),
        ("Wave 1 SE 2075/2026 BP (n=27)", ("se", "WAVE1_SE_27")),
        ("SE_C01 | 1850 BP (n=5, non-W1)", ("se", "SE_C01_Lebanon_Roman_Byz_SG|BP=1850")),
        ("Levant_MLBA (n=27, .AG)", ("ref", "Levant_MLBA")),
        ("Lebanon_Roman_Byz (n=21, .SG)", ("ref", "Lebanon_Roman_Byz_SG")),
        ("SE_C02_Anatolia_Byz (n=264)", ("se", "SE_C02_Anatolia_Byz")),
        ("Anatolia_Byz (n=39, .AG)", ("ref", "Anatolia_Byz")),
        ("Italy_IA_Etruscan (n=26, .AG)", ("ref", "Italy_IA_Etruscan")),
        ("SE_C10 European-like (n=438)", ("se", "SE_C10_Italy_IA_Etruscan")),
    ]

    y_pos = np.arange(len(bar_specs))[::-1]
    h = 0.26
    for idx_s, (label, spec) in enumerate(bar_specs):
        y0 = y_pos[idx_s]
        if spec == "i34375":
            v_em, se_em = i34_map[("Erfurt_ME_core", "Europe_Medieval_Ref", "Han_DG", "tv")]
            v_tw, se_tw = i34_map[("Tarrega_West", "Europe_Medieval_Ref", "Han_DG", "tv")]
            v_nr, se_nr = i34_map[("Norwich_1190_clean", "Europe_Medieval_Ref", "Han_DG", "tv")]
        else:
            kind, key = spec
            rec = se_by_cl[key] if kind == "se" else (s1_by_cl[key] if kind == "s1" else ref_by_name[key])
            v_em = float(rec["spH_ErfME_Eur_tv"])
            z_em = float(rec["spH_ErfME_Eur_tv_Z"])
            se_em = abs(v_em / z_em) if abs(z_em) > 1e-6 else 0.0
            v_tw = float(rec["spH_TarW_Eur_tv"])
            z_tw = float(rec["spH_TarW_Eur_tv_Z"])
            se_tw = abs(v_tw / z_tw) if abs(z_tw) > 1e-6 else 0.0
            v_nr = float(rec["spH_NorClean_Eur_tv"])
            z_nr = float(rec["spH_NorClean_Eur_tv_Z"])
            se_nr = abs(v_nr / z_nr) if abs(z_nr) > 1e-6 else 0.0

        kw_em = dict(label="Erfurt_ME_core (n=12)") if idx_s == 0 else {}
        kw_tw = dict(label="Tarrega_West (n=4)") if idx_s == 0 else {}
        kw_nr = dict(label="Norwich_1190 clean (n=3)") if idx_s == 0 else {}
        ax2.barh(y0 + h, v_em * 1e3, height=h, xerr=1.96 * se_em * 1e3, color="#2166ac", alpha=0.88, error_kw=dict(lw=0.7), **kw_em)
        ax2.barh(y0, v_tw * 1e3, height=h, xerr=1.96 * se_tw * 1e3, color="#d95f02", alpha=0.85, error_kw=dict(lw=0.7), **kw_tw)
        ax2.barh(y0 - h, v_nr * 1e3, height=h, xerr=1.96 * se_nr * 1e3, color="#1b9e77", alpha=0.85, error_kw=dict(lw=0.7), **kw_nr)

    ax2.axvline(0.0, color="black", lw=0.8)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([b[0] for b in bar_specs], fontsize=8.3)
    ax2.set_xlabel(r"$f_4(\mathrm{MJ\_stratum}, \mathrm{Europe\_Med}; X, \mathrm{Han}) \times 10^3$ (TV, $\pm 1.96\,$SE)", fontsize=9.8)
    ax2.set_title("B. Transversion Specificity Across Medieval Jewish Strata", fontsize=11, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8.0, framealpha=0.92)
    ax2.grid(axis="x", alpha=0.25)

    fig.suptitle("Sweep 1: Medieval Jewish Cohort vs. Full Akbari 2026 Capture Atlas (n = 9,426; 9,371 non-held)", fontsize=12.5, fontweight="bold")
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "fig1_full_akbari_sweep_and_i34375.png", dpi=200)
    plt.close(fig)


def make_fig2() -> None:
    se_ind = read_tsv(OUT / "sweep2_se_individuals_atlas.tsv")
    ref_pca = read_tsv(OUT / "reference_pca_and_axes.tsv")
    w2 = read_tsv(OUT / "wave2_expansion_candidates.tsv")

    w2_tier = {r["genetic_id"]: r["tier"] for r in w2}
    nh_se = [r for r in se_ind if r["identity_held"] == "0"]

    fig, axes = plt.subplots(1, 2, figsize=(14.8, 6.2), dpi=200)
    plt.subplots_adjust(wspace=0.28, left=0.07, right=0.98, top=0.88, bottom=0.13)

    # --- Panel A: SE ancestry plane (Lev_vs_Eur vs LevMLBA_vs_Ana, Han outgroup) ---
    ax = axes[0]
    other_se = [r for r in nh_se if r["wave1"] == "0" and r["se_cluster"] != "SE_C01_Lebanon_Roman_Byz_SG" and r["genetic_id"] != "akbari4:I34375.TW"]
    c01_nw1 = [r for r in nh_se if r["wave1"] == "0" and r["se_cluster"] == "SE_C01_Lebanon_Roman_Byz_SG" and w2_tier.get(r["genetic_id"]) != "Tier2A_wave1_ancestry_twin_strict"]
    t2a = [r for r in nh_se if w2_tier.get(r["genetic_id"]) == "Tier2A_wave1_ancestry_twin_strict"]
    w1_rows = [r for r in nh_se if r["wave1"] == "1"]
    r34 = [r for r in nh_se if r["genetic_id"] == "akbari4:I34375.TW"][0]

    # Color non-C01 SE subtly by cluster group (Anatolia/Armenia vs Greece vs European-like)
    eu_se = [r for r in other_se if "Italy_IA" in r["se_cluster"]]
    ana_se = [r for r in other_se if "Anatolia" in r["se_cluster"] or "Armenia" in r["se_cluster"]]
    gr_se = [r for r in other_se if "Greece" in r["se_cluster"]]

    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in eu_se],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in eu_se],
               s=10, c="#c6dbef", alpha=0.45, label=f"SE European-like C06-C10 (n={len(eu_se)})")
    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in gr_se],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in gr_se],
               s=14, c="#a1d99b", alpha=0.55, label=f"SE Aegean/Neol C03 (n={len(gr_se)})")
    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in ana_se],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in ana_se],
               s=14, c="#bcbddc", alpha=0.55, label=f"SE Anatolia/Armenia C02/C04/C05 (n={len(ana_se)})")
    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in c01_nw1],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in c01_nw1],
               s=32, c="#fc8d62", edgecolors="#7f2704", linewidths=0.5, alpha=0.88,
               label=f"SE_C01 non-Wave1 other (n={len(c01_nw1)})", zorder=4)
    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in w1_rows],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in w1_rows],
               s=46, marker="D", c="#ffd92f", edgecolors="black", linewidths=0.7,
               label=f"Wave 1 seed (n={len(w1_rows)}, 25M:2F)", zorder=6)
    ax.scatter([float(r["axH_Lev_vs_Eur_all"]) * 1e3 for r in t2a],
               [float(r["axH_LevMLBA_vs_Ana_all"]) * 1e3 for r in t2a],
               s=62, marker="o", c="#e31a1c", edgecolors="black", linewidths=0.9,
               label=f"Tier 2A strict Wave-1 twins (n={len(t2a)}, 5F:5M)", zorder=7)
    ax.scatter([float(r34["axH_Lev_vs_Eur_all"]) * 1e3],
               [float(r34["axH_LevMLBA_vs_Ana_all"]) * 1e3],
               s=95, marker="s", c="#6a0177", edgecolors="black", linewidths=0.9,
               label="I34375.TW (SE 396 BP, K1a9)", zorder=8)

    # Annotate I12682.AG.TW & I34375.TW & key anchors
    r126 = [r for r in t2a if r["genetic_id"] == "akbari4:I12682.AG.TW"][0]
    ax.annotate("I12682.AG.TW\n(2079 BP, F, 12.3x)",
                xy=(float(r126["axH_Lev_vs_Eur_all"]) * 1e3, float(r126["axH_LevMLBA_vs_Ana_all"]) * 1e3),
                xytext=(-0.35, 0.55),
                fontsize=7.8, fontweight="bold", color="#990000",
                arrowprops=dict(arrowstyle="->", color="#990000", lw=0.9))
    ax.annotate("I34375.TW\n(396 BP, K1a9)",
                xy=(float(r34["axH_Lev_vs_Eur_all"]) * 1e3, float(r34["axH_LevMLBA_vs_Ana_all"]) * 1e3),
                xytext=(-1.65, -0.20),
                fontsize=7.8, fontweight="bold", color="#49006a",
                arrowprops=dict(arrowstyle="->", color="#49006a", lw=0.9))

    ref_by_p = {r["pop"]: r for r in ref_pca}
    for pname, lbl, xy_txt in [
        ("Lebanon_Roman_Byz_SG", "Lebanon Rom/Byz", (1.95, -0.42)),
        ("Egypt_Ancient_AG", "Egypt Anc", (1.25, 0.88)),
        ("Anatolia_Byz", "Anatolia Byz", (1.58, -0.78)),
        ("Italy_IA_Etruscan", "Italy IA", (-0.85, -1.06)),
        ("Erfurt_ME_core", "Erfurt_ME", (-0.25, 0.16)),
        ("Tarrega_West", "Tarrega_W", (-0.10, -0.76)),
    ]:
        rr = ref_by_p[pname]
        px, py = float(rr["axH_Lev_vs_Eur_all"]) * 1e3, float(rr["axH_LevMLBA_vs_Ana_all"]) * 1e3
        mk = "*" if pname in ("Erfurt_ME_core", "Tarrega_West") else "^"
        col_m = "#08519c" if pname in ("Erfurt_ME_core", "Tarrega_West") else "black"
        ax.scatter([px], [py], s=85 if mk == "*" else 50, marker=mk, c=col_m, zorder=9)
        ax.annotate(lbl, xy=(px, py), xytext=xy_txt, fontsize=7.5, color=col_m,
                    fontweight="bold" if mk == "*" else "normal",
                    arrowprops=dict(arrowstyle="-", color=col_m, lw=0.55))
    ax.set_ylim(-1.22, 1.05)
    ax.set_xlim(-4.1, 3.25)

    ax.axhline(0.0, color="#999999", lw=0.7, ls="--")
    ax.axvline(0.0, color="#999999", lw=0.7, ls="--")
    ax.set_xlabel(r"$f_4(\mathrm{Levant\_MLBA}, \mathrm{Europe\_Med}; X, \mathrm{Han}) \times 10^3$ (all SNPs)", fontsize=9.8)
    ax.set_ylabel(r"$f_4(\mathrm{Levant\_MLBA}, \mathrm{Anatolia\_IA}; X, \mathrm{Han}) \times 10^3$ (all SNPs)", fontsize=9.8)
    ax.set_title("A. Akbari SE (n = 2,450 non-held): Levantine Cluster & Wave-2 Twins", fontsize=11, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.2, framealpha=0.92)
    ax.grid(alpha=0.22)

    # --- Panel B: Chronology & Sex Balance of SE_C01 (n=73) + Wave 2 candidates ---
    ax2 = axes[1]
    c01_all = [r for r in nh_se if (r["se_cluster"] == "SE_C01_Lebanon_Roman_Byz_SG" or r["wave1"] == "1" or r["genetic_id"] in w2_tier) and r["mean_bp"]]
    # Plot BP <= 3500 to show Iron Age through Post-Medieval clearly
    c01_sub = [r for r in c01_all if float(r["mean_bp"]) <= 3500]
    for grp, flt, col, mk, sz in [
        ("Wave 1 (M, n=25)", lambda r: r["wave1"] == "1" and r["sex"] == "M", "#ffd92f", "^", 48),
        ("Wave 1 (F, n=2)", lambda r: r["wave1"] == "1" and r["sex"] == "F", "#ffd92f", "o", 62),
        ("Tier 2A strict twin (F)", lambda r: w2_tier.get(r["genetic_id"]) == "Tier2A_wave1_ancestry_twin_strict" and r["sex"] == "F", "#e31a1c", "o", 74),
        ("Tier 2A strict twin (M)", lambda r: w2_tier.get(r["genetic_id"]) == "Tier2A_wave1_ancestry_twin_strict" and r["sex"] == "M", "#e31a1c", "^", 62),
        ("Tier 2B broad twin (F/M)", lambda r: w2_tier.get(r["genetic_id"]) == "Tier2B_wave1_ancestry_twin_broad", "#fb9a99", "s", 46),
        ("Tier 3 rival Roman SE (1750-1850 BP)", lambda r: w2_tier.get(r["genetic_id"]) == "Tier3_rival_high_mj_cluster", "#1f78b4", "D", 50),
        ("Other SE_C01 non-Wave1", lambda r: r["wave1"] == "0" and r["genetic_id"] not in w2_tier, "#969696", "o", 30),
    ]:
        pts = [r for r in c01_sub if flt(r)]
        if not pts:
            continue
        ax2.scatter(
            [float(r["mean_bp"]) for r in pts],
            [float(r["spH_ErfME_Eur_tv"]) * 1e3 for r in pts],
            s=sz, c=col, marker=mk, edgecolors="black", linewidths=0.6, alpha=0.88, label=grp, zorder=5 if "Tier" in grp or "Wave" in grp else 3,
        )

    # Highlight key Wave-2 candidates
    for gid, lbl, xy_txt in [
        ("akbari4:I12682.AG.TW", "I12682 (2079 BP, F)", (2780, 1.18)),
        ("akbari4:I6863.AG.TW", "I6863 (1965 BP, F)", (1520, 1.62)),
        ("akbari4:I40330.TW", "I40330 (1800 BP, #1 TV)", (1320, 1.88)),
        ("akbari4:I36146.TW", "I36146 (1750 BP, F)", (1180, 1.72)),
        ("akbari4:I22455.AG.TW", "I22455 (1916 BP, F)", (1480, 0.65)),
    ]:
        hit = [r for r in c01_sub if r["genetic_id"] == gid]
        if hit:
            h = hit[0]
            bx, by = float(h["mean_bp"]), float(h["spH_ErfME_Eur_tv"]) * 1e3
            ax2.annotate(lbl, xy=(bx, by), xytext=xy_txt, fontsize=7.6, color="#222222",
                         arrowprops=dict(arrowstyle="->", color="#444444", lw=0.75))

    ax2.axvspan(2020, 2085, color="#ffd92f", alpha=0.14, label="Wave 1 window (2026-2075 BP)")
    ax2.axvspan(1740, 1860, color="#1f78b4", alpha=0.10, label="Rival Roman SE (1750-1850 BP)")
    ax2.invert_xaxis()
    ax2.set_xlabel("Akbari mean date (years BP; older left, younger right)", fontsize=9.8)
    ax2.set_ylabel(r"$f_4(\mathrm{Erfurt\_ME}, \mathrm{Europe\_Med}; X, \mathrm{Han}) \times 10^3$ (TV)", fontsize=9.8)
    ax2.set_title("B. SE_C01 & Wave-2 Candidates: Chronology, Sex & Erfurt_ME Affinity", fontsize=11, fontweight="bold")
    ax2.legend(loc="lower left", fontsize=7.0, framealpha=0.92, ncol=1)
    ax2.grid(alpha=0.22)

    fig.suptitle("Sweep 2: Akbari SE Macro-Region (n = 2,454) Ancestry Map and Wave-2 Expansion Discovery", fontsize=12.5, fontweight="bold")
    fig.savefig(FIG / "fig2_se_clusters_and_wave2.png", dpi=200)
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    print("Generated figures:", sorted(p.name for p in FIG.glob("*.png")))


if __name__ == "__main__":
    main()
