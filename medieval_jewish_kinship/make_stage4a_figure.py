#!/usr/bin/env python3
"""
Generate publication-grade Figure 5 for medieval_jewish_kinship Stage 4a:
  Panel A: Shrinkage-free transversion f4 ancestry space (NW Europe <-> Levant vs.
           Anatolia <-> Levant) placing the 27 European -oLevant outliers, 13 Venosa burials,
           Roman/Late Antique Mediterranean cohorts, and the 3 medieval Jewish sites.
  Panel B: Ancestry-space proximity (4D transversion f4 distance to medieval Jewish centroids)
           vs. double-centered Erfurt-ME excess affinity (delta_Rdc_tv = Rdc_tv(ItaImp) - Rdc_tv(ErfME)),
           explicitly separating shared pre-bottleneck Mediterranean/Levantine ancestry from
           medieval Jewish founder-bottleneck drift.
  Panel C: Exhaustive Stage 4a within-era kinship audit (2,410,110 pairs across 2,196 genomes)
           showing AADR positive controls, unannotated Mediterranean within-site kin, and
           0 cross-site Mediterranean / -oLevant Tier-1 close-kinship hits.
"""
from __future__ import annotations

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


def jstratum(row: pd.Series) -> str:
    g = str(row["genetic_id"])
    role = str(row["role"])
    if role == "FOCAL_TARREGA":
        if g in {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}:
            return "Tarrega_West"
        if g in {"ROQ2", "ROQ3", "ROQ13"}:
            return "Tarrega_Iberian"
        return "Tarrega_Subfloor"
    if role == "FOCAL_NORWICH":
        return "Norwich_1190"
    if role == "FOCAL_ERFURT":
        if g in {
            "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG",
            "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG",
            "I14852.AG.TW",
        }:
            return "Erfurt_ME"
        return "Erfurt_EU"
    return str(row["cohort_tag"])


def main() -> None:
    prof = pd.read_csv(OUT / "stage4a_ancestry_profile.tsv", sep="\t")
    prof["plot_grp"] = prof.apply(jstratum, axis=1)
    p = prof[prof["snps_1240k"] >= 100_000].copy()

    ole = pd.read_csv(OUT / "stage4a_olevant_allpairs.tsv", sep="\t")
    ven = pd.read_csv(OUT / "stage4a_venosa_allpairs.tsv", sep="\t")
    cr = pd.read_csv(OUT / "stage4a_cross_site_kinship_hits.tsv", sep="\t")
    wm = pd.read_csv(OUT / "stage4a_med_within_site_kin.tsv", sep="\t")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 8.8,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.0,
        "legend.fontsize": 7.6,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(14.5, 9.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.15, 1.0], hspace=0.33, wspace=0.25)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, :])

    # --- Panel A: Transversion f4 Ancestry Space (NW Europe <-> Levant vs. Anatolia <-> Levant) ---
    bg_specs = [
        ("WEST_CENTRAL_ROMAN_EM", "#d4d8df", "W/C Europe Roman/EM", 11, 0.35, "o"),
        ("OTHER_EURASIA_500BCE_500CE", "#e2e5ea", "Other Eurasia (500 BCE–500 CE)", 9, 0.28, "o"),
        ("BALKAN_ROMAN_EM", "#b8cce0", "Balkan Roman/EM", 14, 0.45, "o"),
        ("ROMAN_IBERIA", "#c9dfb8", "Roman/EM Iberia", 14, 0.45, "o"),
        ("EM_IBERIA", "#c9dfb8", None, 14, 0.40, "o"),
        ("ROMAN_ITALY", "#9ec5e8", "Roman/LA Italy", 16, 0.55, "o"),
        ("ANATOLIA_ROMAN_EM", "#f2c68d", "Anatolia (500 BCE–850 CE)", 18, 0.65, "s"),
        ("PUNIC_TUNISIA", "#b7a6d6", "Punic Tunisia (492–274 BCE)", 20, 0.72, "D"),
        ("LEVANT_ROMAN_EM", "#e88b5a", "Levant (500 BCE–850 CE)", 26, 0.85, "^"),
    ]
    for grp, col, lbl, sz, alp, mk in bg_specs:
        sub = p[p["plot_grp"] == grp]
        if len(sub):
            axA.scatter(
                sub["f4_NWEU_vs_LEV"] * 1000.0,
                sub["f4_ANAT_vs_LEV"] * 1000.0,
                s=sz, c=col, alpha=alp, marker=mk, edgecolors="none", label=lbl, zorder=2,
            )

    # Highlight medieval Jewish strata
    jew_specs = [
        ("Erfurt_ME", "#1b5e91", "Erfurt-ME (14th c.)", 42, "o", "white"),
        ("Erfurt_EU", "#6baed6", "Erfurt-EU (14th c.)", 34, "o", "#1b5e91"),
        ("Tarrega_West", "#c0392b", "Tàrrega-West (1348)", 52, "s", "white"),
        ("Tarrega_Iberian", "#e67e22", "Tàrrega-Iberian (1348)", 52, "s", "white"),
        ("Norwich_1190", "#27ae60", "Norwich (1190)", 56, "P", "white"),
    ]
    for grp, col, lbl, sz, mk, ec in jew_specs:
        sub = p[p["plot_grp"] == grp]
        if len(sub):
            axA.scatter(
                sub["f4_NWEU_vs_LEV"] * 1000.0,
                sub["f4_ANAT_vs_LEV"] * 1000.0,
                s=sz, c=col, marker=mk, edgecolors=ec, linewidths=0.7, label=lbl, zorder=5,
            )

    # Highlight Venosa & European -oLevant
    ven_sub = p[p["plot_grp"] == "VENOSA_700CE"]
    axA.scatter(
        ven_sub["f4_NWEU_vs_LEV"] * 1000.0,
        ven_sub["f4_ANAT_vs_LEV"] * 1000.0,
        s=44, c="#8e44ad", marker="v", edgecolors="white", linewidths=0.6,
        label="Venosa, Italy (~700 CE)", zorder=6,
    )
    ole_sub = p[p["plot_grp"] == "EUR_OLEVANT"]
    axA.scatter(
        ole_sub["f4_NWEU_vs_LEV"] * 1000.0,
        ole_sub["f4_ANAT_vs_LEV"] * 1000.0,
        s=66, c="#d81b60", marker="*", edgecolors="#222222", linewidths=0.45,
        label="European -oLevant (n=27)", zorder=7,
    )

    # Annotate key -oLevant genomes cleanly with subtle white halos
    halo = dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.80)
    ann_a = {
        "IND009.AG": ("IND009\n(Cologne 600)", (-86, 20)),
        "R11550.SG": ("R11550\n(Moselle 341)", (-82, -32)),
        "I26753.AG": ("I26753\n(Croatia 250)", (20, -24)),
        "R1550.SG": ("R1550\n(Rome 136)", (24, -12)),
        "R42.SG": ("R42\n(Rome 87)", (-52, 16)),
        "3DT26.SG": ("3DT26\n(York 200)", (-34, 24)),
        "R10667.SG": ("R10667\n(Austria 170)", (-64, 20)),
    }
    for gid, (txt, ofs) in ann_a.items():
        row = p[p["genetic_id"] == gid]
        if len(row):
            x = float(row["f4_NWEU_vs_LEV"].iloc[0]) * 1000.0
            y = float(row["f4_ANAT_vs_LEV"].iloc[0]) * 1000.0
            axA.annotate(
                txt, (x, y), xytext=ofs, textcoords="offset points",
                fontsize=7.0, fontweight="bold", color="#7a0d36", bbox=halo,
                arrowprops=dict(arrowstyle="-", color="#7a0d36", lw=0.7, alpha=0.85),
                zorder=8,
            )

    axA.set_xlim(-4.8, 1.35)
    axA.set_ylim(-2.15, 0.75)
    axA.set_xlabel(r"$10^3 \times f_4(\mathrm{Yoruba}, X;\; \mathrm{NW\ Europe}, \mathrm{Levant})$  (TV: $\leftarrow$ NW Europe | Levant $\rightarrow$)")
    axA.set_ylabel(r"$10^3 \times f_4(\mathrm{Yoruba}, X;\; \mathrm{Anatolia}, \mathrm{Levant})$  (TV)")
    axA.set_title("A. Transversion Ancestry Space: Roman/LA Europe, -oLevant & Medieval Jews", fontweight="bold", loc="left")
    axA.grid(True, linestyle=":", alpha=0.35)
    axA.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92, borderpad=0.35, handletextpad=0.3, columnspacing=0.7)

    # --- Panel B: 4D Ancestry Distance vs. Double-Centered Erfurt-ME Founder-Drift Separation ---
    p_b = p[p["snps_1240k"] >= 150_000].copy()
    p_b["delta_pct"] = p_b["delta_Rdc_tv_ItaImp_minus_ErfME"] * 100.0

    bg_b = p_b[p_b["role"] == "BG_HISTORICAL"]
    bg_other = bg_b[~bg_b["plot_grp"].isin(["EUR_OLEVANT", "VENOSA_700CE", "ROMAN_ITALY", "PUNIC_TUNISIA"])]
    axB.scatter(bg_other["min_dist4D_MedJew"], bg_other["delta_pct"], s=11, c="#d2d6dd", alpha=0.38, edgecolors="none", label="Other Stage 4a (>=150k)", zorder=2)

    for grp, col, lbl, sz, mk in [
        ("ROMAN_ITALY", "#9ec5e8", "Roman/LA Italy", 16, "o"),
        ("PUNIC_TUNISIA", "#b7a6d6", "Punic Tunisia", 20, "D"),
        ("VENOSA_700CE", "#8e44ad", "Venosa (~700 CE)", 42, "v"),
    ]:
        sub = p_b[p_b["plot_grp"] == grp]
        axB.scatter(sub["min_dist4D_MedJew"], sub["delta_pct"], s=sz, c=col, alpha=0.75, marker=mk, edgecolors="white", linewidths=0.4, label=lbl, zorder=4)

    ole_b = p_b[p_b["plot_grp"] == "EUR_OLEVANT"]
    axB.scatter(ole_b["min_dist4D_MedJew"], ole_b["delta_pct"], s=66, c="#d81b60", marker="*", edgecolors="#222222", linewidths=0.45, label="European -oLevant", zorder=6)

    for grp, col, lbl, sz, mk in [
        ("Erfurt_EU", "#6baed6", "Erfurt-EU", 36, "o"),
        ("Tarrega_Iberian", "#e67e22", "Tàrrega-Iberian", 50, "s"),
        ("Tarrega_West", "#c0392b", "Tàrrega-West", 50, "s"),
        ("Erfurt_ME", "#1b5e91", "Erfurt-ME", 48, "o"),
        ("Norwich_1190", "#27ae60", "Norwich 1190", 58, "P"),
    ]:
        sub = p_b[p_b["plot_grp"] == grp]
        axB.scatter(sub["min_dist4D_MedJew"], sub["delta_pct"], s=sz, c=col, marker=mk, edgecolors="white", linewidths=0.65, label=lbl, zorder=7)

    # Shaded quadrant annotations
    axB.axvspan(0.0, 1.0, color="#fdebd0", alpha=0.22, zorder=1)
    axB.axhline(0.0, color="#666666", lw=0.8, ls="--", zorder=1)
    axB.axhline(1.0, color="#1b5e91", lw=0.8, ls=":", alpha=0.65, zorder=1)
    axB.text(0.06, 2.66, "Medieval Ashkenazi / Tsarfat\nfounder-bottleneck drift", fontsize=7.5, color="#154360", fontweight="bold", va="top", bbox=halo)
    axB.text(0.06, -0.88, "Shared Med/Levantine ancestry\nwithout medieval bottleneck", fontsize=7.3, color="#7a0d36", fontweight="bold", va="bottom", bbox=halo)

    for gid, txt, ofs in [
        ("IND009.AG", "IND009 (600)", (-10, 18)),
        ("I26753.AG", "I26753 (250)", (24, 18)),
        ("R1550.SG", "R1550 (136)", (44, -10)),
        ("R11550.SG", "R11550 (341)", (76, -18)),
        ("SB605.SG", "Norwich", (12, 8)),
        ("ROQ7", "Tàrrega", (18, 12)),
    ]:
        row = p_b[p_b["genetic_id"] == gid]
        if len(row):
            x = float(row["min_dist4D_MedJew"].iloc[0])
            y = float(row["delta_pct"].iloc[0])
            axB.annotate(
                txt, (x, y), xytext=ofs, textcoords="offset points",
                fontsize=7.0, fontweight="bold", color="#222222", bbox=halo,
                arrowprops=dict(arrowstyle="-", color="#444444", lw=0.65),
                zorder=8,
            )

    axB.set_xlim(-0.05, 4.2)
    axB.set_ylim(-0.95, 2.75)
    axB.set_xlabel("4D Transversion $f_4$ Distance to Closest Medieval Jewish Stratum")
    axB.set_ylabel(r"$\Delta R_{\mathrm{dc,tv}}$ Excess to Erfurt-ME over Imperial Italy (%)")
    axB.set_title("B. Separating Regional Ancestry from Founder-Bottleneck Drift", fontweight="bold", loc="left")
    axB.grid(True, linestyle=":", alpha=0.35)
    axB.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, borderpad=0.35, handletextpad=0.3, columnspacing=0.6)

    # --- Panel C: Within-Era Kinship Screen Across 2,410,110 Pairs ---
    # Plot R_dc,tv (x, reversed or ascending) vs log10(max(1, LLR_all)) or LLR_all (symlog)
    # Show: (1) all 351 -oLevant pairs, (2) all 78 Venosa pairs, (3) focal-Med within-site known vs unannotated,
    # (4) cross-site non-Hunnic vs Hunnic-Steppe Tier-1 hits
    def clip_llr(s):
        return np.clip(s.astype(float), -5.0, 600.0)

    # Background cross-site audited non-Tier-1
    cr_nont1 = cr[~((cr["llr_all"] >= 10.0) & (cr["llr_tv"] >= 3.5) & (cr["ibd_cm_all"] >= 80.0) & (cr["ibd_cm_tv"] >= 25.0))]
    axC.scatter(cr_nont1["Rdc_tv"], clip_llr(cr_nont1["llr_all"]), s=10, c="#cfd5de", alpha=0.45, edgecolors="none", label=f"Cross-site audited non-Tier-1 (n={len(cr_nont1):,})", zorder=2)

    # -oLevant cross-site vs within-site
    ole_cs = ole[~ole["same_site"]]
    ole_ws = ole[ole["same_site"]]
    axC.scatter(ole_cs["Rdc_tv"], clip_llr(ole_cs["llr_all"]), s=18, c="#f48fb1", alpha=0.65, marker="o", edgecolors="#ad1457", linewidths=0.35, label=f"-oLevant x -oLevant cross-site (n={len(ole_cs)}, 0 Tier-1)", zorder=4)
    axC.scatter(ole_ws["Rdc_tv"], clip_llr(ole_ws["llr_all"]), s=58, c="#d81b60", marker="*", edgecolors="#222222", linewidths=0.5, label=f"-oLevant within-site (Hvar I33809×I33893)", zorder=7)

    # Venosa within-site (filter to evaluable >=3k SNPs)
    ven_ev = ven[ven["ov_all"] >= 3000]
    ven_kn = ven_ev[ven_ev["aadr_known_rel"]]
    ven_un = ven_ev[~ven_ev["aadr_known_rel"]]
    axC.scatter(ven_un["Rdc_tv"], clip_llr(ven_un["llr_all"]), s=16, c="#ce93d8", alpha=0.6, marker="v", edgecolors="#6a1b9a", linewidths=0.35, label=f"Venosa unannotated (n={len(ven_un)}, 0 Tier-1)", zorder=4)
    axC.scatter(ven_kn["Rdc_tv"], clip_llr(ven_kn["llr_all"]), s=56, c="#8e44ad", marker="v", edgecolors="white", linewidths=0.6, label=f"Venosa AADR known kin (n={len(ven_kn)})", zorder=7)

    # Focal-Med within-site known & newly surfaced unannotated (exact Tier-1 match)
    wm_kn = wm[wm["aadr_known_rel"]]
    wm_un = wm[(~wm["aadr_known_rel"]) & (wm["llr_all"] >= 15.0) & (wm["llr_tv"] >= 4.0) & (wm["ibd_cm_all"] >= 80.0) & (wm["ibd_cm_tv"] >= 25.0)]
    axC.scatter(wm_kn["Rdc_tv"], clip_llr(wm_kn["llr_all"]), s=24, c="#5dade2", alpha=0.6, marker="s", edgecolors="none", label=f"Focal-Med within-site AADR known (n={len(wm_kn)})", zorder=5)
    axC.scatter(wm_un["Rdc_tv"], clip_llr(wm_un["llr_all"]), s=46, c="#e67e22", marker="D", edgecolors="#222222", linewidths=0.5, label=f"Focal-Med within-site unannotated kin (n={len(wm_un)})", zorder=6)

    # Cross-site Tier-1 (Hunnic/Steppe vs Nordic)
    hun_ids = {"ASZK-1.SG", "HUN001.SG", "PTL013.AG", "TGH058.AG", "TGH010.AG", "TGH015.AG", "TGH068.AG", "TGB023.AG", "KRY001.AG", "DA27_d.SG", "Vim2b.SG"}
    cr_t1 = cr[(cr["llr_all"] >= 10.0) & (cr["llr_tv"] >= 3.5) & (cr["ibd_cm_all"] >= 80.0) & (cr["ibd_cm_tv"] >= 25.0)]
    cr_t1_nonhun = cr_t1[(~cr_t1["country1"].isin(["Kazakhstan", "Russia", "Hungary"])) & (~cr_t1["country2"].isin(["Kazakhstan", "Russia", "Hungary"])) & (~cr_t1["iid1"].isin(hun_ids)) & (~cr_t1["iid2"].isin(hun_ids))]
    cr_t1_hun = cr_t1.drop(cr_t1_nonhun.index)
    axC.scatter(cr_t1_hun["Rdc_tv"], clip_llr(cr_t1_hun["llr_all"]), s=34, c="#7f8c8d", marker="^", edgecolors="#222222", linewidths=0.45, label=f"Cross-site Hunnic/Steppe Tier-1 (n={len(cr_t1_hun)})", zorder=6)
    cr_nord = cr_t1_nonhun[cr_t1_nonhun["Rdc_tv"] > 0.5]
    axC.scatter(cr_nord["Rdc_tv"], clip_llr(cr_nord["llr_all"]), s=62, c="#16a085", marker="P", edgecolors="#111111", linewidths=0.6, label="Cross-site Nordic Tier-1 (Sweden–Norway, Denmark)", zorder=8)

    axC.axhline(10.0, color="#c0392b", lw=0.9, ls="--", zorder=1)
    axC.axvline(0.96, color="#7f8c8d", lw=0.8, ls=":", zorder=1)
    axC.set_yscale("symlog", linthresh=10.0)
    axC.set_xlim(1.03, 0.70)  # Closer kinship to the right
    axC.set_ylim(-5.0, 750.0)

    # Key annotations on Panel C (well clear of all points and lower-right legend)
    ann_c = [
        (0.8896, 135.84, "Hvar -oLevant\nI33809×I33893 (971 cM)", (18, 22), "#7a0d36"),
        (0.9578, 75.54, "Miroiço Portugal\nR10499×R10506 (650 cM)", (-4, 42), "#9c4a00"),
        (0.9475, 68.16, "Sardinia\nR11833×R11834", (32, 8), "#9c4a00"),
        (0.9505, 51.36, "Carthage Punic\nI28502×I35338", (-102, 54), "#9c4a00"),
        (0.9785, 39.68, "Sweden×Norway\nrtp003×CGG_107020\n(274 km, 231 cM)", (-112, 16), "#0e6251"),
        (0.8840, 11.59, "Venosa known kin\n(VEN005×009, 010×016)", (-26, -34), "#6a1b9a"),
    ]
    for x, y, txt, ofs, col in ann_c:
        axC.annotate(
            txt, (x, y), xytext=ofs, textcoords="offset points",
            fontsize=7.1, fontweight="bold", color=col, bbox=halo,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65),
            zorder=9,
        )

    axC.text(
        0.705, 11.8, "Tier-1 pHMM threshold (LLR_all >= 10; 0 cross-site Med / -oLevant hits across 2.41M pairs)",
        fontsize=7.6, color="#922b21", fontweight="bold", va="bottom", ha="right", bbox=halo,
    )
    axC.set_xlabel(r"Double-Centered Transversion Mismatch $R_{\mathrm{dc,tv}}$ (lower = closer genetic kinship $\rightarrow$)")
    axC.set_ylabel(r"Pseudo-Haploid IBD1 HMM $\mathrm{LLR}_{\mathrm{all}}$ (symlog)")
    axC.set_title("C. Stage 4a Exhaustive Within-Era Kinship Screen (2,196 Genomes, 2,410,110 Pairs; Gate 1: 196/197 AADR Controls Recovered)", fontweight="bold", loc="left")
    axC.grid(True, linestyle=":", alpha=0.35)
    axC.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.95, borderpad=0.4, handletextpad=0.35, columnspacing=0.9, fontsize=7.3)

    fig.suptitle(
        "Stage 4a: Roman, Late Antique & Early Medieval Mediterranean / -oLevant Ancestry Space, Founder Drift, and Within-Era Kinship",
        fontsize=11.5, fontweight="bold", y=0.985,
    )
    fig.subplots_adjust(top=0.925, bottom=0.065, left=0.065, right=0.985)
    for ext in ("pdf", "png"):
        out_p = FIG / f"fig5_stage4a_roman_med_ancestry_and_kinship.{ext}"
        fig.savefig(out_p, dpi=300)
        print(f"Wrote {out_p} ({out_p.stat().st_size:,} bytes)")
    plt.close(fig)


if __name__ == "__main__":
    main()
