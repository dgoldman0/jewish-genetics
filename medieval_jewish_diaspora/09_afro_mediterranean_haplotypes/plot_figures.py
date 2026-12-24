#!/usr/bin/env python3
"""Generate summary figures for Study 09 directly from compact TSV outputs."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def load_tsv(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(14.4, 9.4), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.0, 1.0], hspace=0.46, wspace=0.58)

    # -------------------------------------------------------------------------
    # Panel A: Genome-wide top Ashkenazi Afro-Mediterranean 4-Mb founder pockets
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    loci = load_tsv("exp_a_top_loci_22chr.tsv")
    # Pick top 10 by GH_272 carrier frequency (gh272_carriers_ge4), showing GH_272 vs 1000G EUR %
    top_loci = sorted(loci, key=lambda r: (-int(r["gh272_carriers_ge4"]), -int(r["gh272_carriers_ge6"])))[:10]
    top_loci.reverse()
    labels_a = [f"chr{r['chrom']}:{r['mb_start']}–{r['mb_end']} Mb ({r['cm_span']} cM)" for r in top_loci]
    gh_pct = [100.0 * int(r["gh272_carriers_ge4"]) / 272.0 for r in top_loci]
    eur_pct = [100.0 * int(r["eur1kg_carriers_ge4"]) / 100.0 for r in top_loci]

    y = np.arange(len(top_loci))
    h = 0.36
    ax_a.barh(y + h / 2, gh_pct, height=h, color="#1f5a8c", label="Ashkenazi GH_272 (n=272)")
    ax_a.barh(y - h / 2, eur_pct, height=h, color="#c97b36", label="1000G CEU+TSI (n=100)")
    for yi, gp in zip(y, gh_pct):
        ax_a.text(gp + 0.18, yi + h / 2, f"{gp:.1f}%", va="center", ha="left", fontsize=8, color="#1f5a8c")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(labels_a, fontsize=8.5)
    ax_a.set_xlim(0, 12.2)
    ax_a.set_xlabel("Carriers with >= 4 AFR-enriched, EUR-rare SNPs (%)")
    ax_a.set_title("A. Top Genome-Wide Ashkenazi Afro-Mediterranean Pockets\n(3.49x genome-wide rate, MWU p = 2.5e-49; 207 pockets)", loc="left", fontweight="bold")
    ax_a.legend(frameon=False, loc="lower right", fontsize=8.5)
    ax_a.grid(axis="x", linestyle=":", alpha=0.45)

    # -------------------------------------------------------------------------
    # Panel B: Array-complete IBS0 vs homozygous HGDP00672.DG (chr3:46-52 Mb)
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    ibs0_rows = load_tsv("exp_b_diaspora_ibs0_summary.tsv")
    want_pops = [
        ("Behar_khazar3", "Sardinian", "Sardinian (incl. HGDP00672)"),
        ("Behar_khazar3", "BantuKenya", "Bantu Kenya (n=11)"),
        ("Behar_khazar3", "Druze", "Druze (n=42)"),
        ("Behar_khazar3", "Jordanians", "Jordanians (n=20)"),
        ("Behar_khazar3", "Mandenka", "Mandenka (n=22)"),
        ("Bray_467", "Ashkenazi_Bray467", "Ashkenazi Bray (n=467)"),
        ("Behar_khazar3", "TunisiaJew", "Tunisian Jews (n=6)"),
        ("GH_272", "Ashkenazi_GH272", "Ashkenazi GH_272 (n=272)"),
        ("Behar_khazar3", "ItalyJew", "Italian Jews (n=10)"),
        ("Behar_khazar3", "Sephardic_Jews", "Sephardi Jews (n=19)"),
        ("1000G_EUR", "1000G_TSI", "1000G Tuscan TSI (n=56)"),
        ("1000G_EUR", "1000G_CEU", "1000G CEU (n=44)"),
        ("Behar_khazar3", "Ashkenazy_Jews", "Ashkenazi Behar (n=21)"),
    ]
    lookup = {(r["cohort"], r["population"]): r for r in ibs0_rows}
    sel = [(*spec, lookup[(spec[0], spec[1])]) for spec in want_pops if (spec[0], spec[1]) in lookup]
    sel.reverse()

    yb = np.arange(len(sel))
    min_rates = [100.0 * float(r["min_oh_rate_46_52"]) for _, _, _, r in sel]
    colors_b = []
    for cohort, pop, _, _ in sel:
        if pop == "Sardinian":
            colors_b.append("#2a9d5c")
        elif "Ashkenazi" in pop or "Jew" in pop:
            colors_b.append("#1f5a8c")
        elif pop in ("BantuKenya", "Mandenka"):
            colors_b.append("#7d4e8a")
        else:
            colors_b.append("#8c969e")
    ax_b.barh(yb, min_rates, height=0.65, color=colors_b)
    ax_b.axvline(1.5, color="#b5332a", linestyle="--", linewidth=1.2, label="Intact 46–52 Mb ceiling (1.5% OH)")
    for yi, mr, (_, _, _, r) in zip(yb, min_rates, sel):
        lbl = f"{mr:.1f}% ({r['min_oh_46_52']}/{r['snps_46_52']})"
        ax_b.text(mr + 0.25, yi, lbl, va="center", ha="left", fontsize=7.8)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[2] for x in sel], fontsize=8.3)
    ax_b.set_xlim(0, 18.2)
    ax_b.set_xlabel("Lowest opposing-homozygote rate vs HGDP00672.DG (%)")
    ax_b.set_title("B. chr3p21.31 (46–52 Mb) Core IBS0 Across Cohorts\n(0/272 GH_272, 0/467 Bray; HGDP00672 0/120 ctrl)", loc="left", fontweight="bold")
    ax_b.legend(frameon=False, loc="upper right", fontsize=8.2)
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)

    # -------------------------------------------------------------------------
    # Panel C: 1-Mb Archaic vs Derived African Polarity Heatmap (chr3:44-53 Mb)
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, :])
    tiles = load_tsv("exp_c_tile_polarity_archaic.tsv")
    col_specs = [
        ("chimp", "Chimp (REF)"),
        ("altai_nean", "Altai Neanderthal"),
        ("vindija_nean", "Vindija Neanderthal"),
        ("denisova3", "Denisova 3"),
        ("tianyuan", "Tianyuan (40 ka)"),
        ("ust_ishim", "Ust-Ishim (45 ka)"),
        ("taforalt", "Taforalt (15 ka)"),
        ("tunisia_ln_i22852", "Tunisia LN 4000 BCE (I22852)"),
        ("sardinian_hgdp00672", "Sardinian Hom (HGDP00672)"),
        ("bedouin_hgdp00635", "BedouinA Het (HGDP00635)"),
        ("yri_na19185", "Yoruba Anchor (NA19185)"),
        ("roq13_best_hap_clade_frac", "Tarrega 1348 CE (ROQ13 phased)"),
    ]
    mat = np.full((len(col_specs), len(tiles)), np.nan)
    for ri, (ck, _) in enumerate(col_specs):
        for ci, tr in enumerate(tiles):
            v = tr.get(ck, "NA")
            if v != "NA":
                mat[ri, ci] = float(v)

    cmap = plt.cm.YlGnBu.copy()
    cmap.set_bad(color="#e6e6e6")
    im = ax_c.imshow(mat, aspect="auto", cmap=cmap, vmin=0.0, vmax=0.85)

    # Annotate values cleanly
    for ri in range(mat.shape[0]):
        for ci in range(mat.shape[1]):
            v = mat[ri, ci]
            if np.isnan(v):
                ax_c.text(ci, ri, "NA", ha="center", va="center", fontsize=7.8, color="#555555")
            else:
                txt_col = "white" if v >= 0.48 else "#111111"
                ax_c.text(ci, ri, f"{v:.2f}", ha="center", va="center", fontsize=8.0, color=txt_col, fontweight="bold" if v >= 0.45 else "normal")

    # Separate archaic/early modern rows from African/Mediterranean carriers
    ax_c.axhline(6.5, color="#222222", linewidth=1.6)
    # Highlight 46-51 Mb derived African core (cols 2..6 inclusive -> x=1.5 to 6.5)
    for xedge in (1.5, 6.5):
        ax_c.axvline(xedge, color="#b5332a", linestyle="--", linewidth=1.5)
    ax_c.text(4.0, -0.72, "Derived African Core (46–51 Mb; 0.00 Altai / Vindija / Tianyuan / Ust-Ishim / Taforalt)",
              ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#b5332a")
    ax_c.text(0.5, -0.72, "Ancestral Flank", ha="center", va="bottom", fontsize=8.3, color="#444444")
    ax_c.text(7.5, -0.72, "Archaic-Shared Flank", ha="center", va="bottom", fontsize=8.3, color="#444444")

    xlabels = [f"{r['mb_start']}–{r['mb_end']} Mb\n(n={r['n_clade_diag']})" for r in tiles]
    ax_c.set_xticks(np.arange(len(tiles)))
    ax_c.set_xticklabels(xlabels, fontsize=8.5)
    ax_c.set_yticks(np.arange(len(col_specs)))
    ax_c.set_yticklabels([lbl for _, lbl in col_specs], fontsize=8.8)
    ax_c.set_title("C. chr3p21.31 1-Mb Clade-Allele Polarity Across Archaic, Early Modern, Mediterranean, and Medieval Jewish Genomes",
                   loc="left", fontweight="bold", pad=26)

    cbar = fig.colorbar(im, ax=ax_c, fraction=0.022, pad=0.015)
    cbar.set_label("Clade diagnostic allele fraction", fontsize=8.8)

    fig.subplots_adjust(left=0.17, right=0.96, top=0.92, bottom=0.07)
    fig.savefig(FIG / "afro_med_haplotypes.png", dpi=300)
    fig.savefig(FIG / "afro_med_haplotypes.pdf")
    plt.close(fig)
    print(f"Wrote {FIG / 'afro_med_haplotypes.png'} and .pdf")


if __name__ == "__main__":
    main()
