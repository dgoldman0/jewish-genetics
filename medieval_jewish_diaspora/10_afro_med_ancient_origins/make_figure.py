#!/usr/bin/env python3
"""Generate publication-grade 3-panel figure for Study 10 (10_afro_med_ancient_origins)."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def load_tsv(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "figure.dpi": 220,
    })

    fig = plt.figure(figsize=(14.0, 8.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.08, 1.0], width_ratios=[1.12, 1.0],
                          hspace=0.36, wspace=0.42, top=0.91, bottom=0.09, left=0.18, right=0.97)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # ------------------------------------------------------------------
    # Panel A: Behar/khazar3 pan-Jewish & circum-Med pooled derived rate
    # ------------------------------------------------------------------
    kh_sum = {r["diaspora_group"]: r for r in load_tsv("exp3_khazar3_diaspora_summary.tsv")}
    order_a = [
        ("NonJew_NorthAfrican", "North African (non-Jew)", "#9e4770"),
        ("NonJew_Levant_Arabia", "Levant & Arabia (non-Jew)", "#c47451"),
        ("Jew_Yemenite", "Yemenite Jewish", "#1f6f8b"),
        ("Jew_Sephardi_West", "Western Sephardi Jewish", "#1f6f8b"),
        ("Jew_NorthAfrican", "North African Jewish", "#1f6f8b"),
        ("Jew_Ashkenazi", "Ashkenazi Jewish", "#0b4f6c"),
        ("Jew_Italian", "Italian Jewish", "#1f6f8b"),
        ("NonJew_Italian_Sicilian", "Italian & Sicilian (non-Jew)", "#8c8c8c"),
        ("Jew_Mizrahi_Mesopotamian", "Mizrahi Jewish", "#1f6f8b"),
        ("Samaritan", "Samaritan", "#4a89aa"),
        ("NonJew_Sardinian", "Sardinian (non-Jew)", "#8c8c8c"),
        ("NonJew_Europe", "Europe (non-Jew)", "#555555"),
    ]
    labels_a = [f"{lbl} (n={kh_sum[k]['n_inds']})" for k, lbl, _ in order_a]
    vals_a = [100.0 * float(kh_sum[k]["pooled_strict_der_rate"]) for k, _, _ in order_a]
    cols_a = [c for _, _, c in order_a]
    y_a = np.arange(len(order_a))
    ax_a.barh(y_a, vals_a, color=cols_a, height=0.72, edgecolor="none", alpha=0.92)
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels(labels_a)
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Pooled strictly derived African allele rate across P01–P20 (%)")
    ax_a.set_title("A. Living Circum-Mediterranean & Jewish Diaspora Gradient (Behar/khazar3)")
    ax_a.set_xlim(0, 7.8)
    ax_a.grid(axis="x", linestyle=":", alpha=0.45)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    for yi, v in zip(y_a, vals_a):
        ax_a.text(v + 0.08, yi, f"{v:.2f}%", va="center", ha="left", fontsize=7.6, color="#222222")

    # ------------------------------------------------------------------
    # Panel B: Ancient Eurasian & North African corridors across P01-P20
    # ------------------------------------------------------------------
    corr_rows = load_tsv("exp4_ancient_corridor_summary.tsv")
    by_c = defaultdict(lambda: [0, 0, []])
    for r in corr_rows:
        c = r["corridor"]
        by_c[c][0] += int(r["n_scorable"])
        by_c[c][1] += int(r["n_afr_carriers"])
        by_c[c][2].append(float(r["mean_draw_all"]))
    order_b = [
        ("NorthAfrica_Prehistoric_Neolithic", "Prehistoric/Neolithic N. Africa", "#9e4770"),
        ("Canary_Guanche", "Canary Islands (Guanche)", "#9e4770"),
        ("Egypt_Ancient", "Ancient Egypt (sparse, n=20)", "#b56576"),
        ("NorthAfrica_Punic_Roman_Med", "Punic/Roman N. Africa", "#9e4770"),
        ("Medieval_Jewish", "Medieval Jewish (Norw/Erf/Tàr)", "#0b4f6c"),
        ("LateAntique_Medieval_Iberia_Italy", "Late Antique/Med Iberia & Italy", "#5c80bc"),
        ("Levant_Arabia_Mesopotamia", "Ancient Levant & Mesopotamia", "#c47451"),
        ("WestMed_Punic", "West Mediterranean Punic", "#c47451"),
        ("Roman_Classical_Iberia_Italy", "Roman/Classical Iberia & Italy", "#7d9ec0"),
        ("Anatolia_Aegean_Caucasus_Iran", "Anatolia, Aegean, Caucasus, Iran", "#999999"),
        ("Balkans_Carpathian", "Balkans & Carpathian Basin", "#999999"),
        ("Central_North_East_Europe", "Central, North & East Europe", "#555555"),
    ]
    labels_b = []
    vals_b = []
    cols_b = []
    for k, lbl, col in order_b:
        ns, nc, ds = by_c[k]
        labels_b.append(f"{lbl} ({nc}/{ns})")
        vals_b.append(100.0 * float(np.mean(ds)))
        cols_b.append(col)
    y_b = np.arange(len(order_b))
    ax_b.barh(y_b, vals_b, color=cols_b, height=0.72, alpha=0.92)
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(labels_b)
    ax_b.invert_yaxis()
    ax_b.set_xlabel("Mean African-marker allele draw across P01–P20 (%)")
    ax_b.set_title("B. Ancient Corridor Census (23,341 AADR v66.p1 + Carrión 2026 Genomes)")
    ax_b.set_xlim(0, 5.7)
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    for yi, v in zip(y_b, vals_b):
        ax_b.text(v + 0.06, yi, f"{v:.2f}%", va="center", ha="left", fontsize=7.6, color="#222222")

    # ------------------------------------------------------------------
    # Panel C: 5 Medieval-to-Modern Ashkenazi Founder Pockets (OH <= 1%)
    # ------------------------------------------------------------------
    exp2 = load_tsv("exp2_medieval_jewish_pockets.tsv")
    # Pick top representative row per verified pocket
    picks = [
        ("P02", "I14739.AG", "P02 chr2:160–164 Mb\nErfurt I14739 / I13864\n(p = 5.2e-27)"),
        ("P04", "I13863.AG.TW", "P04 chr8:32–36 Mb\nErfurt I13863\n(p = 8.5e-15)"),
        ("P08", "ROQ2", "P08 chr3:96–100 Mb\nTàrrega ROQ2/7 + Erfurt I14737\n(p = 9.0e-10; 100% 2-Mb ID)"),
        ("P07", "I14852.AG.TW", "P07 chr3:28–32 Mb\nErfurt I14852 + I13870\n(p = 1.1e-07; 99.6% 2-Mb ID)"),
        ("P14", "SB605.SG", "P14 chr8:12–16 Mb\nNorwich SB605 + Erfurt I13865\n(p = 2.9e-07; 99.7% 2-Mb ID)"),
    ]
    rec_map = {(r["pocket"], r["sample"]): r for r in exp2}
    y_c = np.arange(len(picks))
    car_pcts, non_pcts, ann_c = [], [], []
    for pid, smp, lbl in picks:
        r = rec_map[(pid, smp)]
        ck, cn = [int(x) for x in r["core_car_le1_oh"].split("/")]
        nk, nn = [int(x) for x in r["core_non_le1_oh"].split("/")]
        car_pcts.append(100.0 * ck / cn)
        non_pcts.append(100.0 * nk / nn)
        ann_c.append(f"{ck}/{cn} carriers (0/{nn} non-carriers)")
    h = 0.48
    ax_c.barh(y_c, car_pcts, height=h, color="#0b4f6c", alpha=0.92, label="GH_272 pocket carriers (<=1 OH)")
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([p[2] for p in picks], fontsize=7.8)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 148)
    ax_c.set_xlabel("Living Ashkenazi (GH_272) matching medieval haplotype at <=1 OH (%)")
    ax_c.set_title("C. Living Ashkenazi Founder Haplotypes Anchored in Medieval Burials")
    ax_c.grid(axis="x", linestyle=":", alpha=0.45)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    for yi, v, txt in zip(y_c, car_pcts, ann_c):
        ax_c.text(v + 2.0, yi, txt, va="center", ha="left", fontsize=7.5, color="#0b4f6c", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel D: African Subregion Frequency on Carried Strict-Derived SNPs
    # ------------------------------------------------------------------
    e4b = load_tsv("exp4b_founder_source_affinity.tsv")
    short_names = {
        "P02": "P02\nErfurt I14739",
        "P04": "P04\nErfurt I13863",
        "P07": "P07\nErfurt I14852",
        "P08": "P08\nTàrrega ROQ2",
        "P14": "P14\nNorw./Erfurt",
    }
    p_labels = [f"{short_names[r['pocket']]}\n({r['carried_strict_der']} der)" for r in e4b]
    x_d = np.arange(len(e4b))
    w = 0.19
    series = [
        ("der_ssa_west", "West Africa", "#1b7837"),
        ("der_ssa_east", "East Africa / Horn", "#762a83"),
        ("der_ssa_cs", "Central / South Africa", "#d95f02"),
        ("der_nafr_mod", "Modern North Africa", "#386cb0"),
    ]
    for si, (col_k, lbl, color) in enumerate(series):
        vals = [100.0 * float(r[col_k]) for r in e4b]
        ax_d.bar(x_d + (si - 1.5) * w, vals, width=w, color=color, label=lbl, alpha=0.90)
    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(p_labels, fontsize=7.8)
    ax_d.set_ylabel("Allele frequency on carried strictly derived SNPs (%)")
    ax_d.set_title("D. African Source Profile of Verified Medieval Jewish Founder Haplotypes")
    ax_d.set_ylim(0, 38)
    ax_d.legend(loc="upper right", ncol=2, frameon=True, fontsize=7.6)
    ax_d.grid(axis="y", linestyle=":", alpha=0.45)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)

    fig.suptitle(
        "Ancient Origins, Medieval Jewish Continuity, and Diaspora Structure of Ashkenazi Afro-Mediterranean Pockets",
        fontsize=12.0, fontweight="bold", y=0.975,
    )
    fig.savefig(FIG / "afro_med_ancient_origins.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "afro_med_ancient_origins.pdf", bbox_inches="tight")
    print(f"Wrote {FIG / 'afro_med_ancient_origins.png'} and .pdf")


if __name__ == "__main__":
    main()
