#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4g (HO Public step):
Runs the exact Stage 4g genome-wide autosomal diploid IBD scan (31 imputed medieval
Jewish genomes x 553 selected HumanOriginsPublic2068 modern genomes across 621,799
GRCh37 Affymetrix Human Origins SNPs, Lazaridis et al. 2016 NearEastPublic.tar.gz)
AND the Stage 4f 9-hub screen across the independent HO Jewish & Mediterranean panels
(30 Western Med/North African Jews: 8 Jew_Turkish, 9 Jew_Libyan, 7 Jew_Tunisian,
6 Jew_Moroccan; 30 Mizrahi/Caucasus Jews; 7 Jew_Ashkenazi; 12 Cochin/Ethiopian;
53 Spanish, 5 Spanish_North, 2 Canary_Islander, 11 Sicilian, 8 Maltese, 5 Italian_South,
20 Italian_North, 27 Sardinian; Levantine, Turkish, Maghrebi, and 142 OutOfRegion controls).

Runs on `geekom` (~1.5-2 min, <= 2 GB RAM).
Outputs (written to work/stage4g/):
  - stage4g_ho_segments.tsv
  - stage4g_ho_sample_totals.tsv
  - stage4g_ho_pop_summary.tsv
  - stage4g_ho_9hub_carriers.tsv
  - stage4g_ho_af_qc.tsv
"""
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from stage4g_sepharad_genomewide_ibd import (
    ERFURT_EU,
    HUBS,
    MASK_REGIONS,
    S4D_DIR,
    TARREGA_IBERIAN,
    TARREGA_WEST,
    TE32_DIR,
    WORK,
    match_strand,
    read_tgeno_subset,
    run_panel_scan,
)

HO_PUB_DIR = WORK / "ho_public"


def classify_ho_pub(grp: str) -> tuple[str, str]:
    if grp == "Jew_Turkish":
        return "Sephardic_Jews", "HO_Jew_Turkish"
    if grp in ("Jew_Moroccan", "Jew_Libyan", "Jew_Tunisian"):
        return "North_African_Jews", f"HO_{grp}"
    if grp in ("Jew_iraqi", "Jew_Iranian", "Jew_Georgian", "Jew_Yemenite"):
        return "Mizrahi_Caucasus_Jews", f"HO_{grp}"
    if grp == "Jew_Ashkenazi":
        return "Ashkenazi", "HO_Jew_Ashkenazi"
    if grp in ("Jew_Cochin", "Jew_Ethiopian"):
        return "Other_Jewish", f"HO_{grp}"
    if grp in ("Spanish", "Spanish_North", "Canary_Islander", "Sicilian", "Maltese",
               "Italian_South", "Italian_North", "Sardinian"):
        return "NonJew_Med_WestEur", f"HO_{grp}"
    if grp in ("Druze", "Palestinian", "Lebanese", "Lebanese_Christian", "Lebanese_Muslim", "Syrian"):
        return "NonJew_Levant", f"HO_{grp}"
    if grp == "Turkish":
        return "NonJew_Anatolia", "HO_Turkish"
    if grp in ("Moroccan", "Tunisian", "Algerian", "Libyan"):
        return "NonJew_NAfr_Arabia", f"HO_{grp}"
    if grp in ("Han", "Japanese", "Yoruba"):
        return "NonJew_OutOfRegion", f"HO_{grp}"
    return "SKIP", grp


def main() -> None:
    ho_geno = HO_PUB_DIR / "HumanOriginsPublic2068.geno"
    ho_snp = HO_PUB_DIR / "HumanOriginsPublic2068.snp"
    ho_ind = HO_PUB_DIR / "HumanOriginsPublic2068.ind"

    ind_rows = []
    n_ho_total = 0
    with open(ho_ind) as f:
        for idx_i, ln in enumerate(f):
            p = ln.strip().split()
            if len(p) >= 3:
                n_ho_total += 1
                grp, pop = classify_ho_pub(p[2])
                if grp != "SKIP":
                    ind_rows.append({"row_idx": idx_i, "sample_id": p[0], "group": grp, "pop": pop})
    ho_sel = pd.DataFrame(ind_rows)
    ho_sample_indices = ho_sel["row_idx"].values
    print(f"HumanOriginsPublic2068: total={n_ho_total}, selected={len(ho_sel)}")
    print(ho_sel["group"].value_counts().to_string())

    snp_df = pd.read_csv(ho_snp, sep=r"\s+", header=None,
                         names=["rsid", "chrom_s", "cm_b", "bp", "a1", "a2"])
    snp_df["snp_idx"] = np.arange(len(snp_df), dtype=np.int64)
    snp_df = snp_df[snp_df["chrom_s"].astype(str).str.isdigit()].copy()
    snp_df["chrom"] = snp_df["chrom_s"].astype(int)

    with h5py.File(str(TE32_DIR / "ch22.h5"), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
    med_ids = [s for s in s32 if s != "I14852.AG"]
    med_strata = {}
    for m in med_ids:
        if m in TARREGA_IBERIAN:
            med_strata[m] = "Tarrega_Iberian"
        elif m in TARREGA_WEST:
            med_strata[m] = "Tarrega_West"
        elif m in ERFURT_EU:
            med_strata[m] = "Erfurt_EU"
        else:
            med_strata[m] = "Erfurt_ME"

    eur_mask = ho_sel["group"].isin(["Ashkenazi", "Sephardic_Jews", "NonJew_Med_WestEur"]).values
    af_qc_rows = []

    def load_ho_chr(ch: int, pos: np.ndarray, ref: np.ndarray, alt: np.ndarray, clean_pos: np.ndarray):
        bp_to_i = {int(pos[i]): int(i) for i in np.flatnonzero(clean_pos)}
        sch = snp_df[snp_df["chrom"] == ch]
        matched = []
        seen_bp = set()
        for r in sch.itertuples(index=False):
            bp = int(r.bp)
            if bp in bp_to_i and bp not in seen_bp:
                hi = bp_to_i[bp]
                sg = match_strand(ref[hi], alt[hi], str(r.a1).upper(), str(r.a2).upper())
                if sg != 0:
                    seen_bp.add(bp)
                    matched.append((int(r.snp_idx), hi, sg))
        matched.sort(key=lambda x: x[1])
        s_idx = np.array([x[0] for x in matched], dtype=np.int64)
        h_idx = np.array([x[1] for x in matched], dtype=np.int64)
        signs = np.array([x[2] for x in matched], dtype=np.int8)
        raw_g = read_tgeno_subset(ho_geno, n_ho_total, s_idx, ho_sample_indices)
        # Eigenstrat GENO: 2 = hom A1/A1, 1 = het, 0 = hom A2/A2, 3 = miss
        # H5 ALT dosage:   0 = REF/REF, 1 = het, 2 = ALT/ALT
        # sign == +1 (A1=REF, A2=ALT) => H5 = 2 - raw_g; sign == -1 (A1=ALT, A2=REF) => H5 = raw_g
        mat = raw_g.copy()
        fl = signs == 1
        mat[fl] = np.where(raw_g[fl] == 0, 2, np.where(raw_g[fl] == 2, 0, raw_g[fl]))
        return h_idx, mat

    # Quick polarity/AF QC check on chr22 BEFORE full scan
    with h5py.File(str(TE32_DIR / "ch22.h5"), "r") as sf:
        pos22 = sf["variants/POS"][:].astype(np.int64)
        af22 = sf["variants/AF_ALL"][:].astype(np.float64)
        ref22 = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/REF"][:]])
        alt22 = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/ALT"][:]])
    h22, m22 = load_ho_chr(22, pos22, ref22, alt22, np.ones(pos22.size, dtype=bool))
    se = m22[:, eur_mask]
    ve = se <= 2
    ho_af22 = np.where(ve, se, 0).sum(axis=1) / np.maximum(1, 2 * ve.sum(axis=1))
    r22 = float(np.corrcoef(ho_af22, af22[h22])[0, 1])
    print(f"HO chr22 polarity/AF check: n_matched={len(h22)}, r(HO_Eur, H5_AF_ALL) = {r22:.4f}", flush=True)
    assert r22 >= 0.90, f"Polarity flip detected on HO chr22! r={r22}"
    af_qc_rows.append({"chrom": 22, "n_matched": len(h22), "af_corr_ho_vs_h5": round(r22, 5)})

    # 1. Full 22-chromosome genome-wide scan
    s_ho, p_ho = run_panel_scan("HO_Public2068", ho_sel, load_ho_chr, med_ids, med_strata)

    # 2. 9-hub Stage 4f screen across all 553 HO genomes
    off9 = sum(h5py.File(str(TE32_DIR / f"ch{c}.h5"), "r")["variants/POS"].shape[0] for c in range(1, 9))
    ho_hub_rows = []
    for hub_id, ch, lo_bp, hi_bp, span_cm, core_ppl in HUBS:
        with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
            s32_h = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
            pos = sf["variants/POS"][:].astype(np.int64)
            vmap = sf["variants/MAP"][:].astype(np.float64)
            af = sf["variants/AF_ALL"][:].astype(np.float64)
            ref = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/REF"][:]])
            alt = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/ALT"][:]])
            gp32 = sf["calldata/GP"][:]
        cm = vmap * 100.0 if vmap.max() < 20.0 else vmap
        gp_map = {sid: gp32[:, j, :] for j, sid in enumerate(s32_h)}
        if ch == 9:
            with np.load(str(S4D_DIR / "I12991.AG.npz")) as z:
                gp_map["I12991.AG"] = z["gp"][off9 : off9 + pos.size]
        gs = [gp_map[p if p in gp_map else p[:-3]] for p in core_ppl]
        m_core = (pos >= lo_bp) & (pos <= hi_bp)
        has0 = np.zeros(pos.size, dtype=bool)
        has2 = np.zeros(pos.size, dtype=bool)
        for g in gs:
            has0 |= (g[:, 0] >= 0.99)
            has2 |= (g[:, 2] >= 0.99)
        pin0 = m_core & has0 & (~has2)
        pin2 = m_core & has2 & (~has0)
        h_idx, mat = load_ho_chr(ch, pos, ref, alt, pin0 | pin2)
        p_vals = np.where(pin0[h_idx], 0, 2).astype(np.int8)
        p_cms = cm[h_idx]
        cal = mat <= 2
        inc = ((p_vals[:, None] == 0) & (mat == 2)) | ((p_vals[:, None] == 2) & (mat == 0))
        se_h = mat[:, eur_mask]
        ve_h = se_h <= 2
        af_r = float(np.corrcoef(np.where(ve_h, se_h, 0).sum(1) / np.maximum(1, 2 * ve_h.sum(1)), af[h_idx])[0, 1])
        af_qc_rows.append({"chrom": ch, "hub_id": hub_id, "n_matched": len(h_idx), "af_corr_ho_vs_h5": round(af_r, 5)})
        for mj in range(len(ho_sel)):
            nc = int(cal[:, mj].sum())
            ni = int(inc[:, mj].sum())
            rt = ni / max(1, nc)
            cidx = np.flatnonzero(cal[:, mj])
            b_cm = 0.0
            b_n = 0
            if cidx.size >= 100:
                l = 0
                errs = 0
                for r in range(cidx.size):
                    if inc[cidx[r], mj]:
                        errs += 1
                    while errs > 1:
                        if inc[cidx[l], mj]:
                            errs -= 1
                        l += 1
                    if r - l + 1 >= 100:
                        sp = float(p_cms[cidx[r]] - p_cms[cidx[l]])
                        if sp > b_cm:
                            b_cm = sp
                            b_n = r - l + 1
            if rt < 0.01 or b_cm >= 5.0:
                ho_hub_rows.append({
                    "hub_id": hub_id, "sample_id": str(ho_sel.iloc[mj]["sample_id"]),
                    "group": str(ho_sel.iloc[mj]["group"]), "pop": str(ho_sel.iloc[mj]["pop"]),
                    "n_called": nc, "n_incomp": ni, "incomp_rate": round(rt, 5),
                    "max_compat_cm": round(b_cm, 2), "max_compat_snps": int(b_n),
                })

    seg_df = pd.DataFrame(s_ho)
    pair_df = pd.DataFrame(p_ho)
    seg_df.to_csv(WORK / "stage4g_ho_segments.tsv", sep="\t", index=False)
    pair_df.to_csv(WORK / "stage4g_ho_sample_totals.tsv", sep="\t", index=False)
    pd.DataFrame(ho_hub_rows).to_csv(WORK / "stage4g_ho_9hub_carriers.tsv", sep="\t", index=False)
    pd.DataFrame(af_qc_rows).to_csv(WORK / "stage4g_ho_af_qc.tsv", sep="\t", index=False)

    sum_rows = []
    for (pan, grp, pop), g in pair_df.groupby(["panel", "mod_group", "mod_pop"]):
        n = len(g)
        sum_rows.append({
            "panel": pan, "group": grp, "pop": pop, "n_samples": n,
            "tar_any5": f"{int(g['tar_all_any5'].sum())}/{n}",
            "tar_any8": f"{int(g['tar_all_any8'].sum())}/{n}",
            "tar_mean_cm5": round(float(g["tar_all_mean_cm5"].mean()), 3),
            "tar_mean_cm8": round(float(g["tar_all_mean_cm8"].mean()), 3),
            "tar_ibe_mean_cm5": round(float(g["tar_ibe_mean_cm5"].mean()), 3),
            "tar_west_mean_cm5": round(float(g["tar_west_mean_cm5"].mean()), 3),
            "erf_any5": f"{int(g['erf_all_any5'].sum())}/{n}",
            "erf_any8": f"{int(g['erf_all_any8'].sum())}/{n}",
            "erf_mean_cm5": round(float(g["erf_all_mean_cm5"].mean()), 3),
            "erf_mean_cm8": round(float(g["erf_all_mean_cm8"].mean()), 3),
            "erf_me_mean_cm5": round(float(g["erf_me_mean_cm5"].mean()), 3),
            "erf_eu_mean_cm5": round(float(g["erf_eu_mean_cm5"].mean()), 3),
            "ratio_tar_over_erf_cm5": round(float(g["tar_all_mean_cm5"].mean()) / max(0.001, float(g["erf_all_mean_cm5"].mean())), 2),
        })
    sdf = pd.DataFrame(sum_rows).sort_values(["group", "tar_mean_cm5"], ascending=[True, False])
    sdf.to_csv(WORK / "stage4g_ho_pop_summary.tsv", sep="\t", index=False)
    print("\n=== HO_Public2068 POPULATION GENOME-WIDE SUMMARY ===")
    print(sdf.to_string(index=False))
    print(f"\n=== HO_Public2068 9-HUB HITS ({len(ho_hub_rows)}) ===")
    if ho_hub_rows:
        print(pd.DataFrame(ho_hub_rows).to_string(index=False))


if __name__ == "__main__":
    main()
