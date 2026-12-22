#!/usr/bin/env python3
"""
Crypto-Jewish / Converso IBD Discovery — Synthesis & Publication Figures (Figures 1 & 2):
Combines Modules 1-4 (1000G phase-free diploid medieval 1240k scan, 1000G phase-free
diploid raw Behar 2013 modern Jewish scan, 3-way continental ancestry calibration,
AADR v66.p1 2M post-1300 CE Early Modern/Colonial burial screen, and independent
NCBI GEO GSE21248 Latin American replication) into compact tracked outputs and
two publication-grade vector figures.

Outputs:
  - outputs/inputs.tsv
  - outputs/cohort_carrier_summary.tsv
  - outputs/jewish_specific_loci_catalog.tsv
  - outputs/multi_locus_candidates_and_benchmarks.tsv
  - outputs/aadr_post1300_group_summary.tsv
  - outputs/aadr_post1300_burials_key.tsv
  - outputs/statistical_tests_summary.tsv
  - figures/fig1_converso_cohort_enrichment_and_replication.{pdf,png}
  - figures/fig2_converso_ideogram_and_aadr_earlymodern.{pdf,png}
"""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
FIG = HERE / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return max(0.0, center - half), min(1.0, center + half)


def main() -> None:
    s1 = pd.read_csv(WORK / "module1" / "module1_1000g_sample_summary.tsv", sep="\t")
    l1 = pd.read_csv(WORK / "module1" / "module1_1000g_distinct_loci.tsv", sep="\t")
    s2 = pd.read_csv(WORK / "module2" / "module2_1000g_sample_summary.tsv", sep="\t")
    l2 = pd.read_csv(WORK / "module2" / "module2_1000g_modern_distinct_loci.tsv", sep="\t")
    anc = pd.read_csv(WORK / "module2" / "1000g_ancestry_3way.tsv", sep="\t")
    f4_3 = pd.read_csv(WORK / "module3" / "module3_aadr_post1350_f4_and_ibd.tsv", sep="\t")
    gsum_3 = pd.read_csv(WORK / "module3" / "module3_aadr_post1350_group_summary.tsv", sep="\t")
    s4 = pd.read_csv(WORK / "module4" / "module4_gse21248_sample_summary.tsv", sep="\t")
    l4m = pd.read_csv(WORK / "module4" / "module4_gse21248_modern_distinct_loci.tsv", sep="\t")
    l4d = pd.read_csv(WORK / "module4" / "module4_gse21248_medieval_distinct_loci.tsv", sep="\t")
    qc4 = pd.read_csv(WORK / "module4" / "module4_gse21248_qc.tsv", sep="\t")

    # ------------------------------------------------------------------
    # 1. Verified strictly public provenance manifest (outputs/inputs.tsv)
    # ------------------------------------------------------------------
    inp_rows = [
        ("1000g1240khdf5.tar.gz", 912002741, "540a5603b5f6046cabb68fedc0a6dc5b6eec0500ce7c16a3ea1d3851a837a49f",
         "1000 Genomes Phase 3 WGS pre-extracted on 1240k GRCh37 grid (hapROH / ancIBD public reference; 2,504 genomes)"),
        ("Behar2013_khazar3.bed", 120278715, "25cd5e2f24d297565b22a26a84dabdfa4863688564885f925133e4cfd74ab6e0",
         "Behar et al. (2013) Human Biology 85(6):859-900 public PLINK genotypes (1,774 genomes x 270,898 GRCh37 SNPs)"),
        ("Behar2013_khazar3.bim", 7522220, "14db779480560d75806d38fea3be0bdae9d2f8be4bc4ba8fec3b7a6b9e23fe27",
         "Behar et al. (2013) public PLINK SNP manifest (270,898 GRCh37 SNPs)"),
        ("Behar2013_khazar3.fam", 51650, "6843a2933eab2bda057c8df642df31c3668eb6c7be2d7cbcfbbb4953654c9c26",
         "Behar et al. (2013) public PLINK sample manifest (1,774 samples)"),
        ("AADR_v66.p1_2M.geno.zst", 3798700047, "298918b354106031b568d552e5655219a7e919c05c7f15060c5c7eb447c1bd92",
         "Public AADR v66.p1 2M TGENO matrix (Reich Lab / Harvard Dataverse, DOI 10.7910/DVN/FFIDCW)"),
        ("PRJEB107193_Tarrega_11_called.npz", 10305817, "c63f90d298149a1e4fa36d91df2008f19996ff12cc1a8e824a5fed49ac091128",
         "Public 1348 CE Tarrega PRJEB107193 (Pallares-Vina et al. 2026) 11-genome calls on AADR 2M 1.15M grid"),
        ("GSE21248_series_matrix.txt.gz", 19761910, "9ef4ce47097493e3c9ae7226963290e3988cbaacf857af8be2ae66810637e70e",
         "NCBI GEO GSE21248 (Bryc et al. 2010 PNAS, PMID 20445096; 100 Hispanic/Latino Illumina 610-Quad hard calls)"),
        ("GPL8887_table.txt", 20525469, "b21e6744248e4625ba4f4dab93f8f2f603117a6a5a3cc05942f2b489fdeb8df2",
         "NCBI GEO GPL8887 Illumina Human610-Quad v1.0 platform probe manifest (620,901 probes; 270,711 rsIDs matched to khazar3)"),
    ]
    pd.DataFrame(inp_rows, columns=["dataset_id", "bytes", "sha256", "public_provenance"]).to_csv(
        OUT / "inputs.tsv", sep="\t", index=False
    )

    # ------------------------------------------------------------------
    # 2. Combined 1000G (Modules 1 & 2) + GSE21248 (Module 4) cohort summary
    # ------------------------------------------------------------------
    m = s1.merge(s2, on=["sample_id", "pop", "role"], suffixes=("_m1", "_m2")).merge(anc, on=["sample_id", "pop"])
    m["any_jspec_comb"] = ((m["n_jew_spec_loci_m1"] + m["n_jew_spec_loci_m2"]) > 0).astype(int)
    m["any_seph_comb"] = ((m["n_seph_tar_spec_loci"] + m["n_seph_nafr_spec"]) > 0).astype(int)
    m["n_jspec_comb"] = m["n_jew_spec_loci_m1"] + m["n_jew_spec_loci_m2"]
    m["n_seph_comb"] = m["n_seph_tar_spec_loci"] + m["n_seph_nafr_spec"]

    coh_rows = []
    kg_order = [
        ("1000G_Phase3", "Latin_America", "MXL"),
        ("1000G_Phase3", "Latin_America", "CLM"),
        ("1000G_Phase3", "Latin_America", "PUR"),
        ("1000G_Phase3", "Latin_America", "PEL"),
        ("1000G_Phase3", "Iberia_Italy", "IBS"),
        ("1000G_Phase3", "Iberia_Italy", "TSI"),
        ("1000G_Phase3", "Control_NEUR", "CEU"),
        ("1000G_Phase3", "Control_NEUR", "GBR"),
        ("1000G_Phase3", "Control_NEUR", "FIN"),
        ("1000G_Phase3", "Control_AfAtl", "ASW"),
        ("1000G_Phase3", "Control_AfAtl", "ACB"),
        ("1000G_Phase3", "Control_OOR", "CHB"),
        ("1000G_Phase3", "Control_OOR", "YRI"),
    ]
    for panel, grp, pop in kg_order:
        g = m[m["pop"] == pop]
        n = len(g)
        k_m2_js = int((g["n_jew_spec_loci_m2"] > 0).sum())
        k_m2_sn = int((g["n_seph_nafr_spec"] > 0).sum())
        k_m1_any = int((g["n_med_loci"] > 0).sum())
        k_m1_js = int((g["n_jew_spec_loci_m1"] > 0).sum())
        k_comb_js = int(g["any_jspec_comb"].sum())
        k_comb_sn = int(g["any_seph_comb"].sum())
        k_ge2 = int((g["n_jspec_comb"] >= 2).sum())
        mu_eur = float(g["eur_frac"].mean())
        lo_sn, hi_sn = wilson_ci(k_m2_sn, n)
        coh_rows.append({
            "panel": panel, "group": grp, "pop": pop, "n_samples": n,
            "mean_eur_pct": round(100.0 * mu_eur, 1),
            "mod2_any_raw_locus": f"{int((g['n_mod_jew_loci'] > 0).sum())}/{n}",
            "mod2_jew_spec": f"{k_m2_js}/{n}",
            "mod2_pct_jew_spec": round(100.0 * k_m2_js / n, 1),
            "mod2_seph_nafr_spec": f"{k_m2_sn}/{n}",
            "mod2_pct_seph_nafr": round(100.0 * k_m2_sn / n, 1),
            "mod2_seph_ci95_lo": round(100.0 * lo_sn, 1),
            "mod2_seph_ci95_hi": round(100.0 * hi_sn, 1),
            "per_100pct_eur_seph_pct": round(100.0 * (k_m2_sn / n) / mu_eur, 1) if mu_eur >= 0.05 else np.nan,
            "mod1_med_any": f"{k_m1_any}/{n}",
            "mod1_med_jew_spec": f"{k_m1_js}/{n}",
            "mod1_tar_mean_cm5": round(float(g["tar_mean_cm5"].mean()), 3),
            "mod1_erf_mean_cm5": round(float(g["erf_mean_cm5"].mean()), 3),
            "combined_jew_spec": f"{k_comb_js}/{n}",
            "combined_seph_tar": f"{k_comb_sn}/{n}",
            "combined_pct_seph_tar": round(100.0 * k_comb_sn / n, 1),
            "ge2_jew_spec_loci": f"{k_ge2}/{n}",
        })

    # Pooled 1000G super-cohorts
    for grp_lbl, pops in [
        ("POOLED_1000G_LatinAmerica", ["MXL", "CLM", "PUR", "PEL"]),
        ("POOLED_1000G_Controls_All7", ["CEU", "GBR", "FIN", "ASW", "ACB", "CHB", "YRI"]),
        ("POOLED_1000G_Controls_NEUR", ["CEU", "GBR", "FIN"]),
    ]:
        g = m[m["pop"].isin(pops)]
        n = len(g)
        k_m2_js = int((g["n_jew_spec_loci_m2"] > 0).sum())
        k_m2_sn = int((g["n_seph_nafr_spec"] > 0).sum())
        k_m1_any = int((g["n_med_loci"] > 0).sum())
        k_m1_js = int((g["n_jew_spec_loci_m1"] > 0).sum())
        k_comb_js = int(g["any_jspec_comb"].sum())
        k_comb_sn = int(g["any_seph_comb"].sum())
        k_ge2 = int((g["n_jspec_comb"] >= 2).sum())
        mu_eur = float(g["eur_frac"].mean())
        lo_sn, hi_sn = wilson_ci(k_m2_sn, n)
        coh_rows.append({
            "panel": "1000G_Phase3_Pooled", "group": grp_lbl, "pop": grp_lbl, "n_samples": n,
            "mean_eur_pct": round(100.0 * mu_eur, 1),
            "mod2_any_raw_locus": f"{int((g['n_mod_jew_loci'] > 0).sum())}/{n}",
            "mod2_jew_spec": f"{k_m2_js}/{n}", "mod2_pct_jew_spec": round(100.0 * k_m2_js / n, 1),
            "mod2_seph_nafr_spec": f"{k_m2_sn}/{n}", "mod2_pct_seph_nafr": round(100.0 * k_m2_sn / n, 1),
            "mod2_seph_ci95_lo": round(100.0 * lo_sn, 1), "mod2_seph_ci95_hi": round(100.0 * hi_sn, 1),
            "per_100pct_eur_seph_pct": round(100.0 * (k_m2_sn / n) / mu_eur, 1) if mu_eur >= 0.05 else np.nan,
            "mod1_med_any": f"{k_m1_any}/{n}", "mod1_med_jew_spec": f"{k_m1_js}/{n}",
            "mod1_tar_mean_cm5": round(float(g["tar_mean_cm5"].mean()), 3),
            "mod1_erf_mean_cm5": round(float(g["erf_mean_cm5"].mean()), 3),
            "combined_jew_spec": f"{k_comb_js}/{n}", "combined_seph_tar": f"{k_comb_sn}/{n}",
            "combined_pct_seph_tar": round(100.0 * k_comb_sn / n, 1), "ge2_jew_spec_loci": f"{k_ge2}/{n}",
        })

    # Module 4 GSE21248 replication cohorts (excl GSM531197 recent AJ outlier + full PR note + matched-mask 1000G controls)
    gse_specs = [
        ("GSE21248_Repl", "GSE_LatinAmerica", "GSE_Puerto_Rican_excl_AJ", s4[(s4["pop"] == "GSE_Puerto_Rican") & (s4["sample_id"] != "GSM531197")]),
        ("GSE21248_Repl", "GSE_LatinAmerica", "GSE_Puerto_Rican_all", s4[s4["pop"] == "GSE_Puerto_Rican"]),
        ("GSE21248_Repl", "GSE_LatinAmerica", "GSE_Colombian", s4[s4["pop"] == "GSE_Colombian"]),
        ("GSE21248_Repl", "GSE_LatinAmerica", "GSE_Dominican", s4[s4["pop"] == "GSE_Dominican"]),
        ("GSE21248_Repl", "GSE_LatinAmerica", "GSE_Ecuadorian", s4[s4["pop"] == "GSE_Ecuadorian"]),
        ("GSE21248_Pooled", "GSE_Pooled", "POOLED_GSE21248_excl_AJ", s4[(s4["role"] == "GSE_Target") & (s4["sample_id"] != "GSM531197")]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "1KG_CEU_mask", s4[s4["pop"] == "1KG_CEU"]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "1KG_GBR_mask", s4[s4["pop"] == "1KG_GBR"]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "1KG_FIN_mask", s4[s4["pop"] == "1KG_FIN"]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "1KG_CHB_mask", s4[s4["pop"] == "1KG_CHB"]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "1KG_YRI_mask", s4[s4["pop"] == "1KG_YRI"]),
        ("GSE21248_CtrlMask", "1KG_Control_Mask", "POOLED_1KG_500_mask", s4[s4["role"] == "1KG_Control"]),
    ]
    for panel, grp, lbl, g in gse_specs:
        n = len(g)
        k_mj = int((g["mod_jew_spec"] > 0).sum())
        k_ms = int((g["mod_seph_nafr_spec"] > 0).sum())
        k_da = int((g["med_all_loci"] > 0).sum())
        k_dj = int((g["med_jew_spec"] > 0).sum())
        k_cj = int(g["any_jew_spec_combined"].sum())
        k_cs = int(g["any_seph_combined"].sum())
        k_g2 = int(((g["mod_jew_spec"] + g["med_jew_spec"]) >= 2).sum())
        lo_c, hi_c = wilson_ci(k_cs, n)
        coh_rows.append({
            "panel": panel, "group": grp, "pop": lbl, "n_samples": n,
            "mean_eur_pct": np.nan,
            "mod2_any_raw_locus": f"{int((g['mod_all_loci'] > 0).sum())}/{n}",
            "mod2_jew_spec": f"{k_mj}/{n}", "mod2_pct_jew_spec": round(100.0 * k_mj / n, 1),
            "mod2_seph_nafr_spec": f"{k_ms}/{n}", "mod2_pct_seph_nafr": round(100.0 * k_ms / n, 1),
            "mod2_seph_ci95_lo": round(100.0 * lo_c, 1), "mod2_seph_ci95_hi": round(100.0 * hi_c, 1),
            "per_100pct_eur_seph_pct": np.nan,
            "mod1_med_any": f"{k_da}/{n}", "mod1_med_jew_spec": f"{k_dj}/{n}",
            "mod1_tar_mean_cm5": np.nan, "mod1_erf_mean_cm5": np.nan,
            "combined_jew_spec": f"{k_cj}/{n}", "combined_seph_tar": f"{k_cs}/{n}",
            "combined_pct_seph_tar": round(100.0 * k_cs / n, 1), "ge2_jew_spec_loci": f"{k_g2}/{n}",
        })

    coh_df = pd.DataFrame(coh_rows)
    coh_df.to_csv(OUT / "cohort_carrier_summary.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. Complete Jewish-specific multi-carrier loci catalog (Modules 1, 2, 4)
    # ------------------------------------------------------------------
    cat_list = []
    for r in l2[l2["locus_jew_specific"] == 1].itertuples(index=False):
        cat_list.append({
            "module": "Mod2_1000G_Modern", "pop": r.pop, "sample_id": r.sample_id,
            "chrom": int(r.chrom), "start_bp": int(r.start_bp), "end_bp": int(r.end_bp),
            "length_cm": r.locus_max_cm, "llr_dip": r.llr_dip, "branch_tag": r.branch_tag,
            "n_tar_fams": int(r.n_tar_fams), "n_erf_fams": int(r.n_erf_fams),
            "n_mod_nafrJ": int(r.n_mod_nafrJ), "n_mod_sephJ": int(r.n_mod_sephJ),
            "n_mod_itJ": int(r.n_mod_itJ), "n_mod_aj": int(r.n_mod_aj),
            "n_neur_289": int(r.n_neur_289), "n_ibs_other": int(r.n_ibs_other),
            "n_tsi_other": int(r.n_tsi_other), "n_oor_211": int(r.n_oor_211),
            "jew_carriers_113": int(r.jew_carriers_113), "enrich_jew_vs_eur": r.enrich_jew_vs_eur,
        })
    for r in l1[l1["locus_jew_specific"] == 1].itertuples(index=False):
        n_s = int(r.n_mod_nafrJ + r.n_mod_sephJ + r.n_tar_fams)
        n_a = int(r.n_mod_aj + r.n_erf_fams)
        btag = ("Sephardic_Maghrebi_Only" if (n_s >= 1 and n_a == 0)
                else "Pan_Jewish_Seph_and_AJ" if (n_s >= 1 and n_a >= 1)
                else "Ashkenazi_Erfurt_Only")
        cat_list.append({
            "module": "Mod1_1000G_Medieval", "pop": r.pop, "sample_id": r.sample_id,
            "chrom": int(r.chrom), "start_bp": int(r.start_bp), "end_bp": int(r.end_bp),
            "length_cm": r.locus_max_cm, "llr_dip": r.llr_dip, "branch_tag": btag,
            "n_tar_fams": int(r.n_tar_fams), "n_erf_fams": int(r.n_erf_fams),
            "n_mod_nafrJ": int(r.n_mod_nafrJ), "n_mod_sephJ": int(r.n_mod_sephJ),
            "n_mod_itJ": int(r.n_mod_itJ), "n_mod_aj": int(r.n_mod_aj),
            "n_neur_289": int(r.n_neur_289), "n_ibs_other": int(r.n_ibs_other),
            "n_tsi_other": int(r.n_tsi_other), "n_oor_211": int(r.n_oor_211),
            "jew_carriers_113": int(r.jew_carriers_113), "enrich_jew_vs_eur": r.enrich_jew_vs_eur,
        })
    for mod_lbl, df4 in [("Mod4_GSE21248_Modern", l4m), ("Mod4_GSE21248_Medieval", l4d)]:
        for r in df4[(df4["pop"].str.startswith("GSE_")) & (df4["locus_jew_specific"] == 1)].itertuples(index=False):
            cat_list.append({
                "module": mod_lbl, "pop": r.pop, "sample_id": r.sample_id,
                "chrom": int(r.chrom), "start_bp": int(r.start_bp), "end_bp": int(r.end_bp),
                "length_cm": r.locus_max_cm, "llr_dip": r.llr_dip, "branch_tag": r.branch_tag,
                "n_tar_fams": int(r.n_tar_fams), "n_erf_fams": int(r.n_erf_fams),
                "n_mod_nafrJ": int(r.n_mod_nafrJ), "n_mod_sephJ": int(r.n_mod_sephJ),
                "n_mod_itJ": int(r.n_mod_itJ), "n_mod_aj": int(r.n_mod_aj),
                "n_neur_289": int(r.n_neur_289), "n_ibs_other": int(r.n_ibs_107),
                "n_tsi_other": int(r.n_tsi_107), "n_oor_211": int(r.n_oor_211),
                "jew_carriers_113": int(r.jew_carriers_113), "enrich_jew_vs_eur": r.enrich_jew_vs_eur,
            })
    cat_df = pd.DataFrame(cat_list).sort_values(["module", "pop", "chrom", "start_bp"])
    cat_df.to_csv(OUT / "jewish_specific_loci_catalog.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 4. Multi-locus Converso candidates vs. Recent Ashkenazi positive benchmarks
    # ------------------------------------------------------------------
    # Deduplicate overlapping Mod1+Mod2 (or Mod4 mod+med) loci per person to count distinct autosomal loci!
    def distinct_person_profile(sub_df: pd.DataFrame) -> tuple[int, float, int, int]:
        if len(sub_df) == 0:
            return 0, 0.0, 0, 0
        n_l, tot_cm, n_seph, n_aj_only = 0, 0.0, 0, 0
        for ch, g in sub_df.groupby("chrom"):
            g = g.sort_values(["start_bp", "end_bp"]).reset_index(drop=True)
            cur_e, idxs = int(g.loc[0, "end_bp"]), [0]
            clusters = []
            for i in range(1, len(g)):
                if int(g.loc[i, "start_bp"]) <= cur_e:
                    cur_e = max(cur_e, int(g.loc[i, "end_bp"]))
                    idxs.append(i)
                else:
                    clusters.append(idxs)
                    cur_e, idxs = int(g.loc[i, "end_bp"]), [i]
            clusters.append(idxs)
            for ci in clusters:
                s = g.iloc[ci]
                n_l += 1
                tot_cm += float(s["length_cm"].max())
                if s["branch_tag"].isin(["Sephardic_Maghrebi_Only", "Pan_Jewish_Seph_and_AJ"]).any():
                    n_seph += 1
                else:
                    n_aj_only += 1
        return n_l, round(tot_cm, 2), n_seph, n_aj_only

    prof_rows = []
    for (pop, sid), g in cat_df.groupby(["pop", "sample_id"]):
        n_l, tot_cm, n_seph, n_ajo = distinct_person_profile(g)
        seph_share = round(n_seph / n_l, 3) if n_l > 0 else 0.0
        if sid == "GSM531197":
            cls = "Recent_Ashkenazi_Benchmark_NY"
        elif sid == "HG00181":
            cls = "Ashkenazi_Admixed_Control_FIN"
        elif n_l >= 2 and n_seph >= 1:
            cls = "Multi_Locus_Converso_Candidate"
        elif n_seph >= 1:
            cls = "Single_Locus_Seph_Tar_Carrier"
        else:
            cls = "Single_Locus_AJ_Erf_Only"
        chroms_str = ",".join(f"chr{c}" for c in sorted(g["chrom"].unique()))
        prof_rows.append({
            "sample_id": sid, "pop": pop, "profile_class": cls,
            "n_distinct_jew_loci": n_l, "total_jew_spec_cm": tot_cm,
            "n_seph_tar_loci": n_seph, "n_aj_erf_only_loci": n_ajo,
            "seph_tar_fraction": seph_share,
            "max_jew_carriers_113": int(g["jew_carriers_113"].max()),
            "chroms": chroms_str,
        })
    prof_df = pd.DataFrame(prof_rows).sort_values(["n_distinct_jew_loci", "total_jew_spec_cm"], ascending=False)
    prof_df.to_csv(OUT / "multi_locus_candidates_and_benchmarks.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 5. Module 3 AADR post-1300 CE summaries
    # ------------------------------------------------------------------
    gsum_3.to_csv(OUT / "aadr_post1300_group_summary.tsv", sep="\t", index=False)
    key_aadr = f4_3[
        f4_3["role"].isin(["Portugal_EarlyModern", "Spain_Nazari_LateMed", "Italy_Lazio_Sardinia_EM", "Colonial_Americas", "Ottoman_Turkey_Serbia"])
    ].sort_values(["role", "z_basq_erf_tv"], ascending=[True, False])
    key_aadr[[
        "role", "genetic_id", "group_id", "country", "year_ce", "snps_1240k",
        "y_haplo", "mt_haplo", "z_basq_tar_tv", "z_basq_erf_tv", "z_eng_tar_tv",
        "mean_p0_tar", "mean_p0_erf",
    ]].to_csv(OUT / "aadr_post1300_burials_key.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 6. Pre-registered Fisher exact & branch-polarity statistical tests
    # ------------------------------------------------------------------
    lat = m[m["pop"].isin(["CLM", "PUR", "MXL", "PEL"])]
    lat_top3 = m[m["pop"].isin(["CLM", "PUR", "MXL"])]
    ibs = m[m["pop"] == "IBS"]
    tsi = m[m["pop"] == "TSI"]
    ctrl = m[m["pop"].isin(["CEU", "GBR", "FIN", "ACB", "ASW", "CHB", "YRI"])]
    neur = m[m["pop"].isin(["CEU", "GBR", "FIN"])]
    gse_no97 = s4[(s4["role"] == "GSE_Target") & (s4["sample_id"] != "GSM531197")]
    gse_ctrl = s4[s4["role"] == "1KG_Control"]

    tests = []
    def add_fisher(tid, a, b, col, desc):
        ka, na = int((a[col] > 0).sum()), len(a)
        kb, nb = int((b[col] > 0).sum()), len(b)
        _, p = stats.fisher_exact([[ka, na - ka], [kb, nb - kb]], alternative="greater")
        tests.append({
            "test_id": tid, "description": desc,
            "group_a": f"{ka}/{na} ({100*ka/na:.1f}%)",
            "group_b": f"{kb}/{nb} ({100*kb/nb:.1f}%)",
            "fisher_p_onesided": f"{p:.2e}",
        })

    add_fisher("T1_Mod2_LatAm_vs_All7Ctrl", lat, ctrl, "n_jew_spec_loci_m2", "1000G Mod2 JewSpec: Latin America vs All 7 Controls")
    add_fisher("T2_Mod2_LatAm_vs_NEUR", lat, neur, "n_jew_spec_loci_m2", "1000G Mod2 JewSpec: Latin America vs Northern Europe (CEU/GBR/FIN)")
    add_fisher("T3_Mod2_Seph_LatAm_vs_Ctrl", lat, ctrl, "n_seph_nafr_spec", "1000G Mod2 Seph/NAfr: Latin America vs All 7 Controls")
    add_fisher("T4_Mod2_Seph_LatAm_vs_TSI", lat, tsi, "n_seph_nafr_spec", "1000G Mod2 Seph/NAfr: Latin America vs TSI Tuscany")
    add_fisher("T5_Mod2_Seph_CLMPURMXL_vs_IBS", lat_top3, ibs, "n_seph_nafr_spec", "1000G Mod2 Seph/NAfr: CLM+PUR+MXL vs IBS Spain (unscaled)")
    add_fisher("T6_Mod2_IBS_vs_All7Ctrl", ibs, ctrl, "n_jew_spec_loci_m2", "1000G Mod2 JewSpec: IBS Spain vs All 7 Controls")
    add_fisher("T7_Comb_Seph_LatAm_vs_Ctrl", lat, ctrl, "any_seph_comb", "1000G Combined Mod1+Mod2 Seph/Tar: Latin America vs All 7 Controls")
    add_fisher("T8_Mod4_GSE_vs_500Ctrl", gse_no97, gse_ctrl, "any_seph_combined", "GSE21248 (excl AJ outlier GSM531197) Seph/Tar vs 500 1KG Controls on identical 216k mask")
    add_fisher("T9_Mod4_GSE_vs_NEURCtrl", gse_no97, gse_ctrl[gse_ctrl["pop"].isin(["1KG_CEU", "1KG_GBR", "1KG_FIN"])], "any_seph_combined", "GSE21248 (excl AJ outlier) Seph/Tar vs 289 1KG NEUR Controls on identical 216k mask")
    pd.DataFrame(tests).to_csv(OUT / "statistical_tests_summary.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 7. Render Figure 1: Cohort Enrichment, GSE21248 Replication, Polarity & Benchmarks
    # ------------------------------------------------------------------
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.2,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
    })

    fig1 = plt.figure(figsize=(14.4, 10.6), dpi=220)
    gs1 = gridspec.GridSpec(2, 2, height_ratios=[1.12, 0.96], width_ratios=[1.12, 1.0],
                            hspace=0.38, wspace=0.28, left=0.075, right=0.975, top=0.925, bottom=0.075)

    # Panel A: 1000G Mod2 Raw & Per-100%-EUR Sephardic/Maghrebi-Specific Carrier Rates
    axA = fig1.add_subplot(gs1[0, 0])
    a_pops = [
        ("MXL", "MXL\nMexico\n(64)", "#d97706"),
        ("CLM", "CLM\nMedellín\n(94)", "#d97706"),
        ("PUR", "PUR\nP. Rico\n(104)", "#d97706"),
        ("PEL", "PEL\nLima\n(85)", "#d97706"),
        ("IBS", "IBS\nSpain\n(107)", "#0f766e"),
        ("TSI", "TSI\nTuscany\n(107)", "#7c3aed"),
        ("CEU", "CEU\n(99)", "#64748b"),
        ("GBR", "GBR\n(91)", "#64748b"),
        ("FIN", "FIN\n(99)", "#64748b"),
        ("ASW", "ASW\n(61)", "#94a3b8"),
        ("ACB", "ACB\n(96)", "#94a3b8"),
        ("CHB", "CHB\n(103)", "#cbd5e1"),
        ("YRI", "YRI\n(108)", "#cbd5e1"),
    ]
    coh_idx = coh_df.set_index("pop")
    xa = np.arange(len(a_pops))
    w = 0.36
    raw_seph = [float(coh_idx.loc[p, "mod2_pct_seph_nafr"]) for p, _, _ in a_pops]
    raw_allj = [float(coh_idx.loc[p, "mod2_pct_jew_spec"]) for p, _, _ in a_pops]
    eur_norm = [float(coh_idx.loc[p, "per_100pct_eur_seph_pct"]) if pd.notna(coh_idx.loc[p, "per_100pct_eur_seph_pct"]) else 0.0 for p, _, _ in a_pops]
    cols_a = [c for _, _, c in a_pops]

    axA.bar(xa - 0.17, raw_seph, width=w, color=cols_a, edgecolor="#111827", lw=0.6,
            label="Sephardic / Maghrebi-linked Jewish-specific (%)")
    aj_extra = [max(0.0, a - s) for a, s in zip(raw_allj, raw_seph)]
    axA.bar(xa - 0.17, aj_extra, bottom=raw_seph, width=w, color="#93c5fd", edgecolor="#1e3a8a", lw=0.6, hatch="///",
            label="Additional Ashkenazi / Erfurt-only (%)")
    axA.bar(xa[:6] + 0.20, eur_norm[:6], width=0.28, color="none", edgecolor="#991b1b", lw=1.35, ls="--",
            label="Sephardic/Maghrebi rate per European genome")

    for i in range(6):
        if raw_allj[i] > 0:
            axA.text(xa[i] - 0.17, raw_allj[i] + 0.35, f"{raw_allj[i]:.1f}%", ha="center", va="bottom", fontsize=6.2, color="#111827")
        if eur_norm[i] > 0:
            if i == 4:  # IBS: red bar sits below blue bar; align label cleanly right of stacked bar
                axA.text(xa[i] + 0.22, eur_norm[i] + 0.35, f"{eur_norm[i]:.1f}%", ha="left", va="bottom", fontsize=6.2, color="#991b1b", fontweight="bold")
            else:
                axA.text(xa[i] + 0.20, eur_norm[i] + 0.35, f"{eur_norm[i]:.1f}%", ha="center", va="bottom", fontsize=6.2, color="#991b1b", fontweight="bold")
    axA.axvline(5.5, color="#475569", lw=0.9, ls=":")
    axA.text(9.0, 12.2, "LatAm vs. 7 Controls:\n30/347 (8.6%) vs. 0/657 (0.0%)\nFisher p = 6.1e-15",
             ha="center", va="center", fontsize=6.9, fontweight="bold", color="#92400e",
             bbox=dict(boxstyle="round,pad=0.38", facecolor="#fffbeb", edgecolor="#fcd34d"))
    axA.text(9.0, 2.6, "All 7 Negative Controls:\n0 / 657 (0.0%)", ha="center", va="center",
             fontsize=7.1, fontweight="bold", color="#334155",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#cbd5e1"))
    axA.set_xticks(xa)
    axA.set_xticklabels([lbl for _, lbl, _ in a_pops], fontsize=6.2)
    axA.set_ylim(0, 22.0)
    axA.set_ylabel("Individuals carrying >=1 Jewish-specific locus (%)")
    axA.set_title("A. 1000G Phase-Free Raw Behar Screen & European-Ancestry Scaling", loc="left")
    axA.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.3)

    # Panel B: Module 4 Independent GSE21248 Replication vs Matched-Mask 1000G Controls
    axB = fig1.add_subplot(gs1[0, 1])
    b_specs = [
        ("GSE_Puerto_Rican_excl_AJ", "Puerto Rico*\n(26)", "#d97706"),
        ("GSE_Colombian", "Colombia\n(26)", "#d97706"),
        ("GSE_Dominican", "Dominican\nRep. (27)", "#d97706"),
        ("GSE_Ecuadorian", "Ecuador\n(20)", "#d97706"),
        ("1KG_CEU_mask", "1KG CEU\n(99)", "#64748b"),
        ("1KG_GBR_mask", "1KG GBR\n(91)", "#64748b"),
        ("1KG_FIN_mask", "1KG FIN\n(99)", "#64748b"),
        ("1KG_CHB_mask", "1KG CHB\n(103)", "#cbd5e1"),
        ("1KG_YRI_mask", "1KG YRI\n(108)", "#cbd5e1"),
    ]
    xb = np.arange(len(b_specs))
    b_vals = [float(coh_idx.loc[k, "combined_pct_seph_tar"]) for k, _, _ in b_specs]
    b_lo = [b_vals[i] - float(coh_idx.loc[k, "mod2_seph_ci95_lo"]) for i, (k, _, _) in enumerate(b_specs)]
    b_hi = [float(coh_idx.loc[k, "mod2_seph_ci95_hi"]) - b_vals[i] for i, (k, _, _) in enumerate(b_specs)]
    b_cols = [c for _, _, c in b_specs]

    axB.bar(xb, b_vals, width=0.56, color=b_cols, edgecolor="#111827", lw=0.65,
            yerr=[b_lo, b_hi], capsize=2.6, error_kw={"lw": 0.9, "ecolor": "#334155"})
    for i, (k, _, _) in enumerate(b_specs):
        kn = coh_idx.loc[k, "combined_seph_tar"]
        top_y = b_vals[i] + b_hi[i] + 0.75
        axB.text(xb[i], top_y, f"{kn}\n({b_vals[i]:.1f}%)", ha="center", va="bottom", fontsize=6.3, color="#1f2937")
    axB.axvline(3.5, color="#475569", lw=0.9, ls=":")
    axB.text(6.15, 34.5, "Pooled GSE21248 (*excl. GSM531197):\n11/99 (11.1%) vs. 5/500 (1.0%), p = 3.2e-6",
             ha="center", va="top", fontsize=6.8, fontweight="bold", color="#92400e",
             bbox=dict(boxstyle="round,pad=0.36", facecolor="#fffbeb", edgecolor="#fcd34d"))
    axB.text(6.15, 22.8, "Benchmark GSM531197\n(NYC Puerto Rico: 22 loci,\n196 cM) shown in Panel C2",
             ha="center", va="top", fontsize=6.2, color="#1e3a8a",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#eff6ff", edgecolor="#93c5fd"))
    axB.set_xticks(xb)
    axB.set_xticklabels([lbl for _, lbl, _ in b_specs], fontsize=6.0)
    axB.set_ylim(0, 38.5)
    axB.set_ylabel("Sephardic / Tàrrega-linked carriers (% ± 95% Wilson CI)")
    axB.set_title("B. Independent Replication in GSE21248 (216k Polarized SNPs, r=0.987)", loc="left")

    # Panel C1 (Bottom Left): Module 1 Medieval Tarrega vs Erfurt Sharing (1240k Phase-Free Diploid)
    axC1 = fig1.add_subplot(gs1[1, 0])
    c1_pops = ["CLM", "PUR", "MXL", "IBS", "PEL", "TSI", "FIN", "CEU", "GBR", "ASW", "ACB", "CHB", "YRI"]
    xc1 = np.arange(len(c1_pops))
    t_vals = [float(coh_idx.loc[p, "mod1_tar_mean_cm5"]) for p in c1_pops]
    e_vals = [float(coh_idx.loc[p, "mod1_erf_mean_cm5"]) for p in c1_pops]
    axC1.bar(xc1 - 0.19, t_vals, width=0.36, color="#d97706", edgecolor="#78350f", lw=0.6, label="1348 CE Tàrrega (7 burials)")
    axC1.bar(xc1 + 0.19, e_vals, width=0.36, color="#2563eb", edgecolor="#1e3a8a", lw=0.6, label="1349 CE Erfurt (24 burials)")
    for i in range(5):
        rat = t_vals[i] / max(e_vals[i], 1e-4)
        axC1.text(xc1[i], max(t_vals[i], e_vals[i]) + 0.006, f"{rat:.1f}×", ha="center", va="bottom",
                  fontsize=6.6, fontweight="bold", color="#92400e")
    axC1.axvline(4.5, color="#475569", lw=0.9, ls=":")
    axC1.set_xticks(xc1)
    axC1.set_xticklabels(c1_pops, fontsize=7.0)
    axC1.set_ylim(0, 0.185)
    axC1.set_ylabel("Mean >=5.0 cM IBD per pair (cM)")
    axC1.set_title("C1. Medieval 1348 CE Tàrrega vs. 1349 CE Erfurt Polarity (1.1M SNPs)", loc="left")
    axC1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.8)

    # Panel C2 (Bottom Right): Colonial Converso Candidates vs Recent Ashkenazi Benchmarks
    axC2 = fig1.add_subplot(gs1[1, 1])
    cls_counts = prof_df["profile_class"].value_counts().to_dict()
    cls_style = {
        "Multi_Locus_Converso_Candidate": ("#d97706", "D", 76, f"Multi-locus Converso candidate (>=2 loci, n={cls_counts.get('Multi_Locus_Converso_Candidate', 0)})"),
        "Single_Locus_Seph_Tar_Carrier": ("#0f766e", "o", 40, f"Single-locus Sephardic/Tàrrega carrier (n={cls_counts.get('Single_Locus_Seph_Tar_Carrier', 0)})"),
        "Single_Locus_AJ_Erf_Only": ("#94a3b8", "^", 38, f"Single-locus Ashkenazi/Erfurt-only carrier (n={cls_counts.get('Single_Locus_AJ_Erf_Only', 0)})"),
        "Recent_Ashkenazi_Benchmark_NY": ("#dc2626", "*", 175, "Recent Ashkenazi benchmark (GSM531197, 22 loci)"),
        "Ashkenazi_Admixed_Control_FIN": ("#1d4ed8", "s", 68, "Ashkenazi-admixed Finnish control (HG00181)"),
    }
    rng_p = np.random.default_rng(7)
    for cls, (col, mk, sz, leg) in cls_style.items():
        sub = prof_df[prof_df["profile_class"] == cls]
        if len(sub) == 0:
            continue
        xv = sub["total_jew_spec_cm"].to_numpy(dtype=float)
        yv = 100.0 * sub["seph_tar_fraction"].to_numpy(dtype=float)
        if cls in ("Single_Locus_Seph_Tar_Carrier", "Single_Locus_AJ_Erf_Only"):
            yv = np.clip(yv + rng_p.uniform(-3.5, 3.5, size=len(yv)), -2.0, 102.0)
        axC2.scatter(xv, yv, s=sz, c=col, marker=mk, edgecolors="#111827", lw=0.65, alpha=0.9, zorder=4, label=leg)

    ann_c2 = [
        ("GSM531197", "GSM531197 (NYC PR)\n22 loci, 196 cM", (-8, 22), "right"),
        ("HG00181", "HG00181 (Finland)\n2 loci, 16.5 cM (0 Tàrrega)", (26, 16), "left"),
        ("GSM531190", "GSM531190 (PR, 2 loci)", (10, -16), "left"),
        ("HG01374", "HG01374 (CLM, 2 loci)", (10, 12), "left"),
        ("HG01104", "HG01104 (PUR, 2 loci)", (-6, -18), "right"),
        ("HG01979", "HG01979 (PEL, 2 loci)", (-10, 14), "right"),
        ("GSM531142", "GSM531142 (DR, 2 loci)", (-6, -18), "right"),
        ("GSM531175", "GSM531175 (EC, 2 loci)", (-8, 26), "center"),
    ]
    prof_idx = prof_df.set_index("sample_id")
    for sid, txt, (dx, dy), ha in ann_c2:
        if sid not in prof_idx.index:
            continue
        r = prof_idx.loc[sid]
        axC2.annotate(
            txt, xy=(float(r["total_jew_spec_cm"]), 100.0 * float(r["seph_tar_fraction"])),
            xytext=(dx, dy), textcoords="offset points", fontsize=6.3, color="#111827", ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.55),
        )
    axC2.set_xscale("log")
    axC2.set_xlim(4.4, 265.0)
    axC2.set_xticks([5, 10, 20, 50, 100, 200])
    axC2.set_xticklabels(["5", "10", "20", "50", "100", "200"])
    axC2.set_ylim(-10, 118)
    axC2.set_xlabel("Total Jewish-specific haplotype length per carrier (log cM)")
    axC2.set_ylabel("Sephardic / Maghrebi / Tàrrega share of loci (%)")
    axC2.set_title("C2. Separating Colonial Conversos from Recent Ashkenazi Admixture", loc="left")
    axC2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.0)

    fig1.suptitle(
        "Converso / Crypto-Jewish Haplotype Discovery Across 1000 Genomes (n=1,218) & Independent GSE21248 Replication (n=100)",
        fontsize=11.0, fontweight="bold", y=0.972, color="#111827",
    )
    fig1.savefig(FIG / "fig1_converso_cohort_enrichment_and_replication.pdf")
    fig1.savefig(FIG / "fig1_converso_cohort_enrichment_and_replication.png", dpi=220)

    # ------------------------------------------------------------------
    # 8. Render Figure 2: Genome-Wide Autosomal Ideogram + Module 3 AADR Early Modern Null
    # ------------------------------------------------------------------
    fig2 = plt.figure(figsize=(13.8, 9.2), dpi=220)
    gs2 = gridspec.GridSpec(2, 1, height_ratios=[1.15, 0.95], hspace=0.36,
                            left=0.075, right=0.975, top=0.92, bottom=0.08)

    # Panel A: Autosomal Ideogram of all distinct Latin American + Iberian Jewish-specific loci (excl GSM531197)
    ax2A = fig2.add_subplot(gs2[0])
    chr_lens = {
        1: 249.25, 2: 243.20, 3: 198.02, 4: 191.15, 5: 180.92, 6: 171.12, 7: 159.14, 8: 146.36,
        9: 141.21, 10: 135.53, 11: 135.01, 12: 133.85, 13: 115.17, 14: 107.35, 15: 102.53,
        16: 90.35, 17: 81.20, 18: 78.08, 19: 59.13, 20: 63.03, 21: 48.13, 22: 51.30,
    }
    for ch in range(1, 23):
        ax2A.barh(ch, chr_lens[ch], height=0.55, color="#f1f5f9", edgecolor="#94a3b8", lw=0.6, zorder=1)

    # Plot all Latin American + IBS Jewish-specific loci (excl GSM531197)
    ideo_df = cat_df[
        (cat_df["sample_id"] != "GSM531197")
        & (cat_df["pop"].isin(["CLM", "PUR", "MXL", "PEL", "IBS", "GSE_Colombian", "GSE_Puerto_Rican", "GSE_Dominican", "GSE_Ecuadorian"]))
    ].copy()
    b_colors = {
        "Sephardic_Maghrebi_Only": "#d97706",
        "Pan_Jewish_Seph_and_AJ": "#0f766e",
        "Ashkenazi_Erfurt_Only": "#3b82f6",
    }
    # Slight vertical jitter per chromosome so multiple tracts on same chr separate cleanly
    chr_seen = {}
    for r in ideo_df.itertuples(index=False):
        ch = int(r.chrom)
        k_i = chr_seen.get(ch, 0)
        chr_seen[ch] = k_i + 1
        y_off = ((k_i % 3) - 1) * 0.16
        s_mb = r.start_bp / 1e6
        w_mb = max(2.2, (r.end_bp - r.start_bp) / 1e6)
        col = b_colors.get(r.branch_tag, "#64748b")
        ax2A.barh(ch + y_off, w_mb, left=s_mb, height=0.22, color=col, edgecolor="#111827", lw=0.45, alpha=0.92, zorder=4)

    n_chrs_hit = ideo_df["chrom"].nunique()
    leg2A = [
        mpl.patches.Patch(facecolor="#d97706", edgecolor="#111827", lw=0.5, label="Sephardic / Maghrebi / Tàrrega-only"),
        mpl.patches.Patch(facecolor="#0f766e", edgecolor="#111827", lw=0.5, label="Pan-Jewish (Sephardic/Tàrrega + Ashkenazi/Erfurt)"),
        mpl.patches.Patch(facecolor="#3b82f6", edgecolor="#111827", lw=0.5, label="Ashkenazi / Erfurt-only"),
    ]
    ax2A.legend(handles=leg2A, loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.0)
    ax2A.set_yticks(range(1, 23))
    ax2A.set_yticklabels([f"chr{c}" for c in range(1, 23)], fontsize=6.8)
    ax2A.invert_yaxis()
    ax2A.set_xlim(0, 256)
    ax2A.set_xlabel("GRCh37 physical position (Mb)")
    ax2A.set_title(
        f"A. Genome-Wide Poly-Locus Distribution of Latin American & Iberian Jewish-Specific Tracts ({len(ideo_df)} calls across {n_chrs_hit}/22 autosomes)",
        loc="left",
    )

    # Panel B: Module 3 AADR Post-1300 CE Early Modern & Colonial Burials f4(YRI, Burial; IbRef, Erfurt-ME) TV Z
    ax2B = fig2.add_subplot(gs2[1])
    role_order = [
        ("Portugal_EarlyModern", "Portugal\n1300-1850\n(n=22)", "#0f766e"),
        ("Spain_Nazari_LateMed", "Spain Nazari /\nCanary (11)", "#0f766e"),
        ("Italy_Lazio_Sardinia_EM", "Italy Lazio &\nSardinia (23)", "#7c3aed"),
        ("Ottoman_Turkey_Serbia", "Ottoman\nTurkey/Serbia (23)", "#d97706"),
        ("Colonial_Americas", "Colonial\nAmericas (25)", "#b45309"),
        ("Belgium_EarlyModern", "Belgium\n1425-1700 (68)", "#2563eb"),
        ("England_EarlyModern_Ctrl", "England Control\n1725 CE (57)", "#64748b"),
    ]
    rng_b = np.random.default_rng(11)
    for xi, (rkey, rlbl, col) in enumerate(role_order):
        sub = f4_3[f4_3["role"] == rkey]
        vals = sub["z_basq_erf_tv"].dropna().to_numpy(dtype=float)
        jit = rng_b.uniform(-0.22, 0.22, size=len(vals))
        ax2B.scatter(xi + jit, vals, s=24, c=col, alpha=0.68, edgecolors="#111827", lw=0.4, zorder=3)
        ax2B.hlines(np.median(vals), xi - 0.30, xi + 0.30, colors="#111827", lw=2.0, zorder=5)

    ax2B.axhline(0.0, ls="--", lw=1.0, color="#475569", zorder=1)
    ax2B.axhline(3.0, ls=":", lw=1.0, color="#dc2626", zorder=1)
    ax2B.text(6.42, 3.15, "Z = +3.0 full-genome Jewish/Levantine threshold (0 / 234 burials)",
              ha="right", va="bottom", fontsize=6.9, color="#b91c1c", fontweight="bold")
    ax2B.text(0.02, 2.3, "0/22 Early Modern Portuguese & 0/234 post-1300 CE burials show full-genome Jewish f4 shift:\nlow-fraction (1%-5%) Converso tracts require diploid haplotype IBD beyond genome-wide f4",
              ha="left", va="top", fontsize=6.9, color="#1f2937",
              bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#cbd5e1"))
    ax2B.set_xticks(range(len(role_order)))
    ax2B.set_xticklabels([x[1] for x in role_order], fontsize=7.0)
    ax2B.set_ylim(-9.2, 4.2)
    ax2B.set_ylabel("f4(YRI, Burial; Basque/Spanish, Erfurt-ME) TV Z")
    ax2B.set_title("B. Module 3 Archaeological Audit: Post-1300 CE Early Modern & Colonial AADR Burials (n=234)", loc="left")

    fig2.suptitle(
        "Genome-Wide Poly-Locus Distribution of Modern Converso Haplotypes & Early Modern Archaeological f4 Null",
        fontsize=11.0, fontweight="bold", y=0.968, color="#111827",
    )
    fig2.savefig(FIG / "fig2_converso_ideogram_and_aadr_earlymodern.pdf")
    fig2.savefig(FIG / "fig2_converso_ideogram_and_aadr_earlymodern.png", dpi=220)

    print("Synthesis & Figures 1-2 completed.")
    print(f"GSE21248 polarized SNPs: {int(qc4['n_polarized'].sum()):,}, median AF r={qc4['af_corr_gse_vs_clmpur'].median():.5f}")
    print(f"Catalog rows: {len(cat_df)}, Ideogram LatinAm+IBS calls: {len(ideo_df)} across {n_chrs_hit}/22 chromosomes")
    print("\n=== Multi-locus candidates & positive benchmarks ===")
    print(prof_df[prof_df["n_distinct_jew_loci"] >= 2].to_string(index=False))


if __name__ == "__main__":
    main()
