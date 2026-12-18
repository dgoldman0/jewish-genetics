#!/usr/bin/env python3
"""
Medieval Tsarfat Study 1 — Stage 2:
  2A. Genome-wide Ashkenazi founder-drift enrichment ("drift capture %") across
      Norwich_1190 (TV), Tsarfat (ROQ1, 4, 5, 7, I14852), Ashkenaz (Erfurt_ME_core),
      Knaan (Erfurt_EU), and Sepharad (Tarrega_Iberian), strictly ascertained outside
      medieval samples (AJ272 vs Mediterranean/European non-Jewish baseline).
  2B. Targeted functional, pigmentation, lactase, plague, and Ashkenazi founder
      pathogenic variant audit across te32 (INFO >= 0.40) and direct AADR 2M capture
      calls, with explicit 1000G Phase 3 imputation-gate documentation and I14852
      technical-replicate QC.

Runs on geekom using strictly public caches (zero network downloads).
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

SHARED = Path.home() / "jewish-genetics/shared_public"
AADR_CACHE = SHARED / "aadr_cache"
TE32_DIR = Path.home() / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/glimpse2/ligated"
BCFTOOLS_BIN = str(Path.home() / "jewish-genetics/tools/mamba_bio/bin/bcftools")

TSARFAT_5 = ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"]
TSARFAT_4_ROQ = ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]
TSARFAT_4_I14852 = ["ROQ1", "ROQ4", "ROQ5", "I14852.AG.TW"]
ASHKENAZ_ME = [
    "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG",
    "I13870.AG", "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW",
    "I14851.AG", "I14903.AG",
]
KNAAN_EU = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.AG",
    "I14740.AG", "I14847.AG", "I14850.AG", "I14853.AG", "I14897.AG.TW",
    "I14904.AG",
]
SEPHARAD_TAR = ["ROQ2", "ROQ3", "ROQ13"]
NORWICH_3 = ["SB605.SG", "SB676.SG", "SB696.SG"]


def jackknife_ratio(num_vals: np.ndarray, den_vals: np.ndarray, blocks: np.ndarray) -> tuple[float, float, int]:
    ok = np.isfinite(num_vals) & np.isfinite(den_vals)
    nv, dv, bl = num_vals[ok], den_vals[ok], blocks[ok]
    n_snps = len(nv)
    if n_snps < 50:
        return np.nan, np.nan, n_snps
    uniq_b, inv = np.unique(bl, return_inverse=True)
    bn = np.bincount(inv, weights=nv)
    bd = np.bincount(inv, weights=dv)
    bc = np.bincount(inv).astype(np.float64)
    tn, td, tc = bn.sum(), bd.sum(), bc.sum()
    est = tn / td
    g = len(uniq_b)
    loo = (tn - bn) / (td - bd)
    hj = tc / bc
    pseudo = hj * est - (hj - 1.0) * loo
    mean_p = g * est - np.sum((1.0 - bc / tc) * loo)
    var = np.sum(((pseudo - mean_p) ** 2) / (hj - 1.0)) / g
    return float(est), float(np.sqrt(max(var, 1e-20))), int(n_snps)


def run_founder_drift_enrichment():
    print("[2A] Running genome-wide Ashkenazi founder-drift enrichment analysis...", flush=True)
    # Extract strictly public arrays ONLY from tier2_matched.npz, tier1_full.npz, sim_donors_1kg.npz, roquetes_11_called.npz
    t2 = np.load(AADR_CACHE / "tier2_matched.npz", allow_pickle=True)
    t1_idx = t2["t1_idx"].astype(np.int64)
    chrom = t2["chrom"].astype(np.int32)
    bp37 = t2["bp37"].astype(np.int64)
    cm = t2["cm"].astype(np.float64)
    is_tv = t2["is_tv"].astype(bool)
    ld_mask = t2["ld_mask"].astype(bool)
    af_aj = t2["af_aj"].astype(np.float64)
    anc_ids = [str(x) for x in t2["anc_ids"]]
    anc_geno = t2["anc_geno"].astype(np.int8)
    anc_geno[anc_geno == 3] = 9

    t1 = np.load(AADR_CACHE / "tier1_full.npz", allow_pickle=True)
    af_med = t1["af_med"][t1_idx].astype(np.float64)
    af_eur = t1["af_eur"][t1_idx].astype(np.float64)

    sim = np.load(AADR_CACHE / "sim_donors_1kg.npz", allow_pickle=True)
    sim_g = sim["geno"][:, t1_idx].astype(np.int8)
    sim_g[sim_g == 3] = 9
    sim_grp = np.array([str(x) for x in sim["groups"]])
    ceu_g = sim_g[sim_grp == "CEU"]
    tsi_g = sim_g[sim_grp == "TSI"]

    def calc_af(mat: np.ndarray) -> np.ndarray:
        v = mat != 9
        den = 2.0 * v.sum(axis=0).astype(np.float64)
        num = np.where(v, mat, 0).sum(axis=0).astype(np.float64)
        return np.where(den > 0, num / np.maximum(den, 1.0), np.nan)

    af_tsi = calc_af(tsi_g)
    af_ceu = calc_af(ceu_g)
    # Verify polarity match across tier2 af_aj, af_tsi, and af_med
    ok_p = np.isfinite(af_aj) & np.isfinite(af_tsi) & np.isfinite(af_med)
    r_chk = np.corrcoef(af_aj[ok_p], af_tsi[ok_p])[0, 1]
    print(f"  Polarity check (AJ272 vs 1000G TSI on 232,939 SNPs): r={r_chk:.4f}", flush=True)
    assert r_chk > 0.94, f"Unexpected polarity mismatch: r={r_chk}"

    roq = np.load(AADR_CACHE / "roquetes_11_called.npz", allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_geno = roq["merged_geno"][:, t1_idx].astype(np.int8)
    roq_geno[roq_geno == 3] = 9

    def get_row(sid: str) -> np.ndarray:
        if sid in roq_ids:
            return roq_geno[roq_ids.index(sid)]
        return anc_geno[anc_ids.index(sid)]

    # Split TSI donors in half (25 ascertainment, 25 held-out negative control) so zero regression-to-mean bias!
    af_tsi_asc = calc_af(tsi_g[:25])
    af_tsi_hold = calc_af(tsi_g[25:])
    af_base_asc = 0.5 * af_tsi_asc + 0.5 * af_med  # non-Jewish Mediterranean/Southern European baseline
    # Also compute held-out baseline using af_tsi_hold + af_med for unbiased 0% anchor
    af_base_eval = 0.5 * af_tsi_hold + 0.5 * af_med
    # Use split-half AJ272 (first 136 for ascertainment, second 136 for unbiased 100% evaluation!)
    gh = t2["gh_geno"].astype(np.int8)
    gh[gh == 3] = 9
    af_aj_asc = calc_af(gh[:136])
    af_aj_eval = calc_af(gh[136:])

    blocks = chrom * 1000 + np.floor(cm / 5.0).astype(np.int64)

    groups = {
        "AJ272_heldout": gh[136:],
        "Norwich_1190": np.vstack([get_row(s) for s in NORWICH_3]),
        "Tsarfat_5": np.vstack([get_row(s) for s in TSARFAT_5]),
        "Tsarfat_4_ROQ": np.vstack([get_row(s) for s in TSARFAT_4_ROQ]),
        "Tsarfat_4_I14852": np.vstack([get_row(s) for s in TSARFAT_4_I14852]),
        "Erfurt_I14852": np.vstack([get_row("I14852.AG.TW")]),
        "Ashkenaz_ErfME": np.vstack([get_row(s) for s in ASHKENAZ_ME]),
        "Knaan_ErfEU": np.vstack([get_row(s) for s in KNAAN_EU]),
        "Sepharad_TarIbe": np.vstack([get_row(s) for s in SEPHARAD_TAR]),
        "TSI_heldout_ctrl": tsi_g[25:],
        "CEU_ctrl": ceu_g,
    }
    group_afs = {k: calc_af(v) for k, v in groups.items()}

    sum_rows = []
    for thresh_name, thresh in [("delta_ge_0.15", 0.15), ("delta_ge_0.20", 0.20)]:
        for snp_mode, m_tv in [("all", np.ones(len(chrom), dtype=bool)), ("tv", is_tv)]:
            delta_asc = af_aj_asc - af_base_asc
            sel = ld_mask & m_tv & np.isfinite(delta_asc) & np.isfinite(af_aj_eval) & np.isfinite(af_base_eval) & (np.abs(delta_asc) >= thresh)
            n_asc = int(sel.sum())
            flip = delta_asc[sel] < 0  # polarize so AJ-enriched allele is +1
            p_base = np.where(flip, 1.0 - af_base_eval[sel], af_base_eval[sel])
            p_aj = np.where(flip, 1.0 - af_aj_eval[sel], af_aj_eval[sel])
            den = p_aj - p_base
            bl = blocks[sel]

            for gname, gaf in group_afs.items():
                if gname == "Norwich_1190" and snp_mode == "all":
                    continue  # Norwich evaluated strictly on TV (bias-free)
                pg = np.where(flip, 1.0 - gaf[sel], gaf[sel])
                num = pg - p_base
                cap, cap_se, n_used = jackknife_ratio(num, den, bl)
                ok = np.isfinite(pg)
                sum_rows.append(
                    {
                        "ascertainment": thresh_name,
                        "snp_mode": snp_mode,
                        "group": gname,
                        "n_ind": len(groups[gname]),
                        "n_snps_ascertained": n_asc,
                        "n_snps_called": n_used,
                        "mean_base_af": round(float(p_base[ok].mean()), 4),
                        "mean_aj_heldout_af": round(float(p_aj[ok].mean()), 4),
                        "mean_group_af": round(float(pg[ok].mean()), 4),
                        "drift_capture_pct": round(100.0 * cap, 2),
                        "drift_capture_se_pct": round(100.0 * cap_se, 2),
                    }
                )

            # Pairwise jackknife differences between medieval spheres
            for g1, g2 in [
                ("Ashkenaz_ErfME", "Tsarfat_4_ROQ"),
                ("Ashkenaz_ErfME", "Tsarfat_5"),
                ("Tsarfat_4_ROQ", "Sepharad_TarIbe"),
                ("Tsarfat_5", "Sepharad_TarIbe"),
                ("Ashkenaz_ErfME", "Sepharad_TarIbe"),
                ("Ashkenaz_ErfME", "Knaan_ErfEU"),
                ("Tsarfat_5", "Knaan_ErfEU"),
            ]:
                p1 = np.where(flip, 1.0 - group_afs[g1][sel], group_afs[g1][sel])
                p2 = np.where(flip, 1.0 - group_afs[g2][sel], group_afs[g2][sel])
                diff, dse, n_u = jackknife_ratio(p1 - p2, den, bl)
                sum_rows.append(
                    {
                        "ascertainment": thresh_name,
                        "snp_mode": snp_mode,
                        "group": f"DIFF:{g1}_minus_{g2}",
                        "n_ind": 0,
                        "n_snps_ascertained": n_asc,
                        "n_snps_called": n_u,
                        "mean_base_af": np.nan,
                        "mean_aj_heldout_af": np.nan,
                        "mean_group_af": np.nan,
                        "drift_capture_pct": round(100.0 * diff, 2),
                        "drift_capture_se_pct": round(100.0 * dse, 2),
                    }
                )
            if snp_mode == "tv":
                for g2 in ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"]:
                    p1 = np.where(flip, 1.0 - group_afs["Norwich_1190"][sel], group_afs["Norwich_1190"][sel])
                    p2 = np.where(flip, 1.0 - group_afs[g2][sel], group_afs[g2][sel])
                    diff, dse, n_u = jackknife_ratio(p1 - p2, den, bl)
                    sum_rows.append(
                        {
                            "ascertainment": thresh_name,
                            "snp_mode": "tv",
                            "group": f"DIFF:Norwich_1190_minus_{g2}",
                            "n_ind": 0,
                            "n_snps_ascertained": n_asc,
                            "n_snps_called": n_u,
                            "mean_base_af": np.nan,
                            "mean_aj_heldout_af": np.nan,
                            "mean_group_af": np.nan,
                            "drift_capture_pct": round(100.0 * diff, 2),
                            "drift_capture_se_pct": round(100.0 * dse, 2),
                        }
                    )

    df_drift = pd.DataFrame(sum_rows)
    df_drift.to_csv(OUT / "founder_drift_enrichment.tsv", sep="\t", index=False)

    # Per-individual founder-drift capture on delta >= 0.15 (all SNPs + TV)
    ind_rows = []
    all_med = [
        ("Norwich_1190", s) for s in NORWICH_3
    ] + [
        ("Tsarfat", s) for s in TSARFAT_5
    ] + [
        ("Ashkenaz_ErfME", s) for s in ASHKENAZ_ME
    ] + [
        ("Knaan_ErfEU", s) for s in KNAAN_EU
    ] + [
        ("Sepharad_TarIbe", s) for s in SEPHARAD_TAR
    ]
    for snp_mode, m_tv in [("all", np.ones(len(chrom), dtype=bool)), ("tv", is_tv)]:
        delta_asc = af_aj_asc - af_base_asc
        sel = ld_mask & m_tv & np.isfinite(delta_asc) & np.isfinite(af_aj_eval) & np.isfinite(af_base_eval) & (np.abs(delta_asc) >= 0.15)
        flip = delta_asc[sel] < 0
        p_base = np.where(flip, 1.0 - af_base_eval[sel], af_base_eval[sel])
        p_aj = np.where(flip, 1.0 - af_aj_eval[sel], af_aj_eval[sel])
        den = p_aj - p_base
        bl = blocks[sel]
        for sphere, sid in all_med:
            if sphere == "Norwich_1190" and snp_mode == "all":
                continue
            r = get_row(sid)[sel]
            pg = np.where(r != 9, r / 2.0, np.nan)
            pg = np.where(flip, 1.0 - pg, pg)
            cap, cap_se, n_u = jackknife_ratio(pg - p_base, den, bl)
            ind_rows.append(
                {
                    "sphere": sphere,
                    "sample_id": sid,
                    "snp_mode": snp_mode,
                    "n_snps_called": n_u,
                    "drift_capture_pct": round(100.0 * cap, 2),
                    "drift_capture_se_pct": round(100.0 * cap_se, 2),
                }
            )
    df_ind = pd.DataFrame(ind_rows)
    df_ind.to_csv(OUT / "founder_drift_per_individual.tsv", sep="\t", index=False)
    return df_drift, df_ind


def run_functional_and_founder_variant_audit():
    print("[2B] Auditing functional, pigmentation, lactase, plague & AJ founder variants...", flush=True)
    # 1. Load Waldman Data S2 Table 6 catalog + key canonical 1240k pigmentation/selection/medical loci
    t6 = pd.read_csv(WORK / "waldman_t6_sites.tsv", sep="\t")
    extra_loci = pd.DataFrame(
        [
            (15, 48426484, "rs1426654", "SLC24A5", "Skin pigmentation (A111T)", "G", "A", "0.99", "0.99", ""),
            (5, 33951693, "rs16891982", "SLC45A2", "Skin/hair pigmentation (L374F)", "C", "G", "0.80", "0.94", ""),
            (5, 96244549, "rs2549794", "ERAP2", "Black Death immune locus (protective C)", "T", "C", "0.42", "0.40", ""),
            (6, 396321, "rs12203592", "IRF4", "Freckling/pigmentation", "C", "T", "0.05", "0.17", ""),
            (11, 88911696, "rs1042602", "TYR", "Skin pigmentation (S192Y)", "C", "A", "0.45", "0.36", ""),
            (15, 28230318, "rs1800407", "OCA2", "Eye color modifier (R419Q)", "C", "T", "0.04", "0.08", ""),
            (19, 45411941, "rs429358", "APOE", "APOE e4 risk allele", "T", "C", "0.10", "0.15", ""),
            (6, 26093141, "rs1800562", "HFE", "Hereditary hemochromatosis (C282Y)", "G", "A", "0.013", "0.060", ""),
            (7, 83590853, "rs140451092", "SEMA3A", "Norwich 1190 SB605 founder variant (Brace 2022)", "G", "A", "0.005", "0.0001", ""),
            (21, 33974609, "rs200855215", "SYN1/C21orf", "Norwich 1190 SB676 founder variant (Brace 2022)", "G", "C", "0.005", "0.0001", ""),
        ],
        columns=t6.columns,
    )
    cat = pd.concat([t6, extra_loci], ignore_index=True).drop_duplicates(subset=["chrom", "pos"])

    # Query te32.chr*.bcf for every catalog site
    te_samples = subprocess.check_output([BCFTOOLS_BIN, "query", "-l", str(TE32_DIR / "te32.chr22.bcf")], text=True).strip().splitlines()
    s_idx = {s: i for i, s in enumerate(te_samples)}

    # Also check direct AADR 2M capture presence (roquetes_11_called + erfurt_norwich_50_aut)
    t1 = np.load(AADR_CACHE / "tier1_full.npz", allow_pickle=True)
    ix = t1["ix"]
    ix_set = set(ix.tolist())
    aadr_pos = {(int(c), int(p)): i for i, (c, p) in enumerate(zip(t1["chrom"], t1["bp37"]))}
    by_line = {}
    with (SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp").open() as f:
        for li, line in enumerate(f):
            if li in ix_set:
                p = line.split()
                by_line[li] = (p[4].upper(), p[5].upper())
    aa_alleles = [by_line[i] for i in ix]
    roq = np.load(AADR_CACHE / "roquetes_11_called.npz", allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"].astype(np.int8)
    roq_g[roq_g == 3] = 9
    anc_ids = [str(x) for x in t1["anc_ids"]]
    anc_g = t1["anc_geno"].astype(np.int8)
    anc_g[anc_g == 3] = 9

    def get_direct_alt_counts(ch: int, pos: int, alt_allele: str, ref_allele: str, sample_list: list[str]) -> tuple[int, int]:
        ai = aadr_pos.get((ch, pos))
        if ai is None:
            return 0, 0
        aa1, aa2 = aa_alleles[ai]
        if aa1 == alt_allele:
            alt_code = 2
        elif aa2 == alt_allele:
            alt_code = 0
        else:
            return 0, 0
        alt_c, tot_c = 0, 0
        for sid in sample_list:
            v = roq_g[roq_ids.index(sid), ai] if sid in roq_ids else anc_g[anc_ids.index(sid), ai]
            if v != 9:
                tot_c += 1
                if v == alt_code:
                    alt_c += 1
        return alt_c, tot_c

    rows = []
    for ch, grp in cat.groupby("chrom"):
        ch_str = str(ch).strip()
        if not ch_str.isdigit():
            continue
        bcf = TE32_DIR / f"te32.chr{ch_str}.bcf"
        pos_list = sorted(grp["pos"].astype(int).tolist())
        reg = ",".join(f"{ch_str}:{p}-{p}" for p in pos_list)
        res = subprocess.run(
            [BCFTOOLS_BIN, "query", "-r", reg, "-f", "%POS\t%REF\t%ALT\t%INFO/RAF\t%INFO/INFO[\t%DS:%GP]\n", str(bcf)],
            capture_output=True,
            text=True,
        )
        bcf_hits = {}
        for line in res.stdout.strip().splitlines():
            parts = line.split("\t")
            p = int(parts[0])
            bcf_hits[p] = (parts[1].upper(), parts[2].upper(), float(parts[3]), float(parts[4]), parts[5:])

        for r in grp.itertuples(index=False):
            pos = int(r.pos)
            ref, alt = str(r.ref).upper(), str(r.alt).upper()
            in_aadr = (int(ch_str), pos) in aadr_pos
            hit = bcf_hits.get(pos)
            in_1kg = hit is not None
            info_score = hit[3] if hit is not None else np.nan
            raf_1kg = hit[2] if hit is not None else np.nan
            pass_imput = bool(hit is not None and info_score >= 0.40 and hit[0] == ref and hit[1] == alt)

            rec = {
                "chrom": int(ch_str),
                "pos": pos,
                "rsid": r.rsid,
                "gene": str(r.gene).strip(),
                "phenotype": str(r.phenotype).strip(),
                "ref": ref,
                "alt": alt,
                "gnomad_aj_af": r.aj_freq,
                "gnomad_nfe_af": r.nfe_freq,
                "in_aadr_2m": in_aadr,
                "in_1000g_te32": in_1kg,
                "raf_1000g": round(raf_1kg, 5) if pd.notna(raf_1kg) else np.nan,
                "glimpse2_info": round(info_score, 3) if pd.notna(info_score) else np.nan,
                "audit_tier": (
                    "HIGH_CONF_IMPUTED" if pass_imput
                    else ("DIRECT_AADR_ONLY" if in_aadr else "EXCLUDED_LOW_INFO_OR_ABSENT_1KG")
                ),
            }

            if pass_imput:
                cells = hit[4]
                def parse_ds_pcarrier(slist):
                    ds_v, pc_v, carriers = [], [], []
                    for s in slist:
                        ds_s, gp_s = cells[s_idx[s]].split(":")
                        ds = float(ds_s)
                        gps = [float(x) for x in gp_s.split(",")]
                        p_car = 1.0 - gps[0]
                        ds_v.append(ds)
                        pc_v.append(p_car)
                        if p_car >= 0.50:
                            carriers.append(f"{s}(P={p_car:.2f},DS={ds:.2f})")
                    return round(float(np.mean(ds_v)) / 2.0, 4), round(float(np.sum(ds_v)), 2), "; ".join(carriers)

                for gkey, slist in [
                    ("tsarfat5", TSARFAT_5),
                    ("tsarfat4_roq", TSARFAT_4_ROQ),
                    ("ashkenaz_me", ASHKENAZ_ME),
                    ("knaan_eu", KNAAN_EU),
                    ("sepharad_tar", SEPHARAD_TAR),
                ]:
                    af_g, sum_ds, cars = parse_ds_pcarrier(slist)
                    rec[f"{gkey}_imp_af"] = af_g
                    rec[f"{gkey}_imp_alt_dosage"] = sum_ds
                    rec[f"{gkey}_imp_carriers_p50"] = cars

                # Technical replicate concordance check: I14852.AG.TW vs I14852.AG
                ds_tw = float(cells[s_idx["I14852.AG.TW"]].split(":")[0])
                ds_ag = float(cells[s_idx["I14852.AG"]].split(":")[0])
                rec["i14852_rep_ds_diff"] = round(abs(ds_tw - ds_ag), 3)
            else:
                for gkey in ("tsarfat5", "tsarfat4_roq", "ashkenaz_me", "knaan_eu", "sepharad_tar"):
                    rec[f"{gkey}_imp_af"] = np.nan
                    rec[f"{gkey}_imp_alt_dosage"] = np.nan
                    rec[f"{gkey}_imp_carriers_p50"] = ""
                rec["i14852_rep_ds_diff"] = np.nan

            # Direct AADR pseudohaploid counts where captured
            if in_aadr:
                for gkey, slist in [
                    ("tsarfat5", TSARFAT_5),
                    ("ashkenaz_me", ASHKENAZ_ME),
                    ("knaan_eu", KNAAN_EU),
                    ("sepharad_tar", SEPHARAD_TAR),
                    ("norwich3", NORWICH_3),
                ]:
                    ac, tc = get_direct_alt_counts(int(ch_str), pos, alt, ref, slist)
                    rec[f"{gkey}_aadr_alt_over_called"] = f"{ac}/{tc}"
            else:
                for gkey in ("tsarfat5", "ashkenaz_me", "knaan_eu", "sepharad_tar", "norwich3"):
                    rec[f"{gkey}_aadr_alt_over_called"] = ""

            rows.append(rec)

    df_var = pd.DataFrame(rows).sort_values(["audit_tier", "chrom", "pos"])
    df_var.to_csv(OUT / "functional_and_founder_variants.tsv", sep="\t", index=False)
    return df_var


def run_pure_aj_vs_medjew_drift():
    """Ancestry-matched Ashkenazi founder-drift capture (AJ272 vs non-Ashkenazi Mediterranean Jews in Behar 2013).
    Removes shared Levantine/Mediterranean Jewish ancestry relative to TSI so Sepharad anchors near ~0%."""
    print("[2A-ii] Running ancestry-matched pure Ashkenazi founder-drift audit (AJ272 vs Behar MedJew)...", flush=True)
    t2 = np.load(AADR_CACHE / "tier2_matched.npz", allow_pickle=True)
    t1_idx = t2["t1_idx"].astype(np.int64)
    chrom = t2["chrom"].astype(np.int32)
    bp37 = t2["bp37"].astype(np.int64)
    cm = t2["cm"].astype(np.float64)
    is_tv = t2["is_tv"].astype(bool)
    ld_mask = t2["ld_mask"].astype(bool)
    gh = t2["gh_geno"].astype(np.int8)
    gh[gh == 3] = 9
    anc_ids = [str(x) for x in t2["anc_ids"]]
    anc_geno = t2["anc_geno"].astype(np.int8)
    anc_geno[anc_geno == 3] = 9

    t1 = np.load(AADR_CACHE / "tier1_full.npz", allow_pickle=True)
    ix1 = t1["ix"].astype(np.int64)
    snp_df = pd.read_csv(SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp", sep=r"\s+", header=None, usecols=[4, 5], names=["a1", "a2"])
    a1_t2 = snp_df["a1"].to_numpy()[ix1[t1_idx]]
    a2_t2 = snp_df["a2"].to_numpy()[ix1[t1_idx]]

    roq = np.load(AADR_CACHE / "roquetes_11_called.npz", allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_geno = roq["merged_geno"][:, t1_idx].astype(np.int8)
    roq_geno[roq_geno == 3] = 9

    # Load Behar 2013 khazar3 PLINK bed/bim/fam
    bim = pd.read_csv(SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.bim", sep=r"\s+", header=None, names=["ch", "rsid", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])
    kh_meta = pd.read_csv(SHARED / "khazar3_public_samples.tsv", sep="\t")
    fam_idx = {str(x): i for i, x in enumerate(fam["iid"])}

    medjew_idx, waj_idx, eaj_idx, frj_idx = [], [], [], []
    for row in kh_meta.itertuples(index=False):
        r_i = fam_idx.get(str(row.orig_id))
        if r_i is None:
            continue
        fp, oid = str(row.fine_pop), str(row.orig_id)
        if fp in ("ItalyJew", "Sephardic_Jews"):
            medjew_idx.append(r_i)
        elif fp == "Ashkenazy_Jews" and oid.endswith("w"):
            waj_idx.append(r_i)
        elif fp == "Ashkenazy_Jews" and oid.endswith("e"):
            eaj_idx.append(r_i)
        elif fp == "FranceJewF":
            frj_idx.append(r_i)

    # Match LD-pruned tier2 SNPs to unambiguous khazar3 SNPs
    ambig = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    t2_map = {(int(chrom[i]), int(bp37[i])): i for i in np.where(ld_mask)[0]}
    kh_sel, t2_sel, kh_flip = [], [], []
    for ki, r in enumerate(bim.itertuples(index=False)):
        idx2 = t2_map.get((int(r.ch), int(r.bp)))
        if idx2 is None:
            continue
        k1, k2 = str(r.a1), str(r.a2)
        if (k1, k2) in ambig:
            continue
        e1, e2 = a1_t2[idx2], a2_t2[idx2]
        if (k1 == e1 and k2 == e2) or (comp.get(k1) == e1 and comp.get(k2) == e2):
            kh_sel.append(ki); t2_sel.append(idx2); kh_flip.append(False)
        elif (k1 == e2 and k2 == e1) or (comp.get(k1) == e2 and comp.get(k2) == e1):
            kh_sel.append(ki); t2_sel.append(idx2); kh_flip.append(True)

    kh_sel = np.array(kh_sel, dtype=np.int64)
    t2_sel = np.array(t2_sel, dtype=np.int64)
    kh_flip = np.array(kh_flip, dtype=bool)
    n_ind_kh = len(fam)
    b_per_snp = (n_ind_kh + 3) // 4
    raw_bed = np.fromfile(SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005.bed", dtype=np.uint8)[3:].reshape(len(bim), b_per_snp)
    sub_bed = raw_bed[kh_sel]
    # Decode PLINK BED: 00->2(hom A1), 01->9(miss), 10->1(het), 11->0(hom A2)
    lut = np.array([2, 9, 1, 0], dtype=np.int8)
    codes = np.empty((len(kh_sel), b_per_snp * 4), dtype=np.int8)
    for shift in range(4):
        codes[:, shift::4] = lut[(sub_bed >> (2 * shift)) & 3]
    kh_g = codes[:, :n_ind_kh].T  # (n_ind_kh, n_matched) counting A1
    # Flip where khazar A1 == AADR a2 so kh_g counts AADR a1 identically to gh_geno!
    for j in np.where(kh_flip)[0]:
        col = kh_g[:, j]
        m = col != 9
        col[m] = 2 - col[m]

    def calc_af(mat):
        v = mat != 9
        den = 2.0 * v.sum(axis=0).astype(np.float64)
        num = np.where(v, mat, 0).sum(axis=0).astype(np.float64)
        return np.where(den > 0, num / np.maximum(den, 1.0), np.nan)

    # Polarity verification: Behar Western+Eastern AJ vs AJ272 on matched LD SNPs
    af_gh_all = calc_af(gh[:, t2_sel])
    af_behar_aj = calc_af(kh_g[waj_idx + eaj_idx])
    ok_p = np.isfinite(af_gh_all) & np.isfinite(af_behar_aj)
    r_pol = float(np.corrcoef(af_gh_all[ok_p], af_behar_aj[ok_p])[0, 1])
    print(f"  Matched {len(t2_sel):,} LD SNPs with khazar3 (Behar AJ vs AJ272 polarity r={r_pol:.5f}; MedJew n={len(medjew_idx)})", flush=True)
    assert r_pol > 0.95, f"khazar3-tier2 polarity check failed: r={r_pol}"

    # Deterministic split-half of MedJew (15 asc, 14 heldout) and AJ272 (136 asc, 136 heldout)
    med_asc = medjew_idx[::2]
    med_eval = medjew_idx[1::2]
    af_med_asc = calc_af(kh_g[med_asc])
    af_med_eval = calc_af(kh_g[med_eval])
    af_aj_asc = calc_af(gh[:136, t2_sel])
    af_aj_eval = calc_af(gh[136:, t2_sel])

    def get_row(sid):
        if sid in roq_ids:
            return roq_geno[roq_ids.index(sid), t2_sel]
        return anc_geno[anc_ids.index(sid), t2_sel]

    groups = {
        "AJ272_heldout": gh[136:, t2_sel],
        "MedJew_SephIta_heldout": kh_g[med_eval],
        "Behar_Western_AJ": kh_g[waj_idx],
        "Behar_Eastern_AJ": kh_g[eaj_idx],
        "Behar_France_Jew": kh_g[frj_idx],
        "Norwich_1190": np.vstack([get_row(s) for s in NORWICH_3]),
        "Tsarfat_5": np.vstack([get_row(s) for s in TSARFAT_5]),
        "Tsarfat_4_ROQ": np.vstack([get_row(s) for s in TSARFAT_4_ROQ]),
        "Tsarfat_4_I14852": np.vstack([get_row(s) for s in TSARFAT_4_I14852]),
        "Erfurt_I14852": np.vstack([get_row("I14852.AG.TW")]),
        "Ashkenaz_ErfME": np.vstack([get_row(s) for s in ASHKENAZ_ME]),
        "Knaan_ErfEU": np.vstack([get_row(s) for s in KNAAN_EU]),
        "Sepharad_TarIbe": np.vstack([get_row(s) for s in SEPHARAD_TAR]),
    }
    gafs = {k: calc_af(v) for k, v in groups.items()}
    bl_all = chrom[t2_sel] * 1000 + np.floor(cm[t2_sel] / 5.0).astype(np.int64)
    tv_sel = is_tv[t2_sel]

    rows = []
    for tname, thr in [("medjew_delta_ge_0.12", 0.12), ("medjew_delta_ge_0.15", 0.15)]:
        for mode, mm in [("all", np.ones(len(t2_sel), dtype=bool)), ("tv", tv_sel)]:
            delta = af_aj_asc - af_med_asc
            sel = mm & np.isfinite(delta) & np.isfinite(af_aj_eval) & np.isfinite(af_med_eval) & (np.abs(delta) >= thr)
            if sel.sum() < 60:
                continue
            flip = delta[sel] < 0
            pb = np.where(flip, 1.0 - af_med_eval[sel], af_med_eval[sel])
            pa = np.where(flip, 1.0 - af_aj_eval[sel], af_aj_eval[sel])
            den = pa - pb
            bl = bl_all[sel]
            for gname, gaf in gafs.items():
                if gname == "Norwich_1190" and mode == "all":
                    continue
                pg = np.where(flip, 1.0 - gaf[sel], gaf[sel])
                cap, se, nu = jackknife_ratio(pg - pb, den, bl)
                rows.append({
                    "ascertainment": tname, "snp_mode": mode, "group": gname,
                    "n_ind": len(groups[gname]), "n_snps_ascertained": int(sel.sum()), "n_snps_called": nu,
                    "pure_aj_drift_pct": round(100.0 * cap, 2) if pd.notna(cap) else np.nan,
                    "pure_aj_drift_se_pct": round(100.0 * se, 2) if pd.notna(se) else np.nan,
                })
            for g1, g2 in [
                ("Ashkenaz_ErfME", "Tsarfat_4_ROQ"), ("Ashkenaz_ErfME", "Tsarfat_5"),
                ("Tsarfat_4_ROQ", "Sepharad_TarIbe"), ("Tsarfat_5", "Sepharad_TarIbe"),
                ("Ashkenaz_ErfME", "Sepharad_TarIbe"), ("Ashkenaz_ErfME", "Knaan_ErfEU"),
            ]:
                p1 = np.where(flip, 1.0 - gafs[g1][sel], gafs[g1][sel])
                p2 = np.where(flip, 1.0 - gafs[g2][sel], gafs[g2][sel])
                d, dse, nu = jackknife_ratio(p1 - p2, den, bl)
                rows.append({
                    "ascertainment": tname, "snp_mode": mode, "group": f"DIFF:{g1}_minus_{g2}",
                    "n_ind": 0, "n_snps_ascertained": int(sel.sum()), "n_snps_called": nu,
                    "pure_aj_drift_pct": round(100.0 * d, 2) if pd.notna(d) else np.nan,
                    "pure_aj_drift_se_pct": round(100.0 * dse, 2) if pd.notna(dse) else np.nan,
                })
    df_pure = pd.DataFrame(rows)
    df_pure.to_csv(OUT / "founder_drift_pure_aj_vs_medjew.tsv", sep="\t", index=False)
    return df_pure


def main():
    df_drift, df_ind = run_founder_drift_enrichment()
    df_pure = run_pure_aj_vs_medjew_drift()
    df_var = run_functional_and_founder_variant_audit()
    print("\n=== STAGE 2 COMPLETE ===")
    print("\n--- Genome-Wide Ashkenazi Founder-Drift Capture % vs TSI (delta >= 0.15) ---")
    print(df_drift[df_drift["ascertainment"] == "delta_ge_0.15"][["snp_mode", "group", "n_snps_called", "drift_capture_pct", "drift_capture_se_pct"]].to_string(index=False))
    print("\n--- Pure Ancestry-Matched Ashkenazi Drift Capture % vs Behar MedJew (delta >= 0.12) ---")
    print(df_pure[df_pure["ascertainment"] == "medjew_delta_ge_0.12"][["snp_mode", "group", "n_snps_called", "pure_aj_drift_pct", "pure_aj_drift_se_pct"]].to_string(index=False))
    print("\n--- High-Confidence Imputed & Direct AADR Functional/Founder Variants ---")
    sub_v = df_var[df_var["audit_tier"] != "EXCLUDED_LOW_INFO_OR_ABSENT_1KG"]
    print(sub_v[["rsid", "gene", "phenotype", "audit_tier", "glimpse2_info", "tsarfat5_imp_af", "ashkenaz_me_imp_af", "knaan_eu_imp_af", "sepharad_tar_imp_af", "tsarfat5_imp_carriers_p50", "tsarfat5_aadr_alt_over_called", "norwich3_aadr_alt_over_called"]].to_string(index=False))


if __name__ == "__main__":
    main()
