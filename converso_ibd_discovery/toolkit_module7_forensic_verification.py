#!/usr/bin/env python3
"""Retrospective checks of the archaeological and modern triples.

The archaeological check uses the toolkit's per-interval results. The modern
check compares a limited set of inheritance models using diploid genotypes
and observed ancient alleles, then samples single modern alleles for a
separate toolkit check. These comparisons have no calibrated error rate.
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HOME = Path.home()
BASE = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work"
TOOLKIT_ROOT = BASE / "toolkit_ro"
sys.path.insert(0, str(TOOLKIT_ROOT))

from genetic_kinship import copies as gk_copies  # noqa: E402

WORK = BASE / "toolkit_forensic"
WORK.mkdir(parents=True, exist_ok=True)

AK_DIR = BASE / "toolkit_post1300" / "ak_panel"
POST_TRIPLE_TSV = BASE / "toolkit_post1300" / "post1300_jewish_loci_triple_audit.tsv"
MOD6_TRIPLES_TSV = BASE / "toolkit_modern_copies" / "dual_carrier_1000g_jewish_jsonl_triples.tsv"
SNP_GRID_NPZ = Path(os.environ["AADR_PUBLIC_GRID_NPZ"])
KG_DIR = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"
TE32_H5_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
KHAZAR_PREFIX = HOME / "jewish-genetics" / "shared_public" / "khazar3_1-22_maf0.01mind0.035geno0.005"
KHAZAR_META = HOME / "jewish-genetics" / "shared_public" / "khazar3_public_samples.tsv"

TARGET_POPS = {"CLM", "PUR", "MXL", "PEL", "IBS", "TSI"}
CTRL_POPS = {"CEU", "GBR", "FIN", "ACB", "ASW", "CHB", "YRI"}
KEEP_POPS = TARGET_POPS | CTRL_POPS
EUR_POPS = {"CEU", "GBR", "FIN", "IBS", "TSI"}

MASK_REGIONS = [
    (1, 121.5, 142.5), (2, 90.5, 96.8), (3, 87.9, 93.9), (4, 48.2, 52.7),
    (5, 46.1, 50.7), (6, 25.0, 35.0), (6, 58.5, 63.8), (7, 58.0, 61.7),
    (8, 7.0, 12.0), (8, 43.1, 48.1), (9, 47.3, 66.0), (10, 38.0, 42.3),
    (11, 51.6, 55.7), (12, 33.3, 38.2), (13, 16.0, 19.0), (14, 16.0, 19.0),
    (15, 17.0, 20.0), (16, 35.3, 46.4), (17, 22.2, 25.3), (18, 15.4, 18.5),
    (19, 24.4, 28.6), (20, 26.3, 29.4), (21, 10.9, 14.3), (22, 13.0, 16.0),
]


def is_masked_mb(ch: int, s_mb: float, e_mb: float) -> bool:
    for c, lo, hi in MASK_REGIONS:
        if ch == c and e_mb > lo and s_mb < hi:
            return True
    return False


def unpack_2bit(packed: np.ndarray, n_snp: int) -> np.ndarray:
    n_ind = packed.shape[0]
    out = np.empty((n_ind, packed.shape[1] * 4), dtype=np.uint8)
    out[:, 0::4] = (packed >> 6) & 3
    out[:, 1::4] = (packed >> 4) & 3
    out[:, 2::4] = (packed >> 2) & 3
    out[:, 3::4] = packed & 3
    return out[:, :n_snp]


def extract_gk_triple(res_gk: dict) -> dict:
    """Parse res_gk['checks'][0] cleanly for comparison == 'triple'."""
    checks = res_gk["checks"][0]
    out = {}
    for mk in ("ts", "tv"):
        c0 = [r for r in checks if r["comparison"] == "triple" and r["markers"] == mk and r["omit"] == 0]
        co = [r for r in checks if r["comparison"] == "triple" and r["markers"] == mk and r["omit"] in (1, 2, 3, 4)]
        if c0 and c0[0]["difference"] != "NA":
            out[f"{mk}_obs"] = int(c0[0]["observed"])
            out[f"{mk}_shared_llr"] = float(c0[0]["shared_log_ratio"])
            out[f"{mk}_diff"] = float(c0[0]["difference"])
            out[f"{mk}_alt"] = str(c0[0]["alternative"])
            omit_vals = [float(x["difference"]) for x in co if x["difference"] != "NA"]
            out[f"{mk}_min_omit_diff"] = min(omit_vals) if len(omit_vals) == 4 else np.nan
            out[f"{mk}_n_omit_pos"] = sum(v > 0 for v in omit_vals)
        else:
            out[f"{mk}_obs"] = int(c0[0]["observed"]) if c0 else 0
            out[f"{mk}_shared_llr"] = np.nan
            out[f"{mk}_diff"] = np.nan
            out[f"{mk}_alt"] = ""
            out[f"{mk}_min_omit_diff"] = np.nan
            out[f"{mk}_n_omit_pos"] = 0
    ts_d = out["ts_diff"]
    tv_d = out["tv_diff"]
    out["comb_diff"] = (ts_d if np.isfinite(ts_d) else 0.0) + (tv_d if np.isfinite(tv_d) else 0.0)
    return out


def score_hybrid_dip_raw_pseudo(g_m: np.ndarray, a_raw: np.ndarray, b_raw: np.ndarray, p_alt: np.ndarray, eps: float = 0.005) -> dict:
    """
    Exact 3-person hybrid likelihood with ZERO imputation:
      - M is diploid WGS genotype g_m in {0, 1, 2}
      - A is raw un-imputed pseudo-haploid call a_raw in {0, 1}
      - B is raw un-imputed pseudo-haploid call b_raw in {0, 1}
    Competing models:
      H_1copy:  One shared allele h in {0,1} carried by M, A, and B.
      H_2copyA: A has (h1, h2); M shares h1 with A; B shares h2 with A.
      H_2copyB: B has (h1, h2); M shares h1 with B; A shares h2 with B.
      H_sep:    A and B share h2; M is independent of (A, B).
    """
    S = len(g_m)
    if S == 0:
        return {"n": 0, "llr_1v2": np.nan, "llr_1vs": np.nan}
    p = np.clip(p_alt.astype(np.float64), 0.005, 0.995)
    q = 1.0 - p
    e = eps
    E_dip = np.array([
        [(1 - e) ** 2, 2 * e * (1 - e), e ** 2],
        [e * (1 - e), (1 - e) ** 2 + e ** 2, e * (1 - e)],
        [e ** 2, 2 * e * (1 - e), (1 - e) ** 2],
    ], dtype=np.float64)
    # P(obs_M | true_g_M in {0,1,2}): (S, 3)
    pm_g = E_dip[:, g_m].T
    # P(obs_M | carries IBD allele h): sum_u pi(u) P(obs_M | true_g = h + u)
    pm_h0 = q * pm_g[:, 0] + p * pm_g[:, 1]
    pm_h1 = q * pm_g[:, 1] + p * pm_g[:, 2]
    pm_ind = q * q * pm_g[:, 0] + 2 * p * q * pm_g[:, 1] + p * p * pm_g[:, 2]

    # For raw pseudo-haploid X (obs x in {0, 1}), given true genotype g in {0, 1, 2}:
    # g=0 -> allele 0 (obs x=0 with 1-e, x=1 with e)
    # g=1 -> 50/50 -> obs x=0 with 0.5, x=1 with 0.5
    # g=2 -> allele 1 (obs x=0 with e, x=1 with 1-e)
    def px_from_raw(x_raw):
        px_g0 = np.where(x_raw == 0, 1.0 - e, e)
        px_g1 = np.full(S, 0.5, dtype=np.float64)
        px_g2 = np.where(x_raw == 1, 1.0 - e, e)
        px_h0 = q * px_g0 + p * px_g1
        px_h1 = q * px_g1 + p * px_g2
        return px_g0, px_g1, px_g2, px_h0, px_h1

    pa_g0, pa_g1, pa_g2, pa_h0, pa_h1 = px_from_raw(a_raw)
    pb_g0, pb_g1, pb_g2, pb_h0, pb_h1 = px_from_raw(b_raw)

    L_1 = q * pm_h0 * pa_h0 * pb_h0 + p * pm_h1 * pa_h1 * pb_h1
    L_2A = (
        q * q * pa_g0 * pm_h0 * pb_h0
        + q * p * pa_g1 * pm_h0 * pb_h1
        + p * q * pa_g1 * pm_h1 * pb_h0
        + p * p * pa_g2 * pm_h1 * pb_h1
    )
    L_2B = (
        q * q * pb_g0 * pm_h0 * pa_h0
        + q * p * pb_g1 * pm_h0 * pa_h1
        + p * q * pb_g1 * pm_h1 * pa_h0
        + p * p * pb_g2 * pm_h1 * pa_h1
    )
    L_sep = pm_ind * (q * pa_h0 * pb_h0 + p * pa_h1 * pb_h1)

    ll1 = float(np.sum(np.log(np.maximum(L_1, 1e-300))))
    ll2a = float(np.sum(np.log(np.maximum(L_2A, 1e-300))))
    ll2b = float(np.sum(np.log(np.maximum(L_2B, 1e-300))))
    lls = float(np.sum(np.log(np.maximum(L_sep, 1e-300))))
    return {
        "n": int(S),
        "llr_1v2": round(ll1 - max(ll2a, ll2b), 3),
        "llr_1vs": round(ll1 - lls, 3),
    }


def read_plink_bed_snps(bed_path: Path, n_ind: int, snp_indices: np.ndarray) -> np.ndarray:
    """Read specific SNP rows from a SNP-major PLINK .bed file.
    Returns (len(snp_indices), n_ind) int8 array: dosage of A1 in {0, 1, 2}, -1 missing.
    PLINK .bed 2-bit codes: 00->2 (hom A1), 01->missing (-1), 10->1 (het), 11->0 (hom A2).
    """
    bytes_per_snp = (n_ind + 3) // 4
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    out = np.empty((len(snp_indices), n_ind), dtype=np.int8)
    with bed_path.open("rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Not SNP-major PLINK bed: {magic!r}"
        for out_i, snp_i in enumerate(snp_indices):
            f.seek(3 + int(snp_i) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            g0 = lut[raw & 3]
            g1 = lut[(raw >> 2) & 3]
            g2 = lut[(raw >> 4) & 3]
            g3 = lut[(raw >> 6) & 3]
            row = np.empty(bytes_per_snp * 4, dtype=np.int8)
            row[0::4] = g0
            row[1::4] = g1
            row[2::4] = g2
            row[3::4] = g3
            out[out_i] = row[:n_ind]
    return out


def main() -> None:
    t0 = time.time()
    print("=== Toolkit Module 7: Forensic Verification (Part A: Post-1300 copies; Part B: Raw-Allele & Behar2013 Audit) ===", flush=True)

    # Load ak_panel raw genotypes + marker metadata (zero imputation!)
    with np.load(str(SNP_GRID_NPZ), allow_pickle=True) as z:
        grid_chr = z["chrom"].astype(np.int16)
        grid_bp = z["bp37"].astype(np.int32)
        grid_cm = z["cm"].astype(np.float64)
        grid_tv = z["is_tv"].astype(bool)
    n_grid = len(grid_chr)

    roster_df = pd.read_csv(AK_DIR / "panel.tsv", sep="\t")
    with np.load(str(AK_DIR / "panel.npz"), allow_pickle=True) as pz:
        ak_ids = [str(x) for x in pz["genetic_id"]]
        G_ak = unpack_2bit(pz["packed_mat"], n_grid)  # (279, n_grid) in {0, 2, 3}
    gid_to_ak = {g: i for i, g in enumerate(ak_ids)}
    mid_to_ak = {str(r.master_id): i for i, r in enumerate(roster_df.itertuples(index=False))}

    # Parse markers.snp for A1/A2 alleles (exact polarity!)
    snp_a1, snp_a2 = [], []
    with (AK_DIR / "markers.snp").open("r", encoding="utf-8") as f:
        for line in f:
            p = line.split()
            snp_a1.append(p[4])
            snp_a2.append(p[5])
    snp_a1 = np.asarray(snp_a1)
    snp_a2 = np.asarray(snp_a2)
    assert len(snp_a1) == n_grid

    # =========================================================================
    # PART A: Official genetic_kinship.copies.compare on 684 Post-1300 triples
    # =========================================================================
    print("\n--- PART A: Official genetic_kinship.copies.compare on 684 Post-1300 CE dual-drop triples ---", flush=True)
    ref_idxs = [i for i, r in enumerate(roster_df.itertuples(index=False)) if r.study_role in ("England_EarlyModern_Ctrl", "Belgium_EarlyModern")]
    G_ref = G_ak[ref_idxs]
    ref_ones = ((G_ref == 2).sum(axis=0)).astype(np.int32)
    ref_zeros = ((G_ref == 0).sum(axis=0)).astype(np.int32)

    chr_slices = {}
    for c in range(1, 23):
        idx = np.where(grid_chr == c)[0]
        chr_slices[c] = (int(idx[0]), int(idx[-1]) + 1)

    p5 = pd.read_csv(POST_TRIPLE_TSV, sep="\t")
    p5_out = []
    for r in p5.itertuples(index=False):
        pidx = gid_to_ak.get(r.burial_id)
        ia = gid_to_ak.get(r.med_a) if r.med_a in gid_to_ak else mid_to_ak.get(r.med_a.split(".")[0])
        ib = gid_to_ak.get(r.med_b) if r.med_b in gid_to_ak else mid_to_ak.get(r.med_b.split(".")[0])
        if pidx is None or ia is None or ib is None:
            continue
        ch = int(r.chrom)
        c0, c1 = chr_slices[ch]
        bp_c = grid_bp[c0:c1]
        in_m = (bp_c >= int(r.start_bp)) & (bp_c <= int(r.end_bp))
        cm_c = np.maximum.accumulate(np.where(np.isfinite(grid_cm[c0:c1]), grid_cm[c0:c1], 0.0))
        lo_cm, hi_cm = float(cm_c[in_m][0]), float(cm_c[in_m][-1])
        if hi_cm <= lo_cm + 0.5:
            continue
        sub_g = G_ak[[pidx, ia, ib], c0:c1].T
        calls_gk = np.where(sub_g == 2, 1, np.where(sub_g == 0, 0, 2)).astype(np.int8)
        data_gk = {
            "chrom": np.full(c1 - c0, ch, dtype=np.int16),
            "cm": cm_c,
            "bp": bp_c,
            "ones": ref_ones[c0:c1],
            "zeros": ref_zeros[c0:c1],
            "calls": calls_gk,
            "tv": grid_tv[c0:c1],
            "people": [r.burial_id, r.med_a, r.med_b],
            "marker_stage": "unspaced",
        }
        res_gk = gk_copies.compare(data_gk, [(ch, lo_cm, hi_cm)])
        gk = extract_gk_triple(res_gk)
        masked = is_masked_mb(ch, r.start_bp / 1e6, r.end_bp / 1e6)
        p5_out.append({
            "burial_id": r.burial_id, "study_role": r.study_role, "group_id": r.group_id,
            "year_ce": r.year_ce, "med_a": r.med_a, "med_b": r.med_b,
            "chrom": ch, "start_bp": int(r.start_bp), "end_bp": int(r.end_bp), "jew_cm": r.jew_cm,
            "masked_region": int(masked), "ratio_a": r.ratio_a, "ratio_b": r.ratio_b,
            **gk,
        })

    p5_df = pd.DataFrame(p5_out).sort_values("comb_diff", ascending=False)
    p5_df.to_csv(WORK / "post1300_jewish_loci_copies_verified.tsv", sep="\t", index=False)

    # Summarize Part A by study_role (euchromatic only AND all)
    euch_p5 = p5_df[p5_df["masked_region"] == 0].copy()
    role_rows = []
    for role, grp in euch_p5.groupby("study_role"):
        both_pos = (grp["ts_diff"] > 0) & (grp["tv_diff"] > 0)
        omit_ok = both_pos & (grp["ts_min_omit_diff"] > 0) & (grp["tv_min_omit_diff"] > 0)
        strong = omit_ok & (grp["comb_diff"] >= 5.0)
        role_rows.append({
            "study_role": role,
            "n_euch_triples": len(grp),
            "n_ts_and_tv_pos": int(both_pos.sum()),
            "n_all4_omit_pos": int(omit_ok.sum()),
            "n_strong_comb5": int(strong.sum()),
            "max_comb_diff": round(float(grp["comb_diff"].max()), 3),
        })
    role_df = pd.DataFrame(role_rows).sort_values("max_comb_diff", ascending=False)
    role_df.to_csv(WORK / "post1300_copies_role_summary.tsv", sep="\t", index=False)
    print(f"Part A scored {len(p5_df)} triples ({len(euch_p5)} euchromatic) in {time.time()-t0:.1f}s:")
    print(role_df.to_string(index=False))
    print("\nTop 15 euchromatic Post-1300 triples by genetic_kinship.copies comb_diff (ts+tv):")
    cols_show = ["burial_id", "study_role", "year_ce", "med_a", "med_b", "chrom", "jew_cm", "ratio_a", "ratio_b", "ts_obs", "ts_diff", "ts_min_omit_diff", "tv_obs", "tv_diff", "tv_min_omit_diff", "comb_diff"]
    print(euch_p5[cols_show].head(15).to_string(index=False))

    # =========================================================================
    # PART B: Forensic Raw-Allele + Copies + Behar 2013 Audit of Top 1000G Hits
    # =========================================================================
    print("\n--- PART B: Forensic Raw-Allele & Behar 2013 Audit of Top 1000G Dual-Carrier 1-Copy Triples ---", flush=True)
    m6 = pd.read_csv(MOD6_TRIPLES_TSV, sep="\t")
    parts = m6["core_bp"].str.split("-", expand=True).astype(float)
    m6["s_mb"] = parts[0]
    m6["e_mb"] = parts[1]
    m6["masked"] = [is_masked_mb(int(r.chrom), r.s_mb, r.e_mb) for r in m6.itertuples(index=False)]
    # Broad capture: euchromatic, core>=4.0, ld1v2>=7.5, ld1vs>=7.5, tv1v2>0, bg500<=2
    cands = m6[
        (~m6["masked"])
        & (m6["core_cm"] >= 4.0)
        & (m6["core_ld_1v2"] >= 7.5)
        & (m6["core_ld_1vs"] >= 7.5)
        & (m6["core_tv_1v2"] > 0.0)
        & (m6["bg500_core_zero"] <= 2)
    ].sort_values(["core_ld_1vs", "core_cm"], ascending=False).copy()
    print(f"Auditing {len(cands)} top euchromatic 1000G dual-carrier triples (ld>=7.5, bg<=2):", flush=True)
    print(cands[["pop", "sample_id", "chrom", "med_a", "med_b", "core_cm", "core_bp", "core_ld_1v2", "core_ld_1vs", "bg500_core_zero"]].to_string(index=False))

    # Load 1000G metadata & khazar3 metadata + bim
    meta_kg = pd.read_csv(KG_DIR / "meta_df_all.csv", sep="\t")
    id_col = "iid" if "iid" in meta_kg.columns else meta_kg.columns[0]
    pop_col = "pop" if "pop" in meta_kg.columns else meta_kg.columns[1]
    iid_to_pop = dict(zip(meta_kg[id_col].astype(str), meta_kg[pop_col].astype(str)))

    kh_fam = pd.read_csv(str(KHAZAR_PREFIX) + ".fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])
    kh_bim = pd.read_csv(str(KHAZAR_PREFIX) + ".bim", sep=r"\s+", header=None, names=["chrom", "rsid", "cm", "bp", "a1", "a2"])
    kh_meta = pd.read_csv(KHAZAR_META, sep="\t")
    kh_orig_to_grp = dict(zip(kh_meta["orig_id"].astype(str), kh_meta["broad_group"].astype(str)))
    kh_orig_to_fine = dict(zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str)))
    kh_groups = np.array([kh_orig_to_grp.get(str(x), "Unknown") for x in kh_fam["iid"]])
    kh_fines = np.array([kh_orig_to_fine.get(str(x), "Unknown") for x in kh_fam["iid"]])
    n_kh = len(kh_fam)

    with h5py.File(TE32_H5_DIR / "ch22.h5", "r") as ft:
        te32_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in ft["samples"][:]]
    te32_idx = {s: i for i, s in enumerate(te32_ids)}

    audit_rows = []
    behar_rows = []

    for ch, ch_cands in cands.groupby("chrom"):
        ch = int(ch)
        c0, c1 = chr_slices[ch]
        ak_bp = grid_bp[c0:c1]
        ak_cm = np.maximum.accumulate(np.where(np.isfinite(grid_cm[c0:c1]), grid_cm[c0:c1], 0.0))
        ak_tv = grid_tv[c0:c1]
        ak_a1 = snp_a1[c0:c1]
        ak_a2 = snp_a2[c0:c1]
        ak_bp_map = {int(b): j for j, b in enumerate(ak_bp)}

        with h5py.File(KG_DIR / f"chr{ch}.hdf5", "r") as fk:
            kg_samples = [s.decode() if isinstance(s, bytes) else str(s) for s in fk["samples"][:]]
            keep_ix = [i for i, s in enumerate(kg_samples) if iid_to_pop.get(s) in KEEP_POPS]
            keep_ids = [kg_samples[i] for i in keep_ix]
            keep_pops = np.array([iid_to_pop[s] for s in keep_ids])
            kg_pos = fk["variants/POS"][:].astype(np.int32)
            kg_cm = np.maximum.accumulate(fk["variants/MAP"][:].astype(np.float64) * 100.0)
            kg_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in fk["variants/REF"][:]])
            kg_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in fk["variants/ALT"][:, 0]])
            kg_dos = fk["calldata/GT"][:, keep_ix, :].sum(axis=2).astype(np.int8)

        with h5py.File(TE32_H5_DIR / f"ch{ch}.h5", "r") as ft:
            te_pos = ft["variants/POS"][:].astype(np.int32)
            te_ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ft["variants/REF"][:]])
            te_alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ft["variants/ALT"][:]])
            te_gp = ft["calldata/GP"][:]

        eur_mask = np.isin(keep_pops, list(EUR_POPS))
        kg_af_eur = kg_dos[:, eur_mask].mean(axis=1) / 2.0
        kg_eur_ones = kg_dos[:, eur_mask].sum(axis=1).astype(np.int32)
        kg_eur_zeros = (2 * int(eur_mask.sum()) - kg_eur_ones).astype(np.int32)
        kg_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(kg_ref, kg_alt)], dtype=bool)
        kg_id_map = {s: i for i, s in enumerate(keep_ids)}

        # Map 1000G -> RAW ak_panel with exact allele orientation!
        m_kg_raw, m_ak_raw, flip_raw = [], [], []
        for i, p in enumerate(kg_pos):
            j = ak_bp_map.get(int(p))
            if j is None:
                continue
            r_k, a_k = kg_ref[i], kg_alt[i]
            a1, a2 = ak_a1[j], ak_a2[j]
            # In AADR Eigenstrat, g=2 is A1/A1, g=0 is A2/A2
            if a1 == r_k and a2 == a_k:
                m_kg_raw.append(i); m_ak_raw.append(j); flip_raw.append(0)  # g=2 -> ref(0), g=0 -> alt(1)
            elif a1 == a_k and a2 == r_k:
                m_kg_raw.append(i); m_ak_raw.append(j); flip_raw.append(1)  # g=2 -> alt(1), g=0 -> ref(0)
        m_kg_raw = np.asarray(m_kg_raw, dtype=np.int64)
        m_ak_raw = np.asarray(m_ak_raw, dtype=np.int64)
        flip_raw = np.asarray(flip_raw, dtype=np.int8)

        # Polarity sanity check across entire chromosome using ref_idxs in ak_panel!
        raw_eur_sub = G_ak[ref_idxs][:, c0:c1][:, m_ak_raw]
        # Convert to alt allele: if flip==0: g==0->alt(1), g==2->ref(0); if flip==1: g==2->alt(1), g==0->ref(0)
        raw_alt_mat = np.where(raw_eur_sub == 3, -1, np.where(flip_raw[None, :] == 0, (raw_eur_sub == 0).astype(np.int8), (raw_eur_sub == 2).astype(np.int8)))
        raw_af = np.where((raw_alt_mat >= 0).sum(axis=0) > 20, (raw_alt_mat == 1).sum(axis=0) / np.maximum(1, (raw_alt_mat >= 0).sum(axis=0)), np.nan)
        ok_af = np.isfinite(raw_af)
        r_pol = float(np.corrcoef(raw_af[ok_af], kg_af_eur[m_kg_raw][ok_af])[0, 1])
        assert r_pol > 0.95, f"Allele polarity mismatch on chr{ch}: r={r_pol}"

        # Also map 1000G -> te32 for Module 1 diagnostic and Behar 2013 cross-check
        kg_bp_map = {int(p): i for i, p in enumerate(kg_pos)}
        te_bp_map = {int(p): j for j, p in enumerate(te_pos)}

        for cand in ch_cands.itertuples(index=False):
            sid = cand.sample_id
            mi = kg_id_map[sid]
            s_bp = int(round(cand.s_mb * 1e6)) - 10_000
            e_bp = int(round(cand.e_mb * 1e6)) + 10_000

            ia_ak = gid_to_ak.get(cand.med_a) if cand.med_a in gid_to_ak else mid_to_ak.get(cand.med_a.split(".")[0])
            ib_ak = gid_to_ak.get(cand.med_b) if cand.med_b in gid_to_ak else mid_to_ak.get(cand.med_b.split(".")[0])
            if ia_ak is None or ib_ak is None:
                continue

            # Convert raw A and B calls to alt allele in {0, 1, -1} aligned to m_kg_raw
            ga_u = G_ak[ia_ak, c0:c1][m_ak_raw]
            gb_u = G_ak[ib_ak, c0:c1][m_ak_raw]
            a_raw = np.where(ga_u == 3, -1, np.where(flip_raw == 0, (ga_u == 0).astype(np.int8), (ga_u == 2).astype(np.int8)))
            b_raw = np.where(gb_u == 3, -1, np.where(flip_raw == 0, (gb_u == 0).astype(np.int8), (gb_u == 2).astype(np.int8)))

            pos_r = kg_pos[m_kg_raw]
            cm_r = kg_cm[m_kg_raw]
            tv_r = kg_tv[m_kg_raw]
            af_r = kg_af_eur[m_kg_raw]
            in_core = (pos_r >= s_bp) & (pos_r <= e_bp)
            out_chr = (pos_r < s_bp - 5_000_000) | (pos_r > e_bp + 5_000_000)

            # 1) Raw un-imputed homozygous-M discordance ratio vs raw A & raw B (all & TV) + rank among all 1,218 1000G!
            dos_all_r = kg_dos[m_kg_raw]  # (S_r, 1218)
            hom_all = (dos_all_r != 1)
            m_hom_alt = (dos_all_r == 2).astype(np.int8)

            def hom_ratio_vec(x_raw, mask_sub):
                ok_in = in_core & mask_sub & (x_raw >= 0)
                ok_out = out_chr & mask_sub & (x_raw >= 0)
                h_in = hom_all[ok_in]
                h_out = hom_all[ok_out]
                n_in = h_in.sum(axis=0)
                n_out = h_out.sum(axis=0)
                k_in = ((m_hom_alt[ok_in] != x_raw[ok_in, None]) & h_in).sum(axis=0)
                k_out = ((m_hom_alt[ok_out] != x_raw[ok_out, None]) & h_out).sum(axis=0)
                r_in = k_in / np.maximum(1, n_in)
                r_out = k_out / np.maximum(1, n_out)
                ratio = r_in / np.maximum(1e-6, r_out)
                return ratio, n_in, k_in, r_in, r_out

            all_mask = np.ones(len(pos_r), dtype=bool)
            ra_all, na_in, ka_in, ria, roa = hom_ratio_vec(a_raw, all_mask)
            rb_all, nb_in, kb_in, rib, rob = hom_ratio_vec(b_raw, all_mask)
            ra_tv, na_tv, ka_tv, _, rotv_a = hom_ratio_vec(a_raw, tv_r)
            rb_tv, nb_tv, kb_tv, _, rotv_b = hom_ratio_vec(b_raw, tv_r)

            p_raw_a = float(stats.binomtest(int(ka_in[mi]), int(na_in[mi]), float(roa[mi]), alternative="less").pvalue) if na_in[mi] > 0 else np.nan
            p_raw_b = float(stats.binomtest(int(kb_in[mi]), int(nb_in[mi]), float(rob[mi]), alternative="less").pvalue) if nb_in[mi] > 0 else np.nan
            p_raw_tv_a = float(stats.binomtest(int(ka_tv[mi]), int(na_tv[mi]), float(rotv_a[mi]), alternative="less").pvalue) if na_tv[mi] > 0 else np.nan
            p_raw_tv_b = float(stats.binomtest(int(kb_tv[mi]), int(nb_tv[mi]), float(rotv_b[mi]), alternative="less").pvalue) if nb_tv[mi] > 0 else np.nan

            # Empirical rank across ALL 1,218 1000G and within M's own cohort on joint raw score!
            joint_raw = 0.5 * (ra_all + rb_all)
            rank_1218 = int((joint_raw < joint_raw[mi]).sum()) + 1
            same_pop = (keep_pops == cand.pop)
            rank_pop = int((joint_raw[same_pop] < joint_raw[mi]).sum()) + 1
            n_pop = int(same_pop.sum())

            # 2) Exact hybrid diploid-M x raw-pseudo-A x raw-pseudo-B 3-person single-copy likelihood (all & TV)
            joint_ok = in_core & (a_raw >= 0) & (b_raw >= 0)
            gm_j = dos_all_r[joint_ok, mi]
            ar_j = a_raw[joint_ok]
            br_j = b_raw[joint_ok]
            af_j = af_r[joint_ok]
            tv_j = tv_r[joint_ok]
            hyb_all = score_hybrid_dip_raw_pseudo(gm_j, ar_j, br_j, af_j, eps=0.005)
            hyb_tv = score_hybrid_dip_raw_pseudo(gm_j[tv_j], ar_j[tv_j], br_j[tv_j], af_j[tv_j], eps=0.005)

            # 3) Official genetic_kinship.copies.compare on RAW un-imputed A & B + 20 draws of M!
            w_idx = np.where(in_core)[0]
            lo_cm, hi_cm = float(cm_r[w_idx[0]]), float(cm_r[w_idx[-1]])
            ts_diffs, tv_diffs, ts_mins, tv_mins = [], [], [], []
            a_gk = np.where(a_raw[w_idx] < 0, 2, a_raw[w_idx]).astype(np.int8)
            b_gk = np.where(b_raw[w_idx] < 0, 2, b_raw[w_idx]).astype(np.int8)
            gm_w = dos_all_r[w_idx, mi]
            het_w = (gm_w == 1)
            for seed in range(1348, 1368):
                rng = np.random.default_rng(seed)
                m_gk = np.where(gm_w == 2, 1, np.where(gm_w == 0, 0, -1)).astype(np.int8)
                m_gk[het_w] = rng.integers(0, 2, size=int(het_w.sum()))
                data_gk = {
                    "chrom": np.full(len(w_idx), ch, dtype=np.int16),
                    "cm": cm_r[w_idx],
                    "bp": pos_r[w_idx],
                    "ones": kg_eur_ones[m_kg_raw[w_idx]],
                    "zeros": kg_eur_zeros[m_kg_raw[w_idx]],
                    "calls": np.column_stack([m_gk, a_gk, b_gk]),
                    "tv": tv_r[w_idx],
                    "people": [sid, cand.med_a, cand.med_b],
                    "marker_stage": "unspaced",
                }
                gk = extract_gk_triple(gk_copies.compare(data_gk, [(ch, lo_cm, hi_cm)]))
                ts_diffs.append(gk["ts_diff"])
                tv_diffs.append(gk["tv_diff"])
                ts_mins.append(gk["ts_min_omit_diff"])
                tv_mins.append(gk["tv_min_omit_diff"])
            n_draws_both_pos = sum((a > 0) and (b > 0) for a, b in zip(ts_diffs, tv_diffs))

            # 4) Module 1 diagnostic: opposite homozygotes on ALL GP vs GP>=0.99 in te32 inside core
            ia_te, ib_te = te32_idx[cand.med_a], te32_idx[cand.med_b]
            m_k, m_t = [], []
            for p_bp in te_pos:
                if s_bp <= p_bp <= e_bp:
                    ik = kg_bp_map.get(int(p_bp))
                    if ik is not None and kg_ref[ik] == te_ref[te_bp_map[int(p_bp)]] and kg_alt[ik] == te_alt[te_bp_map[int(p_bp)]]:
                        m_k.append(ik); m_t.append(te_bp_map[int(p_bp)])
            m_k = np.asarray(m_k, dtype=np.int64)
            m_t = np.asarray(m_t, dtype=np.int64)
            gm_te = kg_dos[m_k, mi]
            da_allgp = te_gp[m_t, ia_te, :].argmax(axis=1)
            db_allgp = te_gp[m_t, ib_te, :].argmax(axis=1)
            opp_a_allgp = int(np.sum(np.abs(gm_te - da_allgp) == 2))
            opp_b_allgp = int(np.sum(np.abs(gm_te - db_allgp) == 2))
            gp99_m = (te_gp[m_t, ia_te, :].max(axis=1) >= 0.99) & (te_gp[m_t, ib_te, :].max(axis=1) >= 0.99)
            opp_a_99 = int(np.sum(np.abs(gm_te[gp99_m] - da_allgp[gp99_m]) == 2))
            opp_b_99 = int(np.sum(np.abs(gm_te[gp99_m] - db_allgp[gp99_m]) == 2))

            # 5) Behar 2013 (khazar3, n=1,774) independent carrier cross-screen on exact [s_bp, e_bp]
            sub_bim = kh_bim[(kh_bim["chrom"] == ch) & (kh_bim["bp"] >= s_bp) & (kh_bim["bp"] <= e_bp)]
            kh_snps, kh_kg_i, kh_te_i, kh_flip = [], [], [], []
            ambig = {"AT", "TA", "CG", "GC"}
            for br in sub_bim.itertuples():
                if (br.a1 + br.a2) in ambig:
                    continue
                ik = kg_bp_map.get(int(br.bp))
                it = te_bp_map.get(int(br.bp))
                if ik is None or it is None:
                    continue
                rk, ak = kg_ref[ik], kg_alt[ik]
                if te_ref[it] != rk or te_alt[it] != ak:
                    continue
                if te_gp[it, ia_te, :].max() < 0.99 or te_gp[it, ib_te, :].max() < 0.99:
                    continue
                # PLINK bed dosage is count of a1; align to 1000G alt dosage
                if br.a1 == ak and br.a2 == rk:
                    kh_snps.append(br.Index); kh_kg_i.append(ik); kh_te_i.append(it); kh_flip.append(0)
                elif br.a1 == rk and br.a2 == ak:
                    kh_snps.append(br.Index); kh_kg_i.append(ik); kh_te_i.append(it); kh_flip.append(1)

            kh_n_snps = len(kh_snps)
            wjew_zero = wjew_n = eur_zero = eur_n = oor_zero = oor_n = 0
            top_kh_pops = ""
            if kh_n_snps >= 30:
                G_kh = read_plink_bed_snps(Path(str(KHAZAR_PREFIX) + ".bed"), n_kh, np.asarray(kh_snps))
                fl = np.asarray(kh_flip, dtype=np.int8)[:, None]
                G_kh_alt = np.where(G_kh < 0, -1, np.where(fl == 0, G_kh, 2 - G_kh))
                # Sanity check polarity vs 1000G EUR AF on this window
                kh_eur_m = np.isin(kh_groups, ["East_Central_North_Europe", "Mediterranean_West_Europe"])
                kh_af = np.where((G_kh_alt[:, kh_eur_m] >= 0).sum(axis=1) > 10, np.where(G_kh_alt[:, kh_eur_m] >= 0, G_kh_alt[:, kh_eur_m], 0).sum(axis=1) / (2.0 * np.maximum(1, (G_kh_alt[:, kh_eur_m] >= 0).sum(axis=1))), np.nan)
                r_kh = float(np.corrcoef(kh_af[np.isfinite(kh_af)], kg_af_eur[np.asarray(kh_kg_i)][np.isfinite(kh_af)])[0, 1])
                assert r_kh > 0.90, f"Behar polarity mismatch on chr{ch}: r={r_kh}"

                gm_kh = kg_dos[np.asarray(kh_kg_i), mi][:, None]
                da_kh = te_gp[np.asarray(kh_te_i), ia_te, :].argmax(axis=1)[:, None]
                db_kh = te_gp[np.asarray(kh_te_i), ib_te, :].argmax(axis=1)[:, None]
                ok_g = (G_kh_alt >= 0)
                # 4-way conflict: Behar ind conflicts with M, med_a, or med_b
                conf_kh = ok_g & ((np.abs(G_kh_alt - gm_kh) == 2) | (np.abs(G_kh_alt - da_kh) == 2) | (np.abs(G_kh_alt - db_kh) == 2))
                c_kh = conf_kh.sum(axis=0)
                valid_ind = (ok_g.sum(axis=0) >= int(0.8 * kh_n_snps))
                zero_m = valid_ind & (c_kh == 0)

                wjew_m = np.isin(kh_groups, ["Ashkenazi_Jewish", "Ashkenazi_French_Jewish", "Sephardic_Italian_Jewish", "North_African_Jewish"])
                eur_m = np.isin(kh_groups, ["East_Central_North_Europe", "Mediterranean_West_Europe"])
                oor_m = (kh_groups == "OutOfRegion_Strict_Negative_Control")
                wjew_zero, wjew_n = int((zero_m & wjew_m).sum()), int((valid_ind & wjew_m).sum())
                eur_zero, eur_n = int((zero_m & eur_m).sum()), int((valid_ind & eur_m).sum())
                oor_zero, oor_n = int((zero_m & oor_m).sum()), int((valid_ind & oor_m).sum())

                vc = pd.Series(kh_fines[zero_m]).value_counts().head(6)
                top_kh_pops = "; ".join(f"{k}:{v}" for k, v in vc.items())
                for grp_name in ["Ashkenazi_Jewish", "Ashkenazi_French_Jewish", "Sephardic_Italian_Jewish", "North_African_Jewish", "Middle_Eastern_Caucasus_Jewish", "Mediterranean_West_Europe", "East_Central_North_Europe", "Levant_NonJewish", "OutOfRegion_Strict_Negative_Control"]:
                    gm_b = (kh_groups == grp_name)
                    behar_rows.append({
                        "pop": cand.pop, "sample_id": sid, "chrom": ch, "med_a": cand.med_a, "med_b": cand.med_b,
                        "core_bp": cand.core_bp, "kh_snps": kh_n_snps, "behar_group": grp_name,
                        "n_valid": int((valid_ind & gm_b).sum()), "n_zero_4way": int((zero_m & gm_b).sum()),
                    })

            audit_rows.append({
                "pop": cand.pop, "sample_id": sid, "chrom": ch, "med_a": cand.med_a, "med_b": cand.med_b,
                "core_cm": cand.core_cm, "core_bp": cand.core_bp, "core_n99": int(cand.core_n99),
                "bg500_core_zero": int(cand.bg500_core_zero),
                "raw_na_hom": int(na_in[mi]), "raw_ratio_a": round(float(ra_all[mi]), 4), "raw_p_a": float(f"{p_raw_a:.2e}"),
                "raw_nb_hom": int(nb_in[mi]), "raw_ratio_b": round(float(rb_all[mi]), 4), "raw_p_b": float(f"{p_raw_b:.2e}"),
                "raw_tv_ratio_a": round(float(ra_tv[mi]), 4), "raw_tv_ratio_b": round(float(rb_tv[mi]), 4),
                "raw_rank_1218": rank_1218, "raw_rank_pop": f"{rank_pop}/{n_pop}",
                "raw_hyb_n": hyb_all["n"], "raw_hyb_1v2": hyb_all["llr_1v2"], "raw_hyb_1vs": hyb_all["llr_1vs"],
                "raw_hyb_tv_n": hyb_tv["n"], "raw_hyb_tv_1v2": hyb_tv["llr_1v2"], "raw_hyb_tv_1vs": hyb_tv["llr_1vs"],
                "gk_raw_ts_med": round(float(np.nanmedian(ts_diffs)), 3),
                "gk_raw_tv_med": round(float(np.nanmedian(tv_diffs)), 3),
                "gk_raw_ts_min_omit": round(float(np.nanmedian(ts_mins)), 3),
                "gk_raw_tv_min_omit": round(float(np.nanmedian(tv_mins)), 3),
                "gk_raw_draws_both_pos": f"{n_draws_both_pos}/20",
                "mod1_opp_allgp_a": opp_a_allgp, "mod1_opp_allgp_b": opp_b_allgp,
                "mod1_opp_gp99_a": opp_a_99, "mod1_opp_gp99_b": opp_b_99,
                "behar_snps": kh_n_snps,
                "behar_wjew_0": f"{wjew_zero}/{wjew_n}",
                "behar_eur_0": f"{eur_zero}/{eur_n}",
                "behar_oor_0": f"{oor_zero}/{oor_n}",
                "behar_top_pops": top_kh_pops,
            })

    aud_df = pd.DataFrame(audit_rows)
    beh_df = pd.DataFrame(behar_rows)
    aud_df.to_csv(WORK / "modern_1copy_forensic_raw_audit.tsv", sep="\t", index=False)
    beh_df.to_csv(WORK / "modern_1copy_behar2013_carriers.tsv", sep="\t", index=False)

    print(f"\n=== PART B RESULTS (elapsed {time.time()-t0:.1f}s) ===", flush=True)
    c1 = ["pop", "sample_id", "chrom", "med_a", "med_b", "core_cm", "raw_ratio_a", "raw_ratio_b", "raw_tv_ratio_a", "raw_tv_ratio_b", "raw_rank_1218", "raw_rank_pop"]
    print("\n1. Raw Un-Imputed Ancient Allele Validation (expected ~0.50 if real IBD1, ~1.00 if GLIMPSE2 leakage):")
    print(aud_df[c1].to_string(index=False))

    c2 = ["pop", "sample_id", "chrom", "raw_hyb_n", "raw_hyb_1v2", "raw_hyb_1vs", "raw_hyb_tv_1v2", "raw_hyb_tv_1vs", "gk_raw_ts_med", "gk_raw_tv_med", "gk_raw_draws_both_pos"]
    print("\n2. Exact Raw-Allele Hybrid 1-Copy Likelihood + Official genetic_kinship.copies (20 draws on RAW A & B):")
    print(aud_df[c2].to_string(index=False))

    c3 = ["pop", "sample_id", "chrom", "mod1_opp_allgp_a", "mod1_opp_allgp_b", "behar_snps", "behar_wjew_0", "behar_eur_0", "behar_oor_0", "behar_top_pops"]
    print("\n3. Module 1 All-GP Diagnostic + Independent Behar 2013 (khazar3, n=1,774) 4-Way Zero-Conflict Carriers:")
    print(aud_df[c3].to_string(index=False))


if __name__ == "__main__":
    main()
