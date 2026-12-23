#!/usr/bin/env python3
"""Step 2: Pre-registered five-gate phased and raw-allele audit of four 1348 CE
Tarrega diaspora candidate loci (chr2q37.3, chr1q31, chr3q11-12, chr7q31-32).

Runs on geekom using strictly public datasets:
  - 1000 Genomes Phase 3 phased WGS on 1240k GRCh37 grid (2,504 genomes / 5,008 haps)
  - PRJEB107193 raw un-imputed Tarrega calls (merged, WGS-only, capture-only)
  - ancIBD/GLIMPSE2 imputed medieval genotypes (for diagnostic comparison only)
  - Behar et al. 2013 / Tartu khazar3 diploid panel (1,774 modern genomes)
  - Gladstein-Hammer public modern Ashkenazi panel (GH_272, gh_geno only)
  - Independent GRCh37 recombination maps (1000G HDF5, b37 gmaps, tier1 AADR map)
"""
from __future__ import annotations

import argparse
import gzip
import os
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
KG_DIR = HOME / "jewish-genetics/shared_public/haproh_ref/1000g1240khdf5/all1240"
KG_META = KG_DIR / "meta_df_all.csv"
TE_DIR = HOME / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/ancibd_h5"
GMAP_DIR = HOME / "jewish-genetics/shared_public/refs/1000g_phase3_b37/gmaps"
ROQ_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/roquetes_11_called.npz"
T1_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/tier1_full.npz"
T2_NPZ = HOME / "jewish-genetics/shared_public/aadr_cache/tier2_matched.npz"
KH_PREF = HOME / "jewish-genetics/shared_public/khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics/shared_public/khazar3_public_samples.tsv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

EUR_1KG = {"CEU", "GBR", "IBS", "TSI", "FIN"}
JEW_BEHAR_GROUPS = {
    "Ashkenazi_Jewish", "Sephardic_Italian_Jewish", "North_African_Jewish",
    "Middle_Eastern_Caucasus_Jewish", "Yemenite_Jewish", "Ethiopian_Jewish",
    "Indian_Jewish",
}
NONJEW_EUR_MED_BEHAR = {
    "Spaniards", "Basque", "Sardinian", "Sicily", "Tuscan", "North_Italian",
    "Italian", "French", "Cypriots", "GreeceThessaly", "Moroccans", "Mozabite",
    "Syrians", "Palestinian", "Lebanese", "Druze", "Bedouin", "Jordanians",
}

# Pre-registered candidate loci (including all three PUR chr1 carriers)
CANDIDATES = [
    {
        "locus_id": "L1_chr2q37_HG01191",
        "chrom": 2,
        "core_lo": 237_577_306,
        "core_hi": 240_217_116,
        "win_lo": 235_000_000,
        "win_hi": 242_500_000,
        "target_id": "HG01191",
        "target_pop": "PUR",
        "primary_roq": "ROQ2",
        "extra_roq": ["ROQ4", "ROQ1", "ROQ13"],
        "focal_behar": ["ItalyJew7", "Morocco_Jew_14", "Morocco_Jew_6", "sephardic5tur"],
    },
    {
        "locus_id": "L2a_chr1q31_HG01174",
        "chrom": 1,
        "core_lo": 187_750_000,
        "core_hi": 194_220_000,
        "win_lo": 183_000_000,
        "win_hi": 206_000_000,
        "target_id": "HG01174",
        "target_pop": "PUR",
        "primary_roq": "ROQ2",
        "extra_roq": ["ROQ13", "ROQ4"],
        "focal_behar": [],
    },
    {
        "locus_id": "L2b_chr1q31_HG01070",
        "chrom": 1,
        "core_lo": 192_520_000,
        "core_hi": 198_750_000,
        "win_lo": 183_000_000,
        "win_hi": 206_000_000,
        "target_id": "HG01070",
        "target_pop": "PUR",
        "primary_roq": "ROQ2",
        "extra_roq": ["ROQ13", "ROQ4"],
        "focal_behar": [],
    },
    {
        "locus_id": "L2c_chr1q31_HG01311",
        "chrom": 1,
        "core_lo": 183_802_970,
        "core_hi": 201_078_813,
        "win_lo": 182_000_000,
        "win_hi": 206_000_000,
        "target_id": "HG01311",
        "target_pop": "PUR",
        "primary_roq": "ROQ4",
        "extra_roq": ["ROQ2", "ROQ13"],
        "focal_behar": [],
    },
    {
        "locus_id": "L3_chr3q11_HG01979",
        "chrom": 3,
        "core_lo": 93_973_213,
        "core_hi": 103_843_936,
        "win_lo": 87_000_000,
        "win_hi": 107_000_000,
        "target_id": "HG01979",
        "target_pop": "PEL",
        "primary_roq": "ROQ2",
        "extra_roq": ["ROQ13", "ROQ3", "ROQ4"],
        "focal_behar": ["sephardic6tur"],
    },
    {
        "locus_id": "L4_chr7q31_HG01136",
        "chrom": 7,
        "core_lo": 122_011_039,
        "core_hi": 130_667_258,
        "win_lo": 117_000_000,
        "win_hi": 133_000_000,
        "target_id": "HG01136",
        "target_pop": "CLM",
        "primary_roq": "ROQ3",
        "extra_roq": ["ROQ2", "ROQ13", "ROQ4"],
        "focal_behar": ["sephardic10tur"],
    },
]


def dec(x) -> str:
    return x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)


def read_plink_bed_subset(bed_path: Path, n_ind: int, snp_indices: np.ndarray) -> np.ndarray:
    bytes_per_snp = (n_ind + 3) // 4
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    out = np.empty((len(snp_indices), n_ind), dtype=np.int8)
    with open(bed_path, "rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Bad PLINK magic {magic!r}"
        for k, idx in enumerate(snp_indices):
            f.seek(3 + int(idx) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            row = np.empty(bytes_per_snp * 4, dtype=np.int8)
            row[0::4] = lut[raw & 3]
            row[1::4] = lut[(raw >> 2) & 3]
            row[2::4] = lut[(raw >> 4) & 3]
            row[3::4] = lut[(raw >> 6) & 3]
            out[k] = row[:n_ind]
    return out


def load_b37_gmap(chrom: int) -> tuple[np.ndarray, np.ndarray]:
    p = GMAP_DIR / f"chr{chrom}.b37.gmap.gz"
    pos_l, cm_l = [], []
    with gzip.open(p, "rt") as f:
        hdr = f.readline()
        for line in f:
            parts = line.split()
            if len(parts) >= 3:
                pos_l.append(int(parts[0]))
                cm_l.append(float(parts[2]))
    return np.array(pos_l, dtype=np.int64), np.array(cm_l, dtype=np.float64)


def interp_cm(bp_arr: np.ndarray, cm_arr: np.ndarray, lo: int, hi: int) -> float:
    return float(np.interp(hi, bp_arr, cm_arr) - np.interp(lo, bp_arr, cm_arr))


def p_raw_given_s(r: int, s: int, q: float, eps: float = 0.005) -> float:
    p_s = (1.0 - eps) if r == s else eps
    p_o = q if r == 1 else (1.0 - q)
    return 0.5 * p_s + 0.5 * p_o


def p_dip_given_s(g: int, s: int, q: float, eps: float = 0.005) -> float:
    probs = [1.0 - q, q, 0.0] if s == 0 else [0.0, 1.0 - q, q]
    return (1.0 - eps) * probs[g] + eps / 3.0


def p_dip_indep(g: int, q: float, eps: float = 0.005) -> float:
    probs = [(1.0 - q) ** 2, 2.0 * q * (1.0 - q), q ** 2]
    return (1.0 - eps) * probs[g] + eps / 3.0


def p_hap_given_s(h: int, s: int, eps: float = 0.005) -> float:
    return (1.0 - eps) if h == s else eps


def p_hap_indep(h: int, q: float) -> float:
    return q if h == 1 else (1.0 - q)


def compute_raw_ibd1_llr(raw_al: np.ndarray, hap_al: np.ndarray, af: np.ndarray,
                         cm: np.ndarray, mask: np.ndarray, thin_cm: float = 0.0) -> tuple[float, int]:
    idxs = np.flatnonzero(mask & (raw_al >= 0))
    if thin_cm > 0 and len(idxs) > 0:
        kept = []
        last = -1e9
        for i in idxs:
            if cm[i] - last >= thin_cm:
                kept.append(i)
                last = cm[i]
        idxs = np.array(kept, dtype=int)
    llr = 0.0
    for i in idxs:
        q = float(af[i])
        r = int(raw_al[i])
        h = int(hap_al[i])
        p_ind = q if r == 1 else (1.0 - q)
        llr += np.log(p_raw_given_s(r, h, q) / p_ind)
    return float(llr), int(len(idxs))


def compute_joint_copy_llrs(
    raw_anc: np.ndarray,
    h0: np.ndarray,
    h1: np.ndarray,
    best_h: int,
    beh_genos: list[np.ndarray],
    af: np.ndarray,
    cm: np.ndarray,
    mask: np.ndarray,
    thin_cm: float = 0.0,
) -> dict[str, float]:
    """Symmetric single-copy model for raw_anc + phased modern (h0, h1) + diploid Behar carrier(s).
    If beh_genos is empty, compares raw_anc + phased modern + optional 2nd ancient (handled separately).
    """
    m = mask & (raw_anc >= 0)
    for bg in beh_genos:
        m = m & (bg >= 0)
    idxs = np.flatnonzero(m)
    if thin_cm > 0 and len(idxs) > 0:
        kept = []
        last = -1e9
        for i in idxs:
            if cm[i] - last >= thin_cm:
                kept.append(i)
                last = cm[i]
        idxs = np.array(kept, dtype=int)
    ll = {k: 0.0 for k in ("1copy", "opp_anc", "opp_mod", "sep_mod", "sep_anc", "indep")}
    eps = 0.005
    for i in idxs:
        q = float(af[i])
        r = int(raw_anc[i])
        hb = int(h0[i]) if best_h == 0 else int(h1[i])
        ho = int(h1[i]) if best_h == 0 else int(h0[i])
        bvals = [int(bg[i]) for bg in beh_genos]
        p_r_ind = q if r == 1 else (1.0 - q)
        p_b_ind = 1.0
        for bv in bvals:
            p_b_ind *= p_dip_indep(bv, q, eps)

        def p_b_given_s(s):
            v = 1.0
            for bv in bvals:
                v *= p_dip_given_s(bv, s, q, eps)
            return v

        p1 = sum((q if s == 1 else 1 - q) * p_hap_given_s(hb, s, eps) * p_hap_indep(ho, q) *
                 p_raw_given_s(r, s, q, eps) * p_b_given_s(s) for s in (0, 1))
        p_smod = p_hap_indep(hb, q) * p_hap_indep(ho, q) * sum(
            (q if s == 1 else 1 - q) * p_raw_given_s(r, s, q, eps) * p_b_given_s(s) for s in (0, 1))
        p_sanc = p_r_ind * p_hap_indep(ho, q) * sum(
            (q if s == 1 else 1 - q) * p_hap_given_s(hb, s, eps) * p_b_given_s(s) for s in (0, 1))
        p_oanc = 0.0
        for s1 in (0, 1):
            ps1 = q if s1 == 1 else 1 - q
            for s2 in (0, 1):
                ps2 = q if s2 == 1 else 1 - q
                p_r_12 = 0.5 * ((1 - eps) if r == s1 else eps) + 0.5 * ((1 - eps) if r == s2 else eps)
                p_oanc += ps1 * ps2 * p_hap_given_s(hb, s1, eps) * p_hap_indep(ho, q) * p_r_12 * p_b_given_s(s2)
        p_omod = (sum((q if s1 == 1 else 1 - q) * p_hap_given_s(hb, s1, eps) * p_raw_given_s(r, s1, q, eps) for s1 in (0, 1)) *
                  sum((q if s2 == 1 else 1 - q) * p_hap_given_s(ho, s2, eps) * p_b_given_s(s2) for s2 in (0, 1)))
        p_ind = p_hap_indep(hb, q) * p_hap_indep(ho, q) * p_r_ind * p_b_ind

        ll["1copy"] += np.log(p1)
        ll["opp_anc"] += np.log(p_oanc)
        ll["opp_mod"] += np.log(p_omod)
        ll["sep_mod"] += np.log(p_smod)
        ll["sep_anc"] += np.log(p_sanc)
        ll["indep"] += np.log(p_ind)

    return {
        "n": int(len(idxs)),
        "llr_1v_opp_anc": float(ll["1copy"] - ll["opp_anc"]),
        "llr_1v_opp_mod": float(ll["1copy"] - ll["opp_mod"]),
        "llr_1v_sep_mod": float(ll["1copy"] - ll["sep_mod"]),
        "llr_1v_sep_anc": float(ll["1copy"] - ll["sep_anc"]),
        "llr_1v_indep": float(ll["1copy"] - ll["indep"]),
    }


def compute_dual_anc_copy_llrs(
    raw_a: np.ndarray,
    raw_b: np.ndarray,
    h0: np.ndarray,
    h1: np.ndarray,
    best_h: int,
    af: np.ndarray,
    cm: np.ndarray,
    mask: np.ndarray,
    thin_cm: float = 0.0,
) -> dict[str, float]:
    """Symmetric 3-way single-copy model for two raw ancient samples (A, B) + phased modern (h0, h1)."""
    m = mask & (raw_a >= 0) & (raw_b >= 0)
    idxs = np.flatnonzero(m)
    if thin_cm > 0 and len(idxs) > 0:
        kept = []
        last = -1e9
        for i in idxs:
            if cm[i] - last >= thin_cm:
                kept.append(i)
                last = cm[i]
        idxs = np.array(kept, dtype=int)
    ll = {k: 0.0 for k in ("1copy", "opp_a", "opp_b", "opp_mod", "sep_mod", "indep")}
    eps = 0.005
    for i in idxs:
        q = float(af[i])
        ra = int(raw_a[i])
        rb = int(raw_b[i])
        hb = int(h0[i]) if best_h == 0 else int(h1[i])
        ho = int(h1[i]) if best_h == 0 else int(h0[i])
        pa_ind = q if ra == 1 else (1 - q)
        pb_ind = q if rb == 1 else (1 - q)

        p1 = sum((q if s == 1 else 1 - q) * p_hap_given_s(hb, s, eps) * p_hap_indep(ho, q) *
                 p_raw_given_s(ra, s, q, eps) * p_raw_given_s(rb, s, q, eps) for s in (0, 1))
        p_smod = p_hap_indep(hb, q) * p_hap_indep(ho, q) * sum(
            (q if s == 1 else 1 - q) * p_raw_given_s(ra, s, q, eps) * p_raw_given_s(rb, s, q, eps) for s in (0, 1))
        # A bridges opposite copies (s1 with mod, s2 with B)
        p_oa = 0.0
        p_ob = 0.0
        for s1 in (0, 1):
            ps1 = q if s1 == 1 else 1 - q
            for s2 in (0, 1):
                ps2 = q if s2 == 1 else 1 - q
                pa_12 = 0.5 * ((1 - eps) if ra == s1 else eps) + 0.5 * ((1 - eps) if ra == s2 else eps)
                pb_12 = 0.5 * ((1 - eps) if rb == s1 else eps) + 0.5 * ((1 - eps) if rb == s2 else eps)
                p_oa += ps1 * ps2 * p_hap_given_s(hb, s1, eps) * p_hap_indep(ho, q) * pa_12 * p_raw_given_s(rb, s2, q, eps)
                p_ob += ps1 * ps2 * p_hap_given_s(hb, s1, eps) * p_hap_indep(ho, q) * pb_12 * p_raw_given_s(ra, s2, q, eps)
        # Modern bridges opposite copies (hb with A, ho with B)
        p_omod = (sum((q if s1 == 1 else 1 - q) * p_hap_given_s(hb, s1, eps) * p_raw_given_s(ra, s1, q, eps) for s1 in (0, 1)) *
                  sum((q if s2 == 1 else 1 - q) * p_hap_given_s(ho, s2, eps) * p_raw_given_s(rb, s2, q, eps) for s2 in (0, 1)))
        p_ind = p_hap_indep(hb, q) * p_hap_indep(ho, q) * pa_ind * pb_ind

        ll["1copy"] += np.log(p1)
        ll["opp_a"] += np.log(p_oa)
        ll["opp_b"] += np.log(p_ob)
        ll["opp_mod"] += np.log(p_omod)
        ll["sep_mod"] += np.log(p_smod)
        ll["indep"] += np.log(p_ind)

    return {
        "n": int(len(idxs)),
        "llr_1v_opp_anc": float(ll["1copy"] - max(ll["opp_a"], ll["opp_b"])),
        "llr_1v_opp_mod": float(ll["1copy"] - ll["opp_mod"]),
        "llr_1v_sep_mod": float(ll["1copy"] - ll["sep_mod"]),
        "llr_1v_indep": float(ll["1copy"] - ll["indep"]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.work_dir.mkdir(parents=True, exist_ok=True)

    # Load shared metadata once
    kg_meta = pd.read_csv(KG_META, sep="\t" if "\t" in open(KG_META).readline() else ",")
    kg_pop_map = dict(zip(kg_meta["sample"].astype(str), kg_meta["pop"].astype(str)))

    bim = pd.read_csv(f"{KH_PREF}.bim", sep="\t", header=None, names=["chr", "id", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(f"{KH_PREF}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pat", "mat", "sex", "pheno"])
    kh_meta = pd.read_csv(KH_META, sep="\t")
    meta_by_vcf = dict(zip(kh_meta["vcf_id"].astype(str), zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str), kh_meta["broad_group"].astype(str))))
    meta_by_orig = dict(zip(kh_meta["orig_id"].astype(str), zip(kh_meta["orig_id"].astype(str), kh_meta["fine_pop"].astype(str), kh_meta["broad_group"].astype(str))))
    kh_orig, kh_pop, kh_grp = [], [], []
    for iid in fam["iid"].astype(str):
        o, p, g = meta_by_vcf.get(iid, meta_by_orig.get(iid, (iid, "UNK", "UNK")))
        kh_orig.append(o); kh_pop.append(p); kh_grp.append(g)
    kh_orig = np.array(kh_orig)
    kh_pop = np.array(kh_pop)
    kh_grp = np.array(kh_grp)
    kh_eur_m = np.isin(kh_pop, ["Spaniards", "French", "Basque", "North_Italian", "Tuscan", "Sardinian", "Ashkenazy_Jews", "ItalyJew"])
    kh_jew_m = np.isin(kh_grp, list(JEW_BEHAR_GROUPS))
    kh_nonjew_m = ~kh_jew_m & (kh_pop != "Tartu_GRC_unlabeled")

    # Load strictly public raw arrays from tier1_full, roquetes_11_called, tier2_matched (gh_geno ONLY)
    t1 = np.load(T1_NPZ, allow_pickle=True)
    t1_chr = t1["chrom"]
    t1_bp = t1["bp37"]
    t1_cm = t1["cm"]
    t1_tv = t1["is_tv"]
    t1_afeur = t1["af_eur"]
    t1_anc_ids = np.array([dec(x) for x in t1["anc_ids"]])
    t1_anc_geno = t1["anc_geno"]

    roq = np.load(ROQ_NPZ, allow_pickle=True)
    roq_ids = np.array([dec(x) for x in roq["individuals"]])
    roq_merged = roq["merged_geno"]
    roq_wgs = roq["wgs_geno"]
    roq_cap = roq["cap_geno"]
    roq_dp = roq["merged_dp"]

    t2 = np.load(T2_NPZ, allow_pickle=True)
    t2_chr = t2["chrom"]
    t2_bp = t2["bp37"]
    gh_geno = t2["gh_geno"]  # (272, 232939) strictly public GH_272

    # Group candidates by chromosome so each chr HDF5 is loaded once
    by_chr: dict[int, list[dict]] = {}
    for c in CANDIDATES:
        by_chr.setdefault(c["chrom"], []).append(c)

    summary_rows = []
    binned_rows = []
    lib_rows = []
    map_rows = []
    top_1kg_rows = []
    top_beh_rows = []
    pair_rows = []
    saved_haps = {}

    for chrom, cands in sorted(by_chr.items()):
        print(f"\n==================== CHROMOSOME {chrom} ====================")
        with h5py.File(KG_DIR / f"chr{chrom}.hdf5", "r") as f:
            kg_pos = f["variants/POS"][:]
            kg_map = f["variants/MAP"][:]
            kg_ref = np.array([dec(x) for x in f["variants/REF"][:]])
            kg_alt = np.array([dec(x[0]) for x in f["variants/ALT"][:]])
            kg_samps = np.array([dec(x) for x in f["samples"][:]])
            kg_pops = np.array([kg_pop_map.get(s, "UNK") for s in kg_samps])
            eur_m = np.isin(kg_pops, list(EUR_1KG))
            map_scale = 100.0 if np.nanmax(kg_map) < 10.0 else 1.0
            kg_cm = kg_map * map_scale

            # Read baseline subset (every 4th SNP outside all candidate windows on this chrom)
            in_any_win = np.zeros(len(kg_pos), dtype=bool)
            for c in cands:
                in_any_win |= (kg_pos >= c["win_lo"] - 2_000_000) & (kg_pos <= c["win_hi"] + 2_000_000)
            bg_idx = np.flatnonzero(~in_any_win)[::4]
            # Read union window across all candidates on this chrom
            u_lo = min(c["win_lo"] for c in cands)
            u_hi = max(c["win_hi"] for c in cands)
            win_idx = np.flatnonzero((kg_pos >= u_lo) & (kg_pos <= u_hi))
            kg_gt_win = f["calldata/GT"][win_idx, :, :]
            # Read target haplotypes on bg
            targ_indices = [int(np.where(kg_samps == c["target_id"])[0][0]) for c in cands]
            kg_gt_bg_eur_af = f["calldata/GT"][bg_idx, :, :][:, eur_m, :].mean(axis=(1, 2))
            kg_gt_bg_targs = {c["target_id"]: f["calldata/GT"][bg_idx, ti, :] for c, ti in zip(cands, targ_indices)}

        w_pos = kg_pos[win_idx]
        w_cm = kg_cm[win_idx]
        w_ref = kg_ref[win_idx]
        w_alt = kg_alt[win_idx]
        w_af_eur = np.clip(kg_gt_win[:, eur_m, :].mean(axis=(1, 2)), 0.005, 0.995)
        w_pos_to_i = {int(p): i for i, p in enumerate(w_pos)}
        bg_pos = kg_pos[bg_idx]

        # Independent b37 gmap + AADR map
        gm_bp, gm_cm = load_b37_gmap(chrom)
        t1_c_idx = np.flatnonzero(t1_chr == chrom)
        t1_c_bp = t1_bp[t1_c_idx]
        t1_c_cm = t1_cm[t1_c_idx]
        t1_c_tv = t1_tv[t1_c_idx]
        t1_c_af = t1_afeur[t1_c_idx]
        bp_to_t1 = {int(bp): (int(gi), bool(tv), float(af)) for bp, gi, tv, af in zip(t1_c_bp, t1_c_idx, t1_c_tv, t1_c_af)}

        # Verify AADR polarity on this chromosome explicitly!
        af_a, af_b = [], []
        for k_b, bp in enumerate(bg_pos):
            hit = bp_to_t1.get(int(bp))
            if hit is not None:
                af_a.append(hit[2]); af_b.append(float(kg_gt_bg_eur_af[k_b]))
        r_aadr = float(np.corrcoef(af_a, af_b)[0, 1])
        assert r_aadr < -0.98, f"Unexpected AADR polarity on chr{chrom}: r={r_aadr}"
        print(f"  Polarity check chr{chrom}: AADR af_eur vs 1000G EUR ALT-AF r = {r_aadr:.5f} (REF_ALREADY verified)")

        # Load ancibd_h5 for this chrom
        with h5py.File(TE_DIR / f"ch{chrom}.h5", "r") as f:
            te_pos = f["variants/POS"][:]
            te_ref = np.array([dec(x) for x in f["variants/REF"][:]])
            te_alt = np.array([dec(x) for x in f["variants/ALT"][:]])
            te_samps = np.array([dec(x) for x in f["samples"][:]])
            te_m = (te_pos >= u_lo) & (te_pos <= u_hi)
            te_idx = np.flatnonzero(te_m)
            te_gp_sub = f["calldata/GP"][te_idx, :, :]
            te_pos_sub = te_pos[te_idx]
            te_ref_sub = te_ref[te_idx]
            te_alt_sub = te_alt[te_idx]

        te_gp_on_w = np.full((len(w_pos), len(te_samps), 3), np.nan, dtype=np.float32)
        for j, p in enumerate(te_pos_sub):
            i = w_pos_to_i.get(int(p))
            if i is None:
                continue
            if te_ref_sub[j] == w_ref[i] and te_alt_sub[j] == w_alt[i]:
                te_gp_on_w[i] = te_gp_sub[j]
            elif te_ref_sub[j] == w_alt[i] and te_alt_sub[j] == w_ref[i]:
                te_gp_on_w[i] = te_gp_sub[j, :, ::-1]

        # Extract raw ROQ (merged, wgs, cap) on window and bg (REF_ALREADY: g=2 -> 0 ALT, g=0 -> 1 ALT)
        def map_raw(pos_arr, geno_mat):
            out = np.full((geno_mat.shape[0], len(pos_arr)), -1, dtype=np.int8)
            tv_arr = np.zeros(len(pos_arr), dtype=bool)
            for i, bp in enumerate(pos_arr):
                h = bp_to_t1.get(int(bp))
                if h is None:
                    continue
                gi, tv, _ = h
                tv_arr[i] = tv
                g = geno_mat[:, gi]
                out[:, i] = np.where(g == 2, 0, np.where(g == 0, 1, -1))
            return out, tv_arr

        roq_m_w, w_tv = map_raw(w_pos, roq_merged)
        roq_wgs_w, _ = map_raw(w_pos, roq_wgs)
        roq_cap_w, _ = map_raw(w_pos, roq_cap)
        roq_m_bg, bg_tv = map_raw(bg_pos, roq_merged)
        roq_wgs_bg, _ = map_raw(bg_pos, roq_wgs)
        roq_cap_bg, _ = map_raw(bg_pos, roq_cap)
        anc_w, _ = map_raw(w_pos, t1_anc_geno)

        # Extract Behar/Tartu on window + verify polarity
        bim_w = bim[(bim["chr"] == chrom) & (bim["bp"] >= u_lo) & (bim["bp"] <= u_hi)]
        kh_raw_w = read_plink_bed_subset(Path(f"{KH_PREF}.bed"), len(fam), bim_w.index.to_numpy())
        kh_on_w = np.full((len(w_pos), len(fam)), -1, dtype=np.int8)
        for k, (_, row) in enumerate(bim_w.iterrows()):
            i = w_pos_to_i.get(int(row["bp"]))
            if i is None:
                continue
            a1, a2 = str(row["a1"]), str(row["a2"])
            ref, alt = w_ref[i], w_alt[i]
            if (a1, a2) in AMBIG or (ref, alt) in AMBIG:
                continue
            g = kh_raw_w[k]
            if a1 == alt and a2 == ref:
                kh_on_w[i] = g
            elif a1 == ref and a2 == alt:
                kh_on_w[i] = np.where(g >= 0, 2 - g, -1)
            elif COMP.get(a1) == alt and COMP.get(a2) == ref:
                kh_on_w[i] = g
            elif COMP.get(a1) == ref and COMP.get(a2) == alt:
                kh_on_w[i] = np.where(g >= 0, 2 - g, -1)
        kh_valid = (kh_on_w >= 0).sum(axis=1) > (len(fam) * 0.9)
        kh_af = np.where(kh_valid, np.maximum(kh_on_w[:, kh_eur_m], 0).sum(axis=1) / np.maximum((kh_on_w[:, kh_eur_m] >= 0).sum(axis=1) * 2, 1), np.nan)
        r_kh = float(np.corrcoef(kh_af[kh_valid], w_af_eur[kh_valid])[0, 1])
        assert r_kh > 0.95, f"Unexpected Behar polarity on chr{chrom}: r={r_kh}"
        print(f"  Polarity check chr{chrom}: Behar EUR AF vs 1000G EUR AF r = {r_kh:.5f} (n={int(kh_valid.sum())})")

        # Map GH_272 on window (REF_ALREADY: g=2 -> 0 ALT, so flip 2-g)
        t2_w_idx = np.flatnonzero((t2_chr == chrom) & (t2_bp >= u_lo) & (t2_bp <= u_hi))
        gh_on_w = np.full((len(w_pos), gh_geno.shape[0]), -1, dtype=np.int8)
        for gi in t2_w_idx:
            i = w_pos_to_i.get(int(t2_bp[gi]))
            if i is not None:
                g = gh_geno[:, gi].astype(np.int8)
                gh_on_w[i] = np.where((g >= 0) & (g <= 2), 2 - g, -1)
        gh_valid = (gh_on_w >= 0).sum(axis=1) > 250
        gh_af = np.where(gh_valid, np.maximum(gh_on_w, 0).sum(axis=1) / np.maximum((gh_on_w >= 0).sum(axis=1) * 2, 1), np.nan)
        r_gh = float(np.corrcoef(gh_af[gh_valid], w_af_eur[gh_valid])[0, 1])
        assert r_gh > 0.95, f"Unexpected GH_272 polarity on chr{chrom}: r={r_gh}"
        print(f"  Polarity check chr{chrom}: GH_272 AF vs 1000G EUR AF r = {r_gh:.5f} (n={int(gh_valid.sum())})")

        # Special pairwise check on chr1 among HG01174, HG01070, HG01311!
        if chrom == 1:
            print("\n  --- CHR1 PUR-TO-PUR PHASED PAIRWISE CHECK (HG01174, HG01070, HG01311) ---")
            pur_ids = ["HG01174", "HG01070", "HG01311"]
            p_i = {s: int(np.where(kg_samps == s)[0][0]) for s in pur_ids}
            ov_12 = (w_pos >= 192_520_000) & (w_pos <= 194_220_000)
            ov_all = (w_pos >= 187_750_000) & (w_pos <= 198_750_000)
            for a_idx in range(len(pur_ids)):
                for b_idx in range(a_idx + 1, len(pur_ids)):
                    sa, sb = pur_ids[a_idx], pur_ids[b_idx]
                    for slab, sm in [("192.52-194.22Mb", ov_12), ("187.75-198.75Mb", ov_all)]:
                        diffs = []
                        for ha in (0, 1):
                            for hb in (0, 1):
                                d = int((kg_gt_win[sm, p_i[sa], ha] != kg_gt_win[sm, p_i[sb], hb]).sum())
                                diffs.append((d, f"h{ha}-h{hb}"))
                        diffs.sort()
                        print(f"    {sa} x {sb} [{slab}, n={int(sm.sum())}]: best={diffs[0][1]} {diffs[0][0]}/{int(sm.sum())} ({100*diffs[0][0]/sm.sum():.2f}%), all={diffs}")
                        pair_rows.append({
                            "locus": "L2_chr1q31_PUR_pairs", "chrom": 1, "span": slab,
                            "sample_a": sa, "sample_b": sb, "best_haps": diffs[0][1],
                            "min_diffs": diffs[0][0], "n_snps": int(sm.sum()),
                            "diff_pct": round(100.0 * diffs[0][0] / sm.sum(), 3),
                        })

        # Evaluate each candidate on this chromosome
        for cand in cands:
            lid = cand["locus_id"]
            lo, hi = cand["core_lo"], cand["core_hi"]
            core_m = (w_pos >= lo) & (w_pos <= hi)
            tid = cand["target_id"]
            ti = int(np.where(kg_samps == tid)[0][0])
            h0 = kg_gt_win[:, ti, 0]
            h1 = kg_gt_win[:, ti, 1]
            h0_bg = kg_gt_bg_targs[tid][:, 0]
            h1_bg = kg_gt_bg_targs[tid][:, 1]

            # Map cross-check
            cm_1kg = float(w_cm[core_m][-1] - w_cm[core_m][0])
            cm_b37 = interp_cm(gm_bp, gm_cm, lo, hi)
            cm_aadr = interp_cm(t1_c_bp, t1_c_cm, lo, hi)
            mb_len = (hi - lo) / 1e6
            map_rows.append({
                "locus_id": lid, "chrom": chrom, "core_lo": lo, "core_hi": hi,
                "span_mb": round(mb_len, 3), "cm_1000g_h5": round(cm_1kg, 3),
                "cm_b37_gmap": round(cm_b37, 3), "cm_aadr_t1": round(cm_aadr, 3),
                "cm_per_mb_1kg": round(cm_1kg / mb_len, 3), "n_1000g_snps": int(core_m.sum()),
                "n_behar_snps": int((core_m & kh_valid).sum()), "n_gh272_snps": int((core_m & gh_valid).sum()),
            })

            # Gate 1: Raw un-imputed primary ROQ (+ extra ROQs) vs phased h0 and h1 (merged, WGS, capture)
            proq = cand["primary_roq"]
            pri = int(np.where(roq_ids == proq)[0][0])

            def eval_raw_roq(ri: int, mat_w, mat_bg):
                m_bg = mat_bg[ri] >= 0
                bg_all = 0.5 * ((mat_bg[ri, m_bg] != h0_bg[m_bg]).mean() + (mat_bg[ri, m_bg] != h1_bg[m_bg]).mean())
                m_bgtv = m_bg & bg_tv
                bg_t = 0.5 * ((mat_bg[ri, m_bgtv] != h0_bg[m_bgtv]).mean() + (mat_bg[ri, m_bgtv] != h1_bg[m_bgtv]).mean())
                mc = core_m & (mat_w[ri] >= 0)
                mctv = mc & w_tv
                n_all = int(mc.sum()); n_tv = int(mctv.sum())
                if n_all < 10:
                    return None
                mm0 = float((mat_w[ri, mc] != h0[mc]).mean())
                mm1 = float((mat_w[ri, mc] != h1[mc]).mean())
                r0 = mm0 / bg_all; r1 = mm1 / bg_all
                z0 = (bg_all - mm0) / np.sqrt(bg_all * (1 - bg_all) / n_all)
                z1 = (bg_all - mm1) / np.sqrt(bg_all * (1 - bg_all) / n_all)
                r0_tv = float((mat_w[ri, mctv] != h0[mctv]).mean() / bg_t) if n_tv >= 5 else np.nan
                r1_tv = float((mat_w[ri, mctv] != h1[mctv]).mean() / bg_t) if n_tv >= 5 else np.nan
                llr0_all, _ = compute_raw_ibd1_llr(mat_w[ri], h0, w_af_eur, w_cm, core_m, 0.0)
                llr1_all, _ = compute_raw_ibd1_llr(mat_w[ri], h1, w_af_eur, w_cm, core_m, 0.0)
                llr0_th, nth = compute_raw_ibd1_llr(mat_w[ri], h0, w_af_eur, w_cm, core_m, 0.05)
                llr1_th, _ = compute_raw_ibd1_llr(mat_w[ri], h1, w_af_eur, w_cm, core_m, 0.05)
                llr0_tv, _ = compute_raw_ibd1_llr(mat_w[ri], h0, w_af_eur, w_cm, core_m & w_tv, 0.0)
                llr1_tv, _ = compute_raw_ibd1_llr(mat_w[ri], h1, w_af_eur, w_cm, core_m & w_tv, 0.0)
                return dict(n_all=n_all, n_tv=n_tv, n_thin=nth, bg_all=bg_all, bg_tv=bg_t,
                            r0=r0, r1=r1, z0=z0, z1=z1, r0_tv=r0_tv, r1_tv=r1_tv,
                            llr0_all=llr0_all, llr1_all=llr1_all, llr0_th=llr0_th, llr1_th=llr1_th,
                            llr0_tv=llr0_tv, llr1_tv=llr1_tv)

            res_m = eval_raw_roq(pri, roq_m_w, roq_m_bg)
            best_h = 0 if res_m["llr0_all"] >= res_m["llr1_all"] else 1
            best_hap = h0 if best_h == 0 else h1
            other_hap = h1 if best_h == 0 else h0

            # Record library replication for primary + extra ROQs
            for rnm in [proq] + cand["extra_roq"]:
                ri = int(np.where(roq_ids == rnm)[0][0])
                for lib_name, mw, mbg in [("merged", roq_m_w, roq_m_bg), ("wgs", roq_wgs_w, roq_wgs_bg), ("capture", roq_cap_w, roq_cap_bg)]:
                    ev = eval_raw_roq(ri, mw, mbg)
                    if ev is None:
                        continue
                    rb = ev["r0"] if best_h == 0 else ev["r1"]
                    ro = ev["r1"] if best_h == 0 else ev["r0"]
                    zb = ev["z0"] if best_h == 0 else ev["z1"]
                    rbtv = ev["r0_tv"] if best_h == 0 else ev["r1_tv"]
                    llrb = ev["llr0_all"] if best_h == 0 else ev["llr1_all"]
                    llro = ev["llr1_all"] if best_h == 0 else ev["llr0_all"]
                    llrtv = ev["llr0_tv"] if best_h == 0 else ev["llr1_tv"]
                    lib_rows.append({
                        "locus_id": lid, "target_id": tid, "best_hap": f"hap{best_h}",
                        "roq_id": rnm, "library": lib_name, "n_snps": ev["n_all"], "n_tv": ev["n_tv"],
                        "ratio_best": round(rb, 4), "ratio_other": round(ro, 4),
                        "z_best": round(zb, 2), "tv_ratio_best": round(rbtv, 4),
                        "llr_raw_best": round(llrb, 2), "llr_raw_other": round(llro, 2),
                        "llr_raw_tv_best": round(llrtv, 2),
                    })

            # Imputed GP>=0.99 check on primary ROQ (diagnostic comparison + raw!=imp check)
            te_pi = int(np.where(te_samps == proq)[0][0])
            gp_p = te_gp_on_w[:, te_pi, :]
            p_hom = core_m & np.isfinite(gp_p[:, 0]) & ((gp_p[:, 0] >= 0.99) | (gp_p[:, 2] >= 0.99))
            p_al = np.where(gp_p[:, 2] >= 0.99, 1, 0)
            imp_opp_best = int((best_hap[p_hom] != p_al[p_hom]).sum())
            imp_opp_other = int((other_hap[p_hom] != p_al[p_hom]).sum())
            raw_vs_imp = p_hom & (roq_m_w[pri] >= 0)
            raw_imp_dis = int((roq_m_w[pri, raw_vs_imp] != p_al[raw_vs_imp]).sum())

            # Gate 3: 500 kb binned profile along core +- 1 Mb to check continuous single-homolog span & phase switches
            b_start = (lo // 500_000 - 2) * 500_000
            b_end = (hi // 500_000 + 3) * 500_000
            focal_beh_idx = [int(np.where(kh_orig == nm)[0][0]) for nm in cand["focal_behar"] if np.any(kh_orig == nm)]
            for b0 in range(b_start, b_end, 500_000):
                b1 = b0 + 500_000
                bm = (w_pos >= b0) & (w_pos < b1)
                if bm.sum() == 0:
                    continue
                mr = bm & (roq_m_w[pri] >= 0)
                mh = bm & np.isfinite(gp_p[:, 0]) & ((gp_p[:, 0] >= 0.99) | (gp_p[:, 2] >= 0.99))
                row_b = {
                    "locus_id": lid, "chrom": chrom, "bin_lo_mb": round(b0 / 1e6, 2), "bin_hi_mb": round(b1 / 1e6, 2),
                    "in_core": int(b1 > lo and b0 < hi),
                    "n_raw": int(mr.sum()),
                    "raw_mm_h0": int((roq_m_w[pri, mr] != h0[mr]).sum()),
                    "raw_mm_h1": int((roq_m_w[pri, mr] != h1[mr]).sum()),
                    "n_imp_hom": int(mh.sum()),
                    "imp_opp_h0": int((h0[mh] != np.where(gp_p[mh, 2] >= 0.99, 1, 0)).sum()),
                    "imp_opp_h1": int((h1[mh] != np.where(gp_p[mh, 2] >= 0.99, 1, 0)).sum()),
                }
                if focal_beh_idx:
                    bi0 = focal_beh_idx[0]
                    gb = kh_on_w[:, bi0]
                    mb = bm & ((gb == 0) | (gb == 2))
                    ab = np.where(gb[mb] == 2, 1, 0)
                    row_b["beh0_id"] = cand["focal_behar"][0]
                    row_b["beh0_n_hom"] = int(mb.sum())
                    row_b["beh0_opp_h0"] = int((h0[mb] != ab).sum())
                    row_b["beh0_opp_h1"] = int((h1[mb] != ab).sum())
                binned_rows.append(row_b)

            # Longest unbroken <=0 opp-hom span between best_hap and primary ROQ GP>=0.99 overlapping core
            p_hom_w = np.isfinite(gp_p[:, 0]) & ((gp_p[:, 0] >= 0.99) | (gp_p[:, 2] >= 0.99))
            p_al_w = np.where(gp_p[:, 2] >= 0.99, 1, 0)
            idx_ph = np.flatnonzero(p_hom_w)
            opp_ph = best_hap[idx_ph] != p_al_w[idx_ph]
            cuts = np.concatenate([[0], np.flatnonzero(opp_ph) + 1, [len(idx_ph)]])
            best_span = (0.0, 0, 0, 0)
            for a_c, b_c in zip(cuts[:-1], cuts[1:]):
                if b_c - a_c < 5:
                    continue
                p_lo = int(w_pos[idx_ph[a_c]]); p_hi = int(w_pos[idx_ph[b_c - 1]])
                if p_hi >= lo and p_lo <= hi:
                    lcm = float(w_cm[idx_ph[b_c - 1]] - w_cm[idx_ph[a_c]])
                    if lcm > best_span[0]:
                        best_span = (lcm, p_lo, p_hi, int(b_c - a_c))

            # Gate 4 & 5: Scan ALL 5,008 phased 1000G haps, ALL 1,774 Behar inds, ALL 272 GH_272 against best_hap on core!
            ref_h = best_hap[core_m]
            hdiff = (kg_gt_win[core_m, :, :] != ref_h[:, None, None]).sum(axis=0)  # (2504, 2)
            # Mask self hap
            hdiff_noself = hdiff.copy()
            hdiff_noself[ti, best_h] = 999999
            hflat = hdiff_noself.ravel()
            hord = np.argsort(hflat)
            n_core_snps = int(core_m.sum())
            min_other_1kg = int(hflat[hord[0]])
            min_other_1kg_pct = 100.0 * min_other_1kg / n_core_snps
            # Count near-identical 1000G haps (<= 1% diffs across core)
            thr_1pct = max(3, int(round(0.01 * n_core_snps)))
            near_1kg_all = int((hflat <= thr_1pct).sum())
            eur_h_mask = np.repeat(eur_m, 2)
            near_1kg_eur = int((hflat[eur_h_mask] <= thr_1pct).sum())
            ibs_h_mask = np.repeat(kg_pops == "IBS", 2)
            min_ibs_1kg = int(hflat[ibs_h_mask].min())
            for rk in range(10):
                fi = int(hord[rk])
                si, hi_h = fi // 2, fi % 2
                top_1kg_rows.append({
                    "locus_id": lid, "target_id": tid, "best_hap": f"hap{best_h}", "rank": rk + 1,
                    "match_id": kg_samps[si], "match_pop": kg_pops[si], "match_hap": f"hap{hi_h}",
                    "diffs": int(hflat[fi]), "n_snps": n_core_snps,
                    "diff_pct": round(100.0 * hflat[fi] / n_core_snps, 3),
                })

            # Behar scan on core
            cm_kh = core_m & kh_valid
            n_beh_core = int(cm_kh.sum())
            hh_kh = best_hap[cm_kh]
            kh_sub = kh_on_w[cm_kh, :]
            opp_beh = (((hh_kh[:, None] == 0) & (kh_sub == 2)) | ((hh_kh[:, None] == 1) & (kh_sub == 0))).sum(axis=0)
            ord_beh = np.argsort(opp_beh)
            beh_jew_le1 = int((opp_beh[kh_jew_m] <= 1).sum())
            beh_nonjew_le1 = int((opp_beh[kh_nonjew_m] <= 1).sum())
            beh_nonjew_min = int(opp_beh[kh_nonjew_m].min())
            beh_jew_min = int(opp_beh[kh_jew_m].min())
            for rk in range(15):
                ci = int(ord_beh[rk])
                top_beh_rows.append({
                    "locus_id": lid, "target_id": tid, "best_hap": f"hap{best_h}", "rank": rk + 1,
                    "behar_id": kh_orig[ci], "behar_pop": kh_pop[ci], "behar_group": kh_grp[ci],
                    "opp_hom": int(opp_beh[ci]), "n_snps": n_beh_core,
                })

            # Focal Behar pairwise check against ROQ GP>=0.99 & each other
            for bnm in cand["focal_behar"]:
                if not np.any(kh_orig == bnm):
                    continue
                bi = int(np.where(kh_orig == bnm)[0][0])
                gb = kh_on_w[:, bi]
                # best_hap vs behar
                ob_h = int((((best_hap[cm_kh] == 0) & (gb[cm_kh] == 2)) | ((best_hap[cm_kh] == 1) & (gb[cm_kh] == 0))).sum())
                ob_o = int((((other_hap[cm_kh] == 0) & (gb[cm_kh] == 2)) | ((other_hap[cm_kh] == 1) & (gb[cm_kh] == 0))).sum())
                # ROQ GP>=0.99 vs behar
                m_rb = cm_kh & p_hom & (gb >= 0)
                opp_rb = int((((p_al[m_rb] == 0) & (gb[m_rb] == 2)) | ((p_al[m_rb] == 1) & (gb[m_rb] == 0))).sum())
                # Longest 0-opp span of best_hap vs behar overlapping core
                mb_hom = kh_valid & ((gb == 0) | (gb == 2))
                idx_bh = np.flatnonzero(mb_hom)
                opp_bh = best_hap[idx_bh] != np.where(gb[idx_bh] == 2, 1, 0)
                bcuts = np.concatenate([[0], np.flatnonzero(opp_bh) + 1, [len(idx_bh)]])
                bspan = (0.0, 0, 0)
                for a_c, b_c in zip(bcuts[:-1], bcuts[1:]):
                    if b_c - a_c < 3:
                        continue
                    plo, phi = int(w_pos[idx_bh[a_c]]), int(w_pos[idx_bh[b_c - 1]])
                    if phi >= lo and plo <= hi:
                        lcm = float(w_cm[idx_bh[b_c - 1]] - w_cm[idx_bh[a_c]])
                        if lcm > bspan[0]:
                            bspan = (lcm, plo, phi)
                pair_rows.append({
                    "locus": lid, "chrom": chrom, "span": f"{lo}-{hi}",
                    "sample_a": f"{tid}_hap{best_h}", "sample_b": bnm,
                    "best_haps": f"opp_best={ob_h};opp_other={ob_o};opp_roq99={opp_rb}",
                    "min_diffs": ob_h, "n_snps": n_beh_core,
                    "diff_pct": round(bspan[0], 3),  # store 0-opp cM span in diff_pct column for focal behar
                })

            # GH_272 scan on core
            cm_gh = core_m & gh_valid
            hh_gh = best_hap[cm_gh]
            gh_sub = gh_on_w[cm_gh, :]
            opp_gh = (((hh_gh[:, None] == 0) & (gh_sub == 2)) | ((hh_gh[:, None] == 1) & (gh_sub == 0))).sum(axis=0)
            gh_le1 = int((opp_gh <= 1).sum())
            gh_min = int(opp_gh.min())

            # Gate 2: Symmetric single-copy likelihood
            # If focal Behar carriers have <= 1 opp_hom (or for L2 dual-ancient ROQ2 x ROQ13), run exact symmetric LLR!
            if lid.startswith("L2a") or lid.startswith("L2b"):
                ri_r13 = int(np.where(roq_ids == "ROQ13")[0][0])
                j_thin = compute_dual_anc_copy_llrs(roq_m_w[pri], roq_m_w[ri_r13], h0, h1, best_h, w_af_eur, w_cm, core_m, 0.05)
                j_tv = compute_dual_anc_copy_llrs(roq_m_w[pri], roq_m_w[ri_r13], h0, h1, best_h, w_af_eur, w_cm, core_m & w_tv, 0.0)
                j_mode = "dual_anc_ROQ2_ROQ13"
            elif focal_beh_idx:
                # Use focal Behar carrier(s) with <= 1 opp in core if any, else first focal Behar carrier
                use_bi = [bi for bi in focal_beh_idx if opp_beh[bi] <= 1]
                if not use_bi:
                    use_bi = [focal_beh_idx[0]]
                bgs = [kh_on_w[:, bi] for bi in use_bi]
                # Strict interior for L1 boundary SNP 240,217,116? Keep exact [lo, hi) or [lo, hi] uniformly!
                # Use [lo, hi] identically across ALL loci for fair pre-registered scoring!
                j_thin = compute_joint_copy_llrs(roq_m_w[pri], h0, h1, best_h, bgs, w_af_eur, w_cm, core_m & kh_valid, 0.05)
                j_tv = compute_joint_copy_llrs(roq_m_w[pri], h0, h1, best_h, bgs, w_af_eur, w_cm, core_m & kh_valid & w_tv, 0.0)
                j_mode = "raw_anc+behar:" + ",".join(kh_orig[bi] for bi in use_bi)
            else:
                j_thin = {"n": 0, "llr_1v_opp_anc": np.nan, "llr_1v_opp_mod": np.nan, "llr_1v_sep_mod": np.nan, "llr_1v_indep": np.nan}
                j_tv = j_thin.copy()
                j_mode = "single_anc_only"

            # Evaluate 5 pre-registered gates
            rb = res_m["r0"] if best_h == 0 else res_m["r1"]
            zb = res_m["z0"] if best_h == 0 else res_m["z1"]
            rbtv = res_m["r0_tv"] if best_h == 0 else res_m["r1_tv"]
            llr_raw_b = res_m["llr0_all"] if best_h == 0 else res_m["llr1_all"]
            llr_raw_o = res_m["llr1_all"] if best_h == 0 else res_m["llr0_all"]
            llr_raw_th = res_m["llr0_th"] if best_h == 0 else res_m["llr1_th"]
            llr_raw_tv = res_m["llr0_tv"] if best_h == 0 else res_m["llr1_tv"]

            # Separate library check: do WGS and capture both favor best_h?
            wgs_ev = eval_raw_roq(pri, roq_wgs_w, roq_wgs_bg)
            cap_ev = eval_raw_roq(pri, roq_cap_w, roq_cap_bg)
            wgs_ok = True if wgs_ev is None else ((wgs_ev["llr0_all"] > wgs_ev["llr1_all"]) if best_h == 0 else (wgs_ev["llr1_all"] > wgs_ev["llr0_all"]))
            cap_ok = True if cap_ev is None else ((cap_ev["llr0_all"] > cap_ev["llr1_all"]) if best_h == 0 else (cap_ev["llr1_all"] > cap_ev["llr0_all"]))

            g1 = (rb < 0.65) and (zb >= 3.0) and (llr_raw_tv > 0.0) and wgs_ok and cap_ok
            g2 = (not np.isnan(j_thin["llr_1v_opp_anc"])) and (j_thin["llr_1v_opp_anc"] > 5.0) and (j_thin["llr_1v_opp_mod"] > 5.0) and (j_thin["llr_1v_sep_mod"] > 5.0) and (j_tv["llr_1v_opp_anc"] > 0.0) and (j_tv["llr_1v_opp_mod"] > 0.0)
            g3 = (best_span[0] >= 4.0) and (min(cm_1kg, cm_b37) >= 4.0) and (imp_opp_best <= 2)
            g4 = (beh_jew_le1 >= 1) or (gh_le1 >= 1)
            eur_freq_1kg = near_1kg_eur / (2.0 * int(eur_m.sum()))
            glob_freq_1kg = near_1kg_all / (2.0 * len(kg_samps) - 1.0)
            beh_nj_freq = beh_nonjew_le1 / max(int(kh_nonjew_m.sum()), 1)
            g5 = (eur_freq_1kg < 0.005) and (glob_freq_1kg < 0.005) and (beh_nj_freq < 0.005)

            verdict = "PASS_ALL_5_GATES" if (g1 and g2 and g3 and g4 and g5) else "FAIL_" + "_".join(
                f"G{k}" for k, ok in enumerate([g1, g2, g3, g4, g5], 1) if not ok
            )

            summary_rows.append({
                "locus_id": lid, "chrom": chrom, "core_lo": lo, "core_hi": hi,
                "cm_1kg": round(cm_1kg, 2), "cm_b37": round(cm_b37, 2),
                "target_id": tid, "target_pop": cand["target_pop"], "best_hap": f"hap{best_h}",
                "primary_roq": proq,
                "raw_n": res_m["n_all"], "raw_tv_n": res_m["n_tv"],
                "raw_ratio_best": round(rb, 3), "raw_z_best": round(zb, 2),
                "raw_tv_ratio_best": round(rbtv, 3),
                "raw_llr_best": round(llr_raw_b, 2), "raw_llr_other": round(llr_raw_o, 2),
                "raw_llr_thin": round(llr_raw_th, 2), "raw_llr_tv": round(llr_raw_tv, 2),
                "wgs_cap_agree": int(wgs_ok and cap_ok),
                "imp_gp99_opp_best": imp_opp_best, "imp_gp99_opp_other": imp_opp_other,
                "raw_vs_imp_disagree": f"{raw_imp_dis}/{int(raw_vs_imp.sum())}",
                "unbroken_0opp_cm": round(best_span[0], 2),
                "unbroken_0opp_bp": f"{best_span[1]}-{best_span[2]}",
                "joint_mode": j_mode,
                "joint_thin_1v_opp_anc": round(j_thin["llr_1v_opp_anc"], 2) if not np.isnan(j_thin["llr_1v_opp_anc"]) else "NA",
                "joint_thin_1v_opp_mod": round(j_thin["llr_1v_opp_mod"], 2) if not np.isnan(j_thin["llr_1v_opp_mod"]) else "NA",
                "joint_thin_1v_sep_mod": round(j_thin["llr_1v_sep_mod"], 2) if not np.isnan(j_thin["llr_1v_sep_mod"]) else "NA",
                "joint_tv_1v_opp_anc": round(j_tv["llr_1v_opp_anc"], 2) if not np.isnan(j_tv["llr_1v_opp_anc"]) else "NA",
                "joint_tv_1v_opp_mod": round(j_tv["llr_1v_opp_mod"], 2) if not np.isnan(j_tv["llr_1v_opp_mod"]) else "NA",
                "kg_min_other_diffs": f"{min_other_1kg}/{n_core_snps} ({min_other_1kg_pct:.2f}%)",
                "kg_min_ibs_diffs": min_ibs_1kg,
                "kg_near1pct_all": near_1kg_all, "kg_near1pct_eur": near_1kg_eur,
                "behar_jew_le1": beh_jew_le1, "behar_jew_min": beh_jew_min,
                "behar_nonjew_le1": beh_nonjew_le1, "behar_nonjew_min": beh_nonjew_min,
                "gh272_le1": gh_le1, "gh272_min": gh_min,
                "G1_raw": int(g1), "G2_copy": int(g2), "G3_span": int(g3), "G4_jew": int(g4), "G5_rare": int(g5),
                "verdict": verdict,
            })

            # Save phased core haplotype vector for Audits 6 (GSE21248) and 7 (AADR ancient Med)
            saved_haps[f"{lid}_pos"] = w_pos[core_m]
            saved_haps[f"{lid}_ref"] = w_ref[core_m]
            saved_haps[f"{lid}_alt"] = w_alt[core_m]
            saved_haps[f"{lid}_hap"] = best_hap[core_m]
            saved_haps[f"{lid}_af"] = w_af_eur[core_m]
            saved_haps[f"{lid}_tv"] = w_tv[core_m]
            saved_haps[f"{lid}_chrom"] = np.array([chrom], dtype=np.int32)

            print(f"  [{lid}] best=hap{best_h} | raw_ratio={rb:.3f} (Z={zb:+.2f}, TV={rbtv:.3f}, LLR_tv={llr_raw_tv:+.2f}) "
                  f"| 0opp={best_span[0]:.2f}cM (imp_opp={imp_opp_best}/{imp_opp_other}) "
                  f"| 1KG_#2={min_other_1kg}/{n_core_snps} ({min_other_1kg_pct:.1f}%) "
                  f"| Behar jew<=1:{beh_jew_le1} (min={beh_jew_min}), nj<=1:{beh_nonjew_le1} (min={beh_nonjew_min}) "
                  f"| GH272<=1:{gh_le1} (min={gh_min}) => {verdict}")

    pd.DataFrame(summary_rows).to_csv(args.out_dir / "loci_summary.tsv", sep="\t", index=False)
    pd.DataFrame(binned_rows).to_csv(args.out_dir / "loci_binned_profiles.tsv", sep="\t", index=False)
    pd.DataFrame(lib_rows).to_csv(args.out_dir / "loci_library_replication.tsv", sep="\t", index=False)
    pd.DataFrame(map_rows).to_csv(args.out_dir / "loci_map_crosscheck.tsv", sep="\t", index=False)
    pd.DataFrame(top_1kg_rows).to_csv(args.out_dir / "loci_top_carriers_1000g.tsv", sep="\t", index=False)
    pd.DataFrame(top_beh_rows).to_csv(args.out_dir / "loci_top_carriers_behar.tsv", sep="\t", index=False)
    pd.DataFrame(pair_rows).to_csv(args.out_dir / "loci_pairwise_edges.tsv", sep="\t", index=False)
    np.savez_compressed(args.work_dir / "candidate_phased_haps.npz", **saved_haps)
    print("\nSaved all outputs to", args.out_dir)


if __name__ == "__main__":
    main()
