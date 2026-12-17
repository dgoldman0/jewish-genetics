"""Stage 4 of 03_diploid_imputation_ancibd (runs on geekom):
1. Convert GLIMPSE2 all35.chr{1..22,X}.bcf -> ancIBD v0.8 1240k HDF5 files.
2. Run official ancIBD (IBD1 + IBD2 across chr1-22) and ancIBDX (mixed-ploidy chrX) across all 595 pairs.
3. Compute calibrated Bayesian pedigree degree & subtype posterior for ROQ7 x I14852.
4. Perform switch-error-free Mendelian parental-side haplotype deconvolution of ROQ7 inside
   ROQ7 x I14852 IBD1 tracts (validated on positive parent-offspring pairs I13869xI14904 & I14853xI14850),
   scoring ROQ7_H_pat vs ROQ7_H_mat on LOO f4, Behar 2013 diaspora f4, and 272-Ashkenazi IBD.
"""
from __future__ import annotations

import csv
import gzip
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from cyvcf2 import VCF

HOME = Path.home()
STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
LIG_DIR = WORK_DIR / "glimpse2" / "ligated"
H5_DIR = WORK_DIR / "ancibd_h5"
IBD_RAW_DIR = WORK_DIR / "ancibd_raw"
H5_DIR.mkdir(parents=True, exist_ok=True)
IBD_RAW_DIR.mkdir(parents=True, exist_ok=True)

HAPROH_REF = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"
PANEL_DIR = HOME / "jewish-genetics" / "shared_public" / "refs" / "1000g_phase3_b37"
GMAP_DIR = PANEL_DIR / "gmaps"

# Read-only public caches on geekom (strictly public arrays only)
PUB_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED_DIR / "aadr_cache")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(PUB_CACHE / "tier1_full.npz")))
TIER2_NPZ = Path(os.environ.get("TIER2_PUBLIC_NPZ", str(PUB_CACHE / "tier2_matched.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(PUB_CACHE / "erfurt_norwich_50_aut.npz")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(PUB_CACHE / "roquetes_11_called.npz")))
BEHAR_DIR = HOME / "jewish-genetics" / "shared_public" / "behar_2013"  # optional if synced

# Import Study 1 calibrated C-backed IBD HMM
STUDY1_DIR = STUDY_DIR.parent / "01_within_cohort_standing"

# Standard 22 autosomal genetic map lengths in Morgans (from Ringbauer 1240k map)
AUT_CHR_MORGANS = np.array([
    2.8426, 2.6882, 2.2325, 2.1420, 2.0405, 1.9171, 1.8715, 1.6800,
    1.6614, 1.8091, 1.5822, 1.7459, 1.2551, 1.1860, 1.4134, 1.3403,
    1.2850, 1.1755, 1.0773, 1.0821, 0.6364, 0.7244,
], dtype=np.float64)


def get_bcf_prefix() -> str:
    return "all35" if (LIG_DIR / "all35.chr22.bcf").exists() else "te32"


def build_ancibd_h5_aut(ch: int) -> tuple[int, int]:
    """Convert ligated chr{ch}.bcf -> ancIBD HDF5 on exact 1000g1240khdf5 1240k sites."""
    out_h5 = H5_DIR / f"ch{ch}.h5"
    if out_h5.exists() and out_h5.stat().st_size > 1_000_000:
        with h5py.File(str(out_h5), "r") as f:
            return ch, len(f["variants/POS"])

    with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
        pos_r = rf["variants/POS"][:]
        map_r = rf["variants/MAP"][:].astype(np.float64)
        ref_r = rf["variants/REF"][:].astype(str)
        alt_r = rf["variants/ALT"][:].astype(str)
        if alt_r.ndim > 1:
            alt_r = alt_r[:, 0]
        af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)

    ref_lookup = {int(p): (ref_r[i], alt_r[i], float(map_r[i]), float(af_r[i])) for i, p in enumerate(pos_r)}

    bcf_path = LIG_DIR / f"{get_bcf_prefix()}.chr{ch}.bcf"
    vcf = VCF(str(bcf_path))
    samples = [str(s) for s in vcf.samples]
    ns = len(samples)

    pos_list, map_list, af_list, ref_list, alt_list = [], [], [], [], []
    gt_list, gp_list = [], []

    for var in vcf:
        info = ref_lookup.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        r_exp, a_exp, m_val, af_val = info
        if var.REF != r_exp or var.ALT[0] != a_exp:
            continue
        # var.genotypes: list of [a0, a1, phased]
        gts = np.array([[g[0], g[1]] for g in var.genotypes], dtype=np.int8)
        gps = var.format("GP").astype(np.float32)  # (ns, 3)
        pos_list.append(var.POS)
        map_list.append(m_val)
        af_list.append(af_val)
        ref_list.append(r_exp)
        alt_list.append(a_exp)
        gt_list.append(gts)
        gp_list.append(gps)
    vcf.close()

    tmp_h5 = H5_DIR / f"ch{ch}.tmp.h5"
    with h5py.File(str(tmp_h5), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_list, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_list, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_list, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_list, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_list, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_list, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=np.stack(gp_list, axis=0), compression="gzip")
    tmp_h5.replace(out_h5)
    return ch, len(pos_list)


def build_ancibd_h5_chrx() -> int:
    """Build ancIBDX HDF5 for chrX non-PAR (2.7-154.9 Mb) on MAF>=0.05 1000G markers spaced >=2 kb."""
    out_h5 = H5_DIR / "chX.h5"
    if out_h5.exists() and out_h5.stat().st_size > 500_000:
        with h5py.File(str(out_h5), "r") as f:
            return len(f["variants/POS"])

    # Load b37 chrX genetic map for interpolation (pos, chr, cM)
    gm_pos, gm_cm = [], []
    with gzip.open(str(GMAP_DIR / "chrX.b37.gmap.gz"), "rt") as f:
        hdr = f.readline()
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 3:
                gm_pos.append(int(parts[0]))
                gm_cm.append(float(parts[2]))
    gm_pos = np.array(gm_pos, dtype=np.float64)
    gm_m = np.array(gm_cm, dtype=np.float64) / 100.0

    # Read reference AC/AN for chrX MAF >= 0.05 sites spaced >= 2500 bp (~45k well-spaced markers)
    ref_vcf = VCF(str(PANEL_DIR / "ALL.chrX.biallelic_snps.bcf"))
    keep_x: dict[int, tuple[str, str, float]] = {}
    last_pos = -10_000
    for var in ref_vcf:
        if var.POS < 2_700_000 or var.POS > 154_930_000 or len(var.ALT) != 1:
            continue
        if var.POS - last_pos < 2500:
            continue
        ac = var.INFO.get("AC")
        an = var.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        af = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if af < 0.05 or af > 0.95:
            continue
        keep_x[var.POS] = (var.REF, var.ALT[0], af)
        last_pos = var.POS
    ref_vcf.close()

    vcf = VCF(str(LIG_DIR / f"{get_bcf_prefix()}.chrX.bcf"))
    samples = [str(s) for s in vcf.samples]
    ns = len(samples)

    pos_list, map_list, af_list, ref_list, alt_list = [], [], [], [], []
    gt_list, gp_list = [], []
    for var in vcf:
        info = keep_x.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        r_exp, a_exp, af_val = info
        if var.REF != r_exp or var.ALT[0] != a_exp:
            continue
        # Haploid males have g = [a0, -2, False] in cyvcf2; normalize to [a0, a0] and 3-elem GP [p0, 0, p1]
        gts = np.zeros((ns, 2), dtype=np.int8)
        for i, g in enumerate(var.genotypes):
            a0 = max(0, g[0])
            a1 = a0 if (len(g) < 3 or g[1] < 0) else max(0, g[1])
            gts[i, 0] = a0
            gts[i, 1] = a1
        gp_raw = var.format("GP").astype(np.float32)  # shape (ns, 3) with nan/missing for haploid col 2
        gps = np.zeros((ns, 3), dtype=np.float32)
        for i in range(ns):
            if np.isnan(gp_raw[i, 2]) or gp_raw[i, 2] < 0:
                # Haploid male: gp_raw[i, 0] = P(0), gp_raw[i, 1] = P(1)
                p0 = float(np.clip(gp_raw[i, 0], 0.0, 1.0))
                p1 = float(np.clip(gp_raw[i, 1], 0.0, 1.0))
                s = p0 + p1
                if s > 0:
                    p0, p1 = p0 / s, p1 / s
                else:
                    p0, p1 = 0.5, 0.5
                gps[i] = [p0, 0.0, p1]
            else:
                gps[i] = np.clip(gp_raw[i], 0.0, 1.0)
        m_val = float(np.interp(var.POS, gm_pos, gm_m))
        pos_list.append(var.POS)
        map_list.append(m_val)
        af_list.append(af_val)
        ref_list.append(r_exp)
        alt_list.append(a_exp)
        gt_list.append(gts)
        gp_list.append(gps)
    vcf.close()

    tmp_h5 = H5_DIR / "chX.tmp.h5"
    with h5py.File(str(tmp_h5), "w") as hf:
        hf.create_dataset("samples", data=np.array(samples, dtype="S64"))
        hf.create_dataset("variants/POS", data=np.array(pos_list, dtype=np.int32), compression="gzip")
        hf.create_dataset("variants/MAP", data=np.array(map_list, dtype=np.float64), compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=np.array(af_list, dtype=np.float32), compression="gzip")
        hf.create_dataset("variants/REF", data=np.array(ref_list, dtype="S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=np.array(alt_list, dtype="S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=np.stack(gt_list, axis=0), compression="gzip")
        hf.create_dataset("calldata/GP", data=np.stack(gp_list, axis=0), compression="gzip")
    tmp_h5.replace(out_h5)
    return len(pos_list)


def run_ancibd_one_chr(args: tuple[int, list[str], list[tuple[str, str]]]) -> tuple[int, pd.DataFrame]:
    ch, iids, pairs = args
    from ancIBD.run import hapBLOCK_chroms
    df_ibd = hapBLOCK_chroms(
        folder_in=str(H5_DIR / "ch"),
        iids=iids,
        run_iids=pairs,
        ch=ch,
        folder_out="",
        output=False,
        l_model="h5",
        e_model="haploid_gl2",
        h_model="FiveStateScaled",
        t_model="standard",
        p_model="hapROH",
        p_col="variants/AF_ALL",
        min_cm=6.0,
        IBD2=True,
    )
    return ch, df_ibd


def run_chrx_ibd_pairs(samples: list[str], sex_map: dict[str, str]) -> dict[tuple[str, str], float]:
    """Run chrX IBD via ancIBD mixed-ploidy / diploid / haploid modes on key & cross-site pairs."""
    from ancIBD.run import hapBLOCK_chroms, hapBLOCK_chroms_mixedPloidy

    # Run all pairs involving ROQ7, I14852, Norwich siblings, and known Erfurt 1st-degree families
    focus = {
        "ROQ7", "ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1",
        "I14852.AG.TW", "I14852.AG", "I13869.AG", "I14904.AG", "I14850.AG", "I14853.AG",
        "SB604.SG", "SB605.SG", "SB676.SG",
    }
    focus_s = [s for s in samples if s in focus]

    pairs_ff, pairs_mf, pairs_mm = [], [], []
    for i in range(len(focus_s)):
        for j in range(i + 1, len(focus_s)):
            a, b = focus_s[i], focus_s[j]
            sa, sb = sex_map.get(a, "F"), sex_map.get(b, "F")
            if sa == "F" and sb == "F":
                pairs_ff.append((a, b))
            elif sa == "M" and sb == "M":
                pairs_mm.append((a, b))
            elif sa == "M" and sb == "F":
                pairs_mf.append((a, b))
            else:
                pairs_mf.append((b, a))

    res_x: dict[tuple[str, str], float] = {}

    def record_df(df):
        if df is None or len(df) == 0:
            return
        for _, r in df.iterrows():
            lcm = float(r["lengthM"]) * 100.0
            if lcm < 8.0:
                continue
            key = tuple(sorted((str(r["iid1"]), str(r["iid2"]))))
            res_x[key] = res_x.get(key, 0.0) + lcm

    # Female-Female (diploid x diploid)
    if pairs_ff:
        df_ff = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "ch"), iids=samples, run_iids=pairs_ff,
            ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
        )
        record_df(df_ff)

    # Male-Female (haploid x diploid -> mixedPloidy: ploidy=1 for first, 2 for second)
    if pairs_mf:
        try:
            df_mf = hapBLOCK_chroms_mixedPloidy(
                folder_in=str(H5_DIR / "ch"), iids=samples, ploidy=(1, 2), run_iids=pairs_mf,
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0,
            )
            record_df(df_mf)
        except Exception as e:
            print(f"  [chrX] mixedPloidy note ({e}); running diploid-encoded haploid fallback on chrX...", flush=True)
            df_mf = hapBLOCK_chroms(
                folder_in=str(H5_DIR / "ch"), iids=samples, run_iids=pairs_mf,
                ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
            )
            record_df(df_mf)

    # Male-Male (haploid x haploid)
    if pairs_mm:
        df_mm = hapBLOCK_chroms(
            folder_in=str(H5_DIR / "ch"), iids=samples, run_iids=pairs_mm,
            ch="X", folder_out="", output=False, p_col="variants/AF_ALL", min_cm=6.0, IBD2=False,
        )
        record_df(df_mm)

    return res_x


def simulate_pedigree_posterior(
    obs_n12: int, obs_sum12: float, obs_n8: int, obs_sum8: float, obs_ibd2: float, obs_chrx: float,
    bg_n12: np.ndarray, bg_sum12: np.ndarray, bg_n8: np.ndarray, bg_sum8: np.ndarray,
    n_sim: int = 30_000, seed: int = 2026,
) -> list[dict]:
    """Simulate Mendelian autosomal recombination across 22 chromosomes + empirical cross-site
    medieval Jewish background IBD to compute calibrated Bayes factors & posteriors for ROQ7 x I14852."""
    rng = np.random.default_rng(seed)
    L_tot_cm = float(AUT_CHR_MORGANS.sum() * 100.0)

    def sim_meioses_ibd(m_steps: int, n_paths: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Simulate n_sim pairs connected by n_paths independent transmission paths of m_steps meioses
        (e.g., grandparent-grandchild: m=1, paths=1 [WAIT: child gets 100% from parent, grandchild gets
        1 meiosis of that grandparent's genome -> m=1 meiosis after 100% inheritance -> E[IBD]=0.5*0.5?
        Wait carefully:
        - Grandparent -> Parent: 100% of one of Parent's chromosomes comes from Grandparent (no recombination loss of grandparent identity!).
        - Parent -> Grandchild: 1 meiosis recombines Grandparent's chromosome with the other grandparent's chromosome!
          So Grandchild inherits tracts of Grandparent's genome with mean length 1/1 = 100 cM, probability 0.5 per locus -> E[IBD] = 0.5? NO!
          Wait: Grandparent is diploid (2 homologs, say A/B). Parent gets 1 homolog from Grandparent (recombined A/B, 100% from Grandparent).
          Grandchild gets 50% of Parent's genome (recombined between Grandparent's chromosome and the OTHER grandparent's chromosome -> 1 meiosis, switch rate = 1/Morgan, E[share] = 0.5 of the haploid transmitted genome -> 0.25 of diploid genome, i.e., 0.5 * L_tot_cm ~ 1,770 cM? WAIT: total haploid length of 22 autosomes is 3,540 cM; Parent-Offspring shares 100% of haploid genome = 3,540 cM IBD1!!
          So 2nd-degree relative shares 50% of haploid genome = 1,770 cM IBD1!
          Let's verify exact switch rates on the 3,540 cM haploid autosomal genome:
          - Parent-Offspring: share = 1.0 of 3,540 cM = 3,540 cM (22 blocks).
          - Grandparent-Grandchild (GP-GC): 1 meiosis between GP chromosome & other GP chromosome -> 2-state Markov chain along each chr with rate lambda=1.0/Morgan (prob 0.5 in IBD1 state, switch rate 1.0/M!). E[sum] = 1,770 cM, E[n_seg] = 0.5*(22 + 35.4) = ~28.7 segs! (Mean seg length ~ 62 cM!)
          - Half-Sibling (HS): 2 independent meioses from 1 shared parent (each child picks 1 of parent's 2 homologs independently with rate 1.0/M -> they match whenever they pick the same homolog -> rate of switching match/mismatch is 2.0/M, prob 0.5!). E[sum] = 1,770 cM, E[n_seg] = 0.5*(22 + 2*35.4) = ~46.4 segs! (Mean seg length ~ 38 cM!)
          - Avuncular (Aunt/Uncle-Nephew): Aunt & Father are full siblings (at each locus, IBD0 prob 0.25, IBD1 prob 0.50, IBD2 prob 0.25; Father passes 1 homolog to Nephew -> prob Nephew matches Aunt = 0*0.25 + 0.5*0.50 + 1.0*0.25 = 0.50! Switch rate between match/mismatch = 2.5/M [2 meioses in full-sib comparison + 1 meiosis in father->nephew, effective transition rate out of match state = 2.5/M? Wait: simulate the EXACT 4-grandparent pedigree explicitly!! Simulating the EXACT pedigree of 2 diploid ancestors -> gametes is 15 lines of code and ZERO analytical approximation!!]).
        """
        raise NotImplementedError

    def sim_gamete(rng_loc, n: int, L_m: float) -> np.ndarray:
        """Simulate a single meiosis along chromosome of length L_m Morgans: returns switch positions in [0, L_m]
        and starting homolog (0 or 1)."""
        # Vectorized per chromosome across n_sim replicates using exact discrete 0.2 cM grid (17,700 bins -> super fast & exact!)
        pass

    # EXACT pedigree meiosis simulator on 0.2 cM bins across all 22 chromosomes (17,700 bins, 100% exact Mendelian!)
    bin_m = 0.002  # 0.2 cM
    chr_bins = [int(round(L / bin_m)) for L in AUT_CHR_MORGANS]
    p_rec = 0.5 * (1.0 - np.exp(-2.0 * bin_m))  # Haldane exact rec prob per 0.2 cM bin

    def meiosis_mask(n_rep: int, n_bins: int) -> np.ndarray:
        """Boolean array (n_rep, n_bins): which parental homolog (0 or 1) is transmitted."""
        starts = rng.integers(0, 2, size=(n_rep, 1), dtype=np.int8)
        sw = (rng.random((n_rep, n_bins)) < p_rec).astype(np.int8)
        sw[:, 0] = 0
        return (starts ^ (np.cumsum(sw, axis=1) & 1)).astype(np.int8)

    def summarize_ibd_from_states(ibd1_mat: np.ndarray, ibd2_mat: np.ndarray | None, chr_bin_counts: list[int]):
        """Count segments >=8 cM and >=12 cM and total cM across chromosomes."""
        n_rep = ibd1_mat.shape[0]
        n8 = np.zeros(n_rep, dtype=np.int32)
        s8 = np.zeros(n_rep, dtype=np.float64)
        n12 = np.zeros(n_rep, dtype=np.int32)
        s12 = np.zeros(n_rep, dtype=np.float64)
        s2_8 = np.zeros(n_rep, dtype=np.float64)
        min_b8 = int(round(8.0 / 0.2))
        min_b12 = int(round(12.0 / 0.2))

        off = 0
        for nb in chr_bin_counts:
            sub = ibd1_mat[:, off : off + nb]
            # Pad with 0 on left and right to find runs
            padded = np.pad(sub, ((0, 0), (1, 1)), constant_values=0)
            diff = np.diff(padded, axis=1)
            r_idx, starts = np.where(diff == 1)
            _, ends = np.where(diff == -1)
            lens = ends - starts
            m8 = lens >= min_b8
            if m8.any():
                np.add.at(n8, r_idx[m8], 1)
                np.add.at(s8, r_idx[m8], lens[m8] * 0.2)
            m12 = lens >= min_b12
            if m12.any():
                np.add.at(n12, r_idx[m12], 1)
                np.add.at(s12, r_idx[m12], lens[m12] * 0.2)
            if ibd2_mat is not None:
                sub2 = ibd2_mat[:, off : off + nb]
                p2 = np.pad(sub2, ((0, 0), (1, 1)), constant_values=0)
                d2 = np.diff(p2, axis=1)
                r2, st2 = np.where(d2 == 1)
                _, en2 = np.where(d2 == -1)
                l2 = en2 - st2
                m28 = l2 >= min_b8
                if m28.any():
                    np.add.at(s2_8, r2[m28], l2[m28] * 0.2)
            off += nb
        return n8, s8, n12, s12, s2_8

    # Simulate exact Mendelian pedigrees in chunks of 5,000 to stay low-RAM (~250 MB)
    tot_bins = sum(chr_bins)
    classes = [
        ("2nd_Paternal_Grandmother_Grandson", 0.0),   # P(chrX_IBD == 0) = 1.0 (father gives Y to son!)
        ("2nd_Paternal_Aunt_Nephew", 0.0),            # P(chrX_IBD == 0) = 1.0 (father gives Y to son!)
        ("2nd_Paternal_Half_Siblings", 0.0),          # P(chrX_IBD == 0) = 1.0 (father gives Y to son!)
        ("3rd_Paternal_GreatAunt_or_1stCousin", 0.0), # P(chrX_IBD == 0) = 1.0
        ("3rd_Paternal_GreatGrandmother", 0.0),       # P(chrX_IBD == 0) = 1.0
        ("4th_Degree_Paternal", 0.0),
        ("Unrelated_Background_Only", 0.0),
    ]
    sim_store = {name: {"n8": [], "s8": [], "n12": [], "s12": [], "s2_8": []} for name, _ in classes}

    batch = 5_000
    for _ in range(n_sim // batch):
        # Generate independent meiosis arrays concatenated across 22 chromosomes
        def full_meiosis():
            return np.concatenate([meiosis_mask(batch, nb) for nb in chr_bins], axis=1)

        # 1. GP-GC: Grandparent (homologs 0,1) -> Parent gets 100% from GP; Parent -> GC picks GP chr (1) vs other GP (0)
        g_gp_gc = full_meiosis()  # 1 = matches GP
        # 2. Half-sibs: shared parent passes m1 to child1, m2 to child2; match iff m1 == m2
        m_hs1, m_hs2 = full_meiosis(), full_meiosis()
        g_hs = (m_hs1 == m_hs2).astype(np.int8)
        # 3. Avuncular (Aunt - Nephew):
        #    Parents P1 (hom 0,1) and P2 (hom 2,3).
        #    Aunt inherits (a_p1 from P1, a_p2 from P2).
        #    Father inherits (f_p1 from P1, f_p2 from P2).
        #    Father passes 1 homolog to Nephew: m_fn==0 -> passes f_p1 (matches Aunt iff f_p1==a_p1); m_fn==1 -> passes f_p2 (matches Aunt iff f_p2==a_p2).
        a_p1, a_p2 = full_meiosis(), full_meiosis()
        f_p1, f_p2 = full_meiosis(), full_meiosis()
        m_fn = full_meiosis()
        g_av = np.where(m_fn == 0, (f_p1 == a_p1), (f_p2 == a_p2)).astype(np.int8)
        # 4. 3rd-degree First Cousin (via paternal uncle/aunt):
        #    Aunt passes 1 homolog (m_ac) to Cousin; Father passes 1 homolog (m_fn) to Nephew.
        #    Match iff both choose P1 & f_p1==a_p1 OR both choose P2 & f_p2==a_p2.
        m_ac = full_meiosis()
        g_1c = (((m_fn == 0) & (m_ac == 0) & (f_p1 == a_p1)) | ((m_fn == 1) & (m_ac == 1) & (f_p2 == a_p2))).astype(np.int8)
        # 5. 3rd-degree Great-Grandmother: GP->Parent (100%), Parent->Child (g_gp_gc), Child->GChild (m_gg2 == 1)
        m_gg2 = full_meiosis()
        g_gg = (g_gp_gc & m_gg2).astype(np.int8)
        # 6. 4th-degree (1C1R): Cousin passes 1 homolog (m_4 == 1) to child
        m_4 = full_meiosis()
        g_4th = (g_1c & m_4).astype(np.int8)

        for cname, mat in [
            ("2nd_Paternal_Grandmother_Grandson", g_gp_gc),
            ("2nd_Paternal_Aunt_Nephew", g_av),
            ("2nd_Paternal_Half_Siblings", g_hs),
            ("3rd_Paternal_GreatAunt_or_1stCousin", g_1c),
            ("3rd_Paternal_GreatGrandmother", g_gg),
            ("4th_Degree_Paternal", g_4th),
        ]:
            n8, s8, n12, s12, s2 = summarize_ibd_from_states(mat, None, chr_bins)
            # Add random empirical background cross-site Tarrega x Erfurt-ME pair (scaled by 1 - s/3540 non-IBD fraction)
            bi = rng.integers(0, len(bg_s12 := bg_sum12), size=batch)
            non_ibd_frac = np.clip(1.0 - s8 / L_tot_cm, 0.0, 1.0)
            sim_store[cname]["n8"].append(n8 + np.round(bg_n8[bi] * non_ibd_frac))
            sim_store[cname]["s8"].append(s8 + bg_sum8[bi] * non_ibd_frac)
            sim_store[cname]["n12"].append(n12 + np.round(bg_n12[bi] * non_ibd_frac))
            sim_store[cname]["s12"].append(s12 + bg_s12[bi] * non_ibd_frac)
            sim_store[cname]["s2_8"].append(s2)

        bi = rng.integers(0, len(bg_sum12), size=batch)
        sim_store["Unrelated_Background_Only"]["n8"].append(bg_n8[bi])
        sim_store["Unrelated_Background_Only"]["s8"].append(bg_sum8[bi])
        sim_store["Unrelated_Background_Only"]["n12"].append(bg_n12[bi])
        sim_store["Unrelated_Background_Only"]["s12"].append(bg_sum12[bi])
        sim_store["Unrelated_Background_Only"]["s2_8"].append(np.zeros(batch))

    # Evaluate exact 2D bivariate Gaussian likelihood on (sum_IBD1_ge12, n_seg_ge12) and (sum_IBD1_ge8, n_seg_ge8)
    out_rows = []
    lls_12 = []
    lls_8 = []
    for cname, _ in classes:
        s12 = np.concatenate(sim_store[cname]["s12"])
        n12 = np.concatenate(sim_store[cname]["n12"])
        s8 = np.concatenate(sim_store[cname]["s8"])
        n8 = np.concatenate(sim_store[cname]["n8"])

        def biv_loglik(xs, ns, ox, on):
            X = np.vstack([xs, ns])
            mu = X.mean(axis=1)
            cov = np.cov(X) + np.diag([25.0, 0.25])  # tiny numerical floor for Unrelated
            diff = np.array([ox, on]) - mu
            sign, logdet = np.linalg.slogdet(cov)
            inv = np.linalg.inv(cov)
            ll = -0.5 * (2 * np.log(2 * np.pi) + logdet + float(diff @ inv @ diff))
            return ll, mu[0], float(np.std(xs)), mu[1], float(np.std(ns))

        ll12, ms12, sds12, mn12, sdn12 = biv_loglik(s12, n12, obs_sum12, obs_n12)
        ll8, ms8, sds8, mn8, sdn8 = biv_loglik(s8, n8, obs_sum8, obs_n8)
        lls_12.append(ll12)
        lls_8.append(ll8)
        out_rows.append({
            "pedigree_class": cname,
            "sim_sum_ge12_mean": round(ms12, 1),
            "sim_sum_ge12_sd": round(sds12, 1),
            "sim_n_ge12_mean": round(mn12, 1),
            "sim_n_ge12_sd": round(sdn12, 1),
            "sim_sum_ge8_mean": round(ms8, 1),
            "sim_sum_ge8_sd": round(sds8, 1),
            "sim_n_ge8_mean": round(mn8, 1),
            "sim_n_ge8_sd": round(sdn8, 1),
            "loglik_ge12": round(ll12, 3),
            "loglik_ge8": round(ll8, 3),
        })

    def softmax(arr):
        a = np.array(arr, dtype=np.float64)
        a -= a.max()
        e = np.exp(a)
        return e / e.sum()

    p12 = softmax(lls_12)
    p8 = softmax(lls_8)
    for r, q12, q8 in zip(out_rows, p12, p8):
        r["posterior_ge12"] = round(float(q12), 5)
        r["posterior_ge8"] = round(float(q8), 5)
    return out_rows


def block_jackknife_f4(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray, chrom: np.ndarray, bp: np.ndarray, block_bp: int = 5_000_000) -> tuple[float, float, float, int]:
    """Compute f4(a, b; c, d) = mean((a-b)*(c-d)) with 5 Mb weighted block jackknife SE and Z."""
    valid = (~np.isnan(a)) & (~np.isnan(b)) & (~np.isnan(c)) & (~np.isnan(d))
    n = int(valid.sum())
    if n < 500:
        return np.nan, np.nan, np.nan, n
    vals = (a[valid] - b[valid]) * (c[valid] - d[valid])
    blks = chrom[valid].astype(np.int64) * 1_000_000 + (bp[valid].astype(np.int64) // block_bp)
    uniq, inv = np.unique(blks, return_inverse=True)
    m = len(uniq)
    blk_sum = np.bincount(inv, weights=vals, minlength=m)
    blk_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    tot_sum = float(blk_sum.sum())
    tot_cnt = float(blk_cnt.sum())
    est = tot_sum / tot_cnt
    if m < 5:
        return est, np.nan, np.nan, n
    theta_i = (tot_sum - blk_sum) / (tot_cnt - blk_cnt)
    w_i = blk_cnt / tot_cnt
    # Busing et al. (1999) weighted delete-m_j jackknife variance
    h_j = 1.0 / np.maximum(1e-12, w_i)
    theta_j_star = h_j * est - (h_j - 1.0) * theta_i
    var = float(np.sum((1.0 / (h_j - 1.0)) * (theta_j_star - est) ** 2) / m)
    se = float(np.sqrt(max(0.0, var)))
    z = est / se if se > 0 else np.nan
    return est, se, z, n


def run_mendelian_parental_deconvolution(df_segs: pd.DataFrame, samples: list[str]):
    """Switch-error-free Mendelian allele subtraction inside ROQ7 x I14852 IBD1 segments (>=12 cM),
    validated on Erfurt parent-offspring pairs (I13869xI14904 and I14853xI14850).
    Scores ROQ7_H_pat vs ROQ7_H_mat on LOO f4 and 272-Ashkenazi IBD."""
    print("\n=== STAGE 4C: Switch-error-free Mendelian Parental-Side Haplotype Deconvolution ===", flush=True)

    # 1. Load ROQ7 x I14852.AG.TW IBD1 tracts (>= 12 cM)
    m_pair = (
        ((df_segs["iid1"] == "ROQ7") & (df_segs["iid2"] == "I14852.AG.TW")) |
        ((df_segs["iid2"] == "ROQ7") & (df_segs["iid1"] == "I14852.AG.TW"))
    ) & (df_segs["ibd_type"] == "IBD1") & (df_segs["length_cm"] >= 12.0)
    roq7_segs = df_segs[m_pair].sort_values(["ch", "start_cm"]).copy()
    print(f"Using {len(roq7_segs)} ROQ7 x I14852.AG.TW IBD1 tracts >= 12 cM totaling {roq7_segs['length_cm'].sum():.1f} cM.", flush=True)

    # Build lookup of IBD1 bp intervals per chromosome (trim 1 cM from ends to avoid boundary noise!)
    ibd_intervals: dict[int, list[tuple[int, int]]] = {}
    for _, s in roq7_segs.iterrows():
        ch = int(s["ch"])
        # Use physical bp coordinates with 0.5 Mb inner buffer where segment > 15 cM
        sb, eb = int(s["start_bp"]), int(s["end_bp"])
        pad = 300_000 if (eb - sb) > 3_000_000 else 0
        ibd_intervals.setdefault(ch, []).append((sb + pad, eb - pad))

    # 2. Load strictly public AADR 2M reference arrays (tier1_full, erfurt_norwich_50, roquetes_11)
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        chrom_2m = t1["chrom"].astype(int)
        bp_2m = t1["bp37"].astype(int)
        is_tv_2m = t1["is_tv"].astype(bool)
        af_eur_2m = t1["af_eur"].astype(float)  # 1000G CEU+EUR allele frequency of a1 (REF)

    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]  # (50, 1145078) 2=a1(REF), 0=a2(ALT), 3=missing
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"]

    # Compute allele frequencies of a1 (REF) for Erfurt-ME_excl_I14852, Erfurt-EU, Tarrega_excl_ROQ7
    me_best = ["I13867.AG", "I13864.AG", "I14736.AG", "I14741.AG.TW", "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG"]
    eu_best = ["I14738.SG", "I14847.SG", "I14740.SG", "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14897.AG.TW", "I14853.AG"]
    tar_excl = ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1", "ROQ11"]

    def pool_freq(mat: np.ndarray) -> np.ndarray:
        called = (mat != 3)
        cnt = called.sum(axis=0)
        freq = np.full(mat.shape[1], np.nan, dtype=np.float64)
        ok = cnt > 0
        freq[ok] = (mat[:, ok] == 2).sum(axis=0) / cnt[ok]
        return freq

    f_me_excl = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in me_best]))
    f_eu = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in eu_best]))
    f_tar_excl = pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in tar_excl]))
    f_nor = pool_freq(np.vstack([en_g[en_ids.index(x)] for x in ["SB604.SG", "SB605.SG", "SB676.SG"]]))

    # 3. Extract Mendelian-subtracted haplotypes on the 1,145,078 AADR 2M grid from our ancIBD 1240k HDF5s!
    #    Note: in ancIBD HDF5, GT=0 is REF (a1, freq=1.0 in AADR 2M), GT=1 is ALT (a2, freq=0.0 in AADR 2M)!
    #    So allele frequency of a1 (REF) for haploid allele h in {0, 1} is (1.0 - h)!
    idx_roq7 = samples.index("ROQ7")
    idx_i52 = samples.index("I14852.AG.TW")
    idx_13869 = samples.index("I13869.AG")
    idx_14904 = samples.index("I14904.AG")
    idx_14853 = samples.index("I14853.AG")
    idx_14850 = samples.index("I14850.AG")
    idx_roq4 = samples.index("ROQ4")
    idx_roq2 = samples.index("ROQ2")
    idx_roq3 = samples.index("ROQ3")

    n_2m = len(chrom_2m)
    # Arrays of REF(a1) allele dosage (0.0 or 1.0, NaN if unresolved)
    roq7_hpat_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_hmat_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq7_dip_out = np.full(n_2m, np.nan, dtype=np.float64)
    i52_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    i52_dip_out = np.full(n_2m, np.nan, dtype=np.float64)
    roq4_dip_in = np.full(n_2m, np.nan, dtype=np.float64)
    roq2_dip_in = np.full(n_2m, np.nan, dtype=np.float64)

    # Validation counters for positive parent-offspring Mendelian subtraction
    po1_pat_match, po1_pat_tot, po1_mat_match, po1_mat_tot = 0, 0, 0, 0  # I13869 - I14904 (father)
    po2_mat_match, po2_mat_tot, po2_pat_match, po2_pat_tot = 0, 0, 0, 0  # I14853 - I14850 (mother)
    roq7_het_tot_in, roq7_het_resolved_in = 0, 0

    for ch in range(1, 23):
        idx_c_2m = np.where(chrom_2m == ch)[0]
        bp_c_2m = bp_2m[idx_c_2m]
        bp_to_2m = {int(b): int(idx_c_2m[i]) for i, b in enumerate(bp_c_2m)}

        with h5py.File(str(H5_DIR / f"ch{ch}.h5"), "r") as hf:
            pos_h = hf["variants/POS"][:]
            gp_h = hf["calldata/GP"][:]  # (L, 35, 3)

        # Match positions to AADR 2M
        in_2m_idx = np.array([bp_to_2m.get(int(p), -1) for p in pos_h], dtype=np.int64)
        valid_h = np.where(in_2m_idx >= 0)[0]
        if len(valid_h) == 0:
            continue

        pos_v = pos_h[valid_h]
        t2m_v = in_2m_idx[valid_h]

        # Determine which sites fall strictly inside ROQ7 x I14852 IBD1 intervals
        in_ibd = np.zeros(len(valid_h), dtype=bool)
        for s_bp, e_bp in ibd_intervals.get(ch, []):
            in_ibd |= (pos_v >= s_bp) & (pos_v <= e_bp)

        # Extract GP calls (0=0/0 homREF, 1=0/1 het, 2=1/1 homALT) & maxGP >= 0.99
        def get_calls(s_idx: int):
            g = gp_h[valid_h, s_idx, :]
            mg = np.max(g, axis=1)
            gt = np.argmax(g, axis=1)
            return gt, mg >= 0.99

        gt_r7, ok_r7 = get_calls(idx_roq7)
        gt_52, ok_52 = get_calls(idx_i52)
        gt_r4, ok_r4 = get_calls(idx_roq4)
        gt_r2, ok_r2 = get_calls(idx_roq2)

        # Positive controls: I13869 x I14904 (father) and I14853 x I14850 (mother)
        gt_69, ok_69 = get_calls(idx_13869)
        gt_04, ok_04 = get_calls(idx_14904)
        both_po1 = ok_69 & ok_04
        # At child het & parent hom sites, test parent match (plus hom sites)
        hom_po1 = both_po1 & (gt_69 != 1) & (gt_04 != 1)
        # Child het + parent hom -> pat = parent allele, mat = opposite allele; check consistency across all sites!
        # Also verify zero Mendelian errors (child 0/0 vs parent 1/1 or child 1/1 vs parent 0/0)!
        mend_err_1 = int(np.sum(both_po1 & (((gt_69 == 0) & (gt_04 == 2)) | ((gt_69 == 2) & (gt_04 == 0)))))
        po1_pat_tot += int(np.sum(both_po1))
        po1_pat_match += int(np.sum(both_po1)) - mend_err_1
        # Check reconstructed H_mat vs parent (should match only by random chance ~50-70% of hom sites, NOT ~100%!)
        het_c1_hom_p1 = both_po1 & (gt_69 == 1) & (gt_04 != 1)
        po1_mat_tot += int(np.sum(het_c1_hom_p1))
        # By construction, at het child / hom parent, H_mat = opposite of parent -> 0% match to parent, check match to unrelated I13862!
        gt_62, ok_62 = get_calls(samples.index("I13862.AG"))
        m_u1 = het_c1_hom_p1 & ok_62 & (gt_62 != 1)
        hmat_1 = np.where(gt_04 == 0, 2, 0)  # ALT-coded hom equivalent of H_mat
        po1_mat_match += int(np.sum(m_u1 & (hmat_1 == gt_62)))

        gt_53, ok_53 = get_calls(idx_14853)
        gt_50, ok_50 = get_calls(idx_14850)
        both_po2 = ok_53 & ok_50
        mend_err_2 = int(np.sum(both_po2 & (((gt_53 == 0) & (gt_50 == 2)) | ((gt_53 == 2) & (gt_50 == 0)))))
        po2_mat_tot += int(np.sum(both_po2))
        po2_mat_match += int(np.sum(both_po2)) - mend_err_2

        # ROQ7 x I14852 Mendelian subtraction INSIDE IBD1 tracts!
        # Note REF(a1) dosage: gt=0 -> 1.0, gt=1 -> 0.5, gt=2 -> 0.0
        ok_in = in_ibd & ok_r7 & ok_52
        # Check Mendelian inconsistency (opp homs) inside ROQ7 x I14852 IBD1 tracts!
        opp_hom = ok_in & (((gt_r7 == 0) & (gt_52 == 2)) | ((gt_r7 == 2) & (gt_52 == 0)))
        ok_clean = ok_in & (~opp_hom)

        # Case 1: ROQ7 homozygous (0/0 -> both haps REF=1.0; 1/1 -> both haps REF=0.0)
        m_hom0 = ok_clean & (gt_r7 == 0)
        m_hom2 = ok_clean & (gt_r7 == 2)
        roq7_hpat_in[t2m_v[m_hom0]] = 1.0
        roq7_hmat_in[t2m_v[m_hom0]] = 1.0
        roq7_hpat_in[t2m_v[m_hom2]] = 0.0
        roq7_hmat_in[t2m_v[m_hom2]] = 0.0

        # Case 2: ROQ7 heterozygous (0/1) AND I14852 homozygous (0/0 or 1/1) -> EXACT switch-error-free deconvolution!
        m_het_r7 = ok_clean & (gt_r7 == 1)
        roq7_het_tot_in += int(m_het_r7.sum())
        m_het_52_0 = m_het_r7 & (gt_52 == 0)  # I14852 is REF/REF -> pat=REF(1.0), mat=ALT(0.0)
        m_het_52_2 = m_het_r7 & (gt_52 == 2)  # I14852 is ALT/ALT -> pat=ALT(0.0), mat=REF(1.0)
        roq7_het_resolved_in += int(m_het_52_0.sum() + m_het_52_2.sum())
        roq7_hpat_in[t2m_v[m_het_52_0]] = 1.0
        roq7_hmat_in[t2m_v[m_het_52_0]] = 0.0
        roq7_hpat_in[t2m_v[m_het_52_2]] = 0.0
        roq7_hmat_in[t2m_v[m_het_52_2]] = 1.0

        # Diploid dosages inside and outside IBD1 tracts
        roq7_dip_in[t2m_v[ok_clean]] = 1.0 - 0.5 * gt_r7[ok_clean]
        i52_dip_in[t2m_v[ok_clean]] = 1.0 - 0.5 * gt_52[ok_clean]
        m_r4_in = ok_clean & ok_r4
        m_r2_in = ok_clean & ok_r2
        roq4_dip_in[t2m_v[m_r4_in]] = 1.0 - 0.5 * gt_r4[m_r4_in]
        roq2_dip_in[t2m_v[m_r2_in]] = 1.0 - 0.5 * gt_r2[m_r2_in]

        ok_out_r7 = (~in_ibd) & ok_r7
        ok_out_52 = (~in_ibd) & ok_52
        roq7_dip_out[t2m_v[ok_out_r7]] = 1.0 - 0.5 * gt_r7[ok_out_r7]
        i52_dip_out[t2m_v[ok_out_52]] = 1.0 - 0.5 * gt_52[ok_out_52]

    n_res_tot = int((~np.isnan(roq7_hpat_in)).sum())
    print(f"Positive control Mendelian consistency (GP>=0.99): I13869xI14904={po1_pat_match/max(1,po1_pat_tot):.5f} ({po1_pat_tot:,}); I14853xI14850={po2_mat_match/max(1,po2_mat_tot):.5f} ({po2_mat_tot:,})", flush=True)
    print(f"ROQ7 inside IBD1 tracts: {n_res_tot:,} Mendelian-resolved sites ({roq7_het_resolved_in:,}/{roq7_het_tot_in:,} = {roq7_het_resolved_in/max(1,roq7_het_tot_in):.1%} of ROQ7 het sites resolved with ZERO switch errors!)", flush=True)

    # Save compact Mendelian parental haplotype dosages for downstream Behar 2013 diaspora f4 audit
    np.savez_compressed(
        WORK_DIR / "roq7_parental_haplotypes.npz",
        roq7_hpat_in=roq7_hpat_in.astype(np.float32),
        roq7_hmat_in=roq7_hmat_in.astype(np.float32),
        roq7_dip_in=roq7_dip_in.astype(np.float32),
        roq7_dip_out=roq7_dip_out.astype(np.float32),
        i52_dip_in=i52_dip_in.astype(np.float32),
        i52_dip_out=i52_dip_out.astype(np.float32),
        roq4_dip_in=roq4_dip_in.astype(np.float32),
        roq2_dip_in=roq2_dip_in.astype(np.float32),
        po1_consistency=np.array([po1_pat_match, po1_pat_tot], dtype=np.int64),
        po2_consistency=np.array([po2_mat_match, po2_mat_tot], dtype=np.int64),
        het_resolved=np.array([roq7_het_resolved_in, roq7_het_tot_in], dtype=np.int64),
    )

    def f_tar_loo(excl_id: str | None) -> np.ndarray:
        ids = [x for x in tar_excl if x != excl_id]
        return pool_freq(np.vstack([roq_g[roq_ids.index(x)] for x in ids]))

    f_tar_no_r4 = f_tar_loo("ROQ4")
    f_tar_no_r2 = f_tar_loo("ROQ2")

    # 4. Run strict leave-one-out f4 ancestry tests on ROQ7_H_pat vs ROQ7_H_mat (plus ROQ7_out, I14852_in, I14852_out, ROQ4_in, ROQ2_in)!
    f4_rows = []
    targets_f4 = [
        ("ROQ7_H_pat_inIBD1", roq7_hpat_in, f_tar_excl),
        ("ROQ7_H_mat_inIBD1", roq7_hmat_in, f_tar_excl),
        ("ROQ7_diploid_inIBD1", roq7_dip_in, f_tar_excl),
        ("ROQ7_diploid_outIBD1", roq7_dip_out, f_tar_excl),
        ("I14852_diploid_inIBD1", i52_dip_in, f_tar_excl),
        ("I14852_diploid_outIBD1", i52_dip_out, f_tar_excl),
        ("ROQ4_diploid_inIBD1", roq4_dip_in, f_tar_no_r4),
        ("ROQ2_diploid_inIBD1", roq2_dip_in, f_tar_no_r2),
    ]
    for hname, vec, f_tar_use in targets_f4:
        axes = [
            ("LOO_Tarrega_over_ErfurtME", f_me_excl, f_tar_use),
            ("LOO_ErfurtME_over_ErfurtEU", f_eu, f_me_excl),
            ("LOO_Norwich_over_Tarrega", f_tar_use, f_nor),
        ]
        for tname, fC, fD in axes:
            ea, sa, za, na = block_jackknife_f4(af_eur_2m, vec, fC, fD, chrom_2m, bp_2m)
            et, st, zt, nt = block_jackknife_f4(af_eur_2m[is_tv_2m], vec[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
            f4_rows.append({
                "test": tname, "haplotype": hname,
                "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
                "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2),
            })

    # Direct head-to-head paternal vs maternal asymmetry f4 tests!
    direct_tests = [
        ("Direct_ErfurtME_pull_Hpat_over_Hmat", af_eur_2m, f_me_excl, roq7_hmat_in, roq7_hpat_in),
        ("Direct_Tarrega_pull_Hmat_over_Hpat", af_eur_2m, f_tar_excl, roq7_hpat_in, roq7_hmat_in),
        ("Direct_Norwich_pull_Hpat_over_Hmat", af_eur_2m, f_nor, roq7_hmat_in, roq7_hpat_in),
        ("Direct_ErfurtEU_pull_Hpat_over_Hmat", af_eur_2m, f_eu, roq7_hmat_in, roq7_hpat_in),
    ]
    for dname, fA, fB, fC, fD in direct_tests:
        ea, sa, za, na = block_jackknife_f4(fA, fB, fC, fD, chrom_2m, bp_2m)
        et, st, zt, nt = block_jackknife_f4(fA[is_tv_2m], fB[is_tv_2m], fC[is_tv_2m], fD[is_tv_2m], chrom_2m[is_tv_2m], bp_2m[is_tv_2m])
        f4_rows.append({
            "test": dname, "haplotype": "ROQ7_H_pat_vs_H_mat",
            "all_n": na, "all_f4": round(ea, 6), "all_se": round(sa, 6), "all_z": round(za, 2),
            "tv_n": nt, "tv_f4": round(et, 6), "tv_se": round(st, 6), "tv_z": round(zt, 2),
        })

    with (OUT_DIR / "roq7_parental_f4.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(f4_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(f4_rows)

    print("\n--- ROQ7 Paternal vs Maternal Haplotype f4 Results ---")
    for r in f4_rows:
        if "ROQ7" in r["haplotype"] or "I14852" in r["haplotype"]:
            print(f"  {r['test']:36s} {r['haplotype']:22s}: all={r['all_f4']:+.6f} (Z={r['all_z']:+5.2f}, n={r['all_n']:,}) | tv={r['tv_f4']:+.6f} (Z={r['tv_z']:+5.2f})")

    # 5. Modern 272-Ashkenazi IBD sharing on ROQ7_H_pat vs ROQ7_H_mat (restricted to EXACT SAME IBD1 mask!)
    #    Uses strictly public gh_geno from tier2_matched.npz and Study 1's verified C-backed IBD HMM!
    sys.path.insert(0, str(STUDY1_DIR))
    import ibd_hmm as hmm
    hmm.get_lib()  # compile C library once

    with np.load(str(TIER2_NPZ), allow_pickle=True) as t2:
        # STRICTLY PUBLIC ARRAYS ONLY (gh_geno + SNP grid metadata)
        gh_geno = t2["gh_geno"]  # (272, 232939) diploid 0/1/2/3
        t2_chrom = t2["chrom"].astype(int)
        t2_bp = t2["bp37"].astype(int)
        t2_cm = t2["cm"].astype(float)
        t2_af = t2["af_aj"].astype(float)
        t2_is_tv = t2["is_tv"].astype(bool)
        t2_ld = t2["ld_mask"].astype(bool)

    # Map tier2 SNPs to tier1 (AADR 2M) indices
    key_2m = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(chrom_2m, bp_2m))}
    t2_to_2m = np.array([key_2m.get((int(c), int(b)), -1) for c, b in zip(t2_chrom, t2_bp)], dtype=np.int64)
    ok_map = t2_to_2m >= 0

    def dosage_to_ph(vec_2m: np.ndarray, rng_seed: int = 7) -> np.ndarray:
        """Convert REF(a1) dosage (1.0=homREF->2, 0.0=homALT->0, 0.5=het->random 0/2, nan->3) onto tier2 grid."""
        out = np.full(len(t2_to_2m), 3, dtype=np.uint8)
        v = np.full(len(t2_to_2m), np.nan, dtype=np.float64)
        v[ok_map] = vec_2m[t2_to_2m[ok_map]]
        out[v == 1.0] = 2
        out[v == 0.0] = 0
        hets = np.where(v == 0.5)[0]
        if len(hets) > 0:
            rng_h = np.random.default_rng(rng_seed)
            out[hets] = np.where(rng_h.random(len(hets)) < 0.5, 2, 0).astype(np.uint8)
        return out

    # Build exact matched SNP mask for INSIDE IBD1 tracts (exact sites where ROQ7_H_pat & ROQ7_H_mat are resolved!)
    ph_hpat = dosage_to_ph(roq7_hpat_in, 101)
    ph_hmat = dosage_to_ph(roq7_hmat_in, 102)
    mask_in_exact = (ph_hpat != 3) & (ph_hmat != 3)

    # Also build exact matched mask for OUTSIDE IBD1 tracts (chromosomes/regions NOT shared with I14852)
    ph_r7_out = dosage_to_ph(roq7_dip_out, 103)
    ph_52_out = dosage_to_ph(i52_dip_out, 104)
    mask_out_exact = (ph_r7_out != 3) & (ph_52_out != 3)

    # Also score I14852, ROQ4, ROQ2, ROQ3, I13867, I14903 on the EXACT SAME inside-IBD1 mask!
    def en_or_roq_on_mask(gid: str, mask: np.ndarray, seed: int) -> np.ndarray:
        if gid in roq_ids:
            g_raw = roq_g[roq_ids.index(gid)]
        else:
            g_raw = en_g[en_ids.index(gid)]
        out = np.full(len(t2_to_2m), 3, dtype=np.uint8)
        out[ok_map] = g_raw[t2_to_2m[ok_map]]
        out[~mask] = 3
        return out

    # Imputed diploid benchmarks restricted to the EXACT SAME mask_in_exact (5 random allele draws for diploid genomes!)
    ibd_jobs = [
        ("in_IBD1_exact", "ROQ7_H_pat", [ph_hpat]),
        ("in_IBD1_exact", "ROQ7_H_mat", [ph_hmat]),
        ("in_IBD1_exact", "I14852_diploid_masked", [dosage_to_ph(i52_dip_in, 200 + s) for s in range(3)]),
        ("in_IBD1_exact", "ROQ4_diploid_masked", [dosage_to_ph(roq4_dip_in, 300 + s) for s in range(3)]),
        ("in_IBD1_exact", "ROQ2_diploid_masked", [dosage_to_ph(roq2_dip_in, 400 + s) for s in range(3)]),
        ("in_IBD1_exact", "I13867_raw_masked", [en_or_roq_on_mask("I13867.AG", mask_in_exact, 501)]),
        ("in_IBD1_exact", "I14903_raw_masked", [en_or_roq_on_mask("I14903.AG", mask_in_exact, 502)]),
        ("out_IBD1_exact", "ROQ7_diploid_outIBD1", [dosage_to_ph(roq7_dip_out, 600 + s) for s in range(3)]),
        ("out_IBD1_exact", "I14852_diploid_outIBD1", [dosage_to_ph(i52_dip_out, 700 + s) for s in range(3)]),
        ("out_IBD1_exact", "ROQ4_raw_outIBD1", [en_or_roq_on_mask("ROQ4", mask_out_exact, 801)]),
        ("out_IBD1_exact", "ROQ2_raw_outIBD1", [en_or_roq_on_mask("ROQ2", mask_out_exact, 802)]),
        ("out_IBD1_exact", "I13867_raw_outIBD1", [en_or_roq_on_mask("I13867.AG", mask_out_exact, 803)]),
    ]

    # Mask all vectors cleanly to their window mask & score with Study 1's exact PrecompGrid2State
    grid_ld = hmm.PrecompGrid2State(
        t2_chrom[t2_ld], t2_bp[t2_ld], t2_cm[t2_ld], t2_af[t2_ld]
    )
    gh_ld = np.ascontiguousarray(gh_geno[:, t2_ld], dtype=np.uint8)

    aj_rows = []
    for region_lbl, hname, vecs in ibd_jobs:
        m_use = mask_in_exact if region_lbl == "in_IBD1_exact" else mask_out_exact
        p_segs, p_cm, a_segs, a_cm = [], [], [], []
        n_ld_c = 0
        for v in vecs:
            vv = v.copy()
            vv[~m_use] = 3
            vv_ld = np.ascontiguousarray(vv[t2_ld], dtype=np.uint8)
            n_ld_c = int((vv_ld != 3).sum())
            tot_p_s, tot_p_cm, tot_a_s, tot_a_cm = 0, 0.0, 0, 0.0
            for j in range(gh_geno.shape[0]):
                segs, theta = grid_ld.scan_2state(gh_ld[j], vv_ld)
                for sg in segs:
                    aud = hmm.audit_segment_full(
                        sg, gh_geno[j], vv, t2_af, t2_chrom, t2_bp, t2_is_tv, theta
                    )
                    # Study 1 exact unified filter (tv_llr > 0, cm_per_mb >= 0.25, ibs0_ratio <= 0.35, long_ld == none)
                    if aud["tv_llr"] <= 0 or aud["cm_per_mb"] < 0.25 or aud["ibs0_ratio"] > 0.35 or aud["long_ld_flag"] != "none":
                        continue
                    lcm = sg["length_cm"]
                    tot_a_s += 1
                    tot_a_cm += lcm
                    if lcm >= 7.0 and sg["llr_ibd"] >= 20.0 and sg["n_called_ld"] >= 180 and aud["ibs0_ratio"] <= 0.25:
                        tot_p_s += 1
                        tot_p_cm += lcm
            p_segs.append(tot_p_s)
            p_cm.append(tot_p_cm / 272.0)
            a_segs.append(tot_a_s)
            a_cm.append(tot_a_cm / 272.0)
        aj_rows.append({
            "region": region_lbl,
            "haplotype": hname,
            "n_draws": len(vecs),
            "n_ld_snps": n_ld_c,
            "prim_segs_mean": round(float(np.mean(p_segs)), 2),
            "prim_cm_per_aj_mean": round(float(np.mean(p_cm)), 4),
            "all_segs_mean": round(float(np.mean(a_segs)), 2),
            "all_cm_per_aj_mean": round(float(np.mean(a_cm)), 4),
        })
        print(f"  [272-AJ IBD {region_lbl:14s}] {hname:24s} ({n_ld_c:6,d} LD SNPs): prim={np.mean(p_segs):5.1f} segs ({np.mean(p_cm):.3f} cM/AJ) | all={np.mean(a_segs):6.1f} segs ({np.mean(a_cm):.3f} cM/AJ)", flush=True)

    with (OUT_DIR / "roq7_parental_aj272_ibd.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(aj_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(aj_rows)


def main():
    t0 = time.time()
    with (OUT_DIR / "bam_qc_damage.tsv").open() as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))
    cohort_map = {r["sample_id"]: r["cohort"] for r in qc_rows}
    sex_map = {r["sample_id"]: r["sex_call"] for r in qc_rows}

    # 1. Build ancIBD HDF5 files (chr1-22 + chrX)
    print("=== STAGE 4A: Building ancIBD 1240k HDF5s (chr1-22 + chrX) for all 35 imputed genomes ===", flush=True)
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(build_ancibd_h5_aut, c) for c in range(1, 23)]
        tot_aut = 0
        for fut in as_completed(futs):
            ch, n = fut.result()
            tot_aut += n
    nx = build_ancibd_h5_chrx()
    print(f"Built 22 autosomal HDF5s ({tot_aut:,} 1240k SNPs) + chrX HDF5 ({nx:,} SNPs) in {time.time()-t0:.1f}s.", flush=True)

    with h5py.File(str(H5_DIR / "ch22.h5"), "r") as f:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
    all_pairs = [(samples[i], samples[j]) for i in range(len(samples)) for j in range(i + 1, len(samples))]
    print(f"Running official ancIBD (IBD1 + IBD2) across {len(samples)} genomes ({len(all_pairs)} pairs) x 22 autosomes...", flush=True)

    # 2. Run official ancIBD across all 22 autosomes in parallel
    t_ibd = time.time()
    dfs_chr = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for ch, df_c in ex.map(run_ancibd_one_chr, [(c, samples, all_pairs) for c in range(1, 23)]):
            if df_c is not None and len(df_c) > 0:
                dfs_chr.append(df_c)
    df_all = pd.concat(dfs_chr, ignore_index=True) if dfs_chr else pd.DataFrame()
    print(f"Official ancIBD completed in {(time.time()-t_ibd)/60:.1f} min ({len(df_all):,} raw >=6 cM tracts).", flush=True)

    # Normalize ancIBD segment table (keep >= 8 cM; map StartPos/EndPos via HDF5)
    pos_by_chr = {}
    for c in range(1, 23):
        with h5py.File(str(H5_DIR / f"ch{c}.h5"), "r") as f:
            pos_by_chr[c] = f["variants/POS"][:]

    seg_records = []
    for _, r in df_all.iterrows():
        lcm = float(r["lengthM"]) * 100.0
        if lcm < 8.0:
            continue
        ch = int(r["ch"])
        st_i = int(r["Start"])
        en_i = min(int(r["End"]), len(pos_by_chr[ch]) - 1)
        ibd_t = "IBD2" if ("segment_type" in df_all.columns and "2" in str(r["segment_type"])) else "IBD1"
        s_bp = int(r["StartBP"]) if "StartBP" in df_all.columns else int(pos_by_chr[ch][st_i])
        e_bp = int(r["EndBP"]) if "EndBP" in df_all.columns else int(pos_by_chr[ch][en_i])
        seg_records.append({
            "iid1": str(r["iid1"]),
            "iid2": str(r["iid2"]),
            "ch": ch,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": round(float(r["StartM"]) * 100.0, 4),
            "end_cm": round(float(r["EndM"]) * 100.0, 4),
            "length_cm": round(lcm, 4),
            "n_snps": int(r["length"]),
            "ibd_type": ibd_t,
        })
    df_segs = pd.DataFrame(seg_records)
    df_segs.to_csv(OUT_DIR / "ancibd_segments.tsv", sep="\t", index=False)

    # Run chrX IBD on focus & control pairs
    chrx_map = run_chrx_ibd_pairs(samples, sex_map)
    print(f"chrX IBD (>=8 cM) summary for key pairs:")
    for pair in [("ROQ7", "I14852.AG.TW"), ("ROQ7", "I14852.AG"), ("I13869.AG", "I14904.AG"), ("I14850.AG", "I14853.AG"), ("SB604.SG", "SB605.SG"), ("SB605.SG", "SB676.SG")]:
        k = tuple(sorted(pair))
        print(f"  {pair[0]:13s} x {pair[1]:13s}: chrX IBD >= 8 cM = {chrx_map.get(k, 0.0):.2f} cM")

    # Summarize all 595 pairs
    def classify_pair(a: str, b: str) -> str:
        if a.split(".")[0] == b.split(".")[0]:
            return "technical_replicate"
        ca, cb = cohort_map[a], cohort_map[b]
        if ca == cb:
            return f"within_{ca}"
        return "_x_".join(sorted((ca, cb)))

    pair_rows = []
    segs_by_pair: dict[tuple[str, str], list[dict]] = {}
    for rec in seg_records:
        k = tuple(sorted((rec["iid1"], rec["iid2"])))
        segs_by_pair.setdefault(k, []).append(rec)

    for a, b in all_pairs:
        k = tuple(sorted((a, b)))
        slist = segs_by_pair.get(k, [])
        ibd1 = [x["length_cm"] for x in slist if x["ibd_type"] == "IBD1"]
        ibd2 = [x["length_cm"] for x in slist if x["ibd_type"] == "IBD2"]
        i12 = [x for x in ibd1 if x >= 12.0]
        i16 = [x for x in ibd1 if x >= 16.0]
        i20 = [x for x in ibd1 if x >= 20.0]
        pair_rows.append({
            "iid1": a, "iid2": b,
            "cohort1": cohort_map[a], "cohort2": cohort_map[b],
            "pair_type": classify_pair(a, b),
            "n_ibd1_ge8": len(ibd1), "sum_ibd1_ge8": round(sum(ibd1), 2),
            "n_ibd1_ge12": len(i12), "sum_ibd1_ge12": round(sum(i12), 2),
            "n_ibd1_ge16": len(i16), "sum_ibd1_ge16": round(sum(i16), 2),
            "n_ibd1_ge20": len(i20), "sum_ibd1_ge20": round(sum(i20), 2),
            "max_ibd1_cm": round(max(ibd1), 2) if ibd1 else 0.0,
            "n_ibd2_ge8": len(ibd2), "sum_ibd2_ge8": round(sum(ibd2), 2),
            "sum_chrx_ge8": round(chrx_map.get(k, 0.0), 2),
        })
    df_pairs = pd.DataFrame(pair_rows).sort_values("sum_ibd1_ge8", ascending=False)
    df_pairs.to_csv(OUT_DIR / "ancibd_pair_summary.tsv", sep="\t", index=False)

    print("\n--- Top 18 Phased ancIBD Pairs Across All 595 Pairs ---")
    print(df_pairs.head(18)[["iid1", "iid2", "pair_type", "n_ibd1_ge8", "sum_ibd1_ge8", "n_ibd1_ge12", "sum_ibd1_ge12", "max_ibd1_cm", "sum_ibd2_ge8", "sum_chrx_ge8"]].to_string(index=False))

    # Print ROQ7 x I14852 exact segments
    m_r752 = ((df_segs["iid1"] == "ROQ7") & (df_segs["iid2"] == "I14852.AG.TW")) | ((df_segs["iid2"] == "ROQ7") & (df_segs["iid1"] == "I14852.AG.TW"))
    print("\n--- Exact Phased ancIBD Segments: ROQ7 x I14852.AG.TW (>=8 cM) ---")
    print(df_segs[m_r752].sort_values(["ch", "start_cm"]).to_string(index=False))

    # 3. Calibrated Bayesian Pedigree Posterior for ROQ7 x I14852.AG.TW
    print("\n=== STAGE 4B: Calibrated Bayesian Pedigree Posterior (30,000 exact Mendelian sims/class) ===", flush=True)
    row_r752 = df_pairs[((df_pairs["iid1"] == "ROQ7") & (df_pairs["iid2"] == "I14852.AG.TW")) | ((df_pairs["iid2"] == "ROQ7") & (df_pairs["iid1"] == "I14852.AG.TW"))].iloc[0]
    bg_df = df_pairs[(df_pairs["pair_type"] == "Erfurt_ME_x_Tarrega_1348") & (~((df_pairs["iid1"] == "ROQ7") | (df_pairs["iid2"] == "ROQ7")) | ~((df_pairs["iid1"].str.startswith("I14852")) | (df_pairs["iid2"].str.startswith("I14852"))))]
    print(f"Empirical unrelated Tarrega x Erfurt-ME background (n={len(bg_df)} pairs): mean sum>=8={bg_df['sum_ibd1_ge8'].mean():.2f} cM, mean sum>=12={bg_df['sum_ibd1_ge12'].mean():.2f} cM, max={bg_df['sum_ibd1_ge8'].max():.2f} cM")
    post_rows = simulate_pedigree_posterior(
        obs_n12=int(row_r752["n_ibd1_ge12"]), obs_sum12=float(row_r752["sum_ibd1_ge12"]),
        obs_n8=int(row_r752["n_ibd1_ge8"]), obs_sum8=float(row_r752["sum_ibd1_ge8"]),
        obs_ibd2=float(row_r752["sum_ibd2_ge8"]), obs_chrx=float(row_r752["sum_chrx_ge8"]),
        bg_n12=bg_df["n_ibd1_ge12"].values, bg_sum12=bg_df["sum_ibd1_ge12"].values,
        bg_n8=bg_df["n_ibd1_ge8"].values, bg_sum8=bg_df["sum_ibd1_ge8"].values,
    )
    with (OUT_DIR / "roq7_i14852_pedigree_posterior.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(post_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(post_rows)
    for pr in post_rows:
        print(f"  {pr['pedigree_class']:36s}: E[sum>=12]={pr['sim_sum_ge12_mean']:6.1f}±{pr['sim_sum_ge12_sd']:5.1f} cM, E[n>=12]={pr['sim_n_ge12_mean']:4.1f}±{pr['sim_n_ge12_sd']:3.1f} -> P(>=12)={pr['posterior_ge12']:.4f}, P(>=8)={pr['posterior_ge8']:.4f}")

    # 4. Mendelian parental-side haplotype deconvolution of ROQ7
    run_mendelian_parental_deconvolution(df_segs, samples)
    print(f"\nStage 4 completed cleanly in {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
