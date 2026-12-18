#!/usr/bin/env python3
"""
Medieval Tsarfat Study 1 — Stage 1:
  1. Internal Tsarfat homogeneity & cladality (ROQ1, ROQ4, ROQ5, ROQ7, I14852, Norwich_1190 TV)
  2. Kinship-pruned Tsarfat allele-frequency divergence (block-jackknife Hudson F_ST)
  3. Modeling modern Jewish diaspora populations (Behar 2013 khazar3) across the four medieval spheres:
       - Tsarfat  (ROQ1, ROQ4, ROQ5, ROQ7, I14852; kinship-pruned Tsarfat_4_ROQ & Tsarfat_4_I14852)
       - Ashkenaz (Erfurt_ME_core, n=12)
       - Knaan    (Erfurt_EU, n=11)
       - Sepharad (Tarrega_Iberian: ROQ2, ROQ3, ROQ13)
       - Plus Norwich_1190 (SB605.SG, SB676.SG, SB696.SG) on transversions only (bias-free).

Runs on geekom using strictly public pre-staged caches (zero network downloads).
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
MAMBA_BIN = Path.home() / "jewish-genetics/tools/mamba_bio/bin"
os.environ["PATH"] = f"{MAMBA_BIN}:{os.environ.get('PATH', '')}"

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

SHARED = Path.home() / "jewish-genetics/shared_public"
AADR_CACHE = SHARED / "aadr_cache"
KHAZAR_PREFIX = SHARED / "khazar3_1-22_maf0.01mind0.035geno0.005"
KHAZAR_META = SHARED / "khazar3_public_samples.tsv"
TE32_DIR = Path.home() / "jewish-genetics/tarrega_erfurt_kinship/03_diploid_imputation_ancibd/work/glimpse2/ligated"
QPWAVE_BIN = str(MAMBA_BIN / "qpWave")
QPADM_BIN = str(MAMBA_BIN / "qpAdm")
BCFTOOLS_BIN = str(MAMBA_BIN / "bcftools")

# Canonical public medieval cohorts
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

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def is_transversion(a1: str, a2: str) -> bool:
    pair = {a1.upper(), a2.upper()}
    return pair not in ({"A", "G"}, {"C", "T"})


def read_plink_bed(prefix: Path) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    bim = pd.read_csv(f"{prefix}.bim", sep=r"\s+", header=None, names=["chrom", "snp", "cm", "bp", "a1", "a2"])
    fam = pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None, names=["fid", "iid", "pid", "mid", "sex", "pheno"])
    n_ind = len(fam)
    n_snp = len(bim)
    bpr = (n_ind + 3) // 4
    raw = np.fromfile(f"{prefix}.bed", dtype=np.uint8)
    assert raw[0] == 0x6C and raw[1] == 0x1B and raw[2] == 0x01, "Invalid PLINK SNP-major BED"
    mat = raw[3:].reshape(n_snp, bpr)
    # PLINK 2-bit: 00=hom A1 (2), 01=missing (9), 10=het (1), 11=hom A2 (0)
    lut = np.array([2, 9, 1, 0], dtype=np.int8)
    geno = np.empty((n_ind, n_snp), dtype=np.int8)
    for shift in range(4):
        idx = np.arange(shift, n_ind, 4)
        if len(idx):
            codes = (mat[:, : len(idx)] >> (2 * shift)) & 3
            geno[idx, :] = lut[codes].T
    return bim, fam, geno


def load_public_aadr_and_khazar_overlap():
    """
    Overlap strictly public AADR/Tarrega capture-called genotypes (tier1_full + roquetes_11_called)
    with Behar 2013 (khazar3) on GRCh37 (chrom, bp) with strict allele-strand reconciliation.
    """
    print("Loading strictly public AADR + Tarrega + Behar 2013 (khazar3)...", flush=True)
    # 1. Strictly public arrays ONLY from tier1_full.npz
    t1 = np.load(AADR_CACHE / "tier1_full.npz", allow_pickle=True)
    a_chrom = t1["chrom"].astype(np.int32)
    a_bp = t1["bp37"].astype(np.int64)
    a_cm = t1["cm"].astype(np.float64)
    a_istv = t1["is_tv"].astype(bool)
    anc_ids = [str(x) for x in t1["anc_ids"]]
    anc_geno = t1["anc_geno"].astype(np.int8)  # (136, 1145078), 0/2, 3=missing
    anc_geno[anc_geno == 3] = 9
    anc_geno[anc_geno < 0] = 9

    # Read exact alleles at t1["ix"] from AADR 2M .snp (bulletproof against duplicate bp)
    ix = t1["ix"]
    ix_set = set(ix.tolist())
    snp_2m_path = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    by_line = {}
    with snp_2m_path.open() as f:
        for li, line in enumerate(f):
            if li in ix_set:
                parts = line.split()
                by_line[li] = (parts[4].upper(), parts[5].upper(), parts[0])
    aadr_alleles_arr = [by_line[i] for i in ix]

    # Load Tarrega 11 public genotypes
    roq = np.load(AADR_CACHE / "roquetes_11_called.npz", allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_geno = roq["merged_geno"].astype(np.int8)  # (11, 1145078), 0/2, 3=missing
    roq_geno[roq_geno == 3] = 9
    roq_geno[roq_geno < 0] = 9
    print(f"  Loaded AADR tier1 ({len(anc_ids)} public rows) + Tarrega ({len(roq_ids)} rows) on {len(a_bp):,} SNPs", flush=True)

    # Check allele encoding in anc_geno & roq_geno (AADR 2M uses count of col4 [a1] allele: 0/2/9)
    # Verify exact polarity against Behar 2013 allele frequencies!
    bim, fam, kh_geno = read_plink_bed(KHAZAR_PREFIX)
    print(f"  Loaded khazar3: {len(fam)} samples x {len(bim):,} SNPs", flush=True)

    # Index AADR positions
    aadr_idx = {(int(c), int(p)): i for i, (c, p) in enumerate(zip(a_chrom, a_bp))}

    # Match khazar3 SNPs to AADR 2M SNPs (unambiguous non-AT/CG SNPs with exact or complement match)
    keep_kh = []
    keep_aa = []
    flip_aa = []
    snp_meta = []
    for k_i, row in enumerate(bim.itertuples(index=False)):
        key = (int(row.chrom), int(row.bp))
        aa_i = aadr_idx.get(key)
        if aa_i is None:
            continue
        aa1, aa2, rsid = aadr_alleles_arr[aa_i]
        ka1, ka2 = str(row.a1).upper(), str(row.a2).upper()
        # Exclude A/T and C/G strand-ambiguous SNPs
        if {ka1, ka2} in ({"A", "T"}, {"C", "G"}) or {aa1, aa2} in ({"A", "T"}, {"C", "G"}):
            continue
        if (ka1, ka2) == (aa1, aa2) or (ka1, ka2) == (COMPLEMENT[aa1], COMPLEMENT[aa2]):
            flip = False
        elif (ka1, ka2) == (aa2, aa1) or (ka1, ka2) == (COMPLEMENT[aa2], COMPLEMENT[aa1]):
            flip = True
        else:
            continue
        keep_kh.append(k_i)
        keep_aa.append(aa_i)
        flip_aa.append(flip)
        snp_meta.append((rsid, int(row.chrom), float(a_cm[aa_i]), int(row.bp), ka1, ka2, is_transversion(ka1, ka2)))

    keep_kh = np.array(keep_kh, dtype=np.int64)
    keep_aa = np.array(keep_aa, dtype=np.int64)
    flip_aa = np.array(flip_aa, dtype=bool)
    meta_df = pd.DataFrame(snp_meta, columns=["rsid", "chrom", "cm", "bp", "a1", "a2", "is_tv"])
    print(f"  Matched {len(meta_df):,} unambiguous SNPs ({int(meta_df['is_tv'].sum()):,} transversions) between AADR 2M and khazar3", flush=True)

    # Slice genotypes and align polarity to khazar3 A1 dosage (0/1/2, 9=missing)
    kh_sub = kh_geno[:, keep_kh]
    anc_sub = anc_geno[:, keep_aa].copy()
    roq_sub = roq_geno[:, keep_aa].copy()

    # Verify polarity directly by comparing Erfurt-ME allele frequencies vs Behar Ashkenazi allele frequencies!
    kh_meta = pd.read_csv(KHAZAR_META, sep="\t")
    fam_idx = {str(iid): i for i, iid in enumerate(fam["iid"])}
    aj_rows = [fam_idx[v] for v in kh_meta[kh_meta["fine_pop"] == "Ashkenazy_Jews"]["orig_id"] if v in fam_idx]
    erf_rows = [anc_ids.index(x) for x in ASHKENAZ_ME if x in anc_ids]

    def calc_af(mat):
        valid = mat != 9
        num = np.where(valid, mat, 0).sum(axis=0)
        den = 2 * valid.sum(axis=0)
        return np.where(den > 0, num / np.maximum(den, 1), np.nan)

    # Apply exact allele flip (verified against t1["af_eur"] and Behar French on full [0,1] range)
    for mat in (anc_sub, roq_sub):
        mask = (mat != 9) & flip_aa[None, :]
        mat[mask] = 2 - mat[mask]

    af_aj = calc_af(kh_sub[aj_rows])
    fr_rows = [fam_idx[v] for v in kh_meta[kh_meta["fine_pop"] == "French"]["orig_id"] if v in fam_idx]
    af_fr = calc_af(kh_sub[fr_rows])
    af_eur_aligned = t1["af_eur"][keep_aa].copy()
    af_eur_aligned[flip_aa] = 1.0 - af_eur_aligned[flip_aa]
    af_erf_aligned = calc_af(anc_sub[erf_rows])
    af_roq_aligned = calc_af(roq_sub[[roq_ids.index(x) for x in TSARFAT_4_ROQ]])

    def full_range_r(p1, p2):
        ok = np.isfinite(p1) & np.isfinite(p2)
        sign = np.where(np.arange(ok.sum()) % 2 == 0, 1, -1)
        x1 = np.where(sign > 0, p1[ok], 1.0 - p1[ok])
        x2 = np.where(sign > 0, p2[ok], 1.0 - p2[ok])
        return float(np.corrcoef(x1, x2)[0, 1])

    r_fr_eur = full_range_r(af_fr, af_eur_aligned)
    r_erf = full_range_r(af_aj, af_erf_aligned)
    r_roq = full_range_r(af_aj, af_roq_aligned)
    print(f"  Full-range [0,1] polarity gate: French vs af_eur r={r_fr_eur:.4f}, Erfurt_ME vs AJ r={r_erf:.4f}, Tsarfat_4_ROQ vs AJ r={r_roq:.4f}", flush=True)
    assert r_fr_eur > 0.97 and r_erf > 0.80 and r_roq > 0.65, f"Polarity gate failed: {r_fr_eur}, {r_erf}, {r_roq}"

    # Also extract diploid GLIMPSE2 genotypes from te32.chr1..22.bcf at the exact matched SNPs (GP>=0.90)
    print("  Extracting diploid te32 GLIMPSE2 genotypes (GP>=0.90) at matched SNPs...", flush=True)
    te_samples = subprocess.check_output([BCFTOOLS_BIN, "query", "-l", str(TE32_DIR / "te32.chr22.bcf")], text=True).strip().splitlines()
    te_geno = np.full((len(te_samples), len(meta_df)), 9, dtype=np.int8)

    def extract_chr(ch: int):
        sub_idx = np.where(meta_df["chrom"].values == ch)[0]
        if len(sub_idx) == 0:
            return ch, sub_idx, None
        sub_bp = meta_df["bp"].values[sub_idx]
        sub_a1 = meta_df["a1"].values[sub_idx]
        sub_a2 = meta_df["a2"].values[sub_idx]
        pos_map = {int(bp): (loc, a1, a2) for loc, (bp, a1, a2) in enumerate(zip(sub_bp, sub_a1, sub_a2))}
        reg_file = WORK / f"kh_sites_chr{ch}.tsv"
        with reg_file.open("w") as rf:
            for bp in sub_bp:
                rf.write(f"{ch}\t{bp}\n")
        cmd = [
            BCFTOOLS_BIN, "query", "-T", str(reg_file),
            "-f", "%POS\t%REF\t%ALT[\t%GT:%GP]\n",
            str(TE32_DIR / f"te32.chr{ch}.bcf"),
        ]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
        arr = np.full((len(te_samples), len(sub_idx)), 9, dtype=np.int8)
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            pos = int(parts[0])
            info = pos_map.get(pos)
            if info is None:
                continue
            loc, ka1, ka2 = info
            ref, alt = parts[1].upper(), parts[2].upper()
            if (ka1, ka2) == (ref, alt) or (ka1, ka2) == (COMPLEMENT[ref], COMPLEMENT[alt]):
                a1_is_ref = True
            elif (ka1, ka2) == (alt, ref) or (ka1, ka2) == (COMPLEMENT[alt], COMPLEMENT[ref]):
                a1_is_ref = False
            else:
                continue
            for si, cell in enumerate(parts[3:]):
                gt, gp_s = cell.split(":")
                gps = gp_s.split(",")
                if len(gps) != 3:
                    continue
                g0, g1, g2 = float(gps[0]), float(gps[1]), float(gps[2])
                mx = max(g0, g1, g2)
                if mx < 0.90:
                    continue
                alt_cnt = 0 if g0 == mx else (1 if g1 == mx else 2)
                arr[si, loc] = (2 - alt_cnt) if a1_is_ref else alt_cnt
        proc.wait()
        reg_file.unlink(missing_ok=True)
        return ch, sub_idx, arr

    with ThreadPoolExecutor(max_workers=11) as ex:
        futs = [ex.submit(extract_chr, ch) for ch in range(1, 23)]
        for fut in as_completed(futs):
            ch, sub_idx, arr = fut.result()
            if arr is not None:
                te_geno[:, sub_idx] = arr

    af_te = calc_af(te_geno[[te_samples.index(x) for x in TSARFAT_5]])
    r_te = full_range_r(af_aj, af_te)
    print(f"  Diploid te32 Tsarfat_5 (GP>=0.90) call rate={(te_geno[[te_samples.index(x) for x in TSARFAT_5]]!=9).mean():.3f}, full-range r vs Behar AJ={r_te:.4f}", flush=True)
    assert r_te > 0.78, f"te32 polarity check failed: r_te={r_te}"

    return meta_df, fam, kh_meta, kh_sub, anc_ids, anc_sub, roq_ids, roq_sub, te_samples, te_geno


def block_jackknife_f4(pA, pB, pC, pD, blocks):
    """Exact 5-cM block-jackknife f4(A, B; C, D) = E[(pA-pB)(pC-pD)]."""
    valid = np.isfinite(pA) & np.isfinite(pB) & np.isfinite(pC) & np.isfinite(pD)
    val = (pA[valid] - pB[valid]) * (pC[valid] - pD[valid])
    bl = blocks[valid]
    n_snps = len(val)
    if n_snps < 500:
        return np.nan, np.nan, np.nan, n_snps
    uniq_b, inv = np.unique(bl, return_inverse=True)
    b_cnt = np.bincount(inv).astype(np.float64)
    b_sum = np.bincount(inv, weights=val)
    tot_sum = b_sum.sum()
    tot_cnt = b_cnt.sum()
    est = tot_sum / tot_cnt
    # Delete-1-block jackknife (Busing et al. 1999 weighted variance)
    g = len(uniq_b)
    if g < 10:
        return est, np.nan, np.nan, n_snps
    loo = (tot_sum - b_sum) / (tot_cnt - b_cnt)
    m_j = b_cnt
    h_j = tot_cnt / m_j
    theta_j = est * g - ((tot_cnt - m_j) / tot_cnt) * loo * g  # standard weighted jackknife
    # Exact ADMIXTOOLS / Busing 1999 formula:
    var = np.sum((1.0 / (h_j - 1.0)) * ((h_j * est - (h_j - 1.0) * loo - (g * est - np.sum((1.0 - m_j / tot_cnt) * loo))) ** 2)) / g
    se = float(np.sqrt(max(var, 1e-20)))
    z = float(est / se)
    return float(est), se, z, int(n_snps)


def block_jackknife_hudson_fst(mat1, mat2, blocks, haploid: bool = False):
    """Bhatia et al. (2013) unbiased Hudson F_ST with 5-cM block jackknife SE (diploid or pseudohaploid)."""
    v1 = mat1 != 9
    v2 = mat2 != 9
    if haploid:
        n1 = v1.sum(axis=0).astype(np.float64)
        n2 = v2.sum(axis=0).astype(np.float64)
        c1 = np.where(v1, mat1 // 2, 0).sum(axis=0).astype(np.float64)
        c2 = np.where(v2, mat2 // 2, 0).sum(axis=0).astype(np.float64)
        min_n = 2
    else:
        n1 = 2 * v1.sum(axis=0).astype(np.float64)
        n2 = 2 * v2.sum(axis=0).astype(np.float64)
        c1 = np.where(v1, mat1, 0).sum(axis=0).astype(np.float64)
        c2 = np.where(v2, mat2, 0).sum(axis=0).astype(np.float64)
        min_n = 4
    ok = (n1 >= min_n) & (n2 >= min_n)
    p1 = c1[ok] / n1[ok]
    p2 = c2[ok] / n2[ok]
    n1k, n2k = n1[ok], n2[ok]
    num = (p1 - p2) ** 2 - (p1 * (1 - p1)) / (n1k - 1.0) - (p2 * (1 - p2)) / (n2k - 1.0)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    bl = blocks[ok]
    uniq_b, inv = np.unique(bl, return_inverse=True)
    b_num = np.bincount(inv, weights=num)
    b_den = np.bincount(inv, weights=den)
    b_cnt = np.bincount(inv).astype(np.float64)
    t_num, t_den, t_cnt = b_num.sum(), b_den.sum(), b_cnt.sum()
    est = t_num / t_den
    g = len(uniq_b)
    loo = (t_num - b_num) / (t_den - b_den)
    h_j = t_cnt / b_cnt
    pseudo = h_j * est - (h_j - 1.0) * loo
    mean_p = g * est - np.sum((1.0 - b_cnt / t_cnt) * loo)
    var = np.sum(((pseudo - mean_p) ** 2) / (h_j - 1.0)) / g
    se = float(np.sqrt(max(var, 1e-20)))
    return float(est), se, float(est / se), int(ok.sum())


def write_eigenstrat(geno: np.ndarray, ind_list: list[tuple[str, str, str]], meta_df: pd.DataFrame, prefix: Path, mask: np.ndarray | None = None):
    if mask is not None:
        geno = geno[:, mask]
        meta_df = meta_df.loc[mask].reset_index(drop=True)
    n_ind, n_snp = geno.shape
    lut = np.full(10, ord("9"), dtype=np.uint8)
    lut[0], lut[1], lut[2] = ord("0"), ord("1"), ord("2")
    buf = np.empty((n_snp, n_ind + 1), dtype=np.uint8)
    buf[:, :n_ind] = lut[geno.T]
    buf[:, n_ind] = ord("\n")
    with open(f"{prefix}.eigenstratgeno", "wb") as f:
        f.write(buf.tobytes())
    with open(f"{prefix}.snp", "w") as f:
        for r in meta_df.itertuples(index=False):
            f.write(f"{r.rsid}\t{r.chrom}\t{r.cm / 100.0:.6f}\t{r.bp}\t{r.a1}\t{r.a2}\n")
    with open(f"{prefix}.ind", "w") as f:
        for iid, sex, pop in ind_list:
            f.write(f"{iid}\t{sex}\t{pop}\n")


def run_qpwave(eig_prefix: Path, ind_path: Path, left: list[str], right: list[str], allsnps: bool = True) -> dict:
    has_singleton = any(p.startswith("IND_") for p in left)
    use_allsnps = allsnps and (not has_singleton)
    inbreed_line = "inbreed: YES\n" if use_allsnps else ""
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        lp = td_p / "left.txt"
        rp = td_p / "right.txt"
        pp = td_p / "par.txt"
        lp.write_text("\n".join(left) + "\n")
        rp.write_text("\n".join(right) + "\n")
        pp.write_text(
            f"genotypename: {eig_prefix}.eigenstratgeno\n"
            f"snpname: {eig_prefix}.snp\n"
            f"indivname: {ind_path}\n"
            f"popleft: {lp}\n"
            f"popright: {rp}\n"
            f"allsnps: {'YES' if use_allsnps else 'NO'}\n"
            f"{inbreed_line}"
            f"details: YES\n"
        )
        res = subprocess.run([QPWAVE_BIN, "-p", str(pp)], capture_output=True, text=True)
        txt = res.stdout
        p_rank0, chi0, dof0 = np.nan, np.nan, np.nan
        p_rank1 = np.nan
        for line in txt.splitlines():
            if "f4rank: 0" in line:
                m_d = re.search(r"dof:\s+(\d+)", line)
                m_c = re.search(r"chisq:\s+([\d\.eE+-]+)", line)
                m_t = re.search(r"tail:\s+([\d\.eE+-]+)", line)
                if m_d:
                    dof0 = int(m_d.group(1))
                if m_c:
                    chi0 = float(m_c.group(1))
                if m_t:
                    p_rank0 = float(m_t.group(1))
            elif "f4rank: 1" in line:
                m_t = re.search(r"tail:\s+([\d\.eE+-]+)", line)
                if m_t:
                    p_rank1 = float(m_t.group(1))
        return {"rank0_dof": dof0, "rank0_chisq": chi0, "rank0_p": p_rank0, "rank1_p": p_rank1}


def run_qpadm(eig_prefix: Path, ind_path: Path, target: str, sources: list[str], right: list[str], allsnps: bool = True) -> dict:
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        lp = td_p / "left.txt"
        rp = td_p / "right.txt"
        pp = td_p / "par.txt"
        lp.write_text("\n".join([target] + sources) + "\n")
        rp.write_text("\n".join(right) + "\n")
        pp.write_text(
            f"genotypename: {eig_prefix}.eigenstratgeno\n"
            f"snpname: {eig_prefix}.snp\n"
            f"indivname: {ind_path}\n"
            f"popleft: {lp}\n"
            f"popright: {rp}\n"
            f"allsnps: {'YES' if allsnps else 'NO'}\n"
            f"inbreed: YES\n"
            f"details: YES\n"
        )
        res = subprocess.run([QPADM_BIN, "-p", str(pp)], capture_output=True, text=True)
        txt = res.stdout
        pval, chisq, dof = np.nan, np.nan, np.nan
        weights, ses = [], []
        lines = txt.splitlines()
        for idx, line in enumerate(lines):
            if "fixed pat" in line and idx + 1 < len(lines):
                # ADMIXTOOLS 8.0.2 format: fixed_pat  wt  dof  chisq  tail_prob  w1  w2 ...
                row_s = lines[idx + 1].split()
                if len(row_s) >= 5 + len(sources):
                    try:
                        dof = int(row_s[2])
                        chisq = float(row_s[3])
                        pval = float(row_s[4])
                        weights = [float(x) for x in row_s[5 : 5 + len(sources)]]
                    except ValueError:
                        pass
            if line.strip().startswith("best coefficients:") and not weights:
                try:
                    weights = [float(x) for x in line.split(":")[1].split()]
                except ValueError:
                    pass
            if line.strip().startswith("std. errors:"):
                ses = [float(x) for x in line.split(":")[1].split()]
        feasible = bool(weights) and all(w >= 0.0 for w in weights)
        near_feas = bool(weights) and all(w >= -0.05 for w in weights)
        return {
            "dof": dof,
            "chisq": chisq,
            "p_value": pval,
            "feasible": feasible,
            "near_feasible": near_feas,
            "weights": weights,
            "ses": ses,
        }


def run_qpwave_and_qpadm(eig_all: Path, eig_tv: Path, ind_indiv: Path, ind_roq4: Path, ind_i14852: Path, ind_t5: Path, qpwave_only: bool = False):
    # Clean, well-conditioned 12-population global + West Eurasian Right outgroup panel
    RIGHT_12 = [
        "Yoruba", "Han", "Pathan", "Sardinian", "Basque", "French",
        "Spaniards", "Italian", "Cypriots", "Lebanese", "Moroccans", "Lithuanians",
    ]
    print("[3/4] Running ADMIXTOOLS 8.0.2 qpWave (inbreed: YES, Tsarfat homogeneity & 4-sphere rank)...", flush=True)
    qpw_jobs = [
        ("tsarfat_indiv_5_joint", ind_indiv, ["IND_ROQ1", "IND_ROQ4", "IND_ROQ5", "IND_ROQ7", "IND_I14852"], "both"),
        ("tsarfat_indiv_4unrel_ROQ_joint", ind_indiv, ["IND_ROQ1", "IND_ROQ4", "IND_ROQ5", "IND_ROQ7"], "both"),
        ("tsarfat_indiv_4unrel_I14852_joint", ind_indiv, ["IND_ROQ1", "IND_ROQ4", "IND_ROQ5", "IND_I14852"], "both"),
        ("tsarfat_5_plus_Norwich_joint", ind_indiv, ["IND_ROQ1", "IND_ROQ4", "IND_ROQ5", "IND_ROQ7", "IND_I14852", "Norwich_1190"], "tv"),
        ("tsarfat4_ROQ_vs_Norwich", ind_roq4, ["Tsarfat_4_ROQ", "Norwich_1190"], "tv"),
        ("tsarfat4_I14852_vs_Norwich", ind_i14852, ["Tsarfat_4_I14852", "Norwich_1190"], "tv"),
        ("ROQ1_vs_I14852", ind_indiv, ["IND_ROQ1", "IND_I14852"], "both"),
        ("ROQ1_vs_Ashkenaz_ErfME", ind_indiv, ["IND_ROQ1", "Ashkenaz_ErfME"], "both"),
        ("ROQ1_vs_Sepharad_TarIbe", ind_indiv, ["IND_ROQ1", "Sepharad_TarIbe"], "both"),
        ("ROQ1_vs_Knaan_ErfEU", ind_indiv, ["IND_ROQ1", "Knaan_ErfEU"], "both"),
        ("Tsarfat4_ROQ_vs_Ashkenaz_ErfME", ind_roq4, ["Tsarfat_4_ROQ", "Ashkenaz_ErfME"], "both"),
        ("Tsarfat4_I14852_vs_Ashkenaz_ErfME", ind_i14852, ["Tsarfat_4_I14852", "Ashkenaz_ErfME"], "both"),
        ("Tsarfat4_ROQ_vs_Sepharad_TarIbe", ind_roq4, ["Tsarfat_4_ROQ", "Sepharad_TarIbe"], "both"),
        ("Tsarfat4_I14852_vs_Sepharad_TarIbe", ind_i14852, ["Tsarfat_4_I14852", "Sepharad_TarIbe"], "both"),
        ("Tsarfat4_ROQ_vs_Knaan_ErfEU", ind_roq4, ["Tsarfat_4_ROQ", "Knaan_ErfEU"], "both"),
        ("Ashkenaz_vs_Sepharad", ind_roq4, ["Ashkenaz_ErfME", "Sepharad_TarIbe"], "both"),
        ("Ashkenaz_vs_Knaan", ind_roq4, ["Ashkenaz_ErfME", "Knaan_ErfEU"], "both"),
        ("All4_spheres_joint", ind_roq4, ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Knaan_ErfEU", "Sepharad_TarIbe"], "both"),
        ("Western3_spheres_joint", ind_roq4, ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"], "both"),
    ]
    qpw_tasks = []
    for name, indp, left, mode_sel in qpw_jobs:
        modes = ["all", "tv"] if mode_sel == "both" else ["tv"]
        for m in modes:
            ep = eig_all if m == "all" else eig_tv
            qpw_tasks.append((name, m, ep, indp, left))

    qpw_results = []
    with ThreadPoolExecutor(max_workers=14) as ex:
        fut_map = {ex.submit(run_qpwave, ep, indp, left, RIGHT_12, True): (name, m, left) for name, m, ep, indp, left in qpw_tasks}
        for fut in as_completed(fut_map):
            name, m, left = fut_map[fut]
            r = fut.result()
            qpw_results.append({"test_id": name, "snp_mode": m, "left_pops": ",".join(left), "n_left": len(left), "n_right": len(RIGHT_12), **r})

    df_qpw = pd.DataFrame(qpw_results).sort_values(["test_id", "snp_mode"])
    df_qpw.to_csv(OUT / "tsarfat_homogeneity_qpwave.tsv", sep="\t", index=False)
    if qpwave_only:
        print("\n=== QPWAVE-ONLY COMPLETE ===")
        print(df_qpw[["test_id", "snp_mode", "rank0_dof", "rank0_chisq", "rank0_p", "rank1_p"]].to_string(index=False))
        return

    print("[4/4] Running ADMIXTOOLS 8.0.2 qpAdm modeling living Jewish populations via 4 medieval spheres...", flush=True)
    qpa_tasks = []
    modern_targets_qpadm = [
        "France_Jew", "Western_Ashkenazi", "Eastern_Ashkenazi",
        "Italy_Jew", "Turkish_Sephardic", "Balkan_Sephardic", "Morocco_Jew",
    ]
    sphere_models = [
        ("1way_Tsarfat4_ROQ", ind_roq4, ["Tsarfat_4_ROQ"]),
        ("1way_Tsarfat4_I14852", ind_i14852, ["Tsarfat_4_I14852"]),
        ("1way_Ashkenaz_ErfME", ind_roq4, ["Ashkenaz_ErfME"]),
        ("1way_Knaan_ErfEU", ind_roq4, ["Knaan_ErfEU"]),
        ("1way_Sepharad_TarIbe", ind_roq4, ["Sepharad_TarIbe"]),
        ("2way_Tsarfat4ROQ_Knaan", ind_roq4, ["Tsarfat_4_ROQ", "Knaan_ErfEU"]),
        ("2way_Tsarfat4I14852_Knaan", ind_i14852, ["Tsarfat_4_I14852", "Knaan_ErfEU"]),
        ("2way_Ashkenaz_Knaan", ind_roq4, ["Ashkenaz_ErfME", "Knaan_ErfEU"]),
        ("2way_Sepharad_Knaan", ind_roq4, ["Sepharad_TarIbe", "Knaan_ErfEU"]),
        ("2way_Sepharad_Moroccans", ind_roq4, ["Sepharad_TarIbe", "Moroccans"]),
        ("2way_Tsarfat4ROQ_Ashkenaz", ind_roq4, ["Tsarfat_4_ROQ", "Ashkenaz_ErfME"]),
        ("2way_Tsarfat4ROQ_Sepharad", ind_roq4, ["Tsarfat_4_ROQ", "Sepharad_TarIbe"]),
        ("3way_Tsarfat4ROQ_Ashkenaz_Knaan", ind_roq4, ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Knaan_ErfEU"]),
    ]
    for tgt in modern_targets_qpadm:
        for mname, indp, srcs in sphere_models:
            r_use = [r for r in RIGHT_12 if r not in srcs and r != tgt]
            if "Moroccans" in srcs:
                r_use = r_use + ["Bedouin"]
            for snp_m, ep in [("all", eig_all), ("tv", eig_tv)]:
                qpa_tasks.append(("modern_4sphere", mname, snp_m, ep, indp, tgt, srcs, r_use))

    RIGHT_PROX_BASE = [
        "Yoruba", "Han", "Burusho", "Pathan", "Sardinian", "Basque",
        "Cypriots", "Druze", "Palestinian", "Bedouin", "Lithuanians", "ItalyAbruzzo",
    ]
    prox_models = [
        ("prox_3way_Leb_Ita_Mor", ["Lebanese", "Italian", "Moroccans"]),
        ("prox_3way_Leb_Fre_Mor", ["Lebanese", "French", "Moroccans"]),
        ("prox_3way_Leb_Spa_Mor", ["Lebanese", "Spaniards", "Moroccans"]),
        ("prox_4way_Leb_Ita_Mor_Bel", ["Lebanese", "Italian", "Moroccans", "Belorussian"]),
    ]
    med_targets_prox = [
        ("Tsarfat_4_ROQ", ind_roq4),
        ("Tsarfat_4_I14852", ind_i14852),
        ("Tsarfat_5", ind_t5),
        ("Ashkenaz_ErfME", ind_roq4),
        ("Knaan_ErfEU", ind_roq4),
        ("Sepharad_TarIbe", ind_roq4),
        ("Norwich_1190", ind_roq4),
    ]
    for tgt, indp in med_targets_prox:
        for mname, srcs in prox_models:
            r_use = [r for r in RIGHT_PROX_BASE if r not in srcs and r != tgt]
            modes = [("tv", eig_tv)] if tgt == "Norwich_1190" else [("all", eig_all), ("tv", eig_tv)]
            for snp_m, ep in modes:
                qpa_tasks.append(("medieval_proximal", mname, snp_m, ep, indp, tgt, srcs, r_use))

    print(f"  Running {len(qpa_tasks)} official ADMIXTOOLS qpAdm jobs across 14 threads...", flush=True)
    qpa_rows = []
    with ThreadPoolExecutor(max_workers=14) as ex:
        fut_map = {ex.submit(run_qpadm, ep, indp, tgt, srcs, r_use, True): (cat, mname, snp_m, tgt, srcs, len(r_use))
                   for cat, mname, snp_m, ep, indp, tgt, srcs, r_use in qpa_tasks}
        for fut in as_completed(fut_map):
            cat, mname, snp_m, tgt, srcs, n_r = fut_map[fut]
            r = fut.result()
            row = {
                "category": cat,
                "model_name": mname,
                "snp_mode": snp_m,
                "target": tgt,
                "sources": ",".join(srcs),
                "n_sources": len(srcs),
                "n_right": n_r,
                "dof": r["dof"],
                "chisq": round(r["chisq"], 3) if pd.notna(r["chisq"]) else np.nan,
                "p_value": r["p_value"],
                "feasible": r["feasible"],
                "near_feasible": r["near_feasible"],
                "weights": ",".join(f"{w:.4f}" for w in r["weights"]),
                "ses": ",".join(f"{s:.4f}" for s in r["ses"]),
            }
            for k in range(4):
                row[f"src{k+1}"] = srcs[k] if k < len(srcs) else ""
                row[f"w{k+1}"] = round(r["weights"][k], 4) if k < len(r["weights"]) else np.nan
                row[f"se{k+1}"] = round(r["ses"][k], 4) if k < len(r["ses"]) else np.nan
            qpa_rows.append(row)

    df_qpa = pd.DataFrame(qpa_rows).sort_values(["category", "target", "snp_mode", "n_sources", "model_name"])
    df_qpa[df_qpa["category"] == "modern_4sphere"].to_csv(OUT / "modern_jewish_4sphere_qpadm.tsv", sep="\t", index=False)
    df_qpa[df_qpa["category"] == "medieval_proximal"].to_csv(OUT / "tsarfat_qpadm_proximal.tsv", sep="\t", index=False)

    print("\n=== STAGE 1 COMPLETE ===")
    print("\n--- Key qpWave Homogeneity Checks ---")
    print(df_qpw[["test_id", "snp_mode", "rank0_dof", "rank0_chisq", "rank0_p", "rank1_p"]].to_string(index=False))
    print("\n--- Top Feasible Modern Jewish 4-Sphere qpAdm Fits (all SNPs, p>=0.05) ---")
    sub_m = df_qpa[(df_qpa["category"] == "modern_4sphere") & (df_qpa["snp_mode"] == "all") & (df_qpa["feasible"]) & (df_qpa["p_value"] >= 0.05)]
    print(sub_m[["target", "model_name", "p_value", "weights", "ses"]].to_string(index=False))
    print("\n--- Medieval Proximal qpAdm Fits (all SNPs; TV for Norwich) ---")
    sub_p = df_qpa[(df_qpa["category"] == "medieval_proximal") & (((df_qpa["target"] != "Norwich_1190") & (df_qpa["snp_mode"] == "all")) | (df_qpa["target"] == "Norwich_1190"))]
    print(sub_p[sub_p["near_feasible"] & (sub_p["p_value"] >= 0.05)][["target", "model_name", "p_value", "weights", "ses"]].to_string(index=False))


def main():
    if "--qp-only" in sys.argv or "--qpwave-only" in sys.argv:
        run_qpwave_and_qpadm(
            WORK / "tsarfat_khazar_all", WORK / "tsarfat_khazar_tv",
            WORK / "grp_indiv.ind", WORK / "grp_roq4.ind", WORK / "grp_i14852.ind", WORK / "grp_t5.ind",
            qpwave_only=("--qpwave-only" in sys.argv),
        )
        return
    meta_df, fam, kh_meta, kh_sub, anc_ids, anc_sub, roq_ids, roq_sub, te_samples, te_geno = load_public_aadr_and_khazar_overlap()
    blocks = meta_df["chrom"].values * 1000 + np.floor(meta_df["cm"].values / 5.0).astype(np.int64)
    is_tv = meta_df["is_tv"].values

    # Build clean Behar 2013 modern Jewish & reference population index map
    fam_idx = {str(iid): i for i, iid in enumerate(fam["iid"])}
    pop_map: dict[str, list[int]] = {}
    for row in kh_meta.itertuples(index=False):
        r_i = fam_idx.get(str(row.orig_id))
        if r_i is None:
            continue
        oid = str(row.orig_id)
        fp = str(row.fine_pop)
        if fp == "Ashkenazy_Jews":
            if oid.endswith("w"):
                pop_map.setdefault("Western_Ashkenazi", []).append(r_i)
            elif oid.endswith("e"):
                pop_map.setdefault("Eastern_Ashkenazi", []).append(r_i)
            elif oid.startswith("Romanian_Jew"):
                pop_map.setdefault("Romanian_Jew", []).append(r_i)
        elif fp == "Sephardic_Jews":
            if oid.endswith("tur"):
                pop_map.setdefault("Turkish_Sephardic", []).append(r_i)
            else:
                pop_map.setdefault("Balkan_Sephardic", []).append(r_i)
        elif fp == "FranceJewF":
            pop_map.setdefault("France_Jew", []).append(r_i)
        elif fp == "ItalyJew":
            pop_map.setdefault("Italy_Jew", []).append(r_i)
        elif fp == "Morocco_Jews":
            pop_map.setdefault("Morocco_Jew", []).append(r_i)
        elif fp in ("AlgeriaJew", "TunisiaJew", "LibyaJew"):
            pop_map.setdefault("Maghreb_Other_Jew", []).append(r_i)
        elif fp == "Iraq_Jews":
            pop_map.setdefault("Iraq_Jew", []).append(r_i)
        elif fp in ("IranJew", "Iranian_Jews", "KurdJew"):
            pop_map.setdefault("Iran_Kurd_Jew", []).append(r_i)
        elif fp == "Yemen_Jews":
            pop_map.setdefault("Yemen_Jew", []).append(r_i)
        elif fp in (
            "Yoruba", "Han", "Burusho", "Pathan", "Sardinian", "Basque",
            "French", "Spaniards", "Italian", "ItalyAbruzzo", "Cypriots",
            "Lebanese", "Druze", "Palestinian", "Bedouin", "Moroccans",
            "Lithuanians", "Belorussian", "Ukrainian", "Poland", "Russia_Smol",
        ):
            pop_map.setdefault(fp, []).append(r_i)

    print("Modern Jewish & outgroup sample counts:", {k: len(v) for k, v in sorted(pop_map.items())}, flush=True)

    # Build combined RAW-CAPTURE matrix (khazar3 + AADR Erfurt/Norwich + Tarrega 11)
    # and combined DIPLOID-IMPUTED matrix (khazar3 + te32)
    def get_raw_row(sid: str) -> np.ndarray:
        if sid in roq_ids:
            return roq_sub[roq_ids.index(sid)]
        return anc_sub[anc_ids.index(sid)]

    def get_te_row(sid: str) -> np.ndarray:
        return te_geno[te_samples.index(sid)]

    # Group definitions for both raw-capture and diploid te32
    med_raw = {
        "Tsarfat_5": np.vstack([get_raw_row(s) for s in TSARFAT_5]),
        "Tsarfat_4_ROQ": np.vstack([get_raw_row(s) for s in TSARFAT_4_ROQ]),
        "Tsarfat_4_I14852": np.vstack([get_raw_row(s) for s in TSARFAT_4_I14852]),
        "Ashkenaz_ErfME": np.vstack([get_raw_row(s) for s in ASHKENAZ_ME]),
        "Knaan_ErfEU": np.vstack([get_raw_row(s) for s in KNAAN_EU]),
        "Sepharad_TarIbe": np.vstack([get_raw_row(s) for s in SEPHARAD_TAR]),
        "Norwich_1190": np.vstack([get_raw_row(s) for s in NORWICH_3]),
    }
    med_dip = {
        "Tsarfat_5": np.vstack([get_te_row(s) for s in TSARFAT_5]),
        "Tsarfat_4_ROQ": np.vstack([get_te_row(s) for s in TSARFAT_4_ROQ]),
        "Tsarfat_4_I14852": np.vstack([get_te_row(s) for s in TSARFAT_4_I14852]),
        "Ashkenaz_ErfME": np.vstack([get_te_row(s) for s in ASHKENAZ_ME]),
        "Knaan_ErfEU": np.vstack([get_te_row(s) for s in KNAAN_EU]),
        "Sepharad_TarIbe": np.vstack([get_te_row(s) for s in SEPHARAD_TAR]),
    }

    def pop_af(mat: np.ndarray) -> np.ndarray:
        v = mat != 9
        num = np.where(v, mat, 0).sum(axis=0).astype(np.float64)
        den = 2.0 * v.sum(axis=0).astype(np.float64)
        return np.where(den > 0, num / np.maximum(den, 1.0), np.nan)

    # ------------------------------------------------------------------
    # 1. Hudson F_ST across medieval spheres (diploid te32 + raw-capture TV incl Norwich)
    # ------------------------------------------------------------------
    print("\n[1/4] Computing block-jackknife Hudson F_ST across medieval spheres...", flush=True)
    fst_rows = []
    pairs_dip = [
        ("Tsarfat_4_ROQ", "Ashkenaz_ErfME"),
        ("Tsarfat_4_I14852", "Ashkenaz_ErfME"),
        ("Tsarfat_5", "Ashkenaz_ErfME"),
        ("Tsarfat_4_ROQ", "Sepharad_TarIbe"),
        ("Tsarfat_4_I14852", "Sepharad_TarIbe"),
        ("Tsarfat_5", "Sepharad_TarIbe"),
        ("Tsarfat_4_ROQ", "Knaan_ErfEU"),
        ("Tsarfat_5", "Knaan_ErfEU"),
        ("Ashkenaz_ErfME", "Sepharad_TarIbe"),
        ("Ashkenaz_ErfME", "Knaan_ErfEU"),
        ("Knaan_ErfEU", "Sepharad_TarIbe"),
    ]
    for g1, g2 in pairs_dip:
        for mode, m_mask in [("all", np.ones(len(meta_df), dtype=bool)), ("tv", is_tv)]:
            est, se, z, nsnp = block_jackknife_hudson_fst(med_dip[g1][:, m_mask], med_dip[g2][:, m_mask], blocks[m_mask], haploid=False)
            fst_rows.append({"dataset": "te32_diploid", "snp_mode": mode, "pop1": g1, "pop2": g2, "fst": round(est, 6), "se": round(se, 6), "z": round(z, 2), "n_snps": nsnp})
            est_r, se_r, z_r, nsnp_r = block_jackknife_hudson_fst(med_raw[g1][:, m_mask], med_raw[g2][:, m_mask], blocks[m_mask], haploid=True)
            fst_rows.append({"dataset": "raw_capture", "snp_mode": mode, "pop1": g1, "pop2": g2, "fst": round(est_r, 6), "se": round(se_r, 6), "z": round(z_r, 2), "n_snps": nsnp_r})

    # Add Norwich_1190 on transversions ONLY (raw capture, bias-free!)
    for g2 in ["Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Tsarfat_5", "Ashkenaz_ErfME", "Knaan_ErfEU", "Sepharad_TarIbe"]:
        est_r, se_r, z_r, nsnp_r = block_jackknife_hudson_fst(med_raw["Norwich_1190"][:, is_tv], med_raw[g2][:, is_tv], blocks[is_tv], haploid=True)
        fst_rows.append({"dataset": "raw_capture", "snp_mode": "tv", "pop1": "Norwich_1190", "pop2": g2, "fst": round(est_r, 6), "se": round(se_r, 6), "z": round(z_r, 2), "n_snps": nsnp_r})

    df_fst = pd.DataFrame(fst_rows)
    df_fst.to_csv(OUT / "tsarfat_af_divergence_fst.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 2. Modern Jewish 4-sphere directional f4 battery (all SNPs & TV; raw & diploid)
    # ------------------------------------------------------------------
    print("[2/4] Computing modern Jewish diaspora 4-sphere f4 battery...", flush=True)
    p_yor = pop_af(kh_sub[pop_map["Yoruba"]])
    modern_jew_targets = [
        "France_Jew", "Western_Ashkenazi", "Eastern_Ashkenazi", "Romanian_Jew",
        "Italy_Jew", "Turkish_Sephardic", "Balkan_Sephardic",
        "Morocco_Jew", "Maghreb_Other_Jew", "Iraq_Jew", "Iran_Kurd_Jew", "Yemen_Jew",
    ]
    contrasts = [
        ("Sepharad_TarIbe", "Tsarfat_4_ROQ"),
        ("Sepharad_TarIbe", "Tsarfat_4_I14852"),
        ("Sepharad_TarIbe", "Ashkenaz_ErfME"),
        ("Ashkenaz_ErfME", "Tsarfat_4_ROQ"),
        ("Ashkenaz_ErfME", "Tsarfat_4_I14852"),
        ("Knaan_ErfEU", "Tsarfat_4_ROQ"),
        ("Knaan_ErfEU", "Ashkenaz_ErfME"),
        ("Knaan_ErfEU", "Sepharad_TarIbe"),
    ]
    f4_rows = []
    for ds_name, med_dict in [("raw_capture", med_raw), ("te32_diploid", med_dip)]:
        med_afs = {k: pop_af(v) for k, v in med_dict.items()}
        for tgt in modern_jew_targets:
            p_tgt = pop_af(kh_sub[pop_map[tgt]])
            for s1, s2 in contrasts:
                est_a, se_a, z_a, n_a = block_jackknife_f4(p_yor, p_tgt, med_afs[s1], med_afs[s2], blocks)
                est_t, se_t, z_t, n_t = block_jackknife_f4(p_yor[is_tv], p_tgt[is_tv], med_afs[s1][is_tv], med_afs[s2][is_tv], blocks[is_tv])
                f4_rows.append(
                    {
                        "dataset": ds_name,
                        "modern_target": tgt,
                        "n_modern": len(pop_map[tgt]),
                        "sphere_A": s1,
                        "sphere_B": s2,
                        "all_f4": round(est_a, 6),
                        "all_se": round(se_a, 6),
                        "all_z": round(z_a, 2),
                        "all_snps": n_a,
                        "tv_f4": round(est_t, 6),
                        "tv_se": round(se_t, 6),
                        "tv_z": round(z_t, 2),
                        "tv_snps": n_t,
                    }
                )
    df_f4 = pd.DataFrame(f4_rows)
    df_f4.to_csv(OUT / "modern_jewish_4sphere_f4.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------
    # 3. Build EIGENSTRAT datasets (raw capture + khazar3) for official ADMIXTOOLS 8.0.2 qpWave & qpAdm
    # ------------------------------------------------------------------
    print("[3/4] Writing EIGENSTRAT files and running ADMIXTOOLS 8.0.2 qpWave (Tsarfat homogeneity)...", flush=True)
    eig_rows = []
    ind_base = []
    # Add khazar3 populations
    for pop_name, idxs in pop_map.items():
        for idx in idxs:
            eig_rows.append(kh_sub[idx])
            ind_base.append((str(fam.iloc[idx]["iid"]), "U", pop_name))

    # Add raw capture medieval individuals (unique list covering all 4 spheres + Norwich)
    med_all_ids = sorted(set(TSARFAT_5 + ASHKENAZ_ME + KNAAN_EU + SEPHARAD_TAR + NORWICH_3))
    med_start_idx = len(ind_base)
    for sid in med_all_ids:
        eig_rows.append(get_raw_row(sid))
        ind_base.append((f"RAW_{sid}", "U", f"IND_{sid}"))

    eig_mat = np.vstack(eig_rows)
    eig_all = WORK / "tsarfat_khazar_all"
    eig_tv = WORK / "tsarfat_khazar_tv"
    write_eigenstrat(eig_mat, ind_base, meta_df, eig_all, mask=None)
    write_eigenstrat(eig_mat, ind_base, meta_df, eig_tv, mask=is_tv)

    # Helper to write custom .ind grouping files reusing the same .eigenstratgeno
    def make_ind(name: str, group_overrides: dict[str, str]) -> Path:
        p = WORK / f"{name}.ind"
        with p.open("w") as f:
            for iid, sex, pop in ind_base:
                new_pop = group_overrides.get(iid, pop)
                f.write(f"{iid}\t{sex}\t{new_pop}\n")
        return p

    # Clean 16-population global/West Eurasian Right outgroup set from khazar3
    RIGHT_16 = [
        "Yoruba", "Han", "Burusho", "Pathan", "Sardinian", "Basque",
        "French", "Spaniards", "Italian", "ItalyAbruzzo", "Cypriots",
        "Lebanese", "Druze", "Palestinian", "Bedouin", "Moroccans", "Lithuanians", "Belorussian",
    ]

    # Ind files for grouped spheres
    grp_roq4 = {}
    for s in TSARFAT_4_ROQ:
        grp_roq4[f"RAW_{s}"] = "Tsarfat_4_ROQ"
    grp_roq4["RAW_I14852.AG.TW"] = "IND_I14852"
    for s in ASHKENAZ_ME:
        grp_roq4[f"RAW_{s}"] = "Ashkenaz_ErfME"
    for s in KNAAN_EU:
        grp_roq4[f"RAW_{s}"] = "Knaan_ErfEU"
    for s in SEPHARAD_TAR:
        grp_roq4[f"RAW_{s}"] = "Sepharad_TarIbe"
    for s in NORWICH_3:
        grp_roq4[f"RAW_{s}"] = "Norwich_1190"
    ind_roq4 = make_ind("grp_roq4", grp_roq4)

    grp_i14852 = dict(grp_roq4)
    grp_i14852["RAW_ROQ7"] = "IND_ROQ7"
    grp_i14852["RAW_I14852.AG.TW"] = "Tsarfat_4_I14852"
    for s in ["ROQ1", "ROQ4", "ROQ5"]:
        grp_i14852[f"RAW_{s}"] = "Tsarfat_4_I14852"
    ind_i14852 = make_ind("grp_i14852", grp_i14852)

    grp_t5 = dict(grp_roq4)
    for s in TSARFAT_5:
        grp_t5[f"RAW_{s}"] = "Tsarfat_5"
    ind_t5 = make_ind("grp_t5", grp_t5)

    # Individual-level ind file for internal Tsarfat homogeneity tests
    grp_indiv = {}
    for s in TSARFAT_5:
        grp_indiv[f"RAW_{s}"] = f"IND_{s.split('.')[0]}"
    for s in ASHKENAZ_ME:
        grp_indiv[f"RAW_{s}"] = "Ashkenaz_ErfME"
    for s in KNAAN_EU:
        grp_indiv[f"RAW_{s}"] = "Knaan_ErfEU"
    for s in SEPHARAD_TAR:
        grp_indiv[f"RAW_{s}"] = "Sepharad_TarIbe"
    for s in NORWICH_3:
        grp_indiv[f"RAW_{s}"] = "Norwich_1190"
    ind_indiv = make_ind("grp_indiv", grp_indiv)
    run_qpwave_and_qpadm(eig_all, eig_tv, ind_indiv, ind_roq4, ind_i14852, ind_t5)


if __name__ == "__main__":
    main()
