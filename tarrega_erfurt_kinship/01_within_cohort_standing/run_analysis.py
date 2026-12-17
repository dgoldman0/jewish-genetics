"""
01_within_cohort_standing: Strictly public comparative analysis of 1348 CE Tàrrega (ROQ7 vs. peers),
14th-century Erfurt (I14852 vs. peers), and 1190 CE Norwich across five modules:
  1. Full-density (1.145M AADR 2M SNPs) leave-one-out and regional ancient/medieval f4 battery.
  2. Modern Jewish diaspora & Mediterranean f4 battery (~155k Behar 2013 SNPs, Yoruba outgroup).
  3. Full 61 x 61 medieval Jewish P0_all / P0_tv within- and cross-cemetery centrality matrices.
  4. Coverage-downsampled 272-Ashkenazi IBD calibration (full, 65k, 50k, 40k LD SNPs x 5 seeds).
  5. Unbiased least-squares projected West Eurasian & Jewish PCA (All SNPs and Transversions).
"""
from __future__ import annotations

import collections
import csv
import hashlib
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ibd_hmm import PrecompGrid2State, audit_segment_full, get_lib

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

SHARED_PUBLIC = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(Path.home() / "jewish-genetics/shared_public")))
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(Path.home() / "dna-phase8/tarrega_1348_ibd_v1/work")))

T2_PRIM_CM, T2_PRIM_LLR, T2_PRIM_IBS0 = 5.0, 18.0, 0.62
T2_SEC_CM, T2_SEC_LLR, T2_SEC_IBS0 = 4.5, 14.0, 0.60

UNAMBIG_PAIRS = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Published 1st-degree family groups (excluded from LOO reference pools when testing a family member)
FIRST_DEGREE_FAMILIES = [
    {"I13869", "I14904"},
    {"I14850", "I14853", "I14898"},
    {"SB604", "SB605", "SB676", "SB606", "SB671", "SB696"},
]

# Best single representation per unique Erfurt individual for unweighted population reference pools
# (retains one member per 1st-degree Erfurt family: I14904 and I14850)
ERFURT_EU_REF_BEST = [
    "I14738.SG", "I14740.SG", "I14847.SG", "I13862.AG", "I14904.AG",
    "I13866.AG", "I13868.AG", "I14897.AG.TW", "I14850.AG",
]
ERFURT_ME_REF_BEST = [
    "I13867.AG", "I14852.AG.TW", "I14736.AG", "I13864.AG", "I14741.AG.TW",
    "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG",
    "I13870.AG", "I13861.AG", "I14739.AG",
]
NORWICH_PRIM_BEST = ["SB604.SG", "SB605.SG", "SB676.SG"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def family_members(indiv_id: str) -> set[str]:
    out = {indiv_id}
    for fam in FIRST_DEGREE_FAMILIES:
        if indiv_id in fam:
            out |= fam
    return out


def freq_from_geno(g: np.ndarray) -> np.ndarray:
    """Convert 1D (M,) or 2D (N, M) uint8 genotypes (0/1/2, 3=missing) to allele freq [0,1] (NaN where missing)."""
    if g.ndim == 1:
        out = np.full(len(g), np.nan, dtype=np.float64)
        v = g < 3
        out[v] = g[v].astype(np.float64) * 0.5
        return out
    v = g < 3
    cnt = v.sum(axis=0).astype(np.float64)
    s = np.where(v, g, 0).sum(axis=0).astype(np.float64)
    out = np.full(g.shape[1], np.nan, dtype=np.float64)
    ok = cnt > 0
    out[ok] = s[ok] / (2.0 * cnt[ok])
    return out


def compute_f4_jackknife(
    p1: np.ndarray,
    p2: np.ndarray,
    p3: np.ndarray,
    p4: np.ndarray,
    chrom: np.ndarray,
    cm: np.ndarray,
    mask: np.ndarray | None = None,
    blk_cm: float = 5.0,
) -> tuple[float, float, float, int, int]:
    """Weighted delete-1-block jackknife f4(P1, P2; P3, P4) = E[(p1 - p2)*(p3 - p4)] across ~5 cM blocks."""
    v = np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p3) & np.isfinite(p4)
    if mask is not None:
        v &= mask
    n_sites = int(v.sum())
    if n_sites < 100:
        return np.nan, np.nan, np.nan, n_sites, 0
    val = (p1[v] - p2[v]) * (p3[v] - p4[v])
    blk = chrom[v].astype(np.int64) * 1000 + (cm[v] // blk_cm).astype(np.int64)
    _, inv = np.unique(blk, return_inverse=True)
    b_sum = np.bincount(inv, weights=val)
    b_cnt = np.bincount(inv).astype(np.float64)
    n_blk = len(b_cnt)
    tot_sum = float(b_sum.sum())
    tot_cnt = float(b_cnt.sum())
    est = tot_sum / tot_cnt
    mj = b_cnt
    theta_minus = (tot_sum - b_sum) / (tot_cnt - mj)
    h_j = tot_cnt / mj
    pseudo = h_j * est - (h_j - 1.0) * theta_minus
    good = h_j > 1.0001
    if good.sum() < 5:
        return est, np.nan, np.nan, n_sites, n_blk
    jk_est = float(est * n_blk - np.sum((1.0 - mj / tot_cnt) * theta_minus))
    var = float(np.mean((pseudo[good] - jk_est) ** 2 / (h_j[good] - 1.0)))
    se = float(np.sqrt(max(var, 1e-20)))
    z = est / se if se > 0 else np.nan
    return est, se, z, n_sites, n_blk


def load_aadr_2m_alleles(snp_file: Path, expected_chrom: np.ndarray, expected_bp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Read unique unambiguous autosomal SNPs from AADR 2M .snp and verify exact 1-to-1 match with tier1 grid."""
    coord_cnt = collections.Counter()
    raw = []
    with snp_file.open() as f:
        for line in f:
            p = line.split()
            if len(p) < 6 or not p[1].isdigit():
                continue
            ch = int(p[1])
            if not (1 <= ch <= 22):
                continue
            a1, a2 = p[4], p[5]
            if (a1, a2) not in UNAMBIG_PAIRS:
                continue
            bp = int(p[3])
            coord_cnt[(ch, bp)] += 1
            raw.append((ch, bp, a1, a2))
    kept = [r for r in raw if coord_cnt[(r[0], r[1])] == 1]
    assert len(kept) == len(expected_chrom), f"SNP count mismatch: {len(kept)} != {len(expected_chrom)}"
    ch_arr = np.array([r[0] for r in kept], dtype=np.int8)
    bp_arr = np.array([r[1] for r in kept], dtype=np.int32)
    assert np.array_equal(ch_arr, expected_chrom), "Chrom array mismatch vs tier1 grid"
    assert np.array_equal(bp_arr, expected_bp), "BP37 array mismatch vs tier1 grid"
    a1_arr = np.array([r[2] for r in kept], dtype="<U1")
    a2_arr = np.array([r[3] for r in kept], dtype="<U1")
    return a1_arr, a2_arr


def load_behar2013_aligned(
    bed_prefix: Path,
    meta_tsv: Path,
    aadr_chrom: np.ndarray,
    aadr_bp: np.ndarray,
    aadr_a1: np.ndarray,
    aadr_a2: np.ndarray,
) -> dict:
    """
    Read strictly public Behar et al. (2013) PLINK .bed/.bim/.fam and align unambiguous SNPs
    directly onto the AADR 2M grid (copies of aadr_a1: 0/1/2, 3=missing).
    """
    # Map (chrom, bp37) -> aadr index
    aadr_lookup = {(int(c), int(b)): idx for idx, (c, b) in enumerate(zip(aadr_chrom, aadr_bp))}

    # Load .fam
    fam_iids = []
    with Path(f"{bed_prefix}.fam").open() as f:
        for line in f:
            p = line.split()
            fam_iids.append(p[1])
    n_ind = len(fam_iids)

    # Load public sample metadata
    meta_by_id = {}
    with meta_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if not r["source"].startswith("khazar3:"):
                continue
            meta_by_id[r["orig_id"]] = (r["fine_pop"], r["broad_group"])
            meta_by_id[r["vcf_id"]] = (r["fine_pop"], r["broad_group"])

    fine_pops = []
    broad_groups = []
    for iid in fam_iids:
        fp, bg = meta_by_id.get(iid, ("Unlabeled", "Unlabeled"))
        # Refine Ashkenazy_Jews into Ashkenazi_East vs Ashkenazi_West where encoded in sample ID
        if fp == "Ashkenazy_Jews":
            if iid.startswith("ashkenazy") and iid.endswith("e"):
                fp = "Ashkenazi_East"
            elif iid.startswith("ashkenazy") and iid.endswith("w"):
                fp = "Ashkenazi_West"
        fine_pops.append(fp)
        broad_groups.append(bg)

    # Load .bim and match to AADR 2M
    bim_keep_rows = []
    aadr_matched_idx = []
    flip_flags = []
    n_bim = 0
    with Path(f"{bed_prefix}.bim").open() as f:
        for row_i, line in enumerate(f):
            n_bim += 1
            p = line.split()
            if not p[0].isdigit():
                continue
            ch, bp = int(p[0]), int(p[3])
            ba1, ba2 = p[4].upper(), p[5].upper()
            if (ba1, ba2) not in UNAMBIG_PAIRS:
                continue
            ai = aadr_lookup.get((ch, bp))
            if ai is None:
                continue
            aa1, aa2 = str(aadr_a1[ai]), str(aadr_a2[ai])
            if (ba1 == aa1 and ba2 == aa2) or (ba1 == COMP[aa1] and ba2 == COMP[aa2]):
                bim_keep_rows.append(row_i)
                aadr_matched_idx.append(ai)
                flip_flags.append(False)
            elif (ba1 == aa2 and ba2 == aa1) or (ba1 == COMP[aa2] and ba2 == COMP[aa1]):
                bim_keep_rows.append(row_i)
                aadr_matched_idx.append(ai)
                flip_flags.append(True)

    # Deduplicate if any duplicate (chrom, bp) in .bim
    seen_aadr = set()
    keep_clean = []
    for r_i, ai, fl in zip(bim_keep_rows, aadr_matched_idx, flip_flags):
        if ai not in seen_aadr:
            seen_aadr.add(ai)
            keep_clean.append((r_i, ai, fl))
    # Sort by aadr index (chrom/bp ascending)
    keep_clean.sort(key=lambda x: x[1])
    bim_rows = np.array([x[0] for x in keep_clean], dtype=np.int32)
    aadr_idx = np.array([x[1] for x in keep_clean], dtype=np.int32)
    flips = np.array([x[2] for x in keep_clean], dtype=bool)
    m_keep = len(keep_clean)

    # Read PLINK .bed (SNP-major)
    bed_path = Path(f"{bed_prefix}.bed")
    raw_bytes = bed_path.read_bytes()
    assert raw_bytes[:3] == b"\x6c\x1b\x01", "Unexpected PLINK .bed header"
    row_bytes = (n_ind + 3) // 4
    assert len(raw_bytes) == 3 + n_bim * row_bytes, f"BED size mismatch: {len(raw_bytes)} vs {3 + n_bim * row_bytes}"

    bed_arr = np.frombuffer(raw_bytes, dtype=np.uint8, offset=3).reshape(n_bim, row_bytes)
    sub_bytes = bed_arr[bim_rows]  # (m_keep, row_bytes)

    # Decode 2-bit PLINK genotypes: 0->2(A1/A1), 1->3(miss), 2->1(het), 3->0(A2/A2)
    lut_noflip = np.array([2, 3, 1, 0], dtype=np.uint8)
    lut_flip = np.array([0, 3, 1, 2], dtype=np.uint8)

    b0 = sub_bytes & 0x03
    b1 = (sub_bytes >> 2) & 0x03
    b2 = (sub_bytes >> 4) & 0x03
    b3 = (sub_bytes >> 6) & 0x03
    codes = np.empty((m_keep, row_bytes * 4), dtype=np.uint8)
    codes[:, 0::4] = b0
    codes[:, 1::4] = b1
    codes[:, 2::4] = b2
    codes[:, 3::4] = b3
    codes = codes[:, :n_ind]  # (m_keep, n_ind)

    geno_snp_major = np.empty_like(codes)
    geno_snp_major[~flips] = lut_noflip[codes[~flips]]
    geno_snp_major[flips] = lut_flip[codes[flips]]

    # Transpose to (n_ind, m_keep)
    geno = np.ascontiguousarray(geno_snp_major.T)
    return dict(
        iids=fam_iids,
        fine_pops=fine_pops,
        broad_groups=broad_groups,
        aadr_idx=aadr_idx,
        geno=geno,
        n_flipped=int(flips.sum()),
    )


# ---------------- Parallel worker for coverage-downsampled 272-Ashkenazi IBD ----------------
_G_DS = {}


def _init_ds_worker(t2_path: str, chrom_f, bp_f, tv_f, af_f, ld2):
    t2 = np.load(t2_path)
    _G_DS["grid"] = PrecompGrid2State(chrom_f[ld2], bp_f[ld2], t2["cm"][ld2], af_f[ld2])
    _G_DS["chrom_f"] = chrom_f
    _G_DS["bp_f"] = bp_f
    _G_DS["tv_f"] = tv_f
    _G_DS["af_f"] = af_f
    _G_DS["ld2"] = ld2
    # Extract strictly public 272 Gladstein-Hammer Ashkenazi controls only
    _G_DS["gh_f"] = t2["gh_geno"]
    _G_DS["gh_ld"] = t2["gh_geno"][:, ld2]


def _score_one_target_vs_272(task: tuple[str, str, int, np.ndarray]) -> dict:
    label, mode, seed, anc_full = task
    grid = _G_DS["grid"]
    chrom_f, bp_f, tv_f, af_f, ld2 = _G_DS["chrom_f"], _G_DS["bp_f"], _G_DS["tv_f"], _G_DS["af_f"], _G_DS["ld2"]
    gh_f, gh_ld = _G_DS["gh_f"], _G_DS["gh_ld"]
    anc_ld = anc_full[ld2]
    n_ld_called = int((anc_ld < 3).sum())
    n_all_called = int((anc_full < 3).sum())

    prim_segs = 0
    prim_cm = 0.0
    prim_carriers = set()
    all_segs = 0
    all_cm = 0.0
    all_carriers = set()

    for gi in range(gh_f.shape[0]):
        segs, th = grid.scan_2state(gh_ld[gi], anc_ld, min_cm=4.5, min_llr_report=14.0)
        if not segs:
            continue
        for s in segs:
            aud = audit_segment_full(s, gh_f[gi], anc_full, af_f, chrom_f, bp_f, tv_f, th)
            clean = (
                aud["long_ld_flag"] == "none"
                and s["max_gap_mb"] < 3.0
                and s["n_called_ld"] >= 45
                and aud["n_unpruned_hom"] >= 20
                and aud["cm_per_mb"] >= 0.25
                and aud["tv_llr"] > 0.0
            )
            if not clean:
                continue
            is_p = (s["length_cm"] >= T2_PRIM_CM and s["llr_ibd"] >= T2_PRIM_LLR and aud["ibs0_ratio"] <= T2_PRIM_IBS0)
            is_s = (s["length_cm"] >= T2_SEC_CM and s["llr_ibd"] >= T2_SEC_LLR and aud["ibs0_ratio"] <= T2_SEC_IBS0)
            if is_p:
                prim_segs += 1
                prim_cm += s["length_cm"]
                prim_carriers.add(gi)
            if is_p or is_s:
                all_segs += 1
                all_cm += s["length_cm"]
                all_carriers.add(gi)

    return dict(
        genetic_id=label,
        mode=mode,
        seed=seed,
        n_ld_called=n_ld_called,
        n_all_called=n_all_called,
        prim_segs=prim_segs,
        prim_carriers=len(prim_carriers),
        prim_cm_per_aj=prim_cm / 272.0,
        all_segs=all_segs,
        all_carriers=len(all_carriers),
        all_cm_per_aj=all_cm / 272.0,
    )


def run_pca_and_project(
    mod_geno: np.ndarray,
    mod_iids: list[str],
    mod_pops: list[str],
    mod_broad: list[str],
    anc_geno: np.ndarray,
    anc_meta: list[dict],
    is_tv_sub: np.ndarray,
    n_pcs: int = 10,
) -> tuple[list[dict], np.ndarray]:
    """
    Fit modern SVD PCA (Gram eigendecomposition) and project ancient individuals via unbiased
    least-squares projection (L_m^T L_m)^{-1} L_m^T z_m on both All SNPs and Transversions only.
    """
    n_mod, m_snps = mod_geno.shape
    valid_m = mod_geno < 3
    miss_rate = 1.0 - valid_m.mean(axis=0)
    cnt = valid_m.sum(axis=0).astype(np.float64)
    p = np.where(valid_m, mod_geno, 0).sum(axis=0) / np.maximum(2.0 * cnt, 1.0)
    keep = (miss_rate <= 0.05) & (p >= 0.01) & (p <= 0.99)
    idx_k = np.where(keep)[0]
    p_k = p[idx_k]
    sd_k = np.sqrt(2.0 * p_k * (1.0 - p_k))
    tv_k = is_tv_sub[idx_k]

    gm = mod_geno[:, idx_k].astype(np.float64)
    vm = gm < 3.0
    Z = np.where(vm, (gm - 2.0 * p_k) / sd_k, 0.0)  # (n_mod, m_k)

    # Exact SVD via n_mod x n_mod Gram matrix (fast and numerically exact for n_mod << m_k)
    G = Z @ Z.T
    evals, evecs = np.linalg.eigh(G)
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]
    pos_evals = evals[:n_pcs]
    U = evecs[:, :n_pcs]  # (n_mod, K)
    S = np.sqrt(np.maximum(pos_evals, 1e-12))
    # Modern PC coordinates = U * S (so variance along PC k equals eval_k)
    mod_coords = U * S[None, :]
    # Orthonormal SNP loadings V = Z^T U / S -> (m_k, K), V^T V = I_K
    V = (Z.T @ U) / S[None, :]
    var_exp = evals[:n_pcs] / float(np.sum(np.maximum(evals, 0.0)))

    rows = []
    for i in range(n_mod):
        row = dict(
            sample_type="modern",
            genetic_id=mod_iids[i],
            indiv_id=mod_iids[i],
            site="modern",
            group=mod_pops[i],
            broad_group=mod_broad[i],
            proj_mode="modern_fit",
            n_snps_used=int(vm[i].sum()),
        )
        for k in range(n_pcs):
            row[f"PC{k+1}"] = round(float(mod_coords[i, k]), 5)
        rows.append(row)

    # Project ancient individuals (All SNPs and Transversions only) via unbiased LSQ
    for proj_mode, snp_mask in (("all_snps", np.ones(len(idx_k), dtype=bool)), ("tv_only", tv_k)):
        for i, meta in enumerate(anc_meta):
            ga = anc_geno[i, idx_k]
            obs = (ga < 3) & snp_mask
            n_obs = int(obs.sum())
            if n_obs < 1000:
                continue
            z_obs = (ga[obs].astype(np.float64) - 2.0 * p_k[obs]) / sd_k[obs]
            L_obs = V[obs]  # (n_obs, K)
            gram_L = L_obs.T @ L_obs
            rhs = L_obs.T @ z_obs
            coords = np.linalg.solve(gram_L + 1e-8 * np.eye(n_pcs), rhs)
            row = dict(
                sample_type="ancient_projected",
                genetic_id=meta["genetic_id"],
                indiv_id=meta["indiv_id"],
                site=meta["site"],
                group=meta["subgroup"],
                broad_group=meta["site"],
                proj_mode=proj_mode,
                n_snps_used=n_obs,
            )
            for k in range(n_pcs):
                row[f"PC{k+1}"] = round(float(coords[k]), 5)
            rows.append(row)

    return rows, var_exp


def main():
    t0 = time.time()
    print("=== 01_within_cohort_standing: Loading strictly public datasets ===", flush=True)

    roq_path = AADR_CACHE / "roquetes_11_called.npz"
    en_path = AADR_CACHE / "erfurt_norwich_50_aut.npz"
    t1_path = AADR_CACHE / "tier1_full.npz"
    t2_path = AADR_CACHE / "tier2_matched.npz"
    sim_path = AADR_CACHE / "sim_donors_1kg.npz"
    roster_path = AADR_CACHE / "roster.tsv"
    snp_path = SHARED_PUBLIC / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    kh_prefix = SHARED_PUBLIC / "khazar3_1-22_maf0.01mind0.035geno0.005"
    kh_meta = SHARED_PUBLIC / "khazar3_public_samples.tsv"

    # Record public input provenance manifest (public accessions & checksums only)
    input_records = [
        ("PRJEB107193_Tarrega_11_called_2M", roq_path, "11 medieval 1348 CE Tàrrega genomes called on 1,145,078 AADR 2M SNPs"),
        ("AADR_v66p1_Erfurt_Norwich_50_2M", en_path, "44 Erfurt + 6 Norwich medieval Jewish AADR v66.p1 rows on 1,145,078 SNPs"),
        ("AADR_v66p1_Ancient_Comparators_2M", t1_path, "Public ancient/medieval comparator arrays and SNP grid metadata only"),
        ("GladsteinHammer_272_AJ_Tier2", t2_path, "Public 272 modern Ashkenazi Jewish controls on 232,939 / 134,042 LD SNPs only"),
        ("1000G_CEU_TSI_Donors_2M", sim_path, "Public 1000 Genomes CEU/TSI diploid donors on 1,145,078 SNPs"),
        ("AADR_v66p1_2M_SNP_map", snp_path, "Public AADR v66.p1 2M SNP coordinates and alleles"),
        ("Behar2013_Global_Jewish_BED", Path(f"{kh_prefix}.bed"), "Public Behar et al. 2013 1,774-sample modern Jewish & West Eurasian PLINK BED"),
        ("Behar2013_Global_Jewish_BIM", Path(f"{kh_prefix}.bim"), "Public Behar et al. 2013 270,898-SNP PLINK BIM"),
        ("Behar2013_Global_Jewish_FAM", Path(f"{kh_prefix}.fam"), "Public Behar et al. 2013 1,774-sample PLINK FAM"),
        ("Behar2013_Public_Metadata", kh_meta, "Public population labels for Behar et al. 2013 samples"),
    ]
    with (OUT / "inputs.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["public_dataset", "bytes", "sha256", "note"])
        for label, p, note in input_records:
            w.writerow([label, p.stat().st_size, sha256_file(p), note])

    # Load strictly public arrays
    roq = np.load(roq_path, allow_pickle=True)
    en = np.load(en_path, allow_pickle=True)
    t1 = np.load(t1_path, allow_pickle=True)
    t2 = np.load(t2_path, allow_pickle=True)
    sim = np.load(sim_path, allow_pickle=True)

    chrom = t1["chrom"]
    bp37 = t1["bp37"]
    cm = t1["cm"]
    is_tv = t1["is_tv"]
    af_med = t1["af_med"]
    anc_geno_t1 = t1["anc_geno"]
    anc_ids_t1 = [str(x) for x in t1["anc_ids"]]

    # Roster metadata for ancient/medieval comparators in tier1_full
    roster_subrole = {}
    with roster_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            roster_subrole[r["genetic_id"]] = r["subrole"]

    # Build unified 61-row medieval Jewish cohort table (11 Tàrrega + 44 Erfurt + 6 Norwich)
    med_meta = []
    med_geno_list = []

    for i, name in enumerate(roq["individuals"]):
        nm = str(name)
        g = roq["merged_geno"][i]
        med_meta.append(dict(
            genetic_id=nm, indiv_id=nm, site="Tarrega", subgroup="Tarrega_1348",
            snps_2m=int((g < 3).sum()), tv_2m=int(((g < 3) & is_tv).sum()),
            tech="TW_WGS", age="1348_pogrom", mt="published",
        ))
        med_geno_list.append(g)

    for i in range(len(en["genetic_id"])):
        gid = str(en["genetic_id"][i])
        iid = str(en["indiv_id"][i])
        site = str(en["site"][i])
        grp = str(en["group"][i])
        if site == "Norwich":
            sub = "Norwich_prim" if gid in NORWICH_PRIM_BEST else "Norwich_lowcov"
        elif "lowEastEU" in grp:
            sub = "Erfurt_ME"
        elif "highEastEU" in grp:
            sub = "Erfurt_EU"
        else:
            sub = "Erfurt_unassigned"
        tech = "AG.TW" if gid.endswith(".AG.TW") else gid.split(".")[-1]
        g = en["aut_geno"][i]
        med_meta.append(dict(
            genetic_id=gid, indiv_id=iid, site=site, subgroup=sub,
            snps_2m=int((g < 3).sum()), tv_2m=int(((g < 3) & is_tv).sum()),
            tech=tech, age=str(en["age"][i]), mt=str(en["mt"][i]),
        ))
        med_geno_list.append(g)

    med_geno = np.vstack(med_geno_list)  # (61, 1145078)
    gid_to_med_idx = {m["genetic_id"]: i for i, m in enumerate(med_meta)}
    print(f"Loaded {len(med_meta)} medieval Jewish rows ({med_geno.shape[1]:,} AADR 2M SNPs)", flush=True)

    # Load 1000G diploid CEU & TSI
    sim_g = sim["geno"]
    sim_grp = np.array([str(x) for x in sim["groups"]])
    is_dip_sim = (sim_g == 1).sum(axis=1) > 10000
    p_ceu = freq_from_geno(sim_g[is_dip_sim & (sim_grp == "CEU")])
    p_tsi = freq_from_geno(sim_g[is_dip_sim & (sim_grp == "TSI")])
    print(f"1000G diploid controls: CEU={int((is_dip_sim & (sim_grp == 'CEU')).sum())}, TSI={int((is_dip_sim & (sim_grp == 'TSI')).sum())}", flush=True)

    # Ancient/medieval comparator allele frequencies from tier1_full.npz (public rows only)
    comp_groups = collections.defaultdict(list)
    for i, gid in enumerate(anc_ids_t1):
        sr = roster_subrole.get(gid, "")
        if sr in (
            "Medieval_Italy", "Medieval_Spain", "Medieval_Germany", "Medieval_United_Kingdom",
            "Medieval_Poland", "Medieval_Hungary", "Medieval_Lebanon",
            "Ancient_Imperial_Italy", "Ancient_Iberia", "Ancient_Punic_Tunisia",
            "Ancient_Levant", "Ancient_Roman_Byzantine_Anatolia",
        ):
            comp_groups[sr].append(i)
    p_comp = {k: freq_from_geno(anc_geno_t1[idxs]) for k, idxs in comp_groups.items()}
    print("Ancient/medieval comparator groups:", {k: len(v) for k, v in sorted(comp_groups.items())}, flush=True)

    # 272 Gladstein-Hammer Ashkenazi allele frequencies on 2M indices
    t1_idx_t2 = t2["t1_idx"]
    p_aj272 = np.full(len(chrom), np.nan, dtype=np.float64)
    p_aj272[t1_idx_t2] = freq_from_geno(t2["gh_geno"])

    # Load AADR 2M alleles and align Behar 2013 (khazar3)
    print("\n=== Aligning Behar 2013 (1,774 modern samples) onto AADR 2M grid ===", flush=True)
    aadr_a1, aadr_a2 = load_aadr_2m_alleles(snp_path, chrom, bp37)
    kh = load_behar2013_aligned(kh_prefix, kh_meta, chrom, bp37, aadr_a1, aadr_a2)
    kh_aadr_idx = kh["aadr_idx"]
    kh_geno = kh["geno"]
    kh_pops = np.array(kh["fine_pops"])
    print(f"Aligned {len(kh_aadr_idx):,} unambiguous SNPs (flipped={kh['n_flipped']:,}) across {kh_geno.shape[0]} samples", flush=True)

    # Hard allele-alignment validation gate & array-artifact QC filter
    kh_eur_mask = np.isin(kh_pops, ["French", "Italian", "Tuscan", "ItalyAbruzzo", "Sicily", "Spaniards", "Orcadian", "Hungarians", "Romanians"])
    p_kh_eur = freq_from_geno(kh_geno[kh_eur_mask])
    p_ref_eur = t1["af_eur"][kh_aadr_idx]
    bad_arr = np.isfinite(p_kh_eur) & np.isfinite(p_ref_eur) & (np.abs(p_kh_eur - p_ref_eur) > 0.25)
    n_bad_arr = int(bad_arr.sum())
    if n_bad_arr > 0:
        keep_clean_arr = ~bad_arr
        kh_aadr_idx = kh_aadr_idx[keep_clean_arr]
        kh_geno = np.ascontiguousarray(kh_geno[:, keep_clean_arr])
        p_kh_eur = p_kh_eur[keep_clean_arr]
        p_ref_eur = p_ref_eur[keep_clean_arr]
    ok_e = np.isfinite(p_kh_eur) & np.isfinite(p_ref_eur)
    r_eur = float(np.corrcoef(p_kh_eur[ok_e], p_ref_eur[ok_e])[0, 1])
    diff_eur = float(np.mean(p_kh_eur[ok_e] - p_ref_eur[ok_e]))

    kh_aj_mask = np.isin(kh_pops, ["Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews"])
    p_kh_aj = freq_from_geno(kh_geno[kh_aj_mask])
    p_aj272_sub = p_aj272[kh_aadr_idx]
    ok2 = np.isfinite(p_kh_aj) & np.isfinite(p_aj272_sub)
    r_aj = float(np.corrcoef(p_kh_aj[ok2], p_aj272_sub[ok2])[0, 1])
    diff_aj = float(np.mean(p_kh_aj[ok2] - p_aj272_sub[ok2]))
    print(f"Array QC dropped {n_bad_arr} discordant SNPs (|p_EUR - af_eur| > 0.25) -> {len(kh_aadr_idx):,} clean SNPs", flush=True)
    print(f"Allele alignment gate: khazar3 EUR (n={int(kh_eur_mask.sum())}) vs AADR af_eur: r={r_eur:.6f}, mean_diff={diff_eur:+.5f}", flush=True)
    print(f"Allele alignment gate: khazar3 AJ (n={int(kh_aj_mask.sum())}) vs GH272 AJ:      r={r_aj:.6f}, mean_diff={diff_aj:+.5f}", flush=True)
    assert r_eur > 0.992 and abs(diff_eur) < 0.005, f"EUR alignment gate failed: r={r_eur}, diff={diff_eur}"
    assert r_aj > 0.970 and abs(diff_aj) < 0.005, f"AJ alignment gate failed: r={r_aj}, diff={diff_aj}"

    # =========================================================================
    # MODULE 1: Full-density 1.145M-SNP Ancient/Medieval f4 Battery
    # =========================================================================
    print("\n=== Module 1: Full-density 1.145M-SNP ancient/medieval f4 battery ===", flush=True)
    roq_all_gids = [m["genetic_id"] for m in med_meta if m["site"] == "Tarrega"]
    roq_excl_roq7 = [g for g in roq_all_gids if g != "ROQ7"]

    def pool_freq(gid_list: list[str], exclude_indivs: set[str]) -> np.ndarray:
        idxs = [gid_to_med_idx[g] for g in gid_list if med_meta[gid_to_med_idx[g]]["indiv_id"] not in exclude_indivs]
        return freq_from_geno(med_geno[idxs])

    # Build target list: all 61 individual rows + 8 cohort summaries
    f4_targets = []
    for i, m in enumerate(med_meta):
        f4_targets.append((m["genetic_id"], m["indiv_id"], m["site"], m["subgroup"], m["tech"], m["snps_2m"], freq_from_geno(med_geno[i]), family_members(m["indiv_id"])))

    cohort_defs = [
        ("COHORT_Tarrega_all", "Tarrega", "Cohort", roq_all_gids, set()),
        ("COHORT_Tarrega_excl_ROQ7", "Tarrega", "Cohort", roq_excl_roq7, {"ROQ7"}),
        ("COHORT_Tarrega_ROQ4_5_7", "Tarrega", "Cohort", ["ROQ4", "ROQ5", "ROQ7"], {"ROQ7"}),
        ("COHORT_Tarrega_ROQ2_3_13", "Tarrega", "Cohort", ["ROQ2", "ROQ3", "ROQ13"], set()),
        ("COHORT_Erfurt_ME_all", "Erfurt", "Cohort", ERFURT_ME_REF_BEST, set()),
        ("COHORT_Erfurt_ME_excl_I14852", "Erfurt", "Cohort", [g for g in ERFURT_ME_REF_BEST if g != "I14852.AG.TW"], {"I14852"}),
        ("COHORT_Erfurt_EU_all", "Erfurt", "Cohort", ERFURT_EU_REF_BEST, set()),
        ("COHORT_Norwich_prim", "Norwich", "Cohort", NORWICH_PRIM_BEST, set()),
    ]
    for cname, csite, csub, gids, extra_ex in cohort_defs:
        idxs = [gid_to_med_idx[g] for g in gids]
        ex = set(extra_ex) | {med_meta[k]["indiv_id"] for k in idxs}
        pf = freq_from_geno(med_geno[idxs])
        f4_targets.append((cname, cname, csite, csub, "pool", int(np.isfinite(pf).sum()), pf, ex))

    anc_f4_rows = []
    for gid, iid, site, sub, tech, n_snps, p_x, ex_ind in f4_targets:
        ex_me = ex_ind | {"I14852"}
        ex_roq = ex_ind | {"ROQ7"}
        p_erf_eu = pool_freq(ERFURT_EU_REF_BEST, ex_ind)
        p_erf_me = pool_freq(ERFURT_ME_REF_BEST, ex_me)
        p_tar_loo = pool_freq(roq_excl_roq7, ex_roq)
        p_nor_loo = pool_freq(NORWICH_PRIM_BEST, ex_ind)

        # Sign convention: f4(P1, X; P3, P4) = E[(p1 - pX)(p3 - p4)].
        # Positive f4 means X shares MORE alleles with P4 than P3 relative to P1!
        # Wait: verify algebra! (p1 - pX)(p3 - p4) = (pX - p1)(p4 - p3)!
        # So POSITIVE f4(P1, X; P3, P4) = X pulls toward P4 over P3!
        tests = [
            ("LOO_ErfurtME_over_ErfurtEU", p_ceu, p_x, p_erf_eu, p_erf_me),
            ("LOO_Tarrega_over_ErfurtEU", p_ceu, p_x, p_erf_eu, p_tar_loo),
            ("LOO_Tarrega_over_ErfurtME", p_ceu, p_x, p_erf_me, p_tar_loo),
            ("LOO_Norwich_over_ErfurtEU", p_ceu, p_x, p_erf_eu, p_nor_loo),
            ("LOO_Norwich_over_Tarrega", p_ceu, p_x, p_tar_loo, p_nor_loo),
            ("AncIberia_over_MedItaly", p_ceu, p_x, p_comp["Medieval_Italy"], p_comp["Ancient_Iberia"]),
            ("AncIberia_over_TSI", p_ceu, p_x, p_tsi, p_comp["Ancient_Iberia"]),
            ("Punic_over_ImpRome", p_ceu, p_x, p_comp["Ancient_Imperial_Italy"], p_comp["Ancient_Punic_Tunisia"]),
            ("Punic_over_TSI", p_ceu, p_x, p_tsi, p_comp["Ancient_Punic_Tunisia"]),
            ("AncLevant_over_TSI", p_ceu, p_x, p_tsi, p_comp["Ancient_Levant"]),
            ("ImpRome_over_TSI", p_ceu, p_x, p_tsi, p_comp["Ancient_Imperial_Italy"]),
            ("MedPoland_over_AncLevant_TSIout", p_tsi, p_x, p_comp["Ancient_Levant"], p_comp["Medieval_Poland"]),
            ("MedGermany_over_AncLevant_TSIout", p_tsi, p_x, p_comp["Ancient_Levant"], p_comp["Medieval_Germany"]),
            ("AJ272_over_MedUK", p_ceu, p_x, p_comp["Medieval_United_Kingdom"], p_aj272),
        ]
        for tname, p1, p2, p3, p4 in tests:
            ea, sa, za, na, nba = compute_f4_jackknife(p1, p2, p3, p4, chrom, cm, mask=None)
            et, st, zt, nt, nbt = compute_f4_jackknife(p1, p2, p3, p4, chrom, cm, mask=is_tv)
            anc_f4_rows.append(dict(
                genetic_id=gid, indiv_id=iid, site=site, subgroup=sub, tech=tech, snps_2m=n_snps,
                test=tname,
                all_f4=f"{ea:.6f}" if np.isfinite(ea) else "NA",
                all_se=f"{sa:.6f}" if np.isfinite(sa) else "NA",
                all_z=f"{za:.2f}" if np.isfinite(za) else "NA",
                all_snps=na,
                tv_f4=f"{et:.6f}" if np.isfinite(et) else "NA",
                tv_se=f"{st:.6f}" if np.isfinite(st) else "NA",
                tv_z=f"{zt:.2f}" if np.isfinite(zt) else "NA",
                tv_snps=nt,
            ))

    with (OUT / "f4_ancient_axes.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(anc_f4_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(anc_f4_rows)
    print(f"Wrote outputs/f4_ancient_axes.tsv ({len(anc_f4_rows)} rows) in {time.time()-t0:.1f}s", flush=True)

    # =========================================================================
    # MODULE 2: Modern Jewish Diaspora & Mediterranean f4 Battery (Yoruba outgroup)
    # =========================================================================
    print("\n=== Module 2: Modern Jewish diaspora & Mediterranean f4 battery (Yoruba outgroup) ===", flush=True)
    ch_kh = chrom[kh_aadr_idx]
    cm_kh = cm[kh_aadr_idx]
    tv_kh = is_tv[kh_aadr_idx]

    def kh_group_freq(pop_names: list[str]) -> tuple[np.ndarray, int]:
        m = np.isin(kh_pops, pop_names)
        return freq_from_geno(kh_geno[m]), int(m.sum())

    kh_pop_defs = {
        "Yoruba": ["Yoruba"],
        "Ashkenazi_East": ["Ashkenazi_East"],
        "Ashkenazi_West": ["Ashkenazi_West"],
        "Ashkenazi_All": ["Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews"],
        "FranceJewF": ["FranceJewF"],
        "ItalyJew": ["ItalyJew"],
        "Sephardic_Jews": ["Sephardic_Jews"],
        "Morocco_Jews": ["Morocco_Jews"],
        "Maghrebi_Jews_All": ["Morocco_Jews", "AlgeriaJew", "TunisiaJew", "LibyaJew"],
        "Iraq_Jews": ["Iraq_Jews"],
        "Spaniards": ["Spaniards"],
        "French": ["French"],
        "Italy_South": ["Sicily", "ItalyAbruzzo"],
        "Sicily": ["Sicily"],
        "Moroccans": ["Moroccans"],
        "Lebanese_Druze": ["Lebanese", "Druze"],
        "EastEur_PolLith": ["Poland", "Pole_Poland", "Lithuanians"],
    }
    p_kh = {}
    kh_counts = {}
    for k, names in kh_pop_defs.items():
        p_kh[k], kh_counts[k] = kh_group_freq(names)
    print("Modern Behar 2013 group sizes:", kh_counts, flush=True)

    mod_f4_rows = []
    for gid, iid, site, sub, tech, n_snps, p_x_full, _ in f4_targets:
        p_x = p_x_full[kh_aadr_idx]
        p_yor = p_kh["Yoruba"]
        # Positive f4(Yoruba, X; P3, P4) = X pulls toward P4 over P3!
        tests = [
            ("Sephardic_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["Sephardic_Jews"]),
            ("MoroccoJew_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["Morocco_Jews"]),
            ("MaghrebiJew_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["Maghrebi_Jews_All"]),
            ("ItalyJew_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["ItalyJew"]),
            ("FranceJew_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["FranceJewF"]),
            ("AshkW_over_AshkE", p_yor, p_x, p_kh["Ashkenazi_East"], p_kh["Ashkenazi_West"]),
            ("Sephardic_over_ItalyJew", p_yor, p_x, p_kh["ItalyJew"], p_kh["Sephardic_Jews"]),
            ("MoroccoJew_over_ItalyJew", p_yor, p_x, p_kh["ItalyJew"], p_kh["Morocco_Jews"]),
            ("FranceJew_over_Sephardic", p_yor, p_x, p_kh["Sephardic_Jews"], p_kh["FranceJewF"]),
            ("Spaniards_over_ItalySouth", p_yor, p_x, p_kh["Italy_South"], p_kh["Spaniards"]),
            ("Moroccans_over_Sicily", p_yor, p_x, p_kh["Sicily"], p_kh["Moroccans"]),
            ("LebaneseDruze_over_Sicily", p_yor, p_x, p_kh["Sicily"], p_kh["Lebanese_Druze"]),
            ("EastEur_over_Sicily", p_yor, p_x, p_kh["Sicily"], p_kh["EastEur_PolLith"]),
            ("French_over_Spaniards", p_yor, p_x, p_kh["Spaniards"], p_kh["French"]),
        ]
        for tname, p1, p2, p3, p4 in tests:
            ea, sa, za, na, _ = compute_f4_jackknife(p1, p2, p3, p4, ch_kh, cm_kh, mask=None)
            et, st, zt, nt, _ = compute_f4_jackknife(p1, p2, p3, p4, ch_kh, cm_kh, mask=tv_kh)
            mod_f4_rows.append(dict(
                genetic_id=gid, indiv_id=iid, site=site, subgroup=sub, tech=tech, snps_2m=n_snps,
                test=tname,
                all_f4=f"{ea:.6f}" if np.isfinite(ea) else "NA",
                all_se=f"{sa:.6f}" if np.isfinite(sa) else "NA",
                all_z=f"{za:.2f}" if np.isfinite(za) else "NA",
                all_snps=na,
                tv_f4=f"{et:.6f}" if np.isfinite(et) else "NA",
                tv_se=f"{st:.6f}" if np.isfinite(st) else "NA",
                tv_z=f"{zt:.2f}" if np.isfinite(zt) else "NA",
                tv_snps=nt,
            ))

    with (OUT / "f4_modern_diaspora.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(mod_f4_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(mod_f4_rows)
    print(f"Wrote outputs/f4_modern_diaspora.tsv ({len(mod_f4_rows)} rows) in {time.time()-t0:.1f}s", flush=True)

    # =========================================================================
    # MODULE 3: Full 61 x 61 Medieval Jewish P0_all / P0_tv Centrality
    # =========================================================================
    print("\n=== Module 3: Full 61 x 61 medieval Jewish P0 centrality & within-site drift ===", flush=True)
    n_med = len(med_meta)
    het_exp = 2.0 * af_med * (1.0 - af_med)
    raw_all = np.full((n_med, n_med), np.nan, dtype=np.float64)
    raw_tv = np.full((n_med, n_med), np.nan, dtype=np.float64)
    joint_all = np.zeros((n_med, n_med), dtype=np.int32)
    joint_tv = np.zeros((n_med, n_med), dtype=np.int32)

    tar_erf_raw_all = []
    tar_erf_raw_tv = []
    for i in range(n_med):
        gi = med_geno[i]
        vi = gi < 3
        for j in range(i + 1, n_med):
            gj = med_geno[j]
            b = vi & (gj < 3)
            nb = int(b.sum())
            joint_all[i, j] = joint_all[j, i] = nb
            if nb < 10_000:
                continue
            bt = b & is_tv
            nbt = int(bt.sum())
            joint_tv[i, j] = joint_tv[j, i] = nbt
            ra = float((gi[b] != gj[b]).mean() / het_exp[b].mean())
            rt = float((gi[bt] != gj[bt]).mean() / het_exp[bt].mean()) if nbt >= 2000 else np.nan
            raw_all[i, j] = raw_all[j, i] = ra
            raw_tv[i, j] = raw_tv[j, i] = rt
            s1, s2 = med_meta[i]["site"], med_meta[j]["site"]
            id1, id2 = med_meta[i]["indiv_id"], med_meta[j]["indiv_id"]
            if {s1, s2} == {"Tarrega", "Erfurt"} and nb >= 50_000 and not ({id1, id2} == {"ROQ7", "I14852"}):
                tar_erf_raw_all.append(ra)
                if np.isfinite(rt):
                    tar_erf_raw_tv.append(rt)

    c_all = float(np.median(tar_erf_raw_all))
    c_tv = float(np.median(tar_erf_raw_tv))
    p0_all = raw_all / c_all
    p0_tv = raw_tv / c_tv
    print(f"Unrelated Tarrega-Erfurt median scaling: c_all={c_all:.5f}, c_tv={c_tv:.5f} (n={len(tar_erf_raw_all)} pairs)", flush=True)

    # Canonical unique partner sets for clean centrality (one best library per unique individual)
    tar_high = ["ROQ1", "ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"]
    erf_me_ag_only = ["I13867.AG", "I14736.AG", "I13864.AG", "I14903.AG", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG", "I13861.AG", "I14739.AG", "I13863.AG", "I14741.AG", "I14852.AG"]

    def mean_p0_to(i_idx: int, partner_gids: list[str], extra_excl: set[str] | None = None, min_snps: int = 30_000):
        ex = family_members(med_meta[i_idx]["indiv_id"]) | (extra_excl or set())
        vals_a, vals_t = [], []
        for pg in partner_gids:
            j = gid_to_med_idx[pg]
            if med_meta[j]["indiv_id"] in ex:
                continue
            if joint_all[i_idx, j] >= min_snps and np.isfinite(p0_tv[i_idx, j]):
                vals_a.append(p0_all[i_idx, j])
                vals_t.append(p0_tv[i_idx, j])
        if not vals_t:
            return (np.nan, np.nan, np.nan, np.nan, 0)
        return (
            float(np.mean(vals_a)), float(np.median(vals_a)),
            float(np.mean(vals_t)), float(np.median(vals_t)), len(vals_t),
        )

    cent_rows = []
    for i, m in enumerate(med_meta):
        if m["snps_2m"] < 70_000:
            continue
        ma_tar, _, mt_tar, medt_tar, nt_tar = mean_p0_to(i, tar_high, extra_excl={"ROQ7"} if m["indiv_id"] == "I14852" else None)
        ma_me, _, mt_me, medt_me, nt_me = mean_p0_to(i, ERFURT_ME_REF_BEST, extra_excl={"I14852"} if m["indiv_id"] == "ROQ7" else None)
        ma_me_ag, _, mt_me_ag, _, nt_me_ag = mean_p0_to(i, erf_me_ag_only, extra_excl={"I14852"} if m["indiv_id"] == "ROQ7" else None)
        ma_eu, _, mt_eu, medt_eu, nt_eu = mean_p0_to(i, ERFURT_EU_REF_BEST)
        ma_nor, _, mt_nor, _, nt_nor = mean_p0_to(i, NORWICH_PRIM_BEST)
        own_mt = mt_tar if m["site"] == "Tarrega" else (mt_me if m["subgroup"] == "Erfurt_ME" else (mt_eu if m["subgroup"] == "Erfurt_EU" else mt_nor))
        # Closest non-kin partner in own site
        ex_self = family_members(m["indiv_id"])
        best_own_tv = np.nan
        best_own_id = "NA"
        for j, mj in enumerate(med_meta):
            if mj["site"] == m["site"] and mj["indiv_id"] not in ex_self and joint_all[i, j] >= 30_000 and np.isfinite(p0_tv[i, j]):
                if not np.isfinite(best_own_tv) or p0_tv[i, j] < best_own_tv:
                    best_own_tv = p0_tv[i, j]
                    best_own_id = mj["genetic_id"]
        cent_rows.append(dict(
            genetic_id=m["genetic_id"], indiv_id=m["indiv_id"], site=m["site"], subgroup=m["subgroup"],
            tech=m["tech"], snps_2m=m["snps_2m"],
            own_group_mean_p0_tv=f"{own_mt:.5f}" if np.isfinite(own_mt) else "NA",
            mean_p0_tv_to_Tarrega_excl=f"{mt_tar:.5f}" if np.isfinite(mt_tar) else "NA",
            med_p0_tv_to_Tarrega_excl=f"{medt_tar:.5f}" if np.isfinite(medt_tar) else "NA",
            n_tar=nt_tar,
            mean_p0_tv_to_ErfurtME_excl=f"{mt_me:.5f}" if np.isfinite(mt_me) else "NA",
            med_p0_tv_to_ErfurtME_excl=f"{medt_me:.5f}" if np.isfinite(medt_me) else "NA",
            n_me=nt_me,
            mean_p0_tv_to_ErfurtME_AGonly=f"{mt_me_ag:.5f}" if np.isfinite(mt_me_ag) else "NA",
            mean_p0_tv_to_ErfurtEU=f"{mt_eu:.5f}" if np.isfinite(mt_eu) else "NA",
            mean_p0_tv_to_Norwich=f"{mt_nor:.5f}" if np.isfinite(mt_nor) else "NA",
            mean_p0_all_to_Tarrega_excl=f"{ma_tar:.5f}" if np.isfinite(ma_tar) else "NA",
            mean_p0_all_to_ErfurtME_excl=f"{ma_me:.5f}" if np.isfinite(ma_me) else "NA",
            mean_p0_all_to_ErfurtEU=f"{ma_eu:.5f}" if np.isfinite(ma_eu) else "NA",
            closest_own_site_id=best_own_id,
            closest_own_site_p0_tv=f"{best_own_tv:.5f}" if np.isfinite(best_own_tv) else "NA",
        ))

    with (OUT / "p0_centrality.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cent_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cent_rows)
    print(f"Wrote outputs/p0_centrality.tsv ({len(cent_rows)} rows) in {time.time()-t0:.1f}s", flush=True)

    # =========================================================================
    # MODULE 4: Coverage-Downsampled 272-Ashkenazi IBD Calibration
    # =========================================================================
    print("\n=== Module 4: Coverage-downsampled 272-Ashkenazi IBD calibration ===", flush=True)
    ld2 = t2["ld_mask"]
    chrom_f2, bp_f2, tv_f2, af_f2 = t2["chrom"], t2["bp37"], t2["is_tv"], t2["af_aj"]

    ds_target_gids = [
        # Tàrrega >= 340k SNPs
        "ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1",
        # Erfurt-ME (all >= 40k Tier-2 LD SNPs + I14852.AG/TW controls)
        "I13867.AG", "I14852.AG.TW", "I14852.TW", "I14852.AG",
        "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14741.TW",
        "I14903.AG", "I13863.AG.TW", "I13863.TW", "I13865.AG",
        "I14851.AG", "I14737.AG", "I13870.AG",
        # Erfurt-EU (high-cov + AG vs SG controls)
        "I14738.SG", "I14738.AG", "I14847.SG", "I14847.AG",
        "I14740.SG", "I14740.AG", "I13862.AG", "I14904.AG",
        "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW",
        "I14850.AG", "I14853.AG",
        # Norwich primary
        "SB604.SG", "SB605.SG", "SB676.SG",
    ]
    ds_levels = [("full", None, [0]), ("ds_65k", 65_000, [101, 102, 103, 104, 105]), ("ds_50k", 50_000, [101, 102, 103, 104, 105]), ("ds_40k", 40_000, [101, 102, 103, 104, 105])]

    tasks = []
    for gid in ds_target_gids:
        mi = gid_to_med_idx[gid]
        gf_full = med_geno[mi, t1_idx_t2].copy()
        called_ld_idx = np.where(ld2 & (gf_full < 3))[0]
        called_nonld_idx = np.where((~ld2) & (gf_full < 3))[0]
        n_ld = len(called_ld_idx)
        for mode_name, target_k, seeds in ds_levels:
            if target_k is None:
                tasks.append((gid, mode_name, 0, gf_full))
            elif n_ld >= target_k:
                frac = target_k / float(n_ld)
                n_nonld_keep = int(round(len(called_nonld_idx) * frac))
                for sd in seeds:
                    rng = np.random.default_rng(sd + mi * 1000 + target_k)
                    g_ds = np.full(len(gf_full), 3, dtype=np.uint8)
                    keep_ld = rng.choice(called_ld_idx, size=target_k, replace=False)
                    keep_nonld = rng.choice(called_nonld_idx, size=n_nonld_keep, replace=False)
                    g_ds[keep_ld] = gf_full[keep_ld]
                    g_ds[keep_nonld] = gf_full[keep_nonld]
                    tasks.append((gid, mode_name, sd, g_ds))

    print(f"Dispatching {len(tasks)} target-seed scans x 272 GH Ashkenazi controls across 16 workers...", flush=True)
    get_lib()  # Compile C shared library once before spawning workers
    ds_raw = []
    with ProcessPoolExecutor(
        max_workers=16,
        initializer=_init_ds_worker,
        initargs=(str(t2_path), chrom_f2, bp_f2, tv_f2, af_f2, ld2),
    ) as ex:
        for res in ex.map(_score_one_target_vs_272, tasks):
            ds_raw.append(res)

    # Validation gate: check exact full-coverage reproduction
    full_map = {r["genetic_id"]: r for r in ds_raw if r["mode"] == "full"}
    print("Full-coverage IBD reproduction check:", flush=True)
    for k in ("ROQ4", "ROQ2", "ROQ3", "ROQ7", "ROQ13", "ROQ5", "ROQ1", "I13867.AG", "I14852.AG.TW"):
        r = full_map[k]
        print(f"  {k:14s}: ld={r['n_ld_called']:6d} prim={r['prim_segs']:3d} ({r['prim_cm_per_aj']:.2f} cM/AJ) all={r['all_segs']:3d} ({r['all_cm_per_aj']:.2f} cM/AJ)", flush=True)
    assert (
        full_map["ROQ4"]["prim_segs"] == 80
        and full_map["ROQ2"]["prim_segs"] == 44
        and full_map["ROQ3"]["prim_segs"] == 28
        and full_map["ROQ7"]["prim_segs"] == 12
        and full_map["ROQ13"]["prim_segs"] == 5
        and full_map["ROQ5"]["prim_segs"] == 0
        and full_map["ROQ1"]["prim_segs"] == 1
    ), "Full-coverage Tàrrega IBD gate mismatch!"
    assert full_map["I14852.AG.TW"]["prim_segs"] > 0 and full_map["I13867.AG"]["prim_segs"] > full_map["I14852.AG.TW"]["prim_segs"], "Full-coverage Erfurt IBD sanity gate failed!"

    # Aggregate across seeds per (genetic_id, mode)
    by_key = collections.defaultdict(list)
    for r in ds_raw:
        by_key[(r["genetic_id"], r["mode"])].append(r)

    ds_summary_rows = []
    for (gid, mode), grp_rows in sorted(by_key.items(), key=lambda x: (x[0][1], med_meta[gid_to_med_idx[x[0][0]]]["subgroup"], -np.mean([y["prim_cm_per_aj"] for y in x[1]]))):
        m = med_meta[gid_to_med_idx[gid]]
        p_segs = np.array([y["prim_segs"] for y in grp_rows], dtype=float)
        p_car = np.array([y["prim_carriers"] for y in grp_rows], dtype=float)
        p_cm = np.array([y["prim_cm_per_aj"] for y in grp_rows], dtype=float)
        a_segs = np.array([y["all_segs"] for y in grp_rows], dtype=float)
        a_cm = np.array([y["all_cm_per_aj"] for y in grp_rows], dtype=float)
        ds_summary_rows.append(dict(
            mode=mode, genetic_id=gid, indiv_id=m["indiv_id"], site=m["site"], subgroup=m["subgroup"], tech=m["tech"],
            n_seeds=len(grp_rows),
            n_ld_called=int(round(np.mean([y["n_ld_called"] for y in grp_rows]))),
            n_all_called=int(round(np.mean([y["n_all_called"] for y in grp_rows]))),
            prim_segs_mean=f"{p_segs.mean():.2f}",
            prim_segs_sd=f"{p_segs.std(ddof=1):.2f}" if len(grp_rows) > 1 else "0.00",
            prim_carriers_mean=f"{p_car.mean():.2f}",
            prim_cm_per_aj_mean=f"{p_cm.mean():.3f}",
            prim_cm_per_aj_sd=f"{p_cm.std(ddof=1):.3f}" if len(grp_rows) > 1 else "0.000",
            all_segs_mean=f"{a_segs.mean():.2f}",
            all_segs_sd=f"{a_segs.std(ddof=1):.2f}" if len(grp_rows) > 1 else "0.00",
            all_cm_per_aj_mean=f"{a_cm.mean():.3f}",
            all_cm_per_aj_sd=f"{a_cm.std(ddof=1):.3f}" if len(grp_rows) > 1 else "0.000",
        ))

    with (OUT / "downsampled_aj272_ibd.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ds_summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ds_summary_rows)
    print(f"Wrote outputs/downsampled_aj272_ibd.tsv ({len(ds_summary_rows)} rows) in {time.time()-t0:.1f}s", flush=True)

    # =========================================================================
    # MODULE 5: Projected West Eurasian & Jewish PCA (All SNPs + Transversions)
    # =========================================================================
    print("\n=== Module 5: Least-squares projected West Eurasian & Jewish PCA ===", flush=True)
    anc_kh_geno = med_geno[:, kh_aadr_idx]

    west_eurasian_pops = {
        "French", "Spaniards", "Basque", "Sardinian", "Italian", "Tuscan", "ItalyAbruzzo", "Sicily",
        "GreeceCentr", "GreeceThessaly", "Cypriots", "Poland", "Pole_Poland", "Lithuanians",
        "Belorussian", "Ukraine", "RussianKursk", "RussianOrjol", "RussianVoron", "Russia_Smol",
        "Orcadian", "Sweden", "Hungarians", "Romanians", "Bulgaria",
        "Lebanese", "Syrians", "Palestinian", "Druze", "Jordanians", "Bedouin",
        "Turks", "Armenian", "Georgians", "Adygei", "Moroccans", "Mozabite", "Egyptans",
        "Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews", "FranceJewF", "ItalyJew",
        "Sephardic_Jews", "Morocco_Jews", "AlgeriaJew", "TunisiaJew", "LibyaJew",
        "Iraq_Jews", "IranJew", "Iranian_Jews", "Yemen_Jews", "Samaritans",
    }
    med_jewish_pops = {
        "Ashkenazi_East", "Ashkenazi_West", "Ashkenazy_Jews", "FranceJewF", "ItalyJew",
        "Sephardic_Jews", "Morocco_Jews", "AlgeriaJew", "TunisiaJew", "LibyaJew", "Iraq_Jews",
        "Spaniards", "French", "Sicily", "ItalyAbruzzo", "Tuscan", "Italian",
        "GreeceCentr", "Cypriots", "Lebanese", "Druze", "Moroccans", "Poland", "Pole_Poland", "Lithuanians",
    }

    centroid_rows = []
    for pca_name, pop_set, out_file in (
        ("west_eurasian", west_eurasian_pops, OUT / "pca_west_eurasian.tsv"),
        ("med_jewish", med_jewish_pops, OUT / "pca_med_jewish.tsv"),
    ):
        m_idx = np.where(np.isin(kh_pops, list(pop_set)))[0]
        rows, var_exp = run_pca_and_project(
            kh_geno[m_idx],
            [kh["iids"][k] for k in m_idx],
            [kh["fine_pops"][k] for k in m_idx],
            [kh["broad_groups"][k] for k in m_idx],
            anc_kh_geno,
            med_meta,
            tv_kh,
            n_pcs=10,
        )
        with out_file.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {out_file.name}: {len(m_idx)} modern inds, top-4 var_exp={[round(float(x), 4) for x in var_exp[:4]]}", flush=True)

        # Compute PC1-PC4 Euclidean distances from each ancient individual to modern & ancient centroids
        def get_centroid(group_filter, sample_type="modern", proj_mode="modern_fit"):
            pts = [
                [r["PC1"], r["PC2"], r["PC3"], r["PC4"]]
                for r in rows
                if r["sample_type"] == sample_type and r["proj_mode"] == proj_mode and group_filter(r)
            ]
            return np.mean(pts, axis=0) if pts else None

        centroids = {
            "Tarrega_excl_ROQ7": get_centroid(lambda r: r["site"] == "Tarrega" and r["indiv_id"] != "ROQ7" and r["n_snps_used"] >= 30_000, "ancient_projected", "all_snps"),
            "Erfurt_ME_excl_I14852": get_centroid(lambda r: r["genetic_id"] in ERFURT_ME_REF_BEST and r["indiv_id"] != "I14852", "ancient_projected", "all_snps"),
            "Erfurt_EU": get_centroid(lambda r: r["genetic_id"] in ERFURT_EU_REF_BEST, "ancient_projected", "all_snps"),
            "Norwich_prim": get_centroid(lambda r: r["genetic_id"] in NORWICH_PRIM_BEST, "ancient_projected", "all_snps"),
            "Ashkenazi_East": get_centroid(lambda r: r["group"] == "Ashkenazi_East"),
            "Ashkenazi_West": get_centroid(lambda r: r["group"] == "Ashkenazi_West"),
            "FranceJewF": get_centroid(lambda r: r["group"] == "FranceJewF"),
            "ItalyJew": get_centroid(lambda r: r["group"] == "ItalyJew"),
            "Sephardic_Jews": get_centroid(lambda r: r["group"] == "Sephardic_Jews"),
            "Morocco_Jews": get_centroid(lambda r: r["group"] == "Morocco_Jews"),
            "Spaniards": get_centroid(lambda r: r["group"] == "Spaniards"),
            "Sicily": get_centroid(lambda r: r["group"] == "Sicily"),
            "Lebanese": get_centroid(lambda r: r["group"] == "Lebanese"),
        }

        for r in rows:
            if r["sample_type"] != "ancient_projected" or r["proj_mode"] != "all_snps":
                continue
            pt = np.array([r["PC1"], r["PC2"], r["PC3"], r["PC4"]], dtype=float)
            pt2 = pt[:2]
            crow = dict(
                pca_scaffold=pca_name,
                genetic_id=r["genetic_id"], indiv_id=r["indiv_id"], site=r["site"], group=r["group"],
                n_snps_used=r["n_snps_used"],
                PC1=r["PC1"], PC2=r["PC2"], PC3=r["PC3"], PC4=r["PC4"],
            )
            for cname, cvec in centroids.items():
                if cvec is not None:
                    crow[f"d2_{cname}"] = round(float(np.linalg.norm(pt2 - cvec[:2])), 4)
                    crow[f"d4_{cname}"] = round(float(np.linalg.norm(pt - cvec)), 4)
            centroid_rows.append(crow)

        # Cross-library stability check
        a_map = {r["genetic_id"]: r for r in rows if r["sample_type"] == "ancient_projected" and r["proj_mode"] == "all_snps"}
        t_map = {r["genetic_id"]: r for r in rows if r["sample_type"] == "ancient_projected" and r["proj_mode"] == "tv_only"}
        for g1, g2 in (("I14852.AG", "I14852.TW"), ("I14852.TW", "I14852.AG.TW"), ("I14738.AG", "I14738.SG"), ("I14847.AG", "I14847.SG")):
            if g1 in a_map and g2 in a_map:
                d = np.linalg.norm([a_map[g1]["PC1"] - a_map[g2]["PC1"], a_map[g1]["PC2"] - a_map[g2]["PC2"]])
                print(f"  [{pca_name}] Tech replicate PC1-2 drift {g1} vs {g2}: {d:.3f}", flush=True)
        # All vs TV correlation on PC1, PC2 across >= 30k-SNP ancients
        common_g = [g for g in a_map if g in t_map and a_map[g]["n_snps_used"] >= 30_000]
        r1 = float(np.corrcoef([a_map[g]["PC1"] for g in common_g], [t_map[g]["PC1"] for g in common_g])[0, 1])
        r2 = float(np.corrcoef([a_map[g]["PC2"] for g in common_g], [t_map[g]["PC2"] for g in common_g])[0, 1])
        print(f"  [{pca_name}] All-SNP vs TV-only projection corr (n={len(common_g)}): PC1 r={r1:.4f}, PC2 r={r2:.4f}", flush=True)

    with (OUT / "pca_centroid_distances.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(centroid_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(centroid_rows)
    print(f"\nAll 5 modules finished cleanly in {time.time() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
