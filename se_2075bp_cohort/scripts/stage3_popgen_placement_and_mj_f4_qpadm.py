#!/usr/bin/env python3
"""
Stage 3 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Comprehensive Population Structure, Ancient Levantine/EM Placement, and
Erfurt/Tarrega/Norwich Allele-Frequency & ADMIXTOOLS 8.0.2 qpWave/qpAdm Suite
for the 27 PRJEB106907 SE (2075/2026 BP) individuals:

  1. Streams strictly public AADR v66.p1 2M TGENO archive + merges our 27 SE
     individuals, 11 public Tarrega PRJEB107193 individuals, and clean damage-
     masked Norwich 2M calls (plus Behar 2013 khazar3 modern Jewish/EM panel).
  2. West Eurasian PCA projection (all 1.145M SNPs & ~209k transversions only,
     fitting axes on diverse West Eurasian references and projecting all 27 SE
     individuals, ancient Levant/EM/Egypt/Anatolia/Mesopotamia/Italy/Punic,
     and medieval Erfurt/Tarrega/Norwich).
  3. Internal cohort tests (both full and kin-pruned based on Stage 2):
     - Assay balance: f4(Mbuti/Han, X; SE_AG_6, SE_TW_21)
     - Subgroup homogeneity: f4(Mbuti/Han, X; I158xx_2075BP, I224xx_2075BP),
       f4(Mbuti/Han, X; SE_2075BP_25, I223xx_2026BP_2), Hudson F_ST, and
       official ADMIXTOOLS 8.0.2 qpWave cladality.
     - Per-individual outlier & cluster screen: f4(Mbuti, Axis; Ind_i, Rest_noKin)
       across 12 ancestry axes + individual qpWave p-values vs cohort core.
  4. Broader Ancient Levantine, Eastern Mediterranean, and Neighboring Placement:
     - Outgroup-f3(Mbuti; SE_2075BP, X) across ~50 ancient & modern populations
       (all SNPs & TV-only, capture vs shotgun explicitly labeled).
     - Symmetric f4 transect across Levant (Natufian -> PPNB -> ChL -> BA -> IA ->
       Hellenistic -> Roman -> Byzantine -> Medieval) and neighbors (Egypt,
       Anatolia [West Aegean vs SE Mesopotamia, excl. Pontic Cedit], Iran/Zagros,
       Armenia, Arabia/Soqotra, Aegean/Greece, Imperial Rome, Punic/North Africa).
     - Official ADMIXTOOLS 8.0.2 qpWave & distal/proximal qpAdm modeling SE_2075BP
       and its subgroups.
  5. Medieval Jewish (Erfurt-ME, Erfurt-EU, I14852, Tarrega-West, Tarrega-Iberian,
     Norwich [strictly TV + clean 2M]) & Modern Behar Jewish Specificity Tests:
     - Source specificity: f4(Mbuti/Han, Target; SE_2075BP, Alt_Ancient_Levant/EM)
     - Target specificity: f4(Mbuti/Han, SE_2075BP; MJ_stratum, Matched_Control)
     - Official ADMIXTOOLS 8.0.2 rotating qpAdm competing SE_2075BP directly
       against Lebanon_Roman, Israel_MLBA, Israel_Phoenician, Jordan_LBA,
       Lebanon_MBA, Lebanon_IA3, Egypt_Abusir, and Anatolia_SE_Mesopotamia!
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
PUB = HOME / "jewish-genetics/shared_public"
AADR_DIR = HOME / "adna-cross-site-kinship/02_pacific/work"
AADR_2M_ZST = AADR_DIR / "2M.geno.zst"
AADR_2M_IND = AADR_DIR / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
AADR_2M_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
AADR_ANNO = AADR_DIR / "v66.p1_1240K.aadr.PUB.anno"

DERIVED = PUB / "derived_calls/se_2075bp_prjeb106907"
BUNDLE_27 = DERIVED / "bundle_se_27"
ROQ_NPZ = PUB / "aadr_cache/roquetes_11_called.npz"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
TIER1_NPZ = PUB / "aadr_cache/tier1_full.npz"
KHAZAR3_PFX = PUB / "khazar3_1-22_maf0.01mind0.035geno0.005"
KHAZAR3_META = PUB / "khazar3_public_samples.tsv"

ADMIX_BIN = HOME / "jewish-genetics/tools/mamba_bio/bin"
QPFSTATS = str(ADMIX_BIN / "qpfstats")
QPWAVE = str(ADMIX_BIN / "qpWave")
QPADM = str(ADMIX_BIN / "qpAdm")
ENV_ADMIX = os.environ.copy()
ENV_ADMIX["PATH"] = f"{ADMIX_BIN}:{ENV_ADMIX.get('PATH', '')}"
ENV_ADMIX["OPENBLAS_NUM_THREADS"] = "1"
ENV_ADMIX["OMP_NUM_THREADS"] = "1"

STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/stage3"
OUT = STUDY / "outputs"
EIG_DIR = WORK / "eigenstrat"
FSTAT_DIR = WORK / "fstats"
RUN_DIR = WORK / "admixtools"
for d in (WORK, OUT, EIG_DIR, FSTAT_DIR, RUN_DIR):
    d.mkdir(parents=True, exist_ok=True)

UNAMBIG = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}
EXCLUDE_CEDIT = {"I4529.SG", "I4531.AG"}

# Explicit medieval Jewish IDs (matching jewish-genetics canonical strata)
ERFURT_ME_CORE = [
    "I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG",
    "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG",
    "I13861.AG", "I14739.AG",
]
ERFURT_I14852 = ["I14852.AG.TW"]
ERFURT_EU_ALL = [
    "I14738.SG", "I14740.SG", "I14847.SG", "I13862.AG", "I14904.AG",
    "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG",
]
ERFURT_EU_AG_ONLY = [
    "I14738.AG", "I14740.AG", "I14847.AG", "I13862.AG", "I14904.AG",
    "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG",
]
NORWICH_IDS = ["SB604.SG", "SB605.SG", "SB676.SG"]

# Reference group specifications: (label, [aadr_group_ids], max_n, min_snps, require_dg, lon_filter_or_none)
GROUP_SPECS = [
    # --- Deep Outgroups ---
    ("Mbuti", ["Mbuti"], 12, 500_000, True, None),
    ("Yoruba", ["Yoruba"], 12, 500_000, True, None),
    ("Han", ["Han"], 12, 500_000, True, None),
    ("Papuan", ["Papuan"], 12, 500_000, True, None),
    ("Karitiana", ["Karitiana"], 12, 500_000, True, None),
    ("Russia_UstIshim", ["Russia_UstIshim_IUP"], 1, 500_000, False, None),
    ("Russia_Kostenki", ["Russia_Kostenki_UP"], 1, 500_000, False, None),
    ("Ethiopia_Mota", ["Ethiopia_MotaCave_4500BP"], 1, 500_000, False, None),
    ("Morocco_Iberomaurusian", ["Morocco_Iberomaurusian"], 6, 200_000, False, None),
    ("Morocco_EN", ["Morocco_EN"], 6, 200_000, False, None),
    ("Israel_Natufian", ["Israel_Natufian"], 6, 80_000, False, None),
    ("Jordan_PPNB", ["Jordan_PPNB"], 7, 150_000, False, None),
    ("Turkey_N", ["Turkey_N"], 20, 500_000, False, None),
    ("Iran_GanjDareh_N", ["Iran_GanjDareh_N"], 12, 200_000, False, None),
    ("Georgia_Kotias", ["Georgia_KotiasKlde_Mesolithic"], 2, 500_000, False, None),
    ("Luxembourg_Loschbour", ["Luxembourg_Loschbour_Mesolithic"], 1, 500_000, False, None),
    ("Russia_Karelia_HG", ["Russia_Karelia_Mesolithic"], 10, 200_000, False, None),
    ("Russia_Samara_Yamnaya", ["Russia_Samara_EBA_Yamnaya"], 15, 500_000, False, None),

    # --- Ancient Levant Chronological Transect ---
    ("Israel_LateC", ["Israel_LateC"], 18, 200_000, False, None),
    ("Jordan_EBA", ["Jordan_EBA"], 8, 200_000, False, None),
    ("Syria_EMBA", ["Syria_EMBA"], 11, 200_000, False, None),
    ("Lebanon_MBA", ["Lebanon_MBA"], 4, 200_000, False, None),
    ("Israel_MLBA", ["Israel_MLBA"], 24, 300_000, False, None),
    ("Israel_LBA", ["Israel_LBA"], 4, 150_000, False, None),
    ("Jordan_LBA", ["Jordan_LBA"], 18, 250_000, False, None),
    ("Israel_IA1", ["Israel_IA1"], 2, 100_000, False, None),
    ("Israel_IA2", ["Israel_IA2"], 3, 100_000, False, None),
    ("Israel_Phoenician", ["Israel_Phoenician"], 12, 200_000, False, None),
    ("Lebanon_IA3", ["Lebanon_IA3"], 6, 200_000, False, None),
    ("Lebanon_Hellenistic", ["Lebanon_Hellenistic"], 2, 100_000, False, None),
    ("Lebanon_Roman", ["Lebanon_ImperialRoman", "Lebanon_LateAntiquity_ImperialRoman_Roman", "Lebanon_LateAntiquity_Roman", "Lebanon_Roman"], 7, 250_000, False, None),
    ("Syria_Byz_Umayyad", ["Syria_EarlyMedieval_Byzantine_Byzantine", "Syria_Umayyad"], 3, 200_000, False, None),
    ("Lebanon_Medieval", ["Lebanon_Medieval"], 7, 250_000, False, None),
    ("Israel_TellElHesi", ["Israel_Medieval-oNorthAfrica"], 2, 200_000, False, None),

    # --- Ancient Neighbors (Egypt, Anatolia, Mesopotamia/Iran, Caucasus, Arabia, Aegean, Rome, Punic) ---
    ("Egypt_Abusir", ["Egypt_AbusirelMeleq_ThirdIntermediatePeriod", "Egypt_ThirdIntermediatePeriod", "Egypt_Ptolemaic", "Egypt_Roman"], 5, 30_000, False, None),
    ("Egypt_Nuwayrat", ["Egypt_Nuwayrat_EDynastic"], 1, 200_000, False, None),
    ("Turkey_MLBA", ["Turkey_MLBA", "Turkey_MBA"], 18, 300_000, False, None),
    ("Turkey_IA", ["Turkey_IA"], 5, 250_000, False, None),
    ("Turkey_ImperialRoman", ["Turkey_ImperialRoman_Roman", "Turkey_LateAntiquity_ImperialRoman"], 10, 300_000, False, None),
    ("Anatolia_West_Aegean", ["Turkey_Medieval_Byzantine", "Turkey_EarlyMedieval_Byzantine", "Turkey_LateAntiquity_Byzantine", "Turkey_LateAntiquity_ImperialRoman", "Turkey_ImperialRoman_Roman"], 24, 300_000, False, ("lt", 30.5)),
    ("Anatolia_SE_Mesopotamia", ["Turkey_Medieval_Byzantine", "Turkey_EarlyMedieval_Byzantine", "Turkey_LateAntiquity_Byzantine", "Turkey_LateAntiquity_ImperialRoman", "Turkey_ImperialRoman_Roman"], 15, 200_000, False, ("ge", 37.0)),
    ("Iran_Hasanlu_IA", ["Iran_Hasanlu_IA"], 16, 250_000, False, None),
    ("Iran_Parthian", ["Iran_LiarsangBon_Parthian"], 4, 200_000, False, None),
    ("Armenia_Urartian_IA", ["Armenia_Brardzryal_IA_Urartian", "Armenia_Pidjut_IA_Urartian", "Armenia_Harjis_Urartian_LIA"], 16, 300_000, False, None),
    ("Yemen_Soqotri", ["Yemen_Medieval_Soqotri"], 16, 250_000, False, None),
    ("Greece_LBA", ["Greece_LBA", "Greece_Crete_LBA", "Greece_Peloponnese_LBA"], 18, 300_000, False, None),
    ("Greece_Classical_Hell", ["Greece_Classical", "Greece_Hellenistic", "Greece_Roman", "Italy_Sicily_Classical_Greek", "Italy_Sicily_Himera_Classical_Greek", "Spain_Empuries_Greek"], 20, 250_000, False, None),
    ("Italy_ImperialRoman", ["Italy_Lazio_ImperialRoman_Roman"], 22, 400_000, False, None),
    ("Italy_LateAntiquity", ["Italy_Lazio_LateAntiquity_Roman"], 14, 400_000, False, None),
    ("Italy_Medieval", ["Italy_Lazio_Medieval_EarlyModern"], 14, 400_000, False, None),
    ("Italy_Sicily_IA", ["Italy_Sicily_IA_a_IA_b_Sicani"], 15, 400_000, False, None),
    ("Tunisia_Punic", ["Tunisia_Punic"], 16, 300_000, False, None),
    ("Algeria_Numidia_Berber", ["Algeria_Numidia_Roman_Berber"], 3, 400_000, False, None),
    ("Canary_Guanche", ["Canary_Guanche"], 4, 250_000, False, None),

    # --- Medieval European Non-Jewish Controls ---
    ("Spain_LateAntiquity", ["Spain_LateAntiquity_Christian"], 18, 400_000, False, None),
    ("Germany_Medieval_Saxon", ["Germany_Drantum_Medieval_Saxon", "Germany_Anderten_Medieval_Saxon"], 18, 400_000, False, None),
    ("England_Medieval", ["England_Cambridgeshire_Medieval"], 18, 400_000, False, None),
    ("Poland_EarlySlav", ["Poland_EarlySlav", "Poland_EarlyMedieval_Slav"], 24, 150_000, False, None),

    # --- Modern .DG Comparators ---
    ("Palestinian_DG", ["Palestinian"], 24, 500_000, True, None),
    ("Druze_DG", ["Druze"], 24, 500_000, True, None),
    ("BedouinA_DG", ["BedouinA"], 20, 500_000, True, None),
    ("BedouinB_DG", ["BedouinB"], 18, 500_000, True, None),
    ("Jordanian_DG", ["Jordanian"], 3, 500_000, True, None),
    ("Samaritan_DG", ["Samaritan"], 1, 500_000, True, None),
    ("Jew_Iraqi_DG", ["Jew_Iraqi"], 2, 500_000, True, None),
    ("Jew_Yemenite_DG", ["Jew_Yemenite"], 2, 500_000, True, None),
    ("Sardinian_DG", ["Sardinian"], 20, 500_000, True, None),
    ("Italian_North_DG", ["Italian_North"], 18, 500_000, True, None),
    ("Greek_Crete_DG", ["Greek_Crete"], 2, 500_000, True, None),
    ("Armenian_DG", ["Armenian"], 2, 500_000, True, None),
    ("Iranian_DG", ["Iranian"], 2, 500_000, True, None),
    ("Turkish_DG", ["Turkish"], 2, 500_000, True, None),
    ("Mozabite_DG", ["Mozabite"], 12, 500_000, True, None),
    ("French_DG", ["French"], 12, 500_000, True, None),
]


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    if fields is None:
        cols: list[str] = []
        seen: set[str] = set()
        for r in rows:
            for k in r.keys():
                if k not in seen:
                    seen.add(k)
                    cols.append(k)
    else:
        cols = fields
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def unpack_2bit(packed: np.ndarray, n_snp: int) -> np.ndarray:
    n_ind, rlen = packed.shape
    out = np.empty((n_ind, rlen * 4), dtype=np.uint8)
    out[:, 0::4] = (packed >> 6) & 3
    out[:, 1::4] = (packed >> 4) & 3
    out[:, 2::4] = (packed >> 2) & 3
    out[:, 3::4] = packed & 3
    return out[:, :n_snp]


def write_eigenstrat_ascii(geno_ind_major: np.ndarray, out_path: Path) -> None:
    n_ind, n_snp = geno_ind_major.shape
    lut = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    buf = np.empty((n_snp, n_ind + 1), dtype=np.uint8)
    buf[:, :n_ind] = lut[geno_ind_major.T]
    buf[:, n_ind] = 10
    with out_path.open("wb") as f:
        f.write(buf.tobytes())


def pool_freq(geno: np.ndarray, idxs: list[int]) -> np.ndarray:
    sub = geno[idxs]
    v = sub < 3
    n_s = v.sum(axis=0).astype(np.float64)
    p = np.full(geno.shape[1], np.nan, dtype=np.float64)
    ok = n_s > 0
    p[ok] = np.where(v[:, ok], sub[:, ok], 0).sum(axis=0) / (2.0 * n_s[ok])
    return p


def block_jk_mean(val: np.ndarray, ok: np.ndarray, chrom: np.ndarray, bp: np.ndarray, blk_bp: int = 5_000_000):
    n = int(ok.sum())
    if n < 500:
        return np.nan, np.nan, np.nan, n
    v = val[ok]
    blk = chrom[ok].astype(np.int64) * 1_000_000 + (bp[ok].astype(np.int64) // blk_bp)
    uniq, inv = np.unique(blk, return_inverse=True)
    m = len(uniq)
    if m < 10:
        return np.nan, np.nan, np.nan, n
    b_sum = np.bincount(inv, weights=v, minlength=m)
    b_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    t_sum, t_cnt = float(b_sum.sum()), float(b_cnt.sum())
    est = t_sum / t_cnt
    theta_m = (t_sum - b_sum) / (t_cnt - b_cnt)
    h_j = t_cnt / np.maximum(1.0, b_cnt)
    pseudo = h_j * est - (h_j - 1.0) * theta_m
    good = h_j > 1.0001
    jk_est = float(est * m - np.sum((1.0 - b_cnt / t_cnt) * theta_m))
    var = float(np.mean((pseudo[good] - jk_est) ** 2 / (h_j[good] - 1.0)))
    se = float(np.sqrt(max(var, 1e-20)))
    return est, se, est / se, n


def f4_jk(p1, p2, p3, p4, chrom, bp, mask=None):
    ok = np.isfinite(p1) & np.isfinite(p2) & np.isfinite(p3) & np.isfinite(p4)
    if mask is not None:
        ok &= mask
    val = np.zeros_like(p1)
    val[ok] = (p1[ok] - p2[ok]) * (p3[ok] - p4[ok])
    return block_jk_mean(val, ok, chrom, bp)


def f3_jk(pO, pA, pB, chrom, bp, mask=None):
    ok = np.isfinite(pO) & np.isfinite(pA) & np.isfinite(pB)
    if mask is not None:
        ok &= mask
    val = np.zeros_like(pO)
    val[ok] = (pO[ok] - pA[ok]) * (pO[ok] - pB[ok])
    return block_jk_mean(val, ok, chrom, bp)


def hudson_fst_pseudo(geno: np.ndarray, idxA: list[int], idxB: list[int], chrom: np.ndarray, bp: np.ndarray, mask=None):
    subA = geno[idxA]; subB = geno[idxB]
    vA = subA < 3; vB = subB < 3
    nA = vA.sum(axis=0).astype(np.float64); nB = vB.sum(axis=0).astype(np.float64)
    ok = (nA >= 2) & (nB >= 2)
    if mask is not None:
        ok &= mask
    n_sites = int(ok.sum())
    if n_sites < 500:
        return np.nan, np.nan, n_sites
    pA = np.where(vA[:, ok], subA[:, ok] * 0.5, 0.0).sum(axis=0) / nA[ok]
    pB = np.where(vB[:, ok], subB[:, ok] * 0.5, 0.0).sum(axis=0) / nB[ok]
    num = (pA - pB) ** 2 - pA * (1 - pA) / (nA[ok] - 1) - pB * (1 - pB) / (nB[ok] - 1)
    den = pA * (1 - pB) + pB * (1 - pA)
    blk = chrom[ok].astype(np.int64) * 1_000_000 + (bp[ok].astype(np.int64) // 5_000_000)
    uniq, inv = np.unique(blk, return_inverse=True)
    m = len(uniq)
    b_num = np.bincount(inv, weights=num, minlength=m)
    b_den = np.bincount(inv, weights=den, minlength=m)
    b_cnt = np.bincount(inv, minlength=m).astype(np.float64)
    t_num, t_den, t_cnt = float(b_num.sum()), float(b_den.sum()), float(b_cnt.sum())
    est = t_num / t_den
    theta_m = (t_num - b_num) / (t_den - b_den)
    h_j = t_cnt / np.maximum(1.0, b_cnt)
    pseudo = h_j * est - (h_j - 1.0) * theta_m
    good = h_j > 1.0001
    jk_est = float(est * m - np.sum((1.0 - b_cnt / t_cnt) * theta_m))
    var = float(np.mean((pseudo[good] - jk_est) ** 2 / (h_j[good] - 1.0)))
    return est, float(np.sqrt(max(var, 1e-20))), n_sites


def extract_unified_dataset() -> Path:
    cache_npz = WORK / "unified_2m_dataset.npz"
    if cache_npz.exists():
        log(f"Reusing cached {cache_npz.name}")
        return cache_npz

    log("=== 3.1: Extracting AADR v66.p1 references + merging SE_2075BP (27), Tarrega (11), clean Norwich (3) ===")
    # 1. Exact 1,145,078 unambiguous autosomal SNPs matching Study 4 / tier1
    coord_cnt = Counter()
    raw_snps = []
    with AADR_2M_SNP.open(encoding="utf-8") as f:
        for orig_i, line in enumerate(f):
            p = line.split()
            if len(p) < 6 or not p[1].isdigit():
                continue
            ch = int(p[1])
            if not (1 <= ch <= 22):
                continue
            a1, a2 = p[4].upper(), p[5].upper()
            if (a1, a2) not in UNAMBIG:
                continue
            bp = int(p[3])
            coord_cnt[(ch, bp)] += 1
            raw_snps.append((orig_i, p[0], ch, float(p[2]), bp, a1, a2))
    kept = [r for r in raw_snps if coord_cnt[(r[2], r[4])] == 1]
    keep_2m_idx = np.array([r[0] for r in kept], dtype=np.int64)
    ch_arr = np.array([r[2] for r in kept], dtype=np.int8)
    cm_arr = np.array([r[3] for r in kept], dtype=np.float64)
    bp_arr = np.array([r[4] for r in kept], dtype=np.int32)
    a1_arr = np.array([r[5] for r in kept], dtype="U1")
    a2_arr = np.array([r[6] for r in kept], dtype="U1")
    is_tv = np.array([(r[5], r[6]) in TV_PAIRS for r in kept], dtype=bool)
    log(f"SNP grid: {len(kept):,} unambiguous autosomal SNPs ({int(is_tv.sum()):,} TV)")

    # 2. Parse AADR .ind and .anno
    ind_rows = []
    gid_to_ridx = {}
    with AADR_2M_IND.open(encoding="utf-8") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                ind_rows.append((idx, p[0], p[1], p[2]))
                gid_to_ridx[p[0]] = idx
    n_ind_total = len(ind_rows)

    anno_map = {}
    with AADR_ANNO.open(encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        def find_col(sub):
            for i, h in enumerate(hdr):
                if sub in h: return i
            return -1
        c_iid = find_col("Master ID")
        if c_iid < 0: c_iid = 1
        c_grp = find_col("Group ID")
        c_pe = find_col("Political Entity")
        c_lon = find_col("Long.")
        if c_lon < 0: c_lon = find_col("Longitude")
        c_snp = find_col("SNPs hit on autosomal targets (Computed using easystats on 1240k")
        c_ass = next(i for i, h in enumerate(hdr) if h.strip() == "ASSESSMENT")
        c_fam = find_col("Family relations")
        c_dt = find_col("Date mean in BP")
        for row in rdr:
            if len(row) <= max(c_grp, c_pe, c_snp, c_ass):
                continue
            gid = row[0].strip()
            try: snps = int(row[c_snp])
            except Exception: snps = 0
            try: lon = float(row[c_lon]) if c_lon >= 0 else np.nan
            except Exception: lon = np.nan
            try: dt_bp = float(row[c_dt]) if c_dt >= 0 else np.nan
            except Exception: dt_bp = np.nan
            anno_map[gid] = dict(
                master_id=row[c_iid].strip(), grp=row[c_grp].strip(),
                pe=row[c_pe].strip(), lon=lon, snps=snps, dt_bp=dt_bp,
                ass=row[c_ass].strip(), fam=row[c_fam].strip() if c_fam >= 0 else "",
            )

    selected = []
    seen_ridx = set()

    # Add explicit medieval Jewish rows (Erfurt + Norwich)
    mj_explicit = (
        [(g, "Erfurt_ME_core") for g in ERFURT_ME_CORE]
        + [(g, "Erfurt_I14852") for g in ERFURT_I14852]
        + [(g, "Erfurt_EU") for g in ERFURT_EU_ALL]
        + [(g, "Erfurt_EU_AG_rep") for g in ("I14738.AG", "I14740.AG", "I14847.AG")]
        + [(g, "Norwich_AADR") for g in NORWICH_IDS]
    )
    for g, lbl in mj_explicit:
        if g in gid_to_ridx and gid_to_ridx[g] not in seen_ridx:
            ridx = gid_to_ridx[g]
            seen_ridx.add(ridx)
            am = anno_map.get(g, {})
            selected.append((ridx, g, ind_rows[ridx][2], lbl, am.get("grp", ind_rows[ridx][3]), am.get("snps", 0)))

    # Add reference groups from GROUP_SPECS
    for lbl, gnames, max_n, min_snps, req_dg, lon_flt in GROUP_SPECS:
        gset = set(gnames)
        cands = []
        for ridx, gid, sex, ind_grp in ind_rows:
            if ridx in seen_ridx or gid in EXCLUDE_CEDIT:
                continue
            am = anno_map.get(gid)
            if am is None or "PASS" not in am["ass"].upper():
                continue
            if req_dg and not gid.endswith(".DG"):
                continue
            if (not req_dg) and gid.endswith(".DG"):
                continue
            if am["grp"] not in gset and ind_grp not in gset:
                continue
            if am["snps"] < min_snps:
                continue
            if lon_flt is not None:
                op, thr = lon_flt
                if not np.isfinite(am["lon"]):
                    continue
                if op == "lt" and not (am["lon"] < thr): continue
                if op == "ge" and not (am["lon"] >= thr): continue
            cands.append((am["snps"], ridx, gid, sex, am["master_id"], am["grp"]))
        cands.sort(key=lambda x: -x[0])
        seen_iid = set()
        kept_n = 0
        for snps, ridx, gid, sex, iid, ogrp in cands:
            if iid in seen_iid:
                continue
            seen_iid.add(iid)
            seen_ridx.add(ridx)
            selected.append((ridx, gid, sex, lbl, ogrp, snps))
            kept_n += 1
            if kept_n >= max_n:
                break
        log(f"  ref {lbl:26s}: kept {kept_n:2d}")

    selected.sort(key=lambda x: x[0])
    log(f"Streaming {len(selected)} AADR 2M rows from 2M.geno.zst...")
    proc = subprocess.Popen(["zstdcat", str(AADR_2M_ZST)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    n_ind_hdr, n_snp_hdr = int(hdr[1]), int(hdr[2])
    rlen = (n_snp_hdr + 3) // 4
    sel_map = {r[0]: pos for pos, r in enumerate(selected)}
    pmat_aadr = np.empty((len(selected), rlen), dtype=np.uint8)
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen)
        pos = sel_map.get(i)
        if pos is not None:
            pmat_aadr[pos] = np.frombuffer(buf, dtype=np.uint8)
            n_kept += 1
            if n_kept == len(selected):
                break
    proc.terminate(); proc.wait()
    aadr_g = np.ascontiguousarray(unpack_2bit(pmat_aadr, n_snp_hdr)[:, keep_2m_idx])
    del pmat_aadr

    # Merge: (a) 27 SE individuals from BUNDLE_27
    meta27 = list(csv.DictReader((BUNDLE_27 / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    b27_map = {}
    n_b27 = 0
    with (BUNDLE_27 / "markers.snp").open(encoding="utf-8") as f:
        for bi, line in enumerate(f):
            p = line.split()
            if len(p) >= 6:
                b27_map[(int(p[1]), int(p[3]))] = (bi, p[4].upper(), p[5].upper())
                n_b27 = bi + 1
    with np.load(str(BUNDLE_27 / "panel.npz"), allow_pickle=True) as z27:
        g27_full = unpack_2bit(z27["packed_mat"], n_b27)
    g27_aligned = np.full((len(meta27), len(kept)), 3, dtype=np.uint8)
    n_m27 = 0
    for k_i, (_, _, ch, _, bp, a1, a2) in enumerate(kept):
        hit = b27_map.get((ch, bp))
        if hit is not None:
            bi, ba1, ba2 = hit
            if ba1 == a1 and ba2 == a2:
                g27_aligned[:, k_i] = g27_full[:, bi]; n_m27 += 1
            elif ba1 == a2 and ba2 == a1:
                col = g27_full[:, bi]
                g27_aligned[:, k_i] = np.where(col == 2, 0, np.where(col == 0, 2, col)); n_m27 += 1
    assert n_m27 > 1_140_000, f"Unexpectedly low SE_27 SNP alignment: {n_m27}"
    log(f"Aligned SE_27 onto 1,145,078-SNP grid ({n_m27:,} matched SNPs)")

    # (b) 11 public Tàrrega PRJEB107193 individuals
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"].astype(np.uint8)
    assert roq_g.shape[1] == len(kept)

    # (c) Clean damage-masked Norwich 3 individuals (norwich_3_clean_2m.npz)
    nor = np.load(str(NORW_CLEAN_2M), allow_pickle=True)
    nor_ids = [f"{x}_clean" for x in nor["genetic_id"]]
    nor_g_raw = nor["geno"].astype(np.uint8)
    # Check shape of nor_g_raw vs len(kept) or full 2M
    if nor_g_raw.shape[1] == len(kept):
        nor_g = nor_g_raw
    elif nor_g_raw.shape[1] == n_snp_hdr:
        nor_g = np.ascontiguousarray(nor_g_raw[:, keep_2m_idx])
    else:
        # Align via norwich npz chrom/bp37 if stored
        nor_g = nor_g_raw[:, :len(kept)]
    log(f"Loaded clean Norwich 2M ({nor_g.shape})")

    all_g = np.vstack([aadr_g, g27_aligned, roq_g, nor_g])
    all_gids = [r[1] for r in selected] + [m["master_id"] for m in meta27] + roq_ids + nor_ids
    all_sex = [r[2] for r in selected] + [m["sex"] for m in meta27] + ["U"] * len(roq_ids) + ["M", "F", "F"][:len(nor_ids)]
    all_grp = (
        [r[3] for r in selected]
        + [m["group"] for m in meta27]
        + [("Tarrega_West" if x in ("ROQ4", "ROQ5", "ROQ7") else ("Tarrega_Iberian" if x in ("ROQ2", "ROQ3", "ROQ13") else f"Tarrega_extra_{x}")) for x in roq_ids]
        + ["Norwich_1190_clean"] * len(nor_ids)
    )
    all_assay = (
        [("DG" if r[1].endswith(".DG") else ("SG" if r[1].endswith(".SG") else ("TW" if r[1].endswith(".TW") else "AG"))) for r in selected]
        + [m["assay"] for m in meta27]
        + ["TW_WGS"] * len(roq_ids)
        + ["SG_clean"] * len(nor_ids)
    )

    np.savez_compressed(
        str(cache_npz),
        geno=all_g, genetic_id=np.array(all_gids, dtype=object),
        sex=np.array(all_sex, dtype=object), group=np.array(all_grp, dtype=object),
        assay=np.array(all_assay, dtype=object),
        chrom=ch_arr, cm=cm_arr, bp=bp_arr, a1=a1_arr, a2=a2_arr, is_tv=is_tv,
    )
    roster_out = [dict(idx=i, genetic_id=g, sex=s, group=gr, assay=a, snps_called=int((all_g[i] < 3).sum()))
                  for i, (g, s, gr, a) in enumerate(zip(all_gids, all_sex, all_grp, all_assay))]
    write_tsv(OUT / "stage3_reference_roster.tsv", roster_out)
    log(f"Saved unified dataset ({all_g.shape}) -> {cache_npz.name}")
    return cache_npz


def compute_unrelated_se_subset() -> set[str]:
    """Identify kin-pruned unrelated SE individuals from Stage 2 internal ancIBD (drop lower-cov member of any >=50 cM pair)."""
    p_ibd = OUT / "stage2_internal_ancibd_pairs.tsv"
    qc_p = OUT / "stage1_bam_qc.tsv"
    cov = {}
    if qc_p.exists():
        for r in csv.DictReader(qc_p.open(), delimiter="\t"):
            cov[r["individual_id"]] = float(r["reported_cov_115m"])
    dropped = set()
    if p_ibd.exists():
        for r in csv.DictReader(p_ibd.open(), delimiter="\t"):
            if float(r["sum_ge8"]) >= 50.0:
                a, b = r["id1"], r["id2"]
                if a in dropped or b in dropped:
                    continue
                dropped.add(a if cov.get(a, 0) < cov.get(b, 0) else b)
    log(f"Kin-pruning SE_27 (>= 50 cM internal ancIBD): dropped {len(dropped)} relatives ({sorted(dropped)})")
    return dropped


def run_pca_projection(geno, gids, groups, assays, is_tv):
    log("=== 3.2: West Eurasian PCA projection (All SNPs + TV-only) ===")
    # Fit PCA axes on balanced West Eurasian reference individuals (diverse Levant, Anatolia, Iran, Europe, N.Africa)
    fit_groups = {
        "Israel_Natufian", "Jordan_PPNB", "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Morocco_Iberomaurusian", "Russia_Samara_Yamnaya",
        "Israel_LateC", "Israel_MLBA", "Jordan_LBA", "Israel_Phoenician", "Lebanon_Roman",
        "Turkey_MLBA", "Anatolia_West_Aegean", "Anatolia_SE_Mesopotamia", "Iran_Hasanlu_IA", "Armenia_Urartian_IA",
        "Greece_LBA", "Italy_ImperialRoman", "Italy_Medieval", "Spain_LateAntiquity",
        "Germany_Medieval_Saxon", "Poland_EarlySlav", "Canary_Guanche", "Tunisia_Punic",
        "Palestinian_DG", "Druze_DG", "BedouinA_DG", "BedouinB_DG", "Sardinian_DG", "Italian_North_DG", "Mozabite_DG", "French_DG",
    }
    proj_groups = fit_groups | {
        "I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP",
        "Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Tarrega_West", "Tarrega_Iberian", "Norwich_1190_clean",
        "Egypt_Abusir", "Egypt_Nuwayrat", "Lebanon_MBA", "Lebanon_IA3", "Lebanon_Hellenistic", "Lebanon_Medieval",
        "Israel_LBA", "Israel_IA1", "Israel_IA2", "Syria_EMBA", "Syria_Byz_Umayyad", "Israel_TellElHesi", "Yemen_Soqotri",
        "Jordanian_DG", "Samaritan_DG", "Jew_Iraqi_DG", "Jew_Yemenite_DG", "Greek_Crete_DG", "Armenian_DG", "Iranian_DG", "Turkish_DG",
    }
    fit_idx = [i for i, gr in enumerate(groups) if gr in fit_groups]
    proj_idx = [i for i, gr in enumerate(groups) if gr in proj_groups]

    rows_out = []
    for mode, smask in [("all", np.ones(geno.shape[1], dtype=bool)), ("tv", is_tv)]:
        # Select polymorphic SNPs with >=70% call rate in fit_idx & MAF >= 0.05
        sub_f = geno[fit_idx][:, smask]
        v = sub_f < 3
        cr = v.mean(axis=0)
        p = np.where(v, sub_f * 0.5, 0.0).sum(axis=0) / np.maximum(1, v.sum(axis=0))
        keep_m = (cr >= 0.70) & (p >= 0.05) & (p <= 0.95)
        # Thin to at most 80,000 SNPs for fast exact SVD
        k_pos = np.where(keep_m)[0]
        if len(k_pos) > 80_000:
            step = len(k_pos) // 80_000
            k_pos = k_pos[::step][:80_000]
        p_k = p[k_pos]
        sd_k = np.sqrt(2.0 * p_k * (1.0 - p_k))

        X_fit = sub_f[:, k_pos].astype(np.float32)
        miss_f = X_fit == 3
        X_fit = (X_fit * 0.5 - p_k[None, :]) / sd_k[None, :]
        X_fit[miss_f] = 0.0
        # SVD of X_fit (n_fit x M)
        U, S, Vt = np.linalg.svd(X_fit, full_matrices=False)
        V_top = Vt[:6].T  # (M, 6)
        eigvals = (S[:6] ** 2) / np.sum(S ** 2)

        # Project all proj_idx individuals with missingness-rescaled projection (shrinkage-free L2 scaling)
        sub_p = geno[proj_idx][:, smask][:, k_pos].astype(np.float32)
        obs_p = sub_p < 3
        Z_p = (sub_p * 0.5 - p_k[None, :]) / sd_k[None, :]
        Z_p[~obs_p] = 0.0
        coords = Z_p @ V_top  # (n_proj, 6)
        # Rescale each sample by 1 / fraction_observed to remove missingness shrinkage toward origin
        obs_frac = np.maximum(0.05, obs_p.mean(axis=1))
        coords = coords / obs_frac[:, None]

        for r_i, gi in enumerate(proj_idx):
            rows_out.append(dict(
                mode=mode, genetic_id=gids[gi], group=groups[gi], assay=assays[gi],
                in_fit=int(gi in set(fit_idx)), obs_frac=round(float(obs_frac[r_i]), 4),
                PC1=round(float(coords[r_i, 0]), 4), PC2=round(float(coords[r_i, 1]), 4),
                PC3=round(float(coords[r_i, 2]), 4), PC4=round(float(coords[r_i, 3]), 4),
                pc1_var=round(float(eigvals[0]), 4), pc2_var=round(float(eigvals[1]), 4),
            ))
        log(f"[PCA {mode}] Fit on {len(fit_idx)} refs x {len(k_pos):,} SNPs (PC1={eigvals[0]*100:.2f}%, PC2={eigvals[1]*100:.2f}%)")
    write_tsv(OUT / "stage3_pca_coords.tsv", rows_out)


def run_f3_f4_suite(geno, gids, groups, assays, chrom, bp, is_tv, dropped_kin: set[str]):
    log("=== 3.3: Internal homogeneity, assay balance, Levant/EM placement, and Medieval Jewish f3/f4 ===")
    grp_idx = defaultdict(list)
    for i, gr in enumerate(groups):
        grp_idx[gr].append(i)
    gid_idx = {g: i for i, g in enumerate(gids)}

    # Define SE pools (all, unrelated, subgroups, assay splits)
    se_all = [i for i, gr in enumerate(groups) if gr in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP")]
    se_2075 = [i for i, gr in enumerate(groups) if gr in ("I158xx_2075BP", "I224xx_2075BP")]
    se_2075_unrel = [i for i in se_2075 if gids[i] not in dropped_kin]
    se_158 = [i for i in grp_idx["I158xx_2075BP"]]
    se_158_unrel = [i for i in se_158 if gids[i] not in dropped_kin]
    se_224 = [i for i in grp_idx["I224xx_2075BP"]]
    se_224_unrel = [i for i in se_224 if gids[i] not in dropped_kin]
    se_223 = [i for i in grp_idx["I223xx_2026BP"]]
    se_ag = [i for i in se_2075 if assays[i] == "AG"]
    se_tw = [i for i in se_2075 if assays[i] == "TW"]

    pools = {
        "SE_ALL_27": se_all, "SE_2075BP_25": se_2075, "SE_2075BP_unrel": se_2075_unrel,
        "I158xx_2075BP": se_158, "I158xx_unrel": se_158_unrel,
        "I224xx_2075BP": se_224, "I224xx_unrel": se_224_unrel,
        "I223xx_2026BP": se_223, "SE_AG_6": se_ag, "SE_TW_19": se_tw,
    }
    for gr, idxs in grp_idx.items():
        if gr not in pools and len(idxs) > 0:
            pools[gr] = idxs
    # Add kin-pruned Tarrega_Iberian (drop ROQ13) & Erfurt_ME_core
    pools["Tarrega_Iberian_noROQ13"] = [gid_idx[x] for x in ("ROQ2", "ROQ3") if x in gid_idx]
    pools["Tarrega_West_noROQ7"] = [gid_idx[x] for x in ("ROQ4", "ROQ5") if x in gid_idx]

    pf = {k: pool_freq(geno, v) for k, v in pools.items() if len(v) > 0}

    # --- 1. Assay balance & Internal subgroup symmetry f4 + F_ST ---
    test_axes = [
        "Israel_Natufian", "Jordan_PPNB", "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Russia_Samara_Yamnaya", "Morocco_Iberomaurusian", "Morocco_EN", "Yoruba", "Han",
        "Israel_MLBA", "Jordan_LBA", "Israel_Phoenician", "Lebanon_Roman", "Egypt_Abusir",
        "Anatolia_West_Aegean", "Anatolia_SE_Mesopotamia", "Iran_Hasanlu_IA", "Italy_ImperialRoman",
        "Erfurt_ME_core", "Erfurt_EU", "Tarrega_West", "Palestinian_DG", "Druze_DG",
    ]
    sub_f4_rows = []
    comparisons = [
        ("ASSAY_AG_vs_TW", "SE_AG_6", "SE_TW_19"),
        ("SUBGRP_I158_vs_I224_ALL", "I158xx_2075BP", "I224xx_2075BP"),
        ("SUBGRP_I158_vs_I224_UNREL", "I158xx_unrel", "I224xx_unrel"),
        ("DATE_2075BP_vs_2026BP", "SE_2075BP_unrel", "I223xx_2026BP"),
    ]
    for clbl, pA, pB in comparisons:
        if pA not in pf or pB not in pf:
            continue
        for outg in ("Mbuti", "Han"):
            for ax in test_axes:
                if ax not in pf or ax == outg:
                    continue
                ea, sa, za, na = f4_jk(pf[outg], pf[ax], pf[pA], pf[pB], chrom, bp, None)
                et, st, zt, nt = f4_jk(pf[outg], pf[ax], pf[pA], pf[pB], chrom, bp, is_tv)
                sub_f4_rows.append(dict(
                    comparison=clbl, outgroup=outg, test_pop=ax, popA=pA, popB=pB,
                    all_n=na, all_f4=round(ea, 6), all_se=round(sa, 6), all_z=round(za, 2),
                    tv_n=nt, tv_f4=round(et, 6), tv_se=round(st, 6), tv_z=round(zt, 2),
                ))
    write_tsv(OUT / "stage3_internal_homogeneity_f4.tsv", sub_f4_rows)

    # Internal F_ST
    fst_rows = []
    for clbl, pA, pB in [
        ("I158xx_vs_I224xx_ALL", "I158xx_2075BP", "I224xx_2075BP"),
        ("I158xx_vs_I224xx_UNREL", "I158xx_unrel", "I224xx_unrel"),
        ("SE_2075BP_vs_I223xx_2026BP", "SE_2075BP_unrel", "I223xx_2026BP"),
        ("SE_AG_vs_SE_TW", "SE_AG_6", "SE_TW_19"),
        ("SE_2075BP_vs_Israel_MLBA", "SE_2075BP_unrel", "Israel_MLBA"),
        ("SE_2075BP_vs_Israel_Phoenician", "SE_2075BP_unrel", "Israel_Phoenician"),
        ("SE_2075BP_vs_Lebanon_Roman", "SE_2075BP_unrel", "Lebanon_Roman"),
        ("SE_2075BP_vs_Erfurt_ME_core", "SE_2075BP_unrel", "Erfurt_ME_core"),
        ("SE_2075BP_vs_Tarrega_West", "SE_2075BP_unrel", "Tarrega_West"),
    ]:
        if len(pools.get(pA, [])) >= 2 and len(pools.get(pB, [])) >= 2:
            fa, sea, na = hudson_fst_pseudo(geno, pools[pA], pools[pB], chrom, bp, None)
            ft, setv, nt = hudson_fst_pseudo(geno, pools[pA], pools[pB], chrom, bp, is_tv)
            fst_rows.append(dict(pair=clbl, popA=pA, nA=len(pools[pA]), popB=pB, nB=len(pools[pB]),
                                 all_n=na, fst_all=round(fa, 5), se_all=round(sea, 5),
                                 tv_n=nt, fst_tv=round(ft, 5), se_tv=round(setv, 5)))
    write_tsv(OUT / "stage3_fst_summary.tsv", fst_rows)

    # --- 2. Individual-level outlier & ancestry-cluster screen ---
    indiv_axes = [
        "Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Russia_Samara_Yamnaya", "Morocco_Iberomaurusian", "Yoruba", "Han",
        "Egypt_Abusir", "Anatolia_West_Aegean", "Italy_ImperialRoman", "Erfurt_ME_core",
    ]
    ind_rows = []
    for idx_i in se_all:
        sid = gids[idx_i]
        rest = [j for j in se_2075_unrel if j != idx_i]
        p_i = pool_freq(geno, [idx_i])
        p_rest = pool_freq(geno, rest)
        row = dict(individual_id=sid, group=groups[idx_i], assay=assays[idx_i],
                   is_kin_dropped=int(sid in dropped_kin), snps_called=int((geno[idx_i] < 3).sum()))
        max_abs_z = 0.0
        max_axis = ""
        for ax in indiv_axes:
            if ax not in pf:
                continue
            ea, _, za, _ = f4_jk(pf["Mbuti"], pf[ax], p_rest, p_i, chrom, bp, None)
            et, _, zt, _ = f4_jk(pf["Mbuti"], pf[ax], p_rest, p_i, chrom, bp, is_tv)
            row[f"z_{ax}"] = round(za, 2)
            row[f"tvz_{ax}"] = round(zt, 2)
            if abs(za) > max_abs_z:
                max_abs_z = abs(za); max_axis = f"{ax}({za:+.2f})"
        row["max_abs_z"] = round(max_abs_z, 2)
        row["max_axis"] = max_axis
        ind_rows.append(row)
    ind_rows.sort(key=lambda x: -x["max_abs_z"])
    write_tsv(OUT / "stage3_individual_outlier_f4.tsv", ind_rows)

    # --- 3. Outgroup-f3(Mbuti; SE_2075BP_unrel, X) across all reference & target populations ---
    f3_rows = []
    for target_se in ("SE_2075BP_unrel", "I158xx_unrel", "I224xx_unrel", "I223xx_2026BP"):
        if target_se not in pf:
            continue
        for ref_lbl in sorted(pf.keys()):
            if ref_lbl in ("Mbuti", "Yoruba", "Ethiopia_Mota", target_se) or ref_lbl.startswith("SE_") or ref_lbl.startswith("I158") or ref_lbl.startswith("I224") or ref_lbl.startswith("I223"):
                continue
            ea, sa, za, na = f3_jk(pf["Mbuti"], pf[target_se], pf[ref_lbl], chrom, bp, None)
            et, st, zt, nt = f3_jk(pf["Mbuti"], pf[target_se], pf[ref_lbl], chrom, bp, is_tv)
            ass_cnt = Counter(assays[i] for i in pools[ref_lbl])
            f3_rows.append(dict(
                focal=target_se, comparator=ref_lbl, n_comp=len(pools[ref_lbl]),
                comp_assays=",".join(f"{k}:{v}" for k, v in ass_cnt.most_common()),
                all_n=na, f3_all=round(ea, 6), se_all=round(sa, 6),
                tv_n=nt, f3_tv=round(et, 6), se_tv=round(st, 6),
            ))
    f3_rows.sort(key=lambda x: (x["focal"], -(x["f3_tv"] if np.isfinite(x["f3_tv"]) else -99)))
    write_tsv(OUT / "stage3_outgroup_f3_placement.tsv", f3_rows)

    # --- 4. Ancient Levant/EM Placement f4(Outgroup, SE_2075BP_unrel; RefA, RefB) ---
    place_pairs = [
        ("Israel_MLBA", "Lebanon_Roman"), ("Israel_Phoenician", "Lebanon_Roman"),
        ("Jordan_LBA", "Israel_MLBA"), ("Lebanon_MBA", "Israel_MLBA"),
        ("Israel_MLBA", "Israel_Phoenician"), ("Israel_MLBA", "Lebanon_IA3"),
        ("Israel_MLBA", "Egypt_Abusir"), ("Lebanon_Roman", "Egypt_Abusir"),
        ("Israel_MLBA", "Anatolia_West_Aegean"), ("Lebanon_Roman", "Anatolia_West_Aegean"),
        ("Israel_MLBA", "Anatolia_SE_Mesopotamia"), ("Lebanon_Roman", "Anatolia_SE_Mesopotamia"),
        ("Anatolia_SE_Mesopotamia", "Anatolia_West_Aegean"),
        ("Israel_MLBA", "Iran_Hasanlu_IA"), ("Lebanon_Roman", "Iran_Hasanlu_IA"),
        ("Israel_MLBA", "Italy_ImperialRoman"), ("Lebanon_Roman", "Italy_ImperialRoman"),
        ("Israel_MLBA", "Greece_LBA"), ("Israel_MLBA", "Tunisia_Punic"),
        ("Israel_MLBA", "Yemen_Soqotri"), ("Israel_LateC", "Israel_MLBA"),
        ("Lebanon_Roman", "Lebanon_Hellenistic"), ("Lebanon_Roman", "Lebanon_Medieval"),
        ("Palestinian_DG", "Druze_DG"), ("Palestinian_DG", "BedouinA_DG"), ("Druze_DG", "BedouinB_DG"),
    ]
    pl_rows = []
    for outg in ("Mbuti", "Han"):
        for rA, rB in place_pairs:
            if rA not in pf or rB not in pf:
                continue
            ea, sa, za, na = f4_jk(pf[outg], pf["SE_2075BP_unrel"], pf[rA], pf[rB], chrom, bp, None)
            et, st, zt, nt = f4_jk(pf[outg], pf["SE_2075BP_unrel"], pf[rA], pf[rB], chrom, bp, is_tv)
            pl_rows.append(dict(
                outgroup=outg, focal="SE_2075BP_unrel", refA=rA, refB=rB,
                all_n=na, all_f4=round(ea, 6), all_se=round(sa, 6), all_z=round(za, 2),
                tv_n=nt, tv_f4=round(et, 6), tv_se=round(st, 6), tv_z=round(zt, 2),
            ))
    write_tsv(OUT / "stage3_levant_placement_f4.tsv", pl_rows)

    # --- 5. Medieval Jewish Specificity Tests (Source specificity & Target specificity) ---
    mj_targets = [
        "Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Tarrega_West", "Tarrega_West_noROQ7",
        "Tarrega_Iberian", "Tarrega_Iberian_noROQ13", "Norwich_1190_clean",
        # Modern & non-Jewish controls for target calibration
        "Palestinian_DG", "Druze_DG", "BedouinA_DG", "BedouinB_DG", "Samaritan_DG", "Jew_Iraqi_DG", "Jew_Yemenite_DG",
        "Italy_ImperialRoman", "Italy_LateAntiquity", "Italy_Medieval", "Sardinian_DG", "Italian_North_DG",
        "Spain_LateAntiquity", "Germany_Medieval_Saxon", "England_Medieval", "Poland_EarlySlav",
    ]
    alt_sources = [
        "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Lebanon_MBA",
        "Lebanon_IA3", "Lebanon_Hellenistic", "Israel_LBA", "Israel_IA2", "Syria_Byz_Umayyad",
        "Lebanon_Medieval", "Egypt_Abusir", "Anatolia_West_Aegean", "Anatolia_SE_Mesopotamia",
        "Italy_ImperialRoman", "Tunisia_Punic",
    ]
    src_rows = []
    for outg in ("Mbuti", "Han"):
        for tgt in mj_targets:
            if tgt not in pf:
                continue
            for alt in alt_sources:
                if alt not in pf or alt == tgt:
                    continue
                # Positive f4(Outg, Target; Alt, SE_2075BP) => Target shares MORE with SE_2075BP than with Alt!
                ea, sa, za, na = f4_jk(pf[outg], pf[tgt], pf[alt], pf["SE_2075BP_unrel"], chrom, bp, None)
                et, st, zt, nt = f4_jk(pf[outg], pf[tgt], pf[alt], pf["SE_2075BP_unrel"], chrom, bp, is_tv)
                src_rows.append(dict(
                    test="SOURCE_SPEC", outgroup=outg, target=tgt, alt_source=alt, focal_source="SE_2075BP_unrel",
                    all_n=na, all_f4=round(ea, 6), all_se=round(sa, 6), all_z=round(za, 2),
                    tv_n=nt, tv_f4=round(et, 6), tv_se=round(st, 6), tv_z=round(zt, 2),
                ))
    write_tsv(OUT / "stage3_mj_source_specificity_f4.tsv", src_rows)

    # Target specificity: f4(Outg, SE_2075BP; Control_Target, MJ_Stratum) -> positive means SE shares MORE with MJ than with Control
    tgt_controls = [
        "Italy_ImperialRoman", "Italy_LateAntiquity", "Italy_Medieval", "Anatolia_West_Aegean",
        "Spain_LateAntiquity", "Germany_Medieval_Saxon", "England_Medieval", "Poland_EarlySlav",
        "Sardinian_DG", "Italian_North_DG", "Palestinian_DG", "Druze_DG", "BedouinA_DG",
    ]
    mj_strata = ["Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Tarrega_West", "Tarrega_Iberian", "Norwich_1190_clean"]
    tgt_rows = []
    for outg in ("Mbuti", "Han"):
        for mj in mj_strata:
            if mj not in pf:
                continue
            for ctrl in tgt_controls:
                if ctrl not in pf:
                    continue
                ea, sa, za, na = f4_jk(pf[outg], pf["SE_2075BP_unrel"], pf[ctrl], pf[mj], chrom, bp, None)
                et, st, zt, nt = f4_jk(pf[outg], pf["SE_2075BP_unrel"], pf[ctrl], pf[mj], chrom, bp, is_tv)
                # Also compute identical contrast using Lebanon_Roman and Israel_MLBA as focal benchmarks!
                _, _, za_lr, _ = f4_jk(pf[outg], pf["Lebanon_Roman"], pf[ctrl], pf[mj], chrom, bp, None)
                _, _, zt_lr, _ = f4_jk(pf[outg], pf["Lebanon_Roman"], pf[ctrl], pf[mj], chrom, bp, is_tv)
                _, _, za_ml, _ = f4_jk(pf[outg], pf["Israel_MLBA"], pf[ctrl], pf[mj], chrom, bp, None)
                _, _, zt_ml, _ = f4_jk(pf[outg], pf["Israel_MLBA"], pf[ctrl], pf[mj], chrom, bp, is_tv)
                tgt_rows.append(dict(
                    outgroup=outg, mj_stratum=mj, control_target=ctrl,
                    se_all_f4=round(ea, 6), se_all_z=round(za, 2),
                    se_tv_f4=round(et, 6), se_tv_z=round(zt, 2),
                    leb_rom_all_z=round(za_lr, 2), leb_rom_tv_z=round(zt_lr, 2),
                    isr_mlba_all_z=round(za_ml, 2), isr_mlba_tv_z=round(zt_ml, 2),
                ))
    write_tsv(OUT / "stage3_mj_target_specificity_f4.tsv", tgt_rows)

    # --- 6. Behar 2013 (khazar3) Modern Jewish & Mediterranean Diaspora f4 Specificity ---
    if Path(str(KHAZAR3_PFX) + ".bed").exists() and KHAZAR3_META.exists():
        log("[3.3] Running Behar 2013 (khazar3) modern Jewish & EM source-specificity f4...")
        run_behar_source_specificity(geno, pf, chrom, bp, a1_arr=None, a2_arr=None, is_tv=is_tv)


def run_behar_source_specificity(geno, pf, chrom, bp, a1_arr, a2_arr, is_tv):
    """Test f4(Mbuti/Han, Modern_Behar_Pop; Alt_Levant, SE_2075BP_unrel) across Ashkenazi, Italian, Sephardic, Moroccan, Iraqi, Yemenite Jews & non-Jewish controls."""
    d_u = np.load(str(WORK / "unified_2m_dataset.npz"), allow_pickle=True)
    a1_u, a2_u = d_u["a1"], d_u["a2"]
    u_map = {(int(c), int(p)): (i, str(x), str(y)) for i, (c, p, x, y) in enumerate(zip(chrom, bp, a1_u, a2_u))}

    # Parse khazar3 .bim
    bim_matches = []
    with Path(str(KHAZAR3_PFX) + ".bim").open(encoding="utf-8") as f:
        for bi, line in enumerate(f):
            p = line.split()
            if len(p) < 6 or not p[0].isdigit():
                continue
            key = (int(p[0]), int(p[3]))
            hit = u_map.get(key)
            if hit is None:
                continue
            ui, ua1, ua2 = hit
            ba1, ba2 = p[4].upper(), p[5].upper()
            if (ba1, ba2) == (ua1, ua2):
                bim_matches.append((bi, ui, False))
            elif (ba1, ba2) == (ua2, ua1):
                bim_matches.append((bi, ui, True))

    fam_ids = []
    with Path(str(KHAZAR3_PFX) + ".fam").open(encoding="utf-8") as f:
        for line in f:
            p = line.split()
            if len(p) >= 2:
                fam_ids.append((p[0], p[1]))
    n_fam = len(fam_ids)

    pop_to_idx = defaultdict(list)
    iid_to_pop = {}
    with KHAZAR3_META.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            iid = r.get("orig_id") or r.get("iid") or r.get("sample_id") or r.get("IID") or ""
            pop = r.get("fine_pop") or r.get("pop") or r.get("population") or r.get("group") or ""
            if iid and pop:
                iid_to_pop[iid] = pop
    for fi, (fid, iid) in enumerate(fam_ids):
        pop = iid_to_pop.get(iid) or fid
        if "unlabeled" in pop.lower():
            continue
        pop_to_idx[pop].append(fi)

    want_pops = [
        p for p, idxs in pop_to_idx.items()
        if len(idxs) >= 5 and any(k in p.lower() for k in (
            "ashkenaz", "jew", "sephard", "ital", "sicil", "greek", "cypriot", "cyp",
            "leban", "syria", "palestin", "druze", "bedouin", "saudi", "egypt", "jordan", "samarit",
            "morocc", "tunisi", "armen", "iran", "turk", "french", "span", "german", "polish", "sardin", "georg", "ethiop"
        ))
    ]
    if not want_pops:
        log("[Behar] Warning: no matching population labels found in khazar3_public_samples.tsv")
        return

    # Read PLINK .bed in one vectorized block for fast exact allele frequencies
    row_bytes = (n_fam + 3) // 4
    n_m = len(bim_matches)
    u_idx = np.array([x[1] for x in bim_matches], dtype=np.int64)
    # PLINK 2-bit: 00->2(A1), 01->miss(3), 10->1, 11->0(A2)
    lut = np.array([2, 3, 1, 0], dtype=np.uint8)
    pop_freq_m = {p: np.full(n_m, np.nan, dtype=np.float64) for p in want_pops}
    pop_idx_arr = {p: np.array(pop_to_idx[p], dtype=np.int64) for p in want_pops}

    bed_bytes = Path(str(KHAZAR3_PFX) + ".bed").read_bytes()
    assert bed_bytes[:3] == b"\x6c\x1b\x01"
    bed_mat = np.frombuffer(bed_bytes[3:], dtype=np.uint8).reshape(-1, row_bytes)
    for mi, (bi, ui, fl) in enumerate(bim_matches):
        raw = bed_mat[bi]
        g = np.empty(row_bytes * 4, dtype=np.uint8)
        g[0::4] = lut[raw & 3]; g[1::4] = lut[(raw >> 2) & 3]
        g[2::4] = lut[(raw >> 4) & 3]; g[3::4] = lut[(raw >> 6) & 3]
        g = g[:n_fam]
        if fl:
            g = np.where(g == 2, 0, np.where(g == 0, 2, g))
        for p, idxs in pop_idx_arr.items():
            sub = g[idxs]
            v = sub < 3
            if v.sum() >= 3:
                pop_freq_m[p][mi] = sub[v].sum() / (2.0 * v.sum())

    ch_m, bp_m, tv_m = chrom[u_idx], bp[u_idx], is_tv[u_idx]
    behar_rows = []
    for p in sorted(want_pops):
        p_t = pop_freq_m[p]
        for outg in ("Mbuti", "Han"):
            for alt in ("Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Egypt_Abusir", "Anatolia_SE_Mesopotamia"):
                if alt not in pf:
                    continue
                ea, sa, za, na = f4_jk(pf[outg][u_idx], p_t, pf[alt][u_idx], pf["SE_2075BP_unrel"][u_idx], ch_m, bp_m, None)
                et, st, zt, nt = f4_jk(pf[outg][u_idx], p_t, pf[alt][u_idx], pf["SE_2075BP_unrel"][u_idx], ch_m, bp_m, tv_m)
                behar_rows.append(dict(
                    behar_pop=p, n_ind=len(pop_to_idx[p]), outgroup=outg, alt_source=alt,
                    all_n=na, all_f4=round(ea, 6), all_z=round(za, 2),
                    tv_n=nt, tv_f4=round(et, 6), tv_z=round(zt, 2),
                ))
    write_tsv(OUT / "stage3_behar_modern_source_f4.tsv", behar_rows)
    log(f"[Behar] Wrote {len(behar_rows)} modern diaspora source-specificity rows across {len(want_pops)} pops ({n_m:,} shared SNPs)")


def _run_qpfstats(args):
    tag, geno_p, snp_p, ind_p, pop_list, allsnps = args
    out_fs = FSTAT_DIR / f"{tag}.fstats"
    plist_f = FSTAT_DIR / f"{tag}.pops"
    par_f = FSTAT_DIR / f"{tag}.par"
    plist_f.write_text("\n".join(pop_list) + "\n")
    par_f.write_text(
        f"genotypename:  {geno_p}\n"
        f"snpname:       {snp_p}\n"
        f"indivname:     {ind_p}\n"
        f"poplistname:   {plist_f}\n"
        f"fstatsoutname: {out_fs}\n"
        f"allsnps:       {'YES' if allsnps else 'NO'}\n"
        f"inbreed:       NO\n"
    )
    res = subprocess.run([QPFSTATS, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX)
    if res.returncode != 0 or not out_fs.exists():
        raise RuntimeError(f"qpfstats failed for {tag}:\n{res.stdout[-600:]}\n{res.stderr[-600:]}")
    return tag


def _run_qpwave(args):
    jid, sm, fs_tag, left_pops, right_pops = args
    wdir = RUN_DIR / f"qpw_{jid}"
    wdir.mkdir(parents=True, exist_ok=True)
    lf, rf, pf = wdir / "left.txt", wdir / "right.txt", wdir / "par.txt"
    lf.write_text("\n".join(left_pops) + "\n")
    rf.write_text("\n".join(right_pops) + "\n")
    pf.write_text(f"fstatsname: {FSTAT_DIR / (fs_tag + '.fstats')}\npopleft: {lf}\npopright: {rf}\n")
    res = subprocess.run([QPWAVE, "-p", str(pf)], capture_output=True, text=True, env=ENV_ADMIX)
    txt = res.stdout + "\n" + res.stderr
    m_snps = re.search(r"numsnps used:\s*(\d+)", txt)
    row = dict(job_id=jid, snp_mode=sm, left=",".join(left_pops), n_right=len(right_pops),
               n_snps=int(m_snps.group(1)) if m_snps else -1, rc=res.returncode)
    for m in re.finditer(r"f4rank:\s*(\d+)\s+dof:\s*(\d+)\s+chisq:\s*([0-9.eE+-]+)\s+tail:\s*([0-9.eE+-]+)", txt):
        r = int(m.group(1))
        row[f"r{r}_dof"] = int(m.group(2)); row[f"r{r}_chisq"] = round(float(m.group(3)), 3); row[f"r{r}_p"] = float(m.group(4))
    return row


def _run_qpadm(args):
    jid, sm, fs_tag, model_name, target, sources, right_pops = args
    wdir = RUN_DIR / f"qpa_{jid}"
    wdir.mkdir(parents=True, exist_ok=True)
    lf, rf, pf = wdir / "left.txt", wdir / "right.txt", wdir / "par.txt"
    lf.write_text("\n".join([target] + list(sources)) + "\n")
    rf.write_text("\n".join(right_pops) + "\n")
    pf.write_text(f"fstatsname: {FSTAT_DIR / (fs_tag + '.fstats')}\npopleft: {lf}\npopright: {rf}\ndetails: YES\n")
    res = subprocess.run([QPADM, "-p", str(pf)], capture_output=True, text=True, env=ENV_ADMIX)
    txt = res.stdout + "\n" + res.stderr
    m_snps = re.search(r"numsnps used:\s*(\d+)", txt)
    m_coef = re.search(r"best coefficients:\s+([^\n]+)", txt)
    m_se = re.search(r"std\. errors:\s+([^\n]+)", txt)
    coefs = [float(x) for x in m_coef.group(1).split()] if m_coef else []
    ses = [float(x) for x in m_se.group(1).split()] if m_se else []
    zp = "0" * len(sources)
    m_fit = re.search(rf"^\s*{zp}\s+0\s+(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)", txt, flags=re.M)
    dof = int(m_fit.group(1)) if m_fit else -1
    chi = float(m_fit.group(2)) if m_fit else np.nan
    pval = float(m_fit.group(3)) if m_fit else np.nan
    infeas = ("infeasible" in txt.split(zp)[-1].splitlines()[0]) if m_fit else False
    feas = bool(len(coefs) == len(sources) and all(c >= 0.0 for c in coefs) and not infeas)
    row = dict(
        job_id=jid, snp_mode=sm, model=model_name, target=target,
        sources=",".join(sources), n_right=len(right_pops),
        n_snps=int(m_snps.group(1)) if m_snps else -1,
        dof=dof, chisq=round(chi, 3) if np.isfinite(chi) else np.nan,
        p_value=pval, feasible=feas,
        weights=",".join(f"{c:.4f}" for c in coefs),
        ses=",".join(f"{s:.4f}" for s in ses),
        min_weight=round(min(coefs), 4) if coefs else np.nan,
    )
    for k, s in enumerate(sources):
        row[f"src{k+1}"] = s
        row[f"w{k+1}"] = round(coefs[k], 4) if k < len(coefs) else np.nan
        row[f"se{k+1}"] = round(ses[k], 4) if k < len(ses) else np.nan
    return row


def run_admixtools_suite(geno, gids, sexes, groups, chrom, cm, bp, a1, a2, is_tv, dropped_kin: set[str]):
    log("=== 3.4: Official ADMIXTOOLS 8.0.2 qpWave & rotating qpAdm ===")
    all_geno = EIG_DIR / "se_all.eigenstratgeno"
    all_snp = EIG_DIR / "se_all.snp"
    tv_geno = EIG_DIR / "se_tv.eigenstratgeno"
    tv_snp = EIG_DIR / "se_tv.snp"

    if not all_geno.exists():
        write_eigenstrat_ascii(geno, all_geno)
        with all_snp.open("w") as f:
            for i in range(len(bp)):
                f.write(f"S{i}\t{chrom[i]}\t{cm[i]:.6f}\t{bp[i]}\t{a1[i]}\t{a2[i]}\n")
    if not tv_geno.exists():
        tv_idx = np.where(is_tv)[0]
        write_eigenstrat_ascii(geno[:, tv_idx], tv_geno)
        with tv_snp.open("w") as f:
            for i in tv_idx:
                f.write(f"S{i}\t{chrom[i]}\t{cm[i]:.6f}\t{bp[i]}\t{a1[i]}\t{a2[i]}\n")

    def write_ind(path: Path, fn):
        with path.open("w") as f:
            for g, s, gr in zip(gids, sexes, groups):
                f.write(f"{g}\t{s}\t{fn(g, gr)}\n")

    # .ind 1: subgroups kept separate (kin-pruned for SE_2075BP)
    def map_sub(g, gr):
        if gr in ("I158xx_2075BP", "I224xx_2075BP") and g in dropped_kin:
            return "Ignore"
        return gr

    # .ind 2: pooled unrelated SE_2075BP_unrel
    def map_pool(g, gr):
        if gr in ("I158xx_2075BP", "I224xx_2075BP"):
            return "Ignore" if g in dropped_kin else "SE_2075BP_unrel"
        return gr

    # .ind 3: individual SE burials + cohort core
    def map_ind(g, gr):
        if gr in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP"):
            return f"IND_{g}"
        return gr

    ind_sub = EIG_DIR / "subgroups.ind"
    ind_pool = EIG_DIR / "pooled.ind"
    ind_indiv = EIG_DIR / "indiv.ind"
    write_ind(ind_sub, map_sub)
    write_ind(ind_pool, map_pool)
    write_ind(ind_indiv, map_ind)

    # Keep poplistname <= 31 per ADMIXTOOLS O(P^4) scaling rule!
    R15_DEEP = [
        "Mbuti", "Han", "Papuan", "Karitiana", "Russia_UstIshim", "Russia_Kostenki",
        "Ethiopia_Mota", "Morocco_Iberomaurusian", "Israel_Natufian", "Turkey_N",
        "Iran_GanjDareh_N", "Georgia_Kotias", "Luxembourg_Loschbour",
        "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ]
    R14_DISTAL = [
        "Mbuti", "Han", "Papuan", "Karitiana", "Russia_UstIshim", "Russia_Kostenki",
        "Ethiopia_Mota", "Morocco_Iberomaurusian", "Luxembourg_Loschbour", "Russia_Karelia_HG",
        "Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
    ]
    # fstats block A: subgroup cladality + proximal SE_2075BP placement (P = 30!)
    POPS_A = R15_DEEP + [
        "I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP",
        "Israel_LateC", "Israel_MLBA", "Jordan_LBA", "Lebanon_MBA", "Israel_Phoenician",
        "Lebanon_IA3", "Lebanon_Roman", "Egypt_Abusir", "Anatolia_West_Aegean",
        "Anatolia_SE_Mesopotamia", "Iran_Hasanlu_IA", "Greece_LBA",
    ]
    # fstats block B: pooled SE_2075BP vs Erfurt, Tarrega, Norwich rotating qpAdm (P = 31!)
    POPS_B = R15_DEEP + [
        "SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA",
        "Egypt_Abusir", "Anatolia_SE_Mesopotamia",
        "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav",
        "Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Tarrega_West", "Tarrega_Iberian",
    ]
    # fstats block C: Norwich_1190_clean TV-only rotating qpAdm (P = 28!)
    POPS_C = R15_DEEP + [
        "SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA",
        "Egypt_Abusir", "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav",
        "Norwich_1190_clean", "Erfurt_ME_core", "Tarrega_West",
    ]
    # Verify all pops exist in the corresponding .ind
    avail_sub = {ln.split()[2] for ln in ind_sub.read_text().splitlines() if ln.strip()}
    avail_pool = {ln.split()[2] for ln in ind_pool.read_text().splitlines() if ln.strip()}
    POPS_A = [p for p in POPS_A if p in avail_sub]
    POPS_B = [p for p in POPS_B if p in avail_pool]
    POPS_C = [p for p in POPS_C if p in avail_pool]

    fs_jobs = [
        j for j in [
            ("A_all", all_geno, all_snp, ind_sub, POPS_A, True),
            ("A_tv", tv_geno, tv_snp, ind_sub, POPS_A, True),
            ("B_all", all_geno, all_snp, ind_pool, POPS_B, True),
            ("B_tv", tv_geno, tv_snp, ind_pool, POPS_B, True),
            ("C_tv", tv_geno, tv_snp, ind_pool, POPS_C, True),
        ]
        if not (FSTAT_DIR / f"{j[0]}.fstats").exists()
    ]
    if fs_jobs:
        log(f"Running qpfstats for {len(fs_jobs)} matrices (P={len(POPS_A)}/{len(POPS_B)}/{len(POPS_C)})...")
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=5) as ex:
            for tag in ex.map(_run_qpfstats, fs_jobs):
                log(f"  qpfstats OK: {tag}")
        log(f"qpfstats completed in {time.time()-t0:.1f}s")
    else:
        log("Reusing cached qpfstats matrices (A_all, A_tv, B_all, B_tv, C_tv).")

    R_A = [p for p in R15_DEEP if p in POPS_A]
    R_B = [p for p in R15_DEEP if p in POPS_B]
    R_C = [p for p in R15_DEEP if p in POPS_C]

    # 1. qpWave jobs: subgroup homogeneity & cladality with ancient Levantine pops
    qpw_jobs = []
    jid = 0
    for sm, tag in [("all", "A_all"), ("tv", "A_tv")]:
        # Subgroup cladality
        for lp in [
            ["I158xx_2075BP", "I224xx_2075BP"],
            ["I158xx_2075BP", "I223xx_2026BP"],
            ["I224xx_2075BP", "I223xx_2026BP"],
            ["I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP"],
        ]:
            if all(p in POPS_A for p in lp):
                jid += 1; qpw_jobs.append((jid, sm, tag, lp, R_A))
        # Cladality of I158xx / I224xx against ancient Levantine & neighbor pops
        for anc in ("Israel_MLBA", "Jordan_LBA", "Lebanon_MBA", "Israel_Phoenician", "Lebanon_IA3",
                    "Lebanon_Roman", "Egypt_Abusir", "Anatolia_West_Aegean", "Anatolia_SE_Mesopotamia", "Israel_LateC"):
            if anc in POPS_A:
                jid += 1; qpw_jobs.append((jid, sm, tag, ["I158xx_2075BP", anc], R_A))
                jid += 1; qpw_jobs.append((jid, sm, tag, ["I224xx_2075BP", anc], R_A))
    for sm, tag in [("all", "B_all"), ("tv", "B_tv")]:
        for anc in ("Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Egypt_Abusir", "Anatolia_SE_Mesopotamia"):
            if anc in POPS_B:
                jid += 1; qpw_jobs.append((jid, sm, tag, ["SE_2075BP_unrel", anc], R_B))

    # 2. qpAdm jobs:
    # (i) Proximal & distal models of SE_2075BP (and I158xx / I224xx)
    qpa_jobs = []
    ajid = 0
    for sm, tag in [("all", "A_all"), ("tv", "A_tv")]:
        for tgt in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP"):
            if tgt not in POPS_A: continue
            # Distal 4-way: Natufian + Turkey_N + Iran_GanjDareh_N + Yamnaya
            r_dist = [p for p in R_A if p not in ("Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N", "Russia_Samara_Yamnaya")]
            ajid += 1; qpa_jobs.append((ajid, sm, tag, "DISTAL_4way", tgt, ["Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N", "Russia_Samara_Yamnaya"], r_dist))
            # Proximal 2-way models from Levant + neighbors (1-way cladality tested in qpWave above)
            for s1 in ("Israel_MLBA", "Jordan_LBA", "Lebanon_MBA", "Israel_Phoenician", "Lebanon_Roman", "Israel_LateC"):
                if s1 in POPS_A:
                    for s2 in ("Egypt_Abusir", "Anatolia_West_Aegean", "Anatolia_SE_Mesopotamia", "Iran_Hasanlu_IA", "Greece_LBA", "Israel_LateC"):
                        if s2 in POPS_A and s2 != s1:
                            ajid += 1; qpa_jobs.append((ajid, sm, tag, f"PROX_2way_{s1}_{s2}", tgt, [s1, s2], R_A))

    # (ii) Rotating Levantine-source qpAdm for Erfurt, Tarrega, and Norwich!
    lev_candidates = [p for p in ("SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Egypt_Abusir", "Anatolia_SE_Mesopotamia") if p in POPS_B]
    for sm, tag in [("all", "B_all"), ("tv", "B_tv")]:
        # Western / Mediterranean Jewish strata: 3-way (Lev_cand + Spain_LA/Italy_Med + Guanche)
        for mj in ("Erfurt_ME_core", "Erfurt_I14852", "Tarrega_West", "Tarrega_Iberian"):
            if mj not in POPS_B: continue
            for eur in ("Spain_LateAntiquity", "Italy_Medieval"):
                for lev in lev_candidates:
                    # Fixed R_B right
                    ajid += 1; qpa_jobs.append((ajid, sm, tag, f"MJ3_fixed_{eur}_{lev}", mj, [lev, eur, "Canary_Guanche"], R_B))
                    # ROTATING right: put all OTHER Levantine candidates in Right!
                    rot_right = R_B + [x for x in ("SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA") if x != lev and x in POPS_B]
                    ajid += 1; qpa_jobs.append((ajid, sm, tag, f"MJ3_rotLev_{eur}_{lev}", mj, [lev, eur, "Canary_Guanche"], rot_right))
        # Erfurt_EU: 4-way (Lev_cand + Italy_Medieval + Poland_EarlySlav + Han)
        for lev in lev_candidates:
            r_nohan = [p for p in R_B if p != "Han"]
            ajid += 1; qpa_jobs.append((ajid, sm, tag, f"ERFEU4_fixed_{lev}", "Erfurt_EU", [lev, "Italy_Medieval", "Poland_EarlySlav", "Han"], r_nohan))
            rot_r = r_nohan + [x for x in ("SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA") if x != lev and x in POPS_B]
            ajid += 1; qpa_jobs.append((ajid, sm, tag, f"ERFEU4_rotLev_{lev}", "Erfurt_EU", [lev, "Italy_Medieval", "Poland_EarlySlav", "Han"], rot_r))

    # Norwich_1190_clean strictly on transversions (C_tv)
    lev_c = [p for p in ("SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA", "Egypt_Abusir") if p in POPS_C]
    for eur in ("Spain_LateAntiquity", "Italy_Medieval"):
        for lev in lev_c:
            ajid += 1; qpa_jobs.append((ajid, "tv", "C_tv", f"NORW3_fixed_{eur}_{lev}", "Norwich_1190_clean", [lev, eur, "Canary_Guanche"], R_C))
            rot_r = R_C + [x for x in ("SE_2075BP_unrel", "Lebanon_Roman", "Israel_MLBA", "Israel_Phoenician", "Jordan_LBA") if x != lev and x in POPS_C]
            ajid += 1; qpa_jobs.append((ajid, "tv", "C_tv", f"NORW3_rotLev_{eur}_{lev}", "Norwich_1190_clean", [lev, eur, "Canary_Guanche"], rot_r))

    log(f"Running {len(qpw_jobs)} qpWave and {len(qpa_jobs)} qpAdm jobs across 16 workers...")
    with ProcessPoolExecutor(max_workers=16) as ex:
        qpw_res = list(ex.map(_run_qpwave, qpw_jobs))
        qpa_res = list(ex.map(_run_qpadm, qpa_jobs))
    write_tsv(OUT / "stage3_qpwave_results.tsv", qpw_res)
    write_tsv(OUT / "stage3_qpadm_results.tsv", qpa_res)
    log(f"ADMIXTOOLS suite complete ({len(qpw_res)} qpWave, {len(qpa_res)} qpAdm).")


def main() -> None:
    t0 = time.time()
    cache_npz = extract_unified_dataset()
    d = np.load(str(cache_npz), allow_pickle=True)
    geno = d["geno"]
    gids = [str(x) for x in d["genetic_id"]]
    sexes = [str(x) for x in d["sex"]]
    groups = [str(x) for x in d["group"]]
    assays = [str(x) for x in d["assay"]]
    chrom, cm, bp, a1, a2, is_tv = d["chrom"], d["cm"], d["bp"], d["a1"], d["a2"], d["is_tv"].astype(bool)

    dropped_kin = compute_unrelated_se_subset()
    run_pca_projection(geno, gids, groups, assays, is_tv)
    run_f3_f4_suite(geno, gids, groups, assays, chrom, bp, is_tv, dropped_kin)
    run_admixtools_suite(geno, gids, sexes, groups, chrom, cm, bp, a1, a2, is_tv, dropped_kin)
    log(f"STAGE 3 COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
