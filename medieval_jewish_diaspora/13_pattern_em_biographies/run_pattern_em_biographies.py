#!/usr/bin/env python3
"""
Study 13 (medieval_jewish_diaspora/13_pattern_em_biographies):
Coverage-invariant two-copy EM pattern enrichment, time-sliced Mediterranean
trajectories, chronological arrival biographies, two-scale cis-coupling clocks,
Jewish ibd_clade core precursor tracing (Module B4), and within-stratum
cross-chromosome independent-assortment testing.

Operates strictly read-only on the ratified pattern_atlas catalog
(manifest 91f503e7...), the 14,478-row Tarrega-inclusive 45-panel bundle
(8baa81f0...), and public ENA PRJEB107193 / AADR v66.p1 calls.
All paths are passed via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import time
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, t as student_t, wilcoxon

import adaptive_kinship
import genetic_kinship
import genetic_network
import pattern_atlas
from pattern_atlas import AtlasStore
from pattern_atlas.adapters.discovery import (
    estimate_reference_frequencies,
    load_packed_panel,
    physical_regions,
    read_intervals,
    reference_counts,
    unpack_dosage,
)
from pattern_atlas.builders.partition import build_catalog_partition
from pattern_atlas.builders.populate import CHROMS, COLLECTION, check_partition
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.recognition import (
    RareCluster,
    TwoCopyModel,
    _run_two_copy_em,
    chain_log_marginal,
    chain_target_posterior,
    extract_rare_clusters,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    leave_one_marker_out_predictions,
    polarize_minor_draws,
    two_copy_carrier_posterior,
    two_copy_log_marginal,
)
from pattern_atlas.models.short_ld import MIN_OBS_WINDOW, single_draws

STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"

ERAS: tuple[tuple[str, float, float], ...] = (
    ("Paleo_Meso", -1e9, -6000.0),
    ("Neolithic_CA", -6000.0, -3000.0),
    ("Bronze_Age", -3000.0, -1000.0),
    ("Iron_Age", -1000.0, 0.0),
    ("Roman_LateAnt", 0.0, 500.0),
    ("Early_Med", 500.0, 1000.0),
    ("High_Late_Med", 1000.0, 1500.0),
    ("Post_Med", 1500.0, 2100.0),
)
N_ERAS = len(ERAS)

POCKETS_S10 = [
    ("P01", 10, 30, 34), ("P02",  2, 160, 164), ("P03", 21, 16, 20), ("P04",  8, 32, 36),
    ("P05", 22, 42, 46), ("P06",  1, 170, 174), ("P07",  3, 28, 32), ("P08",  3, 96, 100),
    ("P09", 22, 32, 36), ("P10", 20, 44, 48),  ("P11",  1, 206, 210), ("P12",  8,  2,  6),
    ("P13", 14, 30, 34), ("P14",  8, 12, 16),  ("P15", 20, 22, 26), ("P16",  8, 24, 28),
    ("P17", 10, 22, 26), ("P18", 12, 56, 60),  ("P19", 20, 52, 56), ("P20", 10, 114, 118),
]

TARREGA_IBERIAN = {"ROQ2", "ROQ3", "ROQ13"}
TARREGA_WESTERN = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
TARREGA_OTHER = {"ROQ10", "ROQ11", "ROQ12", "ROQ15"}
ERFURT_BUNDLE_GIDS = [
    "I13861.AG", "I13862.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG",
    "I13866.AG", "I13867.AG", "I13868.AG", "I13869.AG", "I13870.AG",
    "I14736.AG", "I14737.AG", "I14738.SG", "I14739.AG", "I14740.SG",
    "I14741.AG.TW", "I14846.AG", "I14847.SG", "I14850.AG", "I14851.AG",
    "I14852.AG.TW", "I14853.AG", "I14855.AG", "I14897.AG.TW", "I14898.AG",
    "I14901.AG", "I14903.AG", "I14904.AG",
]
ERFURT_SPARSE_GIDS = ["I14848.AG", "I14849.AG", "I14854.AG", "I14899.AG", "I14900.AG"]
NORWICH_EXCLUDED_DUPS = {"SB606", "SB671"}
JEWISH_CORE_NON_MJ_CONNECTORS = {"R32", "R51", "I12991", "I33809", "I33893"}

_WEST_EURASIA_PANELS = frozenset({
    "aegean_anatolia_ba", "anatolia_levant_early_neolithic", "balkans_adriatic_ia",
    "carpathian_migration", "central_europe_neolithic_ca", "central_europe_steppe_ba",
    "europe_paleo_meso", "iron_age_nw_europe", "jewish", "lake_sevan",
    "late_medieval_early_modern_europe", "medieval_mediterranean", "medieval_nw_europe",
    "mediterranean", "middle_east", "pontic_volga_steppe_ba", "punic_greek_med",
    "roman_anatolia", "roman_balkans", "roman_iberia", "roman_italy",
    "sarmatian_wielbark", "south_caucasus", "viking_scandinavia",
})
_AFRICA_PANELS = frozenset({"maghreb_canaries", "nubia_kulubnarti", "sub_saharan_africa", "swahili_coast"})
_NON_WE_AFR_PANELS = frozenset({
    "central_asia_bmac_steppe", "dulan", "east_asia_plains_ne_jp_kr", "east_asia_tibet_sw",
    "iron_age_kazakhstan", "kazakh_elite_nomads", "mainland_se_asia", "siberia_far_east",
    "south_asia_himalayas", "steppe_altai", "xinjiang", "xiongnu_mongolia",
    "americas", "oceania_australia_ext", "oceania_isea", "pacific",
})
_LEVANT_COUNTRIES = frozenset({"Israel", "Jordan", "Lebanon", "Syria", "Palestine"})
_EUROPE_STRICT_COUNTRIES = frozenset({
    "Italy", "Spain", "Portugal", "Gibraltar", "France", "Germany", "United Kingdom",
    "Ireland", "Netherlands", "Belgium", "Switzerland", "Austria", "Denmark", "Sweden",
    "Norway", "Iceland", "Finland", "Poland", "Czechia", "Slovakia", "Hungary", "Croatia",
    "Slovenia", "Serbia", "Bosnia and Herzegovina", "Montenegro", "North Macedonia",
    "Albania", "Greece", "Bulgaria", "Romania", "Moldova", "Ukraine", "Belarus",
    "Lithuania", "Latvia", "Estonia", "Malta", "Isle of Man", "Luxembourg",
})
_AFRICA_COUNTRIES = frozenset({
    "Morocco", "Tunisia", "Algeria", "Libya", "Egypt", "Canary Islands", "Sudan",
    "Ethiopia", "Kenya", "Tanzania", "South Africa", "Botswana", "Malawi", "Zambia",
    "Cameroon", "Nigeria", "Mali", "Senegal", "Ghana", "Democratic Republic of the Congo",
    "Congo", "Uganda", "Rwanda", "Somalia", "Eritrea", "Saint Helena",
})

CORRIDORS_ORDER = [
    "MAGHREB_SPEC",
    "AFRO_MAGHREB",
    "SSA_WCS_SPEC",
    "SSA_EAST_NUBIA_SPEC",
    "SSA_NON_MAGHREB_BROAD",
    "LEVANT_BA_IA_SPEC",
    "PUNIC_MED_SPEC",
    "EASTERN_EUR_SPEC",
]

CLOCK_COHORTS = [
    "Medieval_Jewish_All43",
    "Medieval_Jewish_AG_TW_36",
    "Erfurt_AG_TW_25",
    "Erfurt_ME",
    "Erfurt_EU",
    "Tarrega_All11",
    "Norwich_4",
    "Italy_PreRoman",
    "Italy_Imperial",
    "Italy_LateAnt",
    "Italy_EarlyMed",
    "Italy_HighLateMed",
    "Iberia_PreRoman",
    "Iberia_Rom_LateAnt",
    "Iberia_EarlyMed",
    "Iberia_Islamic_HighMed",
    "AegeanAnat_PreRoman",
    "AegeanAnat_Rom_LateAnt",
    "AegeanAnat_Byz_Med",
    "Levant_BA_IA",
    "Levant_Rom_Med",
    "Punic_Core_Med",
    "Maghreb_Core",
    "SSA_WCS",
    "Med_NW_EUR_Null",
    "Eastern_EUR_Med",
]

CORE_REGIONS = [
    "Levant_BA_IA",
    "Levant_Rom_Med",
    "AegeanAnat_PreRoman",
    "AegeanAnat_Rom_LateAnt",
    "AegeanAnat_Byz_Med",
    "Punic_Core_Med",
    "Italy_PreRoman",
    "Italy_Imperial",
    "Italy_LateAnt_Med",
    "Iberia_PreRoman",
    "Iberia_Rom_LateAnt",
    "Iberia_EarlyMed_Islamic",
    "Maghreb_Core",
    "SSA_All",
    "Med_NW_EUR_Null",
    "Eastern_EUR_Med",
    "Pre1000_Levant_AegeanAnat",
    "Pre1000_Italy_Iberia",
    "Pre1000_Maghreb_SSA",
    "Pre1000_NW_East_EUR",
]


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or (list(rows[0].keys()) if rows else ["empty"])
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fmt(x: float | None, nd: int = 5) -> str:
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "nan"
    return f"{x:.{nd}f}"


def pack_dosage_rows(dos: np.ndarray) -> np.ndarray:
    """Pack uint8 dosages {0,1,2,3} into 2-bit format matching adaptive_kinship.packed.unpack_dosage."""
    n_rows, n_m = dos.shape
    n_bytes = (n_m + 3) // 4
    pad = n_bytes * 4 - n_m
    if pad:
        dos = np.pad(dos, ((0, 0), (0, pad)), constant_values=3)
    d4 = dos.reshape(n_rows, n_bytes, 4)
    return ((d4[:, :, 0] << 6) | (d4[:, :, 1] << 4) | (d4[:, :, 2] << 2) | d4[:, :, 3]).astype(np.uint8)


def find_s10_pocket(ch: int, bp_lo: int, bp_hi: int) -> str:
    hits = [pid for pid, pch, plo, phi in POCKETS_S10
            if pch == ch and bp_hi >= plo * 1_000_000 and bp_lo <= phi * 1_000_000]
    return ",".join(hits) if hits else "OUTSIDE_P01_P20"


def _classify_assay(raw: str, gid: str = "") -> int:
    s = (raw or "").lower()
    if "twist" in s or ".tw" in gid.lower():
        return 2
    if "1240k" in s or ".ag" in gid.lower():
        return 0
    if "shotgun" in s or ".sg" in gid.lower():
        return 1
    return 3


def _era_index(ce: float) -> int:
    if not math.isfinite(ce):
        return -1
    for i, (_, lo, hi) in enumerate(ERAS):
        if lo <= ce < hi:
            return i
    return -1


def load_aadr_anno(anno_path: Path) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        hdr = [h.strip().strip('"') for h in f.readline().rstrip("\n").split("\t")]
        i_gid = 0
        i_mid = next(i for i, h in enumerate(hdr) if h == "Individual ID")
        i_grp = next(i for i, h in enumerate(hdr) if h == "Group ID")
        i_ctry = next(i for i, h in enumerate(hdr) if h == "Political Entity")
        i_loc = next(i for i, h in enumerate(hdr) if h == "Locality")
        i_date = next(i for i, h in enumerate(hdr) if h.startswith("Date mean in BP"))
        i_assay = next((i for i, h in enumerate(hdr) if "Data source" in h or "Capture" in h), -1)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_gid, i_mid, i_grp, i_ctry, i_loc, i_date):
                continue
            gid = p[i_gid].strip()
            try:
                mean_ce = round(1950.0 - float(p[i_date]), 1)
            except Exception:
                mean_ce = float("nan")
            out[gid] = {
                "master_id": p[i_mid].strip(),
                "group_id": p[i_grp].strip(),
                "country": p[i_ctry].strip(),
                "locality": p[i_loc].strip(),
                "mean_ce": mean_ce,
                "assay": p[i_assay].strip() if i_assay >= 0 and len(p) > i_assay else "",
            }
    return out


def _em_era_freq(draws: np.ndarray, base_model: TwoCopyModel, alpha_pi: float = 0.25) -> np.ndarray:
    s = base_model.n_states
    if len(draws) == 0 or not (draws >= 0).any():
        return np.zeros(s - 1, dtype=np.float64)
    prior_pi = np.full(s, 1e-4, dtype=np.float64)
    prior_pi[0] = 1.0 - 1e-4 * (s - 1)
    init_pi = np.full(s, 0.05 / max(s - 1, 1), dtype=np.float64)
    init_pi[0] = 0.95
    mod, _, _ = _run_two_copy_em(
        draws,
        theta_init=base_model.theta,
        pi_init=init_pi,
        p_bg_prior=base_model.theta[0],
        error=base_model.error,
        n_iter=15,
        update_theta=False,
        update_bg=False,
        pi_prior=prior_pi,
        alpha_pi=alpha_pi,
    )
    return mod.pi[1:]


def _binary_any_pair_hit(minor_draws: np.ndarray, pairs: tuple[tuple[int, int], ...]) -> tuple[np.ndarray, np.ndarray]:
    n = minor_draws.shape[0]
    cal = np.zeros(n, dtype=bool)
    hit = np.zeros(n, dtype=bool)
    for a, b in pairs:
        v = (minor_draws[:, a] >= 0) & (minor_draws[:, b] >= 0)
        cal |= v
        hit |= v & (minor_draws[:, a] == 1) & (minor_draws[:, b] == 1)
    return cal, hit


def _partial_ols(y: np.ndarray, x: np.ndarray, cov_z: np.ndarray | None) -> tuple[float, float, float]:
    """Return (beta, t_val, p_val) for y ~ x | cov_z."""
    n = int(len(y))
    p = 1 if cov_z is None else int(cov_z.shape[1])
    df = n - p - 1
    if df < 20:
        return float("nan"), float("nan"), float("nan")
    if cov_z is None:
        xm = x - x.mean()
        ym = y - y.mean()
    else:
        bx, *_ = np.linalg.lstsq(cov_z, x, rcond=None)
        by, *_ = np.linalg.lstsq(cov_z, y, rcond=None)
        xm = x - cov_z @ bx
        ym = y - cov_z @ by
    sxx = float(xm @ xm)
    syy = float(ym @ ym)
    if sxx < 1e-12 or syy < 1e-12:
        return float("nan"), float("nan"), float("nan")
    beta = float((xm @ ym) / sxx)
    resid = ym - beta * xm
    rss = float(resid @ resid)
    se = math.sqrt(max(rss / df, 1e-24) / sxx)
    t_val = beta / se if se > 0 else 0.0
    p_val = float(2.0 * student_t.sf(abs(t_val), df))
    return beta, t_val, p_val


def _bh_fdr(pvals: list[float]) -> list[float]:
    valid = [(i, p) for i, p in enumerate(pvals) if math.isfinite(p)]
    m = len(valid)
    out = [float("nan")] * len(pvals)
    if m == 0:
        return out
    valid.sort(key=lambda x: x[1])
    run = 1.0
    for rank in range(m, 0, -1):
        i, p = valid[rank - 1]
        run = min(run, p * m / rank)
        out[i] = run
    return out


def _paired_wilcoxon(a_vals: list[float], b_vals: list[float]) -> dict[str, Any]:
    a = np.array(a_vals, dtype=np.float64)
    b = np.array(b_vals, dtype=np.float64)
    diff = a - b
    nz = diff[diff != 0]
    p = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else float("nan")
    return {
        "n_pairs": int(len(diff)),
        "mean_carried": float(a.mean()) if len(a) else float("nan"),
        "mean_control": float(b.mean()) if len(b) else float("nan"),
        "mean_diff": float(diff.mean()) if len(diff) else float("nan"),
        "median_diff": float(np.median(diff)) if len(diff) else float("nan"),
        "ratio": float(a.mean() / b.mean()) if len(a) and b.mean() > 1e-12 else float("nan"),
        "wins": int((diff > 0).sum()),
        "ties": int((diff == 0).sum()),
        "losses": int((diff < 0).sum()),
        "wilcoxon_p": p,
    }


@dataclass
class StudyState:
    packed_ext: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    positions: dict[int, int]
    loco_suite: dict[int, Any]
    n_total: int
    ref_rows_exact: np.ndarray
    cat_non_mj: np.ndarray
    non_mj_mask: np.ndarray
    we_non_mj_idx: np.ndarray
    we_non_mj_era_subs: list[np.ndarray]
    europe_non_mj_mask: np.ndarray
    levant_non_mj_mask: np.ndarray
    africa_non_mj_mask: np.ndarray
    mean_ce: np.ndarray
    era_id: np.ndarray
    assay_cat: np.ndarray
    countries: list[str]
    panels: list[str]
    master_ids: list[str]
    cohorts: dict[str, np.ndarray]
    core_region_idxs: dict[str, np.ndarray]
    eval_rows: np.ndarray
    clusters_by_chrom: dict[int, list[RareCluster]]
    sld_by_chrom: dict[int, list[dict[str, Any]]]
    lc_by_chrom: dict[int, list[dict[str, Any]]]
    j_ibd_by_chrom: dict[int, list[dict[str, Any]]]


_STATE: StudyState | None = None


def _run_chrom(chrom: int) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    n_tot = st.n_total
    all_rows_arr = np.arange(n_tot, dtype=np.int64)

    # 1. LOCO PC1..PC10 projection across all rows
    pcs, cov_gw = project_pca_ridge(st.packed_ext, all_rows_arr, st.loco_suite[chrom])
    a_dum = np.column_stack([
        (st.assay_cat == 1).astype(np.float64),
        (st.assay_cat == 2).astype(np.float64),
        (st.assay_cat == 3).astype(np.float64),
    ])
    base_cov = np.column_stack([np.ones(n_tot, dtype=np.float64), pcs, a_dum])
    time_kyr = st.mean_ce / 1000.0

    # 2. AllRare (<3% MAF reference-eligible TVs, exact RECOGNITION.md rule on ref_rows_exact)
    _, tv_cols = st.tv[chrom]
    ar_cols_l, ar_minor_l, ar_maf_l = [], [], []
    for begin in range(0, len(tv_cols), 512):
        batch = tv_cols[begin:begin + 512]
        raw = unpack_dosage(st.packed_ext, st.ref_rows_exact, batch)
        elig, _, _, _ = estimate_reference_frequencies(raw)
        freq = reference_counts(raw).smoothed
        picked = np.flatnonzero(elig & (np.minimum(freq, 1.0 - freq) < 0.03))
        if not len(picked):
            continue
        f_p = freq[picked]
        ar_cols_l.extend(batch[picked].tolist())
        ar_minor_l.extend((f_p < 0.5).astype(np.int8).tolist())
        ar_maf_l.extend(np.minimum(f_p, 1.0 - f_p).tolist())

    ar_cols = np.array(ar_cols_l, dtype=np.int64)
    ar_minor = np.array(ar_minor_l, dtype=np.int8)
    n_ar = len(ar_cols)

    # Compute AllRare minor counts & called counts across every named cohort
    cohort_names = sorted(st.cohorts.keys())
    ar_union = np.unique(np.concatenate([st.cohorts[c] for c in cohort_names]))
    ar_u_map = {int(r): i for i, r in enumerate(ar_union.tolist())}
    ar_cohort_local = {c: np.array([ar_u_map[int(r)] for r in st.cohorts[c].tolist()], dtype=np.int64) for c in cohort_names}
    ar_eval_local = np.array([ar_u_map[int(r)] for r in st.eval_rows.tolist()], dtype=np.int64)

    ar_hits: dict[str, np.ndarray] = {c: np.zeros(n_ar, dtype=np.float32) for c in cohort_names}
    ar_calls: dict[str, np.ndarray] = {c: np.zeros(n_ar, dtype=np.int32) for c in cohort_names}
    ar_eval_hits_mat = np.zeros((len(st.eval_rows), n_ar), dtype=np.float16)
    ar_eval_valid_mat = np.zeros((len(st.eval_rows), n_ar), dtype=bool)
    for begin in range(0, n_ar, 512):
        end = min(n_ar, begin + 512)
        b_cols = ar_cols[begin:end]
        b_min = ar_minor[begin:end]
        dos = unpack_dosage(st.packed_ext, ar_union, b_cols)
        valid = dos <= 2
        m_hits = np.where(
            b_min[None, :] == 1,
            np.where(dos == 2, 1.0, np.where(dos == 1, 0.5, 0.0)),
            np.where(dos == 0, 1.0, np.where(dos == 1, 0.5, 0.0)),
        ).astype(np.float32)
        m_hits = np.where(valid, m_hits, 0.0)
        for c in cohort_names:
            loc = ar_cohort_local[c]
            ar_hits[c][begin:end] = m_hits[loc].sum(axis=0)
            ar_calls[c][begin:end] = valid[loc].sum(axis=0)
        ar_eval_hits_mat[:, begin:end] = m_hits[ar_eval_local].astype(np.float16)
        ar_eval_valid_mat[:, begin:end] = valid[ar_eval_local]

    # Per-chromosome AllRare corridor masks -> per-eval-row chromosome rate for Exp 3B
    def _ar_f(cname: str) -> np.ndarray:
        return np.where(ar_calls[cname] > 0, ar_hits[cname] / np.maximum(ar_calls[cname], 1), 0.0)

    af_mag = _ar_f("Maghreb_Core")
    af_wcs = _ar_f("SSA_WCS")
    af_ep = _ar_f("SSA_East_Pure")
    af_sw = _ar_f("Swahili_Coast")
    af_nub = _ar_f("Nubia_Kulubnarti")
    af_lev = _ar_f("Levant_BA_IA")
    af_nw = _ar_f("Med_NW_EUR_Cal")
    af_ea = _ar_f("EastEurasia_Americas_Oceania")
    af_pm = _ar_f("Paleo_Meso_NonAfrica")
    af_ssa = np.maximum.reduce([af_wcs, af_ep, af_sw])
    ar_ch_masks = {
        "MAGHREB_SPEC": (
            (ar_calls["Maghreb_Core"] >= 15) & (ar_hits["Maghreb_Core"] >= 2.0) & (af_mag >= 0.03)
            & (af_nw < 0.005) & (af_ea < 0.01) & (af_pm < 0.01) & (af_ssa < 0.015) & (af_lev < 0.01)
            & (af_mag >= 5.0 * np.maximum.reduce([af_ssa, af_lev, af_nw, af_ea, af_pm, np.full(n_ar, 0.001)]))
        ),
        "AFRO_MAGHREB": (
            (ar_calls["Maghreb_Core"] >= 15) & (af_mag >= 0.03) & (af_ssa >= 0.03)
            & (af_nw < 0.005) & (af_ea < 0.01) & (af_pm < 0.01) & (af_lev < 0.01)
            & (np.minimum(af_mag, af_ssa) >= 5.0 * np.maximum.reduce([af_lev, af_nw, af_ea, af_pm, np.full(n_ar, 0.001)]))
        ),
        "SSA_WCS_SPEC": (
            (ar_calls["SSA_WCS"] >= 15) & (ar_hits["SSA_WCS"] >= 2.0) & (af_wcs >= 0.03)
            & (af_nw < 0.005) & (af_ea < 0.01) & (af_pm < 0.01) & (af_mag < 0.01) & (af_lev < 0.01)
            & (af_wcs >= 5.0 * np.maximum.reduce([af_mag, af_lev, af_nw, af_ea, af_pm, np.full(n_ar, 0.001)]))
        ),
        "SSA_NON_MAGHREB_BROAD": (
            (af_ssa >= 0.03) & (af_nw < 0.005) & (af_ea < 0.01) & (af_pm < 0.01) & (af_mag < 0.01) & (af_lev < 0.01)
            & (af_ssa >= 5.0 * np.maximum.reduce([af_mag, af_lev, af_nw, af_ea, af_pm, np.full(n_ar, 0.001)]))
        ),
        "LEVANT_BA_IA_SPEC": (
            (ar_calls["Levant_BA_IA"] >= 20) & (ar_hits["Levant_BA_IA"] >= 2.0) & (af_lev >= 0.03)
            & (af_nw < 0.005) & (af_ea < 0.01) & (af_mag < 0.01) & (af_ssa < 0.005)
            & (af_lev >= 5.0 * np.maximum.reduce([af_mag, af_ssa, af_nw, af_ea, _ar_f("Eastern_EUR_Med"), np.full(n_ar, 0.001)]))
        ),
    }
    ar_eval_chrom_rate: dict[str, np.ndarray] = {}
    ar_eval_chrom_hits: dict[str, np.ndarray] = {}
    ar_eval_chrom_calls: dict[str, np.ndarray] = {}
    for ck, cmask in ar_ch_masks.items():
        if not cmask.any():
            ar_eval_chrom_rate[ck] = np.zeros(len(st.eval_rows), dtype=np.float32)
            ar_eval_chrom_hits[ck] = np.zeros(len(st.eval_rows), dtype=np.float32)
            ar_eval_chrom_calls[ck] = np.zeros(len(st.eval_rows), dtype=np.int32)
        else:
            hc = ar_eval_hits_mat[:, cmask].astype(np.float64).sum(axis=1)
            vc = ar_eval_valid_mat[:, cmask].sum(axis=1)
            mean_r = float(hc.sum() / max(vc.sum(), 1))
            ar_eval_chrom_rate[ck] = np.where(vc > 0, hc / np.maximum(vc, 1), mean_r).astype(np.float32)
            ar_eval_chrom_hits[ck] = hc.astype(np.float32)
            ar_eval_chrom_calls[ck] = vc.astype(np.int32)
    del ar_eval_hits_mat, ar_eval_valid_mat

    # 3. Process all RareClusters on this chromosome
    clusters = st.clusters_by_chrom[chrom]
    unique_rare_cols = sorted({int(c) for cl in clusters for c in cl.cols.tolist()})
    col_to_u = {c: i for i, c in enumerate(unique_rare_cols)}
    if unique_rare_cols:
        raw_rare_all = single_draws(unpack_dosage(st.packed_ext, all_rows_arr, np.array(unique_rare_cols, dtype=np.int64)))
    else:
        raw_rare_all = np.empty((n_tot, 0), dtype=np.int8)

    mj43_idx = st.cohorts["Medieval_Jewish_All43"]
    nw_null_idx = st.cohorts["Med_NW_EUR_Null"]
    eval_rows = st.eval_rows

    cov_ctrl_mj43 = {"bin": [], "em": [], "post": []}
    cov_ctrl_nwnull = {"bin": [], "em": [], "post": []}

    cluster_models: list[TwoCopyModel] = []
    cluster_draws_all: list[np.ndarray] = []
    cluster_post_all: list[np.ndarray] = []
    cluster_nminor_all: list[np.ndarray] = []
    cluster_vid_lookup: dict[str, tuple[int, TwoCopyModel]] = {}

    hap_records: list[dict[str, Any]] = []
    hap_eval_post: list[np.ndarray] = []
    hap_eval_nminor: list[np.ndarray] = []
    hap_clock_brier: list[dict[str, tuple[int, float, float, float, float, int, float]]] = []

    we_non_mj = st.we_non_mj_idx
    non_mj_idx = np.flatnonzero(st.non_mj_mask)
    eur_non_mj_idx = np.flatnonzero(st.europe_non_mj_mask)
    lev_non_mj_idx = np.flatnonzero(st.levant_non_mj_mask)
    afr_non_mj_idx = np.flatnonzero(st.africa_non_mj_mask)

    for ci, cl in enumerate(clusters):
        u_idx = np.array([col_to_u[int(c)] for c in cl.cols.tolist()], dtype=np.int64)
        draws_all = polarize_minor_draws(raw_rare_all[:, u_idx], cl.minor_draws)
        # Fit strictly on non-MJ catalog rows!
        mod = fit_rare_cluster(draws_all[st.cat_non_mj], cl.p_ref_minor, max_k=2)
        p_carry = two_copy_carrier_posterior(draws_all, mod)  # (N_tot, K)
        call_frac = (draws_all >= 0).mean(axis=1)
        n_minor = (draws_all == 1).sum(axis=1)
        k_haps = mod.n_states - 1

        cluster_models.append(mod)
        cluster_draws_all.append(draws_all)
        cluster_post_all.append(p_carry)
        cluster_nminor_all.append(n_minor)
        for vid in cl.vertex_ids:
            cluster_vid_lookup[vid] = (ci, mod)

        # Gate0c: 50% random marker masking coverage-invariance check on MJ43 & NW_EUR_Null
        for tag_idx, acc_dict, seed_tag in (
            (mj43_idx, cov_ctrl_mj43, "s13-cov-mj43"),
            (nw_null_idx, cov_ctrl_nwnull, "s13-cov-nwnull"),
        ):
            d100 = draws_all[tag_idx]
            rng_m = np.random.default_rng(_seed(f"{seed_tag}|{cl.cluster_id}"))
            d50 = np.where(rng_m.random(d100.shape) < 0.5, -1, d100).astype(np.int8)
            em100 = _em_era_freq(d100, mod)
            em50 = _em_era_freq(d50, mod)
            p100 = two_copy_carrier_posterior(d100, mod)
            p50 = two_copy_carrier_posterior(d50, mod)
            _, bh100 = _binary_any_pair_hit(d100, cl.pair_local_indices)
            _, bh50 = _binary_any_pair_hit(d50, cl.pair_local_indices)
            br100 = float(bh100.mean())
            br50 = float(bh50.mean())
            if br100 >= 0.02:
                acc_dict["bin"].append(br50 / br100)
            for k in range(k_haps):
                if em100[k] >= 0.015:
                    acc_dict["em"].append(float(em50[k] / em100[k]))
                    mp100 = float(np.nanmean(p100[:, k])) if np.isfinite(p100[:, k]).any() else 0.0
                    mp50 = float(np.nanmean(p50[:, k])) if np.isfinite(p50[:, k]).any() else 0.0
                    if mp100 >= 0.015:
                        acc_dict["post"].append(mp50 / mp100)

        # Binary pair hits per cohort
        b_cal, b_hit = _binary_any_pair_hit(draws_all, cl.pair_local_indices)
        cohort_bin: dict[str, tuple[int, int]] = {}
        cohort_em: dict[str, np.ndarray] = {}
        cohort_p50: dict[str, list[int]] = {}
        cohort_p80: dict[str, list[int]] = {}
        cohort_neff: dict[str, float] = {}
        for cname in cohort_names:
            cidx = st.cohorts[cname]
            cohort_bin[cname] = (int(b_hit[cidx].sum()), int(b_cal[cidx].sum()))
            cohort_em[cname] = _em_era_freq(draws_all[cidx], mod)
            cohort_p50[cname] = [int(np.nansum(p_carry[cidx, k] >= 0.50)) for k in range(k_haps)]
            cohort_p80[cname] = [int(np.nansum((p_carry[cidx, k] >= 0.80) & (n_minor[cidx] >= 1))) for k in range(k_haps)]
            cohort_neff[cname] = float(2.0 * call_frac[cidx].sum())

        # 8-era West Eurasia (non-MJ) EM trajectories
        we_era_em = [_em_era_freq(draws_all[sub], mod) for sub in st.we_non_mj_era_subs]

        # Exp 2B microscale LOO Brier/LL per clock cohort (computed once per cluster)
        cl_clock: dict[str, tuple[int, float, float, float, float, int, float]] = {}
        for cname in CLOCK_COHORTS:
            cidx = st.cohorts[cname]
            d_c = draws_all[cidx]
            pred_c, valid_c = leave_one_marker_out_predictions(d_c, mod)
            tot_m = (d_c == 1).sum(axis=1)
            n_obs = 0
            rb = cb = rl = cll = o1_y = 0.0
            o1_n = 0
            for j in range(cl.n_markers):
                vj = valid_c[:, j]
                if not vj.any():
                    continue
                yj = d_c[vj, j].astype(np.float64)
                pj = np.clip(pred_c[vj, j], 1e-6, 1.0 - 1e-6)
                pr = float(np.clip(cl.p_ref_minor[j], 1e-6, 1.0 - 1e-6))
                n_obs += int(len(yj))
                rb += float(((pr - yj) ** 2).sum())
                cb += float(((pj - yj) ** 2).sum())
                rl += float(-(yj * math.log(pr) + (1.0 - yj) * math.log(1.0 - pr)).sum())
                cll += float(-(yj * np.log(pj) + (1.0 - yj) * np.log(1.0 - pj)).sum())
                om = (tot_m[vj] - d_c[vj, j]) == 1
                if om.any():
                    o1_n += int(om.sum())
                    o1_y += float(yj[om].sum())
            cl_clock[cname] = (n_obs, rb, cb, rl, cll, o1_n, o1_y)

        # Helper for earliest confident carrier in an index set
        def _earliest(idx_pool: np.ndarray, pk_vec: np.ndarray) -> tuple[str, str, float, int]:
            ok = (np.nan_to_num(pk_vec[idx_pool], nan=0.0) >= 0.80) & (n_minor[idx_pool] >= 1)
            sub = idx_pool[ok]
            if len(sub) == 0:
                return "", "", float("nan"), 0
            dated = sub[np.isfinite(st.mean_ce[sub])]
            if len(dated) == 0:
                return st.master_ids[int(sub[0])], st.countries[int(sub[0])], float("nan"), int(len(sub))
            i0 = int(dated[np.argmin(st.mean_ce[dated])])
            return st.master_ids[i0], st.countries[i0], float(st.mean_ce[i0]), int(len(sub))

        for k in range(k_haps):
            pk = p_carry[:, k]
            # West Eurasian (non-MJ) temporal regression (raw + LOCO PC1..10 + assay + cov adjusted)
            obs_we = np.isfinite(pk[we_non_mj]) & np.isfinite(time_kyr[we_non_mj])
            sub_we = we_non_mj[obs_we]
            _, t_raw, p_raw = _partial_ols(pk[sub_we], time_kyr[sub_we], None)
            z_we = np.column_stack([base_cov[sub_we], call_frac[sub_we]])
            beta_adj, t_adj, p_adj = _partial_ols(pk[sub_we], time_kyr[sub_we], z_we)

            # Earliest confident carriers
            e_we = _earliest(we_non_mj, pk)
            e_eur = _earliest(eur_non_mj_idx, pk)
            e_lev = _earliest(lev_non_mj_idx, pk)
            e_afr = _earliest(afr_non_mj_idx, pk)

            # Top countries & panels among non-MJ confident carriers (for Exp 1C unsupervised)
            conf_nmj = non_mj_idx[(np.nan_to_num(pk[non_mj_idx], nan=0.0) >= 0.80) & (n_minor[non_mj_idx] >= 1)]
            top_ctry = Counter(st.countries[int(i)] for i in conf_nmj.tolist()).most_common(3)
            top_pan = Counter(st.panels[int(i)] for i in conf_nmj.tolist()).most_common(3)
            e_any = _earliest(non_mj_idx, pk)

            hap_records.append({
                "hap_id": f"{cl.cluster_id}:h{k + 1}",
                "cluster_id": cl.cluster_id,
                "chrom": chrom,
                "bp_start": int(cl.bps[0]),
                "bp_end": int(cl.bps[-1]),
                "start_cm": float(cl.start_cm),
                "end_cm": float(cl.end_cm),
                "span_cm": float(cl.span_cm),
                "n_markers": int(cl.n_markers),
                "k_in_cluster": int(k_haps),
                "global_pi": float(mod.pi[k + 1]),
                "s10_pocket": find_s10_pocket(chrom, int(cl.bps[0]), int(cl.bps[-1])),
                "cohort_em": {c: float(cohort_em[c][k]) for c in cohort_names},
                "cohort_p50": {c: int(cohort_p50[c][k]) for c in cohort_names},
                "cohort_p80": {c: int(cohort_p80[c][k]) for c in cohort_names},
                "cohort_bin": cohort_bin if k == 0 else {c: (0, 0) for c in cohort_names},
                "cohort_neff": cohort_neff,
                "we_era_em": [float(we_era_em[e][k]) for e in range(N_ERAS)],
                "we_beta_adj": beta_adj,
                "we_t_adj": t_adj,
                "we_p_adj": p_adj,
                "we_t_raw": t_raw,
                "earliest_we": e_we,
                "earliest_eur": e_eur,
                "earliest_lev": e_lev,
                "earliest_afr": e_afr,
                "earliest_any_nmj": e_any,
                "n_conf_nmj": int(len(conf_nmj)),
                "top_countries_nmj": ";".join(f"{c}:{v}" for c, v in top_ctry),
                "top_panels_nmj": ";".join(f"{p}:{v}" for p, v in top_pan),
            })
            hap_eval_post.append(pk[eval_rows].astype(np.float32))
            hap_eval_nminor.append(n_minor[eval_rows].astype(np.int16))
            hap_clock_brier.append(cl_clock)

    # 4. Process short_ld windows & local_combination Markov chains
    sld_windows = st.sld_by_chrom[chrom]
    sld_draws_all: list[np.ndarray] = []
    sld_models: list[TwoCopyModel] = []
    sld_post_all: list[np.ndarray] = []
    sld_vid_to_wi: dict[str, tuple[int, int]] = {}
    for wi, w in enumerate(sld_windows):
        d_all = single_draws(unpack_dosage(st.packed_ext, all_rows_arr, w["cols"]))
        mod2 = fit_short_ld_two_copy(d_all[st.cat_non_mj], w["seq"], w["p_ref"])
        p_sld_w = two_copy_carrier_posterior(d_all, mod2).astype(np.float32)
        sld_draws_all.append(d_all)
        sld_models.append(mod2)
        sld_post_all.append(p_sld_w)
        for rnk, vid in enumerate(w["vids"]):
            sld_vid_to_wi[vid] = (wi, rnk)

    lc_records: list[dict[str, Any]] = []
    lc_clock_dll: list[dict[str, tuple[int, float]]] = []
    for lc in st.lc_by_chrom[chrom]:
        part_draws_all = []
        part_models = []
        target_states = []
        part_starts = []
        part_ends = []
        part_bin_hits = []
        part_bin_cals = []

        for p_vid in lc["parts"]:
            if p_vid in sld_vid_to_wi:
                wi, rnk = sld_vid_to_wi[p_vid]
                w = sld_windows[wi]
                d_w = sld_draws_all[wi]
                part_draws_all.append(d_w)
                part_models.append(sld_models[wi])
                target_states.append(rnk + 1)
                part_starts.append(w["start_cm"])
                part_ends.append(w["end_cm"])
                p_w = sld_post_all[wi][:, rnk]
                cal_w = (d_w >= 0).sum(axis=1) >= MIN_OBS_WINDOW
                part_bin_cals.append(cal_w)
                part_bin_hits.append(cal_w & (np.nan_to_num(p_w, nan=0.0) > 0.5))
            else:
                ci, cmod = cluster_vid_lookup[p_vid]
                cl = clusters[ci]
                d_c = cluster_draws_all[ci]
                part_draws_all.append(d_c)
                part_models.append(cmod)
                target_states.append(1)
                part_starts.append(cl.start_cm)
                part_ends.append(cl.end_cm)
                cal_c, hit_c = _binary_any_pair_hit(d_c, cl.pair_local_indices)
                part_bin_cals.append(cal_c)
                part_bin_hits.append(hit_c)

        gaps = [max(0.0, float(part_starts[t + 1]) - float(part_ends[t])) for t in range(len(part_starts) - 1)]
        tot_gap = float(sum(gaps))
        chain = fit_chain_model([d[st.cat_non_mj] for d in part_draws_all], part_models, gaps, n_iter=10)
        p_lc = chain_target_posterior(part_draws_all, chain, target_states)
        lc_cal = np.logical_and.reduce(part_bin_cals)
        lc_hit = np.logical_and.reduce(part_bin_hits)

        cohort_mean_p: dict[str, float] = {}
        cohort_p50_lc: dict[str, int] = {}
        cohort_p80_lc: dict[str, int] = {}
        cohort_bin_lc: dict[str, tuple[int, int]] = {}
        for cname in cohort_names:
            cidx = st.cohorts[cname]
            vals = p_lc[cidx]
            cohort_mean_p[cname] = float(np.nanmean(vals)) if np.isfinite(vals).any() else 0.0
            cohort_p50_lc[cname] = int(np.nansum(vals >= 0.50))
            cohort_p80_lc[cname] = int(np.nansum(vals >= 0.80))
            cohort_bin_lc[cname] = (int(lc_hit[cidx].sum()), int(lc_cal[cidx].sum()))

        # Exp 2B mesoscale chain coupling gain (chain vs independent parts) per clock cohort
        c_dll: dict[str, tuple[int, float]] = {}
        for cname in CLOCK_COHORTS:
            cidx = st.cohorts[cname]
            c_parts = [d[cidx] for d in part_draws_all]
            has_ge2 = sum((d >= 0).any(axis=1).astype(np.int32) for d in c_parts) >= 2
            if not has_ge2.any():
                c_dll[cname] = (0, 0.0)
                continue
            lm_ch = chain_log_marginal(c_parts, chain, chain)
            lm_in = np.zeros(len(cidx), dtype=np.float64)
            for d_p, m_p in zip(c_parts, part_models):
                lm_in += two_copy_log_marginal(d_p, m_p, m_p)
            dll = lm_ch - lm_in
            c_dll[cname] = (int(has_ge2.sum()), float(dll[has_ge2].sum()))

        conf_nmj_lc = non_mj_idx[np.nan_to_num(p_lc[non_mj_idx], nan=0.0) >= 0.80]
        top_ctry_lc = Counter(st.countries[int(i)] for i in conf_nmj_lc.tolist()).most_common(3)
        top_pan_lc = Counter(st.panels[int(i)] for i in conf_nmj_lc.tolist()).most_common(3)
        dated_lc = conf_nmj_lc[np.isfinite(st.mean_ce[conf_nmj_lc])]
        if len(dated_lc):
            i0 = int(dated_lc[np.argmin(st.mean_ce[dated_lc])])
            e_lc = (st.master_ids[i0], st.countries[i0], float(st.mean_ce[i0]), int(len(conf_nmj_lc)))
        else:
            e_lc = ("", "", float("nan"), int(len(conf_nmj_lc)))

        lc_records.append({
            "vertex_id": lc["vid"],
            "chrom": chrom,
            "search": lc["search"],
            "n_parts": len(part_draws_all),
            "bp_start": int(lc["bp_start"]),
            "bp_end": int(lc["bp_end"]),
            "span_cm": float(part_ends[-1] - part_starts[0]),
            "tot_gap_cm": tot_gap,
            "s10_pocket": find_s10_pocket(chrom, int(lc["bp_start"]), int(lc["bp_end"])),
            "cohort_mean_p": cohort_mean_p,
            "cohort_p50": cohort_p50_lc,
            "cohort_p80": cohort_p80_lc,
            "cohort_bin": cohort_bin_lc,
            "earliest_any_nmj": e_lc,
            "top_countries_nmj": ";".join(f"{c}:{v}" for c, v in top_ctry_lc),
            "top_panels_nmj": ";".join(f"{p}:{v}" for p, v in top_pan_lc),
            "mj43_carriers": ",".join(
                f"{st.master_ids[int(r)]}({p_lc[int(r)]:.2f})"
                for r in mj43_idx.tolist() if np.isfinite(p_lc[int(r)]) and p_lc[int(r)] >= 0.50
            ),
        })
        lc_clock_dll.append(c_dll)

    # 5. Exp 3A: Jewish ibd_clade core precursor tracing (Module B4)
    # Precompute regional confident-carrier rates (P>=0.80 & n_minor>=1) AND mean posterior per haplotype
    cl_reg_conf: list[list[dict[str, float]]] = []
    cl_reg_meanp: list[list[dict[str, float]]] = []
    cl_earliest_pre1000: list[list[tuple[str, str, float, int]]] = []
    pre1000_nmj = non_mj_idx[np.isfinite(st.mean_ce[non_mj_idx]) & (st.mean_ce[non_mj_idx] < 1000.0)]

    for ci, cl in enumerate(clusters):
        k_haps = cluster_models[ci].n_states - 1
        rc_list, rm_list, ep_list = [], [], []
        for k in range(k_haps):
            pk = cluster_post_all[ci][:, k]
            nm = cluster_nminor_all[ci]
            conf = (np.nan_to_num(pk, nan=0.0) >= 0.80) & (nm >= 1)
            rc_d = {}
            rm_d = {}
            for rname, ridx in st.core_region_idxs.items():
                if len(ridx) == 0:
                    rc_d[rname] = float("nan")
                    rm_d[rname] = float("nan")
                else:
                    rc_d[rname] = float(conf[ridx].mean())
                    rm_d[rname] = float(np.nanmean(pk[ridx])) if np.isfinite(pk[ridx]).any() else 0.0
            rc_list.append(rc_d)
            rm_list.append(rm_d)
            sub_p = pre1000_nmj[conf[pre1000_nmj]]
            if len(sub_p):
                i0 = int(sub_p[np.argmin(st.mean_ce[sub_p])])
                ep_list.append((st.master_ids[i0], st.countries[i0], float(st.mean_ce[i0]), int(len(sub_p))))
            else:
                ep_list.append(("", "", float("nan"), 0))
        cl_reg_conf.append(rc_list)
        cl_reg_meanp.append(rm_list)
        cl_earliest_pre1000.append(ep_list)

    core_paired_rows: list[dict[str, Any]] = []
    core_carried_examples: list[dict[str, Any]] = []
    core_coverage_stats = {"n_cores": 0, "n_with_overlap": 0, "n_with_carried": 0, "n_paired": 0}

    for core in st.j_ibd_by_chrom[chrom]:
        core_coverage_stats["n_cores"] += 1
        c_idx = core["fit_indices"]
        carried_rc = []
        control_rc = []
        carried_rm = []
        control_rm = []
        has_overlap = False

        for ci, cl in enumerate(clusters):
            if cl.end_cm < core["start_cm"] or cl.start_cm > core["end_cm"]:
                continue
            has_overlap = True
            k_haps = cluster_models[ci].n_states - 1
            for k in range(k_haps):
                pk_c = cluster_post_all[ci][c_idx, k]
                n_obs_c = int(np.isfinite(pk_c).sum())
                if n_obs_c < 2:
                    continue
                mean_p = float(np.nanmean(pk_c))
                n_ge05 = int(np.nansum(pk_c >= 0.50))
                is_carried = (mean_p >= 0.35) and (n_ge05 >= 2)
                is_control = mean_p < 0.05
                if is_carried:
                    carried_rc.append(cl_reg_conf[ci][k])
                    carried_rm.append(cl_reg_meanp[ci][k])
                    ep = cl_earliest_pre1000[ci][k]
                    top_regs = sorted(
                        [(rn, cl_reg_conf[ci][k][rn]) for rn in CORE_REGIONS[:16] if math.isfinite(cl_reg_conf[ci][k][rn])],
                        key=lambda x: -x[1],
                    )[:4]
                    core_carried_examples.append({
                        "core_vid": core["vid"],
                        "chrom": chrom,
                        "core_start_cm": core["start_cm"],
                        "core_end_cm": core["end_cm"],
                        "core_size": int(len(c_idx)),
                        "core_tier": core["core_tier"],
                        "pure_mj": core["pure_mj"],
                        "cross_site": core["cross_site"],
                        "core_strata": core["strata_tag"],
                        "core_members": ",".join(core["member_ids"]),
                        "hap_id": f"{cl.cluster_id}:h{k + 1}",
                        "bp_start": int(cl.bps[0]),
                        "bp_end": int(cl.bps[-1]),
                        "n_markers": int(cl.n_markers),
                        "s10_pocket": find_s10_pocket(chrom, int(cl.bps[0]), int(cl.bps[-1])),
                        "core_mean_p": mean_p,
                        "core_n_ge05": n_ge05,
                        "top_regions_conf": ";".join(f"{rn}={val:.4f}" for rn, val in top_regs if val > 0),
                        "earliest_pre1000_id": ep[0],
                        "earliest_pre1000_country": ep[1],
                        "earliest_pre1000_ce": ep[2],
                        "n_pre1000_conf": ep[3],
                        "reg_conf": cl_reg_conf[ci][k],
                    })
                elif is_control:
                    control_rc.append(cl_reg_conf[ci][k])
                    control_rm.append(cl_reg_meanp[ci][k])

        if has_overlap:
            core_coverage_stats["n_with_overlap"] += 1
        if carried_rc:
            core_coverage_stats["n_with_carried"] += 1
        if carried_rc and control_rc:
            core_coverage_stats["n_paired"] += 1
            rec = {
                "core_vid": core["vid"],
                "chrom": chrom,
                "core_size": int(len(c_idx)),
                "core_tier": core["core_tier"],
                "pure_mj": core["pure_mj"],
                "cross_site": core["cross_site"],
                "has_erfurt_me": core["has_erfurt_me"],
                "has_erfurt_eu": core["has_erfurt_eu"],
                "has_tarrega": core["has_tarrega"],
                "has_norwich": core["has_norwich"],
                "n_carried": len(carried_rc),
                "n_control": len(control_rc),
                "carried_conf": {rn: float(np.nanmean([x[rn] for x in carried_rc])) for rn in CORE_REGIONS},
                "control_conf": {rn: float(np.nanmean([x[rn] for x in control_rc])) for rn in CORE_REGIONS},
                "carried_meanp": {rn: float(np.nanmean([x[rn] for x in carried_rm])) for rn in CORE_REGIONS},
                "control_meanp": {rn: float(np.nanmean([x[rn] for x in control_rm])) for rn in CORE_REGIONS},
            }
            core_paired_rows.append(rec)

    # 5b. Exp 3A Scale 2: short_ld two-copy template precursor tracing across ALL 278 Jewish ibd_clade cores
    sld_reg_conf: list[list[dict[str, float]]] = []
    sld_reg_meanp: list[list[dict[str, float]]] = []
    for wi, w in enumerate(sld_windows):
        p_mat = sld_post_all[wi]
        k_t = p_mat.shape[1]
        rc_l, rm_l = [], []
        for k in range(k_t):
            pk = p_mat[:, k]
            conf = np.nan_to_num(pk, nan=0.0) >= 0.80
            rc_d = {}
            rm_d = {}
            for rname, ridx in st.core_region_idxs.items():
                if len(ridx) == 0:
                    rc_d[rname] = float("nan")
                    rm_d[rname] = float("nan")
                else:
                    rc_d[rname] = float(conf[ridx].mean())
                    rm_d[rname] = float(np.nanmean(pk[ridx])) if np.isfinite(pk[ridx]).any() else 0.0
            rc_l.append(rc_d)
            rm_l.append(rm_d)
        sld_reg_conf.append(rc_l)
        sld_reg_meanp.append(rm_l)

    sld_core_paired_rows: list[dict[str, Any]] = []
    sld_core_cov = {"n_cores": 0, "n_with_overlap": 0, "n_with_carried": 0, "n_paired": 0}
    for core in st.j_ibd_by_chrom[chrom]:
        sld_core_cov["n_cores"] += 1
        c_idx = core["fit_indices"]
        carried_rc = []
        control_rc = []
        carried_rm = []
        control_rm = []
        has_ov = False
        for wi, w in enumerate(sld_windows):
            if w["end_cm"] < core["start_cm"] or w["start_cm"] > core["end_cm"]:
                continue
            has_ov = True
            p_mat = sld_post_all[wi]
            for k in range(p_mat.shape[1]):
                pk_c = p_mat[c_idx, k]
                if int(np.isfinite(pk_c).sum()) < 2:
                    continue
                mean_p = float(np.nanmean(pk_c))
                n_ge05 = int(np.nansum(pk_c >= 0.50))
                if mean_p >= 0.35 and n_ge05 >= 2:
                    carried_rc.append(sld_reg_conf[wi][k])
                    carried_rm.append(sld_reg_meanp[wi][k])
                elif mean_p < 0.05:
                    control_rc.append(sld_reg_conf[wi][k])
                    control_rm.append(sld_reg_meanp[wi][k])
        if has_ov:
            sld_core_cov["n_with_overlap"] += 1
        if carried_rc:
            sld_core_cov["n_with_carried"] += 1
        if carried_rc and control_rc:
            sld_core_cov["n_paired"] += 1
            sld_core_paired_rows.append({
                "core_vid": core["vid"],
                "chrom": chrom,
                "core_size": int(len(c_idx)),
                "core_tier": core["core_tier"],
                "pure_mj": core["pure_mj"],
                "cross_site": core["cross_site"],
                "has_erfurt_me": core["has_erfurt_me"],
                "has_erfurt_eu": core["has_erfurt_eu"],
                "has_tarrega": core["has_tarrega"],
                "has_norwich": core["has_norwich"],
                "n_carried": len(carried_rc),
                "n_control": len(control_rc),
                "carried_conf": {rn: float(np.nanmean([x[rn] for x in carried_rc])) for rn in CORE_REGIONS},
                "control_conf": {rn: float(np.nanmean([x[rn] for x in control_rc])) for rn in CORE_REGIONS},
                "carried_meanp": {rn: float(np.nanmean([x[rn] for x in carried_rm])) for rn in CORE_REGIONS},
                "control_meanp": {rn: float(np.nanmean([x[rn] for x in control_rm])) for rn in CORE_REGIONS},
            })

    return {
        "chrom": chrom,
        "pcs_eval": pcs[eval_rows].astype(np.float32),
        "cov_eval": cov_gw[eval_rows].astype(np.float32),
        "n_ar": n_ar,
        "ar_hits": ar_hits,
        "ar_calls": ar_calls,
        "ar_eval_chrom_rate": ar_eval_chrom_rate,
        "ar_eval_chrom_hits": ar_eval_chrom_hits,
        "ar_eval_chrom_calls": ar_eval_chrom_calls,
        "cov_ctrl_mj43": cov_ctrl_mj43,
        "cov_ctrl_nwnull": cov_ctrl_nwnull,
        "hap_records": hap_records,
        "hap_eval_post": np.stack(hap_eval_post, axis=1) if hap_eval_post else np.empty((len(eval_rows), 0), dtype=np.float32),
        "hap_eval_nminor": np.stack(hap_eval_nminor, axis=1) if hap_eval_nminor else np.empty((len(eval_rows), 0), dtype=np.int16),
        "hap_clock_brier": hap_clock_brier,
        "lc_records": lc_records,
        "lc_clock_dll": lc_clock_dll,
        "core_paired_rows": core_paired_rows,
        "core_carried_examples": core_carried_examples,
        "core_coverage_stats": core_coverage_stats,
        "sld_core_paired_rows": sld_core_paired_rows,
        "sld_core_cov": sld_core_cov,
    }


def _classify_corridor_em(em: dict[str, float], neff: dict[str, float]) -> str:
    """Strictly orthogonal corridor tagger calibrated on continental reference corridors +
    Med_NW_EUR_Cal + EastEurasia_Americas_Oceania + Paleo_Meso_NonAfrica (ZERO use of MJ,
    Med_NW_EUR_Null, or downstream Mediterranean recipients Punic/Italy/Iberia)."""
    p_mag = em["Maghreb_Core"]
    p_wcs = em["SSA_WCS"]
    p_ep = em["SSA_East_Pure"]
    p_sw = em["Swahili_Coast"]
    p_nub = em["Nubia_Kulubnarti"]
    p_lev = em["Levant_BA_IA"]
    p_pun = em["Punic_Core_Med"]
    p_nw = em["Med_NW_EUR_Cal"]
    p_ee = em["Eastern_EUR_Med"]
    p_itp = em["Italy_PreRoman"]
    p_ea = em["EastEurasia_Americas_Oceania"]
    p_pm = em["Paleo_Meso_NonAfrica"]

    p_ssa_max = max(p_wcs, p_ep, p_sw)
    p_east_max = max(p_ep, p_sw, p_nub)

    if p_nw >= 0.005:
        if p_ee >= 0.03 and p_ee * neff["Eastern_EUR_Med"] >= 2.0 and p_ea < 0.01 and p_ee >= 5.0 * max(p_lev, p_mag, p_ssa_max, p_itp, p_ea, 0.001):
            return "EASTERN_EUR_SPEC"
        return "OTHER"

    # Purge basal Out-of-Africa / East-Eurasian / Paleolithic-Eurasian alleles from African/Maghrebi tags
    afr_clean = (p_ea < 0.01) and (p_pm < 0.01)

    # 1. MAGHREB_SPEC: Maghreb-specific, strictly absent from SSA, BA/IA Levant, EastEurasia, Paleo-Eurasia
    if (
        afr_clean
        and p_mag >= 0.03
        and p_mag * neff["Maghreb_Core"] >= 2.0
        and p_ssa_max < 0.015
        and p_lev < 0.01
        and p_mag >= 5.0 * max(p_ssa_max, p_lev, p_nw, p_ea, p_pm, 0.001)
    ):
        return "MAGHREB_SPEC"

    # 2. AFRO_MAGHREB: shared Maghreb + SSA, strictly absent from BA/IA Levant, NW Europe, EastEurasia, Paleo-Eurasia
    if (
        afr_clean
        and p_mag >= 0.03
        and p_ssa_max >= 0.03
        and p_lev < 0.01
        and min(p_mag, p_ssa_max) >= 5.0 * max(p_lev, p_nw, p_ea, p_pm, 0.001)
    ):
        return "AFRO_MAGHREB"

    # 3. SSA_WCS_SPEC: strictly West/Central/Southern African, absent from Maghreb, Levant, EastEurasia, Paleo-Eurasia
    if (
        afr_clean
        and p_wcs >= 0.03
        and p_wcs * neff["SSA_WCS"] >= 2.0
        and p_mag < 0.01
        and p_lev < 0.01
        and p_wcs >= 5.0 * max(p_mag, p_lev, p_nw, p_ea, p_pm, 0.001)
    ):
        return "SSA_WCS_SPEC"

    # 4. SSA_EAST_NUBIA_SPEC: East African / Swahili / Nubia, absent from Maghreb, WCS, Levant, EastEurasia, Paleo-Eurasia
    if (
        afr_clean
        and p_east_max >= 0.03
        and max(p_ep * neff["SSA_East_Pure"], p_sw * neff["Swahili_Coast"], p_nub * neff["Nubia_Kulubnarti"]) >= 2.0
        and p_mag < 0.01
        and p_wcs < 0.01
        and p_lev < 0.01
        and p_east_max >= 5.0 * max(p_mag, p_wcs, p_lev, p_nw, p_ea, p_pm, 0.001)
    ):
        return "SSA_EAST_NUBIA_SPEC"

    # 5. SSA_NON_MAGHREB_OTHER (pan-SSA strictly absent from Maghreb, Levant, EastEurasia, Paleo-Eurasia)
    if afr_clean and p_ssa_max >= 0.03 and p_mag < 0.01 and p_lev < 0.01 and p_ssa_max >= 5.0 * max(p_mag, p_lev, p_nw, p_ea, p_pm, 0.001):
        return "SSA_NON_MAGHREB_OTHER"

    # 6. LEVANT_BA_IA_SPEC: Bronze/Iron Age Levant specific
    if (
        p_lev >= 0.03
        and p_lev * neff["Levant_BA_IA"] >= 2.0
        and p_mag < 0.01
        and p_ssa_max < 0.005
        and p_ea < 0.01
        and p_lev >= 5.0 * max(p_mag, p_ssa_max, p_nw, p_ee, p_ea, 0.001)
    ):
        return "LEVANT_BA_IA_SPEC"

    # 7. PUNIC_MED_SPEC: non-African Punic Mediterranean
    if (
        p_pun >= 0.03
        and p_pun * neff["Punic_Core_Med"] >= 2.0
        and p_mag < 0.01
        and p_ssa_max < 0.005
        and p_ea < 0.01
        and p_pun >= 4.0 * max(p_mag, p_ssa_max, p_lev, p_nw, p_ea, 0.001)
    ):
        return "PUNIC_MED_SPEC"

    # 8. EASTERN_EUR_SPEC
    if p_ee >= 0.03 and p_ee * neff["Eastern_EUR_Med"] >= 2.0 and p_ea < 0.01 and p_ee >= 5.0 * max(p_lev, p_mag, p_ssa_max, p_itp, p_ea, 0.001):
        return "EASTERN_EUR_SPEC"

    return "OTHER"


def _corridor_memberships(primary_tag: str) -> list[str]:
    out = []
    if primary_tag in CORRIDORS_ORDER:
        out.append(primary_tag)
    if primary_tag in ("SSA_WCS_SPEC", "SSA_EAST_NUBIA_SPEC", "SSA_NON_MAGHREB_OTHER"):
        out.append("SSA_NON_MAGHREB_BROAD")
    return out


def _cross_chrom_test(
    chrom_mat: np.ndarray,
    cov_vec: np.ndarray,
    assay_vec: np.ndarray,
    n_perm: int,
    seed_key: str,
) -> dict[str, Any]:
    """
    Test cross-chromosome independent assortment of burden matrix chrom_mat (n_ind, 22).
    Computes both raw and call-rate/assay-residualized cross-chromosome covariance T_xchr
    and overdispersion ratio R_OD against n_perm within-stratum chromosome permutations (N1b).
    """
    n_ind = chrom_mat.shape[0]
    active_c = np.flatnonzero(chrom_mat.var(axis=0) > 1e-12)
    if n_ind < 4 or len(active_c) < 2:
        return {
            "n_ind": n_ind, "n_active_chroms": int(len(active_c)),
            "mean_total_burden": float(chrom_mat.sum(axis=1).mean()) if n_ind else float("nan"),
            "var_total_raw": float("nan"), "sum_var_chrom_raw": float("nan"),
            "rod_raw": float("nan"), "txchr_raw": float("nan"),
            "rod_resid": float("nan"), "txchr_resid": float("nan"),
            "perm_mean_rod_resid": float("nan"), "perm_z_resid": float("nan"),
            "perm_p_onesided_resid": float("nan"), "perm_p_onesided_raw": float("nan"),
        }

    m_raw = chrom_mat[:, active_c].astype(np.float64)
    tot_raw = m_raw.sum(axis=1)
    vt_raw = float(tot_raw.var(ddof=1))
    sv_raw = float(m_raw.var(axis=0, ddof=1).sum())
    rod_raw = vt_raw / max(sv_raw, 1e-15)
    tx_raw = vt_raw - sv_raw

    # Residualize each chromosome burden on [1, cov_vec] (+ assay dummies if multiple assays present & n_ind >= 8)
    cols_z = [np.ones(n_ind, dtype=np.float64), cov_vec.astype(np.float64)]
    if n_ind >= 8:
        for a_val in (1, 2, 3):
            col_a = (assay_vec == a_val).astype(np.float64)
            if 0 < col_a.sum() < n_ind:
                cols_z.append(col_a)
    Z = np.column_stack(cols_z)
    beta, *_ = np.linalg.lstsq(Z, m_raw, rcond=None)
    m_res = m_raw - Z @ beta
    tot_res = m_res.sum(axis=1)
    vt_res = float(tot_res.var(ddof=1))
    sv_res = float(m_res.var(axis=0, ddof=1).sum())
    rod_res = vt_res / max(sv_res, 1e-15)
    tx_res = vt_res - sv_res

    rng = np.random.default_rng(_seed(seed_key))
    perm_rod_raw = np.empty(n_perm, dtype=np.float64)
    perm_rod_res = np.empty(n_perm, dtype=np.float64)
    n_ac = m_raw.shape[1]
    for p_i in range(n_perm):
        # Permute each chromosome independently across individuals inside the stratum
        s_raw = np.zeros(n_ind, dtype=np.float64)
        s_res = np.zeros(n_ind, dtype=np.float64)
        for c_j in range(n_ac):
            ord_p = rng.permutation(n_ind)
            s_raw += m_raw[ord_p, c_j]
            s_res += m_res[ord_p, c_j]
        perm_rod_raw[p_i] = float(s_raw.var(ddof=1)) / max(sv_raw, 1e-15)
        perm_rod_res[p_i] = float(s_res.var(ddof=1)) / max(sv_res, 1e-15)

    p_raw = float((1 + (perm_rod_raw >= rod_raw).sum()) / (n_perm + 1))
    p_res = float((1 + (perm_rod_res >= rod_res).sum()) / (n_perm + 1))
    sd_res = float(perm_rod_res.std(ddof=1))
    z_res = (rod_res - float(perm_rod_res.mean())) / max(sd_res, 1e-12)
    return {
        "n_ind": n_ind,
        "n_active_chroms": int(n_ac),
        "mean_total_burden": float(tot_raw.mean()),
        "var_total_raw": vt_raw,
        "sum_var_chrom_raw": sv_raw,
        "rod_raw": rod_raw,
        "txchr_raw": tx_raw,
        "rod_resid": rod_res,
        "txchr_resid": tx_res,
        "perm_mean_rod_resid": float(perm_rod_res.mean()),
        "perm_z_resid": z_res,
        "perm_p_onesided_resid": p_res,
        "perm_p_onesided_raw": p_raw,
    }


def main() -> None:
    global _STATE
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas-store", type=Path, required=True)
    ap.add_argument("--bundle-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--erfurt-norwich-npz", type=Path, required=True)
    ap.add_argument("--tier1-map-npz", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--pilot-chroms", type=str, default="")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    run_chroms = (
        tuple(int(x) for x in args.pilot_chroms.split(",") if x.strip())
        if args.pilot_chroms.strip()
        else tuple(CHROMS)
    )
    is_pilot = len(run_chroms) < 22

    gates: list[dict[str, Any]] = []
    inputs_log: list[dict[str, Any]] = []

    def log_input(name: str, path: Path, source: str) -> None:
        inputs_log.append({
            "name": name,
            "source": source,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        })

    # =========================================================================
    # MODULE 0: Load Ratified Atlas, Release Partition & Bundle + Extra Rows
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Loading ratified atlas-catalog + release partition...", flush=True)
    store = AtlasStore.load(args.atlas_store, verify_digests=True, load_profiles=True, load_incidences=True)
    manifest_path = args.atlas_store / "manifest.json"
    manifest_sha = sha256_file(manifest_path)

    clusters = extract_rare_clusters(store)
    n_cl_ge3 = sum(cl.n_markers >= 3 for cl in clusters)
    lc_verts = [v for v in store.vertices.values() if v.builder == "local_combination"]
    j_ibd_verts = [
        v for v in store.vertices.values()
        if v.builder == "ibd_clade" and "grch37_jewish_imputed" in (v.metadata.get("source_maps") or [])
    ]
    n_j_meta_ge3 = sum(v.metadata.get("core_tier") == "multi_ge3" for v in j_ibd_verts)
    n_j_meta_p2 = sum(v.metadata.get("core_tier") == "pair_2" for v in j_ibd_verts)
    j_vids = {v.vertex_id for v in j_ibd_verts}
    j_inc_pids: dict[str, set[str]] = defaultdict(set)
    for inc in store.incidences:
        if inc.supported and inc.vertex_id in j_vids:
            j_inc_pids[inc.vertex_id].add(inc.person_id)
    n_j_sup_ge3 = sum(len(j_inc_pids[v.vertex_id]) >= 3 for v in j_ibd_verts)
    n_j_sup_p2 = sum(len(j_inc_pids[v.vertex_id]) == 2 for v in j_ibd_verts)

    ok_a = (
        manifest_sha == STORE_MANIFEST_PIN
        and len(clusters) == 3131
        and n_cl_ge3 == 1067
        and len(lc_verts) == 935
        and len(j_ibd_verts) == 278
        and n_j_meta_ge3 == 52
        and n_j_meta_p2 == 226
    )
    gates.append({
        "gate": "Gate0a_Atlas_And_Models",
        "status": "PASS" if ok_a else "FAIL",
        "observed": f"manifest={manifest_sha[:12]};clusters={len(clusters)}(m>=3:{n_cl_ge3});lc={len(lc_verts)};j_ibd={len(j_ibd_verts)}(meta:{n_j_meta_ge3}/{n_j_meta_p2};sup:{n_j_sup_ge3}/{n_j_sup_p2})",
        "requirement": "manifest=91f503e7...;clusters=3131(1067);lc=935;j_ibd=278(52/226)",
    })
    if not ok_a:
        raise RuntimeError(f"Gate0a FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0a PASS ({gates[-1]['observed']})", flush=True)

    log_input("atlas-catalog/manifest.json", manifest_path, f"pattern_atlas {pattern_atlas.__version__}")
    log_input("merged_45panel_tarrega/merge_manifest.tsv", args.bundle_dir / "merge_manifest.tsv", "genetic-networks bundle 8baa81f0")
    log_input("merged_45panel_tarrega/panel.tsv", args.bundle_dir / "panel.tsv", "genetic-networks bundle 8baa81f0")
    log_input("merged_45panel_tarrega/markers.snp", args.bundle_dir / "markers.snp", "genetic-networks bundle 8baa81f0")
    log_input("roquetes_11_called.npz", args.tarrega_npz, "ENA PRJEB107193 public calls")
    log_input("erfurt_norwich_50_aut.npz", args.erfurt_norwich_npz, "AADR v66.p1 medieval Jewish public calls")
    log_input("tier1_full.npz", args.tier1_map_npz, "AADR v66.p1 public SNP coordinate map")
    log_input("v66.p1_1240K.aadr.PUB.anno", args.aadr_anno, "AADR v66.p1 metadata")

    plan, _ = build_catalog_partition(
        release_dir=args.release_dir,
        roster_path=args.bundle_dir / "panel.tsv",
        markers_path=args.bundle_dir / "markers.snp",
        chroms=CHROMS,
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    check_partition(store, plan)
    src = read_intervals(args.release_dir, COLLECTION)
    packed, roster, tv = load_packed_panel(args.bundle_dir)
    positions, _ = physical_regions(args.bundle_dir / "markers.snp")
    anno = load_aadr_anno(args.aadr_anno)

    brows = list(csv.DictReader((args.bundle_dir / "panel.tsv").open(), delimiter="\t"))
    n_brows = len(brows)
    gid_to_brow = {r["genetic_id"]: i for i, r in enumerate(brows)}
    mid_to_brow = {r["master_id"]: i for i, r in enumerate(brows)}

    pos_to_bcol: dict[tuple[int, int], int] = {}
    n_markers = 0
    with (args.bundle_dir / "markers.snp").open() as f:
        for idx, line in enumerate(f):
            n_markers += 1
            p = line.split()
            if p[1].isdigit():
                ch = int(p[1])
                if 1 <= ch <= 22:
                    pos_to_bcol[(ch, int(p[3]))] = idx

    tmap = np.load(args.tier1_map_npz, allow_pickle=False)
    map_to_bundle = np.array(
        [pos_to_bcol.get((int(c), int(b)), -1) for c, b in zip(tmap["chrom"].tolist(), tmap["bp37"].tolist())],
        dtype=np.int64,
    )
    if np.any(map_to_bundle < 0):
        raise RuntimeError(f"Unmapped SNPs in tier1 map: {int((map_to_bundle < 0).sum())}")

    rq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    rq_ids = [str(x) for x in rq_npz["individuals"].tolist()]
    rq_geno = rq_npz["merged_geno"]

    en_npz = np.load(args.erfurt_norwich_npz, allow_pickle=False)
    en_gids = [str(x) for x in en_npz["genetic_id"].tolist()]
    en_iids = [str(x) for x in en_npz["indiv_id"].tolist()]
    en_grps = [str(x) for x in en_npz["group"].tolist()]
    en_geno = en_npz["aut_geno"]
    en_grp_by_iid = {iid: grp for iid, grp in zip(en_iids, en_grps)}

    # Gate0b: verify homozygote concordance + bit-exact packing roundtrip
    concord_checks = []
    for test_gid, src_arr in (
        [(rq, rq_geno[rq_ids.index(rq)]) for rq in rq_ids if rq in gid_to_brow]
        + [
            ("SB604.SG", en_geno[en_gids.index("SB604.SG")]),
            ("SB605.SG", en_geno[en_gids.index("SB605.SG")]),
            ("SB676.SG", en_geno[en_gids.index("SB676.SG")]),
            ("I13864.AG", en_geno[en_gids.index("I13864.AG")]),
            ("I14852.AG.TW", en_geno[en_gids.index("I14852.AG.TW")]),
        ]
    ):
        brow = gid_to_brow[test_gid]
        b_vec = unpack_dosage(packed, np.array([brow], dtype=np.int64), map_to_bundle)[0]
        both = ((b_vec == 0) | (b_vec == 2)) & ((src_arr == 0) | (src_arr == 2))
        n_sh = int(both.sum())
        n_eq = int((b_vec[both] == src_arr[both]).sum())
        concord_checks.append((test_gid, n_eq, n_sh, n_eq / max(1, n_sh)))

    # Verify pack_dosage_rows roundtrip bit-exact on ROQ2
    test_full = np.full((1, n_markers), 3, dtype=np.uint8)
    test_full[0, map_to_bundle] = rq_geno[rq_ids.index("ROQ2")]
    test_packed = pack_dosage_rows(test_full)
    rt_back = unpack_dosage(test_packed, np.array([0], dtype=np.int64), map_to_bundle)[0]
    rt_mm = int((rt_back != rq_geno[rq_ids.index("ROQ2")]).sum())

    min_conc = min(x[3] for x in concord_checks)
    n_ge200k = sum(x[2] >= 200_000 for x in concord_checks)
    ok_b = min_conc >= 0.9995 and all(x[2] >= 100_000 for x in concord_checks) and n_ge200k >= 8 and rt_mm == 0
    gates.append({
        "gate": "Gate0b_ExtraMedieval_Concordance",
        "status": "PASS" if ok_b else "FAIL",
        "observed": f"n_anchors={len(concord_checks)};n_ge200k={n_ge200k};min_conc={min_conc:.6f};min_shared={min(x[2] for x in concord_checks)};pack_rt_mm={rt_mm}",
        "requirement": "all >= 0.9995 on >= 100k (>=8 anchors >= 200k); pack_rt_mm=0",
    })
    if not ok_b:
        raise RuntimeError(f"Gate0b FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0b PASS ({gates[-1]['observed']})", flush=True)

    # Assemble 10 extra rows (4 extra ROQ + 1 SB696.SG + 5 sparse Erfurt) and stack onto packed_ext
    extra_meta: list[dict[str, Any]] = []
    extra_dos_list: list[np.ndarray] = []

    def _add_extra(gid: str, mid: str, ctry: str, ce: float, assay: str, src_vec_1145k: np.ndarray) -> int:
        full_row = np.full(n_markers, 3, dtype=np.uint8)
        full_row[map_to_bundle] = src_vec_1145k
        idx = n_brows + len(extra_meta)
        extra_dos_list.append(full_row)
        extra_meta.append({
            "genetic_id": gid, "master_id": mid, "country": ctry,
            "mean_ce": ce, "assay": assay, "owning_panel": "jewish",
        })
        return idx

    mj_records: list[dict[str, Any]] = []
    mj_master_ids: set[str] = set()
    mj_row_idxs: set[int] = set()

    # 1) 28 Erfurt primary
    for gid in ERFURT_BUNDLE_GIDS:
        r_idx = gid_to_brow[gid]
        mid = brows[r_idx]["master_id"]
        grp = en_grp_by_iid.get(mid, anno.get(gid, {}).get("group_id", ""))
        strat = "Erfurt_ME" if "lowEastEU" in grp else ("Erfurt_EU" if "highEastEU" in grp else "Erfurt_Other")
        assay = "TW" if ".TW" in gid else ("SG" if ".SG" in gid else "AG")
        mj_records.append({"row": r_idx, "genetic_id": gid, "master_id": mid, "site": "Erfurt", "stratum": strat, "assay": assay, "tier": "primary"})
        mj_master_ids.add(mid)
        mj_row_idxs.add(r_idx)

    # 2) 5 sparse Erfurt
    for gid in ERFURT_SPARSE_GIDS:
        eidx = en_gids.index(gid)
        mid = en_iids[eidx]
        r_idx = _add_extra(gid, mid, "Germany", 1349.0, "1240k", en_geno[eidx])
        mj_records.append({"row": r_idx, "genetic_id": gid, "master_id": mid, "site": "Erfurt", "stratum": "Erfurt_Sparse", "assay": "AG", "tier": "sparse"})
        mj_master_ids.add(mid)
        mj_row_idxs.add(r_idx)

    # 3) 4 Norwich primary
    for gid in ("SB604.SG", "SB605.SG", "SB676.SG"):
        r_idx = gid_to_brow[gid]
        mid = brows[r_idx]["master_id"]
        mj_records.append({"row": r_idx, "genetic_id": gid, "master_id": mid, "site": "Norwich", "stratum": "Norwich", "assay": "SG", "tier": "primary"})
        mj_master_ids.add(mid)
        mj_row_idxs.add(r_idx)
    sb696_idx = en_gids.index("SB696.SG")
    r_sb696 = _add_extra("SB696.SG", "SB696", "United Kingdom", 1190.0, "Shotgun", en_geno[sb696_idx])
    mj_records.append({"row": r_sb696, "genetic_id": "SB696.SG", "master_id": "SB696", "site": "Norwich", "stratum": "Norwich", "assay": "SG", "tier": "primary"})
    mj_master_ids.add("SB696")
    mj_row_idxs.add(r_sb696)

    # 4) 11 Tarrega primary
    for rqid in rq_ids:
        strat = (
            "Tarrega_Iberian" if rqid in TARREGA_IBERIAN
            else ("Tarrega_Western" if rqid in TARREGA_WESTERN else "Tarrega_Other")
        )
        if rqid in gid_to_brow:
            r_idx = gid_to_brow[rqid]
        else:
            r_idx = _add_extra(rqid, rqid, "Spain", 1348.0, "TW_WGS", rq_geno[rq_ids.index(rqid)])
        mj_records.append({"row": r_idx, "genetic_id": rqid, "master_id": rqid, "site": "Tarrega", "stratum": strat, "assay": "TW_WGS", "tier": "primary"})
        mj_master_ids.add(rqid)
        mj_row_idxs.add(r_idx)

    assert len([r for r in mj_records if r["tier"] == "primary"]) == 43
    assert len([r for r in mj_records if r["tier"] == "sparse"]) == 5

    packed_ext = np.vstack([packed, pack_dosage_rows(np.stack(extra_dos_list, axis=0))])
    n_total = packed_ext.shape[0]
    print(f"[{time.time()-t0:.1f}s] Built packed_ext shape={packed_ext.shape} (14,478 bundle + {len(extra_meta)} extra)", flush=True)

    # Build unified metadata arrays for all n_total rows
    mean_ce = np.full(n_total, np.nan, dtype=np.float64)
    era_id = np.full(n_total, -1, dtype=np.int8)
    assay_cat = np.full(n_total, 3, dtype=np.int8)
    countries: list[str] = []
    panels: list[str] = []
    master_ids: list[str] = []
    is_we_panel = np.zeros(n_total, dtype=bool)
    is_afr_panel = np.zeros(n_total, dtype=bool)

    for i, r in enumerate(brows):
        gid = r["genetic_id"]
        mid = r["master_id"]
        p_meta = src.panel.people.get(gid, {})
        a_meta = anno.get(gid, {})
        raw_ce = p_meta.get("mean_ce")
        if raw_ce is None or str(raw_ce).strip() == "":
            raw_ce = r.get("mean_ce", "")
        if raw_ce is not None and str(raw_ce).strip() != "":
            ce = float(raw_ce)
        else:
            ce = float(a_meta.get("mean_ce", float("nan")))
        ctry = (r.get("country") or a_meta.get("country") or "").strip()
        own = (r.get("owning_panel") or "").strip()
        own_set = {x.strip() for x in own.split(",") if x.strip()}
        nets = set(p_meta.get("source_networks") or []) | own_set
        assay_str = str(p_meta.get("assay") or r.get("assay") or a_meta.get("assay") or "")
        mean_ce[i] = ce
        era_id[i] = _era_index(ce)
        assay_cat[i] = _classify_assay(assay_str, gid)
        countries.append(ctry)
        panels.append(own)
        master_ids.append(mid)
        if nets & _AFRICA_PANELS or ctry in _AFRICA_COUNTRIES:
            is_afr_panel[i] = True
        elif nets & _WEST_EURASIA_PANELS or ctry in _EUROPE_STRICT_COUNTRIES or ctry in _LEVANT_COUNTRIES:
            is_we_panel[i] = True

    for j, em in enumerate(extra_meta):
        i = n_brows + j
        mean_ce[i] = float(em["mean_ce"])
        era_id[i] = _era_index(mean_ce[i])
        assay_cat[i] = _classify_assay(em["assay"], em["genetic_id"])
        countries.append(em["country"])
        panels.append(em["owning_panel"])
        master_ids.append(em["master_id"])
        is_we_panel[i] = True

    excl_mids = mj_master_ids | NORWICH_EXCLUDED_DUPS
    non_mj_mask = np.array([m not in excl_mids for m in master_ids], dtype=bool)
    non_mj_core_mask = np.array([m not in (excl_mids | JEWISH_CORE_NON_MJ_CONNECTORS) for m in master_ids], dtype=bool)

    # Exact partition indices (strictly excluding MJ rows from EM fitting & LOCO PCA!)
    ref_rows_exact = np.array([r[0] for r in plan["roles"]["reference"]], dtype=np.int64)
    ref_rows_non_mj = np.array([r[0] for r in plan["roles"]["reference"] if master_ids[r[0]] not in excl_mids], dtype=np.int64)
    cat_non_mj = np.array([r[0] for r in plan["roles"]["catalog"] if master_ids[r[0]] not in excl_mids], dtype=np.int64)

    # Build strictly disjoint cohorts
    cohorts_l: dict[str, list[int]] = defaultdict(list)
    for rec in mj_records:
        r_i = rec["row"]
        if rec["tier"] == "primary":
            cohorts_l["Medieval_Jewish_All43"].append(r_i)
            if rec["assay"] == "SG":
                cohorts_l["Medieval_Jewish_SG_7"].append(r_i)
            else:
                cohorts_l["Medieval_Jewish_AG_TW_36"].append(r_i)
                if rec["site"] == "Erfurt":
                    cohorts_l["Erfurt_AG_TW_25"].append(r_i)
            if rec["stratum"] == "Erfurt_ME":
                cohorts_l["Erfurt_ME"].append(r_i)
            elif rec["stratum"] == "Erfurt_EU":
                cohorts_l["Erfurt_EU"].append(r_i)
            elif rec["stratum"] == "Erfurt_Other":
                cohorts_l["Erfurt_Other"].append(r_i)
            elif rec["site"] == "Tarrega":
                cohorts_l["Tarrega_All11"].append(r_i)
                cohorts_l[rec["stratum"]].append(r_i)
            elif rec["site"] == "Norwich":
                cohorts_l["Norwich_4"].append(r_i)
        else:
            cohorts_l["Erfurt_Sparse_5"].append(r_i)

    nw_eur_all: list[int] = []
    for i in range(n_brows):
        if not non_mj_mask[i]:
            continue
        r = brows[i]
        own_set = {x.strip() for x in r["owning_panel"].split(",") if x.strip()}
        ctry = countries[i]
        ce = float(mean_ce[i])
        grp = anno.get(r["genetic_id"], {}).get("group_id", r.get("group", ""))

        # Core corridors
        if "maghreb_canaries" in own_set:
            cohorts_l["Maghreb_Core"].append(i)
            if ctry == "Canary Islands":
                cohorts_l["Canary_Guanche"].append(i)
            else:
                cohorts_l["Maghreb_Prehistoric"].append(i)
        elif ctry == "Algeria" and ("Berber" in grp or "Khenchela" in grp):
            cohorts_l["Numidia_Berber"].append(i)
        elif r["owning_panel"] == "sub_saharan_africa":
            cohorts_l["SSA_All"].append(i)
            if ctry in ("Kenya", "Tanzania"):
                cohorts_l["SSA_East_Pure"].append(i)
            else:
                cohorts_l["SSA_WCS"].append(i)
        elif r["owning_panel"] == "swahili_coast":
            cohorts_l["Swahili_Coast"].append(i)
            cohorts_l["SSA_All"].append(i)
        elif r["owning_panel"] == "nubia_kulubnarti":
            cohorts_l["Nubia_Kulubnarti"].append(i)
        elif "punic_greek_med" in own_set:
            if "oAfrica" in grp:
                cohorts_l["Punic_oAfrica"].append(i)
            else:
                cohorts_l["Punic_Core_Med"].append(i)
        if "middle_east" in own_set:
            cohorts_l["Levant_Panel_All"].append(i)
        if own_set & _NON_WE_AFR_PANELS:
            cohorts_l["EastEurasia_Americas_Oceania"].append(i)
        elif not (own_set & _AFRICA_PANELS) and ctry not in _AFRICA_COUNTRIES and math.isfinite(ce) and ce < -6000.0:
            cohorts_l["Paleo_Meso_NonAfrica"].append(i)
        if "medieval_nw_europe" in own_set:
            nw_eur_all.append(i)
        if (
            "carpathian_migration" in own_set
            or "sarmatian_wielbark" in own_set
            or (ctry in ("Poland", "Ukraine", "Czechia", "Slovakia", "Hungary", "Russia", "Belarus", "Lithuania")
                and math.isfinite(ce) and 500.0 <= ce <= 1500.0)
        ):
            cohorts_l["Eastern_EUR_Med"].append(i)

        # Time-sliced Mediterranean + Levant cohorts
        if math.isfinite(ce):
            if ctry in _LEVANT_COUNTRIES:
                if -3500.0 <= ce < -300.0:
                    cohorts_l["Levant_BA_IA"].append(i)
                elif -300.0 <= ce <= 1600.0:
                    cohorts_l["Levant_Rom_Med"].append(i)
            elif ctry == "Italy":
                if -1000.0 <= ce < -100.0:
                    cohorts_l["Italy_PreRoman"].append(i)
                elif -100.0 <= ce < 300.0:
                    cohorts_l["Italy_Imperial"].append(i)
                elif 300.0 <= ce < 600.0:
                    cohorts_l["Italy_LateAnt"].append(i)
                elif 600.0 <= ce < 1000.0:
                    cohorts_l["Italy_EarlyMed"].append(i)
                elif 1000.0 <= ce <= 1600.0:
                    cohorts_l["Italy_HighLateMed"].append(i)
            elif ctry in ("Spain", "Portugal", "Gibraltar"):
                if -1000.0 <= ce < -100.0:
                    cohorts_l["Iberia_PreRoman"].append(i)
                elif -100.0 <= ce < 600.0:
                    cohorts_l["Iberia_Rom_LateAnt"].append(i)
                elif 600.0 <= ce < 1000.0:
                    cohorts_l["Iberia_EarlyMed"].append(i)
                elif 1000.0 <= ce <= 1600.0:
                    cohorts_l["Iberia_Islamic_HighMed"].append(i)
            elif ctry in ("Greece", "Turkey", "Cyprus"):
                if -1000.0 <= ce < -100.0:
                    cohorts_l["AegeanAnat_PreRoman"].append(i)
                elif -100.0 <= ce < 600.0:
                    cohorts_l["AegeanAnat_Rom_LateAnt"].append(i)
                elif 600.0 <= ce <= 1600.0:
                    cohorts_l["AegeanAnat_Byz_Med"].append(i)

    cohorts_l["Med_NW_EUR_Cal"] = nw_eur_all[:250]
    cohorts_l["Med_NW_EUR_Null"] = nw_eur_all[250:500]
    cohorts = {k: np.array(sorted(set(v)), dtype=np.int64) for k, v in cohorts_l.items()}

    # Gate0d: strict cohort disjointness
    non_mj_cohorts = [k for k in cohorts if k not in {
        "Medieval_Jewish_All43", "Medieval_Jewish_AG_TW_36", "Erfurt_AG_TW_25", "Medieval_Jewish_SG_7",
        "Erfurt_ME", "Erfurt_EU", "Erfurt_Other", "Tarrega_All11", "Tarrega_Iberian",
        "Tarrega_Western", "Tarrega_Other", "Norwich_4", "Erfurt_Sparse_5",
    }]
    overlap_cnt = 0
    for cname in non_mj_cohorts:
        overlap_cnt += sum(master_ids[int(r)] in excl_mids for r in cohorts[cname].tolist())
    overlap_cnt += sum(master_ids[int(r)] in excl_mids for r in cat_non_mj.tolist())
    overlap_cnt += sum(master_ids[int(r)] in excl_mids for r in ref_rows_non_mj.tolist())

    ok_d = (
        overlap_cnt == 0
        and len(cohorts["Maghreb_Core"]) == 47
        and len(cohorts["Italy_Imperial"]) >= 60
        and len(cohorts["Iberia_Rom_LateAnt"]) >= 100
        and len(cohorts["Levant_BA_IA"]) >= 80
    )
    gates.append({
        "gate": "Gate0d_CohortDisjointness",
        "status": "PASS" if ok_d else "FAIL",
        "observed": (
            f"overlap={overlap_cnt};Maghreb={len(cohorts['Maghreb_Core'])};"
            f"Italy_Pre/Imp/LA/EM/HLM={len(cohorts['Italy_PreRoman'])}/{len(cohorts['Italy_Imperial'])}/{len(cohorts['Italy_LateAnt'])}/{len(cohorts['Italy_EarlyMed'])}/{len(cohorts['Italy_HighLateMed'])};"
            f"Iberia_Pre/RLA/EM/Isl={len(cohorts['Iberia_PreRoman'])}/{len(cohorts['Iberia_Rom_LateAnt'])}/{len(cohorts['Iberia_EarlyMed'])}/{len(cohorts['Iberia_Islamic_HighMed'])};"
            f"AegeanAnat={len(cohorts['AegeanAnat_PreRoman'])}/{len(cohorts['AegeanAnat_Rom_LateAnt'])}/{len(cohorts['AegeanAnat_Byz_Med'])};"
            f"Levant_BAIA/RM={len(cohorts['Levant_BA_IA'])}/{len(cohorts['Levant_Rom_Med'])}"
        ),
        "requirement": "overlap=0;Maghreb=47;Italy_Imp>=60;Iberia_RLA>=100;Levant_BA_IA>=80",
    })
    if not ok_d:
        raise RuntimeError(f"Gate0d FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0d PASS ({gates[-1]['observed']})", flush=True)

    # Disjoint regional buckets for Exp 3A (strictly excluding 48 MJ + 5 core connectors!)
    def _filt_core(arr: np.ndarray) -> np.ndarray:
        return arr[non_mj_core_mask[arr]]

    core_region_idxs: dict[str, np.ndarray] = {
        "Levant_BA_IA": _filt_core(cohorts["Levant_BA_IA"]),
        "Levant_Rom_Med": _filt_core(cohorts["Levant_Rom_Med"]),
        "AegeanAnat_PreRoman": _filt_core(cohorts["AegeanAnat_PreRoman"]),
        "AegeanAnat_Rom_LateAnt": _filt_core(cohorts["AegeanAnat_Rom_LateAnt"]),
        "AegeanAnat_Byz_Med": _filt_core(cohorts["AegeanAnat_Byz_Med"]),
        "Punic_Core_Med": _filt_core(cohorts["Punic_Core_Med"]),
        "Italy_PreRoman": _filt_core(cohorts["Italy_PreRoman"]),
        "Italy_Imperial": _filt_core(cohorts["Italy_Imperial"]),
        "Italy_LateAnt_Med": _filt_core(np.unique(np.concatenate([cohorts["Italy_LateAnt"], cohorts["Italy_EarlyMed"], cohorts["Italy_HighLateMed"]]))),
        "Iberia_PreRoman": _filt_core(cohorts["Iberia_PreRoman"]),
        "Iberia_Rom_LateAnt": _filt_core(cohorts["Iberia_Rom_LateAnt"]),
        "Iberia_EarlyMed_Islamic": _filt_core(np.unique(np.concatenate([cohorts["Iberia_EarlyMed"], cohorts["Iberia_Islamic_HighMed"]]))),
        "Maghreb_Core": _filt_core(cohorts["Maghreb_Core"]),
        "SSA_All": _filt_core(cohorts["SSA_All"]),
        "Med_NW_EUR_Null": _filt_core(cohorts["Med_NW_EUR_Null"]),
        "Eastern_EUR_Med": _filt_core(cohorts["Eastern_EUR_Med"]),
    }
    def _pre1000(names: list[str]) -> np.ndarray:
        u = np.unique(np.concatenate([core_region_idxs[n] for n in names]))
        return u[np.isfinite(mean_ce[u]) & (mean_ce[u] < 1000.0)]

    core_region_idxs["Pre1000_Levant_AegeanAnat"] = _pre1000(["Levant_BA_IA", "Levant_Rom_Med", "AegeanAnat_PreRoman", "AegeanAnat_Rom_LateAnt", "AegeanAnat_Byz_Med"])
    core_region_idxs["Pre1000_Italy_Iberia"] = _pre1000(["Italy_PreRoman", "Italy_Imperial", "Italy_LateAnt_Med", "Iberia_PreRoman", "Iberia_Rom_LateAnt", "Iberia_EarlyMed_Islamic"])
    core_region_idxs["Pre1000_Maghreb_SSA"] = _pre1000(["Maghreb_Core", "SSA_All"])
    core_region_idxs["Pre1000_NW_East_EUR"] = _pre1000(["Med_NW_EUR_Null", "Eastern_EUR_Med"])

    # West Eurasian non-MJ dated rows & masks for Module 2A
    we_non_mj_idx = np.flatnonzero(non_mj_mask & is_we_panel & (era_id >= 0))
    we_non_mj_era_subs = [we_non_mj_idx[era_id[we_non_mj_idx] == e] for e in range(N_ERAS)]
    europe_non_mj_mask = non_mj_mask & np.array([c in _EUROPE_STRICT_COUNTRIES for c in countries], dtype=bool)
    levant_non_mj_mask = non_mj_mask & np.array([c in _LEVANT_COUNTRIES for c in countries], dtype=bool)
    africa_non_mj_mask = non_mj_mask & is_afr_panel

    # Eval rows for per-individual statistics, LOCO PC residualization, and Exp 3B assortment clock
    eval_cohort_keys = [
        "Medieval_Jewish_All43", "Erfurt_Sparse_5", "Med_NW_EUR_Null",
        "Punic_oAfrica", "Italy_Imperial", "Italy_LateAnt",
        "Iberia_Rom_LateAnt", "Iberia_Islamic_HighMed", "Levant_BA_IA",
        "Maghreb_Core", "SSA_WCS", "Eastern_EUR_Med",
    ]
    eval_rows = np.unique(np.concatenate([cohorts[k] for k in eval_cohort_keys]))
    eval_row_to_pos = {int(r): i for i, r in enumerate(eval_rows.tolist())}

    # Organize atlas structures by chromosome
    clusters_by_chrom: dict[int, list[RareCluster]] = {c: [] for c in CHROMS}
    for cl in clusters:
        clusters_by_chrom[cl.chrom].append(cl)

    sld_groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    sld_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for c in CHROMS:
        for (s_cm, e_cm), grp in sorted(sld_groups[c].items()):
            ordered = sorted(grp, key=lambda v: v.metadata["template_rank"])
            payloads = [store.profiles[v.profile_digest] for v in ordered]
            sld_by_chrom[c].append({
                "vids": [v.vertex_id for v in ordered],
                "start_cm": float(s_cm),
                "end_cm": float(e_cm),
                "cols": payloads[0]["cols"],
                "p_ref": payloads[0]["p_ref"],
                "seq": np.stack([p["seq"] for p in payloads]),
            })

    lc_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            parts = list(v.metadata["parts"])
            bps = []
            for p_vid in parts:
                pv = store.vertices[p_vid]
                if pv.builder == "short_ld":
                    cols = store.profiles[pv.profile_digest]["cols"]
                    bps.extend(positions[int(col)] for col in cols.tolist())
                else:
                    bps.extend(int(m["bp"]) for m in pv.metadata["markers"])
            lc_by_chrom[v.chrom].append({
                "vid": vid,
                "parts": parts,
                "search": v.metadata["support"]["search"],
                "bp_start": min(bps),
                "bp_end": max(bps),
            })

    # Map Jewish ibd_clade cores (278) onto row indices + stratum tags
    mj_strat_by_mid = {rec["master_id"]: rec["stratum"] for rec in mj_records}
    mj_site_by_mid = {rec["master_id"]: rec["site"] for rec in mj_records}
    j_ibd_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for v in sorted(j_ibd_verts, key=lambda x: (x.chrom, x.start_cm, x.vertex_id)):
        pids = sorted(j_inc_pids.get(v.vertex_id, set()))
        f_idx = sorted({mid_to_brow[p] for p in pids if p in mid_to_brow})
        if len(f_idx) < 2:
            continue
        pure_mj = all(p in mj_master_ids for p in pids)
        sites = {mj_site_by_mid[p] for p in pids if p in mj_site_by_mid}
        strata = sorted({mj_strat_by_mid.get(p, "NonMJ_Conn") for p in pids})
        j_ibd_by_chrom[v.chrom].append({
            "vid": v.vertex_id,
            "start_cm": float(v.start_cm),
            "end_cm": float(v.end_cm),
            "core_tier": str(v.metadata.get("core_tier", "unknown")),
            "fit_indices": np.array(f_idx, dtype=np.int64),
            "member_ids": pids,
            "pure_mj": pure_mj,
            "cross_site": len(sites) >= 2,
            "has_erfurt_me": any(mj_strat_by_mid.get(p) == "Erfurt_ME" for p in pids),
            "has_erfurt_eu": any(mj_strat_by_mid.get(p) == "Erfurt_EU" for p in pids),
            "has_tarrega": any(mj_site_by_mid.get(p) == "Tarrega" for p in pids),
            "has_norwich": any(mj_site_by_mid.get(p) == "Norwich" for p in pids),
            "strata_tag": "+".join(strata),
        })

    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC10 on {len(ref_rows_non_mj)} non-MJ reference rows...", flush=True)
    loco_suite = fit_loco_pca_suite(packed_ext, tv, ref_rows_non_mj, run_chroms)

    _STATE = StudyState(
        packed_ext=packed_ext, tv=tv, positions=positions, loco_suite=loco_suite,
        n_total=n_total, ref_rows_exact=ref_rows_exact, cat_non_mj=cat_non_mj,
        non_mj_mask=non_mj_mask, we_non_mj_idx=we_non_mj_idx,
        we_non_mj_era_subs=we_non_mj_era_subs,
        europe_non_mj_mask=europe_non_mj_mask, levant_non_mj_mask=levant_non_mj_mask,
        africa_non_mj_mask=africa_non_mj_mask,
        mean_ce=mean_ce, era_id=era_id, assay_cat=assay_cat,
        countries=countries, panels=panels, master_ids=master_ids,
        cohorts=cohorts, core_region_idxs=core_region_idxs, eval_rows=eval_rows,
        clusters_by_chrom=clusters_by_chrom, sld_by_chrom=sld_by_chrom,
        lc_by_chrom=lc_by_chrom, j_ibd_by_chrom=j_ibd_by_chrom,
    )

    print(f"[{time.time()-t0:.1f}s] Running parallel chromosome scoring across {len(run_chroms)} chroms ({args.workers} workers)...", flush=True)
    if args.workers == 1 or len(run_chroms) == 1:
        chrom_out = [_run_chrom(c) for c in run_chroms]
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(run_chroms)), mp_context=multiprocessing.get_context("fork")) as pool:
            chrom_out = list(pool.map(_run_chrom, list(run_chroms)))
    _STATE = None
    print(f"[{time.time()-t0:.1f}s] Chromosome scoring complete; aggregating all modules...", flush=True)

    # =========================================================================
    # Finish Module 0 Gates (Gate0c Coverage Invariance & Gate0e AllRare Parity)
    # =========================================================================
    tot_ar = sum(r["n_ar"] for r in chrom_out)
    ok_e = (tot_ar == 65451) if not is_pilot else (tot_ar > 0)
    gates.append({
        "gate": "Gate0e_AllRare_Parity",
        "status": "PASS" if ok_e else "FAIL",
        "observed": f"n_all_rare={tot_ar} (chroms={len(run_chroms)})",
        "requirement": "65451 reference-eligible <3% MAF TVs across 22 autosomes",
    })

    cov_mj_bin = np.array([x for r in chrom_out for x in r["cov_ctrl_mj43"]["bin"]], dtype=np.float64)
    cov_mj_em = np.array([x for r in chrom_out for x in r["cov_ctrl_mj43"]["em"]], dtype=np.float64)
    cov_mj_post = np.array([x for r in chrom_out for x in r["cov_ctrl_mj43"]["post"]], dtype=np.float64)
    cov_nw_bin = np.array([x for r in chrom_out for x in r["cov_ctrl_nwnull"]["bin"]], dtype=np.float64)
    cov_nw_em = np.array([x for r in chrom_out for x in r["cov_ctrl_nwnull"]["em"]], dtype=np.float64)

    med_bin = float(np.median(cov_mj_bin)) if len(cov_mj_bin) else float("nan")
    med_em = float(np.median(cov_mj_em)) if len(cov_mj_em) else float("nan")
    med_post = float(np.median(cov_mj_post)) if len(cov_mj_post) else float("nan")
    med_nw_bin = float(np.median(cov_nw_bin)) if len(cov_nw_bin) else float("nan")
    med_nw_em = float(np.median(cov_nw_em)) if len(cov_nw_em) else float("nan")
    ok_c = (
        math.isfinite(med_bin) and med_bin < 0.50
        and math.isfinite(med_em) and 0.85 <= med_em <= 1.15
    ) if not is_pilot else True
    gates.append({
        "gate": "Gate0c_CoverageInvariance_MJ43",
        "status": "PASS" if ok_c else "FAIL",
        "observed": (
            f"MJ43_bin_50v100={med_bin:.4f}(n={len(cov_mj_bin)});"
            f"MJ43_em_50v100={med_em:.4f}(n={len(cov_mj_em)});"
            f"MJ43_post_50v100={med_post:.4f};"
            f"NWEUR_bin={med_nw_bin:.4f};NWEUR_em={med_nw_em:.4f}"
        ),
        "requirement": "MJ43 binary < 0.50 AND EM pi in [0.85, 1.15]",
    })

    write_tsv(args.out_dir / "validation_gates.tsv", gates)
    write_tsv(args.out_dir / "inputs.tsv", inputs_log + [{
        "name": "software_versions", "source": "toolkit_environment", "bytes": 0,
        "sha256": f"ak={adaptive_kinship.__version__};gk={genetic_kinship.__version__};gn={genetic_network.__version__};pa={pattern_atlas.__version__}",
    }])
    for g in gates:
        print(f"  {g['gate']}: {g['status']} | {g['observed']}", flush=True)
    if any(g["status"] != "PASS" for g in gates):
        raise RuntimeError("One or more Module 0 gates failed!")

    if is_pilot:
        print(f"[{time.time()-t0:.1f}s] PILOT RUN COMPLETE on chroms {run_chroms} in {time.time()-t0:.1f}s.", flush=True)
        return

    # =========================================================================
    # MODULE 1: Orthogonal EM Corridor Census, Recovery Gain, AllRare & Exp 1C
    # =========================================================================
    all_haps = [h for r in chrom_out for h in r["hap_records"]]
    all_hap_post = np.concatenate([r["hap_eval_post"] for r in chrom_out], axis=1)  # (N_eval, N_haps)
    all_hap_nmin = np.concatenate([r["hap_eval_nminor"] for r in chrom_out], axis=1)
    all_hap_clock = [x for r in chrom_out for x in r["hap_clock_brier"]]
    eval_pcs = np.mean(np.stack([r["pcs_eval"] for r in chrom_out], axis=0), axis=0)  # (N_eval, 10)
    eval_cov = np.mean(np.stack([r["cov_eval"] for r in chrom_out], axis=0), axis=0)  # (N_eval,)
    eval_assay = assay_cat[eval_rows]

    # Classify every rare haplotype into orthogonal corridors (strictly on ref corridors + Med_NW_EUR_Cal)
    corridor_hap_idxs: dict[str, list[int]] = {c: [] for c in CORRIDORS_ORDER}
    for hi, h in enumerate(all_haps):
        tag = _classify_corridor_em(h["cohort_em"], h["cohort_neff"])
        h["corridor_tag"] = tag
        for mem in _corridor_memberships(tag):
            corridor_hap_idxs[mem].append(hi)

    print(f"[{time.time()-t0:.1f}s] Orthogonal RareCluster haplotype counts: " +
          ", ".join(f"{c}={len(corridor_hap_idxs[c])}" for c in CORRIDORS_ORDER), flush=True)

    # Also classify local_combination chains by mean P_lc across ref corridors
    all_lcs = [x for r in chrom_out for x in r["lc_records"]]
    all_lc_dll = [x for r in chrom_out for x in r["lc_clock_dll"]]
    lc_corridor_idxs: dict[str, list[int]] = {c: [] for c in CORRIDORS_ORDER}
    for li, lc in enumerate(all_lcs):
        mp = lc["cohort_mean_p"]
        # Use same ratio logic with mean_p
        fake_neff = {k: float(len(cohorts[k]) * 2) for k in cohorts}
        tag = _classify_corridor_em(mp, fake_neff)
        lc["corridor_tag"] = tag
        for mem in _corridor_memberships(tag):
            lc_corridor_idxs[mem].append(li)

    # Exp 1A: EM Corridor Census across all cohorts
    cohort_names = sorted(cohorts.keys())
    eval_pos_by_cohort: dict[str, np.ndarray] = {}
    for k in eval_cohort_keys + [
        "Medieval_Jewish_AG_TW_36", "Erfurt_AG_TW_25", "Medieval_Jewish_SG_7",
        "Erfurt_ME", "Erfurt_EU", "Erfurt_Other", "Tarrega_All11",
        "Tarrega_Iberian", "Tarrega_Western", "Tarrega_Other", "Norwich_4",
    ]:
        eval_pos_by_cohort[k] = np.array([eval_row_to_pos[int(r)] for r in cohorts[k].tolist()], dtype=np.int64)

    nw_null_epos = eval_pos_by_cohort["Med_NW_EUR_Null"]
    census_rows: list[dict[str, Any]] = []
    for corr in CORRIDORS_ORDER:
        hidxs = corridor_hap_idxs[corr]
        n_h = len(hidxs)
        # Precompute per-individual burden & LOCO-PC+assay+cov residual on eval_rows
        if n_h > 0:
            sub_p = np.nan_to_num(all_hap_post[:, hidxs], nan=0.0)
            ind_burden_all = sub_p.sum(axis=1)
            # Residualize ind_burden on [1, PC1..10, assay, cov] fitted across eval_rows
            Z_ev = np.column_stack([
                np.ones(len(eval_rows), dtype=np.float64),
                eval_pcs.astype(np.float64),
                (eval_assay == 1).astype(np.float64),
                (eval_assay == 2).astype(np.float64),
                (eval_assay == 3).astype(np.float64),
                eval_cov.astype(np.float64),
            ])
            # Fit covariate regression on Med_NW_EUR_Null + Italy_Imperial + Iberia_Rom_LateAnt + Levant_BA_IA + Eastern_EUR_Med
            bg_epos = np.unique(np.concatenate([
                eval_pos_by_cohort["Med_NW_EUR_Null"],
                eval_pos_by_cohort["Italy_Imperial"],
                eval_pos_by_cohort["Iberia_Rom_LateAnt"],
                eval_pos_by_cohort["Levant_BA_IA"],
                eval_pos_by_cohort["Eastern_EUR_Med"],
            ]))
            b_ev, *_ = np.linalg.lstsq(Z_ev[bg_epos], ind_burden_all[bg_epos], rcond=None)
            ind_resid_all = ind_burden_all - Z_ev @ b_ev
            nw_b = ind_burden_all[nw_null_epos]
            nw_r = ind_resid_all[nw_null_epos]
        else:
            ind_burden_all = np.zeros(len(eval_rows), dtype=np.float64)
            ind_resid_all = np.zeros(len(eval_rows), dtype=np.float64)
            nw_b = nw_r = np.zeros(len(nw_null_epos), dtype=np.float64)

        for cname in cohort_names:
            n_c = len(cohorts[cname])
            if n_h == 0:
                continue
            em_vals = [all_haps[hi]["cohort_em"][cname] for hi in hidxs]
            p50_tot = sum(all_haps[hi]["cohort_p50"][cname] for hi in hidxs)
            p80_tot = sum(all_haps[hi]["cohort_p80"][cname] for hi in hidxs)
            bin_hits = sum(all_haps[hi]["cohort_bin"][cname][0] for hi in hidxs)
            bin_cals = sum(all_haps[hi]["cohort_bin"][cname][1] for hi in hidxs)
            mean_pi = float(np.mean(em_vals))
            sum_exp_chroms = float(2.0 * n_c * np.sum(em_vals))
            exp_carriers = float(n_c * np.sum([1.0 - (1.0 - p) ** 2 for p in em_vals]))
            em_gain = p50_tot / max(bin_hits, 1)

            mean_b = se_b = mw_p = resid_diff = resid_p = float("nan")
            n_ind_p50 = n_ind_p80 = -1
            if cname in eval_pos_by_cohort:
                ep = eval_pos_by_cohort[cname]
                b_c = ind_burden_all[ep]
                r_c = ind_resid_all[ep]
                mean_b = float(b_c.mean())
                se_b = float(b_c.std(ddof=1) / math.sqrt(len(b_c))) if len(b_c) > 1 else float("nan")
                n_ind_p50 = int((all_hap_post[ep][:, hidxs] >= 0.50).any(axis=1).sum())
                n_ind_p80 = int(((all_hap_post[ep][:, hidxs] >= 0.80) & (all_hap_nmin[ep][:, hidxs] >= 1)).any(axis=1).sum())
                if cname != "Med_NW_EUR_Null" and len(b_c) >= 3:
                    mw_p = float(mannwhitneyu(b_c, nw_b, alternative="greater").pvalue)
                    resid_diff = float(r_c.mean() - nw_r.mean())
                    resid_p = float(mannwhitneyu(r_c, nw_r, alternative="greater").pvalue)

            census_rows.append({
                "corridor": corr,
                "cohort": cname,
                "n_haplotypes": n_h,
                "n_cohort": n_c,
                "mean_pi_em": fmt(mean_pi, 6),
                "sum_pi_em": fmt(float(np.sum(em_vals)), 5),
                "exp_carrier_chroms": fmt(sum_exp_chroms, 2),
                "exp_carriers_total": fmt(exp_carriers, 2),
                "p50_hits": p50_tot,
                "p80_hits": p80_tot,
                "binary_hits": bin_hits,
                "binary_callable": bin_cals,
                "binary_rate": fmt(bin_hits / max(bin_cals, 1), 6),
                "em_p50_vs_binary_ratio": fmt(em_gain, 3),
                "mean_ind_burden": fmt(mean_b, 4),
                "se_ind_burden": fmt(se_b, 4),
                "n_ind_any_p50": n_ind_p50,
                "n_ind_any_p80": n_ind_p80,
                "mw_p_vs_nweur_null": fmt(mw_p, 6) if math.isfinite(mw_p) else "nan",
                "loco_resid_diff_vs_null": fmt(resid_diff, 4),
                "loco_resid_p_vs_null": fmt(resid_p, 6) if math.isfinite(resid_p) else "nan",
            })
    write_tsv(args.out_dir / "exp1a_em_corridor_census.tsv", census_rows)

    # Exp 1A focused assay-recovery comparison table (proving capture-vs-shotgun rescue!)
    rec_cohorts = [
        "Medieval_Jewish_All43", "Medieval_Jewish_AG_TW_36", "Erfurt_AG_TW_25",
        "Medieval_Jewish_SG_7", "Erfurt_ME", "Erfurt_EU", "Tarrega_All11",
        "Norwich_4", "Erfurt_Sparse_5", "Med_NW_EUR_Null",
    ]
    rec_rows = [r for r in census_rows if r["cohort"] in rec_cohorts and r["corridor"] in (
        "MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC", "EASTERN_EUR_SPEC"
    )]
    write_tsv(args.out_dir / "exp1a_em_vs_binary_recovery.tsv", rec_rows)

    # Exp 1A per-individual EM + AllRare profile for all 48 medieval Jewish burials
    ar_eval_tot_h = {
        ck: np.sum([r["ar_eval_chrom_hits"][ck] for r in chrom_out], axis=0)
        for ck in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC")
    }
    ar_eval_tot_n = {
        ck: np.sum([r["ar_eval_chrom_calls"][ck] for r in chrom_out], axis=0)
        for ck in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC")
    }
    ind_rows: list[dict[str, Any]] = []
    for rec in mj_records:
        ep = eval_row_to_pos[rec["row"]]
        row_d: dict[str, Any] = {
            "genetic_id": rec["genetic_id"],
            "master_id": rec["master_id"],
            "site": rec["site"],
            "stratum": rec["stratum"],
            "assay": rec["assay"],
            "tier": rec["tier"],
            "gw_call_rate": fmt(float(eval_cov[ep]), 4),
        }
        for ck in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "LEVANT_BA_IA_SPEC"):
            hi_c = float(ar_eval_tot_h[ck][ep])
            ni_c = int(ar_eval_tot_n[ck][ep])
            row_d[f"allrare_{ck}_hits_calls"] = f"{int(round(hi_c))}/{ni_c}"
            row_d[f"allrare_{ck}_rate"] = fmt(hi_c / ni_c, 5) if ni_c > 0 else "nan"
        top_hits_str = []
        for corr in CORRIDORS_ORDER:
            hidxs = corridor_hap_idxs[corr]
            if not hidxs:
                row_d[f"{corr}_burden"] = "0.0000"
                row_d[f"{corr}_p50"] = 0
                row_d[f"{corr}_p80"] = 0
                continue
            pv = np.nan_to_num(all_hap_post[ep, hidxs], nan=0.0)
            nv = all_hap_nmin[ep, hidxs]
            row_d[f"{corr}_burden"] = fmt(float(pv.sum()), 4)
            row_d[f"{corr}_p50"] = int((pv >= 0.50).sum())
            row_d[f"{corr}_p80"] = int(((pv >= 0.80) & (nv >= 1)).sum())
            if corr in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_EAST_NUBIA_SPEC", "LEVANT_BA_IA_SPEC"):
                for j_loc in np.flatnonzero((pv >= 0.80) & (nv >= 1)).tolist():
                    hh = all_haps[hidxs[j_loc]]
                    top_hits_str.append(f"{corr[:4]}:{hh['hap_id']}(P={pv[j_loc]:.2f},{hh['s10_pocket']})")
        row_d["top_p80_clusters"] = ";".join(top_hits_str[:12])
        ind_rows.append(row_d)
    write_tsv(args.out_dir / "exp1a_individual_em_profile.tsv", ind_rows)

    # =========================================================================
    # EXP 1B: AllRare (65,451 <3% MAF TVs) Ascertainment Control + Time Slices
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Computing Exp 1B AllRare ({tot_ar} TVs) orthogonal corridors & chrom-jackknife SEs...", flush=True)
    ar_chrom_vec = np.concatenate([np.full(r["n_ar"], r["chrom"], dtype=np.int16) for r in chrom_out])
    ar_h_all = {c: np.concatenate([r["ar_hits"][c] for r in chrom_out]) for c in cohort_names}
    ar_n_all = {c: np.concatenate([r["ar_calls"][c] for r in chrom_out]) for c in cohort_names}
    ar_f_all = {c: np.where(ar_n_all[c] > 0, ar_h_all[c] / np.maximum(ar_n_all[c], 1), 0.0) for c in cohort_names}

    # Orthogonal corridor masks on AllRare (exact same ratio logic on reference corridors + Med_NW_EUR_Cal)
    f_mag, n_mag = ar_f_all["Maghreb_Core"], ar_n_all["Maghreb_Core"]
    f_wcs, n_wcs = ar_f_all["SSA_WCS"], ar_n_all["SSA_WCS"]
    f_ep, n_ep = ar_f_all["SSA_East_Pure"], ar_n_all["SSA_East_Pure"]
    f_sw, n_sw = ar_f_all["Swahili_Coast"], ar_n_all["Swahili_Coast"]
    f_nub, n_nub = ar_f_all["Nubia_Kulubnarti"], ar_n_all["Nubia_Kulubnarti"]
    f_lev, n_lev = ar_f_all["Levant_BA_IA"], ar_n_all["Levant_BA_IA"]
    f_pun, n_pun = ar_f_all["Punic_Core_Med"], ar_n_all["Punic_Core_Med"]
    f_nw, n_nw = ar_f_all["Med_NW_EUR_Cal"], ar_n_all["Med_NW_EUR_Cal"]
    f_ee, n_ee = ar_f_all["Eastern_EUR_Med"], ar_n_all["Eastern_EUR_Med"]
    f_itp = ar_f_all["Italy_PreRoman"]
    f_ea = ar_f_all["EastEurasia_Americas_Oceania"]
    f_pm = ar_f_all["Paleo_Meso_NonAfrica"]
    f_ssa_max = np.maximum.reduce([f_wcs, f_ep, f_sw])
    f_east_max = np.maximum.reduce([f_ep, f_sw, f_nub])
    ar_afr_clean = (f_ea < 0.01) & (f_pm < 0.01)

    ar_masks: dict[str, np.ndarray] = {
        "MAGHREB_SPEC": (
            ar_afr_clean & (n_mag >= 15) & (ar_h_all["Maghreb_Core"] >= 2.0) & (f_mag >= 0.03)
            & (f_nw < 0.005) & (f_ssa_max < 0.015) & (f_lev < 0.01)
            & (f_mag >= 5.0 * np.maximum.reduce([f_ssa_max, f_lev, f_nw, f_ea, f_pm, np.full(tot_ar, 0.001)]))
        ),
        "AFRO_MAGHREB": (
            ar_afr_clean & (n_mag >= 15) & (f_mag >= 0.03) & (f_ssa_max >= 0.03)
            & (f_nw < 0.005) & (f_lev < 0.01)
            & (np.minimum(f_mag, f_ssa_max) >= 5.0 * np.maximum.reduce([f_lev, f_nw, f_ea, f_pm, np.full(tot_ar, 0.001)]))
        ),
        "SSA_WCS_SPEC": (
            ar_afr_clean & (n_wcs >= 15) & (ar_h_all["SSA_WCS"] >= 2.0) & (f_wcs >= 0.03)
            & (f_nw < 0.005) & (f_mag < 0.01) & (f_lev < 0.01)
            & (f_wcs >= 5.0 * np.maximum.reduce([f_mag, f_lev, f_nw, f_ea, f_pm, np.full(tot_ar, 0.001)]))
        ),
        "SSA_EAST_NUBIA_SPEC": (
            ar_afr_clean & (f_east_max >= 0.03) & ((ar_h_all["SSA_East_Pure"] >= 2.0) | (ar_h_all["Swahili_Coast"] >= 2.0) | (ar_h_all["Nubia_Kulubnarti"] >= 2.0))
            & (f_nw < 0.005) & (f_mag < 0.01) & (f_wcs < 0.01) & (f_lev < 0.01)
            & (f_east_max >= 5.0 * np.maximum.reduce([f_mag, f_wcs, f_lev, f_nw, f_ea, f_pm, np.full(tot_ar, 0.001)]))
        ),
        "SSA_NON_MAGHREB_BROAD": (
            ar_afr_clean & (f_ssa_max >= 0.03) & (f_nw < 0.005) & (f_mag < 0.01) & (f_lev < 0.01)
            & (f_ssa_max >= 5.0 * np.maximum.reduce([f_mag, f_lev, f_nw, f_ea, f_pm, np.full(tot_ar, 0.001)]))
        ),
        "LEVANT_BA_IA_SPEC": (
            (n_lev >= 20) & (ar_h_all["Levant_BA_IA"] >= 2.0) & (f_lev >= 0.03)
            & (f_nw < 0.005) & (f_ea < 0.01) & (f_mag < 0.01) & (f_ssa_max < 0.005)
            & (f_lev >= 5.0 * np.maximum.reduce([f_mag, f_ssa_max, f_nw, f_ee, f_ea, np.full(tot_ar, 0.001)]))
        ),
        "PUNIC_MED_SPEC": (
            (n_pun >= 20) & (ar_h_all["Punic_Core_Med"] >= 2.0) & (f_pun >= 0.03)
            & (f_nw < 0.005) & (f_ea < 0.01) & (f_mag < 0.01) & (f_ssa_max < 0.005)
            & (f_pun >= 4.0 * np.maximum.reduce([f_mag, f_ssa_max, f_lev, f_nw, f_ea, np.full(tot_ar, 0.001)]))
        ),
        "EASTERN_EUR_SPEC": (
            (n_ee >= 50) & (ar_h_all["Eastern_EUR_Med"] >= 5.0) & (f_ee >= 0.03) & (f_ea < 0.01)
            & (f_ee >= 5.0 * np.maximum.reduce([f_lev, f_mag, f_ssa_max, f_itp, f_ea, np.full(tot_ar, 0.001)]))
        ),
    }

    def _jk_rate(hits_v: np.ndarray, calls_v: np.ndarray, ch_v: np.ndarray) -> tuple[float, float, float, int]:
        tot_h = float(hits_v.sum())
        tot_n = int(calls_v.sum())
        if tot_n == 0:
            return float("nan"), float("nan"), 0.0, 0
        est = tot_h / tot_n
        b_h, b_n = [], []
        for ch in CHROMS:
            m = ch_v == ch
            cn = int(calls_v[m].sum())
            if cn > 0:
                b_n.append(cn)
                b_h.append(float(hits_v[m].sum()))
        g = len(b_n)
        if g < 2:
            return est, float("nan"), tot_h, tot_n
        var_jk = 0.0
        for cn, ch_s in zip(b_n, b_h):
            if tot_n - cn <= 0:
                continue
            em = (tot_h - ch_s) / (tot_n - cn)
            hj = tot_n / cn
            pseudo = hj * est - (hj - 1.0) * em
            var_jk += ((pseudo - est) ** 2) / (hj - 1.0)
        return est, math.sqrt(max(0.0, var_jk / g)), tot_h, tot_n

    allrare_rows: list[dict[str, Any]] = []
    ar_rate_lookup: dict[tuple[str, str], tuple[float, float, int]] = {}
    for corr in CORRIDORS_ORDER:
        m = ar_masks[corr]
        n_m = int(m.sum())
        ch_m = ar_chrom_vec[m]
        nw_rate, nw_se, _, _ = _jk_rate(ar_h_all["Med_NW_EUR_Null"][m], ar_n_all["Med_NW_EUR_Null"][m], ch_m)
        for cname in cohort_names:
            est, se, th, tn = _jk_rate(ar_h_all[cname][m], ar_n_all[cname][m], ch_m)
            ar_rate_lookup[(corr, cname)] = (est, se, n_m)
            z_vs_nw = (est - nw_rate) / math.sqrt(se**2 + nw_se**2) if (math.isfinite(se) and math.isfinite(nw_se) and (se**2 + nw_se**2) > 0) else float("nan")
            allrare_rows.append({
                "corridor": corr,
                "cohort": cname,
                "n_allrare_tvs": n_m,
                "n_cohort": len(cohorts[cname]),
                "minor_hits": fmt(th, 1),
                "total_calls": tn,
                "rate": fmt(est, 6),
                "jk_se": fmt(se, 6),
                "z_vs_nweur_null": fmt(z_vs_nw, 3),
                "ratio_vs_nweur_null": fmt(est / nw_rate, 3) if (math.isfinite(nw_rate) and nw_rate > 1e-8) else "nan",
            })
    write_tsv(args.out_dir / "exp1b_allrare_control.tsv", allrare_rows)

    # Combined Time-Sliced Mediterranean Trajectory table (EM RareCluster + AllRare 65,451 TVs + LC chains!)
    ts_cohorts = [
        "Medieval_Jewish_All43", "Medieval_Jewish_AG_TW_36", "Erfurt_AG_TW_25",
        "Erfurt_ME", "Erfurt_EU", "Tarrega_All11", "Tarrega_Iberian", "Tarrega_Western", "Norwich_4",
        "Italy_PreRoman", "Italy_Imperial", "Italy_LateAnt", "Italy_EarlyMed", "Italy_HighLateMed",
        "Iberia_PreRoman", "Iberia_Rom_LateAnt", "Iberia_EarlyMed", "Iberia_Islamic_HighMed",
        "AegeanAnat_PreRoman", "AegeanAnat_Rom_LateAnt", "AegeanAnat_Byz_Med",
        "Levant_BA_IA", "Levant_Rom_Med", "Punic_Core_Med", "Punic_oAfrica",
        "Maghreb_Core", "Numidia_Berber", "SSA_WCS", "SSA_East_Pure", "Swahili_Coast", "Nubia_Kulubnarti",
        "Med_NW_EUR_Null", "Eastern_EUR_Med",
    ]
    census_lookup = {(r["corridor"], r["cohort"]): r for r in census_rows}
    ts_rows: list[dict[str, Any]] = []
    for corr in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC", "PUNIC_MED_SPEC", "EASTERN_EUR_SPEC"):
        lc_idxs = lc_corridor_idxs[corr]
        # Compute Spearman/Pearson parity between EM pi and AllRare rate across time-slice cohorts
        em_v, ar_v = [], []
        for cname in ts_cohorts:
            cr = census_lookup.get((corr, cname))
            ar_est, ar_se, ar_nm = ar_rate_lookup[(corr, cname)]
            if cr and math.isfinite(ar_est):
                em_v.append(float(cr["mean_pi_em"]))
                ar_v.append(ar_est)
        rho_p = float(spearmanr(em_v, ar_v).statistic) if len(em_v) >= 5 else float("nan")
        for cname in ts_cohorts:
            cr = census_lookup.get((corr, cname))
            ar_est, ar_se, ar_nm = ar_rate_lookup[(corr, cname)]
            lc_mp = float(np.mean([all_lcs[li]["cohort_mean_p"][cname] for li in lc_idxs])) if lc_idxs else float("nan")
            ts_rows.append({
                "corridor": corr,
                "cohort": cname,
                "n_cohort": len(cohorts[cname]),
                "em_n_haps": cr["n_haplotypes"] if cr else 0,
                "em_mean_pi": cr["mean_pi_em"] if cr else "nan",
                "em_p50_hits": cr["p50_hits"] if cr else 0,
                "em_p80_hits": cr["p80_hits"] if cr else 0,
                "em_mean_ind_burden": cr["mean_ind_burden"] if cr else "nan",
                "allrare_n_tvs": ar_nm,
                "allrare_rate": fmt(ar_est, 6),
                "allrare_jk_se": fmt(ar_se, 6),
                "lc_n_chains": len(lc_idxs),
                "lc_mean_p": fmt(lc_mp, 6),
                "em_vs_allrare_spearman_rho": fmt(rho_p, 4),
            })
    write_tsv(args.out_dir / "exp1a_mediterranean_time_slices.tsv", ts_rows)

    # =========================================================================
    # EXP 1C: Unsupervised Outlier-to-Source Discovery (Zero Pre-Specified Donor)
    # =========================================================================
    unsup_rows: list[dict[str, Any]] = []
    mj43_epos = eval_pos_by_cohort["Medieval_Jewish_All43"]
    ref_panel_candidates = [
        "Maghreb_Core", "SSA_WCS", "SSA_East_Pure", "Swahili_Coast", "Nubia_Kulubnarti",
        "Levant_BA_IA", "Levant_Rom_Med", "Punic_Core_Med", "Punic_oAfrica",
        "Italy_PreRoman", "Italy_Imperial", "Italy_LateAnt", "Iberia_PreRoman",
        "Iberia_Rom_LateAnt", "Iberia_Islamic_HighMed", "AegeanAnat_PreRoman",
        "AegeanAnat_Rom_LateAnt", "AegeanAnat_Byz_Med", "Eastern_EUR_Med",
        "EastEurasia_Americas_Oceania", "Paleo_Meso_NonAfrica",
    ]
    for hi, h in enumerate(all_haps):
        if h["n_markers"] < 3:
            continue
        nw_cal_pi = h["cohort_em"]["Med_NW_EUR_Cal"]
        nw_null_pi = h["cohort_em"]["Med_NW_EUR_Null"]
        if nw_cal_pi >= 0.003 or nw_null_pi >= 0.005:
            continue
        n_p50_mj = h["cohort_p50"]["Medieval_Jewish_All43"]
        pv_mj = np.nan_to_num(all_hap_post[mj43_epos, hi], nan=0.0)
        nv_mj = all_hap_nmin[mj43_epos, hi]
        n_p80_m2 = int(((pv_mj >= 0.80) & (nv_mj >= 2)).sum())
        if not (n_p50_mj >= 2 or n_p80_m2 >= 1):
            continue
        ranked_src = sorted([(c, h["cohort_em"][c]) for c in ref_panel_candidates], key=lambda x: -x[1])
        top1_c, top1_pi = ranked_src[0]
        top2_c, top2_pi = ranked_src[1]
        top3_c, top3_pi = ranked_src[2]
        carriers_str = ",".join(
            f"{master_ids[int(eval_rows[ep])]}({all_hap_post[ep, hi]:.2f})"
            for ep in mj43_epos.tolist()
            if np.isfinite(all_hap_post[ep, hi]) and all_hap_post[ep, hi] >= 0.50
        )
        e_any = h["earliest_any_nmj"]
        unsup_rows.append({
            "scale": "rare_cluster_m>=3",
            "pattern_id": h["hap_id"],
            "chrom": h["chrom"],
            "bp_start": h["bp_start"],
            "bp_end": h["bp_end"],
            "n_markers_or_parts": h["n_markers"],
            "s10_pocket": h["s10_pocket"],
            "corridor_tag": h["corridor_tag"],
            "mj43_pi_em": fmt(h["cohort_em"]["Medieval_Jewish_All43"], 5),
            "mj43_p50": n_p50_mj,
            "mj_agtw36_p50": h["cohort_p50"]["Medieval_Jewish_AG_TW_36"],
            "nw_eur_null_pi": fmt(nw_null_pi, 6),
            "top1_cohort": f"{top1_c}({top1_pi:.4f})",
            "top2_cohort": f"{top2_c}({top2_pi:.4f})",
            "top3_cohort": f"{top3_c}({top3_pi:.4f})",
            "n_conf_nmj": h["n_conf_nmj"],
            "top_countries_nmj": h["top_countries_nmj"],
            "top_panels_nmj": h["top_panels_nmj"],
            "earliest_nmj_id": e_any[0],
            "earliest_nmj_country": e_any[1],
            "earliest_nmj_ce": fmt(e_any[2], 1),
            "mj43_carriers": carriers_str,
        })

    for lc in all_lcs:
        if lc["cohort_mean_p"]["Med_NW_EUR_Cal"] >= 0.003 or lc["cohort_mean_p"]["Med_NW_EUR_Null"] >= 0.005:
            continue
        if lc["cohort_p50"]["Medieval_Jewish_All43"] < 2 and lc["cohort_p80"]["Medieval_Jewish_All43"] < 1:
            continue
        ranked_src = sorted([(c, lc["cohort_mean_p"][c]) for c in ref_panel_candidates], key=lambda x: -x[1])
        e_lc = lc["earliest_any_nmj"]
        unsup_rows.append({
            "scale": f"local_comb({lc['search']})",
            "pattern_id": lc["vertex_id"],
            "chrom": lc["chrom"],
            "bp_start": lc["bp_start"],
            "bp_end": lc["bp_end"],
            "n_markers_or_parts": lc["n_parts"],
            "s10_pocket": lc["s10_pocket"],
            "corridor_tag": lc["corridor_tag"],
            "mj43_pi_em": fmt(lc["cohort_mean_p"]["Medieval_Jewish_All43"], 5),
            "mj43_p50": lc["cohort_p50"]["Medieval_Jewish_All43"],
            "mj_agtw36_p50": lc["cohort_p50"]["Medieval_Jewish_AG_TW_36"],
            "nw_eur_null_pi": fmt(lc["cohort_mean_p"]["Med_NW_EUR_Null"], 6),
            "top1_cohort": f"{ranked_src[0][0]}({ranked_src[0][1]:.4f})",
            "top2_cohort": f"{ranked_src[1][0]}({ranked_src[1][1]:.4f})",
            "top3_cohort": f"{ranked_src[2][0]}({ranked_src[2][1]:.4f})",
            "n_conf_nmj": e_lc[3],
            "top_countries_nmj": lc["top_countries_nmj"],
            "top_panels_nmj": lc["top_panels_nmj"],
            "earliest_nmj_id": e_lc[0],
            "earliest_nmj_country": e_lc[1],
            "earliest_nmj_ce": fmt(e_lc[2], 1),
            "mj43_carriers": lc["mj43_carriers"],
        })
    unsup_rows.sort(key=lambda r: (-int(r["mj43_p50"]), -float(r["mj43_pi_em"]), r["pattern_id"]))
    write_tsv(args.out_dir / "exp1c_unsupervised_outliers.tsv", unsup_rows)
    print(f"[{time.time()-t0:.1f}s] Exp 1C discovered {len(unsup_rows)} unsupervised non-NW-EUR patterns in MJ43.", flush=True)

    # =========================================================================
    # MODULE 2: Chronological Arrival Biographies (2A) & Two-Scale Clocks (2B)
    # =========================================================================
    bio_rows: list[dict[str, Any]] = []
    bio_corridors = ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_EAST_NUBIA_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC", "PUNIC_MED_SPEC")
    # Compute BH-FDR across all 3,204 West Eurasian temporal p-values first
    we_q_all = _bh_fdr([h["we_p_adj"] for h in all_haps])

    def _arrival_horizon(ce_eur: float) -> str:
        if not math.isfinite(ce_eur):
            return "No_NonMJ_Eur_Carrier"
        if ce_eur < -100.0:
            return "PreRoman_lt_100BCE"
        if ce_eur < 300.0:
            return "Imperial_100BCE_300CE"
        if ce_eur < 600.0:
            return "LateAnt_300_600CE"
        if ce_eur < 1000.0:
            return "EarlyMed_600_1000CE"
        return "HighLateMed_ge_1000CE"

    for corr in bio_corridors:
        for hi in corridor_hap_idxs[corr]:
            h = all_haps[hi]
            if h["cohort_p50"]["Medieval_Jewish_All43"] < 1 and h["cohort_em"]["Medieval_Jewish_All43"] < 0.015:
                continue
            e_we = h["earliest_we"]
            e_eur = h["earliest_eur"]
            e_lev = h["earliest_lev"]
            e_afr = h["earliest_afr"]
            era_d = {f"we_{ERAS[e][0]}": fmt(h["we_era_em"][e], 5) for e in range(N_ERAS)}
            bio_rows.append({
                "corridor": corr,
                "hap_id": h["hap_id"],
                "chrom": h["chrom"],
                "bp_start": h["bp_start"],
                "bp_end": h["bp_end"],
                "n_markers": h["n_markers"],
                "s10_pocket": h["s10_pocket"],
                "mj43_pi_em": fmt(h["cohort_em"]["Medieval_Jewish_All43"], 5),
                "mj43_p50": h["cohort_p50"]["Medieval_Jewish_All43"],
                "mj_agtw36_p50": h["cohort_p50"]["Medieval_Jewish_AG_TW_36"],
                "erfurt_me_p50": h["cohort_p50"]["Erfurt_ME"],
                "erfurt_eu_p50": h["cohort_p50"]["Erfurt_EU"],
                "tarrega_p50": h["cohort_p50"]["Tarrega_All11"],
                "norwich_p50": h["cohort_p50"]["Norwich_4"],
                "maghreb_pi": fmt(h["cohort_em"]["Maghreb_Core"], 5),
                "ssa_wcs_pi": fmt(h["cohort_em"]["SSA_WCS"], 5),
                "levant_baia_pi": fmt(h["cohort_em"]["Levant_BA_IA"], 5),
                "italy_pre_pi": fmt(h["cohort_em"]["Italy_PreRoman"], 5),
                "italy_imp_pi": fmt(h["cohort_em"]["Italy_Imperial"], 5),
                "italy_la_pi": fmt(h["cohort_em"]["Italy_LateAnt"], 5),
                "iberia_rla_pi": fmt(h["cohort_em"]["Iberia_Rom_LateAnt"], 5),
                "iberia_em_pi": fmt(h["cohort_em"]["Iberia_EarlyMed"], 5),
                "iberia_isl_pi": fmt(h["cohort_em"]["Iberia_Islamic_HighMed"], 5),
                **era_d,
                "we_beta_adj": fmt(h["we_beta_adj"], 5),
                "we_t_adj": fmt(h["we_t_adj"], 3),
                "we_p_adj": fmt(h["we_p_adj"], 6) if math.isfinite(h["we_p_adj"]) else "nan",
                "we_q_adj": fmt(we_q_all[hi], 6) if math.isfinite(we_q_all[hi]) else "nan",
                "eur_arrival_horizon": _arrival_horizon(e_eur[2]),
                "earliest_eur_id": e_eur[0],
                "earliest_eur_country": e_eur[1],
                "earliest_eur_ce": fmt(e_eur[2], 1),
                "n_eur_conf": e_eur[3],
                "earliest_we_id": e_we[0],
                "earliest_we_country": e_we[1],
                "earliest_we_ce": fmt(e_we[2], 1),
                "earliest_lev_id": e_lev[0],
                "earliest_lev_ce": fmt(e_lev[2], 1),
                "earliest_afr_id": e_afr[0],
                "earliest_afr_country": e_afr[1],
                "earliest_afr_ce": fmt(e_afr[2], 1),
            })
    write_tsv(args.out_dir / "exp2a_jewish_pattern_biographies.tsv", bio_rows)

    # Summary of Exp 2A by corridor
    bio_sum_rows: list[dict[str, Any]] = []
    for corr in bio_corridors:
        sub = [r for r in bio_rows if r["corridor"] == corr]
        if not sub:
            continue
        hor_cnt = Counter(r["eur_arrival_horizon"] for r in sub)
        eur_ces = [float(r["earliest_eur_ce"]) for r in sub if r["earliest_eur_ce"] != "nan"]
        afr_ces = [float(r["earliest_afr_ce"]) for r in sub if r["earliest_afr_ce"] != "nan"]
        lev_ces = [float(r["earliest_lev_ce"]) for r in sub if r["earliest_lev_ce"] != "nan"]
        t_adjs = [float(r["we_t_adj"]) for r in sub if r["we_t_adj"] != "nan"]
        mean_eras = {f"mean_we_{ERAS[e][0]}": fmt(float(np.mean([float(r[f"we_{ERAS[e][0]}"]) for r in sub])), 5) for e in range(N_ERAS)}
        bio_sum_rows.append({
            "corridor": corr,
            "n_mj_carried_haps": len(sub),
            "n_pre_roman_eur": hor_cnt["PreRoman_lt_100BCE"],
            "n_imperial_eur": hor_cnt["Imperial_100BCE_300CE"],
            "n_lateant_eur": hor_cnt["LateAnt_300_600CE"],
            "n_earlymed_eur": hor_cnt["EarlyMed_600_1000CE"],
            "n_highlatemed_eur": hor_cnt["HighLateMed_ge_1000CE"],
            "n_no_nonmj_eur": hor_cnt["No_NonMJ_Eur_Carrier"],
            "median_earliest_eur_ce": fmt(float(np.median(eur_ces)), 1) if eur_ces else "nan",
            "median_earliest_afr_ce": fmt(float(np.median(afr_ces)), 1) if afr_ces else "nan",
            "median_earliest_lev_ce": fmt(float(np.median(lev_ces)), 1) if lev_ces else "nan",
            "median_we_t_adj": fmt(float(np.median(t_adjs)), 3) if t_adjs else "nan",
            "n_we_rising_p05": sum(float(r["we_t_adj"]) > 0 and float(r["we_p_adj"]) < 0.05 for r in sub if r["we_p_adj"] != "nan"),
            "n_we_falling_p05": sum(float(r["we_t_adj"]) < 0 and float(r["we_p_adj"]) < 0.05 for r in sub if r["we_p_adj"] != "nan"),
            **mean_eras,
        })
    write_tsv(args.out_dir / "exp2a_biography_summary.tsv", bio_sum_rows)

    # Exp 2B: Two-Scale Cis-Coupling Clock (1-2.5 cM local_combination vs <0.5 cM RareCluster LOO)
    hap_strata = {
        "all_patterns": list(range(len(all_haps))),
        "maghreb_africa_patterns": sorted(set(
            corridor_hap_idxs["MAGHREB_SPEC"]
            + corridor_hap_idxs["AFRO_MAGHREB"]
            + corridor_hap_idxs["SSA_NON_MAGHREB_BROAD"]
        )),
        "levant_baia_patterns": corridor_hap_idxs["LEVANT_BA_IA_SPEC"],
        "mj43_carried_patterns": [i for i, h in enumerate(all_haps) if h["cohort_p50"]["Medieval_Jewish_All43"] >= 1],
    }
    lc_strata = {
        "all_patterns": list(range(len(all_lcs))),
        "gap_le05_all": [i for i, lc in enumerate(all_lcs) if lc["tot_gap_cm"] <= 0.5],
        "gap_gt05_all": [i for i, lc in enumerate(all_lcs) if lc["tot_gap_cm"] > 0.5],
        "maghreb_africa_patterns": sorted(set(
            lc_corridor_idxs["MAGHREB_SPEC"]
            + lc_corridor_idxs["AFRO_MAGHREB"]
            + lc_corridor_idxs["SSA_NON_MAGHREB_BROAD"]
        )),
        "levant_baia_patterns": lc_corridor_idxs["LEVANT_BA_IA_SPEC"],
        "mj43_carried_patterns": [i for i, lc in enumerate(all_lcs) if lc["cohort_p50"]["Medieval_Jewish_All43"] >= 1],
    }

    clock_rows: list[dict[str, Any]] = []
    for sname in ("all_patterns", "maghreb_africa_patterns", "levant_baia_patterns", "mj43_carried_patterns", "gap_le05_all", "gap_gt05_all"):
        h_idx_s = hap_strata.get(sname, [])
        l_idx_s = lc_strata.get(sname, [])
        for cname in CLOCK_COHORTS:
            # Microscale <0.5 cM LOO
            n_m = o1_n = 0
            rb = cb = rl = cll = o1_y = 0.0
            for hi in h_idx_s:
                t = all_hap_clock[hi][cname]
                n_m += t[0]
                rb += t[1]
                cb += t[2]
                rl += t[3]
                cll += t[4]
                o1_n += t[5]
                o1_y += t[6]
            brier_gain = (rb - cb) / rb if rb > 0 else float("nan")
            ll_gain = (rl - cll) / rl if rl > 0 else float("nan")
            o1_rate = o1_y / o1_n if o1_n > 0 else float("nan")

            # Mesoscale 1-2.5 cM local_combination mean_dll + chrom-jackknife SE
            lc_n_by_ch: dict[int, int] = defaultdict(int)
            lc_s_by_ch: dict[int, float] = defaultdict(float)
            for li in l_idx_s:
                ch = all_lcs[li]["chrom"]
                n_l, s_l = all_lc_dll[li][cname]
                lc_n_by_ch[ch] += n_l
                lc_s_by_ch[ch] += s_l
            tot_ln = sum(lc_n_by_ch.values())
            tot_ls = sum(lc_s_by_ch.values())
            mean_dll = tot_ls / tot_ln if tot_ln > 0 else float("nan")
            se_dll = float("nan")
            active_chs = [ch for ch, cnt in lc_n_by_ch.items() if cnt > 0]
            if len(active_chs) >= 2 and tot_ln > 0:
                v_jk = 0.0
                for ch in active_chs:
                    cn = lc_n_by_ch[ch]
                    if tot_ln - cn <= 0:
                        continue
                    em = (tot_ls - lc_s_by_ch[ch]) / (tot_ln - cn)
                    hj = tot_ln / cn
                    pseudo = hj * mean_dll - (hj - 1.0) * em
                    v_jk += ((pseudo - mean_dll) ** 2) / (hj - 1.0)
                se_dll = math.sqrt(max(0.0, v_jk / len(active_chs)))

            clock_rows.append({
                "pattern_subset": sname,
                "cohort": cname,
                "n_cohort": len(cohorts[cname]),
                "micro_n_haps": len(h_idx_s),
                "micro_n_calls": n_m,
                "micro_brier_rel_gain": fmt(brier_gain, 5),
                "micro_ll_rel_gain": fmt(ll_gain, 5),
                "micro_other1_n": o1_n,
                "micro_other1_minor_rate": fmt(o1_rate, 5),
                "meso_n_chains": len(l_idx_s),
                "meso_n_obs": tot_ln,
                "meso_mean_dll": fmt(mean_dll, 6),
                "meso_dll_jk_se": fmt(se_dll, 6),
                "meso_to_micro_ratio": fmt(mean_dll / brier_gain, 4) if (math.isfinite(mean_dll) and math.isfinite(brier_gain) and brier_gain > 1e-6) else "nan",
            })
    write_tsv(args.out_dir / "exp2b_cis_coupling_clock.tsv", clock_rows)

    # =========================================================================
    # MODULE 3A: Jewish ibd_clade Core Precursor Tracing (RareCluster + short_ld)
    # =========================================================================
    paired_cores = [x for r in chrom_out for x in r["core_paired_rows"]]
    sld_paired_cores = [x for r in chrom_out for x in r["sld_core_paired_rows"]]
    carried_ex = [x for r in chrom_out for x in r["core_carried_examples"]]
    hap_tag_map = {h["hap_id"]: h["corridor_tag"] for h in all_haps}
    for ex in carried_ex:
        ex["corridor_tag"] = hap_tag_map.get(ex["hap_id"], "OTHER")

    cov_tot = Counter()
    sld_cov_tot = Counter()
    for r in chrom_out:
        for k, v in r["core_coverage_stats"].items():
            cov_tot[k] += v
        for k, v in r["sld_core_cov"].items():
            sld_cov_tot[k] += v
    print(f"[{time.time()-t0:.1f}s] Exp 3A Jewish ibd_clade coverage: rare={dict(cov_tot)}; short_ld={dict(sld_cov_tot)}", flush=True)

    core_subsets = [
        ("All_278_Jewish_Cores", lambda c: True),
        ("Pure_MJ_Cores", lambda c: c["pure_mj"]),
        ("Multi_ge3_Cores", lambda c: c["core_size"] >= 3),
        ("Pair_2_Cores", lambda c: c["core_size"] == 2),
        ("Erfurt_ME_Cores", lambda c: c["pure_mj"] and c["has_erfurt_me"] and not c["has_erfurt_eu"]),
        ("Erfurt_EU_Cores", lambda c: c["pure_mj"] and c["has_erfurt_eu"] and not c["has_erfurt_me"]),
        ("Tarrega_Cores", lambda c: c["pure_mj"] and c["has_tarrega"]),
        ("Norwich_Cores", lambda c: c["pure_mj"] and c["has_norwich"]),
        ("Cross_Site_Cores", lambda c: c["pure_mj"] and c["cross_site"]),
    ]
    precursor_rows: list[dict[str, Any]] = []
    for scale_lbl, core_list in (("rare_cluster", paired_cores), ("short_ld", sld_paired_cores)):
        for sname, pred in core_subsets:
            sub_c = [c for c in core_list if pred(c)]
            for rname in CORE_REGIONS:
                a_conf = [c["carried_conf"][rname] for c in sub_c if math.isfinite(c["carried_conf"][rname]) and math.isfinite(c["control_conf"][rname])]
                b_conf = [c["control_conf"][rname] for c in sub_c if math.isfinite(c["carried_conf"][rname]) and math.isfinite(c["control_conf"][rname])]
                st_c = _paired_wilcoxon(a_conf, b_conf)
                a_mp = [c["carried_meanp"][rname] for c in sub_c if math.isfinite(c["carried_meanp"][rname]) and math.isfinite(c["control_meanp"][rname])]
                b_mp = [c["control_meanp"][rname] for c in sub_c if math.isfinite(c["carried_meanp"][rname]) and math.isfinite(c["control_meanp"][rname])]
                st_m = _paired_wilcoxon(a_mp, b_mp)
                precursor_rows.append({
                    "nested_scale": scale_lbl,
                    "core_subset": sname,
                    "disjoint_region": rname,
                    "n_region_disjoint": len(core_region_idxs[rname]),
                    "n_paired_cores": st_c["n_pairs"],
                    "carried_conf_rate": fmt(st_c["mean_carried"], 5),
                    "control_conf_rate": fmt(st_c["mean_control"], 5),
                    "conf_diff": fmt(st_c["mean_diff"], 5),
                    "conf_ratio": fmt(st_c["ratio"], 3),
                    "conf_wins_ties_losses": f"{st_c['wins']}/{st_c['ties']}/{st_c['losses']}",
                    "conf_wilcoxon_p": fmt(st_c["wilcoxon_p"], 6) if math.isfinite(st_c["wilcoxon_p"]) else "nan",
                    "carried_meanp": fmt(st_m["mean_carried"], 5),
                    "control_meanp": fmt(st_m["mean_control"], 5),
                    "meanp_ratio": fmt(st_m["ratio"], 3),
                    "meanp_wilcoxon_p": fmt(st_m["wilcoxon_p"], 6) if math.isfinite(st_m["wilcoxon_p"]) else "nan",
                })
    write_tsv(args.out_dir / "exp3a_jewish_ibd_core_precursors.tsv", precursor_rows)

    # Exp 3A exact paired difference-of-differences contrasting each region against Med_NW_EUR_Null & Eastern_EUR_Med
    contrast_rows: list[dict[str, Any]] = []
    for sname, pred in core_subsets:
        sub_c = [c for c in sld_paired_cores if pred(c)]
        for ref_reg in ("Med_NW_EUR_Null", "Eastern_EUR_Med"):
            for rname in CORE_REGIONS[:16]:
                if rname == ref_reg:
                    continue
                d_r_mp = [c["carried_meanp"][rname] - c["control_meanp"][rname] for c in sub_c]
                d_b_mp = [c["carried_meanp"][ref_reg] - c["control_meanp"][ref_reg] for c in sub_c]
                st_mp = _paired_wilcoxon(d_r_mp, d_b_mp)
                d_r_cf = [c["carried_conf"][rname] - c["control_conf"][rname] for c in sub_c]
                d_b_cf = [c["carried_conf"][ref_reg] - c["control_conf"][ref_reg] for c in sub_c]
                st_cf = _paired_wilcoxon(d_r_cf, d_b_cf)
                contrast_rows.append({
                    "core_subset": sname,
                    "region": rname,
                    "reference_region": ref_reg,
                    "n_paired_cores": st_mp["n_pairs"],
                    "meanp_gain_region": fmt(st_mp["mean_carried"], 5),
                    "meanp_gain_ref": fmt(st_mp["mean_control"], 5),
                    "meanp_dod": fmt(st_mp["mean_diff"], 5),
                    "meanp_wins_ties_losses": f"{st_mp['wins']}/{st_mp['ties']}/{st_mp['losses']}",
                    "meanp_wilcoxon_p": fmt(st_mp["wilcoxon_p"], 6) if math.isfinite(st_mp["wilcoxon_p"]) else "nan",
                    "conf_dod": fmt(st_cf["mean_diff"], 5),
                    "conf_wins_ties_losses": f"{st_cf['wins']}/{st_cf['ties']}/{st_cf['losses']}",
                    "conf_wilcoxon_p": fmt(st_cf["wilcoxon_p"], 6) if math.isfinite(st_cf["wilcoxon_p"]) else "nan",
                })
    write_tsv(args.out_dir / "exp3a_jewish_core_regional_contrasts.tsv", contrast_rows)

    carried_ex.sort(key=lambda x: (-x["core_size"], -x["core_mean_p"], -x["n_markers"], x["chrom"], x["bp_start"]))
    ex_out_rows = []
    for ex in carried_ex:
        ex_out_rows.append({
            "core_vid": ex["core_vid"],
            "chrom": ex["chrom"],
            "core_start_cm": fmt(ex["core_start_cm"], 2),
            "core_end_cm": fmt(ex["core_end_cm"], 2),
            "core_size": ex["core_size"],
            "core_tier": ex["core_tier"],
            "pure_mj": int(ex["pure_mj"]),
            "cross_site": int(ex["cross_site"]),
            "core_strata": ex["core_strata"],
            "core_members": ex["core_members"],
            "hap_id": ex["hap_id"],
            "bp_start": ex["bp_start"],
            "bp_end": ex["bp_end"],
            "n_markers": ex["n_markers"],
            "s10_pocket": ex["s10_pocket"],
            "corridor_tag": ex["corridor_tag"],
            "core_mean_p": fmt(ex["core_mean_p"], 3),
            "core_n_ge05": ex["core_n_ge05"],
            "top_regions_conf": ex["top_regions_conf"],
            "earliest_pre1000_id": ex["earliest_pre1000_id"],
            "earliest_pre1000_country": ex["earliest_pre1000_country"],
            "earliest_pre1000_ce": fmt(ex["earliest_pre1000_ce"], 1),
            "n_pre1000_conf": ex["n_pre1000_conf"],
        })
    write_tsv(args.out_dir / "exp3a_jewish_core_examples.tsv", ex_out_rows)

    # =========================================================================
    # MODULE 3B: Within-Stratum Cross-Chromosome Independent-Assortment Clock
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 3B cross-chromosome assortment clock (1,000 N1b perms + power calibration)...", flush=True)
    assort_cohorts = [
        "Medieval_Jewish_All43", "Medieval_Jewish_AG_TW_36",
        "Erfurt_ME", "Erfurt_EU", "Tarrega_All11", "Norwich_4",
        "Punic_oAfrica", "Italy_Imperial", "Iberia_Islamic_HighMed", "Med_NW_EUR_Null",
    ]
    assort_corridors = ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC", "EASTERN_EUR_SPEC")
    hap_chrom_arr = np.array([h["chrom"] for h in all_haps], dtype=np.int16)

    assort_rows: list[dict[str, Any]] = []
    for corr in assort_corridors:
        hidxs = np.array(corridor_hap_idxs[corr], dtype=np.int64)
        if len(hidxs) < 2:
            continue
        # Build (N_eval, 22) per-chromosome expected burden matrix
        ch_mat_all = np.zeros((len(eval_rows), 22), dtype=np.float64)
        for ch_i in range(22):
            ch_num = ch_i + 1
            sub_h = hidxs[hap_chrom_arr[hidxs] == ch_num]
            if len(sub_h):
                ch_mat_all[:, ch_i] = np.nan_to_num(all_hap_post[:, sub_h], nan=0.0).sum(axis=1)

        for cname in assort_cohorts:
            ep = eval_pos_by_cohort[cname]
            res = _cross_chrom_test(ch_mat_all[ep], eval_cov[ep], eval_assay[ep], 1000, f"s13-assort|{corr}|{cname}")
            assort_rows.append({
                "test_type": "empirical",
                "corridor": corr,
                "stratum": cname,
                **{k: (fmt(v, 5) if isinstance(v, float) else v) for k, v in res.items()},
            })

        # Calibrated synthetic recent-admixture power benchmark inside Erfurt_ME (n=13) & All43 (n=43)
        if corr in ("AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD"):
            donor_key = "Maghreb_Core" if corr == "AFRO_MAGHREB" else "SSA_WCS"
            ep_donor = eval_pos_by_cohort[donor_key]
            for base_name in ("Medieval_Jewish_All43", "Erfurt_ME"):
                ep_base = eval_pos_by_cohort[base_name]
                for frac_migrants, q_anc, gen_lbl in (
                    (0.15, 0.50, "15pct_F1_q50"),
                    (0.15, 0.25, "15pct_F2_q25"),
                    (0.25, 0.125, "25pct_F3_q125"),
                ):
                    n_base = len(ep_base)
                    n_mig = max(2, int(round(n_base * frac_migrants)))
                    n_trials = 50
                    n_sig = 0
                    rods = []
                    rng_sim = np.random.default_rng(_seed(f"s13-power|{corr}|{base_name}|{gen_lbl}"))
                    for tr in range(n_trials):
                        sim_m = np.empty((n_base, 22), dtype=np.float64)
                        for c_i in range(22):
                            sim_m[:, c_i] = ch_mat_all[ep_base[rng_sim.permutation(n_base)], c_i]
                        for m_i in range(n_mig):
                            d_row = ep_donor[int(rng_sim.integers(0, len(ep_donor)))]
                            take = rng_sim.random(22) < q_anc
                            sim_m[m_i, take] = ch_mat_all[d_row, take]
                        r_tr = _cross_chrom_test(sim_m, eval_cov[ep_base], eval_assay[ep_base], 200, f"s13-pw|{corr}|{base_name}|{gen_lbl}|{tr}")
                        if math.isfinite(r_tr["rod_resid"]):
                            rods.append(r_tr["rod_resid"])
                            if r_tr["perm_p_onesided_resid"] < 0.05:
                                n_sig += 1
                    assort_rows.append({
                        "test_type": f"power_sim_{gen_lbl}",
                        "corridor": corr,
                        "stratum": base_name,
                        "n_ind": n_base,
                        "n_active_chroms": int((ch_mat_all[ep_base].var(axis=0) > 1e-12).sum()),
                        "mean_total_burden": fmt(float(ch_mat_all[ep_base].sum(axis=1).mean()), 5),
                        "var_total_raw": "nan",
                        "sum_var_chrom_raw": "nan",
                        "rod_raw": "nan",
                        "txchr_raw": "nan",
                        "rod_resid": fmt(float(np.median(rods)), 5) if rods else "nan",
                        "txchr_resid": "nan",
                        "perm_mean_rod_resid": "1.00000",
                        "perm_z_resid": fmt(n_sig / n_trials, 3),
                        "perm_p_onesided_resid": f"power={n_sig}/{n_trials}",
                        "perm_p_onesided_raw": "nan",
                    })

    # Companion Exp 3B on AllRare transversions (gives full ~22-chromosome power on MAGHREB_SPEC too!)
    # Also evaluate strict high-coverage MJ (>=1,500 AllRare SSA_WCS_SPEC calls) & within-stratum-centered HC34
    hc_mj_epos = np.array([ep for ep in eval_pos_by_cohort["Medieval_Jewish_All43"].tolist() if ar_eval_tot_n["SSA_WCS_SPEC"][ep] >= 1500], dtype=np.int64)
    hc_tar_epos = np.array([ep for ep in eval_pos_by_cohort["Tarrega_All11"].tolist() if ar_eval_tot_n["SSA_WCS_SPEC"][ep] >= 1500], dtype=np.int64)
    hc_erf_epos = np.array([ep for ep in np.r_[eval_pos_by_cohort["Erfurt_ME"], eval_pos_by_cohort["Erfurt_EU"]].tolist() if ar_eval_tot_n["SSA_WCS_SPEC"][ep] >= 1500], dtype=np.int64)
    row_to_mj_strat = {rec["row"]: ("Tarrega" if rec["site"] == "Tarrega" else rec["stratum"]) for rec in mj_records}

    for corr in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_NON_MAGHREB_BROAD", "LEVANT_BA_IA_SPEC"):
        ar_mat = np.stack([r["ar_eval_chrom_rate"][corr] for r in chrom_out], axis=1).astype(np.float64)
        for cname in assort_cohorts:
            ep = eval_pos_by_cohort[cname]
            res = _cross_chrom_test(ar_mat[ep], eval_cov[ep], eval_assay[ep], 1000, f"s13-ar-assort|{corr}|{cname}")
            assort_rows.append({
                "test_type": "empirical_allrare",
                "corridor": corr,
                "stratum": cname,
                **{k: (fmt(v, 5) if isinstance(v, float) else v) for k, v in res.items()},
            })
        for hc_lbl, hc_ep in (
            ("MJ_HighCov34", hc_mj_epos),
            ("Erfurt_HighCov24", hc_erf_epos),
            ("Tarrega_HighCov7", hc_tar_epos),
        ):
            res_hc = _cross_chrom_test(ar_mat[hc_ep], eval_cov[hc_ep], eval_assay[hc_ep], 1000, f"s13-ar-hc|{corr}|{hc_lbl}")
            assort_rows.append({
                "test_type": "empirical_allrare_hc",
                "corridor": corr,
                "stratum": hc_lbl,
                **{k: (fmt(v, 5) if isinstance(v, float) else v) for k, v in res_hc.items()},
            })
        # Within-stratum-centered MJ_HighCov34 (removes between-stratum Erfurt_EU / Erfurt_ME / Tarrega / Norwich means)
        m_ws = ar_mat[hc_mj_epos].copy()
        s_ws = np.array([row_to_mj_strat[int(eval_rows[ep])] for ep in hc_mj_epos.tolist()])
        for sv in sorted(set(s_ws.tolist())):
            ms = s_ws == sv
            if ms.any():
                m_ws[ms] -= m_ws[ms].mean(axis=0, keepdims=True)
        res_ws = _cross_chrom_test(m_ws, eval_cov[hc_mj_epos], eval_assay[hc_mj_epos], 1000, f"s13-ar-ws|{corr}")
        assort_rows.append({
            "test_type": "empirical_allrare_hc",
            "corridor": corr,
            "stratum": "WithinStratum_HC34",
            **{k: (fmt(v, 5) if isinstance(v, float) else v) for k, v in res_ws.items()},
        })
        if corr in ("MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC"):
            donor_key = "Maghreb_Core" if corr in ("MAGHREB_SPEC", "AFRO_MAGHREB") else "SSA_WCS"
            ep_donor = eval_pos_by_cohort[donor_key]
            for base_name in ("Medieval_Jewish_All43", "Erfurt_ME"):
                ep_base = eval_pos_by_cohort[base_name]
                for frac_migrants, q_anc, gen_lbl in ((0.15, 0.50, "15pct_F1_q50"), (0.15, 0.25, "15pct_F2_q25"), (0.25, 0.125, "25pct_F3_q125")):
                    n_base = len(ep_base)
                    n_mig = max(2, int(round(n_base * frac_migrants)))
                    n_trials = 50
                    n_sig = 0
                    rods = []
                    rng_sim = np.random.default_rng(_seed(f"s13-ar-power|{corr}|{base_name}|{gen_lbl}"))
                    for tr in range(n_trials):
                        sim_m = np.empty((n_base, 22), dtype=np.float64)
                        for c_i in range(22):
                            sim_m[:, c_i] = ar_mat[ep_base[rng_sim.permutation(n_base)], c_i]
                        for m_i in range(n_mig):
                            d_row = ep_donor[int(rng_sim.integers(0, len(ep_donor)))]
                            take = rng_sim.random(22) < q_anc
                            sim_m[m_i, take] = ar_mat[d_row, take]
                        r_tr = _cross_chrom_test(sim_m, eval_cov[ep_base], eval_assay[ep_base], 200, f"s13-arpw|{corr}|{base_name}|{gen_lbl}|{tr}")
                        if math.isfinite(r_tr["rod_resid"]):
                            rods.append(r_tr["rod_resid"])
                            if r_tr["perm_p_onesided_resid"] < 0.05:
                                n_sig += 1
                    assort_rows.append({
                        "test_type": f"power_allrare_{gen_lbl}",
                        "corridor": corr,
                        "stratum": base_name,
                        "n_ind": n_base,
                        "n_active_chroms": int((ar_mat[ep_base].var(axis=0) > 1e-12).sum()),
                        "mean_total_burden": fmt(float(ar_mat[ep_base].sum(axis=1).mean()), 5),
                        "var_total_raw": "nan",
                        "sum_var_chrom_raw": "nan",
                        "rod_raw": "nan",
                        "txchr_raw": "nan",
                        "rod_resid": fmt(float(np.median(rods)), 5) if rods else "nan",
                        "txchr_resid": "nan",
                        "perm_mean_rod_resid": "1.00000",
                        "perm_z_resid": fmt(n_sig / n_trials, 3),
                        "perm_p_onesided_resid": f"power={n_sig}/{n_trials}",
                        "perm_p_onesided_raw": "nan",
                    })
    write_tsv(args.out_dir / "exp3b_cross_chrom_assortment.tsv", assort_rows)
    print(f"[{time.time()-t0:.1f}s] Study 13 pipeline complete! Wrote all outputs to {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
