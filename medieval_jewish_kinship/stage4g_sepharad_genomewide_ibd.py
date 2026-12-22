#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4g (geekom step):
Genome-wide autosomal diploid IBD (GP>=0.99 IBS0 + LD-thinned GP-Cotterman LLR)
and 9-hub screening across all 31 unique imputed medieval Jewish genomes (7 Tarrega
[3 Iberian + 4 Western] + 24 Erfurt [15 Erfurt-ME + 9 Erfurt-EU]) against:
  1. Behar et al. (2013) public modern panel (khazar3: 60 clean Western Med/North
     African Jews [19 Sephardic, 10 Italian, 15 Moroccan, 6 Libyan, 5 Tunisian,
     5 Algerian] + 59 clean Mizrahi/Caucasus + 27 Ashkenazi/French + 2 flagged
     reference outliers [TunisiaJew6074, SyriaJewK6] + 603 clean non-Jewish
     Mediterranean/European/Levantine/Maghrebi/OutOfRegion controls), AND
  2. AADR v66.p1 Compatibility-HO public modern panel (when present in work/stage4g/ho/:
     30 independent Western Med/North African Jews [8 Jew_Turkish, 9 Jew_Libyan,
     7 Jew_Tunisian, 6 Jew_Moroccan] + 33 Mizrahi/Caucasus + 8 Ashkenazi +
     228 regional Spanish, 10 Spanish_North, 11 Sicilian, 8 Maltese, 22 Italian_South,
     58 Sardinian, 83 Druze, 83 Palestinian, 48 Turkish, and OutOfRegion controls).

For every clean >= 5.0 cM (LLR >= 10) and >= 8.0 cM (LLR >= 14) medieval-modern
segment, also tests the exact coordinates against all 24 Erfurt and all 7 Tarrega
burials to partition segments into:
  - Pan-Western (shared by Tarrega + >=1 Erfurt burial on the same copy),
  - Tarrega-specific (absent in all 24 Erfurt burials), and
  - Erfurt-specific (absent in all 7 Tarrega burials).

Runs on `geekom` (~1-3 min, <= 3 GB RAM).
Outputs (written to work/stage4g/ then synced to outputs/):
  - stage4g_pop_genomewide_summary.tsv
  - stage4g_segments_verified.tsv
  - stage4g_tarrega_vs_erfurt_partition.tsv
  - stage4g_ho_9hub_carriers.tsv (when AADR HO is present)
  - stage4g_ho_regional_iberian_hits.tsv (when AADR HO is present)
"""
from __future__ import annotations

import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4g"
WORK.mkdir(parents=True, exist_ok=True)

TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
S4D_DIR = HERE / "work" / "stage4d" / "imputed_npz"
KH_PREF = HOME / "jewish-genetics" / "shared_public" / "khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics" / "shared_public" / "khazar3_public_samples.tsv"
HO_DIR = WORK / "ho"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

# GRCh37 centromeres (Mb) + MHC + chr8p23 masked intervals
MASK_REGIONS = {
    1: [(121.5, 142.5)], 2: [(90.5, 95.3)], 3: [(87.9, 93.9)], 4: [(48.2, 52.7)],
    5: [(46.1, 50.7)], 6: [(25.0, 35.0), (58.7, 63.3)], 7: [(58.0, 61.7)],
    8: [(7.0, 13.0), (43.1, 48.1)], 9: [(47.3, 65.5)], 10: [(38.0, 42.3)],
    11: [(51.6, 55.7)], 12: [(34.8, 38.2)], 13: [(0.0, 19.0)], 14: [(0.0, 19.0)],
    15: [(0.0, 20.0)], 16: [(35.3, 46.5)], 17: [(22.2, 25.3)], 18: [(15.4, 19.0)],
    19: [(24.4, 28.6)], 20: [(26.3, 30.0)], 21: [(0.0, 14.3)], 22: [(0.0, 16.0)],
}

TARREGA_IBERIAN = {"ROQ2", "ROQ3", "ROQ13"}
TARREGA_WEST = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
ERFURT_EU = {"I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.AG",
             "I14740.AG", "I14847.AG", "I14897.AG.TW", "I14904.AG"}

# Known Ashkenazi-admixed/swapped reference outliers flagged in mediterranean_diaspora_sweep
BEHAR_OUTLIERS = {"TunisiaJew6074", "SyriaJewK6", "HGDP00520", "HGDP00521", "Croatia_Cro198"}

HUBS = [
    ("H_chr4p_A", 4, 8_380_857, 14_904_620, 9.19, ["I14741.AG.TW", "I14903.AG", "ROQ7"]),
    ("H_chr4p_B", 4, 11_285_331, 15_958_951, 5.88, ["I14903.AG", "ROQ2", "I13861.AG"]),
    ("H_chr4p_D", 4, 19_835_226, 29_423_741, 13.61, ["I14851.AG", "ROQ1", "ROQ4"]),
    ("H_chr9_anchor", 9, 82_120_667, 88_700_000, 8.92, ["I12991.AG", "I14904.AG", "I13869.AG"]),
    ("H_chr10", 10, 79_258_451, 92_472_343, 16.40, ["I13862.AG", "I14738.AG", "ROQ4"]),
    ("H_chr12", 12, 83_437_183, 94_194_922, 8.62, ["I14852.AG.TW", "ROQ4", "ROQ7"]),
    ("H_chr14", 14, 43_929_782, 58_046_193, 14.16, ["I13863.AG.TW", "ROQ7", "I14851.AG"]),
    ("H_chr18_MEEU", 18, 69_972_562, 72_202_263, 6.24,
     ["I13861.AG", "I13865.AG", "I14739.AG", "I14903.AG", "I14897.AG.TW"]),
    ("H_chr22_Erf", 22, 27_429_111, 39_346_452, 18.81, ["I13862.AG", "I13866.AG", "I14847.AG"]),
]


def match_strand(ref: str, alt: str, a1: str, a2: str) -> int:
    if (ref, alt) in AMBIG or (a1, a2) in AMBIG:
        return 0
    if (a1 == ref and a2 == alt) or (COMP.get(a1) == ref and COMP.get(a2) == alt):
        return 1
    if (a1 == alt and a2 == ref) or (COMP.get(a1) == alt and COMP.get(a2) == ref):
        return -1
    return 0


def read_plink_bed_subset(bed_path: Path, n_samples: int, snp_indices: np.ndarray,
                          sample_indices: np.ndarray) -> np.ndarray:
    """Return (len(snp_indices), len(sample_indices)) uint8: 0=homA1, 1=het, 2=homA2, 3=miss."""
    bytes_per_snp = (n_samples + 3) // 4
    lut = np.array([0, 3, 1, 2], dtype=np.uint8)
    out = np.empty((len(snp_indices), len(sample_indices)), dtype=np.uint8)
    with open(bed_path, "rb") as f:
        assert f.read(3) == b"\x6c\x1b\x01"
        for k, s_idx in enumerate(snp_indices):
            f.seek(3 + int(s_idx) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            g = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            g[0::4] = lut[raw & 3]
            g[1::4] = lut[(raw >> 2) & 3]
            g[2::4] = lut[(raw >> 4) & 3]
            g[3::4] = lut[(raw >> 6) & 3]
            out[k] = g[sample_indices]
    return out


def read_tgeno_subset(geno_path: Path, n_ind_total: int, snp_indices: np.ndarray,
                      sample_indices: np.ndarray) -> np.ndarray:
    """Read Eigenstrat packed binary GENO or TGENO.
    GENO header: 'GENO <nind> <nsnp> ...' (SNP-major, rlen = max(48, ceil(nind/4))).
    TGENO header: 'TGENO <nind> <nsnp> ...' (IND-major, rlen = max(48, ceil(nsnp/4))).
    Packed 2-bit codes: 0->0, 1->1, 2->2, 3->3 (missing).
    Returns (len(snp_indices), len(sample_indices)) uint8 where value = count of A1 (ref in .snp col 4).
    """
    with open(geno_path, "rb") as f:
        hdr_raw = f.read(64)
        magic = hdr_raw.split()[0].decode("ascii")
        nind = int(hdr_raw.split()[1])
        nsnp = int(hdr_raw.split()[2])
        assert nind == n_ind_total, f"nind mismatch {nind} vs {n_ind_total}"
        if magic == "GENO":
            rlen = max(48, (nind + 3) // 4)
            out = np.empty((len(snp_indices), len(sample_indices)), dtype=np.uint8)
            for k, s_idx in enumerate(snp_indices):
                f.seek(rlen * (1 + int(s_idx)))
                raw = np.frombuffer(f.read(rlen), dtype=np.uint8)
                g = np.empty(rlen * 4, dtype=np.uint8)
                g[0::4] = (raw >> 6) & 3
                g[1::4] = (raw >> 4) & 3
                g[2::4] = (raw >> 2) & 3
                g[3::4] = raw & 3
                out[k] = g[sample_indices]
            return out
        elif magic == "TGENO":
            rlen = max(48, (nsnp + 3) // 4)
            out = np.empty((len(snp_indices), len(sample_indices)), dtype=np.uint8)
            for j, ind_idx in enumerate(sample_indices):
                f.seek(rlen * (1 + int(ind_idx)))
                raw = np.frombuffer(f.read(rlen), dtype=np.uint8)
                g = np.empty(rlen * 4, dtype=np.uint8)
                g[0::4] = (raw >> 6) & 3
                g[1::4] = (raw >> 4) & 3
                g[2::4] = (raw >> 2) & 3
                g[3::4] = raw & 3
                out[:, j] = g[snp_indices]
            return out
        else:
            raise ValueError(f"Unknown Eigenstrat header: {magic!r}")


def find_ibs0_segments(cms: np.ndarray, bps: np.ndarray, g_med: np.ndarray, g_mod: np.ndarray,
                       af: np.ndarray, min_cm: float = 5.0, max_err: int = 1,
                       min_density: float = 35.0, max_gap_cm: float = 1.2) -> list[dict]:
    """Exact vectorized finder for non-overlapping >= min_cm segments with <= max_err
    diploid opposite homozygotes, scored with LD-thinned (>=0.05 cM) Cotterman IBD1 LLR."""
    valid = (g_med <= 2) & (g_mod <= 2)
    idx = np.flatnonzero(valid)
    if idx.size < 120:
        return []
    c_cm = cms[idx]
    c_bp = bps[idx]
    u = g_med[idx]
    v = g_mod[idx]
    opp = ((u == 0) & (v == 2)) | ((u == 2) & (v == 0))
    splits = np.flatnonzero(np.diff(c_cm) > max_gap_cm) + 1
    bounds = np.r_[0, splits, idx.size]

    cands = []
    for b_i in range(len(bounds) - 1):
        s0, s1 = int(bounds[b_i]), int(bounds[b_i + 1])
        n_sub = s1 - s0
        if n_sub < 120 or float(c_cm[s1 - 1] - c_cm[s0]) < min_cm:
            continue
        sub_cm = c_cm[s0:s1]
        opp_pos = np.flatnonzero(opp[s0:s1])
        # Every maximal interval containing <= max_err opposite homozygotes spans
        # [p[k] + 1, p[k + max_err + 1] - 1] where p = [-1, *opp_pos, n_sub]
        p = np.empty(opp_pos.size + 2, dtype=np.int64)
        p[0] = -1
        p[1:-1] = opp_pos
        p[-1] = n_sub
        step = min(max_err + 1, p.size - 1)
        starts = p[:-step] + 1
        ends = p[step:] - 1
        good = (ends - starts + 1) >= 120
        if not good.any():
            continue
        starts = starts[good]
        ends = ends[good]
        spans = sub_cm[ends] - sub_cm[starts]
        hits = np.flatnonzero(spans >= min_cm)
        if hits.size == 0:
            continue

        local_segs = []
        for h in hits:
            a = int(s0 + starts[h])
            b = int(s0 + ends[h])
            sp = float(spans[h])
            er = int(opp[a : b + 1].sum())
            local_segs.append((sp, a, b, er))

        local_segs.sort(key=lambda x: -x[0])
        chosen = []
        for span, a, b, er in local_segs:
            if any(not (b < ca or a > cb) for _, ca, cb, _ in chosen):
                continue
            n_snps = b - a + 1
            if (n_snps / span) < min_density:
                continue
            chosen.append((span, a, b, er))
        for span, a, b, er in chosen:
            seg_idx = idx[a : b + 1]
            seg_cm = cms[seg_idx]
            seg_af = af[seg_idx]
            seg_u = g_med[seg_idx]
            seg_v = g_mod[seg_idx]
            poly = (seg_af >= 0.05) & (seg_af <= 0.95)
            pidx = np.flatnonzero(poly)
            if pidx.size < 25:
                continue
            sel = [0]
            last = float(seg_cm[pidx[0]])
            for k in range(1, pidx.size):
                if float(seg_cm[pidx[k]]) - last >= 0.05:
                    sel.append(k)
                    last = float(seg_cm[pidx[k]])
            pidx = pidx[np.array(sel)]
            p_a = np.clip(seg_af[pidx], 0.05, 0.95)
            q_a = 1.0 - p_a
            uu = seg_u[pidx]
            vv = seg_v[pidx]
            eps = 0.005
            g0 = np.stack([q_a * q_a, 2.0 * p_a * q_a, p_a * p_a], axis=1)
            l0 = g0[np.arange(pidx.size), uu] * g0[np.arange(pidx.size), vv]
            m1 = np.zeros(pidx.size, dtype=np.float64)
            m1[(uu == 0) & (vv == 0)] = q_a[(uu == 0) & (vv == 0)] ** 3
            m1[(uu == 0) & (vv == 1)] = (q_a[(uu == 0) & (vv == 1)] ** 2) * p_a[(uu == 0) & (vv == 1)]
            m1[(uu == 1) & (vv == 0)] = (q_a[(uu == 1) & (vv == 0)] ** 2) * p_a[(uu == 1) & (vv == 0)]
            m1[(uu == 1) & (vv == 1)] = p_a[(uu == 1) & (vv == 1)] * q_a[(uu == 1) & (vv == 1)]
            m1[(uu == 1) & (vv == 2)] = (p_a[(uu == 1) & (vv == 2)] ** 2) * q_a[(uu == 1) & (vv == 2)]
            m1[(uu == 2) & (vv == 1)] = (p_a[(uu == 2) & (vv == 1)] ** 2) * q_a[(uu == 2) & (vv == 1)]
            m1[(uu == 2) & (vv == 2)] = p_a[(uu == 2) & (vv == 2)] ** 3
            l1 = (1.0 - eps) * m1 + eps * l0
            llr = float(np.sum(np.log(np.maximum(l1, 1e-18)) - np.log(np.maximum(l0, 1e-18))))
            cands.append({
                "start_bp": int(c_bp[a]), "end_bp": int(c_bp[b]),
                "start_cm": round(float(c_cm[a]), 3), "end_cm": round(float(c_cm[b]), 3),
                "length_cm": round(span, 3), "n_snps": int(b - a + 1),
                "snps_per_cm": round(float((b - a + 1) / span), 1),
                "n_opp_hom": int(er), "n_ld_sites": int(pidx.size), "llr_ibd1": round(llr, 2),
                "a_idx": int(idx[a]), "b_idx": int(idx[b]),
            })
    return cands


def classify_behar_group(row) -> tuple[str, str]:
    sid = str(row["orig_id"])
    fp = str(row["fine_pop"])
    bg = str(row["broad_group"])
    if sid in BEHAR_OUTLIERS:
        return "Flagged_Outlier", f"Outlier_{fp}"
    if bg in ("Ashkenazi_Jewish", "Ashkenazi_French_Jewish"):
        return "Ashkenazi", fp
    if fp == "Sephardic_Jews":
        # Distinguish Bulgarian/Europe vs Turkish/Near East via sample ID or region
        return "Sephardic_Jews", ("Sephardic_Bul" if "bul" in sid.lower() or "bel" in sid.lower() else "Sephardic_Tur")
    if fp == "ItalyJew":
        return "Italian_Jews", "ItalyJew"
    if bg == "North_African_Jewish":
        return "North_African_Jews", fp
    if bg == "Middle_Eastern_Caucasus_Jewish":
        return "Mizrahi_Caucasus_Jews", fp
    if bg == "Mediterranean_West_Europe":
        return "NonJew_Med_WestEur", fp
    if bg == "Levant_NonJewish":
        return "NonJew_Levant", fp
    if bg == "Arabia_NorthAfrica_NonJewish":
        return "NonJew_NAfr_Arabia", fp
    if bg == "OutOfRegion_Strict_Negative_Control":
        return "NonJew_OutOfRegion", fp
    return "SKIP", fp


def classify_ho_group(grp: str) -> tuple[str, str]:
    if grp == "Jew_Turkish":
        return "Sephardic_Jews", "HO_Jew_Turkish"
    if grp in ("Jew_Moroccan", "Jew_Libyan", "Jew_Tunisian"):
        return "North_African_Jews", f"HO_{grp}"
    if grp in ("Jew_Iraqi", "Jew_Iranian", "Jew_Georgian", "Jew_Yemenite"):
        return "Mizrahi_Caucasus_Jews", f"HO_{grp}"
    if grp == "Jew_Ashkenazi":
        return "Ashkenazi", "HO_Jew_Ashkenazi"
    if grp in ("Spanish", "Spanish_North", "Sicilian", "Maltese", "Italian_South", "Italian_Central", "Sardinian"):
        return "NonJew_Med_WestEur", f"HO_{grp}"
    if grp in ("Druze", "Palestinian", "Lebanese_Christian", "Lebanese_Muslim", "Syrian"):
        return "NonJew_Levant", f"HO_{grp}"
    if grp in ("Moroccan", "Tunisian", "Algerian"):
        return "NonJew_NAfr_Arabia", f"HO_{grp}"
    if grp in ("Han", "Japanese", "Yoruba", "Mandenka", "Papuan"):
        return "NonJew_OutOfRegion", f"HO_{grp}"
    return "SKIP", grp


def run_panel_scan(panel_name: str, mod_samples: pd.DataFrame,
                   load_chr_mod_fn, med_ids: list[str], med_strata: dict[str, str]) -> tuple[list[dict], list[dict]]:
    """Scan all 22 autosomes for panel `panel_name` against all 31 unique imputed medieval Jews.
    Returns (segments, pair_totals)."""
    n_med = len(med_ids)
    n_mod = len(mod_samples)
    med_erfurt_idx = [i for i, m in enumerate(med_ids) if not m.startswith("ROQ")]
    med_tarrega_idx = [i for i, m in enumerate(med_ids) if m.startswith("ROQ")]

    segments = []
    # Pairwise sum_cm5, sum_cm8 (LLR-filtered: >=10 for 5cM, >=14 for 8cM)
    sum5 = np.zeros((n_med, n_mod), dtype=np.float32)
    sum8 = np.zeros((n_med, n_mod), dtype=np.float32)
    cnt5 = np.zeros((n_med, n_mod), dtype=np.int32)
    cnt8 = np.zeros((n_med, n_mod), dtype=np.int32)

    for ch in range(1, 23):
        with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
            s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
            pos = sf["variants/POS"][:].astype(np.int64)
            vmap = sf["variants/MAP"][:].astype(np.float64)
            af = sf["variants/AF_ALL"][:].astype(np.float64)
            ref = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/REF"][:]])
            alt = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/ALT"][:]])
            gp32 = sf["calldata/GP"][:]
        cm = vmap * 100.0 if vmap.max() < 20.0 else vmap

        # Mask centromeres, MHC, chr8p23
        clean_pos = np.ones(pos.size, dtype=bool)
        for m0, m1 in MASK_REGIONS.get(ch, []):
            clean_pos &= ~((pos >= int(m0 * 1e6)) & (pos <= int(m1 * 1e6)))

        h5_idx_sel, mod_mat = load_chr_mod_fn(ch, pos, ref, alt, clean_pos)
        if h5_idx_sel.size < 200:
            continue

        cms_s = cm[h5_idx_sel]
        bps_s = pos[h5_idx_sel]
        af_s = af[h5_idx_sel]

        # Extract hard GP>=0.99 calls for the 31 unique medieval genomes: (M_s, 31)
        med_mat = np.full((h5_idx_sel.size, n_med), 3, dtype=np.uint8)
        for mi, mid in enumerate(med_ids):
            h5_col = s32.index(mid)
            g = gp32[h5_idx_sel, h5_col, :]
            ok = g.max(1) >= 0.99
            med_mat[ok, mi] = g[ok].argmax(1).astype(np.uint8)

        # Scan all pairs (mi, mj)
        for mi in range(n_med):
            gm = med_mat[:, mi]
            for mj in range(n_mod):
                segs = find_ibs0_segments(cms_s, bps_s, gm, mod_mat[:, mj], af_s,
                                          min_cm=5.0, max_err=1, min_density=35.0, max_gap_cm=1.2)
                for s in segs:
                    pass5 = s["length_cm"] >= 5.0 and s["llr_ibd1"] >= 10.0
                    pass8 = s["length_cm"] >= 8.0 and s["llr_ibd1"] >= 14.0
                    if not pass5:
                        continue
                    sum5[mi, mj] += s["length_cm"]
                    cnt5[mi, mj] += 1
                    if pass8:
                        sum8[mi, mj] += s["length_cm"]
                        cnt8[mi, mj] += 1

                    # Partition check: test exact segment [a_idx..b_idx] against ALL 24 Erfurt & ALL 7 Tarrega!
                    sl = slice(s["a_idx"], s["b_idx"] + 1)
                    g_mod_seg = mod_mat[sl, mj]
                    n_erf_match = 0
                    min_erf_rate = 1.0
                    for ei in med_erfurt_idx:
                        ge = med_mat[sl, ei]
                        b = (ge <= 2) & (g_mod_seg <= 2)
                        nb = int(b.sum())
                        if nb >= 50:
                            o = int((((ge == 0) & (g_mod_seg == 2)) | ((ge == 2) & (g_mod_seg == 0)))[b].sum())
                            rt = o / nb
                            if rt < min_erf_rate:
                                min_erf_rate = rt
                            if rt <= 0.01:
                                n_erf_match += 1
                    n_tar_match = 0
                    min_tar_rate = 1.0
                    for ti in med_tarrega_idx:
                        gt = med_mat[sl, ti]
                        b = (gt <= 2) & (g_mod_seg <= 2)
                        nb = int(b.sum())
                        if nb >= 50:
                            o = int((((gt == 0) & (g_mod_seg == 2)) | ((gt == 2) & (g_mod_seg == 0)))[b].sum())
                            rt = o / nb
                            if rt < min_tar_rate:
                                min_tar_rate = rt
                            if rt <= 0.01:
                                n_tar_match += 1

                    if n_tar_match >= 1 and n_erf_match >= 1:
                        part_lbl = "pan_western_tarrega_and_erfurt"
                    elif n_tar_match >= 1 and n_erf_match == 0:
                        part_lbl = "tarrega_specific_no_erfurt"
                    elif n_erf_match >= 1 and n_tar_match == 0:
                        part_lbl = "erfurt_specific_no_tarrega"
                    else:
                        part_lbl = "other"

                    segments.append({
                        "panel": panel_name,
                        "chrom": ch,
                        "start_bp": s["start_bp"], "end_bp": s["end_bp"],
                        "start_cm": s["start_cm"], "end_cm": s["end_cm"],
                        "length_cm": s["length_cm"], "n_snps": s["n_snps"],
                        "snps_per_cm": s["snps_per_cm"], "n_opp_hom": s["n_opp_hom"],
                        "n_ld_sites": s["n_ld_sites"], "llr_ibd1": s["llr_ibd1"],
                        "pass8": int(pass8),
                        "med_id": med_ids[mi], "med_stratum": med_strata[med_ids[mi]],
                        "mod_id": str(mod_samples.iloc[mj]["sample_id"]),
                        "mod_group": str(mod_samples.iloc[mj]["group"]),
                        "mod_pop": str(mod_samples.iloc[mj]["pop"]),
                        "n_tar_match": n_tar_match, "n_erf_match": n_erf_match,
                        "min_tar_rate": round(min_tar_rate, 4), "min_erf_rate": round(min_erf_rate, 4),
                        "site_partition": part_lbl,
                    })
        print(f"  [{panel_name}] chr{ch:2d}: matched_snps={h5_idx_sel.size:5d}, cum_segs_ge5={len(segments)}", flush=True)

    # Aggregate per-modern-sample sharing totals by medieval stratum
    pair_rows = []
    for mj in range(n_mod):
        rec = {
            "panel": panel_name,
            "mod_id": str(mod_samples.iloc[mj]["sample_id"]),
            "mod_group": str(mod_samples.iloc[mj]["group"]),
            "mod_pop": str(mod_samples.iloc[mj]["pop"]),
        }
        for slbl, idxs in [
            ("tar_all", [i for i, m in enumerate(med_ids) if m.startswith("ROQ")]),
            ("tar_ibe", [i for i, m in enumerate(med_ids) if m in TARREGA_IBERIAN]),
            ("tar_west", [i for i, m in enumerate(med_ids) if m in TARREGA_WEST]),
            ("erf_all", [i for i, m in enumerate(med_ids) if not m.startswith("ROQ")]),
            ("erf_me", [i for i, m in enumerate(med_ids) if (not m.startswith("ROQ")) and (m not in ERFURT_EU)]),
            ("erf_eu", [i for i, m in enumerate(med_ids) if m in ERFURT_EU]),
        ]:
            rec[f"{slbl}_mean_cm5"] = round(float(sum5[idxs, mj].mean()), 4)
            rec[f"{slbl}_mean_cm8"] = round(float(sum8[idxs, mj].mean()), 4)
            rec[f"{slbl}_any5"] = int(cnt5[idxs, mj].sum() > 0)
            rec[f"{slbl}_any8"] = int(cnt8[idxs, mj].sum() > 0)
            rec[f"{slbl}_nseg5"] = int(cnt5[idxs, mj].sum())
            rec[f"{slbl}_nseg8"] = int(cnt8[idxs, mj].sum())
        pair_rows.append(rec)

    return segments, pair_rows


def main() -> None:
    # Build canonical 31 unique medieval Jewish IDs (excluding duplicate I14852.AG)
    with h5py.File(str(TE32_DIR / "ch22.h5"), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
    med_ids = [s for s in s32 if s != "I14852.AG"]
    assert len(med_ids) == 31, f"Expected 31 unique te32 genomes, got {len(med_ids)}"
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

    all_segs = []
    all_pairs = []

    # ------------------------------------------------------------------
    # PANEL 1: Behar et al. (2013) (khazar3, already on disk)
    # ------------------------------------------------------------------
    kh_meta = pd.read_csv(KH_META, sep="\t")
    kh_meta["row_idx"] = np.arange(len(kh_meta), dtype=np.int64)
    grps = [classify_behar_group(r) for _, r in kh_meta.iterrows()]
    kh_meta["group"] = [g[0] for g in grps]
    kh_meta["pop"] = [g[1] for g in grps]
    kh_sel = kh_meta[kh_meta["group"] != "SKIP"].copy().reset_index(drop=True)
    kh_sel["sample_id"] = kh_sel["orig_id"].astype(str)
    kh_sample_indices = kh_sel["row_idx"].values
    n_kh_total = len(kh_meta)
    kh_bim = pd.read_csv(f"{KH_PREF}.bim", sep=r"\s+", header=None,
                         names=["chrom", "rsid", "cm_b", "bp", "a1", "a2"])
    kh_bim["snp_idx"] = np.arange(len(kh_bim), dtype=np.int64)
    print(f"Panel 1 (Behar_2013): {len(kh_sel)} selected modern genomes across groups:")
    print(kh_sel["group"].value_counts().to_string())

    def load_behar_chr(ch: int, pos: np.ndarray, ref: np.ndarray, alt: np.ndarray, clean_pos: np.ndarray):
        bp_to_i = {int(pos[i]): int(i) for i in np.flatnonzero(clean_pos)}
        bch = kh_bim[kh_bim["chrom"] == ch]
        matched = []
        seen_bp = set()
        for r in bch.itertuples(index=False):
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
        bed = read_plink_bed_subset(Path(f"{KH_PREF}.bed"), n_kh_total, s_idx, kh_sample_indices)
        fl = signs == -1
        mat = bed.copy()
        mat[fl] = np.where(bed[fl] == 0, 2, np.where(bed[fl] == 2, 0, bed[fl]))
        return h_idx, mat

    s_bh, p_bh = run_panel_scan("Behar_2013", kh_sel, load_behar_chr, med_ids, med_strata)
    all_segs.extend(s_bh)
    all_pairs.extend(p_bh)

    # ------------------------------------------------------------------
    # PANEL 2: AADR v66.p1 Compatibility-HO (if downloaded into work/stage4g/ho/)
    # ------------------------------------------------------------------
    ho_geno = HO_DIR / "v66.p1_compatibility_HO.aadr.patch.PUB.geno"
    ho_snp = HO_DIR / "v66.p1_compatibility_HO.aadr.patch.PUB.snp"
    ho_ind = HO_DIR / "v66.p1_compatibility_HO.aadr.patch.PUB.ind"
    if ho_geno.exists() and ho_snp.exists() and ho_ind.exists():
        ind_rows = []
        with open(ho_ind) as f:
            for idx_i, ln in enumerate(f):
                p = ln.strip().split()
                if len(p) >= 3:
                    grp, pop = classify_ho_group(p[2])
                    if grp != "SKIP":
                        ind_rows.append({"row_idx": idx_i, "sample_id": p[0], "group": grp, "pop": pop})
        n_ho_total = sum(1 for _ in open(ho_ind))
        ho_sel = pd.DataFrame(ind_rows)
        ho_sample_indices = ho_sel["row_idx"].values
        snp_df = pd.read_csv(ho_snp, sep=r"\s+", header=None,
                             names=["rsid", "chrom_s", "cm_b", "bp", "a1", "a2"])
        snp_df["snp_idx"] = np.arange(len(snp_df), dtype=np.int64)
        snp_df = snp_df[snp_df["chrom_s"].astype(str).str.isdigit()].copy()
        snp_df["chrom"] = snp_df["chrom_s"].astype(int)
        print(f"\nPanel 2 (AADR_HO): {len(ho_sel)} selected modern genomes across groups:")
        print(ho_sel["group"].value_counts().to_string())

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
            # In Eigenstrat GENO/TGENO: 2 = hom A1/A1, 1 = het, 0 = hom A2/A2, 3 = miss!
            # Convert to H5 ALT dosage (0 = REF/REF, 1 = het, 2 = ALT/ALT):
            # if sign == +1 (A1=REF, A2=ALT): H5 = 2 - eigen (0->2, 2->0)!
            # if sign == -1 (A1=ALT, A2=REF): H5 = eigen!
            raw_g = read_tgeno_subset(ho_geno, n_ho_total, s_idx, ho_sample_indices)
            mat = raw_g.copy()
            fl = signs == 1
            mat[fl] = np.where(raw_g[fl] == 0, 2, np.where(raw_g[fl] == 2, 0, raw_g[fl]))
            return h_idx, mat

        s_ho, p_ho = run_panel_scan("AADR_HO", ho_sel, load_ho_chr, med_ids, med_strata)
        all_segs.extend(s_ho)
        all_pairs.extend(p_ho)

        # Also run Stage 4f 9-hub screen on AADR_HO!
        off9 = sum(h5py.File(str(TE32_DIR / f"ch{c}.h5"), "r")["variants/POS"].shape[0] for c in range(1, 9))
        ho_hub_rows = []
        for hub_id, ch, lo_bp, hi_bp, span_cm, core_ppl in HUBS:
            with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
                s32_h = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
                pos = sf["variants/POS"][:].astype(np.int64)
                vmap = sf["variants/MAP"][:].astype(np.float64)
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
            for mj in range(len(ho_sel)):
                nc = int(cal[:, mj].sum())
                ni = int(inc[:, mj].sum())
                rt = ni / max(1, nc)
                # 2-pointer max <=1-err span
                cidx = np.flatnonzero(cal[:, mj])
                b_cm = 0.0; b_n = 0
                if cidx.size >= 80:
                    l = 0; errs = 0
                    for r in range(cidx.size):
                        if inc[cidx[r], mj]: errs += 1
                        while errs > 1:
                            if inc[cidx[l], mj]: errs -= 1
                            l += 1
                        if r - l + 1 >= 80:
                            sp = float(p_cms[cidx[r]] - p_cms[cidx[l]])
                            if sp > b_cm:
                                b_cm = sp; b_n = r - l + 1
                if rt < 0.01 or b_cm >= 5.0:
                    ho_hub_rows.append({
                        "hub_id": hub_id, "sample_id": str(ho_sel.iloc[mj]["sample_id"]),
                        "group": str(ho_sel.iloc[mj]["group"]), "pop": str(ho_sel.iloc[mj]["pop"]),
                        "n_called": nc, "n_incomp": ni, "incomp_rate": round(rt, 5),
                        "max_compat_cm": round(b_cm, 2), "max_compat_snps": int(b_n),
                    })
        pd.DataFrame(ho_hub_rows).to_csv(WORK / "stage4g_ho_9hub_carriers.tsv", sep="\t", index=False)
        print(f"Exported AADR_HO 9-hub screen hits: {len(ho_hub_rows)}")

    seg_df = pd.DataFrame(all_segs)
    pair_df = pd.DataFrame(all_pairs)
    seg_df.to_csv(WORK / "stage4g_segments_verified.tsv", sep="\t", index=False)
    pair_df.to_csv(WORK / "stage4g_modern_sample_totals.tsv", sep="\t", index=False)

    # Population summary table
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
    sdf = pd.DataFrame(sum_rows).sort_values(["panel", "group", "tar_mean_cm5"], ascending=[True, True, False])
    sdf.to_csv(WORK / "stage4g_pop_genomewide_summary.tsv", sep="\t", index=False)

    # Partition summary for Tarrega-matching >= 5 cM and >= 8 cM segments
    tar_segs = seg_df[seg_df["med_stratum"].str.startswith("Tarrega")]
    part_rows = []
    for (pan, grp), g in tar_segs.groupby(["panel", "mod_group"]):
        g8 = g[g["pass8"] == 1]
        part_rows.append({
            "panel": pan, "mod_group": grp,
            "n_tar_segs_ge5": len(g),
            "pan_western_ge5": int((g["site_partition"] == "pan_western_tarrega_and_erfurt").sum()),
            "tarrega_specific_ge5": int((g["site_partition"] == "tarrega_specific_no_erfurt").sum()),
            "n_tar_segs_ge8": len(g8),
            "pan_western_ge8": int((g8["site_partition"] == "pan_western_tarrega_and_erfurt").sum()),
            "tarrega_specific_ge8": int((g8["site_partition"] == "tarrega_specific_no_erfurt").sum()),
        })
    pd.DataFrame(part_rows).to_csv(WORK / "stage4g_tarrega_vs_erfurt_partition.tsv", sep="\t", index=False)

    print("\n=== STAGE 4G POPULATION GENOME-WIDE SUMMARY ===")
    print(sdf.to_string(index=False))
    print("\n=== TARREGA SEGMENT PARTITION (PAN-WESTERN vs TARREGA-SPECIFIC) ===")
    print(pd.DataFrame(part_rows).to_string(index=False))


if __name__ == "__main__":
    main()
