#!/usr/bin/env python3
"""Stage 1 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Strictly public genome-wide 22-autosome diploid ancIBD v0.8 (>= 4 cM, cutoff_post = 0.99)
screen across all 10 GLIMPSE2-imputed post-0 CE Levantine/Arabian/Nubian burials (Study 52)
x all 35 phased diploid medieval Jewish genomes (25 Erfurt, 7 Tarrega, 3 Norwich), with:
  - 3 positive controls (I14852.AG.TW x ROQ7, I11095.AG x I11094.AG, I20705.AG x I20703.AG),
  - Per-sample 22-autosome GP >= 0.99 coverage audit and replicate flagging (I14852.AG),
  - Imputation-free raw-BAM (raw_ancient_10.npz) vs raw-2M (Erfurt/Tarrega/clean Norwich)
    all-site and transversion mismatch verification on every hit,
  - Multi-carrier haplotype clustering across medieval Jewish cemeteries (Norwich/Erfurt/Tarrega),
  - Full carrier-cloud and breakpoint extension mapping against all 35 medieval Jews and
    all 159 unique modern Study 52 .DG genomes (Palestinians, Druze, BedouinA/B, Jordanians,
    Samaritan, Mozabite, Sardinians, CEU) for every leading euchromatic cluster.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import concurrent.futures
import csv
import os
from pathlib import Path
import shutil
import time
import warnings

import h5py
import numpy as np
from ancIBD.run import hapBLOCK_chrom

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work"
OUT = STUDY / "outputs"

PUB = HOME / "jewish-genetics/shared_public"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

S52_STAGE2 = HOME / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/work_stage2"
S52_H5_DIR = S52_STAGE2 / "ancibd_h5"
RAW_ANC10_NPZ = S52_STAGE2 / "raw_ancient_10.npz"
MODERN_ROSTER = S52_STAGE2 / "modern_161_roster.tsv"

DROP_SGDP_DUPS = {"S_BedouinB-1.DG", "S_BedouinB-2.DG"}

ANCIENT_10_META = {
    "I11095.AG": ("g_I11095", "Ottoman_Palestine", "Tell el-Hesi (1400-1700 CE)", 1550),
    "I11094.AG": ("g_I11094", "Ottoman_Palestine", "Tell el-Hesi (1400-1700 CE, low-cov)", 1550),
    "R3361.SG":  ("g_R3361",  "Medieval_Syria", "Tell Masaikh (1176-1264 calCE)", 1222),
    "R3359.SG":  ("g_R3359",  "Byzantine_Syria", "Tell Masaikh (680-827 calCE)", 741),
    "R12229.SG": ("g_R12229", "LateAnt_Lebanon", "Ej-Jaouze (431-545 calCE)", 485),
    "R3473.SG":  ("g_R3473",  "EarlyMed_Lebanon", "Chhim (650-759 calCE)", 671),
    "I20705.AG": ("g_I20705", "Medieval_Soqotra", "Zaflah Soqotra (900-1150 CE)", 1025),
    "I20703.AG": ("g_I20703", "Medieval_Soqotra", "Zaflah Soqotra (650-773 calCE)", 687),
    "I6326.AG":  ("g_I6326",  "Christian_Nubia", "Kulubnarti (676-773 calCE)", 720),
    "syr013.SG": ("g_syr013", "Umayyad_Syria", "Tell Qarassa (665-766 calCE)", 715),
}

DIRECT_MAP_2M = {
    "I14738.AG": "I14738.SG",
    "I14740.AG": "I14740.SG",
    "I14847.AG": "I14847.SG",
}

GRCH37_CENTROMERES = {
    1: (121_535_434, 124_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 50_367_679),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 20_000_000),
    16: (35_335_801, 38_335_801), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 14_288_129),
    22: (13_000_000, 16_000_000),
}


def mj_site(gid: str) -> str:
    if gid.startswith("ROQ"):
        return "Tarrega_1348"
    if gid.startswith("SB"):
        return "Norwich_1190"
    return "Erfurt_1300"


def overlaps_centromere(c: int, s: int, e: int) -> int:
    c0, c1 = GRCH37_CENTROMERES[c]
    return int(s <= c1 and e >= c0)


def overlaps_mhc(c: int, s: int, e: int) -> int:
    return int(c == 6 and s <= 34_000_000 and e >= 25_000_000)


def overlaps_segdup(c: int, s: int, e: int) -> int:
    if c == 1 and s <= 154_000_000 and e >= 145_000_000:
        return 1
    if c == 15 and s <= 32_000_000 and e >= 26_000_000:
        return 1
    if c == 22 and s <= 26_500_000 and e >= 18_000_000:
        return 1
    return 0


def read_tsv(p: Path) -> list[dict[str, str]]:
    if not p.exists():
        return []
    with p.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        assert fields is not None
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
        return
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def unpack_2m_row(packed_row: np.ndarray, n_sites: int) -> np.ndarray:
    idx = np.arange(n_sites, dtype=np.int32)
    return ((packed_row[idx >> 2] >> (6 - 2 * (idx & 3))) & 3).astype(np.uint8)


def load_raw_2m_for_mj35() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Load un-imputed 2M calls for all 35 medieval Jewish genomes (clean damage-masked Norwich + AADR/Tarrega 2M)
    plus exact A1/A2 alleles from AADR 2M .snp for orientation-verified comparison with raw_ancient_10.npz.
    """
    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        chrom = zp["chrom"].astype(np.int16)
        bp37 = zp["bp37"].astype(np.int32)
        is_tv = zp["is_tv"].astype(bool)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    gid_to_row = {g: i for i, g in enumerate(gids)}
    n = len(bp37)

    with np.load(NORW_CLEAN_2M, allow_pickle=True) as zn:
        n_ids = [str(x) for x in zn["genetic_id"]]
        n_geno = zn["geno"].astype(np.uint8)
    nor_map = {nid: n_geno[i] for i, nid in enumerate(n_ids)}

    with h5py.File(H5_35_DIR / "ch22.h5", "r") as f:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]

    mj_2m: dict[str, np.ndarray] = {}
    for s in samps35:
        if s in nor_map:
            mj_2m[s] = nor_map[s]
        else:
            k = DIRECT_MAP_2M.get(s, s)
            if k in gid_to_row:
                mj_2m[s] = unpack_2m_row(pmat[gid_to_row[k]], n)
            else:
                mj_2m[s] = np.full(n, 3, dtype=np.uint8)

    # Load exact A1/A2 alleles for the 1,145,078 locked sites
    key = chrom.astype(np.int64) * 10**9 + bp37.astype(np.int64)
    key_to_i = {int(k): i for i, k in enumerate(key.tolist())}
    a1_arr = np.zeros(n, dtype=np.uint8)
    a2_arr = np.zeros(n, dtype=np.uint8)
    matched = 0
    with AADR_SNP.open("r", encoding="utf-8") as f:
        for ln in f:
            parts = ln.split()
            if not parts[1].isdigit():
                continue
            c_v = int(parts[1])
            if not (1 <= c_v <= 22):
                continue
            idx = key_to_i.get(c_v * 10**9 + int(float(parts[3])))
            if idx is not None:
                a1_arr[idx] = ord(parts[4][0])
                a2_arr[idx] = ord(parts[5][0])
                matched += 1
    assert matched == n, f"Expected {n} AADR SNP allele matches, got {matched}"
    return chrom, bp37, is_tv, a1_arr, a2_arr, mj_2m


def align_raw_anc10_to_2m_chr(chrom_i: int, bp_2m: np.ndarray, a1_2m: np.ndarray, a2_2m: np.ndarray, raw_npz: dict) -> dict[str, np.ndarray]:
    """Align raw_ancient_10.npz onto 2M chromosome sites in exact 2M allele orientation (2=A1, 0=A2, 3=missing)."""
    m = raw_npz["chrom"] == chrom_i
    r_bp = raw_npz["bp"][m]
    r_a1 = np.fromiter((ord(x[0]) for x in raw_npz["a1"][m]), dtype=np.uint8)
    r_a2 = np.fromiter((ord(x[0]) for x in raw_npz["a2"][m]), dtype=np.uint8)
    bp_to_ri = {int(b): i for i, b in enumerate(r_bp.tolist())}

    i_2m, i_raw, flip = [], [], []
    for j, b in enumerate(bp_2m.tolist()):
        ri = bp_to_ri.get(b)
        if ri is None:
            continue
        if r_a1[ri] == a1_2m[j] and r_a2[ri] == a2_2m[j]:
            i_2m.append(j); i_raw.append(ri); flip.append(0)
        elif r_a1[ri] == a2_2m[j] and r_a2[ri] == a1_2m[j]:
            i_2m.append(j); i_raw.append(ri); flip.append(1)

    i_2m_a = np.array(i_2m, dtype=np.int32)
    i_raw_a = np.array(i_raw, dtype=np.int32)
    flip_a = np.array(flip, dtype=bool)
    n = len(bp_2m)
    out = {}
    for gid, (gkey, _, _, _) in ANCIENT_10_META.items():
        g = raw_npz[gkey][m][i_raw_a]
        al = np.full(n, 3, dtype=np.uint8)
        v = g.copy()
        fl_valid = flip_a & (v < 3)
        v[fl_valid] = 2 - v[fl_valid]
        al[i_2m_a] = v
        out[gid] = al
    return out


def compute_raw_2m_mismatch(a: np.ndarray, b: np.ndarray, in_m: np.ndarray, out_m: np.ndarray, tv: np.ndarray) -> dict:
    valid = (a < 3) & (b < 3)
    mi = in_m & valid
    mo = out_m & valid
    ni, no = int(mi.sum()), int(mo.sum())
    if ni == 0 or no == 0:
        return dict(n_in=ni, ratio=float("nan"), tv_n=0, tv_ratio=float("nan"))
    p1 = a.astype(np.float64) * 0.5
    p2 = b.astype(np.float64) * 0.5
    diff = p1 * (1.0 - p2) + (1.0 - p1) * p2
    ri, ro = float(diff[mi].mean()), float(diff[mo].mean())
    ratio = ri / ro if ro > 0 else float("nan")
    mti, mto = mi & tv, mo & tv
    tv_n = int(mti.sum())
    tv_r = float(diff[mti].mean()) / float(diff[mto].mean()) if (tv_n > 0 and int(mto.sum()) > 0 and float(diff[mto].mean()) > 0) else float("nan")
    return dict(n_in=ni, ratio=ratio, tv_n=tv_n, tv_ratio=tv_r)


def process_one_chrom_stage1(task):
    chrom, tmp_dir_str, bp_2m_c, tv_2m_c, a1_2m_c, a2_2m_c, mj_2m_c = task
    t0 = time.monotonic()
    tmp_dir = Path(tmp_dir_str)
    h5_out = tmp_dir / f"ch{chrom}.h5"

    with h5py.File(H5_35_DIR / f"ch{chrom}.h5", "r") as f35, \
         h5py.File(S52_H5_DIR / f"ch{chrom}.h5", "r") as f52:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f35["samples"][:]]
        samps52 = [x.decode() if isinstance(x, bytes) else str(x) for x in f52["samples"][:]]
        pos35 = f35["variants/POS"][:].astype(np.int32)
        pos52 = f52["variants/POS"][:].astype(np.int32)
        assert np.array_equal(pos35, pos52), f"POS mismatch chr{chrom}"
        v_ref = f35["variants/REF"][:]
        v_alt = f35["variants/ALT"][:]
        assert np.array_equal(v_ref, f52["variants/REF"][:]) and np.array_equal(v_alt, f52["variants/ALT"][:])
        gmap = f35["variants/MAP"][:].astype(np.float64)
        af = f35["variants/AF_ALL"][:].astype(np.float64)

        anc10_idx = sorted(samps52.index(g) for g in ANCIENT_10_META)
        anc10_ids = [samps52[i] for i in anc10_idx]
        gt35 = f35["calldata/GT"][:]
        gp35 = f35["calldata/GP"][:]
        gt10 = f52["calldata/GT"][:, anc10_idx, :]
        gp10 = f52["calldata/GP"][:, anc10_idx, :]

    ref_b = np.fromiter((x[0] for x in v_ref), dtype=np.uint8)
    alt_b = np.fromiter((x[0] for x in v_alt), dtype=np.uint8)
    is_ti = ((ref_b == ord("A")) & (alt_b == ord("G"))) | ((ref_b == ord("G")) & (alt_b == ord("A"))) | \
            ((ref_b == ord("C")) & (alt_b == ord("T"))) | ((ref_b == ord("T")) & (alt_b == ord("C")))
    tv_h5 = ~is_ti

    # Per-sample GP>=0.99 counts on this chromosome
    n_sites = len(pos35)
    gp99_counts = {}
    for i, s in enumerate(anc10_ids):
        gp99_counts[s] = int((gp10[:, i, :].max(axis=1) >= 0.99).sum())
    for i, s in enumerate(samps35):
        gp99_counts[s] = int((gp35[:, i, :].max(axis=1) >= 0.99).sum())

    # Write temporary 45-sample H5 (10 post-0 CE + 35 medieval Jews)
    all_samps = anc10_ids + samps35
    all_gt = np.concatenate([gt10, gt35], axis=1)
    all_gp = np.concatenate([gp10, gp35], axis=1)

    raw_npz = dict(np.load(RAW_ANC10_NPZ, allow_pickle=False))
    raw_anc_2m = align_raw_anc10_to_2m_chr(chrom, bp_2m_c, a1_2m_c, a2_2m_c, raw_npz)

    h5_out.parent.mkdir(parents=True, exist_ok=True)
    try:
        with h5py.File(h5_out, "w") as fo:
            dt_s = h5py.string_dtype(encoding="utf-8")
            fo.create_dataset("samples", data=np.array(all_samps, dtype=object), dtype=dt_s)
            vg = fo.create_group("variants")
            vg.create_dataset("POS", data=pos35)
            vg.create_dataset("MAP", data=gmap)
            vg.create_dataset("AF_ALL", data=af)
            vg.create_dataset("REF", data=v_ref)
            vg.create_dataset("ALT", data=v_alt)
            cg = fo.create_group("calldata")
            cg.create_dataset("GT", data=all_gt, compression="gzip", compression_opts=1)
            cg.create_dataset("GP", data=all_gp, compression="gzip", compression_opts=1)

        folder_in = str(tmp_dir / "ch")
        ctrl_rows = []
        for cname, id1, id2 in [
            ("I14852TW_x_ROQ7_tarrega_erfurt", "I14852.AG.TW", "ROQ7"),
            ("I11095_x_I11094_ottoman_close_rel", "I11095.AG", "I11094.AG"),
            ("I20705_x_I20703_soqotra_rel", "I20705.AG", "I20703.AG"),
        ]:
            dfc, _, _ = hapBLOCK_chrom(
                folder_in=folder_in, iids=[id1, id2], ch=chrom,
                p_col="variants/AF_ALL", min_cm=4.0, cutoff_post=0.99, output=False,
            )
            for _, row in dfc.iterrows():
                ctrl_rows.append(dict(
                    control=cname, chrom=chrom, iid1=id1, iid2=id2,
                    start_bp=int(row["StartBP"]), end_bp=int(row["EndBP"]),
                    length_cm=round(float(row["lengthM"]) * 100.0, 3), n_snps=int(row["length"]),
                ))

        seg_rows = []
        # Precompute homozygote masks for fast OH checks
        hom0 = all_gp[:, :, 0] >= 0.99
        hom2 = all_gp[:, :, 2] >= 0.99
        is_hom = hom0 | hom2

        for ai, anc in enumerate(anc10_ids):
            _, anc_era, anc_site, anc_ce = ANCIENT_10_META[anc]
            ra_2m = raw_anc_2m[anc]
            for mj_off, mj in enumerate(samps35):
                mi = 10 + mj_off
                df, _, _ = hapBLOCK_chrom(
                    folder_in=folder_in, iids=[anc, mj], ch=chrom,
                    p_col="variants/AF_ALL", min_cm=4.0, cutoff_post=0.99, output=False,
                )
                if len(df) == 0:
                    continue
                mj_raw = mj_2m_c[mj]
                for _, row in df.iterrows():
                    s_bp, e_bp = int(row["StartBP"]), int(row["EndBP"])
                    s_cm, e_cm = float(row["StartM"]) * 100.0, float(row["EndM"]) * 100.0
                    lcm = float(row["lengthM"]) * 100.0
                    in_h5 = (pos35 >= s_bp) & (pos35 <= e_bp)
                    out_h5 = ~in_h5
                    n_h5 = int(in_h5.sum())
                    dens = float(n_h5) / max(1e-6, lcm)

                    bh_in = in_h5 & is_hom[:, ai] & is_hom[:, mi]
                    bh_out = out_h5 & is_hom[:, ai] & is_hom[:, mi]
                    oh_in = int((bh_in & ((hom0[:, ai] & hom2[:, mi]) | (hom2[:, ai] & hom0[:, mi]))).sum())
                    oh_in_n = int(bh_in.sum())
                    oh_out = int((bh_out & ((hom0[:, ai] & hom2[:, mi]) | (hom2[:, ai] & hom0[:, mi]))).sum())
                    oh_out_n = int(bh_out.sum())
                    oh_tv_in = int((bh_in & tv_h5 & ((hom0[:, ai] & hom2[:, mi]) | (hom2[:, ai] & hom0[:, mi]))).sum())
                    oh_tv_n = int((bh_in & tv_h5).sum())

                    in_2m = (bp_2m_c >= s_bp) & (bp_2m_c <= e_bp)
                    rm = compute_raw_2m_mismatch(ra_2m, mj_raw, in_2m, ~in_2m, tv_2m_c)

                    seg_rows.append(dict(
                        levant_id=anc, levant_era=anc_era, levant_mean_ce=anc_ce,
                        mj_id=mj, mj_site=mj_site(mj), mj_is_replicate=int(mj == "I14852.AG"),
                        chrom=chrom, start_bp=s_bp, end_bp=e_bp,
                        start_cm=round(s_cm, 3), end_cm=round(e_cm, 3), length_cm=round(lcm, 3),
                        n_h5_snps=n_h5, snps_per_cm=round(dens, 1),
                        centromere=overlaps_centromere(chrom, s_bp, e_bp),
                        mhc_hla=overlaps_mhc(chrom, s_bp, e_bp),
                        segdup_pileup=overlaps_segdup(chrom, s_bp, e_bp),
                        gp99_oh=f"{oh_in}/{oh_in_n}",
                        gp99_oh_pct=round(100.0 * oh_in / max(1, oh_in_n), 3),
                        gp99_oh_bg_pct=round(100.0 * oh_out / max(1, oh_out_n), 3),
                        gp99_oh_tv=f"{oh_tv_in}/{oh_tv_n}",
                        raw2m_n=rm["n_in"],
                        raw2m_ratio=round(rm["ratio"], 4) if not np.isnan(rm["ratio"]) else "NA",
                        raw2m_tv_n=rm["tv_n"],
                        raw2m_tv_ratio=round(rm["tv_ratio"], 4) if not np.isnan(rm["tv_ratio"]) else "NA",
                    ))
        dt = time.monotonic() - t0
        return chrom, dt, n_sites, gp99_counts, ctrl_rows, seg_rows
    finally:
        if h5_out.exists():
            h5_out.unlink()


def expand_cluster_chr(task):
    """For every discovered candidate cluster on chromosome `chrom`, build a combined H5 of
    all 35 medieval Jews + all 10 post-0 CE burials + all 159 unique modern Study 52 .DG genomes
    and measure exact ancIBD (>= 3.0 cM) endpoints and GP>=0.99 OH against the focal Levantine anchor
    and pairwise across all medieval Jewish carriers in the cluster (for Gamma recombination-tail dating!).
    """
    chrom, clusters_chr, tmp_dir_str, mod_pop_map, sample_gp99 = task
    tmp_dir = Path(tmp_dir_str)
    h5_out = tmp_dir / f"exp_ch{chrom}.h5"

    with h5py.File(H5_35_DIR / f"ch{chrom}.h5", "r") as f35, \
         h5py.File(S52_H5_DIR / f"ch{chrom}.h5", "r") as f52:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f35["samples"][:]]
        samps52_raw = [x.decode() if isinstance(x, bytes) else str(x) for x in f52["samples"][:]]
        keep52 = [i for i, s in enumerate(samps52_raw) if s not in DROP_SGDP_DUPS]
        samps52 = [samps52_raw[i] for i in keep52]
        pos = f35["variants/POS"][:].astype(np.int32)
        gmap = f35["variants/MAP"][:].astype(np.float64)
        af = f35["variants/AF_ALL"][:].astype(np.float64)
        v_ref = f35["variants/REF"][:]
        v_alt = f35["variants/ALT"][:]
        gt = np.concatenate([f52["calldata/GT"][:, keep52, :], f35["calldata/GT"][:]], axis=1)
        gp = np.concatenate([f52["calldata/GP"][:, keep52, :], f35["calldata/GP"][:]], axis=1)

    all_samps = samps52 + samps35
    idx_map = {s: i for i, s in enumerate(all_samps)}
    hom0 = gp[:, :, 0] >= 0.99
    hom2 = gp[:, :, 2] >= 0.99
    is_hom = hom0 | hom2

    h5_out.parent.mkdir(parents=True, exist_ok=True)
    carrier_rows = []
    mj_pair_rows = []
    try:
        with h5py.File(h5_out, "w") as fo:
            dt_s = h5py.string_dtype(encoding="utf-8")
            fo.create_dataset("samples", data=np.array(all_samps, dtype=object), dtype=dt_s)
            vg = fo.create_group("variants")
            vg.create_dataset("POS", data=pos)
            vg.create_dataset("MAP", data=gmap)
            vg.create_dataset("AF_ALL", data=af)
            vg.create_dataset("REF", data=v_ref)
            vg.create_dataset("ALT", data=v_alt)
            cg = fo.create_group("calldata")
            cg.create_dataset("GT", data=gt, compression="gzip", compression_opts=1)
            cg.create_dataset("GP", data=gp, compression="gzip", compression_opts=1)

        folder_in = str(tmp_dir / "exp_ch")
        for cl in clusters_chr:
            cid = cl["cluster_id"]
            anc = cl["levant_id"]
            ai = idx_map[anc]
            core_s, core_e = cl["core_start_bp"], cl["core_end_bp"]
            in_core = (pos >= core_s) & (pos <= core_e)

            # Screen ALL 203 other genomes (9 other ancient + 159 modern + 35 medieval Jews)
            # First fast GP>=0.99 OH pre-filter (<= 3 OH or <= 1.0% OH inside core -> run ancIBD >= 3.0 cM!)
            mj_carriers = []
            for other in all_samps:
                if other == anc:
                    continue
                oi = idx_map[other]
                bh = in_core & is_hom[:, ai] & is_hom[:, oi]
                nb = int(bh.sum())
                oh = int((bh & ((hom0[:, ai] & hom2[:, oi]) | (hom2[:, ai] & hom0[:, oi]))).sum())
                oh_pct = 100.0 * oh / max(1, nb)
                is_mj = other in samps35
                # Always run ancIBD on all 35 medieval Jews and on any modern/ancient passing fast OH pre-filter!
                if not is_mj and not (nb >= 80 and (oh <= 3 or oh_pct <= 1.0)):
                    continue
                df, _, _ = hapBLOCK_chrom(
                    folder_in=folder_in, iids=[anc, other], ch=chrom,
                    p_col="variants/AF_ALL", min_cm=3.0, cutoff_post=0.99, output=False,
                )
                best_seg = None
                for _, row in df.iterrows():
                    s_bp, e_bp = int(row["StartBP"]), int(row["EndBP"])
                    if s_bp <= core_e and e_bp >= core_s:
                        lcm = float(row["lengthM"]) * 100.0
                        if best_seg is None or lcm > best_seg["len_cm"]:
                            best_seg = dict(
                                s_bp=s_bp, e_bp=e_bp,
                                s_cm=float(row["StartM"]) * 100.0,
                                e_cm=float(row["EndM"]) * 100.0,
                                len_cm=lcm, n_snps=int(row["length"]),
                            )
                if best_seg is None and not (nb >= 150 and oh <= 1):
                    continue
                if other in ANCIENT_10_META:
                    grp = f"Anc_{ANCIENT_10_META[other][1]}"
                elif is_mj:
                    grp = mj_site(other)
                else:
                    grp = f"Mod_{mod_pop_map.get(other, 'Unknown')}"

                if is_mj and other != "I14852.AG" and (best_seg is not None or (nb >= 150 and oh <= 1)):
                    mj_carriers.append(other)

                carrier_rows.append(dict(
                    cluster_id=cid, chrom=chrom, levant_anchor=anc,
                    carrier_id=other, carrier_group=grp,
                    carrier_gp99=round(sample_gp99.get(other, 1.0), 4),
                    core_oh=f"{oh}/{nb}", core_oh_pct=round(oh_pct, 3),
                    ancibd_len_cm=round(best_seg["len_cm"], 3) if best_seg else 0.0,
                    ancibd_start_bp=best_seg["s_bp"] if best_seg else 0,
                    ancibd_end_bp=best_seg["e_bp"] if best_seg else 0,
                    ancibd_start_cm=round(best_seg["s_cm"], 3) if best_seg else 0.0,
                    ancibd_end_cm=round(best_seg["e_cm"], 3) if best_seg else 0.0,
                    n_snps=best_seg["n_snps"] if best_seg else 0,
                ))

            # Pairwise medieval-Jewish x medieval-Jewish extension lengths on this cluster!
            mj_carriers = sorted(set(mj_carriers))
            for i_a in range(len(mj_carriers)):
                for i_b in range(i_a + 1, len(mj_carriers)):
                    ma, mb = mj_carriers[i_a], mj_carriers[i_b]
                    dfm, _, _ = hapBLOCK_chrom(
                        folder_in=folder_in, iids=[ma, mb], ch=chrom,
                        p_col="variants/AF_ALL", min_cm=3.0, cutoff_post=0.99, output=False,
                    )
                    for _, row in dfm.iterrows():
                        s_bp, e_bp = int(row["StartBP"]), int(row["EndBP"])
                        if s_bp <= core_e and e_bp >= core_s:
                            mj_pair_rows.append(dict(
                                cluster_id=cid, chrom=chrom, levant_anchor=anc,
                                mj1=ma, site1=mj_site(ma), mj2=mb, site2=mj_site(mb),
                                cross_site=int(mj_site(ma) != mj_site(mb)),
                                start_bp=s_bp, end_bp=e_bp,
                                start_cm=round(float(row["StartM"]) * 100.0, 3),
                                end_cm=round(float(row["EndM"]) * 100.0, 3),
                                length_cm=round(float(row["lengthM"]) * 100.0, 3),
                                n_snps=int(row["length"]),
                            ))
        return chrom, carrier_rows, mj_pair_rows
    finally:
        if h5_out.exists():
            h5_out.unlink()


def main():
    t_start = time.monotonic()
    OUT.mkdir(parents=True, exist_ok=True)
    tmp_dir = WORK / "tmp_h5_s1"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    print("Loading raw un-imputed 2M calls for all 35 medieval Jewish genomes...", flush=True)
    ch_2m, bp_2m, tv_2m, a1_2m, a2_2m, mj_2m = load_raw_2m_for_mj35()

    tasks = []
    for c in range(1, 23):
        mc = ch_2m == c
        mj_c = {k: v[mc] for k, v in mj_2m.items()}
        tasks.append((c, str(tmp_dir), bp_2m[mc], tv_2m[mc], a1_2m[mc], a2_2m[mc], mj_c))

    workers = int(os.environ.get("STAGE1_WORKERS", "11"))
    print(f"Stage 1A: 10 post-0 CE burials x 35 medieval Jews across 22 autosomes ({workers} workers)...", flush=True)
    tot_sites = 0
    gp99_sum = Counter()
    all_ctrl, all_segs = [], []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for chrom, dt, ns, gpc, cr, sr in ex.map(process_one_chrom_stage1, tasks):
            tot_sites += ns
            for k, v in gpc.items():
                gp99_sum[k] += v
            all_ctrl.extend(cr)
            all_segs.extend(sr)
            print(f"  chr{chrom:2d} done in {dt:4.1f}s | segs={len(sr):3d}", flush=True)

    # 1. Per-sample QC table
    sample_gp99 = {k: gp99_sum[k] / tot_sites for k in gp99_sum}
    qc_rows = []
    for gid in sorted(sample_gp99):
        is_anc = gid in ANCIENT_10_META
        is_rep = int(gid == "I14852.AG")
        gpf = sample_gp99[gid]
        qc_rows.append(dict(
            sample_id=gid,
            cohort="Post0CE_Levant_Arabia_Nubia" if is_anc else "Medieval_Jewish",
            group=ANCIENT_10_META[gid][1] if is_anc else mj_site(gid),
            mean_ce=ANCIENT_10_META[gid][3] if is_anc else (1348 if gid.startswith("ROQ") else (1190 if gid.startswith("SB") else 1300)),
            aut_gp99_frac=round(gpf, 4),
            is_replicate=is_rep,
            high_cov_ge70=int(gpf >= 0.70 and is_rep == 0),
        ))
    write_tsv(OUT / "stage1_sample_qc.tsv", qc_rows)

    # 2. Verify positive controls
    by_ctrl = defaultdict(list)
    for r in all_ctrl:
        by_ctrl[r["control"]].append(r)
    ctrl_sum = []
    for cname in ("I14852TW_x_ROQ7_tarrega_erfurt", "I11095_x_I11094_ottoman_close_rel", "I20705_x_I20703_soqotra_rel"):
        rc = by_ctrl[cname]
        ctrl_sum.append(dict(
            control=cname, n_segs_ge4=len(rc),
            sum_cm_ge4=round(sum(x["length_cm"] for x in rc), 2),
            n_segs_ge8=sum(1 for x in rc if x["length_cm"] >= 8.0),
            max_cm=round(max((x["length_cm"] for x in rc), default=0.0), 2),
            chrs=len({x["chrom"] for x in rc}),
        ))
    write_tsv(OUT / "stage1_positive_controls.tsv", ctrl_sum)
    assert next(x["sum_cm_ge4"] for x in ctrl_sum if x["control"] == "I14852TW_x_ROQ7_tarrega_erfurt") >= 1100.0
    assert next(x["sum_cm_ge4"] for x in ctrl_sum if x["control"] == "I11095_x_I11094_ottoman_close_rel") >= 1800.0
    assert next(x["sum_cm_ge4"] for x in ctrl_sum if x["control"] == "I20705_x_I20703_soqotra_rel") >= 100.0

    # 3. Annotate high-cov & clean flags on all segments
    for r in all_segs:
        l_hc = sample_gp99[r["levant_id"]] >= 0.70
        m_hc = sample_gp99[r["mj_id"]] >= 0.70 and r["mj_is_replicate"] == 0
        r["levant_gp99"] = round(sample_gp99[r["levant_id"]], 4)
        r["mj_gp99"] = round(sample_gp99[r["mj_id"]], 4)
        r["both_high_cov"] = int(l_hc and m_hc)
        r["dense_clean"] = int(
            r["both_high_cov"] == 1 and r["snps_per_cm"] >= 150.0
            and r["centromere"] == 0 and r["mhc_hla"] == 0
        )
        r["euchromatic_clean"] = int(r["dense_clean"] == 1 and r["segdup_pileup"] == 0)

    all_segs.sort(key=lambda r: (-r["euchromatic_clean"], -r["dense_clean"], -r["length_cm"], r["chrom"], r["start_bp"], r["levant_id"], r["mj_id"]))
    write_tsv(OUT / "stage1_levant_mj35_segments.tsv", all_segs,
              list(all_segs[0].keys()) if all_segs else ["levant_id", "mj_id", "chrom", "length_cm"])

    # 4. Cluster euchromatic_clean segments by (levant_id, chrom, overlapping interval)
    euch_segs = [r for r in all_segs if r["euchromatic_clean"] == 1]
    by_lc = defaultdict(list)
    for r in euch_segs:
        by_lc[(r["levant_id"], r["chrom"])].append(r)

    raw_clusters = []
    for (anc, chrom), segs in sorted(by_lc.items()):
        segs.sort(key=lambda x: (x["start_bp"], x["end_bp"]))
        cur = [segs[0]]
        cur_end = segs[0]["end_bp"]
        for s in segs[1:]:
            if s["start_bp"] <= cur_end:
                cur.append(s)
                cur_end = max(cur_end, s["end_bp"])
            else:
                raw_clusters.append((anc, chrom, cur))
                cur = [s]
                cur_end = s["end_bp"]
        raw_clusters.append((anc, chrom, cur))

    # Build candidate cluster specs for Stage 1B expansion:
    # Keep all euchromatic clusters with >= 2 high-cov MJ carriers OR max_len >= 5.0 cM OR R3473.SG chr9!
    cand_clusters = []
    for idx_c, (anc, chrom, segs) in enumerate(raw_clusters, 1):
        m_ids = sorted({x["mj_id"] for x in segs})
        sites = sorted({x["mj_site"] for x in segs})
        max_len = max(x["length_cm"] for x in segs)
        # Intersection core if >= 2 segs overlap, else top segment
        s_inter = max(x["start_bp"] for x in segs)
        e_inter = min(x["end_bp"] for x in segs)
        if e_inter - s_inter < 500_000:
            top_s = max(segs, key=lambda x: x["length_cm"])
            s_inter, e_inter = top_s["start_bp"], top_s["end_bp"]
        raw_vals = [float(x["raw2m_ratio"]) for x in segs if x["raw2m_ratio"] != "NA"]
        tv_vals = [float(x["raw2m_tv_ratio"]) for x in segs if x["raw2m_tv_ratio"] != "NA"]
        qualify = (len(m_ids) >= 2) or (max_len >= 5.0) or (anc == "R3473.SG" and chrom == 9)
        if qualify:
            cand_clusters.append(dict(
                cluster_id=f"CL{chrom:02d}_{anc.split('.')[0]}_{s_inter//1_000_000}Mb",
                levant_id=anc, levant_era=ANCIENT_10_META[anc][1], chrom=chrom,
                core_start_bp=s_inter, core_end_bp=e_inter,
                union_start_bp=min(x["start_bp"] for x in segs),
                union_end_bp=max(x["end_bp"] for x in segs),
                n_hc_mj_ge4=len(m_ids), n_mj_sites_ge4=len(sites),
                mj_sites=",".join(sites), mj_carriers_ge4=",".join(m_ids),
                max_len_cm=round(max_len, 3),
                min_raw2m_ratio=round(min(raw_vals), 4) if raw_vals else "NA",
                min_raw2m_tv=round(min(tv_vals), 4) if tv_vals else "NA",
            ))

    # Deduplicate cluster_id if two clusters fall in same Mb
    seen_cid = Counter()
    for cl in cand_clusters:
        cid = cl["cluster_id"]
        seen_cid[cid] += 1
        if seen_cid[cid] > 1:
            cl["cluster_id"] = f"{cid}_{seen_cid[cid]}"

    # Stage 1B: Expand carrier clouds (all 35 MJ + all 159 modern Study 52 .DG) & MJ-to-MJ extension lengths!
    mod_pop_map = {r["genetic_id"].strip(): r["pop"].strip() for r in read_tsv(MODERN_ROSTER) if r["genetic_id"].strip() not in DROP_SGDP_DUPS}
    by_chr_cl = defaultdict(list)
    for cl in cand_clusters:
        by_chr_cl[cl["chrom"]].append(cl)

    print(f"Stage 1B: expanding {len(cand_clusters)} candidate clusters across {len(by_chr_cl)} chrs vs 35 MJ + 159 modern .DG...", flush=True)
    exp_tasks = [(c, clist, str(tmp_dir), mod_pop_map, sample_gp99) for c, clist in sorted(by_chr_cl.items())]
    all_carriers, all_mj_pairs = [], []
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(8, max(1, len(exp_tasks)))) as ex:
        for chrom, crows, mprows in ex.map(expand_cluster_chr, exp_tasks):
            all_carriers.extend(crows)
            all_mj_pairs.extend(mprows)

    # Enrich cluster summary with expanded carrier counts and MJ-to-MJ max extension
    by_cl_car = defaultdict(list)
    for r in all_carriers:
        by_cl_car[r["cluster_id"]].append(r)
    by_cl_mp = defaultdict(list)
    for r in all_mj_pairs:
        by_cl_mp[r["cluster_id"]].append(r)

    for cl in cand_clusters:
        cid = cl["cluster_id"]
        cars = by_cl_car[cid]
        mj_c = [x for x in cars if x["carrier_group"] in ("Erfurt_1300", "Tarrega_1348", "Norwich_1190") and x["carrier_id"] != "I14852.AG"]
        mj_sites_exp = sorted({x["carrier_group"] for x in mj_c})
        mod_c = [x for x in cars if x["carrier_group"].startswith("Mod_")]
        mod_lev = [x for x in mod_c if x["carrier_group"] in ("Mod_Palestinian", "Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan")]
        mod_ceu = [x for x in mod_c if x["carrier_group"] == "Mod_CEU"]
        mps = by_cl_mp[cid]
        cross_mps = [x for x in mps if x["cross_site"] == 1]
        cl["exp_mj_carriers"] = len(mj_c)
        cl["exp_mj_sites"] = len(mj_sites_exp)
        cl["exp_mj_sites_list"] = ",".join(mj_sites_exp)
        cl["exp_mod_levant_carriers"] = len(mod_lev)
        cl["exp_mod_all_carriers"] = len(mod_c)
        cl["exp_mod_ceu_carriers"] = len(mod_ceu)
        cl["exp_mod_levant_list"] = ",".join(f"{x['carrier_id']}({x['carrier_group'][4:]})" for x in mod_lev[:10])
        cl["mj_mj_max_cm"] = round(max((x["length_cm"] for x in mps), default=0.0), 3)
        cl["mj_mj_cross_site_max_cm"] = round(max((x["length_cm"] for x in cross_mps), default=0.0), 3)
        cl["mj_mj_cross_site_pairs"] = len(cross_mps)

    cand_clusters.sort(key=lambda r: (-r["exp_mj_sites"], -r["exp_mj_carriers"], -r["exp_mod_levant_carriers"], -r["max_len_cm"], r["cluster_id"]))
    all_carriers.sort(key=lambda r: (r["cluster_id"], -r["ancibd_len_cm"], r["core_oh_pct"], r["carrier_id"]))
    all_mj_pairs.sort(key=lambda r: (r["cluster_id"], -r["cross_site"], -r["length_cm"], r["mj1"], r["mj2"]))

    write_tsv(OUT / "stage1_multicarrier_clusters.tsv", cand_clusters,
              list(cand_clusters[0].keys()) if cand_clusters else ["cluster_id", "levant_id", "chrom"])
    write_tsv(OUT / "stage1_cluster_carriers.tsv", all_carriers,
              list(all_carriers[0].keys()) if all_carriers else ["cluster_id", "carrier_id"])
    write_tsv(OUT / "stage1_cluster_mj_extensions.tsv", all_mj_pairs,
              list(all_mj_pairs[0].keys()) if all_mj_pairs else ["cluster_id", "mj1", "mj2", "length_cm"])

    shutil.rmtree(tmp_dir, ignore_errors=True)

    print(f"\n=== STAGE 1 COMPLETE in {time.monotonic() - t_start:.1f}s ===", flush=True)
    print(f"Positive controls: {ctrl_sum}", flush=True)
    print(f"Total 10x35 raw segs >=4cM: {len(all_segs)} | dense_clean: {sum(r['dense_clean'] for r in all_segs)} | euchromatic_clean: {len(euch_segs)}", flush=True)
    print(f"Candidate clusters expanded: {len(cand_clusters)} | carriers: {len(all_carriers)} | MJ-MJ extensions: {len(all_mj_pairs)}", flush=True)
    for cl in cand_clusters[:15]:
        print(f"  {cl['cluster_id']:24s} {cl['levant_era']:18s} max={cl['max_len_cm']:5.2f}cM mj_sites={cl['exp_mj_sites']}({cl['exp_mj_carriers']}) modLev={cl['exp_mod_levant_carriers']} ceu={cl['exp_mod_ceu_carriers']} raw={cl['min_raw2m_ratio']}/{cl['min_raw2m_tv']} mj_ext={cl['mj_mj_cross_site_max_cm']}cM", flush=True)


if __name__ == "__main__":
    main()
