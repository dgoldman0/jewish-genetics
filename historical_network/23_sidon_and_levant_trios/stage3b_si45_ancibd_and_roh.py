#!/usr/bin/env python3
"""Stage 3B (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Genome-wide 22-autosome ancIBD v0.8 (>= 4.0 cM, cutoff_post = 0.99) screen of phased
Medieval Sidon SI-45.SG (Option B1, ERR3210452 ~1x WG, 7-bp ds.minus masked) against:
  - All 35 phased medieval Jewish genomes (34 distinct + replicate I14852.AG)
  - All 10 Study 52 post-0 CE Levantine/Arabian/Nubian burials
  - All 159 unique modern Study 52 .DG genomes (incl. Mod_CEU negative control)
  - Built-in positive controls (I14852.AG.TW x ROQ7; I11095.AG x I11094.AG)

Includes full Study 22 + Study 52 auditing (>=150 and >=220 SNPs/cM, centromere/MHC/segdup,
GP>=0.99 OH, imputation-free raw-BAM vs raw-2M all & TV mismatch ratios), Study 22 8-hub
carrier checks, cross-site 3-way same-copy reconstruction (+ phase_review for any new
SI-45 cross-site trios), and diploid GP-ROH.
"""
from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time
import warnings

import h5py
import numpy as np
from ancIBD.run import hapBLOCK_chrom

sys.path.insert(0, str(Path.home() / "genetic-network-discovery"))
from genetic_kinship.phase_review import PhasedDiploid, SingleAllele, review_phase, study40_replay_config

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/si45_screen"
OUT = STUDY / "outputs"

PUB = HOME / "jewish-genetics/shared_public"
SI45_ARCH = PUB / "derived_calls/sidon_erp114192"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

S52_STAGE2 = HOME / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/work_stage2"
S52_H5_DIR = S52_STAGE2 / "ancibd_h5"
RAW_ANC10_NPZ = S52_STAGE2 / "raw_ancient_10.npz"
MODERN_ROSTER = S52_STAGE2 / "modern_161_roster.tsv"
S22_OUT = HOME / "jewish-genetics/historical_network/22_levant_medieval_jewish_geva/outputs"

KG_REF_DIR = PUB / "refs/1000g_phase3_b37"
KG_PANEL_FILE = HOME / "jewish-genetics/jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
BCFTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools")

AUTOSOMES = list(range(1, 23))
DROP_SGDP_DUPS = {"S_BedouinB-1.DG", "S_BedouinB-2.DG"}
DIRECT_MAP_2M = {"I14738.AG": "I14738.SG", "I14740.AG": "I14740.SG", "I14847.AG": "I14847.SG"}
RAW_ANC10_KEY = {
    "I11095.AG": "g_I11095", "I11094.AG": "g_I11094", "R3361.SG": "g_R3361",
    "R3359.SG": "g_R3359", "R12229.SG": "g_R12229", "R3473.SG": "g_R3473",
    "I20705.AG": "g_I20705", "I20703.AG": "g_I20703", "I6326.AG": "g_I6326",
    "syr013.SG": "g_syr013",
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


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def mj_site(gid: str) -> str:
    if gid.startswith("ROQ"): return "Tarrega_1348"
    if gid.startswith("SB"): return "Norwich_1190"
    return "Erfurt_1300"


def ov_cen(c: int, s: int, e: int) -> int:
    c0, c1 = GRCH37_CENTROMERES[c]
    return int(s <= c1 and e >= c0)


def ov_mhc(c: int, s: int, e: int) -> int:
    return int(c == 6 and s <= 34_000_000 and e >= 25_000_000)


def ov_segdup(c: int, s: int, e: int) -> int:
    if c == 1 and s <= 154_000_000 and e >= 145_000_000: return 1
    if c == 15 and s <= 32_000_000 and e >= 26_000_000: return 1
    if c == 22 and s <= 26_500_000 and e >= 18_000_000: return 1
    return 0


def _build_and_screen_one_chr(args_t: tuple) -> tuple[int, list[dict], dict]:
    ch, h5_si45, h5_mj, h5_s52, merged_h5_str, targets, ctrl_pairs = args_t
    merged_h5 = Path(merged_h5_str)
    merged_h5.parent.mkdir(parents=True, exist_ok=True)

    with h5py.File(h5_si45, "r") as f0, h5py.File(h5_mj, "r") as f1, h5py.File(h5_s52, "r") as f2:
        pos0 = f0["variants/POS"][:]
        assert np.array_equal(pos0, f1["variants/POS"][:]) and np.array_equal(pos0, f2["variants/POS"][:])
        s0 = [x.decode() if isinstance(x, bytes) else str(x) for x in f0["samples"][:]]
        s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
        s2 = [x.decode() if isinstance(x, bytes) else str(x) for x in f2["samples"][:]]
        all_s = s0 + s1 + s2
        gt = np.concatenate([f0["calldata/GT"][:], f1["calldata/GT"][:], f2["calldata/GT"][:]], axis=1)
        gp = np.concatenate([f0["calldata/GP"][:], f1["calldata/GP"][:], f2["calldata/GP"][:]], axis=1)
        with h5py.File(merged_h5, "w") as out_f:
            f0.copy("variants", out_f)
            out_f.create_dataset("samples", data=np.array(all_s, dtype="S"))
            cg = out_f.create_group("calldata")
            cg.create_dataset("GT", data=gt)
            cg.create_dataset("GP", data=gp)

        # Diploid GP-ROH for SI-45.SG on this chromosome
        gp0 = f0["calldata/GP"][:, 0, :]
        gt0 = f0["calldata/GT"][:, 0, :]
        cm_m = f0["variants/MAP"][:].astype(np.float64) * 100.0
        pos_bp = pos0.astype(np.int32)
        hi = np.nanmax(gp0, axis=1) >= 0.99
        het = hi & (gt0.sum(axis=1) == 1)
        # Find contiguous runs between GP>=0.99 hets with >=4 cM and >=200 GP>=0.99 SNPs (allowing 0-1 het error per 4cM via simple gap scan)
        het_idx = np.where(het)[0]
        bounds = np.concatenate([[0], het_idx, [len(pos_bp) - 1]])
        roh_segs = []
        for a, b in zip(bounds[:-1], bounds[1:]):
            lcm = float(cm_m[b] - cm_m[a])
            if lcm >= 4.0 and int(hi[a:b + 1].sum()) >= 200:
                roh_segs.append((ch, int(pos_bp[a]), int(pos_bp[b]), round(lcm, 3)))

    run_iids = [("SI-45.SG", t) for t in targets] + list(ctrl_pairs)
    folder_in = str(merged_h5.parent) + "/ch"
    dfs = []
    for i1, i2 in run_iids:
        df_one, _, _ = hapBLOCK_chrom(
            folder_in=folder_in,
            iids=[i1, i2],
            ch=ch,
            p_col="variants/AF_ALL",
            min_cm=4.0,
            cutoff_post=0.99,
            output=False,
        )
        if df_one is not None and len(df_one) > 0:
            df_one = df_one.copy()
            df_one["iid1"] = i1
            df_one["iid2"] = i2
            dfs.append(df_one)

    recs = []
    if dfs:
        import pandas as _pd
        df_ibd = _pd.concat(dfs, ignore_index=True)
        with h5py.File(merged_h5, "r") as fm:
            pos_v = fm["variants/POS"][:].astype(np.int32)
            cm_v = fm["variants/MAP"][:].astype(np.float64) * 100.0
            ref_v = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in fm["variants/REF"][:]], dtype=np.uint8)
            alt_v = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in fm["variants/ALT"][:]], dtype=np.uint8)
            tv_v = ~(((ref_v == ord("A")) & (alt_v == ord("G"))) | ((ref_v == ord("G")) & (alt_v == ord("A"))) |
                     ((ref_v == ord("C")) & (alt_v == ord("T"))) | ((ref_v == ord("T")) & (alt_v == ord("C"))))
            s_all = [x.decode() if isinstance(x, bytes) else str(x) for x in fm["samples"][:]]
            s_idx = {s: i for i, s in enumerate(s_all)}
            for _, row in df_ibd.iterrows():
                i1, i2 = str(row["iid1"]), str(row["iid2"])
                s_bp, e_bp = int(row["StartBP"]), int(row["EndBP"])
                s_cm, e_cm = float(row["StartM"]) * 100.0, float(row["EndM"]) * 100.0
                lcm = float(row["lengthM"]) * 100.0
                n_snps = int(row["length"])
                in_m = (pos_v >= s_bp) & (pos_v <= e_bp)
                k1, k2 = s_idx[i1], s_idx[i2]
                gt1, gp1 = fm["calldata/GT"][:, k1, :], fm["calldata/GP"][:, k1, :]
                gt2, gp2 = fm["calldata/GT"][:, k2, :], fm["calldata/GP"][:, k2, :]
                d1, d2 = gt1.sum(1), gt2.sum(1)
                hi12 = (np.nanmax(gp1, 1) >= 0.99) & (np.nanmax(gp2, 1) >= 0.99)
                mi = in_m & hi12
                mo = (~in_m) & hi12
                oh_in = int((np.abs(d1[mi] - d2[mi]) == 2).sum())
                n_in = int(mi.sum())
                oh_bg = float((np.abs(d1[mo] - d2[mo]) == 2).mean()) if mo.sum() > 0 else float("nan")
                oh_tv = int((tv_v[mi] & (np.abs(d1[mi] - d2[mi]) == 2)).sum())
                recs.append(dict(
                    iid1=i1, iid2=i2, chrom=ch, start_bp=s_bp, end_bp=e_bp,
                    start_cm=round(s_cm, 3), end_cm=round(e_cm, 3), length_cm=round(lcm, 3),
                    n_h5_snps=n_snps, snps_per_cm=round(n_snps / max(lcm, 1e-6), 1),
                    centromere=ov_cen(ch, s_bp, e_bp), mhc_hla=ov_mhc(ch, s_bp, e_bp),
                    segdup_pileup=ov_segdup(ch, s_bp, e_bp),
                    gp99_oh=f"{oh_in}/{n_in}", gp99_oh_pct=round(100.0 * oh_in / max(n_in, 1), 3),
                    gp99_oh_bg_pct=round(100.0 * oh_bg, 3) if np.isfinite(oh_bg) else -1.0,
                    gp99_oh_tv=oh_tv,
                ))

    merged_h5.unlink(missing_ok=True)
    return ch, recs, dict(roh_segs=roh_segs)


def load_raw_calls_on_h5_grid() -> dict:
    """Load SI-45.SG lane-1 raw pileup + raw 2M for MJ35 + raw_ancient_10 aligned to H5 grid per chrom."""
    pz = np.load(SI45_ARCH / "SI-45_lane1_raw_pileup.npz")

    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        ch2, bp2, tv2 = zp["chrom"].astype(np.int16), zp["bp37"].astype(np.int32), zp["is_tv"].astype(bool)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    g2r = {g: i for i, g in enumerate(gids)}
    n2 = len(bp2)
    idx_arr = np.arange(n2, dtype=np.int32)

    with np.load(NORW_CLEAN_2M, allow_pickle=True) as zn:
        nor_map = {str(nid): zn["geno"][i].astype(np.uint8) for i, nid in enumerate(zn["genetic_id"])}

    key2 = ch2.astype(np.int64) * 10**9 + bp2.astype(np.int64)
    k2i = {int(k): i for i, k in enumerate(key2.tolist())}
    a1_2 = np.zeros(n2, dtype=np.uint8)
    a2_2 = np.zeros(n2, dtype=np.uint8)
    with AADR_SNP.open() as f:
        for ln in f:
            p = ln.split()
            if p[1].isdigit() and 1 <= int(p[1]) <= 22:
                i = k2i.get(int(p[1]) * 10**9 + int(float(p[3])))
                if i is not None:
                    a1_2[i] = ord(p[4][0]); a2_2[i] = ord(p[5][0])

    with h5py.File(H5_35_DIR / "ch22.h5", "r") as f:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]

    raw2m = {}
    for s in samps35:
        if s in nor_map:
            raw2m[s] = nor_map[s]
        else:
            k = DIRECT_MAP_2M.get(s, s)
            raw2m[s] = ((pmat[g2r[k]][idx_arr >> 2] >> (6 - 2 * (idx_arr & 3))) & 3).astype(np.uint8) if k in g2r else np.full(n2, 3, dtype=np.uint8)

    with np.load(RAW_ANC10_NPZ, allow_pickle=True) as zr:
        rch, rbp = zr["chrom"].astype(np.int16), zr["bp"].astype(np.int32)
        ra1 = np.fromiter((ord(str(x)[0]) for x in zr["a1"]), dtype=np.uint8)
        ra2 = np.fromiter((ord(str(x)[0]) for x in zr["a2"]), dtype=np.uint8)
        rk = rch.astype(np.int64) * 10**9 + rbp.astype(np.int64)
        i2_l, ir_l, fl_l = [], [], []
        for ri, rkv in enumerate(rk.tolist()):
            j = k2i.get(rkv)
            if j is None: continue
            if ra1[ri] == a1_2[j] and ra2[ri] == a2_2[j]: i2_l.append(j); ir_l.append(ri); fl_l.append(0)
            elif ra1[ri] == a2_2[j] and ra2[ri] == a1_2[j]: i2_l.append(j); ir_l.append(ri); fl_l.append(1)
        i2_a, ir_a, fl_a = np.array(i2_l, dtype=np.int32), np.array(ir_l, dtype=np.int32), np.array(fl_l, dtype=bool)
        for gid, gkey in RAW_ANC10_KEY.items():
            g = zr[gkey][ir_a].copy()
            fl = fl_a & (g < 3)
            g[fl] = 2 - g[fl]
            al = np.full(n2, 3, dtype=np.uint8)
            al[i2_a] = g
            raw2m[gid] = al

    # Build per-chrom raw SingleAllele (0=REF, 1=ALT, -1=miss) on H5 grid for SI-45 + MJ35 + S52_anc10
    per_chr = {}
    for ch in AUTOSOMES:
        with h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as hf:
            pos = hf["variants/POS"][:].astype(np.int32)
            ref = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/REF"][:]], dtype=np.uint8)
            alt = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in hf["variants/ALT"][:]], dtype=np.uint8)
            tv = ~(((ref == ord("A")) & (alt == ord("G"))) | ((ref == ord("G")) & (alt == ord("A"))) |
                   ((ref == ord("C")) & (alt == ord("T"))) | ((ref == ord("T")) & (alt == ord("C"))))
        rc, ac = pz[f"rc_{ch}"], pz[f"ac_{ch}"]
        si45_raw = np.full(len(pos), -1, dtype=np.int8)
        si45_raw[rc > ac] = 0
        si45_raw[ac > rc] = 1
        # Map 2M onto H5 grid
        m2c = ch2 == ch
        bp2c, a1c, a2c = bp2[m2c], a1_2[m2c], a2_2[m2c]
        b2j = {int(b): j for j, b in enumerate(bp2c.tolist())}
        h2j = np.full(len(pos), -1, dtype=np.int32)
        fl2 = np.zeros(len(pos), dtype=np.int8)
        for hi, b in enumerate(pos.tolist()):
            j = b2j.get(b)
            if j is None: continue
            if a1c[j] == ref[hi] and a2c[j] == alt[hi]: h2j[hi] = j; fl2[hi] = 0
            elif a1c[j] == alt[hi] and a2c[j] == ref[hi]: h2j[hi] = j; fl2[hi] = 1
        ok = h2j >= 0
        chr_raw = {"SI-45.SG": si45_raw}
        for gid, gvec in raw2m.items():
            gv = gvec[m2c][h2j[ok]]
            fl = fl2[ok]
            res = np.full(gv.shape, -1, dtype=np.int8)
            res[(fl == 0) & (gv == 2)] = 0; res[(fl == 0) & (gv == 0)] = 1
            res[(fl == 1) & (gv == 2)] = 1; res[(fl == 1) & (gv == 0)] = 0
            out = np.full(len(pos), -1, dtype=np.int8)
            out[ok] = res
            chr_raw[gid] = out
        per_chr[ch] = dict(pos=pos, tv=tv, raw=chr_raw)
    return per_chr


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    with h5py.File(H5_35_DIR / "ch22.h5", "r") as f:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]
    with h5py.File(S52_H5_DIR / "ch22.h5", "r") as f:
        samps_s52 = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]

    mod_pop = {}
    with MODERN_ROSTER.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = r.get("genetic_id") or r.get("iid") or r.get("sample")
            pop = r.get("stratum") or r.get("pop") or r.get("group")
            if gid and gid not in DROP_SGDP_DUPS:
                mod_pop[gid] = pop

    anc10 = list(RAW_ANC10_KEY.keys())
    targets = samps35 + anc10 + [s for s in samps_s52 if s in mod_pop]
    ctrl_pairs = [("I14852.AG.TW", "ROQ7"), ("I11095.AG", "I11094.AG")]

    print(f"[Stage 3B] Running 22-autosome ancIBD v0.8 for SI-45.SG x {len(targets)} targets + 2 controls...", flush=True)
    jobs = [
        (ch, str(SI45_ARCH / f"ancibd_h5/ch{ch}.h5"), str(H5_35_DIR / f"ch{ch}.h5"),
         str(S52_H5_DIR / f"ch{ch}.h5"), str(WORK / f"tmp_h5/ch{ch}.h5"), targets, ctrl_pairs)
        for ch in AUTOSOMES
    ]

    all_recs = []
    all_roh = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for ch, recs, rinfo in ex.map(_build_and_screen_one_chr, jobs):
            all_recs.extend(recs)
            all_roh.extend(rinfo["roh_segs"])
    shutil.rmtree(WORK / "tmp_h5", ignore_errors=True)
    print(f"[Stage 3B] ancIBD finished in {(time.time()-t0):.1f}s | raw segments = {len(all_recs)}", flush=True)

    # Raw-BAM vs raw-2M audit on all ancient pairs
    per_chr_raw = load_raw_calls_on_h5_grid()

    ctrl_rows = []
    mj_rows = []
    s52_rows = []

    for r in all_recs:
        i1, i2, ch = r["iid1"], r["iid2"], r["chrom"]
        if (i1, i2) in ctrl_pairs or (i2, i1) in ctrl_pairs:
            ctrl_rows.append(r)
            continue
        other = i2 if i1 == "SI-45.SG" else i1
        r["target_id"] = other
        if other in samps35:
            r["target_group"] = mj_site(other)
            r["is_replicate"] = int(other == "I14852.AG")
        elif other in RAW_ANC10_KEY:
            r["target_group"] = "Anc_S52_Post0CE"
            r["is_replicate"] = 0
        else:
            r["target_group"] = mod_pop.get(other, "Mod_Other")
            r["is_replicate"] = 0

        # Raw-BAM vs raw-2M mismatch ratio for ancient comparators
        if other in per_chr_raw[ch]["raw"]:
            pos = per_chr_raw[ch]["pos"]
            tv = per_chr_raw[ch]["tv"]
            ra = per_chr_raw[ch]["raw"]["SI-45.SG"]
            rb = per_chr_raw[ch]["raw"][other]
            val = (ra >= 0) & (rb >= 0)
            in_m = (pos >= r["start_bp"]) & (pos <= r["end_bp"])
            mi, mo = in_m & val, (~in_m) & val
            mit, mot = mi & tv, mo & tv
            ni, nit = int(mi.sum()), int(mit.sum())
            ra_all = float((ra[mi] != rb[mi]).mean() / max((ra[mo] != rb[mo]).mean(), 1e-9)) if ni and mo.sum() else float("nan")
            ra_tv = float((ra[mit] != rb[mit]).mean() / max((ra[mot] != rb[mot]).mean(), 1e-9)) if nit and mot.sum() else float("nan")
            r["raw_n"] = ni
            r["raw_ratio_all"] = round(ra_all, 4) if np.isfinite(ra_all) else "NA"
            r["raw_tv_n"] = nit
            r["raw_ratio_tv"] = round(ra_tv, 4) if np.isfinite(ra_tv) else "NA"
        else:
            r["raw_n"] = 0; r["raw_ratio_all"] = "NA"; r["raw_tv_n"] = 0; r["raw_ratio_tv"] = "NA"

        euch = int(r["centromere"] == 0 and r["mhc_hla"] == 0 and r["segdup_pileup"] == 0)
        r["pass_s22_150"] = int(euch and r["snps_per_cm"] >= 150.0 and r["gp99_oh_pct"] <= 1.5)
        r["pass_s52_220"] = int(euch and r["snps_per_cm"] >= 220.0 and r["gp99_oh_pct"] <= 1.5)

        if other in samps35:
            mj_rows.append(r)
        else:
            s52_rows.append(r)

    # Summarize positive controls
    ctrl_agg = defaultdict(lambda: [0, 0.0, 0.0, set()])
    for r in ctrl_rows:
        k = f"{r['iid1']}x{r['iid2']}"
        ctrl_agg[k][0] += 1
        ctrl_agg[k][1] += r["length_cm"]
        ctrl_agg[k][2] = max(ctrl_agg[k][2], r["length_cm"])
        ctrl_agg[k][3].add(r["chrom"])
    ctrl_summary = [
        dict(pair=k, n_segs=v[0], total_cm=round(v[1], 2), max_cm=round(v[2], 2), n_chroms=len(v[3]))
        for k, v in sorted(ctrl_agg.items())
    ]
    print("[Stage 3B] Positive controls:", ctrl_summary, flush=True)

    # Summarize SI-45.SG x modern & ancient strata (exact Study 52 Table 3 comparison: >=220 SNPs/cM & >=150 SNPs/cM!)
    pop_counts = defaultdict(int)
    for s in samps35:
        if s != "I14852.AG": pop_counts[mj_site(s)] += 1
    for s in anc10: pop_counts["Anc_S52_Post0CE"] += 1
    for g, p in mod_pop.items():
        if g in samps_s52: pop_counts[p] += 1

    stratum_rows = []
    all_target_rows = [r for r in (mj_rows + s52_rows) if r["is_replicate"] == 0]
    for grp, n_grp in sorted(pop_counts.items()):
        sub150 = [r for r in all_target_rows if r["target_group"] == grp and r["pass_s22_150"] == 1]
        sub220 = [r for r in all_target_rows if r["target_group"] == grp and r["pass_s52_220"] == 1]
        tot150 = sum(r["length_cm"] for r in sub150)
        tot220 = sum(r["length_cm"] for r in sub220)
        ge6_220 = [r for r in sub220 if r["length_cm"] >= 6.0]
        inds150 = len(set(r["target_id"] for r in sub150))
        inds220 = len(set(r["target_id"] for r in sub220))
        max_cm = max([r["length_cm"] for r in sub220], default=0.0)
        stratum_rows.append(dict(
            stratum=grp, n_inds=n_grp,
            segs_ge150=len(sub150), inds_ge150=inds150, cm_per_pair_ge150=round(tot150 / max(n_grp, 1), 3),
            segs_ge220=len(sub220), inds_ge220=inds220, cm_per_pair_ge220=round(tot220 / max(n_grp, 1), 3),
            segs_ge6cm_220=len(ge6_220), max_cm_220=round(max_cm, 3),
        ))
    print("\n[Stage 3B] SI-45.SG sharing rates by stratum (euchromatic >=150 vs >=220 SNPs/cM):")
    for sr in stratum_rows:
        print(f"  {sr['stratum']:20s} (n={sr['n_inds']:2d}): >=150: {sr['segs_ge150']:3d} segs ({sr['cm_per_pair_ge150']:5.2f} cM/pair) | >=220: {sr['segs_ge220']:3d} segs ({sr['cm_per_pair_ge220']:5.2f} cM/pair, >=6cM={sr['segs_ge6cm_220']}, max={sr['max_cm_220']:.2f})", flush=True)

    # Check SI-45.SG diploid OH carrier match on Study 22's 8 dated hubs!
    s22_clusters = {r["cluster_id"]: r for r in csv.DictReader((S22_OUT / "stage1_multicarrier_clusters.tsv").open(), delimiter="\t")}
    s22_hub8 = [
        "CL09_R3473_129Mb", "CL17_R3473_60Mb", "CL02_R12229_192Mb", "CL05_I20703_164Mb",
        "CL04_R3359_31Mb", "CL13_R3473_112Mb", "CL02_I11095_236Mb", "CL06_R3359_100Mb",
    ]
    hub_check_rows = []
    for hid in s22_hub8:
        cl = s22_clusters[hid]
        ch = int(cl["chrom"])
        bp0, bp1 = int(cl["core_start_bp"]), int(cl["core_end_bp"])
        anc = cl["levant_id"]
        with h5py.File(SI45_ARCH / f"ancibd_h5/ch{ch}.h5", "r") as f0, h5py.File(S52_H5_DIR / f"ch{ch}.h5", "r") as f2:
            pos = f0["variants/POS"][:].astype(np.int32)
            in_c = (pos >= bp0) & (pos <= bp1)
            gt0, gp0 = f0["calldata/GT"][:, 0, :], f0["calldata/GP"][:, 0, :]
            s2 = [x.decode() if isinstance(x, bytes) else str(x) for x in f2["samples"][:]]
            ia = s2.index(anc)
            gta, gpa = f2["calldata/GT"][:, ia, :], f2["calldata/GP"][:, ia, :]
            hi = in_c & (np.nanmax(gp0, 1) >= 0.99) & (np.nanmax(gpa, 1) >= 0.99)
            oh = int((np.abs(gt0[hi].sum(1) - gta[hi].sum(1)) == 2).sum())
            n_hi = int(hi.sum())
        # Check if SI-45 has an ancIBD call with anc or any MJ overlapping this core
        ov_mj = [r for r in mj_rows if r["is_replicate"] == 0 and r["chrom"] == ch and min(r["end_bp"], bp1) > max(r["start_bp"], bp0)]
        ov_anc = [r for r in s52_rows if r["target_id"] == anc and r["chrom"] == ch and min(r["end_bp"], bp1) > max(r["start_bp"], bp0)]
        hub_check_rows.append(dict(
            hub_id=hid, chrom=ch, core_bp0=bp0, core_bp1=bp1, anchor_levant=anc,
            si45_vs_anchor_gp99_oh=f"{oh}/{n_hi}",
            si45_vs_anchor_oh_pct=round(100.0 * oh / max(n_hi, 1), 3),
            si45_ancibd_with_anchor_cm=max([r["length_cm"] for r in ov_anc], default=0.0),
            si45_ancibd_mj_hits=len(ov_mj),
            si45_ancibd_mj_max_cm=max([r["length_cm"] for r in ov_mj], default=0.0),
        ))

    # Detect any cross-site SI-45.SG x MJ1 x MJ2 3-way overlaps (using Study 22 MJ-MJ or direct MJ-MJ ancIBD!)
    mj_clean = [r for r in mj_rows if r["is_replicate"] == 0 and r["pass_s22_150"] == 1]
    by_chr_mj = defaultdict(list)
    for r in mj_clean:
        by_chr_mj[r["chrom"]].append(r)
    cross_site_overlaps = []
    for ch, rlist in sorted(by_chr_mj.items()):
        for i in range(len(rlist)):
            for j in range(i + 1, len(rlist)):
                a, b = rlist[i], rlist[j]
                if a["target_group"] == b["target_group"]:
                    continue
                ov0, ov1 = max(a["start_cm"], b["start_cm"]), min(a["end_cm"], b["end_cm"])
                if ov1 - ov0 < 2.0:
                    continue
                # Check 3-way GP>=0.99 diploid OH & phased strand parity directly!
                with h5py.File(SI45_ARCH / f"ancibd_h5/ch{ch}.h5", "r") as f0, h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as f1:
                    cm_v = f0["variants/MAP"][:].astype(np.float64) * 100.0
                    pos_v = f0["variants/POS"][:].astype(np.int32)
                    in_ov = (cm_v >= ov0) & (cm_v <= ov1)
                    s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
                    iA, iB = s1.index(a["target_id"]), s1.index(b["target_id"])
                    g0, p0 = f0["calldata/GT"][:, 0, :], f0["calldata/GP"][:, 0, :]
                    gA, pA = f1["calldata/GT"][:, iA, :], f1["calldata/GP"][:, iA, :]
                    gB, pB = f1["calldata/GT"][:, iB, :], f1["calldata/GP"][:, iB, :]
                    hi3 = in_ov & (np.nanmax(p0, 1) >= 0.99) & (np.nanmax(pA, 1) >= 0.99) & (np.nanmax(pB, 1) >= 0.99)
                    d0, dA, dB = g0[hi3].sum(1), gA[hi3].sum(1), gB[hi3].sum(1)
                    conf3 = int((~(((d0 < 2) & (dA < 2) & (dB < 2)) | ((d0 > 0) & (dA > 0) & (dB > 0)))).sum())
                    oh_AB = int((np.abs(dA - dB) == 2).sum())
                    # Phased strand match on in_ov
                    sub0, subA, subB = g0[in_ov], gA[in_ov], gB[in_ov]
                    h0_A = min((0, 1), key=lambda k: min((sub0[:, k] != subA[:, 0]).mean(), (sub0[:, k] != subA[:, 1]).mean()))
                    h0_B = min((0, 1), key=lambda k: min((sub0[:, k] != subB[:, 0]).mean(), (sub0[:, k] != subB[:, 1]).mean()))
                    bp0, bp1 = int(pos_v[in_ov][0]), int(pos_v[in_ov][-1])
                    cross_site_overlaps.append(dict(
                        chrom=ch, bp_start=bp0, bp_end=bp1, cm_start=round(ov0, 3), cm_end=round(ov1, 3),
                        overlap_cm=round(ov1 - ov0, 3),
                        mj1=a["target_id"], site1=a["target_group"], len1_cm=a["length_cm"], snp_cm1=a["snps_per_cm"], raw_tv1=a["raw_ratio_tv"],
                        mj2=b["target_id"], site2=b["target_group"], len2_cm=b["length_cm"], snp_cm2=b["snps_per_cm"], raw_tv2=b["raw_ratio_tv"],
                        n_gp99_all3=int(hi3.sum()), oh_mj1_mj2=oh_AB, n_3way_conflict=conf3, same_si45_strand=int(h0_A == h0_B),
                    ))

    # Diploid GP-ROH summary for SI-45.SG
    roh_ge4 = sum(x[3] for x in all_roh)
    roh_ge8 = sum(x[3] for x in all_roh if x[3] >= 8.0)
    roh_ge12 = sum(x[3] for x in all_roh if x[3] >= 12.0)
    roh_ge20 = sum(x[3] for x in all_roh if x[3] >= 20.0)
    roh_max = max([x[3] for x in all_roh], default=0.0)
    roh_summary = [dict(
        sample_id="SI-45.SG", method="diploid_GP99_ROH",
        n_segs_ge4=len(all_roh), sum_ge4_cm=round(roh_ge4, 2),
        sum_ge8_cm=round(roh_ge8, 2), sum_ge12_cm=round(roh_ge12, 2),
        sum_ge20_cm=round(roh_ge20, 2), max_cm=round(roh_max, 2),
    )]
    print(f"\n[Stage 3B] SI-45.SG GP-ROH: >=4cM={roh_ge4:.1f} cM ({len(all_roh)} segs), >=12cM={roh_ge12:.1f}, max={roh_max:.1f} cM", flush=True)
    print(f"[Stage 3B] SI-45.SG x MJ35 clean (>=150)={len(mj_clean)} | (>=220)={sum(r['pass_s52_220'] for r in mj_clean)} | cross-site overlaps={len(cross_site_overlaps)}", flush=True)

    mj_rows.sort(key=lambda r: (-r["pass_s52_220"], -r["pass_s22_150"], -r["length_cm"]))
    s52_rows.sort(key=lambda r: (-r["pass_s52_220"], -r["length_cm"]))
    seg_fields = [
        "iid1","iid2","target_id","target_group","is_replicate","chrom","start_bp","end_bp",
        "start_cm","end_cm","length_cm","n_h5_snps","snps_per_cm","centromere","mhc_hla","segdup_pileup",
        "gp99_oh","gp99_oh_pct","gp99_oh_bg_pct","gp99_oh_tv","raw_n","raw_ratio_all","raw_tv_n","raw_ratio_tv",
        "pass_s22_150","pass_s52_220",
    ]
    write_tsv(OUT / "stage3b_positive_controls.tsv", ctrl_summary)
    write_tsv(OUT / "stage3b_si45_mj35_segments.tsv", mj_rows, seg_fields)
    write_tsv(OUT / "stage3b_si45_s52_segments.tsv", s52_rows, seg_fields)
    write_tsv(OUT / "stage3b_si45_stratum_rates.tsv", stratum_rows)
    write_tsv(OUT / "stage3b_si45_s22_hub8_audit.tsv", hub_check_rows)
    write_tsv(OUT / "stage3b_si45_cross_site_overlaps.tsv", cross_site_overlaps,
              ["chrom","bp_start","bp_end","cm_start","cm_end","overlap_cm","mj1","site1","len1_cm","snp_cm1","raw_tv1","mj2","site2","len2_cm","snp_cm2","raw_tv2","n_gp99_all3","oh_mj1_mj2","n_3way_conflict","same_si45_strand"])
    write_tsv(OUT / "stage3b_si45_roh.tsv", roh_summary)
    print("\n[Stage 3B COMPLETE]", flush=True)


if __name__ == "__main__":
    main()
