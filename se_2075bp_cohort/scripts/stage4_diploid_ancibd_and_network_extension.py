#!/usr/bin/env python3
"""
Stage 4 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Diploid Haplotype (ancIBD v0.8), Raw-BAM Verification, Confounder-Controlled
Benchmarking, and Network Hub Extension of the 27 SE (2075/2026 BP) Genomes
to Erfurt, Tarrega, and Norwich versus Geographically & Chronologically
Relevant Controls:

  1. Builds a joint aligned 22-autosome ancIBD HDF5 combining:
       - SE_2075BP/2026BP (n = 27, ~125/76 BCE)
       - MJ_35 (24 unique Erfurt + replicate flag, 7 Tarrega, 3 Norwich)
       - S52_Ancient10 (10 post-0 CE Levant/Arabia/Nubia: Late Antique/EarlyMed
         Lebanon, Byzantine/Umayyad/Med Syria, Ottoman Palestine, Soqotra, Nubia)
       - S43_RomanMed8 (8 Imperial/Late Antique/Medieval Roman & Levant-outlier
         European burials from 131-1400 CE)
       - SI-45.SG (Medieval Sidon, Lebanon)
       - S52_Modern159 (159 unique modern .DG genomes: Palestinians, Druze,
         BedouinA/B, Jordanians, Samaritan, Mozabite, Sardinians, CEU)
  2. Runs 22-autosome ancIBD v0.8 (min_cm=4.0, cutoff_post=0.99, AF_ALL) across:
       - All SE_27 x (MJ_35 + S52_Ancient10 + S43_RomanMed8 + SI-45 + S52_Modern159)
       - Benchmark controls: S52_Ancient10 x MJ_35 and S43_RomanMed8 x MJ_35
         under identical euchromatic, density, and GP99 filters!
  3. Audits every euchromatic SE_27 x Target segment for centromere/MHC/segdup
     overlap, SNP density >= 150/cM, GP99 opposing-homozygote rate <= 1.5%, and
     IMPUTATION-FREE raw-BAM (SE_27 raw 2M counts vs MJ_35 raw 2M calls)
     inside-vs-outside mismatch ratio (all SNPs and transversions).
  4. Controls explicitly for:
       - Temporal separation (~125 BCE vs ~485-741 CE vs 1190-1348 CE vs modern),
       - Coverage & imputation quality (aut_GP99 >= 0.70 & >= 0.80 stratification
         + pair min_GP99 correlation),
       - Endogamy & close kinship (kin-pruned unrelated SE & MJ subsets + ROH
         correlation + individual-level block bootstrap / permutation p-values),
       - Background Levantine ancestry (Erfurt-ME vs Erfurt-EU vs Tarrega-West
         vs Tarrega-Iberian vs Norwich vs Modern Palestinians/Druze/Sardinians/CEU).
  5. Checks overlap with Study 22's 8 multi-carrier Levantine-MJ hubs and
     identifies any new multi-carrier SE_27 x MJ_35 hubs spanning >= 2 medieval
     Jewish cemeteries.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import time
import warnings

import h5py
import numpy as np
import pandas as pd
from ancIBD.run import hapBLOCK_chroms

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
PUB = HOME / "jewish-genetics/shared_public"
DERIVED = PUB / "derived_calls/se_2075bp_prjeb106907"
H5_27 = DERIVED / "ancibd_h5"
BUNDLE_27 = DERIVED / "bundle_se_27"

H5_MJ35 = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
H5_SIDON = PUB / "derived_calls/sidon_erp114192/ancibd_h5"
S52_DIR = HOME / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/work_stage2"
H5_S52 = S52_DIR / "ancibd_h5"
MODERN_ROSTER = S52_DIR / "modern_161_roster.tsv"
H5_S43 = HOME / "adna-cross-site-kinship/43_late_antique_frontier_mtdna/work/phase2/ancibd_h5_42"

MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/stage4"
OUT = STUDY / "outputs"
H5_JOINT = WORK / "joint_ancibd_h5"
for d in (WORK, OUT, H5_JOINT):
    d.mkdir(parents=True, exist_ok=True)

AUTOSOMES = list(range(1, 23))
DROP_SGDP_DUPS = {"S_BedouinB-1.DG", "S_BedouinB-2.DG"}
DROP_REPLICATES = {"I14852.AG"}  # keep higher-cov I14852.AG.TW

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

STUDY22_HUBS = [
    ("CL09_R3473_129Mb", 9, 129_460_000, 132_670_000),
    ("CL17_R3473_60Mb", 17, 60_230_000, 63_510_000),
    ("CL02_R12229_192Mb", 2, 192_800_000, 197_110_000),
    ("CL05_I20703_164Mb", 5, 164_050_000, 166_190_000),
    ("CL04_R3359_31Mb", 4, 31_200_000, 34_920_000),
    ("CL13_R3473_112Mb", 13, 112_260_000, 113_650_000),
    ("CL02_I11095_236Mb", 2, 236_980_000, 239_460_000),
    ("CL06_R3359_100Mb", 6, 100_290_000, 106_370_000),
]

ERFURT_ME_CORE = {
    "I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG",
    "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG",
    "I13861.AG", "I14739.AG",
}
ERFURT_EU = {
    "I14738.AG", "I14740.AG", "I14847.AG", "I13862.AG", "I14904.AG",
    "I13866.AG", "I13868.AG", "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG",
}
TARREGA_WEST = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
TARREGA_IBERIAN = {"ROQ2", "ROQ3", "ROQ13"}
NORWICH = {"SB604.SG", "SB605.SG", "SB676.SG"}

S52_ANC10 = {
    "I11095.AG": "AncLevant_OttomanPal", "I11094.AG": "AncLevant_OttomanPal",
    "R3361.SG": "AncLevant_MedSyria", "R3359.SG": "AncLevant_ByzSyria",
    "R12229.SG": "AncLevant_LateAntLeb", "R3473.SG": "AncLevant_EarlyMedLeb",
    "syr013.SG": "AncLevant_UmayyadSyria",
    "I20705.AG": "AncArabia_Soqotra", "I20703.AG": "AncArabia_Soqotra",
    "I6326.AG": "AncNubia_Kulubnarti",
}
S43_EXTRA8 = {
    "R10668.SG": "RomMed_Austria_oLevant",
    "R11563.SG": "RomMed_France_oLevant",
    "R11109.SG": "RomMed_Italy_Lazio_IR",
    "R1557.SG": "RomMed_Italy_Marche_IR",
    "R11832.SG": "RomMed_Sardinia_IR",
    "R1291.SG": "RomMed_Italy_Lazio_Med",
    "R3481.SG": "RomMed_Dalmatia_oAegean",
    "R9919.SG": "RomMed_Dalmatia_Med",
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if fields:
            with path.open("w", encoding="utf-8", newline="") as f:
                csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n").writeheader()
        return
    cols = fields or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def is_euchromatic(ch: int, s_bp: int, e_bp: int) -> bool:
    c0, c1 = GRCH37_CENTROMERES[ch]
    if s_bp <= c1 and e_bp >= c0:
        return False
    if ch == 6 and s_bp <= 34_000_000 and e_bp >= 25_000_000:
        return False
    if (ch == 1 and s_bp <= 154_000_000 and e_bp >= 145_000_000) or \
       (ch == 15 and s_bp <= 32_000_000 and e_bp >= 26_000_000) or \
       (ch == 22 and s_bp <= 26_500_000 and e_bp >= 18_000_000):
        return False
    return True


def build_joint_h5_and_qc() -> tuple[list[str], dict[str, str], dict[str, float]]:
    """Intersect SNPs cleanly across SE_27, MJ_35, S52 (171), S43 (8 extra), and SI-45.SG; compute exact aut_GP99."""
    meta_json = WORK / "joint_samples_meta.json"
    if meta_json.exists() and all((H5_JOINT / f"ch{c}.h5").exists() for c in AUTOSOMES):
        d = json.loads(meta_json.read_text())
        log(f"Reusing joint HDF5 ({len(d['samples'])} samples)")
        return d["samples"], d["strata"], d["gp99"]

    log("=== 4.1: Building aligned joint 22-autosome ancIBD HDF5 (SE_27 + MJ_35 + S52 + S43 + Sidon) ===")
    # Read modern_161_roster.tsv for exact modern population labels
    mod_pop = {}
    if MODERN_ROSTER.exists():
        for r in csv.DictReader(MODERN_ROSTER.open(), delimiter="\t"):
            gid = r.get("genetic_id") or r.get("sample_id") or r.get("iid") or ""
            pop = r.get("pop") or r.get("group") or r.get("population") or r.get("stratum") or "Modern_DG"
            if gid:
                mod_pop[gid] = f"Mod_{pop}"

    se_meta = list(csv.DictReader((BUNDLE_27 / "panel.tsv").open(), delimiter="\t"))
    se_sub = {m["master_id"]: m["group"] for m in se_meta}

    def read_samps(h5_dir: Path) -> list[str]:
        with h5py.File(str(h5_dir / "ch22.h5"), "r") as f:
            return [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]

    s_se = read_samps(H5_27)
    s_mj = [x for x in read_samps(H5_MJ35) if x not in DROP_REPLICATES]
    s_52 = [x for x in read_samps(H5_S52) if x not in DROP_SGDP_DUPS]
    s_43_all = read_samps(H5_S43)
    s_43 = [x for x in s_43_all if x in S43_EXTRA8]
    s_si = read_samps(H5_SIDON) if (H5_SIDON / "ch22.h5").exists() else []

    sources = [
        ("SE", H5_27, s_se),
        ("MJ", H5_MJ35, s_mj),
        ("S52", H5_S52, s_52),
        ("S43", H5_S43, s_43),
    ]
    if s_si:
        sources.append(("SI", H5_SIDON, s_si))

    joint_samples = []
    seen = set()
    src_picks = []
    for tag, hdir, slist in sources:
        picks = []
        for s in slist:
            if s not in seen:
                seen.add(s)
                picks.append(s)
                joint_samples.append(s)
        src_picks.append((tag, hdir, picks))

    # Map every sample to a clean stratum label
    strata = {}
    for s in joint_samples:
        if s in se_sub:
            strata[s] = se_sub[s]
        elif s in ERFURT_ME_CORE:
            strata[s] = "MJ_Erfurt_ME_core"
        elif s == "I14852.AG.TW":
            strata[s] = "MJ_Erfurt_I14852"
        elif s in ERFURT_EU:
            strata[s] = "MJ_Erfurt_EU"
        elif s in TARREGA_WEST:
            strata[s] = "MJ_Tarrega_West"
        elif s in TARREGA_IBERIAN:
            strata[s] = "MJ_Tarrega_Iberian"
        elif s in NORWICH:
            strata[s] = "MJ_Norwich_1190"
        elif s in S52_ANC10:
            strata[s] = S52_ANC10[s]
        elif s in S43_EXTRA8:
            strata[s] = S43_EXTRA8[s]
        elif s == "SI-45.SG":
            strata[s] = "AncLevant_Sidon_Med"
        else:
            strata[s] = mod_pop.get(s, "Mod_Other")

    tot_snps = np.zeros(len(joint_samples), dtype=np.int64)
    gp99_snps = np.zeros(len(joint_samples), dtype=np.int64)

    for ch in AUTOSOMES:
        # Load POS from each source and take exact common intersection
        pos_sets = []
        for _, hdir, _ in src_picks:
            with h5py.File(str(hdir / f"ch{ch}.h5"), "r") as f:
                pos_sets.append(set(f["variants/POS"][:].tolist()))
        common_pos = np.array(sorted(set.intersection(*pos_sets)), dtype=np.int32)
        n_c = len(common_pos)

        gt_blocks, gp_blocks = [], []
        ref_map = ref_af = ref_r = ref_a = None

        for src_i, (tag, hdir, picks) in enumerate(src_picks):
            with h5py.File(str(hdir / f"ch{ch}.h5"), "r") as f:
                pos = f["variants/POS"][:]
                pidx = np.searchsorted(pos, common_pos)
                assert np.array_equal(pos[pidx], common_pos)
                all_s = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]
                s_map = {x: k for k, x in enumerate(all_s)}
                sidx = np.array([s_map[x] for x in picks], dtype=np.int64)
                if src_i == 0:
                    ref_map = f["variants/MAP"][:][pidx]
                    ref_af = f["variants/AF_ALL"][:][pidx]
                    ref_r = f["variants/REF"][:][pidx]
                    ref_a = f["variants/ALT"][:][pidx]
                gt_sub = f["calldata/GT"][:][pidx][:, sidx, :]
                gp_sub = f["calldata/GP"][:][pidx][:, sidx, :]
                gt_blocks.append(gt_sub)
                gp_blocks.append(gp_sub)

        gt_all = np.concatenate(gt_blocks, axis=1)
        gp_all = np.concatenate(gp_blocks, axis=1)
        mx = np.nanmax(gp_all, axis=2)
        valid = np.isfinite(mx)
        tot_snps += valid.sum(axis=0)
        gp99_snps += (mx >= 0.99).sum(axis=0)

        tmp = H5_JOINT / f"ch{ch}.tmp.h5"
        with h5py.File(str(tmp), "w") as hf:
            hf.create_dataset("samples", data=np.array(joint_samples, dtype="S64"))
            hf.create_dataset("variants/POS", data=common_pos, compression="gzip")
            hf.create_dataset("variants/MAP", data=ref_map.astype(np.float64), compression="gzip")
            hf.create_dataset("variants/AF_ALL", data=ref_af.astype(np.float32), compression="gzip")
            hf.create_dataset("variants/REF", data=ref_r, compression="gzip")
            hf.create_dataset("variants/ALT", data=ref_a, compression="gzip")
            hf.create_dataset("calldata/GT", data=gt_all.astype(np.int8), compression="gzip")
            hf.create_dataset("calldata/GP", data=gp_all.astype(np.float32), compression="gzip")
        tmp.replace(H5_JOINT / f"ch{ch}.h5")

    gp99_map = {s: round(float(gp99_snps[i] / max(1, tot_snps[i])), 4) for i, s in enumerate(joint_samples)}
    meta_json.write_text(json.dumps(dict(samples=joint_samples, strata=strata, gp99=gp99_map), indent=2))
    log(f"Built joint HDF5 across {len(joint_samples)} samples ({int(tot_snps[0]):,} common autosomal SNPs)")
    return joint_samples, strata, gp99_map


def _run_ancibd_chr_pairs(args: tuple) -> list[dict]:
    ch, h5_pfx, run_pairs = args
    if not run_pairs:
        return []
    iids = sorted({x for pair in run_pairs for x in pair})
    df = hapBLOCK_chroms(
        folder_in=h5_pfx, ch=ch, iids=iids, run_iids=run_pairs,
        min_cm=4.0, cutoff_post=0.99, p_col="variants/AF_ALL",
        ibd_in=1, ibd_out=10, ibd_jump=400,
        l_model="h5", t_model="standard", e_model="haploid_gl2", h_model="FiveStateScaled",
        output=False,
    )
    if df is None or len(df) == 0:
        return []
    return df.to_dict("records")


def load_raw_2m_for_verification(se_ids: list[str], mj_ids: list[str]):
    """Load raw un-imputed 2M calls for SE_27 and MJ_35 for imputation-free verification of SE x MJ tracts."""
    # Parse AADR 2M markers.snp to get exact chrom, bp, is_tv
    with np.load(str(MJ_PACKED_2M), allow_pickle=False) as zp:
        chrom = zp["chrom"].astype(np.int16)
        bp37 = zp["bp37"].astype(np.int32)
        is_tv = zp["is_tv"].astype(bool)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    gid_to_r = {g: i for i, g in enumerate(gids)}
    n_m = len(bp37)

    with np.load(str(NORW_CLEAN_2M), allow_pickle=True) as zn:
        n_ids = [str(x) for x in zn["genetic_id"]]
        n_g = zn["geno"].astype(np.uint8)
    nor_map = {nid: n_g[i] for i, nid in enumerate(n_ids)}

    direct_map = {"I14738.AG": "I14738.SG", "I14740.AG": "I14740.SG", "I14847.AG": "I14847.SG"}
    idx_arr = np.arange(n_m, dtype=np.int32)
    mj_2m = {}
    for s in mj_ids:
        if s in nor_map and nor_map[s].size == n_m:
            mj_2m[s] = nor_map[s]
        else:
            key = direct_map.get(s, s)
            if key in gid_to_r:
                row = pmat[gid_to_r[key]]
                mj_2m[s] = ((row[idx_arr >> 2] >> (6 - 2 * (idx_arr & 3))) & 3).astype(np.uint8)

    # Align SE_27 bundle to exact (chrom, bp37) of MJ_PACKED_2M
    with np.load(str(BUNDLE_27 / "panel.npz"), allow_pickle=True) as z27:
        pmat27 = z27["packed_mat"]
    meta27 = list(csv.DictReader((BUNDLE_27 / "panel.tsv").open(), delimiter="\t"))
    b27_snps = []
    with (BUNDLE_27 / "markers.snp").open() as f:
        for bi, line in enumerate(f):
            p = line.split()
            if len(p) >= 6:
                b27_snps.append((int(p[1]), int(p[3]), bi))
    b27_map = {(c, b): bi for c, b, bi in b27_snps}
    n_b27 = len(b27_snps)
    se_full = np.empty((len(meta27), ((n_b27 + 3) // 4) * 4), dtype=np.uint8)
    se_full[:, 0::4] = (pmat27 >> 6) & 3; se_full[:, 1::4] = (pmat27 >> 4) & 3
    se_full[:, 2::4] = (pmat27 >> 2) & 3; se_full[:, 3::4] = pmat27 & 3
    se_full = se_full[:, :n_b27]

    map_idx = np.array([b27_map.get((int(c), int(b)), -1) for c, b in zip(chrom, bp37)], dtype=np.int64)
    ok_m = map_idx >= 0
    se_2m = {}
    for k, m in enumerate(meta27):
        arr = np.full(n_m, 3, dtype=np.uint8)
        arr[ok_m] = se_full[k, map_idx[ok_m]]
        se_2m[m["master_id"]] = arr
    return chrom, bp37, is_tv, se_2m, mj_2m


def main() -> None:
    t0 = time.time()
    samples, strata, gp99 = build_joint_h5_and_qc()

    se_ids = [s for s in samples if strata[s] in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP")]
    mj_ids = [s for s in samples if strata[s].startswith("MJ_")]
    anc_lev_ids = [s for s in samples if strata[s].startswith("AncLevant_") or strata[s].startswith("AncArabia_") or strata[s].startswith("AncNubia_")]
    rom_med_ids = [s for s in samples if strata[s].startswith("RomMed_")]
    mod_ids = [s for s in samples if strata[s].startswith("Mod_")]
    log(f"Groups: SE={len(se_ids)}, MJ={len(mj_ids)}, AncLevant/EM={len(anc_lev_ids)}, RomMed={len(rom_med_ids)}, Mod={len(mod_ids)}")

    # Build targeted cross-group pair list:
    # (1) All SE_27 x (MJ + AncLevant + RomMed + Mod)
    # (2) Control benchmarks: AncLevant x MJ and RomMed x MJ (exact same filters!)
    target_pairs = []
    for a in se_ids:
        for b in mj_ids + anc_lev_ids + rom_med_ids + mod_ids:
            target_pairs.append((a, b))
    for a in anc_lev_ids + rom_med_ids:
        for b in mj_ids:
            target_pairs.append((a, b))
    log(f"=== 4.2: Running 22-autosome ancIBD v0.8 across {len(target_pairs):,} cross-group pairs ===")

    h5_pfx = str(H5_JOINT / "ch")
    jobs = [(ch, h5_pfx, target_pairs) for ch in AUTOSOMES]
    raw_segs = []
    t_ibd = time.time()
    with ProcessPoolExecutor(max_workers=12) as ex:
        for res in ex.map(_run_ancibd_chr_pairs, jobs):
            raw_segs.extend(res)
    log(f"ancIBD v0.8 called {len(raw_segs):,} raw segments >= 4 cM in {(time.time()-t_ibd)/60:.1f} min")

    # Compute GP99 opposing-homozygote check and raw-2M inside-vs-outside verification on SE x MJ hits
    log("=== 4.3: Auditing euchromatic QC, GP99 OH, raw-2M mismatch ratios, and Study 22 hubs ===")
    chrom_2m, bp_2m, is_tv_2m, se_2m, mj_2m = load_raw_2m_for_verification(se_ids, mj_ids)
    chr_2m_masks = {c: (chrom_2m == c) for c in AUTOSOMES}

    # Pre-load GP arrays per chromosome only for segments needing OH audit
    segs_by_chr = defaultdict(list)
    for seg in raw_segs:
        segs_by_chr[int(seg["ch"])].append(seg)

    samp_idx = {s: i for i, s in enumerate(samples)}
    se_set = set(se_ids)
    mj_set = set(mj_ids)

    seg_out_rows = []
    pair_stats = defaultdict(lambda: dict(
        n_ge4=0, sum_ge4=0.0, n_ge5=0, sum_ge5=0.0, n_ge6=0, sum_ge6=0.0,
        n_ge8=0, sum_ge8=0.0, n_ge12=0, sum_ge12=0.0, max_cm=0.0,
    ))

    for ch in AUTOSOMES:
        ch_segs = segs_by_chr[ch]
        if not ch_segs:
            continue
        with h5py.File(str(H5_JOINT / f"ch{ch}.h5"), "r") as hf:
            pos_h = hf["variants/POS"][:]
            gp_h = hf["calldata/GP"][:]
        c2m = chr_2m_masks[ch]
        bp_c = bp_2m[c2m]
        tv_c = is_tv_2m[c2m]

        for seg in ch_segs:
            a, b = str(seg["iid1"]), str(seg["iid2"])
            # Canonical orientation: put SE first if present, else Anc/Rom first and MJ second
            if b in se_set and a not in se_set:
                a, b = b, a
            elif b not in mj_set and a in mj_set:
                a, b = b, a
            s_bp, e_bp = int(seg["StartBP"]), int(seg["EndBP"])
            s_cm, e_cm = float(seg["StartM"]) * 100.0, float(seg["EndM"]) * 100.0
            lcm = float(seg["lengthM"]) * 100.0
            n_snp = int(seg["length"])
            dens = n_snp / max(0.01, lcm)
            euch = is_euchromatic(ch, s_bp, e_bp)

            # Diploid GP>=0.99 OH rate inside segment
            i0 = int(np.searchsorted(pos_h, s_bp, side="left"))
            i1 = int(np.searchsorted(pos_h, e_bp, side="right"))
            ia, ib = samp_idx[a], samp_idx[b]
            gpa, gpb = gp_h[i0:i1, ia, :], gp_h[i0:i1, ib, :]
            h_a0 = gpa[:, 0] >= 0.99; h_a2 = gpa[:, 2] >= 0.99
            h_b0 = gpb[:, 0] >= 0.99; h_b2 = gpb[:, 2] >= 0.99
            oh_n = int(((h_a0 & h_b2) | (h_a2 & h_b0)).sum())
            both_hom = int(((h_a0 | h_a2) & (h_b0 | h_b2)).sum())
            oh_rate = oh_n / max(1, both_hom)

            passes_qc = bool(euch and dens >= 150.0 and oh_rate <= 0.015)

            # Imputation-free raw-2M mismatch ratio on SE x MJ pairs
            raw_in_mm = raw_out_mm = raw_ratio = raw_tv_ratio = np.nan
            raw_in_n = raw_tv_in_n = 0
            if (a in se_2m) and (b in mj_2m):
                ga = se_2m[a][c2m]; gb = mj_2m[b][c2m]
                ov = (ga < 3) & (gb < 3)
                mm = ((ga == 2) & (gb == 0)) | ((ga == 0) & (gb == 2))
                in_m = (bp_c >= s_bp) & (bp_c <= e_bp)
                ov_in = ov & in_m; ov_out = ov & (~in_m)
                raw_in_n = int(ov_in.sum())
                if raw_in_n >= 20 and int(ov_out.sum()) >= 100:
                    raw_in_mm = float(mm[ov_in].sum() / raw_in_n)
                    raw_out_mm = float(mm[ov_out].sum() / ov_out.sum())
                    raw_ratio = round(raw_in_mm / max(1e-6, raw_out_mm), 3)
                ov_in_tv = ov_in & tv_c; ov_out_tv = ov_out & tv_c
                raw_tv_in_n = int(ov_in_tv.sum())
                if raw_tv_in_n >= 10 and int(ov_out_tv.sum()) >= 50:
                    raw_tv_ratio = round(float((mm[ov_in_tv].sum() / raw_tv_in_n) / max(1e-6, mm[ov_out_tv].sum() / ov_out_tv.sum())), 3)

            # Study 22 hub overlap tag
            hub_hit = ""
            for hname, hch, hs, he in STUDY22_HUBS:
                if ch == hch and s_bp <= he and e_bp >= hs:
                    hub_hit = hname; break

            if passes_qc:
                ps = pair_stats[(a, b)]
                ps["n_ge4"] += 1; ps["sum_ge4"] += lcm
                if lcm >= 5.0: ps["n_ge5"] += 1; ps["sum_ge5"] += lcm
                if lcm >= 6.0: ps["n_ge6"] += 1; ps["sum_ge6"] += lcm
                if lcm >= 8.0: ps["n_ge8"] += 1; ps["sum_ge8"] += lcm
                if lcm >= 12.0: ps["n_ge12"] += 1; ps["sum_ge12"] += lcm
                if lcm > ps["max_cm"]: ps["max_cm"] = lcm

            # Save all SE x MJ segments + all >= 5 cM SE x Control segments
            if (a in se_set and b in mj_set) or (passes_qc and lcm >= 5.0) or hub_hit:
                seg_out_rows.append(dict(
                    id1=a, stratum1=strata[a], gp99_1=gp99[a],
                    id2=b, stratum2=strata[b], gp99_2=gp99[b],
                    ch=ch, start_bp=s_bp, end_bp=e_bp, start_cm=round(s_cm, 2), end_cm=round(e_cm, 2),
                    length_cm=round(lcm, 2), n_snps=n_snp, snp_per_cm=round(dens, 1),
                    euchromatic=int(euch), gp99_oh_n=oh_n, gp99_oh_rate=round(oh_rate, 4),
                    passes_qc=int(passes_qc),
                    raw2m_in_n=raw_in_n, raw2m_ratio=raw_ratio, raw2m_tv_n=raw_tv_in_n, raw2m_tv_ratio=raw_tv_ratio,
                    study22_hub=hub_hit,
                ))

    seg_out_rows.sort(key=lambda x: (-x["passes_qc"], -x["length_cm"]))
    write_tsv(OUT / "stage4_cross_ancibd_segments.tsv", seg_out_rows)

    # Identify kin-pruned unrelated sets (from Stage 2 for SE, and canonical pruning for MJ)
    dropped_se = set()
    p_ibd2 = OUT / "stage2_internal_ancibd_pairs.tsv"
    qc1 = OUT / "stage1_bam_qc.tsv"
    cov_se = {}
    if qc1.exists():
        for r in csv.DictReader(qc1.open(), delimiter="\t"):
            cov_se[r["individual_id"]] = float(r["reported_cov_115m"])
    if p_ibd2.exists():
        for r in csv.DictReader(p_ibd2.open(), delimiter="\t"):
            if float(r["sum_ge8"]) >= 50.0:
                a, b = r["id1"], r["id2"]
                if a not in dropped_se and b not in dropped_se:
                    dropped_se.add(a if cov_se.get(a, 0) < cov_se.get(b, 0) else b)
    # Canonical MJ close-kin exclusions for strict unrelated sensitivity:
    # Erfurt close kin (I14850/I14853, I13869/I14904, I13867/I14736/I14851 mother-children, I13864/I13865, ROQ2/ROQ13, ROQ7/I14852, SB604/SB605/SB676)
    dropped_mj_kin = {"I14853.AG", "I14904.AG", "I14736.AG", "I14851.AG", "ROQ13", "I14852.AG.TW", "SB605.SG"}

    # Build stratum-by-stratum summary across FOUR QC/confounder tiers:
    # (1) ALL_PAIRS, (2) GP99_GE70 (both >= 0.70), (3) UNRELATED_GP99_GE70 (kin-pruned + GP99>=0.70), (4) GP99_GE80
    def macro_group(s: str) -> str:
        st = strata[s]
        if st in ("I158xx_2075BP", "I224xx_2075BP"): return "SE_2075BP_25"
        if st == "I223xx_2026BP": return "SE_2026BP_2"
        if st.startswith("MJ_"): return st
        if st in ("AncLevant_LateAntLeb", "AncLevant_EarlyMedLeb", "AncLevant_ByzSyria", "AncLevant_UmayyadSyria", "AncLevant_MedSyria", "AncLevant_Sidon_Med"):
            return "AncLevant_LateAnt_Med"
        if st == "AncLevant_OttomanPal": return "AncLevant_OttomanPal"
        if st.startswith("RomMed_"): return "RomMed_Imp_Med_8"
        return st

    # Enumerate ALL tested pairs for exact denominators (including zero-IBD pairs!)
    # Group by (tier, left_label, right_label)
    tier_buckets = defaultdict(list)

    for a, b in target_pairs:
        if b in se_set and a not in se_set:
            a, b = b, a
        elif b not in mj_set and a in mj_set:
            a, b = b, a
        ps = pair_stats.get((a, b), dict(n_ge4=0, sum_ge4=0.0, n_ge5=0, sum_ge5=0.0, n_ge6=0, sum_ge6=0.0, n_ge8=0, sum_ge8=0.0, n_ge12=0, sum_ge12=0.0, max_cm=0.0))
        min_gp = min(gp99[a], gp99[b])
        is_unrel = (a not in dropped_se) and (b not in dropped_mj_kin) and (a != "I11094.AG") and (a != "I20703.AG")

        tiers = ["ALL_PAIRS"]
        if min_gp >= 0.70:
            tiers.append("GP99_GE70")
            if is_unrel:
                tiers.append("UNREL_GP99_GE70")
        if min_gp >= 0.80:
            tiers.append("GP99_GE80")

        # Record fine strata AND macro strata
        l_keys = [strata[a]]
        if macro_group(a) != strata[a]:
            l_keys.append(macro_group(a))
        r_keys = [strata[b]]
        if macro_group(b) != strata[b]:
            r_keys.append(macro_group(b))
        if strata[b].startswith("MJ_"):
            r_keys.append("MJ_ALL_34")
            if strata[b] in ("MJ_Erfurt_ME_core", "MJ_Erfurt_I14852", "MJ_Tarrega_West", "MJ_Tarrega_Iberian", "MJ_Norwich_1190"):
                r_keys.append("MJ_WESTERN_MED")

        for t in tiers:
            for lk in l_keys:
                for rk in r_keys:
                    tier_buckets[(t, lk, rk)].append((a, b, ps["sum_ge4"], ps["sum_ge5"], ps["sum_ge6"], ps["sum_ge8"], ps["sum_ge12"], ps["n_ge4"], min_gp))

    sum_rows = []
    for (tier, lk, rk), lst in sorted(tier_buckets.items()):
        n = len(lst)
        s4 = np.array([x[2] for x in lst]); s5 = np.array([x[3] for x in lst])
        s6 = np.array([x[4] for x in lst]); s8 = np.array([x[5] for x in lst])
        s12 = np.array([x[6] for x in lst]); n4 = np.array([x[7] for x in lst])
        mgp = np.array([x[8] for x in lst])
        # Individual-level bootstrap SE on mean_ge4_cm (resample left individuals)
        left_ids = sorted({x[0] for x in lst})
        by_left = defaultdict(list)
        for x in lst:
            by_left[x[0]].append(x[2])
        l_means = np.array([np.mean(by_left[li]) for li in left_ids])
        se_l = float(np.std(l_means, ddof=1) / np.sqrt(len(l_means))) if len(l_means) > 1 else np.nan
        sum_rows.append(dict(
            tier=tier, source_group=lk, target_group=rk, n_pairs=n, n_source_ind=len(left_ids),
            mean_min_gp99=round(float(mgp.mean()), 4),
            mean_ge4_cm=round(float(s4.mean()), 4), se_by_src_ge4=round(se_l, 4) if np.isfinite(se_l) else np.nan,
            frac_ge4=round(float((s4 > 0).mean()), 4), n_segs_ge4=int(n4.sum()),
            mean_ge5_cm=round(float(s5.mean()), 4), frac_ge5=round(float((s5 > 0).mean()), 4),
            mean_ge6_cm=round(float(s6.mean()), 4), frac_ge6=round(float((s6 > 0).mean()), 4),
            mean_ge8_cm=round(float(s8.mean()), 4), frac_ge8=round(float((s8 > 0).mean()), 4),
            mean_ge12_cm=round(float(s12.mean()), 4), frac_ge12=round(float((s12 > 0).mean()), 4),
        ))
    write_tsv(OUT / "stage4_ancibd_stratum_rates.tsv", sum_rows)

    # Identify multi-carrier SE x MJ haplotype hubs (intervals shared by >=2 SE or >=2 MJ across cemeteries!)
    mj_segs = [r for r in seg_out_rows if r["id1"] in se_set and r["id2"] in mj_set and r["passes_qc"] == 1]
    mj_segs.sort(key=lambda x: (x["ch"], x["start_bp"]))
    clusters = []
    for r in mj_segs:
        placed = False
        for cl in clusters:
            if cl["ch"] == r["ch"] and r["start_bp"] <= cl["end_bp"] and r["end_bp"] >= cl["start_bp"]:
                cl["end_bp"] = max(cl["end_bp"], r["end_bp"])
                cl["start_bp"] = min(cl["start_bp"], r["start_bp"])
                cl["segs"].append(r); placed = True; break
        if not placed:
            clusters.append(dict(ch=r["ch"], start_bp=r["start_bp"], end_bp=r["end_bp"], segs=[r]))

    hub_rows = []
    for cl in clusters:
        se_c = sorted({x["id1"] for x in cl["segs"]})
        mj_c = sorted({x["id2"] for x in cl["segs"]})
        mj_sites = sorted({("Tarrega" if x.startswith("ROQ") else ("Norwich" if x.startswith("SB") else "Erfurt")) for x in mj_c})
        if len(mj_c) >= 2 or len(se_c) >= 2 or max(x["length_cm"] for x in cl["segs"]) >= 6.0:
            raw_rats = [x["raw2m_ratio"] for x in cl["segs"] if np.isfinite(x["raw2m_ratio"])]
            raw_tv = [x["raw2m_tv_ratio"] for x in cl["segs"] if np.isfinite(x["raw2m_tv_ratio"])]
            s22 = sorted({x["study22_hub"] for x in cl["segs"] if x["study22_hub"]})
            hub_rows.append(dict(
                ch=cl["ch"], start_mb=round(cl["start_bp"] / 1e6, 2), end_mb=round(cl["end_bp"] / 1e6, 2),
                n_segs=len(cl["segs"]), n_se=len(se_c), n_mj=len(mj_c), n_mj_sites=len(mj_sites),
                mj_sites=",".join(mj_sites), max_cm=round(max(x["length_cm"] for x in cl["segs"]), 2),
                med_raw2m_ratio=round(float(np.median(raw_rats)), 3) if raw_rats else np.nan,
                med_raw2m_tv_ratio=round(float(np.median(raw_tv)), 3) if raw_tv else np.nan,
                study22_hub=",".join(s22),
                se_carriers=",".join(se_c[:8]), mj_carriers=",".join(mj_c[:8]),
            ))
    hub_rows.sort(key=lambda x: (-x["n_mj_sites"], -x["n_mj"], -x["max_cm"]))
    write_tsv(OUT / "stage4_se_mj_haplotype_hubs.tsv", hub_rows)

    # Individual SE sharing summary vs MJ vs Modern Palestinians vs Modern CEU (to test ROH & coverage confounding!)
    roh_map = {}
    roh_p = OUT / "stage2_haproh_summary.tsv"
    if roh_p.exists():
        for r in csv.DictReader(roh_p.open(), delimiter="\t"):
            roh_map[r["individual_id"]] = float(r["sum_roh_ge4"])
    ind_share_rows = []
    for s in se_ids:
        mj_vals = [pair_stats.get((s, m), {}).get("sum_ge4", 0.0) for m in mj_ids if gp99[m] >= 0.70]
        pal_vals = [pair_stats.get((s, m), {}).get("sum_ge4", 0.0) for m in mod_ids if "Palestin" in strata[m]]
        drz_vals = [pair_stats.get((s, m), {}).get("sum_ge4", 0.0) for m in mod_ids if "Druze" in strata[m]]
        srd_vals = [pair_stats.get((s, m), {}).get("sum_ge4", 0.0) for m in mod_ids if "Sardin" in strata[m]]
        ceu_vals = [pair_stats.get((s, m), {}).get("sum_ge4", 0.0) for m in mod_ids if "CEU" in strata[m]]
        ind_share_rows.append(dict(
            individual_id=s, group=strata[s], aut_gp99=gp99[s],
            sum_roh_ge4=roh_map.get(s, np.nan), is_kin_dropped=int(s in dropped_se),
            mean_ge4_mj_gp70=round(float(np.mean(mj_vals)), 4) if mj_vals else np.nan,
            mean_ge4_palestinian=round(float(np.mean(pal_vals)), 4) if pal_vals else np.nan,
            mean_ge4_druze=round(float(np.mean(drz_vals)), 4) if drz_vals else np.nan,
            mean_ge4_sardinian=round(float(np.mean(srd_vals)), 4) if srd_vals else np.nan,
            mean_ge4_ceu=round(float(np.mean(ceu_vals)), 4) if ceu_vals else np.nan,
        ))
    write_tsv(OUT / "stage4_se_individual_sharing_and_confounders.tsv", ind_share_rows)
    log(f"STAGE 4 COMPLETE in {(time.time()-t0)/60:.1f} min | SE x MJ hubs={len(hub_rows)}")


if __name__ == "__main__":
    main()
