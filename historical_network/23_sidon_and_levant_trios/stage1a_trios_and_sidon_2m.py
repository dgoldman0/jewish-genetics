#!/usr/bin/env python3
"""Track 1A (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Zero-download on-disk analysis covering:
  Part A: All 6 Study 22 Levantine x cross-site medieval Jewish 3-way overlapping trio
          candidates (T1-T6, highlighting I14741 loci T1_chr10_R3361 and T2_chr1_I11095)
          plus 3 built-in medieval Jewish controls (C_pos_chr4, C_neg_chr4, C_neg_chr10):
            - Polarity-verified 3-way GP>=0.99 diploid compatibility & opposite-copy bridge test
            - Phased GLIMPSE2 copy-parity test (full interval + 1 cM sub-tiles)
            - Imputation-free genetic_kinship.phase_review v0 (PSS layout, all 3 focal
              permutations, raw un-imputed partner alleles, 1000G EUR & ALL + transversions)
            - Genomic-architecture audit (Mb, cM/Mb, SNPs/cM, centromere/telomere, Study 22
              cross-pair pileup, Study 52 modern .DG & 1000G EUR503 dip_oh<=1 carriers)
  Part B: Zero-download AADR 2M prescreen of all 9 Medieval Sidon burials (SI-38..SI-53)
          against all 35 medieval Jewish genomes (34 distinct + replicate) and all 71 Study 22
          euchromatic cluster consensus cores, including explicit audit of SI-45.SG on
          Study 18's chr4:48.8-57.3 cM lead.
"""
from __future__ import annotations

from collections import defaultdict
import csv
import os
from pathlib import Path
import subprocess
import sys
import time
import warnings

import h5py
import numpy as np

sys.path.insert(0, str(Path.home() / "genetic-network-discovery"))
from genetic_kinship.phase_review import (
    PhasedDiploid,
    SingleAllele,
    review_phase,
    study40_replay_config,
)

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

S22_OUT = HOME / "jewish-genetics/historical_network/22_levant_medieval_jewish_geva/outputs"
KG_REF_DIR = PUB / "refs/1000g_phase3_b37"
KG_PANEL_FILE = HOME / "jewish-genetics/jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
BCFTOOLS = HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools"

DROP_SGDP_DUPS = {"S_BedouinB-1.DG", "S_BedouinB-2.DG"}
DIRECT_MAP_2M = {
    "I14738.AG": "I14738.SG",
    "I14740.AG": "I14740.SG",
    "I14847.AG": "I14847.SG",
}

RAW_ANC10_KEY = {
    "I11095.AG": "g_I11095",
    "I11094.AG": "g_I11094",
    "R3361.SG": "g_R3361",
    "R3359.SG": "g_R3359",
    "R12229.SG": "g_R12229",
    "R3473.SG": "g_R3473",
    "I20705.AG": "g_I20705",
    "I20703.AG": "g_I20703",
    "I6326.AG": "g_I6326",
    "syr013.SG": "g_syr013",
}

SIDON_9_META = [
    ("SI-45.SG", "Local_NearEast", "1222-1280 calCE", 3.96),
    ("SI-42.SG", "Local_NearEast", "1159-1283 calCE", 0.70),
    ("SI-38.SG", "Local_NearEast", "1000-1300 CE", 0.57),
    ("SI-53.SG", "Admixed_Eur_NE", "1030-1161 calCE", 4.71),
    ("SI-41.SG", "Admixed_Eur_NE", "1184-1273 calCE", 3.27),
    ("SI-39.SG", "European_Crusader", "1212-1285 calCE", 0.67),
    ("SI-44.SG", "Mixed_or_NE", "1000-1300 CE", 0.47),
    ("SI-47.SG", "European_Crusader", "1000-1300 CE", 0.45),
    ("SI-40.SG", "European_Crusader", "1000-1300 CE", 0.41),
]

GRCH37_CHR_LEN = {
    1: 249250621, 2: 243199373, 3: 198022430, 4: 191154276, 5: 180915260,
    6: 171115067, 7: 159138663, 8: 146364022, 9: 141213431, 10: 135534747,
    11: 135006516, 12: 133851895, 13: 115169878, 14: 107349540, 15: 102531392,
    16: 90354753, 17: 81195210, 18: 78077248, 19: 59128983, 20: 63025520,
    21: 48129895, 22: 51304566,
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

# Pre-registered target trios (T1-T6) + controls (C_pos, C_neg)
TRIOS = [
    # (id, group, chrom, cm0, cm1, bp0, bp1, indA, srcA, indB, srcB, indC, srcC, arch_note)
    ("T1_chr10_R3361", "target_i14741", 10, 63.469, 67.777, 44583027, 48412337,
     "R3361.SG", "s52", "I14741.AG.TW", "mj35", "ROQ5", "mj35",
     "10q11.21-22 pericentromeric segdup zone (2.3 Mb from chr10 cen)"),
    ("T2_chr1_I11095", "target_i14741", 1, 276.937, 280.985, 244266817, 245490691,
     "I11095.AG", "s52", "I14741.AG.TW", "mj35", "SB605.SG", "mj35",
     "1q44 subtelomeric high-recomb zone (1.22 Mb, 3.8 Mb from q-tel)"),
    ("T3_chr16_R3473", "target_other", 16, 42.414, 47.169, 21256121, 24202615,
     "R3473.SG", "s52", "I14853.AG", "mj35", "SB676.SG", "mj35",
     "16p12.1-p12.2 recurrent CNV/segdup region"),
    ("T4_chr16_R3361", "target_other", 16, 42.144, 45.954, 21033614, 23635000,
     "R3361.SG", "s52", "I14852.AG.TW", "mj35", "ROQ2", "mj35",
     "16p12.1-p12.2 recurrent CNV/segdup region (same locus as T3)"),
    ("T5_chr17_I11095", "target_s22_dated", 17, 86.120, 89.596, 60991305, 63660000,
     "I11095.AG", "s52", "ROQ13", "mj35", "I14736.AG", "mj35",
     "17q23.3-q24.1 euchromatic (Study 22 CL17_R3473_60Mb hub)"),
    ("T6_chr4_R3359", "target_s22_dated", 4, 53.142, 56.171, 31430000, 34900000,
     "R3359.SG", "s52", "ROQ13", "mj35", "I13868.AG", "mj35",
     "4p15.1 euchromatic (Study 22 CL04_R3359_31Mb hub)"),
    # Built-in Controls
    ("C_pos_chr4", "control_pos_same", 4, 25.000, 34.883, 14000000, 21500000,
     "SB676.SG", "mj35", "ROQ2", "mj35", "I14903.AG", "mj35",
     "Study 14/21 verified 3-site single-copy control"),
    ("C_neg_chr4", "control_neg_opp", 4, 27.042, 33.000, 15500000, 20200000,
     "I14903.AG", "mj35", "I14741.AG.TW", "mj35", "SB676.SG", "mj35",
     "Study 14/21 verified opposite-homolog bridge control"),
    ("C_neg_chr10", "control_neg_opp", 10, 112.069, 126.775, 95000000, 108000000,
     "SB604.SG", "mj35", "SB605.SG", "mj35", "SB676.SG", "mj35",
     "Study 21 verified Norwich opposite-copy control"),
]


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def unpack_2m_row(packed_row: np.ndarray, n_sites: int) -> np.ndarray:
    idx = np.arange(n_sites, dtype=np.int32)
    return ((packed_row[idx >> 2] >> (6 - 2 * (idx & 3))) & 3).astype(np.uint8)


def load_kg_panel() -> tuple[list[str], list[str]]:
    eur, all_s = [], []
    with KG_PANEL_FILE.open() as f:
        h = f.readline().strip().split()
        i_s, i_sup = h.index("sample"), h.index("super_pop")
        for ln in f:
            p = ln.strip().split()
            if len(p) <= max(i_s, i_sup):
                continue
            all_s.append(p[i_s])
            if p[i_sup] == "EUR":
                eur.append(p[i_s])
    return eur, all_s


def load_2m_all() -> dict:
    """Load 2M map (1,145,078 autosomal SNPs + A1/A2 + cM), MJ35 + Sidon9 + S52 anc10 raw calls."""
    t0 = time.time()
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

    raw_2m: dict[str, np.ndarray] = {}
    for s in samps35:
        if s in nor_map:
            raw_2m[s] = nor_map[s]
        else:
            k = DIRECT_MAP_2M.get(s, s)
            raw_2m[s] = unpack_2m_row(pmat[gid_to_row[k]], n) if k in gid_to_row else np.full(n, 3, dtype=np.uint8)

    sidon_ids = [x[0] for x in SIDON_9_META]
    for s in sidon_ids:
        assert s in gid_to_row, f"Missing {s} in MJ_PACKED_2M"
        raw_2m[s] = unpack_2m_row(pmat[gid_to_row[s]], n)

    # Also unpack AADR 2M for I11095/I11094 controls in Sidon comparison
    for extra in ("I11095.AG", "I11094.AG"):
        if extra in gid_to_row:
            raw_2m[extra + "_aadr"] = unpack_2m_row(pmat[gid_to_row[extra]], n)

    # Load exact A1/A2 and genetic map (cM) from AADR .snp
    key = chrom.astype(np.int64) * 10**9 + bp37.astype(np.int64)
    key_to_i = {int(k): i for i, k in enumerate(key.tolist())}
    a1_arr = np.zeros(n, dtype=np.uint8)
    a2_arr = np.zeros(n, dtype=np.uint8)
    cm_arr = np.zeros(n, dtype=np.float64)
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
                cm_arr[idx] = float(parts[2]) * 100.0  # Morgan -> cM
                a1_arr[idx] = ord(parts[4][0])
                a2_arr[idx] = ord(parts[5][0])
                matched += 1
    assert matched == n, f"Expected {n}, got {matched}"

    # Load raw_ancient_10.npz and align onto 2M grid (2=A1, 0=A2, 3=missing)
    with np.load(RAW_ANC10_NPZ, allow_pickle=True) as zr:
        r_ch = zr["chrom"].astype(np.int16)
        r_bp = zr["bp"].astype(np.int32)
        r_a1 = np.fromiter((ord(str(x)[0]) for x in zr["a1"]), dtype=np.uint8)
        r_a2 = np.fromiter((ord(str(x)[0]) for x in zr["a2"]), dtype=np.uint8)
        r_key = r_ch.astype(np.int64) * 10**9 + r_bp.astype(np.int64)
        idx_2m_list, idx_r_list, flip_list = [], [], []
        for ri, rk in enumerate(r_key.tolist()):
            j = key_to_i.get(rk)
            if j is None:
                continue
            if r_a1[ri] == a1_arr[j] and r_a2[ri] == a2_arr[j]:
                idx_2m_list.append(j); idx_r_list.append(ri); flip_list.append(0)
            elif r_a1[ri] == a2_arr[j] and r_a2[ri] == a1_arr[j]:
                idx_2m_list.append(j); idx_r_list.append(ri); flip_list.append(1)
        idx_2m_a = np.array(idx_2m_list, dtype=np.int32)
        idx_r_a = np.array(idx_r_list, dtype=np.int32)
        flip_a = np.array(flip_list, dtype=bool)
        for gid, gkey in RAW_ANC10_KEY.items():
            g = zr[gkey][idx_r_a].copy()
            fl = flip_a & (g < 3)
            g[fl] = 2 - g[fl]
            al = np.full(n, 3, dtype=np.uint8)
            al[idx_2m_a] = g
            raw_2m[gid] = al

    print(f"[load_2m_all] Loaded {n} SNPs, {len(samps35)} MJ35 + {len(sidon_ids)} Sidon + 10 S52 anc in {time.time()-t0:.1f}s", flush=True)
    return dict(
        chrom=chrom, bp=bp37, cm=cm_arr, is_tv=is_tv, a1=a1_arr, a2=a2_arr,
        samps35=samps35, raw_2m=raw_2m,
    )


def query_1000g_ac_and_eur_gt(chrom: int, bp_lo: int, bp_hi: int, eur_file: Path, all_file: Path,
                               core_bps: np.ndarray, core_refs: np.ndarray, core_alts: np.ndarray,
                               core_cons: np.ndarray):
    """Query 1000G BCF on [bp_lo, bp_hi]:
      1) EUR & ALL biallelic AC/AN for phase_review
      2) Strict diploid opposing-homozygote (dip_oh) counts across 503 EUR on core consensus sites
    """
    bcf = KG_REF_DIR / f"ALL.chr{chrom}.biallelic_snps.bcf"
    region = f"{chrom}:{bp_lo}-{bp_hi}"

    def q_ac(sfile: Path):
        p1 = subprocess.Popen(
            [str(BCFTOOLS), "view", "-S", str(sfile), "-r", region, "-m2", "-M2", "-v", "snps", "-Ou", str(bcf)],
            stdout=subprocess.PIPE,
        )
        p2 = subprocess.Popen(
            [str(BCFTOOLS), "query", "-f", "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n"],
            stdin=p1.stdout, stdout=subprocess.PIPE, text=True,
        )
        p1.stdout.close()
        out = {}
        dup = set()
        for line in p2.stdout:
            pos_s, ref, alt, ac_s, an_s = line.rstrip("\n").split("\t")
            pos = int(pos_s)
            if pos in out or pos in dup:
                dup.add(pos); out.pop(pos, None); continue
            if len(ref) != 1 or len(alt) != 1:
                continue
            ac, an = int(ac_s), int(an_s)
            out[pos] = (ref.upper(), alt.upper(), ac, an - ac)
        p2.wait(); p1.wait()
        return out

    eur_ac = q_ac(eur_file)
    all_ac = q_ac(all_file)

    # Also compute dip_oh across 503 EUR samples on core consensus sites (core_cons in {0, 1})
    core_map = {int(b): (chr(int(r)), chr(int(a)), int(c))
                for b, r, a, c in zip(core_bps, core_refs, core_alts, core_cons)}
    n_eur = len(eur_file.read_text().splitlines())
    oh_counts = np.zeros(n_eur, dtype=np.int32)
    matched_core = 0
    if core_map:
        p1 = subprocess.Popen(
            [str(BCFTOOLS), "view", "-S", str(eur_file), "-r", region, "-m2", "-M2", "-v", "snps", "-Ou", str(bcf)],
            stdout=subprocess.PIPE,
        )
        p2 = subprocess.Popen(
            [str(BCFTOOLS), "query", "-f", "%POS\t%REF\t%ALT[\t%GT]\n"],
            stdin=p1.stdout, stdout=subprocess.PIPE, text=True,
        )
        p1.stdout.close()
        seen = set()
        for line in p2.stdout:
            parts = line.rstrip("\n").split("\t")
            pos = int(parts[0])
            if pos not in core_map or pos in seen:
                continue
            ref, alt = parts[1].upper(), parts[2].upper()
            cref, calt, c_al = core_map[pos]
            if (ref, alt) != (cref, calt):
                continue
            seen.add(pos)
            matched_core += 1
            # Opp hom: consensus=0 (REF) and sample is 1|1 -> OH; consensus=1 (ALT) and sample is 0|0 -> OH
            opp_gt = "1|1" if c_al == 0 else "0|0"
            opp_gt2 = "1/1" if c_al == 0 else "0/0"
            for i, gt in enumerate(parts[3:]):
                if gt == opp_gt or gt == opp_gt2:
                    oh_counts[i] += 1
        p2.wait(); p1.wait()

    return eur_ac, all_ac, matched_core, int((oh_counts == 0).sum()), int((oh_counts <= 1).sum())


def run_part_a(d2m: dict) -> None:
    print("\n=== PART A: 6 Levantine x Cross-Site MJ Trios + 3 Controls ===", flush=True)
    eur_s, all_s = load_kg_panel()
    WORK.mkdir(parents=True, exist_ok=True)
    eur_file = WORK / "kg_eur503.txt"
    all_file = WORK / "kg_all2504.txt"
    eur_file.write_text("\n".join(eur_s) + "\n")
    all_file.write_text("\n".join(all_s) + "\n")

    # Load Study 22 segments for cross-pair pileup counting
    s22_segs = []
    with (S22_OUT / "stage1_levant_mj35_segments.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["mj_is_replicate"] != "1":
                s22_segs.append(r)

    # Load Study 52 modern 161 roster
    mod_meta = {}
    with MODERN_ROSTER.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gid = r.get("genetic_id") or r.get("iid") or r.get("sample")
            pop = r.get("stratum") or r.get("pop") or r.get("group")
            if gid and gid not in DROP_SGDP_DUPS:
                mod_meta[gid] = pop

    # Group trios by chrom to load each HDF5 once
    by_chr = defaultdict(list)
    for t in TRIOS:
        by_chr[t[2]].append(t)

    summary_rows = []
    pr_rows = []

    for ch in sorted(by_chr):
        with h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as f_mj, \
             h5py.File(S52_H5_DIR / f"ch{ch}.h5", "r") as f_s52:
            pos_mj = f_mj["variants/POS"][:].astype(np.int32)
            pos_s52 = f_s52["variants/POS"][:].astype(np.int32)
            assert np.array_equal(pos_mj, pos_s52), f"chr{ch} POS mismatch between MJ35 and S52 HDF5!"
            cm_h5 = f_mj["variants/MAP"][:].astype(np.float64) * 100.0  # Morgan -> cM
            ref_h5 = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in f_mj["variants/REF"][:]], dtype=np.uint8)
            alt_h5 = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in f_mj["variants/ALT"][:]], dtype=np.uint8)
            tv_h5 = ~(((ref_h5 == ord("A")) & (alt_h5 == ord("G"))) |
                      ((ref_h5 == ord("G")) & (alt_h5 == ord("A"))) |
                      ((ref_h5 == ord("C")) & (alt_h5 == ord("T"))) |
                      ((ref_h5 == ord("T")) & (alt_h5 == ord("C"))))

            s_mj = [x.decode() if isinstance(x, bytes) else str(x) for x in f_mj["samples"][:]]
            s_s52 = [x.decode() if isinstance(x, bytes) else str(x) for x in f_s52["samples"][:]]
            idx_mj = {s: i for i, s in enumerate(s_mj)}
            idx_s52 = {s: i for i, s in enumerate(s_s52)}

            # Map HDF5 positions onto 2M indices for this chromosome
            m2 = d2m["chrom"] == ch
            bp2 = d2m["bp"][m2]
            a1_2 = d2m["a1"][m2]
            a2_2 = d2m["a2"][m2]
            tv2 = d2m["is_tv"][m2]
            bp2_to_i = {int(b): i for i, b in enumerate(bp2.tolist())}
            h5_to_2m = np.full(len(pos_mj), -1, dtype=np.int32)
            h5_flip_2m = np.zeros(len(pos_mj), dtype=np.int8)  # 0: A1=REF,A2=ALT -> 2->0,0->1; 1: A1=ALT,A2=REF -> 2->1,0->0
            for hi, b in enumerate(pos_mj.tolist()):
                j = bp2_to_i.get(b)
                if j is None:
                    continue
                if a1_2[j] == ref_h5[hi] and a2_2[j] == alt_h5[hi]:
                    h5_to_2m[hi] = j; h5_flip_2m[hi] = 0
                elif a1_2[j] == alt_h5[hi] and a2_2[j] == ref_h5[hi]:
                    h5_to_2m[hi] = j; h5_flip_2m[hi] = 1

            def get_gt_gp(ind: str, src: str):
                if src == "s52":
                    i = idx_s52[ind]
                    gt = f_s52["calldata/GT"][:, i, :].astype(np.int8)  # (M, 2)
                    gp = f_s52["calldata/GP"][:, i, :].astype(np.float32)  # (M, 3)
                else:
                    i = idx_mj[ind]
                    gt = f_mj["calldata/GT"][:, i, :].astype(np.int8)
                    gp = f_mj["calldata/GP"][:, i, :].astype(np.float32)
                return gt, gp

            def get_raw_h5_single(ind: str) -> np.ndarray:
                """Convert raw 2M/raw_ancient_10 (2=A1, 0=A2, 3=miss) to SingleAllele (0=REF, 1=ALT, -1=miss) on H5 grid."""
                g2 = d2m["raw_2m"][ind][m2]
                out = np.full(len(pos_mj), -1, dtype=np.int8)
                ok = h5_to_2m >= 0
                vals = g2[h5_to_2m[ok]]
                fl = h5_flip_2m[ok]
                res = np.full(vals.shape, -1, dtype=np.int8)
                # flip==0: A1=REF(0), A2=ALT(1) -> raw 2->0, raw 0->1
                res[(fl == 0) & (vals == 2)] = 0
                res[(fl == 0) & (vals == 0)] = 1
                # flip==1: A1=ALT(1), A2=REF(0) -> raw 2->1, raw 0->0
                res[(fl == 1) & (vals == 2)] = 1
                res[(fl == 1) & (vals == 0)] = 0
                out[ok] = res
                return out

            # Preload modern S52 GP/GT for carrier matching (only unique modern .DG)
            mod_indices = [idx_s52[g] for g in mod_meta if g in idx_s52]
            mod_gids = [g for g in mod_meta if g in idx_s52]

            for t in by_chr[ch]:
                tid, tgrp, _, cm0, cm1, bp0_init, bp1_init, indA, srcA, indB, srcB, indC, srcC, arch_note = t
                in_win = (cm_h5 >= cm0) & (cm_h5 <= cm1)
                n_h5 = int(in_win.sum())
                bp0 = int(pos_mj[in_win][0])
                bp1 = int(pos_mj[in_win][-1])
                span_cm = cm1 - cm0
                span_mb = (bp1 - bp0) / 1e6
                cm_per_mb = span_cm / max(span_mb, 1e-6)
                snps_per_cm = n_h5 / max(span_cm, 1e-6)
                snps_per_mb = n_h5 / max(span_mb, 1e-6)

                cen0, cen1 = GRCH37_CENTROMERES[ch]
                dist_cen_mb = 0.0 if (bp0 <= cen1 and bp1 >= cen0) else min(abs(bp0 - cen1), abs(cen0 - bp1)) / 1e6
                dist_tel_mb = min(bp0, GRCH37_CHR_LEN[ch] - bp1) / 1e6

                gtA, gpA = get_gt_gp(indA, srcA)
                gtB, gpB = get_gt_gp(indB, srcB)
                gtC, gpC = get_gt_gp(indC, srcC)
                rawA = get_raw_h5_single(indA)
                rawB = get_raw_h5_single(indB)
                rawC = get_raw_h5_single(indC)

                # Polarity self-check on entire chromosome (imputed GP>=0.99 hom vs raw SingleAllele TV)
                for lbl, gt_x, gp_x, raw_x in [(indA, gtA, gpA, rawA), (indB, gtB, gpB, rawB), (indC, gtC, gpC, rawC)]:
                    dos_x = gt_x.sum(axis=1)
                    mgp_x = gp_x.max(axis=1)
                    chk = tv_h5 & (mgp_x >= 0.99) & ((dos_x == 0) | (dos_x == 2)) & (raw_x >= 0)
                    conc = float(((dos_x[chk] // 2) == raw_x[chk]).mean()) if chk.sum() > 0 else float("nan")
                    assert conc >= 0.985, f"Polarity sanity check FAILED for {lbl} on chr{ch}: {conc:.4f} (n={chk.sum()})"

                # 3-way GP>=0.99 diploid compatibility inside [cm0, cm1]
                dosA, dosB, dosC = gtA.sum(1), gtB.sum(1), gtC.sum(1)
                hiA, hiB, hiC = gpA.max(1) >= 0.99, gpB.max(1) >= 0.99, gpC.max(1) >= 0.99
                m3 = in_win & hiA & hiB & hiC
                dA, dB, dC, tv3 = dosA[m3], dosB[m3], dosC[m3], tv_h5[m3]
                oh_AB = int(((dA - dB) == 2).sum() + ((dB - dA) == 2).sum())
                oh_AC = int(((dA - dC) == 2).sum() + ((dC - dA) == 2).sum())
                oh_BC = int(((dB - dC) == 2).sum() + ((dC - dB) == 2).sum())
                oh_AB_tv = int((tv3 & (np.abs(dA - dB) == 2)).sum())
                oh_AC_tv = int((tv3 & (np.abs(dA - dC) == 2)).sum())
                oh_BC_tv = int((tv3 & (np.abs(dB - dC) == 2)).sum())
                # 3-way diploid conflict: no allele (0 or 1) is carried by all three
                has0 = (dA < 2) & (dB < 2) & (dC < 2)
                has1 = (dA > 0) & (dB > 0) & (dC > 0)
                conf3 = ~(has0 | has1)
                n_conf3 = int(conf3.sum())
                n_conf3_tv = int((conf3 & tv3).sum())
                # Bridge signature: one individual is het (1) while the other two are opposite homozygotes (0 vs 2)
                br_A = int(((dA == 1) & (np.abs(dB - dC) == 2)).sum())
                br_B = int(((dB == 1) & (np.abs(dA - dC) == 2)).sum())
                br_C = int(((dC == 1) & (np.abs(dA - dB) == 2)).sum())

                # Raw un-imputed 2M mismatch ratios for all 3 pairs (inside vs outside on same chr)
                def raw_pair_ratio(r1, r2):
                    val = (r1 >= 0) & (r2 >= 0)
                    mi = in_win & val
                    mo = (~in_win) & val
                    ni, no = int(mi.sum()), int(mo.sum())
                    r_all = float((r1[mi] != r2[mi]).mean() / max((r1[mo] != r2[mo]).mean(), 1e-9)) if ni and no else float("nan")
                    mit, mot = mi & tv_h5, mo & tv_h5
                    nit, not_ = int(mit.sum()), int(mot.sum())
                    r_tv = float((r1[mit] != r2[mit]).mean() / max((r1[mot] != r2[mot]).mean(), 1e-9)) if nit and not_ else float("nan")
                    return ni, r_all, nit, r_tv

                nAB, rAB, ntAB, rtAB = raw_pair_ratio(rawA, rawB)
                nAC, rAC, ntAC, rtAC = raw_pair_ratio(rawA, rawC)
                nBC, rBC, ntBC, rtBC = raw_pair_ratio(rawB, rawC)

                # Phased haplotype copy-parity check (full interval + 1 cM tiles)
                def best_strand_pair(g1, g2, mask):
                    sub1, sub2 = g1[mask], g2[mask]
                    best_mm, best_ij = 2.0, (0, 0)
                    all_mm = {}
                    for i1 in (0, 1):
                        for i2 in (0, 1):
                            mm = float((sub1[:, i1] != sub2[:, i2]).mean())
                            all_mm[(i1, i2)] = mm
                            if mm < best_mm:
                                best_mm, best_ij = mm, (i1, i2)
                    return best_ij, best_mm, all_mm

                (hA_B, hB_A), mm_AB, all_AB = best_strand_pair(gtA, gtB, in_win)
                (hA_C, hC_A), mm_AC, all_AC = best_strand_pair(gtA, gtC, in_win)
                (hB_C, hC_B), mm_BC, all_BC = best_strand_pair(gtB, gtC, in_win)
                # Alternate A copy mismatch for C
                alt_hA_C = 1 - hA_B
                mm_AC_sameA = min(all_AC[(hA_B, 0)], all_AC[(hA_B, 1)])
                mm_AC_oppA = min(all_AC[(alt_hA_C, 0)], all_AC[(alt_hA_C, 1)])
                same_strand_full = int(hA_B == hA_C)

                # 1.0 cM sub-tile vote (robust to GLIMPSE2 switch errors across full window)
                tile_edges = np.arange(cm0, cm1 + 0.01, 1.0)
                if len(tile_edges) < 2:
                    tile_edges = np.array([cm0, cm1])
                tile_same, tile_opp, tile_tot = 0, 0, 0
                for te0, te1 in zip(tile_edges[:-1], tile_edges[1:]):
                    if te1 - te0 < 0.4:
                        continue
                    tm = (cm_h5 >= te0) & (cm_h5 <= te1)
                    if tm.sum() < 40:
                        continue
                    (taB, _), mm_t1, _ = best_strand_pair(gtA, gtB, tm)
                    (taC, _), mm_t2, _ = best_strand_pair(gtA, gtC, tm)
                    tile_tot += 1
                    if taB == taC:
                        tile_same += 1
                    else:
                        tile_opp += 1

                # Core fixed consensus (sites where all 3 share one fixed allele on GP>=0.99 homs)
                conf3_full = ~(((dosA < 2) & (dosB < 2) & (dosC < 2)) | ((dosA > 0) & (dosB > 0) & (dosC > 0)))
                core_mask = m3 & (~conf3_full)
                # Strict homozygous consensus where >= 1 of (A,B,C) is hom and all 3 are compatible
                hom_is0 = core_mask & ((dosA == 0) | (dosB == 0) | (dosC == 0)) & (~((dosA == 2) | (dosB == 2) | (dosC == 2)))
                hom_is1 = core_mask & ((dosA == 2) | (dosB == 2) | (dosC == 2)) & (~((dosA == 0) | (dosB == 0) | (dosC == 0)))
                c_sel = hom_is0 | hom_is1
                c_bps = pos_mj[c_sel]
                c_refs = ref_h5[c_sel]
                c_alts = alt_h5[c_sel]
                c_al = np.where(hom_is1[c_sel], 1, 0).astype(np.int8)

                # Study 52 modern 159 .DG carrier count (dip_oh <= 1 on c_sel)
                mod_0oh, mod_le1oh, mod_lev_le1, mod_ceu_le1 = 0, 0, 0, 0
                if c_sel.sum() >= 20:
                    c_idx = np.where(c_sel)[0]
                    gt_mod = f_s52["calldata/GT"][c_idx, :, :][:, mod_indices, :].sum(axis=2)  # (K, 159)
                    opp = ((c_al[:, None] == 0) & (gt_mod == 2)) | ((c_al[:, None] == 1) & (gt_mod == 0))
                    oh_m = opp.sum(axis=0)
                    mod_0oh = int((oh_m == 0).sum())
                    mod_le1oh = int((oh_m <= 1).sum())
                    for gi, ohv in zip(mod_gids, oh_m.tolist()):
                        if ohv <= 1:
                            p = mod_meta[gi]
                            if "CEU" in p:
                                mod_ceu_le1 += 1
                            elif any(k in p for k in ("Palest", "Druze", "Bedouin", "Jordan", "Samarit")):
                                mod_lev_le1 += 1

                # Study 22 cross-pair pileup count on this window
                ov_pairs = 0
                ov_levs = set()
                for sr in s22_segs:
                    if int(sr["chrom"]) == ch:
                        s0, s1 = float(sr["start_cm"]), float(sr["end_cm"])
                        if min(s1, cm1) - max(s0, cm0) >= 2.0:
                            ov_pairs += 1
                            ov_levs.add(sr["levant_id"])

                # Query 1000G EUR & ALL AC/AN + EUR503 dip_oh on [bp0 - 1.5Mb, bp1 + 1.5Mb]
                pad_bp0 = max(1, bp0 - 2_000_000)
                pad_bp1 = min(GRCH37_CHR_LEN[ch], bp1 + 2_000_000)
                eur_ac, all_ac, kg_core_m, kg_eur_0oh, kg_eur_le1oh = query_1000g_ac_and_eur_gt(
                    ch, pad_bp0, pad_bp1, eur_file, all_file, c_bps, c_refs, c_alts, c_al
                )

                summary_rows.append(dict(
                    trio_id=tid, group=tgrp, chrom=ch,
                    indA=indA, indB=indB, indC=indC,
                    bp_start=bp0, bp_end=bp1, span_mb=f"{span_mb:.3f}",
                    cm_start=f"{cm0:.3f}", cm_end=f"{cm1:.3f}", span_cm=f"{span_cm:.3f}",
                    cm_per_mb=f"{cm_per_mb:.2f}", n_h5_snps=n_h5,
                    snps_per_cm=f"{snps_per_cm:.1f}", snps_per_mb=f"{snps_per_mb:.1f}",
                    pass_s52_220=int(snps_per_cm >= 220.0),
                    dist_cen_mb=f"{dist_cen_mb:.2f}", dist_tel_mb=f"{dist_tel_mb:.2f}",
                    n_gp99_all3=int(m3.sum()),
                    oh_AB=oh_AB, oh_AC=oh_AC, oh_BC=oh_BC,
                    oh_AB_tv=oh_AB_tv, oh_AC_tv=oh_AC_tv, oh_BC_tv=oh_BC_tv,
                    n_3way_conflict=n_conf3, n_3way_conflict_tv=n_conf3_tv,
                    bridge_hetA=br_A, bridge_hetB=br_B, bridge_hetC=br_C,
                    raw_AB_n=nAB, raw_AB_ratio=f"{rAB:.3f}", raw_AB_tv_n=ntAB, raw_AB_tv_ratio=f"{rtAB:.3f}",
                    raw_AC_n=nAC, raw_AC_ratio=f"{rAC:.3f}", raw_AC_tv_n=ntAC, raw_AC_tv_ratio=f"{rtAC:.3f}",
                    raw_BC_n=nBC, raw_BC_ratio=f"{rBC:.3f}", raw_BC_tv_n=ntBC, raw_BC_tv_ratio=f"{rtBC:.3f}",
                    phased_hA_for_B=hA_B, phased_hA_for_C=hA_C, same_strand_full=same_strand_full,
                    mm_AB_best=f"{mm_AB:.4f}", mm_AC_sameA=f"{mm_AC_sameA:.4f}", mm_AC_oppA=f"{mm_AC_oppA:.4f}",
                    mm_BC_best=f"{mm_BC:.4f}",
                    tile1cm_same=tile_same, tile1cm_opp=tile_opp, tile1cm_tot=tile_tot,
                    s22_overlap_pairs=ov_pairs, s22_overlap_levants=len(ov_levs),
                    core_cons_snps=int(c_sel.sum()),
                    mod159_0oh=mod_0oh, mod159_le1oh=mod_le1oh,
                    mod_lev_le1oh=mod_lev_le1, mod_ceu_le1oh=mod_ceu_le1,
                    kg_eur503_0oh=kg_eur_0oh, kg_eur503_le1oh=kg_eur_le1oh,
                    arch_note=arch_note,
                ))
                print(
                    f"  {tid:16s} chr{ch}:{bp0/1e6:.2f}-{bp1/1e6:.2f}Mb ({span_cm:.2f}cM, {snps_per_cm:.0f}snp/cM) | "
                    f"3wayConf={n_conf3}/{int(m3.sum())} (brA={br_A},B={br_B},C={br_C}) | "
                    f"strandSame={same_strand_full} tiles={tile_same}/{tile_tot} | "
                    f"rawTV=({rtAB:.2f},{rtAC:.2f},{rtBC:.2f}) | mod159={mod_le1oh} kgEUR={kg_eur_le1oh}",
                    flush=True,
                )

                # --- Official genetic_kinship.phase_review v0 (PSS, strictly raw partner alleles!) ---
                # Build arrays on H5 sites inside [cm0 - 1.5, cm1 + 1.5] that match 1000G EUR & ALL biallelic
                win_specs = [("core", cm0, cm1)]
                if tid in ("T1_chr10_R3361", "T2_chr1_I11095"):
                    win_specs.append(("flanked", max(float(cm_h5[0]), cm0 - 1.5), min(float(cm_h5[-1]), cm1 + 1.5)))

                keep_hi = []
                ones_eur_l, zeros_eur_l, ones_all_l, zeros_all_l = [], [], [], []
                for hi in np.where((cm_h5 >= cm0 - 2.0) & (cm_h5 <= cm1 + 2.0))[0]:
                    bp = int(pos_mj[hi])
                    if bp not in eur_ac or bp not in all_ac:
                        continue
                    er, ea, e1, e0 = eur_ac[bp]
                    ar, aa, a1, a0 = all_ac[bp]
                    if (er, ea) != (chr(int(ref_h5[hi])), chr(int(alt_h5[hi]))) or (ar, aa) != (er, ea):
                        continue
                    keep_hi.append(hi)
                    ones_eur_l.append(e1); zeros_eur_l.append(e0)
                    ones_all_l.append(a1); zeros_all_l.append(a0)

                khi = np.array(keep_hi, dtype=np.int32)
                pr_chrom = np.full(len(khi), ch, dtype=np.int32)
                pr_bp = pos_mj[khi].astype(np.int64)
                pr_cm = cm_h5[khi].astype(np.float64)
                pr_tv = tv_h5[khi].astype(bool)
                pr_1eur = np.array(ones_eur_l, dtype=np.int32)
                pr_0eur = np.array(zeros_eur_l, dtype=np.int32)
                pr_1all = np.array(ones_all_l, dtype=np.int32)
                pr_0all = np.array(zeros_all_l, dtype=np.int32)

                ppl_data = {
                    indA: (gtA[khi], rawA[khi]),
                    indB: (gtB[khi], rawB[khi]),
                    indC: (gtC[khi], rawC[khi]),
                }
                perms = [
                    (f"focal_{indA}", [indA, indB, indC]),
                    (f"focal_{indB}", [indB, indA, indC]),
                    (f"focal_{indC}", [indC, indA, indB]),
                ]
                cfg = study40_replay_config("PSS", mode="challenge")

                for wtag, w0, w1 in win_specs:
                    for ptag, ppl in perms:
                        p0_gt = ppl_data[ppl[0]][0]
                        s1_raw = ppl_data[ppl[1]][1]
                        s2_raw = ppl_data[ppl[2]][1]
                        obs = [PhasedDiploid(p0_gt), SingleAllele(s1_raw), SingleAllele(s2_raw)]
                        for ref_p, ones, zeros in [("EUR", pr_1eur, pr_0eur), ("ALL", pr_1all, pr_0all)]:
                            data_d = dict(
                                people=ppl, marker_stage="unspaced",
                                chrom=pr_chrom, bp=pr_bp, cm=pr_cm, tv=pr_tv,
                                ones=ones, zeros=zeros, observations=obs,
                            )
                            res = review_phase(data_d, "PSS", (ch, w0, w1), config=cfg)
                            sp = res.sumprod_pooled
                            sp_tv = res.sumprod_tv
                            fh = res.fhmm_pooled
                            cov = res.coverage
                            fh_mc = float(np.mean(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else float("nan")
                            fh_maxc = float(np.max(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else float("nan")
                            pr_rows.append(dict(
                                trio_id=tid, group=tgrp, win_tag=wtag, perm=ptag, ref_panel=ref_p,
                                people=",".join(ppl), chrom=ch, win_cm0=f"{w0:.3f}", win_cm1=f"{w1:.3f}",
                                status=res.status, eligible=int(cov.eligible),
                                used_ts=cov.used_ts, used_tv=cov.used_tv,
                                event_label=res.event_label,
                                sp_map=sp.map_class if sp else "NA",
                                sp_map_prob=f"{sp.map_prob:.4f}" if sp else "NA",
                                sp_p_cont=f"{sp.post['continuous']:.4f}" if sp else "NA",
                                sp_p_phase=f"{sp.post['phase_error']:.4f}" if sp else "NA",
                                sp_p_bound=f"{sp.post['genuine_boundary']:.4f}" if sp else "NA",
                                sp_p_bg=f"{sp.post['background_subgroup']:.4f}" if sp else "NA",
                                sp_opp_bridge_p=f"{sp.nonshared_opposite_bridge_prob:.4f}" if sp else "NA",
                                sp_tv_map=sp_tv.map_class if sp_tv else "NA",
                                sp_tv_p_cont=f"{sp_tv.post['continuous']:.4f}" if sp_tv else "NA",
                                sp_tv_p_bg=f"{sp_tv.post['background_subgroup']:.4f}" if sp_tv else "NA",
                                fh_map=fh.map_class if fh else "NA",
                                fh_mean_common=f"{fh_mc:.4f}" if np.isfinite(fh_mc) else "NA",
                                fh_max_common=f"{fh_maxc:.4f}" if np.isfinite(fh_maxc) else "NA",
                                fh_exp_sw=f"{fh.exp_switches_total:.3f}" if fh else "NA",
                                fh_exp_bd=f"{fh.exp_boundaries:.3f}" if fh else "NA",
                                flags=";".join(res.flags) if res.flags else "none",
                            ))

    write_tsv(OUT / "stage1a_trio_samecopy_summary.tsv", summary_rows)
    write_tsv(OUT / "stage1a_trio_phase_review.tsv", pr_rows)
    print(f"[Part A] Wrote {len(summary_rows)} summary rows and {len(pr_rows)} phase_review rows.", flush=True)


def run_part_b(d2m: dict) -> None:
    print("\n=== PART B: Zero-Download AADR 2M Prescreen of All 9 Sidon Burials x MJ35 + S22 Hubs ===", flush=True)
    chrom = d2m["chrom"]
    bp = d2m["bp"]
    cm = d2m["cm"]
    tv = d2m["is_tv"]
    raw_2m = d2m["raw_2m"]
    samps35 = [s for s in d2m["samps35"] if s != "I14852.AG"]  # 34 distinct MJ individuals

    # Precompute chromosome slices and 4 cM sliding windows (step 1 cM)
    chr_slices = {}
    win_defs = []
    for ch in range(1, 23):
        idx = np.where(chrom == ch)[0]
        chr_slices[ch] = idx
        cm_c = cm[idx]
        cmax = float(cm_c[-1])
        w0 = 0.0
        while w0 + 4.0 <= cmax + 0.5:
            w1 = w0 + 4.0
            i0 = int(np.searchsorted(cm_c, w0, side="left"))
            i1 = int(np.searchsorted(cm_c, w1, side="right"))
            if i1 - i0 >= 250:
                win_defs.append((ch, w0, w1, idx[i0], idx[i1 - 1] + 1, int(bp[idx[i0]]), int(bp[idx[i1 - 1]])))
            w0 += 1.0
    print(f"[Part B] Prepared {len(win_defs)} 4-cM sliding windows across 22 autosomes.", flush=True)

    # 1. Genome-wide summary + 4 cM sliding-window scan across all 9 Sidon x 34 MJ (+ 2 positive controls)
    gw_rows = []
    win_hits = []

    def scan_pair(sid: str, s_anc: str, mjid: str, is_ctrl: int = 0):
        g1 = raw_2m[sid]
        g2 = raw_2m[mjid]
        valid = (g1 < 3) & (g2 < 3)
        diff = (g1 != g2) & valid
        v_tv = valid & tv
        d_tv = diff & tv
        n_all = int(valid.sum())
        n_tv = int(v_tv.sum())
        mm_all = float(diff.sum() / max(n_all, 1))
        mm_tv = float(d_tv.sum() / max(n_tv, 1))

        # Prefix sums for O(1) window queries!
        c_val = np.concatenate([[0], np.cumsum(valid, dtype=np.int32)])
        c_dif = np.concatenate([[0], np.cumsum(diff, dtype=np.int32)])
        c_vtv = np.concatenate([[0], np.cumsum(v_tv, dtype=np.int32)])
        c_dtv = np.concatenate([[0], np.cumsum(d_tv, dtype=np.int32)])

        # Per-chr background mismatch
        chr_bg_all = {}
        chr_bg_tv = {}
        for ch, cidx in chr_slices.items():
            a, b = int(cidx[0]), int(cidx[-1]) + 1
            nv = int(c_val[b] - c_val[a])
            nd = int(c_dif[b] - c_dif[a])
            ntv = int(c_vtv[b] - c_vtv[a])
            ndtv = int(c_dtv[b] - c_dtv[a])
            chr_bg_all[ch] = nd / max(nv, 1)
            chr_bg_tv[ch] = ndtv / max(ntv, 1)

        raw_w = []
        best_r = 9.9
        best_loc = "none"
        for ch, w0, w1, i0, i1, bp0, bp1 in win_defs:
            nv = int(c_val[i1] - c_val[i0])
            ntv = int(c_vtv[i1] - c_vtv[i0])
            if nv < 200 or ntv < 40:
                continue
            r_all = (int(c_dif[i1] - c_dif[i0]) / nv) / max(chr_bg_all[ch], 1e-6)
            r_tv = (int(c_dtv[i1] - c_dtv[i0]) / ntv) / max(chr_bg_tv[ch], 1e-6)
            score = max(r_all, r_tv)
            if score < best_r:
                best_r = score
                best_loc = f"chr{ch}:{w0:.0f}-{w1:.0f}cM"
            if r_all < 0.72 and r_tv < 0.72:
                raw_w.append((ch, w0, w1, i0, i1, bp0, bp1))

        # Merge overlapping windows on same chromosome
        merged = []
        for w in raw_w:
            if merged and merged[-1][0] == w[0] and w[1] <= merged[-1][2] + 0.5:
                prev = merged[-1]
                merged[-1] = (prev[0], prev[1], max(prev[2], w[2]), prev[3], max(prev[4], w[4]), prev[5], max(prev[6], w[6]))
            else:
                merged.append(w)

        for ch, w0, w1, i0, i1, bp0, bp1 in merged:
            nv = int(c_val[i1] - c_val[i0])
            nd = int(c_dif[i1] - c_dif[i0])
            ntv = int(c_vtv[i1] - c_vtv[i0])
            ndtv = int(c_dtv[i1] - c_dtv[i0])
            r_all = (nd / nv) / max(chr_bg_all[ch], 1e-6)
            r_tv = (ndtv / ntv) / max(chr_bg_tv[ch], 1e-6)
            cen0, cen1 = GRCH37_CENTROMERES[ch]
            ov_cen = int(bp0 <= cen1 and bp1 >= cen0)
            ov_mhc = int(ch == 6 and bp0 <= 34_000_000 and bp1 >= 25_000_000)
            win_hits.append(dict(
                sidon_id=sid, sidon_anc=s_anc, is_control=is_ctrl, mj_id=mjid,
                chrom=ch, bp_start=bp0, bp_end=bp1, cm_start=f"{w0:.1f}", cm_end=f"{w1:.1f}",
                span_cm=f"{w1-w0:.1f}", n_snps=nv, ratio_all=f"{r_all:.3f}",
                n_tv=ntv, ratio_tv=f"{r_tv:.3f}", ov_cen=ov_cen, ov_mhc=ov_mhc,
            ))

        return n_all, mm_all, n_tv, mm_tv, len(merged), best_r, best_loc

    # Positive controls first
    for c_a, c_b, lbl in [
        ("I14852.AG.TW", "ROQ7", "ctrl_2nd3rd_deg"),
        ("I11095.AG_aadr", "I11094.AG_aadr", "ctrl_full_sibs"),
    ]:
        na, ma, nt, mt, nh, br, bl = scan_pair(c_a, lbl, c_b, is_ctrl=1)
        gw_rows.append(dict(
            sidon_id=c_a, ancestry=lbl, date="control", cov_wg="NA",
            n_mj_pairs=1, mean_overlap_snps=na, mean_mm_all=f"{ma:.5f}", mean_mm_tv=f"{mt:.5f}",
            min_mm_tv=f"{mt:.5f}", min_mm_tv_partner=c_b,
            n_raw_win_hits=nh, best_win_max_ratio=f"{br:.3f}", best_win_loc=bl,
        ))
        print(f"  CONTROL {c_a} x {c_b}: mm_tv={mt:.5f}, n_hits={nh}, best={br:.3f} ({bl})", flush=True)

    for sid, anc, dt, cov in SIDON_9_META:
        overlaps, mms_a, mms_t = [], [], []
        min_mt, min_p = 9.9, ""
        tot_hits = 0
        best_r, best_l = 9.9, ""
        for mjid in samps35:
            na, ma, nt, mt, nh, br, bl = scan_pair(sid, anc, mjid, is_ctrl=0)
            overlaps.append(na); mms_a.append(ma); mms_t.append(mt)
            tot_hits += nh
            if mt < min_mt:
                min_mt, min_p = mt, mjid
            if br < best_r:
                best_r, best_l = br, f"{mjid}@{bl}"
        gw_rows.append(dict(
            sidon_id=sid, ancestry=anc, date=dt, cov_wg=f"{cov:.2f}",
            n_mj_pairs=len(samps35), mean_overlap_snps=int(np.mean(overlaps)),
            mean_mm_all=f"{np.mean(mms_a):.5f}", mean_mm_tv=f"{np.mean(mms_t):.5f}",
            min_mm_tv=f"{min_mt:.5f}", min_mm_tv_partner=min_p,
            n_raw_win_hits=tot_hits, best_win_max_ratio=f"{best_r:.3f}", best_win_loc=best_l,
        ))
        print(f"  {sid:8s} ({anc:17s}, {cov:.2f}x): mean_mm_tv={np.mean(mms_t):.5f} | min={min_mt:.5f} ({min_p}) | raw_hits={tot_hits} | best={best_r:.3f} ({best_l})", flush=True)

    # Explicit audit of SI-45.SG on Study 18's chr4:48.818-57.263 cM lead (I13862, I13868, SB605)
    print("\n  [Audit] SI-45.SG on Study 18 chr4:48.818-57.263 cM (I13862.AG, I13868.AG, SB605.SG):", flush=True)
    m_c4 = chrom == 4
    in_s18 = m_c4 & (cm >= 48.818) & (cm <= 57.263)
    out_s18 = m_c4 & (~in_s18)
    g_si45 = raw_2m["SI-45.SG"]
    for p_id in ("I13862.AG", "I13868.AG", "SB605.SG", "ROQ13", "R3359.SG"):
        gp = raw_2m[p_id]
        val = (g_si45 < 3) & (gp < 3)
        mi, mo = in_s18 & val, out_s18 & val
        mit, mot = mi & tv, mo & tv
        ra = float((g_si45[mi] != gp[mi]).mean() / (g_si45[mo] != gp[mo]).mean())
        rt = float((g_si45[mit] != gp[mit]).mean() / (g_si45[mot] != gp[mot]).mean())
        print(f"    SI-45.SG x {p_id:10s}: n={int(mi.sum())} ratio_all={ra:.3f} | tv_n={int(mit.sum())} ratio_tv={rt:.3f}", flush=True)

    # 2. Match all 9 Sidon burials against Study 22's 71 euchromatic cluster anchors (raw 2M mismatch ratio)
    s22_cl = list(csv.DictReader((S22_OUT / "stage1_multicarrier_clusters.tsv").open(), delimiter="\t"))
    hub_rows = []
    for cl in s22_cl:
        cid = cl["cluster_id"]
        ch = int(cl["chrom"])
        bp0, bp1 = int(cl["core_start_bp"]), int(cl["core_end_bp"])
        anc_lev = cl["levant_id"]
        if anc_lev not in raw_2m:
            continue
        m_ch = chrom == ch
        in_c = m_ch & (bp >= bp0) & (bp <= bp1)
        out_c = m_ch & (~in_c)
        g_anc = raw_2m[anc_lev]
        # Also get first MJ carrier from mj_carriers_ge4
        mj_list = [x.strip() for x in cl["mj_carriers_ge4"].split(",") if x.strip() in raw_2m]
        for sid, anc, dt, cov in SIDON_9_META:
            gs = raw_2m[sid]
            val = (gs < 3) & (g_anc < 3)
            mi, mo = in_c & val, out_c & val
            ni = int(mi.sum())
            if ni < 80:
                continue
            ra = float((gs[mi] != g_anc[mi]).mean() / max((gs[mo] != g_anc[mo]).mean(), 1e-9))
            mit, mot = mi & tv, mo & tv
            nit = int(mit.sum())
            rt = float((gs[mit] != g_anc[mit]).mean() / max((gs[mot] != g_anc[mot]).mean(), 1e-9)) if nit >= 15 else float("nan")
            if ra < 0.72 and (not np.isfinite(rt) or rt < 0.72):
                # Also check against lead MJ carrier
                mj_ra, mj_rt = float("nan"), float("nan")
                lead_mj = mj_list[0] if mj_list else ""
                if lead_mj:
                    gm = raw_2m[lead_mj]
                    vm = (gs < 3) & (gm < 3)
                    mmi, mmo = in_c & vm, out_c & vm
                    mmit, mmot = mmi & tv, mmo & tv
                    if mmi.sum() >= 50:
                        mj_ra = float((gs[mmi] != gm[mmi]).mean() / max((gs[mmo] != gm[mmo]).mean(), 1e-9))
                    if mmit.sum() >= 15:
                        mj_rt = float((gs[mmit] != gm[mmit]).mean() / max((gs[mmot] != gm[mmot]).mean(), 1e-9))
                hub_rows.append(dict(
                    cluster_id=cid, chrom=ch, bp_start=bp0, bp_end=bp1,
                    levant_anchor=anc_lev, sidon_id=sid, sidon_anc=anc,
                    n_snps_anc=ni, ratio_anc_all=f"{ra:.3f}",
                    n_tv_anc=nit, ratio_anc_tv=f"{rt:.3f}" if np.isfinite(rt) else "NA",
                    lead_mj=lead_mj,
                    ratio_mj_all=f"{mj_ra:.3f}" if np.isfinite(mj_ra) else "NA",
                    ratio_mj_tv=f"{mj_rt:.3f}" if np.isfinite(mj_rt) else "NA",
                ))

    win_hits.sort(key=lambda r: (r["is_control"], -float(r["span_cm"]), float(r["ratio_tv"])))
    hub_rows.sort(key=lambda r: float(r["ratio_anc_all"]))
    write_tsv(OUT / "stage1a_sidon9_gw_summary.tsv", gw_rows)
    write_tsv(OUT / "stage1a_sidon9_raw2m_windows.tsv", win_hits,
              ["sidon_id","sidon_anc","is_control","mj_id","chrom","bp_start","bp_end","cm_start","cm_end","span_cm","n_snps","ratio_all","n_tv","ratio_tv","ov_cen","ov_mhc"])
    write_tsv(OUT / "stage1a_sidon9_s22_hub_matches.tsv", hub_rows,
              ["cluster_id","chrom","bp_start","bp_end","levant_anchor","sidon_id","sidon_anc","n_snps_anc","ratio_anc_all","n_tv_anc","ratio_anc_tv","lead_mj","ratio_mj_all","ratio_mj_tv"])
    print(f"[Part B] Wrote {len(gw_rows)} gw rows, {len(win_hits)} raw2m window hits, {len(hub_rows)} S22 hub matches.", flush=True)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    d2m = load_2m_all()
    run_part_a(d2m)
    run_part_b(d2m)
    print("\n[Stage 1A COMPLETE]", flush=True)


if __name__ == "__main__":
    main()
