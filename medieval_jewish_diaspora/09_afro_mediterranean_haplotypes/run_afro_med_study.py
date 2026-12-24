#!/usr/bin/env python3
"""
Study 09 (medieval_jewish_diaspora/09_afro_mediterranean_haplotypes):
Strictly public genome-wide screen of Afro-Mediterranean founder haplotypes in Ashkenazi
and diaspora Jewish populations, followed by deep public dissection of the chr3p21.31
(44.0-53.0 Mb) recombination-desert haplotype across GH_272, Bray 467, Behar/khazar3
(1,774), AADR v66.p1 (23,098), Carrion et al. Cell 2026 (243), 35 phased diploid medieval
Jewish genomes (Erfurt, Tarrega, Norwich), and the 19-panel genetic-networks release (6,088).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam
from scipy.stats import beta as beta_dist, mannwhitneyu

# GRCh37 chr3p21.31 windows (defined by recombination desert & 1-Mb tiling)
W_AFRO_LO, W_AFRO_HI = 44_000_000, 53_000_000
W_CORE_LO, W_CORE_HI = 46_000_000, 52_000_000
W_LEFT_LO, W_LEFT_HI = 44_000_000, 46_000_000
W_RIGHT_LO, W_RIGHT_HI = 49_000_000, 52_000_000

TV_PAIRS = {frozenset(("A", "C")), frozenset(("A", "T")), frozenset(("G", "C")), frozenset(("G", "T"))}

# Known high-coverage public HGDP Mediterranean/Levantine carriers on chr3p21.31 (Gate 1)
HGDP_CHECK_IDS = ["HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG", "HGDP00561.DG"]


def is_tv(a1: str, a2: str) -> bool:
    return frozenset((a1, a2)) in TV_PAIRS


def load_aadr_anno(anno_path: Path) -> dict[str, dict]:
    anno = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        header = [h.strip().strip('"') for h in f.readline().rstrip("\n").split("\t")]
        col_gid = 0
        col_mid = next(i for i, h in enumerate(header) if h == "Individual ID")
        col_pub = next(i for i, h in enumerate(header) if h == "Publication abbreviation")
        col_date = next(i for i, h in enumerate(header) if h.startswith("Date mean in BP"))
        col_date_full = next(i for i, h in enumerate(header) if h.startswith("Full Date"))
        col_grp = next(i for i, h in enumerate(header) if h == "Group ID")
        col_loc = next(i for i, h in enumerate(header) if h == "Locality")
        col_ctry = next(i for i, h in enumerate(header) if h == "Political Entity")
        col_sex = next(i for i, h in enumerate(header) if h == "Molecular Sex")
        col_y = next(i for i, h in enumerate(header) if h.startswith("Y haplogroup") and "terminal" in h.lower())
        col_mt = next(i for i, h in enumerate(header) if h.startswith("mtDNA haplogroup"))
        col_ass = next(i for i, h in enumerate(header) if h == "ASSESSMENT")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= col_ass:
                continue
            gid = parts[col_gid].strip()
            try:
                bp = float(parts[col_date])
                mean_ce = round(1950.0 - bp, 1)
            except Exception:
                bp = None
                mean_ce = None
            anno[gid] = {
                "genetic_id": gid,
                "master_id": parts[col_mid].strip(),
                "pub": parts[col_pub].strip(),
                "date_bp": bp,
                "mean_ce": mean_ce,
                "full_date": parts[col_date_full].strip(),
                "group_id": parts[col_grp].strip(),
                "locality": parts[col_loc].strip(),
                "country": parts[col_ctry].strip(),
                "sex": parts[col_sex].strip(),
                "y_hap": parts[col_y].strip(),
                "mt_hap": parts[col_mt].strip(),
                "assessment": parts[col_ass].strip(),
            }
    return anno


def classify_region(country: str, group_id: str) -> str:
    c = (country or "").lower()
    g = (group_id or "").lower()
    if any(k in g for k in ("jew", "erfurt", "norwich", "tarrega", "roquetes", "samaritan")):
        return "Jewish_Samaritan"
    if any(k in c for k in ("morocco", "tunisia", "algeria", "libya", "egypt", "canary", "western sahara")) or any(
        k in g for k in ("mozabite", "berber", "morocc", "tunisi", "guanche", "carthage")
    ):
        return "North_Africa"
    if any(
        k in c
        for k in (
            "kenya", "ethiopia", "tanzania", "south africa", "nigeria", "cameroon", "ghana",
            "mali", "senegal", "sudan", "congo", "malawi", "zambia", "botswana", "namibia",
            "somalia", "uganda", "gambia", "sierra", "angola", "benin", "gabon", "burkina", "ivory",
        )
    ):
        return "Sub_Saharan_Africa"
    if any(
        k in c
        for k in ("israel", "palestine", "jordan", "lebanon", "syria", "yemen", "saudi", "oman", "bahrain", "iraq", "kuwait")
    ) or any(k in g for k in ("bedouin", "druze", "palestin", "levant", "yemen", "soqotra")):
        return "Levant_Arabia_Mesopotamia"
    if any(k in c for k in ("turkey", "cyprus", "greece", "armenia", "georgia", "azerbaijan", "iran")):
        return "Anatolia_Aegean_Caucasus_Iran"
    if any(k in c for k in ("italy", "spain", "portugal", "malta", "gibraltar", "sardinia")) or "sardinian" in g:
        return "Italy_Iberia_WestMed"
    if any(
        k in c
        for k in ("croatia", "serbia", "bulgaria", "romania", "albania", "montenegro", "bosnia", "macedonia", "slovenia", "hungary", "moldova")
    ):
        return "Balkans_Carpathian"
    if any(
        k in c
        for k in (
            "france", "germany", "austria", "switzerland", "netherlands", "belgium", "uk", "united kingdom",
            "ireland", "denmark", "sweden", "norway", "iceland", "poland", "czech", "slovakia",
            "lithuania", "latvia", "estonia", "finland", "ukraine", "belarus", "russia",
        )
    ):
        return "Central_North_East_Europe"
    return "Other_World"


def is_ancient(rec: dict) -> bool:
    gid = rec.get("genetic_id", "")
    bp = rec.get("date_bp")
    if bp is not None and bp > 0:
        return True
    if gid.endswith((".HO", ".DG")):
        return False
    if ".AG" in gid or ".TW" in gid or ".SG" in gid:
        if bp is None:
            pub = (rec.get("pub") or "").lower()
            if any(k in pub for k in ("sgdp", "hgdp", "1000g", "present", "mallick", "bergstrom", "lazaridis2014", "patterson2012")):
                return False
            return True
    return False


def unpack_packed_slice(buf: bytes, start_idx: int, n_keep: int) -> np.ndarray:
    b_start = start_idx // 4
    b_end = (start_idx + n_keep + 3) // 4
    raw = np.frombuffer(buf[b_start:b_end], dtype=np.uint8)
    out = np.empty(len(raw) * 4, dtype=np.uint8)
    out[0::4] = (raw >> 6) & 3
    out[1::4] = (raw >> 4) & 3
    out[2::4] = (raw >> 2) & 3
    out[3::4] = raw & 3
    off = start_idx - b_start * 4
    return out[off : off + n_keep].copy()


def unpack_full_row_at_indices(buf: bytes, byte_idx: np.ndarray, shift: np.ndarray) -> np.ndarray:
    raw = np.frombuffer(buf, dtype=np.uint8)
    return (raw[byte_idx] >> shift) & 3


def load_network_metadata(refs_dir: Path):
    people = {}
    chr3_links = defaultdict(list)
    with (refs_dir / "merged.jsonl").open() as f:
        for line in f:
            rec = json.loads(line)
            k = rec.get("kind")
            if k == "person":
                people[rec["id"]] = rec
            elif k == "link":
                sp = rec.get("span")
                if isinstance(sp, list) and len(sp) >= 3 and str(sp[0]) == "3":
                    lo, hi = int(sp[1]), int(sp[2])
                    if lo <= W_AFRO_HI and hi >= W_AFRO_LO:
                        chr3_links[rec["a"]].append((rec["b"], rec["network"], lo, hi))
                        chr3_links[rec["b"]].append((rec["a"], rec["network"], lo, hi))
    by_master = {}
    for pid, rec in people.items():
        by_master[pid] = rec
        mid = rec.get("master_id")
        if mid and mid not in by_master:
            by_master[mid] = rec
    return people, by_master, chr3_links


def read_plink_bed_chr3(prefix: Path, target_pos_a1_a2: dict[int, tuple[int, str, str]]):
    """Read PLINK .bim/.fam/.bed strictly for chr3 sites aligned to AADR chr3 slice."""
    fam_rows = []
    with Path(str(prefix) + ".fam").open() as f:
        for line in f:
            p = line.split()
            if p:
                fam_rows.append((p[0], p[1]))
    n_ind = len(fam_rows)
    row_bytes = (n_ind + 3) // 4

    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    ambig = {frozenset(("A", "T")), frozenset(("C", "G"))}
    snp_map = []  # (bim_idx, widx, flip)
    with Path(str(prefix) + ".bim").open() as f:
        for i, line in enumerate(f):
            p = line.split()
            if p[0] == "3":
                pos = int(p[3])
                hit = target_pos_a1_a2.get(pos)
                if hit is not None:
                    widx, a1, a2 = hit
                    b_a1, b_a2 = p[4], p[5]
                    if frozenset((a1, a2)) in ambig or frozenset((b_a1, b_a2)) in ambig:
                        continue
                    if b_a1 == a1 and b_a2 == a2:
                        snp_map.append((i, widx, False))
                    elif b_a1 == a2 and b_a2 == a1:
                        snp_map.append((i, widx, True))
                    elif comp.get(b_a1) == a1 and comp.get(b_a2) == a2:
                        snp_map.append((i, widx, False))
                    elif comp.get(b_a1) == a2 and comp.get(b_a2) == a1:
                        snp_map.append((i, widx, True))

    n_win = max(v[0] for v in target_pos_a1_a2.values()) + 1
    mat = np.full((n_ind, n_win), 3, dtype=np.uint8)
    # PLINK .bed SNP-major 2-bit codes (LSB first):
    # 00 (0) -> hom A1 (2 copies of A1)
    # 01 (1) -> missing (3)
    # 10 (2) -> het (1 copy of A1)
    # 11 (3) -> hom A2 (0 copies of A1)
    lut = np.array([2, 3, 1, 0], dtype=np.uint8)
    with Path(str(prefix) + ".bed").open("rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Unexpected PLINK .bed magic: {magic!r}"
        for bim_i, widx, flip in snp_map:
            f.seek(3 + bim_i * row_bytes)
            raw = np.frombuffer(f.read(row_bytes), dtype=np.uint8)
            g = np.empty(row_bytes * 4, dtype=np.uint8)
            g[0::4] = lut[raw & 3]
            g[1::4] = lut[(raw >> 2) & 3]
            g[2::4] = lut[(raw >> 4) & 3]
            g[3::4] = lut[(raw >> 6) & 3]
            g = g[:n_ind]
            if flip:
                g = np.where(g == 3, 3, 2 - g)
            mat[:, widx] = g
    return fam_rows, mat, len(snp_map)


def write_tsv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("")
        return
    keys = [k for k in rows[0].keys() if not k.startswith("_")]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--shared-public", type=Path, required=True)
    args = ap.parse_args()

    t0 = time.time()
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Load 19-panel genetic-networks metadata and AADR SNP/IND/ANNO metadata
    net_people, net_by_master, net_chr3_links = load_network_metadata(args.refs)
    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_zst = args.aadr_dir / "2M.geno.zst"
    anno_path = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"

    inds = []
    with ind_path.open() as f:
        for line in f:
            p = line.split()
            if p:
                inds.append((p[0], p[1], p[2]))
    n_ind = len(inds)
    gid_to_aadr = {inds[i][0]: i for i in range(n_ind)}
    anno = load_aadr_anno(anno_path)

    # Classify AADR individuals for allele-frequency reference pools (strictly public)
    ssa_idx = []
    eur_mod_idx = []
    we_all_idx = []
    eas_idx = []
    for i, (gid, sex, grp) in enumerate(inds):
        rec = anno.get(gid, {"country": "", "group_id": grp})
        reg = classify_region(rec.get("country", ""), rec.get("group_id", grp))
        anc = is_ancient(rec if rec else {"genetic_id": gid})
        if reg == "Sub_Saharan_Africa":
            ssa_idx.append(i)
        if reg in ("Italy_Iberia_WestMed", "Balkans_Carpathian", "Central_North_East_Europe", "Anatolia_Aegean_Caucasus_Iran"):
            we_all_idx.append(i)
            if not anc and reg in ("Central_North_East_Europe", "Italy_Iberia_WestMed"):
                eur_mod_idx.append(i)
        if rec.get("country", "") in ("China", "Japan", "Korea", "Vietnam", "Thailand", "Mongolia"):
            eas_idx.append(i)
    ssa_set = set(ssa_idx)
    eur_mod_set = set(eur_mod_idx)
    print(f"[{time.time()-t0:.1f}s] AADR pools: SSA={len(ssa_idx)}, EUR_mod={len(eur_mod_idx)}, WE_all={len(we_all_idx)}, EAS={len(eas_idx)}", flush=True)

    # 2. Load strictly public arrays from GH_272, 1000G CEU/TSI, Bray 467, and 1240k map
    t1_npz = np.load(args.shared_public / "aadr_cache/tier1_full.npz", allow_pickle=False)
    t1_ix = t1_npz["ix"].astype(np.int64)  # 1,145,078 indices into 1,243,531 AADR 2M SNPs
    t1_npz.close()

    # Load ONLY strictly public keys from tier2_matched.npz (GH_272)
    t2_npz = np.load(args.shared_public / "aadr_cache/tier2_matched.npz", allow_pickle=False)
    gh_t1_idx = t2_npz["t1_idx"].astype(np.int64)
    gh_chrom = t2_npz["chrom"].astype(np.int32)
    gh_bp37 = t2_npz["bp37"].astype(np.int64)
    gh_cm = t2_npz["cm"].astype(np.float64)
    gh_tv = t2_npz["is_tv"].astype(bool)
    gh_geno = t2_npz["gh_geno"].astype(np.uint8)  # (272, 232939), values 0/1/2/3
    t2_npz.close()
    gh_aadr_idx = t1_ix[gh_t1_idx]  # exact index in 2M.geno.zst for each of 232,939 GH_272 SNPs

    s1_npz = np.load(args.shared_public / "aadr_cache/sim_donors_1kg.npz", allow_pickle=False)
    eur1kg_geno_gh = s1_npz["geno"][:, gh_t1_idx].astype(np.uint8)  # (100, 232939)
    eur1kg_ids = list(s1_npz["ids"])
    eur1kg_groups = list(s1_npz["groups"])
    s1_npz.close()

    bb_npz = np.load(args.shared_public / "derived_calls/modern_arrays/BB_bray467_96k.npz", allow_pickle=False)
    bb_loc = bb_npz["loc"].astype(np.int64)  # index into 1,145,078
    bb_aadr_idx = t1_ix[bb_loc]
    bb_geno = bb_npz["g"].astype(np.uint8)  # (467, 95988)
    bb_npz.close()

    # Load AADR 2M .snp metadata for chr3:44-53 Mb slice
    c3_idx, c3_rs, c3_pos37, c3_cm, c3_a1, c3_a2 = [], [], [], [], [], []
    n_snp_total = 0
    with snp_path.open() as f:
        for i, line in enumerate(f):
            n_snp_total += 1
            p = line.split()
            if p[1] == "3":
                pos = int(p[3])
                if W_AFRO_LO <= pos <= W_AFRO_HI:
                    c3_idx.append(i)
                    c3_rs.append(p[0])
                    c3_pos37.append(pos)
                    c3_cm.append(float(p[2]) * 100.0)
                    c3_a1.append(p[4])
                    c3_a2.append(p[5])
    assert c3_idx == list(range(c3_idx[0], c3_idx[-1] + 1)), "chr3 slice not contiguous"
    c3_s0, n_c3 = c3_idx[0], len(c3_idx)
    c3_pos37_arr = np.array(c3_pos37, dtype=np.int64)
    c3_tv = np.array([is_tv(a, b) for a, b in zip(c3_a1, c3_a2)], dtype=bool)
    pos37_to_c3 = {p: i for i, p in enumerate(c3_pos37)}
    aadr_to_c3 = {c3_s0 + i: i for i in range(n_c3)}
    print(f"[{time.time()-t0:.1f}s] Loaded GH_272 ({gh_geno.shape}), 1000G EUR ({eur1kg_geno_gh.shape}), Bray467 ({bb_geno.shape}), chr3:44-53Mb ({n_c3} SNPs)", flush=True)

    # 3. Single streaming pass over AADR 2M.geno.zst:
    #    (a) Accumulate SSA and EUR_mod allele counts across ALL 232,939 genome-wide GH_272 SNPs (Experiment A!)
    #    (b) Extract chr3:44-53 Mb genotypes for ALL 23,098 individuals (Experiments B, C, D!)
    n_gh_snp = len(gh_aadr_idx)
    gh_byte_idx = gh_aadr_idx // 4
    gh_shift = (6 - 2 * (gh_aadr_idx % 4)).astype(np.uint8)

    ssa_called_gw = np.zeros(n_gh_snp, dtype=np.int32)
    ssa_a1_gw = np.zeros(n_gh_snp, dtype=np.int32)
    eur_called_gw = np.zeros(n_gh_snp, dtype=np.int32)
    eur_a1_gw = np.zeros(n_gh_snp, dtype=np.int32)

    mat_aadr_c3 = np.empty((n_ind, n_c3), dtype=np.uint8)
    c3_b0 = c3_s0 // 4
    c3_b1 = (c3_s0 + n_c3 + 3) // 4
    c3_off = c3_s0 - c3_b0 * 4

    print(f"[{time.time()-t0:.1f}s] Single streaming pass over AADR 2M.geno.zst (genome-wide AFR/EUR + all-23,098 chr3:44-53Mb)...", flush=True)
    proc = subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    assert hdr[0] == "TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp_total
    rlen = (n_snp_total + 3) // 4
    for i in range(n_ind):
        buf = proc.stdout.read(rlen)
        if len(buf) != rlen:
            raise RuntimeError(f"Short read at ind {i}")
        # chr3 slice for everyone
        raw3 = np.frombuffer(buf[c3_b0:c3_b1], dtype=np.uint8)
        tmp3 = np.empty(len(raw3) * 4, dtype=np.uint8)
        tmp3[0::4] = (raw3 >> 6) & 3
        tmp3[1::4] = (raw3 >> 4) & 3
        tmp3[2::4] = (raw3 >> 2) & 3
        tmp3[3::4] = raw3 & 3
        mat_aadr_c3[i] = tmp3[c3_off : c3_off + n_c3]
        # genome-wide frequencies for SSA and EUR_mod reference pools
        if i in ssa_set:
            g = unpack_full_row_at_indices(buf, gh_byte_idx, gh_shift)
            c = (g != 3)
            ssa_called_gw += c
            ssa_a1_gw += np.where(c, g, 0)
        elif i in eur_mod_set:
            g = unpack_full_row_at_indices(buf, gh_byte_idx, gh_shift)
            c = (g != 3)
            eur_called_gw += c
            eur_a1_gw += np.where(c, g, 0)
    proc.stdout.close()
    proc.wait()
    print(f"[{time.time()-t0:.1f}s] Finished single-pass AADR stream", flush=True)

    # =========================================================================
    # EXPERIMENT A: Hypothesis-Free Genome-Wide Afro-Mediterranean Screen (22 Autosomes)
    # =========================================================================
    p_ssa_a1 = np.where(ssa_called_gw >= 100, ssa_a1_gw / (2.0 * np.maximum(ssa_called_gw, 1)), np.nan)
    p_eur_a1 = np.where(eur_called_gw >= 100, eur_a1_gw / (2.0 * np.maximum(eur_called_gw, 1)), np.nan)

    # Also compute empirical GH_272 and 1000G CEU/TSI frequencies
    gh_c = (gh_geno != 3).sum(axis=0)
    gh_p_a1 = np.where(gh_c >= 200, np.where(gh_geno != 3, gh_geno, 0).sum(axis=0) / (2.0 * np.maximum(gh_c, 1)), np.nan)
    e1k_c = (eur1kg_geno_gh != 3).sum(axis=0)
    e1k_p_a1 = np.where(e1k_c >= 80, np.where(eur1kg_geno_gh != 3, eur1kg_geno_gh, 0).sum(axis=0) / (2.0 * np.maximum(e1k_c, 1)), np.nan)

    # Identify AFR-enriched, European-rare alleles on EITHER polarity (A1 or A2):
    #   afr_is_a1: p_ssa_a1 >= 0.15 and p_eur_a1 <= 0.01 and p_ssa_a1 / max(p_eur_a1, 0.0005) >= 20
    #   afr_is_a2: (1-p_ssa_a1) >= 0.15 and (1-p_eur_a1) <= 0.01 and (1-p_ssa_a1) / max(1-p_eur_a1, 0.0005) >= 20
    # Exclude chr6 MHC (25-35 Mb) and chr8p23 inversion (7-13 Mb)
    clean_gw = ~(((gh_chrom == 6) & (gh_bp37 >= 25_000_000) & (gh_bp37 <= 35_000_000)) |
                 ((gh_chrom == 8) & (gh_bp37 >= 7_000_000) & (gh_bp37 <= 13_000_000)))
    afr_is_a1 = clean_gw & np.isfinite(p_ssa_a1) & np.isfinite(p_eur_a1) & (p_ssa_a1 >= 0.15) & (p_eur_a1 <= 0.01) & (p_ssa_a1 / np.maximum(p_eur_a1, 0.0005) >= 20.0)
    afr_is_a2 = clean_gw & np.isfinite(p_ssa_a1) & np.isfinite(p_eur_a1) & ((1.0 - p_ssa_a1) >= 0.15) & ((1.0 - p_eur_a1) <= 0.01) & ((1.0 - p_ssa_a1) / np.maximum(1.0 - p_eur_a1, 0.0005) >= 20.0)
    afr_mask_gw = afr_is_a1 | afr_is_a2
    afr_idx_gw = np.where(afr_mask_gw)[0]
    afr_pol_a1 = afr_is_a1[afr_idx_gw]  # True if African-enriched allele is A1
    afr_tv_gw = gh_tv[afr_idx_gw]

    # Dosage of African-enriched alleles per person in GH_272 (272 x n_afr) and 1000G EUR (100 x n_afr)
    def afr_dosage(G_sub: np.ndarray, pol_a1: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        c = (G_sub != 3)
        dos = np.where(c, np.where(pol_a1[None, :], G_sub, 2 - G_sub), 0).astype(np.uint8)
        return c, dos

    gh_afr_c, gh_afr_dos = afr_dosage(gh_geno[:, afr_idx_gw], afr_pol_a1)
    e1k_afr_c, e1k_afr_dos = afr_dosage(eur1kg_geno_gh[:, afr_idx_gw], afr_pol_a1)

    gh_tot_rate = gh_afr_dos.sum(axis=1) / (2.0 * np.maximum(gh_afr_c.sum(axis=1), 1))
    e1k_tot_rate = e1k_afr_dos.sum(axis=1) / (2.0 * np.maximum(e1k_afr_c.sum(axis=1), 1))
    gh_tv_rate = gh_afr_dos[:, afr_tv_gw].sum(axis=1) / (2.0 * np.maximum(gh_afr_c[:, afr_tv_gw].sum(axis=1), 1))
    e1k_tv_rate = e1k_afr_dos[:, afr_tv_gw].sum(axis=1) / (2.0 * np.maximum(e1k_afr_c[:, afr_tv_gw].sum(axis=1), 1))

    mwu_all = mannwhitneyu(gh_tot_rate, e1k_tot_rate, alternative="greater")
    mwu_tv = mannwhitneyu(gh_tv_rate, e1k_tv_rate, alternative="greater")
    e1k_ceu_m = np.array([g == "CEU" for g in eur1kg_groups])
    e1k_tsi_m = np.array([g == "TSI" for g in eur1kg_groups])
    mwu_tsi = mannwhitneyu(gh_tot_rate, e1k_tot_rate[e1k_tsi_m], alternative="greater")

    print(
        f"[{time.time()-t0:.1f}s] Exp A genome-wide AFR-enriched EUR-rare SNPs: {len(afr_idx_gw)} (tv={int(afr_tv_gw.sum())}); "
        f"mean allele rate GH_272={gh_tot_rate.mean():.5f} vs 1000G_EUR={e1k_tot_rate.mean():.5f} "
        f"(CEU={e1k_tot_rate[e1k_ceu_m].mean():.5f}, TSI={e1k_tot_rate[e1k_tsi_m].mean():.5f}); "
        f"MWU p_all={mwu_all.pvalue:.2e}, p_tv={mwu_tv.pvalue:.2e}, p_vs_TSI={mwu_tsi.pvalue:.2e}",
        flush=True,
    )

    # Scan non-overlapping 4-Mb windows (step 2 Mb) across all 22 autosomes for multi-SNP Ashkenazi Afro-Med haplotype pockets!
    # A person is a "cluster carrier" in a window if they carry >= 4 distinct AFR-enriched SNPs in that 4-Mb window
    afr_ch = gh_chrom[afr_idx_gw]
    afr_bp = gh_bp37[afr_idx_gw]
    afr_cm = gh_cm[afr_idx_gw]
    gh_car_bin = (gh_afr_dos >= 1)
    e1k_car_bin = (e1k_afr_dos >= 1)

    win_rows = []
    for ch in range(1, 23):
        cmask = (afr_ch == ch)
        if cmask.sum() < 4:
            continue
        max_mb = int(afr_bp[cmask].max() // 1_000_000) + 1
        for mb0 in range(0, max_mb, 2):
            lo, hi = mb0 * 1_000_000, (mb0 + 4) * 1_000_000
            wm = cmask & (afr_bp >= lo) & (afr_bp < hi)
            n_s = int(wm.sum())
            if n_s < 4:
                continue
            gh_hits_per_person = gh_car_bin[:, wm].sum(axis=1)
            e1k_hits_per_person = e1k_car_bin[:, wm].sum(axis=1)
            gh_ge4 = int((gh_hits_per_person >= 4).sum())
            gh_ge6 = int((gh_hits_per_person >= 6).sum())
            e1k_ge4 = int((e1k_hits_per_person >= 4).sum())
            max_gh = int(gh_hits_per_person.max())
            max_e1k = int(e1k_hits_per_person.max())
            if gh_ge4 == 0:
                continue
            cm_span = float(afr_cm[wm].max() - afr_cm[wm].min())
            gh_mean_af = float(gh_afr_dos[:, wm].sum() / (2.0 * np.maximum(gh_afr_c[:, wm].sum(), 1)))
            e1k_mean_af = float(e1k_afr_dos[:, wm].sum() / (2.0 * np.maximum(e1k_afr_c[:, wm].sum(), 1)))
            n_tv_w = int(afr_tv_gw[wm].sum())
            gh_tv_max = int(gh_car_bin[:, wm & afr_tv_gw].sum(axis=1).max()) if n_tv_w > 0 else 0
            # Peak-carrier excess score: sum over GH_272 carriers of max(0, hits - 3)
            excess_score = int(np.maximum(0, gh_hits_per_person - 3).sum())
            win_rows.append({
                "chrom": ch,
                "mb_start": mb0,
                "mb_end": mb0 + 4,
                "cm_span": f"{cm_span:.2f}",
                "n_afr_snps": n_s,
                "n_afr_tv": n_tv_w,
                "gh272_carriers_ge4": gh_ge4,
                "gh272_carriers_ge6": gh_ge6,
                "gh272_max_hits": max_gh,
                "gh272_max_tv_hits": gh_tv_max,
                "eur1kg_carriers_ge4": e1k_ge4,
                "eur1kg_max_hits": max_e1k,
                "gh272_mean_af": f"{gh_mean_af:.5f}",
                "eur1kg_mean_af": f"{e1k_mean_af:.5f}",
                "excess_cluster_score": excess_score,
                "_sort": (gh_ge6, max_gh, excess_score, gh_ge4),
            })
    win_rows.sort(key=lambda r: (-r["gh272_max_hits"], -r["excess_cluster_score"], -r["gh272_carriers_ge4"]))
    # Merge overlapping top windows into distinct loci (greedy non-overlapping by peak)
    distinct_loci = []
    for r in win_rows:
        if any(d["chrom"] == r["chrom"] and not (r["mb_end"] <= d["mb_start"] or r["mb_start"] >= d["mb_end"]) for d in distinct_loci):
            continue
        r["locus_rank"] = len(distinct_loci) + 1
        distinct_loci.append(r)
    print(f"[{time.time()-t0:.1f}s] Exp A blind genome-wide distinct Afro-Med pockets (GH_272 >=4 hits): {len(distinct_loci)}", flush=True)
    for d in distinct_loci[:12]:
        print(f"  RANK #{d['locus_rank']:2d}: chr{d['chrom']}:{d['mb_start']}-{d['mb_end']}Mb ({d['cm_span']}cM) "
              f"n_afr={d['n_afr_snps']} (tv={d['n_afr_tv']}) GH_max={d['gh272_max_hits']} GH>=4:{d['gh272_carriers_ge4']} "
              f"GH>=6:{d['gh272_carriers_ge6']} EUR1k>=4:{d['eur1kg_carriers_ge4']} excess={d['excess_cluster_score']}", flush=True)

    # Also summarize chr3:44-53 Mb specifically inside the genome-wide Experiment A AFR-enriched grid
    c3_gw_m = (afr_ch == 3) & (afr_bp >= W_AFRO_LO) & (afr_bp <= W_AFRO_HI)
    n_c3_gw = int(c3_gw_m.sum())
    if n_c3_gw > 0:
        gh_c3_gw_rate = gh_afr_dos[:, c3_gw_m].sum() / (2.0 * np.maximum(gh_afr_c[:, c3_gw_m].sum(), 1))
        e1k_c3_gw_rate = e1k_afr_dos[:, c3_gw_m].sum() / (2.0 * np.maximum(e1k_afr_c[:, c3_gw_m].sum(), 1))
        gh_c3_gw_max = int(gh_car_bin[:, c3_gw_m].sum(axis=1).max())
        e1k_c3_gw_max = int(e1k_car_bin[:, c3_gw_m].sum(axis=1).max())
    else:
        gh_c3_gw_rate = e1k_c3_gw_rate = 0.0
        gh_c3_gw_max = e1k_c3_gw_max = 0

    exp_a_summary = [
        {"metric": "n_afr_enriched_eur_rare_snps", "gh_272": str(len(afr_idx_gw)), "eur_1kg_all": str(len(afr_idx_gw)), "eur_1kg_ceu": "-", "eur_1kg_tsi": "-", "mwu_p": "-"},
        {"metric": "n_afr_enriched_eur_rare_tv", "gh_272": str(int(afr_tv_gw.sum())), "eur_1kg_all": str(int(afr_tv_gw.sum())), "eur_1kg_ceu": "-", "eur_1kg_tsi": "-", "mwu_p": "-"},
        {"metric": "mean_afr_allele_rate_all", "gh_272": f"{gh_tot_rate.mean():.6f}", "eur_1kg_all": f"{e1k_tot_rate.mean():.6f}",
         "eur_1kg_ceu": f"{e1k_tot_rate[e1k_ceu_m].mean():.6f}", "eur_1kg_tsi": f"{e1k_tot_rate[e1k_tsi_m].mean():.6f}", "mwu_p": f"{mwu_all.pvalue:.3e}"},
        {"metric": "mean_afr_allele_rate_tv", "gh_272": f"{gh_tv_rate.mean():.6f}", "eur_1kg_all": f"{e1k_tv_rate.mean():.6f}",
         "eur_1kg_ceu": f"{e1k_tv_rate[e1k_ceu_m].mean():.6f}", "eur_1kg_tsi": f"{e1k_tv_rate[e1k_tsi_m].mean():.6f}", "mwu_p": f"{mwu_tv.pvalue:.3e}"},
        {"metric": "gh272_vs_tsi_all_p", "gh_272": f"{gh_tot_rate.mean():.6f}", "eur_1kg_all": "-", "eur_1kg_ceu": "-", "eur_1kg_tsi": f"{e1k_tot_rate[e1k_tsi_m].mean():.6f}", "mwu_p": f"{mwu_tsi.pvalue:.3e}"},
        {"metric": "distinct_4mb_pockets_ge4", "gh_272": str(len(distinct_loci)), "eur_1kg_all": str(sum(1 for d in distinct_loci if d["eur1kg_carriers_ge4"] > 0)), "eur_1kg_ceu": "-", "eur_1kg_tsi": "-", "mwu_p": "-"},
        {"metric": f"chr3_44_53mb_subset_n{n_c3_gw}_rate_maxhits", "gh_272": f"{gh_c3_gw_rate:.6f} (max={gh_c3_gw_max})",
         "eur_1kg_all": f"{e1k_c3_gw_rate:.6f} (max={e1k_c3_gw_max})", "eur_1kg_ceu": "-", "eur_1kg_tsi": "-", "mwu_p": "-"},
    ]

    # =========================================================================
    # EXPERIMENT B, C, D: Strictly Public Dissection of chr3p21.31 (chr3:44-53 Mb)
    # =========================================================================
    # Define the chr3p21.31 Afro-Mediterranean haplotype strictly from public AADR allele frequencies:
    #   Allele frequency in Sub-Saharan Africa >= 0.10 AND West Eurasian non-African frequency <= 0.02
    #   (strictly public, zero private input!)
    we_c3 = mat_aadr_c3[we_all_idx]
    we_c3_c = (we_c3 != 3).sum(axis=0)
    p_we_c3_a1 = np.where(we_c3_c >= 100, np.where(we_c3 != 3, we_c3, 0).sum(axis=0) / (2.0 * np.maximum(we_c3_c, 1)), np.nan)

    ssa_c3 = mat_aadr_c3[ssa_idx]
    ssa_c3_c = (ssa_c3 != 3).sum(axis=0)
    p_ssa_c3_a1 = np.where(ssa_c3_c >= 50, np.where(ssa_c3 != 3, ssa_c3, 0).sum(axis=0) / (2.0 * np.maximum(ssa_c3_c, 1)), np.nan)

    eas_c3 = mat_aadr_c3[eas_idx]
    eas_c3_c = (eas_c3 != 3).sum(axis=0)
    p_eas_c3_a1 = np.where(eas_c3_c >= 50, np.where(eas_c3 != 3, eas_c3, 0).sum(axis=0) / (2.0 * np.maximum(eas_c3_c, 1)), np.nan)

    c3_afr_is_a1 = np.isfinite(p_ssa_c3_a1) & np.isfinite(p_we_c3_a1) & (p_ssa_c3_a1 >= 0.10) & (p_we_c3_a1 <= 0.02) & (p_ssa_c3_a1 / np.maximum(p_we_c3_a1, 0.0005) >= 10.0)
    c3_afr_is_a2 = np.isfinite(p_ssa_c3_a1) & np.isfinite(p_we_c3_a1) & ((1.0 - p_ssa_c3_a1) >= 0.10) & ((1.0 - p_we_c3_a1) <= 0.02) & ((1.0 - p_ssa_c3_a1) / np.maximum(1.0 - p_we_c3_a1, 0.0005) >= 10.0)
    c3_diag_mask = c3_afr_is_a1 | c3_afr_is_a2
    # Target allele (1 = A1, 0 = A2) for each site in c3_diag_mask
    c3_diag_ta1 = np.where(c3_afr_is_a1, 1, 0).astype(np.uint8)
    p_we_diag = np.where(c3_afr_is_a1, p_we_c3_a1, 1.0 - p_we_c3_a1)
    p_ssa_diag = np.where(c3_afr_is_a1, p_ssa_c3_a1, 1.0 - p_ssa_c3_a1)
    p_eas_diag = np.where(c3_afr_is_a1, p_eas_c3_a1, 1.0 - p_eas_c3_a1)

    # Also build the PUBLIC homozygous Sardinian (HGDP00672.DG) core-haplotype reference & West African full-block consensus
    # Specifically, define the public "Afro-Med core haplotype allele" at every chr3:44-53 Mb site where:
    #   - inside 46-52 Mb: HGDP00672.DG is homozygous for the AFR-enriched allele (or all diag sites where HGDP00672 carries it!)
    #   - plus ALL public AFR-enriched diag sites across 44-53 Mb (so we capture BOTH 44-45 Mb flank AND 46-52 Mb core without bias!)
    i_sard = gid_to_aadr["HGDP00672.DG"]
    g_sard = mat_aadr_c3[i_sard]
    sard_carries_diag = c3_diag_mask & (g_sard != 3) & (((c3_diag_ta1 == 1) & (g_sard >= 1)) | ((c3_diag_ta1 == 0) & (g_sard <= 1)))
    sard_hom_diag = c3_diag_mask & (g_sard != 3) & (((c3_diag_ta1 == 1) & (g_sard == 2)) | ((c3_diag_ta1 == 0) & (g_sard == 0)))
    # Restrict to the specific Afro-Med haplotype clade: sites in c3_diag_mask carried by EITHER HGDP00672.DG OR public full-block African carrier NA19185.DG / HG03367.DG
    # Wait: even cleaner & more general — test ALL c3_diag_mask sites AND the HGDP00672-shared core clade separately!
    i_yri = gid_to_aadr["NA19185.DG"]  # public 1000G YRI carrier spanning 44-52 Mb
    g_yri = mat_aadr_c3[i_yri]
    yri_carries_diag = c3_diag_mask & (g_yri != 3) & (((c3_diag_ta1 == 1) & (g_yri >= 1)) | ((c3_diag_ta1 == 0) & (g_yri <= 1)))

    # Public clade diagnostic sets:
    #   sard_core_mask: AFR-enriched EUR-rare SNPs carried homozygously by HGDP00672.DG in 46-52 Mb
    #   clade_mask: union of HGDP00672.DG and NA19185.DG across 44-53 Mb (captures 44-46 Mb flank + 46-52 Mb core)
    sard_core_mask = sard_hom_diag & (c3_pos37_arr >= W_CORE_LO) & (c3_pos37_arr < W_CORE_HI)
    clade_mask = sard_carries_diag | yri_carries_diag
    clade_core = clade_mask & (c3_pos37_arr >= W_CORE_LO) & (c3_pos37_arr < W_CORE_HI)
    clade_left = clade_mask & (c3_pos37_arr >= W_LEFT_LO) & (c3_pos37_arr < W_LEFT_HI)
    clade_right = clade_mask & (c3_pos37_arr >= W_RIGHT_LO) & (c3_pos37_arr < W_RIGHT_HI)
    clade_tv = clade_mask & c3_tv

    # Log HGDP00672.DG heterozygosity per 1-Mb tile across 44-53 Mb to verify ROH span
    sard_tile_het = {}
    for mb in range(44, 53):
        in_mb = (c3_pos37_arr >= mb * 1_000_000) & (c3_pos37_arr < (mb + 1) * 1_000_000)
        g_m = g_sard[in_mb]
        c_m = (g_m != 3)
        sard_tile_het[mb] = float((g_m[c_m] == 1).mean()) if c_m.sum() else np.nan
    print(
        f"[{time.time()-t0:.1f}s] Public chr3:44-53Mb diagnostic sets: all_afr_diag={int(c3_diag_mask.sum())}, "
        f"sard_core_hom={int(sard_core_mask.sum())}, clade_total={int(clade_mask.sum())} "
        f"(left44-46={int(clade_left.sum())}, core46-52={int(clade_core.sum())}, right49-52={int(clade_right.sum())}, tv={int(clade_tv.sum())})",
        flush=True,
    )
    print(
        "  HGDP00672.DG het rate 44..52 Mb: " + ", ".join(f"{mb}:{sard_tile_het[mb]:.4f}" for mb in range(44, 53)),
        flush=True,
    )

    # Helper to score any genotype matrix aligned onto the n_c3 chr3:44-53 Mb grid
    def score_c3_matrix(G: np.ndarray, site_mask_all=clade_mask, site_mask_core=clade_core, site_mask_left=clade_left, site_mask_right=clade_right):
        N = G.shape[0]
        called = (G != 3)
        g_frac = np.where(called, G * 0.5, 0.0).astype(np.float32)
        ta1 = (c3_diag_ta1 == 1)
        match_p = np.where(ta1[None, :], g_frac, 1.0 - g_frac)
        carries = called & ((ta1[None, :] & (G >= 1)) | ((~ta1[None, :]) & (G <= 1)))

        def sub(m):
            cs = called[:, m]
            nc = cs.sum(axis=1)
            car = carries[:, m].sum(axis=1)
            dr = (match_p[:, m] * cs).sum(axis=1)
            exp = (cs * np.nan_to_num(p_we_diag[m], nan=0.0)[None, :]).sum(axis=1)
            var = (cs * (np.nan_to_num(p_we_diag[m], nan=0.0) * (1.0 - np.nan_to_num(p_we_diag[m], nan=0.0)))[None, :]).sum(axis=1)
            z = np.full(N, np.nan, dtype=np.float64)
            np.divide(dr - exp, np.sqrt(var), out=z, where=var > 0)
            return nc, car, dr, z

        out = {}
        out["n_all"], out["car_all"], out["dr_all"], out["z_all"] = sub(site_mask_all)
        out["n_core"], out["car_core"], out["dr_core"], out["z_core"] = sub(site_mask_core)
        out["n_sc"], out["car_sc"], out["dr_sc"], out["z_sc"] = sub(sard_core_mask)
        out["n_left"], out["car_left"], out["dr_left"], out["z_left"] = sub(site_mask_left)
        out["n_right"], out["car_right"], out["dr_right"], out["z_right"] = sub(site_mask_right)
        out["n_tv"], out["car_tv"], out["dr_tv"], out["z_tv"] = sub(site_mask_all & c3_tv)

        # 1-Mb tiles across 44..52 Mb (draw fraction & carries count)
        tiles = {}
        for mb in range(44, 53):
            tm = site_mask_all & (c3_pos37_arr >= mb * 1_000_000) & (c3_pos37_arr < (mb + 1) * 1_000_000)
            cs = called[:, tm]
            tiles[mb] = (cs.sum(axis=1), (match_p[:, tm] * cs).sum(axis=1), carries[:, tm].sum(axis=1))
        out["tiles"] = tiles
        return out

    # Align GH_272, 1000G EUR, Bray 467, and Behar/khazar3 onto the n_c3 chr3:44-53 Mb grid!
    def align_indexed_to_c3(G_src: np.ndarray, src_aadr_idx: np.ndarray) -> np.ndarray:
        out = np.full((G_src.shape[0], n_c3), 3, dtype=np.uint8)
        for j, a_i in enumerate(src_aadr_idx):
            w = aadr_to_c3.get(int(a_i))
            if w is not None:
                out[:, w] = G_src[:, j]
        return out

    mat_gh_c3 = align_indexed_to_c3(gh_geno, gh_aadr_idx)
    mat_e1k_c3 = align_indexed_to_c3(eur1kg_geno_gh, gh_aadr_idx)
    mat_bb_c3 = align_indexed_to_c3(bb_geno, bb_aadr_idx)

    # Read khazar3 PLINK .bed strictly for chr3:44-53 Mb
    target_pos_a1_a2 = {c3_pos37[i]: (i, c3_a1[i], c3_a2[i]) for i in range(n_c3)}
    kh_fam, mat_kh_c3, n_kh_aligned = read_plink_bed_chr3(
        args.shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005", target_pos_a1_a2
    )
    # Load khazar3_public_samples.tsv metadata first so Gate 1a checks matched Ashkenazi/West-Eurasian polarity
    kh_meta = {}
    with (args.shared_public / "khazar3_public_samples.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            kh_meta[r["orig_id"]] = r
            kh_meta[r["vcf_id"]] = r

    # Gate 1a: Polarity correlation check between khazar3 Ashkenazi subset and GH_272 (and khazar3 all vs AADR WE)
    kh_aj_idx = [i for i, (fid, iid) in enumerate(kh_fam)
                 if "ashk" in (kh_meta.get(iid, {}).get("fine_pop") or fid).lower()]
    kh_c = (mat_kh_c3 != 3).sum(axis=0)
    kh_p1 = np.where(kh_c >= 500, np.where(mat_kh_c3 != 3, mat_kh_c3, 0).sum(axis=0) / (2.0 * np.maximum(kh_c, 1)), np.nan)
    both_ok = np.isfinite(kh_p1) & np.isfinite(p_we_c3_a1)
    kh_aadr_corr = float(np.corrcoef(kh_p1[both_ok], p_we_c3_a1[both_ok])[0, 1])

    kh_aj_sub = mat_kh_c3[kh_aj_idx]
    kh_aj_c = (kh_aj_sub != 3).sum(axis=0)
    kh_aj_p1 = np.where(kh_aj_c >= 20, np.where(kh_aj_sub != 3, kh_aj_sub, 0).sum(axis=0) / (2.0 * np.maximum(kh_aj_c, 1)), np.nan)
    gh_c3_c = (mat_gh_c3 != 3).sum(axis=0)
    gh_c3_p1 = np.where(gh_c3_c >= 100, np.where(mat_gh_c3 != 3, mat_gh_c3, 0).sum(axis=0) / (2.0 * np.maximum(gh_c3_c, 1)), np.nan)
    kh_gh_all_ok = np.isfinite(kh_p1) & np.isfinite(gh_c3_p1)
    kh_gh_all_corr = float(np.corrcoef(kh_p1[kh_gh_all_ok], gh_c3_p1[kh_gh_all_ok])[0, 1])
    kh_gh_max_diff = float(np.max(np.abs(kh_p1[kh_gh_all_ok] - gh_c3_p1[kh_gh_all_ok])))
    print(f"[{time.time()-t0:.1f}s] khazar3 chr3:44-53Mb aligned: {n_kh_aligned} SNPs; corr(khazar3_all, AADR_WE)={kh_aadr_corr:.5f}; "
          f"corr(khazar3_all, GH_272)={kh_gh_all_corr:.5f} (max_abs_diff={kh_gh_max_diff:.4f}, n={int(kh_gh_all_ok.sum())})", flush=True)
    assert kh_gh_all_corr > 0.975 and kh_gh_max_diff < 0.25, f"khazar3 polarity mismatch: r={kh_gh_all_corr}, max_diff={kh_gh_max_diff}"

    # =========================================================================
    # EXPERIMENT B: Array-Complete Public Diaspora IBS0 vs Homozygous HGDP00672.DG
    #               + chr3:44-53 Mb AFR-Enriched Burden (p_WE <= 0.05) in GH_272 vs 1000G EUR
    # =========================================================================
    # SNP arrays under-ascertain ultra-rare (p_WE <= 0.02) alleles inside chr3p21.31.
    # Because HGDP00672.DG is homozygous across the entire 46-52 Mb core haplotype,
    # opposing homozygotes (IBS0) against HGDP00672.DG across ALL array-typed homozygous sites
    # gives an ascertainment-immune carrier screen across GH_272 (272), Bray_467 (467),
    # 1000G CEU/TSI (100), and Behar/khazar3 (1,774, including HGDP00672 itself as positive control).
    sard_hom_all = (g_sard == 0) | (g_sard == 2)
    sh_core = sard_hom_all & (c3_pos37_arr >= 46_000_000) & (c3_pos37_arr < 52_000_000)
    sh_inner = sard_hom_all & (c3_pos37_arr >= 47_000_000) & (c3_pos37_arr < 49_300_000)
    sh_right = sard_hom_all & (c3_pos37_arr >= 49_000_000) & (c3_pos37_arr < 52_000_000)

    def ibs0_vs_sard(G: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        Gs = G[:, mask]
        ss = g_sard[mask][None, :]
        ok = (Gs != 3)
        oh = ok & (((Gs == 0) & (ss == 2)) | ((Gs == 2) & (ss == 0)))
        return oh.sum(axis=1).astype(np.int32), ok.sum(axis=1).astype(np.int32)

    def ub95_one_sided(k: int, n: int) -> float:
        if n <= 0:
            return np.nan
        if k >= n:
            return 1.0
        return float(beta_dist.ppf(0.95, k + 1, n - k))

    cohort_specs = [
        ("GH_272", mat_gh_c3, [f"GH_{i:03d}" for i in range(mat_gh_c3.shape[0])], ["Ashkenazi_GH272"] * mat_gh_c3.shape[0]),
        ("Bray_467", mat_bb_c3, [f"BRAY_{i:03d}" for i in range(mat_bb_c3.shape[0])], ["Ashkenazi_Bray467"] * mat_bb_c3.shape[0]),
        ("1000G_EUR", mat_e1k_c3, list(eur1kg_ids), [f"1000G_{g}" for g in eur1kg_groups]),
        (
            "Behar_khazar3",
            mat_kh_c3,
            [iid for _, iid in kh_fam],
            [(kh_meta.get(iid, {}).get("fine_pop") or fid) for fid, iid in kh_fam],
        ),
    ]

    ibs0_pop_rows = []
    ibs0_ind_all = []
    kh_self_ctrl_ok = False
    for cname, Gc, sids, pops in cohort_specs:
        oh_c, n_c = ibs0_vs_sard(Gc, sh_core)
        oh_i, n_i = ibs0_vs_sard(Gc, sh_inner)
        oh_r, n_r = ibs0_vs_sard(Gc, sh_right)
        rate_c = np.where(n_c > 0, oh_c / np.maximum(n_c, 1), np.nan)
        rate_i = np.where(n_i > 0, oh_i / np.maximum(n_i, 1), np.nan)
        rate_r = np.where(n_r > 0, oh_r / np.maximum(n_r, 1), np.nan)

        by_pop = defaultdict(list)
        for idx in range(len(sids)):
            by_pop[pops[idx]].append(idx)
            if sids[idx] == "HGDP00672" and int(oh_c[idx]) == 0 and int(n_c[idx]) >= 100:
                kh_self_ctrl_ok = True
            ibs0_ind_all.append({
                "cohort": cname,
                "sample_id": sids[idx],
                "population": pops[idx],
                "oh_46_52": int(oh_c[idx]),
                "n_46_52": int(n_c[idx]),
                "oh_rate_46_52": f"{rate_c[idx]:.4f}",
                "oh_47_49_3": int(oh_i[idx]),
                "n_47_49_3": int(n_i[idx]),
                "oh_rate_47_49_3": f"{rate_i[idx]:.4f}",
                "oh_49_52": int(oh_r[idx]),
                "n_49_52": int(n_r[idx]),
                "oh_rate_49_52": f"{rate_r[idx]:.4f}",
                "_rc": float(rate_c[idx]),
                "_ri": float(rate_i[idx]),
                "_rr": float(rate_r[idx]),
            })

        for pop, idxs in sorted(by_pop.items()):
            ia = np.array(idxs, dtype=np.int32)
            nt = len(ia)
            k_intact = int((rate_c[ia] <= 0.015).sum())
            k_inner0 = int((oh_i[ia] == 0).sum())
            k_right1 = int((oh_r[ia] <= 1).sum())
            keep_pop = (
                cname != "Behar_khazar3"
                or k_intact > 0
                or k_inner0 > 0
                or k_right1 > 0
                or any(
                    k in pop.lower()
                    for k in (
                        "jew", "ashk", "seph", "samar", "moroc", "tunis", "liby", "ital", "sard",
                        "bedou", "druze", "palest", "syria", "leban", "iraq", "yemen", "iran",
                        "turk", "greek", "cyp", "jordan", "egypt", "ethiop", "yorub", "mande", "bantu", "mozab",
                    )
                )
            )
            if keep_pop:
                ibs0_pop_rows.append({
                    "cohort": cname,
                    "population": pop,
                    "n_samples": nt,
                    "snps_46_52": int(np.median(n_c[ia])),
                    "n_intact_46_52_oh_le1p5pct": k_intact,
                    "ub95_intact_46_52_pct": f"{100.0 * ub95_one_sided(k_intact, nt):.2f}",
                    "min_oh_46_52": int(oh_c[ia].min()),
                    "min_oh_rate_46_52": f"{rate_c[ia].min():.4f}",
                    "snps_47_49_3": int(np.median(n_i[ia])),
                    "n_zero_oh_47_49_3": k_inner0,
                    "min_oh_47_49_3": int(oh_i[ia].min()),
                    "snps_49_52": int(np.median(n_r[ia])),
                    "n_low_oh_49_52_le1": k_right1,
                    "min_oh_49_52": int(oh_r[ia].min()),
                })

    ibs0_pop_rows.sort(
        key=lambda r: (
            0 if r["cohort"] in ("GH_272", "Bray_467", "1000G_EUR") else 1,
            -r["n_intact_46_52_oh_le1p5pct"],
            float(r["min_oh_rate_46_52"]),
            r["population"],
        )
    )

    # Select top IBS0 individuals per cohort + all zero-OH inner-core or low-OH right-flank hits
    top_ind_keys = set()
    top_ibs0_rows = []
    for cname, lim in (("GH_272", 10), ("Bray_467", 10), ("1000G_EUR", 5), ("Behar_khazar3", 25)):
        sub_r = [r for r in ibs0_ind_all if r["cohort"] == cname]
        sub_r.sort(key=lambda r: (r["_rc"], r["_ri"], r["_rr"], r["sample_id"]))
        chosen = list(sub_r[:lim])
        for r in sub_r:
            if r["_rc"] <= 0.06 or r["oh_47_49_3"] == 0 or r["oh_49_52"] <= 1:
                chosen.append(r)
        for r in chosen:
            k = (r["cohort"], r["sample_id"])
            if k not in top_ind_keys:
                top_ind_keys.add(k)
                top_ibs0_rows.append(r)
    top_ibs0_rows.sort(key=lambda r: (r["_rc"], r["_ri"], r["_rr"], r["cohort"], r["sample_id"]))

    # Also evaluate chr3:44-53 Mb AFR-enriched allele burden at array-scorable threshold (p_SSA >= 0.10, p_WE <= 0.05, ratio >= 5)
    c3_afr05_a1 = np.isfinite(p_ssa_c3_a1) & np.isfinite(p_we_c3_a1) & (p_ssa_c3_a1 >= 0.10) & (p_we_c3_a1 <= 0.05) & (p_ssa_c3_a1 / np.maximum(p_we_c3_a1, 0.001) >= 5.0)
    c3_afr05_a2 = np.isfinite(p_ssa_c3_a1) & np.isfinite(p_we_c3_a1) & ((1.0 - p_ssa_c3_a1) >= 0.10) & ((1.0 - p_we_c3_a1) <= 0.05) & ((1.0 - p_ssa_c3_a1) / np.maximum(1.0 - p_we_c3_a1, 0.001) >= 5.0)
    c3_afr05_mask = (c3_afr05_a1 | c3_afr05_a2) & ((mat_gh_c3 != 3).sum(axis=0) >= 200)
    c3_afr05_pol_a1 = c3_afr05_a1[c3_afr05_mask]
    c3_afr05_bp = c3_pos37_arr[c3_afr05_mask]

    def afr05_hits(G_mat: np.ndarray):
        Gs = G_mat[:, c3_afr05_mask]
        c = (Gs != 3)
        dos = np.where(c, np.where(c3_afr05_pol_a1[None, :], Gs, 2 - Gs), 0)
        hits = (dos >= 1).sum(axis=1)
        n_called = c.sum(axis=1)
        rate = dos.sum(axis=1) / (2.0 * np.maximum(n_called, 1))
        return hits, n_called, rate, (dos >= 1)

    gh05_h, gh05_n, gh05_r, gh05_bin = afr05_hits(mat_gh_c3)
    e1k05_h, e1k05_n, e1k05_r, e1k05_bin = afr05_hits(mat_e1k_c3)
    mwu_c3_05 = mannwhitneyu(gh05_r, e1k05_r, alternative="greater")

    # Pairwise IBS0 on chr3:44-53 Mb among top GH_272 AFR-05 carriers (hits >= 4) vs 200 background pairs
    gh_top05_idx = [i for i in range(mat_gh_c3.shape[0]) if int(gh05_h[i]) >= 4]
    gh_called_431 = (mat_gh_c3 != 3).sum(axis=0) > 200
    G_gh_431 = mat_gh_c3[:, gh_called_431]

    def pair_ibs0(g1: np.ndarray, g2: np.ndarray) -> tuple[int, int]:
        ok = (g1 != 3) & (g2 != 3)
        oh = ok & (((g1 == 0) & (g2 == 2)) | ((g1 == 2) & (g2 == 0)))
        return int(oh.sum()), int(ok.sum())

    top05_pair_oh, top05_pair_n = 0, 0
    for a_i in range(len(gh_top05_idx)):
        for b_i in range(a_i + 1, len(gh_top05_idx)):
            oh, n = pair_ibs0(G_gh_431[gh_top05_idx[a_i]], G_gh_431[gh_top05_idx[b_i]])
            top05_pair_oh += oh; top05_pair_n += n
    bg_oh_all, bg_n_all = 0, 0
    non_top05 = [i for i in range(mat_gh_c3.shape[0]) if i not in set(gh_top05_idx)]
    for k in range(200):
        ia, ib = non_top05[k % len(non_top05)], non_top05[(k * 7 + 13) % len(non_top05)]
        if ia != ib:
            oh, n = pair_ibs0(G_gh_431[ia], G_gh_431[ib])
            bg_oh_all += oh; bg_n_all += n

    gh_oh_c_arr, gh_n_c_arr = ibs0_vs_sard(mat_gh_c3, sh_core)
    e1k_oh_c_arr, e1k_n_c_arr = ibs0_vs_sard(mat_e1k_c3, sh_core)

    exp_b_c3_rows = [
        {
            "row_type": "cohort_summary",
            "cohort": "GH_272",
            "sample_id": f"n={mat_gh_c3.shape[0]}",
            "afr05_hits": f"mean={gh05_h.mean():.2f};ge4={int((gh05_h>=4).sum())}",
            "n_afr05_snps": int(c3_afr05_mask.sum()),
            "afr05_allele_rate": f"{gh05_r.mean():.5f}",
            "mwu_p_vs_eur": f"{mwu_c3_05.pvalue:.3e}",
            "oh_vs_sard_46_52": f"min={int(gh_oh_c_arr.min())}/{int(np.median(gh_n_c_arr))}",
            "mb_tiles_hit": f"top_pair_OH={top05_pair_oh/max(top05_pair_n,1):.4f};bg_OH={bg_oh_all/max(bg_n_all,1):.4f}",
        },
        {
            "row_type": "cohort_summary",
            "cohort": "1000G_EUR",
            "sample_id": f"n={mat_e1k_c3.shape[0]}",
            "afr05_hits": f"mean={e1k05_h.mean():.2f};ge4={int((e1k05_h>=4).sum())}",
            "n_afr05_snps": int(c3_afr05_mask.sum()),
            "afr05_allele_rate": f"{e1k05_r.mean():.5f}",
            "mwu_p_vs_eur": "-",
            "oh_vs_sard_46_52": f"min={int(e1k_oh_c_arr.min())}/{int(np.median(e1k_n_c_arr))}",
            "mb_tiles_hit": "-",
        },
    ]
    for idx in np.argsort(-gh05_h)[:12]:
        mbs = sorted({int(bp // 1_000_000) for bp in c3_afr05_bp[gh05_bin[idx]]})
        exp_b_c3_rows.append({
            "row_type": "top_gh272",
            "cohort": "GH_272",
            "sample_id": f"GH_{idx:03d}",
            "afr05_hits": str(int(gh05_h[idx])),
            "n_afr05_snps": int(gh05_n[idx]),
            "afr05_allele_rate": f"{gh05_r[idx]:.5f}",
            "mwu_p_vs_eur": "-",
            "oh_vs_sard_46_52": f"{int(gh_oh_c_arr[idx])}/{int(gh_n_c_arr[idx])}",
            "mb_tiles_hit": ",".join(str(m) for m in mbs),
        })
    for idx in np.argsort(-e1k05_h)[:5]:
        mbs = sorted({int(bp // 1_000_000) for bp in c3_afr05_bp[e1k05_bin[idx]]})
        exp_b_c3_rows.append({
            "row_type": "top_1000g_eur",
            "cohort": f"1000G_{eur1kg_groups[idx]}",
            "sample_id": eur1kg_ids[idx],
            "afr05_hits": str(int(e1k05_h[idx])),
            "n_afr05_snps": int(e1k05_n[idx]),
            "afr05_allele_rate": f"{e1k05_r[idx]:.5f}",
            "mwu_p_vs_eur": "-",
            "oh_vs_sard_46_52": f"{int(e1k_oh_c_arr[idx])}/{int(e1k_n_c_arr[idx])}",
            "mb_tiles_hit": ",".join(str(m) for m in mbs),
        })

    print(
        f"[{time.time()-t0:.1f}s] Exp B IBS0 vs HGDP00672.DG: khazar3 self-ctrl PASS={kh_self_ctrl_ok}; "
        f"GH_272 min_OH_46_52={int(gh_oh_c_arr.min())}/{int(np.median(gh_n_c_arr))}; "
        f"chr3:44-53Mb AFR05 ({int(c3_afr05_mask.sum())} SNPs): GH_272={gh05_r.mean():.5f} vs EUR={e1k05_r.mean():.5f} (MWU p={mwu_c3_05.pvalue:.3e})",
        flush=True,
    )
    for r in top_ibs0_rows[:12]:
        print(
            f"  TOP_IBS0: {r['cohort']:13s} {r['sample_id']:14s} ({r['population']:18s}) "
            f"46-52={r['oh_46_52']:2d}/{r['n_46_52']:3d} ({r['oh_rate_46_52']}) "
            f"47-49.3={r['oh_47_49_3']:2d}/{r['n_47_49_3']:2d} 49-52={r['oh_49_52']:2d}/{r['n_49_52']:2d}",
            flush=True,
        )

    # =========================================================================
    # EXPERIMENT C: 1-Mb Archaic, African & Public Ashkenazi Consensus Polarity
    # =========================================================================
    arch_keys = [
        ("chimp", "Chimp.REF"),
        ("altai_nean", "Altai_Neanderthal.DG"),
        ("vindija_nean", "Vindija_Neanderthal.DG"),
        ("denisova3", "Denisova3.DG"),
        ("tianyuan", "Tianyuan.AG.BY.AA"),
        ("ust_ishim", "Ust_Ishim_published.DG"),
        ("taforalt", "TAF012.AG"),
        ("tunisia_ln_i22852", "I22852.AG"),
        ("sardinian_hgdp00672", "HGDP00672.DG"),
        ("bedouin_hgdp00635", "HGDP00635.DG"),
        ("yri_na19185", "NA19185.DG"),
    ]
    arch_resolved = {}
    for col_k, pat_k in arch_keys:
        if pat_k in gid_to_aadr:
            arch_resolved[col_k] = gid_to_aadr[pat_k]
        else:
            pref = pat_k.split(".")[0].split("_")[0]
            arch_resolved[col_k] = next((idx for g, idx in gid_to_aadr.items() if pref in g), None)

    tile_polarity_rows = []
    for mb in range(44, 53):
        tm = clade_mask & (c3_pos37_arr >= mb * 1_000_000) & (c3_pos37_arr < (mb + 1) * 1_000_000)
        n_t = int(tm.sum())
        row = {
            "mb_start": mb,
            "mb_end": mb + 1,
            "n_clade_diag": n_t,
            "median_p_west_eur": f"{np.nanmedian(p_we_diag[tm]):.5f}" if n_t else "NA",
            "median_p_sub_sah_afr": f"{np.nanmedian(p_ssa_diag[tm]):.5f}" if n_t else "NA",
            "median_p_east_asia": f"{np.nanmedian(p_eas_diag[tm]):.5f}" if n_t else "NA",
        }
        for col_k, idx in arch_resolved.items():
            if idx is None or n_t == 0:
                row[col_k] = "NA"
            else:
                g = mat_aadr_c3[idx, tm]
                c = (g != 3)
                if c.sum() == 0:
                    row[col_k] = "NA"
                else:
                    gf = g[c] * 0.5
                    m = np.where(c3_diag_ta1[tm][c] == 1, gf, 1.0 - gf).mean()
                    row[col_k] = f"{m:.4f}"
        # Add HGDP00672.DG heterozygosity in this 1-Mb tile (ROH diagnostic)
        row["sardinian_hgdp00672_het_rate"] = f"{sard_tile_het[mb]:.4f}" if np.isfinite(sard_tile_het[mb]) else "NA"
        tile_polarity_rows.append(row)

    # =========================================================================
    # EXPERIMENT D: Global AADR (23,098) + Carrion (243) + 19-Panel Network (6,088) + 35 Phased Medieval Jews
    # =========================================================================
    # Load Carrion 2026 chr3:44-53 Mb
    carr_inds = [l.split()[0] for l in (args.carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_carr = len(carr_inds)
    carr_snp_map = {}
    n_carr_snp = 0
    with (args.carrion_dir / "Roman_Visigoth_Iberia.snp").open() as f:
        for i, line in enumerate(f):
            n_carr_snp += 1
            p = line.split()
            if p[1] == "3":
                w = pos37_to_c3.get(int(p[3]))
                if w is not None:
                    if p[4] == c3_a1[w] and p[5] == c3_a2[w]:
                        carr_snp_map[i] = (w, False)
                    elif p[4] == c3_a2[w] and p[5] == c3_a1[w]:
                        carr_snp_map[i] = (w, True)
    mat_carr_c3 = np.full((n_carr, n_c3), 3, dtype=np.uint8)
    with (args.carrion_dir / "Roman_Visigoth_Iberia.geno").open("rb") as f:
        chdr = f.read(48).split(b"\x00")[0].decode("ascii").split()
        assert chdr[0] == "GENO" and int(chdr[1]) == n_carr and int(chdr[2]) == n_carr_snp
        crlen = max(48, (n_carr + 3) // 4)
        for snp_i in sorted(carr_snp_map):
            f.seek(crlen * (snp_i + 1))
            buf = f.read(crlen)
            g = unpack_packed_slice(buf, 0, n_carr)
            w, flip = carr_snp_map[snp_i]
            if flip:
                g = np.where(g == 3, 3, 2 - g)
            mat_carr_c3[:, w] = g

    sc_aadr = score_c3_matrix(mat_aadr_c3)
    sc_carr = score_c3_matrix(mat_carr_c3)

    # Gate 1b: Check all 4 public HGDP Mediterranean/Levantine carriers on sard_core_mask AND clade_mask
    hgdp_ctrl_rows = []
    gate1_hgdp_pass = 0
    for cid in HGDP_CHECK_IDS:
        i = gid_to_aadr[cid]
        nc = int(sc_aadr["n_core"][i])
        car_c = int(sc_aadr["car_core"][i])
        dr_c = float(sc_aadr["dr_core"][i]) / max(nc, 1)
        nsc = int(sc_aadr["n_sc"][i])
        car_sc = int(sc_aadr["car_sc"][i])
        dr_sc = float(sc_aadr["dr_sc"][i]) / max(nsc, 1)
        z = float(sc_aadr["z_all"][i])
        ok = (car_sc / max(nsc, 1) >= 0.50 and z >= 15.0)
        if cid == "HGDP00672.DG":
            ok = ok and (dr_sc >= 0.95)  # homozygous Mediterranean core check on sard_core_mask
        if ok:
            gate1_hgdp_pass += 1
        hgdp_ctrl_rows.append({
            "sample": cid,
            "group_id": anno.get(cid, {}).get("group_id", ""),
            "sard_core_carries": f"{car_sc}/{nsc}",
            "sard_core_draw_frac": f"{dr_sc:.4f}",
            "clade_core_carries": f"{car_c}/{nc}",
            "clade_core_draw_frac": f"{dr_c:.4f}",
            "left_carries": f"{int(sc_aadr['car_left'][i])}/{int(sc_aadr['n_left'][i])}",
            "right_carries": f"{int(sc_aadr['car_right'][i])}/{int(sc_aadr['n_right'][i])}",
            "z_all": f"{z:.2f}",
            "status": "PASS" if ok else "FAIL",
        })

    # Compile global ancient + modern + 19-panel records
    records = []
    seen_gids = set()

    def make_rec(src: str, i: int, sc: dict, gid: str, grp_fb: str):
        rec = anno.get(gid, {})
        mid = rec.get("master_id") or gid.split(".")[0]
        net_rec = net_people.get(gid) or net_by_master.get(mid)
        in_19 = 1 if net_rec is not None else 0
        panels_19 = ",".join(net_rec.get("networks", [])) if net_rec else ""
        links_c3 = net_chr3_links.get(net_rec["id"], []) if net_rec else []
        country = rec.get("country") or ("Spain_Portugal_Carrion2026" if src == "carrion2026" else "")
        group_id = rec.get("group_id") or grp_fb
        locality = rec.get("locality") or (net_rec.get("site", "") if net_rec else "")
        mean_ce = rec.get("mean_ce")
        if mean_ce is None and net_rec and net_rec.get("mean_ce") is not None:
            mean_ce = net_rec.get("mean_ce")
        anc = 1 if (src == "carrion2026" or in_19 or is_ancient(rec if rec else {"genetic_id": gid})) else 0
        reg = classify_region(country, group_id)

        na = int(sc["n_all"][i]); dra = float(sc["dr_all"][i]); fa = dra / na if na else np.nan
        nc = int(sc["n_core"][i]); drc = float(sc["dr_core"][i]); fc = drc / nc if nc else np.nan
        nl = int(sc["n_left"][i]); drl = float(sc["dr_left"][i]); fl = drl / nl if nl else np.nan
        nr = int(sc["n_right"][i]); drr = float(sc["dr_right"][i]); fr = drr / nr if nr else np.nan
        ntv = int(sc["n_tv"][i]); drtv = float(sc["dr_tv"][i]); ftv = drtv / ntv if ntv else np.nan
        za = float(sc["z_all"][i])

        cls = "none"
        if nc >= 25 and np.isfinite(fc) and fc >= 0.35 and (ntv < 5 or (np.isfinite(ftv) and ftv >= 0.25)):
            if nl >= 8 and np.isfinite(fl) and fl >= 0.25:
                cls = "full_44_52_carrier"
            else:
                cls = "core_46_52_carrier"
        elif na >= 40 and np.isfinite(fa) and fa >= 0.20 and np.isfinite(za) and za >= 10.0:
            cls = "partial_subblock"

        t_strs = []
        for mb in range(44, 53):
            tc, td, _ = sc["tiles"][mb]
            nt = int(tc[i])
            t_strs.append(f"{float(td[i])/nt:.2f}" if nt >= 3 else "NA")

        return {
            "source": src,
            "genetic_id": gid,
            "master_id": mid,
            "is_ancient": anc,
            "in_19panel": in_19,
            "panels_19": panels_19,
            "n_chr3_links": len(links_c3),
            "region": reg,
            "country": country,
            "group_id": group_id,
            "locality": locality,
            "mean_ce": "" if mean_ce is None else str(mean_ce),
            "assessment": rec.get("assessment") or ("PASS_Carrion2026" if src == "carrion2026" else "NA"),
            "carrier_class": cls,
            "n_all": na,
            "draw_frac_all": f"{fa:.4f}" if np.isfinite(fa) else "NA",
            "z_all": f"{za:.2f}" if np.isfinite(za) else "NA",
            "n_core": nc,
            "draw_frac_core": f"{fc:.4f}" if np.isfinite(fc) else "NA",
            "n_left": nl,
            "draw_frac_left": f"{fl:.4f}" if np.isfinite(fl) else "NA",
            "n_right": nr,
            "draw_frac_right": f"{fr:.4f}" if np.isfinite(fr) else "NA",
            "n_tv": ntv,
            "draw_frac_tv": f"{ftv:.4f}" if np.isfinite(ftv) else "NA",
            "tiles_44_52_draw": ",".join(t_strs),
            "_z": za if np.isfinite(za) else -999.0,
            "_fc": fc if np.isfinite(fc) else -1.0,
        }

    for i, (gid, _, grp) in enumerate(inds):
        records.append(make_rec("aadr_v66p1", i, sc_aadr, gid, grp))
        seen_gids.add(gid)
    for i, gid in enumerate(carr_inds):
        if gid not in seen_gids:
            records.append(make_rec("carrion2026", i, sc_carr, gid, "Roman_Visigoth_Iberia"))

    # Deduplicate by (is_ancient, master_id) for regional census
    best_m = {}
    for r in records:
        k = (r["is_ancient"], r["master_id"])
        if k not in best_m or r["n_all"] > best_m[k]["n_all"]:
            best_m[k] = r
    uniq = list(best_m.values())

    reg_rows = []
    for is_anc in (1, 0):
        by_r = defaultdict(list)
        for r in uniq:
            if r["is_ancient"] == is_anc and r["n_all"] >= 40:
                by_r[r["region"]].append(r)
        for reg, rs in sorted(by_r.items()):
            nt = len(rs)
            nf = sum(1 for r in rs if r["carrier_class"] == "full_44_52_carrier")
            nc = sum(1 for r in rs if r["carrier_class"] == "core_46_52_carrier")
            np_ = sum(1 for r in rs if r["carrier_class"] == "partial_subblock")
            reg_rows.append({
                "era_class": "ancient" if is_anc else "modern",
                "region": reg,
                "n_scorable": nt,
                "n_full_44_52": nf,
                "pct_full_44_52": f"{100.0 * nf / nt:.2f}",
                "n_core_46_52": nc,
                "pct_core_46_52": f"{100.0 * nc / nt:.2f}",
                "n_partial_subblock": np_,
            })

    p19_cnt = defaultdict(lambda: Counter())
    for r in records:
        if r["in_19panel"] == 1 and r["n_all"] >= 40:
            for p in r["panels_19"].split(","):
                if p:
                    p19_cnt[p]["scorable"] += 1
                    p19_cnt[p][r["carrier_class"]] += 1
    p19_rows = [
        {"panel": p, "n_scorable": c["scorable"], "n_full_44_52": c["full_44_52_carrier"],
         "n_core_46_52": c["core_46_52_carrier"], "n_partial_subblock": c["partial_subblock"]}
        for p, c in sorted(p19_cnt.items())
    ]

    # Phased diploid medieval Jewish BCFs (32 Erfurt + Tarrega, 3 Norwich) scored strictly against public clade_mask + HGDP00672.DG!
    bcf_list = [
        ("te32", args.shared_public / "derived_calls/te32_glimpse2/ligated/te32.chr3.bcf"),
        ("norwich", args.shared_public / "derived_calls/norwich_prjeb55223/ligated/norwich_SB604.SG.chr3.bcf"),
        ("norwich", args.shared_public / "derived_calls/norwich_prjeb55223/ligated/norwich_SB605.SG.chr3.bcf"),
        ("norwich", args.shared_public / "derived_calls/norwich_prjeb55223/ligated/norwich_SB676.SG.chr3.bcf"),
    ]
    med_rows = []
    roq13_h0_full = None
    for src_tag, bpath in bcf_list:
        bf = pysam.VariantFile(str(bpath))
        samps = list(bf.header.samples)
        ns = len(samps)
        h0 = np.full((ns, n_c3), 255, dtype=np.uint8)
        h1 = np.full((ns, n_c3), 255, dtype=np.uint8)
        for rec in bf.fetch("3", W_AFRO_LO - 1, W_AFRO_HI + 1):
            w = pos37_to_c3.get(rec.pos)
            if w is None or not rec.alts or len(rec.alts) != 1:
                continue
            if rec.ref == c3_a1[w] and rec.alts[0] == c3_a2[w]:
                r1 = True
            elif rec.ref == c3_a2[w] and rec.alts[0] == c3_a1[w]:
                r1 = False
            else:
                continue
            for si, sname in enumerate(samps):
                sd = rec.samples[sname]
                gt = sd["GT"]
                if gt is None or gt[0] is None:
                    continue
                gp = sd.get("GP")
                if gp is not None and max(gp) < 0.80:
                    continue
                h0[si, w] = (1 - gt[0]) if r1 else gt[0]
                h1[si, w] = (1 - gt[1]) if r1 else gt[1]
        bf.close()
        for si, sname in enumerate(samps):
            # Score best phased haplotype on clade_mask, clade_left, clade_core, clade_right, and exact identity vs homozygous HGDP00672.DG on 49-52 Mb!
            def h_hits(arr, mask):
                ok = mask & (arr != 255)
                return int((arr[ok] == c3_diag_ta1[ok]).sum()), int(ok.sum())

            a0, na0 = h_hits(h0[si], clade_mask)
            a1, na1 = h_hits(h1[si], clade_mask)
            best_arr = h0[si] if a0 >= a1 else h1[si]
            bh_all, bn_all = max((a0, na0), (a1, na1))
            bh_l, bn_l = h_hits(best_arr, clade_left)
            bh_c, bn_c = h_hits(best_arr, clade_core)
            bh_r, bn_r = h_hits(best_arr, clade_right)

            # Direct phased identity vs homozygous Sardinian HGDP00672.DG across ALL homozygous sites of HGDP00672 in 49-52 Mb & 46-49 Mb
            sard_hom_mask_49_52 = (c3_pos37_arr >= W_RIGHT_LO) & (c3_pos37_arr < W_RIGHT_HI) & ((g_sard == 0) | (g_sard == 2)) & (best_arr != 255)
            sard_a1_49_52 = (g_sard[sard_hom_mask_49_52] == 2).astype(np.uint8)
            eq_sard_49_52 = float((best_arr[sard_hom_mask_49_52] == sard_a1_49_52).mean()) if sard_hom_mask_49_52.sum() else np.nan

            # Also check opposing homozygotes vs public GH_272 full-core carriers across 49-52 Mb!
            med_rows.append({
                "sample": sname,
                "cohort": src_tag,
                "best_hap_all_hits": f"{bh_all}/{bn_all}",
                "best_hap_left_44_46": f"{bh_l}/{bn_l}",
                "best_hap_core_46_52": f"{bh_c}/{bn_c}",
                "best_hap_right_49_52": f"{bh_r}/{bn_r}",
                "best_hap_eq_sardinian_hgdp00672_49_52": f"{eq_sard_49_52:.4f}" if np.isfinite(eq_sard_49_52) else "NA",
                "n_sard_hom_49_52": int(sard_hom_mask_49_52.sum()),
                "_hits": bh_all,
            })
            if sname == "ROQ13":
                roq13_h0_full = best_arr.copy()
    med_rows.sort(key=lambda r: (-r["_hits"], r["sample"]))

    # Compare ROQ13's best phased haplotype directly against homozygous HGDP00672.DG (Sardinian),
    # I22852.AG (4000 BCE Tunisia), HGDP00635.DG (BedouinA), HGDP00568.DG (Druze), and GH_272 in 1-Mb tiles!
    roq13_public_rows = []
    if roq13_h0_full is not None:
        g_tun = mat_aadr_c3[gid_to_aadr["I22852.AG"]]
        g_bed = mat_aadr_c3[gid_to_aadr["HGDP00635.DG"]]
        g_dru = mat_aadr_c3[gid_to_aadr["HGDP00568.DG"]]
        for mb in range(44, 53):
            in_mb = (c3_pos37_arr >= mb * 1_000_000) & (c3_pos37_arr < (mb + 1) * 1_000_000)
            dm = clade_mask & in_mb & (roq13_h0_full != 255)
            roq_d_hits = int((roq13_h0_full[dm] == c3_diag_ta1[dm]).sum())
            roq_d_n = int(dm.sum())

            sm = in_mb & ((g_sard == 0) | (g_sard == 2)) & (roq13_h0_full != 255)
            s_eq = float((roq13_h0_full[sm] == (g_sard[sm] == 2).astype(np.uint8)).mean()) if sm.sum() else np.nan

            tm_i = in_mb & ((g_tun == 0) | (g_tun == 2)) & (roq13_h0_full != 255)
            t_eq = float((roq13_h0_full[tm_i] == (g_tun[tm_i] == 2).astype(np.uint8)).mean()) if tm_i.sum() else np.nan

            def compat_diploid(g_dip: np.ndarray) -> tuple[float, int]:
                ok = in_mb & (g_dip != 3) & (roq13_h0_full != 255)
                if ok.sum() == 0:
                    return np.nan, 0
                opp = ((g_dip[ok] == 0) & (roq13_h0_full[ok] == 1)) | ((g_dip[ok] == 2) & (roq13_h0_full[ok] == 0))
                return float(1.0 - opp.mean()), int(ok.sum())

            bed_compat, bed_n = compat_diploid(g_bed)
            dru_compat, dru_n = compat_diploid(g_dru)
            # Best (lowest opposing-homozygote rate) GH_272 match to ROQ13's phased copy in this 1-Mb tile
            gh_sub = mat_gh_c3[:, in_mb]
            r_sub = roq13_h0_full[in_mb]
            ok_gr = (gh_sub != 3) & (r_sub[None, :] != 255)
            opp_gr = ok_gr & (((gh_sub == 0) & (r_sub[None, :] == 1)) | ((gh_sub == 2) & (r_sub[None, :] == 0)))
            n_gr = ok_gr.sum(axis=1)
            rates_gr = np.where(n_gr >= 10, opp_gr.sum(axis=1) / np.maximum(n_gr, 1), np.nan)
            gh_zero_opp = int((opp_gr.sum(axis=1)[n_gr >= 10] == 0).sum())
            gh_min_opp = float(np.nanmin(rates_gr)) if np.any(np.isfinite(rates_gr)) else np.nan

            # Also record ROQ13 clade fraction onto Experiment C tile table
            for tr in tile_polarity_rows:
                if tr["mb_start"] == mb:
                    tr["roq13_best_hap_clade_frac"] = f"{roq_d_hits / roq_d_n:.4f}" if roq_d_n > 0 else "NA"

            roq13_public_rows.append({
                "mb_start": mb,
                "mb_end": mb + 1,
                "roq13_clade_diag_hits": f"{roq_d_hits}/{roq_d_n}",
                "eq_sardinian_hgdp00672": f"{s_eq:.4f}" if np.isfinite(s_eq) else "NA",
                "n_sard_hom_snps": int(sm.sum()),
                "eq_tunisia_4000bce_i22852": f"{t_eq:.4f}" if np.isfinite(t_eq) else "NA",
                "n_tunisia_snps": int(tm_i.sum()),
                "compat_bedouin_hgdp00635": f"{bed_compat:.4f}" if np.isfinite(bed_compat) else "NA",
                "compat_druze_hgdp00568": f"{dru_compat:.4f}" if np.isfinite(dru_compat) else "NA",
                "gh272_zero_opp_count": gh_zero_opp,
                "gh272_min_opp_rate": f"{gh_min_opp:.4f}" if np.isfinite(gh_min_opp) else "NA",
            })

    # Print key findings for log inspection
    print("\n=== Top 5 Medieval Jewish (strictly public clade) ===", flush=True)
    for r in med_rows[:5]:
        print(" ", r["sample"], "all=", r["best_hap_all_hits"], "right49-52=", r["best_hap_right_49_52"],
              "eq_Sardinian_49-52=", r["best_hap_eq_sardinian_hgdp00672_49_52"], flush=True)
    print("\n=== ROQ13 vs Public Sardinian, Tunisia 4000 BCE, Bedouin & Druze (44-53 Mb) ===", flush=True)
    for r in roq13_public_rows:
        print(f"  {r['mb_start']}-{r['mb_end']}Mb: diag={r['roq13_clade_diag_hits']:6s} eq_Sard={r['eq_sardinian_hgdp00672']:>6s} (n={r['n_sard_hom_snps']:3d}) "
              f"eq_Tun={r['eq_tunisia_4000bce_i22852']:>6s} bed={r['compat_bedouin_hgdp00635']:>6s} dru={r['compat_druze_hgdp00568']:>6s} gh0={r['gh272_zero_opp_count']:3d}", flush=True)

    # Validation gates table
    gates = [
        {"gate": "Gate1a_khazar3_AADR_polarity", "status": "PASS" if (kh_gh_all_corr > 0.975 and kh_gh_max_diff < 0.25) else "FAIL",
         "detail": f"n_aligned={n_kh_aligned}, corr_kh_GH272={kh_gh_all_corr:.5f}, max_abs_diff={kh_gh_max_diff:.4f}, corr_kh_AADR_WE={kh_aadr_corr:.5f}"},
        {"gate": "Gate1b_HGDP_public_anchors", "status": "PASS" if gate1_hgdp_pass == len(HGDP_CHECK_IDS) else "FAIL",
         "detail": f"recovered={gate1_hgdp_pass}/{len(HGDP_CHECK_IDS)} public HGDP Mediterranean/Levantine carriers (HGDP00672.DG hom sard_core)"},
        {"gate": "Gate1c_khazar3_HGDP00672_IBS0_selfctrl", "status": "PASS" if kh_self_ctrl_ok else "FAIL",
         "detail": "HGDP00672 self-recovered in Behar/khazar3 at 0 opposing homozygotes across 46-52 Mb"},
        {"gate": "Gate2_ExpA_GH272_vs_1000G_enrichment", "status": "PASS" if mwu_all.pvalue < 1e-6 and mwu_tv.pvalue < 1e-6 else "FAIL",
         "detail": f"MWU p_all={mwu_all.pvalue:.2e}, p_tv={mwu_tv.pvalue:.2e}, p_vs_TSI={mwu_tsi.pvalue:.2e}"},
    ]

    # Write all compact TSV outputs
    anc_carriers = sorted([r for r in records if r["is_ancient"] == 1 and r["carrier_class"] != "none"], key=lambda r: (-r["_fc"], -r["_z"], r["genetic_id"]))
    net19_top50 = sorted([r for r in records if r["in_19panel"] == 1 and r["n_all"] >= 40], key=lambda r: (-r["_z"], r["genetic_id"]))[:50]

    write_tsv(args.out / "validation_gates.tsv", gates)
    write_tsv(args.out / "exp_a_genome_enrichment.tsv", exp_a_summary)
    write_tsv(args.out / "exp_a_top_loci_22chr.tsv", distinct_loci[:50])
    write_tsv(args.out / "exp_b_diaspora_ibs0_summary.tsv", ibs0_pop_rows)
    write_tsv(args.out / "exp_b_top_ibs0_individuals.tsv", top_ibs0_rows)
    write_tsv(args.out / "exp_b_chr3_afrenrich_gh272_vs_eur.tsv", exp_b_c3_rows)
    write_tsv(args.out / "exp_c_tile_polarity_archaic.tsv", tile_polarity_rows)
    write_tsv(args.out / "exp_d_hgdp_controls.tsv", hgdp_ctrl_rows)
    write_tsv(args.out / "exp_d_region_summary.tsv", reg_rows)
    write_tsv(args.out / "exp_d_panel19_summary.tsv", p19_rows)
    write_tsv(args.out / "exp_d_network19_top50.tsv", net19_top50)
    write_tsv(args.out / "exp_d_ancient_global_carriers.tsv", anc_carriers)
    write_tsv(args.out / "exp_d_medieval_jewish_phased.tsv", med_rows)
    write_tsv(args.out / "exp_d_roq13_public_comparison.tsv", roq13_public_rows)

    print(f"[{time.time()-t0:.1f}s] Wrote 14 public TSV tables to {args.out}", flush=True)


if __name__ == "__main__":
    main()
