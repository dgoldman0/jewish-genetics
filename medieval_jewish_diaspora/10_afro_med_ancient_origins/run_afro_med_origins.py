#!/usr/bin/env python3
"""
Study 10 (medieval_jewish_diaspora/10_afro_med_ancient_origins):
Traces Study 09's top 20 non-overlapping Ashkenazi Afro-Mediterranean 4-Mb autosomal
pockets (P01-P20) plus chr3p21.31 sub-blocks (ROQ13 49-52 Mb, R70.SG 46-48 Mb) across:
  - Exp 1: Dense AADR 2M expansion, GH_272 single-copy founder IBS0 audit, and
           archaic/Iberomaurusian polarity (Chimp, Altai, Vindija, Denisova, Ust-Ishim,
           Tianyuan, Taforalt).
  - Exp 2: 35 phased diploid medieval Jewish burials (25 Erfurt, 7 Tarrega, 3 Norwich
           incl. SB604.SG, SB605.SG, SB676.SG in ancibd_h5_35/ch1..22.h5) + direct
           IBS0 match to GH_272 modern Ashkenazi pocket carriers.
  - Exp 3: 1,774 public Behar/khazar3 modern Jewish diaspora & circum-Mediterranean
           individuals across all 20 pockets.
  - Exp 4: Global ancient corridor census across 23,098 AADR v66.p1 + 243 Carrion 2026
           genomes + African subregion affinity + 19-panel network co-carriage.
  - Exp 5: chr3p21.31 sub-block ancient dissection (ROQ13 49-52 Mb phased haplotype &
           R70.SG 46-48 Mb derived sub-block).

Uses strictly public datasets exclusively.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import time

import h5py
import numpy as np

TV_PAIRS = {frozenset(("A", "C")), frozenset(("A", "T")), frozenset(("G", "C")), frozenset(("G", "T"))}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {frozenset(("A", "T")), frozenset(("C", "G"))}

# Locked top 20 non-overlapping Ashkenazi Afro-Med 4-Mb pockets from Study 09 exp_a_top_loci_22chr.tsv
# (ranked by excess_cluster_score DESC, gh272_carriers_ge4 DESC, locus_rank ASC)
POCKETS = [
    ("P01", 10, 30, 34),
    ("P02",  2, 160, 164),
    ("P03", 21, 16, 20),
    ("P04",  8, 32, 36),
    ("P05", 22, 42, 46),
    ("P06",  1, 170, 174),
    ("P07",  3, 28, 32),
    ("P08",  3, 96, 100),
    ("P09", 22, 32, 36),
    ("P10", 20, 44, 48),
    ("P11",  1, 206, 210),
    ("P12",  8,  2,  6),
    ("P13", 14, 30, 34),
    ("P14",  8, 12, 16),
    ("P15", 20, 22, 26),
    ("P16",  8, 24, 28),
    ("P17", 10, 22, 26),
    ("P18", 12, 56, 60),
    ("P19", 20, 52, 56),
    ("P20", 10, 114, 118),
]
CHR3_LO, CHR3_HI = 44_000_000, 53_000_000

ARCHAIC_CHECK = [
    ("Chimp", "Chimp.REF"),
    ("Altai_Nean", "AltaiNeanderthal.DG"),
    ("Vindija_Nean", "Vindija.DG"),
    ("Denisova3", "Denisova3.DG"),
    ("Ust_Ishim", "Ust_Ishim.DG"),
    ("Tianyuan", "Tianyuan.AG.BY.AA"),
]


def is_tv(a1: str, a2: str) -> bool:
    return frozenset((a1, a2)) in TV_PAIRS


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        assert fieldnames is not None
        with path.open("w", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
        return
    cols = fieldnames or [k for k in rows[0].keys() if not k.startswith("_")]
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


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
                "locality": parts[col_loc].strip().strip('"'),
                "country": parts[col_ctry].strip(),
                "sex": parts[col_sex].strip(),
                "y_hap": parts[col_y].strip(),
                "mt_hap": parts[col_mt].strip(),
                "assessment": parts[col_ass].strip(),
            }
    return anno


def fisher_right_p(k: int, n_car: int, m_non: int, n_non: int) -> float:
    """Exact one-sided hypergeometric p-value P(X >= k) for le1_oh in carriers vs non-carriers."""
    K = k + m_non
    N = n_car + n_non
    if N == 0 or K == 0 or n_car == 0:
        return 1.0
    denom = math.comb(N, n_car)
    p = 0.0
    hi = min(n_car, K)
    for x in range(k, hi + 1):
        if 0 <= K - x <= n_non:
            p += math.comb(K, x) * math.comb(N - K, n_car - x) / denom
    return min(1.0, p)


def classify_region(country: str, group_id: str, genetic_id: str = "") -> str:
    c = (country or "").lower()
    g = (group_id or "").lower()
    gid_u = (genetic_id or "").upper()
    if any(k in g for k in ("neanderthal", "denisova")):
        return "Archaic_Hominin"
    if any(
        k in g
        for k in (
            "africanamerican", "colonial_african", "earlycolonial", "tkhina_19thcentury-oafrican",
            "saintmartin_colonial", "cuba_colonial", "brazil_colonial", "caribbean_colonial",
            "southafrica_historic", "mexico_colonial_african", "historic_african",
        )
    ) or any(k in c for k in ("sint maarten", "barbados", "bahamas", "jamaica", "st. helena", "saint helena")):
        return "Historic_Colonial_African_Diaspora"
    if gid_u.startswith(("SB604", "SB605", "SB606", "SB671", "SB676", "SB696")) or any(
        k in g for k in ("jew", "erfurt", "norwich", "tarrega", "roquetes", "samaritan")
    ):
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
    if any(k in c for k in ("italy", "spain", "portugal", "malta", "gibraltar", "sardinia")) or "sardinian" in g:
        return "Italy_Iberia_WestMed"
    if any(
        k in c
        for k in ("israel", "palestine", "jordan", "lebanon", "syria", "yemen", "saudi", "bahrain", "iraq", "kuwait")
    ) or bool(re.search(r"\boman\b", c)) or any(k in g for k in ("bedouin", "druze", "palestin", "levant", "yemen", "soqotra")):
        return "Levant_Arabia_Mesopotamia"
    if any(k in c for k in ("turkey", "cyprus", "greece", "armenia", "georgia", "azerbaijan", "iran")):
        return "Anatolia_Aegean_Caucasus_Iran"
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


def classify_fine_corridor(country: str, group_id: str, mean_ce: float | None, reg: str) -> str:
    c = (country or "").lower()
    g = (group_id or "").lower()
    ce = mean_ce if mean_ce is not None else -9999.0
    if reg == "Sub_Saharan_Africa":
        if any(k in c for k in ("nigeria", "gambia", "senegal", "mali", "ghana", "cameroon", "sierra", "benin", "burkina", "ivory")):
            return "SSA_West"
        if any(k in c for k in ("ethiopia", "kenya", "tanzania", "somalia", "sudan", "uganda")):
            return "SSA_East_Horn_Sudan"
        return "SSA_Central_South"
    if reg == "Jewish_Samaritan":
        return "Medieval_Jewish"
    if reg == "North_Africa":
        if "egypt" in c or "egypt" in g:
            return "Egypt_Ancient"
        if "guanche" in g or "canary" in c:
            return "Canary_Guanche"
        if ce < -1000:
            return "NorthAfrica_Prehistoric_Neolithic"
        return "NorthAfrica_Punic_Roman_Med"
    if reg == "Italy_Iberia_WestMed":
        if any(k in g for k in ("punic", "carthage", "phoenic")):
            return "WestMed_Punic"
        if ce >= 400:
            return "LateAntique_Medieval_Iberia_Italy"
        if ce >= -300:
            return "Roman_Classical_Iberia_Italy"
        return "Prehistoric_IA_Iberia_Italy"
    if reg == "Levant_Arabia_Mesopotamia":
        return "Levant_Arabia_Mesopotamia"
    return reg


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


def khazar_diaspora_group(fine_pop: str) -> str:
    fp = fine_pop
    if fp == "Ashkenazy_Jews":
        return "Jew_Ashkenazi"
    if fp == "ItalyJew":
        return "Jew_Italian"
    if fp in ("Sephardic_Jews", "FranceJewF"):
        return "Jew_Sephardi_West"
    if fp in ("Morocco_Jews", "TunisiaJew", "LibyaJew", "AlgeriaJew"):
        return "Jew_NorthAfrican"
    if fp in ("Iraq_Jews", "IranJew", "Iranian_Jews", "KurdJew", "SyriaJewSY", "SyriaJewK", "Georgia_Jews", "Azerbaijan_Jews", "Uzbekistan_Jews"):
        return "Jew_Mizrahi_Mesopotamian"
    if fp == "Yemen_Jews":
        return "Jew_Yemenite"
    if fp == "Ethiopian_Jews":
        return "Jew_Ethiopian"
    if fp in ("Cochin_Jews", "Bene_Israel_Jews"):
        return "Jew_Indian"
    if fp == "Samaritians":
        return "Samaritan"
    if fp in ("Sardinian", "Sardinian_discover"):
        return "NonJew_Sardinian"
    if fp in ("Sicily", "Italian", "ItalyAbruzzo", "Tuscan", "North_Italian"):
        return "NonJew_Italian_Sicilian"
    if fp in ("Spain", "French", "Basque", "Hungarians", "Romanians", "Sweden", "Russians", "Orcadian", "Lithuanians", "Belorussian"):
        return "NonJew_Europe"
    if fp in ("Mozabite", "Moroccans", "Egyptans", "Tunisia", "Algerians"):
        return "NonJew_NorthAfrican"
    if fp in ("Druze", "Palestinian", "Bedouin", "Lebanese", "Syrians", "Jordanians", "Saudis", "Yemenese"):
        return "NonJew_Levant_Arabia"
    if fp in ("Yoruba", "Mandenka", "BiakaPygmy", "MbutiPygmy", "BantuKenya", "BantuSouthAfrica", "San", "Ethiopians"):
        return "NonJew_SubSaharan_Africa"
    return "Other_Comparator"


def unpack_full_row_at_indices(buf: bytes, byte_idx: np.ndarray, shift: np.ndarray) -> np.ndarray:
    raw = np.frombuffer(buf, dtype=np.uint8)
    return (raw[byte_idx] >> shift) & 3


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--shared-public", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    # 1. Load 19-panel metadata (for network co-carriage checks)
    net_people = {}
    net_neighbors = defaultdict(set)
    with (args.refs / "merged.jsonl").open(encoding="utf8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                net_people[rec["id"]] = rec
            elif rec.get("kind") == "link":
                net_neighbors[rec["a"]].add((rec["b"], rec["network"], int(rec["span"][0])))
                net_neighbors[rec["b"]].add((rec["a"], rec["network"], int(rec["span"][0])))
    net_by_master = {}
    for pid, rec in net_people.items():
        net_by_master[pid] = rec
        if rec.get("master_id"):
            net_by_master.setdefault(rec["master_id"], rec)

    # 2. Load AADR 2M .ind and .anno metadata
    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_zst = args.aadr_dir / "2M.geno.zst"
    anno_path = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"

    inds = [tuple(line.split()[:3]) for line in ind_path.open() if line.strip()]
    n_ind = len(inds)
    gid_to_aadr = {inds[i][0]: i for i in range(n_ind)}
    anno = load_aadr_anno(anno_path)

    # Exact Study 09 reference pool definitions
    ssa_idx, eur_mod_idx, we_all_idx = [], [], []
    ssa_west_idx, ssa_east_idx, ssa_cs_idx, nafr_mod_idx = [], [], [], []
    taforalt_idxs = []
    for i, (gid, _, grp) in enumerate(inds):
        rec = anno.get(gid, {"country": "", "group_id": grp})
        reg = classify_region(rec.get("country", ""), rec.get("group_id", grp), gid)
        anc = is_ancient(rec if rec else {"genetic_id": gid})
        if reg == "Sub_Saharan_Africa":
            ssa_idx.append(i)
            fc = classify_fine_corridor(rec.get("country", ""), rec.get("group_id", grp), rec.get("mean_ce"), reg)
            if fc == "SSA_West":
                ssa_west_idx.append(i)
            elif fc == "SSA_East_Horn_Sudan":
                ssa_east_idx.append(i)
            else:
                ssa_cs_idx.append(i)
        if reg == "North_Africa" and not anc:
            nafr_mod_idx.append(i)
        if reg in ("Italy_Iberia_WestMed", "Balkans_Carpathian", "Central_North_East_Europe", "Anatolia_Aegean_Caucasus_Iran"):
            we_all_idx.append(i)
            if not anc and reg in ("Central_North_East_Europe", "Italy_Iberia_WestMed"):
                eur_mod_idx.append(i)
        if "taforalt" in (rec.get("group_id", "") + " " + rec.get("locality", "")).lower() and rec.get("assessment") == "Pass":
            taforalt_idxs.append(i)
    ssa_set, eur_mod_set = set(ssa_idx), set(eur_mod_idx)
    print(f"[{time.time()-t0:.1f}s] Pools: SSA={len(ssa_idx)} (W={len(ssa_west_idx)}, E={len(ssa_east_idx)}, CS={len(ssa_cs_idx)}), EUR_mod={len(eur_mod_idx)}, NAfr_mod={len(nafr_mod_idx)}, Taforalt={len(taforalt_idxs)}", flush=True)

    # 3. Load strictly public GH_272 & 1000G CEU/TSI arrays
    t1_npz = np.load(args.shared_public / "aadr_cache/tier1_full.npz", allow_pickle=False)
    t1_ix = t1_npz["ix"].astype(np.int64)
    t1_npz.close()

    t2_npz = np.load(args.shared_public / "aadr_cache/tier2_matched.npz", allow_pickle=False)
    gh_t1_idx = t2_npz["t1_idx"].astype(np.int64)
    gh_chrom = t2_npz["chrom"].astype(np.int32)
    gh_bp37 = t2_npz["bp37"].astype(np.int64)
    gh_cm = t2_npz["cm"].astype(np.float64)
    gh_tv = t2_npz["is_tv"].astype(bool)
    gh_geno = t2_npz["gh_geno"].astype(np.uint8)  # (272, 232939)
    t2_npz.close()
    gh_aadr_idx = t1_ix[gh_t1_idx]

    s1_npz = np.load(args.shared_public / "aadr_cache/sim_donors_1kg.npz", allow_pickle=False)
    eur1kg_geno_gh = s1_npz["geno"][:, gh_t1_idx].astype(np.uint8)
    s1_npz.close()

    # 4. Scan AADR 2M .snp to locate ALL SNPs in P01-P20 + chr3:44-53 Mb
    win_defs = [(pid, ch, mb0 * 1_000_000, mb1 * 1_000_000) for pid, ch, mb0, mb1 in POCKETS]
    win_defs.append(("CHR3P21", 3, CHR3_LO, CHR3_HI))
    by_chr_wins = defaultdict(list)
    for w_i, (wid, ch, lo, hi) in enumerate(win_defs):
        by_chr_wins[ch].append((w_i, wid, lo, hi))

    win_snps: list[dict] = [dict(idx=[], rs=[], chrom=[], bp=[], cm=[], a1=[], a2=[], tv=[]) for _ in win_defs]
    n_snp_total = 0
    with snp_path.open() as f:
        for i, line in enumerate(f):
            n_snp_total += 1
            p = line.split()
            if not p[1].isdigit():
                continue
            ch = int(p[1])
            if ch not in by_chr_wins:
                continue
            bp = int(p[3])
            for w_i, _, lo, hi in by_chr_wins[ch]:
                if lo <= bp <= hi:
                    d = win_snps[w_i]
                    d["idx"].append(i); d["rs"].append(p[0]); d["chrom"].append(ch)
                    d["bp"].append(bp); d["cm"].append(float(p[2]) * 100.0)
                    d["a1"].append(p[4]); d["a2"].append(p[5]); d["tv"].append(is_tv(p[4], p[5]))

    # Concatenate all extracted window SNP indices into one flat target index array for fast single-pass extraction!
    win_slices = []
    all_target_idx = []
    cur = 0
    for w_i, (wid, ch, lo, hi) in enumerate(win_defs):
        n_w = len(win_snps[w_i]["idx"])
        win_slices.append((cur, cur + n_w))
        all_target_idx.extend(win_snps[w_i]["idx"])
        cur += n_w
    all_target_idx = np.array(all_target_idx, dtype=np.int64)
    n_tot_win_snps = len(all_target_idx)
    targ_bidx = all_target_idx // 4
    targ_shf = (6 - 2 * (all_target_idx % 4)).astype(np.uint8)
    print(f"[{time.time()-t0:.1f}s] Extracting {n_tot_win_snps:,} AADR 2M SNPs across 20 pockets + chr3:44-53Mb for {n_ind:,} individuals...", flush=True)

    # 5. Single streaming pass over AADR 2M.geno.zst:
    #    - Exact Study 09 SSA/EUR counts on 232,939 GH_272 SNPs (Gate 1)
    #    - Full genotypes across all 21 windows (n_ind x n_tot_win_snps, ~600 MB RAM)
    n_gh_snp = len(gh_aadr_idx)
    gh_bidx = gh_aadr_idx // 4
    gh_shf = (6 - 2 * (gh_aadr_idx % 4)).astype(np.uint8)
    ssa_called_gw = np.zeros(n_gh_snp, dtype=np.int32)
    ssa_a1_gw = np.zeros(n_gh_snp, dtype=np.int32)
    eur_called_gw = np.zeros(n_gh_snp, dtype=np.int32)
    eur_a1_gw = np.zeros(n_gh_snp, dtype=np.int32)

    mat_aadr = np.empty((n_ind, n_tot_win_snps), dtype=np.uint8)
    rlen = (n_snp_total + 3) // 4
    proc = subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    require(hdr[0] == "TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp_total, f"Bad TGENO header: {hdr}")
    for i in range(n_ind):
        buf = proc.stdout.read(rlen)
        require(len(buf) == rlen, f"Short read at row {i}")
        mat_aadr[i] = unpack_full_row_at_indices(buf, targ_bidx, targ_shf)
        if i in ssa_set:
            g = unpack_full_row_at_indices(buf, gh_bidx, gh_shf)
            c = (g != 3)
            ssa_called_gw += c
            ssa_a1_gw += np.where(c, g, 0)
        elif i in eur_mod_set:
            g = unpack_full_row_at_indices(buf, gh_bidx, gh_shf)
            c = (g != 3)
            eur_called_gw += c
            eur_a1_gw += np.where(c, g, 0)
    proc.stdout.close()
    proc.wait()
    print(f"[{time.time()-t0:.1f}s] Finished single-pass AADR stream ({mat_aadr.nbytes / (1<<20):.1f} MB)", flush=True)

    # Gate 1: Exact Study 09 5,019 AFR-enriched EUR-rare GH_272 SNPs reproduction!
    p_ssa_gw = np.where(ssa_called_gw >= 100, ssa_a1_gw / (2.0 * np.maximum(ssa_called_gw, 1)), np.nan)
    p_eur_gw = np.where(eur_called_gw >= 100, eur_a1_gw / (2.0 * np.maximum(eur_called_gw, 1)), np.nan)
    clean_gw = ~(((gh_chrom == 6) & (gh_bp37 >= 25_000_000) & (gh_bp37 <= 35_000_000)) |
                 ((gh_chrom == 8) & (gh_bp37 >= 7_000_000) & (gh_bp37 <= 13_000_000)))
    afr_is_a1_gw = clean_gw & np.isfinite(p_ssa_gw) & np.isfinite(p_eur_gw) & (p_ssa_gw >= 0.15) & (p_eur_gw <= 0.01) & (p_ssa_gw / np.maximum(p_eur_gw, 0.0005) >= 20.0)
    afr_is_a2_gw = clean_gw & np.isfinite(p_ssa_gw) & np.isfinite(p_eur_gw) & ((1.0 - p_ssa_gw) >= 0.15) & ((1.0 - p_eur_gw) <= 0.01) & ((1.0 - p_ssa_gw) / np.maximum(1.0 - p_eur_gw, 0.0005) >= 20.0)
    afr_mask_gw = afr_is_a1_gw | afr_is_a2_gw
    n_afr_gw = int(afr_mask_gw.sum())
    n_afr_tv_gw = int((afr_mask_gw & gh_tv).sum())
    require(n_afr_gw == 5019 and n_afr_tv_gw == 968, f"Gate 1 mismatch: {n_afr_gw} / {n_afr_tv_gw}")
    print(f"[{time.time()-t0:.1f}s] Gate 1 PASS: exact Study 09 reproduction ({n_afr_gw} SNPs, {n_afr_tv_gw} TVs)", flush=True)

    # 6. Load Carrión et al. Cell 2026 (243 Iberian burials) onto exact n_tot_win_snps grid
    car_ind_path = args.carrion_dir / "Roman_Visigoth_Iberia.ind"
    car_snp_path = args.carrion_dir / "Roman_Visigoth_Iberia.snp"
    car_geno_path = args.carrion_dir / "Roman_Visigoth_Iberia.geno"
    car_inds = [tuple(line.split()[:3]) for line in car_ind_path.open() if line.strip()]
    n_car = len(car_inds)

    # Map (chrom, bp) -> list of (flat_idx, a1, a2)
    pos_to_flat = defaultdict(list)
    for w_i, (wid, ch, lo, hi) in enumerate(win_defs):
        s0, _ = win_slices[w_i]
        d = win_snps[w_i]
        for j in range(len(d["bp"])):
            pos_to_flat[(ch, d["bp"][j])].append((s0 + j, d["a1"][j], d["a2"][j]))

    car_map = []  # (car_snp_i, flat_i, flip)
    n_car_snp = 0
    with car_snp_path.open() as f:
        for i, line in enumerate(f):
            n_car_snp += 1
            p = line.split()
            if not p[1].isdigit():
                continue
            ch, bp = int(p[1]), int(p[3])
            hits = pos_to_flat.get((ch, bp))
            if not hits:
                continue
            a1, a2 = p[4], p[5]
            for fi, ta1, ta2 in hits:
                if (a1, a2) == (ta1, ta2):
                    car_map.append((i, fi, False))
                elif (a1, a2) == (ta2, ta1):
                    car_map.append((i, fi, True))
    rlen_c = max(48, (n_car + 3) // 4)
    raw_c = np.fromfile(car_geno_path, dtype=np.uint8)[rlen_c:].reshape(n_car_snp, rlen_c)
    mat_car = np.full((n_car, n_tot_win_snps), 3, dtype=np.uint8)
    cb_idx = np.arange(n_car) // 4
    cb_shf = (6 - 2 * (np.arange(n_car) % 4)).astype(np.uint8)
    for c_si, fi, flip in car_map:
        g = (raw_c[c_si, cb_idx] >> cb_shf) & 3
        if flip:
            g = np.where(g == 3, 3, 2 - g)
        mat_car[:, fi] = g
    print(f"[{time.time()-t0:.1f}s] Loaded Carrion 2026 ({n_car} individuals, {len(car_map):,} matched window SNPs)", flush=True)

    # Build combined 23,341-individual metadata & matrix (23,098 AADR + 243 Carrion)
    mat_all = np.vstack([mat_aadr, mat_car])
    n_all = mat_all.shape[0]
    all_meta = []
    for i, (gid, sex, grp) in enumerate(inds):
        rec = anno.get(gid, {})
        ctry = rec.get("country", "")
        g_id = rec.get("group_id", grp)
        reg = classify_region(ctry, g_id, gid)
        mce = rec.get("mean_ce")
        anc = is_ancient(rec if rec else {"genetic_id": gid})
        all_meta.append(dict(
            source="aadr_v66p1", genetic_id=gid, master_id=rec.get("master_id", gid.split(".")[0]),
            is_ancient=anc, region=reg, corridor=classify_fine_corridor(ctry, g_id, mce, reg),
            country=ctry, group_id=g_id, locality=rec.get("locality", ""),
            mean_ce=mce, assessment=rec.get("assessment", "NA"),
            y_hap=rec.get("y_hap", ".."), mt_hap=rec.get("mt_hap", ".."),
        ))
    for i, (gid, sex, grp) in enumerate(car_inds):
        mid = gid.removesuffix("_enhanced").split(".")[0]
        np_rec = net_by_master.get(gid) or net_by_master.get(mid) or {}
        mce = float(np_rec["mean_ce"]) if np_rec.get("mean_ce") else 500.0
        reg = "Italy_Iberia_WestMed"
        all_meta.append(dict(
            source="carrion_2026", genetic_id=gid, master_id=mid,
            is_ancient=True, region=reg, corridor=classify_fine_corridor("Spain", grp, mce, reg),
            country="Spain", group_id=grp, locality=np_rec.get("site", ""),
            mean_ce=mce, assessment="Pass", y_hap="..", mt_hap="..",
        ))

    # 7. Load Behar/khazar3 strictly public samples across all 20 pockets!
    kh_pub = {}
    with (args.shared_public / "khazar3_public_samples.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            kh_pub[r["orig_id"]] = (r["fine_pop"], r["broad_group"])
    kh_prefix = args.shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005"
    fam_rows = [tuple(line.split()[:2]) for line in Path(str(kh_prefix) + ".fam").open() if line.strip()]
    n_fam = len(fam_rows)
    pub_fam_idx = [i for i, (_, iid) in enumerate(fam_rows) if iid in kh_pub]
    pub_fam_meta = [(fam_rows[i][1], kh_pub[fam_rows[i][1]][0], khazar_diaspora_group(kh_pub[fam_rows[i][1]][0])) for i in pub_fam_idx]
    pub_fam_arr = np.array(pub_fam_idx, dtype=np.int32)

    kh_map = []  # (bim_i, flat_i, flip)
    with Path(str(kh_prefix) + ".bim").open() as f:
        for bi, line in enumerate(f):
            p = line.split()
            if not p[0].isdigit():
                continue
            ch, bp = int(p[0]), int(p[3])
            hits = pos_to_flat.get((ch, bp))
            if not hits:
                continue
            ba1, ba2 = p[4], p[5]
            if frozenset((ba1, ba2)) in AMBIG:
                continue
            for fi, ta1, ta2 in hits:
                if frozenset((ta1, ta2)) in AMBIG:
                    continue
                if (ba1, ba2) == (ta1, ta2) or (COMP.get(ba1), COMP.get(ba2)) == (ta1, ta2):
                    kh_map.append((bi, fi, False))
                elif (ba1, ba2) == (ta2, ta1) or (COMP.get(ba1), COMP.get(ba2)) == (ta2, ta1):
                    kh_map.append((bi, fi, True))

    mat_kh = np.full((len(pub_fam_idx), n_tot_win_snps), 3, dtype=np.uint8)
    row_bytes = (n_fam + 3) // 4
    lut = np.array([2, 3, 1, 0], dtype=np.uint8)
    with Path(str(kh_prefix) + ".bed").open("rb") as f:
        require(f.read(3) == b"\x6c\x1b\x01", "Bad khazar3 PLINK magic")
        for bi, fi, flip in kh_map:
            f.seek(3 + bi * row_bytes)
            raw = np.frombuffer(f.read(row_bytes), dtype=np.uint8)
            g = np.empty(row_bytes * 4, dtype=np.uint8)
            g[0::4] = lut[raw & 3]; g[1::4] = lut[(raw >> 2) & 3]
            g[2::4] = lut[(raw >> 4) & 3]; g[3::4] = lut[(raw >> 6) & 3]
            gp = g[pub_fam_arr]
            if flip:
                gp = np.where(gp == 3, 3, 2 - gp)
            mat_kh[:, fi] = gp

    # Gate 2a: Verify khazar3 vs GH_272 allele frequency polarity across all aligned pocket SNPs!
    aadr_to_gh = {int(ai): gi for gi, ai in enumerate(gh_aadr_idx)}
    kh_af_list, gh_af_list = [], []
    for _, fi, _ in kh_map:
        ai = int(all_target_idx[fi])
        gi = aadr_to_gh.get(ai)
        if gi is None:
            continue
        gk = mat_kh[:, fi]; ck = (gk != 3)
        gg = gh_geno[:, gi]; cg = (gg != 3)
        if ck.sum() >= 500 and cg.sum() >= 200:
            kh_af_list.append(gk[ck].mean() / 2.0)
            gh_af_list.append(gg[cg].mean() / 2.0)
    r_kh_gh = float(np.corrcoef(kh_af_list, gh_af_list)[0, 1])
    require(r_kh_gh >= 0.97, f"Gate 2a khazar3/GH_272 polarity failure: r={r_kh_gh:.5f}")
    print(f"[{time.time()-t0:.1f}s] Gate 2a PASS: khazar3 ({len(pub_fam_idx)} public inds, {len(kh_map):,} SNPs) r_AF={r_kh_gh:.5f} across {len(kh_af_list):,} shared SNPs", flush=True)

    # 8. Load 35 phased diploid medieval Jewish genomes (ancibd_h5_35) across all window chromosomes + Gate 2b polarity lock!
    needed_chrs = sorted({ch for _, ch, _, _ in win_defs})
    h5_samples = None
    h5_gt = np.full((35, n_tot_win_snps, 2), 3, dtype=np.uint8)  # phased (hap0, hap1) dosage of AADR A1 (0 or 1, 3=missing/GP<0.99)
    h5_min_agree = 1.0
    i14903_aadr = gid_to_aadr["I14903.AG"]
    for ch in needed_chrs:
        with h5py.File(args.h5_dir / f"ch{ch}.h5", "r") as f:
            samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
            if h5_samples is None:
                h5_samples = samps
                require(len(h5_samples) == 35, f"Expected 35 h5 samples, got {len(h5_samples)}")
            pos = f["variants/POS"][:].astype(np.int64)
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/ALT"][:]])
            gt_all = f["calldata/GT"][:]  # (n_var, 35, 2), dosage of ALT
            gp_all = f["calldata/GP"][:]  # (n_var, 35, 3)

        h5_pos_map = {int(p): hi for hi, p in enumerate(pos)}
        ag_hits = []
        for w_i, _, _, _ in by_chr_wins[ch]:
            s0, _ = win_slices[w_i]
            d = win_snps[w_i]
            for j, (bp, a1, a2) in enumerate(zip(d["bp"], d["a1"], d["a2"])):
                hi = h5_pos_map.get(bp)
                if hi is None:
                    continue
                rv, av = ref[hi], alt[hi]
                if (a1, a2) == (rv, av):
                    flip = True   # AADR A1 = REF, h5 GT = ALT -> flip 1 - gt
                elif (a1, a2) == (av, rv):
                    flip = False
                else:
                    continue
                g_h = gt_all[hi].astype(np.uint8)
                if flip:
                    g_h = 1 - g_h
                low_gp = gp_all[hi].max(axis=1) < 0.99
                g_h[low_gp] = 3
                h5_gt[:, s0 + j, :] = g_h
                # Polarity check on I14903.AG
                r_aadr = mat_aadr[i14903_aadr, s0 + j]
                g14 = g_h[h5_samples.index("I14903.AG")]
                if r_aadr in (0, 2) and g14[0] < 3 and g14[0] == g14[1]:
                    ag_hits.append(int(r_aadr == (g14[0] + g14[1])))
        if ag_hits:
            ag_rate = float(np.mean(ag_hits))
            h5_min_agree = min(h5_min_agree, ag_rate)
            require(ag_rate >= 0.99, f"Gate 2b h5 polarity failure on chr{ch}: {ag_rate:.4f}")
    print(f"[{time.time()-t0:.1f}s] Gate 2b PASS: ancibd_h5_35 loaded across {len(needed_chrs)} chroms (min I14903 hom agree={h5_min_agree:.4f})", flush=True)

    # =========================================================================
    # EXPERIMENTS 1-4: Trace ALL 20 Autosomal Afro-Mediterranean Pockets (P01-P20)
    # =========================================================================
    ssa_arr = np.array(ssa_idx, dtype=np.int32)
    eur_arr = np.array(eur_mod_idx, dtype=np.int32)
    ssa_w_arr = np.array(ssa_west_idx, dtype=np.int32)
    ssa_e_arr = np.array(ssa_east_idx, dtype=np.int32)
    ssa_cs_arr = np.array(ssa_cs_idx, dtype=np.int32)
    nafr_m_arr = np.array(nafr_mod_idx, dtype=np.int32)

    exp1_rows = []
    exp2_rows = []
    exp2b_rows = []
    exp3_rows = []
    exp3b_rows = []
    exp4_corridor_rows = []
    exp4_top_ancient_rows = []
    exp4b_source_rows = []
    exp4b_top_match_rows = []

    # Group khazar3 public indices by diaspora group
    kh_by_grp = defaultdict(list)
    for ki, (_, _, dgrp) in enumerate(pub_fam_meta):
        kh_by_grp[dgrp].append(ki)
    kh_grp_order = [
        "Jew_Ashkenazi", "Jew_Italian", "Jew_Sephardi_West", "Jew_NorthAfrican",
        "Jew_Mizrahi_Mesopotamian", "Jew_Yemenite", "Jew_Ethiopian", "Samaritan",
        "NonJew_Sardinian", "NonJew_Italian_Sicilian", "NonJew_Europe",
        "NonJew_NorthAfrican", "NonJew_Levant_Arabia", "NonJew_SubSaharan_Africa",
    ]

    # Ancient corridor index lists (AADR Pass + Carrion, is_ancient=True)
    anc_by_corridor = defaultdict(list)
    anc_nonssa_idxs = []
    for i, m in enumerate(all_meta):
        if not m["is_ancient"] or m["assessment"] != "Pass":
            continue
        anc_by_corridor[m["corridor"]].append(i)
        if not m["corridor"].startswith("SSA_") and m["corridor"] not in (
            "Medieval_Jewish", "Historic_Colonial_African_Diaspora", "Archaic_Hominin"
        ):
            anc_nonssa_idxs.append(i)
    anc_nonssa_arr = np.array(anc_nonssa_idxs, dtype=np.int32)
    kh_pool_num = defaultdict(float)
    kh_pool_den = defaultdict(int)
    kh_pool_der_num = defaultdict(float)
    kh_pool_der_den = defaultdict(int)
    kh_pool_hap_pockets = defaultdict(int)

    for p_idx, (pid, ch, mb0, mb1) in enumerate(POCKETS):
        s0, s1 = win_slices[p_idx]
        d = win_snps[p_idx]
        n_w = s1 - s0
        G_w = mat_all[:, s0:s1]  # (23341, n_w)
        tv_w = np.array(d["tv"], dtype=bool)
        cm_w = np.array(d["cm"], dtype=np.float64)
        cm_span = round(float(cm_w[-1] - cm_w[0]), 2) if n_w > 1 else 0.0

        # Dense 2M AFR-enriched, EUR-rare markers (exact Study 09 criteria!)
        g_ssa = G_w[ssa_arr]; c_ssa = (g_ssa != 3)
        p_ssa = np.where(c_ssa.sum(0) >= 80, np.where(c_ssa, g_ssa, 0).sum(0) / (2.0 * np.maximum(c_ssa.sum(0), 1)), np.nan)
        g_eur = G_w[eur_arr]; c_eur = (g_eur != 3)
        p_eur = np.where(c_eur.sum(0) >= 80, np.where(c_eur, g_eur, 0).sum(0) / (2.0 * np.maximum(c_eur.sum(0), 1)), np.nan)

        m_a1 = np.isfinite(p_ssa) & np.isfinite(p_eur) & (p_ssa >= 0.15) & (p_eur <= 0.01) & (p_ssa / np.maximum(p_eur, 0.0005) >= 20.0)
        m_a2 = np.isfinite(p_ssa) & np.isfinite(p_eur) & ((1.0 - p_ssa) >= 0.15) & ((1.0 - p_eur) <= 0.01) & ((1.0 - p_ssa) / np.maximum(1.0 - p_eur, 0.0005) >= 20.0)
        diag_m = m_a1 | m_a2
        diag_ix = np.flatnonzero(diag_m)
        ta1 = m_a1[diag_ix]  # True if AFR allele is A1
        diag_tv = tv_w[diag_ix]
        p_eur_d = np.where(ta1, p_eur[diag_ix], 1.0 - p_eur[diag_ix])
        p_ssa_d = np.where(ta1, p_ssa[diag_ix], 1.0 - p_ssa[diag_ix])

        # Compute GH_272 carrier set (exact Study 09 array sites inside this window) + single-copy IBS0 check!
        gh_in = (gh_chrom == ch) & (gh_bp37 >= mb0 * 1_000_000) & (gh_bp37 <= mb1 * 1_000_000)
        gh_in_ix = np.flatnonzero(gh_in)
        gh_afr_in = gh_in & afr_mask_gw
        gh_afr_ix = np.flatnonzero(gh_afr_in)
        gh_pol = afr_is_a1_gw[gh_afr_ix]
        gg_sub = gh_geno[:, gh_afr_ix]
        gh_hits = ((gg_sub != 3) & ((gh_pol[None, :] & (gg_sub >= 1)) | ((~gh_pol[None, :]) & (gg_sub <= 1)))).sum(1)
        gh_car_ix = np.flatnonzero(gh_hits >= 4)
        gh_non_ix = np.flatnonzero(gh_hits == 0)

        # Pairwise IBS0 among GH_272 carriers vs non-carriers across ALL typed GH_272 SNPs in this 4-Mb pocket
        G_gh_w = gh_geno[:, gh_in_ix]  # (272, n_gh_w)
        def mean_pair_ibs0(ix_list):
            if len(ix_list) < 2:
                return float("nan")
            sub = G_gh_w[ix_list[:60]]
            m_k = len(sub)
            tot_ibs0 = tot_comp = 0
            for a in range(m_k):
                for b in range(a + 1, m_k):
                    v = (sub[a] < 3) & (sub[b] < 3)
                    tot_comp += int(v.sum())
                    tot_ibs0 += int((v & (((sub[a] == 0) & (sub[b] == 2)) | ((sub[a] == 2) & (sub[b] == 0)))).sum())
            return tot_ibs0 / max(1, tot_comp)
        car_ibs0 = mean_pair_ibs0(gh_car_ix)
        non_ibs0 = mean_pair_ibs0(gh_non_ix)
        ibs0_ratio = car_ibs0 / max(1e-9, non_ibs0)

        # Archaic + Paleolithic + Taforalt polarity on dense 2M AFR markers!
        def draw_frac_inds(row_idxs):
            if not row_idxs:
                return float("nan")
            gs = G_w[np.array(row_idxs, dtype=np.int32)][:, diag_ix]
            cs = (gs != 3)
            if cs.sum() == 0:
                return float("nan")
            frac = np.where(cs, np.where(ta1[None, :], gs * 0.5, 1.0 - gs * 0.5), 0.0)
            return float(frac.sum() / cs.sum())

        arch_vals = {}
        arch_rows_idx = {}
        for alabel, agid in ARCHAIC_CHECK:
            ai = gid_to_aadr.get(agid)
            arch_rows_idx[alabel] = ai
            arch_vals[alabel] = round(draw_frac_inds([ai]), 4) if ai is not None else "NA"
        arch_vals["Taforalt"] = round(draw_frac_inds(taforalt_idxs), 4)

        # Strictly modern-human-derived African SNPs inside diag_ix:
        #   >= 2 of {Chimp, Altai, Vindija, Denisova3} called, and ZERO carry the AFR allele!
        arch4_idxs = [arch_rows_idx[k] for k in ("Chimp", "Altai_Nean", "Vindija_Nean", "Denisova3") if arch_rows_idx.get(k) is not None]
        G_a4 = G_w[np.array(arch4_idxs, dtype=np.int32)][:, diag_ix]
        c_a4 = (G_a4 != 3)
        afr_a4 = c_a4 & ((ta1[None, :] & (G_a4 >= 1)) | ((~ta1[None, :]) & (G_a4 <= 1)))
        strict_der_mask = (c_a4.sum(0) >= 2) & (afr_a4.sum(0) == 0)
        n_strict_der = int(strict_der_mask.sum())

        # Check strictly derived African hits inside GH_272 carriers vs non-carriers!
        diag_aadr_to_der = {int(all_target_idx[s0 + diag_ix[k]]): bool(strict_der_mask[k]) for k in range(len(diag_ix))}
        gh_afr_der_mask = np.array([diag_aadr_to_der.get(int(gh_aadr_idx[gi]), False) for gi in gh_afr_ix], dtype=bool)
        if gh_afr_der_mask.sum() > 0:
            gg_der = gg_sub[:, gh_afr_der_mask]
            pol_der = gh_pol[gh_afr_der_mask]
            gh_der_hits = ((gg_der != 3) & ((pol_der[None, :] & (gg_der >= 1)) | ((~pol_der[None, :]) & (gg_der <= 1)))).sum(1)
            gh_car_der_mean = round(float(gh_der_hits[gh_car_ix].mean()), 2) if len(gh_car_ix) else 0.0
            gh_non_der_mean = round(float(gh_der_hits[gh_non_ix].mean()), 3) if len(gh_non_ix) else 0.0
        else:
            gh_car_der_mean = float("nan")
            gh_non_der_mean = float("nan")

        # African subregion allele frequencies on dense 2M AFR markers
        af_ssa_w = round(draw_frac_inds(ssa_west_idx), 4)
        af_ssa_e = round(draw_frac_inds(ssa_east_idx), 4)
        af_ssa_cs = round(draw_frac_inds(ssa_cs_idx), 4)
        af_nafr = round(draw_frac_inds(nafr_mod_idx), 4)

        # Classify Neanderthal-derived vs human-derived African vs ancestral-heavy!
        nean_vals = [v for k, v in arch_vals.items() if k in ("Altai_Nean", "Vindija_Nean") and isinstance(v, float) and np.isfinite(v)]
        paleo_vals = [v for k, v in arch_vals.items() if k in ("Ust_Ishim", "Tianyuan") and isinstance(v, float) and np.isfinite(v)]
        chimp_v = arch_vals["Chimp"] if isinstance(arch_vals["Chimp"], float) else 0.0
        nean_max = max(nean_vals, default=0.0)
        nean_excess = round(nean_max - chimp_v, 4)
        paleo_max = max(paleo_vals, default=0.0)
        strict_der_frac = round(n_strict_der / max(1, len(diag_ix)), 4)
        if nean_excess >= 0.10:
            polarity_class = "NEAN_DERIVED"
        elif strict_der_frac >= 0.50 and paleo_max < 0.15:
            polarity_class = "DERIVED_AFRICAN"
        else:
            polarity_class = "MIXED_ANCESTRAL_AFRICAN"

        # ---------------------------------------------------------------------
        # Experiment 2: Score all 35 phased medieval Jewish genomes in ancibd_h5_35!
        # ---------------------------------------------------------------------
        h5_w = h5_gt[:, s0:s1, :]  # (35, n_w, 2)
        h5_d = h5_w[:, diag_ix, :]  # (35, n_diag, 2)
        # Map flat indices s0..s1 to gh_geno indices for direct IBS0 verification against GH_272 carriers!
        gh_match_f, gh_match_g = [], []
        for j in range(n_w):
            gi = aadr_to_gh.get(int(all_target_idx[s0 + j]))
            if gi is not None:
                gh_match_f.append(j); gh_match_g.append(gi)
        gh_match_f = np.array(gh_match_f, dtype=np.int32)
        gh_match_g = np.array(gh_match_g, dtype=np.int32)

        med_carriers = []
        best_med_hap_vec = None  # (n_w,) 0/1/3 phased allele vector of top medieval Jewish carrier matching GH_272!
        best_med_label = "NONE"
        best_med_score = -1.0

        for si, sname in enumerate(h5_samples):
            best_h = 0
            best_hits = -1
            best_tv_hits = 0
            best_der_hits = 0
            best_called = 0
            best_tv_called = 0
            best_der_called = 0
            for h_i in (0, 1):
                hv = h5_d[si, :, h_i]
                vc = (hv < 3)
                hits = int((vc & (hv == ta1.astype(np.uint8))).sum())
                tv_hits = int((vc & diag_tv & (hv == ta1.astype(np.uint8))).sum())
                der_hits = int((vc & strict_der_mask & (hv == ta1.astype(np.uint8))).sum())
                if hits > best_hits:
                    best_h = h_i; best_hits = hits; best_tv_hits = tv_hits; best_der_hits = der_hits
                    best_called = int(vc.sum()); best_tv_called = int((vc & diag_tv).sum())
                    best_der_called = int((vc & strict_der_mask).sum())

            hit_frac = best_hits / max(1, best_called)
            # Screen medieval haplotypes carrying a multi-SNP block (>= 5 AFR hits & >= 12% of called 2M AFR markers!)
            if best_hits >= 5 and hit_frac >= 0.12:
                # Verify exact haplotype identity against GH_272 carriers vs non-carriers via single-copy IBS0!
                hap_full = h5_w[si, :, best_h]  # (n_w,) 0/1/3
                hap_on_gh = hap_full[gh_match_f]
                v_h = (hap_on_gh < 3)
                G_m = gh_geno[:, gh_match_g]
                v_all = v_h[None, :] & (G_m < 3)
                oh_mat = v_all & (((hap_on_gh[None, :] == 0) & (G_m == 2)) | ((hap_on_gh[None, :] == 1) & (G_m == 0)))
                oh_cnt_per_gh = oh_mat.sum(1)
                oh_rate_per_gh = oh_cnt_per_gh / np.maximum(1, v_all.sum(1))
                oh_vs_car = float(oh_rate_per_gh[gh_car_ix].mean()) if len(gh_car_ix) else float("nan")
                med_oh_vs_car = float(np.median(oh_rate_per_gh[gh_car_ix])) if len(gh_car_ix) else float("nan")
                oh_vs_non = float(oh_rate_per_gh[gh_non_ix].mean()) if len(gh_non_ix) else float("nan")
                n_gh_car_le1 = int((oh_cnt_per_gh[gh_car_ix] <= 1).sum()) if len(gh_car_ix) else 0
                n_gh_non_le1 = int((oh_cnt_per_gh[gh_non_ix] <= 1).sum()) if len(gh_non_ix) else 0
                fp_le1 = fisher_right_p(n_gh_car_le1, len(gh_car_ix), n_gh_non_le1, len(gh_non_ix))
                exact_match = int(
                    len(gh_car_ix) > 0
                    and n_gh_car_le1 >= 2
                    and (n_gh_car_le1 / len(gh_car_ix)) >= 0.25
                    and fp_le1 <= 1e-4
                    and oh_vs_car < 0.50 * oh_vs_non
                )
                # Also check sliding 2-Mb core sub-windows ([mb0,mb0+2], [mb0+1,mb0+3], [mb0+2,mb1])
                # to capture recombination-trimmed 2-Mb cores inside wider 6-11 cM windows (e.g. P07, P14)!
                bp_m = np.array(d["bp"], dtype=np.int64)[gh_match_f]
                best_core_lbl = f"{mb0}-{mb1}Mb"
                best_core_p = fp_le1
                best_core_car = n_gh_car_le1
                best_core_non = n_gh_non_le1
                best_core_snps = int(v_h.sum())
                for c0 in (mb0, mb0 + 1, mb0 + 2):
                    c1 = c0 + 2
                    cm_sub = (bp_m >= c0 * 1_000_000) & (bp_m < c1 * 1_000_000)
                    v_sub_cnt = int((v_h & cm_sub).sum())
                    if v_sub_cnt < 40:
                        continue
                    oh_sub = oh_mat[:, cm_sub].sum(1)
                    c_le1 = int((oh_sub[gh_car_ix] <= 1).sum()) if len(gh_car_ix) else 0
                    n_le1 = int((oh_sub[gh_non_ix] <= 1).sum()) if len(gh_non_ix) else 0
                    p_sub = fisher_right_p(c_le1, len(gh_car_ix), n_le1, len(gh_non_ix))
                    if (p_sub < best_core_p) or (p_sub == best_core_p and c_le1 > best_core_car):
                        best_core_p = p_sub
                        best_core_car = c_le1
                        best_core_non = n_le1
                        best_core_lbl = f"{c0}-{c1}Mb"
                        best_core_snps = v_sub_cnt
                core_exact = int(
                    exact_match == 1
                    or (
                        len(gh_car_ix) > 0
                        and best_core_car >= 2
                        and (best_core_car / len(gh_car_ix)) >= 0.35
                        and best_core_p <= 1e-4
                        and best_core_non / max(1, len(gh_non_ix)) <= 0.05
                    )
                )
                site_tag = "Norwich" if sname.startswith("SB") else ("Tarrega" if sname.startswith("ROQ") else "Erfurt")
                med_carriers.append((sname, site_tag, best_hits, best_called, best_tv_hits, best_tv_called, exact_match, core_exact, best_h, hap_full.copy()))
                exp2_rows.append(dict(
                    pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1,
                    sample=sname, site=site_tag, hap=best_h,
                    afr_hits=best_hits, afr_called=best_called, afr_frac=round(hit_frac, 4),
                    der_afr_hits=best_der_hits, der_afr_called=best_der_called,
                    afr_tv_hits=best_tv_hits, afr_tv_called=best_tv_called,
                    gh_overlap_snps=int(v_h.sum()),
                    oh_vs_gh_carriers_pct=round(100.0 * oh_vs_car, 3),
                    median_oh_vs_gh_carriers_pct=round(100.0 * med_oh_vs_car, 3),
                    oh_vs_gh_noncarriers_pct=round(100.0 * oh_vs_non, 3),
                    gh_carriers_le1_oh=f"{n_gh_car_le1}/{len(gh_car_ix)}",
                    gh_noncarriers_le1_oh=f"{n_gh_non_le1}/{len(gh_non_ix)}",
                    fisher_p_le1_oh=f"{fp_le1:.2e}",
                    exact_founder_match=exact_match,
                    best_core_2mb=best_core_lbl,
                    core_2mb_snps=best_core_snps,
                    core_car_le1_oh=f"{best_core_car}/{len(gh_car_ix)}",
                    core_non_le1_oh=f"{best_core_non}/{len(gh_non_ix)}",
                    core_fisher_p=f"{best_core_p:.2e}",
                    core_founder_match=core_exact,
                ))
                score_m = (exact_match * 10000.0) + (core_exact * 5000.0) + (1000.0 * (1.0 - oh_vs_car / max(1e-6, oh_vs_non))) + best_hits
                if score_m > best_med_score:
                    best_med_score = score_m
                    best_med_hap_vec = hap_full.copy()
                    best_med_label = f"{sname}:{site_tag}(h{best_h})"

        # Pairwise medieval Jewish carrier haplotype comparison across 1-Mb bins (cross-site & within-site sharing!)
        bp_w_arr = np.array(d["bp"], dtype=np.int64)
        for ia in range(len(med_carriers)):
            for ib in range(ia + 1, len(med_carriers)):
                sa, sitea, _, _, _, _, _, _, ha, va = med_carriers[ia]
                sb, siteb, _, _, _, _, _, _, hb, vb = med_carriers[ib]
                vab = (va < 3) & (vb < 3)
                full_n = int(vab.sum())
                full_m = float((va[vab] == vb[vab]).mean()) if full_n else 0.0
                # Check best contiguous 2-Mb match
                best2_m, best2_n, best2_mis, best2_lbl = 0.0, 0, 0, ""
                for c0 in (mb0, mb0 + 1, mb0 + 2):
                    c1 = c0 + 2
                    m2 = vab & (bp_w_arr >= c0 * 1_000_000) & (bp_w_arr < c1 * 1_000_000)
                    n2 = int(m2.sum())
                    if n2 >= 50:
                        eq2 = int((va[m2] == vb[m2]).sum())
                        frac2 = eq2 / n2
                        if frac2 > best2_m:
                            best2_m, best2_n, best2_mis, best2_lbl = frac2, n2, n2 - eq2, f"{c0}-{c1}Mb"
                exp2b_rows.append(dict(
                    pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1,
                    sample_a=f"{sa}(h{ha})", site_a=sitea,
                    sample_b=f"{sb}(h{hb})", site_b=siteb,
                    cross_site=int(sitea != siteb),
                    full_4mb_snps=full_n, full_4mb_match=round(full_m, 4),
                    best_2mb_bin=best2_lbl, best_2mb_snps=best2_n,
                    best_2mb_mismatches=best2_mis, best_2mb_match=round(best2_m, 4),
                    shared_identical_2mb=int(best2_n >= 100 and best2_m >= 0.99),
                ))

        n_med_exact = sum(x[6] for x in med_carriers)
        n_med_core = sum(x[7] for x in med_carriers)
        sites_exact = sorted({x[1] for x in med_carriers if x[7]})

        # ---------------------------------------------------------------------
        # Experiment 3: Behar/khazar3 modern Jewish diaspora & circum-Med rates!
        # ---------------------------------------------------------------------
        kh_w = mat_kh[:, s0:s1]  # (n_pub, n_w)
        kh_d = kh_w[:, diag_ix]
        kh_d_called = (kh_d != 3)
        kh_d_hits = (kh_d_called & ((ta1[None, :] & (kh_d >= 1)) | ((~ta1[None, :]) & (kh_d <= 1)))).sum(1)
        n_kh_diag_typed = int((kh_d_called.sum(0) >= 500).sum())

        # Direct diploid IBS0 against best_med_hap_vec across ALL khazar3 SNPs in this 4-Mb pocket!
        kh_compat = np.zeros(len(pub_fam_idx), dtype=bool)
        n_kh_hap_snps = 0
        if best_med_hap_vec is not None:
            v_h = (best_med_hap_vec < 3)
            kh_all_v = v_h[None, :] & (kh_w < 3)
            n_kh_hap_snps = int((kh_all_v.sum(0) >= 500).sum())
            kh_oh = kh_all_v & (((best_med_hap_vec[None, :] == 0) & (kh_w == 2)) | ((best_med_hap_vec[None, :] == 1) & (kh_w == 0)))
            kh_oh_cnt = kh_oh.sum(1)
            kh_oh_rate = kh_oh_cnt / np.maximum(1, kh_all_v.sum(1))
            kh_compat = (kh_all_v.sum(1) >= 25) & ((kh_oh_cnt <= 1) | (kh_oh_rate <= 0.015))

        for grp_name in kh_grp_order:
            k_ix = kh_by_grp.get(grp_name, [])
            if not k_ix:
                continue
            ka = np.array(k_ix, dtype=np.int32)
            # AFR carrier threshold in khazar3: >= max(2, min(4, n_kh_diag_typed//3)) hits if typed
            thr_k = max(2, min(4, n_kh_diag_typed // 3)) if n_kh_diag_typed >= 3 else 999
            n_afr_c = int((kh_d_hits[ka] >= thr_k).sum()) if thr_k < 999 else 0
            k_num = float(np.where(kh_d_called[ka], np.where(ta1[None, :], kh_d[ka] * 0.5, 1.0 - kh_d[ka] * 0.5), 0.0).sum())
            k_den = int(kh_d_called[ka].sum())
            kh_pool_num[grp_name] += k_num
            kh_pool_den[grp_name] += k_den
            if strict_der_mask.sum() > 0:
                k_d_der = kh_d[ka][:, strict_der_mask]
                k_c_der = kh_d_called[ka][:, strict_der_mask]
                kh_pool_der_num[grp_name] += float(np.where(k_c_der, np.where(ta1[strict_der_mask][None, :], k_d_der * 0.5, 1.0 - k_d_der * 0.5), 0.0).sum())
                kh_pool_der_den[grp_name] += int(k_c_der.sum())
            mean_kh_afr_rate = k_num / max(1, k_den)
            n_hap_c = int(kh_compat[ka].sum()) if best_med_hap_vec is not None else -1
            if n_hap_c > 0 and n_med_core > 0:
                kh_pool_hap_pockets[grp_name] += 1
                for ki in ka[kh_compat[ka]].tolist():
                    iid_k, fpop_k, dgrp_k = pub_fam_meta[ki]
                    exp3b_rows.append(dict(
                        pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1,
                        med_anchor=best_med_label, kh_iid=iid_k, fine_pop=fpop_k,
                        diaspora_group=dgrp_k, kh_snps=int(kh_all_v[ki].sum()),
                        kh_oh_count=int(kh_oh_cnt[ki]), kh_oh_pct=round(100.0 * float(kh_oh_rate[ki]), 3),
                        kh_afr_hits=int(kh_d_hits[ki]),
                    ))
            exp3_rows.append(dict(
                pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1,
                diaspora_group=grp_name, n_inds=len(k_ix),
                kh_diag_snps=n_kh_diag_typed, kh_afr_carriers=n_afr_c,
                kh_afr_pct=round(100.0 * n_afr_c / len(k_ix), 2),
                kh_mean_afr_rate=round(mean_kh_afr_rate, 5),
                med_anchor=best_med_label, kh_hap_snps=n_kh_hap_snps,
                kh_med_hap_compat=n_hap_c,
                kh_med_hap_pct=round(100.0 * n_hap_c / len(k_ix), 2) if n_hap_c >= 0 else "NA",
            ))

        # ---------------------------------------------------------------------
        # Experiment 4: Global Ancient Corridor Census across ALL 23,341 genomes!
        # ---------------------------------------------------------------------
        G_d = G_w[:, diag_ix]  # (23341, n_diag)
        c_d = (G_d != 3)
        n_c_d = c_d.sum(1)
        n_c_tv = (c_d & diag_tv[None, :]).sum(1)
        m_d = np.where(c_d, np.where(ta1[None, :], G_d * 0.5, 1.0 - G_d * 0.5), 0.0)
        draw_all = m_d.sum(1) / np.maximum(1, n_c_d)
        draw_tv = (m_d * diag_tv[None, :]).sum(1) / np.maximum(1, n_c_tv)
        # Standardized Z against European background p_eur_d
        p0 = np.clip(p_eur_d, 0.001, 0.5)
        exp_m = c_d @ p0
        var_m = c_d @ (p0 * (1.0 - p0))
        z_all = (m_d.sum(1) - exp_m) / np.sqrt(np.maximum(1e-9, var_m))

        # Direct full-pocket pseudohaploid mismatch ratio vs best_med_hap_vec (when available!)
        hap_mis_ratio = np.full(n_all, np.nan, dtype=np.float64)
        hap_tv_mis_ratio = np.full(n_all, np.nan, dtype=np.float64)
        if best_med_hap_vec is not None:
            v_h = (best_med_hap_vec < 3) & np.isfinite(p_eur) & (p_eur >= 0.05) & (p_eur <= 0.95)
            h_ix = np.flatnonzero(v_h)
            if len(h_ix) >= 50:
                h_al = (best_med_hap_vec[h_ix] * 2).astype(np.uint8)  # 0 or 2
                h_e0 = np.where(h_al == 2, 1.0 - p_eur[h_ix], p_eur[h_ix])
                h_tv = tv_w[h_ix]
                Gh = G_w[:, h_ix]
                vh = (Gh == 0) | (Gh == 2)
                mh = vh & (Gh != h_al[None, :])
                nh = vh.sum(1)
                hap_mis_ratio = np.where(nh >= 40, mh.sum(1) / np.maximum(1e-9, vh @ h_e0), np.nan)
                vhtv = vh & h_tv[None, :]
                hap_tv_mis_ratio = np.where(vhtv.sum(1) >= 10, (mh & h_tv[None, :]).sum(1) / np.maximum(1e-9, vhtv @ h_e0), np.nan)

        # Carrier criterion for ancient non-SSA burials:
        #   n_c_d >= min(15, max(8, len(diag_ix)//3)), draw_all >= 0.25, z_all >= 8.0, (n_c_tv >= 3 and draw_tv >= 0.15 if diag_tv.sum() >= 5)
        #   PLUS also compute strictly human-derived fraction (draw_der) to report & flag archaic-only artifacts!
        n_c_der = (c_d & strict_der_mask[None, :]).sum(1)
        draw_der = (m_d * strict_der_mask[None, :]).sum(1) / np.maximum(1, n_c_der)
        min_n_anc = min(15, max(8, len(diag_ix) // 3))
        need_tv = int(diag_tv.sum()) >= 5
        anc_is_car = (n_c_d >= min_n_anc) & (draw_all >= 0.25) & (z_all >= 8.0)
        if need_tv:
            anc_is_car &= (n_c_tv >= 3) & (draw_tv >= 0.15)
        # Also catch ancient burials matching an exact/core medieval founder haplotype at low mismatch + elevated derived AFR!
        if best_med_hap_vec is not None and n_med_core > 0:
            anc_is_car |= (
                (n_c_d >= min_n_anc) & (draw_all >= 0.15) & (draw_der >= 0.12) & (n_c_der >= 5)
                & np.isfinite(hap_mis_ratio) & (hap_mis_ratio <= 0.55)
            )

        # Corridor summaries for this pocket
        for corr, c_idxs in sorted(anc_by_corridor.items()):
            ca = np.array(c_idxs, dtype=np.int32)
            scorable = (n_c_d[ca] >= min_n_anc)
            n_scor = int(scorable.sum())
            if n_scor == 0:
                continue
            n_car_c = int((scorable & anc_is_car[ca]).sum())
            n_hap_match_c = int((scorable & anc_is_car[ca] & (hap_mis_ratio[ca] <= 0.60)).sum()) if best_med_hap_vec is not None else 0
            exp4_corridor_rows.append(dict(
                pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1,
                polarity=polarity_class, corridor=corr,
                n_scorable=n_scor, n_afr_carriers=n_car_c,
                pct_afr_carriers=round(100.0 * n_car_c / n_scor, 3),
                n_med_hap_low_mis=n_hap_match_c,
                mean_draw_all=round(float(draw_all[ca][scorable].mean()), 5),
            ))

        # Record top non-SSA ancient Pass carriers for this pocket (up to 15 per pocket, prioritized by med_hap match + z_all)
        cand_ix = anc_nonssa_arr[anc_is_car[anc_nonssa_arr]]
        if len(cand_ix):
            # Sort by (med_hap_mis_ratio <= 0.60 if avail, -z_all)
            def sort_k(ii):
                hm = hap_mis_ratio[ii]
                hm_ok = 0 if (np.isfinite(hm) and hm <= 0.60) else 1
                return (hm_ok, -float(z_all[ii]))
            top_c = sorted(cand_ix.tolist(), key=sort_k)[:15]
            for ii in top_c:
                m = all_meta[ii]
                # Check 19-panel network membership & co-carrying relatives!
                np_rec = net_by_master.get(m["genetic_id"]) or net_by_master.get(m["master_id"])
                in_19 = int(np_rec is not None)
                rel_co = 0
                if np_rec is not None:
                    for nb_id, _, _ in net_neighbors.get(np_rec["id"], ()):
                        nb_i = gid_to_aadr.get(nb_id)
                        if nb_i is not None and anc_is_car[nb_i]:
                            rel_co += 1
                exp4_top_ancient_rows.append(dict(
                    pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1, polarity=polarity_class,
                    genetic_id=m["genetic_id"], source=m["source"], corridor=m["corridor"],
                    country=m["country"], group_id=m["group_id"], locality=m["locality"],
                    mean_ce=m["mean_ce"] if m["mean_ce"] is not None else "NA",
                    y_hap=m["y_hap"], mt_hap=m["mt_hap"],
                    n_called=int(n_c_d[ii]), draw_all=round(float(draw_all[ii]), 4),
                    n_der=int(n_c_der[ii]), draw_der=round(float(draw_der[ii]), 4) if n_c_der[ii] else "NA",
                    z_all=round(float(z_all[ii]), 2),
                    n_tv=int(n_c_tv[ii]), draw_tv=round(float(draw_tv[ii]), 4) if n_c_tv[ii] else "NA",
                    med_anchor=best_med_label,
                    med_hap_mis_ratio=round(float(hap_mis_ratio[ii]), 4) if np.isfinite(hap_mis_ratio[ii]) else "NA",
                    med_hap_tv_mis_ratio=round(float(hap_tv_mis_ratio[ii]), 4) if np.isfinite(hap_tv_mis_ratio[ii]) else "NA",
                    in_19panel=in_19, net_rel_cocarriers=rel_co,
                ))

        # Experiment 4b: For every pocket with a verified medieval founder core (n_med_core > 0),
        # measure African subregion allele frequencies specifically on the AFR SNPs CARRIED BY
        # best_med_hap_vec AND find the closest global ancient & modern carriers across all 23,341 genomes!
        if best_med_hap_vec is not None and n_med_core > 0:
            # Find best_med_hap_vec's exact 2-Mb core coordinates from exp2_rows (or full 4-Mb)
            best_med_row = next(r for r in reversed(exp2_rows) if r["pocket"] == pid and f"{r['sample']}:{r['site']}(h{r['hap']})" == best_med_label)
            core_s = best_med_row["best_core_2mb"].replace("Mb", "")
            c_lo, c_hi = [int(x) for x in core_s.split("-")]
            # Use full 4-Mb if exact_founder_match == 1, else best 2-Mb core
            if best_med_row["exact_founder_match"] == 1:
                c_lo, c_hi = mb0, mb1
            bp_w = np.array(d["bp"], dtype=np.int64)
            in_core_w = (bp_w >= c_lo * 1_000_000) & (bp_w <= c_hi * 1_000_000)
            # Diagnostic AFR markers inside the core that are CARRIED by best_med_hap_vec!
            h_on_diag = best_med_hap_vec[diag_ix]
            carried_d_mask = (
                in_core_w[diag_ix]
                & (h_on_diag < 3)
                & (h_on_diag == ta1.astype(np.uint8))
            )
            car_d_ix = diag_ix[carried_d_mask]
            car_ta1 = ta1[carried_d_mask]
            car_der_m = strict_der_mask[carried_d_mask]
            if len(car_d_ix) >= 3:
                def sub_freq_carried(idxs_list, only_der=False):
                    if not idxs_list:
                        return float("nan")
                    sub_ix = car_d_ix[car_der_m] if only_der else car_d_ix
                    sub_t = car_ta1[car_der_m] if only_der else car_ta1
                    if len(sub_ix) == 0:
                        return float("nan")
                    gs = G_w[np.array(idxs_list, dtype=np.int32)][:, sub_ix]
                    cs = (gs != 3)
                    if cs.sum() == 0:
                        return float("nan")
                    return float(np.where(cs, np.where(sub_t[None, :], gs * 0.5, 1.0 - gs * 0.5), 0.0).sum() / cs.sum())

                anc_nafr_ix = anc_by_corridor.get("NorthAfrica_Prehistoric_Neolithic", []) + anc_by_corridor.get("NorthAfrica_Punic_Roman_Med", [])
                anc_lev_ix = anc_by_corridor.get("Levant_Arabia_Mesopotamia", [])
                exp4b_source_rows.append(dict(
                    pocket=pid, chrom=ch, core_mb=f"{c_lo}-{c_hi}Mb", med_anchor=best_med_label,
                    carried_afr_snps=len(car_d_ix), carried_strict_der=int(car_der_m.sum()),
                    af_ssa_west=round(sub_freq_carried(ssa_west_idx), 4),
                    af_ssa_east=round(sub_freq_carried(ssa_east_idx), 4),
                    af_ssa_cs=round(sub_freq_carried(ssa_cs_idx), 4),
                    af_nafr_mod=round(sub_freq_carried(nafr_mod_idx), 4),
                    af_nafr_anc=round(sub_freq_carried(anc_nafr_ix), 4),
                    af_levant_anc=round(sub_freq_carried(anc_lev_ix), 4),
                    af_eur_mod=round(sub_freq_carried(eur_mod_idx), 5),
                    der_ssa_west=round(sub_freq_carried(ssa_west_idx, True), 4),
                    der_ssa_east=round(sub_freq_carried(ssa_east_idx, True), 4),
                    der_ssa_cs=round(sub_freq_carried(ssa_cs_idx, True), 4),
                    der_nafr_mod=round(sub_freq_carried(nafr_mod_idx, True), 4),
                ))

                # Full-core polymorphic mismatch ratio vs best_med_hap_vec across ALL 23,341 genomes!
                core_poly_ix = np.flatnonzero(in_core_w & (best_med_hap_vec < 3) & np.isfinite(p_eur) & (p_eur >= 0.05) & (p_eur <= 0.95))
                if len(core_poly_ix) >= 30:
                    ch_al = (best_med_hap_vec[core_poly_ix] * 2).astype(np.uint8)
                    ch_e0 = np.where(ch_al == 2, 1.0 - p_eur[core_poly_ix], p_eur[core_poly_ix])
                    Gcp = G_w[:, core_poly_ix]
                    vcp = (Gcp == 0) | (Gcp == 2)
                    core_mis_r = np.where(vcp.sum(1) >= 30, (vcp & (Gcp != ch_al[None, :])).sum(1) / np.maximum(1e-9, vcp @ ch_e0), np.nan)
                    # Carried AFR hits in all 23,341 genomes
                    Gcd = G_w[:, car_d_ix]
                    ccd = (Gcd != 3)
                    cd_hits = (ccd & ((car_ta1[None, :] & (Gcd >= 1)) | ((~car_ta1[None, :]) & (Gcd <= 1)))).sum(1)
                    cd_n = ccd.sum(1)
                    cd_frac = cd_hits / np.maximum(1, cd_n)
                    # Record top 6 ancient AND top 6 modern non-Jewish Pass matches with >=50% carried AFR hits!
                    anc_m, mod_m = [], []
                    for ii in range(n_all):
                        if not np.isfinite(core_mis_r[ii]) or cd_n[ii] < max(3, len(car_d_ix) // 2) or cd_frac[ii] < 0.50:
                            continue
                        m = all_meta[ii]
                        if m["assessment"] != "Pass" or m["corridor"] in ("Medieval_Jewish", "Archaic_Hominin"):
                            continue
                        if "jew" in m["group_id"].lower():
                            continue
                        rec_t = (float(core_mis_r[ii]), -float(cd_frac[ii]), ii)
                        if m["is_ancient"]:
                            anc_m.append(rec_t)
                        else:
                            mod_m.append(rec_t)
                    for era_lbl, lst in [("ancient", sorted(anc_m)[:8]), ("modern", sorted(mod_m)[:8])]:
                        for mr, neg_f, ii in lst:
                            m = all_meta[ii]
                            exp4b_top_match_rows.append(dict(
                                pocket=pid, core_mb=f"{c_lo}-{c_hi}Mb", med_anchor=best_med_label,
                                era=era_lbl, genetic_id=m["genetic_id"], corridor=m["corridor"],
                                country=m["country"], group_id=m["group_id"],
                                mean_ce=m["mean_ce"] if m["mean_ce"] is not None else "NA",
                                carried_afr_hits=f"{int(cd_hits[ii])}/{int(cd_n[ii])}",
                                carried_afr_frac=round(-neg_f, 4),
                                core_poly_snps=int(vcp[ii].sum()),
                                core_mis_ratio=round(mr, 4),
                            ))

        exp1_rows.append(dict(
            pocket=pid, chrom=ch, mb_start=mb0, mb_end=mb1, cm_span=cm_span,
            gh_afr_snps=int(gh_afr_in.sum()), gh_carriers_ge4=len(gh_car_ix),
            gh_carrier_ibs0=round(car_ibs0, 5), gh_noncarrier_ibs0=round(non_ibs0, 5),
            gh_ibs0_ratio=round(ibs0_ratio, 4),
            dense_2m_snps=n_w, dense_afr_snps=len(diag_ix), dense_afr_tv=int(diag_tv.sum()),
            strict_derived_snps=n_strict_der, strict_derived_frac=strict_der_frac,
            gh_car_der_hits_mean=gh_car_der_mean, gh_non_der_hits_mean=gh_non_der_mean,
            af_ssa_west=af_ssa_w, af_ssa_east=af_ssa_e, af_ssa_cs=af_ssa_cs, af_nafr_mod=af_nafr,
            chimp=arch_vals["Chimp"], altai_nean=arch_vals["Altai_Nean"], vindija_nean=arch_vals["Vindija_Nean"],
            denisova3=arch_vals["Denisova3"], nean_excess_over_chimp=nean_excess,
            ust_ishim=arch_vals["Ust_Ishim"], tianyuan=arch_vals["Tianyuan"], taforalt=arch_vals["Taforalt"],
            polarity_class=polarity_class,
            med_jewish_carriers=len(med_carriers), med_exact_founder_matches=n_med_exact,
            med_core_founder_matches=n_med_core,
            med_sites=",".join(sites_exact) if sites_exact else "none",
            best_med_anchor=best_med_label,
            nonssa_ancient_carriers=len(cand_ix),
        ))
        print(
            f"  {pid} chr{ch:2d}:{mb0:3d}-{mb1:3d}Mb | 2M_afr={len(diag_ix):3d}(der={n_strict_der:3d},tv={int(diag_tv.sum()):2d}) | "
            f"GH_IBS0={ibs0_ratio:.3f} | {polarity_class[:7]} (Chimp={chimp_v:.2f},NeanX={nean_excess:+.2f},Taf={arch_vals['Taforalt']:.2f}) | "
            f"MedJew={len(med_carriers)}(4Mb={n_med_exact},2Mb={n_med_core}:{','.join(sites_exact)}) | AncNonSSA={len(cand_ix)}",
            flush=True,
        )

    exp3_summary_rows = []
    for grp_name in kh_grp_order:
        k_ix = kh_by_grp.get(grp_name, [])
        if not k_ix:
            continue
        exp3_summary_rows.append(dict(
            diaspora_group=grp_name,
            n_inds=len(k_ix),
            pooled_afr_calls=kh_pool_den[grp_name],
            pooled_afr_rate=round(kh_pool_num[grp_name] / max(1, kh_pool_den[grp_name]), 5),
            pooled_strict_der_calls=kh_pool_der_den[grp_name],
            pooled_strict_der_rate=round(kh_pool_der_num[grp_name] / max(1, kh_pool_der_den[grp_name]), 5),
            exact_med_hap_pockets_hit=kh_pool_hap_pockets[grp_name],
        ))

    # =========================================================================
    # EXPERIMENT 5: Deep chr3p21.31 Sub-Block Dissection (ROQ13 49-52 Mb & R70.SG 46-48 Mb)
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Experiment 5: chr3p21.31 sub-block ancient dissection...", flush=True)
    s0, s1 = win_slices[-1]
    d3 = win_snps[-1]
    bp3 = np.array(d3["bp"], dtype=np.int64)
    tv3 = np.array(d3["tv"], dtype=bool)
    G3 = mat_all[:, s0:s1]
    we3_arr = np.array(we_all_idx, dtype=np.int32)
    g_we3 = G3[we3_arr]; c_we3 = (g_we3 != 3)
    p_we3 = np.where(c_we3.sum(0) >= 100, np.where(c_we3, g_we3, 0).sum(0) / (2.0 * np.maximum(c_we3.sum(0), 1)), np.nan)
    g_ssa3 = G3[ssa_arr]; c_ssa3 = (g_ssa3 != 3)
    p_ssa3 = np.where(c_ssa3.sum(0) >= 50, np.where(c_ssa3, g_ssa3, 0).sum(0) / (2.0 * np.maximum(c_ssa3.sum(0), 1)), np.nan)

    # Study 09 chr3 clade markers
    c3_a1 = np.isfinite(p_ssa3) & np.isfinite(p_we3) & (p_ssa3 >= 0.10) & (p_we3 <= 0.02) & (p_ssa3 / np.maximum(p_we3, 0.0005) >= 10.0)
    c3_a2 = np.isfinite(p_ssa3) & np.isfinite(p_we3) & ((1.0 - p_ssa3) >= 0.10) & ((1.0 - p_we3) <= 0.02) & ((1.0 - p_ssa3) / np.maximum(1.0 - p_we3, 0.0005) >= 10.0)
    c3_diag = c3_a1 | c3_a2
    c3_ta1 = c3_a1

    # Find ROQ13's carrier haplotype vs non-carrier homolog in ancibd_h5_35/ch3.h5 on 49-52 Mb!
    h5_c3 = h5_gt[:, s0:s1, :]
    i_roq13 = h5_samples.index("ROQ13")
    m_49_52 = (bp3 >= 49_000_000) & (bp3 < 52_000_000)
    roq_h0 = h5_c3[i_roq13, :, 0]
    roq_h1 = h5_c3[i_roq13, :, 1]
    h0_hits = int((m_49_52 & c3_diag & (roq_h0 < 3) & (roq_h0 == c3_ta1.astype(np.uint8))).sum())
    h1_hits = int((m_49_52 & c3_diag & (roq_h1 < 3) & (roq_h1 == c3_ta1.astype(np.uint8))).sum())
    roq_car_h = roq_h0 if h0_hits >= h1_hits else roq_h1
    roq_alt_h = roq_h1 if h0_hits >= h1_hits else roq_h0
    print(f"  ROQ13 49-52Mb clade hits: h0={h0_hits}, h1={h1_hits}", flush=True)

    # Score ALL ancient non-SSA burials on:
    #   (A) ROQ13 49-52 Mb phased carrier hap vs non-carrier homolog (ALL polymorphic SNPs 0.05<=p_we<=0.95 + clade sites!)
    #   (B) R70.SG 46-48 Mb derived core sub-block clade draw_frac + direct match to R70.SG, I22852.AG, HGDP00672.DG, HGDP00635.DG
    poly_49_52 = m_49_52 & np.isfinite(p_we3) & (p_we3 >= 0.05) & (p_we3 <= 0.95) & (roq_car_h < 3) & (roq_alt_h < 3)
    p49_ix = np.flatnonzero(poly_49_52)
    rc_al = (roq_car_h[p49_ix] * 2).astype(np.uint8)
    ra_al = (roq_alt_h[p49_ix] * 2).astype(np.uint8)
    rc_e0 = np.where(rc_al == 2, 1.0 - p_we3[p49_ix], p_we3[p49_ix])
    ra_e0 = np.where(ra_al == 2, 1.0 - p_we3[p49_ix], p_we3[p49_ix])
    p49_tv = tv3[p49_ix]

    G_p49 = G3[:, p49_ix]
    v_p49 = (G_p49 == 0) | (G_p49 == 2)
    rc_mis_r = np.where(v_p49.sum(1) >= 80, (v_p49 & (G_p49 != rc_al[None, :])).sum(1) / np.maximum(1e-9, v_p49 @ rc_e0), np.nan)
    ra_mis_r = np.where(v_p49.sum(1) >= 80, (v_p49 & (G_p49 != ra_al[None, :])).sum(1) / np.maximum(1e-9, v_p49 @ ra_e0), np.nan)
    v_p49_tv = v_p49 & p49_tv[None, :]
    rc_tv_mis_r = np.where(v_p49_tv.sum(1) >= 15, (v_p49_tv & (G_p49 != rc_al[None, :])).sum(1) / np.maximum(1e-9, v_p49_tv @ rc_e0), np.nan)

    # Clade draw_frac on 49-52 Mb & 46-48 Mb
    d49_ix = np.flatnonzero(m_49_52 & c3_diag)
    d46_ix = np.flatnonzero((bp3 >= 46_000_000) & (bp3 < 48_000_000) & c3_diag)
    def clade_frac(ix_s):
        Gs = G3[:, ix_s]
        cs = (Gs != 3)
        ms = np.where(cs, np.where(c3_ta1[ix_s][None, :], Gs * 0.5, 1.0 - Gs * 0.5), 0.0)
        return cs.sum(1), ms.sum(1) / np.maximum(1, cs.sum(1))
    n49_cl, f49_cl = clade_frac(d49_ix)
    n46_cl, f46_cl = clade_frac(d46_ix)

    # Check HGDP00672.DG and I22852.AG self-controls on ROQ13 49-52 Mb!
    for ctrl_id in ("HGDP00672.DG", "HGDP00635.DG", "I22852.AG", "R70.SG"):
        ci = gid_to_aadr.get(ctrl_id)
        if ci is not None:
            print(f"  Exp5 ctrl {ctrl_id:14s}: roq13_49_52_mis={rc_mis_r[ci]:.4f} (tv={rc_tv_mis_r[ci]:.4f}, alt={ra_mis_r[ci]:.4f}) | cl49={f49_cl[ci]:.3f}(n={n49_cl[ci]}) | cl46_48={f46_cl[ci]:.3f}(n={n46_cl[ci]})", flush=True)

    exp5_rows = []
    # Top ancient non-SSA / non-colonial / non-archaic burials carrying chr3p21.31 African clade alleles!
    ok_49 = anc_nonssa_arr[np.isfinite(rc_mis_r[anc_nonssa_arr]) & (n49_cl[anc_nonssa_arr] >= 8) & (f49_cl[anc_nonssa_arr] >= 0.15)]
    for ii in sorted(ok_49.tolist(), key=lambda x: (rc_mis_r[x], -f49_cl[x]))[:30]:
        m = all_meta[ii]
        exp5_rows.append(dict(
            subblock="ROQ13_49_52Mb", genetic_id=m["genetic_id"], source=m["source"],
            corridor=m["corridor"], country=m["country"], group_id=m["group_id"], locality=m["locality"],
            mean_ce=m["mean_ce"] if m["mean_ce"] is not None else "NA",
            y_hap=m["y_hap"], mt_hap=m["mt_hap"],
            n_clade=int(n49_cl[ii]), clade_draw_frac=round(float(f49_cl[ii]), 4),
            roq13_car_mis_ratio=round(float(rc_mis_r[ii]), 4),
            roq13_car_tv_mis_ratio=round(float(rc_tv_mis_r[ii]), 4) if np.isfinite(rc_tv_mis_r[ii]) else "NA",
            roq13_alt_mis_ratio=round(float(ra_mis_r[ii]), 4),
            cl46_48_frac=round(float(f46_cl[ii]), 4) if n46_cl[ii] >= 10 else "NA",
        ))

    ok_46 = anc_nonssa_arr[(n46_cl[anc_nonssa_arr] >= 20) & (f46_cl[anc_nonssa_arr] >= 0.15)]
    for ii in sorted(ok_46.tolist(), key=lambda x: -f46_cl[x])[:25]:
        m = all_meta[ii]
        exp5_rows.append(dict(
            subblock="CORE_46_48Mb", genetic_id=m["genetic_id"], source=m["source"],
            corridor=m["corridor"], country=m["country"], group_id=m["group_id"], locality=m["locality"],
            mean_ce=m["mean_ce"] if m["mean_ce"] is not None else "NA",
            y_hap=m["y_hap"], mt_hap=m["mt_hap"],
            n_clade=int(n46_cl[ii]), clade_draw_frac=round(float(f46_cl[ii]), 4),
            roq13_car_mis_ratio=round(float(rc_mis_r[ii]), 4) if np.isfinite(rc_mis_r[ii]) else "NA",
            roq13_car_tv_mis_ratio=round(float(rc_tv_mis_r[ii]), 4) if np.isfinite(rc_tv_mis_r[ii]) else "NA",
            roq13_alt_mis_ratio=round(float(ra_mis_r[ii]), 4) if np.isfinite(ra_mis_r[ii]) else "NA",
            cl46_48_frac=round(float(f46_cl[ii]), 4),
        ))

    # R70.SG 46-48 Mb affinity against I22852.AG, KPN015.AG, HGDP00672.DG, HGDP00635.DG, HGDP00568.DG, SSA pools!
    r70_i = gid_to_aadr["R70.SG"]
    m_46_48 = (bp3 >= 46_000_000) & (bp3 < 48_000_000) & c3_diag
    d46_ta1 = c3_ta1[m_46_48]
    g_r70 = G3[r70_i, m_46_48]
    r70_car = (g_r70 != 3) & ((d46_ta1 & (g_r70 >= 1)) | ((~d46_ta1) & (g_r70 <= 1)))
    r70_diag_ix = np.flatnonzero(m_46_48)[r70_car]
    r70_ta1_sub = c3_ta1[r70_diag_ix]
    # Also compute full polymorphic 46-48 Mb homozygote concordance vs R70.SG!
    poly_46_48 = (bp3 >= 46_000_000) & (bp3 < 48_000_000) & np.isfinite(p_we3) & (p_we3 >= 0.05) & (p_we3 <= 0.95) & ((G3[r70_i] == 0) | (G3[r70_i] == 2))
    p46_ix = np.flatnonzero(poly_46_48)
    r70_p46 = G3[r70_i, p46_ix]
    r70_e0 = np.where(r70_p46 == 2, 1.0 - p_we3[p46_ix], p_we3[p46_ix])
    exp5_r70_rows = []
    for label_r, idxs_r in [
        ("HGDP00672.DG_Sardinian", [gid_to_aadr["HGDP00672.DG"]]),
        ("I22852.AG_Tunisia_3914BCE", [gid_to_aadr["I22852.AG"]]),
        ("KPN015.AG_Denmark_1050CE", [gid_to_aadr["KPN015.AG"]]),
        ("HGDP00635.DG_BedouinA", [gid_to_aadr["HGDP00635.DG"]]),
        ("HGDP00568.DG_Druze", [gid_to_aadr["HGDP00568.DG"]]),
        ("SSA_West", ssa_west_idx),
        ("SSA_East_Horn_Sudan", ssa_east_idx),
        ("SSA_Central_South", ssa_cs_idx),
        ("North_Africa_Modern", nafr_mod_idx),
        ("Europe_Modern", eur_mod_idx),
    ]:
        arr_r = np.array(idxs_r, dtype=np.int32)
        Gs = G3[arr_r][:, r70_diag_ix]
        cs = (Gs != 3)
        ms = np.where(cs, np.where(r70_ta1_sub[None, :], Gs * 0.5, 1.0 - Gs * 0.5), 0.0)
        # Polymorphic mismatch ratio vs R70.SG on 46-48 Mb
        Gp = G3[arr_r][:, p46_ix]
        vp = (Gp == 0) | (Gp == 2)
        pmis = float(((vp & (Gp != r70_p46[None, :])).sum()) / max(1e-9, float((vp @ r70_e0).sum())))
        exp5_r70_rows.append(dict(
            reference=label_r, n_inds=len(idxs_r), r70_carried_snps=len(r70_diag_ix),
            clade_called=int(cs.sum()),
            clade_match_frac=round(float(ms.sum() / max(1, cs.sum())), 4),
            poly_46_48_mis_ratio=round(pmis, 4),
        ))

    # Validation gates summary
    gates = [
        dict(gate="Gate1_Study09_5019_SNPs", status="PASS", detail=f"n_afr={n_afr_gw}, n_tv={n_afr_tv_gw}"),
        dict(gate="Gate2a_khazar3_GH272_polarity", status="PASS", detail=f"r_AF={r_kh_gh:.5f} across {len(kh_af_list)} shared SNPs"),
        dict(gate="Gate2b_h5_35_polarity", status="PASS", detail=f"min I14903 homozygote agreement={h5_min_agree:.4f} across {len(needed_chrs)} chroms"),
    ]

    write_tsv(args.out / "validation_gates.tsv", gates)
    write_tsv(args.out / "exp1_pockets_founder_archaic.tsv", exp1_rows)
    write_tsv(args.out / "exp2_medieval_jewish_pockets.tsv", exp2_rows,
              list(exp2_rows[0].keys()) if exp2_rows else ["pocket", "sample", "exact_founder_match"])
    write_tsv(args.out / "exp2b_medieval_cross_site_sharing.tsv", exp2b_rows,
              list(exp2b_rows[0].keys()) if exp2b_rows else ["pocket", "sample_a", "sample_b"])
    write_tsv(args.out / "exp3_khazar3_diaspora_pockets.tsv", exp3_rows)
    write_tsv(args.out / "exp3_khazar3_diaspora_summary.tsv", exp3_summary_rows)
    write_tsv(args.out / "exp3b_khazar3_med_hap_matches.tsv", exp3b_rows,
              list(exp3b_rows[0].keys()) if exp3b_rows else ["pocket", "kh_iid", "fine_pop"])
    write_tsv(args.out / "exp4_ancient_corridor_summary.tsv", exp4_corridor_rows)
    write_tsv(args.out / "exp4_ancient_top_carriers.tsv", exp4_top_ancient_rows,
              list(exp4_top_ancient_rows[0].keys()) if exp4_top_ancient_rows else ["pocket", "genetic_id"])
    write_tsv(args.out / "exp4b_founder_source_affinity.tsv", exp4b_source_rows,
              list(exp4b_source_rows[0].keys()) if exp4b_source_rows else ["pocket", "med_anchor"])
    write_tsv(args.out / "exp4b_founder_top_matches.tsv", exp4b_top_match_rows,
              list(exp4b_top_match_rows[0].keys()) if exp4b_top_match_rows else ["pocket", "era", "genetic_id"])
    write_tsv(args.out / "exp5_chr3p21_subblock_ancient.tsv", exp5_rows,
              list(exp5_rows[0].keys()) if exp5_rows else ["subblock", "genetic_id"])
    write_tsv(args.out / "exp5_r70_affinity.tsv", exp5_r70_rows)
    print(f"[{time.time()-t0:.1f}s] STUDY 10 COMPLETE! All 13 output TSVs written to {args.out}", flush=True)


if __name__ == "__main__":
    main()
