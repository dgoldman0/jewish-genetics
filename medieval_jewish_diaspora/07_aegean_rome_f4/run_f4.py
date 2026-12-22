#!/usr/bin/env python3
"""Track 3 (07_aegean_rome_f4): Pre-Slavic Aegean & Anatolian vs. Imperial/Late Antique Rome f4 benchmark.

Strictly public datasets only (AADR v66.p1 2M, Tàrrega PRJEB107193, GH_272, Behar/Tartu khazar3).
Pass all external cache locations via CLI flags or environment variables.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import os
import subprocess
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

TRANSVERSIONS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
UNAMBIG = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Unrelated Erfurt-ME core (matching tarrega_erfurt_kinship/04_medieval_jewish_strata)
ERFURT_ME_CORE_MASTERS = {
    "I13861", "I13862", "I13864", "I13865", "I13866", "I13867",
    "I13868", "I14736", "I14737", "I14739", "I14741", "I14903",
}
ERFURT_PAIRED_MASTERS = {"I14738", "I14740", "I14847"}


def sha256_file(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
    return size, h.hexdigest()


def parse_aadr_groups(anno_path: Path, ind_path: Path) -> tuple[list[str], dict[str, list[int]], list[dict], dict[int, dict]]:
    ind_ids = []
    ind_to_idx = {}
    with ind_path.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if p:
                ind_ids.append(p[0])
                ind_to_idx[p[0]] = idx

    base_rules = {
        "Han": lambda g, cnt, gid: g in ("Han.DG", "Han") and ".DG" in gid,
        "Papuan": lambda g, cnt, gid: g in ("Papuan.DG", "Papuan") and ".DG" in gid,
        "Mbuti": lambda g, cnt, gid: g in ("Mbuti.DG", "Mbuti") and ".DG" in gid,
        "Yoruba": lambda g, cnt, gid: g in ("Yoruba.DG", "Yoruba") and ".DG" in gid,
        "Russian_DG": lambda g, cnt, gid: g in ("Russian.DG", "Russian") and ".DG" in gid,
        "Spanish_DG": lambda g, cnt, gid: g in ("Spanish.DG", "Spanish") and ".DG" in gid,
        "Sardinian_DG": lambda g, cnt, gid: g in ("Sardinian.DG", "Sardinian") and ".DG" in gid,
        "Palestinian_DG": lambda g, cnt, gid: g in ("Palestinian.DG", "Palestinian") and ".DG" in gid,
        "Druze_DG": lambda g, cnt, gid: g in ("Druze.DG", "Druze") and ".DG" in gid,
        "Mozabite_DG": lambda g, cnt, gid: g in ("Mozabite.DG", "Mozabite") and ".DG" in gid,
        "Aegean_LBA_Mycenaean": lambda g, cnt, gid: g in ("Greece_Crete_LBA", "Greece_Achaea_LBA", "Greece_LBA"),
        "Aegean_Classical_Greek": lambda g, cnt, gid: g in (
            "Italy_Sicily_Himera_IA_b_Greek", "Spain_Classical_Greek",
            "Greece_Argolid_Eleutherna_IA", "Greece_Kastrouli_IA",
        ),
        "Anatolia_ImperialRoman": lambda g, cnt, gid: g in (
            "Turkey_ImperialRoman", "Turkey_ImperialRoman_Roman", "Turkey_LateAntiquity_ImperialRoman",
        ),
        "Anatolia_Byzantine_Early": lambda g, cnt, gid: g in (
            "Turkey_LateAntiquity_Byzantine", "Turkey_EarlyMedieval_Byzantine",
        ),
        "Anatolia_Byzantine_Med": lambda g, cnt, gid: g == "Turkey_Medieval_Byzantine",
        "Italy_IA_Etruscan": lambda g, cnt, gid: g in (
            "Italy_Lazio_IA_c_IA_d_Etruscan", "Italy_Tuscany_IA_a_IA_b_Etruscan",
        ),
        "Italy_IA_Etruscan_SG": lambda g, cnt, gid: g == "Italy_Lazio_IA_Etruscan" and (".SG" in gid or ".DG" in gid),
        "Italy_Imperial_Rome": lambda g, cnt, gid: g in (
            "Italy_Lazio_ImperialRoman_Roman", "Italy_Lazio_LateAntiquity_ImperialRoman_Roman",
        ),
        "Italy_Imperial_Rome_oLevant": lambda g, cnt, gid: g == "Italy_Lazio_ImperialRoman_Roman-oLevant",
        "Italy_LateAntiquity_Rome": lambda g, cnt, gid: g == "Italy_Lazio_LateAntiquity_Roman",
        "Italy_Medieval_Rome": lambda g, cnt, gid: g == "Italy_Lazio_Medieval_EarlyModern",
        "Italy_Imperial_Sicily": lambda g, cnt, gid: g == "Italy_Sicily_ImperialRoman_Sicilia",
        "Italy_Basilicata_LateAntiquity": lambda g, cnt, gid: g == "Italy_Basilicata_LateAntiquity_Roman",
        "Levant_IA_Phoenician": lambda g, cnt, gid: g in ("Israel_Phoenician", "Lebanon_IA3"),
        "Levant_Imperial_Roman": lambda g, cnt, gid: g in (
            "Lebanon_ImperialRoman", "Lebanon_LateAntiquity_ImperialRoman_Roman",
        ),
        "Levant_Medieval": lambda g, cnt, gid: g == "Lebanon_Medieval",
        "Tunisia_Punic_Core": lambda g, cnt, gid: g == "Tunisia_Punic",
        "Iberia_LateAntiq_Christian": lambda g, cnt, gid: g == "Spain_LateAntiquity_Christian",
        "Erfurt_ME": lambda g, cnt, gid: g == "Germany_Medieval_Jewish-lowEastEU",
        "Erfurt_EU": lambda g, cnt, gid: g == "Germany_Medieval_Jewish-highEastEU",
        "Norwich_1190": lambda g, cnt, gid: gid.startswith("SB6") and cnt == "United Kingdom",
    }

    best: dict[tuple[str, str], dict] = {}
    paired_erfurt: dict[str, list[dict]] = {"Erfurt_EU_3pair_AG": [], "Erfurt_EU_3pair_SG": []}

    with anno_path.open(encoding="utf-8-sig", errors="replace") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        cols = rdr.fieldnames
        c_gid = cols[0]
        c_mid = next(c for c in cols if c.strip() in ("Individual ID", "Master ID"))
        c_date = next(c for c in cols if "Date mean in BP" in c)
        c_full_date = next(c for c in cols if c.startswith("Full Date"))
        c_grp = next(c for c in cols if c.strip() == "Group ID")
        c_loc = next(c for c in cols if c.strip() == "Locality")
        c_cnt = next(c for c in cols if c.strip() == "Political Entity")
        c_lon = next(c for c in cols if c.strip() in ("Long.", "Longitude"))
        c_snps = next(c for c in cols if "1240k snpset" in c)
        c_assess = next(c for c in cols if c.strip() == "ASSESSMENT")
        c_warn = next(c for c in cols if c.startswith("ASSESSMENT WARNINGS"))

        for row in rdr:
            gid = row[c_gid].strip()
            if gid not in ind_to_idx or "pass" not in row[c_assess].lower():
                continue
            try:
                snps = int(float(row[c_snps]))
            except Exception:
                continue
            if snps < 100000:
                continue
            mid = row[c_mid].strip()
            grp = row[c_grp].strip()
            cnt = row[c_cnt].strip()
            loc = row[c_loc].strip()
            assay = "SG" if (".SG" in gid or ".DG" in gid) else "AG"
            try:
                year_ce = 1950.0 - float(row[c_date])
            except Exception:
                year_ce = 1950.0
            try:
                lon = float(row[c_lon])
            except Exception:
                lon = float("nan")
            rec = dict(
                genetic_id=gid, master_id=mid, orig_group=grp, country=cnt, locality=loc,
                lon=lon, year_ce=year_ce, full_date=row[c_full_date].strip(),
                assay=assay, snps_1240k=snps, ind_idx=ind_to_idx[gid],
                assessment=row[c_assess].strip(), warnings=row[c_warn].strip(),
            )
            # Capture paired Erfurt .AG vs .SG rows on identical Master IDs
            if mid in ERFURT_PAIRED_MASTERS and grp == "Germany_Medieval_Jewish-highEastEU":
                if gid.endswith(".AG"):
                    paired_erfurt["Erfurt_EU_3pair_AG"].append(rec)
                elif gid.endswith(".SG"):
                    paired_erfurt["Erfurt_EU_3pair_SG"].append(rec)

            for name, fn in base_rules.items():
                if fn(grp, cnt, gid):
                    key = (name, mid)
                    prev = best.get(key)
                    # For Erfurt_EU main group, prefer .AG capture so it isn't mixed with .SG
                    if name == "Erfurt_EU":
                        if assay != "AG":
                            continue
                    if prev is None or snps > prev["snps_1240k"]:
                        best[key] = rec

    grp_recs: dict[str, list[dict]] = collections.defaultdict(list)
    for (name, _mid), rec in sorted(best.items(), key=lambda kv: (kv[0][0], -kv[1]["snps_1240k"])):
        grp_recs[name].append(rec)

    # Derived subsets: family-pruned Erfurt_ME_core, assay splits, geographic Anatolia splits, pools
    grp_recs["Erfurt_ME_core"] = [r for r in grp_recs["Erfurt_ME"] if r["master_id"] in ERFURT_ME_CORE_MASTERS]
    grp_recs["Erfurt_EU_3pair_AG"] = sorted(paired_erfurt["Erfurt_EU_3pair_AG"], key=lambda r: r["master_id"])
    grp_recs["Erfurt_EU_3pair_SG"] = sorted(paired_erfurt["Erfurt_EU_3pair_SG"], key=lambda r: r["master_id"])

    for g in ("Italy_Imperial_Rome", "Italy_LateAntiquity_Rome", "Anatolia_ImperialRoman", "Anatolia_Byzantine_Early"):
        sg = [r for r in grp_recs[g] if r["assay"] == "SG"]
        ag = [r for r in grp_recs[g] if r["assay"] == "AG"]
        if len(sg) >= 3:
            grp_recs[f"{g}_SG"] = sg
        if len(ag) >= 3:
            grp_recs[f"{g}_AG"] = ag

    # Geographic partition of Roman & Byzantine Anatolia (lon < 30.5 vs lon >= 30.5, deduplicated by master_id)
    anat_all_by_mid = {}
    for g in ("Anatolia_ImperialRoman", "Anatolia_Byzantine_Early", "Anatolia_Byzantine_Med"):
        for r in grp_recs[g]:
            prev = anat_all_by_mid.get(r["master_id"])
            if prev is None or r["snps_1240k"] > prev["snps_1240k"]:
                anat_all_by_mid[r["master_id"]] = r
    west_anat = [r for r in anat_all_by_mid.values() if np.isfinite(r["lon"]) and r["lon"] < 30.5]
    ce_anat = [r for r in anat_all_by_mid.values() if np.isfinite(r["lon"]) and r["lon"] >= 30.5]
    grp_recs["Anatolia_West_Aegean_RomanByz"] = sorted(west_anat, key=lambda r: -r["snps_1240k"])
    grp_recs["Anatolia_CentralEast_RomanByz"] = sorted(ce_anat, key=lambda r: -r["snps_1240k"])
    grp_recs["Anatolia_West_Aegean_AG"] = [r for r in grp_recs["Anatolia_West_Aegean_RomanByz"] if r["assay"] == "AG"]
    grp_recs["Anatolia_CentralEast_AG"] = [r for r in grp_recs["Anatolia_CentralEast_RomanByz"] if r["assay"] == "AG"]
    grp_recs["Anatolia_CentralEast_SG"] = [r for r in grp_recs["Anatolia_CentralEast_RomanByz"] if r["assay"] == "SG"]

    # Also split Imperial/Late Antique Anatolia alone (excl. Medieval Byzantine) by geography
    imp_anat_by_mid = {}
    for g in ("Anatolia_ImperialRoman", "Anatolia_Byzantine_Early"):
        for r in grp_recs[g]:
            prev = imp_anat_by_mid.get(r["master_id"])
            if prev is None or r["snps_1240k"] > prev["snps_1240k"]:
                imp_anat_by_mid[r["master_id"]] = r
    grp_recs["Anatolia_ImpEarlyByz_West"] = [r for r in imp_anat_by_mid.values() if np.isfinite(r["lon"]) and r["lon"] < 30.5]
    grp_recs["Anatolia_ImpEarlyByz_CentEast"] = [r for r in imp_anat_by_mid.values() if np.isfinite(r["lon"]) and r["lon"] >= 30.5]

    # Pre-registered LOO-triggered sensitivity splits: exclude Pontic Black Sea Cedit (Samsun: I4529, I4531)
    CEDIT_MASTERS = {"I4529", "I4531"}
    grp_recs["Anatolia_ImperialRoman_noCedit"] = [r for r in grp_recs["Anatolia_ImperialRoman"] if r["master_id"] not in CEDIT_MASTERS]
    grp_recs["Anatolia_ImperialRoman_SG_noCedit"] = [r for r in grp_recs["Anatolia_ImperialRoman_SG"] if r["master_id"] not in CEDIT_MASTERS]
    grp_recs["Anatolia_CentralEast_noCedit"] = [r for r in grp_recs["Anatolia_CentralEast_RomanByz"] if r["master_id"] not in CEDIT_MASTERS]
    grp_recs["Anatolia_ImpEarlyByz_CentEast_noCedit"] = [r for r in grp_recs["Anatolia_ImpEarlyByz_CentEast"] if r["master_id"] not in CEDIT_MASTERS]
    # Southeast Anatolia / Upper Mesopotamia strictly (lon >= 37.0E: Dara, Kilis, Gaziantep, Sanliurfa, Midyat)
    grp_recs["Anatolia_SE_Mesopotamia"] = [r for r in grp_recs["Anatolia_CentralEast_RomanByz"] if np.isfinite(r["lon"]) and r["lon"] >= 37.0]
    grp_recs["Anatolia_Central_Plateau_noCedit"] = [
        r for r in grp_recs["Anatolia_CentralEast_RomanByz"]
        if np.isfinite(r["lon"]) and 30.5 <= r["lon"] < 37.0 and r["master_id"] not in CEDIT_MASTERS
    ]

    # Pre-Slavic Aegean + Roman/Early Byzantine Anatolia pool
    pool_mid = {}
    for g in ("Aegean_Classical_Greek", "Anatolia_ImperialRoman", "Anatolia_Byzantine_Early"):
        for r in grp_recs[g]:
            if r["master_id"] not in pool_mid:
                pool_mid[r["master_id"]] = r
    grp_recs["PreSlavic_Aegean_Anatolia_Pool"] = list(pool_mid.values())
    grp_recs["PreSlavic_Pool_noCedit"] = [r for r in grp_recs["PreSlavic_Aegean_Anatolia_Pool"] if r["master_id"] not in CEDIT_MASTERS]

    grp_indices = {g: [r["ind_idx"] for r in recs] for g, recs in grp_recs.items()}
    roster_rows = []
    idx_meta = {}
    for g in sorted(grp_recs):
        for r in grp_recs[g]:
            idx_meta[r["ind_idx"]] = r
            roster_rows.append(dict(
                group=g, genetic_id=r["genetic_id"], master_id=r["master_id"],
                orig_group=r["orig_group"], country=r["country"], locality=r["locality"],
                lon=f"{r['lon']:.3f}" if np.isfinite(r["lon"]) else "NA",
                year_ce=f"{r['year_ce']:.0f}", assay=r["assay"], snps_1240k=r["snps_1240k"],
                assessment=r["assessment"],
            ))
    return ind_ids, grp_indices, roster_rows, idx_meta


def load_2m_snps_and_stream_geno(
    snp_path: Path, geno_zst_path: Path, tier1_path: Path,
    n_ind_total: int, sel_ind_indices: list[int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Stream AADR v66.p1 2M packed eigenstrat .geno.zst on exact tier1_full 1,145,078 autosomal SNPs."""
    t0 = time.time()
    # Extract strictly public SNP grid metadata from tier1_full.npz
    t1 = np.load(tier1_path, allow_pickle=True)
    t1_ix = t1["ix"].astype(np.int64)
    t1_chr = t1["chrom"].astype(np.int8)
    t1_bp = t1["bp37"].astype(np.int32)
    t1_cm = t1["cm"].astype(np.float32)
    t1_tv = t1["is_tv"].astype(bool)
    af_eur = t1["af_eur"].astype(np.float32)
    del t1

    # Read 2M .snp file to get exact reference/alt alleles and verify alignment to tier1_full
    a1_all = []
    a2_all = []
    chr_all = []
    bp_all = []
    with snp_path.open() as f:
        for line in f:
            p = line.split()
            chr_all.append(int(p[1]))
            bp_all.append(int(p[3]))
            a1_all.append(p[4])
            a2_all.append(p[5])
    n_snp_2m = len(chr_all)
    chr_arr = np.array(chr_all, dtype=np.int8)[t1_ix]
    bp_arr = np.array(bp_all, dtype=np.int32)[t1_ix]
    assert np.array_equal(chr_arr, t1_chr), "Chromosome mismatch between 2M.snp and tier1_full!"
    assert np.array_equal(bp_arr, t1_bp), "BP mismatch between 2M.snp and tier1_full!"
    a1 = np.array(a1_all, dtype="<U1")[t1_ix]
    a2 = np.array(a2_all, dtype="<U1")[t1_ix]
    is_gc_at = np.array([((x, y) in {("G", "C"), ("C", "G"), ("A", "T"), ("T", "A")}) for x, y in zip(a1, a2)], dtype=bool)
    assert np.all(~is_gc_at), "Expected unambiguous SNPs only on tier1 grid (no G/C or A/T)!"

    # Stream transposed packed EIGENSTRAT TGENO 2M.geno.zst (individual-major)
    n_sel = len(sel_ind_indices)
    sel_map = {idx: pos for pos, idx in enumerate(sel_ind_indices)}
    geno = np.full((n_sel, len(t1_ix)), 3, dtype=np.uint8)
    proc = subprocess.Popen(
        ["zstd", "-dc", str(geno_zst_path)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22,
    )
    hdr_bytes = proc.stdout.read(48)
    toks = hdr_bytes.split(b"\x00")[0].decode("ascii", errors="ignore").split()
    assert toks[0] == "TGENO", f"Unexpected packed header: {toks}"
    n_ind_hdr, n_snp_hdr = int(toks[1]), int(toks[2])
    assert n_ind_hdr == n_ind_total and n_snp_hdr == n_snp_2m, f"Header mismatch: {toks}"
    rlen_2m = (n_snp_hdr + 3) // 4

    unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen_2m)
        assert len(buf) == rlen_2m, f"Truncated read at individual {i}"
        pos = sel_map.get(i)
        if pos is not None:
            b = np.frombuffer(buf, dtype=np.uint8)
            unpack_buf[0::4] = (b >> 6) & 3
            unpack_buf[1::4] = (b >> 4) & 3
            unpack_buf[2::4] = (b >> 2) & 3
            unpack_buf[3::4] = b & 3
            geno[pos] = unpack_buf[t1_ix]
            n_kept += 1
    proc.stdout.close()
    rc = proc.wait()
    assert rc == 0 and n_kept == n_sel, f"zstd rc={rc}, kept={n_kept}/{n_sel}"
    print(f"Streamed {n_sel} AADR 2M individuals across {len(t1_ix):,} SNPs in {time.time()-t0:.1f}s")
    return geno, t1_chr, t1_bp, t1_cm, t1_tv, a1, a2, af_eur


def group_freq_from_geno(geno_mat: np.ndarray, rows: list[int]) -> np.ndarray:
    sub = geno_mat[rows]
    valid = sub != 3
    cnt = valid.sum(axis=0).astype(np.float32) * 2.0
    val = np.where(valid, sub, 0).sum(axis=0).astype(np.float32)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(cnt > 0, val / cnt, np.nan)


def load_behar_khazar3(
    bed_prefix: Path, samples_tsv: Path,
    t1_chr: np.ndarray, t1_bp: np.ndarray, t1_a1: np.ndarray, t1_a2: np.ndarray,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Load public Behar/Tartu PLINK panel aligned strictly onto the AADR 2M 1,145,078 SNP grid."""
    t0 = time.time()
    bim_path = Path(str(bed_prefix) + ".bim")
    fam_path = Path(str(bed_prefix) + ".fam")
    bed_path = Path(str(bed_prefix) + ".bed")

    # Map (chr, bp) -> t1 index
    pos_map = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(t1_chr, t1_bp))}
    bim_src = []
    t1_dst = []
    flip_flag = []
    n_bim = 0
    with bim_path.open() as f:
        for i, line in enumerate(f):
            n_bim += 1
            c_s, _rs, _cm, bp_s, b1, b2 = line.split()
            idx = pos_map.get((int(c_s), int(bp_s)))
            if idx is None:
                continue
            r1, r2 = str(t1_a1[idx]), str(t1_a2[idx])
            if (b1, b2) not in UNAMBIG:
                continue
            if b1 == r1 and b2 == r2:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(False)
            elif b1 == r2 and b2 == r1:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(True)
            elif COMP.get(b1) == r1 and COMP.get(b2) == r2:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(False)
            elif COMP.get(b1) == r2 and COMP.get(b2) == r1:
                bim_src.append(i); t1_dst.append(idx); flip_flag.append(True)

    bim_src_arr = np.array(bim_src, dtype=np.int64)
    t1_dst_arr = np.array(t1_dst, dtype=np.int64)
    flip_arr = np.array(flip_flag, dtype=bool)

    fam_iids = [line.split()[1] for line in fam_path.open() if line.strip()]
    iid_to_fam = {iid: i for i, iid in enumerate(fam_iids)}
    n_fam = len(fam_iids)

    target_pops = {
        "Behar_Ashkenazi": lambda fp, bg: fp == "Ashkenazy_Jews",
        "Behar_FranceJewF": lambda fp, bg: fp == "FranceJewF",
        "Behar_ItalyJew": lambda fp, bg: fp == "ItalyJew",
        "Behar_Sephardic": lambda fp, bg: fp == "Sephardic_Jews",
        "Behar_MoroccoJew": lambda fp, bg: fp == "Morocco_Jews",
        "Behar_MaghrebJew_Other": lambda fp, bg: fp in ("AlgeriaJew", "TunisiaJew", "LibyaJew"),
        "Behar_IraqJew": lambda fp, bg: fp == "Iraq_Jews",
        "Behar_KurdJew": lambda fp, bg: fp == "KurdJew",
        "Behar_YemenJew": lambda fp, bg: fp == "Yemen_Jews",
        "Behar_Greek_Centr": lambda fp, bg: fp == "GreeceCentr",
        "Behar_Greek_Thessaly": lambda fp, bg: fp == "GreeceThessaly",
        "Behar_Greek_All": lambda fp, bg: fp in ("GreeceCentr", "GreeceThessaly"),
        "Behar_Sicily": lambda fp, bg: fp == "Sicily",
        "Behar_ItalyAbruzzo": lambda fp, bg: fp == "ItalyAbruzzo",
        "Behar_Tuscan": lambda fp, bg: fp == "Tuscan",
        "Behar_Cypriot": lambda fp, bg: fp == "Cypriots",
        "Behar_Lebanese": lambda fp, bg: fp == "Lebanese",
        "Behar_Turks": lambda fp, bg: fp == "Turks",
        "Behar_Spaniards": lambda fp, bg: fp == "Spaniards",
        "Behar_Sardinian": lambda fp, bg: fp == "Sardinian",
        "Behar_Han": lambda fp, bg: fp == "Han",
        "Behar_Palestinian": lambda fp, bg: fp == "Palestinian",
    }
    pop_inds: dict[str, list[int]] = collections.defaultdict(list)
    with samples_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            oid = r["orig_id"].strip()
            if oid not in iid_to_fam:
                continue
            fp, bg = r["fine_pop"].strip(), r["broad_group"].strip()
            for pname, fn in target_pops.items():
                if fn(fp, bg):
                    pop_inds[pname].append(iid_to_fam[oid])

    # Decode PLINK BED for matched SNPs and selected samples
    bytes_per_snp = (n_fam + 3) // 4
    bed = np.memmap(bed_path, dtype=np.uint8, mode="r")
    assert bed[0] == 0x6C and bed[1] == 0x1B and bed[2] == 0x01
    mat = bed[3:].reshape(n_bim, bytes_per_snp)

    # PLINK 2-bit: 0 -> 2 (hom A1), 1 -> missing, 2 -> 1 (het), 3 -> 0 (hom A2)
    LUT_VAL = np.array([2.0, 0.0, 1.0, 0.0], dtype=np.float32)
    LUT_CNT = np.array([2.0, 0.0, 2.0, 2.0], dtype=np.float32)

    sel_fam = sorted({i for lst in pop_inds.values() for i in lst})
    fam_pos = {i: p for p, i in enumerate(sel_fam)}
    b_idx = np.array([i // 4 for i in sel_fam], dtype=np.int64)
    b_shf = np.array([(i % 4) * 2 for i in sel_fam], dtype=np.uint8)

    sub_bytes = mat[bim_src_arr][:, b_idx]
    codes = (sub_bytes >> b_shf[None, :]) & 3
    vals = LUT_VAL[codes]
    cnts = LUT_CNT[codes]

    n_t1 = len(t1_chr)
    behar_freqs: dict[str, np.ndarray] = {}
    for pname, inds in sorted(pop_inds.items()):
        cols = np.array([fam_pos[i] for i in inds], dtype=np.int32)
        num = vals[:, cols].sum(axis=1)
        den = cnts[:, cols].sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where(den > 0, num / den, np.nan)
        p = np.where(flip_arr, 1.0 - p, p)
        full = np.full(n_t1, np.nan, dtype=np.float32)
        full[t1_dst_arr] = p
        behar_freqs[pname] = full

    print(f"Loaded Behar/Tartu public panel: {len(t1_dst_arr):,} matched SNPs, {len(behar_freqs)} groups in {time.time()-t0:.1f}s")
    return t1_dst_arr, behar_freqs


def block_jackknife_f4(
    pW: np.ndarray, pX: np.ndarray, pY: np.ndarray, pZ: np.ndarray,
    block_ids: np.ndarray, mask: np.ndarray | None = None, min_snps: int = 2000,
) -> tuple[float, float, float, int, int]:
    valid = np.isfinite(pW) & np.isfinite(pX) & np.isfinite(pY) & np.isfinite(pZ)
    if mask is not None:
        valid &= mask
    n = int(valid.sum())
    if n < min_snps:
        return float("nan"), float("nan"), float("nan"), n, 0
    vals = (pW[valid].astype(np.float64) - pX[valid].astype(np.float64)) * (
        pY[valid].astype(np.float64) - pZ[valid].astype(np.float64)
    )
    blks = block_ids[valid]
    u_blks, inv = np.unique(blks, return_inverse=True)
    B = len(u_blks)
    if B < 20:
        return float("nan"), float("nan"), float("nan"), n, B
    m_b = np.bincount(inv).astype(np.float64)
    s_b = np.bincount(inv, weights=vals)
    S = float(s_b.sum())
    M = float(m_b.sum())
    est = S / M
    theta_minus = (S - s_b) / (M - m_b)
    # Busing et al. (1999) weighted delete-1-block jackknife variance
    h_b = M / m_b
    pseudo = h_b * est - (h_b - 1.0) * theta_minus
    theta_j = B * est - np.sum((1.0 - m_b / M) * theta_minus)
    var = float(np.sum((pseudo - theta_j) ** 2 / (h_b - 1.0)) / B)
    se = float(np.sqrt(max(var, 1e-30)))
    z = est / se
    return est, se, z, n, B


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True, help="Directory with 2M.geno.zst, .snp, .ind, .anno")
    ap.add_argument("--cache-dir", type=Path, required=True, help="Directory with tier1_full.npz, tier2_matched.npz, roquetes_11_called.npz")
    ap.add_argument("--behar-prefix", type=Path, required=True, help="PLINK bed/bim/fam prefix for public Behar/Tartu panel")
    ap.add_argument("--behar-samples", type=Path, required=True, help="TSV sample metadata for public Behar/Tartu panel")
    args = ap.parse_args()

    t_start = time.time()
    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    anno_path = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"
    geno_path = args.aadr_dir / "2M.geno.zst"
    tier1_path = args.cache_dir / "tier1_full.npz"
    tier2_path = args.cache_dir / "tier2_matched.npz"
    roq_path = args.cache_dir / "roquetes_11_called.npz"

    ind_ids, grp_indices, roster_rows, idx_meta = parse_aadr_groups(anno_path, ind_path)
    sel_inds = sorted({idx for lst in grp_indices.values() for idx in lst})
    ind_to_local = {idx: pos for pos, idx in enumerate(sel_inds)}

    # Write ancient/modern AADR roster
    with (OUT / "roster.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["group", "genetic_id", "master_id", "orig_group", "country", "locality",
                        "lon", "year_ce", "assay", "snps_1240k", "assessment"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(roster_rows)

    geno, chrom, bp37, cm, is_tv, a1, a2, af_eur = load_2m_snps_and_stream_geno(
        snp_path, geno_path, tier1_path, len(ind_ids), sel_inds,
    )
    # 5 cM chromosome-specific block IDs
    block_ids = chrom.astype(np.int64) * 10000 + np.floor(cm / 5.0).astype(np.int64)

    freqs: dict[str, np.ndarray] = {}
    group_n: dict[str, int] = {}
    for g, idxs in grp_indices.items():
        local_rows = [ind_to_local[i] for i in idxs]
        freqs[g] = group_freq_from_geno(geno, local_rows)
        group_n[g] = len(idxs)

    # Load strictly public Tàrrega 1348 CE calls (merged, Twist capture, shotgun WGS)
    rq = np.load(roq_path, allow_pickle=True)
    rq_names = [str(x) for x in rq["individuals"]]
    rq_idx = {name: i for i, name in enumerate(rq_names)}
    for label, members in [
        ("Tarrega_West", ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]),
        ("Tarrega_West_noROQ7", ["ROQ1", "ROQ4", "ROQ5"]),
        ("Tarrega_Iberian", ["ROQ2", "ROQ3", "ROQ13"]),
        ("Tarrega_Iberian_pruned", ["ROQ2", "ROQ3"]),
    ]:
        rows = [rq_idx[m] for m in members]
        freqs[label] = group_freq_from_geno(rq["merged_geno"], rows)
        freqs[f"{label}_CAP"] = group_freq_from_geno(rq["cap_geno"], rows)
        freqs[f"{label}_WGS"] = group_freq_from_geno(rq["wgs_geno"], rows)
        group_n[label] = group_n[f"{label}_CAP"] = group_n[f"{label}_WGS"] = len(members)
    del rq

    # Load strictly public GH_272 Ashkenazi panel ONLY (never read any private array)
    t2 = np.load(tier2_path, allow_pickle=True)
    t2_idx = t2["t1_idx"].astype(np.int64)
    gh_mat = t2["gh_geno"]  # (272, 232939), values 0,1,2, 3=missing
    del t2
    gh_valid = gh_mat != 3
    gh_cnt = gh_valid.sum(axis=0).astype(np.float32) * 2.0
    gh_val = np.where(gh_valid, gh_mat, 0).sum(axis=0).astype(np.float32)
    gh_full = np.full(len(chrom), np.nan, dtype=np.float32)
    with np.errstate(divide="ignore", invalid="ignore"):
        gh_full[t2_idx] = np.where(gh_cnt > 0, gh_val / gh_cnt, np.nan)
    freqs["GH_272"] = gh_full
    group_n["GH_272"] = int(gh_mat.shape[0])

    # Load strictly public Behar/Tartu panel
    behar_dst, behar_freqs = load_behar_khazar3(args.behar_prefix, args.behar_samples, chrom, bp37, a1, a2)
    for k, v in behar_freqs.items():
        freqs[k] = v

    # Mandatory pre-scoring allele-orientation QC checks
    qc_rows = []
    qc_checks = [
        ("AADR_Sardinian_vs_af_eur", freqs["Sardinian_DG"], af_eur, 0.96),
        ("GH_272_vs_af_eur", freqs["GH_272"], af_eur, 0.96),
        ("Behar_Ashkenazi_vs_GH_272", freqs["Behar_Ashkenazi"], freqs["GH_272"], 0.97),
        ("Behar_Sardinian_vs_AADR_Sardinian", freqs["Behar_Sardinian"], freqs["Sardinian_DG"], 0.98),
        ("Behar_Han_vs_AADR_Han", freqs["Behar_Han"], freqs["Han"], 0.98),
        ("Behar_Palestinian_vs_AADR_Palestinian", freqs["Behar_Palestinian"], freqs["Palestinian_DG"], 0.98),
        ("GH_272_vs_Erfurt_ME_pseudohaploid", freqs["GH_272"], freqs["Erfurt_ME"], 0.78),
        ("Tarrega_West_vs_Erfurt_ME_pseudohaploid", freqs["Tarrega_West"], freqs["Erfurt_ME"], 0.55),
    ]
    for name, a_arr, b_arr, min_r in qc_checks:
        ok = np.isfinite(a_arr) & np.isfinite(b_arr)
        r = float(np.corrcoef(a_arr[ok], b_arr[ok])[0, 1])
        mad = float(np.mean(np.abs(a_arr[ok] - b_arr[ok])))
        qc_rows.append(dict(check=name, n_snps=int(ok.sum()), pearson_r=f"{r:.6f}", mean_abs_diff=f"{mad:.5f}"))
        print(f"QC {name:42s}: n={int(ok.sum()):7d}  r={r:.5f}  mad={mad:.4f}")
        assert r > min_r, f"Allele orientation check failed for {name}: r={r} <= {min_r}"
    with (OUT / "allele_qc.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["check", "n_snps", "pearson_r", "mean_abs_diff"], delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    # 1. Core f4 comparisons: Pre-Slavic Aegean & Anatolian vs Imperial/Late Antique Italy
    targets_ancient = [
        "Erfurt_ME", "Erfurt_ME_core", "Erfurt_EU",
        "Erfurt_EU_3pair_AG", "Erfurt_EU_3pair_SG",
        "Tarrega_West", "Tarrega_West_CAP", "Tarrega_West_WGS",
        "Tarrega_Iberian", "Tarrega_Iberian_pruned", "Tarrega_Iberian_CAP", "Tarrega_Iberian_WGS",
        "Norwich_1190",
    ]
    targets_modern = [
        "GH_272", "Behar_Ashkenazi", "Behar_FranceJewF", "Behar_ItalyJew",
        "Behar_Sephardic", "Behar_MoroccoJew", "Behar_MaghrebJew_Other",
        "Behar_IraqJew", "Behar_KurdJew", "Behar_YemenJew",
        "Behar_Sicily", "Behar_ItalyAbruzzo", "Behar_Greek_All", "Behar_Cypriot", "Behar_Lebanese",
    ]
    ref_pairs = [
        # Pooled Imperial Rome vs Anatolian & Aegean groups
        ("Anatolia_ImperialRoman", "Italy_Imperial_Rome", "primary_pooled"),
        ("Anatolia_Byzantine_Early", "Italy_Imperial_Rome", "primary_pooled"),
        ("Anatolia_Byzantine_Med", "Italy_Imperial_Rome", "primary_pooled"),
        ("PreSlavic_Aegean_Anatolia_Pool", "Italy_Imperial_Rome", "primary_pooled"),
        ("Aegean_Classical_Greek", "Italy_Imperial_Rome", "boundary_aegean"),
        ("Aegean_LBA_Mycenaean", "Italy_Imperial_Rome", "boundary_aegean"),
        # Late Antique & Medieval Rome vs Imperial Anatolia & Pool
        ("Anatolia_ImperialRoman", "Italy_LateAntiquity_Rome", "temporal_italy"),
        ("PreSlavic_Aegean_Anatolia_Pool", "Italy_LateAntiquity_Rome", "temporal_italy"),
        ("Aegean_Classical_Greek", "Italy_LateAntiquity_Rome", "temporal_italy"),
        ("Anatolia_ImperialRoman", "Italy_Medieval_Rome", "temporal_italy"),
        ("Anatolia_ImperialRoman", "Italy_Imperial_Rome_oLevant", "temporal_italy"),
        # Geographic Anatolia partition (Western Aegean/Marmara <30.5E vs Central/Eastern >=30.5E)
        ("Anatolia_CentralEast_RomanByz", "Italy_Imperial_Rome", "geo_anatolia"),
        ("Anatolia_West_Aegean_RomanByz", "Italy_Imperial_Rome", "geo_anatolia"),
        ("Anatolia_CentralEast_RomanByz", "Anatolia_West_Aegean_RomanByz", "geo_anatolia"),
        ("Anatolia_ImpEarlyByz_CentEast", "Italy_Imperial_Rome", "geo_anatolia"),
        ("Anatolia_ImpEarlyByz_West", "Italy_Imperial_Rome", "geo_anatolia"),
        ("Anatolia_ImpEarlyByz_CentEast", "Anatolia_ImpEarlyByz_West", "geo_anatolia"),
        # Cedit (Samsun) outlier-excluded & SE Mesopotamia sensitivity splits
        ("Anatolia_ImperialRoman_noCedit", "Italy_Imperial_Rome", "cedit_sensitivity"),
        ("Anatolia_ImperialRoman_SG_noCedit", "Italy_Imperial_Rome_SG", "cedit_sensitivity"),
        ("Anatolia_CentralEast_noCedit", "Italy_Imperial_Rome", "cedit_sensitivity"),
        ("Anatolia_CentralEast_noCedit", "Anatolia_West_Aegean_RomanByz", "cedit_sensitivity"),
        ("Anatolia_ImpEarlyByz_CentEast_noCedit", "Italy_Imperial_Rome", "cedit_sensitivity"),
        ("PreSlavic_Pool_noCedit", "Italy_Imperial_Rome", "cedit_sensitivity"),
        ("Anatolia_SE_Mesopotamia", "Italy_Imperial_Rome", "cedit_sensitivity"),
        ("Anatolia_SE_Mesopotamia", "Anatolia_West_Aegean_RomanByz", "cedit_sensitivity"),
        ("Anatolia_Central_Plateau_noCedit", "Italy_Imperial_Rome", "cedit_sensitivity"),
        # Strict assay-matched contrasts (SG vs SG and AG vs AG)
        ("Anatolia_ImperialRoman_SG", "Italy_Imperial_Rome_SG", "assay_matched_SG"),
        ("Anatolia_Byzantine_Early_SG", "Italy_Imperial_Rome_SG", "assay_matched_SG"),
        ("Anatolia_CentralEast_SG", "Italy_Imperial_Rome_SG", "assay_matched_SG"),
        ("Anatolia_ImperialRoman_SG", "Italy_LateAntiquity_Rome_SG", "assay_matched_SG"),
        ("Anatolia_ImperialRoman_AG", "Italy_Imperial_Sicily", "assay_matched_AG"),
        ("Anatolia_ImperialRoman_AG", "Italy_Basilicata_LateAntiquity", "assay_matched_AG"),
        ("Anatolia_CentralEast_AG", "Italy_Imperial_Sicily", "assay_matched_AG"),
        ("Anatolia_CentralEast_AG", "Italy_Basilicata_LateAntiquity", "assay_matched_AG"),
        ("Anatolia_West_Aegean_AG", "Italy_Imperial_Sicily", "assay_matched_AG"),
        ("Anatolia_West_Aegean_AG", "Italy_Basilicata_LateAntiquity", "assay_matched_AG"),
        ("Anatolia_CentralEast_AG", "Anatolia_West_Aegean_AG", "assay_matched_AG"),
        ("Anatolia_ImperialRoman_AG", "Aegean_Classical_Greek", "assay_matched_AG"),
        # Mediterranean anchors
        ("Italy_IA_Etruscan", "Italy_Imperial_Rome", "anchor"),
        ("Levant_Imperial_Roman", "Italy_Imperial_Rome", "anchor"),
        ("Tunisia_Punic_Core", "Italy_Imperial_Rome", "anchor"),
    ]

    core_rows = []
    for outgroup in ("Han", "Papuan", "Mbuti"):
        # For Papuan and Mbuti, run the core set of targets/pairs; for Han run all
        for target in targets_ancient + targets_modern:
            if outgroup != "Han" and target not in (
                "Erfurt_ME", "Erfurt_ME_core", "Erfurt_EU", "Tarrega_West", "Tarrega_Iberian",
                "Norwich_1190", "GH_272", "Behar_Ashkenazi", "Behar_ItalyJew", "Behar_Sephardic", "Behar_MoroccoJew",
            ):
                continue
            for ref_y, ref_z, category in ref_pairs:
                if outgroup != "Han" and category not in ("primary_pooled", "boundary_aegean", "geo_anatolia", "cedit_sensitivity", "assay_matched_SG", "assay_matched_AG"):
                    continue
                if ref_y not in freqs or ref_z not in freqs:
                    continue
                est_a, se_a, z_a, n_a, b_a = block_jackknife_f4(
                    freqs[outgroup], freqs[target], freqs[ref_y], freqs[ref_z], block_ids, None, min_snps=5000,
                )
                est_t, se_t, z_t, n_t, b_t = block_jackknife_f4(
                    freqs[outgroup], freqs[target], freqs[ref_y], freqs[ref_z], block_ids, is_tv, min_snps=1000,
                )
                core_rows.append(dict(
                    outgroup=outgroup, target=target, ref_y=ref_y, ref_z=ref_z, category=category,
                    f4_all=f"{est_a:.6f}" if np.isfinite(est_a) else "NA",
                    se_all=f"{se_a:.6f}" if np.isfinite(se_a) else "NA",
                    z_all=f"{z_a:.3f}" if np.isfinite(z_a) else "NA",
                    n_all=n_a, blocks_all=b_a,
                    f4_tv=f"{est_t:.6f}" if np.isfinite(est_t) else "NA",
                    se_tv=f"{se_t:.6f}" if np.isfinite(se_t) else "NA",
                    z_tv=f"{z_t:.3f}" if np.isfinite(z_t) else "NA",
                    n_tv=n_t, blocks_tv=b_t,
                ))

    with (OUT / "f4_core.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["outgroup", "target", "ref_y", "ref_z", "category",
                        "f4_all", "se_all", "z_all", "n_all", "blocks_all",
                        "f4_tv", "se_tv", "z_tv", "n_tv", "blocks_tv"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(core_rows)

    # 2. Explicit Controls: Slavic shift in modern Greece, Mbuti-vs-Han outgroup shift, paired CAP-vs-SG assay bias
    ctrl_rows = []
    control_specs = [
        # Slavic shift in modern Greeks vs pre-Slavic Aegean/Anatolia
        ("slavic_control", "Han", "Russian_DG", "Aegean_Classical_Greek", "Behar_Greek_All"),
        ("slavic_control", "Han", "Russian_DG", "PreSlavic_Aegean_Anatolia_Pool", "Behar_Greek_All"),
        ("slavic_control", "Han", "Russian_DG", "Anatolia_West_Aegean_RomanByz", "Behar_Greek_All"),
        ("slavic_control", "Han", "Russian_DG", "Aegean_Classical_Greek", "Behar_Greek_Thessaly"),
        ("slavic_control", "Han", "Russian_DG", "Aegean_Classical_Greek", "Behar_Greek_Centr"),
        ("slavic_control", "Han", "Russian_DG", "Italy_Imperial_Rome", "Behar_Sicily"),
        # Outgroup attraction check: Mbuti vs Han/Papuan on African/Levantine pairs
        ("outgroup_attraction", "Mbuti", "Mozabite_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Han", "Mozabite_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Papuan", "Mozabite_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Mbuti", "Palestinian_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Han", "Palestinian_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Papuan", "Palestinian_DG", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Mbuti", "Erfurt_ME", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Yoruba", "Erfurt_ME", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Han", "Erfurt_ME", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        ("outgroup_attraction", "Papuan", "Erfurt_ME", "Anatolia_ImperialRoman", "Italy_Imperial_Rome"),
        # Direct capture-vs-shotgun assay test on identical individuals
        ("assay_pair_test", "Han", "Italy_Imperial_Rome_SG", "Erfurt_EU_3pair_AG", "Erfurt_EU_3pair_SG"),
        ("assay_pair_test", "Han", "Anatolia_ImperialRoman_AG", "Erfurt_EU_3pair_AG", "Erfurt_EU_3pair_SG"),
        ("assay_pair_test", "Han", "Anatolia_West_Aegean_AG", "Erfurt_EU_3pair_AG", "Erfurt_EU_3pair_SG"),
        ("assay_pair_test", "Han", "Italy_Imperial_Rome_SG", "Tarrega_West_CAP", "Tarrega_West_WGS"),
        ("assay_pair_test", "Han", "Anatolia_ImperialRoman_AG", "Tarrega_West_CAP", "Tarrega_West_WGS"),
        ("assay_pair_test", "Han", "Italy_Imperial_Rome_SG", "Tarrega_Iberian_CAP", "Tarrega_Iberian_WGS"),
        ("assay_pair_test", "Han", "Anatolia_ImperialRoman_AG", "Tarrega_Iberian_CAP", "Tarrega_Iberian_WGS"),
        # Reference-side assay test: Etruscan AG vs Etruscan SG
        ("assay_ref_test", "Han", "Erfurt_ME", "Italy_IA_Etruscan", "Italy_IA_Etruscan_SG"),
        ("assay_ref_test", "Han", "Tarrega_West_WGS", "Italy_IA_Etruscan", "Italy_IA_Etruscan_SG"),
        ("assay_ref_test", "Han", "Anatolia_ImperialRoman_AG", "Italy_IA_Etruscan", "Italy_IA_Etruscan_SG"),
        ("assay_ref_test", "Han", "Anatolia_ImperialRoman_SG", "Italy_IA_Etruscan", "Italy_IA_Etruscan_SG"),
    ]
    for ctype, w_g, x_g, y_g, z_g in control_specs:
        est_a, se_a, z_a, n_a, b_a = block_jackknife_f4(freqs[w_g], freqs[x_g], freqs[y_g], freqs[z_g], block_ids, None, min_snps=5000)
        est_t, se_t, z_t, n_t, b_t = block_jackknife_f4(freqs[w_g], freqs[x_g], freqs[y_g], freqs[z_g], block_ids, is_tv, min_snps=1000)
        ctrl_rows.append(dict(
            control_type=ctype, W=w_g, X=x_g, Y=y_g, Z=z_g,
            f4_all=f"{est_a:.6f}" if np.isfinite(est_a) else "NA",
            se_all=f"{se_a:.6f}" if np.isfinite(se_a) else "NA",
            z_all=f"{z_a:.3f}" if np.isfinite(z_a) else "NA",
            n_all=n_a,
            f4_tv=f"{est_t:.6f}" if np.isfinite(est_t) else "NA",
            se_tv=f"{se_t:.6f}" if np.isfinite(se_t) else "NA",
            z_tv=f"{z_t:.3f}" if np.isfinite(z_t) else "NA",
            n_tv=n_t,
        ))
    with (OUT / "f4_controls.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["control_type", "W", "X", "Y", "Z", "f4_all", "se_all", "z_all", "n_all", "f4_tv", "se_tv", "z_tv", "n_tv"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(ctrl_rows)

    # 3. Leave-one-individual-out leverage across Anatolia_ImperialRoman & Italy_Imperial_Rome & West/CentralEast Anatolia
    loo_rows = []
    for drop_group, fixed_other, is_y in [
        ("Anatolia_ImperialRoman", "Italy_Imperial_Rome", True),
        ("Italy_Imperial_Rome", "Anatolia_ImperialRoman", False),
        ("Anatolia_West_Aegean_RomanByz", "Italy_Imperial_Rome", True),
        ("Anatolia_CentralEast_RomanByz", "Italy_Imperial_Rome", True),
    ]:
        idxs = grp_indices[drop_group]
        for drop_i in idxs:
            keep = [ind_to_local[i] for i in idxs if i != drop_i]
            p_loo = group_freq_from_geno(geno, keep)
            p_y = p_loo if is_y else freqs[fixed_other]
            p_z = freqs[fixed_other] if is_y else p_loo
            est_a, se_a, z_a, n_a, _ = block_jackknife_f4(freqs["Han"], freqs["Erfurt_ME"], p_y, p_z, block_ids, None)
            est_t, se_t, z_t, n_t, _ = block_jackknife_f4(freqs["Han"], freqs["Erfurt_ME"], p_y, p_z, block_ids, is_tv)
            meta = idx_meta[drop_i]
            loo_rows.append(dict(
                dropped_group=drop_group, dropped_id=meta["genetic_id"],
                locality=meta["locality"], lon=f"{meta['lon']:.2f}" if np.isfinite(meta["lon"]) else "NA",
                assay=meta["assay"],
                f4_all=f"{est_a:.6f}", z_all=f"{z_a:.3f}", f4_tv=f"{est_t:.6f}", z_tv=f"{z_t:.3f}",
            ))
    with (OUT / "f4_loo_leverage.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["dropped_group", "dropped_id", "locality", "lon", "assay", "f4_all", "z_all", "f4_tv", "z_tv"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(loo_rows)

    # 3b. Per-individual Anatolia outgroup-affinity & Rome-vs-ind diagnostic
    ind_diag_rows = []
    seen_ind_diag = set()
    for grp_name in ("Anatolia_ImperialRoman", "Anatolia_Byzantine_Early", "Anatolia_Byzantine_Med"):
        for idx in grp_indices[grp_name]:
            if idx in seen_ind_diag:
                continue
            seen_ind_diag.add(idx)
            p_i = group_freq_from_geno(geno, [ind_to_local[idx]])
            h_a, _, hz_a, hn_a, _ = block_jackknife_f4(freqs["Mbuti"], freqs["Han"], freqs["Italy_Imperial_Rome"], p_i, block_ids, None)
            h_t, _, hz_t, hn_t, _ = block_jackknife_f4(freqs["Mbuti"], freqs["Han"], freqs["Italy_Imperial_Rome"], p_i, block_ids, is_tv)
            e_a, _, ez_a, en_a, _ = block_jackknife_f4(freqs["Han"], freqs["Erfurt_ME"], p_i, freqs["Italy_Imperial_Rome"], block_ids, None)
            e_t, _, ez_t, en_t, _ = block_jackknife_f4(freqs["Han"], freqs["Erfurt_ME"], p_i, freqs["Italy_Imperial_Rome"], block_ids, is_tv)
            em_a, _, emz_a, _, _ = block_jackknife_f4(freqs["Mbuti"], freqs["Erfurt_ME"], p_i, freqs["Italy_Imperial_Rome"], block_ids, None)
            m = idx_meta[idx]
            ind_diag_rows.append(dict(
                group=grp_name, genetic_id=m["genetic_id"], master_id=m["master_id"],
                locality=m["locality"], lon=f"{m['lon']:.3f}" if np.isfinite(m["lon"]) else "NA",
                assay=m["assay"], snps_1240k=m["snps_1240k"],
                han_aff_f4_all=f"{h_a:.6f}", han_aff_z_all=f"{hz_a:.3f}",
                han_aff_f4_tv=f"{h_t:.6f}", han_aff_z_tv=f"{hz_t:.3f}",
                erfme_han_z_all=f"{ez_a:.3f}", erfme_han_z_tv=f"{ez_t:.3f}",
                erfme_mbuti_z_all=f"{emz_a:.3f}",
            ))
    with (OUT / "f4_anatolia_individuals.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["group", "genetic_id", "master_id", "locality", "lon", "assay", "snps_1240k",
                        "han_aff_f4_all", "han_aff_z_all", "han_aff_f4_tv", "han_aff_z_tv",
                        "erfme_han_z_all", "erfme_han_z_tv", "erfme_mbuti_z_all"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(ind_diag_rows)

    # 4. Record public input provenance manifest (strictly public accessions & filenames, zero private paths)
    inputs_manifest = [
        ("v66.p1_2M_compatibility.aadr.patch.PUB.snp", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", snp_path),
        ("v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", ind_path),
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", anno_path),
        ("2M.geno.zst", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", geno_path),
        ("roquetes_11_called.npz", "Tàrrega 1348 CE PRJEB107193 (Pallarés-Viña et al. 2026)", roq_path),
        ("tier1_full.npz (public SNP grid & af_eur only)", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", tier1_path),
        ("tier2_matched.npz (public gh_geno only)", "Gladstein-Hammer public Ashkenazi panel (n=272)", tier2_path),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.bed", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".bed")),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.bim", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".bim")),
        ("khazar3_1-22_maf0.01mind0.035geno0.005.fam", "Behar et al. 2010 GSE21478 / Tartu public panel", Path(str(args.behar_prefix) + ".fam")),
        ("khazar3_public_samples.tsv", "Behar et al. 2010 GSE21478 / Tartu public sample map", args.behar_samples),
    ]
    manifest_rows = []
    for label, acc, path in inputs_manifest:
        sz, dig = sha256_file(path)
        manifest_rows.append(dict(source=label, accession=acc, size_bytes=sz, sha256=dig))
    with (OUT / "inputs.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["source", "accession", "size_bytes", "sha256"], delimiter="\t")
        w.writeheader()
        w.writerows(manifest_rows)

    print(f"\nCompleted 07_aegean_rome_f4 in {time.time()-t_start:.1f}s: {len(core_rows)} core f4 rows, {len(ctrl_rows)} controls, {len(loo_rows)} LOO checks.")


if __name__ == "__main__":
    main()
