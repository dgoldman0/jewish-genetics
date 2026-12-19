#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 1:
Stream strictly public AADR v66.p1 2M TGENO archive locally (< 1.5 GB RAM, ~25 s)
to extract:
  - All 33 Erfurt medieval Jewish primaries (+ 7 paired .AG technical replicates for Gate 1)
  - All 6 Norwich 1190 CE medieval Jewish burials (including SB696.SG and archive triplet)
  - All 11 Tàrrega 1348 CE burials (from PRJEB107193 public calls on the identical 1,145,078-SNP grid)
  - All PASS historical West Eurasian, North African & Near Eastern AADR v66.p1 genomes
    (500 BCE - 1850 CE, >= 10,000 1240k SNPs, Lon in [-30, 65], deduplicated by Master ID)
  - 6 Yoruba.DG high-coverage outgroup genomes for unannotated Jewish-profile f4 screening

All arrays are packed 2-bit onto the exact 1,145,078 unambiguous autosomal AADR 2M SNP grid
(verified against public SNP metadata and Gate 0 concordance checks).
"""
from __future__ import annotations

import collections
import csv
import hashlib
import os
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

AADR_2M_ZST = Path(os.environ["AADR_2M_ZST"])
AADR_2M_IND = Path(os.environ["AADR_2M_IND"])
AADR_ANNO = Path(os.environ["AADR_ANNO"])
SNP_GRID_NPZ = Path(os.environ["SNP_GRID_NPZ"])
ROQ_NPZ = Path(os.environ["ROQ_NPZ"])
TARREGA_META_TSV = Path(os.environ["TARREGA_META_TSV"])
EN_VERIFY_NPZ = Path(os.environ["EN_VERIFY_NPZ"]) if os.environ.get("EN_VERIFY_NPZ") else None

WEST_EURASIA_NA_NE = {
    "Spain", "Portugal", "France", "United Kingdom", "Ireland", "Germany", "Poland",
    "Czechia", "Slovakia", "Austria", "Switzerland", "Italy", "Greece", "Hungary",
    "Netherlands", "Belgium", "Denmark", "Sweden", "Norway", "Iceland", "Lithuania",
    "Latvia", "Estonia", "Finland", "Russia", "Ukraine", "Belarus", "Romania",
    "Bulgaria", "Serbia", "Croatia", "Slovenia", "Bosnia", "Bosnia and Herzegovina",
    "Albania", "North Macedonia", "Montenegro", "Moldova", "Israel", "Palestine",
    "Lebanon", "Syria", "Jordan", "Egypt", "Morocco", "Tunisia", "Algeria", "Libya",
    "Turkey", "Cyprus", "Malta", "Georgia", "Armenia", "Azerbaijan", "Iran", "Iraq",
    "Yemen", "Saudi Arabia", "Oman", "Uzbekistan", "Kazakhstan", "Canary Islands",
    "Gibraltar", "Luxembourg", "Faroe Islands",
}

DATE_CE_MIN = -500.0
DATE_CE_MAX = 1850.0
MIN_SNPS_BG = 10_000
MAX_OUTGROUP = 6


def to_float(s: str) -> float | None:
    try:
        return float(s)
    except Exception:
        return None


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pack_2bit(g: np.ndarray) -> np.ndarray:
    """Pack uint8 values in {0,1,2,3} into 4-per-byte big-endian bit-pairs matching TGENO."""
    n = g.size
    rlen = (n + 3) // 4
    pad = rlen * 4 - n
    if pad:
        gp = np.concatenate([g, np.full(pad, 3, dtype=np.uint8)])
    else:
        gp = g
    return (
        ((gp[0::4] & 3) << 6)
        | ((gp[1::4] & 3) << 4)
        | ((gp[2::4] & 3) << 2)
        | (gp[3::4] & 3)
    ).astype(np.uint8)


def main() -> None:
    t0 = time.time()
    print("=== Stage 1: Extracting Focal Medieval Jewish + 500 BCE–1850 CE AADR v66.p1 Cohort ===", flush=True)

    # 1. Load strictly public SNP grid arrays (chrom, bp37, cm, is_tv, ix, af_eur, af_med)
    with np.load(str(SNP_GRID_NPZ), allow_pickle=True) as z:
        grid_ix = z["ix"].astype(np.int64)
        grid_chr = z["chrom"].astype(np.int8)
        grid_bp = z["bp37"].astype(np.int32)
        grid_cm = z["cm"].astype(np.float32)
        grid_tv = z["is_tv"].astype(bool)
        grid_af_eur = z["af_eur"].astype(np.float32)
        grid_af_med = z["af_med"].astype(np.float32)
    n_grid = grid_ix.size
    rlen_grid = (n_grid + 3) // 4
    print(f"Loaded public 1.15M autosomal SNP grid: n={n_grid:,} (TV={int(grid_tv.sum()):,})", flush=True)

    # 2. Load AADR 2M .ind
    gid_to_ridx: dict[str, tuple[int, str, str]] = {}
    n_ind_total = 0
    with AADR_2M_IND.open("r", encoding="utf-8", errors="replace") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                gid_to_ridx[p[0]] = (idx, p[1], p[2])
                n_ind_total += 1
    print(f"Loaded {n_ind_total:,} rows from AADR 2M .ind", flush=True)

    # 3. Parse AADR v66.p1 public .anno
    erfurt_by_mid: dict[str, list[dict]] = collections.defaultdict(list)
    norwich_by_mid: dict[str, list[dict]] = collections.defaultdict(list)
    bg_by_mid: dict[str, list[dict]] = collections.defaultdict(list)
    outgroups: list[dict] = []

    with AADR_ANNO.open("r", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        hdr = next(reader)
        col_ass = next(i for i, h in enumerate(hdr) if h.strip() == "ASSESSMENT")
        col_snp1240 = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets (Computed using easystats on 1240k" in h)
        col_date = next(i for i, h in enumerate(hdr) if "Date mean in BP" in h)
        col_fdate = next(i for i, h in enumerate(hdr) if h.startswith("Full Date"))
        col_grp = next(i for i, h in enumerate(hdr) if h.strip() == "Group ID")
        col_loc = next(i for i, h in enumerate(hdr) if h.strip() == "Locality")
        col_cnt = next(i for i, h in enumerate(hdr) if h.strip() == "Political Entity")
        col_lat = next(i for i, h in enumerate(hdr) if h.strip() in ("Lat.", "Latitude"))
        col_lon = next(i for i, h in enumerate(hdr) if h.strip() in ("Long.", "Longitude"))
        col_dt = next(i for i, h in enumerate(hdr) if h.strip() == "Data type")
        col_sex = next(i for i, h in enumerate(hdr) if h.strip() == "Molecular Sex")
        col_fam = next(i for i, h in enumerate(hdr) if h.strip() == "Family relations")
        col_y = next(i for i, h in enumerate(hdr) if "Y haplogroup in terminal" in h)
        col_mt = next(i for i, h in enumerate(hdr) if "mtDNA haplogroup" in h)
        col_udg = next(i for i, h in enumerate(hdr) if h.startswith("Library type"))

        for row in reader:
            if len(row) <= max(col_ass, col_udg):
                continue
            gid = row[0].strip()
            if gid not in gid_to_ridx:
                continue
            ridx, ind_sex, _ = gid_to_ridx[gid]
            mid = row[2].strip()
            pub = row[6].strip() or row[5].strip()
            grp = row[col_grp].strip()
            loc = row[col_loc].strip()
            cnt = row[col_cnt].strip()
            ass = row[col_ass].strip()
            snps = int(to_float(row[col_snp1240]) or 0)
            d_bp = to_float(row[col_date])
            ce = round(1950.0 - d_bp, 1) if (d_bp is not None and d_bp > 0) else 1950.0
            lon = to_float(row[col_lon])

            rec = {
                "ridx": ridx,
                "genetic_id": gid,
                "master_id": mid,
                "skeletal_code": row[3].strip(),
                "sex": row[col_sex].strip() or ind_sex,
                "pub": pub,
                "date_ce": ce,
                "full_date": row[col_fdate].strip(),
                "group_id": grp,
                "locality": loc,
                "country": cnt,
                "lat": row[col_lat].strip(),
                "lon": row[col_lon].strip(),
                "data_type": row[col_dt].strip(),
                "udg": row[col_udg].strip(),
                "snps_1240k": snps,
                "y_haplo": row[col_y].strip(),
                "mt_haplo": row[col_mt].strip(),
                "aadr_family_rel": row[col_fam].strip(),
                "assessment": ass,
                "ena_link": row[8].strip(),
            }

            if (d_bp == 0 or d_bp is None) and grp in ("YRI", "YRI-Discovery", "Yoruba.DG") and gid.endswith(".DG") and snps >= 1_000_000 and len(outgroups) < MAX_OUTGROUP:
                rec["role"] = "OUTGROUP_AFR"
                rec["site_tag"] = "Yoruba_DG"
                outgroups.append(rec)
                continue

            if "Erfurt" in loc or "Germany_Medieval_Jewish" in grp:
                erfurt_by_mid[mid].append(rec)
                continue

            if "Norwich" in loc and "BraceBarnes" in (row[5] + " " + row[6]):
                norwich_by_mid[mid].append(rec)
                continue

            if d_bp is None or d_bp <= 0:
                continue
            if not (DATE_CE_MIN <= ce <= DATE_CE_MAX):
                continue
            if cnt not in WEST_EURASIA_NA_NE:
                continue
            if lon is not None and not (-30.0 <= lon <= 65.0):
                continue
            if snps < MIN_SNPS_BG:
                continue
            if not ass.upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                continue
            bg_by_mid[mid].append(rec)

    assert len(erfurt_by_mid) == 33, f"Expected 33 Erfurt individuals, got {len(erfurt_by_mid)}"
    assert len(norwich_by_mid) == 6, f"Expected 6 Norwich individuals, got {len(norwich_by_mid)}"
    assert len(outgroups) >= 4, f"Expected >=4 Yoruba.DG outgroups, got {len(outgroups)}"

    # 4. Assemble AADR selected list
    selected_aadr: list[dict] = []

    # Erfurt: highest-SNP primary + paired .AG technical duplicate where upgraded (.TW/.SG)
    n_erf_self = 0
    for mid, recs in sorted(erfurt_by_mid.items()):
        recs.sort(key=lambda x: -x["snps_1240k"])
        prim = recs[0]
        prim["role"] = "FOCAL_ERFURT"
        prim["site_tag"] = "Erfurt_14c"
        selected_aadr.append(prim)
        ag_dups = [x for x in recs[1:] if x["genetic_id"].endswith(".AG")]
        if ag_dups:
            dup = ag_dups[0]
            dup["role"] = "SELF_CTRL_ERFURT"
            dup["site_tag"] = "Erfurt_14c_dup"
            selected_aadr.append(dup)
            n_erf_self += 1

    # Norwich: all 6 individuals
    for mid, recs in sorted(norwich_by_mid.items()):
        recs.sort(key=lambda x: -x["snps_1240k"])
        prim = recs[0]
        prim["role"] = "FOCAL_NORWICH"
        prim["site_tag"] = "Norwich_1190"
        selected_aadr.append(prim)

    # Historical West Eurasia/NA/NE background (excluding Erfurt/Norwich master IDs)
    focal_mids = set(erfurt_by_mid.keys()) | set(norwich_by_mid.keys())
    n_bg = 0
    for mid, recs in sorted(bg_by_mid.items()):
        if mid in focal_mids:
            continue
        recs.sort(key=lambda x: -x["snps_1240k"])
        prim = recs[0]
        prim["role"] = "BG_HISTORICAL"
        prim["site_tag"] = f"{prim['country']}_{prim['group_id']}"
        selected_aadr.append(prim)
        n_bg += 1

    # Outgroups
    selected_aadr.extend(outgroups)
    selected_aadr.sort(key=lambda x: x["ridx"])
    print(
        f"Selected AADR rows: {len(selected_aadr):,} "
        f"(33 Erfurt + {n_erf_self} Erfurt self-ctrls + 6 Norwich + {n_bg:,} historical BG + {len(outgroups)} Yoruba.DG)",
        flush=True,
    )

    # 5. Stream 2M.geno.zst and pack onto the exact 1,145,078-SNP grid
    proc = subprocess.Popen(
        ["zstdcat", str(AADR_2M_ZST)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        bufsize=1 << 22,
    )
    hdr_bytes = proc.stdout.read(48)
    hdr_str = hdr_bytes.split(b"\x00")[0].decode("ascii").split()
    assert hdr_str[0] == "TGENO", f"Bad header: {hdr_str}"
    n_ind_hdr, n_snp_hdr = int(hdr_str[1]), int(hdr_str[2])
    assert n_ind_hdr == n_ind_total, f"Header n_ind {n_ind_hdr} != .ind {n_ind_total}"
    rlen_2m = (n_snp_hdr + 3) // 4

    # Load Tàrrega 11 public genomes
    with np.load(str(ROQ_NPZ), allow_pickle=True) as rz:
        roq_ids = [str(x) for x in rz["individuals"]]
        roq_geno = rz["merged_geno"].astype(np.uint8)
    assert roq_geno.shape == (11, n_grid), f"Unexpected Tàrrega shape {roq_geno.shape}"

    tar_meta = {}
    with TARREGA_META_TSV.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tar_meta[r["roq_id"]] = r

    n_total = len(selected_aadr) + len(roq_ids)
    packed_mat = np.empty((n_total, rlen_grid), dtype=np.uint8)
    sel_map = {rec["ridx"]: pos for pos, rec in enumerate(selected_aadr)}

    unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)
    g_i14852_check = None
    g_sb605_check = None
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen_2m)
        if len(buf) != rlen_2m:
            raise RuntimeError(f"Short read at row {i}")
        pos = sel_map.get(i)
        if pos is not None:
            b = np.frombuffer(buf, dtype=np.uint8)
            unpack_buf[0::4] = (b >> 6) & 3
            unpack_buf[1::4] = (b >> 4) & 3
            unpack_buf[2::4] = (b >> 2) & 3
            unpack_buf[3::4] = b & 3
            g_sub = unpack_buf[grid_ix]
            packed_mat[pos] = pack_2bit(g_sub)
            gid_cur = selected_aadr[pos]["genetic_id"]
            if gid_cur == "I14852.AG.TW":
                g_i14852_check = g_sub.copy()
            elif gid_cur == "SB605.SG":
                g_sb605_check = g_sub.copy()
            n_kept += 1
            if n_kept % 1500 == 0:
                print(f"  Streamed {n_kept:,}/{len(selected_aadr):,} rows ({time.time() - t0:.1f}s)", flush=True)
    proc.stdout.close()
    proc.wait()
    assert n_kept == len(selected_aadr), f"Kept {n_kept} != {len(selected_aadr)}"

    # Gate 0: Verify exact byte match against erfurt_norwich_50_aut.npz & ROQ7 allele orientation
    assert g_i14852_check is not None and g_sb605_check is not None
    if EN_VERIFY_NPZ is not None and EN_VERIFY_NPZ.exists():
        with np.load(str(EN_VERIFY_NPZ), allow_pickle=True) as ez:
            en_ids = [str(x) for x in ez["genetic_id"]]
            en_g = ez["aut_geno"]
            ref_52 = en_g[en_ids.index("I14852.AG.TW")]
            ref_605 = en_g[en_ids.index("SB605.SG")]
            assert np.array_equal(g_i14852_check, ref_52), "Gate 0 FAIL: I14852.AG.TW mismatch vs reference!"
            assert np.array_equal(g_sb605_check, ref_605), "Gate 0 FAIL: SB605.SG mismatch vs reference!"
            print("Gate 0a PASS: 100.000% exact genotype match for I14852.AG.TW and SB605.SG vs 2M.geno.zst", flush=True)

    g_roq7 = roq_geno[roq_ids.index("ROQ7")]
    m_ov = (g_roq7 < 3) & (g_i14852_check < 3)
    p0_r7 = float(np.mean(g_roq7[m_ov] != g_i14852_check[m_ov]))
    corr_r7 = float(np.corrcoef(g_roq7[m_ov], g_i14852_check[m_ov])[0, 1])
    assert corr_r7 > 0.45 and 0.13 < p0_r7 < 0.18, f"Gate 0b FAIL: ROQ7 x I14852 corr={corr_r7}, p0={p0_r7}"
    print(f"Gate 0b PASS: ROQ7 x I14852.AG.TW overlap={int(m_ov.sum()):,}, p0={p0_r7:.5f}, r={corr_r7:.4f}", flush=True)

    # Append 11 Tàrrega genomes
    full_roster = list(selected_aadr)
    for k, rid in enumerate(roq_ids):
        pos = len(selected_aadr) + k
        packed_mat[pos] = pack_2bit(roq_geno[k])
        tm = tar_meta.get(rid, {})
        snps_called = int((roq_geno[k] < 3).sum())
        full_roster.append({
            "ridx": -1 - k,
            "role": "FOCAL_TARREGA",
            "site_tag": "Tarrega_1348",
            "genetic_id": rid,
            "master_id": rid,
            "skeletal_code": tm.get("arch_code", ""),
            "sex": tm.get("genetic_sex", ""),
            "pub": "PallaresVina2026_PRJEB107193",
            "date_ce": 1348.0,
            "full_date": "1348 CE (July pogrom mass grave)",
            "group_id": f"Spain_Medieval_Jewish_{tm.get('genetic_stratum', 'Tarrega')}",
            "locality": f"Tarrega_LesRoquetes_FS{tm.get('grave_fs', '')}",
            "country": "Spain",
            "lat": "41.6469",
            "lon": "1.1394",
            "data_type": "TW_WGS",
            "udg": "minus",
            "snps_1240k": snps_called,
            "y_haplo": tm.get("ydna_haplogroup", ""),
            "mt_haplo": tm.get("mtdna_haplogroup", ""),
            "aadr_family_rel": "n/a",
            "assessment": "PASS",
            "ena_link": "PRJEB107193",
        })

    # Write roster TSV
    cols = [
        "idx", "role", "site_tag", "aadr_row_idx", "genetic_id", "master_id", "skeletal_code",
        "sex", "pub", "date_ce", "full_date", "group_id", "locality", "country", "lat", "lon",
        "data_type", "udg", "snps_1240k", "y_haplo", "mt_haplo", "aadr_family_rel",
        "assessment", "ena_link",
    ]
    roster_path = OUT / "historical_roster.tsv"
    with roster_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(cols)
        for i, rec in enumerate(full_roster):
            w.writerow([
                i, rec["role"], rec["site_tag"], rec["ridx"], rec["genetic_id"], rec["master_id"],
                rec["skeletal_code"], rec["sex"], rec["pub"], rec["date_ce"], rec["full_date"],
                rec["group_id"], rec["locality"], rec["country"], rec["lat"], rec["lon"],
                rec["data_type"], rec["udg"], rec["snps_1240k"], rec["y_haplo"], rec["mt_haplo"],
                rec["aadr_family_rel"], rec["assessment"], rec["ena_link"],
            ])

    npz_out = WORK / "medieval_jewish_and_hist_2m.npz"
    np.savez(
        str(npz_out),
        packed_mat=packed_mat,
        genetic_id=np.array([r["genetic_id"] for r in full_roster]),
        chrom=grid_chr,
        bp37=grid_bp,
        cm=grid_cm,
        is_tv=grid_tv,
        af_eur=grid_af_eur,
        af_med=grid_af_med,
    )
    mb = npz_out.stat().st_size / (1024 * 1024)
    print(f"Wrote {roster_path} ({len(full_roster):,} rows) and {npz_out} ({mb:.1f} MB) in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
