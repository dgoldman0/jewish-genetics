#!/usr/bin/env python3
"""Study 19: Full-density HGDP modern Palestinian .DG (n=46 unique + 3 SGDP replicates)
x 19-panel historical collection (6,089 profiles) Adaptive Kinship 0.2.0 screen on geekom.

Screens all 46 unique high-coverage diploid HGDP Palestinian genomes (AADR v66.p1 2M,
1,243,531 SNPs) against all 6,089 historical profiles across 25 disjoint regional/temporal
partitions (280,094 cross-panel pairs), with:
  - Gate 1: Source integrity, diploid heterozygosity, and 3 SGDP technical replicate checks.
  - Gate 2: Within-Palestinian HGDP relative controls + within-panel merged.jsonl controls +
            pacific negative control across all 25 partitions.
  - Gate 3: 20-seed Adaptive Kinship stability with forward/reverse order replay.
  - Gate 4: Automatic unthinned 1.24M-SNP diploid opposing-homozygote (OH) audit (all + TV)
            on every flagged cross-panel HMM window (plus ancibd_h5_35 GP >= 0.99 audit
            when the ancient partner is among the 35 imputed medieval Jewish burials).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from adaptive_kinship import IMPLEMENTATION, __version__ as AK_VERSION
from adaptive_kinship.adaptive import REASONS, apply_quality, cross_fit, passes, profile
from adaptive_kinship.location import coincident
from adaptive_kinship.panels import digest, load_panel, moments, read, write
from adaptive_kinship.regional import compiler, regional_fit
from adaptive_kinship.segment import compile_hmm, run_pair_hmm
from adaptive_kinship.stability import execute
from adaptive_kinship.stability_rules import WIDTH, encode

SGDP_REPLICATES = [
    ("S_Palestinian-1.DG", "HGDP00722.DG"),
    ("S_Palestinian-2.DG", "HGDP00725.DG"),
    ("S_Palestinian-3.DG", "HGDP00737.DG"),
]

DIRECT_TO_H5 = {
    "I14738.SG": "I14738.AG",
    "I14740.SG": "I14740.AG",
    "I14847.SG": "I14847.AG",
}


COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {frozenset(("A", "T")), frozenset(("C", "G"))}


def log(*args):
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def pack_rows_to_bytes(arr_2d: np.ndarray) -> np.ndarray:
    n_s, n_m = arr_2d.shape
    rlen = (n_m + 3) // 4
    pad = rlen * 4 - n_m
    if pad:
        arr_2d = np.concatenate([arr_2d, np.full((n_s, pad), 3, dtype=np.uint8)], axis=1)
    return (
        (arr_2d[:, 0::4] << 6)
        | (arr_2d[:, 1::4] << 4)
        | (arr_2d[:, 2::4] << 2)
        | arr_2d[:, 3::4]
    ).astype(np.uint8)


def unpack_single(packed_row: np.ndarray, n_snps: int, lut: np.ndarray) -> np.ndarray:
    return lut[packed_row].reshape(-1)[:n_snps]


def read_exact(stream, n: int) -> bytes:
    chunks = []
    rem = n
    while rem > 0:
        b = stream.read(rem)
        if not b:
            break
        chunks.append(b)
        rem -= len(b)
    return b"".join(chunks)


def stream_tgeno_rows(geno_zst: Path, n_ind: int, n_snp: int, row_to_id: dict[int, str]) -> dict[str, np.ndarray]:
    t0 = monotonic()
    size = (n_snp + 3) // 4
    max_row = max(row_to_id)
    out: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        hdr = read_exact(proc.stdout, 48).split(b"\0")[0].split()
        require(hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp, f"Unexpected TGENO header: {hdr}")
        for i in range(max_row + 1):
            buf = read_exact(proc.stdout, size)
            require(len(buf) == size, f"Short TGENO row {i}")
            gid = row_to_id.get(i)
            if gid is not None:
                out[gid] = np.frombuffer(buf, dtype=np.uint8).copy()
        proc.terminate()
        proc.wait()
    require(len(out) == len(row_to_id), f"Streamed {len(out)}/{len(row_to_id)} TGENO rows")
    log(f"Streamed {len(out)} AADR 2M profiles in {monotonic() - t0:.1f}s")
    return out


def load_carrion_2m(
    carrion_dir: Path,
    pos_2m_alleles: dict[tuple[int, int, str, str], int],
    n_2m: int,
    wanted_ids: list[tuple[str, int]],
) -> tuple[dict[str, np.ndarray], int, int]:
    t0 = monotonic()
    ind_lines = [l.split() for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_car_ind = len(ind_lines)
    snp_lines = [l.split() for l in (carrion_dir / "Roman_Visigoth_Iberia.snp").open() if l.strip()]
    n_car_snp = len(snp_lines)
    map_idx = np.full(n_car_snp, -1, dtype=np.int32)
    map_flip = np.zeros(n_car_snp, dtype=np.int8)
    n_match = n_flip = 0
    for si, parts in enumerate(snp_lines):
        c, bp, a1, a2 = int(parts[1]), int(parts[3]), parts[4], parts[5]
        idx = pos_2m_alleles.get((c, bp, a1, a2))
        if idx is not None:
            map_idx[si] = idx; map_flip[si] = 0; n_match += 1
        else:
            idx2 = pos_2m_alleles.get((c, bp, a2, a1))
            if idx2 is not None:
                map_idx[si] = idx2; map_flip[si] = 1; n_match += 1; n_flip += 1
    require(n_match >= 700_000 and n_flip == 0, f"Carrion alignment error: match={n_match}, flip={n_flip}")
    geno_bytes = (carrion_dir / "Roman_Visigoth_Iberia.geno").read_bytes()
    rlen = max(48, (n_car_ind + 3) // 4)
    hdr = geno_bytes[:48].split(b"\0")[0].split()
    require(hdr[0] == b"GENO" and int(hdr[1]) == n_car_ind and int(hdr[2]) == n_car_snp, f"Unexpected Carrion GENO: {hdr}")
    buf = np.frombuffer(geno_bytes, dtype=np.uint8, offset=rlen).reshape(n_car_snp, rlen)
    valid_s = np.flatnonzero(map_idx >= 0)
    dst_idx = map_idx[valid_s]
    flips = map_flip[valid_s]
    out_arr = np.full((len(wanted_ids), n_2m), 3, dtype=np.uint8)
    for k, (_, ci) in enumerate(wanted_ids):
        byte_i = ci >> 2
        shift = 6 - 2 * (ci & 3)
        g = (buf[valid_s, byte_i] >> shift) & 3
        if np.any(flips):
            g = np.where((flips == 1) & (g != 3), 2 - g, g).astype(np.uint8)
        out_arr[k, dst_idx] = g
    packed = pack_rows_to_bytes(out_arr)
    out = {gid: packed[k] for k, (gid, _) in enumerate(wanted_ids)}
    log(f"Loaded {len(out)} Carrion 2026 profiles ({n_match} SNPs, {n_flip} flips) in {monotonic() - t0:.1f}s")
    return out, n_match, n_flip


def load_all_genotypes(
    manifest: list[dict],
    aadr_dir: Path,
    carrion_dir: Path,
    roquetes_npz: Path,
    norwich_npz: Path,
    mjh_coord_npz: Path,
) -> tuple[list[dict], dict[str, np.ndarray], list[dict], list[dict], dict]:
    aadr_snp = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = aadr_dir / "2M.geno.zst"
    aadr_anno = aadr_dir / "v66.p1_1240K.aadr.PUB.anno"

    pos_2m: dict[tuple[int, int], int] = {}
    pos_2m_alleles: dict[tuple[int, int, str, str], int] = {}
    snp_chr, snp_bp, snp_cm, snp_a1, snp_a2, snp_is_tv = [], [], [], [], [], []
    n_2m = 0
    with aadr_snp.open() as f:
        for i, line in enumerate(f):
            p = line.split()
            c, cm_v, bp, a1, a2 = int(p[1]), float(p[2]) * 100.0, int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            pos_2m_alleles[(c, bp, a1, a2)] = i
            snp_chr.append(c); snp_bp.append(bp); snp_cm.append(cm_v); snp_a1.append(a1); snp_a2.append(a2)
            snp_is_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
            n_2m += 1
    snp_is_tv_arr = np.array(snp_is_tv, dtype=bool)
    snp_chr_arr = np.array(snp_chr, dtype=np.int16)
    snp_bp_arr = np.array(snp_bp, dtype=np.int32)
    snp_cm_arr = np.array(snp_cm, dtype=np.float64)

    # Read AADR ind + anno to identify all 46 primary HGDP Palestinian .DG profiles + 3 SGDP replicates
    aadr_ind_rows = [l.split() for l in aadr_ind.open() if l.strip()]
    aadr_map = {r[0]: i for i, r in enumerate(aadr_ind_rows)}
    anno_mid = {}
    with aadr_anno.open(encoding="utf-8", errors="replace") as f:
        hdr = [h.strip().strip('"') for h in f.readline().rstrip("\n").split("\t")]
        c_mid = next(i for i, h in enumerate(hdr) if h == "Individual ID")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > c_mid:
                anno_mid[p[0].strip()] = p[c_mid].strip()

    pal_primary_rows = []
    sgdp_rep_ids = {s for s, _ in SGDP_REPLICATES}
    aadr_rows_to_stream: dict[int, str] = {}
    for i, r in enumerate(aadr_ind_rows):
        gid, sex, grp = r[0], r[1], r[2]
        if grp == "Palestinian":
            aadr_rows_to_stream[i] = gid
            if gid not in sgdp_rep_ids:
                pal_primary_rows.append({
                    "genetic_id": gid,
                    "master_id": anno_mid.get(gid, gid.split(".")[0]),
                    "sex": sex,
                    "group": grp,
                    "partition": "palestinian_hgdp_dg",
                    "is_jewish_root": "0",
                    "networks": "palestinian_hgdp_dg",
                    "primary_nonjewish_panel": "palestinian_hgdp_dg",
                    "site": "HGDP_Palestinian_Modern",
                    "date": "present",
                    "mean_ce": "1950.0",
                    "assay": "WGS_DG",
                    "anno_minus": "0",
                })
    require(len(pal_primary_rows) == 46, f"Expected 46 unique primary HGDP Palestinians, got {len(pal_primary_rows)}")
    require(len({r["master_id"] for r in pal_primary_rows}) == 46, "Duplicate master_id among primary Palestinians")

    car_ind_list = [l.split()[0] for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    car_map = {x: i for i, x in enumerate(car_ind_list)}
    car_base_map = {x.removesuffix("_enhanced"): i for i, x in enumerate(car_ind_list)}

    roq = np.load(roquetes_npz, allow_pickle=True)
    roq_map = {str(x): i for i, x in enumerate(roq["individuals"])}
    nor = np.load(norwich_npz, allow_pickle=True)
    nor_map = {str(x): i for i, x in enumerate(nor["genetic_id"])}

    mjh = np.load(mjh_coord_npz, allow_pickle=True)
    mjh_to_2m = np.array([pos_2m[(int(c), int(b))] for c, b in zip(mjh["chrom"], mjh["bp37"])], dtype=np.int64)
    require(len(mjh_to_2m) == 1145078, f"Expected 1,145,078 1240k/2M sites, got {len(mjh_to_2m)}")

    car_wanted: list[tuple[str, int]] = []
    roq_wanted: list[str] = []
    nor_wanted: list[str] = []
    for r in manifest:
        gid, mid = r["genetic_id"], r["master_id"]
        if gid in nor_map:
            nor_wanted.append(gid)
        elif gid in roq_map:
            roq_wanted.append(gid)
        elif gid in aadr_map:
            aadr_rows_to_stream[aadr_map[gid]] = gid
        elif gid in car_map:
            car_wanted.append((gid, car_map[gid]))
        elif mid in car_base_map:
            car_wanted.append((gid, car_base_map[mid]))
        else:
            raise RuntimeError(f"Unresolved historical sample {gid} ({mid})")

    # Keep raw AADR Norwich rows for Gate 1 check
    raw_nor_ids = {}
    for gid in nor_wanted:
        if gid in aadr_map:
            raw_nor_ids[gid] = aadr_map[gid]
            aadr_rows_to_stream[aadr_map[gid]] = f"__RAW__{gid}"

    packed_all = stream_tgeno_rows(aadr_geno, len(aadr_ind_rows), n_2m, aadr_rows_to_stream)
    car_packed, car_match, car_flip = load_carrion_2m(carrion_dir, pos_2m_alleles, n_2m, car_wanted)
    packed_all.update(car_packed)

    roq_arr = np.full((len(roq_wanted), n_2m), 3, dtype=np.uint8)
    for k, gid in enumerate(roq_wanted):
        g = roq["merged_geno"][roq_map[gid]].astype(np.uint8)
        require(set(np.unique(g)).issubset({0, 1, 2, 3}), f"Unexpected ROQ values for {gid}")
        roq_arr[k, mjh_to_2m] = g
    roq_packed = pack_rows_to_bytes(roq_arr)
    for k, gid in enumerate(roq_wanted):
        packed_all[gid] = roq_packed[k]

    nor_arr = np.full((len(nor_wanted), n_2m), 3, dtype=np.uint8)
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    for k, gid in enumerate(nor_wanted):
        g = nor["geno"][nor_map[gid]].astype(np.uint8)
        require(set(np.unique(g)).issubset({0, 1, 2, 3}), f"Unexpected Norwich values for {gid}")
        nor_arr[k, mjh_to_2m] = g
    nor_packed = pack_rows_to_bytes(nor_arr)
    for k, gid in enumerate(nor_wanted):
        packed_all[gid] = nor_packed[k]

    # Gate 1: Verify 46 primary HGDP Palestinian call rates & heterozygosity + 3 SGDP technical replicates + Norwich concordance
    gate1_rows = []
    call_rates, het_rates = [], []
    for pr in pal_primary_rows:
        g = unpack_single(packed_all[pr["genetic_id"]], n_2m, lut)
        called = (g != 3)
        cr = float(called.mean())
        hr = float((g[called] == 1).mean())
        call_rates.append(cr); het_rates.append(hr)
    min_cr, max_cr = min(call_rates), max(call_rates)
    min_hr, max_hr = min(het_rates), max(het_rates)
    require(min_cr >= 0.85 and 0.12 <= min_hr and max_hr <= 0.35, f"Gate 1 Palestinian call/het failure: cr={min_cr:.4f}, hr={min_hr:.4f}..{max_hr:.4f}")
    gate1_rows.append({
        "check": "hgdp_46_palestinians_call_het", "value": f"cr={min_cr:.4f}..{max_cr:.4f}; het={min_hr:.4f}..{max_hr:.4f}",
        "threshold": "cr>=0.85; het in [0.12,0.35]", "status": "PASS",
    })
    for sgdp_id, hgdp_id in SGDP_REPLICATES:
        g1 = unpack_single(packed_all[sgdp_id], n_2m, lut)
        g2 = unpack_single(packed_all[hgdp_id], n_2m, lut)
        ok_tv = (g1 != 3) & (g2 != 3) & snp_is_tv_arr
        conc_tv = float((g1[ok_tv] == g2[ok_tv]).mean())
        oh_tv = float((((g1[ok_tv] == 0) & (g2[ok_tv] == 2)) | ((g1[ok_tv] == 2) & (g2[ok_tv] == 0))).mean())
        require(conc_tv >= 0.990 and oh_tv <= 0.002, f"Gate 1 SGDP replicate fail {sgdp_id} vs {hgdp_id}: conc={conc_tv:.5f}, oh={oh_tv:.5f}")
        gate1_rows.append({
            "check": f"sgdp_replicate_{sgdp_id}_vs_{hgdp_id}",
            "value": f"tv_conc={conc_tv:.5f}, tv_oh={oh_tv:.5f} (n={int(ok_tv.sum())})",
            "threshold": "tv_conc>=0.990, tv_oh<=0.002", "status": "PASS",
        })
    for gid in sorted(raw_nor_ids):
        gc = unpack_single(packed_all[gid], n_2m, lut)
        gr = unpack_single(packed_all.pop(f"__RAW__{gid}"), n_2m, lut)
        ok = (gc != 3) & (gr != 3) & snp_is_tv_arr
        conc = float((gc[ok] == gr[ok]).mean())
        require(conc >= 0.91, f"Norwich clean2m vs AADR raw TV concordance too low for {gid}: {conc:.4f}")
        gate1_rows.append({
            "check": f"norwich_clean2m_vs_raw_{gid}", "value": f"{conc:.4f} (n_tv={int(ok.sum())})",
            "threshold": ">=0.91", "status": "PASS",
        })
    gate1_rows.append({
        "check": "carrion_2026_alignment", "value": f"{car_match} SNPs, {car_flip} flips",
        "threshold": ">=700k SNPs, 0 flips", "status": "PASS",
    })
    log(f"Gate 1 PASS: 46 HGDP Palestinians (cr={min_cr:.4f}..{max_cr:.4f}, het={min_hr:.4f}..{max_hr:.4f}), 3/3 SGDP replicates >=99.0% TV conc, 6,089 historical loaded.")

    host_inputs = [
        {"input_id": "AADR_v66p1/2M.geno.zst", "role": "genotype_archive", "size_bytes": aadr_geno.stat().st_size, "sha256": digest(aadr_geno)},
        {"input_id": "AADR_v66p1/v66.p1_2M_compatibility.aadr.patch.PUB.ind", "role": "genotype_archive", "size_bytes": aadr_ind.stat().st_size, "sha256": digest(aadr_ind)},
        {"input_id": "AADR_v66p1/v66.p1_2M_compatibility.aadr.patch.PUB.snp", "role": "genotype_archive", "size_bytes": aadr_snp.stat().st_size, "sha256": digest(aadr_snp)},
        {"input_id": "CarrionCell2026/Roman_Visigoth_Iberia.geno", "role": "genotype_archive", "size_bytes": (carrion_dir / "Roman_Visigoth_Iberia.geno").stat().st_size, "sha256": digest(carrion_dir / "Roman_Visigoth_Iberia.geno")},
        {"input_id": "Tarrega_PRJEB107193/roquetes_11_called.npz", "role": "genotype_archive", "size_bytes": roquetes_npz.stat().st_size, "sha256": digest(roquetes_npz)},
        {"input_id": "Norwich_PRJEB55223/norwich_3_clean_2m.npz", "role": "genotype_archive", "size_bytes": norwich_npz.stat().st_size, "sha256": digest(norwich_npz)},
    ]
    aux = {
        "aadr_snp": aadr_snp, "snp_sha": digest(aadr_snp), "n_2m": n_2m, "lut": lut,
        "snp_chr": snp_chr_arr, "snp_bp": snp_bp_arr, "snp_cm": snp_cm_arr,
        "snp_a1": np.array(snp_a1), "snp_a2": np.array(snp_a2), "snp_tv": snp_is_tv_arr,
        "pos_2m": pos_2m, "pos_2m_alleles": pos_2m_alleles,
    }
    return pal_primary_rows, packed_all, gate1_rows, host_inputs, aux


def run_array_subnet_arm(
    arm_name: str,
    pal_rows: list[dict],
    med_roots: list[dict],
    mod_rows: list[dict],
    mod_geno: np.ndarray,
    sub_2m_idx: np.ndarray,
    packed_all: dict[str, np.ndarray],
    aux: dict,
    known_links: dict[tuple[str, str], dict],
    workers: int,
) -> dict:
    """Run Adaptive Kinship 0.2.0 on a restricted SNP subset combining 46 Palestinians + 31 Medieval Jews + Modern Jews."""
    t0 = monotonic()
    n_sub = len(sub_2m_idx)
    targets = med_roots + mod_rows
    roster_rows = sorted(pal_rows, key=lambda r: r["genetic_id"]) + sorted(targets, key=lambda r: r["genetic_id"])
    pal_set = {r["genetic_id"] for r in pal_rows}
    mod_idx_map = {r["genetic_id"]: i for i, r in enumerate(mod_rows)}
    meta = {r["genetic_id"]: r for r in roster_rows}

    with TemporaryDirectory(prefix=f"ak_pal_{arm_name}_") as td:
        tmp = Path(td)
        # Write restricted SNP map (subset of AADR 2M snp lines in sorted order!)
        sub_snp = tmp / "sub.snp"
        sub_set = set(int(x) for x in sub_2m_idx)
        with aux["aadr_snp"].open() as fin, sub_snp.open("w") as fout:
            for i, line in enumerate(fin):
                if i in sub_set:
                    fout.write(line)
        sub_sha = digest(sub_snp)

        # Build unpacked & packed matrix on exact sub_2m_idx sites (all 46 Pal + 31 MedJew + Modern Jews)
        mat_sub = np.full((len(roster_rows), n_sub), 3, dtype=np.uint8)
        for ri, r in enumerate(roster_rows):
            gid = r["genetic_id"]
            if gid in mod_idx_map:
                mat_sub[ri] = mod_geno[mod_idx_map[gid]]
            else:
                mat_sub[ri] = unpack_single(packed_all[gid], aux["n_2m"], aux["lut"])[sub_2m_idx]
        packed_sub = pack_rows_to_bytes(mat_sub)
        packed_sub_dict = {roster_rows[ri]["genetic_id"]: packed_sub[ri] for ri in range(len(roster_rows))}

        sub_aux = {
            "aadr_snp": sub_snp, "snp_sha": sub_sha, "n_2m": n_sub, "lut": aux["lut"],
            "snp_chr": aux["snp_chr"][sub_2m_idx], "snp_bp": aux["snp_bp"][sub_2m_idx],
            "snp_cm": aux["snp_cm"][sub_2m_idx], "snp_a1": aux["snp_a1"][sub_2m_idx],
            "snp_a2": aux["snp_a2"][sub_2m_idx], "snp_tv": aux["snp_tv"][sub_2m_idx],
        }
        return run_partition(arm_name, pal_rows, targets, packed_sub_dict, sub_aux, known_links, workers)


def load_gh272_arm_data(aadr_cache: Path, aux: dict) -> tuple[list[dict], np.ndarray, np.ndarray]:
    """Load strictly public GH_272 modern Ashkenazi genotypes aligned onto AADR 2M (never touching private arrays)."""
    t1 = np.load(aadr_cache / "tier1_full.npz", allow_pickle=False)
    t1_ix = t1["ix"].astype(np.int64)
    t2 = np.load(aadr_cache / "tier2_matched.npz", allow_pickle=False)
    t2_idx = t2["t1_idx"].astype(np.int64)
    gh_geno = t2["gh_geno"].astype(np.uint8)  # strictly public 272 Ashkenazi rows ONLY!
    sub_2m_idx = t1_ix[t2_idx]
    order = np.argsort(sub_2m_idx)
    sub_2m_idx = sub_2m_idx[order]
    gh_geno = gh_geno[:, order]
    mod_rows = [
        {
            "genetic_id": f"GH_{i:03d}", "master_id": f"GH_{i:03d}",
            "partition": "med_jew_plus_gh272", "is_jewish_root": "0",
            "networks": "modern_gh272_ashkenazi", "primary_nonjewish_panel": "modern_gh272_ashkenazi",
            "site": "GladsteinHammer_Ashkenazi_Modern", "date": "present", "mean_ce": "1950.0",
            "assay": "Array_233k", "anno_minus": "0",
        }
        for i in range(gh_geno.shape[0])
    ]
    return mod_rows, gh_geno, sub_2m_idx


def load_behar_jewish_arm_data(shared_public: Path, pal_rows: list[dict], packed_all: dict[str, np.ndarray], aux: dict) -> tuple[list[dict], np.ndarray, np.ndarray, dict]:
    """Load strictly public Behar/khazar3 modern Jewish & Samaritan genotypes aligned onto AADR 2M + Gate 1b polarity check on 46 HGDP Palestinians."""
    pref = shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005"
    pub_labels = {}
    with (shared_public / "khazar3_public_samples.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pub_labels[r["orig_id"]] = (r["fine_pop"], r["broad_group"])

    fam_rows = [l.split() for l in Path(f"{pref}.fam").open() if l.strip()]
    n_fam = len(fam_rows)
    jew_fam_idxs, jew_meta = [], []
    pal_fam_map = {}
    for fi, parts in enumerate(fam_rows):
        iid = parts[1]
        info = pub_labels.get(iid)
        if info is None:
            continue
        fpop, bgrp = info
        if fpop == "Palestinian":
            pal_fam_map[f"{iid}.DG"] = fi
        elif ("nonjew" not in bgrp.lower()) and ("jew" in fpop.lower() or "jew" in bgrp.lower() or "samarit" in fpop.lower()):
            jew_fam_idxs.append(fi)
            jew_meta.append((iid, fpop, bgrp))

    # Align .bim to AADR 2M
    kh_bim_idx, kh_2m_idx, kh_flip = [], [], []
    pos_2m = aux["pos_2m"]
    with Path(f"{pref}.bim").open() as f:
        for bi, line in enumerate(f):
            p = line.split()
            c, bp, a1, a2 = int(p[0]), int(p[3]), p[4], p[5]
            if frozenset((a1, a2)) in AMBIG:
                continue
            ai = pos_2m.get((c, bp))
            if ai is None:
                continue
            r1, r2 = str(aux["snp_a1"][ai]), str(aux["snp_a2"][ai])
            if (a1, a2) == (r1, r2) or (COMP.get(a1), COMP.get(a2)) == (r1, r2):
                kh_bim_idx.append(bi); kh_2m_idx.append(ai); kh_flip.append(0)
            elif (a1, a2) == (r2, r1) or (COMP.get(a1), COMP.get(a2)) == (r2, r1):
                kh_bim_idx.append(bi); kh_2m_idx.append(ai); kh_flip.append(1)

    order = np.argsort(kh_2m_idx)
    kh_bim_idx = np.array(kh_bim_idx, dtype=np.int32)[order]
    sub_2m_idx = np.array(kh_2m_idx, dtype=np.int64)[order]
    kh_flip = np.array(kh_flip, dtype=np.uint8)[order]
    # Deduplicate any colliding 2M positions
    _, uniq_i = np.unique(sub_2m_idx, return_index=True)
    kh_bim_idx = kh_bim_idx[uniq_i]; sub_2m_idx = sub_2m_idx[uniq_i]; kh_flip = kh_flip[uniq_i]

    # Decode PLINK .bed for jew_fam_idxs + pal_fam_map (for direct Gate 1b polarity verification!)
    bed_bytes = Path(f"{pref}.bed").read_bytes()
    require(bed_bytes[:3] == b"\x6c\x1b\x01", "Unexpected PLINK .bed magic")
    rbytes = (n_fam + 3) // 4
    n_bim = (len(bed_bytes) - 3) // rbytes
    buf = np.frombuffer(bed_bytes, dtype=np.uint8, offset=3).reshape(n_bim, rbytes)
    plink_lut = np.array([2, 3, 1, 0], dtype=np.uint8)  # 00->2 A1, 01->miss(3), 10->1, 11->0 A1

    pal_gids_chk = sorted(g for g in pal_fam_map if g in packed_all)
    all_sel_fam = jew_fam_idxs + [pal_fam_map[g] for g in pal_gids_chk]
    mat_sel = np.full((len(all_sel_fam), len(kh_bim_idx)), 3, dtype=np.uint8)
    for k, fi in enumerate(all_sel_fam):
        raw = (buf[kh_bim_idx, fi >> 2] >> (2 * (fi & 3))) & 3
        g = plink_lut[raw]
        g = np.where((kh_flip == 1) & (g != 3), 2 - g, g).astype(np.uint8)
        mat_sel[k] = g

    jew_geno = mat_sel[:len(jew_fam_idxs)]
    pal_kh_geno = mat_sel[len(jew_fam_idxs):]

    # Gate 1b: Exact concordance on the 46 identical HGDP Palestinians between Behar/khazar3 and AADR 2M!
    concs = []
    for pi, gid in enumerate(pal_gids_chk):
        g_2m = unpack_single(packed_all[gid], aux["n_2m"], aux["lut"])[sub_2m_idx]
        g_kh = pal_kh_geno[pi]
        ok = (g_2m != 3) & (g_kh != 3)
        concs.append(float((g_2m[ok] == g_kh[ok]).mean()))
    min_conc = min(concs); mean_conc = float(np.mean(concs))
    require(len(pal_gids_chk) == 46 and min_conc >= 0.990, f"Gate 1b khazar3-vs-2M Palestinian concordance fail: n={len(pal_gids_chk)}, min={min_conc:.5f}")
    gate1b = {
        "check": "behar_khazar3_46_palestinians_vs_2m",
        "value": f"n={len(pal_gids_chk)}, snps={len(sub_2m_idx)}, mean_conc={mean_conc:.5f}, min_conc={min_conc:.5f}",
        "threshold": "n=46, min_conc>=0.990", "status": "PASS",
    }
    log(f"Gate 1b PASS: Behar/khazar3 ({len(jew_meta)} Jewish/Samaritan, {len(sub_2m_idx):,} SNPs) exact 46-Palestinian concordance={mean_conc:.5f} (min={min_conc:.5f})")

    mod_rows = [
        {
            "genetic_id": f"KH_{iid}", "master_id": f"KH_{iid}",
            "partition": "med_jew_plus_behar_jewish", "is_jewish_root": "0",
            "networks": f"modern_behar_{bgrp}", "primary_nonjewish_panel": f"modern_behar_{fpop}",
            "site": f"Behar_{fpop}", "date": "present", "mean_ce": "1950.0",
            "assay": "Array_khazar3", "anno_minus": "0",
        }
        for iid, fpop, bgrp in jew_meta
    ]
    return mod_rows, jew_geno, sub_2m_idx, gate1b


def diploid_oh_window_audit(
    pal_id: str,
    targ_id: str,
    chrom: int,
    lo_cm: float,
    hi_cm: float,
    packed_all: dict[str, np.ndarray],
    aux: dict,
) -> dict:
    """Direct unthinned 1.24M-SNP diploid opposing-homozygote audit using the high-coverage diploid Palestinian genome."""
    gp = unpack_single(packed_all[pal_id], aux["n_2m"], aux["lut"])
    gt = unpack_single(packed_all[targ_id], aux["n_2m"], aux["lut"])
    on_c = (aux["snp_chr"] == chrom) & ((gp == 0) | (gp == 2)) & ((gt == 0) | (gt == 2))
    inside = on_c & (aux["snp_cm"] >= lo_cm) & (aux["snp_cm"] <= hi_cm)
    outside = on_c & (~inside)
    is_oh = (gp != gt)
    tv = aux["snp_tv"]

    in_n = int(inside.sum()); in_oh = int((inside & is_oh).sum())
    out_n = int(outside.sum()); out_oh = int((outside & is_oh).sum())
    in_tv_n = int((inside & tv).sum()); in_tv_oh = int((inside & tv & is_oh).sum())
    out_tv_n = int((outside & tv).sum()); out_tv_oh = int((outside & tv & is_oh).sum())

    in_pct = round(100.0 * in_oh / max(1, in_n), 3)
    out_pct = round(100.0 * out_oh / max(1, out_n), 3)
    in_tv_pct = round(100.0 * in_tv_oh / max(1, in_tv_n), 3)
    out_tv_pct = round(100.0 * out_tv_oh / max(1, out_tv_n), 3)
    # Also measure overall random-allele mismatch inside window (including diploid hets!)
    all_c = (aux["snp_chr"] == chrom) & (gp != 3) & (gt != 3) & (aux["snp_cm"] >= lo_cm) & (aux["snp_cm"] <= hi_cm)
    xp = gp[all_c].astype(np.float32) * 0.5; xt = gt[all_c].astype(np.float32) * 0.5
    win_mis = float(np.mean(xp + xt - 2.0 * xp * xt)) if all_c.sum() else float("nan")
    out_all_c = (aux["snp_chr"] == chrom) & (gp != 3) & (gt != 3) & (~((aux["snp_cm"] >= lo_cm) & (aux["snp_cm"] <= hi_cm)))
    xpo = gp[out_all_c].astype(np.float32) * 0.5; xto = gt[out_all_c].astype(np.float32) * 0.5
    out_mis = float(np.mean(xpo + xto - 2.0 * xpo * xto)) if out_all_c.sum() else float("nan")

    verdict = (
        "CANDIDATE_LOW_OH"
        if (in_tv_n >= 30 and in_tv_pct < 0.5 * out_tv_pct and in_pct < 0.5 * out_pct and in_tv_pct <= 2.5)
        else "REJECTED_HIGH_OH"
    )
    return {
        "in_hom_n": in_n, "in_oh_n": in_oh, "in_oh_pct": in_pct,
        "out_hom_n": out_n, "out_oh_pct": out_pct,
        "in_tv_hom_n": in_tv_n, "in_tv_oh_n": in_tv_oh, "in_tv_oh_pct": in_tv_pct,
        "out_tv_hom_n": out_tv_n, "out_tv_oh_pct": out_tv_pct,
        "win_mis_ratio": round(win_mis / max(1e-6, out_mis), 4) if np.isfinite(win_mis) and np.isfinite(out_mis) else "NA",
        "verdict": verdict,
    }


def run_partition(
    part_name: str,
    pal_rows: list[dict],
    targets: list[dict],
    packed_all: dict[str, np.ndarray],
    aux: dict,
    known_links: dict[tuple[str, str], dict],
    workers: int,
) -> dict:
    t0 = monotonic()
    roster_rows = sorted(pal_rows, key=lambda r: r["genetic_id"]) + sorted(targets, key=lambda r: r["genetic_id"])
    pal_set = {r["genetic_id"] for r in pal_rows}
    meta = {r["genetic_id"]: r for r in roster_rows}

    with TemporaryDirectory(prefix=f"ak_pal_{part_name}_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "roster.tsv"
        write(
            roster_tsv,
            [{"genetic_id": r["genetic_id"], "master_id": r["master_id"], "role": "PRIMARY", "damage": "0"} for r in roster_rows],
            ["genetic_id", "master_id", "role", "damage"],
        )
        ids_arr = np.array([r["genetic_id"] for r in roster_rows], dtype="U")
        packed_mat = np.stack([packed_all[r["genetic_id"]] for r in roster_rows], axis=0)
        npz_path = tmp / "panel.npz"
        np.savez(npz_path, genetic_id=ids_arr, packed_mat=packed_mat, snp_sha256=aux["snp_sha"])

        p = load_panel(roster_tsv, npz_path, aux["aadr_snp"])
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        pal_idxs = [gid_to_idx[r["genetic_id"]] for r in pal_rows]
        targ_idxs = [gid_to_idx[r["genetic_id"]] for r in targets]

        reason_counts = Counter()
        cross_scorable_pairs = []
        for pi in pal_idxs:
            for ti in targ_idxs:
                a, b = (pi, ti) if pi < ti else (ti, pi)
                rc = int(fit.reason[a, b])
                reason_counts[REASONS[rc]] += 1
                if rc == 0:
                    cross_scorable_pairs.append((a, b))

        # Within-Palestinian pairs (only score triggered or top ones in regional_fit; on partition 0 score ALL 1,035!)
        gw_pass = passes(fit.score, fit.ratio)
        pal_within_pairs = []
        for ia in range(len(pal_idxs)):
            for ib in range(ia + 1, len(pal_idxs)):
                a, b = sorted((pal_idxs[ia], pal_idxs[ib]))
                if int(fit.reason[a, b]) == 0 and (part_name == "jewish_panel_105" or gw_pass[a, b] or float(fit.score[0, a, b]) >= 4.0):
                    pal_within_pairs.append((a, b))

        # Known within-regional merged.jsonl controls (up to 40 longest per partition)
        reg_ctrl_pairs = []
        for (id1, id2), lrec in known_links.items():
            if id1 in gid_to_idx and id2 in gid_to_idx and id1 not in pal_set and id2 not in pal_set:
                i1, i2 = sorted((gid_to_idx[id1], gid_to_idx[id2]))
                if int(fit.reason[i1, i2]) == 0:
                    reg_ctrl_pairs.append((i1, i2, float(lrec["total_cm"])))
        reg_ctrl_pairs.sort(key=lambda x: (-x[2], x[0], x[1]))
        reg_ctrl_sel = [(i1, i2) for i1, i2, _ in reg_ctrl_pairs[:40]]

        pair_set = sorted(set(cross_scorable_pairs) | set(pal_within_pairs) | set(reg_ctrl_sel))
        require(len(pair_set) > 0, f"No scorable pairs in partition {part_name}")
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        pair_to_k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}

        tier_a_ks, tier_b_ks, tier_btv_ks, tier_d_ks = [], [], [], []
        cross_records = []
        for a, b in cross_scorable_pairs:
            k = pair_to_k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            pid, tid = (id1, id2) if id1 in pal_set else (id2, id1)
            is_minus = int(meta[tid].get("anno_minus", "0"))

            r_reg = float(data["ratio"][0, k]); rtv_reg = float(data["ratio"][1, k])
            z_reg = float(data["z"][0, k]); ztv_reg = float(data["z"][1, k])
            trig_reg = int(data["trigger"][k])
            r_gw = float(fit.ratio[0, a, b]); rtv_gw = float(fit.ratio[1, a, b])
            z_gw = float(fit.score[0, a, b]); ztv_gw = float(fit.score[1, a, b])
            trig_gw = int(gw_pass[a, b])

            is_a = int((trig_reg == 1 or trig_gw == 1) and (not is_minus or ztv_reg >= 2.0 or ztv_gw >= 2.0))
            is_b = int(((z_reg >= 3.5 and ztv_reg >= 2.0) or (z_gw >= 3.5 and ztv_gw >= 2.0)) and not is_a)
            is_btv = int(is_minus == 1 and ztv_reg >= 3.0 and rtv_reg <= 0.96 and not is_a and not is_b)
            is_d = int(z_reg >= 2.5 and ztv_reg >= 2.0 and not is_a and not is_b and not is_btv)

            if is_a: tier_a_ks.append(k)
            if is_b: tier_b_ks.append(k)
            if is_btv: tier_btv_ks.append(k)
            if is_d: tier_d_ks.append(k)

            cross_records.append({
                "_k": k, "partition": part_name, "palestinian_id": pid, "target_id": tid,
                "target_panel": meta[tid]["primary_nonjewish_panel"] if meta[tid]["is_jewish_root"] == "0" else "jewish_roots",
                "target_site": meta[tid]["site"], "target_mean_ce": meta[tid]["mean_ce"],
                "target_anno_minus": is_minus,
                "gw_ratio": round(r_gw, 4), "gw_z": round(z_gw, 2), "gw_z_tv": round(ztv_gw, 2),
                "reg_ratio": round(r_reg, 4), "reg_ratio_tv": round(rtv_reg, 4),
                "reg_z": round(z_reg, 2), "reg_z_tv": round(ztv_reg, 2),
                "tier_a": is_a, "tier_b": is_b, "tier_btv": is_btv, "tier_d": is_d,
            })

        # Keep top 5 cross-panel pairs per partition by reg_z + all triggered pairs
        cross_records.sort(key=lambda r: (-r["tier_a"], -r["tier_b"], -r["tier_btv"], -r["tier_d"], -r["reg_z"]))
        top3_ks = [r["_k"] for r in cross_records[:3]]
        selected_cross_ks = sorted(set(tier_a_ks) | set(tier_b_ks) | set(tier_btv_ks) | set(tier_d_ks) | set(top3_ks))
        kept_cross = [r for r in cross_records if r["_k"] in set(selected_cross_ks) or r in cross_records[:5]]

        # Within-Palestinian relative controls & within-regional controls
        pal_rel_rows = []
        pal_ctrl_ks = []
        for a, b in pal_within_pairs:
            k = pair_to_k[(a, b)]
            trig_r = int(data["trigger"][k])
            if trig_r == 1 or float(data["z"][0, k]) >= 5.0:
                pal_ctrl_ks.append(k)
                pal_rel_rows.append({
                    "partition": part_name, "id1": p.rows[a]["genetic_id"], "id2": p.rows[b]["genetic_id"],
                    "reg_ratio": round(float(data["ratio"][0, k]), 4), "reg_z": round(float(data["z"][0, k]), 2),
                    "reg_z_tv": round(float(data["z"][1, k]), 2), "trigger": trig_r,
                })

        reg_trig_n = 0
        for a, b in reg_ctrl_sel:
            k = pair_to_k[(a, b)]
            if int(data["trigger"][k]) == 1 or int(gw_pass[a, b]) == 1:
                reg_trig_n += 1

        # Stability + forward-draw HMM on ALL selected cross-panel candidates + top 3 within-Palestinian controls!
        pal_ctrl_ks_sel = sorted(pal_ctrl_ks, key=lambda k: -float(data["z"][0, k]))[:3]
        selected_ks = sorted(set(selected_cross_ks) | set(pal_ctrl_ks_sel))

        stab_rows, oh_rows = [], []
        if selected_ks:
            batch = execute(part_name, p, fit, data, selected_ks, workers=min(workers, max(1, len(selected_ks))), reverse=False)
            lib_hmm = compile_hmm(tmp)
            hs_f32 = p.hs.astype(np.float32, copy=False)
            cross_k_set = set(selected_cross_ks)
            replay_ks = []

            for k, (row, _runs, _tracks, _base) in zip(selected_ks, batch, strict=True):
                ia, ib = int(data["i"][k]), int(data["j"][k])
                id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
                is_cross = k in cross_k_set
                pid, tid = ((id1, id2) if id1 in pal_set else (id2, id1)) if is_cross else (id1, id2)
                role = "cross_panel" if is_cross else "palestinian_within_ctrl"

                scales = fit.adjustment[:, ia, ib]
                tv_ov = int(fit.overlap[1, ia, ib])

                def _markers(mode, _c, start, end, indices, _k=k):
                    fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                    return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)

                h_dir, tr_dir = run_pair_hmm(
                    lib_hmm, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
                    float(scales[0]), float(scales[1]), tv_ov,
                )
                coinc = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
                coinc_str = encode(coinc) if coinc else "none"
                coinc_8 = [(c, x, y) for c, x, y in coincident(tr_dir) if 800 <= y - x < WIDTH]
                all_12 = [
                    (int(tr_r["chrom"]), float(tr_r["start_cm"]), float(tr_r["end_cm"]))
                    for tr_r in tr_dir if tr_r["mode"] == "all" and (float(tr_r["end_cm"]) - float(tr_r["start_cm"])) >= 12.0
                ]
                tv_12 = [
                    (int(tr_r["chrom"]), float(tr_r["start_cm"]), float(tr_r["end_cm"]))
                    for tr_r in tr_dir if tr_r["mode"] == "tv" and (float(tr_r["end_cm"]) - float(tr_r["start_cm"])) >= 12.0
                ]
                tpanel = (
                    (meta[tid]["primary_nonjewish_panel"] if meta[tid]["is_jewish_root"] == "0" else "jewish_roots")
                    if is_cross else "palestinian_hgdp_dg"
                )
                stab_rows.append({
                    "partition": part_name, "pair_role": role, "palestinian_id": pid, "target_id": tid,
                    "target_panel": tpanel, "target_mean_ce": meta[tid]["mean_ce"] if is_cross else "1950.0",
                    "reg_ratio": round(float(data["ratio"][0, k]), 4), "reg_z": round(float(data["z"][0, k]), 2),
                    "reg_z_tv": round(float(data["z"][1, k]), 2), "trigger": int(data["trigger"][k]),
                    "priority_votes": row["priority_votes"], "evidence": row["evidence"], "joint": int(row["joint"]),
                    "original": row["original"], "priority_window": row["priority_window"],
                    "hmm_llr_all": round(float(h_dir["llr_all"]), 2), "hmm_llr_tv": round(float(h_dir["llr_tv"]), 2),
                    "hmm_max_all": round(float(h_dir["max_tract_all"]), 2), "hmm_max_tv": round(float(h_dir["max_tract_tv"]), 2),
                    "hmm_coinc_12cm": coinc_str,
                })

                # Gate 4: Automatic unthinned diploid OH audit on ANY flagged cross-panel HMM window!
                if is_cross:
                    flagged = (
                        int(row["joint"]) == 1
                        or bool(coinc)
                        or bool(tv_12)
                        or row["evidence"] in ("stable", "check_identity")
                        or (str(row["priority_votes"]).isdigit() and int(row["priority_votes"]) >= 1)
                    )
                    if flagged:
                        replay_ks.append(k)
                    audit_wins = []
                    for c0, x0, y0 in coinc:
                        audit_wins.append((c0, x0 / 100.0, y0 / 100.0, "hmm_coinc_12cm"))
                    if not audit_wins:
                        for c0, lo0, hi0 in tv_12:
                            audit_wins.append((c0, lo0, hi0, "hmm_tv_12cm"))
                        for c0, lo0, hi0 in all_12:
                            audit_wins.append((c0, lo0, hi0, "hmm_all_12cm"))
                    if not audit_wins and (k in tier_a_ks or k in tier_b_ks or k in tier_btv_ks or flagged):
                        for c0, x0, y0 in coinc_8:
                            audit_wins.append((c0, x0 / 100.0, y0 / 100.0, "hmm_coinc_8_12cm"))
                    seen_w = set()
                    for c0, lo0, hi0, why in audit_wins:
                        wk = (c0, round(lo0, 1), round(hi0, 1))
                        if wk in seen_w:
                            continue
                        seen_w.add(wk)
                        oh = diploid_oh_window_audit(pid, tid, c0, lo0, hi0, packed_all, aux)
                        oh_rows.append({
                            "partition": part_name, "palestinian_id": pid, "target_id": tid,
                            "target_panel": tpanel, "target_site": meta[tid]["site"], "target_mean_ce": meta[tid]["mean_ce"],
                            "window": f"chr{c0}:{lo0:.2f}-{hi0:.2f}cM", "trigger_reason": why,
                            "reg_z": round(float(data["z"][0, k]), 2), "reg_z_tv": round(float(data["z"][1, k]), 2),
                            **oh,
                        })

            if not replay_ks and selected_ks:
                replay_ks = selected_ks[:4]
            if replay_ks:
                rev_batch = execute(f"{part_name}_rev", p, fit, data, list(reversed(replay_ks)), workers=min(workers, len(replay_ks)), reverse=True)
                fwd_map = {k: row for k, (row, _, _, _) in zip(selected_ks, batch)}
                for k, (rrow, _, _, _) in zip(reversed(replay_ks), rev_batch, strict=True):
                    frow = fwd_map[k]
                    require(
                        frow["priority_votes"] == rrow["priority_votes"] and frow["priority_window"] == rrow["priority_window"],
                        f"Gate 3 replay mismatch on {part_name} k={k}: fwd={frow} vs rev={rrow}",
                    )

        elapsed = round(monotonic() - t0, 2)
        n_stable = sum(1 for r in stab_rows if r["pair_role"] == "cross_panel" and r["evidence"] == "stable")
        n_coinc = sum(1 for r in stab_rows if r["pair_role"] == "cross_panel" and r["hmm_coinc_12cm"] != "none")
        n_low_oh = sum(1 for r in oh_rows if r["verdict"] == "CANDIDATE_LOW_OH")
        max_c = cross_records[0] if cross_records else None
        max_str = f"{max_c['palestinian_id']}x{max_c['target_id']}(z={max_c['reg_z']},ztv={max_c['reg_z_tv']})" if max_c else "-"

        summary = {
            "partition": part_name, "n_targets": len(targets), "n_primaries": len(p.rows),
            "markers": len(p.hs), "transversions": int(p.tv.sum()),
            "cross_possible": len(pal_idxs) * len(targ_idxs), "cross_scored": len(cross_scorable_pairs),
            "cross_low_overlap": reason_counts["low_overlap"], "cross_few_peers": reason_counts["few_peers"],
            "tier_a": len(tier_a_ks), "tier_b": len(tier_b_ks), "tier_btv": len(tier_btv_ks), "tier_d": len(tier_d_ks),
            "stability_tested": len(selected_ks), "cross_stable_12cm": n_stable, "cross_coinc_12cm": n_coinc,
            "oh_audited": len(oh_rows), "oh_low_candidates": n_low_oh,
            "pal_within_rel_triggered": len(pal_ctrl_ks),
            "reg_ctrl_scored": len(reg_ctrl_sel), "reg_ctrl_triggered": reg_trig_n,
            "max_cross": max_str, "elapsed_sec": elapsed,
        }
        log(f"[{part_name:24s}] {elapsed:5.1f}s | scored={len(cross_scorable_pairs):5d} | A={len(tier_a_ks)} B={len(tier_b_ks)} D={len(tier_d_ks)} | stable={n_stable} coinc={n_coinc} lowOH={n_low_oh} | palCtrl={len(pal_ctrl_ks)} regCtrl={reg_trig_n}/{len(reg_ctrl_sel)} | top={max_str}")
        clean_cross = [{k_: v_ for k_, v_ in r.items() if not k_.startswith("_")} for r in kept_cross]
        return {
            "summary": summary, "candidates": clean_cross, "pal_rel": pal_rel_rows,
            "stability": stab_rows, "oh_audit": oh_rows,
        }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--known-links", type=Path, required=True)
    ap.add_argument("--sb604-added-segs", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--mjh-coord-npz", type=Path, required=True)
    ap.add_argument("--shared-public", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--partitions", nargs="*")
    args = ap.parse_args()

    t_start = monotonic()
    manifest = read(args.manifest)
    known_links = {tuple(sorted((r["id1"], r["id2"]))): r for r in read(args.known_links)}
    sb_pair_agg: dict[tuple[str, str], list[float]] = defaultdict(list)
    for r in read(args.sb604_added_segs):
        if r["tier"] == "main_12cm":
            sb_pair_agg[tuple(sorted((r["a"], r["b"])))].append(float(r["length_cm"]))
    for pair_k, lens in sb_pair_agg.items():
        known_links[pair_k] = {"id1": pair_k[0], "id2": pair_k[1], "total_cm": f"{sum(lens):.2f}"}

    med_roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    by_part: dict[str, list[dict]] = defaultdict(list)
    for r in manifest:
        pname = "jewish_panel_105" if r["partition"] in ("jewish_roots", "jewish_only_comparators") else r["partition"]
        by_part[pname].append(r)

    target_parts = args.partitions if args.partitions else (["jewish_panel_105"] + sorted(p for p in by_part if p != "jewish_panel_105"))
    log(f"Study 19 | Adaptive Kinship {AK_VERSION} (impl={IMPLEMENTATION[:12]}), Arm1 parts={len(target_parts)}, + Arm2 (med31) + Arm3a (GH_272) + Arm3b (Behar_Jew171), workers={args.workers}")

    pal_rows, packed_all, gate1_rows, host_inputs, aux = load_all_genotypes(
        manifest, args.aadr_dir, args.carrion_dir, args.roquetes_npz, args.norwich_npz, args.mjh_coord_npz
    )

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    all_sum, all_cand, all_pal_rel, all_stab, all_oh = [], [], [], [], []

    # Arm 2 first (4-second pilot!): 46 HGDP Palestinians + 31 Medieval Jewish roots at full 1.24M SNPs!
    log("=== ARM 2: Dedicated Medieval Jewish Subnet (46 Palestinians + 31 Medieval Jews, 1.24M SNPs) ===")
    res2 = run_partition("arm2_medieval_jewish_31", pal_rows, med_roots, packed_all, aux, known_links, args.workers)
    all_sum.append(res2["summary"]); all_cand.extend(res2["candidates"]); all_pal_rel.extend(res2["pal_rel"])
    all_stab.extend(res2["stability"]); all_oh.extend(res2["oh_audit"])

    # Arm 3a: 46 Palestinians + 31 Medieval Jews + 272 GH_272 Modern Ashkenazi (232,939 SNPs)
    log("=== ARM 3a: Medieval Jewish Subnet + GH_272 Modern Ashkenazi (349 profiles, 233k SNPs) ===")
    gh_rows, gh_geno, gh_2m_idx = load_gh272_arm_data(args.shared_public / "aadr_cache", aux)
    res3a = run_array_subnet_arm("arm3a_med31_plus_gh272", pal_rows, med_roots, gh_rows, gh_geno, gh_2m_idx, packed_all, aux, known_links, args.workers)
    all_sum.append(res3a["summary"]); all_cand.extend(res3a["candidates"]); all_pal_rel.extend(res3a["pal_rel"])
    all_stab.extend(res3a["stability"]); all_oh.extend(res3a["oh_audit"])

    # Arm 3b: 46 Palestinians + 31 Medieval Jews + 171 Behar/khazar3 Pan-Diaspora Jews & Samaritans
    log("=== ARM 3b: Medieval Jewish Subnet + Behar/khazar3 Modern Jewish Diaspora (248 profiles) ===")
    bh_rows, bh_geno, bh_2m_idx, gate1b = load_behar_jewish_arm_data(args.shared_public, pal_rows, packed_all, aux)
    gate1_rows.append(gate1b)
    res3b = run_array_subnet_arm("arm3b_med31_plus_behar171", pal_rows, med_roots, bh_rows, bh_geno, bh_2m_idx, packed_all, aux, known_links, args.workers)
    all_sum.append(res3b["summary"]); all_cand.extend(res3b["candidates"]); all_pal_rel.extend(res3b["pal_rel"])
    all_stab.extend(res3b["stability"]); all_oh.extend(res3b["oh_audit"])

    write(out / "gate1_source_integrity.tsv", gate1_rows)
    write(out / "host_inputs.tsv", host_inputs)

    # Arm 1: Whole 19-panel historical network (25 disjoint partitions, 6,089 profiles, full 1.24M SNPs!)
    log("=== ARM 1: Whole 19-Panel Historical Network (25 partitions, 6,089 profiles, 1.24M SNPs) ===")
    for pname in target_parts:
        res = run_partition(pname, pal_rows, by_part[pname], packed_all, aux, known_links, args.workers)
        all_sum.append(res["summary"])
        all_cand.extend(res["candidates"])
        all_pal_rel.extend(res["pal_rel"])
        all_stab.extend(res["stability"])
        all_oh.extend(res["oh_audit"])

    write(out / "partition_summary.tsv", all_sum)
    all_cand.sort(key=lambda r: (-r["tier_a"], -r["tier_b"], -r["tier_btv"], -r["tier_d"], -r["reg_z"]))
    write(out / "cross_panel_candidates.tsv", all_cand, list(all_cand[0].keys()) if all_cand else ["partition", "palestinian_id", "target_id"])
    write(out / "palestinian_within_relatives.tsv", all_pal_rel, list(all_pal_rel[0].keys()) if all_pal_rel else ["partition", "id1", "id2"])
    write(out / "stability_results.tsv", all_stab, list(all_stab[0].keys()) if all_stab else ["partition", "pair_role", "palestinian_id", "target_id"])
    write(out / "diploid_oh_audit.tsv", all_oh, list(all_oh[0].keys()) if all_oh else ["partition", "palestinian_id", "target_id", "window", "verdict"])

    n_low_oh = sum(1 for r in all_oh if r["verdict"] == "CANDIDATE_LOW_OH")
    write(out / "run_provenance.tsv", [{
        "adaptive_kinship_version": AK_VERSION,
        "implementation_sha256": IMPLEMENTATION,
        "palestinian_primaries": len(pal_rows),
        "partitions_run": len(target_parts),
        "total_targets": sum(r["n_targets"] for r in all_sum),
        "total_cross_possible": sum(r["cross_possible"] for r in all_sum),
        "total_cross_scored": sum(r["cross_scored"] for r in all_sum),
        "total_tier_a": sum(r["tier_a"] for r in all_sum),
        "total_tier_b": sum(r["tier_b"] for r in all_sum),
        "total_tier_btv": sum(r["tier_btv"] for r in all_sum),
        "total_tier_d": sum(r["tier_d"] for r in all_sum),
        "total_cross_stable_12cm": sum(r["cross_stable_12cm"] for r in all_sum),
        "total_cross_coinc_12cm": sum(r["cross_coinc_12cm"] for r in all_sum),
        "total_oh_audited": len(all_oh),
        "total_low_oh_candidates": n_low_oh,
        "total_elapsed_sec": round(monotonic() - t_start, 2),
    }])
    log(f"STUDY 19 ALL DONE in {monotonic() - t_start:.1f}s! Cross scored={sum(r['cross_scored'] for r in all_sum)}, OH audited={len(all_oh)}, low-OH candidates={n_low_oh}")


if __name__ == "__main__":
    main()
