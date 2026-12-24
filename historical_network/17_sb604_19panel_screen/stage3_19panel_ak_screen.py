#!/usr/bin/env python3
"""Stage 3: Unified nineteen-panel cross-panel Adaptive Kinship 0.2.0 screen on geekom.

Screens all 31 medieval Jewish roots (22 Erfurt, 6 Tarrega, 3 clean damage-masked Norwich
including newly recovered SB604.SG) against all 6,058 non-root historical profiles across
25 disjoint regional/temporal partitions (187,798 cross-panel pairs) covering all 19 main
panels in genetic-networks/current/ (release ef9e070).

Upgrades over Study 16:
  - Includes SB604.SG (norwich_3_clean_2m.npz) as 31st medieval Jewish root + Gate 1 check.
  - Covers all 4 newly added panels (aegean_anatolia_ba, iron_age_nw_europe,
    medieval_mediterranean up to 1850 CE, medieval_nw_europe up to 1821 CE) plus re-screens
    all 14 earlier external panels and jewish_only_comparators with SB604.SG included.
  - Keeps damage="0" inside Adaptive Kinship so untreated ds.minus/ss.minus libraries are
    scored rather than skipped, with dedicated Tier B_tv triggering (anno_minus==1 and
    reg_z_tv>=3.0, reg_ratio_tv<=0.96) and TV-HMM >=12 cM auditing.
  - Automatically runs unthinned marker + GP >= 0.99 diploid opposite-homozygote (OH)
    verification against ancibd_h5_35 (which includes SB604.SG) on every flagged window.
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

EXPLORATORY_BENCHMARKS = {
    tuple(sorted(("I13869.AG", "I12991.AG"))),
    tuple(sorted(("I14741.AG.TW", "R51.SG"))),
    tuple(sorted(("ROQ3", "R32.SG"))),
    tuple(sorted(("I14852.AG.TW", "I7833.AG"))),
}

CORE_JEWISH_CONTROLS = [
    tuple(sorted(("I14850.AG", "I14853.AG"))),
    tuple(sorted(("I14852.AG.TW", "ROQ7"))),
    tuple(sorted(("SB604.SG", "SB676.SG"))),
    tuple(sorted(("SB604.SG", "SB605.SG"))),
    tuple(sorted(("SB604.SG", "I14897.AG.TW"))),
    tuple(sorted(("ROQ13", "ROQ2"))),
    tuple(sorted(("I13863.AG.TW", "I14851.AG"))),
    tuple(sorted(("I14741.AG.TW", "I14903.AG"))),
    tuple(sorted(("SB605.SG", "SB676.SG"))),
]

DIRECT_TO_H5 = {
    "I14738.SG": "I14738.AG",
    "I14740.SG": "I14740.AG",
    "I14847.SG": "I14847.AG",
}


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


def stream_tgeno_rows(geno_zst: Path, n_ind: int, n_snp: int, row_to_id: dict[int, str]) -> dict[str, np.ndarray]:
    t0 = monotonic()
    size = (n_snp + 3) // 4
    max_row = max(row_to_id)
    out: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        require(hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp, f"Unexpected TGENO header: {hdr}")
        for i in range(max_row + 1):
            buf = proc.stdout.read(size)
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
) -> tuple[dict[str, np.ndarray], dict]:
    t0 = monotonic()
    pos_2m_only = {(c, bp): (idx, a1, a2) for (c, bp, a1, a2), idx in pos_2m_alleles.items()}
    src_idx, dst_idx = [], []
    same_pol = flip_pol = miss_pol = 0
    n_c_snp = 0
    with (carrion_dir / "Roman_Visigoth_Iberia.snp").open() as f:
        for i, line in enumerate(f):
            p = line.split()
            n_c_snp += 1
            c = int(p[1])
            if not (1 <= c <= 22):
                continue
            bp, a1, a2 = int(p[3]), p[4], p[5]
            hit = pos_2m_only.get((c, bp))
            if hit is None:
                miss_pol += 1
            elif (a1, a2) == (hit[1], hit[2]):
                same_pol += 1
                src_idx.append(i)
                dst_idx.append(hit[0])
            elif (a1, a2) == (hit[2], hit[1]):
                flip_pol += 1
            else:
                miss_pol += 1
    require(flip_pol == 0, f"Unexpected Carrión polarity flips: {flip_pol}")
    require(same_pol >= 700000, f"Unexpectedly few Carrión matched SNPs: {same_pol}")
    src_arr = np.array(src_idx, dtype=np.int64)
    dst_arr = np.array(dst_idx, dtype=np.int64)

    ind_rows = [l.split() for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    n_c_ind = len(ind_rows)
    rlen_c = max(48, (n_c_ind + 3) // 4)
    raw = np.fromfile(carrion_dir / "Roman_Visigoth_Iberia.geno", dtype=np.uint8)
    require(bytes(raw[:4]) == b"GENO", "Bad Carrión GENO header")
    mat = raw[rlen_c:].reshape(n_c_snp, rlen_c)

    sel = np.array([ridx for _, ridx in wanted_ids], dtype=np.int64)
    b_idx = sel // 4
    b_shf = (6 - 2 * (sel % 4)).astype(np.uint8)
    full = np.full((len(sel), n_2m), 3, dtype=np.uint8)
    for k0 in range(0, len(src_arr), 65536):
        k1 = min(len(src_arr), k0 + 65536)
        sub = mat[src_arr[k0:k1]][:, b_idx]
        codes = (sub >> b_shf[None, :]) & 3
        full[:, dst_arr[k0:k1]] = codes.T

    packed = pack_rows_to_bytes(full)
    out = {gid: packed[pos].copy() for pos, (gid, _) in enumerate(wanted_ids)}
    stats = {"same_pol": same_pol, "flip_pol": flip_pol, "miss_pol": miss_pol, "n_loaded": len(out)}
    log(f"Loaded & packed {len(out)} Carrión profiles onto {same_pol:,} AADR 2M SNPs (0 flips) in {monotonic() - t0:.1f}s")
    return out, stats


def load_all_genotypes(
    manifest: list[dict],
    aadr_dir: Path,
    carrion_dir: Path,
    roquetes_npz: Path,
    norwich_npz: Path,
    mjh_coord_npz: Path,
) -> tuple[dict[str, np.ndarray], list[dict], list[dict], dict]:
    aadr_snp = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = aadr_dir / "2M.geno.zst"

    pos_2m: dict[tuple[int, int], int] = {}
    pos_2m_alleles: dict[tuple[int, int, str, str], int] = {}
    snp_chr, snp_bp, snp_cm, snp_a1, snp_a2 = [], [], [], [], []
    snp_is_tv = []
    snp_sub_cls = []
    n_2m = 0
    with aadr_snp.open() as f:
        for i, line in enumerate(f):
            p = line.split()
            c, cm_v, bp, a1, a2 = int(p[1]), float(p[2]) * 100.0, int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            pos_2m_alleles[(c, bp, a1, a2)] = i
            snp_chr.append(c)
            snp_bp.append(bp)
            snp_cm.append(cm_v)
            snp_a1.append(a1)
            snp_a2.append(a2)
            ab = a1 + a2
            is_ts = ab in ("AG", "GA", "CT", "TC")
            snp_is_tv.append(not is_ts)
            if ab in ("CT", "TC"):
                snp_sub_cls.append("CT")
            elif ab in ("AG", "GA"):
                snp_sub_cls.append("GA")
            elif ab in ("AT", "TA"):
                snp_sub_cls.append("AT")
            elif ab in ("CG", "GC"):
                snp_sub_cls.append("CG")
            elif ab in ("AC", "CA"):
                snp_sub_cls.append("AC")
            elif ab in ("GT", "TG"):
                snp_sub_cls.append("GT")
            else:
                snp_sub_cls.append("OTHER")
            n_2m += 1
    snp_is_tv_arr = np.array(snp_is_tv, dtype=bool)
    snp_sub_cls_arr = np.array(snp_sub_cls)
    snp_chr_arr = np.array(snp_chr, dtype=np.int16)
    snp_bp_arr = np.array(snp_bp, dtype=np.int32)
    snp_cm_arr = np.array(snp_cm, dtype=np.float64)

    aadr_ind_list = [l.split()[0] for l in aadr_ind.open() if l.strip()]
    aadr_map = {x: i for i, x in enumerate(aadr_ind_list)}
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

    aadr_rows_to_stream: dict[int, str] = {}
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
            raise RuntimeError(f"Unmapped profile: {gid} ({mid})")

    # Stream raw AADR Norwich rows for Gate 1 polarity audit across ALL 3 Norwich roots
    raw_nor_probe_rows = {aadr_map[gid]: f"RAW_AADR::{gid}" for gid in ("SB605.SG", "SB676.SG", "SB604.SG")}
    combined_stream = dict(aadr_rows_to_stream)
    combined_stream.update(raw_nor_probe_rows)

    packed_all = stream_tgeno_rows(aadr_geno, len(aadr_ind_list), n_2m, combined_stream)
    raw_aadr_norwich = {gid: packed_all.pop(f"RAW_AADR::{gid}") for gid in ("SB605.SG", "SB676.SG", "SB604.SG")}

    car_packed, car_stats = load_carrion_2m(carrion_dir, pos_2m_alleles, n_2m, car_wanted)
    packed_all.update(car_packed)

    roq_full = np.full((len(roq_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(roq_wanted):
        g = roq["merged_geno"][roq_map[gid]]
        require(set(np.unique(g)).issubset({0, 1, 2, 3}), f"Unexpected ROQ values for {gid}")
        roq_full[pos, mjh_to_2m] = g
    roq_packed = pack_rows_to_bytes(roq_full)
    for pos, gid in enumerate(roq_wanted):
        packed_all[gid] = roq_packed[pos].copy()

    nor_full = np.full((len(nor_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(nor_wanted):
        g = nor["geno"][nor_map[gid]]
        require(set(np.unique(g)).issubset({0, 1, 2, 3}), f"Unexpected Norwich values for {gid}")
        nor_full[pos, mjh_to_2m] = g
    nor_packed = pack_rows_to_bytes(nor_full)
    for pos, gid in enumerate(nor_wanted):
        packed_all[gid] = nor_packed[pos].copy()

    require(len(packed_all) == len(manifest) == 6089, f"Expected 6,089 packed profiles, got {len(packed_all)}")

    # === GATE 1: Polarity & Source Integrity ===
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    gate1_rows = []
    gate1_rows.append({
        "check": "manifest_coverage",
        "metric": f"aadr={len(aadr_rows_to_stream)},carrion={len(car_wanted)},roquetes={len(roq_wanted)},norwich_clean2m={len(nor_wanted)}",
        "value": len(packed_all),
        "threshold": "6089",
        "passed": int(len(packed_all) == 6089),
    })
    gate1_rows.append({
        "check": "carrion_polarity_flips",
        "metric": f"same_pol={car_stats['same_pol']},miss={car_stats['miss_pol']}",
        "value": car_stats["flip_pol"],
        "threshold": "0",
        "passed": int(car_stats["flip_pol"] == 0 and car_stats["same_pol"] >= 700000),
    })

    for gid in ("SB605.SG", "SB676.SG", "SB604.SG"):
        g_clean = unpack_single(packed_all[gid], n_2m, lut)
        g_raw = unpack_single(raw_aadr_norwich[gid], n_2m, lut)
        ok_all = (g_clean <= 2) & (g_raw <= 2)
        ok_tv = ok_all & snp_is_tv_arr
        conc_all = float((g_clean[ok_all] == g_raw[ok_all]).mean())
        conc_tv = float((g_clean[ok_tv] == g_raw[ok_tv]).mean())
        ok_pass = int(conc_all >= 0.90 and conc_tv >= 0.88)
        require(bool(ok_pass), f"Gate 1 Norwich polarity check failed for {gid}: all={conc_all:.4f}, tv={conc_tv:.4f}")
        gate1_rows.append({
            "check": f"norwich_clean2m_vs_aadr_{gid}",
            "metric": f"n_all={int(ok_all.sum())},n_tv={int(ok_tv.sum())},conc_all={conc_all:.6f}",
            "value": round(conc_tv, 6),
            "threshold": ">=0.880000",
            "passed": ok_pass,
        })

    g_erf = unpack_single(packed_all["I14852.AG.TW"], n_2m, lut)
    g_roq = unpack_single(packed_all["ROQ7"], n_2m, lut)
    ok_er = (g_erf <= 2) & (g_roq <= 2) & snp_is_tv_arr
    xa, xb = g_erf[ok_er] * 0.5, g_roq[ok_er] * 0.5
    mm_same = float((xa + xb - 2.0 * xa * xb).mean())
    mm_flip = float((xa + (1.0 - xb) - 2.0 * xa * (1.0 - xb)).mean())
    ok_roq = int(mm_same < 0.25 and mm_flip > 0.60)
    require(bool(ok_roq), f"Gate 1 ROQ7 polarity failed: mm_same={mm_same:.4f}, mm_flip={mm_flip:.4f}")
    gate1_rows.append({
        "check": "tarrega_roq7_vs_erfurt_i14852_tv_mismatch",
        "metric": f"n_tv={int(ok_er.sum())},mm_if_flipped={mm_flip:.6f}",
        "value": round(mm_same, 6),
        "threshold": "<0.250000",
        "passed": ok_roq,
    })

    host_inputs = []
    for label, path in [
        ("AADR_v66p1/2M.geno.zst", aadr_geno),
        ("AADR_v66p1/v66.p1_2M_compatibility.aadr.patch.PUB.ind", aadr_ind),
        ("AADR_v66p1/v66.p1_2M_compatibility.aadr.patch.PUB.snp", aadr_snp),
        ("CarrionCell2026/Roman_Visigoth_Iberia.geno", carrion_dir / "Roman_Visigoth_Iberia.geno"),
        ("CarrionCell2026/Roman_Visigoth_Iberia.ind", carrion_dir / "Roman_Visigoth_Iberia.ind"),
        ("CarrionCell2026/Roman_Visigoth_Iberia.snp", carrion_dir / "Roman_Visigoth_Iberia.snp"),
        ("Tarrega_PRJEB107193/roquetes_11_called.npz", roquetes_npz),
        ("Norwich_PRJEB55223/norwich_3_clean_2m.npz", norwich_npz),
    ]:
        host_inputs.append({
            "input_id": label, "role": "genotype_archive",
            "size_bytes": path.stat().st_size, "sha256": digest(path),
        })

    aux = {
        "n_2m": n_2m, "aadr_snp": aadr_snp, "snp_sha": digest(aadr_snp),
        "snp_is_tv": snp_is_tv_arr, "snp_sub_cls": snp_sub_cls_arr,
        "snp_chr": snp_chr_arr, "snp_bp": snp_bp_arr, "snp_cm": snp_cm_arr,
        "snp_a1": snp_a1, "snp_a2": snp_a2, "pos_2m": pos_2m,
        "mjh_to_2m": mjh_to_2m, "lut": lut,
    }
    log("Gate 1 PASSED:", [(r["check"], r["value"]) for r in gate1_rows])
    return packed_all, gate1_rows, host_inputs, aux


def unthinned_window_audit(p, fit, data, k: int, packed_all: dict[str, np.ndarray], aux: dict, part_name: str, window_str: str, trigger_reason: str) -> dict:
    i, j = int(data["i"][k]), int(data["j"][k])
    id1, id2 = p.rows[i]["genetic_id"], p.rows[j]["genetic_id"]
    n_2m, lut = aux["n_2m"], aux["lut"]
    ga = unpack_single(packed_all[id1], n_2m, lut)
    gb = unpack_single(packed_all[id2], n_2m, lut)
    ok = (ga <= 2) & (gb <= 2)
    xa, xb = ga[ok] * 0.5, gb[ok] * 0.5
    mm = xa + xb - 2.0 * xa * xb
    cls_ok = aux["snp_sub_cls"][ok]

    sub_rates = {}
    for cl in ("CT", "GA", "AT", "CG", "AC", "GT"):
        m = cls_ok == cl
        sub_rates[f"mm_{cl}"] = round(float(mm[m].mean()), 5) if m.sum() >= 50 else "NA"

    chr_vals = profile(p, fit, i, j)
    finite_vals = [v for v in chr_vals if v is not None]

    win_metrics = {
        "win_chrom": "", "win_lo_cm": "", "win_hi_cm": "",
        "win_all_n": "NA", "win_all_ratio": "NA",
        "win_tv_n": "NA", "win_tv_ratio": "NA",
    }
    if window_str and window_str not in ("-", "NA", "none") and ":" in window_str:
        first_w = window_str.split(";")[0]
        c_str, rng_str = first_w.split(":")
        c_num = int(c_str.replace("chr", ""))
        lo_cm, hi_cm = map(float, rng_str.split("-"))
        win_metrics["win_chrom"] = c_num
        win_metrics["win_lo_cm"] = lo_cm
        win_metrics["win_hi_cm"] = hi_cm
        wmask = (p.chrom == c_num) & (p.cm >= lo_cm) & (p.cm <= hi_cm) & (p.g[i] != 3) & (p.g[j] != 3)
        if wmask.sum() >= 20:
            x1, x2 = p.g[i, wmask] * 0.5, p.g[j, wmask] * 0.5
            d_w = x1 + x2 - 2.0 * x1 * x2
            e_w = p.hs[wmask] * float(fit.predictions[(c_num - 1) % 3, 0, i, j])
            win_metrics["win_all_n"] = int(wmask.sum())
            win_metrics["win_all_ratio"] = round(float(d_w.sum() / max(1e-6, e_w.sum())), 5)
            tvm = wmask & p.tv
            if tvm.sum() >= 10:
                t1, t2 = p.g[i, tvm] * 0.5, p.g[j, tvm] * 0.5
                d_t = t1 + t2 - 2.0 * t1 * t2
                e_t = p.hs[tvm] * float(fit.predictions[(c_num - 1) % 3, 1, i, j])
                win_metrics["win_tv_n"] = int(tvm.sum())
                win_metrics["win_tv_ratio"] = round(float(d_t.sum() / max(1e-6, e_t.sum())), 5)

    return {
        "partition": part_name, "trigger_reason": trigger_reason,
        "id1": id1, "id2": id2, "window": window_str,
        "obs_chrs": len(finite_vals),
        "min_chr_ratio": round(min(finite_vals), 5) if finite_vals else "NA",
        "med_chr_ratio": round(float(np.median(finite_vals)), 5) if finite_vals else "NA",
        **sub_rates, **win_metrics,
    }


def run_diploid_oh_audits(h5_python: Path, h5_dir: Path, followup_rows: list[dict], packed_all: dict[str, np.ndarray], aux: dict, root_set: set[str]) -> list[dict]:
    """Run GP >= 0.99 diploid opposite-homozygote (OH) check on every flagged cross-panel window."""
    if not followup_rows:
        return []
    # Build JSON payload for h5_python helper (runs in .venv_study3 which has h5py)
    queries = []
    with TemporaryDirectory(prefix="s17_oh_") as td:
        tmp = Path(td)
        for idx_q, fr in enumerate(followup_rows):
            if fr["win_chrom"] == "":
                continue
            rid = fr["id1"] if fr["id1"] in root_set else fr["id2"]
            tid = fr["id2"] if fr["id1"] in root_set else fr["id1"]
            h5_rid = DIRECT_TO_H5.get(rid, rid)
            ch = int(fr["win_chrom"])
            lo_cm, hi_cm = float(fr["win_lo_cm"]), float(fr["win_hi_cm"])
            # Extract target genotypes on this chromosome
            ch_mask = aux["snp_chr"] == ch
            g_t = unpack_single(packed_all[tid], aux["n_2m"], aux["lut"])[ch_mask]
            np.savez(
                tmp / f"q_{idx_q}.npz",
                bp=aux["snp_bp"][ch_mask],
                g=g_t,
                a1=np.array([aux["snp_a1"][x] for x in np.flatnonzero(ch_mask)]),
                a2=np.array([aux["snp_a2"][x] for x in np.flatnonzero(ch_mask)]),
            )
            queries.append({
                "idx": idx_q, "partition": fr["partition"], "root_id": rid, "h5_root": h5_rid,
                "target_id": tid, "chrom": ch, "lo_cm": lo_cm, "hi_cm": hi_cm,
                "window": fr["window"], "trigger_reason": fr["trigger_reason"],
                "win_all_ratio": fr["win_all_ratio"], "win_tv_ratio": fr["win_tv_ratio"],
                "npz": str(tmp / f"q_{idx_q}.npz"),
            })
        if not queries:
            return []
        q_json = tmp / "queries.json"
        q_json.write_text(json.dumps(queries), encoding="utf-8")
        out_json = tmp / "results.json"
        helper_code = r'''
import json, sys, h5py, numpy as np
from pathlib import Path
h5_dir = Path(sys.argv[1])
queries = json.loads(Path(sys.argv[2]).read_text())
out = []
for q in queries:
    with h5py.File(h5_dir / f"ch{q['chrom']}.h5", "r") as h:
        samples = [s.decode() if isinstance(s, bytes) else s for s in h["samples"][:]]
        if q["h5_root"] not in samples:
            out.append({
                "partition": q["partition"], "root_id": q["root_id"], "target_id": q["target_id"],
                "window": q["window"], "trigger_reason": q["trigger_reason"],
                "win_all_ratio": q["win_all_ratio"], "win_tv_ratio": q["win_tv_ratio"],
                "in_hom_n": 0, "in_oh_pct": "NA", "out_hom_n": 0, "out_oh_pct": "NA",
                "in_tv_hom_n": 0, "in_tv_oh_pct": "NA", "out_tv_hom_n": 0, "out_tv_oh_pct": "NA",
                "verdict": "ROOT_NOT_IN_H5",
            })
            continue
        ri = samples.index(q["h5_root"])
        pos = h["variants/POS"][:]
        cm = h["variants/MAP"][:] * 100.0
        ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["variants/REF"][:]])
        alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["variants/ALT"][:]])
        gp = h["calldata/GP"][:, ri, :]
    gt = gp.argmax(axis=1)
    max_gp = gp.max(axis=1)
    hom_mask = (max_gp >= 0.99) & ((gt == 0) | (gt == 2))
    z = np.load(q["npz"], allow_pickle=True)
    t_bp, t_g, t_a1, t_a2 = z["bp"], z["g"], z["a1"], z["a2"]
    bp_to_t = {int(b): i for i, b in enumerate(t_bp)}
    in_all = in_oh = out_all = out_oh = 0
    in_tv = in_tv_oh = out_tv = out_tv_oh = 0
    for idx_h in np.flatnonzero(hom_mask):
        ti = bp_to_t.get(int(pos[idx_h]))
        if ti is None:
            continue
        gv = int(t_g[ti])
        if gv not in (0, 2):
            continue
        # Match allele polarity: AADR 2M encodes dosage of a1 (2 = a1/a1, 0 = a2/a2); H5 encodes dosage of ALT (2 = ALT/ALT, 0 = REF/REF)
        a1, a2 = str(t_a1[ti]), str(t_a2[ti])
        r_b, al_b = str(ref[idx_h]), str(alt[idx_h])
        if (a1, a2) == (al_b, r_b):
            t_alt = gv
        elif (a1, a2) == (r_b, al_b):
            t_alt = 2 - gv
        else:
            continue
        is_oh = int(abs(int(gt[idx_h]) - t_alt) == 2)
        is_tv = int("".join(sorted((r_b, al_b))) not in ("AG", "CT"))
        inside = (q["lo_cm"] <= float(cm[idx_h]) <= q["hi_cm"])
        if inside:
            in_all += 1; in_oh += is_oh
            if is_tv: in_tv += 1; in_tv_oh += is_oh
        else:
            out_all += 1; out_oh += is_oh
            if is_tv: out_tv += 1; out_tv_oh += is_oh
    in_rate = round(100.0 * in_oh / max(1, in_all), 3)
    out_rate = round(100.0 * out_oh / max(1, out_all), 3)
    in_tv_rate = round(100.0 * in_tv_oh / max(1, in_tv), 3)
    out_tv_rate = round(100.0 * out_tv_oh / max(1, out_tv), 3)
    verdict = "CANDIDATE_LOW_OH" if (in_tv >= 30 and in_tv_rate < 0.5 * out_tv_rate and in_rate < 0.5 * out_rate) else "REJECTED_HIGH_OH"
    out.append({
        "partition": q["partition"], "root_id": q["root_id"], "target_id": q["target_id"],
        "window": q["window"], "trigger_reason": q["trigger_reason"],
        "win_all_ratio": q["win_all_ratio"], "win_tv_ratio": q["win_tv_ratio"],
        "in_hom_n": in_all, "in_oh_pct": in_rate, "out_hom_n": out_all, "out_oh_pct": out_rate,
        "in_tv_hom_n": in_tv, "in_tv_oh_pct": in_tv_rate, "out_tv_hom_n": out_tv, "out_tv_oh_pct": out_tv_rate,
        "verdict": verdict,
    })
Path(sys.argv[3]).write_text(json.dumps(out))
'''
        helper_py = tmp / "oh_helper.py"
        helper_py.write_text(helper_code, encoding="utf-8")
        subprocess.run([str(h5_python), "-B", str(helper_py), str(h5_dir), str(q_json), str(out_json)], check=True)
        return json.loads(out_json.read_text(encoding="utf-8"))


def run_partition(
    part_name: str,
    jewish_roots: list[dict],
    targets: list[dict],
    packed_all: dict[str, np.ndarray],
    aux: dict,
    tier_c_map: dict[tuple[str, str], str],
    known_links: dict[tuple[str, str], dict],
    workers: int,
) -> dict:
    t0 = monotonic()
    roster_rows = sorted(jewish_roots, key=lambda r: r["genetic_id"]) + sorted(targets, key=lambda r: r["genetic_id"])
    root_set = {r["genetic_id"] for r in jewish_roots}
    meta = {r["genetic_id"]: r for r in roster_rows}

    with TemporaryDirectory(prefix=f"ak19_{part_name}_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "roster.tsv"
        # Keep damage="0" so untreated ds.minus/ss.minus libraries are scored (not dropped with reason=5)
        write(
            roster_tsv,
            [
                {
                    "genetic_id": r["genetic_id"],
                    "master_id": r["master_id"],
                    "role": "PRIMARY",
                    "damage": "0",
                }
                for r in roster_rows
            ],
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
        root_idxs = [gid_to_idx[r["genetic_id"]] for r in jewish_roots]
        targ_idxs = [gid_to_idx[r["genetic_id"]] for r in targets]

        reason_counts = Counter()
        cross_scorable_pairs = []
        for ri in root_idxs:
            for ti in targ_idxs:
                a, b = (ri, ti) if ri < ti else (ti, ri)
                rc = int(fit.reason[a, b])
                reason_counts[REASONS[rc]] += 1
                if rc == 0:
                    cross_scorable_pairs.append((a, b))

        jew_ctrl_pairs = []
        reg_ctrl_pairs = []
        for (id1, id2), lrec in known_links.items():
            if id1 in gid_to_idx and id2 in gid_to_idx:
                i1, i2 = sorted((gid_to_idx[id1], gid_to_idx[id2]))
                if int(fit.reason[i1, i2]) != 0:
                    continue
                if id1 in root_set and id2 in root_set:
                    jew_ctrl_pairs.append((i1, i2))
                elif id1 not in root_set and id2 not in root_set:
                    reg_ctrl_pairs.append((i1, i2, float(lrec["total_cm"])))
        reg_ctrl_pairs.sort(key=lambda x: (-x[2], x[0], x[1]))
        reg_ctrl_sel = [(i1, i2) for i1, i2, _ in reg_ctrl_pairs[:50]]

        pair_set = sorted(set(cross_scorable_pairs) | set(jew_ctrl_pairs) | set(reg_ctrl_sel))
        require(len(pair_set) > 0, f"No scorable pairs in partition {part_name}")
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        pair_to_k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}

        gw_pass = passes(fit.score, fit.ratio)
        tier_a_ks, tier_b_ks, tier_btv_ks, tier_c_ks, bench_ks = [], [], [], [], []
        cross_records = []
        max_sb604_z = -99.0
        max_sb604_pair = "-"

        for a, b in cross_scorable_pairs:
            k = pair_to_k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
            key_sorted = tuple(sorted((rid, tid)))
            is_minus = int(meta[tid]["anno_minus"])

            r_reg = float(data["ratio"][0, k])
            rtv_reg = float(data["ratio"][1, k])
            z_reg = float(data["z"][0, k])
            ztv_reg = float(data["z"][1, k])
            trig_reg = int(data["trigger"][k])

            r_gw = float(fit.ratio[0, a, b])
            rtv_gw = float(fit.ratio[1, a, b])
            z_gw = float(fit.score[0, a, b])
            ztv_gw = float(fit.score[1, a, b])
            trig_gw = int(gw_pass[a, b])

            if rid == "SB604.SG" and z_reg > max_sb604_z:
                max_sb604_z = z_reg
                max_sb604_pair = f"{tid}(z={z_reg:.2f},ztv={ztv_reg:.2f})"

            is_a = int((trig_reg == 1 or trig_gw == 1) and (not is_minus or ztv_reg >= 2.0 or ztv_gw >= 2.0))
            is_b = int((not is_a) and ((z_reg >= 3.5 and ztv_reg >= 2.0) or (z_gw >= 3.5 and ztv_gw >= 2.0)))
            is_btv = int((not is_a) and (not is_b) and is_minus == 1 and ((ztv_reg >= 3.0 and rtv_reg <= 0.96) or (ztv_gw >= 3.0 and rtv_gw <= 0.96)))
            lin_reason = tier_c_map.get((rid, tid), "")
            is_c = int(bool(lin_reason))
            is_bench = int(key_sorted in EXPLORATORY_BENCHMARKS)

            if is_a:
                tier_a_ks.append(k)
            if is_b:
                tier_b_ks.append(k)
            if is_btv:
                tier_btv_ks.append(k)
            if is_c:
                tier_c_ks.append(k)
            if is_bench:
                bench_ks.append(k)

            if is_a or is_b or is_btv or is_c or is_bench or (z_reg >= 2.5 and ztv_reg >= 1.0) or (is_minus and ztv_reg >= 2.5):
                cross_records.append({
                    "_k": k, "_is_a": is_a, "_is_b": is_b, "_is_btv": is_btv, "_is_c": is_c, "_is_bench": is_bench,
                    "partition": part_name, "root_id": rid, "target_id": tid,
                    "target_panel": meta[tid]["primary_nonjewish_panel"],
                    "target_anno_minus": is_minus,
                    "root_site": meta[rid]["site"], "target_site": meta[tid]["site"],
                    "root_mean_ce": meta[rid]["mean_ce"], "target_mean_ce": meta[tid]["mean_ce"],
                    "overlap": int(fit.overlap[0, a, b]), "tv": int(fit.overlap[1, a, b]),
                    "gw_ratio": round(r_gw, 6), "gw_ratio_tv": round(rtv_gw, 6),
                    "gw_z": round(z_gw, 4), "gw_z_tv": round(ztv_gw, 4),
                    "reg_ratio": round(r_reg, 6), "reg_ratio_tv": round(rtv_reg, 6),
                    "reg_z": round(z_reg, 4), "reg_z_tv": round(ztv_reg, 4),
                    "tier_a_trigger": is_a, "tier_b_relaxed": is_b, "tier_btv_minus": is_btv,
                    "tier_c_lineage": is_c, "exploratory_benchmark": is_bench,
                    "lineage_reasons": lin_reason or "-",
                })

        cross_records.sort(key=lambda r: (-max(r["reg_z"], r["reg_z_tv"] if r["target_anno_minus"] else -9.0), r["root_id"], r["target_id"]))
        kept_cross = []
        tail_added = 0
        for rec in cross_records:
            if rec["_is_a"] or rec["_is_b"] or rec["_is_btv"] or rec["_is_c"] or rec["_is_bench"]:
                rec["selection_class"] = ",".join(
                    c for c, fl in (
                        ("tier_a", rec["_is_a"]), ("tier_b", rec["_is_b"]),
                        ("tier_btv", rec["_is_btv"]), ("tier_c", rec["_is_c"]),
                        ("benchmark", rec["_is_bench"]),
                    ) if fl
                )
                kept_cross.append(rec)
            elif tail_added < 5:
                rec["selection_class"] = "tail_top5"
                kept_cross.append(rec)
                tail_added += 1

        ctrl_rows = []
        ctrl_stability_ks = []
        jew_trig_n = reg_trig_n = 0
        core_set = set(CORE_JEWISH_CONTROLS)
        for group_label, plist in (("within_jewish", jew_ctrl_pairs), ("within_regional", reg_ctrl_sel)):
            for idx_pos, (a, b) in enumerate(plist):
                k = pair_to_k[(a, b)]
                id1, id2 = sorted((p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]))
                lrec = known_links[(id1, id2)]
                trig = int(data["trigger"][k] == 1 or gw_pass[a, b])
                if group_label == "within_jewish":
                    jew_trig_n += trig
                    if (id1, id2) in core_set:
                        ctrl_stability_ks.append((k, "within_jewish_core"))
                else:
                    reg_trig_n += trig
                    if idx_pos < 5:
                        ctrl_stability_ks.append((k, "within_regional_top5"))
                ctrl_rows.append({
                    "partition": part_name, "control_group": group_label,
                    "id1": id1, "id2": id2, "network": lrec["network"],
                    "known_segments": lrec["n_segments"], "known_total_cm": lrec["total_cm"],
                    "overlap": int(fit.overlap[0, a, b]), "tv": int(fit.overlap[1, a, b]),
                    "reg_ratio": round(float(data["ratio"][0, k]), 6),
                    "reg_z": round(float(data["z"][0, k]), 4),
                    "reg_z_tv": round(float(data["z"][1, k]), 4),
                    "triggered": trig,
                })

        stab_role: dict[int, str] = {}
        rec_by_k: dict[int, dict] = {}
        for rec in kept_cross:
            stab_role[rec["_k"]] = f"cross_panel:{rec['selection_class']}"
            rec_by_k[rec["_k"]] = rec
        for k, rlabel in ctrl_stability_ks:
            stab_role.setdefault(k, rlabel)

        selected_ks = sorted(stab_role)
        log(
            f"[{part_name}] N={len(p.rows)}, cross={len(cross_scorable_pairs)}, "
            f"A={len(tier_a_ks)}, B={len(tier_b_ks)}, Btv={len(tier_btv_ks)}, C={len(tier_c_ks)}, "
            f"stab={len(selected_ks)}, maxSB604={max_sb604_pair}"
        )

        stab_rows, track_rows, followup_rows = [], [], []
        if selected_ks:
            batch = execute(part_name, p, fit, data, selected_ks, workers=workers, reverse=False)
            lib_hmm = compile_hmm(tmp)
            hs_f32 = p.hs.astype(np.float32, copy=False)
            replay_ks = []
            for k, (row, _runs, tracks, _base) in zip(selected_ks, batch, strict=True):
                role = stab_role[k]
                is_cross = role.startswith("cross_panel:")
                ia, ib = int(data["i"][k]), int(data["j"][k])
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
                # Also extract TV-only >= 12 cM tracts (especially relevant for anno_minus targets!)
                tv_tracts_12 = [
                    (int(tr_r["chrom"]), round(float(tr_r["start_cm"]) * 100), round(float(tr_r["end_cm"]) * 100))
                    for tr_r in tr_dir
                    if tr_r["mode"] == "tv"
                    and round(float(tr_r["end_cm"]) * 100) - round(float(tr_r["start_cm"]) * 100) >= WIDTH
                ]
                tv12_str = encode(tv_tracts_12) if tv_tracts_12 else "none"

                out_r = {
                    "partition": part_name, "pair_role": role, **row,
                    "hmm_llr_all": h_dir["llr_all"], "hmm_llr_tv": h_dir["llr_tv"],
                    "hmm_ibd_all": h_dir["ibd_cm_all"], "hmm_ibd_tv": h_dir["ibd_cm_tv"],
                    "hmm_max_all": h_dir["max_tract_all"], "hmm_max_tv": h_dir["max_tract_tv"],
                    "hmm_n_all": h_dir["n_tracts_all"], "hmm_n_tv": h_dir["n_tracts_tv"],
                    "hmm_coincident_12cm": coinc_str,
                    "hmm_tv_12cm": tv12_str,
                }
                stab_rows.append(out_r)
                for tr in tracks:
                    track_rows.append({"partition": part_name, "pair_role": role, **tr})

                is_minus_pair = bool(is_cross and rec_by_k.get(k, {}).get("target_anno_minus", 0) == 1)
                flagged = is_cross and (
                    int(row["joint"]) == 1
                    or bool(coinc)
                    or (is_minus_pair and bool(tv_tracts_12))
                    or row["evidence"] in ("stable", "check_identity")
                    or row["original"] in ("segment", "genome", "check_identity")
                    or (str(row["priority_votes"]).isdigit() and int(row["priority_votes"]) >= 1)
                )
                if flagged:
                    replay_ks.append(k)
                    # Audit every distinct flagged window (coincident or TV-only for anno_minus)
                    audit_wins = []
                    if coinc:
                        for c0, x0, y0 in coinc:
                            audit_wins.append((f"chr{c0}:{x0/100:.2f}-{y0/100:.2f}", "hmm_coincident_12cm"))
                    elif is_minus_pair and tv_tracts_12:
                        for c0, x0, y0 in tv_tracts_12:
                            audit_wins.append((f"chr{c0}:{x0/100:.2f}-{y0/100:.2f}", "hmm_tv_12cm_minus"))
                    else:
                        win_use = str(row.get("priority_window", "-"))
                        if ":" in win_use and not win_use.startswith("chr"):
                            pw = win_use.split(":")
                            if len(pw) == 3:
                                win_use = f"chr{pw[0]}:{pw[1]}-{pw[2]}"
                        audit_wins.append((win_use, f"stability:{row['evidence']}/{row['original']}"))
                    for w_s, r_s in audit_wins:
                        followup_rows.append(
                            unthinned_window_audit(p, fit, data, k, packed_all, aux, part_name, w_s, r_s)
                        )

            if replay_ks:
                rev_batch = execute(f"{part_name}_rev", p, fit, data, replay_ks, workers=min(workers, len(replay_ks)), reverse=True)
                fwd_map = {k: row for k, (row, _, _, _) in zip(selected_ks, batch)}
                for k, (rrow, _, _, _) in zip(replay_ks, rev_batch, strict=True):
                    frow = fwd_map[k]
                    require(
                        frow["priority_votes"] == rrow["priority_votes"] and frow["priority_window"] == rrow["priority_window"],
                        f"Schedule replay mismatch on {part_name} k={k}: fwd={frow} vs rev={rrow}",
                    )

        # Gate 4 core control check: strict trigger==1 + stable on 1st/2nd-deg Erfurt/Tarrega controls
        # (matching Study 16) plus z>=4.0 & coincident >=12 cM HMM recovery on SB604.SG x SB676.SG.
        outgroup_parts = {"pacific", "silk_road", "xiongnu_mongolia"}
        stab_by_pair = {tuple(sorted((r["id1"], r["id2"]))): r for r in stab_rows}
        for cp in (("I14850.AG", "I14853.AG"), ("I14852.AG.TW", "ROQ7")):
            key_c = tuple(sorted(cp))
            sr = stab_by_pair.get(key_c)
            ok_ctrl = (
                sr is not None
                and int(sr["trigger"]) == 1
                and (sr["evidence"] == "stable" or (part_name in outgroup_parts and sr["hmm_coincident_12cm"] != "none"))
            )
            require(ok_ctrl, f"Gate 4 core positive control failed in {part_name} for {key_c}: {sr}")
        sr_nor = stab_by_pair.get(tuple(sorted(("SB604.SG", "SB676.SG"))))
        z_floor_nor = 2.5 if part_name in outgroup_parts else 3.5
        require(
            sr_nor is not None and float(sr_nor["z"]) >= z_floor_nor and sr_nor["hmm_coincident_12cm"] != "none",
            f"Gate 4 Norwich SB604xSB676 positive control failed in {part_name}: {sr_nor}",
        )

        elapsed = round(monotonic() - t0, 2)
        n_cross_joint = sum(1 for r in stab_rows if r["pair_role"].startswith("cross_panel:") and int(r["joint"]) == 1)
        n_cross_coinc = sum(1 for r in stab_rows if r["pair_role"].startswith("cross_panel:") and r["hmm_coincident_12cm"] != "none")
        n_cross_stable = sum(1 for r in stab_rows if r["pair_role"].startswith("cross_panel:") and r["evidence"] == "stable")
        n_cross_genome = sum(1 for r in stab_rows if r["pair_role"].startswith("cross_panel:") and r["evidence"] == "genome")

        part_summary = {
            "partition": part_name, "n_targets": len(targets), "n_primaries": len(p.rows),
            "markers": len(p.hs), "transversions": int(p.tv.sum()),
            "cross_possible": len(root_idxs) * len(targ_idxs),
            "cross_scored": len(cross_scorable_pairs),
            "cross_low_overlap": reason_counts["low_overlap"],
            "cross_few_peers": reason_counts["few_peers"],
            "cross_unstable_pred": reason_counts["unstable_prediction"],
            "cross_damage": reason_counts["damage"],
            "tier_a_triggers": len(tier_a_ks), "tier_b_relaxed": len(tier_b_ks),
            "tier_btv_minus": len(tier_btv_ks), "tier_c_lineage": len(tier_c_ks),
            "benchmarks_scored": len(bench_ks), "stability_tested": len(selected_ks),
            "cross_joint_12cm": n_cross_joint, "cross_hmm_coinc_12cm": n_cross_coinc,
            "cross_stable_12cm": n_cross_stable, "cross_genome_only": n_cross_genome,
            "within_jewish_ctrl_scored": len(jew_ctrl_pairs),
            "within_jewish_ctrl_triggered": jew_trig_n,
            "within_regional_ctrl_scored": len(reg_ctrl_sel),
            "within_regional_ctrl_triggered": reg_trig_n,
            "max_sb604_cross": max_sb604_pair,
            "elapsed_sec": elapsed,
        }
        log(f"[{part_name}] DONE in {elapsed:.1f}s | stable={n_cross_stable}, joint={n_cross_joint}, coinc={n_cross_coinc}, followup={len(followup_rows)}")
        clean_cross = [{k_: v_ for k_, v_ in r.items() if not k_.startswith("_")} for r in kept_cross]
        return {
            "summary": part_summary, "candidates": clean_cross, "controls": ctrl_rows,
            "stability": stab_rows, "tracks": track_rows, "followup": followup_rows,
        }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--tier-c", type=Path, required=True)
    ap.add_argument("--known-links", type=Path, required=True)
    ap.add_argument("--sb604-added-segs", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--mjh-coord-npz", type=Path, required=True)
    ap.add_argument("--h5-python", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--partitions", nargs="*")
    args = ap.parse_args()

    t_start = monotonic()
    manifest = read(args.manifest)
    tier_c_rows = read(args.tier_c)
    tier_c_map = {(r["root_id"], r["target_id"]): r["lineage_reasons"] for r in tier_c_rows}
    known_links = {tuple(sorted((r["id1"], r["id2"]))): r for r in read(args.known_links)}

    # Add SB604.SG's validated main_12cm pairs into known_links so every partition monitors SB604 positive controls
    sb_pair_agg: dict[tuple[str, str], list[float]] = defaultdict(list)
    for r in read(args.sb604_added_segs):
        if r["tier"] == "main_12cm":
            sb_pair_agg[tuple(sorted((r["a"], r["b"])))].append(float(r["length_cm"]))
    for pair_k, lens in sb_pair_agg.items():
        known_links[pair_k] = {
            "id1": pair_k[0], "id2": pair_k[1], "network": "jewish_sb604",
            "n_segments": str(len(lens)), "total_cm": f"{sum(lens):.2f}", "max_cm": f"{max(lens):.2f}",
        }

    jewish_roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    root_set = {r["genetic_id"] for r in jewish_roots}
    by_part: dict[str, list[dict]] = defaultdict(list)
    for r in manifest:
        if r["is_jewish_root"] == "0":
            by_part[r["partition"]].append(r)

    target_parts = args.partitions if args.partitions else sorted(by_part)
    log(f"Adaptive Kinship {AK_VERSION} (impl={IMPLEMENTATION[:12]}), roots={len(jewish_roots)}, partitions={len(target_parts)}, workers={args.workers}")
    packed_all, gate1_rows, host_inputs, aux = load_all_genotypes(
        manifest, args.aadr_dir, args.carrion_dir, args.roquetes_npz, args.norwich_npz, args.mjh_coord_npz
    )

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    write(out / "stage3_gate1_source_integrity.tsv", gate1_rows)
    write(out / "stage3_host_inputs.tsv", host_inputs)

    all_summaries, all_cands, all_ctrls, all_stabs, all_tracks, all_fups = [], [], [], [], [], []
    for pname in target_parts:
        res = run_partition(pname, jewish_roots, by_part[pname], packed_all, aux, tier_c_map, known_links, args.workers)
        all_summaries.append(res["summary"])
        all_cands.extend(res["candidates"])
        all_ctrls.extend(res["controls"])
        all_stabs.extend(res["stability"])
        all_tracks.extend(res["tracks"])
        all_fups.extend(res["followup"])

    # Gate 5: Automatic GP >= 0.99 diploid opposite-homozygote (OH) audit on every flagged cross-panel window
    oh_rows = run_diploid_oh_audits(args.h5_python, args.h5_dir, all_fups, packed_all, aux, root_set)

    write(out / "stage3_partition_summary.tsv", all_summaries)
    if all_cands:
        all_cands.sort(key=lambda r: (-int(r["tier_a_trigger"]), -int(r["tier_b_relaxed"]), -int(r["tier_btv_minus"]), -float(r["reg_z"]), r["partition"]))
        write(out / "stage3_cross_panel_candidates.tsv", all_cands)
    else:
        write(out / "stage3_cross_panel_candidates.tsv", [], ["partition", "root_id", "target_id"])
    write(out / "stage3_positive_controls.tsv", all_ctrls)
    write(out / "stage3_stability_results.tsv", all_stabs, list(all_stabs[0].keys()) if all_stabs else ["partition", "pair_role", "id1", "id2"])
    write(out / "stage3_stability_tracts.tsv", all_tracks, list(all_tracks[0].keys()) if all_tracks else ["partition", "pair_role", "id1", "id2"])
    write(out / "stage3_deep_followup.tsv", all_fups, list(all_fups[0].keys()) if all_fups else ["partition", "trigger_reason", "id1", "id2", "window"])
    write(out / "stage3_diploid_oh_audit.tsv", oh_rows, list(oh_rows[0].keys()) if oh_rows else ["partition", "root_id", "target_id", "window", "verdict"])

    n_cand_low_oh = sum(1 for r in oh_rows if r.get("verdict") == "CANDIDATE_LOW_OH")
    write(
        out / "stage3_run_provenance.tsv",
        [{
            "adaptive_kinship_version": AK_VERSION,
            "implementation_sha256": IMPLEMENTATION,
            "roots": len(jewish_roots),
            "partitions_run": len(target_parts),
            "total_cross_possible": sum(r["cross_possible"] for r in all_summaries),
            "total_cross_scored": sum(r["cross_scored"] for r in all_summaries),
            "total_tier_a": sum(r["tier_a_triggers"] for r in all_summaries),
            "total_tier_b": sum(r["tier_b_relaxed"] for r in all_summaries),
            "total_tier_btv": sum(r["tier_btv_minus"] for r in all_summaries),
            "total_tier_c": sum(r["tier_c_lineage"] for r in all_summaries),
            "total_cross_joint_12cm": sum(r["cross_joint_12cm"] for r in all_summaries),
            "total_cross_hmm_coinc_12cm": sum(r["cross_hmm_coinc_12cm"] for r in all_summaries),
            "total_cross_stable_12cm": sum(r["cross_stable_12cm"] for r in all_summaries),
            "total_followup_windows": len(all_fups),
            "total_diploid_oh_audited": len(oh_rows),
            "total_diploid_low_oh_candidates": n_cand_low_oh,
            "total_elapsed_sec": round(monotonic() - t_start, 2),
        }],
    )
    log(f"STAGE 3 ALL DONE in {monotonic() - t_start:.1f}s! Followup windows={len(all_fups)}, diploid low-OH candidates={n_cand_low_oh}")


if __name__ == "__main__":
    main()
