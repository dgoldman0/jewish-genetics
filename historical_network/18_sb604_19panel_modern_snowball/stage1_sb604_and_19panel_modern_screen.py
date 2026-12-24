#!/usr/bin/env python3
"""Stage 1 (geekom, .venv_study3):
1A. Direct Behar (1,449) + Bray (467) modern screen on all 41,315 locked population-blind
    08_single_seed intervals against newly recovered 1190 CE Norwich SB604.SG (clean2m +
    raw AADR sensitivity), with exact Gate 1 parity against I13863.AG.TW, ROQ4, SB605.SG,
    and SB676.SG, followed by GP >= 0.99 3-way (mod_a x mod_b x SB604.SG) and 4-way
    (mod_a x mod_b x Norwich x linked_medieval) diploid verification on ancibd_h5_35 across
    all 113 Norwich links (64 Study 14 + 49 Study 17).
1B. Direct Behar + Bray modern screen across ALL 6,089 historical profiles in the live
    19-panel portable collection (ef9e070) + SB604.SG on the exact locked 1,145,078-site
    map.npz grid using the locked direct.cpp + historical_screen.py kernel, summarizing
    cohort enrichment across all 19 panels, post-1350 CE Early Modern hits, cross-panel
    dual-carrier overlaps on all 4,700 merged.jsonl links, and exporting weaker_mask +
    packed_6089_mjh.npz for Stage 3 backward snowballing.

Leaves modern_placement/ and genetic-networks/ strictly read-only.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import h5py
import numpy as np

EPS = 0.005
EMIT = np.array([
    [1.0 - EPS, EPS * 0.9, EPS * 0.1],
    [EPS * 0.5, 1.0 - EPS, EPS * 0.5],
    [EPS * 0.1, EPS * 0.9, 1.0 - EPS],
], dtype=float)

H5_ALIAS = {
    "I14738.SG": "I14738.AG",
    "I14740.SG": "I14740.AG",
    "I14847.SG": "I14847.AG",
}

NORWICH_ROOTS = ("SB604.SG", "SB605.SG", "SB676.SG")


def log(*a):
    print(f"[{time.monotonic():.1f}s]", *a, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        assert fieldnames is not None
        with path.open("w", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
        return
    cols = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pack_rows(mat: np.ndarray) -> np.ndarray:
    r, n = mat.shape
    pad = (-n) % 4
    if pad:
        mat = np.pad(mat, ((0, 0), (0, pad)), constant_values=3)
    m = mat.reshape(r, -1, 4)
    return np.ascontiguousarray(
        ((m[:, :, 0] << 6) | (m[:, :, 1] << 4) | (m[:, :, 2] << 2) | m[:, :, 3]).astype(np.uint8)
    )


def pair_lik_one_copy(g1: np.ndarray, g2: np.ndarray, p: np.ndarray) -> np.ndarray:
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        p1 = q * EMIT[h, g1] + p * EMIT[h + 1, g1]
        p2 = q * EMIT[h, g2] + p * EMIT[h + 1, g2]
        out[h] = p1 * p2
    return out


def anc_lik_given_h(gp_a: np.ndarray, p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    eff = gp_a @ EMIT.T
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        out[h] = q * eff[:, h] + p * eff[:, h + 1]
    return out, eff


def eval_trio_ll(g1: np.ndarray, g2: np.ndarray, gp_a: np.ndarray, p: np.ndarray) -> tuple[float, float]:
    q = 1.0 - p
    ph = np.vstack([q, p])
    m12 = pair_lik_one_copy(g1, g2, p)
    a_h, _ = anc_lik_given_h(gp_a, p)
    l_1copy = np.sum(ph * m12 * a_h, axis=0)
    l_sep = np.sum(ph * m12, axis=0) * np.sum(ph * a_h, axis=0)
    return (
        float(np.log(np.maximum(l_1copy, 1e-300)).sum()),
        float(np.log(np.maximum(l_sep, 1e-300)).sum()),
    )


def eval_quartet_ll(
    g1: np.ndarray, g2: np.ndarray, gp_a: np.ndarray, gp_b: np.ndarray, p: np.ndarray
) -> tuple[float, float, float, float]:
    q = 1.0 - p
    ph = np.vstack([q, p])
    m12 = pair_lik_one_copy(g1, g2, p)
    a_h, eff_a = anc_lik_given_h(gp_a, p)
    b_h, eff_b = anc_lik_given_h(gp_b, p)
    l_1copy = np.sum(ph * m12 * a_h * b_h, axis=0)
    l_sep = np.sum(ph * m12, axis=0) * np.sum(ph * a_h * b_h, axis=0)
    l_2a = np.zeros(len(p), dtype=float)
    l_2b = np.zeros(len(p), dtype=float)
    for h1 in (0, 1):
        for h2 in (0, 1):
            w = ph[h1] * ph[h2]
            l_2a += w * eff_a[:, h1 + h2] * m12[h1] * b_h[h2]
            l_2b += w * eff_b[:, h1 + h2] * m12[h1] * a_h[h2]
    return (
        float(np.log(np.maximum(l_1copy, 1e-300)).sum()),
        float(np.log(np.maximum(l_2a, 1e-300)).sum()),
        float(np.log(np.maximum(l_2b, 1e-300)).sum()),
        float(np.log(np.maximum(l_sep, 1e-300)).sum()),
    )


def prepare_locked_grids(repo_snap: Path, cache: Path, work_prep: Path):
    prior_dir = repo_snap / "modern_placement/04_backward"
    s08_out = repo_snap / "modern_placement/08_single_seed/outputs"
    mod_lock = read_tsv(s08_out / "modern_lock.tsv")
    hist_lock = read_tsv(s08_out / "historical_lock.tsv")

    sys.path.insert(0, str(repo_snap / "modern_placement/02_snowball"))
    sys.path.insert(0, str(repo_snap / "modern_placement/03_blind"))
    sys.path.insert(0, str(prior_dir))
    import common
    common.ROOT = repo_snap
    common.HERE = prior_dir
    common.WORK = work_prep
    common.OUT = work_prep

    work_prep.mkdir(parents=True, exist_ok=True)
    for name in ("inputs", "frozen"):
        if not (work_prep / f"{name}.tsv").is_file():
            shutil.copyfile(prior_dir / "outputs" / f"{name}.tsv", work_prep / f"{name}.tsv")

    import historical_screen as hscreen

    def locks_ok(rows: list[dict[str, str]]) -> bool:
        return all((work_prep / r["file"]).is_file() and sha256_file(work_prep / r["file"]) == r["sha256"] for r in rows)

    require(locks_ok(mod_lock), "modern_lock SHA-256 verification failed in work/prepared")
    require(locks_ok(hist_lock), "historical_lock SHA-256 verification failed in work/prepared")
    return common, hscreen, mod_lock, hist_lock


def build_packed_6089_on_mjh_grid(
    manifest: list[dict],
    chrom_grid: np.ndarray,
    bp_grid: np.ndarray,
    aadr_dir: Path,
    carrion_dir: Path,
    roquetes_npz: Path,
    norwich_npz: Path,
    cache_npz: Path,
) -> tuple[list[str], np.ndarray, dict[str, np.ndarray], np.ndarray, dict]:
    """Pack all 6,089 19-panel + SB604.SG profiles onto the exact 1,145,078-site map.npz grid."""
    n_mjh = len(bp_grid)
    aadr_snp = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = aadr_dir / "2M.geno.zst"

    pos_2m: dict[tuple[int, int], int] = {}
    pos_2m_alleles: dict[tuple[int, int], tuple[int, str, str]] = {}
    n_2m = 0
    with aadr_snp.open() as f:
        for i, line in enumerate(f):
            p = line.split()
            c, bp, a1, a2 = int(p[1]), int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            pos_2m_alleles[(c, bp)] = (i, a1, a2)
            n_2m += 1

    mjh_to_2m = np.array([pos_2m[(int(c), int(b))] for c, b in zip(chrom_grid, bp_grid)], dtype=np.int64)
    pos_mjh_alleles = {
        (int(c), int(b)): (idx_m, pos_2m_alleles[(int(c), int(b))][1], pos_2m_alleles[(int(c), int(b))][2])
        for idx_m, (c, b) in enumerate(zip(chrom_grid, bp_grid))
    }

    with np.load(norwich_npz, allow_pickle=True) as zn:
        nor_ids = [str(x) for x in zn["genetic_id"]]
        nor_geno = zn["geno"].astype(np.uint8)
        require(nor_geno.shape == (3, n_mjh), f"Unexpected norwich_3 shape: {nor_geno.shape}")
        nor_unpacked = {gid: nor_geno[i].copy() for i, gid in enumerate(nor_ids)}

    if cache_npz.is_file():
        log("Loading cached packed_6089_mjh.npz...")
        with np.load(cache_npz, allow_pickle=False) as zc:
            ids_6089 = [str(x) for x in zc["genetic_id"]]
            packed_6089 = np.ascontiguousarray(zc["packed_mat"])
            sb604_aadr_packed = np.ascontiguousarray(zc["sb604_aadr_packed"])
        require(ids_6089 == [r["genetic_id"] for r in manifest], "Cached manifest order mismatch")
        return ids_6089, packed_6089, nor_unpacked, sb604_aadr_packed, {"cached": True}

    t0 = time.monotonic()
    aadr_ind_list = [l.split()[0] for l in aadr_ind.open() if l.strip()]
    aadr_map = {x: i for i, x in enumerate(aadr_ind_list)}
    car_ind_list = [l.split()[0] for l in (carrion_dir / "Roman_Visigoth_Iberia.ind").open() if l.strip()]
    car_map = {x: i for i, x in enumerate(car_ind_list)}
    car_base_map = {x.removesuffix("_enhanced"): i for i, x in enumerate(car_ind_list)}
    roq = np.load(roquetes_npz, allow_pickle=True)
    roq_map = {str(x): i for i, x in enumerate(roq["individuals"])}

    aadr_stream: dict[int, str] = {}
    car_wanted: list[tuple[str, int]] = []
    roq_wanted: list[str] = []
    nor_wanted: list[str] = []
    for r in manifest:
        gid, mid = r["genetic_id"], r["master_id"]
        if gid in nor_unpacked:
            nor_wanted.append(gid)
        elif gid in roq_map:
            roq_wanted.append(gid)
        elif gid in aadr_map:
            aadr_stream[aadr_map[gid]] = gid
        elif gid in car_map:
            car_wanted.append((gid, car_map[gid]))
        elif mid in car_base_map:
            car_wanted.append((gid, car_base_map[mid]))
        else:
            raise RuntimeError(f"Unmapped manifest profile: {gid} ({mid})")

    # Also grab raw AADR SB604.SG for sensitivity control
    aadr_stream[aadr_map["SB604.SG"]] = "RAW_AADR::SB604.SG"

    # Stream AADR 2M rows and slice directly onto 1,145,078 mjh grid in chunks
    size_2m = (n_2m + 3) // 4
    max_row = max(aadr_stream)
    b_idx = mjh_to_2m // 4
    b_shf = (6 - 2 * (mjh_to_2m % 4)).astype(np.uint8)
    packed_map: dict[str, np.ndarray] = {}
    batch_ids, batch_rows = [], []

    def flush_batch():
        if not batch_ids:
            return
        mat = np.stack(batch_rows, axis=0)
        pk = pack_rows(mat)
        for gid_b, prow in zip(batch_ids, pk):
            packed_map[gid_b] = prow.copy()
        batch_ids.clear()
        batch_rows.clear()

    with subprocess.Popen(["zstdcat", str(aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        require(hdr[0] == b"TGENO" and int(hdr[2]) == n_2m, f"Bad TGENO hdr: {hdr}")
        for i in range(max_row + 1):
            buf = proc.stdout.read(size_2m)
            require(len(buf) == size_2m, f"Short TGENO row {i}")
            gid = aadr_stream.get(i)
            if gid is not None:
                arr_2m = np.frombuffer(buf, dtype=np.uint8)
                g_mjh = ((arr_2m[b_idx] >> b_shf) & 3).astype(np.uint8)
                batch_ids.append(gid)
                batch_rows.append(g_mjh)
                if len(batch_ids) >= 256:
                    flush_batch()
        flush_batch()
        proc.terminate()
        proc.wait()
    sb604_aadr_packed = packed_map.pop("RAW_AADR::SB604.SG")
    log(f"Streamed & re-packed {len(packed_map)} AADR profiles onto 1,145,078 grid in {time.monotonic()-t0:.1f}s")

    # Load Carrión profiles onto 1,145,078 grid
    t_c = time.monotonic()
    src_idx, dst_idx = [], []
    flips = 0
    n_c_snp = 0
    with (carrion_dir / "Roman_Visigoth_Iberia.snp").open() as f:
        for i, line in enumerate(f):
            p = line.split()
            n_c_snp += 1
            c = int(p[1])
            if not (1 <= c <= 22):
                continue
            bp, a1, a2 = int(p[3]), p[4], p[5]
            hit = pos_mjh_alleles.get((c, bp))
            if hit is None:
                continue
            if (a1, a2) == (hit[1], hit[2]):
                src_idx.append(i); dst_idx.append(hit[0])
            elif (a1, a2) == (hit[2], hit[1]):
                flips += 1
    require(flips == 0 and len(src_idx) >= 650000, f"Carrión map issue: flips={flips}, n={len(src_idx)}")
    src_arr = np.array(src_idx, dtype=np.int64)
    dst_arr = np.array(dst_idx, dtype=np.int64)
    rlen_c = max(48, (len(car_ind_list) + 3) // 4)
    raw_c = np.fromfile(carrion_dir / "Roman_Visigoth_Iberia.geno", dtype=np.uint8)
    mat_c = raw_c[rlen_c:].reshape(n_c_snp, rlen_c)
    sel = np.array([ridx for _, ridx in car_wanted], dtype=np.int64)
    cb_idx = sel // 4
    cb_shf = (6 - 2 * (sel % 4)).astype(np.uint8)
    full_c = np.full((len(sel), n_mjh), 3, dtype=np.uint8)
    for k0 in range(0, len(src_arr), 65536):
        k1 = min(len(src_arr), k0 + 65536)
        codes = (mat_c[src_arr[k0:k1]][:, cb_idx] >> cb_shf[None, :]) & 3
        full_c[:, dst_arr[k0:k1]] = codes.T
    pk_c = pack_rows(full_c)
    for pos_i, (gid, _) in enumerate(car_wanted):
        packed_map[gid] = pk_c[pos_i].copy()
    log(f"Loaded & packed {len(car_wanted)} Carrión profiles onto {len(src_idx):,} mjh SNPs (0 flips) in {time.monotonic()-t_c:.1f}s")

    # Pack Tàrrega ROQ and clean Norwich rows
    roq_mat = np.stack([roq["merged_geno"][roq_map[gid]].astype(np.uint8) for gid in roq_wanted], axis=0)
    pk_r = pack_rows(roq_mat)
    for pos_i, gid in enumerate(roq_wanted):
        packed_map[gid] = pk_r[pos_i].copy()

    nor_mat = np.stack([nor_unpacked[gid] for gid in nor_wanted], axis=0)
    pk_n = pack_rows(nor_mat)
    for pos_i, gid in enumerate(nor_wanted):
        packed_map[gid] = pk_n[pos_i].copy()

    ids_6089 = [r["genetic_id"] for r in manifest]
    require(len(packed_map) == len(ids_6089) == 6089, f"Expected 6,089 packed profiles, got {len(packed_map)}")
    packed_6089 = np.ascontiguousarray(np.stack([packed_map[gid] for gid in ids_6089], axis=0))

    cache_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez(
        cache_npz,
        genetic_id=np.array(ids_6089, dtype="U"),
        packed_mat=packed_6089,
        sb604_aadr_packed=sb604_aadr_packed,
    )
    log(f"Saved reusable packed_6089_mjh.npz ({cache_npz.stat().st_size / (1<<20):.1f} MB)")
    return ids_6089, packed_6089, nor_unpacked, sb604_aadr_packed, {"cached": False, "carrion_matched": len(src_idx)}


def main() -> None:
    t0 = time.monotonic()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-snap", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--merged-jsonl", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--s14-norwich-links", type=Path, required=True)
    ap.add_argument("--s17-sb604-links", type=Path, required=True)
    ap.add_argument("--s15-clean-entries", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    work_prep = args.work / "prepared"
    common, hscreen, mod_lock, hist_lock = prepare_locked_grids(args.repo_snap, args.cache, work_prep)

    gate1_rows = []
    for grp, lrows in (("modern_lock", mod_lock), ("historical_lock", hist_lock)):
        for r in lrows:
            got = sha256_file(work_prep / r["file"])
            require(got == r["sha256"], f"Lock mismatch {r['file']}")
            gate1_rows.append(dict(check=f"{grp}:{r['file']}", expected=r["sha256"], observed=got, status="PASS"))

    _, files = common.sources(args.cache)
    with np.load(files["matrix"], allow_pickle=False) as z:
        chrom_grid = z["chrom"].astype(np.int32)
        bp_grid = z["bp37"].astype(np.int32)
        anc_ids_orig = [str(x) for x in z["genetic_id"]]
        packed_orig_mjh = z["packed_mat"]
    with np.load(work_prep / "map.npz", allow_pickle=False) as z:
        q = z["q"].astype(np.float64)
        tv = z["tv"].astype(bool)
        cm = z["cm"].astype(np.float64)

    manifest = read_tsv(args.manifest)
    manifest_by_id = {r["genetic_id"]: r for r in manifest}
    jewish_roots_31 = {r["genetic_id"] for r in manifest if r["is_jewish_root"] == "1"}
    require(len(jewish_roots_31) == 31 and "SB604.SG" in jewish_roots_31, "Expected 31 roots incl SB604.SG")

    # Pack all 6,089 profiles onto exact 1,145,078 map.npz grid
    ids_6089, packed_6089, nor_unpacked, sb604_aadr_packed, _ = build_packed_6089_on_mjh_grid(
        manifest, chrom_grid, bp_grid,
        args.aadr_dir, args.carrion_dir, args.roquetes_npz, args.norwich_npz,
        args.work / "packed_6089_mjh.npz",
    )
    id_to_6089 = {gid: i for i, gid in enumerate(ids_6089)}
    # Append SB604.SG_aadr as row 6089 strictly for clean-vs-aadr sensitivity check
    packed_all = np.ascontiguousarray(np.vstack([packed_6089, sb604_aadr_packed[None, :]]))
    ids_all = ids_6089 + ["SB604.SG_aadr"]
    n_all = len(ids_all)
    idx_all = np.arange(n_all, dtype=np.int32)
    root31_idxs = np.array([id_to_6089[r] for r in sorted(jewish_roots_31)], dtype=np.int32)

    # Load Behar/Bray labels
    behar_labels = read_tsv(args.repo_snap / "modern_placement/03_blind/outputs/labels.tsv")
    require(len(behar_labels) == 1449, "Expected 1,449 Behar labels")

    def part_label(code: str) -> tuple[str, str]:
        if code.startswith("B"):
            return ("Bray_Ashkenazi", "Bray_Ashkenazi")
        row = behar_labels[int(code[1:])]
        return (row["broad"], row["population"])

    def pair_jew_class(code_a: str, code_b: str) -> str:
        ba, pa = part_label(code_a)
        bb, pb = part_label(code_b)
        if ba == "Bray_Ashkenazi" and bb == "Bray_Ashkenazi":
            return "Bray_Ashkenazi"
        if pa == "Ashkenazy_Jews" or pb == "Ashkenazy_Jews" or "Bray_Ashkenazi" in (ba, bb):
            return "Ashkenazi_CrossOrBehar"
        if "Other_Jewish_Diaspora" in (ba, bb):
            return "Other_Jewish_Diaspora"
        return "NonJewish_Control"

    # Load all 4,700 links from merged.jsonl for 19-panel cross-panel dual-carrier concordance
    links_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with args.merged_jsonl.open(encoding="utf-8") as f:
        for line in f:
            o = json.loads(line)
            if o.get("kind") == "link":
                pk = tuple(sorted((o["a"], o["b"])))
                sp = o["span"]
                links_by_pair[pk].append(dict(
                    network=o["network"], ref=o["ref"],
                    chrom=int(sp[0]), start_bp=int(sp[1]), end_bp=int(sp[2]),
                    start_cm=float(sp[3]), end_cm=float(sp[4]),
                ))
    log(f"Loaded {sum(len(v) for v in links_by_pair.values()):,} links across {len(links_by_pair):,} pairs from merged.jsonl")

    # =========================================================================
    # Run exact locked direct.cpp across ALL 41,315 seeds x 6,090 targets!
    # =========================================================================
    grids = hscreen.modern_data()
    w = hscreen.groups()
    fn = hscreen.kernel()
    seeds = read_tsv(work_prep / "all.tsv")
    prev_map = {r["seed"]: r["previous"] for r in read_tsv(work_prep / "previous.tsv")}
    require(len(seeds) == 41315, f"Expected 41,315 seeds, got {len(seeds)}")

    v = np.empty((n_all, 2, 7), dtype=np.float64)
    # Track exact entries for focal targets (controls + 3 Norwich + SB604_aadr) AND summary across all 6,089!
    focal_set = {"I13863.AG.TW", "ROQ4", "SB605.SG", "SB676.SG", "SB604.SG", "SB604.SG_aadr"}
    focal_hits: dict[str, list[dict]] = defaultdict(list)
    testable_focal = Counter()

    # Track 19-panel summaries
    panel_testable = Counter()     # (panel, jew_class)
    panel_entries = Counter()      # (panel, jew_class)
    panel_parts = defaultdict(set) # (panel, jew_class) -> set of participants
    target_jew_entries = Counter() # target_id -> n Jewish entries (Bray + Behar AJ + Other_Jewish)
    target_bray_entries = Counter()
    target_otherjew_entries = Counter()
    target_nonjew_entries = Counter()
    target_jew_parts = defaultdict(set)
    target_nonjew_parts = defaultdict(set)

    post1350_hits = []
    cross_panel_dc = []
    # For Stage 3A backward snowballing: record weaker_mask (over 6,089) ONLY for seeds hitting any of the 31 Jewish roots!
    root_seed_hits: list[dict] = []
    root_seed_weaker: dict[str, str] = {}

    # Precompute panel ownership and date for 6,089 targets
    targ_panel_arr = [
        "jewish_roots_31" if manifest_by_id[gid]["is_jewish_root"] == "1" else manifest_by_id[gid]["primary_nonjewish_panel"]
        for gid in ids_6089
    ]
    targ_ce_arr = [float(manifest_by_id[gid]["mean_ce"]) for gid in ids_6089]
    targ_is_root = np.array([gid in jewish_roots_31 for gid in ids_6089], dtype=bool)

    t_scr = time.monotonic()
    total_both_ok = 0
    total_qualifying_6089 = 0

    for s_idx, row in enumerate(seeds):
        pos, mid, a_vec, p_vec = hscreen.template(row, grids, w, q)
        f_vec, t_vec = q[pos], tv[pos]
        fn(n_all, packed_all.shape[1], len(pos), mid, packed_all, idx_all, pos, f_vec, p_vec, a_vec, t_vec.view("u1"), v)
        possible, passed = hscreen.assess(v)
        joint = possible.all(1)
        both_ok = passed.all(1)

        jcls = pair_jew_class(row["a"], row["b"])
        # Accumulate testable counts for focal targets
        for fid in focal_set:
            fi = id_to_6089[fid] if fid != "SB604.SG_aadr" else n_all - 1
            if joint[fi]:
                testable_focal[(fid, row["grid"])] += 1

        # Accumulate per-panel testable pairs (vectorized via bincount? fast enough by slice or only count once per seed via panel masks!)
        # We compute exact panel testable totals after loop? Better: precompute panel index arrays once!
        ix = np.flatnonzero(both_ok)
        if len(ix):
            total_both_ok += len(ix)
            ys = hscreen.fraction(hscreen.raw(packed_all, idx_all[ix], pos))
            seed_qual_ids = []
            seed_root_hit = False
            s_ch = int(row["chrom"])
            s_cm0, s_cm1 = float(row["start_cm"]), float(row["end_cm"])
            ba, pa = part_label(row["a"])
            bb, pb = part_label(row["b"])

            for ti_raw, y_vec in zip(ix, ys):
                ti = int(ti_raw)
                tname = ids_all[ti]
                d = hscreen.detail(row, tname, v[ti], a_vec, y_vec, f_vec, t_vec, cm[pos], mid)
                if d["priority"] != 1 or d["balanced"] != 1:
                    continue

                if tname in focal_set:
                    focal_hits[tname].append(dict(
                        seed=row["seed"], window=row["window"], grid=row["grid"],
                        a=row["a"], b=row["b"], left_lr=row["left_lr"], right_lr=row["right_lr"],
                        chrom=row["chrom"], start_cm=row["start_cm"], end_cm=row["end_cm"],
                        start_bp=row["start_bp"], end_bp=row["end_bp"],
                        previous=prev_map.get(row["seed"], "none"),
                        source_callset="aadr2m" if tname == "SB604.SG_aadr" else "clean2m",
                        broad_a=ba, pop_a=pa, broad_b=bb, pop_b=pb,
                        **{k: d[k] for k in d if k != "seed"},
                    ))
                if ti >= 6089:
                    continue

                total_qualifying_6089 += 1
                seed_qual_ids.append(tname)
                pan = targ_panel_arr[ti]
                panel_entries[(pan, jcls)] += 1
                panel_parts[(pan, jcls)].add(row["a"])
                panel_parts[(pan, jcls)].add(row["b"])

                if jcls == "NonJewish_Control":
                    target_nonjew_entries[tname] += 1
                    target_nonjew_parts[tname].add(row["a"])
                    target_nonjew_parts[tname].add(row["b"])
                else:
                    target_jew_entries[tname] += 1
                    target_jew_parts[tname].add(row["a"])
                    target_jew_parts[tname].add(row["b"])
                    if jcls == "Bray_Ashkenazi":
                        target_bray_entries[tname] += 1
                    elif jcls == "Other_Jewish_Diaspora":
                        target_otherjew_entries[tname] += 1

                if targ_is_root[ti]:
                    seed_root_hit = True
                    root_seed_hits.append(dict(
                        seed=row["seed"], window=row["window"], grid=row["grid"],
                        a=row["a"], b=row["b"], jew_class=jcls,
                        chrom=row["chrom"], start_cm=row["start_cm"], end_cm=row["end_cm"],
                        start_bp=row["start_bp"], end_bp=row["end_bp"],
                        root_id=tname, root_ce=targ_ce_arr[ti],
                        left_z=d["left_z"], right_z=d["right_z"],
                        gain=d["gain"], tv_gain=d["tv_gain"],
                    ))

                # Record post-1350 CE Early Modern hits in medieval_mediterranean / medieval_nw_europe
                if pan in ("medieval_mediterranean", "medieval_nw_europe") and targ_ce_arr[ti] > 1350.0:
                    tm = manifest_by_id[tname]
                    post1350_hits.append(dict(
                        seed=row["seed"], grid=row["grid"], jew_class=jcls,
                        a=row["a"], pop_a=pa, b=row["b"], pop_b=pb,
                        chrom=row["chrom"], start_cm=row["start_cm"], end_cm=row["end_cm"],
                        target_id=tname, target_panel=pan, target_ce=tm["mean_ce"],
                        target_date=tm["date"], target_site=tm["site"],
                        target_anno_minus=tm["anno_minus"],
                        left_n=d["left_n"], left_tv=d["left_tv"], left_z=d["left_z"], left_ztv=d["left_ztv"],
                        right_n=d["right_n"], right_tv=d["right_tv"], right_z=d["right_z"], right_ztv=d["right_ztv"],
                        gain=d["gain"], tv_gain=d["tv_gain"],
                    ))

            # Save weaker_mask for Stage 3A if this seed hit any of the 31 medieval Jewish roots
            if seed_root_hit:
                weaker_6089 = hscreen.assess(v[:6089], 1.5)[1].all(1)
                root_seed_weaker[row["seed"]] = hscreen.encode(weaker_6089)

            # Check cross-panel dual-carrier concordance on ALL 4,700 links in merged.jsonl!
            if len(seed_qual_ids) >= 2:
                sq = sorted(set(seed_qual_ids))
                for i1 in range(len(sq)):
                    for i2 in range(i1 + 1, len(sq)):
                        pk = (sq[i1], sq[i2])
                        if pk in links_by_pair:
                            for lk in links_by_pair[pk]:
                                if lk["network"] == "jewish":
                                    continue  # Jewish dual-carrier is evaluated separately with 9,999-draw calibration in Stage 2
                                if lk["chrom"] != s_ch:
                                    continue
                                ov_cm = min(s_cm1, lk["end_cm"]) - max(s_cm0, lk["start_cm"])
                                if ov_cm >= 4.0:
                                    cross_panel_dc.append(dict(
                                        network=lk["network"], link_ref=lk["ref"],
                                        hist_a=pk[0], hist_b=pk[1],
                                        site_a=manifest_by_id[pk[0]]["site"],
                                        site_b=manifest_by_id[pk[1]]["site"],
                                        ce_a=manifest_by_id[pk[0]]["mean_ce"],
                                        ce_b=manifest_by_id[pk[1]]["mean_ce"],
                                        chrom=s_ch, ov_cm=round(ov_cm, 2),
                                        seed=row["seed"], grid=row["grid"], jew_class=jcls,
                                        mod_a=row["a"], pop_a=pa, mod_b=row["b"], pop_b=pb,
                                    ))

        if (s_idx + 1) % 10000 == 0:
            log(f"  Scored {s_idx + 1:,}/41,315 seeds | both_ok={total_both_ok:,} | qualifying={total_qualifying_6089:,} | root_seeds={len(root_seed_weaker)}")

    log(f"DONE direct.cpp 41,315 x {n_all} in {time.monotonic() - t_scr:.1f}s | qualifying_6089={total_qualifying_6089:,} | root_seeds={len(root_seed_weaker)} | ext_DC={len(cross_panel_dc)}")

    # === Gate 1b: Exact 100% parity reproduction on I13863.AG.TW, ROQ4, SB605.SG, SB676.SG ===
    orig_entries = read_tsv(args.repo_snap / "modern_placement/08_single_seed/outputs/entries.tsv")
    s15_entries = read_tsv(args.s15_clean_entries)
    for ctrl_id, ref_rows in (
        ("I13863.AG.TW", orig_entries),
        ("ROQ4", orig_entries),
        ("SB605.SG", s15_entries),
        ("SB676.SG", s15_entries),
    ):
        exp_map = {r["seed"]: r for r in ref_rows if r["id"] == ctrl_id}
        got_map = {r["seed"]: r for r in focal_hits[ctrl_id]}
        require(set(exp_map) == set(got_map), f"Gate 1b control mismatch {ctrl_id}: exp={len(exp_map)} got={len(got_map)}")
        max_diff = 0.0
        for sd, er in exp_map.items():
            gr = got_map[sd]
            for col in ("left_z", "right_z", "gain", "tv_gain", "post_left", "post_right"):
                max_diff = max(max_diff, abs(float(er[col]) - float(gr[col])))
        require(max_diff < 1e-6, f"Gate 1b numeric drift on {ctrl_id}: {max_diff}")
        gate1_rows.append(dict(
            check=f"control_entries:{ctrl_id}",
            expected=f"{len(exp_map)} exact seeds",
            observed=f"{len(got_map)} exact seeds (max_diff={max_diff:.2e})",
            status="PASS",
        ))
        log(f"  Gate 1b parity {ctrl_id}: {len(got_map)}/{len(exp_map)} exact seeds (max_diff={max_diff:.2e})")

    # Save Stage 3A intermediate bundle cleanly inside work/
    write_tsv(args.work / "stage3a_root_seed_hits.tsv", root_seed_hits)
    write_tsv(
        args.work / "stage3a_root_seed_weaker.tsv",
        [{"seed": k, "weaker_mask": v_m} for k, v_m in sorted(root_seed_weaker.items())],
        ["seed", "weaker_mask"],
    )

    # === Module 1A tables: SB604.SG clean vs AADR + 3-Norwich enrichment ===
    sb604_clean = sorted(focal_hits["SB604.SG"], key=lambda r: (r["seed"], r["id"]))
    sb604_aadr = []
    for r in focal_hits["SB604.SG_aadr"]:
        r2 = dict(r)
        r2["id"] = "SB604.SG"
        sb604_aadr.append(r2)
    sb604_aadr.sort(key=lambda r: (r["seed"], r["id"]))
    norwich3_clean = sorted(
        focal_hits["SB604.SG"] + focal_hits["SB605.SG"] + focal_hits["SB676.SG"],
        key=lambda r: (r["seed"], r["id"]),
    )

    cs = {r["seed"] for r in sb604_clean}
    as_ = {r["seed"] for r in sb604_aadr}
    audit_sb604 = [dict(
        target="SB604.SG",
        testable_AA=testable_focal[("SB604.SG", "AA")],
        testable_AB=testable_focal[("SB604.SG", "AB")],
        testable_BB=testable_focal[("SB604.SG", "BB")],
        clean_entries=len(cs),
        clean_participants=len({p for r in sb604_clean for p in (r["a"], r["b"])}),
        aadr_entries=len(as_),
        aadr_participants=len({p for r in sb604_aadr for p in (r["a"], r["b"])}),
        shared_entries=len(cs & as_),
        clean_only_entries=len(cs - as_),
        aadr_only_entries=len(as_ - cs),
        jaccard=round(len(cs & as_) / max(1, len(cs | as_)), 4),
    )]

    broad_totals = Counter()
    broad_totals["Bray_Ashkenazi"] = 467
    for r in behar_labels:
        broad_totals[r["broad"]] += 1

    def cohort_parts(rows: list[dict], filter_id: str | None = None) -> tuple[Counter, Counter]:
        pset = defaultdict(set)
        ecnt = Counter()
        for r in rows:
            if filter_id and r["id"] != filter_id:
                continue
            for cc in ("a", "b"):
                br, _ = part_label(r[cc])
                pset[br].add(r[cc])
                ecnt[br] += 1
        return Counter({k: len(v) for k, v in pset.items()}), ecnt

    p_604, _ = cohort_parts(norwich3_clean, "SB604.SG")
    p_605, _ = cohort_parts(norwich3_clean, "SB605.SG")
    p_676, _ = cohort_parts(norwich3_clean, "SB676.SG")
    p_n3, e_n3 = cohort_parts(norwich3_clean)
    p_orig, _ = cohort_parts(orig_entries)

    enrich_rows = []
    for br, n_tot in sorted(broad_totals.items(), key=lambda x: (-p_n3[x[0]], -x[1], x[0])):
        enrich_rows.append(dict(
            broad_group=br, registered_participants=n_tot,
            sb604_participants=p_604[br], sb604_pct=round(100.0 * p_604[br] / n_tot, 2),
            sb605_participants=p_605[br], sb605_pct=round(100.0 * p_605[br] / n_tot, 2),
            sb676_participants=p_676[br], sb676_pct=round(100.0 * p_676[br] / n_tot, 2),
            norwich3_any_participants=p_n3[br], norwich3_any_pct=round(100.0 * p_n3[br] / n_tot, 2),
            norwich3_endpoint_hits=e_n3[br],
            erfurt_tarrega_participants=p_orig[br], erfurt_tarrega_pct=round(100.0 * p_orig[br] / n_tot, 2),
        ))

    # =========================================================================
    # Module 1A Diploid Audit: GP >= 0.99 3-way (SB604.SG) & 4-way (all 113 Norwich links)
    # on ancibd_h5_35/ch1..22.h5!
    # =========================================================================
    log("Running GP >= 0.99 3-way (SB604.SG) & 4-way (all 113 Norwich links) diploid audit on ancibd_h5_35...")
    union_loc = np.load(work_prep / "both_arrays.npy")
    union_keys = set(zip(chrom_grid[union_loc].tolist(), bp_grid[union_loc].tolist()))
    snp_alleles = {}
    with files["snp"].open("r", encoding="utf8") as f:
        for line in f:
            parts = line.split()
            if not parts[1].isdigit():
                continue
            k = (int(parts[1]), int(parts[3]))
            if k in union_keys:
                snp_alleles[k] = (parts[4], parts[5])

    grid_full = {}
    for tag in ("AA", "AB", "BB"):
        with np.load(work_prep / f"{tag}.npz", allow_pickle=False) as zg:
            loc = zg["loc"]
            grid_full[tag] = dict(
                loc=loc, chrom=chrom_grid[loc], bp=bp_grid[loc],
                g=zg["g"], p=zg["p"], tv=zg["tv"].astype(bool), cm=zg["cm"],
            )

    def idx_in_grid(tag: str, code: str) -> int:
        if tag in ("BB", "AA"):
            return int(code[1:])
        return int(code[1:]) if code[0] == "A" else 1449 + int(code[1:])

    # Combine all 64 Study 14 Norwich links + 49 Study 17 SB604 links = 113 Norwich links
    all_nor_links = read_tsv(args.s14_norwich_links) + read_tsv(args.s17_sb604_links)
    require(len(all_nor_links) == 113, f"Expected 113 total Norwich links, got {len(all_nor_links)}")
    links_by_nor_chr = defaultdict(list)
    for lk in all_nor_links:
        c_v = int(lk["chrom"])
        tier_v = "exploratory_8cm" if "exploratory" in lk["tier"] else "main_12cm"
        for x, y in ((lk["a"], lk["b"]), (lk["b"], lk["a"])):
            if x in NORWICH_ROOTS:
                links_by_nor_chr[(x, c_v)].append(dict(
                    ref=lk["ref"], tier=tier_v, other=y,
                    start_bp=int(lk["start_bp"]), end_bp=int(lk["end_bp"]),
                    start_cm=float(lk["start_cm"]), end_cm=float(lk["end_cm"]),
                    length_cm=float(lk["length_cm"]),
                ))

    orig_by_seed = defaultdict(set)
    for r in orig_entries:
        orig_by_seed[r["seed"]].add(r["id"])
    nor3_by_seed = defaultdict(set)
    for r in norwich3_clean:
        nor3_by_seed[r["seed"]].add(r["id"])

    i14903_row = anc_ids_orig.index("I14903.AG")
    polarity_rows = []
    dip3_sb604 = []
    dip4_rows = []
    seen_dip4_keys = set()

    entries_by_chr = defaultdict(list)
    for r in norwich3_clean:
        entries_by_chr[int(r["chrom"])].append(r)

    for ch in range(1, 23):
        with h5py.File(args.h5_dir / f"ch{ch}.h5", "r") as f:
            samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
            pos = f["variants/POS"][:].astype(np.int32)
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/ALT"][:]])
            af = f["variants/AF_ALL"][:].astype(np.float64)
            gp = f["calldata/GP"][:]

        pos_to_h5 = {int(p): i for i, p in enumerate(pos)}
        aligned = {}
        for tag in ("AA", "AB", "BB"):
            gd = grid_full[tag]
            m_g = np.flatnonzero(gd["chrom"] == ch)
            mb, mh, sf = [], [], []
            for gi in m_g:
                bp_v = int(gd["bp"][gi])
                hi = pos_to_h5.get(bp_v)
                if hi is None or (ch, bp_v) not in snp_alleles:
                    continue
                a1, a2 = snp_alleles[(ch, bp_v)]
                rv, av = ref[hi], alt[hi]
                if (a1, a2) == (rv, av):
                    mb.append(gi); mh.append(hi); sf.append(True)
                elif (a1, a2) == (av, rv):
                    mb.append(gi); mh.append(hi); sf.append(False)
            mb = np.array(mb, dtype=np.int32)
            mh = np.array(mh, dtype=np.int32)
            sf = np.array(sf, dtype=bool)
            aligned[tag] = (mb, mh, sf)

            if tag == "BB":
                loci = gd["loc"][mb]
                raw_14903 = ((packed_orig_mjh[i14903_row, loci // 4] >> (6 - 2 * (loci % 4)).astype("u1")) & 3)
                h5_14903 = gp[mh, samps.index("I14903.AG"), :]
                c_14903 = np.where(sf, 2 - h5_14903.argmax(axis=1), h5_14903.argmax(axis=1))
                v14 = (raw_14903 < 3) & (h5_14903.max(axis=1) >= 0.99) & (c_14903 != 1)
                ag14 = float((raw_14903[v14] == c_14903[v14]).mean())
                ag_nor = {}
                for nid in NORWICH_ROOTS:
                    raw_n = nor_unpacked[nid][loci]
                    h5_n = gp[mh, samps.index(nid), :]
                    c_n = np.where(sf, 2 - h5_n.argmax(axis=1), h5_n.argmax(axis=1))
                    vn = (raw_n < 3) & (h5_n.max(axis=1) >= 0.99) & (c_n != 1)
                    ag_nor[nid] = float((raw_n[vn] == c_n[vn]).mean())
                af_al = np.where(sf, 1.0 - af[mh], af[mh])
                r_af = float(np.corrcoef(gd["p"][mb], af_al)[0, 1])
                require(
                    ag14 >= 0.99 and all(ag_nor[n] >= 0.99 for n in NORWICH_ROOTS) and r_af >= 0.85,
                    f"Polarity check failed chr{ch}: ag14={ag14}, nor={ag_nor}, r={r_af}",
                )
                polarity_rows.append(dict(
                    chrom=ch, bb_matched=len(mb), bb_flipped=int(sf.sum()),
                    i14903_hom_agree=round(ag14, 6),
                    sb604_clean_hom_agree=round(ag_nor["SB604.SG"], 6),
                    sb605_clean_hom_agree=round(ag_nor["SB605.SG"], 6),
                    sb676_clean_hom_agree=round(ag_nor["SB676.SG"], 6),
                    af_corr=round(r_af, 6),
                ))

        for r in entries_by_chr[ch]:
            tag = r["grid"]
            gd = grid_full[tag]
            mb, mh, sf = aligned[tag]
            im1, im2 = idx_in_grid(tag, r["a"]), idx_in_grid(tag, r["b"])
            nor_id = r["id"]
            s_bp, e_bp = int(r["start_bp"]), int(r["end_bp"])
            s_cm, e_cm = float(r["start_cm"]), float(r["end_cm"])
            bp_m = gd["bp"][mb]

            # 3-way diploid check on every SB604.SG direct entry
            if nor_id == "SB604.SG":
                in_w = (bp_m >= s_bp) & (bp_m <= e_bp)
                bi, hi, fl = mb[in_w], mh[in_w], sf[in_w]
                g1, g2, pv, tv_m = gd["g"][im1, bi], gd["g"][im2, bi], gd["p"][bi], gd["tv"][bi]
                gp_n_raw = gp[hi, samps.index(nor_id), :].astype(np.float64)
                gp_n = np.where(fl[:, None], gp_n_raw[:, ::-1], gp_n_raw)
                ok = (g1 < 3) & (g2 < 3) & (gp_n.max(axis=1) >= 0.99)
                g1o, g2o, gpo, po, tvo = g1[ok], g2[ok], gp_n[ok], pv[ok], tv_m[ok]
                n99 = int(ok.sum())
                ibs0_ab = int((np.abs(g1o.astype(int) - g2o.astype(int)) == 2).sum()) if n99 else 0
                an_call = gpo.argmax(axis=1)
                all_hom = (g1o != 1) & (g2o != 1) & (an_call != 1)
                c3_m = all_hom & (np.minimum(np.minimum(g1o, g2o), an_call) != np.maximum(np.maximum(g1o, g2o), an_call))
                c3_all, tv_n99, c3_tv = int(c3_m.sum()), int(tvo.sum()), int((c3_m & tvo).sum())
                llr_1vs = (eval_trio_ll(g1o, g2o, gpo, po)[0] - eval_trio_ll(g1o, g2o, gpo, po)[1]) if n99 else 0.0
                if tv_n99:
                    ll1t, llst = eval_trio_ll(g1o[tvo], g2o[tvo], gpo[tvo], po[tvo])
                    tv_llr_1vs = ll1t - llst
                else:
                    tv_llr_1vs = 0.0
                dip3_sb604.append(dict(
                    seed=r["seed"], grid=tag, chrom=ch, start_bp=s_bp, end_bp=e_bp,
                    start_cm=r["start_cm"], end_cm=r["end_cm"],
                    norwich=nor_id, mod_a=r["a"], mod_b=r["b"],
                    broad_a=r["broad_a"], broad_b=r["broad_b"],
                    n99=n99, ibs0_ab=ibs0_ab, c3_all=c3_all, tv_n99=tv_n99, c3_tv=c3_tv,
                    llr_1vs=round(llr_1vs, 2), tv_llr_1vs=round(tv_llr_1vs, 2),
                    strong_3way=int(c3_all <= 2 and c3_tv == 0 and llr_1vs > 0 and tv_llr_1vs > 0),
                ))

            # 4-way diploid check on EVERY >=4 cM overlap with any of the 113 Norwich links
            for lk in links_by_nor_chr[(nor_id, ch)]:
                ov_s_bp, ov_e_bp = max(s_bp, lk["start_bp"]), min(e_bp, lk["end_bp"])
                ov_s_cm, ov_e_cm = max(s_cm, lk["start_cm"]), min(e_cm, lk["end_cm"])
                if ov_e_bp <= ov_s_bp or (ov_e_cm - ov_s_cm) < 4.0:
                    continue
                other_id = lk["other"]
                other_h5 = H5_ALIAS.get(other_id, other_id)
                if other_h5 not in samps:
                    continue
                d4k = (lk["ref"], r["seed"], nor_id, other_id)
                if d4k in seen_dip4_keys:
                    continue
                seen_dip4_keys.add(d4k)
                in_ov = (bp_m >= ov_s_bp) & (bp_m <= ov_e_bp)
                bi4, hi4, fl4 = mb[in_ov], mh[in_ov], sf[in_ov]
                g1_4, g2_4, p_4, tv_4 = gd["g"][im1, bi4], gd["g"][im2, bi4], gd["p"][bi4], gd["tv"][bi4]
                gpa_r = gp[hi4, samps.index(nor_id), :].astype(np.float64)
                gpb_r = gp[hi4, samps.index(other_h5), :].astype(np.float64)
                gpa = np.where(fl4[:, None], gpa_r[:, ::-1], gpa_r)
                gpb = np.where(fl4[:, None], gpb_r[:, ::-1], gpb_r)
                ok4 = (g1_4 < 3) & (g2_4 < 3) & (gpa.max(axis=1) >= 0.99) & (gpb.max(axis=1) >= 0.99)
                n99_4 = int(ok4.sum())
                if n99_4 == 0:
                    continue
                g1o4, g2o4, gpao4, gpbo4, po4, tvo4 = g1_4[ok4], g2_4[ok4], gpa[ok4], gpb[ok4], p_4[ok4], tv_4[ok4]
                ibs0_4 = int((np.abs(g1o4.astype(int) - g2o4.astype(int)) == 2).sum())
                ca, cb = gpao4.argmax(axis=1), gpbo4.argmax(axis=1)
                hom4 = (g1o4 != 1) & (g2o4 != 1) & (ca != 1) & (cb != 1)
                c4_m = hom4 & (np.maximum(np.maximum(g1o4, g2o4), np.maximum(ca, cb)) != np.minimum(np.minimum(g1o4, g2o4), np.minimum(ca, cb)))
                c4_all, tv_n99_4, c4_tv = int(c4_m.sum()), int(tvo4.sum()), int((c4_m & tvo4).sum())
                ll1, l2a, l2b, lsep = eval_quartet_ll(g1o4, g2o4, gpao4, gpbo4, po4)
                llr_1v2, llr_1vs = ll1 - max(l2a, l2b), ll1 - lsep
                if tv_n99_4:
                    ll1t, l2at, l2bt, lsept = eval_quartet_ll(g1o4[tvo4], g2o4[tvo4], gpao4[tvo4], gpbo4[tvo4], po4[tvo4])
                    tv_llr_1v2, tv_llr_1vs = ll1t - max(l2at, l2bt), ll1t - lsept
                else:
                    tv_llr_1v2 = tv_llr_1vs = 0.0
                is_dual = int(other_id in orig_by_seed[r["seed"]] or other_id in nor3_by_seed[r["seed"]])
                involves_sb604 = int("SB604.SG" in (nor_id, other_id))
                dip4_rows.append(dict(
                    tier=lk["tier"], link_ref=lk["ref"], chrom=ch,
                    ov_cm=round(ov_e_cm - ov_s_cm, 2),
                    start_cm=round(ov_s_cm, 2), end_cm=round(ov_e_cm, 2),
                    norwich=nor_id, linked_medieval=other_id, link_cm=round(lk["length_cm"], 2),
                    involves_sb604=involves_sb604,
                    seed=r["seed"], grid=tag, mod_a=r["a"], mod_b=r["b"],
                    is_direct_dual_carrier=is_dual,
                    monotone_from_norwich=int(other_id in NORWICH_ROOTS),
                    n99=n99_4, ibs0_ab=ibs0_4, c4_all=c4_all, tv_n99=tv_n99_4, c4_tv=c4_tv,
                    llr_1v2=round(llr_1v2, 2), llr_1vs=round(llr_1vs, 2),
                    tv_llr_1v2=round(tv_llr_1v2, 2), tv_llr_1vs=round(tv_llr_1vs, 2),
                    strong_4way=int(c4_all <= 3 and c4_tv <= 1 and llr_1v2 > 0 and llr_1vs > 0 and tv_llr_1v2 > 0 and tv_llr_1vs > 0),
                ))

    # === Module 1B summary tables ===
    panel_n_profiles = Counter(targ_panel_arr)
    panel_sum_rows = []
    for pan in sorted(panel_n_profiles):
        np_p = panel_n_profiles[pan]
        b_e = panel_entries[(pan, "Bray_Ashkenazi")]
        ac_e = panel_entries[(pan, "Ashkenazi_CrossOrBehar")]
        oj_e = panel_entries[(pan, "Other_Jewish_Diaspora")]
        nj_e = panel_entries[(pan, "NonJewish_Control")]
        tot_jew_e = b_e + ac_e + oj_e
        jew_p_set = panel_parts[(pan, "Bray_Ashkenazi")] | panel_parts[(pan, "Ashkenazi_CrossOrBehar")] | panel_parts[(pan, "Other_Jewish_Diaspora")]
        panel_sum_rows.append(dict(
            panel=pan, n_profiles=np_p,
            bray_entries=b_e, bray_entries_per_profile=round(b_e / np_p, 3),
            bray_participants=len(panel_parts[(pan, "Bray_Ashkenazi")]),
            other_jew_entries=oj_e, other_jew_per_profile=round(oj_e / np_p, 3),
            ashk_cross_behar_entries=ac_e,
            total_jew_entries=tot_jew_e, total_jew_per_profile=round(tot_jew_e / np_p, 3),
            total_jew_participants=len(jew_p_set),
            nonjew_entries=nj_e, nonjew_per_profile=round(nj_e / np_p, 3),
            nonjew_participants=len(panel_parts[(pan, "NonJewish_Control")]),
            jew_vs_nonjew_entry_ratio=round((tot_jew_e / max(1, nj_e)), 3),
        ))
    panel_sum_rows.sort(key=lambda r: (-r["bray_entries_per_profile"], -r["total_jew_per_profile"], r["panel"]))

    # Top external historical targets (non-jewish_roots_31) by Jewish direct modern entry count
    top_ext_rows = []
    for gid in ids_6089:
        if gid in jewish_roots_31:
            continue
        je = target_jew_entries[gid]
        if je == 0:
            continue
        m = manifest_by_id[gid]
        top_ext_rows.append(dict(
            target_id=gid, panel=m["primary_nonjewish_panel"],
            mean_ce=m["mean_ce"], date=m["date"], site=m["site"],
            anno_minus=m["anno_minus"],
            jew_entries=je, bray_entries=target_bray_entries[gid],
            other_jew_entries=target_otherjew_entries[gid],
            jew_participants=len(target_jew_parts[gid]),
            nonjew_entries=target_nonjew_entries[gid],
            nonjew_participants=len(target_nonjew_parts[gid]),
        ))
    top_ext_rows.sort(key=lambda r: (-r["jew_entries"], -r["bray_entries"], r["nonjew_entries"], r["target_id"]))

    post1350_hits.sort(key=lambda r: (r["jew_class"] == "NonJewish_Control", r["target_panel"], -float(r["gain"]), r["target_id"], r["seed"]))
    cross_panel_dc.sort(key=lambda r: (r["jew_class"] == "NonJewish_Control", r["network"], -r["ov_cm"], r["seed"]))
    dip3_sb604.sort(key=lambda r: (r["chrom"], float(r["start_cm"]), r["seed"]))
    dip4_rows.sort(key=lambda r: (r["tier"], r["chrom"], r["start_cm"], r["norwich"], r["linked_medieval"], r["seed"]))

    write_tsv(args.out / "gate1_parity.tsv", gate1_rows)
    write_tsv(args.out / "sb604_direct_entries_clean.tsv", sb604_clean, list(sb604_clean[0].keys()) if sb604_clean else ["seed", "id"])
    write_tsv(args.out / "sb604_direct_entries_aadr.tsv", sb604_aadr, list(sb604_aadr[0].keys()) if sb604_aadr else ["seed", "id"])
    write_tsv(args.out / "norwich3_direct_entries_clean.tsv", norwich3_clean, list(norwich3_clean[0].keys()) if norwich3_clean else ["seed", "id"])
    write_tsv(args.out / "sb604_clean_vs_aadr_audit.tsv", audit_sb604)
    write_tsv(args.out / "norwich3_cohort_enrichment.tsv", enrich_rows)
    write_tsv(args.out / "diploid_polarity_qc.tsv", polarity_rows)
    write_tsv(args.out / "sb604_direct_diploid_3way.tsv", dip3_sb604, list(dip3_sb604[0].keys()) if dip3_sb604 else ["seed", "norwich", "c3_all"])
    write_tsv(args.out / "norwich3_direct_diploid_4way.tsv", dip4_rows, list(dip4_rows[0].keys()) if dip4_rows else ["tier", "link_ref", "norwich", "linked_medieval", "seed"])
    write_tsv(args.out / "panel19_modern_summary_by_panel.tsv", panel_sum_rows)
    write_tsv(args.out / "panel19_modern_top_targets_jewish.tsv", top_ext_rows[:200], list(top_ext_rows[0].keys()) if top_ext_rows else ["target_id", "panel"])
    write_tsv(args.out / "panel19_modern_post1350_hits.tsv", post1350_hits, list(post1350_hits[0].keys()) if post1350_hits else ["seed", "target_id"])
    write_tsv(args.out / "panel19_dual_carrier_cross_panel.tsv", cross_panel_dc, list(cross_panel_dc[0].keys()) if cross_panel_dc else ["network", "link_ref", "seed"])

    n3_c0 = sum(1 for r in dip3_sb604 if r["c3_all"] == 0)
    n3_str = sum(r["strong_3way"] for r in dip3_sb604)
    n4_dc = sum(r["is_direct_dual_carrier"] for r in dip4_rows)
    n4_dc_sb604 = sum(1 for r in dip4_rows if r["is_direct_dual_carrier"] == 1 and r["involves_sb604"] == 1)
    n4_dc_sb604_c0 = sum(1 for r in dip4_rows if r["is_direct_dual_carrier"] == 1 and r["involves_sb604"] == 1 and r["c4_all"] == 0)
    log(
        f"STAGE 1 COMPLETE in {time.monotonic() - t0:.1f}s! "
        f"SB604 clean_entries={len(sb604_clean)} (aadr={len(sb604_aadr)}), "
        f"3way_c3_0={n3_c0}/{len(dip3_sb604)} (strong={n3_str}), "
        f"norwich3_4way={len(dip4_rows)} (DC_total={n4_dc}, DC_sb604={n4_dc_sb604}, DC_sb604_c4_0={n4_dc_sb604_c0}), "
        f"panel19_qualifying={total_qualifying_6089:,}, post1350_hits={len(post1350_hits)}, ext_DC={len(cross_panel_dc)}"
    )


if __name__ == "__main__":
    main()
