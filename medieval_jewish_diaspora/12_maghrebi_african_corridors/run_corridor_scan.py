#!/usr/bin/env python3
"""
Study 12 (medieval_jewish_diaspora/12_maghrebi_african_corridors) — Module 1:
Genome-wide orthogonal Maghrebi, Sub-Saharan African, and circum-Mediterranean
corridor discovery across all 43 high-coverage unimputed medieval Jewish burials
(11 Tarrega, 28 Erfurt, 4 Norwich; plus 5 sparse Erfurt logged separately),
using the ratified pattern_atlas catalog (manifest 91f503e7...) and the
14,478-row Tarrega-inclusive 45-panel genotype bundle (8baa81f0...).

Strictly public datasets only; all paths passed via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import time
from typing import Any
from zipfile import ZipFile

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

import adaptive_kinship
import genetic_kinship
import genetic_network
import pattern_atlas
from pattern_atlas.adapters.discovery import load_packed_panel, unpack_dosage
from pattern_atlas.projections import SCALE as PROJ_SCALE
from pattern_atlas.store import AtlasStore

TV_PAIRS = {frozenset(("A", "C")), frozenset(("A", "T")), frozenset(("G", "C")), frozenset(("G", "T"))}
AT_PAIRS = {frozenset(("A", "T"))}
GC_PAIRS = {frozenset(("G", "C"))}
AC_GT_PAIRS = {frozenset(("A", "C")), frozenset(("G", "T"))}

POCKETS_S10 = [
    ("P01", 10, 30, 34), ("P02",  2, 160, 164), ("P03", 21, 16, 20), ("P04",  8, 32, 36),
    ("P05", 22, 42, 46), ("P06",  1, 170, 174), ("P07",  3, 28, 32), ("P08",  3, 96, 100),
    ("P09", 22, 32, 36), ("P10", 20, 44, 48),  ("P11",  1, 206, 210), ("P12",  8,  2,  6),
    ("P13", 14, 30, 34), ("P14",  8, 12, 16),  ("P15", 20, 22, 26), ("P16",  8, 24, 28),
    ("P17", 10, 22, 26), ("P18", 12, 56, 60),  ("P19", 20, 52, 56), ("P20", 10, 114, 118),
]

TARREGA_IBERIAN = {"ROQ2", "ROQ3", "ROQ13"}
TARREGA_WESTERN = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
TARREGA_OTHER = {"ROQ10", "ROQ11", "ROQ12", "ROQ15"}
NORWICH_PRIMARY = {"SB604.SG", "SB605.SG", "SB676.SG", "SB696.SG"}
NORWICH_EXCLUDED_DUP = {"SB606.SG", "SB671.SG"}

ARCHAIC_TARGETS = [
    ("Chimp", "Chimp.REF"),
    ("Altai", "AltaiNeanderthal.DG"),
    ("Vindija", "Vindija.DG"),
    ("Denisova3", "Denisova3.DG"),
    ("UstIshim", "Ust_Ishim.DG"),
    ("Tianyuan", "Tianyuan.AG.BY.AA"),
    ("Mota", "mota.DG"),
    ("HGDP00672", "HGDP00672.DG"),
    ("HGDP00635", "HGDP00635.DG"),
    ("HGDP00568", "HGDP00568.DG"),
    ("I22852_2M", "I22852.AG"),
    ("R70_2M", "R70.SG"),
    ("I18193_2M", "I18193.AG"),
    ("KPN015_2M", "KPN015.AG"),
]

# Pre-registered excluded low-complexity / inversion / MHC spans (GRCh37)
def is_clean_locus(ch: np.ndarray, bp: np.ndarray) -> np.ndarray:
    mhc = (ch == 6) & (bp >= 25_000_000) & (bp <= 35_000_000)
    inv8 = (ch == 8) & (bp >= 7_000_000) & (bp <= 12_000_000)
    return (ch >= 1) & (ch <= 22) & (~mhc) & (~inv8)


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or (list(rows[0].keys()) if rows else ["empty"])
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fmt(x: float | None, nd: int = 5) -> str:
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "nan"
    return f"{x:.{nd}f}"


def load_aadr_anno(anno_path: Path) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        hdr = [h.strip().strip('"') for h in f.readline().rstrip("\n").split("\t")]
        i_gid = 0
        i_mid = next(i for i, h in enumerate(hdr) if h == "Individual ID")
        i_grp = next(i for i, h in enumerate(hdr) if h == "Group ID")
        i_ctry = next(i for i, h in enumerate(hdr) if h == "Political Entity")
        i_loc = next(i for i, h in enumerate(hdr) if h == "Locality")
        i_date = next(i for i, h in enumerate(hdr) if h.startswith("Date mean in BP"))
        i_pub = next(i for i, h in enumerate(hdr) if h == "Publication abbreviation")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_gid, i_mid, i_grp, i_ctry, i_loc, i_date, i_pub):
                continue
            gid = p[i_gid].strip()
            try:
                mean_ce = round(1950.0 - float(p[i_date]), 1)
            except Exception:
                mean_ce = None
            out[gid] = {
                "master_id": p[i_mid].strip(),
                "group_id": p[i_grp].strip(),
                "country": p[i_ctry].strip(),
                "locality": p[i_loc].strip(),
                "mean_ce": mean_ce,
                "pub": p[i_pub].strip(),
            }
    return out


def unpack_rows_cols(packed: np.ndarray, row_idxs: np.ndarray, col_idxs: np.ndarray) -> np.ndarray:
    """Chunked unpack using official pattern_atlas.adapters.discovery.unpack_dosage."""
    n_r = len(row_idxs)
    n_c = len(col_idxs)
    out = np.empty((n_r, n_c), dtype=np.uint8)
    step = 256
    for s in range(0, n_r, step):
        e = min(n_r, s + step)
        out[s:e] = unpack_dosage(packed, row_idxs[s:e], col_idxs)
    return out


def stream_2m_targets(
    aadr_dir: Path,
    bundle_chrom: np.ndarray,
    bundle_bp: np.ndarray,
    bundle_a1: list[str],
    bundle_a2: list[str],
    col_idxs: np.ndarray,
    targets: list[tuple[str, str]],
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Stream AADR 2M.geno.zst once to extract exact genotypes for target IDs on col_idxs."""
    snp_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_zst = aadr_dir / "2M.geno.zst"

    ind_ids = [line.split()[0] for line in ind_path.open() if line.strip()]
    n_ind = len(ind_ids)
    ind_to_row = {gid: i for i, gid in enumerate(ind_ids)}
    row_to_label: dict[int, str] = {}
    for lab, gid in targets:
        if gid not in ind_to_row:
            raise RuntimeError(f"Missing target {gid} in 2M.ind")
        row_to_label[ind_to_row[gid]] = lab

    # Map desired bundle columns -> (local_j, a1, a2)
    pos_to_local: dict[tuple[int, int], tuple[int, str, str]] = {}
    for j, c in enumerate(col_idxs.tolist()):
        pos_to_local[(int(bundle_chrom[c]), int(bundle_bp[c]))] = (j, bundle_a1[c], bundle_a2[c])

    src_idx_list = []
    dst_idx_list = []
    flip_list = []
    n_snp_2m = 0
    with snp_path.open() as f:
        for i, line in enumerate(f):
            n_snp_2m += 1
            p = line.split()
            if not p[1].isdigit():
                continue
            key = (int(p[1]), int(p[3]))
            hit = pos_to_local.get(key)
            if hit is None:
                continue
            j, ba1, ba2 = hit
            sa1, sa2 = p[4], p[5]
            if (sa1, sa2) == (ba1, ba2):
                src_idx_list.append(i)
                dst_idx_list.append(j)
                flip_list.append(False)
            elif (sa1, sa2) == (ba2, ba1):
                src_idx_list.append(i)
                dst_idx_list.append(j)
                flip_list.append(True)

    src_idx = np.array(src_idx_list, dtype=np.int64)
    dst_idx = np.array(dst_idx_list, dtype=np.int64)
    flips = np.array(flip_list, dtype=bool)
    bidx = src_idx >> 2
    shf = (6 - 2 * (src_idx & 3)).astype(np.uint8)

    out = {lab: np.full(len(col_idxs), 3, dtype=np.uint8) for lab, _ in targets}
    rlen = (n_snp_2m + 3) // 4
    proc = subprocess.Popen(
        ["zstdcat", str(geno_zst)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        bufsize=1 << 22,
    )
    assert proc.stdout is not None
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    if hdr[0] != "TGENO" or int(hdr[1]) != n_ind or int(hdr[2]) != n_snp_2m:
        raise RuntimeError(f"Unexpected TGENO header: {hdr}")

    max_row = max(row_to_label.keys())
    for i in range(n_ind):
        buf = proc.stdout.read(rlen)
        if len(buf) != rlen:
            raise RuntimeError(f"Short TGENO read at row {i}")
        lab = row_to_label.get(i)
        if lab is not None:
            arr = np.frombuffer(buf, dtype=np.uint8)
            g = (arr[bidx] >> shf) & 3
            if flips.any():
                gf = g.copy()
                m0 = flips & (g == 0)
                m2 = flips & (g == 2)
                gf[m0] = 2
                gf[m2] = 0
                g = gf
            out[lab][dst_idx] = g
        if i >= max_row:
            break
    proc.stdout.close()
    proc.terminate()
    proc.wait()
    stats = {"n_snp_2m": n_snp_2m, "n_matched": len(src_idx_list), "n_flipped": int(flips.sum())}
    return out, stats


def haploid_allele_freq(dos: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """From uint8 dosages in {0,1,2,3}, treat homozygous calls (0/2) as haploid draws
    and heterozygous calls (1) as 0.5/0.5 (for modern/diploid compatibility), returning
    (n_called, alt2_sum, freq)."""
    valid = dos <= 2
    n_call = valid.sum(axis=0).astype(np.int32)
    # Use 2*p = dosage -> freq = sum(dos) / (2 * n_call)
    a1_sum = np.where(valid, dos, 0).sum(axis=0).astype(np.float64)
    freq = np.where(n_call > 0, a1_sum / (2.0 * np.maximum(n_call, 1)), np.nan)
    return n_call, a1_sum, freq


def find_s10_pocket(ch: int, bp_lo: int, bp_hi: int) -> str:
    hits = []
    for pid, pch, plo, phi in POCKETS_S10:
        if pch == ch and bp_hi >= plo * 1_000_000 and bp_lo <= phi * 1_000_000:
            hits.append(pid)
    return ",".join(hits) if hits else "OUTSIDE_P01_P20"


def chrom_jackknife_mean_se(
    dos_sub: np.ndarray,
    is_target_allele_2: np.ndarray,
    chroms: np.ndarray,
) -> tuple[float, float, int, int]:
    """Compute weighted mean derived-allele draw rate and delete-one-chromosome jackknife SE."""
    # dos_sub: (n_ind, n_m) uint8 in {0,1,2,3}
    valid = dos_sub <= 2
    target_hits = np.where(
        is_target_allele_2[None, :],
        np.where(dos_sub == 2, 1.0, np.where(dos_sub == 1, 0.5, 0.0)),
        np.where(dos_sub == 0, 1.0, np.where(dos_sub == 1, 0.5, 0.0)),
    )
    target_hits = np.where(valid, target_hits, 0.0)
    tot_h = float(target_hits.sum())
    tot_n = int(valid.sum())
    if tot_n == 0:
        return float("nan"), float("nan"), 0, 0
    full_est = tot_h / tot_n

    # Delete-one-chromosome jackknife (weighted by block size, Busing et al. 1999)
    ch_vals = sorted(set(chroms.tolist()))
    if len(ch_vals) < 2:
        return full_est, float("nan"), int(round(tot_h)), tot_n
    b_n = []
    b_h = []
    for ch in ch_vals:
        m = chroms == ch
        cn = int(valid[:, m].sum())
        if cn > 0:
            b_n.append(cn)
            b_h.append(float(target_hits[:, m].sum()))
    g = len(b_n)
    if g < 2:
        return full_est, float("nan"), int(round(tot_h)), tot_n
    var_jk = 0.0
    for cn, ch_sum in zip(b_n, b_h):
        if tot_n - cn <= 0:
            continue
        est_minus = (tot_h - ch_sum) / (tot_n - cn)
        h_j = tot_n / cn
        pseudo = h_j * full_est - (h_j - 1.0) * est_minus
        var_jk += ((pseudo - full_est) ** 2) / (h_j - 1.0)
    se_jk = math.sqrt(max(0.0, var_jk / g))
    return full_est, se_jk, int(round(tot_h)), tot_n


def per_ind_rates(dos_sub: np.ndarray, is_target_allele_2: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    valid = dos_sub <= 2
    hits = np.where(
        is_target_allele_2[None, :],
        np.where(dos_sub == 2, 1.0, np.where(dos_sub == 1, 0.5, 0.0)),
        np.where(dos_sub == 0, 1.0, np.where(dos_sub == 1, 0.5, 0.0)),
    )
    hits = np.where(valid, hits, 0.0)
    n_c = valid.sum(axis=1)
    h_s = hits.sum(axis=1)
    rate = np.where(n_c > 0, h_s / np.maximum(n_c, 1), np.nan)
    return rate, h_s, n_c


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas-store", type=Path, required=True)
    ap.add_argument("--bundle-dir", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--erfurt-norwich-npz", type=Path, required=True)
    ap.add_argument("--tier1-map-npz", type=Path, required=True)
    ap.add_argument("--gh272-npz", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    gates: list[dict[str, Any]] = []
    inputs_log: list[dict[str, Any]] = []

    def log_input(name: str, path: Path, source: str) -> None:
        inputs_log.append({
            "name": name,
            "source": source,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        })

    # =========================================================================
    # MODULE 0: Ratified Atlas, Bundle, and Polarity Gates
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Loading ratified atlas-catalog from {args.atlas_store}...", flush=True)
    store = AtlasStore.load(args.atlas_store, verify_digests=True, load_profiles=False, load_incidences=False)
    manifest_path = args.atlas_store / "manifest.json"
    manifest_sha = sha256_file(manifest_path)
    manifest_obj = json.loads(manifest_path.read_text())

    rp_verts = [v for v in store.vertices.values() if v.builder == "rare_pair"]
    sld_verts = [v for v in store.vertices.values() if v.builder == "short_ld"]
    rp_cols_set = set()
    rp_col_req: dict[int, set[int]] = defaultdict(set)
    for v in rp_verts:
        m0, m1 = v.metadata["markers"]
        c0, c1 = int(m0["col"]), int(m1["col"])
        a0, a1 = int(m0["draw"]), int(m1["draw"])
        rp_cols_set.add(c0)
        rp_cols_set.add(c1)
        rp_col_req[c0].add(a0)
        rp_col_req[c1].add(a1)

    ok_a = (
        len(store.vertices) == 37080
        and len(rp_verts) == 7578
        and len(sld_verts) == 13801
        and len(rp_cols_set) == 8425
        and pattern_atlas.__version__ == "0.1.0"
        and manifest_sha == "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
    )
    gates.append({
        "gate": "Gate0a_RatifiedAtlas_Verify",
        "status": "PASS" if ok_a else "FAIL",
        "observed": f"pa={pattern_atlas.__version__};manifest={manifest_sha[:12]};v={len(store.vertices)};rp={len(rp_verts)};rp_cols={len(rp_cols_set)};sld={len(sld_verts)}",
        "requirement": "pa=0.1.0;manifest=91f503e7...;v=37080;rp=7578;rp_cols=8425;sld=13801",
    })
    if not ok_a:
        raise RuntimeError(f"Gate0a FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0a PASS ({gates[-1]['observed']})", flush=True)

    log_input("atlas-catalog/manifest.json", manifest_path, f"genetic-pattern-atlas@9b93941 (pattern_atlas {pattern_atlas.__version__})")
    log_input("merged_45panel_tarrega/merge_manifest.tsv", args.bundle_dir / "merge_manifest.tsv", "genetic-networks bundle 8baa81f0")
    log_input("merged_45panel_tarrega/panel.tsv", args.bundle_dir / "panel.tsv", "genetic-networks bundle 8baa81f0")
    log_input("merged_45panel_tarrega/markers.snp", args.bundle_dir / "markers.snp", "genetic-networks bundle 8baa81f0")
    log_input("roquetes_11_called.npz", args.tarrega_npz, "ENA PRJEB107193 public calls")
    log_input("erfurt_norwich_50_aut.npz", args.erfurt_norwich_npz, "AADR v66.p1 medieval Jewish public calls")
    log_input("tier1_full.npz", args.tier1_map_npz, "AADR v66.p1 public SNP coordinate map")
    log_input("v66.p1_1240K.aadr.PUB.anno", args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 metadata")
    log_input("v66.p1_2M_compatibility.aadr.patch.PUB.snp", args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp", "AADR v66.p1 2M map")
    log_input("v66.p1_2M_compatibility.aadr.patch.PUB.ind", args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 2M roster")
    log_input("tier2_matched.npz", args.gh272_npz, "Gladstein-Hammer public Ashkenazi panel (n=272)")

    # Load 14,478-row packed bundle metadata + packed_mat
    print(f"[{time.time()-t0:.1f}s] Loading 14,478-row bundle metadata & packed matrix...", flush=True)
    brows = list(csv.DictReader((args.bundle_dir / "panel.tsv").open(), delimiter="\t"))
    n_brows = len(brows)
    gid_to_brow = {r["genetic_id"]: i for i, r in enumerate(brows)}
    mid_to_brows: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(brows):
        mid_to_brows[r["master_id"]].append(i)

    # Parse markers.snp
    b_chrom_l, b_cm_l, b_bp_l, b_a1_l, b_a2_l, b_tv_l, b_pair_l = [], [], [], [], [], [], []
    pos_to_bcol: dict[tuple[int, int], int] = {}
    with (args.bundle_dir / "markers.snp").open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            ch = int(p[1])
            cm = float(p[2])
            bp = int(p[3])
            a1, a2 = p[4], p[5]
            b_chrom_l.append(ch)
            b_cm_l.append(cm)
            b_bp_l.append(bp)
            b_a1_l.append(a1)
            b_a2_l.append(a2)
            pair = frozenset((a1, a2))
            b_tv_l.append(pair in TV_PAIRS)
            if pair in GC_PAIRS:
                b_pair_l.append("GC")
            elif pair in AT_PAIRS:
                b_pair_l.append("AT")
            elif pair in AC_GT_PAIRS:
                b_pair_l.append("AC_GT")
            else:
                b_pair_l.append("TS")
            if ch <= 22:
                pos_to_bcol[(ch, bp)] = idx

    b_chrom = np.array(b_chrom_l, dtype=np.int16)
    b_cm = np.array(b_cm_l, dtype=np.float64)
    b_bp = np.array(b_bp_l, dtype=np.int64)
    b_tv = np.array(b_tv_l, dtype=bool)
    b_pair = np.array(b_pair_l)
    n_markers = len(b_chrom)
    print(f"[{time.time()-t0:.1f}s] Loaded {n_markers} bundle markers ({int(b_tv.sum())} TVs), {n_brows} rows", flush=True)

    bp_npz = np.load(args.bundle_dir / "panel.npz", allow_pickle=False)
    packed_mat = bp_npz["packed_mat"]

    # Map 1,145,078 SNP array (roquetes_11 + erfurt_norwich_50) onto bundle columns
    tmap = np.load(args.tier1_map_npz, allow_pickle=False)
    t_chr = tmap["chrom"]
    t_bp = tmap["bp37"]
    map_to_bundle = np.array([pos_to_bcol.get((int(c), int(b)), -1) for c, b in zip(t_chr.tolist(), t_bp.tolist())], dtype=np.int64)
    if np.any(map_to_bundle < 0):
        raise RuntimeError(f"Unmapped SNPs from tier1_full: {int((map_to_bundle < 0).sum())}")

    rq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    rq_ids = [str(x) for x in rq_npz["individuals"].tolist()]
    rq_geno = rq_npz["merged_geno"]  # (11, 1145078) uint8

    en_npz = np.load(args.erfurt_norwich_npz, allow_pickle=False)
    en_gids = [str(x) for x in en_npz["genetic_id"].tolist()]
    en_iids = [str(x) for x in en_npz["indiv_id"].tolist()]
    en_sites = [str(x) for x in en_npz["site"].tolist()]
    en_grps = [str(x) for x in en_npz["group"].tolist()]
    en_geno = en_npz["aut_geno"]  # (50, 1145078) uint8

    # Gate0b: verify exact concordance between bundle and roquetes_11 + erfurt_norwich_50
    all_bcols_1145k = map_to_bundle
    concord_checks = []
    for test_gid, src_arr in [
        ("ROQ2", rq_geno[rq_ids.index("ROQ2")]),
        ("ROQ4", rq_geno[rq_ids.index("ROQ4")]),
        ("ROQ13", rq_geno[rq_ids.index("ROQ13")]),
        ("SB604.SG", en_geno[en_gids.index("SB604.SG")]),
        ("SB605.SG", en_geno[en_gids.index("SB605.SG")]),
        ("SB676.SG", en_geno[en_gids.index("SB676.SG")]),
        ("I13864.AG", en_geno[en_gids.index("I13864.AG")]),
        ("I14852.AG.TW", en_geno[en_gids.index("I14852.AG.TW")]),
    ]:
        brow = gid_to_brow[test_gid]
        b_vec = unpack_rows_cols(packed_mat, np.array([brow], dtype=np.int64), all_bcols_1145k)[0]
        both = ((b_vec == 0) | (b_vec == 2)) & ((src_arr == 0) | (src_arr == 2))
        n_sh = int(both.sum())
        n_eq = int((b_vec[both] == src_arr[both]).sum())
        rate = n_eq / max(1, n_sh)
        concord_checks.append((test_gid, n_eq, n_sh, rate))
    min_conc = min(x[3] for x in concord_checks)
    ok_b = min_conc >= 0.9995 and all(x[2] >= 200_000 for x in concord_checks)
    gates.append({
        "gate": "Gate0b_ExtraMedieval_Concordance",
        "status": "PASS" if ok_b else "FAIL",
        "observed": ";".join(f"{g}:{e}/{n}={r:.6f}" for g, e, n, r in concord_checks),
        "requirement": "all >= 0.9995 on >= 200k shared hom calls",
    })
    if not ok_b:
        raise RuntimeError(f"Gate0b FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0b PASS (min concordance={min_conc:.6f})", flush=True)

    # =========================================================================
    # Build Disjoint Cohorts & Medieval Jewish Master Roster (43 primary + 5 sparse)
    # =========================================================================
    anno = load_aadr_anno(args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno")

    # Assemble 43 primary + 5 sparse medieval Jewish records
    # Each entry: dict(label, master_id, site, stratum, assay, source, brow_idx or extra_arr_ref)
    mj_records: list[dict[str, Any]] = []
    mj_master_ids: set[str] = set()
    mj_bundle_rows: set[int] = set()

    # 1) 28 Erfurt primary from bundle
    en_grp_by_iid = {}
    for gid, iid, site, grp in zip(en_gids, en_iids, en_sites, en_grps):
        en_grp_by_iid[iid] = (site, grp)

    erfurt_bundle_gids = [
        "I13861.AG", "I13862.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG",
        "I13866.AG", "I13867.AG", "I13868.AG", "I13869.AG", "I13870.AG",
        "I14736.AG", "I14737.AG", "I14738.SG", "I14739.AG", "I14740.SG",
        "I14741.AG.TW", "I14846.AG", "I14847.SG", "I14850.AG", "I14851.AG",
        "I14852.AG.TW", "I14853.AG", "I14855.AG", "I14897.AG.TW", "I14898.AG",
        "I14901.AG", "I14903.AG", "I14904.AG",
    ]
    for gid in erfurt_bundle_gids:
        brow = gid_to_brow[gid]
        mid = brows[brow]["master_id"]
        _, grp = en_grp_by_iid.get(mid, ("Erfurt", anno.get(gid, {}).get("group_id", "")))
        if "lowEastEU" in grp:
            strat = "Erfurt_ME"
        elif "highEastEU" in grp:
            strat = "Erfurt_EU"
        else:
            strat = "Erfurt_Other"
        assay = "TW" if ".TW" in gid else ("SG" if ".SG" in gid else "AG")
        mj_records.append({
            "genetic_id": gid, "master_id": mid, "site": "Erfurt", "stratum": strat,
            "assay": assay, "tier": "primary", "source": "bundle", "brow": brow,
        })
        mj_master_ids.add(mid)
        mj_bundle_rows.add(brow)

    # 2) 5 sparse Erfurt (< 16k SNPs) from erfurt_norwich_50_aut.npz
    for gid in ["I14848.AG", "I14849.AG", "I14854.AG", "I14899.AG", "I14900.AG"]:
        eidx = en_gids.index(gid)
        mid = en_iids[eidx]
        mj_records.append({
            "genetic_id": gid, "master_id": mid, "site": "Erfurt", "stratum": "Erfurt_Sparse",
            "assay": "AG", "tier": "sparse", "source": "erfurt_norwich_50", "eidx": eidx,
        })
        mj_master_ids.add(mid)

    # 3) 4 Norwich primary (3 bundle + SB696.SG extra; SB606/SB671 excluded as duplicates)
    for gid in ["SB604.SG", "SB605.SG", "SB676.SG"]:
        brow = gid_to_brow[gid]
        mid = brows[brow]["master_id"]
        mj_records.append({
            "genetic_id": gid, "master_id": mid, "site": "Norwich", "stratum": "Norwich",
            "assay": "SG", "tier": "primary", "source": "bundle", "brow": brow,
        })
        mj_master_ids.add(mid)
        mj_bundle_rows.add(brow)
    sb696_eidx = en_gids.index("SB696.SG")
    mj_records.append({
        "genetic_id": "SB696.SG", "master_id": "SB696", "site": "Norwich", "stratum": "Norwich",
        "assay": "SG", "tier": "primary", "source": "erfurt_norwich_50", "eidx": sb696_eidx,
    })
    mj_master_ids.add("SB696")

    # 4) 11 Tarrega primary (7 bundle + 4 roquetes_11 extra)
    for rqid in rq_ids:
        strat = (
            "Tarrega_Iberian" if rqid in TARREGA_IBERIAN
            else ("Tarrega_Western" if rqid in TARREGA_WESTERN else "Tarrega_Other")
        )
        if rqid in gid_to_brow:
            brow = gid_to_brow[rqid]
            mj_records.append({
                "genetic_id": rqid, "master_id": rqid, "site": "Tarrega", "stratum": strat,
                "assay": "TW_WGS", "tier": "primary", "source": "bundle", "brow": brow,
            })
            mj_bundle_rows.add(brow)
        else:
            mj_records.append({
                "genetic_id": rqid, "master_id": rqid, "site": "Tarrega", "stratum": strat,
                "assay": "TW_WGS", "tier": "primary", "source": "roquetes_11", "rqidx": rq_ids.index(rqid),
            })
        mj_master_ids.add(rqid)

    mj_primary = [r for r in mj_records if r["tier"] == "primary"]
    mj_sparse = [r for r in mj_records if r["tier"] == "sparse"]
    assert len(mj_primary) == 43 and len(mj_sparse) == 5, (len(mj_primary), len(mj_sparse))

    # Build strictly disjoint ancient reference & comparator cohorts from the 14,478-row bundle
    cohorts: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(brows):
        if i in mj_bundle_rows or r["master_id"] in mj_master_ids:
            continue
        own = r["owning_panel"]
        own_set = set(own.split(","))
        ctry = r["country"]
        a = anno.get(r["genetic_id"], {})
        grp = a.get("group_id", r.get("group", ""))

        if "maghreb_canaries" in own_set:
            cohorts["Maghreb_Core"].append(i)
            if ctry == "Canary Islands":
                cohorts["Canary_Guanche"].append(i)
            else:
                cohorts["Maghreb_Prehistoric"].append(i)
        elif ctry == "Algeria" and ("Berber" in grp or "Khenchela" in grp):
            cohorts["Numidia_Berber"].append(i)
        elif own == "sub_saharan_africa":
            cohorts["SSA_All"].append(i)
            if ctry in ("Kenya", "Tanzania"):
                cohorts["SSA_East_Pure"].append(i)
            else:
                cohorts["SSA_WCS"].append(i)
                if ctry != "Saint Helena":
                    cohorts["SSA_WCS_NoStHelena"].append(i)
        elif own == "swahili_coast":
            cohorts["Swahili_Coast"].append(i)
            cohorts["SSA_All"].append(i)
        elif own == "nubia_kulubnarti":
            cohorts["Nubia_Kulubnarti"].append(i)
        elif "punic_greek_med" in own_set:
            if "oAfrica" in grp:
                cohorts["Punic_oAfrica"].append(i)
            else:
                cohorts["Punic_Core_Med"].append(i)
        elif "middle_east" in own_set:
            cohorts["Levant_MiddleEast"].append(i)
        elif "roman_italy" in own_set:
            cohorts["Roman_Italy"].append(i)
        elif "roman_iberia" in own_set:
            cohorts["Roman_Iberia"].append(i)
        elif "roman_anatolia" in own_set:
            cohorts["Roman_Anatolia"].append(i)
        elif "medieval_mediterranean" in own_set:
            cohorts["Medieval_Med"].append(i)
        elif "medieval_nw_europe" in own_set:
            cohorts["Medieval_NW_Europe"].append(i)

    # Split Medieval_NW_Europe deterministically into calibration (first 250) and empirical null (next 250)
    nw_all = cohorts["Medieval_NW_Europe"]
    cohorts["Med_NW_EUR_Cal"] = nw_all[:250]
    cohorts["Med_NW_EUR_Null"] = nw_all[250:500]
    cohorts["SSA_East_Combined"] = cohorts["SSA_East_Pure"] + cohorts["Swahili_Coast"]

    # Gate0d: verify zero overlap between medieval Jewish target rows and ANY reference/comparator cohort
    all_ref_rows = set()
    for cname, rlist in cohorts.items():
        all_ref_rows.update(rlist)
    overlap_mj = all_ref_rows & mj_bundle_rows
    ok_d = len(overlap_mj) == 0 and len(cohorts["Maghreb_Core"]) == 47 and len(cohorts["Levant_MiddleEast"]) >= 130
    gates.append({
        "gate": "Gate0d_CohortDisjointness",
        "status": "PASS" if ok_d else "FAIL",
        "observed": f"mj_primary={len(mj_primary)};mj_overlap={len(overlap_mj)};Maghreb={len(cohorts['Maghreb_Core'])}(Pre={len(cohorts['Maghreb_Prehistoric'])},Guanche={len(cohorts['Canary_Guanche'])});Numidia={len(cohorts['Numidia_Berber'])};SSA_WCS={len(cohorts['SSA_WCS'])};SSA_East={len(cohorts['SSA_East_Pure'])};Swahili={len(cohorts['Swahili_Coast'])};Nubia={len(cohorts['Nubia_Kulubnarti'])};PunicCore={len(cohorts['Punic_Core_Med'])};PunicOAf={len(cohorts['Punic_oAfrica'])};Levant={len(cohorts['Levant_MiddleEast'])};RomIt={len(cohorts['Roman_Italy'])};RomIb={len(cohorts['Roman_Iberia'])};MedNW={len(cohorts['Medieval_NW_Europe'])}",
        "requirement": "mj_overlap=0;Maghreb=47;Levant>=130",
    })
    if not ok_d:
        raise RuntimeError(f"Gate0d FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0d PASS: {gates[-1]['observed']}", flush=True)

    # =========================================================================
    # Build unified autosomal transversion + rare_pair marker column set
    # =========================================================================
    clean_tv_mask = is_clean_locus(b_chrom, b_bp) & b_tv
    # Include every rare_pair column too (all 8,425 are autosomal TVs; keep track of clean vs all)
    tv_cols = np.flatnonzero(clean_tv_mask | np.isin(np.arange(n_markers), list(rp_cols_set)))
    tv_col_to_local = {int(c): j for j, c in enumerate(tv_cols.tolist())}
    tv_clean_local = is_clean_locus(b_chrom[tv_cols], b_bp[tv_cols])
    tv_chrom = b_chrom[tv_cols]
    tv_bp = b_bp[tv_cols]
    tv_cm = b_cm[tv_cols]
    tv_pair = b_pair[tv_cols]
    n_tv = len(tv_cols)
    print(f"[{time.time()-t0:.1f}s] Selected {n_tv} autosomal transversion columns ({int(tv_clean_local.sum())} clean)", flush=True)

    # Stream AADR 2M once on tv_cols for archaics + key non-bundle/polarity targets (Gate0c)
    print(f"[{time.time()-t0:.1f}s] Streaming AADR 2M.geno.zst for {len(ARCHAIC_TARGETS)} archaic & anchor profiles...", flush=True)
    a2m_dos, a2m_stats = stream_2m_targets(
        args.aadr_dir, b_chrom, b_bp, b_a1_l, b_a2_l, tv_cols, ARCHAIC_TARGETS
    )
    print(f"[{time.time()-t0:.1f}s] 2M stream complete: {a2m_stats}", flush=True)

    # Gate0c: Verify 2M vs bundle polarity on I22852.AG, R70.SG, I18193.AG, KPN015.AG
    pol2m = []
    for lab, gid in [("I22852_2M", "I22852.AG"), ("R70_2M", "R70.SG"), ("I18193_2M", "I18193.AG"), ("KPN015_2M", "KPN015.AG")]:
        brow = gid_to_brow[gid]
        bvec = unpack_rows_cols(packed_mat, np.array([brow], dtype=np.int64), tv_cols)[0]
        mvec = a2m_dos[lab]
        both = ((bvec == 0) | (bvec == 2)) & ((mvec == 0) | (mvec == 2))
        n_sh = int(both.sum())
        n_eq = int((bvec[both] == mvec[both]).sum())
        pol2m.append((gid, n_eq, n_sh, n_eq / max(1, n_sh)))
    ok_c = all(r >= 0.995 and n >= 50_000 for _, _, n, r in pol2m)
    gates.append({
        "gate": "Gate0c_2M_Archaic_Polarity",
        "status": "PASS" if ok_c else "FAIL",
        "observed": ";".join(f"{g}:{e}/{n}={r:.6f}" for g, e, n, r in pol2m) + f";matched={a2m_stats['n_matched']}/{n_tv};flipped={a2m_stats['n_flipped']}",
        "requirement": "all 4 anchors >= 0.995 on >= 50k TVs",
    })
    if not ok_c:
        raise RuntimeError(f"Gate0c FAILED: {gates[-1]}")
    print(f"[{time.time()-t0:.1f}s] Gate0c PASS ({gates[-1]['observed']})", flush=True)

    write_tsv(args.out_dir / "validation_gates.tsv", gates)
    write_tsv(args.out_dir / "inputs.tsv", inputs_log + [
        {"name": "software_versions", "source": "toolkit_environment", "bytes": 0,
         "sha256": f"ak={adaptive_kinship.__version__};gk={genetic_kinship.__version__};gn={genetic_network.__version__};pa={pattern_atlas.__version__}"}
    ])

    # Unpack all needed rows on tv_cols (~2,450 rows x ~215k TVs = ~520 MB RAM)
    need_brows = sorted(all_ref_rows | mj_bundle_rows)
    brow_to_u = {r: i for i, r in enumerate(need_brows)}
    print(f"[{time.time()-t0:.1f}s] Unpacking {len(need_brows)} bundle rows x {n_tv} TVs...", flush=True)
    U_dos = unpack_rows_cols(packed_mat, np.array(need_brows, dtype=np.int64), tv_cols)
    print(f"[{time.time()-t0:.1f}s] Unpacked U_dos shape={U_dos.shape} ({U_dos.nbytes/(1<<20):.1f} MB)", flush=True)

    # Assemble (48, n_tv) medieval Jewish dosage matrix on tv_cols (43 primary + 5 sparse)
    # Map 1145k indices -> local tv_cols indices
    bcol_to_1145k = {int(bcol): idx_1145k for idx_1145k, bcol in enumerate(map_to_bundle.tolist())}
    tv_1145k_src = []
    tv_1145k_dst = []
    for j, bcol in enumerate(tv_cols.tolist()):
        s_i = bcol_to_1145k.get(bcol)
        if s_i is not None:
            tv_1145k_src.append(s_i)
            tv_1145k_dst.append(j)
    tv_1145k_src_arr = np.array(tv_1145k_src, dtype=np.int64)
    tv_1145k_dst_arr = np.array(tv_1145k_dst, dtype=np.int64)

    mj_dos = np.full((len(mj_records), n_tv), 3, dtype=np.uint8)
    for m_i, rec in enumerate(mj_records):
        if rec["source"] == "bundle":
            mj_dos[m_i] = U_dos[brow_to_u[rec["brow"]]]
        elif rec["source"] == "roquetes_11":
            mj_dos[m_i, tv_1145k_dst_arr] = rq_geno[rec["rqidx"], tv_1145k_src_arr]
        elif rec["source"] == "erfurt_norwich_50":
            mj_dos[m_i, tv_1145k_dst_arr] = en_geno[rec["eidx"], tv_1145k_src_arr]

    mj_prim_idxs = np.array([i for i, r in enumerate(mj_records) if r["tier"] == "primary"], dtype=np.int64)
    mj_dos_prim = mj_dos[mj_prim_idxs]

    def cohort_dos(cname: str) -> np.ndarray:
        return U_dos[[brow_to_u[r] for r in cohorts[cname]]]

    # Precompute allele frequencies across every ancient corridor on tv_cols
    print(f"[{time.time()-t0:.1f}s] Computing reference corridor allele frequencies on {n_tv} TVs...", flush=True)
    af: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cname in [
        "Maghreb_Core", "Maghreb_Prehistoric", "Canary_Guanche", "Numidia_Berber",
        "SSA_All", "SSA_WCS", "SSA_WCS_NoStHelena", "SSA_East_Pure", "Swahili_Coast",
        "SSA_East_Combined", "Nubia_Kulubnarti", "Punic_Core_Med", "Punic_oAfrica",
        "Levant_MiddleEast", "Roman_Italy", "Roman_Iberia", "Roman_Anatolia",
        "Medieval_Med", "Medieval_NW_Europe", "Med_NW_EUR_Cal", "Med_NW_EUR_Null",
    ]:
        af[cname] = haploid_allele_freq(cohort_dos(cname))

    # Archaic state masks for allele==2 (A1) vs allele==0 (A2)
    # Human-derived for allele==2 means Chimp/Altai/Vindija/Denisova3 have 0 copies of allele 2 (i.e. dos == 0 where called, and >= 2 of 4 archaics called including Chimp or Neanderthal)
    arch_list = [a2m_dos["Chimp"], a2m_dos["Altai"], a2m_dos["Vindija"], a2m_dos["Denisova3"]]
    arch_called_cnt = sum((a <= 2).astype(np.int8) for a in arch_list)
    # allele 2 absent in all called archaics (every called archaic is hom 0)
    arch_no_a2 = (arch_called_cnt >= 2) & np.all([(a == 0) | (a == 3) for a in arch_list], axis=0)
    # allele 0 absent in all called archaics (every called archaic is hom 2)
    arch_no_a0 = (arch_called_cnt >= 2) & np.all([(a == 2) | (a == 3) for a in arch_list], axis=0)

    # =========================================================================
    # EXP 1A: Orthogonal atlas-catalog rare_pair corridor tagger (7,578 vertices)
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 1A: Orthogonal rare_pair corridor tagger across 7,578 vertices...", flush=True)
    n_rp = len(rp_verts)
    rp_c0 = np.array([tv_col_to_local[int(v.metadata["markers"][0]["col"])] for v in rp_verts], dtype=np.int64)
    rp_c1 = np.array([tv_col_to_local[int(v.metadata["markers"][1]["col"])] for v in rp_verts], dtype=np.int64)
    rp_req0 = np.array([2 if int(v.metadata["markers"][0]["draw"]) == 1 else 0 for v in rp_verts], dtype=np.uint8)
    rp_req1 = np.array([2 if int(v.metadata["markers"][1]["draw"]) == 1 else 0 for v in rp_verts], dtype=np.uint8)

    # Bit-exact parity check against native projections.zip on 200 sampled rare_pair vertices
    proj_people = store.projections.people
    n_proj = len(proj_people)
    proj_brows = np.array([gid_to_brow[gid] for _, gid in proj_people], dtype=np.int64)
    samp_rp = np.linspace(0, n_rp - 1, min(200, n_rp), dtype=np.int64)
    samp_cols = sorted({int(v.metadata["markers"][k]["col"]) for j in samp_rp for v in (rp_verts[j],) for k in (0, 1)})
    samp_col_map = {c: i for i, c in enumerate(samp_cols)}
    samp_dos = unpack_rows_cols(packed_mat, proj_brows, np.array(samp_cols, dtype=np.int64))
    rp_parity_mm = 0
    rp_parity_cells = 0
    loc = store.projections.location
    with ZipFile(args.atlas_store / "projections.zip") as zf:
        for j in samp_rp.tolist():
            v = rp_verts[j]
            m0, m1 = v.metadata["markers"]
            g0 = samp_dos[:, samp_col_map[int(m0["col"])]]
            g1 = samp_dos[:, samp_col_map[int(m1["col"])]]
            req0_v = 2 if int(m0["draw"]) == 1 else 0
            req1_v = 2 if int(m1["draw"]) == 1 else 0
            obs = ((g0 == 0) | (g0 == 2)) & ((g1 == 0) | (g1 == 2))
            hit = obs & (g0 == req0_v) & (g1 == req1_v)
            gi, col_j = loc[v.vertex_id]
            raw = np.frombuffer(zf.read(str(gi)), dtype="<u2")
            native = raw[col_j * n_proj:(col_j + 1) * n_proj]
            exp_val = np.where(~obs, 65535, np.where(hit, PROJ_SCALE, 0)).astype(np.uint16)
            rp_parity_mm += int((native != exp_val).sum())
            rp_parity_cells += n_proj
    if rp_parity_mm != 0:
        raise RuntimeError(f"rare_pair projections.zip parity mismatch: {rp_parity_mm}/{rp_parity_cells}")
    gates.append({
        "gate": "Gate0e_RarePair_ProjectionsParity",
        "status": "PASS",
        "observed": f"0/{rp_parity_cells} mismatches across {len(samp_rp)} sampled rare_pair vertices",
        "requirement": "0 mismatches against native projections.zip",
    })
    write_tsv(args.out_dir / "validation_gates.tsv", gates)
    print(f"[{time.time()-t0:.1f}s] Gate0e PASS (0/{rp_parity_cells} rare_pair parity mismatches)", flush=True)

    def eval_rare_pairs(dos_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return (n_carried, n_callable) per vertex for a (N, n_tv) dosage matrix.
        Matches atlas-catalog native rule: homozygote draw == req on both markers."""
        g0 = dos_mat[:, rp_c0]
        g1 = dos_mat[:, rp_c1]
        call = ((g0 == 0) | (g0 == 2)) & ((g1 == 0) | (g1 == 2))
        hit = (g0 == rp_req0[None, :]) & (g1 == rp_req1[None, :])
        return hit.sum(axis=0).astype(np.int32), call.sum(axis=0).astype(np.int32)

    rp_stats: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cname in [
        "Maghreb_Core", "Maghreb_Prehistoric", "Canary_Guanche", "Numidia_Berber",
        "SSA_All", "SSA_WCS", "SSA_East_Pure", "Swahili_Coast", "SSA_East_Combined",
        "Nubia_Kulubnarti", "Punic_Core_Med", "Punic_oAfrica", "Levant_MiddleEast",
        "Roman_Italy", "Roman_Iberia", "Roman_Anatolia", "Medieval_Med",
        "Medieval_NW_Europe", "Med_NW_EUR_Cal", "Med_NW_EUR_Null",
    ]:
        h, c = eval_rare_pairs(cohort_dos(cname))
        rp_stats[cname] = (h, c, np.where(c > 0, h / np.maximum(c, 1), np.nan))

    mj_rp_g0 = mj_dos_prim[:, rp_c0]
    mj_rp_g1 = mj_dos_prim[:, rp_c1]
    mj_rp_call = ((mj_rp_g0 == 0) | (mj_rp_g0 == 2)) & ((mj_rp_g1 == 0) | (mj_rp_g1 == 2))
    mj_rp_hit = (mj_rp_g0 == rp_req0[None, :]) & (mj_rp_g1 == rp_req1[None, :])

    # Classify each of 7,578 rare_pair vertices into mutually exclusive orthogonal corridor tags
    # (Audit Addendum: require h_target >= 2 and >= 5x specificity ratio to eliminate 1/8 noise and close 0.02-0.05 gap)
    h_mag, c_mag, p_mag = rp_stats["Maghreb_Core"]
    h_ssa, c_ssa, p_ssa = rp_stats["SSA_All"]
    h_wcs, c_wcs, p_wcs = rp_stats["SSA_WCS"]
    h_ep,  c_ep,  p_ep  = rp_stats["SSA_East_Pure"]
    h_sw,  c_sw,  p_sw  = rp_stats["Swahili_Coast"]
    h_ec,  c_ec,  p_ec  = rp_stats["SSA_East_Combined"]
    h_nub, c_nub, p_nub = rp_stats["Nubia_Kulubnarti"]
    h_pun, c_pun, p_pun = rp_stats["Punic_Core_Med"]
    h_lev, c_lev, p_lev = rp_stats["Levant_MiddleEast"]
    h_eur, c_eur, p_eur = rp_stats["Medieval_NW_Europe"]

    # Precompute archaic & Neanderthal-excess status for every rare_pair vertex
    # non_nean: neither marker has Neanderthal (Altai or Vindija) > Chimp for its required allele
    def marker_is_non_nean(loc_arr: np.ndarray, req_arr: np.ndarray) -> np.ndarray:
        def draw_rate(arr_dos: np.ndarray) -> np.ndarray:
            g = arr_dos[loc_arr]
            return np.where(g == 3, np.nan, np.where(req_arr == 2, g / 2.0, (2.0 - g) / 2.0))
        ch = draw_rate(a2m_dos["Chimp"])
        al = draw_rate(a2m_dos["Altai"])
        vi = draw_rate(a2m_dos["Vindija"])
        nean_max = np.fmax(al, vi)
        # Non-Neanderthal if Neanderthal does not carry target allele above Chimp (or both 0)
        return np.isnan(nean_max) | (nean_max == 0.0) | (~np.isnan(ch) & (nean_max <= ch + 1e-6))

    rp_non_nean = marker_is_non_nean(rp_c0, rp_req0) & marker_is_non_nean(rp_c1, rp_req1)
    rp_both_der = (
        np.where(rp_req0 == 2, arch_no_a2[rp_c0], arch_no_a0[rp_c0])
        & np.where(rp_req1 == 2, arch_no_a2[rp_c1], arch_no_a0[rp_c1])
    )
    rp_is_chr16p11 = (tv_chrom[rp_c0] == 16) & (tv_bp[rp_c0] >= 32_000_000) & (tv_bp[rp_c0] <= 36_000_000)

    rp_tag = ["OTHER"] * n_rp
    for j in range(n_rp):
        if c_eur[j] < 20 or p_eur[j] > 0.015:
            continue
        if c_lev[j] >= 10 and p_lev[j] > 0.03:
            continue
        if c_pun[j] >= 20 and p_pun[j] > 0.03:
            continue
        pm = float(p_mag[j]) if c_mag[j] >= 5 else 0.0
        ps = float(p_ssa[j]) if c_ssa[j] >= 10 else 0.0
        pw = float(p_wcs[j]) if c_wcs[j] >= 5 else 0.0
        pec = float(p_ec[j]) if c_ec[j] >= 10 else 0.0
        pn = float(p_nub[j]) if c_nub[j] >= 10 else 0.0
        pl = float(p_lev[j]) if c_lev[j] >= 10 else 0.0
        pp = float(p_pun[j]) if c_pun[j] >= 20 else 0.0
        peu = float(p_eur[j])
        en_max = max(
            float(p_ep[j]) if c_ep[j] >= 5 else 0.0,
            float(p_sw[j]) if c_sw[j] >= 10 else 0.0,
            pn,
        )
        en_hmax = max(int(h_ep[j]), int(h_sw[j]), int(h_nub[j]))
        # Mutually exclusive specificity-ratio classification
        if h_mag[j] >= 2 and pm >= 0.15 and pm >= 5.0 * max(ps, pn, pl, pp, peu, 0.005):
            rp_tag[j] = "MAGHREB_SPEC"
        elif h_mag[j] >= 2 and pm >= 0.15 and h_ssa[j] >= 2 and ps >= 0.05:
            rp_tag[j] = "AFRO_MAGHREB"
        elif h_wcs[j] >= 2 and pw >= 0.10 and pw >= 5.0 * max(pm, pec, pn, pl, pp, peu, 0.005):
            rp_tag[j] = "SSA_WCS_SPEC"
        elif en_hmax >= 2 and en_max >= 0.10 and en_max >= 5.0 * max(pm, pw, pl, pp, peu, 0.005):
            rp_tag[j] = "SSA_EAST_NUBIA_SPEC"
        elif h_ssa[j] >= 3 and ps >= 0.10 and pm <= 0.03:
            rp_tag[j] = "SSA_BROAD"

    tag_order = ["MAGHREB_SPEC", "AFRO_MAGHREB", "SSA_WCS_SPEC", "SSA_EAST_NUBIA_SPEC", "SSA_BROAD"]
    rp_tag_arr = np.array(rp_tag)

    # Identify AG/TW capture-only rows in each cohort for assay-matched sensitivity check
    def is_capture_row(brow_i: int) -> bool:
        gid = brows[brow_i]["genetic_id"]
        return (".SG" not in gid) and (".DG" not in gid)

    mj_cap_mask = np.array([r["assay"] != "SG" for r in mj_primary], dtype=bool)
    mj_no_sb676_mask = np.array([r["genetic_id"] != "SB676.SG" for r in mj_primary], dtype=bool)

    # Precompute 4-Mb bin index per rare_pair vertex for unique-locus deduplication
    rp_bin_key = np.array([int(tv_chrom[c0]) * 1000 + int(tv_bp[c0] // 4_000_000) for c0 in rp_c0.tolist()], dtype=np.int64)

    def eval_unique_4mb_loci(dos_mat: np.ndarray, vtx_idxs: np.ndarray) -> tuple[int, int]:
        """Count (burial, unique 4-Mb bin) hits and callable opportunities."""
        if len(vtx_idxs) == 0 or len(dos_mat) == 0:
            return 0, 0
        g0 = dos_mat[:, rp_c0[vtx_idxs]]
        g1 = dos_mat[:, rp_c1[vtx_idxs]]
        call = ((g0 == 0) | (g0 == 2)) & ((g1 == 0) | (g1 == 2))
        hit = call & (g0 == rp_req0[vtx_idxs][None, :]) & (g1 == rp_req1[vtx_idxs][None, :])
        bks = rp_bin_key[vtx_idxs]
        tot_h = 0
        tot_c = 0
        for bk in np.unique(bks):
            m = bks == bk
            tot_h += int(hit[:, m].any(axis=1).sum())
            tot_c += int(call[:, m].any(axis=1).sum())
        return tot_h, tot_c

    # Census table across 5 sensitivity tracks: all_vertices, unique_4mb_loci, excl_chr16p11_and_SB676, AG_TW_capture_only, non_neanderthal
    exp1a_census_rows = []
    comp_list_1a = ["Med_NW_EUR_Null", "Roman_Italy", "Roman_Iberia", "Medieval_Med", "Levant_MiddleEast", "Punic_Core_Med", "Numidia_Berber"]
    # Pre-cache capture-only dosages for comparators
    comp_dos_all = {c: cohort_dos(c) for c in comp_list_1a}
    comp_dos_cap = {c: U_dos[[brow_to_u[r] for r in cohorts[c] if is_capture_row(r)]] for c in comp_list_1a}

    for track in ["all_vertices", "unique_4mb_loci", "excl_chr16p11_SB676", "AG_TW_capture_only", "non_neanderthal"]:
        for tag in tag_order:
            idxs = np.flatnonzero(rp_tag_arr == tag)
            if track == "excl_chr16p11_SB676":
                idxs = idxs[~rp_is_chr16p11[idxs]]
            elif track == "non_neanderthal":
                idxs = idxs[rp_non_nean[idxs]]
            if len(idxs) == 0:
                continue

            if track == "unique_4mb_loci":
                mj_h, mj_c = eval_unique_4mb_loci(mj_dos_prim, idxs)
                mj_inds_hit = int((mj_rp_hit[:, idxs].sum(axis=1) > 0).sum())
                n_mj_eval = len(mj_primary)
            elif track == "excl_chr16p11_SB676":
                sub_hit = mj_rp_hit[mj_no_sb676_mask][:, idxs]
                sub_call = mj_rp_call[mj_no_sb676_mask][:, idxs]
                mj_h, mj_c = int(sub_hit.sum()), int(sub_call.sum())
                mj_inds_hit = int((sub_hit.sum(axis=1) > 0).sum())
                n_mj_eval = int(mj_no_sb676_mask.sum())
            elif track == "AG_TW_capture_only":
                sub_hit = mj_rp_hit[mj_cap_mask][:, idxs]
                sub_call = mj_rp_call[mj_cap_mask][:, idxs]
                mj_h, mj_c = int(sub_hit.sum()), int(sub_call.sum())
                mj_inds_hit = int((sub_hit.sum(axis=1) > 0).sum())
                n_mj_eval = int(mj_cap_mask.sum())
            else:
                mj_h = int(mj_rp_hit[:, idxs].sum())
                mj_c = int(mj_rp_call[:, idxs].sum())
                mj_inds_hit = int((mj_rp_hit[:, idxs].sum(axis=1) > 0).sum())
                n_mj_eval = len(mj_primary)

            mj_r = mj_h / max(1, mj_c)
            row = {
                "track": track,
                "corridor_tag": tag,
                "n_vertices": len(idxs),
                "n_unique_4mb_bins": len(set(rp_bin_key[idxs].tolist())),
                "mj_hits": mj_h,
                "mj_callable": mj_c,
                "mj_rate": fmt(mj_r, 6),
                "mj_burials_with_hit": f"{mj_inds_hit}/{n_mj_eval}",
            }
            for comp in comp_list_1a:
                if track == "unique_4mb_loci":
                    ch_h, ch_c = eval_unique_4mb_loci(comp_dos_all[comp], idxs)
                elif track == "AG_TW_capture_only":
                    cd = comp_dos_cap[comp]
                    if len(cd) == 0:
                        ch_h, ch_c = 0, 0
                    else:
                        g0 = cd[:, rp_c0[idxs]]; g1 = cd[:, rp_c1[idxs]]
                        cc = ((g0 == 0) | (g0 == 2)) & ((g1 == 0) | (g1 == 2))
                        hh = cc & (g0 == rp_req0[idxs][None, :]) & (g1 == rp_req1[idxs][None, :])
                        ch_h, ch_c = int(hh.sum()), int(cc.sum())
                else:
                    ch_h = int(rp_stats[comp][0][idxs].sum())
                    ch_c = int(rp_stats[comp][1][idxs].sum())
                ch_r = ch_h / max(1, ch_c)
                if mj_c > 0 and ch_c > 0:
                    _, p_f = fisher_exact([[mj_h, max(0, mj_c - mj_h)], [ch_h, max(0, ch_c - ch_h)]], alternative="greater")
                    p_str = f"{p_f:.3e}"
                else:
                    p_str = "na"
                row[f"{comp}_hits_call"] = f"{ch_h}/{ch_c}"
                row[f"{comp}_rate"] = fmt(ch_r, 6)
                row[f"fisher_p_vs_{comp}"] = p_str
            exp1a_census_rows.append(row)
    write_tsv(args.out_dir / "exp1a_rarepair_corridor_census.tsv", exp1a_census_rows)

    # Emit EVERY carried orthogonal rare_pair hit across all 43 medieval Jewish burials
    exp1a_hit_rows = []
    # Also check archaic status of both markers in each hit
    for m_i, rec in enumerate(mj_primary):
        for j in np.flatnonzero(mj_rp_hit[m_i]):
            tag = rp_tag[j]
            if tag == "OTHER":
                continue
            v = rp_verts[j]
            c0_loc, c1_loc = int(rp_c0[j]), int(rp_c1[j])
            req0, req1 = int(rp_req0[j]), int(rp_req1[j])
            bp0, bp1 = int(tv_bp[c0_loc]), int(tv_bp[c1_loc])
            ch = int(tv_chrom[c0_loc])
            a0_der = int(arch_no_a2[c0_loc] if req0 == 2 else arch_no_a0[c0_loc])
            a1_der = int(arch_no_a2[c1_loc] if req1 == 2 else arch_no_a0[c1_loc])
            # Count how many of the 43 medieval Jews carry this exact vertex
            mj_cocar = [mj_primary[k]["genetic_id"] for k in np.flatnonzero(mj_rp_hit[:, j])]
            exp1a_hit_rows.append({
                "corridor_tag": tag,
                "site": rec["site"],
                "stratum": rec["stratum"],
                "burial": rec["genetic_id"],
                "vertex_id": v.vertex_id,
                "chrom": ch,
                "bp0": bp0,
                "bp1": bp1,
                "span_kb": f"{abs(bp1 - bp0) / 1000.0:.1f}",
                "s10_pocket": find_s10_pocket(ch, min(bp0, bp1), max(bp0, bp1)),
                "both_human_derived": int(a0_der and a1_der),
                "derived_markers": f"{a0_der}+{a1_der}",
                "mj_carriers": f"{len(mj_cocar)}:{','.join(mj_cocar)}",
                "Maghreb_Core": f"{rp_stats['Maghreb_Core'][0][j]}/{rp_stats['Maghreb_Core'][1][j]}",
                "Maghreb_Prehist": f"{rp_stats['Maghreb_Prehistoric'][0][j]}/{rp_stats['Maghreb_Prehistoric'][1][j]}",
                "Canary_Guanche": f"{rp_stats['Canary_Guanche'][0][j]}/{rp_stats['Canary_Guanche'][1][j]}",
                "Numidia_Berber": f"{rp_stats['Numidia_Berber'][0][j]}/{rp_stats['Numidia_Berber'][1][j]}",
                "SSA_WCS": f"{rp_stats['SSA_WCS'][0][j]}/{rp_stats['SSA_WCS'][1][j]}",
                "SSA_East_Pure": f"{rp_stats['SSA_East_Pure'][0][j]}/{rp_stats['SSA_East_Pure'][1][j]}",
                "Swahili": f"{rp_stats['Swahili_Coast'][0][j]}/{rp_stats['Swahili_Coast'][1][j]}",
                "Nubia": f"{rp_stats['Nubia_Kulubnarti'][0][j]}/{rp_stats['Nubia_Kulubnarti'][1][j]}",
                "Punic_Core": f"{rp_stats['Punic_Core_Med'][0][j]}/{rp_stats['Punic_Core_Med'][1][j]}",
                "Punic_oAfrica": f"{rp_stats['Punic_oAfrica'][0][j]}/{rp_stats['Punic_oAfrica'][1][j]}",
                "Levant_ME": f"{rp_stats['Levant_MiddleEast'][0][j]}/{rp_stats['Levant_MiddleEast'][1][j]}",
                "Roman_Italy": f"{rp_stats['Roman_Italy'][0][j]}/{rp_stats['Roman_Italy'][1][j]}",
                "Roman_Iberia": f"{rp_stats['Roman_Iberia'][0][j]}/{rp_stats['Roman_Iberia'][1][j]}",
                "Med_NW_EUR": f"{rp_stats['Medieval_NW_Europe'][0][j]}/{rp_stats['Medieval_NW_Europe'][1][j]}",
            })
    exp1a_hit_rows.sort(key=lambda r: (tag_order.index(r["corridor_tag"]), r["chrom"], r["bp0"], r["burial"]))
    write_tsv(args.out_dir / "exp1a_medieval_rarepair_hits.tsv", exp1a_hit_rows)
    print(f"[{time.time()-t0:.1f}s] Exp 1A complete: {len(exp1a_hit_rows)} orthogonal rare_pair hits across 43 medieval Jews", flush=True)
    for r in exp1a_census_rows:
        if r["track"] in ("all_vertices", "unique_4mb_loci", "AG_TW_capture_only"):
            print(f"  [1A:{r['track']:18s}] {r['corridor_tag']:20s}: vtx={r['n_vertices']:4d} (bins={r['n_unique_4mb_bins']:3d}) | MJ={r['mj_hits']}/{r['mj_callable']} ({r['mj_rate']}, {r['mj_burials_with_hit']}) | NW={r['Med_NW_EUR_Null_rate']} (p={r['fisher_p_vs_Med_NW_EUR_Null']}) | RomIt={r['Roman_Italy_rate']} (p={r['fisher_p_vs_Roman_Italy']}) | Lev={r['Levant_MiddleEast_rate']} (p={r['fisher_p_vs_Levant_MiddleEast']})", flush=True)

    # =========================================================================
    # EXP 1B: Orthogonal Human-Derived & Non-Neanderthal Transversion Panels
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 1B: Orthogonal transversion panels & cemetery architecture...", flush=True)

    # Non-Neanderthal mask for allele==2 vs allele==0: max(Altai, Vindija) <= Chimp (zero Neanderthal excess)
    def non_nean_mask(target_is_a2: bool) -> np.ndarray:
        def rate_of(lab: str) -> np.ndarray:
            g = a2m_dos[lab]
            return np.where(g == 3, np.nan, (g / 2.0) if target_is_a2 else ((2.0 - g) / 2.0))
        ch = rate_of("Chimp")
        al = rate_of("Altai")
        vi = rate_of("Vindija")
        nm = np.fmax(al, vi)
        return np.isnan(nm) | (nm == 0.0) | (~np.isnan(ch) & (nm <= ch + 1e-6))

    non_nean_a2 = non_nean_mask(True)
    non_nean_a0 = non_nean_mask(False)

    def build_tv_panel(cond_fn, require_strict_derived: bool = True) -> tuple[np.ndarray, np.ndarray]:
        """Evaluate condition for allele==2 (A1) and allele==0 (A2) on clean TVs."""
        c_mag, _, f_mag = af["Maghreb_Core"]
        c_ssa, _, f_ssa = af["SSA_All"]
        c_wcs, _, f_wcs = af["SSA_WCS"]
        c_ep,  _, f_ep  = af["SSA_East_Pure"]
        c_nub, _, f_nub = af["Nubia_Kulubnarti"]
        c_pun, _, f_pun = af["Punic_Core_Med"]
        c_lev, _, f_lev = af["Levant_MiddleEast"]
        c_eur, _, f_eur = af["Med_NW_EUR_Cal"]

        base_cov = (
            tv_clean_local
            & (c_mag >= 15) & (c_ssa >= 25) & (c_wcs >= 10)
            & (c_ep >= 10) & (c_nub >= 20)
            & (c_pun >= 50) & (c_lev >= 30) & (c_eur >= 80)
        )
        arch2 = arch_no_a2 if require_strict_derived else non_nean_a2
        arch0 = arch_no_a0 if require_strict_derived else non_nean_a0
        m_a2 = base_cov & arch2 & cond_fn(f_mag, f_ssa, f_wcs, f_ep, f_nub, f_pun, f_lev, f_eur)
        m_a0 = base_cov & arch0 & cond_fn(1.0 - f_mag, 1.0 - f_ssa, 1.0 - f_wcs, 1.0 - f_ep, 1.0 - f_nub, 1.0 - f_pun, 1.0 - f_lev, 1.0 - f_eur)
        both = m_a2 | m_a0
        idxs = np.flatnonzero(both)
        is_a2 = m_a2[idxs]
        return idxs, is_a2

    panel_specs: list[tuple[str, Any, bool]] = [
        ("TV_Maghreb_Indig_5x", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fm >= 0.15) & (feu <= 0.015) & (np.maximum.reduce([fs, fn, fl, fp]) <= 0.04) & (fm >= 5.0 * np.maximum.reduce([fs, fn, fl, fp, feu, np.full_like(fm, 0.005)]))
        ), False),
        ("TV_Maghreb_Indig_5x_Der", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fm >= 0.15) & (feu <= 0.015) & (np.maximum.reduce([fs, fn, fl, fp]) <= 0.04) & (fm >= 5.0 * np.maximum.reduce([fs, fn, fl, fp, feu, np.full_like(fm, 0.005)]))
        ), True),
        ("TV_Maghreb_vs_Levant_15", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fm >= 0.25) & (feu <= 0.05) & ((fm - np.maximum.reduce([fl, fp, fs, feu])) >= 0.15)
        ), False),
        ("TV_Afro_Maghreb_Der", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fm >= 0.15) & (fs >= 0.10) & (feu <= 0.01) & (fl <= 0.02) & (fp <= 0.02)
        ), True),
        ("TV_SSA_WCS_Der", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fw >= 0.15) & (feu <= 0.01) & (fl <= 0.02) & (fp <= 0.02) & (fm <= 0.02) & (fe <= 0.03) & (fn <= 0.03)
        ), True),
        ("TV_SSA_East_Nubia_Der", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (np.maximum(fe, fn) >= 0.15) & (feu <= 0.01) & (fl <= 0.02) & (fp <= 0.02) & (fm <= 0.02) & (fw <= 0.03)
        ), True),
        ("TV_SSA_Broad_Der", lambda fm, fs, fw, fe, fn, fp, fl, feu: (
            (fs >= 0.15) & (feu <= 0.01) & (fl <= 0.02) & (fp <= 0.02) & (fm <= 0.02)
        ), True),
    ]

    tv_panels: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    exp1b_panel_census = []
    for pname, pfn, req_der in panel_specs:
        idxs, is_a2 = build_tv_panel(pfn, require_strict_derived=req_der)
        tv_panels[pname] = (idxs, is_a2)
        n_rp_ov = int(np.isin(tv_cols[idxs], list(rp_cols_set)).sum())
        n_gc = int((tv_pair[idxs] == "GC").sum())
        n_at = int((tv_pair[idxs] == "AT").sum())
        n_acgt = int((tv_pair[idxs] == "AC_GT").sum())
        # Reference mean frequencies on the panel
        def ref_mean(cname: str) -> float:
            f = af[cname][2][idxs]
            vals = np.where(is_a2, f, 1.0 - f)
            return float(np.nanmean(vals)) if len(vals) else float("nan")
        # Archaic & UstIshim/Tianyuan check
        def arch_mean(lab: str) -> float:
            g = a2m_dos[lab][idxs]
            v = g <= 2
            if not np.any(v):
                return float("nan")
            h = np.where(is_a2, g == 2, g == 0)
            return float(h[v].mean())
        exp1b_panel_census.append({
            "panel": pname,
            "n_tv": len(idxs),
            "n_in_atlas_rare_tv": n_rp_ov,
            "n_AC_GT": n_acgt,
            "n_AT": n_at,
            "n_GC": n_gc,
            "mean_Maghreb_Core": fmt(ref_mean("Maghreb_Core")),
            "mean_Maghreb_Prehist": fmt(ref_mean("Maghreb_Prehistoric")),
            "mean_Canary_Guanche": fmt(ref_mean("Canary_Guanche")),
            "mean_Numidia_Berber": fmt(ref_mean("Numidia_Berber")),
            "mean_SSA_WCS": fmt(ref_mean("SSA_WCS")),
            "mean_SSA_East_Pure": fmt(ref_mean("SSA_East_Pure")),
            "mean_Swahili": fmt(ref_mean("Swahili_Coast")),
            "mean_Nubia": fmt(ref_mean("Nubia_Kulubnarti")),
            "mean_Punic_Core": fmt(ref_mean("Punic_Core_Med")),
            "mean_Levant_ME": fmt(ref_mean("Levant_MiddleEast")),
            "mean_Med_NW_EUR_Cal": fmt(ref_mean("Med_NW_EUR_Cal")),
            "mean_Med_NW_EUR_Null": fmt(ref_mean("Med_NW_EUR_Null")),
            "mean_Chimp": fmt(arch_mean("Chimp")),
            "mean_Altai": fmt(arch_mean("Altai")),
            "mean_Vindija": fmt(arch_mean("Vindija")),
            "mean_Denisova3": fmt(arch_mean("Denisova3")),
            "mean_UstIshim": fmt(arch_mean("UstIshim")),
            "mean_Tianyuan": fmt(arch_mean("Tianyuan")),
        })
    write_tsv(args.out_dir / "exp1b_transversion_panel_census.tsv", exp1b_panel_census)
    for r in exp1b_panel_census:
        print(f"  [1B Panel] {r['panel']:20s}: n={r['n_tv']:4d} (rare={r['n_in_atlas_rare_tv']:3d}) | Mag={r['mean_Maghreb_Core']} (Pre={r['mean_Maghreb_Prehist']},Gua={r['mean_Canary_Guanche']},Num={r['mean_Numidia_Berber']}) | WCS={r['mean_SSA_WCS']} | East={r['mean_SSA_East_Pure']} | Nub={r['mean_Nubia']} | Lev={r['mean_Levant_ME']} | NW_Null={r['mean_Med_NW_EUR_Null']}", flush=True)

    # Evaluate rates across all medieval Jewish strata + ancient comparators
    # Define groups to evaluate: (group_name, group_type, dosage_matrix)
    strata_groups: list[tuple[str, str, np.ndarray]] = [
        ("Medieval_Jewish_All43", "target_all", mj_dos_prim),
        ("Medieval_Jewish_AG_TW_Only", "target_sens", mj_dos[[i for i, r in enumerate(mj_records) if r["tier"] == "primary" and r["assay"] != "SG"]]),
        ("Norwich_4", "target_site", mj_dos[[i for i, r in enumerate(mj_records) if r["tier"] == "primary" and r["site"] == "Norwich"]]),
        ("Tarrega_All11", "target_site", mj_dos[[i for i, r in enumerate(mj_records) if r["tier"] == "primary" and r["site"] == "Tarrega"]]),
        ("Tarrega_Iberian_3", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Tarrega_Iberian"]]),
        ("Tarrega_Western_4", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Tarrega_Western"]]),
        ("Tarrega_Other_4", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Tarrega_Other"]]),
        ("Erfurt_All28", "target_site", mj_dos[[i for i, r in enumerate(mj_records) if r["tier"] == "primary" and r["site"] == "Erfurt"]]),
        ("Erfurt_ME_14", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Erfurt_ME"]]),
        ("Erfurt_EU_11", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Erfurt_EU"]]),
        ("Erfurt_Other_3", "target_stratum", mj_dos[[i for i, r in enumerate(mj_records) if r["stratum"] == "Erfurt_Other"]]),
    ]
    for cname in [
        "Med_NW_EUR_Null", "Roman_Italy", "Roman_Iberia", "Roman_Anatolia",
        "Medieval_Med", "Levant_MiddleEast", "Punic_Core_Med", "Punic_oAfrica",
        "Numidia_Berber", "Canary_Guanche", "Maghreb_Prehistoric", "Maghreb_Core",
        "Nubia_Kulubnarti", "Swahili_Coast", "SSA_East_Pure", "SSA_WCS",
    ]:
        strata_groups.append((cname, "reference", cohort_dos(cname)))

    exp1b_stratum_rows = []
    for pname, (idxs, is_a2) in tv_panels.items():
        if len(idxs) == 0:
            continue
        p_ch = tv_chrom[idxs]
        # Comparator per-individual rates for Mann-Whitney tests
        comp_rates = {}
        for comp in ["Med_NW_EUR_Null", "Roman_Italy", "Roman_Iberia", "Levant_MiddleEast", "Punic_Core_Med"]:
            r_c, _, n_c = per_ind_rates(cohort_dos(comp)[:, idxs], is_a2)
            comp_rates[comp] = r_c[n_c >= min(20, max(5, len(idxs) // 10))]
        nw_base_mean, _, _, _ = chrom_jackknife_mean_se(cohort_dos("Med_NW_EUR_Null")[:, idxs], is_a2, p_ch)

        # Also check AC/GT-only (immune to G/C-over-A/T ATLAS skew) for primary Jewish groups
        acgt_mask = tv_pair[idxs] == "AC_GT"
        for gname, gtype, gdos in strata_groups:
            sub = gdos[:, idxs]
            est, se_jk, tot_h, tot_n = chrom_jackknife_mean_se(sub, is_a2, p_ch)
            r_ind, _, n_ind_c = per_ind_rates(sub, is_a2)
            r_valid = r_ind[n_ind_c >= min(20, max(5, len(idxs) // 10))]
            est_acgt, _, _, _ = chrom_jackknife_mean_se(sub[:, acgt_mask], is_a2[acgt_mask], p_ch[acgt_mask]) if acgt_mask.any() else (float("nan"), float("nan"), 0, 0)
            row = {
                "panel": pname,
                "n_panel_tv": len(idxs),
                "group": gname,
                "group_type": gtype,
                "n_ind": len(gdos),
                "n_ind_eval": len(r_valid),
                "derived_hits": tot_h,
                "called_total": tot_n,
                "rate": fmt(est, 6),
                "jk_se": fmt(se_jk, 6),
                "ratio_vs_NW_Null": fmt(est / max(nw_base_mean, 1e-6), 2),
                "rate_AC_GT_only": fmt(est_acgt, 6),
            }
            for comp in ["Med_NW_EUR_Null", "Roman_Italy", "Roman_Iberia", "Levant_MiddleEast", "Punic_Core_Med"]:
                if len(r_valid) >= 3 and len(comp_rates[comp]) >= 3 and gname != comp:
                    _, p_mw = mannwhitneyu(r_valid, comp_rates[comp], alternative="greater")
                    row[f"mwu_p_gt_{comp}"] = f"{p_mw:.3e}"
                else:
                    row[f"mwu_p_gt_{comp}"] = "na"
            exp1b_stratum_rows.append(row)
    write_tsv(args.out_dir / "exp1b_cemetery_stratum_rates.tsv", exp1b_stratum_rows)

    # Print headline 1B summary for Medieval_Jewish_All43 and key strata
    print(f"[{time.time()-t0:.1f}s] Exp 1B headline rates (Medieval_Jewish_All43 vs comparators):", flush=True)
    for pname in tv_panels:
        sub_r = {r["group"]: r for r in exp1b_stratum_rows if r["panel"] == pname}
        mj = sub_r["Medieval_Jewish_All43"]
        nw = sub_r["Med_NW_EUR_Null"]
        ri = sub_r["Roman_Italy"]
        rib = sub_r["Roman_Iberia"]
        lv = sub_r["Levant_MiddleEast"]
        tar = sub_r["Tarrega_All11"]
        nor = sub_r["Norwich_4"]
        erf_me = sub_r["Erfurt_ME_14"]
        erf_eu = sub_r["Erfurt_EU_11"]
        print(f"  {pname:18s}: MJ={mj['rate']}±{mj['jk_se']} ({mj['ratio_vs_NW_Null']}x NW={nw['rate']}, p_NW={mj['mwu_p_gt_Med_NW_EUR_Null']}, p_RomIt={mj['mwu_p_gt_Roman_Italy']}, p_Lev={mj['mwu_p_gt_Levant_MiddleEast']}) | Tar={tar['rate']} Nor={nor['rate']} ErfME={erf_me['rate']} ErfEU={erf_eu['rate']}", flush=True)

    # Per-individual profile table (all 43 primary + 5 sparse)
    ind_rows = []
    for m_i, rec in enumerate(mj_records):
        g = mj_dos[m_i : m_i + 1]
        row = {
            "genetic_id": rec["genetic_id"],
            "master_id": rec["master_id"],
            "site": rec["site"],
            "stratum": rec["stratum"],
            "assay": rec["assay"],
            "tier": rec["tier"],
            "tv_called_total": int((g <= 2).sum()),
        }
        for pname, (idxs, is_a2) in tv_panels.items():
            r_i, h_i, n_i = per_ind_rates(g[:, idxs], is_a2)
            row[f"{pname}_hits_call"] = f"{int(round(h_i[0]))}/{int(n_i[0])}"
            row[f"{pname}_rate"] = fmt(float(r_i[0]), 5)
        # Count rare_pair hits per corridor tag
        g0 = g[:, rp_c0]; g1 = g[:, rp_c1]
        r_hit = (g0 == rp_req0[None, :]) & (g1 == rp_req1[None, :])
        for tag in tag_order:
            t_idx = np.flatnonzero(rp_tag_arr == tag)
            row[f"rp_{tag}"] = int(r_hit[0, t_idx].sum()) if len(t_idx) else 0
        ind_rows.append(row)
    write_tsv(args.out_dir / "exp1b_individual_corridor_profile.tsv", ind_rows)

    # =========================================================================
    # EXP 1C: Cold Genome-Wide 4-Mb Pocket Discovery (729 bins x 43 Burials)
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 1C: Cold genome-wide 4-Mb pocket discovery across 43 medieval Jews...", flush=True)
    # Build 4-Mb autosomal bins matching Study 09/10 & V3-C3 (chrom 1..22, floor(bp/4e6))
    bin_keys_all = sorted({(int(c), int(b // 4_000_000)) for c, b in zip(tv_chrom[tv_clean_local].tolist(), tv_bp[tv_clean_local].tolist())})
    bin_to_id = {k: idx for idx, k in enumerate(bin_keys_all)}
    n_bins = len(bin_keys_all)
    tv_bin_id = np.array([bin_to_id.get((int(c), int(b // 4_000_000)), -1) if cl else -1 for c, b, cl in zip(tv_chrom.tolist(), tv_bp.tolist(), tv_clean_local.tolist())], dtype=np.int32)
    print(f"[{time.time()-t0:.1f}s] Constructed {n_bins} clean 4-Mb autosomal bins", flush=True)

    # Load GH_272 to check living Ashkenazi carriage in every newly discovered pocket (where array-typed)
    gh_npz = np.load(args.gh272_npz, allow_pickle=False)
    gh_geno = gh_npz["gh_geno"]  # (272, 232939)
    gh_chr = gh_npz["chrom"]
    gh_bp = gh_npz["bp37"]
    gh_pos_to_idx = {(int(c), int(b)): i for i, (c, b) in enumerate(zip(gh_chr.tolist(), gh_bp.tolist()))}
    # Check polarity of GH_272 on tv_cols using Med_NW_EUR_Cal AF correlation (already verified r>0.99 in Study 10 & benchmark)
    gh_tv_src = []
    gh_tv_dst = []
    for j, bcol in enumerate(tv_cols.tolist()):
        gi = gh_pos_to_idx.get((int(b_chrom[bcol]), int(b_bp[bcol])))
        if gi is not None:
            gh_tv_src.append(gi)
            gh_tv_dst.append(j)
    gh_tv_src_arr = np.array(gh_tv_src, dtype=np.int64)
    gh_tv_dst_arr = np.array(gh_tv_dst, dtype=np.int64)
    gh_af_sub = np.where(gh_geno[:, gh_tv_src_arr] <= 2, gh_geno[:, gh_tv_src_arr], np.nan)
    gh_p_sub = np.nanmean(gh_af_sub, axis=0) / 2.0
    eur_p_sub = af["Med_NW_EUR_Cal"][2][gh_tv_dst_arr]
    ok_g = np.isfinite(gh_p_sub) & np.isfinite(eur_p_sub)
    r_gh_pos = float(np.corrcoef(gh_p_sub[ok_g], eur_p_sub[ok_g])[0, 1])
    gh_flip = r_gh_pos < 0
    if abs(r_gh_pos) < 0.96:
        raise RuntimeError(f"GH_272 polarity correlation too low: {r_gh_pos}")
    print(f"[{time.time()-t0:.1f}s] GH_272 overlap on TVs: {len(gh_tv_src_arr)} sites, r={r_gh_pos:.5f} (flip={gh_flip})", flush=True)
    gh_p_full = np.full(n_tv, np.nan, dtype=np.float64)
    gh_p_full[gh_tv_dst_arr] = (1.0 - gh_p_sub) if gh_flip else gh_p_sub

    # Score additive CommonTV + RareSingle Bayesian LLR per bin across FULL clean non-Neanderthal
    # transversion grid (where p_target - p_bg_max >= 0.08), so every 4-Mb bin has calibrated nulls!
    # Also retain strict orthogonal rare_pair confirmatory tags (EUR == 0 and Levant == 0).
    scan_corridors = [
        ("Maghreb_Indig",  {"MAGHREB_SPEC"},
         lambda fm, fs, fw, fe, fn, fp, fl, feu: (fm, np.maximum.reduce([fs, fn, fl, fp, feu]))),
        ("Afro_Maghreb",   {"AFRO_MAGHREB"},
         lambda fm, fs, fw, fe, fn, fp, fl, feu: (np.minimum(fm, fs), np.maximum.reduce([fl, fp, feu]))),
        ("SSA_WCS",        {"SSA_WCS_SPEC"},
         lambda fm, fs, fw, fe, fn, fp, fl, feu: (fw, np.maximum.reduce([fm, fe, fn, fl, fp, feu]))),
        ("SSA_East_Nubia", {"SSA_EAST_NUBIA_SPEC"},
         lambda fm, fs, fw, fe, fn, fp, fl, feu: (np.maximum(fe, fn), np.maximum.reduce([fm, fw, fl, fp, feu]))),
        ("SSA_Broad",      {"SSA_BROAD", "SSA_WCS_SPEC", "SSA_EAST_NUBIA_SPEC"},
         lambda fm, fs, fw, fe, fn, fp, fl, feu: (fs, np.maximum.reduce([fm, fl, fp, feu]))),
    ]

    nw_null_dos = cohort_dos("Med_NW_EUR_Null")
    rom_it_dos = cohort_dos("Roman_Italy")

    c_mag_a, _, f_mag_a = af["Maghreb_Core"]
    c_ssa_a, _, f_ssa_a = af["SSA_All"]
    c_wcs_a, _, f_wcs_a = af["SSA_WCS"]
    c_ep_a,  _, f_ep_a  = af["SSA_East_Pure"]
    c_nub_a, _, f_nub_a = af["Nubia_Kulubnarti"]
    c_pun_a, _, f_pun_a = af["Punic_Core_Med"]
    c_lev_a, _, f_lev_a = af["Levant_MiddleEast"]
    c_eur_a, _, f_eur_a = af["Med_NW_EUR_Cal"]
    base_cov_1c = (
        (tv_bin_id >= 0)
        & (c_mag_a >= 15) & (c_ssa_a >= 25) & (c_wcs_a >= 10)
        & (c_ep_a >= 10) & (c_nub_a >= 20)
        & (c_pun_a >= 50) & (c_lev_a >= 30) & (c_eur_a >= 80)
    )

    cold_pocket_rows = []
    for cname, rp_tags, pair_fn in scan_corridors:
        pt2, pbg2 = pair_fn(f_mag_a, f_ssa_a, f_wcs_a, f_ep_a, f_nub_a, f_pun_a, f_lev_a, f_eur_a)
        pt0, pbg0 = pair_fn(1.0 - f_mag_a, 1.0 - f_ssa_a, 1.0 - f_wcs_a, 1.0 - f_ep_a, 1.0 - f_nub_a, 1.0 - f_pun_a, 1.0 - f_lev_a, 1.0 - f_eur_a)
        m2 = base_cov_1c & non_nean_a2 & ((pt2 - pbg2) >= 0.08) & (pbg2 <= 0.15)
        m0 = base_cov_1c & non_nean_a0 & ((pt0 - pbg0) >= 0.08) & (pbg0 <= 0.15)
        p_idxs_v = np.flatnonzero(m2 | m0)
        p_is_a2_v = m2[p_idxs_v]
        p_t = np.clip(np.where(p_is_a2_v, pt2[p_idxs_v], pt0[p_idxs_v]), 0.01, 0.99)
        p_bg = np.clip(np.where(p_is_a2_v, pbg2[p_idxs_v], pbg0[p_idxs_v]), 0.002, 0.99)
        # Flag strict derived-rare markers inside the bin (p_bg <= 0.03 and human-derived)
        p_strict_der_v = np.where(p_is_a2_v, arch_no_a2[p_idxs_v], arch_no_a0[p_idxs_v]) & (p_bg <= 0.04)

        eps = 0.005
        q1 = (1.0 - 2.0 * eps) * (0.5 * p_t + 0.5 * p_bg) + eps
        q0 = (1.0 - 2.0 * eps) * p_bg + eps
        llr_hit_v = np.log(q1 / q0)
        llr_non_v = np.log((1.0 - q1) / (1.0 - q0))
        p_bins_v = tv_bin_id[p_idxs_v]
        print(f"  [1C Grid] {cname:16s}: n_tv={len(p_idxs_v):5d} (strict_der_rare={int(p_strict_der_v.sum()):4d}) across {len(np.unique(p_bins_v))} bins", flush=True)

        def score_bins(dos_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
            sub = dos_mat[:, p_idxs_v]
            called = (sub == 0) | (sub == 2)
            is_h = np.where(p_is_a2_v[None, :], sub == 2, sub == 0) & called
            is_h_der = is_h & p_strict_der_v[None, :]
            is_n = called & (~is_h)
            ml = is_h * llr_hit_v[None, :] + is_n * llr_non_v[None, :]
            N = len(dos_mat)
            bin_llr = np.zeros((N, n_bins), dtype=np.float64)
            bin_hits = np.zeros((N, n_bins), dtype=np.int32)
            bin_der_hits = np.zeros((N, n_bins), dtype=np.int32)
            bin_call = np.zeros((N, n_bins), dtype=np.int32)
            for b in np.unique(p_bins_v):
                m = p_bins_v == b
                bin_llr[:, b] = ml[:, m].sum(axis=1)
                bin_hits[:, b] = is_h[:, m].sum(axis=1)
                bin_der_hits[:, b] = is_h_der[:, m].sum(axis=1)
                bin_call[:, b] = called[:, m].sum(axis=1)
            return bin_llr, bin_hits, bin_der_hits, bin_call

        mj_llr, mj_hits, mj_der_hits, mj_call = score_bins(mj_dos_prim)
        nw_llr, nw_hits, _, nw_call = score_bins(nw_null_dos)
        ri_llr, ri_hits, _, ri_call = score_bins(rom_it_dos)

        nw_flat = nw_llr[nw_call >= 5]
        ri_flat = ri_llr[ri_call >= 5]
        q999_nw = float(np.quantile(nw_flat, 0.999)) if len(nw_flat) >= 100 else 999.0
        q999_ri = float(np.quantile(ri_flat, 0.999)) if len(ri_flat) >= 100 else 999.0
        print(f"    null cutoffs: q999_nw={q999_nw:.3f} (n={len(nw_flat)}) | q999_rom_it={q999_ri:.3f} (n={len(ri_flat)})", flush=True)

        # Map rare_pair hits in this corridor to (m_i, bin_id)
        rp_by_mb: dict[tuple[int, int], list[str]] = defaultdict(list)
        for j in range(n_rp):
            if rp_tag[j] not in rp_tags:
                continue
            if rp_stats["Medieval_NW_Europe"][0][j] == 0 and rp_stats["Levant_MiddleEast"][0][j] == 0:
                ch = int(tv_chrom[rp_c0[j]])
                bkey = (ch, int(tv_bp[rp_c0[j]] // 4_000_000))
                bid = bin_to_id.get(bkey, -1)
                if bid >= 0:
                    for m_i in np.flatnonzero(mj_rp_hit[:, j]):
                        rp_by_mb[(int(m_i), bid)].append(rp_verts[j].vertex_id)

        for m_i, rec in enumerate(mj_primary):
            for bid in range(n_bins):
                h_cnt = int(mj_hits[m_i, bid])
                dh_cnt = int(mj_der_hits[m_i, bid])
                c_cnt = int(mj_call[m_i, bid])
                llr_v = float(mj_llr[m_i, bid])
                rp_list = rp_by_mb.get((m_i, bid), [])
                passes_llr = (c_cnt >= 5) and (h_cnt >= 4) and (llr_v > q999_nw)
                passes_rp = len(rp_list) >= 1
                if not (passes_llr or passes_rp):
                    continue
                ch, b_idx4 = bin_keys_all[bid]
                mb0, mb1 = b_idx4 * 4, (b_idx4 + 1) * 4
                p_emp_nw = float((nw_flat >= llr_v).mean()) if len(nw_flat) else float("nan")
                p_emp_ri = float((ri_flat >= llr_v).mean()) if len(ri_flat) else float("nan")
                cocar = [
                    f"{mj_primary[k]['genetic_id']}({mj_hits[k, bid]}/{mj_call[k, bid]},LLR={mj_llr[k, bid]:.1f})"
                    for k in range(len(mj_primary))
                    if k != m_i and (mj_hits[k, bid] >= 3 and mj_llr[k, bid] >= max(3.0, 0.5 * q999_nw))
                ]
                m_bin = p_bins_v == bid
                gh_bin_p = gh_p_full[p_idxs_v[m_bin]]
                gh_bin_p = np.where(p_is_a2_v[m_bin], gh_bin_p, 1.0 - gh_bin_p)
                gh_valid = gh_bin_p[np.isfinite(gh_bin_p)]
                gh_mean = float(gh_valid.mean()) if len(gh_valid) else float("nan")
                carried_mask = m_bin & (np.where(p_is_a2_v, mj_dos_prim[m_i, p_idxs_v] == 2, mj_dos_prim[m_i, p_idxs_v] == 0))
                car_cols = p_idxs_v[carried_mask]
                car_a2 = p_is_a2_v[carried_mask]
                def car_af(coh_nm: str) -> float:
                    if len(car_cols) == 0:
                        return float("nan")
                    f = af[coh_nm][2][car_cols]
                    return float(np.nanmean(np.where(car_a2, f, 1.0 - f)))

                rank_in_burial = int((mj_llr[m_i] > llr_v).sum()) + 1
                cold_pocket_rows.append({
                    "corridor": cname,
                    "trigger": "LLR+RP" if (passes_llr and passes_rp) else ("LLR" if passes_llr else "RP_TAG"),
                    "site": rec["site"],
                    "stratum": rec["stratum"],
                    "burial": rec["genetic_id"],
                    "chrom": ch,
                    "mb_start": mb0,
                    "mb_end": mb1,
                    "s10_pocket": find_s10_pocket(ch, mb0 * 1_000_000, mb1 * 1_000_000),
                    "cold_rank_in_burial": f"{rank_in_burial}/{n_bins}",
                    "corridor_tv_hits": h_cnt,
                    "strict_der_rare_hits": dh_cnt,
                    "corridor_tv_called": c_cnt,
                    "llr": fmt(llr_v, 3),
                    "q999_nw_null": fmt(q999_nw, 3),
                    "q999_rom_it_null": fmt(q999_ri, 3),
                    "p_emp_nw": f"{p_emp_nw:.4e}",
                    "p_emp_rom_it": f"{p_emp_ri:.4e}",
                    "n_rp_tags": len(rp_list),
                    "rp_vertex_ids": ",".join(rp_list) if rp_list else "NONE",
                    "other_mj_cocarriers": ";".join(cocar) if cocar else "NONE",
                    "car_af_Maghreb": fmt(car_af("Maghreb_Core"), 4),
                    "car_af_Guanche": fmt(car_af("Canary_Guanche"), 4),
                    "car_af_Numidia": fmt(car_af("Numidia_Berber"), 4),
                    "car_af_SSA_WCS": fmt(car_af("SSA_WCS"), 4),
                    "car_af_SSA_East": fmt(car_af("SSA_East_Pure"), 4),
                    "car_af_Nubia": fmt(car_af("Nubia_Kulubnarti"), 4),
                    "car_af_Levant": fmt(car_af("Levant_MiddleEast"), 4),
                    "car_af_NW_Null": fmt(car_af("Med_NW_EUR_Null"), 4),
                    "gh272_typed_n": len(gh_valid),
                    "gh272_mean_af": fmt(gh_mean, 4),
                })

    cold_pocket_rows.sort(key=lambda r: (r["corridor"], -float(r["llr"]), -r["n_rp_tags"], r["chrom"], r["mb_start"]))
    write_tsv(args.out_dir / "exp1c_cold_genomewide_pockets.tsv", cold_pocket_rows)
    print(f"[{time.time()-t0:.1f}s] Exp 1C complete: {len(cold_pocket_rows)} cold pocket hits across 43 medieval Jews", flush=True)
    by_cor = Counter((r["corridor"], r["s10_pocket"] == "OUTSIDE_P01_P20") for r in cold_pocket_rows)
    for k, v in sorted(by_cor.items()):
        print(f"  [1C] corridor={k[0]:16s} novel_outside_P01_P20={str(k[1]):5s}: {v} hits", flush=True)

    print(f"[{time.time()-t0:.1f}s] Module 1 finished cleanly.", flush=True)


if __name__ == "__main__":
    main()
