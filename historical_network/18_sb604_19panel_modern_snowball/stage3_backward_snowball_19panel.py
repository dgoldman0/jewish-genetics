#!/usr/bin/env python3
"""Stage 3 (geekom, .venv_study3):
3A. 04_backward-style outside-array backward & forward snowballing from all 1,918 qualifying
    direct modern entries hitting any of the 31 medieval Jewish roots (1,757 unique seeds with
    weaker_mask) across all 6,058 non-root historical profiles in the 19-panel collection
    (ef9e070), using exact extend.py criteria (n >= 100, tv >= 20, z >= 3.0, ztv >= 2.0,
    min(half_z) > 0, gain > 0, tv_gain > 0), matched-assay & all-31 medieval Jewish peer trials,
    and automatic GP >= 0.99 diploid opposite-homozygote (OH) auditing against ancibd_h5_35.
3B. 02_snowball-style diploid consensus-template scanning on verified single-copy medieval
    Jewish multi-carrier and dual-carrier loci (02_snowball 24 medieval starts + Study 14
    triples + Study 17 SB604 single-copy clusters incl. 4-person 3-site chr14 + Study 18
    strong 4-way Norwich loci) across all 6,089 profiles on alternating disjoint 250-kb
    discovery vs held-out blocks (z >= 2.5, n >= 25, tv >= 5, z_tv > 0 on both halves),
    reporting built-in medieval Jewish positive controls and GP >= 0.99 diploid OH audits
    for every non-root hit.
3C. Direct & transversion audit of the 2 non-Pacific external cross-panel dual-carrier hits
    from Stage 1B (AKB001.AG x KSH003.AG / S02273; I12411.AG x I13759.AG / S02297).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys
import time

import h5py
import numpy as np

H5_ALIAS = {
    "I14738.SG": "I14738.AG",
    "I14740.SG": "I14740.AG",
    "I14847.SG": "I14847.AG",
}


def log(*a):
    print(f"[{time.monotonic():.1f}s]", *a, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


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


def h5_name(gid: str) -> str:
    return H5_ALIAS.get(gid, gid)


def load_h5_chrom_aligned(
    h5_path: Path,
    ch: int,
    chrom_grid: np.ndarray,
    bp_grid: np.ndarray,
    pos_mjh_alleles: dict[tuple[int, int], tuple[int, str, str]],
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    """Load ch{ch}.h5 GP >= 0.99 calls aligned to exact 1,145,078-site map.npz indices & A1 dosage polarity.
    Returns (samples, mjh_idx, gt_a1_dosage [n_samp x n_aligned, 0/1/2/3], af_a1 [n_aligned]).
    """
    with h5py.File(h5_path, "r") as f:
        samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
        pos = f["variants/POS"][:].astype(np.int32)
        ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]])
        alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/ALT"][:]])
        af = f["variants/AF_ALL"][:].astype(np.float64)
        gp = f["calldata/GP"][:]  # (n_var, n_samp, 3), dosage of ALT

    mjh_idx_list = []
    h5_idx_list = []
    flip_list = []
    for hi, bp_v in enumerate(pos):
        hit = pos_mjh_alleles.get((ch, int(bp_v)))
        if hit is None:
            continue
        m_i, a1, a2 = hit
        rv, av = ref[hi], alt[hi]
        if (a1, a2) == (rv, av):
            # AADR/mjh dosage is of A1=REF, while h5 dosage is of ALT -> flip 2 - gt
            mjh_idx_list.append(m_i); h5_idx_list.append(hi); flip_list.append(True)
        elif (a1, a2) == (av, rv):
            mjh_idx_list.append(m_i); h5_idx_list.append(hi); flip_list.append(False)

    mjh_idx = np.array(mjh_idx_list, dtype=np.int32)
    h5_idx = np.array(h5_idx_list, dtype=np.int32)
    flip = np.array(flip_list, dtype=bool)

    gp_sub = gp[h5_idx]  # (n_al, n_samp, 3)
    gt_alt = gp_sub.argmax(axis=2).astype(np.uint8)
    max_gp = gp_sub.max(axis=2)
    gt_a1 = np.where(flip[:, None], 2 - gt_alt, gt_alt).astype(np.uint8)
    gt_a1[max_gp < 0.99] = 3
    gt_a1 = np.ascontiguousarray(gt_a1.T)  # (n_samp, n_al)
    af_a1 = np.where(flip, 1.0 - af[h5_idx], af[h5_idx])
    return samps, mjh_idx, gt_a1, af_a1


def unpack_subset(packed: np.ndarray, row_idx: np.ndarray, loci: np.ndarray) -> np.ndarray:
    return ((packed[row_idx[:, None], loci // 4] >> (6 - 2 * (loci % 4)).astype(np.uint8)) & 3)


def oh_audit_pair(
    root_gt: np.ndarray,
    target_raw: np.ndarray,
    bp_al: np.ndarray,
    tv_al: np.ndarray,
    start_bp: int,
    end_bp: int,
    pad_bp: int = 5_000_000,
) -> dict:
    """Compute GP >= 0.99 homozygous root vs pseudohaploid target OH rates in-window vs out-of-window."""
    hom = ((root_gt == 0) | (root_gt == 2)) & ((target_raw == 0) | (target_raw == 2))
    oh = hom & (root_gt != target_raw)
    in_m = (bp_al >= start_bp) & (bp_al <= end_bp)
    out_m = (bp_al < start_bp - pad_bp) | (bp_al > end_bp + pad_bp)

    in_n = int((hom & in_m).sum())
    in_oh = int((oh & in_m).sum())
    out_n = int((hom & out_m).sum())
    out_oh = int((oh & out_m).sum())

    in_tv_n = int((hom & tv_al & in_m).sum())
    in_tv_oh = int((oh & tv_al & in_m).sum())
    out_tv_n = int((hom & tv_al & out_m).sum())
    out_tv_oh = int((oh & tv_al & out_m).sum())

    in_pct = round(100.0 * in_oh / max(1, in_n), 3)
    out_pct = round(100.0 * out_oh / max(1, out_n), 3)
    in_tv_pct = round(100.0 * in_tv_oh / max(1, in_tv_n), 3)
    out_tv_pct = round(100.0 * out_tv_oh / max(1, out_tv_n), 3)
    ratio_all = round(in_pct / out_pct, 4) if out_pct > 0 else 9.999
    ratio_tv = round(in_tv_pct / out_tv_pct, 4) if out_tv_pct > 0 else 9.999

    if in_n < 100 or in_tv_n < 20:
        verdict = "UNDERPOWERED"
    elif in_pct < 0.5 * out_pct and in_tv_pct < 0.5 * out_tv_pct:
        verdict = "SUPPORTED_LOW_OH"
    elif in_pct < 0.65 * out_pct and in_tv_pct < 0.65 * out_tv_pct:
        verdict = "BORDERLINE_LOW_OH"
    else:
        verdict = "REJECTED_HIGH_OH"

    return dict(
        in_hom_n=in_n, in_oh_n=in_oh, in_oh_pct=in_pct,
        out_hom_n=out_n, out_oh_pct=out_pct, oh_ratio_all=ratio_all,
        in_tv_hom_n=in_tv_n, in_tv_oh_n=in_tv_oh, in_tv_oh_pct=in_tv_pct,
        out_tv_hom_n=out_tv_n, out_tv_oh_pct=out_tv_pct, oh_ratio_tv=ratio_tv,
        oh_verdict=verdict,
    )


def build_stage3b_loci(
    s02_starts: Path,
    s14_triples: Path,
    s17_triples: Path,
    s14_segs: Path,
    s17_segs: Path,
    s18_4way: Path,
    chrom_grid: np.ndarray,
    bp_grid: np.ndarray,
    cm_grid: np.ndarray,
) -> list[dict]:
    """Assemble deduplicated single-copy multi-carrier and strong dual-carrier medieval Jewish loci."""
    def cm_to_bp(ch: int, c0: float, c1: float) -> tuple[int, int]:
        m = (chrom_grid == ch) & (cm_grid >= c0) & (cm_grid <= c1)
        ix = np.flatnonzero(m)
        if len(ix) == 0:
            m2 = chrom_grid == ch
            b_ch, c_ch = bp_grid[m2], cm_grid[m2]
            return int(np.interp(c0, c_ch, b_ch)), int(np.interp(c1, c_ch, b_ch))
        return int(bp_grid[ix[0]]), int(bp_grid[ix[-1]])

    seg_lookup = {}
    for p in (s14_segs, s17_segs):
        for r in read_tsv(p):
            seg_lookup[r["ref"]] = r

    raw_loci: list[dict] = []

    # 1. All 24 medieval starts from 02_snowball/outputs/starts.tsv
    for r in read_tsv(s02_starts):
        if r["arm"] != "medieval":
            continue
        mems = sorted(r["members"].split(","))
        ch = int(r["chrom"])
        b0, b1 = int(r["start_bp"]), int(r["end_bp"])
        m = (chrom_grid == ch) & (bp_grid >= b0) & (bp_grid <= b1)
        ix = np.flatnonzero(m)
        c0 = round(float(cm_grid[ix[0]]), 3) if len(ix) else 0.0
        c1 = round(float(cm_grid[ix[-1]]), 3) if len(ix) else 0.0
        raw_loci.append(dict(
            locus_id=f"S02_{r['seed']}", source="02_snowball_medieval",
            chrom=ch, start_bp=b0, end_bp=b1, start_cm=c0, end_cm=c1,
            members=mems,
        ))

    # 2. Study 14 verified single-copy 3-carrier loci (c3_all == 0)
    for r in read_tsv(s14_triples):
        if int(r["c3_all"]) != 0 or float(r["llr_1v2_bridge"]) <= 50.0:
            continue
        ch = int(r["chrom"])
        c0, c1 = float(r["start_cm"]), float(r["end_cm"])
        b0, b1 = cm_to_bp(ch, c0, c1)
        mems = sorted({r["person_a"], r["bridge_b"], r["person_c"]})
        raw_loci.append(dict(
            locus_id=f"S14_{r['locus_label']}", source="S14_single_copy_triple",
            chrom=ch, start_bp=b0, end_bp=b1, start_cm=round(c0, 3), end_cm=round(c1, 3),
            members=mems,
        ))

    # 3. Study 17 verified SB604 single-copy multi-carrier clusters (c3_all <= 3 and llr_1v2 > 50)
    # Plus explicit 4-person 3-site chr14 cluster & 4-person 2-site chr5 cluster!
    b0_14, b1_14 = cm_to_bp(14, 38.8205, 46.3822)
    raw_loci.append(dict(
        locus_id="S17_chr14_4person_3site", source="S17_4person_3site_cluster",
        chrom=14, start_bp=b0_14, end_bp=b1_14, start_cm=38.821, end_cm=46.382,
        members=sorted(["SB604.SG", "ROQ7", "I13863.AG.TW", "I14851.AG"]),
    ))
    b0_5, b1_5 = cm_to_bp(5, 65.1274, 73.7257)
    raw_loci.append(dict(
        locus_id="S17_chr5_4person_2site", source="S17_4person_2site_cluster",
        chrom=5, start_bp=b0_5, end_bp=b1_5, start_cm=65.127, end_cm=73.726,
        members=sorted(["SB604.SG", "SB676.SG", "I13867.AG", "I14736.AG"]),
    ))

    for i_r, r in enumerate(read_tsv(s17_triples)):
        if int(r["c3_all"]) > 3 or float(r["llr_1v2_bridge"]) <= 50.0:
            continue
        ch = int(r["chrom"])
        c0, c1 = float(r["start_cm"]), float(r["end_cm"])
        b0, b1 = cm_to_bp(ch, c0, c1)
        mems = sorted({r["person_a"], r["bridge_b"], r["person_c"]})
        raw_loci.append(dict(
            locus_id=f"S17_tri_{i_r + 1:02d}_chr{ch}", source="S17_sb604_triple",
            chrom=ch, start_bp=b0, end_bp=b1, start_cm=round(c0, 3), end_cm=round(c1, 3),
            members=mems,
        ))

    # 4. Study 18 strong 4-way Norwich dual-carrier / direct-overlap loci (unique link_ref)
    seen_refs = set()
    for r in read_tsv(s18_4way):
        if r["strong_4way"] != "1":
            continue
        ref = r["link_ref"]
        if ref in seen_refs:
            continue
        seen_refs.add(ref)
        seg = seg_lookup.get(ref)
        if seg is None:
            continue
        ch = int(seg["chrom"])
        b0, b1 = int(seg["start_bp"]), int(seg["end_bp"])
        c0, c1 = round(float(seg["start_cm"]), 3), round(float(seg["end_cm"]), 3)
        mems = sorted({seg["a"], seg["b"]})
        raw_loci.append(dict(
            locus_id=f"S18_dc_{ref.replace('/', '_')}", source="S18_strong_4way_norwich",
            chrom=ch, start_bp=b0, end_bp=b1, start_cm=c0, end_cm=c1,
            members=mems,
        ))

    # Deduplicate identical (chrom, members, ~start_bp, ~end_bp)
    dedup = []
    seen_sig = set()
    for loc in raw_loci:
        sig = (loc["chrom"], tuple(loc["members"]), loc["start_bp"] // 100_000, loc["end_bp"] // 100_000)
        if sig in seen_sig:
            continue
        seen_sig.add(sig)
        dedup.append(loc)
    return dedup


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--repo-snap", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--mjh-npz", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--s02-starts", type=Path, required=True)
    ap.add_argument("--s14-triples", type=Path, required=True)
    ap.add_argument("--s17-triples", type=Path, required=True)
    ap.add_argument("--s14-segs", type=Path, required=True)
    ap.add_argument("--s17-segs", type=Path, required=True)
    ap.add_argument("--s18-4way", type=Path, required=True)
    ap.add_argument("--s18-cross-dc", type=Path, required=True)
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    work_prep = args.work / "prepared"

    # Import locked historical_screen helpers
    prior_dir = args.repo_snap / "modern_placement/04_backward"
    sys.path.insert(0, str(args.repo_snap / "modern_placement/02_snowball"))
    sys.path.insert(0, str(args.repo_snap / "modern_placement/03_blind"))
    sys.path.insert(0, str(prior_dir))
    import common
    common.ROOT = args.repo_snap
    common.HERE = prior_dir
    common.WORK = work_prep
    common.OUT = work_prep
    import historical_screen as hscreen

    # Load 6,089-profile manifest & packed matrix
    manifest = read_tsv(args.manifest)
    manifest_by_id = {r["genetic_id"]: r for r in manifest}
    with np.load(args.work / "packed_6089_mjh.npz", allow_pickle=False) as zp:
        ids_6089 = [str(x) for x in zp["genetic_id"]]
        packed = np.ascontiguousarray(zp["packed_mat"])
    require(ids_6089 == [r["genetic_id"] for r in manifest], "packed_6089_mjh.npz order mismatch")
    id_to_idx = {gid: i for i, gid in enumerate(ids_6089)}
    n_prof = len(ids_6089)

    is_root = np.array([manifest_by_id[g]["is_jewish_root"] == "1" for g in ids_6089], dtype=bool)
    mean_ce = np.array([float(manifest_by_id[g]["mean_ce"]) for g in ids_6089], dtype=np.float64)
    panel_arr = [
        "jewish_roots_31" if manifest_by_id[g]["is_jewish_root"] == "1" else manifest_by_id[g]["primary_nonjewish_panel"]
        for g in ids_6089
    ]
    assay_arr = [manifest_by_id[g]["assay"] for g in ids_6089]
    root_idxs = np.flatnonzero(is_root)
    require(len(root_idxs) == 31, f"Expected 31 Jewish roots, got {len(root_idxs)}")

    # Build matched-assay peer pools within the 31 medieval Jewish roots
    peers_by_assay = defaultdict(list)
    for ri in root_idxs:
        a_key = "Shotgun" if assay_arr[ri] == "Shotgun" else "Capture"
        peers_by_assay[a_key].append(int(ri))
    peers_by_assay = {k: np.array(v, dtype=np.int32) for k, v in peers_by_assay.items()}
    peers_all31 = root_idxs.astype(np.int32)
    log(f"Loaded {n_prof} profiles ({len(root_idxs)} Jewish roots: { {k: len(v) for k, v in peers_by_assay.items()} })")

    # Load locked map.npz + chrom/bp37 grid & outside-array mask
    with np.load(args.mjh_npz, allow_pickle=False) as zmjh:
        chrom_grid = zmjh["chrom"].astype(np.int32)
        bp_grid = zmjh["bp37"].astype(np.int32)
    with np.load(work_prep / "map.npz", allow_pickle=False) as zm:
        cm_grid = zm["cm"].astype(np.float64)
        q_grid = zm["q"].astype(np.float64)
        tv_grid = zm["tv"].astype(bool)
    require(len(chrom_grid) == len(bp_grid) == len(q_grid) == 1145078, "Grid length mismatch")

    both_arrays = np.load(work_prep / "both_arrays.npy")
    outside = (q_grid >= 0.05) & (q_grid <= 0.95)
    outside[both_arrays] = False
    log(f"Map sites={len(bp_grid):,} | both_arrays={len(both_arrays):,} | outside(0.05..0.95)={int(outside.sum()):,}")

    # Load AADR 2M alleles for all 1,145,078 map.npz sites (for full-autosome h5 polarity alignment)
    aadr_snp = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    pos_2m_alleles: dict[tuple[int, int], tuple[str, str]] = {}
    with aadr_snp.open("r", encoding="utf8") as f:
        for line in f:
            p = line.split()
            c_s = p[1]
            if c_s.isdigit():
                c_i = int(c_s)
                if 1 <= c_i <= 22:
                    pos_2m_alleles[(c_i, int(p[3]))] = (p[4], p[5])
    pos_mjh_alleles = {}
    for idx_m, (c_i, b_i) in enumerate(zip(chrom_grid.tolist(), bp_grid.tolist())):
        a1, a2 = pos_2m_alleles[(c_i, b_i)]
        pos_mjh_alleles[(c_i, b_i)] = (idx_m, a1, a2)
    log(f"Mapped A1/A2 alleles for all {len(pos_mjh_alleles):,} map.npz sites")

    # =========================================================================
    # Preload ancibd_h5_35 aligned to map.npz for all 22 chromosomes + polarity QC
    # =========================================================================
    t_h5 = time.monotonic()
    h5_by_chr: dict[int, tuple[dict[str, int], np.ndarray, np.ndarray, np.ndarray]] = {}
    sb604_idx_6089 = id_to_idx["SB604.SG"]
    i14903_idx_6089 = id_to_idx["I14903.AG"]
    min_ag_14903 = 1.0
    min_ag_604 = 1.0
    total_h5_aligned = 0
    for ch in range(1, 23):
        samps, mjh_idx, gt_a1, af_a1 = load_h5_chrom_aligned(
            args.h5_dir / f"ch{ch}.h5", ch, chrom_grid, bp_grid, pos_mjh_alleles
        )
        smap = {s: i for i, s in enumerate(samps)}
        # Built-in 22-autosome homozygote polarity check against packed_6089_mjh.npz
        raw_chk = unpack_subset(packed, np.array([i14903_idx_6089, sb604_idx_6089], dtype=np.int32), mjh_idx)
        for ci, (gname, rvec) in enumerate((("I14903.AG", raw_chk[0]), ("SB604.SG", raw_chk[1]))):
            hvec = gt_a1[smap[gname]]
            vld = (rvec < 3) & ((hvec == 0) | (hvec == 2))
            ag = float((rvec[vld] == hvec[vld]).mean())
            require(ag >= 0.99, f"H5 polarity failure on chr{ch} {gname}: {ag:.4f}")
            if ci == 0:
                min_ag_14903 = min(min_ag_14903, ag)
            else:
                min_ag_604 = min(min_ag_604, ag)
        h5_by_chr[ch] = (smap, mjh_idx, gt_a1, af_a1)
        total_h5_aligned += len(mjh_idx)
    log(
        f"Loaded & polarity-verified ancibd_h5_35 across 22 autosomes ({total_h5_aligned:,} sites; "
        f"min_hom_agree I14903={min_ag_14903:.4f}, SB604={min_ag_604:.4f}) in {time.monotonic() - t_h5:.1f}s"
    )

    # =========================================================================
    # STAGE 3A: 04_backward-style outside-array backward & forward snowballing
    # =========================================================================
    log("=== STAGE 3A: Outside-array extension from 31 medieval Jewish roots to 6,058 non-root profiles ===")
    t_3a = time.monotonic()
    windows = hscreen.groups()
    root_hits = read_tsv(args.work / "stage3a_root_seed_hits.tsv")
    weaker_map = {r["seed"]: r["weaker_mask"] for r in read_tsv(args.work / "stage3a_root_seed_weaker.tsv")}
    hits_by_seed = defaultdict(list)
    for r in root_hits:
        hits_by_seed[r["seed"]].append(r)

    def score_outside(new_idx: np.ndarray, old_idx: np.ndarray, pos: np.ndarray, f: np.ndarray, v: np.ndarray):
        a = hscreen.fraction(unpack_subset(packed, new_idx, pos))
        y = hscreen.fraction(unpack_subset(packed, old_idx, pos))
        return a, y, hscreen.metrics(a, y, f, f, v)

    def peer_trials(donors: np.ndarray, target: int, pos: np.ndarray, f: np.ndarray, v: np.ndarray, obs_row: np.ndarray):
        adequate = better = 0
        for k in range(0, len(donors), 64):
            d = donors[k:k + 64]
            _, _, c = score_outside(d, np.full(len(d), target, dtype=np.int32), pos, f, v)
            valid = (c[:, 0] >= 100) & (c[:, 1] >= 20)
            adequate += int(valid.sum())
            better += int((valid & (c[:, 2] >= obs_row[2] - 1e-9) & (c[:, 3] >= obs_row[3] - 1e-9)).sum())
        return adequate, better

    totals_3a = defaultdict(Counter)
    paths_3a: list[dict] = []

    for s_num, (sd, hlist) in enumerate(sorted(hits_by_seed.items())):
        weak_bool = hscreen.decode(weaker_map[sd], n_prof)
        weak_nonroot = np.flatnonzero(weak_bool & (~is_root)).astype(np.int32)
        if len(weak_nonroot) == 0:
            continue
        w_key = hlist[0]["window"]
        start, center, stop = windows[w_key]
        pos = np.flatnonzero(outside[start:stop]).astype(np.int32) + start
        if len(pos) < 100:
            continue
        mid = int(np.searchsorted(pos, center))
        f_v, v_v, c_v = q_grid[pos], tv_grid[pos], cm_grid[pos]

        # Pre-unpack weak_nonroot once per seed!
        y_weak_all = hscreen.fraction(unpack_subset(packed, weak_nonroot, pos))
        for hr in hlist:
            rid = hr["root_id"]
            r_idx = id_to_idx[rid]
            r_ce = float(hr["root_ce"])
            jcls = hr["jew_class"]
            a_root = hscreen.fraction(unpack_subset(packed, np.array([r_idx], dtype=np.int32), pos))[0]
            x = hscreen.metrics(a_root[None, :], y_weak_all, f_v, f_v, v_v)
            valid = (x[:, 0] >= 100) & (x[:, 1] >= 20)

            for wi, ti_raw in enumerate(weak_nonroot):
                ti = int(ti_raw)
                t_ce = mean_ce[ti]
                if t_ce < r_ce:
                    direction = "backward"
                elif t_ce > r_ce:
                    direction = "forward_post_medieval"
                else:
                    direction = "contemporaneous"
                t_pan = panel_arr[ti]
                rec = totals_3a[(direction, t_pan, jcls)]
                rec["tested"] += 1
                if not valid[wi]:
                    continue
                rec["enough"] += 1
                if x[wi, 2] < 3.0 or x[wi, 3] < 2.0:
                    continue
                rec["scores"] += 1
                yv = y_weak_all[wi]
                lz = float(hscreen.metrics(a_root[:mid], yv[:mid], f_v[:mid], f_v[:mid], v_v[:mid])[2])
                rz = float(hscreen.metrics(a_root[mid:], yv[mid:], f_v[mid:], f_v[mid:], v_v[mid:])[2])
                if min(lz, rz) <= 0.0:
                    continue
                rec["halves"] += 1
                gain, tv_gain, _, _ = hscreen.fit(a_root, yv, f_v, v_v, c_v, mid)
                if min(gain, tv_gain) <= 0.0:
                    continue
                rec["paths"] += 1

                # Matched-assay and all-31 medieval Jewish donor trials
                a_key = "Shotgun" if assay_arr[r_idx] == "Shotgun" else "Capture"
                pool_a = peers_by_assay[a_key]
                ad_a, bt_a = peer_trials(pool_a, ti, pos, f_v, v_v, x[wi])
                ad_31, bt_31 = peer_trials(peers_all31, ti, pos, f_v, v_v, x[wi])

                # Automatic Gate 4 GP >= 0.99 diploid OH audit on ancibd_h5_35
                ch = int(hr["chrom"])
                smap, mjh_idx, gt_a1, _ = h5_by_chr[ch]
                h_root = h5_name(rid)
                root_gt = gt_a1[smap[h_root]]
                targ_raw = unpack_subset(packed, np.array([ti], dtype=np.int32), mjh_idx)[0]
                oh = oh_audit_pair(
                    root_gt, targ_raw, bp_grid[mjh_idx], tv_grid[mjh_idx],
                    int(hr["start_bp"]), int(hr["end_bp"]),
                )
                if oh["oh_verdict"] == "SUPPORTED_LOW_OH":
                    rec["oh_supported"] += 1
                elif oh["oh_verdict"] == "BORDERLINE_LOW_OH":
                    rec["oh_borderline"] += 1

                tm = manifest_by_id[ids_6089[ti]]
                paths_3a.append(dict(
                    seed=sd, grid=hr["grid"], jew_class=jcls, direction=direction,
                    chrom=ch, start_cm=hr["start_cm"], end_cm=hr["end_cm"],
                    start_bp=hr["start_bp"], end_bp=hr["end_bp"],
                    mod_a=hr["a"], mod_b=hr["b"],
                    root_id=rid, root_ce=r_ce, root_assay=a_key,
                    target_id=ids_6089[ti], target_panel=t_pan, target_ce=tm["mean_ce"],
                    target_date=tm["date"], target_site=tm["site"], target_assay=tm["assay"],
                    target_anno_minus=tm["anno_minus"],
                    out_n=int(x[wi, 0]), out_tv=int(x[wi, 1]),
                    out_z=round(float(x[wi, 2]), 4), out_ztv=round(float(x[wi, 3]), 4),
                    out_ratio=round(float(x[wi, 4]), 4),
                    left_z=round(lz, 4), right_z=round(rz, 4),
                    gain=round(float(gain), 4), tv_gain=round(float(tv_gain), 4),
                    assay_peers_usable=ad_a, assay_peers_as_strong=bt_a,
                    assay_tail=round(bt_a / ad_a, 4) if ad_a >= 5 else "NA",
                    all31_usable=ad_31, all31_as_strong=bt_31,
                    all31_tail=round(bt_31 / ad_31, 4) if ad_31 >= 5 else "NA",
                    **oh,
                ))

        if (s_num + 1) % 400 == 0:
            log(f"  3A seeds {s_num + 1}/{len(hits_by_seed)} | paths={len(paths_3a)}")

    # Aggregate 3A summary by (direction, target_panel)
    agg_3a = defaultdict(Counter)
    for (direction, t_pan, jcls), cnt in totals_3a.items():
        for k, v in cnt.items():
            agg_3a[(direction, t_pan)][k] += v
            agg_3a[(direction, "ALL_NONROOT_PANELS")][k] += v
    summary_3a_rows = []
    for (direction, t_pan), cnt in sorted(agg_3a.items()):
        summary_3a_rows.append(dict(
            direction=direction, target_panel=t_pan,
            tested=cnt["tested"], enough=cnt["enough"], scores=cnt["scores"],
            halves=cnt["halves"], paths=cnt["paths"],
            oh_supported=cnt["oh_supported"], oh_borderline=cnt["oh_borderline"],
        ))

    paths_3a.sort(key=lambda r: (
        0 if r["oh_verdict"] == "SUPPORTED_LOW_OH" else (1 if r["oh_verdict"] == "BORDERLINE_LOW_OH" else 2),
        r["oh_ratio_tv"], -r["out_z"],
    ))
    log(
        f"DONE Stage 3A in {time.monotonic() - t_3a:.1f}s | tested={sum(c['tested'] for c in totals_3a.values()):,} "
        f"| paths={len(paths_3a)} | SUPPORTED_LOW_OH={sum(1 for r in paths_3a if r['oh_verdict']=='SUPPORTED_LOW_OH')} "
        f"| BORDERLINE={sum(1 for r in paths_3a if r['oh_verdict']=='BORDERLINE_LOW_OH')}"
    )

    # =========================================================================
    # STAGE 3B: 02_snowball-style diploid consensus-template scanning across 6,089 profiles
    # =========================================================================
    log("=== STAGE 3B: Diploid consensus-template snowballing across 6,089 profiles ===")
    t_3b = time.monotonic()
    loci_3b = build_stage3b_loci(
        args.s02_starts, args.s14_triples, args.s17_triples,
        args.s14_segs, args.s17_segs, args.s18_4way,
        chrom_grid, bp_grid, cm_grid,
    )
    log(f"Assembled {len(loci_3b)} deduplicated verified single-copy medieval Jewish consensus loci")

    all_idx_6089 = np.arange(n_prof, dtype=np.int32)
    locus_summary_3b = []
    hits_3b = []

    def eval_raw_template(raw_mat: np.ndarray, forced_allele: np.ndarray, f_match: np.ndarray, tv_m: np.ndarray):
        """Exact 02_snowball/search.py evidence(..., raw=True) scoring."""
        called = raw_mat < 3
        n = called.sum(axis=1)
        tv_n = (called & tv_m[None, :]).sum(axis=1)
        same = np.where(raw_mat == 1, 0.5, (raw_mat == forced_allele[None, :]).astype(np.float64))
        base = called @ f_match
        var = called @ (f_match * (1.0 - f_match))
        z = ((same * called).sum(axis=1) - base) / np.sqrt(np.maximum(1e-12, var))
        tv_mask = called & tv_m[None, :]
        tv_base = tv_mask @ f_match
        tv_var = tv_mask @ (f_match * (1.0 - f_match))
        z_tv = ((same * tv_mask).sum(axis=1) - tv_base) / np.sqrt(np.maximum(1e-12, tv_var))
        enough = n >= 25
        screen = enough & (z >= 2.5)
        replicate = screen & (tv_n >= 5) & (z_tv > 0.0)
        return n, z, tv_n, z_tv, enough, screen, replicate

    for loc in loci_3b:
        ch = loc["chrom"]
        b0, b1 = loc["start_bp"], loc["end_bp"]
        mems = loc["members"]
        smap, mjh_idx, gt_a1, _ = h5_by_chr[ch]
        bp_al = bp_grid[mjh_idx]
        q_al = q_grid[mjh_idx]
        tv_al = tv_grid[mjh_idx]

        in_loc = (bp_al >= b0) & (bp_al <= b1) & (q_al >= 0.05) & (q_al <= 0.95)
        loc_ix = np.flatnonzero(in_loc)
        if len(loc_ix) < 100:
            continue

        mem_h5_idx = [smap[h5_name(m)] for m in mems]
        g_mem = gt_a1[np.array(mem_h5_idx, dtype=np.int32)][:, loc_ix]  # (k, n_loc)
        called_all = (g_mem < 3).all(axis=0)
        has_zero = (g_mem == 0).any(axis=0)
        has_two = (g_mem == 2).any(axis=0)
        conflict = called_all & has_zero & has_two
        allele = np.where(~called_all | conflict, 3, np.where(has_zero, 0, np.where(has_two, 2, 1))).astype(np.uint8)

        # Alternating disjoint 250-kb discovery vs held-out blocks (02_snowball dense=True)
        disc_mask = ((bp_al[loc_ix] - b0) // 250_000) % 2 == 0
        held_mask = ~disc_mask

        d_forced = disc_mask & ((allele == 0) | (allele == 2))
        h_forced = held_mask & ((allele == 0) | (allele == 2))
        d_joint = int((disc_mask & called_all).sum())
        d_bad = int((disc_mask & conflict).sum())
        h_joint = int((held_mask & called_all).sum())
        h_bad = int((held_mask & conflict).sum())
        d_n = int(d_forced.sum())
        h_n = int(h_forced.sum())
        tpl_ok = (d_n >= 32 and h_n >= 32 and d_bad <= 0.025 * max(1, d_joint) and h_bad <= 0.025 * max(1, h_joint))

        if not tpl_ok:
            locus_summary_3b.append(dict(
                locus_id=loc["locus_id"], source=loc["source"], chrom=ch,
                start_cm=loc["start_cm"], end_cm=loc["end_cm"], start_bp=b0, end_bp=b1,
                members=",".join(mems), d_joint=d_joint, d_bad=d_bad, d_forced=d_n,
                h_joint=h_joint, h_bad=h_bad, h_forced=h_n, template_ok=0,
                root_ctrl_hits=0, nonroot_disc=0, nonroot_both_pass=0,
                nonroot_oh_supported=0, nonroot_oh_borderline=0,
            ))
            continue

        d_loci = mjh_idx[loc_ix[d_forced]]
        h_loci = mjh_idx[loc_ix[h_forced]]
        d_all = allele[d_forced]
        h_all = allele[h_forced]
        d_f = np.where(d_all == 2, q_grid[d_loci], 1.0 - q_grid[d_loci])
        h_f = np.where(h_all == 2, q_grid[h_loci], 1.0 - q_grid[h_loci])
        d_tv = tv_grid[d_loci]
        h_tv = tv_grid[h_loci]

        raw_d = unpack_subset(packed, all_idx_6089, d_loci)
        raw_h = unpack_subset(packed, all_idx_6089, h_loci)

        dn, dz, dtv, dztv, _, d_scr, d_rep = eval_raw_template(raw_d, d_all, d_f, d_tv)
        hn, hz, htv, hztv, _, h_scr, h_rep = eval_raw_template(raw_h, h_all, h_f, h_tv)

        mem_set = set(mems)
        not_member = np.array([g not in mem_set for g in ids_6089], dtype=bool)
        both_rep = not_member & d_rep & h_rep

        root_hits_ix = np.flatnonzero(both_rep & is_root)
        nonroot_disc_n = int((not_member & (~is_root) & d_scr).sum())
        nonroot_hits_ix = np.flatnonzero(both_rep & (~is_root))

        # Audit every passing hit (both root positive controls and non-root candidates) on GP >= 0.99 OH
        # against the first defining carrier AND against the consensus forced template across all carriers!
        oh_sup = oh_bor = 0
        for ti_raw in np.concatenate([root_hits_ix, nonroot_hits_ix]):
            ti = int(ti_raw)
            gid = ids_6089[ti]
            tm = manifest_by_id[gid]
            targ_raw_chr = unpack_subset(packed, np.array([ti], dtype=np.int32), mjh_idx)[0]
            # Evaluate OH against each carrier and take worst (highest in_oh_pct) and best (lowest)
            carrier_audits = [
                oh_audit_pair(gt_a1[mhi], targ_raw_chr, bp_al, tv_al, b0, b1)
                for mhi in mem_h5_idx
            ]
            # Pick the carrier with lowest oh_ratio_tv, and also compute mean ratio across carriers
            best_au = min(carrier_audits, key=lambda x: x["oh_ratio_tv"])
            worst_au = max(carrier_audits, key=lambda x: x["oh_ratio_tv"])
            # Consensus template mismatch rate inside locus (all + tv)
            c_all_forced = np.concatenate([d_all, h_all])
            c_raw = np.concatenate([raw_d[ti], raw_h[ti]])
            c_tv = np.concatenate([d_tv, h_tv])
            c_f = np.concatenate([d_f, h_f])
            c_vld = (c_raw == 0) | (c_raw == 2)
            c_mis = c_vld & (c_raw != c_all_forced)
            c_n = int(c_vld.sum())
            c_mis_pct = round(100.0 * int(c_mis.sum()) / max(1, c_n), 3)
            c_exp_pct = round(100.0 * float((1.0 - c_f[c_vld]).mean()), 3) if c_n else 0.0
            c_tv_vld = c_vld & c_tv
            c_tv_n = int(c_tv_vld.sum())
            c_tv_mis_pct = round(100.0 * int((c_mis & c_tv).sum()) / max(1, c_tv_n), 3)
            c_tv_exp_pct = round(100.0 * float((1.0 - c_f[c_tv_vld]).mean()), 3) if c_tv_n else 0.0

            if not is_root[ti]:
                if best_au["oh_verdict"] == "SUPPORTED_LOW_OH":
                    oh_sup += 1
                elif best_au["oh_verdict"] == "BORDERLINE_LOW_OH":
                    oh_bor += 1

            hits_3b.append(dict(
                locus_id=loc["locus_id"], source=loc["source"], chrom=ch,
                start_cm=loc["start_cm"], end_cm=loc["end_cm"],
                members=",".join(mems),
                hit_role="jewish_root_ctrl" if is_root[ti] else "nonroot_candidate",
                target_id=gid, target_panel=panel_arr[ti], target_ce=tm["mean_ce"],
                target_date=tm["date"], target_site=tm["site"], target_assay=tm["assay"],
                target_anno_minus=tm["anno_minus"],
                d_n=int(dn[ti]), d_z=round(float(dz[ti]), 4), d_tv=int(dtv[ti]), d_ztv=round(float(dztv[ti]), 4),
                h_n=int(hn[ti]), h_z=round(float(hz[ti]), 4), h_tv=int(htv[ti]), h_ztv=round(float(hztv[ti]), 4),
                tpl_n=c_n, tpl_mis_pct=c_mis_pct, tpl_exp_ibd0_pct=c_exp_pct,
                tpl_tv_n=c_tv_n, tpl_tv_mis_pct=c_tv_mis_pct, tpl_tv_exp_ibd0_pct=c_tv_exp_pct,
                best_carrier_oh_ratio_all=best_au["oh_ratio_all"],
                best_carrier_oh_ratio_tv=best_au["oh_ratio_tv"],
                worst_carrier_oh_ratio_tv=worst_au["oh_ratio_tv"],
                in_hom_n=best_au["in_hom_n"], in_oh_pct=best_au["in_oh_pct"], out_oh_pct=best_au["out_oh_pct"],
                in_tv_hom_n=best_au["in_tv_hom_n"], in_tv_oh_pct=best_au["in_tv_oh_pct"], out_tv_oh_pct=best_au["out_tv_oh_pct"],
                oh_verdict=best_au["oh_verdict"],
            ))

        locus_summary_3b.append(dict(
            locus_id=loc["locus_id"], source=loc["source"], chrom=ch,
            start_cm=loc["start_cm"], end_cm=loc["end_cm"], start_bp=b0, end_bp=b1,
            members=",".join(mems), d_joint=d_joint, d_bad=d_bad, d_forced=d_n,
            h_joint=h_joint, h_bad=h_bad, h_forced=h_n, template_ok=1,
            root_ctrl_hits=len(root_hits_ix), nonroot_disc=nonroot_disc_n,
            nonroot_both_pass=len(nonroot_hits_ix),
            nonroot_oh_supported=oh_sup, nonroot_oh_borderline=oh_bor,
        ))

    hits_3b.sort(key=lambda r: (
        0 if r["hit_role"] == "nonroot_candidate" else 1,
        0 if r["oh_verdict"] == "SUPPORTED_LOW_OH" else (1 if r["oh_verdict"] == "BORDERLINE_LOW_OH" else 2),
        r["best_carrier_oh_ratio_tv"], -(r["d_z"] + r["h_z"]),
    ))
    nr_3b = [r for r in hits_3b if r["hit_role"] == "nonroot_candidate"]
    rc_3b = [r for r in hits_3b if r["hit_role"] == "jewish_root_ctrl"]
    log(
        f"DONE Stage 3B in {time.monotonic() - t_3b:.1f}s | ok_loci={sum(r['template_ok'] for r in locus_summary_3b)}/{len(locus_summary_3b)} "
        f"| root_ctrl_hits={len(rc_3b)} (OH_sup={sum(1 for r in rc_3b if r['oh_verdict']=='SUPPORTED_LOW_OH')}, "
        f"bor={sum(1 for r in rc_3b if r['oh_verdict']=='BORDERLINE_LOW_OH')}) "
        f"| nonroot_hits={len(nr_3b)} (OH_sup={sum(1 for r in nr_3b if r['oh_verdict']=='SUPPORTED_LOW_OH')}, "
        f"bor={sum(1 for r in nr_3b if r['oh_verdict']=='BORDERLINE_LOW_OH')})"
    )

    # =========================================================================
    # STAGE 3C: Audit the 2 non-Pacific Jewish cross-panel dual-carrier hits from Stage 1B
    # =========================================================================
    log("=== STAGE 3C: Auditing non-Pacific Jewish cross-panel dual-carrier hits ===")
    cross_dc = read_tsv(args.s18_cross_dc)
    nonpac_jew = [
        r for r in cross_dc
        if r["network"] != "pacific" and r["jew_class"] != "NonJewish_Control"
    ]
    all_seeds = {r["seed"]: r for r in read_tsv(work_prep / "all.tsv")}
    with np.load(work_prep / "BB.npz", allow_pickle=False) as zbb:
        bb_loc = zbb["loc"].astype(np.int32)
        bb_g = zbb["g"]
        bb_p = zbb["p"]
        bb_tv = zbb["tv"].astype(bool)
    bb_ch = chrom_grid[bb_loc]
    bb_bp = bp_grid[bb_loc]

    audit_3c = []
    for r in nonpac_jew:
        sd = r["seed"]
        srow = all_seeds[sd]
        ch = int(srow["chrom"])
        b0, b1 = int(srow["start_bp"]), int(srow["end_bp"])
        ha, hb = r["hist_a"], r["hist_b"]
        ia, ib = id_to_idx[ha], id_to_idx[hb]
        ma_i, mb_i = int(r["mod_a"][1:]), int(r["mod_b"][1:])

        # 1. Outside-array sharing between hist_a and hist_b inside the seed window
        w_start, w_mid, w_stop = windows[srow["window"]]
        pos_out = np.flatnonzero(outside[w_start:w_stop]).astype(np.int32) + w_start
        mid_out = int(np.searchsorted(pos_out, w_mid))
        a_out = hscreen.fraction(unpack_subset(packed, np.array([ia], dtype=np.int32), pos_out))[0]
        b_out = hscreen.fraction(unpack_subset(packed, np.array([ib], dtype=np.int32), pos_out))[0]
        m_ab = hscreen.metrics(a_out[None, :], b_out[None, :], q_grid[pos_out], q_grid[pos_out], tv_grid[pos_out])[0]

        # 2. Modern diploid forced-allele mismatch rate vs each ancient burial on BB markers (in-window vs chr-wide)
        ch_m = bb_ch == ch
        in_m = ch_m & (bb_bp >= b0) & (bb_bp <= b1)
        out_m = ch_m & ((bb_bp < b0 - 5_000_000) | (bb_bp > b1 + 5_000_000))

        ga_mod = bb_g[ma_i]
        gb_mod = bb_g[mb_i]
        # Sites where modern pair has no IBS0 conflict and forces an allele (0+0, 0+1 -> 0; 2+2, 2+1 -> 2)
        mod_ok = (ga_mod < 3) & (gb_mod < 3) & (ga_mod + gb_mod != 2)
        mod_forced = np.where(ga_mod + gb_mod > 2, 2, 0).astype(np.uint8)
        # Also check strict modern-homozygote sites (ga==0 & gb==0, or ga==2 & gb==2)
        mod_hom2 = ((ga_mod == 0) & (gb_mod == 0)) | ((ga_mod == 2) & (gb_mod == 2))

        anc_bb = unpack_subset(packed, np.array([ia, ib], dtype=np.int32), bb_loc)  # (2, n_bb)
        stats_pair = {}
        for tag_h, hvec in (("a", anc_bb[0]), ("b", anc_bb[1])):
            for scope_name, smask in (("in", in_m), ("out", out_m)):
                vld = smask & mod_ok & ((hvec == 0) | (hvec == 2))
                mis = vld & (hvec != mod_forced)
                vld_tv = vld & bb_tv
                mis_tv = mis & bb_tv
                stats_pair[f"{tag_h}_{scope_name}_n"] = int(vld.sum())
                stats_pair[f"{tag_h}_{scope_name}_mis_pct"] = round(100.0 * int(mis.sum()) / max(1, int(vld.sum())), 2)
                stats_pair[f"{tag_h}_{scope_name}_tv_n"] = int(vld_tv.sum())
                stats_pair[f"{tag_h}_{scope_name}_tv_mis_pct"] = round(100.0 * int(mis_tv.sum()) / max(1, int(vld_tv.sum())), 2)

        # Joint 4-way modern-pair x ancient-pair mismatch at sites where BOTH ancients agree (0,0 or 2,2)
        anc_agree = ((anc_bb[0] == 0) & (anc_bb[1] == 0)) | ((anc_bb[0] == 2) & (anc_bb[1] == 2))
        j_in = in_m & mod_ok & anc_agree
        j_out = out_m & mod_ok & anc_agree
        j_in_mis = j_in & (anc_bb[0] != mod_forced)
        j_out_mis = j_out & (anc_bb[0] != mod_forced)
        j_in_tv = j_in & bb_tv
        j_out_tv = j_out & bb_tv
        j_in_tv_mis = j_in_mis & bb_tv
        j_out_tv_mis = j_out_mis & bb_tv

        # Modern-pair IBS0 count inside window
        mod_ibs0 = int((in_m & (((ga_mod == 0) & (gb_mod == 2)) | ((ga_mod == 2) & (gb_mod == 0)))).sum())
        # Anc-pair IBS0 inside window on outside markers
        raw_ab_out = unpack_subset(packed, np.array([ia, ib], dtype=np.int32), pos_out)
        anc_out_called = ((raw_ab_out[0] == 0) | (raw_ab_out[0] == 2)) & ((raw_ab_out[1] == 0) | (raw_ab_out[1] == 2))
        anc_out_mis = anc_out_called & (raw_ab_out[0] != raw_ab_out[1])

        in_j_pct = round(100.0 * int(j_in_mis.sum()) / max(1, int(j_in.sum())), 2)
        out_j_pct = round(100.0 * int(j_out_mis.sum()) / max(1, int(j_out.sum())), 2)
        in_j_tv_pct = round(100.0 * int(j_in_tv_mis.sum()) / max(1, int(j_in_tv.sum())), 2)
        out_j_tv_pct = round(100.0 * int(j_out_tv_mis.sum()) / max(1, int(j_out_tv.sum())), 2)
        # Note: even on a true shared haplotype, a random-read pair agreeing still mixes shared/unshared chromosomes,
        # whereas on an unrelated background, in-window mismatch stays near chromosome-wide baseline (~20-35%).
        verdict_3c = (
            "SUPPORTED_LOW_MISMATCH"
            if (int(j_in_tv.sum()) >= 15 and in_j_pct < 0.55 * out_j_pct and in_j_tv_pct < 0.55 * out_j_tv_pct)
            else "BACKGROUND_LEVEL_MISMATCH"
        )

        audit_3c.append(dict(
            network=r["network"], link_ref=r["link_ref"],
            hist_a=ha, hist_b=hb, site_a=r["site_a"], site_b=r["site_b"],
            ce_a=r["ce_a"], ce_b=r["ce_b"],
            chrom=ch, start_cm=srow["start_cm"], end_cm=srow["end_cm"],
            start_bp=b0, end_bp=b1, ov_cm=r["ov_cm"],
            seed=sd, mod_a=r["mod_a"], mod_b=r["mod_b"], mod_in_ibs0=mod_ibs0,
            anc_ab_outside_n=int(m_ab[0]), anc_ab_outside_z=round(float(m_ab[2]), 3),
            anc_ab_outside_ztv=round(float(m_ab[3]), 3),
            anc_ab_outside_mis_pct=round(100.0 * int(anc_out_mis.sum()) / max(1, int(anc_out_called.sum())), 2),
            **stats_pair,
            joint_agree_in_n=int(j_in.sum()), joint_agree_in_mis_pct=in_j_pct,
            joint_agree_out_mis_pct=out_j_pct,
            joint_agree_in_tv_n=int(j_in_tv.sum()), joint_agree_in_tv_mis_pct=in_j_tv_pct,
            joint_agree_out_tv_mis_pct=out_j_tv_pct,
            verdict=verdict_3c,
        ))
        log(
            f"  3C {r['network']} {ha}x{hb} / {sd} chr{ch}:{b0}-{b1}: "
            f"a_mis={stats_pair['a_in_mis_pct']}%/{stats_pair['a_out_mis_pct']}% (tv {stats_pair['a_in_tv_mis_pct']}%/{stats_pair['a_out_tv_mis_pct']}%) | "
            f"b_mis={stats_pair['b_in_mis_pct']}%/{stats_pair['b_out_mis_pct']}% (tv {stats_pair['b_in_tv_mis_pct']}%/{stats_pair['b_out_tv_mis_pct']}%) | "
            f"joint_agree={in_j_pct}%/{out_j_pct}% (tv {in_j_tv_pct}%/{out_j_tv_pct}%) -> {verdict_3c}"
        )

    # Save all Stage 3 outputs
    write_tsv(args.out / "stage3a_backward_summary.tsv", summary_3a_rows)
    write_tsv(
        args.out / "stage3a_snowball_paths.tsv", paths_3a,
        list(paths_3a[0].keys()) if paths_3a else [
            "seed", "grid", "jew_class", "direction", "chrom", "start_cm", "end_cm",
            "start_bp", "end_bp", "mod_a", "mod_b", "root_id", "root_ce", "root_assay",
            "target_id", "target_panel", "target_ce", "target_date", "target_site",
            "target_assay", "target_anno_minus", "out_n", "out_tv", "out_z", "out_ztv",
            "out_ratio", "left_z", "right_z", "gain", "tv_gain", "assay_peers_usable",
            "assay_peers_as_strong", "assay_tail", "all31_usable", "all31_as_strong",
            "all31_tail", "in_hom_n", "in_oh_n", "in_oh_pct", "out_hom_n", "out_oh_pct",
            "oh_ratio_all", "in_tv_hom_n", "in_tv_oh_n", "in_tv_oh_pct", "out_tv_hom_n",
            "out_tv_oh_pct", "oh_ratio_tv", "oh_verdict",
        ],
    )
    write_tsv(args.out / "stage3b_consensus_loci.tsv", locus_summary_3b)
    write_tsv(
        args.out / "stage3b_consensus_snowball_hits.tsv", hits_3b,
        list(hits_3b[0].keys()) if hits_3b else [
            "locus_id", "source", "chrom", "start_cm", "end_cm", "members", "hit_role",
            "target_id", "target_panel", "target_ce", "target_date", "target_site",
            "target_assay", "target_anno_minus", "d_n", "d_z", "d_tv", "d_ztv",
            "h_n", "h_z", "h_tv", "h_ztv", "tpl_n", "tpl_mis_pct", "tpl_exp_ibd0_pct",
            "tpl_tv_n", "tpl_tv_mis_pct", "tpl_tv_exp_ibd0_pct",
            "best_carrier_oh_ratio_all", "best_carrier_oh_ratio_tv", "worst_carrier_oh_ratio_tv",
            "in_hom_n", "in_oh_pct", "out_oh_pct", "in_tv_hom_n", "in_tv_oh_pct",
            "out_tv_oh_pct", "oh_verdict",
        ],
    )
    write_tsv(
        args.out / "stage3c_external_dc_audit.tsv", audit_3c,
        list(audit_3c[0].keys()) if audit_3c else ["network", "link_ref", "verdict"],
    )
    log("ALL STAGE 3 MODULES COMPLETE.")


if __name__ == "__main__":
    main()
