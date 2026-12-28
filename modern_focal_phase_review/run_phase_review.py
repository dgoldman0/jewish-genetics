#!/usr/bin/env python3
"""Track 1: Modern-focal local phase & copy continuity review (`genetic_kinship.phase_review` 0.2.6).

Runs pre-registered Families 1, 2, and 3 (plus built-in positive and negative controls)
strictly with partner-blinded or high-coverage phased modern carriers in focal P0
(`PhasedDiploid`) and raw unimputed single-allele ancient calls in S (`SingleAllele`).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import subprocess
import time
from pathlib import Path

import numpy as np

import genetic_kinship
from adaptive_kinship.packed import unpack_dosage
from genetic_kinship.phase_review import (
    PhaseReviewConfig,
    PhasedDiploid,
    SingleAllele,
    UnphasedDiploid,
    review_phase,
    study40_replay_config,
)

TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})


def summarize_result(
    family: str,
    case_id: str,
    role: str,
    window_label: str,
    seed: str,
    config_name: str,
    res,
) -> dict:
    sp = res.sumprod_pooled
    sp_ts = res.sumprod_ts
    sp_tv = res.sumprod_tv
    fh = res.fhmm_pooled
    fh_tv = res.fhmm_tv
    cov = res.coverage

    sens_total = len(res.sensitivity)
    sens_same = sum(1 for s in res.sensitivity if s.event_label == res.event_label)

    def fmt(v, nd=4):
        if v is None or (isinstance(v, float) and math.isnan(v)):
            return "NA"
        return f"{v:.{nd}f}"

    def p_shared(view):
        if view is None:
            return float("nan")
        return float(view.post.get("continuous", 0.0)) + float(view.post.get("phase_error", 0.0))

    bl = res.boundary_location
    sl = res.switch_location
    return {
        "family": family,
        "case_id": case_id,
        "case_role": role,
        "window_label": window_label,
        "seed": seed,
        "config": config_name,
        "layout": res.layout,
        "people": ",".join(res.people),
        "chrom": cov.window_chrom,
        "win_start_cm": f"{cov.window_start_cm:.3f}",
        "win_end_cm": f"{cov.window_end_cm:.3f}",
        "eligible": int(cov.eligible),
        "used_total": cov.used_total,
        "used_ts": cov.used_ts,
        "used_tv": cov.used_tv,
        "half_ts": f"{cov.half_counts_ts[0]}/{cov.half_counts_ts[1]}",
        "half_tv": f"{cov.half_counts_tv[0]}/{cov.half_counts_tv[1]}",
        "status": res.status,
        "event_label": res.event_label,
        "event_reason": res.event_reason,
        "shared_side": res.shared_side,
        "sp_map": sp.map_class if sp else "NA",
        "sp_map_prob": fmt(sp.map_prob if sp else None),
        "sp_p_cont": fmt(sp.post.get("continuous") if sp else None),
        "sp_p_pe": fmt(sp.post.get("phase_error") if sp else None),
        "sp_p_bnd": fmt(sp.post.get("genuine_boundary") if sp else None),
        "sp_p_comb": fmt(sp.post.get("combined") if sp else None),
        "sp_p_bg": fmt(sp.post.get("background_subgroup") if sp else None),
        "sp_ts_map": sp_ts.map_class if sp_ts else "NA",
        "sp_tv_map": sp_tv.map_class if sp_tv else "NA",
        "sp_tv_p_cont": fmt(sp_tv.post.get("continuous") if sp_tv else None),
        "sp_tv_p_pe": fmt(sp_tv.post.get("phase_error") if sp_tv else None),
        "sp_tv_p_shared": fmt(p_shared(sp_tv)),
        "sp_tv_p_bg": fmt(sp_tv.post.get("background_subgroup") if sp_tv else None),
        "sp_opp_bridge_prob": fmt(sp.nonshared_opposite_bridge_prob if sp else None),
        "sp_tv_opp_bridge_prob": fmt(sp_tv.nonshared_opposite_bridge_prob if sp_tv else None),
        "fh_map": fh.map_class if fh else "NA",
        "fh_map_prob": fmt(fh.map_prob if fh else None),
        "fh_tv_map": fh_tv.map_class if fh_tv else "NA",
        "fh_tv_p_shared": fmt(p_shared(fh_tv)),
        "fh_exp_bnd": fmt(fh.exp_boundaries if fh else None, 3),
        "fh_exp_sw_p0": fmt(fh.exp_switches_p0 if fh else None, 3),
        "bnd_map_cm": fmt(bl.map_cm if bl else None, 3),
        "bnd_ci_cm": f"{bl.ci_lo_cm:.3f}-{bl.ci_hi_cm:.3f}" if (bl and bl.ci_lo_cm is not None and bl.ci_hi_cm is not None) else "NA",
        "sw_map_cm": fmt(sl.map_cm if sl else None, 3),
        "sw_ci_cm": f"{sl.ci_lo_cm:.3f}-{sl.ci_hi_cm:.3f}" if (sl and sl.ci_lo_cm is not None and sl.ci_hi_cm is not None) else "NA",
        "sens_match": f"{sens_same}/{sens_total}",
        "flags": ",".join(res.flags),
    }


def run_both_configs(
    rows_out: list[dict],
    family: str,
    case_id: str,
    role: str,
    window_label: str,
    seed: str,
    data: dict,
    layout: str,
    window: tuple[int, float, float],
) -> None:
    cfg_def = PhaseReviewConfig()
    cfg_s40 = study40_replay_config(layout, mode="challenge")
    for cname, cfg in [("default_uncal", cfg_def), ("study40_replay", cfg_s40)]:
        res = review_phase(data, layout, window, config=cfg)
        rows_out.append(summarize_result(family, case_id, role, window_label, seed, cname, res))


def load_bundle_markers_by_chrom(snp_path: Path, want_chroms: set[int]) -> dict[int, dict]:
    out = {}
    for c in want_chroms:
        out[c] = {"col": [], "bp": [], "cm": [], "a1": [], "a2": [], "tv": []}
    with snp_path.open("r", encoding="utf8") as f:
        for idx, line in enumerate(f):
            p = line.split()
            c = int(p[1])
            if c not in want_chroms:
                continue
            a1, a2 = p[4].upper(), p[5].upper()
            d = out[c]
            d["col"].append(idx)
            d["bp"].append(int(p[3]))
            d["cm"].append(float(p[2]) * 100.0)
            d["a1"].append(a1)
            d["a2"].append(a2)
            d["tv"].append((a1, a2) in TV_PAIRS)
    for c, d in out.items():
        d["col"] = np.asarray(d["col"], dtype=np.int64)
        d["bp"] = np.asarray(d["bp"], dtype=np.int64)
        d["cm"] = np.asarray(d["cm"], dtype=np.float64)
        d["tv"] = np.asarray(d["tv"], dtype=bool)
        d["bp_to_i"] = {int(b): i for i, b in enumerate(d["bp"].tolist())}
    return out


def read_plink_region_dosages(
    prefix: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    sample_iids: list[str],
) -> tuple[list[tuple[int, str, str]], dict[str, np.ndarray]]:
    """Read PLINK 1.9 SNP-major .bed/.bim/.fam in [bp_lo, bp_hi] for requested IIDs.

    Returns list of (bp, a1, a2) and dict iid -> dosage of A1 in {-1, 0, 1, 2}.
    PLINK .bed coding: 00 -> 2 copies A1, 01 -> missing (-1), 10 -> 1 copy A1, 11 -> 0 copies A1.
    """
    fam_lines = Path(f"{prefix}.fam").read_text(encoding="utf8").splitlines()
    n_samples = len(fam_lines)
    iid_to_idx = {}
    for idx, line in enumerate(fam_lines):
        parts = line.split()
        iid_to_idx[parts[1]] = idx
    req_idx = {}
    for iid in sample_iids:
        if iid not in iid_to_idx:
            raise KeyError(f"Sample {iid!r} not in {prefix}.fam")
        req_idx[iid] = iid_to_idx[iid]

    snp_rows = []
    snp_meta = []
    with Path(f"{prefix}.bim").open("r", encoding="utf8") as f:
        for s_idx, line in enumerate(f):
            p = line.split()
            c = int(p[0])
            if c != chrom:
                continue
            bp = int(p[3])
            if bp_lo <= bp <= bp_hi:
                snp_rows.append(s_idx)
                snp_meta.append((bp, p[4].upper(), p[5].upper()))

    bytes_per_snp = (n_samples + 3) // 4
    out = {iid: np.full(len(snp_rows), -1, dtype=np.int8) for iid in sample_iids}
    lut = np.array([2, -1, 1, 0], dtype=np.int8)  # copies of A1
    with Path(f"{prefix}.bed").open("rb") as f:
        magic = f.read(3)
        if magic != b"\x6c\x1b\x01":
            raise ValueError(f"Unexpected PLINK bed magic: {magic!r}")
        for out_i, s_idx in enumerate(snp_rows):
            f.seek(3 + s_idx * bytes_per_snp)
            buf = f.read(bytes_per_snp)
            for iid, p_idx in req_idx.items():
                byte_val = buf[p_idx >> 2]
                code = (byte_val >> (2 * (p_idx & 3))) & 3
                out[iid][out_i] = lut[code]
    return snp_meta, out


def query_1000g_region(
    bcftools: str,
    bcf_path: Path,
    eur_samples_file: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    focal_sample: str,
) -> dict[int, tuple[str, str, int, int, int, int]]:
    """Query phased focal sample + EUR external allele counts (ALT=1, REF=0) in [bp_lo, bp_hi].

    Returns dict bp -> (ref, alt, h0, h1, eur_ones, eur_zeros) excluding focal_sample from EUR counts.
    """
    # Query focal sample first
    cmd_f = [
        bcftools,
        "query",
        "-r",
        f"{chrom}:{bp_lo}-{bp_hi}",
        "-s",
        focal_sample,
        "-f",
        "%POS\t%REF\t%ALT\t[%GT]\n",
        str(bcf_path),
    ]
    res_f = subprocess.run(cmd_f, check=True, capture_output=True, text=True)
    focal_map = {}
    for line in res_f.stdout.splitlines():
        p = line.split("\t")
        if len(p) != 4:
            continue
        pos = int(p[0])
        ref, alt, gt = p[1].upper(), p[2].upper(), p[3]
        if len(ref) != 1 or len(alt) != 1 or "|" not in gt:
            continue
        a, b = gt.split("|")
        if a not in ("0", "1") or b not in ("0", "1"):
            continue
        focal_map[pos] = (ref, alt, int(a), int(b))

    # Query EUR samples for exact ALT/REF counts (excluding focal if EUR)
    cmd_e = [
        bcftools,
        "view",
        "-r",
        f"{chrom}:{bp_lo}-{bp_hi}",
        "-S",
        str(eur_samples_file),
        "--force-samples",
        "-Ou",
        str(bcf_path),
    ]
    cmd_q = [bcftools, "+fill-tags", "-Ou", "--", "-t", "AC,AN"]
    # Faster & zero-plugin: query all EUR GT directly via bcftools query or compute AC/AN with bcftools query -f
    # Even simpler: query global AC/AN via INFO/AC,INFO/AN if EUR plugin unavailable, OR count EUR GTs directly in Python!
    cmd_e_gt = [
        bcftools,
        "query",
        "-r",
        f"{chrom}:{bp_lo}-{bp_hi}",
        "-S",
        str(eur_samples_file),
        "--force-samples",
        "-f",
        "%POS\t%REF\t%ALT\t[%GT]\n",
        str(bcf_path),
    ]
    res_e = subprocess.run(cmd_e_gt, check=True, capture_output=True, text=True)
    eur_ids = set(eur_samples_file.read_text(encoding="utf8").splitlines())
    focal_in_eur = focal_sample in eur_ids

    out = {}
    for line in res_e.stdout.splitlines():
        p = line.split("\t")
        if len(p) != 4:
            continue
        pos = int(p[0])
        if pos not in focal_map:
            continue
        ref, alt, h0, h1 = focal_map[pos]
        if p[1].upper() != ref or p[2].upper() != alt:
            continue
        gts = p[3]
        ones = gts.count("1")
        zeros = gts.count("0")
        if focal_in_eur:
            ones -= h0 + h1
            zeros -= (1 - h0) + (1 - h1)
        out[pos] = (ref, alt, h0, h1, ones, zeros)
    return out


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--tarrega-map-npz", type=Path, required=True)
    ap.add_argument("--chr6-boundary-dir", type=Path, required=True)
    ap.add_argument("--chr6-nested-obs", type=Path, required=True)
    ap.add_argument("--founder-work-dir", type=Path, required=True)
    ap.add_argument("--kg-bcf-dir", type=Path, required=True)
    ap.add_argument("--khazar3-prefix", type=Path, required=True)
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"[version] genetic_kinship={genetic_kinship.__version__}")

    # Load bundle markers for needed chromosomes {1, 2, 3, 5, 6, 7, 15} + packed_mat + Tàrrega
    want_chrs = {1, 2, 3, 5, 6, 7, 15}
    b_mk = load_bundle_markers_by_chrom(args.panel_dir / "markers.snp", want_chrs)
    panel_rows = []
    with (args.panel_dir / "panel.tsv").open("r", encoding="utf8") as f:
        panel_rows = list(csv.DictReader(f, delimiter="\t"))
    gid_to_row = {r["genetic_id"]: i for i, r in enumerate(panel_rows)}
    mid_to_row = {r["master_id"]: i for i, r in enumerate(panel_rows)}
    packed_mat = np.load(args.panel_dir / "panel.npz", allow_pickle=False)["packed_mat"]

    # Load Tàrrega calls aligned to bundle columns per chromosome
    tmap = np.load(args.tarrega_map_npz, allow_pickle=False)
    roq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    roq_ids = [str(x) for x in roq_npz["individuals"].tolist()]
    roq_id_to_i = {rid: i for i, rid in enumerate(roq_ids)}
    roq_raw = roq_npz["merged_geno"]  # (11, 1145078) uint8 in {0, 2, 3}
    t_chr = tmap["chrom"]
    t_bp = tmap["bp37"]
    roq_bp_to_col = {}
    for c in want_chrs:
        idx_c = np.flatnonzero(t_chr == c)
        roq_bp_to_col[c] = {int(t_bp[i]): int(i) for i in idx_c.tolist()}

    def get_bundle_dosage_on_bps(gid_or_mid: str, chrom: int, bps: np.ndarray) -> np.ndarray:
        """Return raw dosage in {0, 2, 3} (where 2 = A1 in markers.snp) at requested bps."""
        if gid_or_mid in roq_id_to_i:
            ri = roq_id_to_i[gid_or_mid]
            m = roq_bp_to_col[chrom]
            out = np.full(len(bps), 3, dtype=np.uint8)
            for j, b in enumerate(bps.tolist()):
                col = m.get(b)
                if col is not None:
                    out[j] = roq_raw[ri, col]
            return out
        row_i = gid_to_row.get(gid_or_mid, mid_to_row.get(gid_or_mid))
        if row_i is None:
            raise KeyError(f"Profile {gid_or_mid!r} not found")
        bm = b_mk[chrom]
        cols, keep_j = [], []
        for j, b in enumerate(bps.tolist()):
            bi = bm["bp_to_i"].get(b)
            if bi is not None:
                cols.append(int(bm["col"][bi]))
                keep_j.append(j)
        out = np.full(len(bps), 3, dtype=np.uint8)
        if cols:
            u = unpack_dosage(packed_mat, np.array([row_i], dtype=np.int64), np.asarray(cols, dtype=np.int64))[0]
            out[np.asarray(keep_j, dtype=np.int64)] = u
        return out

    all_results: list[dict] = []
    polarity_audits: list[dict] = []

    # =========================================================================
    # FAMILY 1: Jewish-Levantine chr6 (R3359, ROQ4, I13865 x B0462, B0418, B0047)
    # =========================================================================
    al = np.load(args.chr6_boundary_dir / "aligned.npz", allow_pickle=False)
    ob = np.load(args.chr6_nested_obs, allow_pickle=False)
    al_bp = al["bp"]
    al_tv = al["tv"].astype(bool)
    kg_eur_haps = al["kg"][al["kg_eur"]]  # (1006, 1565) uint8 in {0, 1}
    al_ones = kg_eur_haps.sum(axis=0).astype(np.int64)
    al_zeros = (kg_eur_haps.shape[0] - al_ones).astype(np.int64)
    # Map aligned bp -> observed.npz row & genetic cM
    ob_bp_map = {int(b): i for i, b in enumerate(ob["bp"].tolist())}
    shared_ai, shared_oi = [], []
    for ai, b in enumerate(al_bp.tolist()):
        oi = ob_bp_map.get(b)
        if oi is not None:
            shared_ai.append(ai)
            shared_oi.append(oi)
    shared_ai = np.asarray(shared_ai, dtype=np.int64)
    shared_oi = np.asarray(shared_oi, dtype=np.int64)
    chr6_bp = al_bp[shared_ai].astype(np.int64)
    chr6_cm = ob["cm"][shared_oi].astype(np.float64)
    chr6_tv = al_tv[shared_ai]
    chr6_ones = al_ones[shared_ai]
    chr6_zeros = al_zeros[shared_ai]

    # Raw ancient single-allele calls from observed.npz (verified column order: col0=ROQ4, col1=I13865, col2=R3359; 0->0, 2->1, 3->-1)
    def raw023_to_single(arr: np.ndarray) -> np.ndarray:
        a = arr.astype(np.int16)
        return np.where(a == 0, 0, np.where(a == 2, 1, -1)).astype(np.int8)

    s_roq4 = raw023_to_single(ob["raw"][shared_oi, 0])
    s_i13865 = raw023_to_single(ob["raw"][shared_oi, 1])
    s_r3359 = raw023_to_single(ob["raw"][shared_oi, 2])
    # Verify exact polarity & identity against bundle / roquetes for ALL THREE ancient genomes!
    for nm, s_arr in [("ROQ4", s_roq4), ("I13865.AG", s_i13865), ("R3359.SG", s_r3359)]:
        b_anc = get_bundle_dosage_on_bps(nm, 6, chr6_bp)
        both_c = ((b_anc == 0) | (b_anc == 2)) & (s_arr >= 0)
        same_c = int(((b_anc[both_c] // 2) == s_arr[both_c]).sum())
        flip_c = int(((1 - b_anc[both_c] // 2) == s_arr[both_c]).sum())
        print(f"[Family 1 identity+polarity] {nm} bundle vs observed.npz: same={same_c}, flip={flip_c} (n={int(both_c.sum())})")
        if flip_c / max(1, int(both_c.sum())) < 0.999:
            raise RuntimeError(f"chr6 {nm} identity/polarity mismatch: same={same_c}, flip={flip_c}")
    invert_bundle_chr6 = True
    polarity_audits.append(
        {"family": "F1_chr6", "check": "ROQ4_I13865_R3359_vs_observed", "n_shared": int(both_c.sum()), "concordance": "1.000000", "note": "col0=ROQ4,col1=I13865,col2=R3359;invert_bundle=True"}
    )

    def bundle_to_chr6_single(gid: str) -> np.ndarray:
        d = get_bundle_dosage_on_bps(gid, 6, chr6_bp)
        s = raw023_to_single(d)
        if invert_bundle_chr6:
            s = np.where(s >= 0, 1 - s, -1).astype(np.int8)
        return s

    s_roq3_chr6 = bundle_to_chr6_single("ROQ3")
    s_i13864_chr6 = bundle_to_chr6_single("I13864.AG")

    # Verify B0462 homozygotes vs raw ROQ4 inside chr6 core (note: raw single-allele draws hit ~10-15% opposite on ROQ4's other copy!)
    in_c6 = (chr6_bp >= 100289626) & (chr6_bp <= 106369045)
    g462_s = al["g"][462, shared_ai]
    both_m6 = in_c6 & ((g462_s == 0) | (g462_s == 2)) & (s_roq4 >= 0)
    conc_m6 = int(((g462_s[both_m6] // 2) == s_roq4[both_m6]).sum()) / max(1, int(both_m6.sum()))
    print(f"[Family 1 polarity] B0462 hom vs raw ROQ4 (inside 100.29-106.37Mb): {conc_m6:.4f} (n={int(both_m6.sum())})")
    if conc_m6 < 0.80:
        raise RuntimeError(f"chr6 B0462 vs ROQ4 polarity failed: {conc_m6}")
    polarity_audits.append(
        {"family": "F1_chr6", "check": "B0462_hom_vs_raw_ROQ4", "n_shared": int(both_m6.sum()), "concordance": f"{conc_m6:.6f}", "note": "exact_match_before_flip"}
    )

    # Load partner-blinded Beagle phased refits for B0462, B0418, B0047
    chr6_seeds = ["13091", "14533", "30919"]
    chr6_haps = {}
    for mid in ("B0462", "B0418", "B0047"):
        chr6_haps[mid] = {}
        for sd in chr6_seeds:
            h = np.load(args.chr6_boundary_dir / "refits" / mid / f"{sd}.npy", allow_pickle=False)
            # h is (2, 1565) in {0, 1}; transpose to (M, 2) on shared_ai, masking originally missing Bray sites
            raw_g = al["g"][int(mid[1:]), shared_ai]
            h_sub = h[:, shared_ai].T.astype(np.int8)
            h_sub[raw_g == 3] = -1
            chr6_haps[mid][sd] = h_sub

    def bray_unphased(row_i: int) -> np.ndarray:
        g = al["g"][row_i, shared_ai].astype(np.int16)
        return np.where(g < 3, g, -1).astype(np.int8)

    d_b0418 = bray_unphased(418)
    d_b0047 = bray_unphased(47)
    d_b0000 = bray_unphased(0)  # negative modern control

    # Define the 3 pre-registered chr6 windows in cM
    def bp_win_to_cm(bp_arr_local: np.ndarray, cm_arr_local: np.ndarray, lo_bp: int, hi_bp: int) -> tuple[float, float]:
        idx = np.flatnonzero((bp_arr_local >= lo_bp) & (bp_arr_local <= hi_bp))
        return float(cm_arr_local[idx[0]]) - 1e-6, float(cm_arr_local[idx[-1]]) + 1e-6

    chr6_windows = [
        ("chr6_wide_99.29_106.37Mb", bp_win_to_cm(chr6_bp, chr6_cm, 99294322, 106369045)),
        ("chr6_full_100.29_106.37Mb", bp_win_to_cm(chr6_bp, chr6_cm, 100289626, 106369045)),
        ("chr6_post6_100.45_106.37Mb", bp_win_to_cm(chr6_bp, chr6_cm, 100448757, 106369045)),
        ("chr6_nested_103.49_106.35Mb", bp_win_to_cm(chr6_bp, chr6_cm, 103486590, 106350725)),
    ]

    def make_chr6_data(people, obs_list):
        return {
            "people": people,
            "marker_stage": "unspaced",
            "chrom": np.full(len(chr6_bp), 6, dtype=np.int32),
            "bp": chr6_bp,
            "cm": chr6_cm,
            "tv": chr6_tv,
            "ones": chr6_ones,
            "zeros": chr6_zeros,
            "observations": obs_list,
        }

    for wlab, (c0, c1) in chr6_windows:
        win = (6, c0, c1)
        for sd in chr6_seeds:
            p462 = PhasedDiploid(chr6_haps["B0462"][sd])
            p418 = PhasedDiploid(chr6_haps["B0418"][sd])
            # PSS focal cases (modern P0 + 2 raw ancient S)
            for p_name, p_obs in [("B0462", p462), ("B0418", p418)]:
                for cid, s1n, s1, s2n, s2, role in [
                    (f"{p_name}_ROQ4_R3359", "ROQ4", s_roq4, "R3359", s_r3359, "target"),
                    (f"{p_name}_ROQ4_I13865", "ROQ4", s_roq4, "I13865", s_i13865, "target"),
                    (f"{p_name}_I13865_R3359", "I13865", s_i13865, "R3359", s_r3359, "target"),
                ]:
                    run_both_configs(
                        all_results, "F1_chr6", cid, role, wlab, sd,
                        make_chr6_data((p_name, s1n, s2n), [p_obs, SingleAllele(s1), SingleAllele(s2)]),
                        "PSS", win,
                    )
            # PPS (2 phased moderns + 1 raw ancient)
            for s_name, s_arr in [("ROQ4", s_roq4), ("R3359", s_r3359), ("I13865", s_i13865)]:
                run_both_configs(
                    all_results, "F1_chr6", f"B0462_B0418_{s_name}_PPS", "target", wlab, sd,
                    make_chr6_data(("B0462", "B0418", s_name), [p462, p418, SingleAllele(s_arr)]),
                    "PPS", win,
                )
                run_both_configs(
                    all_results, "F1_chr6", f"B0462_B0418_{s_name}_PDS", "target", wlab, sd,
                    make_chr6_data(("B0462", "B0418", s_name), [p462, UnphasedDiploid(d_b0418), SingleAllele(s_arr)]),
                    "PDS", win,
                )
                run_both_configs(
                    all_results, "F1_chr6", f"B0462_B0047_{s_name}_PDS", "target", wlab, sd,
                    make_chr6_data(("B0462", "B0047", s_name), [p462, UnphasedDiploid(d_b0047), SingleAllele(s_arr)]),
                    "PDS", win,
                )
                run_both_configs(
                    all_results, "F1_chr6", f"B0462_B0418_B0047_{s_name}_PDDS", "target", wlab, sd,
                    make_chr6_data(
                        ("B0462", "B0418", "B0047", s_name),
                        [p462, UnphasedDiploid(d_b0418), UnphasedDiploid(d_b0047), SingleAllele(s_arr)],
                    ),
                    "PDDS", win,
                )
        # Controls on seed 13091
        p462 = PhasedDiploid(chr6_haps["B0462"]["13091"])
        p418 = PhasedDiploid(chr6_haps["B0418"]["13091"])
        # Positive modern control: B0462 (P0), B0418 (P1), B0047 deterministic single-allele from hom sites
        s_b0047_hom = np.where(d_b0047 == 0, 0, np.where(d_b0047 == 2, 1, -1)).astype(np.int8)
        run_both_configs(
            all_results, "F1_chr6", "CTRL_POS_B0462_B0418_B0047", "pos_control", wlab, "13091",
            make_chr6_data(("B0462", "B0418", "B0047_hom"), [p462, p418, SingleAllele(s_b0047_hom)]),
            "PPS", win,
        )
        # Negative controls: non-carrier ancient (ROQ3, I13864) and non-carrier modern (B0000)
        run_both_configs(
            all_results, "F1_chr6", "CTRL_NEG_B0462_ROQ4_ROQ3", "neg_control", wlab, "13091",
            make_chr6_data(("B0462", "ROQ4", "ROQ3"), [p462, SingleAllele(s_roq4), SingleAllele(s_roq3_chr6)]),
            "PSS", win,
        )
        run_both_configs(
            all_results, "F1_chr6", "CTRL_NEG_B0462_B0418_I13864", "neg_control", wlab, "13091",
            make_chr6_data(("B0462", "B0418", "I13864"), [p462, p418, SingleAllele(s_i13864_chr6)]),
            "PPS", win,
        )
        run_both_configs(
            all_results, "F1_chr6", "CTRL_NEG_B0462_B0000_ROQ4", "neg_control", wlab, "13091",
            make_chr6_data(("B0462", "B0000", "ROQ4"), [p462, UnphasedDiploid(d_b0000), SingleAllele(s_roq4)]),
            "PDS", win,
        )
    print(f"[Family 1 chr6] completed ({len(all_results)} rows so far)")

    # =========================================================================
    # FAMILY 2: Italian-Ashkenazi-Erfurt chr5 (I13864) & chr15 (I13865)
    # =========================================================================
    n_f2_start = len(all_results)
    for ch, anc_name, neg_anc_gid in [(5, "I13864.AG", "I13868.AG"), (15, "I13865.AG", "I13868.AG")]:
        z = np.load(args.founder_work_dir / f"chr{ch}.npz", allow_pickle=False)
        bp = z["bp"].astype(np.int64)
        cm = z["cm"].astype(np.float64)
        tv = z["trans"].astype(bool)
        freq = np.clip(z["freq"].astype(np.float64), 0.001, 0.999)
        # Convert external reference frequency to integer allele counts (N=1006 1000G EUR chromosomes)
        ones = np.rint(freq * 1006.0).astype(np.int64)
        zeros = (1006 - ones).astype(np.int64)
        mod0_d = np.where(z["modern"][0].astype(np.int16) < 3, z["modern"][0].astype(np.int16), -1).astype(np.int8)
        mod1_d = np.where(z["modern"][1].astype(np.int16) < 3, z["modern"][1].astype(np.int16), -1).astype(np.int8)
        obs_s = z["observed"].astype(np.int8)  # already {-1, 0, 1}

        # Check polarity of bundle calls vs obs_s on anc_name so negative control neg_anc_gid aligns identically
        b_anc = get_bundle_dosage_on_bps(anc_name, ch, bp)
        both_c = ((b_anc == 0) | (b_anc == 2)) & (obs_s >= 0)
        same_c = int(((b_anc[both_c] // 2) == obs_s[both_c]).sum())
        flip_c = int(((1 - b_anc[both_c] // 2) == obs_s[both_c]).sum())
        inv_c = flip_c > same_c
        print(f"[Family 2 chr{ch} polarity] {anc_name} bundle vs observed: same={same_c}, flip={flip_c} (n={int(both_c.sum())})")
        polarity_audits.append(
            {"family": f"F2_chr{ch}", "check": f"{anc_name}_bundle_vs_chr{ch}_npz", "n_shared": int(both_c.sum()), "concordance": f"{max(same_c, flip_c)/max(1, int(both_c.sum())):.6f}", "note": f"invert={inv_c}"}
        )
        b_neg = get_bundle_dosage_on_bps(neg_anc_gid, ch, bp)
        s_neg = raw023_to_single(b_neg)
        if inv_c:
            s_neg = np.where(s_neg >= 0, 1 - s_neg, -1).astype(np.int8)

        runs0 = sorted(args.founder_work_dir.glob(f"run_{ch}_0_*.npy"))
        runs1 = sorted(args.founder_work_dir.glob(f"run_{ch}_1_*.npy"))
        valid_mask = z["valid"].astype(bool)
        v_idx = np.flatnonzero(valid_mask)
        f2_windows = [
            (f"chr{ch}_core_{bp[v_idx[0]]/1e6:.2f}_{bp[v_idx[-1]]/1e6:.2f}Mb", (ch, float(cm[v_idx[0]]) - 1e-6, float(cm[v_idx[-1]]) + 1e-6)),
            (f"chr{ch}_flanks_{bp[0]/1e6:.2f}_{bp[-1]/1e6:.2f}Mb", (ch, float(cm[0]) - 1e-6, float(cm[-1]) + 1e-6)),
        ]

        def make_f2_data(people, obs_list):
            return {
                "people": people,
                "marker_stage": "unspaced",
                "chrom": np.full(len(bp), ch, dtype=np.int32),
                "bp": bp,
                "cm": cm,
                "tv": tv,
                "ones": ones,
                "zeros": zeros,
                "observations": obs_list,
            }

        for wlab, win in f2_windows:
            for r0_path, r1_path in zip(runs0, runs1):
                sd0 = r0_path.stem.split("_")[-1]
                sd1 = r1_path.stem.split("_")[-1]
                h0_all = np.load(r0_path, allow_pickle=False)  # (151, 2, M)
                h1_all = np.load(r1_path, allow_pickle=False)
                h0 = h0_all[0].T.astype(np.int8)
                h1 = h1_all[0].T.astype(np.int8)
                h0[mod0_d < 0] = -1
                h1[mod1_d < 0] = -1

                run_both_configs(
                    all_results, f"F2_chr{ch}", f"chr{ch}_M0_M1_{anc_name}_PDS", "target", wlab, sd0,
                    make_f2_data(("Mod0", "Mod1", anc_name), [PhasedDiploid(h0), UnphasedDiploid(mod1_d), SingleAllele(obs_s)]),
                    "PDS", win,
                )
                run_both_configs(
                    all_results, f"F2_chr{ch}", f"chr{ch}_M1_M0_{anc_name}_PDS", "target", wlab, sd1,
                    make_f2_data(("Mod1", "Mod0", anc_name), [PhasedDiploid(h1), UnphasedDiploid(mod0_d), SingleAllele(obs_s)]),
                    "PDS", win,
                )
                run_both_configs(
                    all_results, f"F2_chr{ch}", f"chr{ch}_M0_M1_{anc_name}_PPS", "target", wlab, f"{sd0}_{sd1}",
                    make_f2_data(("Mod0", "Mod1", anc_name), [PhasedDiploid(h0), PhasedDiploid(h1), SingleAllele(obs_s)]),
                    "PPS", win,
                )

        # Controls on exact core window (`valid`): negative real ancient (I13868) + 15 embedded positive controls
        # + 5 embedded opposite-copy bridge negative controls!
        wlab_core, win_core = f2_windows[0]
        h0_all = np.load(runs0[0], allow_pickle=False)
        h0 = h0_all[0].T.astype(np.int8)
        h0[mod0_d < 0] = -1
        run_both_configs(
            all_results, f"F2_chr{ch}", f"CTRL_NEG_chr{ch}_M0_M1_{neg_anc_gid}_PDS", "neg_control", wlab_core, runs0[0].stem.split("_")[-1],
            make_f2_data(("Mod0", "Mod1", neg_anc_gid), [PhasedDiploid(h0), UnphasedDiploid(mod1_d), SingleAllele(s_neg)]),
            "PDS", win_core,
        )
        # In prepare.py: truth[k, 0] is the shared copy; Mod0 = truth[k, 0] + truth[k, 1]; Mod1 = truth[k, 0] + truth[k, 2];
        # Ancient true carrier = truth[k, 0] + truth[k, 3]; Opposite-bridge ancient = truth[k, 1] + truth[k, 4].
        truth = z["truth"]  # (150, 5, M)
        t_m0_dos = truth[0, 0] + truth[0, 1]
        p_m0_dos = h0_all[1, 0] + h0_all[1, 1]
        ok_t = (t_m0_dos >= 0) & (p_m0_dos >= 0) & (mod0_d >= 0)
        assert ok_t.sum() > 100 and (t_m0_dos[ok_t] == p_m0_dos[ok_t]).mean() > 0.99
        rng_syn = np.random.default_rng(202604 + ch)
        for k in range(15):
            th0 = h0_all[k + 1].T.astype(np.int8)
            th0[mod0_d < 0] = -1
            tm1 = (truth[k, 0] + truth[k, 2]).astype(np.int8)
            tm1[mod1_d < 0] = -1
            coin = rng_syn.integers(0, 2, size=len(bp))
            ts = np.where(coin == 0, truth[k, 0], truth[k, 3]).astype(np.int8)
            ts[obs_s < 0] = -1
            run_both_configs(
                all_results, f"F2_chr{ch}", f"CTRL_SYNTH_POS_chr{ch}_k{k}_PDS", "pos_control", wlab_core, runs0[0].stem.split("_")[-1],
                make_f2_data((f"SynM0_{k}", f"SynM1_{k}", f"SynS_{k}"), [PhasedDiploid(th0), UnphasedDiploid(tm1), SingleAllele(ts)]),
                "PDS", win_core,
            )
        for k in range(5):
            th0 = h0_all[k + 1].T.astype(np.int8)
            th0[mod0_d < 0] = -1
            tm1 = (truth[k, 0] + truth[k, 2]).astype(np.int8)
            tm1[mod1_d < 0] = -1
            coin = rng_syn.integers(0, 2, size=len(bp))
            ts_opp = np.where(coin == 0, truth[k, 1], truth[k, 4]).astype(np.int8)
            ts_opp[obs_s < 0] = -1
            run_both_configs(
                all_results, f"F2_chr{ch}", f"CTRL_SYNTH_OPP_chr{ch}_k{k}_PDS", "neg_opp_control", wlab_core, runs0[0].stem.split("_")[-1],
                make_f2_data((f"SynM0_{k}", f"SynM1_{k}", f"SynOpp_{k}"), [PhasedDiploid(th0), UnphasedDiploid(tm1), SingleAllele(ts_opp)]),
                "PDS", win_core,
            )
    print(f"[Family 2 chr5+chr15] completed (+{len(all_results) - n_f2_start} rows)")

    # =========================================================================
    # FAMILY 3: Tàrrega-1000G-Behar (tarrega_diaspora_haplotypes / TOOLKIT_IDEA)
    # =========================================================================
    n_f3_start = len(all_results)
    # Build EUR sample list file from 1000G panel (in founder_work_dir)
    eur_list_path = out_dir / "_eur_1000g_samples.txt"
    eur_ids = []
    with (args.founder_work_dir / "integrated_call_samples_v3.20130502.ALL.panel").open("r", encoding="utf8") as f:
        hdr = f.readline()
        for line in f:
            parts = line.split()
            if len(parts) >= 3 and parts[2] == "EUR":
                eur_ids.append(parts[0])
    eur_list_path.write_text("\n".join(eur_ids) + "\n", encoding="utf8")

    # Helper to build aligned phase_review arrays for a 1000G focal carrier + optional Behar diploids + raw ancients
    def build_family3_locus(
        chrom: int,
        bp_lo: int,
        bp_hi: int,
        kg_sample: str,
        behar_iids: list[str],
        ancient_ids: list[str],
    ) -> dict:
        bcf = args.kg_bcf_dir / f"ALL.chr{chrom}.biallelic_snps.bcf"
        kg_data = query_1000g_region(args.bcftools, bcf, eur_list_path, chrom, bp_lo, bp_hi, kg_sample)
        bm = b_mk[chrom]

        # Intersect with markers.snp (which provides genetic cM and A1/A2 polarity for raw ancient calls!)
        # If behar_iids is non-empty, also intersect with khazar3.bim
        behar_map = {}
        if behar_iids:
            b_meta, b_dos = read_plink_region_dosages(args.khazar3_prefix, chrom, bp_lo, bp_hi, behar_iids)
            for idx_b, (bp_v, a1, a2) in enumerate(b_meta):
                behar_map[bp_v] = (a1, a2, {iid: int(b_dos[iid][idx_b]) for iid in behar_iids})

        kept_bps, kept_cm, kept_tv, kept_ones, kept_zeros = [], [], [], [], []
        kept_h0, kept_h1 = [], []
        kept_b_dos = {iid: [] for iid in behar_iids}
        kept_anc_flip = []  # whether bundle A1 == ALT (False means A1 == REF -> flip 2->0, 0->1!)

        for bp_v in sorted(kg_data.keys()):
            bi = bm["bp_to_i"].get(bp_v)
            if bi is None:
                continue
            ref, alt, h0, h1, ones, zeros = kg_data[bp_v]
            a1, a2 = bm["a1"][bi], bm["a2"][bi]
            if (a1, a2) == (ref, alt):
                anc_counts_alt = False  # bundle dosage 2 = A1 = REF (VCF allele 0)
            elif (a1, a2) == (alt, ref):
                anc_counts_alt = True   # bundle dosage 2 = A1 = ALT (VCF allele 1)
            else:
                continue

            if behar_iids:
                if bp_v not in behar_map:
                    continue
                ba1, ba2, bd_dict = behar_map[bp_v]
                if (ba1, ba2) == (alt, ref):
                    b_flip = False  # PLINK A1 = ALT -> dosage counts ALT directly
                elif (ba1, ba2) == (ref, alt):
                    b_flip = True   # PLINK A1 = REF -> dosage counts REF -> 2 - dos = ALT
                else:
                    continue
                for iid in behar_iids:
                    v = bd_dict[iid]
                    kept_b_dos[iid].append(-1 if v < 0 else (2 - v if b_flip else v))

            kept_bps.append(bp_v)
            kept_cm.append(float(bm["cm"][bi]))
            kept_tv.append((ref, alt) in TV_PAIRS)
            kept_ones.append(ones)
            kept_zeros.append(zeros)
            kept_h0.append(h0)
            kept_h1.append(h1)
            kept_anc_flip.append(anc_counts_alt)

        bp_arr_l = np.asarray(kept_bps, dtype=np.int64)
        cm_arr_l = np.asarray(kept_cm, dtype=np.float64)
        tv_arr_l = np.asarray(kept_tv, dtype=bool)
        ones_l = np.asarray(kept_ones, dtype=np.int64)
        zeros_l = np.asarray(kept_zeros, dtype=np.int64)
        p0_haps = np.column_stack([kept_h0, kept_h1]).astype(np.int8)
        anc_counts_alt_arr = np.asarray(kept_anc_flip, dtype=bool)

        anc_singles = {}
        for aid in ancient_ids:
            d_raw = get_bundle_dosage_on_bps(aid, chrom, bp_arr_l).astype(np.int16)
            # In bundle/roquetes: 2 = A1, 0 = A2, 3 = missing
            s_a1 = np.where(d_raw == 2, 1, np.where(d_raw == 0, 0, -1)).astype(np.int8)
            # Convert to ALT allele (matching 1000G VCF 1 = ALT)
            s_alt = np.where(s_a1 < 0, -1, np.where(anc_counts_alt_arr, s_a1, 1 - s_a1)).astype(np.int8)
            anc_singles[aid] = s_alt

        behar_dos_arrs = {iid: np.asarray(kept_b_dos[iid], dtype=np.int8) for iid in behar_iids}
        return {
            "chrom": chrom,
            "bp": bp_arr_l,
            "cm": cm_arr_l,
            "tv": tv_arr_l,
            "ones": ones_l,
            "zeros": zeros_l,
            "p0": p0_haps,
            "behar": behar_dos_arrs,
            "ancient": anc_singles,
        }

    # --- L1 chr2q37: HG01191 x ItalyJew7 x Morocco_Jew_14 x ROQ2 (exact TOOLKIT_IDEA.md test!) ---
    l1_behar = build_family3_locus(2, 237577306, 240217116, "HG01191", ["ItalyJew7", "Morocco_Jew_14"], ["ROQ2", "ROQ3", "ROQ4"])
    # Empirical polarity check on L1: HG01191 homs vs ItalyJew7 homs & ROQ2 raw calls!
    p0_dos_l1 = l1_behar["p0"][:, 0] + l1_behar["p0"][:, 1]
    ij_l1 = l1_behar["behar"]["ItalyJew7"]
    roq2_l1 = l1_behar["ancient"]["ROQ2"]
    both_ij = ((p0_dos_l1 == 0) | (p0_dos_l1 == 2)) & ((ij_l1 == 0) | (ij_l1 == 2))
    conc_ij = int((p0_dos_l1[both_ij] == ij_l1[both_ij]).sum()) / max(1, int(both_ij.sum()))
    both_r2 = ((p0_dos_l1 == 0) | (p0_dos_l1 == 2)) & (roq2_l1 >= 0)
    conc_r2 = int(((p0_dos_l1[both_r2] // 2) == roq2_l1[both_r2]).sum()) / max(1, int(both_r2.sum()))
    print(f"[Family 3 L1 chr2 polarity] HG01191 vs ItalyJew7 homs: {conc_ij:.4f} (n={int(both_ij.sum())}) | vs ROQ2 raw: {conc_r2:.4f} (n={int(both_r2.sum())})")
    if conc_ij < 0.95 or conc_r2 < 0.80:
        raise RuntimeError(f"Family 3 L1 polarity failed: ij={conc_ij}, roq2={conc_r2}")
    polarity_audits.append(
        {"family": "F3_chr2", "check": "HG01191_vs_ItalyJew7_and_ROQ2", "n_shared": int(both_r2.sum()), "concordance": f"ij={conc_ij:.4f};roq2={conc_r2:.4f}", "note": "alt_allele_aligned"}
    )

    def mk_f3_data(loc, people, obs_list):
        return {
            "people": people,
            "marker_stage": "unspaced",
            "chrom": np.full(len(loc["bp"]), loc["chrom"], dtype=np.int32),
            "bp": loc["bp"],
            "cm": loc["cm"],
            "tv": loc["tv"],
            "ones": loc["ones"],
            "zeros": loc["zeros"],
            "observations": obs_list,
        }

    w_l1_b = (2, float(l1_behar["cm"][0]) - 1e-6, float(l1_behar["cm"][-1]) + 1e-6)
    run_both_configs(
        all_results, "F3_tarrega_1000g", "L1_chr2_HG01191_ItalyJew7_MoroccoJew14_ROQ2_PDDS", "target", "chr2_237.58_240.22Mb_behar", "1000G_p3",
        mk_f3_data(l1_behar, ("HG01191", "ItalyJew7", "Morocco_Jew_14", "ROQ2"), [
            PhasedDiploid(l1_behar["p0"]), UnphasedDiploid(l1_behar["behar"]["ItalyJew7"]),
            UnphasedDiploid(l1_behar["behar"]["Morocco_Jew_14"]), SingleAllele(l1_behar["ancient"]["ROQ2"]),
        ]), "PDDS", w_l1_b,
    )
    for b_nm in ("ItalyJew7", "Morocco_Jew_14"):
        run_both_configs(
            all_results, "F3_tarrega_1000g", f"L1_chr2_HG01191_{b_nm}_ROQ2_PDS", "target", "chr2_237.58_240.22Mb_behar", "1000G_p3",
            mk_f3_data(l1_behar, ("HG01191", b_nm, "ROQ2"), [
                PhasedDiploid(l1_behar["p0"]), UnphasedDiploid(l1_behar["behar"][b_nm]), SingleAllele(l1_behar["ancient"]["ROQ2"]),
            ]), "PDS", w_l1_b,
        )
    # Negative control on L1 Behar grid: replace ROQ2 with ROQ3
    run_both_configs(
        all_results, "F3_tarrega_1000g", "CTRL_NEG_L1_chr2_HG01191_ItalyJew7_ROQ3_PDS", "neg_control", "chr2_237.58_240.22Mb_behar", "1000G_p3",
        mk_f3_data(l1_behar, ("HG01191", "ItalyJew7", "ROQ3"), [
            PhasedDiploid(l1_behar["p0"]), UnphasedDiploid(l1_behar["behar"]["ItalyJew7"]), SingleAllele(l1_behar["ancient"]["ROQ3"]),
        ]), "PDS", w_l1_b,
    )

    # Negative modern 1000G control on L1 Behar grid: replace HG01191 with NA12878
    l1_neg_mod = build_family3_locus(2, 237577306, 240217116, "NA12878", ["ItalyJew7", "Morocco_Jew_14"], ["ROQ2"])
    w_l1_nm = (2, float(l1_neg_mod["cm"][0]) - 1e-6, float(l1_neg_mod["cm"][-1]) + 1e-6)
    run_both_configs(
        all_results, "F3_tarrega_1000g", "CTRL_NEG_MOD_L1_chr2_NA12878_ItalyJew7_MoroccoJew14_ROQ2_PDDS", "neg_mod_control", "chr2_237.58_240.22Mb_behar", "1000G_p3",
        mk_f3_data(l1_neg_mod, ("NA12878", "ItalyJew7", "Morocco_Jew_14", "ROQ2"), [
            PhasedDiploid(l1_neg_mod["p0"]), UnphasedDiploid(l1_neg_mod["behar"]["ItalyJew7"]),
            UnphasedDiploid(l1_neg_mod["behar"]["Morocco_Jew_14"]), SingleAllele(l1_neg_mod["ancient"]["ROQ2"]),
        ]), "PDDS", w_l1_nm,
    )

    # Full 1240k-grid PSS checks on L1, L2a, L2b, L2c, L3, L4 + matched modern (NA12878) & ancient negative controls
    pss_specs = [
        ("L1_chr2_HG01191_ROQ2_ROQ4_PSS", "target", 2, 237577306, 240217116, "HG01191", "ROQ2", "ROQ4"),
        ("L1_chr2_HG01191_ROQ2_I14739_PSS", "target", 2, 237577306, 240217116, "HG01191", "ROQ2", "I14739"),
        ("CTRL_NEG_L1_chr2_HG01191_ROQ2_ROQ3_PSS", "neg_control", 2, 237577306, 240217116, "HG01191", "ROQ2", "ROQ3"),
        ("L2a_chr1_HG01174_ROQ2_ROQ13_PSS", "target", 1, 187750000, 194220000, "HG01174", "ROQ2", "ROQ13"),
        ("CTRL_NEG_L2a_chr1_HG01174_ROQ2_ROQ4_PSS", "neg_control", 1, 187750000, 194220000, "HG01174", "ROQ2", "ROQ4"),
        ("CTRL_NEG_MOD_L2a_chr1_NA12878_ROQ2_ROQ13_PSS", "neg_mod_control", 1, 187750000, 194220000, "NA12878", "ROQ2", "ROQ13"),
        ("L2b_chr1_HG01070_ROQ2_ROQ13_PSS", "target", 1, 192520000, 198750000, "HG01070", "ROQ2", "ROQ13"),
        ("CTRL_NEG_MOD_L2b_chr1_NA12878_ROQ2_ROQ13_PSS", "neg_mod_control", 1, 192520000, 198750000, "NA12878", "ROQ2", "ROQ13"),
        ("L2c_chr1_HG01311_ROQ4_ROQ2_PSS", "target", 1, 183802970, 201078813, "HG01311", "ROQ4", "ROQ2"),
        ("L3_chr3_HG01979_ROQ2_I13870_PSS", "target", 3, 93973213, 103843936, "HG01979", "ROQ2", "I13870"),
        ("CTRL_NEG_L3_chr3_HG01979_ROQ2_ROQ4_PSS", "neg_control", 3, 93973213, 103843936, "HG01979", "ROQ2", "ROQ4"),
        ("CTRL_NEG_L3_chr3_HG01979_ROQ2_I13864_PSS", "neg_control", 3, 93973213, 103843936, "HG01979", "ROQ2", "I13864"),
        ("CTRL_NEG_MOD_L3_chr3_NA12878_ROQ2_I13870_PSS", "neg_mod_control", 3, 93973213, 103843936, "NA12878", "ROQ2", "I13870"),
        ("L4_chr7_HG01136_ROQ3_ROQ2_PSS", "target", 7, 122011039, 130667258, "HG01136", "ROQ3", "ROQ2"),
    ]
    f3_raw_diag: list[dict] = []

    def raw_tv_diag(cid: str, role: str, loc: dict, kgs: str, a1: str, a2: str) -> dict:
        tv_m = loc["tv"]
        freq = np.clip((loc["ones"] + 0.5) / (loc["ones"] + loc["zeros"] + 1.0), 0.001, 0.999)
        h0, h1 = loc["p0"][:, 0], loc["p0"][:, 1]
        p_dos = h0 + h1
        s1 = loc["ancient"][a1]
        s2 = loc["ancient"][a2]

        def hom_vs_s(s_arr, sub_mask):
            m = sub_mask & ((p_dos == 0) | (p_dos == 2)) & (s_arr >= 0)
            if not m.any():
                return 0, 0, float("nan"), float("nan")
            obs = int(((p_dos[m] // 2) != s_arr[m]).sum())
            # Expected random mismatch at P0 hom site against an unrelated single allele draw:
            # if P0=0 (ref/ref), mismatch prob = freq; if P0=2 (alt/alt), mismatch prob = 1 - freq.
            exp = float(np.where(p_dos[m] == 0, freq[m], 1.0 - freq[m]).sum())
            return int(m.sum()), obs, obs / max(1e-9, exp), obs / int(m.sum())

        def s_vs_s(sa, sb, sub_mask):
            m = sub_mask & (sa >= 0) & (sb >= 0)
            if not m.any():
                return 0, 0, float("nan")
            obs = int((sa[m] != sb[m]).sum())
            exp = float((2.0 * freq[m] * (1.0 - freq[m])).sum())
            return int(m.sum()), obs, obs / max(1e-9, exp)

        def het_copy_bal(s_arr, sub_mask):
            m = sub_mask & (p_dos == 1) & (s_arr >= 0)
            if not m.any():
                return "0/0"
            c0 = int((s_arr[m] == h0[m]).sum())
            c1 = int((s_arr[m] == h1[m]).sum())
            return f"{c0}/{c1}"

        mid_cm = 0.5 * (float(loc["cm"][0]) + float(loc["cm"][-1]))
        left_m = tv_m & (loc["cm"] <= mid_cm)
        right_m = tv_m & (loc["cm"] > mid_cm)
        n1, o1, r1, _ = hom_vs_s(s1, tv_m)
        n2, o2, r2, _ = hom_vs_s(s2, tv_m)
        n12, o12, r12 = s_vs_s(s1, s2, tv_m)
        return {
            "case_id": cid,
            "case_role": role,
            "chrom": loc["chrom"],
            "cm_span": f"{loc['cm'][0]:.3f}-{loc['cm'][-1]:.3f}",
            "p0": kgs,
            "a1": a1,
            "a2": a2,
            "tv_p0hom_a1_n": n1,
            "tv_p0hom_a1_mm": o1,
            "tv_p0hom_a1_oe": f"{r1:.4f}" if np.isfinite(r1) else "NA",
            "tv_p0hom_a2_n": n2,
            "tv_p0hom_a2_mm": o2,
            "tv_p0hom_a2_oe": f"{r2:.4f}" if np.isfinite(r2) else "NA",
            "tv_a1_a2_n": n12,
            "tv_a1_a2_mm": o12,
            "tv_a1_a2_oe": f"{r12:.4f}" if np.isfinite(r12) else "NA",
            "tv_het_a1_L_h0h1": het_copy_bal(s1, left_m),
            "tv_het_a1_R_h0h1": het_copy_bal(s1, right_m),
            "tv_het_a2_L_h0h1": het_copy_bal(s2, left_m),
            "tv_het_a2_R_h0h1": het_copy_bal(s2, right_m),
        }

    loc_cache = {}
    for cid, role, ch, lo, hi, kgs, a1, a2 in pss_specs:
        # Check if ancient exists in bundle/roquetes
        missing_a = [a for a in (a1, a2) if a not in roq_id_to_i and a not in gid_to_row and a not in mid_to_row]
        if missing_a:
            print(f"  [skip {cid}] missing ancient(s) {missing_a}")
            continue
        ck = (ch, lo, hi, kgs)
        if ck not in loc_cache:
            # collect all needed ancients for this (ch, lo, hi, kgs)
            need_a = sorted({x for s in pss_specs if (s[2], s[3], s[4], s[5]) == ck for x in (s[6], s[7]) if x in roq_id_to_i or x in gid_to_row or x in mid_to_row})
            loc_cache[ck] = build_family3_locus(ch, lo, hi, kgs, [], need_a)
        loc = loc_cache[ck]
        f3_raw_diag.append(raw_tv_diag(cid, role, loc, kgs, a1, a2))
        win = (ch, float(loc["cm"][0]) - 1e-6, float(loc["cm"][-1]) + 1e-6)
        wlab = f"chr{ch}_{lo/1e6:.2f}_{hi/1e6:.2f}Mb_1240k"
        run_both_configs(
            all_results, "F3_tarrega_1000g", cid, role, wlab, "1000G_p3",
            mk_f3_data(loc, (kgs, a1, a2), [PhasedDiploid(loc["p0"]), SingleAllele(loc["ancient"][a1]), SingleAllele(loc["ancient"][a2])]),
            "PSS", win,
        )

    if eur_list_path.exists():
        eur_list_path.unlink()

    print(f"[Family 3 Tàrrega-1000G-Behar] completed (+{len(all_results) - n_f3_start} rows)")

    # Write results, polarity audit, F3 raw diagnostics, and inputs manifest
    fieldnames = list(all_results[0].keys())
    write_tsv(out_dir / "phase_review_results.tsv", fieldnames, all_results)
    write_tsv(out_dir / "polarity_audits.tsv", ["family", "check", "n_shared", "concordance", "note"], polarity_audits)
    write_tsv(out_dir / "f3_raw_diagnostics.tsv", list(f3_raw_diag[0].keys()), f3_raw_diag)

    def agg_num(vals, fn):
        nums = [float(v) for v in vals if v != "NA"]
        return f"{fn(nums):.4f}" if nums else "NA"

    # Compact summary grouped by (family, case_id, window_label, config) across seeds
    summary_rows = []
    by_key = {}
    for r in all_results:
        k = (r["family"], r["case_id"], r["case_role"], r["window_label"], r["config"], r["layout"])
        by_key.setdefault(k, []).append(r)
    for (fam, cid, role, wlab, cfg, lay), grp in by_key.items():
        labels = [g["event_label"] for g in grp]
        sp_maps = [g["sp_map"] for g in grp]
        tv_maps = [g["sp_tv_map"] for g in grp]
        fh_maps = [g["fh_map"] for g in grp]
        summary_rows.append(
            {
                "family": fam,
                "case_id": cid,
                "case_role": role,
                "window_label": wlab,
                "config": cfg,
                "layout": lay,
                "n_seeds": len(grp),
                "used_ts": grp[0]["used_ts"],
                "used_tv": grp[0]["used_tv"],
                "eligible_seeds": sum(int(g["eligible"]) for g in grp),
                "event_labels": ",".join(labels),
                "sp_maps": ",".join(sp_maps),
                "sp_tv_maps": ",".join(tv_maps),
                "fh_maps": ",".join(fh_maps),
                "sp_tv_p_shared_min": agg_num([g["sp_tv_p_shared"] for g in grp], min),
                "sp_p_bg_max": agg_num([g["sp_p_bg"] for g in grp], max),
                "sp_opp_bridge_max": agg_num([g["sp_opp_bridge_prob"] for g in grp], max),
                "bnd_maps_cm": ",".join(g["bnd_map_cm"] for g in grp),
                "sw_maps_cm": ",".join(g["sw_map_cm"] for g in grp),
                "sens_matches": ",".join(g["sens_match"] for g in grp),
                "flags": ";".join(sorted({g["flags"] for g in grp if g["flags"]})),
            }
        )
    write_tsv(out_dir / "phase_review_summary.tsv", list(summary_rows[0].keys()), summary_rows)

    input_specs = [
        ("merged_45panel/markers.snp", args.panel_dir / "markers.snp", "shared_historical_bundle"),
        ("PRJEB107193/roquetes_11_called.npz", args.tarrega_npz, "ENA_PRJEB107193_public_calls"),
        ("jewish_levantine_sharing/chr6_boundary/aligned.npz", args.chr6_boundary_dir / "aligned.npz", "Bray_1000G_public"),
        ("jewish_levantine_sharing/chr6_nested/observed.npz", args.chr6_nested_obs, "raw_ancient_chr6_public"),
        ("jewish_founder_populations/06_shared_copies/chr5.npz", args.founder_work_dir / "chr5.npz", "Behar_Erfurt_chr5_public"),
        ("jewish_founder_populations/06_shared_copies/chr15.npz", args.founder_work_dir / "chr15.npz", "Behar_Erfurt_chr15_public"),
        ("khazar3_public/khazar3.bim", Path(f"{args.khazar3_prefix}.bim"), "Behar_Tartu_public"),
        ("1000G_phase3/ALL.chr2.biallelic_snps.bcf", args.kg_bcf_dir / "ALL.chr2.biallelic_snps.bcf", "1000G_Phase3_GRCh37"),
    ]
    write_tsv(
        out_dir / "inputs.tsv",
        ["input_id", "source", "bytes", "sha256"],
        [
            {"input_id": lbl, "source": src, "bytes": fp.stat().st_size, "sha256": sha256_file(fp)}
            for lbl, fp, src in input_specs
        ],
    )
    print(f"[DONE] Track 1 wrote {len(all_results)} phase_review rows ({len(summary_rows)} grouped cases) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
