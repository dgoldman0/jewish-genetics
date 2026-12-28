#!/usr/bin/env python3
"""
Study 12 (medieval_jewish_diaspora/12_maghrebi_african_corridors) — Module 2:
Raw-transversion multi-copy decomposition (`genetic_kinship.reconstruction.haplotype.fit_multicopy_cluster`)
and modern-focal local phase & copy continuity review (`genetic_kinship.phase_review` 0.2.6)
across Study 10 Afro-Mediterranean loci (P04, P08, P07, P14, P02, chr3p21.31, P17)
and Module 1 newly discovered cross-cemetery Maghrebi/African loci (chr16p11, chr4:150.75Mb, chr13:98Mb).

Keeps ancient genomes strictly as raw unimputed single-allele calls (zero ancient imputation).
Strictly public datasets only; all paths passed via CLI flags.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import math
import os
from pathlib import Path
import subprocess
import time
from typing import Any

import numpy as np

import genetic_kinship
from genetic_kinship.phase_review import (
    PhaseReviewConfig,
    PhasedDiploid,
    SingleAllele,
    UnphasedDiploid,
    review_phase,
    study40_replay_config,
)
from genetic_kinship.reconstruction.haplotype import fit_multicopy_cluster
from pattern_atlas.adapters.discovery import unpack_dosage
from pattern_atlas.store import AtlasStore

TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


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


def fmt(v: float | None, nd: int = 4) -> str:
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "NA"
    return f"{v:.{nd}f}"


def make_core_blocks(cm_arr: np.ndarray, step_cm: float = 0.5) -> tuple[np.ndarray, int]:
    """Assign ordered markers to 0.5-cM zero-based blocks (minimum 4 blocks when span permits)."""
    if len(cm_arr) == 0:
        return np.zeros(0, dtype=np.int64), 0
    span = float(cm_arr[-1] - cm_arr[0])
    if span < 2.0 * step_cm:
        # Low-recombination / pericentromeric window: partition evenly by marker count into 4-8 blocks
        n_b = min(8, max(2, len(cm_arr) // 25))
        block = np.minimum(n_b - 1, (np.arange(len(cm_arr)) * n_b) // max(1, len(cm_arr))).astype(np.int64)
        return block, int(block[-1]) + 1
    b_raw = np.floor((cm_arr - cm_arr[0]) / step_cm).astype(np.int64)
    # Remap strictly contiguous zero-based block IDs
    uniq = np.unique(b_raw)
    remap = {int(u): i for i, u in enumerate(uniq.tolist())}
    block = np.array([remap[int(x)] for x in b_raw.tolist()], dtype=np.int64)
    return block, len(uniq)


def read_plink_region_dosages(
    prefix: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    sample_iids: list[str],
) -> tuple[list[tuple[int, str, str]], dict[str, np.ndarray]]:
    """Read PLINK 1.9 SNP-major .bed/.bim/.fam in [bp_lo, bp_hi] for requested IIDs."""
    fam_lines = Path(f"{prefix}.fam").read_text(encoding="utf8").splitlines()
    n_samples = len(fam_lines)
    iid_to_idx = {line.split()[1]: idx for idx, line in enumerate(fam_lines)}
    req_idx = {iid: iid_to_idx[iid] for iid in sample_iids}

    snp_rows = []
    snp_meta = []
    with Path(f"{prefix}.bim").open("r", encoding="utf8") as f:
        for s_idx, line in enumerate(f):
            p = line.split()
            if int(p[0]) != chrom:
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


def query_1000g_multi(
    bcftools: str,
    bcf_path: Path,
    eur_samples_file: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    focal_samples: list[str],
    restrict_bps: set[int] | None = None,
) -> tuple[dict[int, tuple[str, str, int, int]], dict[str, dict[int, tuple[int, int]]]]:
    """Query phased haplotypes for multiple focal samples + EUR external ALT/REF counts in [bp_lo, bp_hi].
    Returns (meta_by_bp[bp]=(ref, alt, eur_ones, eur_zeros), haps_by_sample[s][bp]=(h0, h1)).
    """
    eur_ids = set(eur_samples_file.read_text(encoding="utf8").splitlines())
    cmd_f = [
        bcftools, "query",
        "-r", f"{chrom}:{bp_lo}-{bp_hi}",
        "-s", ",".join(focal_samples),
        "-f", "%POS\t%REF\t%ALT\t[%GT\t]\n",
        str(bcf_path),
    ]
    res_f = subprocess.run(cmd_f, check=True, capture_output=True, text=True)
    focal_meta: dict[int, tuple[str, str]] = {}
    haps: dict[str, dict[int, tuple[int, int]]] = {s: {} for s in focal_samples}
    for line in res_f.stdout.splitlines():
        p = line.rstrip("\t").split("\t")
        if len(p) != 3 + len(focal_samples):
            continue
        pos = int(p[0])
        if restrict_bps is not None and pos not in restrict_bps:
            continue
        ref, alt = p[1].upper(), p[2].upper()
        if len(ref) != 1 or len(alt) != 1:
            continue
        ok_all = True
        parsed = []
        for gt in p[3:]:
            if "|" not in gt:
                ok_all = False
                break
            a, b = gt.split("|")
            if a not in ("0", "1") or b not in ("0", "1"):
                ok_all = False
                break
            parsed.append((int(a), int(b)))
        if not ok_all:
            continue
        focal_meta[pos] = (ref, alt)
        for s, tup in zip(focal_samples, parsed):
            haps[s][pos] = tup

    cmd_e = [
        bcftools, "query",
        "-r", f"{chrom}:{bp_lo}-{bp_hi}",
        "-S", str(eur_samples_file),
        "--force-samples",
        "-f", "%POS\t%REF\t%ALT\t[%GT]\n",
        str(bcf_path),
    ]
    res_e = subprocess.run(cmd_e, check=True, capture_output=True, text=True)
    meta_out: dict[int, tuple[str, str, int, int]] = {}
    for line in res_e.stdout.splitlines():
        p = line.split("\t")
        if len(p) != 4:
            continue
        pos = int(p[0])
        fm = focal_meta.get(pos)
        if fm is None:
            continue
        ref, alt = fm
        if p[1].upper() != ref or p[2].upper() != alt:
            continue
        gts = p[3]
        ones = gts.count("1")
        zeros = gts.count("0")
        meta_out[pos] = (ref, alt, ones, zeros)
    return meta_out, haps


def find_best_1000g_anchor(
    bcftools: str,
    bcf_path: Path,
    candidate_samples: list[str],
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    anchor_bps: np.ndarray,
    anchor_alt_alleles: np.ndarray,
    anchor_tv_mask: np.ndarray,
) -> tuple[str, int, int, float]:
    """Deterministically rank candidate 1000G phased samples by lowest homozygote-vs-ancient mismatch
    rate (tie-broken by highest matched-copy allele count) on anchor_bps in [bp_lo, bp_hi]."""
    want_map = {int(b): (int(a), bool(tv)) for b, a, tv in zip(anchor_bps.tolist(), anchor_alt_alleles.tolist(), anchor_tv_mask.tolist()) if a >= 0}
    cmd = [
        bcftools, "query",
        "-r", f"{chrom}:{bp_lo}-{bp_hi}",
        "-s", ",".join(candidate_samples),
        "-f", "%POS\t%REF\t%ALT\t[%GT\t]\n",
        str(bcf_path),
    ]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    n_c = len(candidate_samples)
    h0_match = np.zeros(n_c, dtype=np.int32)
    h1_match = np.zeros(n_c, dtype=np.int32)
    n_tot = np.zeros(n_c, dtype=np.int32)
    hom_mm = np.zeros(n_c, dtype=np.int32)
    hom_n = np.zeros(n_c, dtype=np.int32)
    for line in res.stdout.splitlines():
        p = line.rstrip("\t").split("\t")
        if len(p) != 3 + n_c:
            continue
        pos = int(p[0])
        hit = want_map.get(pos)
        if hit is None:
            continue
        anc_a, is_tv = hit
        if not is_tv:
            continue
        for i, gt in enumerate(p[3:]):
            if "|" not in gt:
                continue
            a, b = gt.split("|")
            if a not in ("0", "1") or b not in ("0", "1"):
                continue
            ia, ib = int(a), int(b)
            n_tot[i] += 1
            if ia == anc_a:
                h0_match[i] += 1
            if ib == anc_a:
                h1_match[i] += 1
            if ia == ib:
                hom_n[i] += 1
                if ia != anc_a:
                    hom_mm[i] += 1
    best_idx = -1
    best_score = -1e9
    best_info = ("NONE", 0, 0, 1.0)
    for i, s in enumerate(candidate_samples):
        if n_tot[i] < 30 or hom_n[i] < 20:
            continue
        best_hap_match = max(int(h0_match[i]), int(h1_match[i]))
        frac = best_hap_match / int(n_tot[i])
        mm_rate = int(hom_mm[i]) / int(hom_n[i])
        score = frac - 2.0 * mm_rate
        if score > best_score:
            best_score = score
            best_idx = i
            best_info = (s, best_hap_match, int(n_tot[i]), mm_rate)
    return best_info


def stream_2m_region_targets(
    aadr_dir: Path,
    bundle_chrom: np.ndarray,
    bundle_bp: np.ndarray,
    bundle_a1: list[str],
    bundle_a2: list[str],
    col_idxs: np.ndarray,
    targets: list[str],
) -> dict[str, np.ndarray]:
    """Stream AADR 2M.geno.zst once for a compact list of targets across selected bundle col_idxs."""
    snp_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_zst = aadr_dir / "2M.geno.zst"

    ind_ids = [line.split()[0] for line in ind_path.open() if line.strip()]
    ind_to_row = {gid: i for i, gid in enumerate(ind_ids)}
    row_to_gid = {ind_to_row[g]: g for g in targets}

    pos_to_local = {(int(bundle_chrom[c]), int(bundle_bp[c])): (j, bundle_a1[c], bundle_a2[c]) for j, c in enumerate(col_idxs.tolist())}
    src_l, dst_l, flp_l = [], [], []
    n_snp = 0
    with snp_path.open() as f:
        for i, line in enumerate(f):
            n_snp += 1
            p = line.split()
            if not p[1].isdigit():
                continue
            hit = pos_to_local.get((int(p[1]), int(p[3])))
            if hit is None:
                continue
            j, ba1, ba2 = hit
            sa1, sa2 = p[4].upper(), p[5].upper()
            if (sa1, sa2) == (ba1, ba2):
                src_l.append(i); dst_l.append(j); flp_l.append(False)
            elif (sa1, sa2) == (ba2, ba1):
                src_l.append(i); dst_l.append(j); flp_l.append(True)

    src_arr = np.array(src_l, dtype=np.int64)
    dst_arr = np.array(dst_l, dtype=np.int64)
    flp_arr = np.array(flp_l, dtype=bool)
    bidx = src_arr >> 2
    shf = (6 - 2 * (src_arr & 3)).astype(np.uint8)
    out = {g: np.full(len(col_idxs), 3, dtype=np.uint8) for g in targets}
    rlen = (n_snp + 3) // 4
    proc = subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    assert proc.stdout is not None
    _ = proc.stdout.read(48)
    max_r = max(row_to_gid.keys())
    for i in range(len(ind_ids)):
        buf = proc.stdout.read(rlen)
        g = row_to_gid.get(i)
        if g is not None:
            arr = np.frombuffer(buf, dtype=np.uint8)
            v = (arr[bidx] >> shf) & 3
            if flp_arr.any():
                vf = v.copy()
                vf[flp_arr & (v == 0)] = 2
                vf[flp_arr & (v == 2)] = 0
                v = vf
            out[g][dst_arr] = v
        if i >= max_r:
            break
    proc.stdout.close()
    proc.terminate()
    proc.wait()
    return out


def summarize_phase_res(
    locus: str,
    case_id: str,
    role: str,
    window_label: str,
    config_name: str,
    res,
) -> dict[str, Any]:
    sp = res.sumprod_pooled
    sp_ts = res.sumprod_ts
    sp_tv = res.sumprod_tv
    fh = res.fhmm_pooled
    fh_tv = res.fhmm_tv
    cov = res.coverage
    sens_tot = len(res.sensitivity)
    sens_same = sum(1 for s in res.sensitivity if s.event_label == res.event_label)

    def p_sh(view):
        if view is None:
            return float("nan")
        return float(view.post.get("continuous", 0.0)) + float(view.post.get("phase_error", 0.0))

    bl = res.boundary_location
    sl = res.switch_location
    return {
        "locus": locus,
        "case_id": case_id,
        "case_role": role,
        "window_label": window_label,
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
        "sp_tv_p_shared": fmt(p_sh(sp_tv)),
        "sp_tv_p_bg": fmt(sp_tv.post.get("background_subgroup") if sp_tv else None),
        "sp_opp_bridge_prob": fmt(sp.nonshared_opposite_bridge_prob if sp else None),
        "fh_map": fh.map_class if fh else "NA",
        "fh_map_prob": fmt(fh.map_prob if fh else None),
        "fh_tv_map": fh_tv.map_class if fh_tv else "NA",
        "fh_tv_p_shared": fmt(p_sh(fh_tv)),
        "bnd_map_cm": fmt(bl.map_cm if bl else None, 3),
        "bnd_ci_cm": f"{bl.ci_lo_cm:.3f}-{bl.ci_hi_cm:.3f}" if (bl and bl.ci_lo_cm is not None and bl.ci_hi_cm is not None) else "NA",
        "sw_map_cm": fmt(sl.map_cm if sl else None, 3),
        "sw_ci_cm": f"{sl.ci_lo_cm:.3f}-{sl.ci_hi_cm:.3f}" if (sl and sl.ci_lo_cm is not None and sl.ci_hi_cm is not None) else "NA",
        "sens_match": f"{sens_same}/{sens_tot}",
        "flags": ",".join(res.flags),
    }


def raw_tv_diag_pss(locus: str, cid: str, role: str, loc: dict, p0_name: str, a1: str, a2: str) -> dict[str, Any]:
    tv_m = loc["tv"]
    freq = np.clip((loc["ones"] + 0.5) / (loc["ones"] + loc["zeros"] + 1.0), 0.001, 0.999)
    h0, h1 = loc["p0"][:, 0], loc["p0"][:, 1]
    p_dos = h0 + h1
    s1 = loc["ancient"][a1]
    s2 = loc["ancient"][a2]

    def hom_vs_s(s_arr, sub_m):
        m = sub_m & ((p_dos == 0) | (p_dos == 2)) & (s_arr >= 0)
        if not m.any():
            return 0, 0, float("nan")
        obs = int(((p_dos[m] // 2) != s_arr[m]).sum())
        exp = float(np.where(p_dos[m] == 0, freq[m], 1.0 - freq[m]).sum())
        return int(m.sum()), obs, obs / max(1e-9, exp)

    def s_vs_s(sa, sb, sub_m):
        m = sub_m & (sa >= 0) & (sb >= 0)
        if not m.any():
            return 0, 0, float("nan")
        obs = int((sa[m] != sb[m]).sum())
        exp = float((2.0 * freq[m] * (1.0 - freq[m])).sum())
        return int(m.sum()), obs, obs / max(1e-9, exp)

    def het_bal(s_arr, sub_m):
        m = sub_m & (p_dos == 1) & (s_arr >= 0)
        if not m.any():
            return "0/0"
        return f"{int((s_arr[m] == h0[m]).sum())}/{int((s_arr[m] == h1[m]).sum())}"

    mid_bp = 0.5 * (float(loc["bp"][0]) + float(loc["bp"][-1]))
    left_m = tv_m & (loc["bp"] <= mid_bp)
    right_m = tv_m & (loc["bp"] > mid_bp)
    n1, o1, r1 = hom_vs_s(s1, tv_m)
    n2, o2, r2 = hom_vs_s(s2, tv_m)
    n12, o12, r12 = s_vs_s(s1, s2, tv_m)
    return {
        "locus": locus,
        "case_id": cid,
        "case_role": role,
        "chrom": loc["chrom"],
        "bp_span": f"{int(loc['bp'][0])}-{int(loc['bp'][-1])}",
        "cm_span": f"{float(loc['cm'][0]):.3f}-{float(loc['cm'][-1]):.3f}",
        "p0": p0_name,
        "a1": a1,
        "a2": a2,
        "tv_p0hom_a1_mm_n": f"{o1}/{n1}",
        "tv_p0hom_a1_oe": fmt(r1),
        "tv_p0hom_a2_mm_n": f"{o2}/{n2}",
        "tv_p0hom_a2_oe": fmt(r2),
        "tv_a1_a2_mm_n": f"{o12}/{n12}",
        "tv_a1_a2_oe": fmt(r12),
        "tv_het_a1_L": het_bal(s1, left_m),
        "tv_het_a1_R": het_bal(s1, right_m),
        "tv_het_a2_L": het_bal(s2, left_m),
        "tv_het_a2_R": het_bal(s2, right_m),
    }


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas-store", type=Path, required=True)
    ap.add_argument("--bundle-dir", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--tarrega-npz", type=Path, required=True)
    ap.add_argument("--tier1-map-npz", type=Path, required=True)
    ap.add_argument("--kg-bcf-dir", type=Path, required=True)
    ap.add_argument("--kg-panel", type=Path, required=True)
    ap.add_argument("--khazar3-prefix", type=Path, required=True)
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[{time.time()-t0:.1f}s] Loading bundle, atlas reference roles, and markers...", flush=True)
    store = AtlasStore.load(args.atlas_store, verify_digests=False, load_profiles=False, load_incidences=False)
    ref_mids = {pid for pid, role in store._person_role.items() if role == "reference"}

    brows = list(csv.DictReader((args.bundle_dir / "panel.tsv").open(), delimiter="\t"))
    gid_to_row = {r["genetic_id"]: i for i, r in enumerate(brows)}
    mid_to_row = {}
    for i, r in enumerate(brows):
        if r["master_id"] not in mid_to_row:
            mid_to_row[r["master_id"]] = i
    ref_rows = np.array([i for i, r in enumerate(brows) if r["master_id"] in ref_mids], dtype=np.int64)
    packed = np.load(args.bundle_dir / "panel.npz", allow_pickle=False)["packed_mat"]

    # Load bundle markers on needed chromosomes
    want_chroms = {2, 3, 4, 8, 10, 13, 16}
    b_chrom_l, b_cm_l, b_bp_l, b_a1_l, b_a2_l, b_tv_l = [], [], [], [], [], []
    by_ch: dict[int, dict[str, Any]] = {c: {"col": [], "bp": [], "cm": [], "a1": [], "a2": [], "tv": []} for c in want_chroms}
    pos_to_bcol: dict[tuple[int, int], int] = {}
    with (args.bundle_dir / "markers.snp").open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            ch = int(p[1])
            cm = float(p[2]) * 100.0  # Morgans -> cM!
            bp = int(p[3])
            a1, a2 = p[4].upper(), p[5].upper()
            tv = (a1, a2) in TV_PAIRS
            b_chrom_l.append(ch); b_cm_l.append(cm); b_bp_l.append(bp)
            b_a1_l.append(a1); b_a2_l.append(a2); b_tv_l.append(tv)
            if ch <= 22:
                pos_to_bcol[(ch, bp)] = idx
            if ch in want_chroms:
                d = by_ch[ch]
                d["col"].append(idx); d["bp"].append(bp); d["cm"].append(cm)
                d["a1"].append(a1); d["a2"].append(a2); d["tv"].append(tv)
    for ch, d in by_ch.items():
        d["col"] = np.array(d["col"], dtype=np.int64)
        d["bp"] = np.array(d["bp"], dtype=np.int64)
        d["cm"] = np.array(d["cm"], dtype=np.float64)
        d["tv"] = np.array(d["tv"], dtype=bool)
        d["bp_to_i"] = {int(b): i for i, b in enumerate(d["bp"].tolist())}
    b_chrom = np.array(b_chrom_l, dtype=np.int16)
    b_cm = np.array(b_cm_l, dtype=np.float64)
    b_bp = np.array(b_bp_l, dtype=np.int64)

    # Load Tarrega roquetes_11_called.npz for ROQ11 (not in bundle) and verification
    tmap = np.load(args.tier1_map_npz, allow_pickle=False)
    map_to_b = np.array([pos_to_bcol[(int(c), int(b))] for c, b in zip(tmap["chrom"].tolist(), tmap["bp37"].tolist())], dtype=np.int64)
    bcol_to_1145k = {int(bc): i for i, bc in enumerate(map_to_b.tolist())}
    rq_npz = np.load(args.tarrega_npz, allow_pickle=False)
    rq_ids = [str(x) for x in rq_npz["individuals"].tolist()]
    rq_geno = rq_npz["merged_geno"]

    # Identify exact ancient carriers of vtx_06c9c6d8975f059f (P04 Maghreb), vtx_3cd58e0c5cd940ba (P07 EastAfr/Swahili),
    # and vtx_c2b50dd37906e8e6 (chr4:150.75Mb Maghreb) from bundle!
    def find_bundle_carriers(vid: str, panel_filter: set[str]) -> list[str]:
        v = store.vertices[vid]
        m0, m1 = v.metadata["markers"]
        c0, c1 = int(m0["col"]), int(m1["col"])
        r0 = 2 if int(m0["draw"]) == 1 else 0
        r1 = 2 if int(m1["draw"]) == 1 else 0
        cand_rows = [i for i, r in enumerate(brows) if set(r["owning_panel"].split(",")) & panel_filter]
        d = unpack_dosage(packed, np.array(cand_rows, dtype=np.int64), np.array([c0, c1], dtype=np.int64))
        return [brows[cand_rows[k]]["genetic_id"] for k in range(len(cand_rows)) if d[k, 0] == r0 and d[k, 1] == r1]

    p04_mag_carriers = find_bundle_carriers("vtx_06c9c6d8975f059f", {"maghreb_canaries"})
    p07_east_carriers = find_bundle_carriers("vtx_3cd58e0c5cd940ba", {"sub_saharan_africa", "swahili_coast"})
    c4_mag_carriers = find_bundle_carriers("vtx_c2b50dd37906e8e6", {"maghreb_canaries"})
    print(f"  P04 Maghreb carriers ({len(p04_mag_carriers)}): {p04_mag_carriers}", flush=True)
    print(f"  P07 EastAfr carriers ({len(p07_east_carriers)}): {p07_east_carriers}", flush=True)
    print(f"  chr4:150Mb Maghreb carriers ({len(c4_mag_carriers)}): {c4_mag_carriers}", flush=True)

    # Stream AADR 2M for non-bundle targets (mota.DG, HGDP00672.DG, HGDP00635.DG, HGDP00568.DG) across all locus windows
    locus_windows_2a = [
        ("P04_chr8_32_36Mb",       8,  32_000_000,  36_000_000, ["SB676.SG", "I13863.AG.TW", "I18193.AG", "I24194.AG", "SFI-15.SG"] + p04_mag_carriers + ["ROQ3", "I13864.AG"]),
        ("P08_chr3_96_100Mb",      3,  96_000_000, 100_000_000, ["ROQ2", "ROQ7", "I14737.AG", "I13870.AG", "ROQ3", "I13864.AG"]),
        ("P07_chr3_28_32Mb",       3,  28_000_000,  32_000_000, ["I14852.AG.TW", "I13870.AG", "I18522.AG", "mota.DG"] + p07_east_carriers + ["ROQ3", "I13864.AG"]),
        ("P14_chr8_14_16Mb",       8,  14_000_000,  16_000_000, ["SB605.SG", "I13865.AG", "SB604.SG", "I13864.AG"]),
        ("P02_chr2_160_164Mb",     2, 160_000_000, 164_000_000, ["I14739.AG", "I13864.AG", "I13865.AG", "ROQ3"]),
        ("chr3p21_46_48Mb",        3,  46_000_000,  48_000_000, ["I22852.AG", "R70.SG", "HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG", "KPN015.AG", "ROQ3", "I13864.AG"]),
        ("chr3p21_49_52Mb",        3,  49_000_000,  52_000_000, ["I22852.AG", "ROQ13", "HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG", "KPN015.AG", "ROQ3", "I13864.AG"]),
        ("chr3p21_46_52Mb",        3,  46_000_000,  52_000_000, ["I22852.AG", "R70.SG", "ROQ13", "HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG", "KPN015.AG", "ROQ3", "I13864.AG"]),
        ("NOVEL_chr16p11_32_36Mb",16,  32_000_000,  36_000_000, ["SB676.SG", "ROQ7", "I14852.AG.TW", "I14737.AG", "ROQ11", "SB604.SG", "ROQ3", "I13864.AG"]),
        ("NOVEL_chr4_149_152Mb",   4, 149_000_000, 152_500_000, ["I14740.SG", "I14847.SG"] + c4_mag_carriers + ["I13864.AG", "ROQ3"]),
        ("NOVEL_chr13_96_100Mb",  13,  96_000_000, 100_000_000, ["SB605.SG", "ROQ2", "I13867.AG", "SB604.SG", "ROQ3", "I13864.AG"]),
        ("P17_chr10_22_26Mb",     10,  22_000_000,  26_000_000, ["I13870.AG", "ROQ3", "ROQ5", "SB605.SG", "I13864.AG", "ROQ4"]),
    ]

    # Collect all bundle columns needed for 2M streaming (covers all windows on chr3 + P07)
    need_2m_cols_set = set()
    for _, ch, lo, hi, members in locus_windows_2a:
        if any(m in ("mota.DG", "HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG") for m in members):
            d = by_ch[ch]
            m = (d["bp"] >= lo) & (d["bp"] <= hi)
            need_2m_cols_set.update(d["col"][m].tolist())
    # Also include full chr3:44-53Mb for chr3p21 phase_review with HGDP00672.DG
    d3 = by_ch[3]
    need_2m_cols_set.update(d3["col"][(d3["bp"] >= 44_000_000) & (d3["bp"] <= 53_000_000)].tolist())
    need_2m_cols = np.array(sorted(need_2m_cols_set), dtype=np.int64)
    col_to_2m_pos = {int(c): i for i, c in enumerate(need_2m_cols.tolist())}
    print(f"[{time.time()-t0:.1f}s] Streaming 2M.geno.zst for HGDP00672/635/568 + mota.DG across {len(need_2m_cols)} markers...", flush=True)
    dos_2m = stream_2m_region_targets(
        args.aadr_dir, b_chrom, b_bp, b_a1_l, b_a2_l, need_2m_cols,
        ["mota.DG", "HGDP00672.DG", "HGDP00635.DG", "HGDP00568.DG", "I22852.AG", "R70.SG"],
    )
    # Verify HGDP00672.DG homozygosity across chr3:46-52 Mb!
    m46_52 = (b_chrom[need_2m_cols] == 3) & (b_bp[need_2m_cols] >= 46_000_000) & (b_bp[need_2m_cols] <= 52_000_000)
    g672 = dos_2m["HGDP00672.DG"][m46_52]
    n_het_672 = int((g672 == 1).sum())
    n_call_672 = int((g672 <= 2).sum())
    print(f"  HGDP00672.DG chr3:46-52Mb ROH verify: {n_het_672}/{n_call_672} hets ({n_het_672/max(1,n_call_672):.5f})", flush=True)
    if n_call_672 < 1000 or (n_het_672 / n_call_672) > 0.01:
        raise RuntimeError(f"HGDP00672.DG unexpected heterozygosity: {n_het_672}/{n_call_672}")

    def get_ancient_dos_on_cols(gid: str, cols: np.ndarray) -> np.ndarray:
        if gid in dos_2m:
            out = np.full(len(cols), 3, dtype=np.uint8)
            for j, c in enumerate(cols.tolist()):
                idx2 = col_to_2m_pos.get(c)
                if idx2 is not None:
                    out[j] = dos_2m[gid][idx2]
            return out
        if gid in gid_to_row:
            return unpack_dosage(packed, np.array([gid_to_row[gid]], dtype=np.int64), cols)[0]
        if gid in mid_to_row:
            return unpack_dosage(packed, np.array([mid_to_row[gid]], dtype=np.int64), cols)[0]
        if gid in rq_ids:
            ri = rq_ids.index(gid)
            out = np.full(len(cols), 3, dtype=np.uint8)
            for j, c in enumerate(cols.tolist()):
                k1145 = bcol_to_1145k.get(c)
                if k1145 is not None:
                    out[j] = rq_geno[ri, k1145]
            return out
        raise KeyError(f"Unknown ancient ID: {gid}")

    # =========================================================================
    # EXP 2A: Raw-Transversion Multi-Copy Decomposition (fit_multicopy_cluster)
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 2A: fit_multicopy_cluster across {len(locus_windows_2a)} loci...", flush=True)
    exp2a_cluster_rows = []
    exp2a_pair_rows = []
    for lname, ch, lo, hi, members in locus_windows_2a:
        # Deduplicate preserving order
        seen = set()
        m_uniq = [x for x in members if not (x in seen or seen.add(x))]
        d = by_ch[ch]
        mask = d["tv"] & (d["bp"] >= lo) & (d["bp"] <= hi)
        cols = d["col"][mask]
        cms = d["cm"][mask]
        # Reference moments from atlas reference split (strictly disjoint)
        ref_d = unpack_dosage(packed, ref_rows, cols)
        r_obs = (ref_d == 0) | (ref_d == 2)
        n_r = r_obs.sum(axis=0).astype(np.float64)
        k_r = (ref_d == 2).sum(axis=0).astype(np.float64)
        keep = n_r >= 20
        cols = cols[keep]; cms = cms[keep]; n_r = n_r[keep]; k_r = k_r[keep]
        mu = (k_r + 0.5) / (n_r + 1.0)
        var = mu * (1.0 - mu) / (n_r + 2.0)
        is_rare = (mu < 0.05) | (mu > 0.95)
        block, n_blocks = make_core_blocks(cms, step_cm=0.5)

        c_dos = np.stack([get_ancient_dos_on_cols(m, cols) for m in m_uniq], axis=0)
        # Convert any diploid het (1) in DG samples (HGDP00672/635/568, mota.DG) carefully:
        # fit_multicopy_cluster accepts 0,1,2,3 (treats 0/2 as single-allele hom draws, 1 as uninformative in pair_llr_matrix)
        # Note HGDP00672.DG is naturally homozygous (0/2) across chr3p21!
        mc = fit_multicopy_cluster(c_dos, block, n_blocks, mu, var, is_rare)

        # Compute pairwise raw-TV opposing-homozygote rate & O/E ratio for every pair in m_uniq
        within_oh, between_oh = [], []
        labels = mc.labels
        for i in range(len(m_uniq)):
            for j in range(i + 1, len(m_uniq)):
                da, db = c_dos[i], c_dos[j]
                both = ((da == 0) | (da == 2)) & ((db == 0) | (db == 2))
                n_sh = int(both.sum())
                oh = int((da[both] != db[both]).sum())
                exp_oh = float((2.0 * mu[both] * (1.0 - mu[both])).sum())
                oh_rate = oh / max(1, n_sh)
                oe = oh / max(1e-9, exp_oh)
                same_c = int(labels[i] == labels[j])
                if n_sh >= 30:
                    (within_oh if same_c else between_oh).append(oh_rate)
                exp2a_pair_rows.append({
                    "locus": lname,
                    "chrom": ch,
                    "bp_span": f"{lo}-{hi}",
                    "member_a": m_uniq[i],
                    "member_b": m_uniq[j],
                    "copy_a": int(labels[i]),
                    "copy_b": int(labels[j]),
                    "same_copy": same_c,
                    "n_tv_shared": n_sh,
                    "oh_count": oh,
                    "oh_rate": fmt(oh_rate),
                    "oh_oe_vs_ref": fmt(oe),
                })

        parts = []
        for cid in range(len(mc.copies)):
            mems = [m_uniq[i] for i in np.flatnonzero(labels == cid).tolist()]
            parts.append(f"C{cid}({','.join(mems)})")
        exp2a_cluster_rows.append({
            "locus": lname,
            "chrom": ch,
            "bp_span": f"{lo}-{hi}",
            "cm_span": f"{float(cms[0]):.3f}-{float(cms[-1]):.3f}",
            "k_members": len(m_uniq),
            "n_tv": len(cols),
            "n_blocks": n_blocks,
            "n_copies": len(mc.copies),
            "loco_gain": fmt(mc.loco_gain, 3),
            "mean_within_oh": fmt(float(np.mean(within_oh)) if within_oh else None),
            "mean_between_oh": fmt(float(np.mean(between_oh)) if between_oh else None),
            "copy_partition": " | ".join(parts),
        })
        print(f"  [2A] {lname:24s} k={len(m_uniq):2d} tv={len(cols):4d} C={len(mc.copies)} gain={mc.loco_gain:+6.2f} | {' | '.join(parts)}", flush=True)

    write_tsv(args.out_dir / "exp2a_multicopy_clusters.tsv", exp2a_cluster_rows)
    write_tsv(args.out_dir / "exp2a_pairwise_raw_tv.tsv", exp2a_pair_rows)

    # =========================================================================
    # EXP 2B: Modern-Focal genetic_kinship.phase_review (0.2.6)
    # =========================================================================
    print(f"[{time.time()-t0:.1f}s] Running Exp 2B: Modern-focal phase_review across Afro-Maghrebi & novel loci...", flush=True)
    import tempfile
    eur_list_path = Path(tempfile.gettempdir()) / f"_eur_1000g_samples_{os.getpid()}.txt"
    kg_pop_by_s: dict[str, tuple[str, str]] = {}
    eur_ids = []
    lwk_ids, afr_ids = [], []
    with args.kg_panel.open() as f:
        f.readline()
        for line in f:
            p = line.split()
            if len(p) >= 3:
                kg_pop_by_s[p[0]] = (p[1], p[2])
                if p[2] == "EUR":
                    eur_ids.append(p[0])
                if p[1] == "LWK":
                    lwk_ids.append(p[0])
                if p[2] == "AFR":
                    afr_ids.append(p[0])
    eur_list_path.write_text("\n".join(eur_ids) + "\n", encoding="utf8")

    # Dynamically pick best 1000G phased carriers for P07 (from LWK/AFR), P14 (from AFR), and chr3p21 (from IBS/TSI/AFR)
    def get_anc_alt_on_window(gid: str, chrom: int, lo: int, hi: int, ref_map: dict[int, tuple[str, str]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        d = by_ch[chrom]
        m = (d["bp"] >= lo) & (d["bp"] <= hi)
        cols = d["col"][m]; bps = d["bp"][m]; tvs = d["tv"][m]
        a1s = [d["a1"][i] for i in np.flatnonzero(m).tolist()]
        a2s = [d["a2"][i] for i in np.flatnonzero(m).tolist()]
        raw = get_ancient_dos_on_cols(gid, cols)
        out_b, out_a, out_tv = [], [], []
        for b, a1, a2, tv_v, g in zip(bps.tolist(), a1s, a2s, tvs.tolist(), raw.tolist()):
            rm = ref_map.get(b)
            if rm is None or g not in (0, 2):
                continue
            ref, alt = rm
            s_a1 = 1 if g == 2 else 0
            if (a1, a2) == (alt, ref):
                s_alt = s_a1
            elif (a1, a2) == (ref, alt):
                s_alt = 1 - s_a1
            else:
                continue
            out_b.append(b); out_a.append(s_alt); out_tv.append(tv_v)
        return np.array(out_b, dtype=np.int64), np.array(out_a, dtype=np.int8), np.array(out_tv, dtype=bool)

    def quick_bcf_refmap(chrom: int, lo: int, hi: int) -> dict[int, tuple[str, str]]:
        bcf = args.kg_bcf_dir / f"ALL.chr{chrom}.biallelic_snps.bcf"
        res = subprocess.run([args.bcftools, "query", "-r", f"{chrom}:{lo}-{hi}", "-f", "%POS\t%REF\t%ALT\n", str(bcf)], check=True, capture_output=True, text=True)
        out = {}
        for line in res.stdout.splitlines():
            p = line.split("\t")
            if len(p[1]) == 1 and len(p[2]) == 1:
                out[int(p[0])] = (p[1].upper(), p[2].upper())
        return out

    # Select top LWK carrier for P07 (matching I14852), top AFR carrier for P14 (matching SB605 on 14-16Mb),
    # and top AFR carrier for chr16p11 (matching SB676) & chr13:98Mb (matching ROQ2)
    p07_rm = quick_bcf_refmap(3, 28_000_000, 32_000_000)
    b_p07, a_p07, tv_p07 = get_anc_alt_on_window("I14852.AG.TW", 3, 28_000_000, 32_000_000, p07_rm)
    p07_top_lwk = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr3.biallelic_snps.bcf", lwk_ids, 3, 28_000_000, 32_000_000, b_p07, a_p07, tv_p07)
    print(f"  [anchor] P07 best LWK for I14852: {p07_top_lwk}", flush=True)

    p14_rm = quick_bcf_refmap(8, 14_000_000, 16_000_000)
    b_p14, a_p14, tv_p14 = get_anc_alt_on_window("SB605.SG", 8, 14_000_000, 16_000_000, p14_rm)
    # Restrict AFR search to 200 samples (GWD/YRI/MSL/LWK first 50 each) for speed (<2s)
    afr_sub = [s for s in afr_ids if kg_pop_by_s[s][0] in ("GWD", "YRI", "MSL", "LWK")][:200]
    p14_top_afr = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr8.biallelic_snps.bcf", afr_sub, 8, 14_000_000, 16_000_000, b_p14, a_p14, tv_p14)
    print(f"  [anchor] P14 best AFR for SB605 (14-16Mb): {p14_top_afr}", flush=True)

    c16_rm = quick_bcf_refmap(16, 33_500_000, 35_500_000)
    b_c16, a_c16, tv_c16 = get_anc_alt_on_window("SB676.SG", 16, 33_500_000, 35_500_000, c16_rm)
    c16_cands = ["HG01174", "HG01134", "HG01082", "HG01242", "HG01247"] + afr_sub[:80]
    c16_top = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr16.biallelic_snps.bcf", c16_cands, 16, 33_500_000, 35_500_000, b_c16, a_c16, tv_c16)
    print(f"  [anchor] chr16p11 best 1000G for SB676: {c16_top}", flush=True)

    c13_rm = quick_bcf_refmap(13, 97_000_000, 99_500_000)
    b_c13, a_c13, tv_c13 = get_anc_alt_on_window("ROQ2", 13, 97_000_000, 99_500_000, c13_rm)
    c13_cands = ["HG01085", "HG01102", "HG01149", "HG01242", "HG01577"] + afr_sub[:80]
    c13_top = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr13.biallelic_snps.bcf", c13_cands, 13, 97_000_000, 99_500_000, b_c13, a_c13, tv_c13)
    print(f"  [anchor] chr13:98Mb best 1000G for ROQ2: {c13_top}", flush=True)

    c4_rm = quick_bcf_refmap(4, 149_500_000, 152_000_000)
    b_c4, a_c4, tv_c4 = get_anc_alt_on_window("I14740.SG", 4, 149_500_000, 152_000_000, c4_rm)
    c4_cands = ["HG00254", "HG01047", "HG01061", "HG01072", "HG01086"] + afr_sub[:80]
    c4_top = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr4.biallelic_snps.bcf", c4_cands, 4, 149_500_000, 152_000_000, b_c4, a_c4, tv_c4)
    print(f"  [anchor] chr4:150Mb best 1000G for I14740: {c4_top}", flush=True)

    # Also find best 1000G IBS/TSI/AFR carrier of HGDP00672.DG on chr3p21.31 46-52 Mb!
    c3p_rm = quick_bcf_refmap(3, 46_000_000, 52_000_000)
    b_c3p, a_c3p, tv_c3p = get_anc_alt_on_window("HGDP00672.DG", 3, 46_000_000, 52_000_000, c3p_rm)
    ibs_tsi = [s for s in eur_ids if kg_pop_by_s[s][0] in ("IBS", "TSI")][:120]
    c3p_top = find_best_1000g_anchor(args.bcftools, args.kg_bcf_dir / "ALL.chr3.biallelic_snps.bcf", ibs_tsi + afr_sub[:80], 3, 46_000_000, 52_000_000, b_c3p, a_c3p, tv_c3p)
    print(f"  [anchor] chr3p21 46-52Mb best 1000G for HGDP00672: {c3p_top}", flush=True)

    # Helper to build aligned phase_review locus bundle (supports both 1000G phased P0 and homozygous HGDP00672.DG P0!)
    def build_pr_locus(
        chrom: int,
        bp_lo: int,
        bp_hi: int,
        focal_samples: list[str],
        behar_iids: list[str],
        ancient_ids: list[str],
        include_hgdp672_p0: bool = False,
    ) -> dict[str, Any]:
        d = by_ch[chrom]
        m_win = (d["bp"] >= bp_lo) & (d["bp"] <= bp_hi)
        win_bps_set = set(d["bp"][m_win].tolist())
        bcf = args.kg_bcf_dir / f"ALL.chr{chrom}.biallelic_snps.bcf"
        meta_kg, haps_kg = query_1000g_multi(args.bcftools, bcf, eur_list_path, chrom, bp_lo, bp_hi, focal_samples, restrict_bps=win_bps_set)

        behar_map = {}
        if behar_iids:
            b_meta, b_dos = read_plink_region_dosages(args.khazar3_prefix, chrom, bp_lo, bp_hi, behar_iids)
            for idx_b, (bp_v, a1, a2) in enumerate(b_meta):
                behar_map[bp_v] = (a1, a2, {iid: int(b_dos[iid][idx_b]) for iid in behar_iids})

        kept_bps, kept_cols, kept_cm, kept_tv, kept_ones, kept_zeros, kept_anc_alt = [], [], [], [], [], [], []
        kept_haps = {s: ([], []) for s in focal_samples}
        kept_b_dos = {iid: [] for iid in behar_iids}

        for bp_v in sorted(meta_kg.keys()):
            bi = d["bp_to_i"].get(bp_v)
            if bi is None:
                continue
            ref, alt, ones, zeros = meta_kg[bp_v]
            a1, a2 = d["a1"][bi], d["a2"][bi]
            if (a1, a2) == (ref, alt):
                anc_counts_alt = False
            elif (a1, a2) == (alt, ref):
                anc_counts_alt = True
            else:
                continue
            if behar_iids:
                if bp_v not in behar_map:
                    continue
                ba1, ba2, bd = behar_map[bp_v]
                if (ba1, ba2) == (alt, ref):
                    b_flip = False
                elif (ba1, ba2) == (ref, alt):
                    b_flip = True
                else:
                    continue
                for iid in behar_iids:
                    v = bd[iid]
                    kept_b_dos[iid].append(-1 if v < 0 else (2 - v if b_flip else v))

            kept_bps.append(bp_v)
            kept_cols.append(int(d["col"][bi]))
            kept_cm.append(float(d["cm"][bi]))
            kept_tv.append((ref, alt) in TV_PAIRS)
            kept_ones.append(ones)
            kept_zeros.append(zeros)
            kept_anc_alt.append(anc_counts_alt)
            for s in focal_samples:
                h0, h1 = haps_kg[s][bp_v]
                kept_haps[s][0].append(h0)
                kept_haps[s][1].append(h1)

        bp_arr = np.array(kept_bps, dtype=np.int64)
        col_arr = np.array(kept_cols, dtype=np.int64)
        cm_arr = np.array(kept_cm, dtype=np.float64)
        tv_arr = np.array(kept_tv, dtype=bool)
        ones_arr = np.array(kept_ones, dtype=np.int64)
        zeros_arr = np.array(kept_zeros, dtype=np.int64)
        anc_alt_arr = np.array(kept_anc_alt, dtype=bool)

        p0_dict = {s: np.column_stack([kept_haps[s][0], kept_haps[s][1]]).astype(np.int8) for s in focal_samples}
        if include_hgdp672_p0:
            g672_raw = get_ancient_dos_on_cols("HGDP00672.DG", col_arr)
            # Only keep homozygous sites (99.9%+ in chr3p21 ROH)
            s_a1 = np.where(g672_raw == 2, 1, np.where(g672_raw == 0, 0, -1))
            s_alt = np.where(s_a1 < 0, -1, np.where(anc_alt_arr, s_a1, 1 - s_a1)).astype(np.int8)
            # Replace rare missing/het with -1 masked out later via subset
            p0_dict["HGDP00672.DG"] = np.column_stack([s_alt, s_alt]).astype(np.int8)

        anc_dict = {}
        for aid in ancient_ids:
            d_raw = get_ancient_dos_on_cols(aid, col_arr)
            s_a1 = np.where(d_raw == 2, 1, np.where(d_raw == 0, 0, -1)).astype(np.int8)
            s_alt = np.where(s_a1 < 0, -1, np.where(anc_alt_arr, s_a1, 1 - s_a1)).astype(np.int8)
            anc_dict[aid] = s_alt

        return {
            "chrom": chrom,
            "bp": bp_arr,
            "cm": cm_arr,
            "tv": tv_arr,
            "ones": ones_arr,
            "zeros": zeros_arr,
            "p0_map": p0_dict,
            "behar": {iid: np.array(kept_b_dos[iid], dtype=np.int8) for iid in behar_iids},
            "ancient": anc_dict,
        }

    exp2b_rows: list[dict[str, Any]] = []
    exp2b_diag_rows: list[dict[str, Any]] = []

    def run_case(locus: str, cid: str, role: str, wlab: str, loc: dict, layout: str, people: tuple[str, ...], p0_key: str, extra_obs: list[Any], sub_bp: tuple[int, int] | None = None, pss_anc_pair: tuple[str, str] | None = None):
        p0_arr = loc["p0_map"][p0_key]
        mask = (p0_arr[:, 0] >= 0) & (p0_arr[:, 1] >= 0)
        if sub_bp is not None:
            mask &= (loc["bp"] >= sub_bp[0]) & (loc["bp"] <= sub_bp[1])
        # Subtract focal sample from EUR counts if focal is EUR
        ones_c = loc["ones"][mask].copy()
        zeros_c = loc["zeros"][mask].copy()
        if p0_key in kg_pop_by_s and kg_pop_by_s[p0_key][1] == "EUR":
            p0_m = p0_arr[mask]
            ones_c = np.maximum(0, ones_c - (p0_m[:, 0] + p0_m[:, 1]))
            zeros_c = np.maximum(0, zeros_c - ((1 - p0_m[:, 0]) + (1 - p0_m[:, 1])))

        obs_sliced = [PhasedDiploid(p0_arr[mask])]
        for ob in extra_obs:
            if isinstance(ob, PhasedDiploid):
                obs_sliced.append(PhasedDiploid(ob.alleles[mask]))
            elif isinstance(ob, UnphasedDiploid):
                obs_sliced.append(UnphasedDiploid(ob.dosage[mask]))
            elif isinstance(ob, SingleAllele):
                obs_sliced.append(SingleAllele(ob.allele[mask]))
            else:
                raise TypeError(type(ob))

        cm_s = loc["cm"][mask]
        if len(cm_s) < 20:
            print(f"  [skip {cid}] only {len(cm_s)} markers")
            return
        data = {
            "people": people,
            "marker_stage": "unspaced",
            "chrom": np.full(len(cm_s), loc["chrom"], dtype=np.int32),
            "bp": loc["bp"][mask],
            "cm": cm_s,
            "tv": loc["tv"][mask],
            "ones": ones_c,
            "zeros": zeros_c,
            "observations": obs_sliced,
        }
        if pss_anc_pair is not None:
            loc_sub = {
                "chrom": loc["chrom"],
                "bp": loc["bp"][mask],
                "cm": cm_s,
                "tv": loc["tv"][mask],
                "ones": ones_c,
                "zeros": zeros_c,
                "p0": p0_arr[mask],
                "ancient": {k: v[mask] for k, v in loc["ancient"].items()},
            }
            exp2b_diag_rows.append(raw_tv_diag_pss(locus, cid, role, loc_sub, p0_key, pss_anc_pair[0], pss_anc_pair[1]))

        win = (loc["chrom"], float(cm_s[0]) - 1e-6, float(cm_s[-1]) + 1e-6)
        for cfg_nm, cfg in [("default_uncal", PhaseReviewConfig()), ("study40_replay", study40_replay_config(layout, mode="challenge"))]:
            res = review_phase(data, layout, win, config=cfg)
            exp2b_rows.append(summarize_phase_res(locus, cid, role, wlab, cfg_nm, res))

    # --- LOCUS 1: P08 chr3:94-102 Mb (core 96-100 Mb + wide 94-102 Mb + Behar sephardic6tur) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus P08 (chr3:94-102 Mb)...", flush=True)
    p08_loc = build_pr_locus(3, 94_000_000, 102_000_000, ["HG02236", "HG01271", "HG01979", "NA19138", "HG02819", "NA12878"], [], ["ROQ2", "ROQ7", "I14737.AG", "I13870.AG", "ROQ3", "I13864.AG"])
    # Empirical polarity gate on P08: HG02236 homs vs ROQ2 raw
    p0_p08 = p08_loc["p0_map"]["HG02236"][:, 0] + p08_loc["p0_map"]["HG02236"][:, 1]
    r2_p08 = p08_loc["ancient"]["ROQ2"]
    m_pol = ((p0_p08 == 0) | (p0_p08 == 2)) & (r2_p08 >= 0) & (p08_loc["bp"] >= 96_000_000) & (p08_loc["bp"] <= 100_000_000)
    conc_p08 = int(((p0_p08[m_pol] // 2) == r2_p08[m_pol]).sum()) / max(1, int(m_pol.sum()))
    print(f"    [Gate2B_P08 polarity] HG02236_IBS homs vs ROQ2 raw (96-100Mb): {conc_p08:.4f} (n={int(m_pol.sum())})", flush=True)
    if conc_p08 < 0.85:
        raise RuntimeError(f"P08 polarity check failed: {conc_p08}")

    for wlab, sb in [("chr3_96_100Mb", (96_000_000, 100_000_000)), ("chr3_94_102Mb_flanks", (94_000_000, 102_000_000))]:
        for p0_k, a1, a2, role in [
            ("HG02236", "ROQ2", "I14737.AG", "target"),
            ("HG02236", "ROQ2", "ROQ7", "target"),
            ("HG01271", "ROQ2", "I14737.AG", "target"),
            ("HG01979", "ROQ2", "I14737.AG", "target"),
            ("HG01979", "ROQ2", "ROQ7", "target"),
            ("HG02236", "ROQ2", "I13870.AG", "target"),
            ("NA19138", "ROQ2", "I14737.AG", "african_donor"),
            ("HG02819", "ROQ2", "I14737.AG", "african_donor"),
            ("NA12878", "ROQ2", "I14737.AG", "neg_mod_control"),
            ("HG02236", "ROQ2", "ROQ3", "neg_anc_control"),
            ("HG02236", "ROQ2", "I13864.AG", "neg_anc_control"),
        ]:
            run_case("P08", f"P08_{p0_k}_{a1}_{a2}_PSS", role, wlab, p08_loc, "PSS", (p0_k, a1, a2), p0_k,
                     [SingleAllele(p08_loc["ancient"][a1]), SingleAllele(p08_loc["ancient"][a2])], sub_bp=sb, pss_anc_pair=(a1, a2))
        for p0_k, p1_k, anc, role in [
            ("HG02236", "HG01271", "ROQ2", "target"),
            ("HG02236", "HG01979", "ROQ2", "target"),
            ("HG02236", "HG01979", "I14737.AG", "target"),
            ("HG02236", "HG01979", "I13864.AG", "neg_anc_control"),
        ]:
            run_case("P08", f"P08_{p0_k}_{p1_k}_{anc}_PPS", role, wlab, p08_loc, "PPS", (p0_k, p1_k, anc), p0_k,
                     [PhasedDiploid(p08_loc["p0_map"][p1_k]), SingleAllele(p08_loc["ancient"][anc])], sub_bp=sb)

    # Behar sephardic6tur PDS on P08
    p08_behar = build_pr_locus(3, 96_000_000, 100_000_000, ["HG02236", "HG01979", "NA12878"], ["sephardic6tur"], ["ROQ2", "I14737.AG", "I13864.AG"])
    for p0_k, anc, role in [
        ("HG02236", "ROQ2", "target"),
        ("HG02236", "I14737.AG", "target"),
        ("HG01979", "ROQ2", "target"),
        ("NA12878", "ROQ2", "neg_mod_control"),
        ("HG02236", "I13864.AG", "neg_anc_control"),
    ]:
        run_case("P08", f"P08_behar_{p0_k}_sephardic6tur_{anc}_PDS", role, "chr3_96_100Mb_behar", p08_behar, "PDS",
                 (p0_k, "sephardic6tur", anc), p0_k,
                 [UnphasedDiploid(p08_behar["behar"]["sephardic6tur"]), SingleAllele(p08_behar["ancient"][anc])])

    # --- LOCUS 2: P04 chr8:32-36 Mb (THE MAGHREBI LOCUS!) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus P04 (chr8:32-36 Mb — SB676 Maghrebi vs I13863 vs Punic)...", flush=True)
    p04_loc = build_pr_locus(8, 32_000_000, 36_000_000, ["HG01623", "HG01630", "HG01188", "NA19095", "NA12878"], [],
                             ["SB676.SG", "I13863.AG.TW", "I18193.AG", "I22866.AG", "I22867.AG", "TAF014.AG", "oub002.SG", "ROQ3", "I13864.AG"])
    for p0_k, a1, a2, role in [
        ("HG01623", "SB676.SG", "I22866.AG", "target_maghreb"),
        ("HG01623", "SB676.SG", "TAF014.AG", "target_maghreb"),
        ("HG01623", "SB676.SG", "oub002.SG", "target_maghreb"),
        ("HG01630", "SB676.SG", "I22866.AG", "target_maghreb"),
        ("HG01623", "SB676.SG", "I13863.AG.TW", "cross_copy_test"),
        ("HG01188", "I13863.AG.TW", "SB676.SG", "cross_copy_test"),
        ("HG01188", "I13863.AG.TW", "I18193.AG", "cross_copy_test"),
        ("NA19095", "I13863.AG.TW", "I18193.AG", "african_donor"),
        ("NA12878", "SB676.SG", "I22866.AG", "neg_mod_control"),
        ("HG01623", "SB676.SG", "I13864.AG", "neg_anc_control"),
    ]:
        run_case("P04", f"P04_{p0_k}_{a1}_{a2}_PSS", role, "chr8_32_36Mb", p04_loc, "PSS", (p0_k, a1, a2), p0_k,
                 [SingleAllele(p04_loc["ancient"][a1]), SingleAllele(p04_loc["ancient"][a2])], pss_anc_pair=(a1, a2))

    # --- LOCUS 3: P07 chr3:28-32 Mb (I14852 + I13870 East African/Swahili) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus P07 (chr3:28-32 Mb)...", flush=True)
    p07_a = p07_top_lwk[0]
    p07_sw1 = p07_east_carriers[0] if p07_east_carriers else "I18522.AG"
    p07_loc = build_pr_locus(3, 28_000_000, 32_000_000, [p07_a, "NA12878"], [], ["I14852.AG.TW", "I13870.AG", p07_sw1, "I18522.AG", "mota.DG", "ROQ3", "I13864.AG"])
    for p0_k, a1, a2, role in [
        (p07_a, "I14852.AG.TW", "I13870.AG", "target"),
        (p07_a, "I14852.AG.TW", p07_sw1, "target_east_afr"),
        (p07_a, "I14852.AG.TW", "mota.DG", "target_east_afr"),
        ("NA12878", "I14852.AG.TW", "I13870.AG", "neg_mod_control"),
        (p07_a, "I14852.AG.TW", "I13864.AG", "neg_anc_control"),
    ]:
        run_case("P07", f"P07_{p0_k}_{a1}_{a2}_PSS", role, "chr3_28_32Mb", p07_loc, "PSS", (p0_k, a1, a2), p0_k,
                 [SingleAllele(p07_loc["ancient"][a1]), SingleAllele(p07_loc["ancient"][a2])], pss_anc_pair=(a1, a2))

    # --- LOCUS 4: P14 chr8:12-16 Mb & 14-16 Mb (SB605 Norwich x I13865 Erfurt) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus P14 (chr8:12-16 Mb)...", flush=True)
    p14_a = p14_top_afr[0]
    p14_loc = build_pr_locus(8, 12_000_000, 16_000_000, [p14_a, "NA12878"], [], ["SB605.SG", "I13865.AG", "SB604.SG", "I13864.AG"])
    for wlab, sb in [("chr8_14_16Mb", (14_000_000, 16_000_000)), ("chr8_12_16Mb", (12_000_000, 16_000_000))]:
        for p0_k, a1, a2, role in [
            (p14_a, "SB605.SG", "I13865.AG", "target"),
            ("NA12878", "SB605.SG", "I13865.AG", "neg_mod_control"),
            (p14_a, "SB605.SG", "SB604.SG", "neg_anc_control"),
            (p14_a, "SB605.SG", "I13864.AG", "neg_anc_control"),
        ]:
            run_case("P14", f"P14_{p0_k}_{a1}_{a2}_PSS", role, wlab, p14_loc, "PSS", (p0_k, a1, a2), p0_k,
                     [SingleAllele(p14_loc["ancient"][a1]), SingleAllele(p14_loc["ancient"][a2])], sub_bp=sb, pss_anc_pair=(a1, a2))

    # --- LOCUS 5: P02 chr2:160-164 Mb (I14739 x I13864 Erfurt x West African GWD/MSL + Behar Egypt6/Lebanon7) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus P02 (chr2:160-164 Mb)...", flush=True)
    p02_loc = build_pr_locus(2, 160_000_000, 164_000_000, ["HG02861", "HG03567", "NA12878"], [], ["I14739.AG", "I13864.AG", "I13865.AG", "ROQ3"])
    for wlab, sb in [("chr2_160_163Mb", (160_000_000, 163_000_000)), ("chr2_160_164Mb", (160_000_000, 164_000_000))]:
        for p0_k, a1, a2, role in [
            ("HG02861", "I14739.AG", "I13864.AG", "target"),
            ("HG03567", "I14739.AG", "I13864.AG", "target"),
            ("NA12878", "I14739.AG", "I13864.AG", "neg_mod_control"),
            ("HG02861", "I14739.AG", "I13865.AG", "neg_anc_control"),
        ]:
            run_case("P02", f"P02_{p0_k}_{a1}_{a2}_PSS", role, wlab, p02_loc, "PSS", (p0_k, a1, a2), p0_k,
                     [SingleAllele(p02_loc["ancient"][a1]), SingleAllele(p02_loc["ancient"][a2])], sub_bp=sb, pss_anc_pair=(a1, a2))
    p02_behar = build_pr_locus(2, 160_000_000, 163_000_000, ["HG02861", "NA12878"], ["Egypt6", "Lebanon7"], ["I14739.AG", "I13865.AG"])
    for p0_k, b_iid, anc, role in [
        ("HG02861", "Egypt6", "I14739.AG", "target"),
        ("HG02861", "Lebanon7", "I14739.AG", "target"),
        ("NA12878", "Egypt6", "I14739.AG", "neg_mod_control"),
        ("HG02861", "Egypt6", "I13865.AG", "neg_anc_control"),
    ]:
        run_case("P02", f"P02_behar_{p0_k}_{b_iid}_{anc}_PDS", role, "chr2_160_163Mb_behar", p02_behar, "PDS",
                 (p0_k, b_iid, anc), p0_k, [UnphasedDiploid(p02_behar["behar"][b_iid]), SingleAllele(p02_behar["ancient"][anc])])

    # --- LOCUS 6: chr3p21.31 (46-48Mb, 49-52Mb, 46-52Mb — HGDP00672.DG hom + best 1000G carrier) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Locus chr3p21.31 (46-52 Mb)...", flush=True)
    c3p_a = c3p_top[0]
    c3p_loc = build_pr_locus(3, 46_000_000, 52_000_000, [c3p_a, "NA12878"], [],
                             ["I22852.AG", "R70.SG", "ROQ13", "KPN015.AG", "ROQ3", "I13864.AG"], include_hgdp672_p0=True)
    for wlab, sb, pairs in [
        ("chr3_46_48Mb", (46_000_000, 48_000_000), [
            ("HGDP00672.DG", "I22852.AG", "R70.SG", "target"),
            (c3p_a, "I22852.AG", "R70.SG", "target"),
            ("HGDP00672.DG", "I22852.AG", "KPN015.AG", "neg_unrelated_afr"),
            ("NA12878", "I22852.AG", "R70.SG", "neg_mod_control"),
            ("HGDP00672.DG", "I22852.AG", "I13864.AG", "neg_anc_control"),
        ]),
        ("chr3_49_52Mb", (49_000_000, 52_000_000), [
            ("HGDP00672.DG", "I22852.AG", "ROQ13", "target"),
            (c3p_a, "I22852.AG", "ROQ13", "target"),
            ("HGDP00672.DG", "I22852.AG", "KPN015.AG", "neg_unrelated_afr"),
            ("NA12878", "I22852.AG", "ROQ13", "neg_mod_control"),
            ("HGDP00672.DG", "I22852.AG", "ROQ3", "neg_anc_control"),
        ]),
    ]:
        for p0_k, a1, a2, role in pairs:
            run_case("chr3p21", f"chr3p21_{wlab}_{p0_k}_{a1}_{a2}_PSS", role, wlab, c3p_loc, "PSS", (p0_k, a1, a2), p0_k,
                     [SingleAllele(c3p_loc["ancient"][a1]), SingleAllele(c3p_loc["ancient"][a2])], sub_bp=sb, pss_anc_pair=(a1, a2))

    # --- LOCUS 7: NOVEL chr16p11 (32-36 Mb — SB676 x ROQ7 x I14852 x I14737) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Novel Locus chr16p11 (32-36 Mb)...", flush=True)
    c16_a = c16_top[0]
    c16_loc = build_pr_locus(16, 32_000_000, 36_000_000, [c16_a, "HG01174", "NA12878"], [], ["SB676.SG", "ROQ7", "I14852.AG.TW", "I14737.AG", "SB604.SG", "ROQ3"])
    for p0_k, a1, a2, role in [
        (c16_a, "SB676.SG", "ROQ7", "target_novel"),
        (c16_a, "SB676.SG", "I14852.AG.TW", "target_novel"),
        (c16_a, "SB676.SG", "I14737.AG", "target_novel"),
        ("HG01174", "SB676.SG", "ROQ7", "target_novel"),
        ("NA12878", "SB676.SG", "ROQ7", "neg_mod_control"),
        (c16_a, "SB676.SG", "SB604.SG", "neg_anc_control"),
    ]:
        run_case("NOVEL_chr16p11", f"chr16p11_{p0_k}_{a1}_{a2}_PSS", role, "chr16_32_36Mb", c16_loc, "PSS", (p0_k, a1, a2), p0_k,
                 [SingleAllele(c16_loc["ancient"][a1]), SingleAllele(c16_loc["ancient"][a2])], pss_anc_pair=(a1, a2))

    # --- LOCUS 8: NOVEL chr4:150.75 Mb Maghrebi (I14740 x I14847 x IAM/I22867/TAF014) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Novel Locus chr4:150.75 Mb (Maghrebi)...", flush=True)
    c4_a = c4_top[0]
    c4_loc = build_pr_locus(4, 149_000_000, 152_500_000, [c4_a, "HG00254", "NA12878"], [], ["I14740.SG", "I14847.SG", "IAM.4.plus.5.WGC.SG", "I22867.AG", "TAF014.AG", "I13864.AG"])
    for p0_k, a1, a2, role in [
        (c4_a, "I14740.SG", "I14847.SG", "target_novel_maghreb"),
        (c4_a, "I14740.SG", "I22867.AG", "target_novel_maghreb"),
        ("HG00254", "I14740.SG", "I14847.SG", "target_novel_maghreb"),
        ("NA12878", "I14740.SG", "I14847.SG", "neg_mod_control"),
        (c4_a, "I14740.SG", "I13864.AG", "neg_anc_control"),
    ]:
        run_case("NOVEL_chr4_150Mb", f"chr4_150Mb_{p0_k}_{a1}_{a2}_PSS", role, "chr4_149_152.5Mb", c4_loc, "PSS", (p0_k, a1, a2), p0_k,
                 [SingleAllele(c4_loc["ancient"][a1]), SingleAllele(c4_loc["ancient"][a2])], pss_anc_pair=(a1, a2))

    # --- LOCUS 9: NOVEL chr13:98 Mb Afro-Maghrebi (SB605 x ROQ2 x I13867) ---
    print(f"[{time.time()-t0:.1f}s]   [2B] Novel Locus chr13:98 Mb (Afro-Maghrebi)...", flush=True)
    c13_a = c13_top[0]
    c13_loc = build_pr_locus(13, 96_500_000, 100_000_000, [c13_a, "NA12878"], [], ["SB605.SG", "ROQ2", "I13867.AG", "SB604.SG", "ROQ3"])
    for p0_k, a1, a2, role in [
        (c13_a, "SB605.SG", "ROQ2", "target_novel_afromag"),
        (c13_a, "ROQ2", "I13867.AG", "target_novel_afromag"),
        ("NA12878", "SB605.SG", "ROQ2", "neg_mod_control"),
        (c13_a, "SB605.SG", "SB604.SG", "neg_anc_control"),
    ]:
        run_case("NOVEL_chr13_98Mb", f"chr13_98Mb_{p0_k}_{a1}_{a2}_PSS", role, "chr13_96.5_100Mb", c13_loc, "PSS", (p0_k, a1, a2), p0_k,
                 [SingleAllele(c13_loc["ancient"][a1]), SingleAllele(c13_loc["ancient"][a2])], pss_anc_pair=(a1, a2))

    eur_list_path.unlink(missing_ok=True)
    write_tsv(args.out_dir / "exp2b_phase_review.tsv", exp2b_rows)
    write_tsv(args.out_dir / "exp2b_raw_tv_diagnostics.tsv", exp2b_diag_rows)

    # Append Module 2 inputs to inputs.tsv (preserving Module 1 entries)
    in_path = args.out_dir / "inputs.tsv"
    existing_in = list(csv.DictReader(in_path.open(), delimiter="\t")) if in_path.exists() else []
    have_names = {r["name"] for r in existing_in}
    add_files = [
        ("khazar3_1-22.bim", Path(f"{args.khazar3_prefix}.bim"), "Behar/Tartu public diaspora panel"),
        ("integrated_call_samples_v3.20130502.ALL.panel", args.kg_panel, "1000 Genomes Phase 3 sample metadata"),
    ] + [(f"1000G_phase3/ALL.chr{c}.biallelic_snps.bcf", args.kg_bcf_dir / f"ALL.chr{c}.biallelic_snps.bcf", "1000 Genomes Phase 3 GRCh37 phased BCF") for c in sorted(want_chroms)]
    for nm, pth, src in add_files:
        if nm not in have_names:
            existing_in.append({"name": nm, "source": src, "bytes": pth.stat().st_size, "sha256": sha256_file(pth)})
    write_tsv(in_path, existing_in)

    # Summary print of key Exp 2B results
    neg_fp = [r for r in exp2b_rows if r["case_role"].startswith("neg_") and r["event_label"] in ("continuous", "phase_error")]
    print(f"\n[{time.time()-t0:.1f}s] Exp 2B complete: {len(exp2b_rows)} runs across {len({r['locus'] for r in exp2b_rows})} loci | negative-control FP={len(neg_fp)}", flush=True)
    for r in exp2b_rows:
        if r["config"] == "study40_replay":
            print(f"  [2B:s40] {r['locus']:16s} | {r['case_id']:48s} | {r['case_role']:18s} | elig={r['eligible']} tv={r['used_tv']:3d} | {r['event_label']:18s} | sp={r['sp_map']}({r['sp_map_prob']}) tv={r['sp_tv_map']}(sh={r['sp_tv_p_shared']}) fh_tv={r['fh_tv_map']}(sh={r['fh_tv_p_shared']}) bg={r['sp_p_bg']}", flush=True)


if __name__ == "__main__":
    main()
