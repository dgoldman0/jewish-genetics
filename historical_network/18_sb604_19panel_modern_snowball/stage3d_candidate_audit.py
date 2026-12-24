#!/usr/bin/env python3
"""Stage 3D (geekom, .venv_study3):
Audit every Stage 3B SUPPORTED_LOW_OH hit (all 81 non-root hits + 16 built-in medieval Jewish
root positive controls) and all Stage 3A BORDERLINE_LOW_OH paths with oh_ratio_tv < 0.45 on:
  1. Per-carrier GP >= 0.99 OH ratios across ALL defining locus carriers (worst_all, worst_tv).
  2. Non-overlapping 2-cM sub-bin template mismatch continuity (frac_bins_low < 0.65,
     max_2cm_bin_ratio, longest_contiguous_low_cm) to distinguish full-locus IBD1 tracts from
     short 2-4 cM LD/centromeric blocks.
  3. Continuous 2-state IBD1 HMM posterior span (all SNPs and transversions alone) against
     each defining carrier across the chromosome on all called map.npz sites within
     [start_cm - 15, end_cm + 15] (using locked historical_screen.model).
"""
from __future__ import annotations

import argparse
import csv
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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def unpack_subset(packed: np.ndarray, row_idx: np.ndarray, loci: np.ndarray) -> np.ndarray:
    return ((packed[row_idx[:, None], loci // 4] >> (6 - 2 * (loci % 4)).astype(np.uint8)) & 3)


def hmm_span(cm: np.ndarray, mis: np.ndarray, e0: np.ndarray, model_fn, lo_cm: float, hi_cm: float) -> tuple[float, float, float]:
    """Run locked 2-state IBD1 forward-backward HMM and compute gain, max_post_in, and span_cm_in (post >= 0.5)."""
    if len(cm) < 30:
        return 0.0, 0.0, 0.0
    gain, prob = model_fn(cm, mis, e0)
    in_m = (cm >= lo_cm) & (cm <= hi_cm)
    if not in_m.any():
        return float(gain), 0.0, 0.0
    p_in = prob[in_m]
    cm_in = cm[in_m]
    hi_m = p_in >= 0.5
    if not hi_m.any():
        return float(gain), float(p_in.max()), 0.0
    # Longest contiguous run >= 0.5 inside [lo_cm, hi_cm]
    best_cm = 0.0
    start_i = None
    for i, flag in enumerate(hi_m):
        if flag and start_i is None:
            start_i = i
        elif not flag and start_i is not None:
            best_cm = max(best_cm, float(cm_in[i - 1] - cm_in[start_i]))
            start_i = None
    if start_i is not None:
        best_cm = max(best_cm, float(cm_in[-1] - cm_in[start_i]))
    # Total cM covered by post >= 0.5 (sum of adjacent step gaps)
    if len(cm_in) > 1:
        step = np.diff(cm_in)
        tot_cm = float(step[(hi_m[:-1] & hi_m[1:])].sum())
    else:
        tot_cm = 0.0
    return float(gain), float(p_in.max()), max(best_cm, tot_cm)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--repo-snap", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--mjh-npz", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    args = ap.parse_args()

    work_prep = args.work / "prepared"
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

    with np.load(args.work / "packed_6089_mjh.npz", allow_pickle=False) as zp:
        ids_6089 = [str(x) for x in zp["genetic_id"]]
        packed = np.ascontiguousarray(zp["packed_mat"])
    id_to_idx = {g: i for i, g in enumerate(ids_6089)}

    with np.load(args.mjh_npz, allow_pickle=False) as zmjh:
        chrom_grid = zmjh["chrom"].astype(np.int32)
        bp_grid = zmjh["bp37"].astype(np.int32)
    with np.load(work_prep / "map.npz", allow_pickle=False) as zm:
        cm_grid = zm["cm"].astype(np.float64)
        q_grid = zm["q"].astype(np.float64)
        tv_grid = zm["tv"].astype(bool)

    aadr_snp = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    pos_2m_alleles = {}
    with aadr_snp.open("r", encoding="utf8") as f:
        for line in f:
            p = line.split()
            if p[1].isdigit() and 1 <= int(p[1]) <= 22:
                pos_2m_alleles[(int(p[1]), int(p[3]))] = (p[4], p[5])
    pos_mjh_alleles = {
        (int(c), int(b)): (i, *pos_2m_alleles[(int(c), int(b))])
        for i, (c, b) in enumerate(zip(chrom_grid.tolist(), bp_grid.tolist()))
    }

    # Load all Stage 3B SUPPORTED_LOW_OH rows (81 nonroot + 16 root controls)
    h3b = read_tsv(args.out / "stage3b_consensus_snowball_hits.tsv")
    loci_meta = {r["locus_id"]: r for r in read_tsv(args.out / "stage3b_consensus_loci.tsv")}
    sel_3b = [r for r in h3b if r["oh_verdict"] == "SUPPORTED_LOW_OH"]

    # Also collect unique Stage 3A BORDERLINE_LOW_OH with oh_ratio_tv < 0.45
    p3a = read_tsv(args.out / "stage3a_snowball_paths.tsv")
    seen_3a = set()
    sel_3a = []
    for r in p3a:
        if r["oh_verdict"] == "BORDERLINE_LOW_OH" and float(r["oh_ratio_tv"]) < 0.45:
            k = (r["root_id"], r["target_id"], r["chrom"], r["start_cm"], r["end_cm"])
            if k not in seen_3a:
                seen_3a.add(k)
                sel_3a.append(r)

    needed_chrs = sorted({int(r["chrom"]) for r in sel_3b} | {int(r["chrom"]) for r in sel_3a})
    h5_cache = {}
    for ch in needed_chrs:
        with h5py.File(args.h5_dir / f"ch{ch}.h5", "r") as f:
            samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
            pos = f["variants/POS"][:].astype(np.int32)
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/ALT"][:]])
            gp = f["calldata/GP"][:]
        mi, hi, fl = [], [], []
        for idx_h, bp_v in enumerate(pos):
            hit = pos_mjh_alleles.get((ch, int(bp_v)))
            if hit is None:
                continue
            m_i, a1, a2 = hit
            rv, av = ref[idx_h], alt[idx_h]
            if (a1, a2) == (rv, av):
                mi.append(m_i); hi.append(idx_h); fl.append(True)
            elif (a1, a2) == (av, rv):
                mi.append(m_i); hi.append(idx_h); fl.append(False)
        mi = np.array(mi, dtype=np.int32)
        hi = np.array(hi, dtype=np.int32)
        fl = np.array(fl, dtype=bool)
        gp_sub = gp[hi]
        gt = gp_sub.argmax(axis=2).astype(np.uint8)
        gt = np.where(fl[:, None], 2 - gt, gt).astype(np.uint8)
        gt[gp_sub.max(axis=2) < 0.99] = 3
        h5_cache[ch] = ({s: i for i, s in enumerate(samps)}, mi, np.ascontiguousarray(gt.T))

    out_rows = []
    # 1. Audit Stage 3B rows
    for r in sel_3b:
        ch = int(r["chrom"])
        lm = loci_meta[r["locus_id"]]
        b0, b1 = int(lm["start_bp"]), int(lm["end_bp"])
        c0, c1 = float(r["start_cm"]), float(r["end_cm"])
        mems = r["members"].split(",")
        smap, mi, gt_a1 = h5_cache[ch]
        bp_al, cm_al, q_al, tv_al = bp_grid[mi], cm_grid[mi], q_grid[mi], tv_grid[mi]

        ti = id_to_idx[r["target_id"]]
        targ_raw = unpack_subset(packed, np.array([ti], dtype=np.int32), mi)[0]

        # Build consensus forced template inside [b0, b1]
        in_loc = (bp_al >= b0) & (bp_al <= b1) & (q_al >= 0.05) & (q_al <= 0.95)
        mem_h5 = [smap[H5_ALIAS.get(m, m)] for m in mems]
        g_mem = gt_a1[np.array(mem_h5, dtype=np.int32)]

        # Worst-carrier OH ratio across ALL defining carriers (both all & tv)
        worst_all = 0.0
        worst_tv = 0.0
        min_hmm_all_cm = 999.0
        min_hmm_tv_cm = 999.0
        min_hmm_tv_gain = 999.0
        flank = (cm_al >= c0 - 15.0) & (cm_al <= c1 + 15.0) & (q_al >= 0.05) & (q_al <= 0.95)
        for mhi in mem_h5:
            rgt = gt_a1[mhi]
            hom = ((rgt == 0) | (rgt == 2)) & ((targ_raw == 0) | (targ_raw == 2))
            oh = hom & (rgt != targ_raw)
            in_m = (bp_al >= b0) & (bp_al <= b1)
            out_m = (bp_al < b0 - 5_000_000) | (bp_al > b1 + 5_000_000)
            in_r = (oh & in_m).sum() / max(1, (hom & in_m).sum())
            out_r = (oh & out_m).sum() / max(1, (hom & out_m).sum())
            in_tr = (oh & tv_al & in_m).sum() / max(1, (hom & tv_al & in_m).sum())
            out_tr = (oh & tv_al & out_m).sum() / max(1, (hom & tv_al & out_m).sum())
            worst_all = max(worst_all, float(in_r / max(1e-9, out_r)))
            worst_tv = max(worst_tv, float(in_tr / max(1e-9, out_tr)))

            # Continuous IBD1 HMM on flank [c0-15, c1+15] using diploid root homozygous allele vs pseudohaploid target
            # At homozygous root allele a in {0, 1}: mismatch = (y != a), e0 = (1-q) if a==1 else q!
            use_h = flank & hom
            a_bin = (rgt[use_h] == 2).astype(np.float64)
            y_bin = (targ_raw[use_h] == 2).astype(np.float64)
            q_u = q_al[use_h]
            cm_u = cm_al[use_h]
            tv_u = tv_al[use_h]
            mis_u = np.abs(a_bin - y_bin)
            e0_u = np.where(a_bin == 1.0, 1.0 - q_u, q_u)
            _, _, sp_all = hmm_span(cm_u, mis_u, e0_u, hscreen.model, c0, c1)
            g_tv, _, sp_tv = hmm_span(cm_u[tv_u], mis_u[tv_u], e0_u[tv_u], hscreen.model, c0, c1)
            min_hmm_all_cm = min(min_hmm_all_cm, sp_all)
            min_hmm_tv_cm = min(min_hmm_tv_cm, sp_tv)
            min_hmm_tv_gain = min(min_hmm_tv_gain, g_tv)

        # 2-cM non-overlapping sub-bin template continuity
        g_loc = g_mem[:, in_loc]
        called_all = (g_loc < 3).all(axis=0)
        hz = (g_loc == 0).any(axis=0)
        ht = (g_loc == 2).any(axis=0)
        conf = called_all & hz & ht
        tpl = np.where(~called_all | conf, 3, np.where(hz, 0, np.where(ht, 2, 1)))
        forced = (tpl == 0) | (tpl == 2)
        t_loc = targ_raw[in_loc][forced]
        tpl_f = tpl[forced]
        q_f = q_al[in_loc][forced]
        cm_f = cm_al[in_loc][forced]
        e0_f = np.where(tpl_f == 2, 1.0 - q_f, q_f)
        vld_f = (t_loc == 0) | (t_loc == 2)
        mis_f = (t_loc != tpl_f).astype(np.float64)

        edges = np.arange(c0, c1 + 0.001, 2.0)
        if len(edges) < 2 or c1 - edges[-1] > 0.5:
            edges = np.append(edges, c1)
        bin_ratios = []
        for bi in range(len(edges) - 1):
            bm = vld_f & (cm_f >= edges[bi]) & (cm_f <= edges[bi + 1])
            if bm.sum() >= 25:
                exp_b = float(e0_f[bm].mean())
                obs_b = float(mis_f[bm].mean())
                bin_ratios.append(obs_b / max(1e-9, exp_b))
        n_bins = len(bin_ratios)
        n_low = sum(1 for x in bin_ratios if x < 0.65)
        max_bin_r = max(bin_ratios) if bin_ratios else 9.99

        # Classification: TRUE_CONTINUOUS_TRACT requires:
        #   - locus >= 8 cM AND min_hmm_all_cm >= 7.0 AND min_hmm_tv_cm >= 4.0 AND min_hmm_tv_gain > 0
        #   - worst_carrier_oh_ratio_all < 0.65 AND worst_carrier_oh_ratio_tv < 0.65
        #   - all 2-cM bins supported or >= 80% of 2-cM bins < 0.65
        L_cm = c1 - c0
        is_cont = (
            L_cm >= 8.0 and min_hmm_all_cm >= 7.0 and min_hmm_tv_cm >= 4.0 and min_hmm_tv_gain > 1.0
            and worst_all < 0.65 and worst_tv < 0.65 and n_bins >= 3 and (n_low / max(1, n_bins)) >= 0.8
        )
        out_rows.append(dict(
            stage="3B", hit_role=r["hit_role"], locus_id=r["locus_id"], chrom=ch,
            start_cm=round(c0, 3), end_cm=round(c1, 3), length_cm=round(L_cm, 2),
            carriers=",".join(mems), target_id=r["target_id"], target_panel=r["target_panel"],
            target_ce=r["target_ce"], target_site=r["target_site"],
            best_oh_all=r["best_carrier_oh_ratio_all"], best_oh_tv=r["best_carrier_oh_ratio_tv"],
            worst_oh_all=round(worst_all, 4), worst_oh_tv=round(worst_tv, 4),
            n_2cm_bins=n_bins, bins_low_lt065=n_low, max_2cm_bin_ratio=round(max_bin_r, 3),
            min_hmm_all_cm=round(min_hmm_all_cm, 2), min_hmm_tv_cm=round(min_hmm_tv_cm, 2),
            min_hmm_tv_gain=round(min_hmm_tv_gain, 2),
            continuity_verdict="CONTINUOUS_ALL_CARRIER_TRACT" if is_cont else "SHORT_LD_OR_SINGLE_CARRIER",
        ))

    # 2. Audit Stage 3A borderline rows (oh_ratio_tv < 0.45)
    for r in sel_3a:
        ch = int(r["chrom"])
        b0, b1 = int(r["start_bp"]), int(r["end_bp"])
        c0, c1 = float(r["start_cm"]), float(r["end_cm"])
        rid = r["root_id"]
        smap, mi, gt_a1 = h5_cache[ch]
        bp_al, cm_al, q_al, tv_al = bp_grid[mi], cm_grid[mi], q_grid[mi], tv_grid[mi]
        ti = id_to_idx[r["target_id"]]
        targ_raw = unpack_subset(packed, np.array([ti], dtype=np.int32), mi)[0]
        rgt = gt_a1[smap[H5_ALIAS.get(rid, rid)]]
        hom = ((rgt == 0) | (rgt == 2)) & ((targ_raw == 0) | (targ_raw == 2))
        flank = (cm_al >= c0 - 15.0) & (cm_al <= c1 + 15.0) & (q_al >= 0.05) & (q_al <= 0.95) & hom
        a_bin = (rgt[flank] == 2).astype(np.float64)
        y_bin = (targ_raw[flank] == 2).astype(np.float64)
        q_u, cm_u, tv_u = q_al[flank], cm_al[flank], tv_al[flank]
        mis_u = np.abs(a_bin - y_bin)
        e0_u = np.where(a_bin == 1.0, 1.0 - q_u, q_u)
        _, _, sp_all = hmm_span(cm_u, mis_u, e0_u, hscreen.model, c0, c1)
        g_tv, _, sp_tv = hmm_span(cm_u[tv_u], mis_u[tv_u], e0_u[tv_u], hscreen.model, c0, c1)

        in_hom = (bp_al >= b0) & (bp_al <= b1) & (q_al >= 0.05) & (q_al <= 0.95) & hom
        edges = np.arange(c0, c1 + 0.001, 2.0)
        a_in = (rgt[in_hom] == 2).astype(np.float64)
        y_in = (targ_raw[in_hom] == 2).astype(np.float64)
        e0_in = np.where(a_in == 1.0, 1.0 - q_al[in_hom], q_al[in_hom])
        mis_in = np.abs(a_in - y_in)
        cm_in = cm_al[in_hom]
        bin_ratios = []
        for bi in range(len(edges) - 1):
            bm = (cm_in >= edges[bi]) & (cm_in <= edges[bi + 1])
            if bm.sum() >= 25:
                bin_ratios.append(float(mis_in[bm].mean()) / max(1e-9, float(e0_in[bm].mean())))
        n_bins = len(bin_ratios)
        n_low = sum(1 for x in bin_ratios if x < 0.65)
        max_bin_r = max(bin_ratios) if bin_ratios else 9.99
        is_cont = (sp_all >= 7.0 and sp_tv >= 4.0 and g_tv > 1.0 and n_bins >= 3 and (n_low / max(1, n_bins)) >= 0.8)
        out_rows.append(dict(
            stage="3A", hit_role="nonroot_borderline", locus_id=f"{r['seed']}_{rid}", chrom=ch,
            start_cm=round(c0, 3), end_cm=round(c1, 3), length_cm=round(c1 - c0, 2),
            carriers=rid, target_id=r["target_id"], target_panel=r["target_panel"],
            target_ce=r["target_ce"], target_site=r["target_site"],
            best_oh_all=r["oh_ratio_all"], best_oh_tv=r["oh_ratio_tv"],
            worst_oh_all=r["oh_ratio_all"], worst_oh_tv=r["oh_ratio_tv"],
            n_2cm_bins=n_bins, bins_low_lt065=n_low, max_2cm_bin_ratio=round(max_bin_r, 3),
            min_hmm_all_cm=round(sp_all, 2), min_hmm_tv_cm=round(sp_tv, 2),
            min_hmm_tv_gain=round(g_tv, 2),
            continuity_verdict="CONTINUOUS_ALL_CARRIER_TRACT" if is_cont else "SHORT_LD_OR_SINGLE_CARRIER",
        ))

    out_rows.sort(key=lambda r: (
        0 if r["continuity_verdict"] == "CONTINUOUS_ALL_CARRIER_TRACT" else 1,
        0 if r["hit_role"] != "jewish_root_ctrl" else 1,
        -r["min_hmm_all_cm"], -r["min_hmm_tv_cm"],
    ))
    write_tsv(args.out / "stage3d_candidate_continuity_audit.tsv", out_rows)

    # 3. Quantitative specificity benchmark on the top Stage 3B lead (chr8:122-132 cM Consensus(I14850+I14853))
    #    and top Stage 3A borderline lead (chr4:21-33 cM ROQ7 x SZK-180.SG against direct Bray carriers)
    manifest_map = {r["genetic_id"]: r for r in read_tsv(args.work / "cohort_manifest.tsv")}
    spec_rows = []
    if 8 in h5_cache:
        smap8, mi8, gt8 = h5_cache[8]
        cm8, q8, tv8 = cm_grid[mi8], q_grid[mi8], tv_grid[mi8]
        g50, g53 = gt8[smap8["I14850.AG"]], gt8[smap8["I14853.AG"]]
        cal8 = (g50 < 3) & (g53 < 3)
        hz8 = (g50 == 0) | (g53 == 0)
        ht8 = (g50 == 2) | (g53 == 2)
        tpl8 = np.where(~cal8 | (hz8 & ht8), 3, np.where(hz8, 0, np.where(ht8, 2, 1)))
        in8 = (cm8 >= 122.0) & (cm8 <= 132.0) & (q8 >= 0.05) & (q8 <= 0.95) & ((tpl8 == 0) | (tpl8 == 2))
        l8, t8, q8_l, tv8_l = mi8[in8], tpl8[in8], q8[in8], tv8[in8]
        e0_8 = np.where(t8 == 2, 1.0 - q8_l, q8_l)
        all_ix = np.arange(len(ids_6089), dtype=np.int32)
        raw8 = unpack_subset(packed, all_ix, l8)
        v8 = (raw8 == 0) | (raw8 == 2)
        m8 = v8 & (raw8 != t8[None, :])
        n8 = v8.sum(1)
        ntv8 = (v8 & tv8_l[None, :]).sum(1)
        exp8 = v8 @ e0_8
        exptv8 = (v8 & tv8_l[None, :]) @ e0_8
        z8 = (exp8 - m8.sum(1)) / np.sqrt(np.maximum(1e-9, v8 @ (e0_8 * (1.0 - e0_8))))
        ztv8 = (exptv8 - (m8 & tv8_l[None, :]).sum(1)) / np.sqrt(np.maximum(1e-9, (v8 & tv8_l[None, :]) @ (e0_8 * (1.0 - e0_8))))
        ok8 = (n8 >= 200) & (ntv8 >= 40)
        ok8[id_to_idx["I14850.AG"]] = False
        ok8[id_to_idx["I14853.AG"]] = False
        cix8 = np.flatnonzero(ok8)
        ord8 = cix8[np.argsort(-z8[cix8])]
        for rk, i_p in enumerate(ord8[:15], 1):
            gid = ids_6089[int(i_p)]
            mm = manifest_map[gid]
            spec_rows.append(dict(
                audit_group="chr8_122_132_consensus_rank",
                rank_or_seed=str(rk),
                total_tested=len(cix8),
                target_id=gid,
                panel="jewish_roots_31" if mm["is_jewish_root"] == "1" else mm["primary_nonjewish_panel"],
                mean_ce=mm["mean_ce"],
                site=mm["site"],
                n_all=int(n8[i_p]),
                n_tv=int(ntv8[i_p]),
                ratio_all=round(float(m8[i_p].sum() / max(1e-9, exp8[i_p])), 4),
                z_all=round(float(z8[i_p]), 3),
                ratio_tv=round(float((m8[i_p] & tv8_l).sum() / max(1e-9, exptv8[i_p])), 4),
                z_tv=round(float(ztv8[i_p]), 3),
                note="I30932.TW_top_Stage3B_lead" if gid == "I30932.TW" else "unrelated_background_peer",
            ))

    # ROQ7 x SZK-180.SG modern Bray carrier concordance across direct chr4:21-33 cM seeds
    with np.load(work_prep / "BB.npz", allow_pickle=False) as zbb:
        bb_loc, bb_g, bb_p, bb_tv = zbb["loc"].astype(np.int32), zbb["g"], zbb["p"], zbb["tv"].astype(bool)
    s3hits = [
        r for r in read_tsv(args.work / "stage3a_root_seed_hits.tsv")
        if r["root_id"] == "ROQ7" and int(r["chrom"]) == 4
        and float(r["end_cm"]) >= 23.0 and float(r["start_cm"]) <= 31.0
        and r["a"].startswith("B") and r["b"].startswith("B")
    ]
    bm4 = (chrom_grid[bb_loc] == 4) & (cm_grid[bb_loc] >= 21.0) & (cm_grid[bb_loc] <= 33.0)
    for sh in s3hits:
        ia, ib = int(sh["a"][1:]), int(sh["b"][1:])
        ga, gb = bb_g[ia, bm4], bb_g[ib, bm4]
        mod_ok = (ga < 3) & (gb < 3) & (ga + gb != 2)
        mod_f = np.where(ga + gb > 2, 2, 0).astype(np.uint8)[mod_ok]
        loc_m = bb_loc[bm4][mod_ok]
        tv_m = bb_tv[bm4][mod_ok]
        p_m = bb_p[bm4][mod_ok]
        e0_m = np.where(mod_f == 2, 1.0 - p_m, p_m)
        r_raw = unpack_subset(packed, np.array([id_to_idx["ROQ7"], id_to_idx["SZK-180.SG"]], dtype=np.int32), loc_m)
        v_roq = (r_raw[0] == 0) | (r_raw[0] == 2)
        v_szk = (r_raw[1] == 0) | (r_raw[1] == 2)
        roq_r = (r_raw[0][v_roq] != mod_f[v_roq]).mean() / max(1e-9, e0_m[v_roq].mean())
        szk_r = (r_raw[1][v_szk] != mod_f[v_szk]).mean() / max(1e-9, e0_m[v_szk].mean())
        szk_tv = (r_raw[1][v_szk & tv_m] != mod_f[v_szk & tv_m]).mean() / max(1e-9, e0_m[v_szk & tv_m].mean())
        spec_rows.append(dict(
            audit_group="chr4_21_33_szk180_vs_bray_seeds",
            rank_or_seed=f"{sh['seed']}:{sh['a']}x{sh['b']}",
            total_tested=len(s3hits),
            target_id="SZK-180.SG",
            panel="carpathian_migration",
            mean_ce="675.0",
            site="Szeged-Kundomb",
            n_all=int(v_szk.sum()),
            n_tv=int((v_szk & tv_m).sum()),
            ratio_all=round(float(szk_r), 4),
            z_all=round(float(roq_r), 4),  # stores ROQ7 reference mismatch/e0 ratio for direct comparison
            ratio_tv=round(float(szk_tv), 4),
            z_tv=0.0,
            note=f"ROQ7_mis_ratio={roq_r:.3f}_vs_SZK180_mis_ratio={szk_r:.3f}_tv={szk_tv:.3f}",
        ))
    write_tsv(args.out / "stage3d_top_lead_specificity.tsv", spec_rows)

    for role in ("jewish_root_ctrl", "nonroot_candidate", "nonroot_borderline"):
        sub = [x for x in out_rows if x["hit_role"] == role]
        cont = [x for x in sub if x["continuity_verdict"] == "CONTINUOUS_ALL_CARRIER_TRACT"]
        print(f"Role={role:20s}: total={len(sub):3d} | CONTINUOUS_ALL_CARRIER_TRACT={len(cont):2d}", flush=True)
        for x in cont:
            print(
                f"  PASS [{x['stage']}] {x['locus_id']:28s} chr{x['chrom']:>2d}:{x['start_cm']}-{x['end_cm']} ({x['length_cm']}cM) | "
                f"{x['target_panel']:20s} {x['target_id']:14s} ({x['target_ce']} {x['target_site'][:24]}) | "
                f"worstOH={x['worst_oh_all']}/{x['worst_oh_tv']} bins={x['bins_low_lt065']}/{x['n_2cm_bins']}(max={x['max_2cm_bin_ratio']}) | "
                f"hmm={x['min_hmm_all_cm']}/{x['min_hmm_tv_cm']}cM tvGain={x['min_hmm_tv_gain']}",
                flush=True,
            )


if __name__ == "__main__":
    main()
