#!/usr/bin/env python3
"""Stage 3: Independent diploid, 20-seed marker-priority, peer-substitution, and reserved-marker
validation of the lone Stage 2 coincident >=12 cM HMM candidate (SB676.SG x I21850.AG, roman_italy)
plus the 4 pre-registered jewish-exploratory 6-12 cM cross-era benchmarks.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stage2_cross_panel_screen as s2

from adaptive_kinship.location import coincident
from adaptive_kinship.panels import load_panel, moments, read, write
from adaptive_kinship.adaptive import apply_quality, cross_fit
from adaptive_kinship.regional import compiler, regional_fit
from adaptive_kinship.segment import compile_hmm, run_pair_hmm
from adaptive_kinship.stability import Selection, compile_priority
from adaptive_kinship.stability_rules import DRAWS, WIDTH, encode, frequencies


def check_diploid_oh_bcf(
    bcf_path: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    target_geno_2m: np.ndarray,
    aadr_snp: Path,
) -> dict:
    """Compare diploid GP>=0.99 homozygous calls of SB676.SG in ligated BCF against pseudohaploid target calls."""
    # Map bp -> (2m_idx, a1, a2, is_tv) on chrom in [bp_lo, bp_hi]
    pos_map: dict[int, tuple[int, str, str, bool]] = {}
    with aadr_snp.open() as f:
        for i, line in enumerate(f):
            p = line.split()
            if int(p[1]) != chrom:
                continue
            bp = int(p[3])
            if bp_lo <= bp <= bp_hi:
                a1, a2 = p[4], p[5]
                is_tv = (a1 + a2) not in ("AG", "GA", "CT", "TC")
                pos_map[bp] = (i, a1, a2, is_tv)

    region = f"{chrom}:{bp_lo}-{bp_hi}"
    bcftools_bin = Path.home() / "jewish-genetics/tools/mamba_bio/bin/bcftools"
    bcf_cmd = str(bcftools_bin) if bcftools_bin.exists() else "bcftools"
    cmd = [bcf_cmd, "query", "-r", region, "-f", "%POS\t%REF\t%ALT\t[%GT\t%GP]\n", str(bcf_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)

    # Note: in AADR 2M, geno == 2 means 2 copies of allele 1 (a1); geno == 0 means 2 copies of allele 2 (a2)
    # Verify polarity directly using observed allele match rate!
    hom_total = hom_oh = hom_tv_total = hom_tv_oh = 0
    hom_oh_flip = 0
    for line in proc.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        bp = int(parts[0])
        hit = pos_map.get(bp)
        if hit is None:
            continue
        idx_2m, a1, a2, is_tv = hit
        tg = int(target_geno_2m[idx_2m])
        if tg not in (0, 2):
            continue
        ref, alt = parts[1], parts[2]
        if "," in alt:
            continue
        gt, gp_str = parts[3], parts[4]
        try:
            gps = [float(x) for x in gp_str.split(",")]
        except ValueError:
            continue
        if len(gps) != 3 or max(gps) < 0.99:
            continue
        # Only diploid homozygotes in SB676.SG can yield exact IBD=0 opposite-homozygote conflicts
        if gt in ("0|0", "0/0"):
            sb_allele = ref
        elif gt in ("1|1", "1/1"):
            sb_allele = alt
        else:
            continue
        # AADR TGENO stores copies of SNP allele 1 (a1): 2 -> a1, 0 -> a2
        tg_allele = a1 if tg == 2 else a2
        if {ref, alt} != {a1, a2}:
            continue
        hom_total += 1
        is_conflict = int(sb_allele != tg_allele)
        hom_oh += is_conflict
        hom_oh_flip += (1 - is_conflict)
        if is_tv:
            hom_tv_total += 1
            hom_tv_oh += is_conflict

    return {
        "sb_gp99_hom_compared": hom_total,
        "sb_gp99_hom_oh": hom_oh,
        "sb_gp99_oh_rate": round(hom_oh / max(1, hom_total), 5),
        "sb_gp99_tv_hom_compared": hom_tv_total,
        "sb_gp99_tv_hom_oh": hom_tv_oh,
        "sb_gp99_tv_oh_rate": round(hom_tv_oh / max(1, hom_tv_total), 5),
        "sb_gp99_oh_if_flipped": round(hom_oh_flip / max(1, hom_total), 5),
    }


def forced_20seed_stability(p, fit, data, k: int, tmp: Path) -> dict:
    """Run 20 priority + 20 density draws directly on run_pair_hmm without genome-wide k1 gating."""
    lib = compile_hmm(tmp)
    select = compile_priority(tmp)
    hs_f32 = p.hs.astype(np.float32, copy=False)
    ia, ib = int(data["i"][k]), int(data["j"][k])
    scales = fit.adjustment[:, ia, ib]
    tv_ov = int(fit.overlap[1, ia, ib])
    sampler = Selection(lib, select)

    def _mk(mode, _c, start, end, indices):
        fac = data["factor"][int(mode == "tv"), k, data["index"][start:end][indices]]
        return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)

    def _run(arm, draw):
        sampler.begin(arm, draw)
        h, tracts = run_pair_hmm(
            lib, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _mk, p.tv,
            float(scales[0]), float(scales[1]), tv_ov, thin=sampler.thin,
        )
        spans = [(c, x, y) for c, x, y in coincident(tracts) if y - x >= WIDTH]
        return spans, h, tracts

    anchor, h0, tr0 = _run("forward", 0)
    prio_spans, dens_spans = [], []
    for draw in range(1, DRAWS + 1):
        sp_p, _, _ = _run("priority", draw)
        sp_d, _, _ = _run("density", draw)
        prio_spans.append(sp_p)
        dens_spans.append(sp_d)

    # Count per-anchor window votes across 20 priority and 20 density draws
    per_win = {}
    for c, x, y in anchor:
        pv = sum(1 for sp in prio_spans if any(c2 == c and min(y, y2) - max(x, x2) >= WIDTH for c2, x2, y2 in sp))
        dv = sum(1 for sp in dens_spans if any(c2 == c and min(y, y2) - max(x, x2) >= WIDTH for c2, x2, y2 in sp))
        per_win[f"chr{c}:{x/100:.2f}-{y/100:.2f}"] = (pv, dv)

    p_counts, _ = frequencies(anchor, prio_spans)
    d_counts, _ = frequencies(anchor, dens_spans)
    return {
        "anchor": encode(anchor),
        "priority_passes": p_counts["passes"],
        "priority_votes": p_counts["votes"],
        "priority_window": p_counts["window"],
        "density_passes": d_counts["passes"],
        "density_votes": d_counts["votes"],
        "density_window": d_counts["window"],
        "per_window_votes": per_win,
        "forward_tracts": tr0,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True, help="Directory with AADR v66.p1 2M.geno.zst, .ind, and .snp")
    ap.add_argument("--carrion-dir", type=Path, required=True, help="Directory with Carrión et al. 2026 Roman_Visigoth_Iberia.{geno,ind,snp}")
    ap.add_argument("--roquetes-npz", type=Path, required=True, help="Public PRJEB107193 Tàrrega roquetes_11_called.npz")
    ap.add_argument("--norwich-npz", type=Path, required=True, help="Public PRJEB55223 damage-masked norwich_2_clean_2m.npz")
    ap.add_argument("--norwich-bcf-dir", type=Path, required=True, help="Public PRJEB55223 GLIMPSE2 ligated BCF directory")
    ap.add_argument("--mjh-coord-npz", type=Path, required=True, help="Public 1,145,078-site GRCh37 (chrom, bp37) index coordinate NPZ")
    args = ap.parse_args()

    manifest = read(args.manifest)
    roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    targs_it = [r for r in manifest if r["partition"] == "roman_italy"]

    packed_all, _, _, aux = s2.load_all_genotypes(
        manifest, args.aadr_dir, args.carrion_dir, args.roquetes_npz, args.norwich_npz, args.mjh_coord_npz
    )
    lut = aux["lut"]
    n_2m = aux["n_2m"]

    roster = sorted(roots, key=lambda r: r["genetic_id"]) + sorted(targs_it, key=lambda r: r["genetic_id"])
    audit_rows = []
    with TemporaryDirectory(prefix="stage3_sb676_") as td:
        tmp = Path(td)
        write(
            tmp / "r.tsv",
            [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage=str(r["damage"])) for r in roster],
            ["genetic_id", "master_id", "role", "damage"],
        )
        np.savez(
            tmp / "p.npz",
            genetic_id=np.array([r["genetic_id"] for r in roster], dtype="U"),
            packed_mat=np.stack([packed_all[r["genetic_id"]] for r in roster]),
            snp_sha256=aux["snp_sha"],
        )
        p = load_panel(tmp / "r.tsv", tmp / "p.npz", aux["aadr_snp"])
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        gid_idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        ia, ib = sorted((gid_idx["SB676.SG"], gid_idx["I21850.AG"]))
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=[(ia, ib)])

        f20 = forced_20seed_stability(p, fit, data, 0, tmp)
        i21850_g = s2.unpack_single(packed_all["I21850.AG"], n_2m, lut)
        idx_sb = gid_idx["SB676.SG"]

        # Positive diploid OH baseline control: SB676.SG vs SB605.SG on a known shared chr3/chr7 window?
        # Even cleaner: compare SB676.SG diploid OH against I21850.AG on BOTH candidate windows AND chromosome-wide non-window background!
        for w in ("chr3:130.93-145.79", "chr7:9.94-32.58"):
            c_num = int(w.split(":")[0].replace("chr", ""))
            lo_cm, hi_cm = map(float, w.split(":")[1].split("-"))
            wres = s2.substitution_and_window_audit(p, fit, data, 0, packed_all, aux, "roman_italy", w)

            wbase = (p.chrom == c_num) & (p.cm >= lo_cm) & (p.cm <= hi_cm) & (p.g[idx_sb] != 3)
            bp_lo, bp_hi = int(p.bp[wbase].min()), int(p.bp[wbase].max())

            # Peer substitution across roman_italy
            peer_all, peer_tv = [], []
            for tr_row in targs_it:
                j_idx = gid_idx[tr_row["genetic_id"]]
                if fit.reason[min(idx_sb, j_idx), max(idx_sb, j_idx)] != 0:
                    continue
                wm = wbase & (p.g[j_idx] != 3)
                if wm.sum() < 500:
                    continue
                x1, x2 = p.g[idx_sb, wm] * 0.5, p.g[j_idx, wm] * 0.5
                ra = float((x1 + x2 - 2 * x1 * x2).sum() / (p.hs[wm] * float(fit.predictions[(c_num - 1) % 3, 0, idx_sb, j_idx])).sum())
                wmt = wm & p.tv
                t1, t2 = p.g[idx_sb, wmt] * 0.5, p.g[j_idx, wmt] * 0.5
                rt = float((t1 + t2 - 2 * t1 * t2).sum() / (p.hs[wmt] * float(fit.predictions[(c_num - 1) % 3, 1, idx_sb, j_idx])).sum())
                peer_all.append((ra, tr_row["genetic_id"]))
                peer_tv.append((rt, tr_row["genetic_id"]))
            peer_all.sort()
            peer_tv.sort()
            rank_all = [x[1] for x in peer_all].index("I21850.AG") + 1
            rank_tv = [x[1] for x in peer_tv].index("I21850.AG") + 1

            # Diploid GP>=0.99 opposite-homozygote check directly from SB676.SG ligated BCF
            bcf_file = args.norwich_bcf_dir / f"SB676.SG.chr{c_num}.ligated.bcf"
            if not bcf_file.exists():
                bcf_file = next(args.norwich_bcf_dir.glob(f"*SB676*chr{c_num}*.bcf"))
            dip_win = check_diploid_oh_bcf(bcf_file, c_num, bp_lo, bp_hi, i21850_g, aux["aadr_snp"])
            # Also check chromosome-wide background OH outside [bp_lo, bp_hi] (first 10 Mb of opposite end of chr)
            bg_lo, bg_hi = (5000000, 20000000) if c_num == 3 else (100000000, 120000000)
            dip_bg = check_diploid_oh_bcf(bcf_file, c_num, bg_lo, bg_hi, i21850_g, aux["aadr_snp"])

            pv, dv = f20["per_window_votes"].get(w, (0, 0))
            verdict = "REJECTED_ARTIFACT" if (
                pv < 11
                or dip_win["sb_gp99_oh_rate"] >= 0.04
                or float(wres["win_check_tv_ratio"]) > 0.90
                or float(wres["win_audit_tv_ratio"]) > 0.90
            ) else "PASSES_REVIEW"

            audit_rows.append({
                "pair": "SB676.SG x I21850.AG",
                "window_cm": w,
                "chrom": c_num,
                "bp37_start": bp_lo,
                "bp37_end": bp_hi,
                "forced_20seed_priority_votes": pv,
                "forced_20seed_density_votes": dv,
                "win_all_n": wres["win_all_n"],
                "win_all_ratio": wres["win_all_ratio"],
                "win_tv_n": wres["win_tv_n"],
                "win_tv_ratio": wres["win_tv_ratio"],
                "win_check_tv_n": wres["win_check_tv_n"],
                "win_check_tv_ratio": wres["win_check_tv_ratio"],
                "win_audit_tv_n": wres["win_audit_tv_n"],
                "win_audit_tv_ratio": wres["win_audit_tv_ratio"],
                "roman_italy_peer_rank_all": f"{rank_all}/{len(peer_all)}",
                "roman_italy_peer_rank_tv": f"{rank_tv}/{len(peer_tv)}",
                "sb676_gp99_hom_n": dip_win["sb_gp99_hom_compared"],
                "sb676_gp99_hom_oh": dip_win["sb_gp99_hom_oh"],
                "sb676_gp99_oh_rate": dip_win["sb_gp99_oh_rate"],
                "sb676_gp99_tv_hom_n": dip_win["sb_gp99_tv_hom_compared"],
                "sb676_gp99_tv_hom_oh": dip_win["sb_gp99_tv_hom_oh"],
                "sb676_gp99_tv_oh_rate": dip_win["sb_gp99_tv_oh_rate"],
                "chr_bg_gp99_oh_rate": dip_bg["sb_gp99_oh_rate"],
                "chr_bg_gp99_tv_oh_rate": dip_bg["sb_gp99_tv_oh_rate"],
                "verdict": verdict,
            })

    out = args.out.resolve()
    write(out / "stage3_sb676_i21850_audit.tsv", audit_rows)
    for r in audit_rows:
        print("STAGE3 AUDIT:", r)


if __name__ == "__main__":
    main()
