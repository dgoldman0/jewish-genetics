#!/usr/bin/env python3
"""Study 19 Stage 2: Clean Arm 3b (171 Behar Jewish/Samaritan) vs Arm 3c (208 Behar Levantine/NAfr)
separation + exhaustive official Adaptive Kinship 0.2.0 run_pair_hmm sweep (zero genome-wide z pre-filter!)
across:
  - Arm 2: ALL 1,426 Palestinian x Medieval Jewish root pairs (1.24M SNPs)
  - Arm 3a: ALL 12,512 Palestinian x GH_272 Modern Ashkenazi pairs (233k SNPs)
  - Arm 3b: ALL 7,866 Palestinian x Behar Modern Jewish & Samaritan pairs (155k SNPs, NonJewish strictly excluded)
  - Arm 3c: ALL 9,568 Palestinian x Behar Modern Levantine & North African comparator pairs (155k SNPs)
  - Arm 1 core: ALL 22,816 pairs across jewish_panel_105, middle_east, mediterranean, medieval_mediterranean
                + ALL 5,520 pacific negative control pairs (1.24M SNPs)

Uses official adaptive_kinship.segment.run_pair_hmm (compiled C libphmm_chr_v6.so) + coincident() +
20-seed stability + unthinned diploid opposing-homozygote (OH) auditing on every >=12 cM coincident tract
(plus >=8 cM coincident on Jewish & modern Levantine arms).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from adaptive_kinship import IMPLEMENTATION, __version__ as AK_VERSION
from adaptive_kinship.adaptive import apply_quality, cross_fit
from adaptive_kinship.location import coincident
from adaptive_kinship.panels import digest, load_panel, moments, read, write
from adaptive_kinship.regional import compiler, regional_fit
from adaptive_kinship.segment import compile_hmm, run_pair_hmm
from adaptive_kinship.stability import execute
from adaptive_kinship.stability_rules import WIDTH, encode

# Reuse exact verified loaders and OH audit from Study 19 Stage 1
from run_palestinian_19panel_ak import (
    AMBIG,
    COMP,
    diploid_oh_window_audit,
    load_all_genotypes,
    load_gh272_arm_data,
    log,
    pack_rows_to_bytes,
    require,
    unpack_single,
)

# Worker globals for fast fork-based parallel HMM across 14 workers
_G_PANEL = None
_G_FIT = None
_G_DATA = None
_G_HS = None
_G_TMP = None
_G_LIB = None


def _init_hmm_worker():
    global _G_LIB
    _G_LIB = compile_hmm(_G_TMP)


def _eval_hmm_chunk(chunk_ks: list[int]) -> list[tuple]:
    p = _G_PANEL
    fit = _G_FIT
    data = _G_DATA
    hs_f32 = _G_HS
    lib = _G_LIB
    hits = []
    for k in chunk_ks:
        ia, ib = int(data["i"][k]), int(data["j"][k])
        scales = fit.adjustment[:, ia, ib]
        tv_ov = int(fit.overlap[1, ia, ib])

        def _markers(mode, _c, start, end, indices, _k=k):
            fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
            return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)

        h_dir, tr_dir = run_pair_hmm(
            lib, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
            float(scales[0]), float(scales[1]), tv_ov,
        )
        coinc12 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
        coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if 800 <= y - x < WIDTH]
        if coinc12 or coinc8:
            hits.append((k, h_dir, coinc12, coinc8))
    return hits


def load_behar_split_arms(
    shared_public: Path,
    packed_all: dict[str, np.ndarray],
    aux: dict,
) -> tuple[list[dict], np.ndarray, list[dict], np.ndarray, np.ndarray, dict]:
    """Load Behar/khazar3 cleanly split into strictly Jewish/Samaritan (171) vs Levantine/NAfr NonJewish (208)."""
    pref = shared_public / "khazar3_1-22_maf0.01mind0.035geno0.005"
    pub_labels = {}
    with (shared_public / "khazar3_public_samples.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pub_labels[r["orig_id"]] = (r["fine_pop"], r["broad_group"])

    fam_rows = [l.split() for l in Path(f"{pref}.fam").open() if l.strip()]
    n_fam = len(fam_rows)
    jew_fams, jew_meta = [], []
    lev_fams, lev_meta = [], []
    pal_fam_map = {}

    for fi, parts in enumerate(fam_rows):
        iid = parts[1]
        info = pub_labels.get(iid)
        if info is None:
            continue
        fpop, bgrp = info
        fl, bl = fpop.lower(), bgrp.lower()
        if fpop == "Palestinian":
            pal_fam_map[f"{iid}.DG"] = fi
        elif ("nonjew" not in bl) and ("jew" in fl or "jew" in bl or "samarit" in fl):
            jew_fams.append(fi); jew_meta.append((iid, fpop, bgrp))
        elif bgrp in ("Levant_NonJewish", "Arabia_NorthAfrica_NonJewish"):
            lev_fams.append(fi); lev_meta.append((iid, fpop, bgrp))

    require(len(jew_fams) == 171, f"Expected 171 strict Behar Jewish/Samaritan, got {len(jew_fams)}")
    require(len(lev_fams) == 208, f"Expected 208 Behar Levantine/NAfr NonJewish, got {len(lev_fams)}")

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
    _, uniq_i = np.unique(sub_2m_idx, return_index=True)
    kh_bim_idx = kh_bim_idx[uniq_i]; sub_2m_idx = sub_2m_idx[uniq_i]; kh_flip = kh_flip[uniq_i]

    bed_bytes = Path(f"{pref}.bed").read_bytes()
    require(bed_bytes[:3] == b"\x6c\x1b\x01", "Unexpected PLINK .bed magic")
    rbytes = (n_fam + 3) // 4
    n_bim = (len(bed_bytes) - 3) // rbytes
    buf = np.frombuffer(bed_bytes, dtype=np.uint8, offset=3).reshape(n_bim, rbytes)
    plink_lut = np.array([2, 3, 1, 0], dtype=np.uint8)

    pal_gids_chk = sorted(g for g in pal_fam_map if g in packed_all)
    all_sel = jew_fams + lev_fams + [pal_fam_map[g] for g in pal_gids_chk]
    mat_sel = np.full((len(all_sel), len(kh_bim_idx)), 3, dtype=np.uint8)
    for k, fi in enumerate(all_sel):
        raw = (buf[kh_bim_idx, fi >> 2] >> (2 * (fi & 3))) & 3
        g = plink_lut[raw]
        g = np.where((kh_flip == 1) & (g != 3), 2 - g, g).astype(np.uint8)
        mat_sel[k] = g

    jew_geno = mat_sel[:len(jew_fams)]
    lev_geno = mat_sel[len(jew_fams):len(jew_fams) + len(lev_fams)]
    pal_kh = mat_sel[len(jew_fams) + len(lev_fams):]

    concs = []
    for pi, gid in enumerate(pal_gids_chk):
        g_2m = unpack_single(packed_all[gid], aux["n_2m"], aux["lut"])[sub_2m_idx]
        ok = (g_2m != 3) & (pal_kh[pi] != 3)
        concs.append(float((g_2m[ok] == pal_kh[pi][ok]).mean()))
    require(len(pal_gids_chk) == 46 and min(concs) >= 0.999, f"Polarity fail: {min(concs)}")

    def mk_rows(meta_l, part_lbl):
        return [
            {
                "genetic_id": f"KH_{iid}", "master_id": f"KH_{iid}",
                "partition": part_lbl, "is_jewish_root": "0",
                "networks": bgrp, "primary_nonjewish_panel": f"modern_behar_{fpop}",
                "site": f"Behar_{fpop}", "date": "present", "mean_ce": "1950.0",
                "assay": "Array_khazar3", "anno_minus": "0",
            }
            for iid, fpop, bgrp in meta_l
        ]

    gate = {
        "check": "behar_split_46_pal_conc",
        "value": f"jew=171, lev_nafr=208, snps={len(sub_2m_idx)}, min_conc={min(concs):.5f}",
        "status": "PASS",
    }
    return mk_rows(jew_meta, "arm3b_med31_plus_behar_jew171"), jew_geno, mk_rows(lev_meta, "arm3c_behar_levant_nafr208"), lev_geno, sub_2m_idx, gate


def run_exhaustive_hmm_arm(
    arm_name: str,
    pal_rows: list[dict],
    targets: list[dict],
    packed_arm: dict[str, np.ndarray],
    aux_arm: dict,
    workers: int,
    audit_8cm: bool = True,
) -> tuple[dict, list[dict]]:
    global _G_PANEL, _G_FIT, _G_DATA, _G_HS, _G_TMP
    t0 = monotonic()
    roster_rows = sorted(pal_rows, key=lambda r: r["genetic_id"]) + sorted(targets, key=lambda r: r["genetic_id"])
    pal_set = {r["genetic_id"] for r in pal_rows}
    meta = {r["genetic_id"]: r for r in roster_rows}

    with TemporaryDirectory(prefix=f"ak_exh_{arm_name}_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "roster.tsv"
        write(
            roster_tsv,
            [{"genetic_id": r["genetic_id"], "master_id": r["master_id"], "role": "PRIMARY", "damage": "0"} for r in roster_rows],
            ["genetic_id", "master_id", "role", "damage"],
        )
        ids_arr = np.array([r["genetic_id"] for r in roster_rows], dtype="U")
        packed_mat = np.stack([packed_arm[r["genetic_id"]] for r in roster_rows], axis=0)
        npz_path = tmp / "panel.npz"
        np.savez(npz_path, genetic_id=ids_arr, packed_mat=packed_mat, snp_sha256=aux_arm["snp_sha"])

        p = load_panel(roster_tsv, npz_path, aux_arm["aadr_snp"])
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        pal_idxs = [gid_to_idx[r["genetic_id"]] for r in pal_rows]
        targ_idxs = [gid_to_idx[r["genetic_id"]] for r in targets]

        cross_pairs = []
        for pi in pal_idxs:
            for ti in targ_idxs:
                a, b = (pi, ti) if pi < ti else (ti, pi)
                if int(fit.reason[a, b]) == 0:
                    cross_pairs.append((a, b))
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=cross_pairs)
        all_ks = list(range(len(data["i"])))

        # Exhaustive parallel HMM across EVERY cross pair!
        _G_PANEL = p; _G_FIT = fit; _G_DATA = data
        _G_HS = p.hs.astype(np.float32, copy=False); _G_TMP = tmp
        chunks = [all_ks[i::workers] for i in range(workers)]
        chunks = [c for c in chunks if c]
        raw_hits = []
        with ProcessPoolExecutor(max_workers=len(chunks), initializer=_init_hmm_worker) as ex:
            for res in ex.map(_eval_hmm_chunk, chunks):
                raw_hits.extend(res)

        # Audit all >=12 cM coincident hits (and >=8 cM coincident if audit_8cm) with 20-seed stability + unthinned diploid OH!
        hits_12_ks = sorted({k for k, _, c12, _ in raw_hits if c12})
        stab_map = {}
        if hits_12_ks:
            batch = execute(arm_name, p, fit, data, hits_12_ks, workers=min(workers, len(hits_12_ks)), reverse=False)
            for k, (row, _, _, _) in zip(hits_12_ks, batch, strict=True):
                stab_map[k] = row

        out_rows = []
        n_c12_pairs = n_c8_pairs = n_low_oh_12 = n_low_oh_8 = n_stable_12 = 0
        for k, h_dir, c12, c8 in sorted(raw_hits, key=lambda x: (-len(x[2]), -float(x[1]["max_tract_tv"]), -float(x[1]["llr_tv"]))):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
            pid, tid = (id1, id2) if id1 in pal_set else (id2, id1)
            tpanel = meta[tid]["primary_nonjewish_panel"] if meta[tid]["is_jewish_root"] == "0" else "jewish_roots"
            srow = stab_map.get(k)
            if c12:
                n_c12_pairs += 1
                if srow and srow["evidence"] == "stable":
                    n_stable_12 += 1
            elif c8:
                n_c8_pairs += 1

            wins_to_audit = [(c0, x0 / 100.0, y0 / 100.0, "coinc_12cm") for c0, x0, y0 in c12]
            if audit_8cm:
                wins_to_audit += [(c0, x0 / 100.0, y0 / 100.0, "coinc_8_12cm") for c0, x0, y0 in c8]

            for c0, lo0, hi0, tier_w in wins_to_audit:
                oh = diploid_oh_window_audit(pid, tid, c0, lo0, hi0, packed_arm, aux_arm)
                if oh["verdict"] == "CANDIDATE_LOW_OH":
                    if tier_w == "coinc_12cm":
                        n_low_oh_12 += 1
                    else:
                        n_low_oh_8 += 1
                out_rows.append({
                    "arm": arm_name, "tier": tier_w, "palestinian_id": pid, "target_id": tid,
                    "target_panel": tpanel, "target_site": meta[tid]["site"], "target_mean_ce": meta[tid]["mean_ce"],
                    "window": f"chr{c0}:{lo0:.2f}-{hi0:.2f}cM", "length_cm": round(hi0 - lo0, 2),
                    "reg_z": round(float(data["z"][0, k]), 2), "reg_z_tv": round(float(data["z"][1, k]), 2),
                    "hmm_llr_all": round(float(h_dir["llr_all"]), 2), "hmm_llr_tv": round(float(h_dir["llr_tv"]), 2),
                    "stability_evidence": srow["evidence"] if srow else "NA",
                    "stability_votes": srow["priority_votes"] if srow else "NA",
                    **oh,
                })

        elapsed = round(monotonic() - t0, 2)
        max_z_i = int(np.argmax(data["z"][0]))
        mz_a, mz_b = int(data["i"][max_z_i]), int(data["j"][max_z_i])
        id1, id2 = p.rows[mz_a]["genetic_id"], p.rows[mz_b]["genetic_id"]
        pid_m, tid_m = (id1, id2) if id1 in pal_set else (id2, id1)
        summary = {
            "arm": arm_name, "n_targets": len(targets), "markers": len(p.hs), "transversions": int(p.tv.sum()),
            "pairs_hmm_scored": len(all_ks),
            "coinc_12cm_pairs": n_c12_pairs, "stable_12cm_pairs": n_stable_12, "low_oh_12cm_wins": n_low_oh_12,
            "coinc_8_12cm_pairs": n_c8_pairs, "low_oh_8_12cm_wins": n_low_oh_8,
            "max_reg_z_pair": f"{pid_m}x{tid_m}(z={float(data['z'][0, max_z_i]):.2f},ztv={float(data['z'][1, max_z_i]):.2f})",
            "elapsed_sec": elapsed,
        }
        log(
            f"[EXH {arm_name:28s}] {elapsed:5.1f}s | pairs={len(all_ks):5d} | "
            f"12cM: coinc={n_c12_pairs} stable={n_stable_12} lowOH={n_low_oh_12} | "
            f"8-12cM: coinc={n_c8_pairs} lowOH={n_low_oh_8} | maxZ={summary['max_reg_z_pair']}"
        )
        return summary, out_rows


def build_sub_arm_pack(
    pal_rows: list[dict],
    med_roots: list[dict],
    mod_rows: list[dict],
    mod_geno: np.ndarray,
    sub_2m_idx: np.ndarray,
    packed_all: dict[str, np.ndarray],
    aux: dict,
    tmp_dir: Path,
    tag: str,
) -> tuple[dict[str, np.ndarray], dict]:
    sub_snp = tmp_dir / f"{tag}.snp"
    sub_set = set(int(x) for x in sub_2m_idx)
    with aux["aadr_snp"].open() as fin, sub_snp.open("w") as fout:
        for i, line in enumerate(fin):
            if i in sub_set:
                fout.write(line)
    sub_sha = digest(sub_snp)
    roster = pal_rows + med_roots + mod_rows
    mod_map = {r["genetic_id"]: i for i, r in enumerate(mod_rows)}
    mat = np.full((len(roster), len(sub_2m_idx)), 3, dtype=np.uint8)
    for ri, r in enumerate(roster):
        gid = r["genetic_id"]
        if gid in mod_map:
            mat[ri] = mod_geno[mod_map[gid]]
        else:
            mat[ri] = unpack_single(packed_all[gid], aux["n_2m"], aux["lut"])[sub_2m_idx]
    pck = pack_rows_to_bytes(mat)
    pck_d = {roster[ri]["genetic_id"]: pck[ri] for ri in range(len(roster))}
    sub_aux = {
        "aadr_snp": sub_snp, "snp_sha": sub_sha, "n_2m": len(sub_2m_idx), "lut": aux["lut"],
        "snp_chr": aux["snp_chr"][sub_2m_idx], "snp_bp": aux["snp_bp"][sub_2m_idx],
        "snp_cm": aux["snp_cm"][sub_2m_idx], "snp_a1": aux["snp_a1"][sub_2m_idx],
        "snp_a2": aux["snp_a2"][sub_2m_idx], "snp_tv": aux["snp_tv"][sub_2m_idx],
    }
    return pck_d, sub_aux


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--carrion-dir", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--mjh-coord-npz", type=Path, required=True)
    ap.add_argument("--shared-public", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    args = ap.parse_args()

    t0 = monotonic()
    manifest = read(args.manifest)
    med_roots = [r for r in manifest if r["is_jewish_root"] == "1"]
    by_part = defaultdict(list)
    for r in manifest:
        pname = "jewish_panel_105" if r["partition"] in ("jewish_roots", "jewish_only_comparators") else r["partition"]
        by_part[pname].append(r)

    pal_rows, packed_all, _, _, aux = load_all_genotypes(
        manifest, args.aadr_dir, args.carrion_dir, args.roquetes_npz, args.norwich_npz, args.mjh_coord_npz
    )
    gh_rows, gh_geno, gh_2m_idx = load_gh272_arm_data(args.shared_public / "aadr_cache", aux)
    jew_rows, jew_geno, lev_rows, lev_geno, kh_2m_idx, gate_split = load_behar_split_arms(args.shared_public, packed_all, aux)
    log(f"Loaded split Behar arms: {gate_split['value']}")

    all_sums, all_hits = [], []
    with TemporaryDirectory(prefix="ak_stage2_sub_") as td:
        tdp = Path(td)
        # 1. Arm 2 exhaustive (46 x 31 = 1,426 pairs, full 1.24M SNPs)
        s, h = run_exhaustive_hmm_arm("arm2_medieval_jewish_31", pal_rows, med_roots, packed_all, aux, args.workers, True)
        all_sums.append(s); all_hits.extend(h)

        # 2. Arm 3a exhaustive (46 x [31 med + 272 GH_272], 233k SNPs)
        pck_gh, aux_gh = build_sub_arm_pack(pal_rows, med_roots, gh_rows, gh_geno, gh_2m_idx, packed_all, aux, tdp, "gh272")
        s, h = run_exhaustive_hmm_arm("arm3a_med31_plus_gh272", pal_rows, med_roots + gh_rows, pck_gh, aux_gh, args.workers, True)
        all_sums.append(s); all_hits.extend(h)

        # 3. Arm 3b STRICT Jewish/Samaritan exhaustive (46 x [31 med + 171 Behar Jewish/Samaritan], 155k SNPs)
        pck_bj, aux_bj = build_sub_arm_pack(pal_rows, med_roots, jew_rows, jew_geno, kh_2m_idx, packed_all, aux, tdp, "behar_jew171")
        s, h = run_exhaustive_hmm_arm("arm3b_med31_plus_behar_jew171", pal_rows, med_roots + jew_rows, pck_bj, aux_bj, args.workers, True)
        all_sums.append(s); all_hits.extend(h)

        # 4. Arm 3c Modern Levantine & North African Non-Jewish comparator exhaustive (46 x 208, 155k SNPs — live benchmark!)
        pck_bl, aux_bl = build_sub_arm_pack(pal_rows, [], lev_rows, lev_geno, kh_2m_idx, packed_all, aux, tdp, "behar_lev208")
        s, h = run_exhaustive_hmm_arm("arm3c_behar_levant_nafr208", pal_rows, lev_rows, pck_bl, aux_bl, args.workers, True)
        all_sums.append(s); all_hits.extend(h)

        # 5. Arm 1 core historical partitions + pacific negative control (exhaustive HMM on 1.24M SNPs!)
        for pname in ("jewish_panel_105", "middle_east", "mediterranean", "medieval_mediterranean", "pacific"):
            s, h = run_exhaustive_hmm_arm(f"arm1_exh_{pname}", pal_rows, by_part[pname], packed_all, aux, args.workers, False)
            all_sums.append(s); all_hits.extend(h)

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    write(out / "stage2_exhaustive_hmm_summary.tsv", all_sums)
    all_hits.sort(key=lambda r: (0 if r["verdict"] == "CANDIDATE_LOW_OH" else 1, 0 if r["tier"] == "coinc_12cm" else 1, -float(r["length_cm"])))
    write(out / "stage2_exhaustive_hmm_hits.tsv", all_hits, list(all_hits[0].keys()) if all_hits else ["arm", "tier", "palestinian_id", "target_id", "window", "verdict"])
    log(f"STAGE 2 EXHAUSTIVE HMM DONE in {monotonic() - t0:.1f}s! Total pairs HMM-scored={sum(r['pairs_hmm_scored'] for r in all_sums)}, total audited hits={len(all_hits)}")


if __name__ == "__main__":
    main()
