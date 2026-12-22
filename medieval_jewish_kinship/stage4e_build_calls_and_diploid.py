#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4e (geekom step):
Builds the unspaced 54-genome single-allele observation archive (`calls_54.npz`)
matching the `genetic-kinship` schema from public AADR 2M caches (excluding all
focal and Jewish-labeled rows from outside allele counts), and performs exact
diploid GP>=0.99 Mendelian cross-checks across all 45 independent size>=3 loci,
all recurrent / 3-site / cross-site / pre-1190 junctions, and a 56-genome
imputed ancient carrier screen on headline single-copy haplotypes.

Runs on `geekom` using read-only public caches only (~15 s, <= 4 GB RAM).
Outputs (written under work/stage4e/ on geekom, then rsynced locally):
  - work/stage4e/calls_54.npz
  - work/stage4e/calls_54_meta.npz
  - work/stage4e/geekom_diploid_loci.tsv
  - work/stage4e/geekom_diploid_junctions.tsv
  - work/stage4e/geekom_carrier_screens.tsv
"""
from __future__ import annotations

import csv
import json
import math
from itertools import combinations
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4e"
INV = WORK / "inv_indep"
WORK.mkdir(parents=True, exist_ok=True)

HIST_NPZ = HERE / "work" / "medieval_jewish_and_hist_2m.npz"
ANNO_PATH = HOME / "jewish-genetics" / "medieval_jewish_diaspora" / "03_eastern_affinity" / "work" / "v66.p1_1240K.aadr.PUB.anno"
TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
S4B_DIR = HERE / "work" / "stage4b" / "imputed_npz"
S4D_DIR = HERE / "work" / "stage4d" / "imputed_npz"


def unpack_row(packed_row: np.ndarray, n_snps: int) -> np.ndarray:
    buf = np.empty(packed_row.size * 4, dtype=np.uint8)
    buf[0::4] = (packed_row >> 6) & 3
    buf[1::4] = (packed_row >> 4) & 3
    buf[2::4] = (packed_row >> 2) & 3
    buf[3::4] = packed_row & 3
    return buf[:n_snps]


def load_excluded_jewish_ids(anno_path: Path) -> set[str]:
    excl = set()
    keywords = ("jew", "ashkenaz", "sephard", "erfurt", "norwich", "tarrega", "roquetes", "venosa")
    if not anno_path.exists():
        return excl
    with open(anno_path, "r", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        gid_i = 0
        grp_i = next((i for i, h in enumerate(header) if "Group ID" in h), 2)
        loc_i = next((i for i, h in enumerate(header) if "Locality" in h), -1)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(gid_i, grp_i):
                continue
            gid = parts[gid_i].strip()
            text = (parts[grp_i] + " " + (parts[loc_i] if loc_i >= 0 and loc_i < len(parts) else "")).lower()
            if any(k in text for k in keywords):
                excl.add(gid)
    return excl


def build_calls_npz(people: list[str], assays: list[str], release: str) -> None:
    with np.load(str(HIST_NPZ), allow_pickle=True) as z:
        gids = [str(x) for x in z["genetic_id"]]
        packed = z["packed_mat"]
        chrom = z["chrom"].astype(np.int32)
        bp = z["bp37"].astype(np.int64)
        cm = z["cm"].astype(np.float64)
        tv = z["is_tv"].astype(bool)
        af_eur = z["af_eur"].astype(np.float64)
        af_med = z["af_med"].astype(np.float64)

    n_snps = chrom.size
    clean = ~(
        ((chrom == 6) & (bp >= 25_000_000) & (bp <= 35_000_000))
        | ((chrom == 8) & (bp >= 7_000_000) & (bp <= 13_000_000))
    )
    keep_idx = np.flatnonzero(clean)
    n_keep = keep_idx.size

    gid_to_row = {g: i for i, g in enumerate(gids)}
    calls = np.full((n_keep, len(people)), 2, dtype=np.uint8)
    for col, p in enumerate(people):
        row_i = gid_to_row[p]
        raw = unpack_row(packed[row_i], n_snps)[keep_idx]
        c = np.full(n_keep, 2, dtype=np.uint8)
        c[raw == 0] = 0
        c[raw == 2] = 1
        calls[:, col] = c

    # Tally outside allele counts from all non-focal, non-Jewish historical genomes in HIST_NPZ
    excl = set(people) | load_excluded_jewish_ids(ANNO_PATH)
    for g in gids:
        if g.startswith(("ROQ", "SB6", "I1386", "I1387", "I1473", "I1474", "I1484", "I1485", "I1489", "I1490")):
            excl.add(g)
    outside_rows = [i for i, g in enumerate(gids) if g not in excl]

    zeros_all = np.zeros(n_snps, dtype=np.int32)
    ones_all = np.zeros(n_snps, dtype=np.int32)
    chunk = 256
    for start in range(0, len(outside_rows), chunk):
        rows = outside_rows[start : start + chunk]
        blk = packed[rows]
        # unpack block (B, P) -> (B, 4*P)
        b0 = (blk >> 6) & 3
        b1 = (blk >> 4) & 3
        b2 = (blk >> 2) & 3
        b3 = blk & 3
        u = np.empty((blk.shape[0], blk.shape[1] * 4), dtype=np.uint8)
        u[:, 0::4] = b0
        u[:, 1::4] = b1
        u[:, 2::4] = b2
        u[:, 3::4] = b3
        u = u[:, :n_snps]
        zeros_all += (u == 0).sum(axis=0, dtype=np.int32)
        ones_all += (u == 2).sum(axis=0, dtype=np.int32)

    zeros = zeros_all[keep_idx]
    ones = ones_all[keep_idx]

    # Validate strict schema requirements
    ch_k = chrom[keep_idx]
    bp_k = bp[keep_idx]
    cm_k = cm[keep_idx]
    tv_k = tv[keep_idx]
    same = ch_k[1:] == ch_k[:-1]
    assert not np.any(same & (bp_k[1:] <= bp_k[:-1])), "bp not strictly increasing"
    assert not np.any(same & (cm_k[1:] < cm_k[:-1])), "cm decreasing"

    np.savez_compressed(
        str(WORK / "calls_54.npz"),
        release=np.array(release),
        marker_stage=np.array("unspaced"),
        people=np.array(people),
        assays=np.array(assays),
        chrom=ch_k,
        bp=bp_k,
        cm=cm_k,
        tv=tv_k,
        ones=ones,
        zeros=zeros,
        calls=calls,
    )
    # Companion sensitivity reference counts (Mediterranean/Southern vs European historical AF scaled to N=200)
    af_m = np.clip(af_med[keep_idx], 0.0, 1.0)
    af_e = np.clip(af_eur[keep_idx], 0.0, 1.0)
    ones_med = np.rint(200.0 * af_m).astype(np.int32)
    zeros_med = (200 - ones_med).astype(np.int32)
    ones_eur = np.rint(200.0 * af_e).astype(np.int32)
    zeros_eur = (200 - ones_eur).astype(np.int32)
    # Zero out where AF is NaN
    bad_m = ~np.isfinite(af_m)
    ones_med[bad_m] = 0
    zeros_med[bad_m] = 0
    bad_e = ~np.isfinite(af_e)
    ones_eur[bad_e] = 0
    zeros_eur[bad_e] = 0
    np.savez_compressed(
        str(WORK / "calls_54_meta.npz"),
        n_outside=np.array(len(outside_rows), dtype=np.int32),
        n_excluded=np.array(len(gids) - len(outside_rows), dtype=np.int32),
        ones_med=ones_med,
        zeros_med=zeros_med,
        ones_eur=ones_eur,
        zeros_eur=zeros_eur,
    )
    print(f"Built calls_54.npz: {n_keep} clean markers x {len(people)} people; outside_n={len(outside_rows)} (excluded={len(gids)-len(outside_rows)}).")


def pair_ibs0(g1: np.ndarray, g2: np.ndarray, m: np.ndarray) -> tuple[int, int]:
    b = m & (g1.max(1) >= 0.99) & (g2.max(1) >= 0.99)
    o = b & (((g1[:, 0] >= 0.99) & (g2[:, 2] >= 0.99)) | ((g1[:, 2] >= 0.99) & (g2[:, 0] >= 0.99)))
    return int(o.sum()), int(b.sum())


def ibd1_llr(gu: np.ndarray, gv: np.ndarray, af: np.ndarray, cm: np.ndarray, mask: np.ndarray, eps: float = 0.005) -> tuple[int, float]:
    keep = mask & (af >= 0.05) & (af <= 0.95) & (gu.max(1) >= 0.90) & (gv.max(1) >= 0.90)
    idx = np.flatnonzero(keep)
    if idx.size == 0:
        return 0, float("nan")
    sel = [0]
    last = float(cm[idx[0]])
    for k in range(1, idx.size):
        if float(cm[idx[k]]) - last >= 0.05:
            sel.append(k)
            last = float(cm[idx[k]])
    idx = idx[np.array(sel)]
    p = np.clip(af[idx].astype(float), 0.05, 0.95)
    q = 1.0 - p
    u = gu[idx].astype(float)
    v = gv[idx].astype(float)
    g0 = np.stack([q * q, 2.0 * p * q, p * p], axis=1)
    l0 = np.maximum(np.sum(u * g0, 1) * np.sum(v * g0, 1), 1e-18)
    M1 = np.zeros((idx.size, 3, 3))
    M1[:, 0, 0] = q**3
    M1[:, 0, 1] = q**2 * p
    M1[:, 1, 0] = q**2 * p
    M1[:, 1, 1] = p * q
    M1[:, 1, 2] = p**2 * q
    M1[:, 2, 1] = p**2 * q
    M1[:, 2, 2] = p**3
    M0 = g0[:, :, None] * g0[:, None, :]
    l1 = np.maximum(np.einsum("mi,mij,mj->m", u, (1.0 - eps) * M1 + eps * M0, v), 1e-18)
    return int(idx.size), float(np.sum(np.log(l1) - np.log(l0)))


def load_chromosome_imputed(chrom: int, offsets: dict[int, tuple[int, int]]) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, tuple[str, np.ndarray]]]:
    """Return pos, cm, af, and dict[person_id -> (panel_label, gp[M, 3])] for chromosome `chrom`."""
    off, n_ch = offsets[chrom]
    gp_map: dict[str, tuple[str, np.ndarray]] = {}
    with h5py.File(str(TE32_DIR / f"ch{chrom}.h5"), "r") as sf:
        s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
        pos = sf["variants/POS"][:].astype(np.int64)
        vmap = sf["variants/MAP"][:].astype(np.float64)
        af = sf["variants/AF_ALL"][:].astype(np.float64)
        gp32 = sf["calldata/GP"][:]
    cm = vmap * 100.0 if vmap.max() < 20.0 else vmap
    for j, sid in enumerate(s32):
        gp_map[sid] = ("te32", gp32[:, j, :])
    for dpath, plbl in ((S4B_DIR, "stage4b"), (S4D_DIR, "stage4d")):
        for p in sorted(dpath.glob("*.npz")):
            with np.load(str(p)) as z:
                gp_map[p.stem] = (plbl, z["gp"][off : off + n_ch])
    return pos, cm, af, gp_map


def resolve_imputed_id(person: str, gp_map: dict[str, tuple[str, np.ndarray]]) -> str | None:
    if person in gp_map:
        return person
    # Check base ID match (e.g., I14852.AG.TW vs I14852.AG)
    if person.endswith(".TW") and person[:-3] in gp_map:
        return person[:-3]
    if f"{person}.TW" in gp_map:
        return f"{person}.TW"
    return None


def main() -> None:
    with open(INV / "summary.tsv") as f:
        srow = next(csv.DictReader(f, delimiter="\t"))
    release = srow["release"]

    people, assays, p_site = [], [], {}
    with open(INV / "people.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            people.append(r["person"])
            assays.append(r["assay"])
            p_site[r["person"]] = r["site"].split(":")[0]

    # Step 1: Build calls_54.npz
    build_calls_npz(people, assays, release)

    # Precompute chromosome offsets in Stage 4b/4d flat genome arrays
    offsets: dict[int, tuple[int, int]] = {}
    cur = 0
    for ch in range(1, 23):
        with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
            n_ch = int(sf["variants/POS"].shape[0])
        offsets[ch] = (cur, n_ch)
        cur += n_ch

    # Load all size>=3 loci
    with open(INV / "loci.tsv") as f:
        loci_all = [r for r in csv.DictReader(f, delimiter="\t") if int(r["size"]) >= 3]

    # Load junctions of interest: recurrences, 3-site med, pre-1190, and Spain<->Germany cross-site
    with open(INV / "recurrences.tsv") as f:
        rec_rows = list(csv.DictReader(f, delimiter="\t"))
    rec_jids = set()
    for r in rec_rows:
        rec_jids.add(r["junction_a"])
        rec_jids.add(r["junction_b"])

    med_sites = {"Germany", "Spain", "United Kingdom"}
    junc_targets = []
    with open(INV / "junctions.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            jid = r["junction"]
            s3 = {p_site[r["focal"]], p_site[r["left"]], p_site[r["right"]]}
            cats = []
            if jid in rec_jids:
                cats.append("recurrent")
            if s3 == med_sites:
                cats.append("three_site")
            if not s3.issubset(med_sites):
                cats.append("pre1190")
            if s3 == {"Germany", "Spain"}:
                cats.append("erfurt_tarrega")
            if cats:
                r["_cats"] = "+".join(cats)
                junc_targets.append(r)

    needed_chroms = sorted({int(r["chrom"]) for r in loci_all} | {int(r["chrom"]) for r in junc_targets})
    loci_by_chr: dict[int, list[dict]] = {c: [] for c in needed_chroms}
    for r in loci_all:
        loci_by_chr[int(r["chrom"])].append(r)
    junc_by_chr: dict[int, list[dict]] = {c: [] for c in needed_chroms}
    for r in junc_targets:
        junc_by_chr[int(r["chrom"])].append(r)

    loci_out = []
    junc_out = []
    carrier_out = []

    for ch in needed_chroms:
        pos, cm, af, gp_map = load_chromosome_imputed(ch, offsets)
        poly = (af >= 0.05) & (af <= 0.95)

        # Audit size>=3 loci on this chromosome
        for r in loci_by_chr[ch]:
            ppl = json.loads(r["people"])
            sites = sorted(set(s.split(":")[0] for s in json.loads(r["sites"])))
            s_bp, e_bp = int(r["start_bp"]), int(r["end_bp"])
            m_reg = (pos >= s_bp) & (pos <= e_bp)
            m_poly = m_reg & poly
            resolved = {p: resolve_imputed_id(p, gp_map) for p in ppl}
            imp_ppl = [p for p in ppl if resolved[p] is not None]
            has_norwich = int(any(p.startswith("SB") for p in ppl))

            row = {
                "locus": r["locus"],
                "chrom": ch,
                "start_bp": s_bp,
                "end_bp": e_bp,
                "start_cm": float(r["start_cm"]),
                "end_cm": float(r["end_cm"]),
                "length_cm": float(r["length_cm"]),
                "size": int(r["size"]),
                "n_sites": len(sites),
                "sites": "+".join(sites),
                "people": ",".join(ppl),
                "has_norwich": has_norwich,
                "n_imputed": len(imp_ppl),
                "n_sites_all99": "NA",
                "opp_hom_any": "NA",
                "opp_hom_rate": "NA",
                "max_pair_opp": "NA",
                "max_pair_label": "NA",
                "n_2hom1het": "NA",
                "n_all3het": "NA",
                "forbidden_cyclic_pct": "NA",
                "min_pair_llr": "NA",
                "diploid_verdict": "norwich_unimputed" if has_norwich else "partial",
            }

            if len(imp_ppl) == len(ppl):
                gps = [gp_map[resolved[p]][1] for p in ppl]
                all99 = m_poly.copy()
                for g in gps:
                    all99 &= (g.max(1) >= 0.99)
                n99 = int(all99.sum())
                calls_g = np.stack([g[all99].argmax(1) for g in gps], axis=1)  # (M, K)
                any_opp = np.zeros(n99, dtype=bool)
                max_p_opp = -1
                max_p_lbl = ""
                min_llr = float("inf")
                for i, j in combinations(range(len(ppl)), 2):
                    po = ((calls_g[:, i] == 0) & (calls_g[:, j] == 2)) | ((calls_g[:, i] == 2) & (calls_g[:, j] == 0))
                    any_opp |= po
                    cnt = int(po.sum())
                    if cnt > max_p_opp:
                        max_p_opp = cnt
                        max_p_lbl = f"{ppl[i]}:{ppl[j]}"
                    _, llr = ibd1_llr(gps[i], gps[j], af, cm, m_reg)
                    if math.isfinite(llr) and llr < min_llr:
                        min_llr = llr

                # Cyclic forbidden counts: for K==3 direct; for K==4 min across all 4 triples
                min_2h1h = 10**9
                min_3het = 10**9
                min_forb_pct = 100.0
                for tri in combinations(range(len(ppl)), 3):
                    gA, gB, gC = calls_g[:, tri[0]], calls_g[:, tri[1]], calls_g[:, tri[2]]
                    n_2h = sum(
                        int((((gA == x) & (gB == x) & (gC == 1))
                             | ((gA == x) & (gC == x) & (gB == 1))
                             | ((gB == x) & (gC == x) & (gA == 1))).sum())
                        for x in (0, 2)
                    )
                    n_3h = int(((gA == 1) & (gB == 1) & (gC == 1)).sum())
                    fp = 100.0 * (n_2h + n_3h) / max(1, n99)
                    if fp < min_forb_pct:
                        min_forb_pct = fp
                        min_2h1h = n_2h
                        min_3het = n_3h

                opp_cnt = int(any_opp.sum())
                opp_rate = opp_cnt / max(1, n99)
                if n99 < 50:
                    verdict = "low_sites"
                elif opp_cnt <= max(3, int(0.005 * n99)) and min_forb_pct >= 15.0:
                    verdict = "single_copy_supported"
                elif max_p_opp >= max(10, int(0.02 * n99)):
                    verdict = "opposite_copy_or_nonshared_pair"
                else:
                    verdict = "ambiguous"

                row.update({
                    "n_sites_all99": n99,
                    "opp_hom_any": opp_cnt,
                    "opp_hom_rate": round(opp_rate, 5),
                    "max_pair_opp": max_p_opp,
                    "max_pair_label": max_p_lbl,
                    "n_2hom1het": min_2h1h,
                    "n_all3het": min_3het,
                    "forbidden_cyclic_pct": round(min_forb_pct, 2),
                    "min_pair_llr": round(min_llr, 2) if math.isfinite(min_llr) else "NA",
                    "diploid_verdict": verdict,
                })

                # Run 56-genome ancient carrier screen for cross-site OR size>=4 single-copy loci
                if verdict == "single_copy_supported" and (len(sites) >= 2 or len(ppl) >= 4):
                    has0 = np.zeros(pos.size, dtype=bool)
                    has2 = np.zeros(pos.size, dtype=bool)
                    for g in gps:
                        has0 |= (g[:, 0] >= 0.99)
                        has2 |= (g[:, 2] >= 0.99)
                    pin0 = m_reg & has0 & (~has2)
                    pin2 = m_reg & has2 & (~has0)
                    n_pin_total = int((pin0 | pin2).sum())
                    for gid, (plbl, gmat) in sorted(gp_map.items()):
                        nc = int(((pin0 | pin2) & (gmat.max(1) >= 0.99)).sum())
                        inc = int(((pin0 & (gmat[:, 2] >= 0.99)) | (pin2 & (gmat[:, 0] >= 0.99))).sum())
                        rate = inc / max(1, nc)
                        if rate <= 0.015 or gid in set(resolved.values()):
                            carrier_out.append({
                                "locus_tag": f"chr{ch}:{s_bp//1000000:.1f}-{e_bp//1000000:.1f}Mb_{'+'.join(ppl[:3])}",
                                "locus": r["locus"],
                                "chrom": ch,
                                "start_bp": s_bp,
                                "end_bp": e_bp,
                                "core_people": ",".join(ppl),
                                "n_pinned_sites": n_pin_total,
                                "candidate_id": gid,
                                "candidate_panel": plbl,
                                "in_core": int(gid in set(resolved.values())),
                                "n_pinned_called": nc,
                                "n_incomp": inc,
                                "incomp_rate": round(rate, 5),
                            })

            elif len(imp_ppl) == 2:
                # Report the exact diploid check on the 2 imputed members (e.g., 2 Erfurt/Tarrega + 1 Norwich)
                g0 = gp_map[resolved[imp_ppl[0]]][1]
                g1 = gp_map[resolved[imp_ppl[1]]][1]
                o, n = pair_ibs0(g0, g1, m_poly)
                _, llr = ibd1_llr(g0, g1, af, cm, m_reg)
                row.update({
                    "n_sites_all99": n,
                    "opp_hom_any": o,
                    "opp_hom_rate": round(o / max(1, n), 5),
                    "max_pair_opp": o,
                    "max_pair_label": f"{imp_ppl[0]}:{imp_ppl[1]}(imputed_pair_only)",
                    "min_pair_llr": round(llr, 2) if math.isfinite(llr) else "NA",
                    "diploid_verdict": "imputed_pair_ibd_plus_norwich" if (n >= 50 and o <= max(3, int(0.005 * n))) else "norwich_unimputed",
                })
            loci_out.append(row)

        # Audit junctions on this chromosome
        for r in junc_by_chr[ch]:
            foc, lft, rgt = r["focal"], r["left"], r["right"]
            rf, rl, rr = resolve_imputed_id(foc, gp_map), resolve_imputed_id(lft, gp_map), resolve_imputed_id(rgt, gp_map)
            has_norwich = int(any(p.startswith("SB") for p in (foc, lft, rgt)))
            ls_bp, le_bp = int(r["left_start_bp"]), int(r["left_end_bp"])
            rs_bp, re_bp = int(r["right_start_bp"]), int(r["right_end_bp"])
            f_bp, l_bp = int(r["first_bp"]), int(r["last_bp"])
            geom = r["geometry"]

            jrow = {
                "junction": r["junction"],
                "categories": r["_cats"],
                "chrom": ch,
                "focal": foc,
                "left": lft,
                "right": rgt,
                "geometry": geom,
                "gap_cm": float(r["gap_cm"]),
                "first_bp": f_bp,
                "last_bp": l_bp,
                "left_start_bp": ls_bp,
                "left_end_bp": le_bp,
                "right_start_bp": rs_bp,
                "right_end_bp": re_bp,
                "has_norwich": has_norwich,
                "all_three_imputed": int(rf is not None and rl is not None and rr is not None),
            }
            for seg in ("L", "M", "R"):
                for pkey in ("FL", "FR", "LR"):
                    jrow[f"{seg}_{pkey}_opp"] = "NA"
                    jrow[f"{seg}_{pkey}_n"] = "NA"
                    jrow[f"{seg}_{pkey}_rate"] = "NA"
            jrow["diploid_junction_verdict"] = "norwich_unimputed" if has_norwich else "partial"

            if rf is not None and rl is not None and rr is not None:
                gf = gp_map[rf][1]
                gl = gp_map[rl][1]
                gr = gp_map[rr][1]
                mL = poly & (pos >= ls_bp) & (pos < f_bp)
                mM = poly & (pos >= f_bp) & (pos <= l_bp)
                mR = poly & (pos > l_bp) & (pos <= re_bp)
                stats = {}
                for seg, msk in (("L", mL), ("M", mM), ("R", mR)):
                    for pkey, g1, g2 in (("FL", gf, gl), ("FR", gf, gr), ("LR", gl, gr)):
                        o, n = pair_ibs0(g1, g2, msk)
                        rt = round(o / max(1, n), 5) if n > 0 else "NA"
                        jrow[f"{seg}_{pkey}_opp"] = o
                        jrow[f"{seg}_{pkey}_n"] = n
                        jrow[f"{seg}_{pkey}_rate"] = rt
                        stats[(seg, pkey)] = (o, n, o / max(1, n) if n > 0 else float("nan"))

                # Classify exact diploid topology
                m_fl_o, m_fl_n, m_fl_r = stats[("M", "FL")]
                m_fr_o, m_fr_n, m_fr_r = stats[("M", "FR")]
                m_lr_o, m_lr_n, m_lr_r = stats[("M", "LR")]
                l_fr_r = stats[("L", "FR")][2]
                r_fl_r = stats[("R", "FL")][2]
                if geom == "overlap":
                    if m_lr_n >= 30 and m_fl_r <= 0.01 and m_fr_r <= 0.01 and m_lr_r <= 0.01:
                        jrow["diploid_junction_verdict"] = "overlap_same_copy"
                    elif m_lr_n >= 30 and m_fl_r <= 0.01 and m_fr_r <= 0.01 and m_lr_r >= 0.03:
                        jrow["diploid_junction_verdict"] = "overlap_opposite_copies"
                    elif m_lr_n < 30:
                        jrow["diploid_junction_verdict"] = "overlap_narrow_low_sites"
                    else:
                        jrow["diploid_junction_verdict"] = "overlap_mixed"
                else:
                    # gap or touching
                    if (math.isfinite(l_fr_r) and l_fr_r >= 0.03) and (math.isfinite(r_fl_r) and r_fl_r >= 0.03):
                        jrow["diploid_junction_verdict"] = "clean_switch_across_gap"
                    else:
                        jrow["diploid_junction_verdict"] = "gap_ambiguous"

                # If pre1190 and overlap_same_copy, also run 56-genome carrier screen!
                if "pre1190" in r["_cats"] and jrow["diploid_junction_verdict"] == "overlap_same_copy":
                    m_reg = (pos >= f_bp) & (pos <= l_bp)
                    has0 = (gf[:, 0] >= 0.99) | (gl[:, 0] >= 0.99) | (gr[:, 0] >= 0.99)
                    has2 = (gf[:, 2] >= 0.99) | (gl[:, 2] >= 0.99) | (gr[:, 2] >= 0.99)
                    pin0 = m_reg & has0 & (~has2)
                    pin2 = m_reg & has2 & (~has0)
                    n_pin_total = int((pin0 | pin2).sum())
                    for gid, (plbl, gmat) in sorted(gp_map.items()):
                        nc = int(((pin0 | pin2) & (gmat.max(1) >= 0.99)).sum())
                        inc = int(((pin0 & (gmat[:, 2] >= 0.99)) | (pin2 & (gmat[:, 0] >= 0.99))).sum())
                        rate = inc / max(1, nc)
                        if rate <= 0.015 or gid in {rf, rl, rr}:
                            carrier_out.append({
                                "locus_tag": f"PRE1190_chr{ch}:{f_bp/1e6:.1f}-{l_bp/1e6:.1f}Mb_{foc}+{lft}+{rgt}",
                                "locus": r["junction"],
                                "chrom": ch,
                                "start_bp": f_bp,
                                "end_bp": l_bp,
                                "core_people": f"{foc},{lft},{rgt}",
                                "n_pinned_sites": n_pin_total,
                                "candidate_id": gid,
                                "candidate_panel": plbl,
                                "in_core": int(gid in {rf, rl, rr}),
                                "n_pinned_called": nc,
                                "n_incomp": inc,
                                "incomp_rate": round(rate, 5),
                            })

            junc_out.append(jrow)

    pd.DataFrame(loci_out).to_csv(WORK / "geekom_diploid_loci.tsv", sep="\t", index=False)
    pd.DataFrame(junc_out).to_csv(WORK / "geekom_diploid_junctions.tsv", sep="\t", index=False)
    pd.DataFrame(carrier_out).to_csv(WORK / "geekom_carrier_screens.tsv", sep="\t", index=False)

    # Step 4: Targeted 4-to-5-carrier multi-site hub checks discovered via junction + carrier overlaps
    hub_specs = [
        ("chr4p_homologA_4person", 4, 8_380_857, 11_956_720,
         ["I14741.AG.TW", "I14903.AG", "I13865.AG", "ROQ7"], "none",
         "3 Erfurt-ME + 1 Tarrega_West (opposite homolog from ROQ2+SB676 in I14903)"),
        ("chr4p_homologB_4person_3site", 4, 11_285_331, 15_958_951,
         ["I14903.AG", "ROQ2", "I13861.AG"], "SB676.SG",
         "2 Erfurt-ME + 1 Tarrega_Iberian + Norwich SB676.SG (copies ts=+5.42/+2.50, tv=+1.15/+1.27)"),
        ("chr4p_distal_5person_2site", 4, 24_700_000, 27_600_000,
         ["I14851.AG", "ROQ1", "ROQ4", "I13861.AG", "I13865.AG"], "none",
         "3 Erfurt-ME + 2 Tarrega_West nested inside 13.61 cM I14851/ROQ1/ROQ4 (opposite homolog from ROQ7 in I14851)"),
        ("chr12_4person_3site", 12, 83_437_183, 94_194_922,
         ["I14852.AG.TW", "ROQ4", "ROQ7"], "SB676.SG",
         "1 Erfurt-ME + 2 Tarrega_West + Norwich SB676.SG (ROQ4 copies ts=+3.22; ROQ7 ov_same_vs_opp ts=+17.33, tv=+6.34)"),
        ("chr18_5person_ME_EU", 18, 69_972_562, 72_202_263,
         ["I13861.AG", "I13865.AG", "I14739.AG", "I14903.AG", "I14897.AG.TW"], "none",
         "4 Erfurt-ME quartet + Erfurt-EU I14897.AG.TW (opposite homolog from ROQ13 in I14903)"),
    ]
    hub_rows = []
    chr_cache: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, dict]] = {}
    for hname, ch, lo_bp, hi_bp, imp_list, nor_partner, note in hub_specs:
        if ch not in chr_cache:
            chr_cache[ch] = load_chromosome_imputed(ch, offsets)
        pos, cm, af, gp_map = chr_cache[ch]
        m = (pos >= lo_bp) & (pos <= hi_bp) & (af >= 0.05) & (af <= 0.95)
        gs = [gp_map[resolve_imputed_id(p, gp_map)][1] for p in imp_list]
        all99 = m.copy()
        for g in gs:
            all99 &= (g.max(1) >= 0.99)
        n99 = int(all99.sum())
        cg = np.stack([g[all99].argmax(1) for g in gs], axis=1)
        any_opp = np.zeros(n99, dtype=bool)
        max_po, max_pn, max_plbl = -1, 0, ""
        for i, j in combinations(range(len(imp_list)), 2):
            po, pn = pair_ibs0(gs[i], gs[j], m)
            if po > max_po:
                max_po, max_pn, max_plbl = po, pn, f"{imp_list[i]}:{imp_list[j]}"
            any_opp |= ((cg[:, i] == 0) & (cg[:, j] == 2)) | ((cg[:, i] == 2) & (cg[:, j] == 0))
        gA, gB, gC = cg[:, 0], cg[:, 1], cg[:, 2]
        n2h = sum(
            int((((gA == x) & (gB == x) & (gC == 1))
                 | ((gA == x) & (gC == x) & (gB == 1))
                 | ((gB == x) & (gC == x) & (gA == 1))).sum())
            for x in (0, 2)
        )
        n3h = int(((gA == 1) & (gB == 1) & (gC == 1)).sum())
        idx_m = np.flatnonzero(m)
        span_cm = round(float(cm[idx_m[-1]] - cm[idx_m[0]]), 2) if idx_m.size else 0.0
        hub_rows.append({
            "hub_id": hname,
            "chrom": ch,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "span_cm": span_cm,
            "imputed_members": ",".join(imp_list),
            "norwich_member": nor_partner,
            "total_carriers": len(imp_list) + (0 if nor_partner == "none" else 1),
            "n_sites_all99": n99,
            "group_any_opp": int(any_opp.sum()),
            "max_pair_opp": f"{max_po}/{max_pn}",
            "max_pair_label": max_plbl,
            "forbidden_cyclic_pct": round(100.0 * (n2h + n3h) / max(1, n99), 2),
            "note": note,
        })
    pd.DataFrame(hub_rows).to_csv(WORK / "geekom_multicarrier_hubs.tsv", sep="\t", index=False)
    print(f"Exported diploid audits: {len(loci_out)} size>=3 loci, {len(junc_out)} junctions, {len(carrier_out)} carrier hits, {len(hub_rows)} multi-carrier hubs.")


if __name__ == "__main__":
    main()
