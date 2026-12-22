#!/usr/bin/env python3
"""Track 2 (08_silk_road_af_calibration): East-Asian allele-frequency inflation in ancient-DNA IBD
and unbiased mapping of the medieval-to-modern Ashkenazi Silk-Road local-ancestry stratum.

Strictly public datasets only (AADR v66.p1 2M, GH_272, 1000G CEU/TSI, Erfurt, Norwich, Tàrrega).
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import hashlib
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

AMERICAS_COUNTRIES = {
    "USA", "Canada", "Mexico", "Peru", "Chile", "Brazil",
    "Argentina", "Belize", "Bolivia", "Colombia", "Ecuador",
}
EAS_OCEANIA_COUNTRIES = {
    "China", "Japan", "South Korea", "Taiwan", "Vietnam",
    "Thailand", "Nepal", "Indonesia", "Philippines", "Palau",
}
MODERN_EAS_GROUPS = {"CHB", "CHS", "JPT", "CDX", "KHV", "Han", "Han.DG", "Japanese", "Japanese.DG"}


def sha256_file(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
    return size, h.hexdigest()


def select_aadr_samples(anno_path: Path, ind_path: Path) -> tuple[int, list[int], dict[str, list[dict]]]:
    ind_to_idx = {}
    n_ind = 0
    with ind_path.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if p:
                ind_to_idx[p[0]] = idx
                n_ind += 1

    eas_ref_best: dict[str, tuple[int, int]] = {}
    strata_best: dict[str, dict[str, dict]] = {
        "Americas_NegCtrl": {},
        "EastSEAsia_NegCtrl": {},
        "Avar_Steppe": {},
        "Xiongnu_Steppe": {},
    }

    with anno_path.open(encoding="utf-8-sig", errors="replace") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        cols = rdr.fieldnames
        c_gid = cols[0]
        c_mid = next(c for c in cols if c.strip() in ("Individual ID", "Master ID"))
        c_date = next(c for c in cols if "Date mean in BP" in c)
        c_grp = next(c for c in cols if c.strip() == "Group ID")
        c_loc = next(c for c in cols if c.strip() == "Locality")
        c_cnt = next(c for c in cols if c.strip() == "Political Entity")
        c_snps = next(c for c in cols if "1240k snpset" in c)
        c_assess = next(c for c in cols if c.strip() == "ASSESSMENT")

        for row in rdr:
            gid = row[c_gid].strip()
            if gid not in ind_to_idx or "pass" not in row[c_assess].lower():
                continue
            try:
                snps = int(float(row[c_snps]))
            except Exception:
                continue
            if snps < 300000:
                continue
            mid = row[c_mid].strip()
            grp = row[c_grp].strip()
            cnt = row[c_cnt].strip()
            loc = row[c_loc].strip()
            try:
                ce = 1950.0 - float(row[c_date])
            except Exception:
                ce = 1950.0
            ridx = ind_to_idx[gid]

            # Modern East Asian reference for af_EAS
            if (".DG" in gid or ".SG" in gid) and ce >= 1900 and grp in MODERN_EAS_GROUPS:
                prev = eas_ref_best.get(mid)
                if prev is None or snps > prev[0]:
                    eas_ref_best[mid] = (snps, ridx)
                continue

            if not (-800 <= ce <= 1920):
                continue
            rec = dict(
                genetic_id=gid, master_id=mid, group_id=grp, country=cnt,
                locality=loc, year_ce=round(ce, 1), snps_1240k=snps, ridx=ridx,
            )
            cat = None
            if cnt in AMERICAS_COUNTRIES:
                cat = "Americas_NegCtrl"
            elif cnt in EAS_OCEANIA_COUNTRIES:
                cat = "EastSEAsia_NegCtrl"
            elif "Avar" in grp and 500 <= ce <= 950:
                cat = "Avar_Steppe"
            elif "Xiongnu" in grp:
                cat = "Xiongnu_Steppe"
            if cat is not None:
                prev = strata_best[cat].get(mid)
                if prev is None or snps > prev["snps_1240k"]:
                    strata_best[cat][mid] = rec

    eas_ref_indices = sorted(v[1] for v in eas_ref_best.values())
    quotas = {"Americas_NegCtrl": 100, "EastSEAsia_NegCtrl": 100, "Avar_Steppe": 70, "Xiongnu_Steppe": 30}
    selected_strata: dict[str, list[dict]] = {}
    for cat, q in quotas.items():
        # Deterministic highest-coverage selection (tie-break by genetic_id)
        recs = sorted(strata_best[cat].values(), key=lambda r: (-r["snps_1240k"], r["genetic_id"]))[:q]
        for r in recs:
            r["stratum"] = cat
        selected_strata[cat] = recs
    return n_ind, eas_ref_indices, selected_strata


def stream_tgeno_subset(
    geno_zst: Path, n_ind_total: int, n_snp_2m: int, grid_ix: np.ndarray,
    eas_ref_indices: list[int], anc_indices: list[int],
) -> tuple[np.ndarray, np.ndarray]:
    """Stream AADR 2M TGENO once to compute af_eas (on all 1.15M grid SNPs) and extract selected ancient rows."""
    t0 = time.time()
    n_grid = len(grid_ix)
    eas_set = set(eas_ref_indices)
    anc_map = {ridx: pos for pos, ridx in enumerate(anc_indices)}
    anc_geno = np.full((len(anc_indices), n_grid), 3, dtype=np.uint8)

    eas_num = np.zeros(n_grid, dtype=np.int64)
    eas_den = np.zeros(n_grid, dtype=np.int64)

    proc = subprocess.Popen(
        ["zstd", "-dc", str(geno_zst)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22,
    )
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    assert hdr[0] == "TGENO" and int(hdr[1]) == n_ind_total and int(hdr[2]) == n_snp_2m
    rlen_2m = (n_snp_2m + 3) // 4
    unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)

    n_eas = 0
    n_anc = 0
    for i in range(n_ind_total):
        buf = proc.stdout.read(rlen_2m)
        assert len(buf) == rlen_2m
        in_eas = i in eas_set
        anc_pos = anc_map.get(i)
        if not in_eas and anc_pos is None:
            continue
        b = np.frombuffer(buf, dtype=np.uint8)
        unpack_buf[0::4] = (b >> 6) & 3
        unpack_buf[1::4] = (b >> 4) & 3
        unpack_buf[2::4] = (b >> 2) & 3
        unpack_buf[3::4] = b & 3
        g_sub = unpack_buf[grid_ix]
        if in_eas:
            ok = g_sub != 3
            eas_num += np.where(ok, g_sub, 0)
            eas_den += ok.astype(np.int64) * 2
            n_eas += 1
        if anc_pos is not None:
            anc_geno[anc_pos] = g_sub
            n_anc += 1
    proc.stdout.close()
    assert proc.wait() == 0
    assert n_eas == len(eas_set) and n_anc == len(anc_indices)

    with np.errstate(divide="ignore", invalid="ignore"):
        af_eas = np.where(eas_den > 0, eas_num / eas_den, 0.5).astype(np.float64)
    af_eas = np.clip(af_eas, 0.005, 0.995)
    print(f"Streamed {n_eas} EAS reference genomes + {n_anc} ancient test genomes in {time.time()-t0:.1f}s")
    return af_eas, anc_geno


def build_windows(chrom: np.ndarray, bp: np.ndarray, cm: np.ndarray, win_cm: float = 6.0) -> tuple[np.ndarray, list[dict]]:
    """Build non-overlapping 6 cM autosomal windows masking MHC (chr6:25-35 Mb) and inv8p (chr8:7-13 Mb)."""
    mask_exclude = ((chrom == 6) & (bp >= 25_000_000) & (bp <= 35_000_000)) | (
        (chrom == 8) & (bp >= 7_000_000) & (bp <= 13_000_000)
    )
    win_id = np.full(len(chrom), -1, dtype=np.int32)
    meta = []
    cur = 0
    for c in range(1, 23):
        idx = np.where((chrom == c) & (~mask_exclude))[0]
        if idx.size == 0:
            continue
        c_cm = cm[idx]
        bins = np.floor(c_cm / win_cm).astype(np.int32)
        for b in np.unique(bins):
            sub = idx[bins == b]
            if sub.size < 40:
                continue
            win_id[sub] = cur
            meta.append(dict(
                win_id=cur, chrom=c,
                bp_start=int(bp[sub[0]]), bp_end=int(bp[sub[-1]]),
                cm_start=float(cm[sub[0]]), cm_end=float(cm[sub[-1]]),
                n_snps=int(sub.size),
            ))
            cur += 1
    return win_id, meta


def compute_diploid_window_llr(
    geno_mat: np.ndarray, af_eur: np.ndarray, af_eas: np.ndarray,
    win_id: np.ndarray, n_win: int, snp_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute exact diploid Hardy-Weinberg log P(g|p_EAS) - log P(g|p_EUR) per window."""
    pe = np.clip(af_eur, 0.005, 0.995)
    pa = np.clip(af_eas, 0.005, 0.995)
    # Per-SNP LLR table for genotypes 0, 1, 2, 3 (missing -> 0)
    ll0 = 2.0 * (np.log(1.0 - pa) - np.log(1.0 - pe))
    ll1 = (np.log(pa) + np.log(1.0 - pa)) - (np.log(pe) + np.log(1.0 - pe))
    ll2 = 2.0 * (np.log(pa) - np.log(pe))
    if snp_mask is not None:
        ll0 = np.where(snp_mask, ll0, 0.0)
        ll1 = np.where(snp_mask, ll1, 0.0)
        ll2 = np.where(snp_mask, ll2, 0.0)
    keep = win_id >= 0
    w_keep = win_id[keep]
    ll_lut = np.stack([ll0[keep], ll1[keep], ll2[keep], np.zeros(int(keep.sum()))], axis=0)  # (4, M)
    sub_g = geno_mat[:, keep]
    n_ind = sub_g.shape[0]
    out = np.zeros((n_ind, n_win), dtype=np.float64)
    col_idx = np.arange(sub_g.shape[1])
    for i in range(n_ind):
        vals = ll_lut[sub_g[i], col_idx]
        out[i] = np.bincount(w_keep, weights=vals, minlength=n_win)
    return out


def compute_pseudohap_window_llr(
    geno_mat: np.ndarray, af_eur: np.ndarray, af_eas: np.ndarray,
    win_id: np.ndarray, n_win: int, snp_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute pseudo-haploid log P(allele|p_EAS) - log P(allele|p_EUR) per window (g=0 -> ref, g=2 -> alt, g=1 -> 0.5*het)."""
    pe = np.clip(af_eur, 0.005, 0.995)
    pa = np.clip(af_eas, 0.005, 0.995)
    ll0 = np.log(1.0 - pa) - np.log(1.0 - pe)
    ll1 = 0.5 * ((np.log(pa) + np.log(1.0 - pa)) - (np.log(pe) + np.log(1.0 - pe)))
    ll2 = np.log(pa) - np.log(pe)
    if snp_mask is not None:
        ll0 = np.where(snp_mask, ll0, 0.0)
        ll1 = np.where(snp_mask, ll1, 0.0)
        ll2 = np.where(snp_mask, ll2, 0.0)
    keep = win_id >= 0
    w_keep = win_id[keep]
    ll_lut = np.stack([ll0[keep], ll1[keep], ll2[keep], np.zeros(int(keep.sum()))], axis=0)
    sub_g = geno_mat[:, keep]
    n_ind = sub_g.shape[0]
    out = np.zeros((n_ind, n_win), dtype=np.float64)
    col_idx = np.arange(sub_g.shape[1])
    for i in range(n_ind):
        vals = ll_lut[sub_g[i], col_idx]
        out[i] = np.bincount(w_keep, weights=vals, minlength=n_win)
    return out


# Global worker state for multiprocessing HMM scanning
_W_STATE = {}


def _init_worker(chrom, bp, cm, af_eur, af_eas, anc_ld, hmm_dir):
    sys.path.insert(0, str(hmm_dir))
    import ibd_hmm
    _W_STATE["grid_eur"] = ibd_hmm.PrecompGrid2State(chrom, bp, cm, af_eur)
    _W_STATE["grid_eas"] = ibd_hmm.PrecompGrid2State(chrom, bp, cm, af_eas)
    _W_STATE["anc_ld"] = anc_ld
    _W_STATE["check_ld"] = ibd_hmm.check_long_ld


def _scan_one_focal(args):
    focal_idx, focal_id, focal_grp, g_focal, win_meta, focal_win_llr, anc_meta, min_cm, min_llr = args
    grid_eur = _W_STATE["grid_eur"]
    grid_eas = _W_STATE["grid_eas"]
    anc_ld = _W_STATE["anc_ld"]
    check_ld = _W_STATE["check_ld"]

    # Map focal window LLR by chromosome for fast overlap lookup
    win_by_chr = collections.defaultdict(list)
    for w in win_meta:
        win_by_chr[w["chrom"]].append((w["bp_start"], w["bp_end"], float(focal_win_llr[w["win_id"]])))

    def max_eas_in_seg(c, b0, b1):
        best = -999.0
        for wb0, wb1, llr in win_by_chr[c]:
            if min(b1, wb1) > max(b0, wb0):
                if llr > best:
                    best = llr
        return best

    seg_records = []
    for a_i, am in enumerate(anc_meta):
        a_g = anc_ld[a_i]
        segs_eur, theta_eur = grid_eur.scan_2state(g_focal, a_g, min_cm=min_cm, min_llr_report=min_llr)
        clean_eur = [
            s for s in segs_eur
            if s["length_cm"] >= min_cm and s["max_gap_mb"] < 3.0 and check_ld(s["chrom"], s["bp_start"], s["bp_end"]) == "none"
        ]
        if not clean_eur:
            continue
        # Only run af_EAS re-scoring when af_EUR produces >=1 clean hit (and also check whether af_EAS creates any hit on matched pairs)
        segs_eas, theta_eas = grid_eas.scan_2state(g_focal, a_g, min_cm=min_cm, min_llr_report=10.0)
        clean_eas = [
            s for s in segs_eas
            if s["length_cm"] >= min_cm and s["max_gap_mb"] < 3.0 and check_ld(s["chrom"], s["bp_start"], s["bp_end"]) == "none"
        ]
        for s in clean_eur:
            # Find max overlapping segment under af_EAS on same chromosome
            ov_llr = 0.0
            ov_cm = 0.0
            for se in clean_eas:
                if se["chrom"] == s["chrom"] and min(se["bp_end"], s["bp_end"]) > max(se["bp_start"], s["bp_start"]):
                    if se["llr_ibd"] > ov_llr:
                        ov_llr = se["llr_ibd"]
                        ov_cm = se["length_cm"]
            eas_win_llr = max_eas_in_seg(s["chrom"], s["bp_start"], s["bp_end"])
            seg_records.append(dict(
                focal_id=focal_id, focal_group=focal_grp,
                anc_id=am["genetic_id"], anc_stratum=am["stratum"], anc_country=am["country"],
                anc_group=am["group_id"], anc_year_ce=am["year_ce"],
                chrom=s["chrom"], bp_start=s["bp_start"], bp_end=s["bp_end"],
                length_cm_eur=round(s["length_cm"], 3), llr_eur=round(s["llr_ibd"], 3),
                n_snps_eur=s["n_called_ld"], max_gap_mb=round(s["max_gap_mb"], 3),
                length_cm_eas=round(ov_cm, 3), llr_eas=round(ov_llr, 3),
                collapsed_lt18=int(ov_llr < min_llr),
                focal_eas_win_llr=round(eas_win_llr, 3),
            ))
    return seg_records


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--hmm-dir", type=Path, required=True, help="Path to ibd_hmm.py / ibd_hmm_2state.c")
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    t_start = time.time()
    sys.path.insert(0, str(args.hmm_dir))
    import ibd_hmm
    ibd_hmm.get_lib()  # Compile once in main process before forking workers

    snp_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    anno_path = args.aadr_dir / "v66.p1_1240K.aadr.PUB.anno"
    geno_path = args.aadr_dir / "2M.geno.zst"
    tier1_path = args.cache_dir / "tier1_full.npz"
    tier2_path = args.cache_dir / "tier2_matched.npz"
    sim_path = args.cache_dir / "sim_donors_1kg.npz"
    en_path = args.cache_dir / "erfurt_norwich_50_aut.npz"
    roq_path = args.cache_dir / "roquetes_11_called.npz"

    n_snp_2m = sum(1 for _ in snp_path.open())

    # Strictly public grid arrays from tier1_full.npz
    with np.load(tier1_path, allow_pickle=True) as t1:
        t1_ix = t1["ix"].astype(np.int64)
        t1_chr = t1["chrom"].astype(np.int8)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_cm = t1["cm"].astype(np.float64)
        t1_tv = t1["is_tv"].astype(bool)
        t1_af_eur = np.clip(t1["af_eur"].astype(np.float64), 0.005, 0.995)
        t1_ld = t1["ld_mask"].astype(bool)

    # Strictly public GH_272 array from tier2_matched.npz (never touch private arrays)
    with np.load(tier2_path, allow_pickle=True) as t2:
        t2_idx = t2["t1_idx"].astype(np.int64)
        t2_ld = t2["ld_mask"].astype(bool)
        t2_af_aj = np.clip(t2["af_aj"].astype(np.float64), 0.005, 0.995)
        gh_geno = t2["gh_geno"].astype(np.uint8)  # (272, 232939)

    # Strictly public 1000G CEU/TSI diploid donors
    with np.load(sim_path, allow_pickle=True) as sd:
        sim_geno_full = sd["geno"].astype(np.uint8)  # (100, 1145078)
        sim_ids = [str(x) for x in sd["ids"]]
        sim_groups = [str(x) for x in sd["groups"]]

    # Strictly public medieval Jewish genomes (Erfurt, Norwich, Tàrrega)
    with np.load(en_path, allow_pickle=True) as en:
        en_ids = [str(x) for x in en["genetic_id"]]
        en_site = [str(x) for x in en["site"]]
        en_grp = [str(x) for x in en["group"]]
        en_geno_full = en["aut_geno"].astype(np.uint8)
    with np.load(roq_path, allow_pickle=True) as rq:
        rq_ids = [str(x) for x in rq["individuals"]]
        rq_geno_full = rq["merged_geno"].astype(np.uint8)

    # Stream AADR 2M for af_eas and 300 stratified ancient genomes
    n_ind_total, eas_ref_indices, selected_strata = select_aadr_samples(anno_path, ind_path)
    anc_meta = []
    for cat in ("Americas_NegCtrl", "EastSEAsia_NegCtrl", "Avar_Steppe", "Xiongnu_Steppe"):
        anc_meta.extend(selected_strata[cat])
    anc_indices = [r["ridx"] for r in anc_meta]
    t1_af_eas, anc_geno_full = stream_tgeno_subset(
        geno_path, n_ind_total, n_snp_2m, t1_ix, eas_ref_indices, anc_indices,
    )

    # Save ancient comparator roster
    with (OUT / "ancient_roster.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["stratum", "genetic_id", "master_id", "group_id", "country", "locality", "year_ce", "snps_1240k"],
            delimiter="\t",
        )
        w.writeheader()
        for r in anc_meta:
            w.writerow({k: r[k] for k in w.fieldnames})

    # === EXPERIMENT A: Genome-wide 6 cM EAS-vs-EUR local-ancestry window scan ===
    # Project onto exact 134,042-SNP LD-pruned GH_272 matched grid for apples-to-apples modern comparison
    m_chr = t1_chr[t2_idx][t2_ld]
    m_bp = t1_bp[t2_idx][t2_ld]
    m_cm = t1_cm[t2_idx][t2_ld]
    m_tv = t1_tv[t2_idx][t2_ld]
    m_af_eur = t1_af_eur[t2_idx][t2_ld]
    m_af_eas = t1_af_eas[t2_idx][t2_ld]
    m_af_aj = t2_af_aj[t2_ld]

    gh_ld = gh_geno[:, t2_ld]
    sim_ld = sim_geno_full[:, t2_idx][:, t2_ld]
    anc_ld = anc_geno_full[:, t2_idx][:, t2_ld]

    win_id_m, win_meta_m = build_windows(m_chr, m_bp, m_cm, win_cm=6.0)
    n_win_m = len(win_meta_m)
    print(f"Matched modern LD grid: {len(m_chr):,} SNPs ({int(m_tv.sum()):,} TV) across {n_win_m} non-overlapping 6 cM windows")

    gh_w_all = compute_diploid_window_llr(gh_ld, m_af_eur, m_af_eas, win_id_m, n_win_m, None)
    gh_w_tv = compute_diploid_window_llr(gh_ld, m_af_eur, m_af_eas, win_id_m, n_win_m, m_tv)
    sim_w_all = compute_diploid_window_llr(sim_ld, m_af_eur, m_af_eas, win_id_m, n_win_m, None)
    sim_w_tv = compute_diploid_window_llr(sim_ld, m_af_eur, m_af_eas, win_id_m, n_win_m, m_tv)

    # Also score all 50 medieval Jewish burials on the exact same 6 cM windows (both matched LD grid AND full 461k LD grid)
    # Deduplicate Erfurt+Norwich by Master ID? Keep unique primary rows (filter out duplicate .SG/.AG if same prefix)
    med_rows_meta = []
    med_geno_list = []
    seen_en_base = set()
    # Prefer highest call rate per individual in erfurt_norwich_50_aut.npz
    en_called = (en_geno_full != 3).sum(axis=1)
    for i in np.argsort(-en_called):
        gid = en_ids[i]
        base_id = gid.split(".")[0]
        if base_id in seen_en_base:
            continue
        seen_en_base.add(base_id)
        grp_lbl = "Norwich_1190" if en_site[i] == "Norwich" else (
            "Erfurt_EU" if "highEastEU" in en_grp[i] else (
                "Erfurt_ME" if "lowEastEU" in en_grp[i] else "Erfurt_Other"
            )
        )
        med_rows_meta.append(dict(id=gid, site=en_site[i], group=grp_lbl, n_called=int(en_called[i])))
        med_geno_list.append(en_geno_full[i])
    for i, rid in enumerate(rq_ids):
        grp_lbl = "Tarrega_West" if rid in ("ROQ1", "ROQ4", "ROQ5", "ROQ7") else (
            "Tarrega_Iberian" if rid in ("ROQ2", "ROQ3", "ROQ13") else "Tarrega_Other"
        )
        med_rows_meta.append(dict(id=rid, site="Tarrega", group=grp_lbl, n_called=int((rq_geno_full[i] != 3).sum())))
        med_geno_list.append(rq_geno_full[i])
    med_geno_full = np.stack(med_geno_list, axis=0)
    med_ld_m = med_geno_full[:, t2_idx][:, t2_ld]
    med_w_m = compute_pseudohap_window_llr(med_ld_m, m_af_eur, m_af_eas, win_id_m, n_win_m, None)

    # Full 461k LD grid for medieval Jewish burials
    f_chr, f_bp, f_cm, f_tv = t1_chr[t1_ld], t1_bp[t1_ld], t1_cm[t1_ld], t1_tv[t1_ld]
    f_af_eur, f_af_eas = t1_af_eur[t1_ld], t1_af_eas[t1_ld]
    win_id_f, win_meta_f = build_windows(f_chr, f_bp, f_cm, win_cm=6.0)
    med_ld_f = med_geno_full[:, t1_ld]
    med_w_f_all = compute_pseudohap_window_llr(med_ld_f, f_af_eur, f_af_eas, win_id_f, len(win_meta_f), None)
    med_w_f_tv = compute_pseudohap_window_llr(med_ld_f, f_af_eur, f_af_eas, win_id_f, len(win_meta_f), f_tv)

    # Write modern per-individual window summaries
    mod_summary_rows = []
    for i in range(gh_ld.shape[0]):
        w_a, w_t = gh_w_all[i], gh_w_tv[i]
        mod_summary_rows.append(dict(
            sample_id=f"GH_{i:03d}", cohort="GH_272",
            n_ge10=int((w_a >= 10.0).sum()), n_ge15=int((w_a >= 15.0).sum()), n_ge20=int((w_a >= 20.0).sum()),
            n_tv_ge5=int((w_t >= 5.0).sum()),
            max_llr_all=f"{w_a.max():.3f}", max_llr_tv=f"{w_t.max():.3f}",
            median_llr_all=f"{np.median(w_a):.3f}",
        ))
    for i in range(sim_ld.shape[0]):
        w_a, w_t = sim_w_all[i], sim_w_tv[i]
        mod_summary_rows.append(dict(
            sample_id=sim_ids[i], cohort=f"1KG_{sim_groups[i]}",
            n_ge10=int((w_a >= 10.0).sum()), n_ge15=int((w_a >= 15.0).sum()), n_ge20=int((w_a >= 20.0).sum()),
            n_tv_ge5=int((w_t >= 5.0).sum()),
            max_llr_all=f"{w_a.max():.3f}", max_llr_tv=f"{w_t.max():.3f}",
            median_llr_all=f"{np.median(w_a):.3f}",
        ))
    with (OUT / "window_summary_modern.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(mod_summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(mod_summary_rows)

    # Cohort enrichment tests (GH_272 vs 1KG CEU+TSI, and Erfurt-EU vs Erfurt-ME)
    enrich_rows = []
    for metric_name, gh_v, eur_v in [
        ("windows_ge10_all", (gh_w_all >= 10.0).sum(axis=1), (sim_w_all >= 10.0).sum(axis=1)),
        ("windows_ge15_all", (gh_w_all >= 15.0).sum(axis=1), (sim_w_all >= 15.0).sum(axis=1)),
        ("windows_ge20_all", (gh_w_all >= 20.0).sum(axis=1), (sim_w_all >= 20.0).sum(axis=1)),
        ("max_window_llr_all", gh_w_all.max(axis=1), sim_w_all.max(axis=1)),
        ("windows_ge5_tv", (gh_w_tv >= 5.0).sum(axis=1), (sim_w_tv >= 5.0).sum(axis=1)),
        ("max_window_llr_tv", gh_w_tv.max(axis=1), sim_w_tv.max(axis=1)),
    ]:
        u_stat, p_val = mannwhitneyu(gh_v, eur_v, alternative="greater")
        enrich_rows.append(dict(
            comparison="GH_272_vs_1KG_CEU_TSI", metric=metric_name,
            n_a=len(gh_v), mean_a=f"{np.mean(gh_v):.4f}", median_a=f"{np.median(gh_v):.3f}", frac_gt0_a=f"{np.mean(gh_v > 0):.4f}",
            n_b=len(eur_v), mean_b=f"{np.mean(eur_v):.4f}", median_b=f"{np.median(eur_v):.3f}", frac_gt0_b=f"{np.mean(eur_v > 0):.4f}",
            mwu_p_greater=f"{p_val:.6g}",
        ))

    # Medieval Jewish per-burial summary + Erfurt-EU vs Erfurt-ME enrichment
    med_summary_rows = []
    erf_eu_idx, erf_me_idx = [], []
    for i, m in enumerate(med_rows_meta):
        wa, wt = med_w_f_all[i], med_w_f_tv[i]
        top_w = int(np.argmax(wa))
        twm = win_meta_f[top_w]
        med_summary_rows.append(dict(
            burial_id=m["id"], site=m["site"], group=m["group"], n_called_2m=m["n_called"],
            n_ge10_full=int((wa >= 10.0).sum()), n_ge15_full=int((wa >= 15.0).sum()),
            max_llr_full=f"{wa.max():.3f}", max_llr_tv_full=f"{wt.max():.3f}",
            top_locus=f"chr{twm['chrom']}:{twm['bp_start']/1e6:.1f}-{twm['bp_end']/1e6:.1f}Mb",
        ))
        if m["group"] == "Erfurt_EU" and m["n_called"] >= 300000:
            erf_eu_idx.append(i)
        elif m["group"] == "Erfurt_ME" and m["n_called"] >= 300000:
            erf_me_idx.append(i)
    with (OUT / "window_summary_medieval.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(med_summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(med_summary_rows)

    for metric_name, vec in [
        ("windows_ge10_full", (med_w_f_all >= 10.0).sum(axis=1)),
        ("windows_ge15_full", (med_w_f_all >= 15.0).sum(axis=1)),
        ("max_window_llr_full", med_w_f_all.max(axis=1)),
        ("max_window_llr_tv_full", med_w_f_tv.max(axis=1)),
    ]:
        va, vb = vec[erf_eu_idx], vec[erf_me_idx]
        _, p_val = mannwhitneyu(va, vb, alternative="greater")
        enrich_rows.append(dict(
            comparison="Erfurt_EU_vs_Erfurt_ME_ge300k", metric=metric_name,
            n_a=len(va), mean_a=f"{np.mean(va):.4f}", median_a=f"{np.median(va):.3f}", frac_gt0_a=f"{np.mean(va > 0):.4f}",
            n_b=len(vb), mean_b=f"{np.mean(vb):.4f}", median_b=f"{np.median(vb):.3f}", frac_gt0_b=f"{np.mean(vb > 0):.4f}",
            mwu_p_greater=f"{p_val:.6g}",
        ))
    with (OUT / "group_enrichment.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(enrich_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(enrich_rows)

    # Top recurrent East-Asian local-ancestry loci blindly across GH_272
    locus_rows = []
    for w_i, wm in enumerate(win_meta_m):
        gh_col = gh_w_all[:, w_i]
        sim_col = sim_w_all[:, w_i]
        med_col = med_w_m[:, w_i]
        n_gh_10 = int((gh_col >= 10.0).sum())
        n_gh_15 = int((gh_col >= 15.0).sum())
        if n_gh_10 < 2 and float(gh_col.max()) < 18.0:
            continue
        best_med_i = int(np.argmax(med_col))
        best_med_val = float(med_col[best_med_i])
        med_carriers = [
            f"{med_rows_meta[k]['id']}({med_rows_meta[k]['group']}:{med_col[k]:.1f})"
            for k in np.where(med_col >= 5.0)[0]
        ]
        locus_rows.append(dict(
            chrom=wm["chrom"], bp_start=wm["bp_start"], bp_end=wm["bp_end"],
            cm_start=f"{wm['cm_start']:.2f}", cm_end=f"{wm['cm_end']:.2f}", n_snps=wm["n_snps"],
            gh_n_ge10=n_gh_10, gh_n_ge15=n_gh_15, gh_max_llr=f"{gh_col.max():.3f}",
            gh_max_tv=f"{gh_w_tv[:, w_i].max():.3f}",
            eur1kg_n_ge10=int((sim_col >= 10.0).sum()), eur1kg_max_llr=f"{sim_col.max():.3f}",
            best_med_id=med_rows_meta[best_med_i]["id"], best_med_group=med_rows_meta[best_med_i]["group"],
            best_med_llr=f"{best_med_val:.3f}",
            med_carriers_ge5=";".join(med_carriers) if med_carriers else "none",
        ))
    locus_rows.sort(key=lambda r: (-r["gh_n_ge15"], -r["gh_n_ge10"], -float(r["gh_max_llr"])))
    with (OUT / "top_eas_loci_gh272.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(locus_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(locus_rows[:60])

    print(f"Experiment A done ({time.time()-t_start:.1f}s): {len(locus_rows)} candidate EAS loci in GH_272")

    # === EXPERIMENT B: Direct af_EUR vs af_EAS IBD HMM inflation audit ===
    # Blindly select focal modern genomes strictly from Experiment A scores
    gh_max = gh_w_all.max(axis=1)
    gh_order = np.argsort(-gh_max)
    top25_gh = gh_order[:25]
    mid_start = len(gh_order) // 2 - 5
    med10_gh = gh_order[mid_start:mid_start + 10]

    sim_max = sim_w_all.max(axis=1)
    sim_order = np.argsort(-sim_max)
    top5_sim = sim_order[:5]
    med10_sim = sim_order[45:55]

    focal_tasks = []
    for idx in top25_gh:
        focal_tasks.append((int(idx), f"GH_{int(idx):03d}", "GH_Top25_EAS", gh_ld[idx], win_meta_m, gh_w_all[idx], anc_meta, 5.0, 18.0))
    for idx in med10_gh:
        focal_tasks.append((int(idx), f"GH_{int(idx):03d}", "GH_Median10", gh_ld[idx], win_meta_m, gh_w_all[idx], anc_meta, 5.0, 18.0))
    for idx in top5_sim:
        focal_tasks.append((int(idx), sim_ids[idx], "EUR_Top5_EAS", sim_ld[idx], win_meta_m, sim_w_all[idx], anc_meta, 5.0, 18.0))
    for idx in med10_sim:
        focal_tasks.append((int(idx), sim_ids[idx], "EUR_Median10", sim_ld[idx], win_meta_m, sim_w_all[idx], anc_meta, 5.0, 18.0))

    print(f"Launching Experiment B HMM scan: {len(focal_tasks)} focal modern x {len(anc_meta)} ancient = {len(focal_tasks)*len(anc_meta):,} pairs on {args.workers} workers...")
    t_hmm = time.time()
    all_segs = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_worker,
        initargs=(m_chr, m_bp, m_cm, m_af_eur, m_af_eas, anc_ld, args.hmm_dir),
    ) as ex:
        for res in ex.map(_scan_one_focal, focal_tasks):
            all_segs.extend(res)
    print(f"Experiment B modern HMM scan finished in {time.time()-t_hmm:.1f}s: {len(all_segs)} af_EUR segments (>=5 cM, LLR>=18)")

    # Also run Experiment B on ancient medieval Jewish burials (10 highest-cov Erfurt-EU + 10 highest-cov Erfurt-ME) on matched grid
    erf_eu_top10 = sorted(erf_eu_idx, key=lambda i: -med_rows_meta[i]["n_called"])[:10]
    erf_me_top10 = sorted(erf_me_idx, key=lambda i: -med_rows_meta[i]["n_called"])[:10]
    anc_tasks = []
    for idx in erf_eu_top10:
        anc_tasks.append((idx, med_rows_meta[idx]["id"], "Erfurt_EU_Top10", med_ld_m[idx], win_meta_m, med_w_m[idx], anc_meta, 5.0, 18.0))
    for idx in erf_me_top10:
        anc_tasks.append((idx, med_rows_meta[idx]["id"], "Erfurt_ME_Top10", med_ld_m[idx], win_meta_m, med_w_m[idx], anc_meta, 5.0, 18.0))
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_worker,
        initargs=(m_chr, m_bp, m_cm, m_af_eur, m_af_eas, anc_ld, args.hmm_dir),
    ) as ex:
        for res in ex.map(_scan_one_focal, anc_tasks):
            all_segs.extend(res)

    all_segs.sort(key=lambda r: -r["llr_eur"])
    seg_fields = [
        "focal_id", "focal_group", "anc_id", "anc_stratum", "anc_country", "anc_group", "anc_year_ce",
        "chrom", "bp_start", "bp_end", "length_cm_eur", "llr_eur", "n_snps_eur", "max_gap_mb",
        "length_cm_eas", "llr_eas", "collapsed_lt18", "focal_eas_win_llr",
    ]
    with (OUT / "af_inflation_segments.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=seg_fields, delimiter="\t")
        w.writeheader()
        w.writerows(all_segs)

    # Summarize AF-inflation rates and collapse ratios by focal_group x anc_stratum
    n_focal_by_grp = collections.Counter(t[2] for t in focal_tasks + anc_tasks)
    n_anc_by_str = collections.Counter(a["stratum"] for a in anc_meta)
    seg_by_cell = collections.defaultdict(list)
    for s in all_segs:
        seg_by_cell[(s["focal_group"], s["anc_stratum"])].append(s)
    summary_rows = []
    for fg in ("GH_Top25_EAS", "GH_Median10", "EUR_Top5_EAS", "EUR_Median10", "Erfurt_EU_Top10", "Erfurt_ME_Top10"):
        for st in ("Americas_NegCtrl", "EastSEAsia_NegCtrl", "Avar_Steppe", "Xiongnu_Steppe"):
            lst = seg_by_cell[(fg, st)]
            n_pairs = n_focal_by_grp[fg] * n_anc_by_str[st]
            n_hits = len(lst)
            n_coll = sum(x["collapsed_lt18"] for x in lst)
            n_in_eas_win = sum(1 for x in lst if x["focal_eas_win_llr"] >= 10.0)
            max_eur = max((x["llr_eur"] for x in lst), default=0.0)
            max_eas = max((x["llr_eas"] for x in lst), default=0.0)
            med_drop = float(np.median([x["llr_eur"] - x["llr_eas"] for x in lst])) if lst else 0.0
            summary_rows.append(dict(
                focal_group=fg, anc_stratum=st, n_pairs=n_pairs,
                n_hits_eur_ge18=n_hits, rate_per_1000=f"{1000.0*n_hits/max(1,n_pairs):.2f}",
                n_hits_in_eas_win_ge10=n_in_eas_win,
                n_collapsed_under_eas=n_coll,
                collapse_frac=f"{n_coll/n_hits:.4f}" if n_hits > 0 else "NA",
                max_llr_eur=f"{max_eur:.2f}", max_llr_eas=f"{max_eas:.2f}",
                median_llr_drop=f"{med_drop:.2f}",
            ))
    with (OUT / "af_inflation_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    # === EXPERIMENT C: Positive control specificity — genuine medieval Jewish IBD vs GH_272 ===
    # Scan GH_Top25_EAS + GH_Median10 against 10 highest-coverage Erfurt-ME + Norwich anchors under af_EUR
    pos_anc_idx = erf_me_top10[:8] + [i for i, m in enumerate(med_rows_meta) if m["id"] in ("SB604.SG", "SB605.SG")]
    grid_eur = ibd_hmm.PrecompGrid2State(m_chr, m_bp, m_cm, m_af_eur)
    grid_aj = ibd_hmm.PrecompGrid2State(m_chr, m_bp, m_cm, m_af_aj)
    win_by_chr = collections.defaultdict(list)
    for wm in win_meta_m:
        win_by_chr[wm["chrom"]].append((wm["bp_start"], wm["bp_end"], wm["win_id"]))

    pos_rows = []
    for idx in list(top25_gh) + list(med10_gh):
        g_f = gh_ld[idx]
        w_f = gh_w_all[idx]
        fg = "GH_Top25_EAS" if idx in set(top25_gh) else "GH_Median10"
        for pi in pos_anc_idx:
            segs, _ = grid_eur.scan_2state(g_f, med_ld_m[pi], min_cm=5.0, min_llr_report=18.0)
            for s in segs:
                if s["max_gap_mb"] >= 3.0 or ibd_hmm.check_long_ld(s["chrom"], s["bp_start"], s["bp_end"]) != "none":
                    continue
                # Check af_AJ score too
                segs_aj, _ = grid_aj.scan_2state(g_f, med_ld_m[pi], min_cm=5.0, min_llr_report=10.0)
                ov_aj = max(
                    (sa["llr_ibd"] for sa in segs_aj if sa["chrom"] == s["chrom"] and min(sa["bp_end"], s["bp_end"]) > max(sa["bp_start"], s["bp_start"])),
                    default=0.0,
                )
                eas_vals = [float(w_f[wid]) for b0, b1, wid in win_by_chr[s["chrom"]] if min(b1, s["bp_end"]) > max(b0, s["bp_start"])]
                max_eas_w = max(eas_vals) if eas_vals else -999.0
                pos_rows.append(dict(
                    focal_id=f"GH_{int(idx):03d}", focal_group=fg,
                    medieval_id=med_rows_meta[pi]["id"], medieval_group=med_rows_meta[pi]["group"],
                    chrom=s["chrom"], bp_start=s["bp_start"], bp_end=s["bp_end"],
                    length_cm=round(s["length_cm"], 3), llr_eur=round(s["llr_ibd"], 3),
                    llr_aj=round(ov_aj, 3), focal_eas_win_llr=round(max_eas_w, 3),
                ))
    pos_rows.sort(key=lambda r: -r["llr_eur"])
    with (OUT / "positive_control_segments.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pos_rows[0].keys()) if pos_rows else ["focal_id"], delimiter="\t")
        w.writeheader()
        w.writerows(pos_rows)

    # Record public input provenance manifest
    manifest = [
        ("v66.p1_2M_compatibility.aadr.patch.PUB.snp", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", snp_path),
        ("v66.p1_2M_compatibility.aadr.patch.PUB.ind", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", ind_path),
        ("v66.p1_1240K.aadr.PUB.anno", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", anno_path),
        ("2M.geno.zst", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", geno_path),
        ("tier1_full.npz (public SNP grid, ld_mask, af_eur only)", "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW", tier1_path),
        ("tier2_matched.npz (public gh_geno, ld_mask, af_aj only)", "Gladstein-Hammer public Ashkenazi panel (n=272)", tier2_path),
        ("sim_donors_1kg.npz", "1000 Genomes Phase 3 CEU/TSI public donors (n=100)", sim_path),
        ("erfurt_norwich_50_aut.npz", "Erfurt PRJEB53475/PRJEB106907 & Norwich PRJEB55223 public extract", en_path),
        ("roquetes_11_called.npz", "Tàrrega 1348 CE PRJEB107193 (Pallarés-Viña et al. 2026)", roq_path),
    ]
    with (OUT / "inputs.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["source", "accession", "size_bytes", "sha256"], delimiter="\t")
        w.writeheader()
        for label, acc, path in manifest:
            sz, dig = sha256_file(path)
            w.writerow(dict(source=label, accession=acc, size_bytes=sz, sha256=dig))

    print(f"Completed 08_silk_road_af_calibration in {time.time()-t_start:.1f}s ({len(all_segs)} AF-inflation segs, {len(pos_rows)} positive control segs).")


if __name__ == "__main__":
    main()
