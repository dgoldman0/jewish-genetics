#!/usr/bin/env python3
"""Track 1 / Pillar 1: Blind genome-wide sweep of all 681 historical Mediterranean AADR v66.p1 burials
(+ 50 medieval Jewish benchmarks) against GH_272 Ashkenazi and 1000G CEU/TSI controls.

Strictly public datasets only. Includes Track 2's af_EAS local-ancestry inflation guard,
af_AJ re-scoring, transversion verification, and unpruned raw-genotype IBS0 checks.
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import hashlib
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

MED_COUNTRIES = {
    "Italy", "Spain", "Portugal", "Morocco", "Algeria", "Tunisia", "Libya",
    "Egypt", "Israel", "Lebanon", "Syria", "Jordan", "Greece", "Turkey", "Cyprus",
}
MODERN_EAS_GROUPS = {"CHB", "CHS", "JPT", "CDX", "KHV", "Han", "Han.DG", "Japanese", "Japanese.DG"}

REGION_MAP = {
    "Italy": "Italy",
    "Spain": "Iberia", "Portugal": "Iberia",
    "Morocco": "North_Africa", "Algeria": "North_Africa", "Tunisia": "North_Africa", "Libya": "North_Africa",
    "Egypt": "Levant_Egypt", "Israel": "Levant_Egypt", "Lebanon": "Levant_Egypt", "Syria": "Levant_Egypt", "Jordan": "Levant_Egypt",
    "Greece": "Anatolia_Aegean", "Turkey": "Anatolia_Aegean", "Cyprus": "Anatolia_Aegean",
}


def select_med_and_eas(anno_path: Path, ind_path: Path) -> tuple[int, list[int], list[dict]]:
    ind_to_idx = {}
    n_ind = 0
    with ind_path.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if p:
                ind_to_idx[p[0]] = idx
                n_ind += 1

    eas_best: dict[str, tuple[int, int]] = {}
    med_best: dict[str, dict] = {}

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
        c_mt = next(c for c in cols if "mtDNA haplogroup" in c)
        c_y = next(c for c in cols if "Y haplogroup in terminal" in c)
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
            try:
                ce = 1950.0 - float(row[c_date])
            except Exception:
                ce = 1950.0
            ridx = ind_to_idx[gid]

            if (".DG" in gid or ".SG" in gid) and ce >= 1900 and grp in MODERN_EAS_GROUPS:
                prev = eas_best.get(mid)
                if prev is None or snps > prev[0]:
                    eas_best[mid] = (snps, ridx)
                continue

            if cnt in MED_COUNTRIES and -800 <= ce <= 1850:
                prev = med_best.get(mid)
                if prev is None or snps > prev["snps_1240k"]:
                    med_best[mid] = dict(
                        genetic_id=gid, master_id=mid, group_id=grp, country=cnt,
                        region=REGION_MAP[cnt], locality=row[c_loc].strip(),
                        year_ce=round(ce, 1), snps_1240k=snps,
                        mt=row[c_mt].strip(), y_hap=row[c_y].strip(),
                        ridx=ridx,
                    )

    eas_indices = sorted(v[1] for v in eas_best.values())
    med_recs = sorted(med_best.values(), key=lambda r: (r["region"], r["country"], -r["snps_1240k"], r["genetic_id"]))
    return n_ind, eas_indices, med_recs


def stream_tgeno_med(
    geno_zst: Path, n_ind_total: int, n_snp_2m: int, grid_ix: np.ndarray,
    eas_indices: list[int], med_indices: list[int],
) -> tuple[np.ndarray, np.ndarray]:
    t0 = time.time()
    n_grid = len(grid_ix)
    eas_set = set(eas_indices)
    med_map = {ridx: pos for pos, ridx in enumerate(med_indices)}
    med_geno = np.full((len(med_indices), n_grid), 3, dtype=np.uint8)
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

    for i in range(n_ind_total):
        buf = proc.stdout.read(rlen_2m)
        assert len(buf) == rlen_2m
        in_eas = i in eas_set
        mp = med_map.get(i)
        if not in_eas and mp is None:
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
        if mp is not None:
            med_geno[mp] = g_sub
    proc.stdout.close()
    assert proc.wait() == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        af_eas = np.clip(np.where(eas_den > 0, eas_num / eas_den, 0.5), 0.005, 0.995).astype(np.float64)
    print(f"Streamed {len(eas_set)} EAS refs + {len(med_indices)} Mediterranean burials in {time.time()-t0:.1f}s")
    return af_eas, med_geno


_W = {}


def _init_p1_worker(chrom, bp, cm, af_eur, mod_ld, n_gh, hmm_dir):
    sys.path.insert(0, str(hmm_dir))
    import ibd_hmm
    _W["grid"] = ibd_hmm.PrecompGrid2State(chrom, bp, cm, af_eur)
    _W["check_ld"] = ibd_hmm.check_long_ld
    _W["mod_ld"] = mod_ld
    _W["n_gh"] = n_gh


def _scan_one_ancient(task):
    anc_pos, anc_id, anc_cat, anc_geno_ld = task
    grid = _W["grid"]
    check_ld = _W["check_ld"]
    mod_ld = _W["mod_ld"]
    n_gh = _W["n_gh"]
    n_mod = mod_ld.shape[0]
    hits = []
    for m_i in range(n_mod):
        segs, _ = grid.scan_2state(mod_ld[m_i], anc_geno_ld, min_cm=5.0, min_llr_report=18.0)
        for s in segs:
            if s["length_cm"] >= 5.0 and s["max_gap_mb"] < 3.0 and check_ld(s["chrom"], s["bp_start"], s["bp_end"]) == "none":
                hits.append((
                    anc_pos, anc_id, anc_cat, m_i, int(m_i < n_gh),
                    s["chrom"], s["bp_start"], s["bp_end"],
                    round(s["cm_start"], 3), round(s["cm_end"], 3), round(s["length_cm"], 3),
                    round(s["llr_ibd"], 3), s["n_called_ld"], round(s["max_gap_mb"], 3),
                ))
    return hits


def compute_tv_llr_2state(g_mod: np.ndarray, a_anc: np.ndarray, af: np.ndarray, tv_mask: np.ndarray, eps: float = 0.015) -> tuple[float, int]:
    """Exact pseudo-haploid vs diploid IBD1 log-likelihood ratio on transversions only inside an interval."""
    ok = tv_mask & (g_mod < 3) & (a_anc < 3)
    n = int(ok.sum())
    if n == 0:
        return 0.0, 0
    g = g_mod[ok]
    a = a_anc[ok]  # 0 or 2 (or 1 for diploid)
    p = np.clip(af[ok], 0.005, 0.995)
    # Convert ancient genotype to allele prob (0 -> allele 0, 2 -> allele 1; if het 1 skip or use 0.5)
    is_hom = (a == 0) | (a == 2)
    g = g[is_hom]; a = a[is_hom]; p = p[is_hom]
    n = int(g.size)
    if n == 0:
        return 0.0, 0
    q = 1.0 - p
    # P(a | IBD0) = (1-eps)*p_a + eps*(1-p_a) where p_a = p if a==2 else q
    pa = np.where(a == 2, p, q)
    e0 = (1.0 - eps) * pa + eps * (1.0 - pa)
    # P(a | g, IBD1):
    # g=0 (0/0): shared allele is 0 -> P(a=0)=1-eps, P(a=2)=eps; unshared is random -> avg 0.5*(match) + 0.5*(pa)
    # Wait: in 2-state diploid-vs-pseudohaploid IBD1, the single sampled ancient allele is IBD with one of the modern's two alleles (prob 1/2 each):
    # Actually the ancient chromosome carries 1 allele IBD with 1 of the modern's 2 chromosomes -> so given modern genotype g:
    # g=0 -> IBD allele is 0 (prob 1); g=2 -> IBD allele is 1 (prob 1); g=1 -> IBD allele is 0 or 1 (prob 0.5 each).
    # Wait: ancient pseudo-haploid allele is drawn from the ancient's 2 chromosomes (1/2 chance IBD copy, 1/2 chance non-IBD copy)!
    # So P(a_obs | g, IBD1) = 0.5 * P_ibd_copy(a|g) + 0.5 * e0!
    p_copy = np.where(
        g == 0, np.where(a == 0, 1.0 - eps, eps),
        np.where(g == 2, np.where(a == 2, 1.0 - eps, eps), 0.5),
    )
    e1 = 0.5 * p_copy + 0.5 * e0
    return float(np.sum(np.log(e1 / e0))), n


def compute_eas_window_llr_interval(g_mod: np.ndarray, af_eur: np.ndarray, af_eas: np.ndarray) -> float:
    ok = g_mod < 3
    if not np.any(ok):
        return 0.0
    g = g_mod[ok]
    pe = np.clip(af_eur[ok], 0.005, 0.995)
    pa = np.clip(af_eas[ok], 0.005, 0.995)
    ll = np.where(
        g == 0, 2.0 * (np.log(1.0 - pa) - np.log(1.0 - pe)),
        np.where(g == 2, 2.0 * (np.log(pa) - np.log(pe)),
                 (np.log(pa) + np.log(1.0 - pa)) - (np.log(pe) + np.log(1.0 - pe))),
    )
    return float(ll.sum())


def cluster_intervals(hits_for_anc: list[tuple], llr_thresh: float = 20.0) -> list[dict]:
    """Cluster overlapping >=5 cM hits (LLR >= llr_thresh) for one ancient burial into distinct loci."""
    # Separate by chromosome and merge overlapping intervals among GH_272 hits
    gh_hits = [h for h in hits_for_anc if h[4] == 1 and h[11] >= llr_thresh]
    eur_hits = [h for h in hits_for_anc if h[4] == 0 and h[11] >= llr_thresh]
    if not gh_hits:
        return []
    by_chr = collections.defaultdict(list)
    for h in gh_hits:
        by_chr[h[5]].append(h)

    clusters = []
    for c, lst in sorted(by_chr.items()):
        lst.sort(key=lambda h: (h[6], h[7]))
        cur_s, cur_e = lst[0][6], lst[0][7]
        cur_members = [lst[0]]
        for h in lst[1:]:
            if h[6] <= cur_e:
                cur_e = max(cur_e, h[7])
                cur_members.append(h)
            else:
                clusters.append((c, cur_s, cur_e, cur_members))
                cur_s, cur_e, cur_members = h[6], h[7], [h]
        clusters.append((c, cur_s, cur_e, cur_members))

    out = []
    for c, b0, b1, members in clusters:
        # Deduplicate per modern individual (keep highest LLR)
        best_gh = {}
        for h in members:
            mi = h[3]
            if mi not in best_gh or h[11] > best_gh[mi][11]:
                best_gh[mi] = h
        best_eur = {}
        for h in eur_hits:
            if h[5] == c and min(h[7], b1) > max(h[6], b0):
                mi = h[3]
                if mi not in best_eur or h[11] > best_eur[mi][11]:
                    best_eur[mi] = h
        # Core overlap interval: median start/end across GH carriers
        core_b0 = int(np.median([h[6] for h in best_gh.values()]))
        core_b1 = int(np.median([h[7] for h in best_gh.values()]))
        if core_b1 <= core_b0:
            core_b0, core_b1 = b0, b1
        out.append(dict(
            chrom=c, bp_start=core_b0, bp_end=core_b1, span_start=b0, span_end=b1,
            gh_carriers=list(best_gh.values()), eur_carriers=list(best_eur.values()),
        ))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aadr-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--hmm-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=14)
    args = ap.parse_args()

    t_start = time.time()
    sys.path.insert(0, str(args.hmm_dir))
    import ibd_hmm
    ibd_hmm.get_lib()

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
    with np.load(tier1_path, allow_pickle=True) as t1:
        t1_ix = t1["ix"].astype(np.int64)
        t1_chr = t1["chrom"].astype(np.int8)
        t1_bp = t1["bp37"].astype(np.int32)
        t1_cm = t1["cm"].astype(np.float64)
        t1_tv = t1["is_tv"].astype(bool)
        t1_af_eur = np.clip(t1["af_eur"].astype(np.float64), 0.005, 0.995)

    # Strictly public GH_272 array only
    with np.load(tier2_path, allow_pickle=True) as t2:
        t2_idx = t2["t1_idx"].astype(np.int64)
        t2_ld = t2["ld_mask"].astype(bool)
        t2_af_aj = np.clip(t2["af_aj"].astype(np.float64), 0.005, 0.995)
        gh_full = t2["gh_geno"].astype(np.uint8)  # (272, 232939)

    with np.load(sim_path, allow_pickle=True) as sd:
        sim_full = sd["geno"][:, t2_idx].astype(np.uint8)  # (100, 232939)
        sim_ids = [str(x) for x in sd["ids"]]

    mod_full = np.concatenate([gh_full, sim_full], axis=0)  # (372, 232939)
    mod_ld = np.ascontiguousarray(mod_full[:, t2_ld])       # (372, 134042)
    n_gh = gh_full.shape[0]
    n_eur = sim_full.shape[0]

    m_chr_u = t1_chr[t2_idx]
    m_bp_u = t1_bp[t2_idx]
    m_cm_u = t1_cm[t2_idx]
    m_tv_u = t1_tv[t2_idx]
    m_af_eur_u = t1_af_eur[t2_idx]

    m_chr = m_chr_u[t2_ld]
    m_bp = m_bp_u[t2_ld]
    m_cm = m_cm_u[t2_ld]
    m_tv = m_tv_u[t2_ld]
    m_af_eur = m_af_eur_u[t2_ld]
    m_af_aj = t2_af_aj[t2_ld]

    # Stream 681 historical Mediterranean burials + 565 modern EAS refs
    n_ind_total, eas_indices, med_recs = select_med_and_eas(anno_path, ind_path)
    med_ridxs = [r["ridx"] for r in med_recs]
    t1_af_eas, med_geno_2m = stream_tgeno_med(geno_path, n_ind_total, n_snp_2m, t1_ix, eas_indices, med_ridxs)
    m_af_eas_u = t1_af_eas[t2_idx]
    m_af_eas = m_af_eas_u[t2_ld]

    med_geno_u = med_geno_2m[:, t2_idx]
    med_geno_ld = np.ascontiguousarray(med_geno_u[:, t2_ld])

    # Load 50 unique medieval Jewish positive benchmark burials (Erfurt + Norwich + Tàrrega)
    bench_recs = []
    bench_geno_u_list = []
    seen_b = set()
    with np.load(en_path, allow_pickle=True) as en:
        en_ids = [str(x) for x in en["genetic_id"]]
        en_site = [str(x) for x in en["site"]]
        en_grp = [str(x) for x in en["group"]]
        en_g = en["aut_geno"].astype(np.uint8)
        en_called = (en_g != 3).sum(axis=1)
        for i in np.argsort(-en_called):
            base = en_ids[i].split(".")[0]
            if base in seen_b:
                continue
            seen_b.add(base)
            bench_recs.append(dict(
                genetic_id=en_ids[i], site=en_site[i], group_id=en_grp[i], n_called=int(en_called[i]),
            ))
            bench_geno_u_list.append(en_g[i, t2_idx])
    with np.load(roq_path, allow_pickle=True) as rq:
        rq_ids = [str(x) for x in rq["individuals"]]
        rq_g = rq["merged_geno"].astype(np.uint8)
        for i, rid in enumerate(rq_ids):
            bench_recs.append(dict(
                genetic_id=rid, site="Tarrega", group_id="Spain_Tarrega_1348_Jewish", n_called=int((rq_g[i] != 3).sum()),
            ))
            bench_geno_u_list.append(rq_g[i, t2_idx])
    bench_geno_u = np.stack(bench_geno_u_list, axis=0)
    bench_geno_ld = np.ascontiguousarray(bench_geno_u[:, t2_ld])

    # Write Mediterranean roster
    with (OUT / "mediterranean_roster.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["region", "country", "genetic_id", "master_id", "group_id", "locality", "year_ce", "snps_1240k", "mt", "y_hap"],
            delimiter="\t",
        )
        w.writeheader()
        for r in med_recs:
            w.writerow({k: r[k] for k in w.fieldnames})

    # Run blind HMM sweep across all 681 historical Med + 50 medieval Jewish benchmarks x 372 modern
    tasks = []
    for pos, r in enumerate(med_recs):
        tasks.append((pos, r["genetic_id"], "Mediterranean", med_geno_ld[pos]))
    for pos, r in enumerate(bench_recs):
        tasks.append((pos, r["genetic_id"], "Medieval_Jewish_Bench", bench_geno_ld[pos]))

    print(f"Running Pillar 1 blind sweep: {len(tasks)} ancient x {mod_ld.shape[0]} modern = {len(tasks)*mod_ld.shape[0]:,} pairs on {args.workers} workers...")
    t_s = time.time()
    med_hits_by_pos: dict[int, list[tuple]] = collections.defaultdict(list)
    bench_hits_by_pos: dict[int, list[tuple]] = collections.defaultdict(list)
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        initializer=_init_p1_worker,
        initargs=(m_chr, m_bp, m_cm, m_af_eur, mod_ld, n_gh, args.hmm_dir),
    ) as ex:
        for hits in ex.map(_scan_one_ancient, tasks, chunksize=4):
            for h in hits:
                if h[2] == "Mediterranean":
                    med_hits_by_pos[h[0]].append(h)
                else:
                    bench_hits_by_pos[h[0]].append(h)
    n_med_raw = sum(len(v) for v in med_hits_by_pos.values())
    n_bench_raw = sum(len(v) for v in bench_hits_by_pos.values())
    print(f"Pillar 1 HMM sweep finished in {time.time()-t_s:.1f}s: {n_med_raw:,} Med hits, {n_bench_raw:,} Medieval Jewish benchmark hits")

    # Regional summary across the 681 Mediterranean burials
    reg_stats = collections.defaultdict(lambda: dict(n_burials=0, gh_ge20=0, eur_ge20=0, gh_ge25=0, eur_ge25=0, multi_loci_ge3=0))
    grid_aj = ibd_hmm.PrecompGrid2State(m_chr, m_bp, m_cm, m_af_aj)
    grid_eas = ibd_hmm.PrecompGrid2State(m_chr, m_bp, m_cm, m_af_eas)

    loci_rows = []
    carrier_rows = []
    for pos, r in enumerate(med_recs):
        reg = r["region"]
        reg_stats[reg]["n_burials"] += 1
        hits = med_hits_by_pos.get(pos, [])
        for h in hits:
            if h[11] >= 20.0:
                if h[4] == 1: reg_stats[reg]["gh_ge20"] += 1
                else: reg_stats[reg]["eur_ge20"] += 1
            if h[11] >= 25.0:
                if h[4] == 1: reg_stats[reg]["gh_ge25"] += 1
                else: reg_stats[reg]["eur_ge25"] += 1

        clusters = cluster_intervals(hits, llr_thresh=20.0)
        for cl in clusters:
            n_gh_c = len(cl["gh_carriers"])
            n_eur_c = len(cl["eur_carriers"])
            if n_gh_c < 3:
                continue
            reg_stats[reg]["multi_loci_ge3"] += 1
            c = cl["chrom"]
            b0, b1 = cl["bp_start"], cl["bp_end"]
            # Full 4-gate verification on every multi-carrier Mediterranean locus
            in_ld = (m_chr == c) & (m_bp >= b0) & (m_bp <= b1)
            in_u = (m_chr_u == c) & (m_bp_u >= b0) & (m_bp_u <= b1)
            anc_u = med_geno_u[pos, in_u]
            anc_ld_full = med_geno_ld[pos]

            aj_llrs, eas_llrs, eas_win_llrs, tv_llrs, anc_ibs0_rates = [], [], [], [], []
            gh_c_indices = []
            for h in cl["gh_carriers"]:
                mi = h[3]
                gh_c_indices.append(mi)
                g_ld = mod_ld[mi]
                # Gate 1: af_AJ & af_EAS re-scoring + EAS local-ancestry window score
                s_aj, _ = grid_aj.scan_2state(g_ld, anc_ld_full, min_cm=4.5, min_llr_report=10.0)
                ov_aj = max((s["llr_ibd"] for s in s_aj if s["chrom"] == c and min(s["bp_end"], b1) > max(s["bp_start"], b0)), default=0.0)
                s_eas, _ = grid_eas.scan_2state(g_ld, anc_ld_full, min_cm=4.5, min_llr_report=10.0)
                ov_eas = max((s["llr_ibd"] for s in s_eas if s["chrom"] == c and min(s["bp_end"], b1) > max(s["bp_start"], b0)), default=0.0)
                ew_llr = compute_eas_window_llr_interval(g_ld[in_ld], m_af_eur[in_ld], m_af_eas[in_ld])
                # Gate 2: Transversion LLR
                tv_llr, n_tv = compute_tv_llr_2state(g_ld[in_ld], anc_ld_full[in_ld], m_af_eur[in_ld], m_tv[in_ld])
                # Gate 3: Unpruned raw IBS0 vs ancient burial
                g_u = mod_full[mi, in_u]
                hom_both = ((g_u == 0) | (g_u == 2)) & ((anc_u == 0) | (anc_u == 2))
                n_hom = int(hom_both.sum())
                n_ibs0 = int(((g_u == 0) & (anc_u == 2)).sum() + ((g_u == 2) & (anc_u == 0)).sum())
                ibs0_r = n_ibs0 / max(1, n_hom)

                aj_llrs.append(ov_aj); eas_llrs.append(ov_eas); eas_win_llrs.append(ew_llr)
                tv_llrs.append(tv_llr); anc_ibs0_rates.append(ibs0_r)

                carrier_rows.append(dict(
                    anc_id=r["genetic_id"], country=r["country"], group_id=r["group_id"], year_ce=r["year_ce"],
                    chrom=c, bp_start=b0, bp_end=b1, carrier_id=f"GH_{mi:03d}",
                    seg_cm=h[10], llr_eur=h[11], llr_aj=round(ov_aj, 2), llr_eas=round(ov_eas, 2),
                    eas_win_llr=round(ew_llr, 2), tv_llr=round(tv_llr, 2), n_tv=n_tv,
                    raw_ibs0_n=n_ibs0, raw_hom_n=n_hom, raw_ibs0_rate=f"{ibs0_r:.5f}",
                ))

            # Pairwise carrier-vs-carrier unpruned IBS0 rate (tests single shared chromosome copy!)
            pair_ibs0_rates = []
            for i1 in range(len(gh_c_indices)):
                g1_u = mod_full[gh_c_indices[i1], in_u]
                for i2 in range(i1 + 1, len(gh_c_indices)):
                    g2_u = mod_full[gh_c_indices[i2], in_u]
                    n_ov = int(((g1_u < 3) & (g2_u < 3)).sum())
                    n_opp = int((((g1_u == 0) & (g2_u == 2)) | ((g1_u == 2) & (g2_u == 0))).sum())
                    pair_ibs0_rates.append(n_opp / max(1, n_ov))
            med_pair_ibs0 = float(np.median(pair_ibs0_rates)) if pair_ibs0_rates else 0.0

            # Gate 4: One-sided Fisher exact test GH_272 vs 1000G CEU/TSI
            _, fisher_p = fisher_exact([[n_gh_c, n_gh - n_gh_c], [n_eur_c, n_eur - n_eur_c]], alternative="greater")
            # AF-inflation guard flag (from Track 2!)
            med_eas_win = float(np.median(eas_win_llrs))
            med_eas_llr = float(np.median(eas_llrs))
            af_flag = "EAS_AF_INFLATED" if (med_eas_win >= 10.0 and med_eas_llr < 14.0) else "PASS"
            med_tv = float(np.median(tv_llrs))
            med_aj = float(np.median(aj_llrs))
            med_ibs0 = float(np.median(anc_ibs0_rates))
            n_aj_pass = sum(1 for x in aj_llrs if x >= 15.0)
            # Pseudo-haploid ancient vs diploid modern IBD1 has ~0.12-0.16 hom-discordance (half of ~0.26 background);
            # single-copy diploid carrier-vs-carrier compatibility requires med_pair_ibs0 <= 0.008.
            passed_all = (af_flag == "PASS" and med_tv >= 3.0 and med_ibs0 <= 0.17 and med_pair_ibs0 <= 0.008 and n_aj_pass >= 3 and fisher_p < 0.05)

            loci_rows.append(dict(
                anc_id=r["genetic_id"], master_id=r["master_id"], region=reg, country=r["country"],
                group_id=r["group_id"], locality=r["locality"], year_ce=r["year_ce"], mt=r["mt"],
                chrom=c, bp_start=b0, bp_end=b1,
                mean_cm=f"{np.mean([h[10] for h in cl['gh_carriers']]):.2f}",
                gh_carriers_ge20=n_gh_c, eur_carriers_ge20=n_eur_c,
                fisher_p=f"{fisher_p:.6g}",
                max_llr_eur=f"{max(h[11] for h in cl['gh_carriers']):.2f}",
                med_llr_aj=f"{med_aj:.2f}", gh_aj_ge15=n_aj_pass,
                med_llr_eas=f"{med_eas_llr:.2f}", med_eas_win_llr=f"{med_eas_win:.2f}",
                af_guard=af_flag,
                med_tv_llr=f"{med_tv:.2f}", med_anc_ibs0=f"{med_ibs0:.5f}", med_pair_ibs0=f"{med_pair_ibs0:.5f}",
                status="VERIFIED_ENRICHED" if passed_all else ("AF_INFLATED" if af_flag != "PASS" else "SUBTHRESHOLD"),
            ))

    loci_rows.sort(key=lambda x: (0 if x["status"] == "VERIFIED_ENRICHED" else 1, -x["gh_carriers_ge20"], float(x["fisher_p"]), -float(x["max_llr_eur"])))
    with (OUT / "pillar1_med_loci.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(loci_rows[0].keys()) if loci_rows else ["anc_id"], delimiter="\t")
        w.writeheader()
        w.writerows(loci_rows)

    # Save verified/top carrier rows (for top 30 loci)
    top_loci_keys = {(x["anc_id"], x["chrom"], x["bp_start"]) for x in loci_rows[:30]}
    keep_carriers = [c for c in carrier_rows if (c["anc_id"], c["chrom"], c["bp_start"]) in top_loci_keys]
    with (OUT / "pillar1_med_carriers.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(keep_carriers[0].keys()) if keep_carriers else ["anc_id"], delimiter="\t")
        w.writeheader()
        w.writerows(keep_carriers)

    # Regional summary table with aggregate GH_272 vs 1000G CEU/TSI Fisher enrichment test
    reg_rows = []
    for reg in ("Italy", "Iberia", "North_Africa", "Levant_Egypt", "Anatolia_Aegean"):
        s = reg_stats[reg]
        n_ver = sum(1 for x in loci_rows if x["region"] == reg and x["status"] == "VERIFIED_ENRICHED")
        n_inf = sum(1 for x in loci_rows if x["region"] == reg and x["status"] == "AF_INFLATED")
        gp = s["n_burials"] * n_gh
        ep = s["n_burials"] * n_eur
        _, agg_p = fisher_exact([[s["gh_ge20"], gp - s["gh_ge20"]], [s["eur_ge20"], ep - s["eur_ge20"]]], alternative="greater")
        reg_rows.append(dict(
            region=reg, n_burials=s["n_burials"],
            gh_pairs=gp, eur_pairs=ep,
            gh_hits_ge20=s["gh_ge20"], gh_rate_per_1k=f"{1000.0*s['gh_ge20']/max(1,gp):.3f}",
            eur_hits_ge20=s["eur_ge20"], eur_rate_per_1k=f"{1000.0*s['eur_ge20']/max(1,ep):.3f}",
            agg_fisher_p=f"{agg_p:.6g}",
            multi_loci_ge3_raw=s["multi_loci_ge3"], loci_af_inflated=n_inf, loci_verified_enriched=n_ver,
        ))
    with (OUT / "pillar1_region_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(reg_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(reg_rows)

    # Positive benchmark summary for the 50 medieval Jewish burials
    bench_rows = []
    for pos, r in enumerate(bench_recs):
        hits = bench_hits_by_pos.get(pos, [])
        gh_h = [h for h in hits if h[4] == 1 and h[11] >= 20.0]
        eur_h = [h for h in hits if h[4] == 0 and h[11] >= 20.0]
        gh_unique_mod = len({h[3] for h in gh_h})
        eur_unique_mod = len({h[3] for h in eur_h})
        cls = cluster_intervals(hits, llr_thresh=20.0)
        n_multi = sum(1 for cl in cls if len(cl["gh_carriers"]) >= 3)
        bench_rows.append(dict(
            burial_id=r["genetic_id"], site=r["site"], group_id=r["group_id"], n_called_2m=r["n_called"],
            gh_segs_ge20=len(gh_h), gh_unique_carriers=gh_unique_mod,
            eur_segs_ge20=len(eur_h), eur_unique_carriers=eur_unique_mod,
            multi_carrier_loci_ge3=n_multi,
            max_llr_gh=f"{max((h[11] for h in gh_h), default=0.0):.2f}",
        ))
    bench_rows.sort(key=lambda x: -x["gh_unique_carriers"])
    with (OUT / "pillar1_medieval_benchmark.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bench_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(bench_rows)

    # Save top blind Mediterranean burial IDs for Pillar 3 diaspora bridge scanning
    top_med_ids = []
    for x in loci_rows:
        if x["status"] == "VERIFIED_ENRICHED" and x["anc_id"] not in top_med_ids:
            top_med_ids.append(x["anc_id"])
    for x in loci_rows:
        if len(top_med_ids) >= 15:
            break
        if x["status"] != "AF_INFLATED" and x["anc_id"] not in top_med_ids:
            top_med_ids.append(x["anc_id"])
    with (OUT / "pillar1_top_anchors.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["anc_id"])
        for aid in top_med_ids:
            w.writerow([aid])

    n_ver_tot = sum(1 for x in loci_rows if x["status"] == "VERIFIED_ENRICHED")
    print(f"Pillar 1 complete in {time.time()-t_start:.1f}s: {len(loci_rows)} multi-carrier Med loci ({n_ver_tot} VERIFIED_ENRICHED).")


if __name__ == "__main__":
    main()
