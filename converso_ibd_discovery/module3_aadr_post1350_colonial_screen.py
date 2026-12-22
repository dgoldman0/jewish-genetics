#!/usr/bin/env python3
"""
Crypto-Jewish / Converso IBD Discovery — Module 3 (runs on geekom):
Post-1300 CE Early Modern & Colonial AADR v66.p1 2M archaeological burial screen.
Streams the public AADR v66.p1 2M TGENO archive (~20 s) to extract:
  - Early Modern Portugal (KingdomOfPortugal 1300-1750 CE, Islamic, NapoleonicWar)
  - Late Medieval / Early Modern Spain (NazariPeriod/Morisco, Canary Islands, LateMiddleAges)
  - Late Medieval / Early Modern Italy (Lazio_Medieval_EarlyModern incl. -oIberian, Sardinia)
  - Ottoman-era Turkey & Serbia (1388-1573 CE)
  - Colonial Americas (Mexico_Colonial/EarlyColonial, Peru_Colonial, Argentina-oEurope,
    SaintMartin_Colonial, USA_Maryland_Historic_AfricanAmerican-oHighEuropean/_African_European)
  - Early Modern Belgium (1425-1700 CE, Antwerp/Flanders corridor)
  - Early Modern England control (Cambridgeshire Medieval/EarlyModern)
  - Reference anchors: 11 Tarrega (PRJEB107193), 33 Erfurt, 6 Yoruba.DG, and modern Basque/Spanish.DG.

For every target burial (>=50,000 1240k SNPs), computes:
  1. 5 Mb block-jackknife f4 statistics (all SNPs + transversions):
       - f4(Yoruba, Burial; Spain_Basque_Ref, Tarrega_Iberian)
       - f4(Yoruba, Burial; Spain_Basque_Ref, Erfurt_ME)
       - f4(Yoruba, Burial; England_EarlyModern, Tarrega_Iberian)
  2. Raw imputation-free AADR 2M pairwise kinship & sliding 10 cM window IBD screen
     against all 31 imputed-tier medieval Jewish burials (7 Tarrega + 24 Erfurt),
     reporting genome-wide mismatch ratio/Z and any raw >=10 cM candidate tract
     passing both all-SNP and transversion drops.

Outputs (~/jewish-genetics/converso_ibd_discovery/work/module3/):
  - module3_aadr_post1350_f4_and_ibd.tsv
  - module3_aadr_post1350_group_summary.tsv
  - module3_aadr_post1350_raw_tracts.tsv
"""
from __future__ import annotations

import csv
import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
WORK = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work" / "module3"
WORK.mkdir(parents=True, exist_ok=True)

AADR_2M_ZST = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "2M.geno.zst"
AADR_2M_IND = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
AADR_ANNO = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "v66.p1_1240K.aadr.PUB.anno"
SNP_GRID_NPZ = HOME / "dna-phase8" / "tarrega_1348_ibd_v1" / "work" / "tier1_full.npz"
ROQ_NPZ = HOME / "dna-phase8" / "tarrega_1348_ibd_v1" / "work" / "roquetes_11_called.npz"

TAR_IBE = {"ROQ2", "ROQ3", "ROQ13"}
TAR_WEST = {"ROQ1", "ROQ4", "ROQ5", "ROQ7"}
ERF_EU = {
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.AG",
    "I14847.AG", "I14897.AG.TW", "I14904.AG", "I13870.AG",
}


def to_float(s: str):
    try:
        return float(s)
    except Exception:
        return None


def classify_target(pol: str, grp: str, yr: float) -> str | None:
    gl = grp.lower()
    if "jew" in gl:
        return None
    if pol == "Portugal" and yr >= 1300:
        return "Portugal_EarlyModern" if "kingdom" in gl or "napoleon" in gl else "Portugal_LateIslamic"
    if pol == "Spain" and yr >= 1300:
        return "Spain_Nazari_LateMed"
    if pol == "Italy" and yr >= 1340:
        return "Italy_Lazio_Sardinia_EM"
    if pol in ("Turkey", "Serbia") and yr >= 1380 and "ottoman" in gl:
        return "Ottoman_Turkey_Serbia"
    if pol == "Belgium" and yr >= 1400 and "earlymodern" in gl:
        return "Belgium_EarlyModern"
    if pol == "United Kingdom" and grp == "England_Cambridgeshire_Medieval_EarlyModern" and yr >= 1500:
        return "England_EarlyModern_Ctrl"
    if pol in ("Mexico", "Peru", "Argentina", "Brazil", "Colombia", "Cuba", "Dominican Republic", "Sint Maarten", "Panama", "Chile"):
        if any(k in gl for k in ("colonial", "oeurope", "historic")):
            return "Colonial_Americas"
    if pol == "USA" and ("ohigheuropean" in gl or "african_european" in gl):
        return "Colonial_USA_Admixed"
    return None


def compute_f4_jackknife(p_out: np.ndarray, p_test: np.ndarray, p_a: np.ndarray, p_b: np.ndarray, block_ids: np.ndarray, mask: np.ndarray):
    valid = mask & np.isfinite(p_out) & np.isfinite(p_test) & np.isfinite(p_a) & np.isfinite(p_b)
    if valid.sum() < 5000:
        return np.nan, np.nan, 0
    f_vals = (p_out[valid] - p_test[valid]) * (p_a[valid] - p_b[valid])
    b_ids = block_ids[valid]
    n_tot = len(f_vals)
    s_tot = float(f_vals.sum())
    mean_tot = s_tot / n_tot
    uniq_b, inv = np.unique(b_ids, return_inverse=True)
    if len(uniq_b) < 20:
        return mean_tot, np.nan, n_tot
    b_sums = np.bincount(inv, weights=f_vals)
    b_cnts = np.bincount(inv)
    # Delete-one-block jackknife (weighted)
    n_b = len(uniq_b)
    theta_i = (s_tot - b_sums) / np.maximum(1, n_tot - b_cnts)
    # Standard weighted jackknife variance (Busing et al. 1999 / ADMIXTOOLS)
    h_j = n_tot / np.maximum(1.0, b_cnts)
    theta_J = n_b * mean_tot - np.sum((1.0 - b_cnts / n_tot) * theta_i)
    pseudo = h_j * mean_tot - (h_j - 1.0) * theta_i
    var_j = np.mean(((pseudo - theta_J) ** 2) / np.maximum(1.0, h_j - 1.0))
    se = float(np.sqrt(max(1e-18, var_j)))
    return mean_tot, mean_tot / se, n_tot


def main() -> None:
    t0 = time.time()
    print("=== Module 3: Post-1300 CE Early Modern & Colonial AADR 2M Screen ===", flush=True)

    with np.load(str(SNP_GRID_NPZ), allow_pickle=True) as z:
        grid_ix = z["ix"].astype(np.int64)
        grid_chr = z["chrom"].astype(np.int8)
        grid_bp = z["bp37"].astype(np.int32)
        grid_cm = z["cm"].astype(np.float32)
        grid_tv = z["is_tv"].astype(bool)
    n_grid = len(grid_ix)
    block_ids = grid_chr.astype(np.int32) * 1000 + (grid_bp // 5_000_000)

    # Read AADR 2M .ind
    gid_to_ridx = {}
    n_ind_total = 0
    with AADR_2M_IND.open("r", encoding="utf-8", errors="replace") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                gid_to_ridx[p[0]] = idx
                n_ind_total += 1

    # Parse AADR anno
    targets_by_mid = {}
    erfurt_by_mid = {}
    outgroups = []
    basque_refs = []
    spanish_refs = []

    with AADR_ANNO.open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        def find_c(sub):
            for i, c in enumerate(hdr):
                if sub.lower() in c.lower():
                    return i
            raise KeyError(sub)
        c_gid = 0
        c_mid = 1
        c_date = find_c("Date mean in BP")
        c_grp = find_c("Group ID")
        c_loc = find_c("Locality")
        c_pol = find_c("Political Entity")
        c_snps = find_c("1240k snpset")
        c_y = find_c("Y haplogroup in terminal")
        c_mt = find_c("mtDNA haplogroup if")
        c_ass = hdr.index("ASSESSMENT")

        for row in rdr:
            if len(row) <= max(c_gid, c_ass, c_snps):
                continue
            gid = row[c_gid].strip()
            ridx = gid_to_ridx.get(gid)
            if ridx is None:
                continue
            mid = row[c_mid].strip()
            grp = row[c_grp].strip()
            pol = row[c_pol].strip()
            loc = row[c_loc].strip()
            ass = row[c_ass].strip()
            snps = int(to_float(row[c_snps]) or 0)
            d_bp = to_float(row[c_date])
            yr = 1950.0 - d_bp if d_bp is not None else None

            rec = {
                "ridx": ridx, "genetic_id": gid, "master_id": mid, "group_id": grp,
                "country": pol, "locality": loc, "year_ce": round(yr, 1) if yr is not None else np.nan,
                "snps_1240k": snps, "y_haplo": row[c_y].strip(), "mt_haplo": row[c_mt].strip(),
                "assessment": ass,
            }

            if (d_bp == 0 or d_bp is None) and grp in ("YRI", "Yoruba.DG") and gid.endswith(".DG") and snps >= 1_000_000 and len(outgroups) < 6:
                rec["role"] = "OUTGROUP_YRI"
                outgroups.append(rec)
                continue
            if (d_bp == 0 or d_bp is None) and ("Basque" in grp) and gid.endswith(".DG") and snps >= 900_000 and len(basque_refs) < 10:
                rec["role"] = "REF_BASQUE"
                basque_refs.append(rec)
                continue
            if (d_bp == 0 or d_bp is None) and grp in ("Spanish.DG", "Spanish_North.DG", "IBS", "IBS.DG") and gid.endswith(".DG") and snps >= 900_000 and len(spanish_refs) < 10:
                rec["role"] = "REF_SPANISH"
                spanish_refs.append(rec)
                continue
            if "Erfurt" in loc or "Germany_Medieval_Jewish" in grp:
                erfurt_by_mid.setdefault(mid, []).append(rec)
                continue

            if d_bp is None or d_bp <= 0 or snps < 50_000:
                continue
            if not ass.upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                continue
            cat = classify_target(pol, grp, yr)
            if cat is not None:
                rec["role"] = cat
                targets_by_mid.setdefault(mid, []).append(rec)

    selected = []
    # Erfurt primaries (24 unique imputed-tier + all 33)
    for mid, recs in sorted(erfurt_by_mid.items()):
        recs.sort(key=lambda x: -x["snps_1240k"])
        r0 = recs[0]
        r0["role"] = "REF_ERFURT_EU" if r0["genetic_id"] in ERF_EU else "REF_ERFURT_ME"
        selected.append(r0)
    # Targets (deduplicated by master_id, highest SNPs)
    for mid, recs in sorted(targets_by_mid.items()):
        recs.sort(key=lambda x: -x["snps_1240k"])
        selected.append(recs[0])
    selected.extend(outgroups)
    selected.extend(basque_refs)
    selected.extend(spanish_refs)
    # Deduplicate by ridx just in case
    uniq_sel = {r["ridx"]: r for r in selected}
    selected = sorted(uniq_sel.values(), key=lambda x: x["ridx"])

    role_counts = pd.Series([r["role"] for r in selected]).value_counts().to_dict()
    print(f"Selected {len(selected)} AADR rows: {role_counts}", flush=True)

    # Stream 2M.geno.zst
    proc = subprocess.Popen(
        ["zstdcat", str(AADR_2M_ZST)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22,
    )
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    n_ind_hdr, n_snp_hdr = int(hdr[1]), int(hdr[2])
    rlen_2m = (n_snp_hdr + 3) // 4
    sel_map = {r["ridx"]: pos for pos, r in enumerate(selected)}
    G = np.full((len(selected), n_grid), 3, dtype=np.uint8)
    unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen_2m)
        if len(buf) != rlen_2m:
            raise RuntimeError(f"Short read at row {i}")
        pos = sel_map.get(i)
        if pos is not None:
            b = np.frombuffer(buf, dtype=np.uint8)
            unpack_buf[0::4] = (b >> 6) & 3
            unpack_buf[1::4] = (b >> 4) & 3
            unpack_buf[2::4] = (b >> 2) & 3
            unpack_buf[3::4] = b & 3
            G[pos] = unpack_buf[grid_ix]
    proc.stdout.close()
    proc.wait()
    print(f"Streamed {len(selected)} rows from 2M.geno.zst in {time.time()-t0:.1f}s", flush=True)

    # Load Tarrega 11 public genomes
    with np.load(str(ROQ_NPZ), allow_pickle=True) as rz:
        roq_ids = [str(x) for x in rz["individuals"]]
        roq_g = rz["merged_geno"].astype(np.uint8)

    # Compute reference allele frequencies (0..1, NaN where all missing)
    def group_af(mat: np.ndarray) -> np.ndarray:
        val = mat < 3
        cnt = val.sum(axis=0)
        s = np.where(val, mat / 2.0, 0.0).sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            af = np.where(cnt > 0, s / cnt, np.nan)
        return af.astype(np.float32)

    yri_idx = [i for i, r in enumerate(selected) if r["role"] == "OUTGROUP_YRI"]
    basq_idx = [i for i, r in enumerate(selected) if r["role"] in ("REF_BASQUE", "REF_SPANISH")]
    eng_idx = [i for i, r in enumerate(selected) if r["role"] == "England_EarlyModern_Ctrl"]
    erf_me_idx = [i for i, r in enumerate(selected) if r["role"] == "REF_ERFURT_ME"]
    erf_all_idx = [i for i, r in enumerate(selected) if r["role"].startswith("REF_ERFURT")]
    tar_ibe_idx = [i for i, rid in enumerate(roq_ids) if rid in TAR_IBE]
    tar_west_idx = [i for i, rid in enumerate(roq_ids) if rid in TAR_WEST]
    tar_7_idx = tar_ibe_idx + tar_west_idx

    p_yri = group_af(G[yri_idx])
    p_ibref = group_af(G[basq_idx]) if len(basq_idx) >= 2 else group_af(G[eng_idx])
    p_eng = group_af(G[eng_idx])
    p_erf_me = group_af(G[erf_me_idx])
    p_tar_ibe = group_af(roq_g[tar_ibe_idx])
    p_tar_all = group_af(roq_g[tar_7_idx])

    # Sanity check polarity between roq_g and Erfurt (p0 check)
    g_r7 = roq_g[roq_ids.index("ROQ7")]
    i52_idx = [i for i, r in enumerate(selected) if r["genetic_id"] == "I14852.AG.TW"][0]
    ov = (g_r7 < 3) & (G[i52_idx] < 3)
    p0_check = float(np.mean(g_r7[ov] != G[i52_idx, ov]))
    print(f"Sanity check ROQ7 x I14852.AG.TW: overlap={int(ov.sum()):,}, p0={p0_check:.5f} | n_ibref={len(basq_idx)}", flush=True)
    assert 0.12 < p0_check < 0.19, f"Polarity mismatch! p0={p0_check}"

    # Build 10 cM sliding window boundaries per chromosome (stride 5 cM) for raw IBD tract scan
    win_slices = []
    for ch in range(1, 23):
        c_idx = np.flatnonzero(grid_chr == ch)
        c_cm = grid_cm[c_idx]
        start_c = float(c_cm[0])
        end_c = float(c_cm[-1])
        cur = start_c
        while cur + 10.0 <= end_c:
            lo = int(np.searchsorted(c_cm, cur, side="left"))
            hi = int(np.searchsorted(c_cm, cur + 10.0, side="right"))
            if hi - lo >= 1500:
                win_slices.append((ch, int(c_idx[lo]), int(c_idx[hi]), float(grid_bp[c_idx[lo]]), float(grid_bp[c_idx[hi - 1]]), cur, cur + 10.0))
            cur += 5.0

    # Combine 7 Tarrega + 24 highest-SNP Erfurt focal medieval refs for raw IBD scan
    erf_24_idx = sorted(erf_all_idx, key=lambda i: -selected[i]["snps_1240k"])[:24]
    med_names = [roq_ids[i] for i in tar_7_idx] + [selected[i]["genetic_id"] for i in erf_24_idx]
    med_sites = ["Tarrega"] * len(tar_7_idx) + ["Erfurt"] * len(erf_24_idx)
    med_G = np.vstack([roq_g[tar_7_idx], G[erf_24_idx]])  # (31, n_grid)

    target_idxs = [i for i, r in enumerate(selected) if not r["role"].startswith(("REF_", "OUTGROUP_"))]
    all_mask = np.ones(n_grid, dtype=bool)
    rows = []
    tracts = []

    for ti in target_idxs:
        rec = selected[ti]
        gt = G[ti]
        p_t = np.where(gt < 3, gt / 2.0, np.nan).astype(np.float32)

        # f4 tests (all SNPs + transversions)
        f4_tar_all, z_tar_all, n_f4 = compute_f4_jackknife(p_yri, p_t, p_ibref, p_tar_ibe, block_ids, all_mask)
        f4_tar_tv, z_tar_tv, _ = compute_f4_jackknife(p_yri, p_t, p_ibref, p_tar_ibe, block_ids, grid_tv)
        f4_erf_all, z_erf_all, _ = compute_f4_jackknife(p_yri, p_t, p_ibref, p_erf_me, block_ids, all_mask)
        f4_erf_tv, z_erf_tv, _ = compute_f4_jackknife(p_yri, p_t, p_ibref, p_erf_me, block_ids, grid_tv)
        f4_eng_tv, z_eng_tv, _ = compute_f4_jackknife(p_yri, p_t, p_eng, p_tar_all, block_ids, grid_tv)

        # Genome-wide raw mismatch vs Tarrega (7) and Erfurt (24) + best 10 cM raw window scan
        best_win_z = 0.0
        best_win_info = ""
        n_win_hits = 0
        gw_tar_p0s, gw_erf_p0s = [], []

        for mi in range(len(med_names)):
            mg = med_G[mi]
            ov = (gt < 3) & (mg < 3)
            n_ov = int(ov.sum())
            if n_ov < 25_000:
                continue
            mism = (gt != mg) & ov
            p0 = float(mism.sum()) / n_ov
            if med_sites[mi] == "Tarrega":
                gw_tar_p0s.append(p0)
            else:
                gw_erf_p0s.append(p0)

            # Fast prefix-sum window scan on all SNPs and TVs
            cs_ov = np.empty(n_grid + 1, dtype=np.int32)
            cs_ov[0] = 0
            np.cumsum(ov, out=cs_ov[1:])
            cs_mm = np.empty(n_grid + 1, dtype=np.int32)
            cs_mm[0] = 0
            np.cumsum(mism, out=cs_mm[1:])

            ov_tv = ov & grid_tv
            n_ov_tv = int(ov_tv.sum())
            p0_tv = float((mism & grid_tv).sum()) / max(1, n_ov_tv)

            for ch, lo, hi, bp_lo, bp_hi, cm_lo, cm_hi in win_slices:
                nw = int(cs_ov[hi] - cs_ov[lo])
                if nw < 250:
                    continue
                mw = int(cs_mm[hi] - cs_mm[lo])
                pw = mw / nw
                rat = pw / p0
                if rat > 0.82:
                    continue
                se = np.sqrt(p0 * (1.0 - p0) / nw)
                zw = (p0 - pw) / se if se > 0 else 0.0
                if zw >= 3.5:
                    # Verify transversions inside this exact window!
                    w_ov_tv = ov_tv[lo:hi]
                    nw_tv = int(w_ov_tv.sum())
                    if nw_tv >= 45:
                        mw_tv = int((mism[lo:hi] & grid_tv[lo:hi]).sum())
                        pw_tv = mw_tv / nw_tv
                        rat_tv = pw_tv / p0_tv if p0_tv > 0 else 1.0
                        se_tv = np.sqrt(p0_tv * (1.0 - p0_tv) / nw_tv)
                        zw_tv = (p0_tv - pw_tv) / se_tv if se_tv > 0 else 0.0
                        if rat_tv <= 0.85 and zw_tv >= 2.0:
                            n_win_hits += 1
                            tracts.append({
                                "role": rec["role"], "genetic_id": rec["genetic_id"], "group_id": rec["group_id"],
                                "country": rec["country"], "year_ce": rec["year_ce"],
                                "med_id": med_names[mi], "med_site": med_sites[mi],
                                "chrom": ch, "start_bp": int(bp_lo), "end_bp": int(bp_hi),
                                "n_snps_all": nw, "ratio_all": round(rat, 4), "z_all": round(zw, 2),
                                "n_snps_tv": nw_tv, "ratio_tv": round(rat_tv, 4), "z_tv": round(zw_tv, 2),
                            })
                            if zw > best_win_z:
                                best_win_z = zw
                                best_win_info = f"{med_names[mi]}:chr{ch}:{bp_lo/1e6:.1f}-{bp_hi/1e6:.1f}Mb(r={rat:.3f},tv={rat_tv:.3f})"

        rows.append({
            "role": rec["role"], "genetic_id": rec["genetic_id"], "group_id": rec["group_id"],
            "country": rec["country"], "locality": rec["locality"], "year_ce": rec["year_ce"],
            "snps_1240k": rec["snps_1240k"], "y_haplo": rec["y_haplo"], "mt_haplo": rec["mt_haplo"],
            "f4_basq_tar_all": round(f4_tar_all, 6) if np.isfinite(f4_tar_all) else np.nan,
            "z_basq_tar_all": round(z_tar_all, 2) if np.isfinite(z_tar_all) else np.nan,
            "f4_basq_tar_tv": round(f4_tar_tv, 6) if np.isfinite(f4_tar_tv) else np.nan,
            "z_basq_tar_tv": round(z_tar_tv, 2) if np.isfinite(z_tar_tv) else np.nan,
            "f4_basq_erf_all": round(f4_erf_all, 6) if np.isfinite(f4_erf_all) else np.nan,
            "z_basq_erf_all": round(z_erf_all, 2) if np.isfinite(z_erf_all) else np.nan,
            "f4_basq_erf_tv": round(f4_erf_tv, 6) if np.isfinite(f4_erf_tv) else np.nan,
            "z_basq_erf_tv": round(z_erf_tv, 2) if np.isfinite(z_erf_tv) else np.nan,
            "z_eng_tar_tv": round(z_eng_tv, 2) if np.isfinite(z_eng_tv) else np.nan,
            "mean_p0_tar": round(float(np.mean(gw_tar_p0s)), 5) if gw_tar_p0s else np.nan,
            "mean_p0_erf": round(float(np.mean(gw_erf_p0s)), 5) if gw_erf_p0s else np.nan,
            "n_raw10cM_tv_wins": n_win_hits,
            "best_raw10cM_z": round(best_win_z, 2),
            "best_raw10cM_info": best_win_info,
        })

    res_df = pd.DataFrame(rows)
    tr_df = pd.DataFrame(tracts)
    res_df.to_csv(WORK / "module3_aadr_post1350_f4_and_ibd.tsv", sep="\t", index=False)
    tr_df.to_csv(WORK / "module3_aadr_post1350_raw_tracts.tsv", sep="\t", index=False)

    gsum = res_df.groupby("role").agg(
        n=("genetic_id", "count"),
        med_snps=("snps_1240k", "median"),
        mean_z_basq_tar_tv=("z_basq_tar_tv", "mean"),
        mean_z_basq_erf_tv=("z_basq_erf_tv", "mean"),
        max_z_basq_erf_tv=("z_basq_erf_tv", "max"),
        n_z_gt3=("z_basq_erf_tv", lambda s: int((s >= 3.0).sum())),
        n_raw_tract_carriers=("n_raw10cM_tv_wins", lambda s: int((s > 0).sum())),
        tot_raw_tracts=("n_raw10cM_tv_wins", "sum"),
    ).reset_index().sort_values("mean_z_basq_erf_tv", ascending=False)
    gsum.to_csv(WORK / "module3_aadr_post1350_group_summary.tsv", sep="\t", index=False)

    print(f"\n=== MODULE 3 DONE in {time.time()-t0:.1f}s ===")
    print(gsum.to_string(index=False))
    print("\n=== TOP 20 EARLY MODERN / COLONIAL BURIALS BY f4(YRI, Burial; IbRef, ErfME) TV Z ===")
    print(res_df.sort_values("z_basq_erf_tv", ascending=False)[
        ["role", "genetic_id", "group_id", "year_ce", "snps_1240k", "z_basq_tar_tv", "z_basq_erf_tv", "n_raw10cM_tv_wins", "best_raw10cM_info"]
    ].head(20).to_string(index=False))
    print(f"\n=== RAW 10 cM ALL+TV CANDIDATE TRACTS (n={len(tr_df)}) ===")
    if len(tr_df):
        print(tr_df.sort_values("z_all", ascending=False).head(25).to_string(index=False))


if __name__ == "__main__":
    main()
