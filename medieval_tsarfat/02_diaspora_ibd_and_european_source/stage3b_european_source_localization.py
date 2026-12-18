#!/usr/bin/env python3
"""
Medieval Tsarfat Study 2 — Stage 3b (Module 2C):
Technology-Matched Ancient European Admixture Source Localization (AADR v66.p1).

Runs on geekom (nice -n 15, <= 14 threads, OPENBLAS_NUM_THREADS=1) on the extracted
455-row AADR v66.p1 2M panel + 11 public Tàrrega PRJEB107193 genomes (1,145,078 autosomal
SNPs; 209,767 transversions).

Implements:
  - Gate 2C-1: Capture (.AG) vs. shotgun (.SG) technology-symmetry f4 audit on
               Belgium_Medieval_AG vs Belgium_HighMed_SG and England_Saxon_AG vs England_Saxon_SG.
  - Gate 2C-2: Exact 100.000% genotype identity verification against erfurt_norwich_50_aut.npz
               plus all-SNP and transversion-only replication across all tests.
  - Battery 1: Unconfounded cross-sphere difference f4(Sphere_1, Sphere_2; Euro_A, Euro_B)
               canceling the shared Levantine/Mediterranean Jewish base, plus Levantine-baseline
               audit showing why raw single-sphere f4(Mbuti, Jewish; Italy, NorthEuro) is confounded.
  - Battery 2: Official ADMIXTOOLS 8.0.2 competitive rotating qpAdm (via precomputed qpfstats)
               across (a) 10 capture-matched .AG European cohorts, (b) 6 shotgun-matched .SG
               European cohorts (including Late Antique France_GrandEst_LA_SG), and (c) 4-way
               two-wave European mixture models (Italian + Northern/Gallic/Rhineland/Catalan).
"""
from __future__ import annotations

import collections
import os
import re
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
EIG_DIR = WORK / "eig_mod2c"
FS_DIR = WORK / "fstats_mod2c"
RUN_DIR = WORK / "qpadm_mod2c"
for d in (WORK, OUT, EIG_DIR, FS_DIR, RUN_DIR):
    d.mkdir(parents=True, exist_ok=True)

SHARED = HOME / "jewish-genetics/shared_public"
AADR_CACHE = SHARED / "aadr_cache"
ROQ_NPZ = AADR_CACHE / "roquetes_11_called.npz"
EN_NPZ = AADR_CACHE / "erfurt_norwich_50_aut.npz"
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"
SNP_2M_FILE = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

ADMIX_BIN = HOME / "jewish-genetics/tools/mamba_bio/bin"
QPFSTATS = str(ADMIX_BIN / "qpfstats")
QPADM = str(ADMIX_BIN / "qpAdm")
ENV_ADMIX = os.environ.copy()
ENV_ADMIX["PATH"] = f"{ADMIX_BIN}:{ENV_ADMIX.get('PATH', '')}"

UNAMBIG = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}


def unpack_tgeno_rows(packed: np.ndarray, n_snp: int) -> np.ndarray:
    n_ind, rlen = packed.shape
    out = np.empty((n_ind, rlen * 4), dtype=np.uint8)
    out[:, 0::4] = (packed >> 6) & 3
    out[:, 1::4] = (packed >> 4) & 3
    out[:, 2::4] = (packed >> 2) & 3
    out[:, 3::4] = packed & 3
    return out[:, :n_snp]


def write_eigenstrat_ascii(geno_ind_major: np.ndarray, out_path: Path):
    n_ind, n_snp = geno_ind_major.shape
    lut = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    buf = np.empty((n_snp, n_ind + 1), dtype=np.uint8)
    buf[:, :n_ind] = lut[geno_ind_major.T]
    buf[:, n_ind] = 10
    with out_path.open("wb") as f:
        f.write(buf.tobytes())


def pop_af(geno_sub: np.ndarray) -> np.ndarray:
    """Compute pseudohaploid/diploid allele frequency for (n_ind, n_snp) in {0,1,2,3=miss}."""
    v = geno_sub < 3
    an = v.sum(axis=0).astype(np.float64) * 2.0
    ac = np.where(v, geno_sub.astype(np.float64), 0.0).sum(axis=0)
    return np.where(an > 0, ac / np.maximum(1.0, an), np.nan)


def block_jackknife_f4(
    pA: np.ndarray, pB: np.ndarray, pC: np.ndarray, pD: np.ndarray,
    block_id: np.ndarray,
    snp_mask: np.ndarray | None = None,
) -> tuple[float, float, float, int]:
    """
    Exact 5-cM block-jackknife f4(A, B; C, D) = mean((pA - pB)*(pC - pD))
    with Busing et al. (1999) weighted jackknife SE.
    """
    ok = (~np.isnan(pA)) & (~np.isnan(pB)) & (~np.isnan(pC)) & (~np.isnan(pD))
    if snp_mask is not None:
        ok = ok & snp_mask
    n_snps = int(ok.sum())
    if n_snps < 500:
        return np.nan, np.nan, np.nan, n_snps
    vals = (pA[ok] - pB[ok]) * (pC[ok] - pD[ok])
    blks = block_id[ok]
    uniq_b, inv = np.unique(blks, return_inverse=True)
    n_b = len(uniq_b)
    b_sum = np.bincount(inv, weights=vals, minlength=n_b)
    b_cnt = np.bincount(inv, minlength=n_b).astype(np.float64)
    tot_sum = float(b_sum.sum())
    tot_cnt = float(b_cnt.sum())
    est = tot_sum / tot_cnt
    # Leave-one-block-out means
    loo_cnt = tot_cnt - b_cnt
    loo_est = (tot_sum - b_sum) / loo_cnt
    # Weighted jackknife variance (Busing 1999)
    h = tot_cnt / b_cnt
    theta_j = h * est - (h - 1.0) * loo_est
    # Standard Patterson / Busing weighted jackknife SE
    theta_bar = float(np.sum((b_cnt / tot_cnt) * loo_est))
    var = float(np.sum((1.0 / (h - 1.0)) * (theta_j - est) ** 2) / n_b)
    se = float(np.sqrt(max(var, 1e-24)))
    z = est / se
    return est, se, z, n_snps


def precompute_fstats(job: tuple) -> tuple[str, str]:
    snp_mode, ind_name, pop_list = job
    pfx = "mod2c_all" if snp_mode == "all" else "mod2c_tv"
    tag = f"{ind_name}_{snp_mode}"
    out_fs = FS_DIR / f"{tag}.fstats"
    plist_f = FS_DIR / f"{tag}.pops"
    par_f = FS_DIR / f"{tag}.par"
    plist_f.write_text("\n".join(pop_list) + "\n")
    par_f.write_text(
        f"genotypename:  {EIG_DIR / (pfx + '.eigenstratgeno')}\n"
        f"snpname:       {EIG_DIR / (pfx + '.snp')}\n"
        f"indivname:     {EIG_DIR / (ind_name + '.ind')}\n"
        f"poplistname:   {plist_f}\n"
        f"fstatsoutname: {out_fs}\n"
        f"allsnps:       YES\n"
        f"inbreed:       NO\n"
    )
    res = subprocess.run([QPFSTATS, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX, check=False)
    if res.returncode != 0 or not out_fs.exists():
        raise RuntimeError(f"qpfstats failed for {tag}:\n{res.stdout[-800:]}\n{res.stderr[-800:]}")
    return snp_mode, tag


def run_qpadm_job(job: tuple) -> dict:
    job_id, grid_name, snp_mode, ind_name, model_name, target, sources, right_pops = job
    wdir = RUN_DIR / f"qpa_{job_id}"
    wdir.mkdir(parents=True, exist_ok=True)
    left_f = wdir / "left.txt"
    right_f = wdir / "right.txt"
    par_f = wdir / "par.txt"
    left_f.write_text("\n".join([target] + list(sources)) + "\n")
    right_f.write_text("\n".join(right_pops) + "\n")

    fs_path = FS_DIR / f"{ind_name}_{snp_mode}.fstats"
    par_f.write_text(
        f"fstatsname: {fs_path}\n"
        f"popleft:    {left_f}\n"
        f"popright:   {right_f}\n"
        f"details:    YES\n"
    )
    res = subprocess.run([QPADM, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX, check=False)
    txt = res.stdout + "\n" + res.stderr

    m_snps = re.search(r"numsnps used:\s*(\d+)", txt)
    n_snps = int(m_snps.group(1)) if m_snps else -1
    m_coef = re.search(r"best coefficients:\s+([^\n]+)", txt)
    m_se = re.search(r"std\. errors:\s+([^\n]+)", txt)
    coefs = [float(x) for x in m_coef.group(1).split()] if m_coef else []
    ses = [float(x) for x in m_se.group(1).split()] if m_se else []

    zero_pat = "0" * len(sources)
    m_fit = re.search(rf"^\s*{zero_pat}\s+0\s+(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)", txt, flags=re.M)
    dof = int(m_fit.group(1)) if m_fit else -1
    chisq = float(m_fit.group(2)) if m_fit else np.nan
    p_full = float(m_fit.group(3)) if m_fit else np.nan

    m_infeas = ("infeasible" in txt.split(zero_pat)[-1].splitlines()[0]) if m_fit else False
    feasible = bool(len(coefs) == len(sources) and all(c >= 0.0 for c in coefs) and (not m_infeas))
    near_feasible = bool(len(coefs) == len(sources) and all(c >= -0.05 for c in coefs))

    row = {
        "job_id": job_id, "grid": grid_name, "snp_mode": snp_mode, "model_name": model_name,
        "target": target, "sources": ",".join(sources), "n_sources": len(sources), "n_right": len(right_pops),
        "n_snps": n_snps, "dof": dof, "chisq": round(chisq, 3) if np.isfinite(chisq) else np.nan,
        "p_value": p_full, "feasible": feasible, "near_feasible": near_feasible,
        "weights": ",".join(f"{c:.4f}" for c in coefs),
        "ses": ",".join(f"{s:.4f}" for s in ses),
        "min_weight": round(min(coefs), 4) if coefs else np.nan,
    }
    for i, s in enumerate(sources):
        row[f"src{i+1}"] = s
        row[f"w{i+1}"] = round(coefs[i], 4) if i < len(coefs) else np.nan
        row[f"se{i+1}"] = round(ses[i], 4) if i < len(ses) else np.nan
    return row


def main() -> None:
    t0 = time.time()
    print("=== Study 2 Stage 3b (Module 2C): Technology-Matched European Source Localization ===", flush=True)

    # 1. Parse 2M .snp to match exact 1,145,078 unambiguous autosomal SNPs
    coord_cnt = collections.Counter()
    raw_snps = []
    with SNP_2M_FILE.open() as f:
        for orig_i, line in enumerate(f):
            p = line.split()
            if len(p) < 6 or not p[1].isdigit():
                continue
            ch = int(p[1])
            if not (1 <= ch <= 22):
                continue
            a1, a2 = p[4], p[5]
            if (a1, a2) not in UNAMBIG:
                continue
            bp = int(p[3])
            coord_cnt[(ch, bp)] += 1
            raw_snps.append((orig_i, p[0], ch, float(p[2]), bp, a1, a2))

    kept = [r for r in raw_snps if coord_cnt[(r[2], r[4])] == 1]
    keep_orig_idx = np.array([r[0] for r in kept], dtype=np.int64)
    ch_arr = np.array([r[2] for r in kept], dtype=np.int8)
    cm_arr = np.array([r[3] for r in kept], dtype=np.float64) * 100.0  # Morgans -> cM
    bp_arr = np.array([r[4] for r in kept], dtype=np.int32)
    is_tv = np.array([(r[5], r[6]) in TV_PAIRS for r in kept], dtype=bool)
    block_id = ch_arr.astype(np.int64) * 10000 + np.floor(cm_arr / 5.0).astype(np.int64)

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        assert len(kept) == len(t1["chrom"])
        assert np.array_equal(ch_arr, t1["chrom"]) and np.array_equal(bp_arr, t1["bp37"])
    print(f"Verified exact 1,145,078 autosomal SNPs ({int(is_tv.sum()):,} transversions).", flush=True)

    # 2. Load extracted 455 AADR rows + verify Gate 2C-2 against erfurt_norwich_50_aut.npz
    sel = np.load(str(WORK / "aadr_europe_selected_tgeno.npz"), allow_pickle=True)
    aadr_g = np.ascontiguousarray(unpack_tgeno_rows(sel["packed_mat"], int(sel["n_snp_2m"]))[:, keep_orig_idx])
    aadr_gids = [str(x) for x in sel["genetic_id"]]
    aadr_sex = [str(x) for x in sel["sex"]]
    aadr_grp = [str(x) for x in sel["study2_group"]]

    with np.load(str(EN_NPZ), allow_pickle=True) as en:
        en_ids = [str(x) for x in en["genetic_id"]]
        en_g = en["aut_geno"]
    for cid in ("I14852.AG.TW", "I13867.AG", "SB605.SG"):
        g_ext = aadr_g[aadr_gids.index(cid)]
        g_ref = en_g[en_ids.index(cid)]
        both = (g_ext < 3) & (g_ref < 3)
        exact = float(np.mean(g_ext[both] == g_ref[both]))
        print(f"  [Gate 2C-2] {cid:14s}: exact identity={exact:.6f} (n={int(both.sum()):,})", flush=True)
        assert exact == 1.0

    # Append 11 public Tàrrega PRJEB107193 individuals
    with np.load(str(ROQ_NPZ), allow_pickle=True) as roq:
        roq_ids = [str(x) for x in roq["individuals"]]
        roq_g = roq["merged_geno"].astype(np.uint8)
    roq_sex_map = {"ROQ4": "M", "ROQ2": "M", "ROQ3": "F", "ROQ13": "F", "ROQ5": "F", "ROQ7": "M", "ROQ1": "M"}

    all_g = np.vstack([aadr_g, roq_g])  # (466, 1145078)
    all_gids = aadr_gids + roq_ids
    all_sex = aadr_sex + [roq_sex_map.get(x, "U") for x in roq_ids]
    all_base_grp = aadr_grp + [f"Tarrega_indiv_{x}" for x in roq_ids]

    # Build population AF dictionary for fast exact block-jackknife f4!
    def idx_for(lbls: list[str]) -> list[int]:
        s = set(lbls)
        return [i for i, (gid, grp) in enumerate(zip(all_gids, all_base_grp)) if grp in s or gid in s]

    POP_DEFS = {}
    for g in sorted(set(aadr_grp)):
        POP_DEFS[g] = [i for i, x in enumerate(all_base_grp) if x == g]
    POP_DEFS["Tsarfat_4_ROQ"] = [all_gids.index(x) for x in ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]]
    POP_DEFS["Tsarfat_4_I14852"] = [all_gids.index(x) for x in ["ROQ1", "ROQ4", "ROQ5", "I14852.AG.TW"]]
    POP_DEFS["Tsarfat_5"] = [all_gids.index(x) for x in ["ROQ1", "ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"]]
    POP_DEFS["Sepharad_TarIbe"] = [all_gids.index(x) for x in ["ROQ2", "ROQ3", "ROQ13"]]

    af_map = {k: pop_af(all_g[idxs]) for k, idxs in POP_DEFS.items()}

    # ------------------------------------------------------------------
    # GATE 2C-1: Capture (.AG) vs. Shotgun (.SG) technology symmetry f4
    # ------------------------------------------------------------------
    print("\n=== GATE 2C-1: Capture (.AG) vs Shotgun (.SG) Technology-Symmetry f4 Audit ===", flush=True)
    tech_rows = []
    tech_pairs = [
        ("Belgium_Medieval_AG", "Belgium_HighMed_SG"),
        ("England_Saxon_AG", "England_Saxon_SG"),
    ]
    for tgt in ["Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Ashkenaz_ErfME", "Knaan_ErfEU", "Sepharad_TarIbe", "Norwich_1190", "Lebanon_Roman", "Israel_MLBA_AG"]:
        for p_ag, p_sg in tech_pairs:
            for sm, mask in [("all", None), ("tv", is_tv)]:
                if tgt == "Norwich_1190" and sm == "all":
                    continue
                est, se, z, ns = block_jackknife_f4(af_map["Mbuti"], af_map[tgt], af_map[p_ag], af_map[p_sg], block_id, mask)
                tech_rows.append({
                    "target": tgt, "pop_ag": p_ag, "pop_sg": p_sg, "snp_mode": sm,
                    "n_snps": ns, "f4": round(est, 6), "se": round(se, 6), "z": round(z, 3),
                })
    df_tech = pd.DataFrame(tech_rows)
    df_tech.to_csv(OUT / "europe_source_tech_symmetry_gate.tsv", sep="\t", index=False)
    print(df_tech.to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # BATTERY 1: Unconfounded cross-sphere f4(Sphere_1, Sphere_2; Euro_A, Euro_B)
    #            + Levantine confounding diagnostic f4(Mbuti, Sphere/Leb; Euro_A, Euro_B)
    # ------------------------------------------------------------------
    print("\n=== BATTERY 1: Cross-Sphere Regional European f4 Contrasts ===", flush=True)
    ag_contrasts = [
        ("Belgium_Medieval_AG", "Italy_Sicily_ImpRom_AG"),
        ("Belgium_Medieval_AG", "Italy_Basilicata_LA_AG"),
        ("Belgium_Medieval_AG", "Italy_Tuscany_EarlyMed_AG"),
        ("Belgium_Medieval_AG", "Italy_Lazio_EarlyMed_AG"),
        ("Belgium_Medieval_AG", "Italy_Piedmont_Lomb2_AG"),
        ("Belgium_Medieval_AG", "Spain_Catalonia_LA_AG"),
        ("Belgium_Medieval_AG", "Germany_Rhineland_AltInden_AG"),
        ("Belgium_Medieval_AG", "France_GrandEst_IA2_AG"),
        ("Germany_Rhineland_AltInden_AG", "Italy_Tuscany_EarlyMed_AG"),
        ("Germany_Rhineland_AltInden_AG", "Italy_Basilicata_LA_AG"),
        ("Germany_Rhineland_AltInden_AG", "Spain_Catalonia_LA_AG"),
        ("Germany_Rhineland_AltInden_AG", "France_GrandEst_IA2_AG"),
        ("France_GrandEst_IA2_AG", "France_SouthEast_IA2_AG"),
        ("France_GrandEst_IA2_AG", "Spain_Catalonia_LA_AG"),
        ("France_GrandEst_IA2_AG", "Italy_Tuscany_EarlyMed_AG"),
        ("Spain_Catalonia_LA_AG", "Italy_Tuscany_EarlyMed_AG"),
        ("Spain_Catalonia_LA_AG", "Italy_Piedmont_Lomb2_AG"),
        ("Spain_Catalonia_LA_AG", "Italy_Basilicata_LA_AG"),
        ("Italy_Piedmont_Lomb1_AG", "Italy_Piedmont_Lomb2_AG"),
    ]
    sg_contrasts = [
        ("France_GrandEst_LA_SG", "Italy_Lazio_Med_SG"),
        ("France_GrandEst_LA_SG", "Italy_Lazio_LA_SG"),
        ("France_GrandEst_LA_SG", "Spain_LA_Christian_SG"),
        ("France_GrandEst_LA_SG", "Belgium_HighMed_SG"),
        ("France_GrandEst_LA_SG", "Belgium_EarlyMed_SG"),
        ("Belgium_HighMed_SG", "Italy_Lazio_Med_SG"),
        ("Belgium_HighMed_SG", "Spain_LA_Christian_SG"),
        ("Spain_LA_Christian_SG", "Italy_Lazio_Med_SG"),
        ("Spain_LA_Christian_SG", "Italy_Lazio_LA_SG"),
    ]

    sphere_pairs = [
        ("Tsarfat_4_ROQ", "Ashkenaz_ErfME"),
        ("Tsarfat_4_I14852", "Ashkenaz_ErfME"),
        ("Tsarfat_4_ROQ", "Sepharad_TarIbe"),
        ("Tsarfat_4_I14852", "Sepharad_TarIbe"),
        ("Ashkenaz_ErfME", "Sepharad_TarIbe"),
        ("Norwich_1190", "Ashkenaz_ErfME"),
        ("Norwich_1190", "Sepharad_TarIbe"),
        ("Norwich_1190", "Tsarfat_4_ROQ"),
    ]
    f4_rows = []
    for tech_lbl, clist in [("AG_matched", ag_contrasts), ("SG_matched", sg_contrasts)]:
        for s1, s2 in sphere_pairs:
            for eA, eB in clist:
                for sm, mask in [("all", None), ("tv", is_tv)]:
                    if ("Norwich_1190" in (s1, s2)) and sm == "all":
                        continue
                    est, se, z, ns = block_jackknife_f4(af_map[s1], af_map[s2], af_map[eA], af_map[eB], block_id, mask)
                    f4_rows.append({
                        "test_type": "cross_sphere", "tech_grid": tech_lbl, "snp_mode": sm,
                        "popA": s1, "popB": s2, "euroC": eA, "euroD": eB,
                        "n_snps": ns, "f4": round(est, 6), "se": round(se, 6), "z": round(z, 3),
                    })
        # Also compute Mbuti vs single sphere AND Mbuti vs Lebanon_Roman (East-Med confounding baseline!)
        for tgt in ["Lebanon_Roman", "Israel_MLBA_AG", "Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Norwich_1190"]:
            for eA, eB in clist:
                for sm, mask in [("all", None), ("tv", is_tv)]:
                    if tgt == "Norwich_1190" and sm == "all":
                        continue
                    est, se, z, ns = block_jackknife_f4(af_map["Mbuti"], af_map[tgt], af_map[eA], af_map[eB], block_id, mask)
                    f4_rows.append({
                        "test_type": "single_vs_Mbuti", "tech_grid": tech_lbl, "snp_mode": sm,
                        "popA": "Mbuti", "popB": tgt, "euroC": eA, "euroD": eB,
                        "n_snps": ns, "f4": round(est, 6), "se": round(se, 6), "z": round(z, 3),
                    })

    df_f4 = pd.DataFrame(f4_rows)
    df_f4.to_csv(OUT / "europe_source_cross_sphere_f4.tsv", sep="\t", index=False)
    cs_sig = df_f4[(df_f4["test_type"] == "cross_sphere") & (df_f4["z"].abs() >= 2.0)].sort_values("z", key=np.abs, ascending=False)
    print(f"Cross-sphere f4 contrasts with |Z| >= 2.0 (n={len(cs_sig)} / {len(df_f4[df_f4['test_type']=='cross_sphere'])}):", flush=True)
    print(cs_sig.head(25).to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # BATTERY 2: Official ADMIXTOOLS 8.0.2 Competitive Rotating qpAdm
    # ------------------------------------------------------------------
    print("\n=== BATTERY 2: Building EIGENSTRAT & Precomputing qpfstats ===", flush=True)
    t_eig = time.time()
    write_eigenstrat_ascii(all_g, EIG_DIR / "mod2c_all.eigenstratgeno")
    write_eigenstrat_ascii(all_g[:, is_tv], EIG_DIR / "mod2c_tv.eigenstratgeno")
    with (EIG_DIR / "mod2c_all.snp").open("w") as f:
        for i, (_, rsid, ch, cm_m, bp, a1, a2) in enumerate(kept):
            f.write(f"S{i:07d}\t{ch}\t{cm_m:.6f}\t{bp}\t{a1}\t{a2}\n")
    with (EIG_DIR / "mod2c_tv.snp").open("w") as f:
        for i, (_, rsid, ch, cm_m, bp, a1, a2) in enumerate(kept):
            if is_tv[i]:
                f.write(f"S{i:07d}\t{ch}\t{cm_m:.6f}\t{bp}\t{a1}\t{a2}\n")

    # Write 3 .ind files (pruned Tsarfat_4_ROQ, pruned Tsarfat_4_I14852, full Tsarfat_5)
    def write_ind(name: str, overrides: dict[str, str]):
        with (EIG_DIR / f"{name}.ind").open("w") as f:
            for gid, sex, bgrp in zip(all_gids, all_sex, all_base_grp):
                grp = overrides.get(gid, bgrp)
                f.write(f"{gid}\t{sex}\t{grp}\n")

    base_ov = {"ROQ2": "Sepharad_TarIbe", "ROQ3": "Sepharad_TarIbe", "ROQ13": "Sepharad_TarIbe"}
    write_ind("ind_roq4", {**base_ov, "ROQ1": "Tsarfat_4_ROQ", "ROQ4": "Tsarfat_4_ROQ", "ROQ5": "Tsarfat_4_ROQ", "ROQ7": "Tsarfat_4_ROQ"})
    write_ind("ind_i14852", {**base_ov, "ROQ1": "Tsarfat_4_I14852", "ROQ4": "Tsarfat_4_I14852", "ROQ5": "Tsarfat_4_I14852", "I14852.AG.TW": "Tsarfat_4_I14852"})
    write_ind("ind_tsar5", {**base_ov, "ROQ1": "Tsarfat_5", "ROQ4": "Tsarfat_5", "ROQ5": "Tsarfat_5", "ROQ7": "Tsarfat_5", "I14852.AG.TW": "Tsarfat_5"})
    print(f"Wrote EIGENSTRAT datasets in {time.time() - t_eig:.1f}s.", flush=True)

    R15_DEEP = [
        "Mbuti", "Han", "Papuan", "Karitiana",
        "Russia_UstIshim", "Russia_Kostenki", "Ethiopia_Mota",
        "Morocco_Iberomaurusian", "Morocco_EN", "Israel_Natufian",
        "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Luxembourg_Loschbour", "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ]
    EURO_AG_ROT = [
        "Belgium_Medieval_AG",
        "Germany_Rhineland_AltInden_AG",
        "Germany_Saxon_AG",
        "France_GrandEst_IA2_AG",
        "France_SouthEast_IA2_AG",
        "Spain_Catalonia_LA_AG",
        "Italy_Piedmont_Lomb2_AG",
        "Italy_Tuscany_EarlyMed_AG",
        "Italy_Basilicata_LA_AG",
        "Italy_Sicily_ImpRom_AG",
    ]
    EURO_AG_EXTRA = ["Italy_Lazio_EarlyMed_AG", "Italy_Piedmont_Lomb1_AG", "Spain_Medieval_AG", "Spain_Andalusia_LA_AG", "England_Saxon_AG"]
    EURO_SG_ROT = [
        "Belgium_HighMed_SG",
        "England_Saxon_SG",
        "France_GrandEst_LA_SG",
        "Germany_Bavaria_EarlyMed_SG",
        "Spain_LA_Christian_SG",
        "Italy_Lazio_LA_SG",
        "Italy_Lazio_Med_SG",
    ]
    ALL_REFS = list(dict.fromkeys(R15_DEEP + ["Lebanon_Roman", "Israel_MLBA_AG", "Canary_Guanche"] + EURO_AG_ROT + EURO_AG_EXTRA + EURO_SG_ROT))

    fs_jobs = [
        ("all", "ind_roq4", ALL_REFS + ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Erfurt_I14852"]),
        ("tv",  "ind_roq4", ALL_REFS + ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Erfurt_I14852", "Norwich_1190"]),
        ("all", "ind_i14852", ALL_REFS + ["Tsarfat_4_I14852", "Ashkenaz_ErfME", "Sepharad_TarIbe"]),
        ("tv",  "ind_i14852", ALL_REFS + ["Tsarfat_4_I14852", "Ashkenaz_ErfME", "Sepharad_TarIbe"]),
        ("all", "ind_tsar5", ALL_REFS + ["Tsarfat_5"]),
        ("tv",  "ind_tsar5", ALL_REFS + ["Tsarfat_5"]),
    ]
    t_fs = time.time()
    with ProcessPoolExecutor(max_workers=6) as ex:
        for sm, tag in ex.map(precompute_fstats, fs_jobs):
            print(f"  qpfstats OK: {tag} ({sm})", flush=True)
    print(f"Precomputed {len(fs_jobs)} qpfstats files in {time.time() - t_fs:.1f}s.", flush=True)

    # Assemble all competitive rotating qpAdm jobs
    qpa_jobs = []
    jid = 0

    def add_job(grid, sm, ind_name, mname, tgt, srcs, rlist):
        nonlocal jid
        jid += 1
        qpa_jobs.append((f"{jid:04d}", grid, sm, ind_name, mname, tgt, srcs, rlist))

    target_specs = [
        ("Tsarfat_4_ROQ", "ind_roq4", ["all", "tv"]),
        ("Tsarfat_4_I14852", "ind_i14852", ["all", "tv"]),
        ("Tsarfat_5", "ind_tsar5", ["all", "tv"]),
        ("Ashkenaz_ErfME", "ind_roq4", ["all", "tv"]),
        ("Sepharad_TarIbe", "ind_roq4", ["all", "tv"]),
        ("Norwich_1190", "ind_roq4", ["tv"]),
    ]

    # 1. Capture (.AG) Strict Rotating Competition (Lebanon_Roman + Euro_AG_i + Canary_Guanche; other 9 Euro_AG in Right)
    for tgt, ind_n, sms in target_specs:
        for sm in sms:
            for e in EURO_AG_ROT:
                r_rot = R15_DEEP + [x for x in EURO_AG_ROT if x != e]
                add_job("AG_rot_LebRom", sm, ind_n, f"rotAG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot)
                # Also non-rotating R15_deep baseline for direct comparison
                add_job("AG_baseR15_LebRom", sm, ind_n, f"baseR15_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], R15_DEEP)
                # Also capture-matched Levantine Israel_MLBA_AG sensitivity on strict rotating Right!
                if tgt in ("Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"):
                    add_job("AG_rot_IsrMLBA", sm, ind_n, f"rotAG_Isr_{e}", tgt, ["Israel_MLBA_AG", e, "Canary_Guanche"], r_rot)

            # Extra regional .AG proxies evaluated against full 10-region AG rotating Right (excluding regional neighbor where overlapping)
            for e_ext, excl in [
                ("Italy_Lazio_EarlyMed_AG", {"Italy_Tuscany_EarlyMed_AG"}),
                ("Italy_Piedmont_Lomb1_AG", {"Italy_Piedmont_Lomb2_AG"}),
                ("Spain_Medieval_AG", {"Spain_Catalonia_LA_AG"}),
                ("Spain_Andalusia_LA_AG", {"Spain_Catalonia_LA_AG"}),
            ]:
                r_rot = R15_DEEP + [x for x in EURO_AG_ROT if x not in excl]
                add_job("AG_rot_extra", sm, ind_n, f"rotAG_{e_ext}", tgt, ["Lebanon_Roman", e_ext, "Canary_Guanche"], r_rot)

            # 2. Shotgun (.SG) Strict Rotating Competition (including France_GrandEst_LA_SG!)
            for e in EURO_SG_ROT:
                r_rot = R15_DEEP + [x for x in EURO_SG_ROT if x != e]
                add_job("SG_rot_LebRom", sm, ind_n, f"rotSG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot)

            # 3. 4-way Two-Wave European Mixture (Italian + Northern/Gallic/Rhineland/Catalan) on AG_rot Right!
            if tgt in ("Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Norwich_1190"):
                two_wave_pairs = [
                    ("Italy_Sicily_ImpRom_AG", "Belgium_Medieval_AG"),
                    ("Italy_Sicily_ImpRom_AG", "Germany_Rhineland_AltInden_AG"),
                    ("Italy_Sicily_ImpRom_AG", "France_GrandEst_IA2_AG"),
                    ("Italy_Sicily_ImpRom_AG", "Spain_Catalonia_LA_AG"),
                    ("Italy_Basilicata_LA_AG", "Belgium_Medieval_AG"),
                    ("Italy_Basilicata_LA_AG", "Germany_Rhineland_AltInden_AG"),
                    ("Italy_Basilicata_LA_AG", "France_GrandEst_IA2_AG"),
                    ("Italy_Basilicata_LA_AG", "Spain_Catalonia_LA_AG"),
                    ("Italy_Tuscany_EarlyMed_AG", "Belgium_Medieval_AG"),
                    ("Italy_Tuscany_EarlyMed_AG", "Germany_Rhineland_AltInden_AG"),
                    ("Italy_Tuscany_EarlyMed_AG", "France_GrandEst_IA2_AG"),
                    ("Italy_Tuscany_EarlyMed_AG", "Spain_Catalonia_LA_AG"),
                    ("Italy_Lazio_Med_SG", "France_GrandEst_LA_SG"),
                    ("Italy_Lazio_LA_SG", "France_GrandEst_LA_SG"),
                ]
                for e_south, e_north in two_wave_pairs:
                    if e_south.endswith("_AG"):
                        r_rot = R15_DEEP + [x for x in EURO_AG_ROT if x not in (e_south, e_north)]
                    else:
                        r_rot = R15_DEEP + [x for x in EURO_SG_ROT if x not in (e_south, e_north)]
                    add_job("TwoWave_4way_rot", sm, ind_n, f"4way_{e_south}__{e_north}", tgt,
                            ["Lebanon_Roman", e_south, e_north, "Canary_Guanche"], r_rot)

    print(f"Dispatching {len(qpa_jobs)} official ADMIXTOOLS 8.0.2 qpAdm models across 14 workers...", flush=True)
    t_q = time.time()
    qpa_rows = []
    with ProcessPoolExecutor(max_workers=14) as ex:
        for r in ex.map(run_qpadm_job, qpa_jobs):
            qpa_rows.append(r)
    df_qpa = pd.DataFrame(qpa_rows)
    df_qpa.to_csv(OUT / "europe_source_rotating_qpadm.tsv", sep="\t", index=False)
    print(f"Completed {len(df_qpa)} qpAdm models in {time.time() - t_q:.1f}s.", flush=True)

    # Print executive summary tables
    for grid_lbl in ("AG_rot_LebRom", "SG_rot_LebRom", "AG_rot_IsrMLBA"):
        print(f"\n=== ROTATING qpAdm SUMMARY: {grid_lbl} (all SNPs; Norwich TV) ===", flush=True)
        sub = df_qpa[(df_qpa["grid"] == grid_lbl) &
                     (((df_qpa["snp_mode"] == "all") & (df_qpa["target"] != "Norwich_1190")) |
                      ((df_qpa["snp_mode"] == "tv") & (df_qpa["target"] == "Norwich_1190")))]
        piv = sub.pivot(index="src2", columns="target", values="p_value")
        cols_ord = [c for c in ["Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Tsarfat_5", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Norwich_1190"] if c in piv.columns]
        print(piv[cols_ord].round(4).to_string(), flush=True)

    print("\n=== PASSING 4-WAY TWO-WAVE EUROPEAN MODELS (p >= 0.05, feasible=True, all SNPs) ===", flush=True)
    tw = df_qpa[(df_qpa["grid"] == "TwoWave_4way_rot") & (df_qpa["snp_mode"] == "all") & (df_qpa["p_value"] >= 0.05) & (df_qpa["feasible"])]
    print(tw[["target", "src2", "src3", "p_value", "w1", "w2", "se2", "w3", "se3", "w4"]].sort_values(["target", "p_value"], ascending=[True, False]).to_string(index=False), flush=True)

    print(f"\nStage 3b completed in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
