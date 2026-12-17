#!/usr/bin/env python3
"""
Stage 2: Build verified PACKEDANCESTRYMAP datasets (all 1.145M SNPs & ~208k transversions only)
from strictly public AADR v66.p1 2M + Tàrrega PRJEB107193, pass hard extraction & capture-technology
gates, and run official ADMIXTOOLS 8.0.2 qpWave cladality & rotating qpAdm modeling across all four
medieval Jewish strata (+ I14852 standalone, Norwich_1190, pooled vs split, and individual Tàrrega).
"""
from __future__ import annotations

import collections
import csv
import itertools
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
EIG_DIR = WORK / "eigenstrat"
RUN_DIR = WORK / "admixtools_runs"
EIG_DIR.mkdir(parents=True, exist_ok=True)
RUN_DIR.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

SHARED_PUBLIC = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(Path.home() / "jewish-genetics/shared_public")))
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED_PUBLIC / "aadr_cache")))
ROQ_NPZ = Path(os.environ.get("ROQ_PUBLIC_NPZ", str(AADR_CACHE / "roquetes_11_called.npz")))
EN_NPZ = Path(os.environ.get("EN_PUBLIC_NPZ", str(AADR_CACHE / "erfurt_norwich_50_aut.npz")))
TIER1_NPZ = Path(os.environ.get("TIER1_PUBLIC_NPZ", str(AADR_CACHE / "tier1_full.npz")))
SNP_2M_FILE = SHARED_PUBLIC / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

ADMIX_BIN = Path(os.environ.get("ADMIXTOOLS_BIN", str(Path.home() / "jewish-genetics/tools/mamba_bio/bin")))
QPWAVE = str(ADMIX_BIN / "qpWave")
QPADM = str(ADMIX_BIN / "qpAdm")
QPFSTATS = str(ADMIX_BIN / "qpfstats")
FSTAT_DIR = WORK / "fstats"
FSTAT_DIR.mkdir(parents=True, exist_ok=True)
ENV_ADMIX = os.environ.copy()
ENV_ADMIX["PATH"] = f"{ADMIX_BIN}:{ENV_ADMIX.get('PATH', '')}"

UNAMBIG = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}


def unpack_tgeno_rows(packed: np.ndarray, n_snp: int) -> np.ndarray:
    """Decode (N_ind, ceil(n_snp/4)) TGENO bytes -> (N_ind, n_snp) uint8 in {0,1,2,3}."""
    n_ind, rlen = packed.shape
    out = np.empty((n_ind, rlen * 4), dtype=np.uint8)
    out[:, 0::4] = (packed >> 6) & 3
    out[:, 1::4] = (packed >> 4) & 3
    out[:, 2::4] = (packed >> 2) & 3
    out[:, 3::4] = packed & 3
    return out[:, :n_snp]


def write_eigenstrat_ascii(geno_ind_major: np.ndarray, out_path: Path):
    """Write standard uncompressed ASCII EIGENSTRAT (.eigenstratgeno) file (hash-free for multi-.ind reuse)."""
    n_ind, n_snp = geno_ind_major.shape
    lut = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    buf = np.empty((n_snp, n_ind + 1), dtype=np.uint8)
    buf[:, :n_ind] = lut[geno_ind_major.T]
    buf[:, n_ind] = 10  # '\n'
    with out_path.open("wb") as f:
        f.write(buf.tobytes())


def ensure_eigenstrat_from_cache():
    """Write study4_all.eigenstratgeno & study4_tv.eigenstratgeno from verified work/study4_decoded_all.npz."""
    all_p = EIG_DIR / "study4_all.eigenstratgeno"
    tv_p = EIG_DIR / "study4_tv.eigenstratgeno"
    if all_p.exists() and tv_p.exists():
        return
    d = np.load(str(WORK / "study4_decoded_all.npz"), allow_pickle=True)
    all_g = d["geno"]
    is_tv = d["is_tv"].astype(bool)
    write_eigenstrat_ascii(all_g, all_p)
    write_eigenstrat_ascii(all_g[:, is_tv], tv_p)
    print(f"Wrote ASCII EIGENSTRAT genotype files ({all_g.shape[1]:,} all, {int(is_tv.sum()):,} tv).", flush=True)


def build_datasets():
    """Unpack AADR selected 467 rows, verify 100.000% match to public Erfurt grid, merge 11 Tàrrega, write GENO/SNP/IND."""
    t0 = time.time()
    print("=== STAGE 2A: Building & Verifying PACKEDANCESTRYMAP (All SNPs + TV Only) ===", flush=True)

    # 1. Parse 2M .snp to identify exact 1,145,078 unique unambiguous autosomal SNPs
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
    bp_arr = np.array([r[4] for r in kept], dtype=np.int32)
    is_tv = np.array([(r[5], r[6]) in TV_PAIRS for r in kept], dtype=bool)

    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        assert len(kept) == len(t1["chrom"]), f"SNP count mismatch: {len(kept)} != {len(t1['chrom'])}"
        assert np.array_equal(ch_arr, t1["chrom"]) and np.array_equal(bp_arr, t1["bp37"]), "SNP grid mismatch vs tier1"
    print(f"Verified exact 1,145,078 autosomal SNPs ({int(is_tv.sum()):,} transversions).", flush=True)

    # 2. Load extracted 467 AADR rows & slice to exact 1,145,078 SNPs
    sel = np.load(str(WORK / "aadr_selected_tgeno.npz"), allow_pickle=True)
    n_snp_2m = int(sel["n_snp_2m"])
    aadr_g_full = unpack_tgeno_rows(sel["packed_mat"], n_snp_2m)
    aadr_g = np.ascontiguousarray(aadr_g_full[:, keep_orig_idx])
    del aadr_g_full
    aadr_gids = [str(x) for x in sel["genetic_id"]]
    aadr_sex = [str(x) for x in sel["sex"]]
    aadr_grp = [str(x) for x in sel["study4_group"]]

    # HARD VALIDATION GATE 1: 100.000% exact genotype identity on I14852.AG.TW & I14738.SG vs public erfurt_norwich_50_aut.npz!
    en = np.load(str(EN_NPZ), allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_g = en["aut_geno"]
    for check_id in ("I14852.AG.TW", "I14738.SG", "SB604.SG"):
        g_ext = aadr_g[aadr_gids.index(check_id)]
        g_ref = en_g[en_ids.index(check_id)]
        both = (g_ext < 3) & (g_ref < 3)
        exact = float(np.mean(g_ext[both] == g_ref[both]))
        miss_match = float(np.mean((g_ext == 3) == (g_ref == 3)))
        print(f"  [Gate 1] {check_id:14s}: exact allele identity={exact:.6f} (n={int(both.sum()):,}), missingness match={miss_match:.6f}", flush=True)
        assert exact == 1.0 and miss_match > 0.9999, f"Gate 1 failed for {check_id}: exact={exact}, miss={miss_match}"

    # 3. Append the 11 public Tàrrega PRJEB107193 individuals
    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"].astype(np.uint8)
    assert roq_g.shape[1] == len(kept)
    roq_sex_map = {"ROQ4": "M", "ROQ2": "M", "ROQ3": "F", "ROQ13": "F", "ROQ5": "F", "ROQ7": "M", "ROQ1": "M"}

    all_g = np.vstack([aadr_g, roq_g])  # (478, 1145078)
    all_gids = aadr_gids + roq_ids
    all_sex = aadr_sex + [roq_sex_map.get(x, "U") for x in roq_ids]
    all_base_grp = aadr_grp + [f"Tarrega_indiv_{x}" for x in roq_ids]

    # 4. Write hash-free ASCII EIGENSTRAT .eigenstratgeno & unique-ID .snp for BOTH all_snps and tv_only!
    write_eigenstrat_ascii(all_g, EIG_DIR / "study4_all.eigenstratgeno")
    with (EIG_DIR / "study4_all.snp").open("w") as f:
        for i, (_, _, ch, gm, bp, a1, a2) in enumerate(kept):
            f.write(f"S{i}\t{ch}\t{gm:.6f}\t{bp}\t{a1}\t{a2}\n")

    tv_idx = np.where(is_tv)[0]
    write_eigenstrat_ascii(all_g[:, tv_idx], EIG_DIR / "study4_tv.eigenstratgeno")
    with (EIG_DIR / "study4_tv.snp").open("w") as f:
        for i in tv_idx:
            _, _, ch, gm, bp, a1, a2 = kept[i]
            f.write(f"S{i}\t{ch}\t{gm:.6f}\t{bp}\t{a1}\t{a2}\n")

    # 5. Write modular .ind files (zero genotype duplication; hashcheck: NO)
    def write_ind(path: Path, relabel_fn):
        with path.open("w") as f:
            for gid, sx, bg in zip(all_gids, all_sex, all_base_grp):
                lbl = relabel_fn(gid, bg)
                f.write(f"{gid}\t{sx}\t{lbl}\n")

    # (a) Primary 4-stratum + I14852 standalone + Norwich
    def map_primary(gid, bg):
        if gid in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if gid in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"  # avoid duplicating I14738/I14740/I14847 in Erfurt_EU!
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    # (b) Zero-kinship Tàrrega West (ROQ4 + ROQ5 only, excluding ROQ7)
    def map_nokin(gid, bg):
        if gid in ("ROQ4", "ROQ5"): return "Tarrega_West_noROQ7"
        if gid == "ROQ7": return "ROQ7_only"
        if gid in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    # (c) Pooled comparisons (Tarrega_Pooled, Erfurt_ME_Pooled, Western_Bridge = ROQ4+5+7+I14852)
    def map_pooled_tar(gid, bg):
        if gid in ("ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1"): return "Tarrega_Pooled"
        if bg in ("Erfurt_ME_core", "Erfurt_I14852"): return "Erfurt_ME_Pooled"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    def map_bridge(gid, bg):
        if gid in ("ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"): return "Western_Bridge"
        if gid in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    # (d) Capture-technology symmetry gate (Erfurt_EU_SG_3 vs Erfurt_EU_AG_3 + Erfurt_EU_AG_all)
    def map_tech(gid, bg):
        if bg == "Erfurt_EU_SG": return "Erfurt_EU_SG_3"
        if bg == "Erfurt_EU_AG_rep": return "Erfurt_EU_AG_3"
        return bg

    # (e) Individual Tàrrega burials
    def map_indiv(gid, bg):
        if gid in roq_ids: return f"IND_{gid}"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    write_ind(EIG_DIR / "primary.ind", map_primary)
    write_ind(EIG_DIR / "nokin.ind", map_nokin)
    write_ind(EIG_DIR / "pooled.ind", map_pooled_tar)
    write_ind(EIG_DIR / "bridge.ind", map_bridge)
    write_ind(EIG_DIR / "tech.ind", map_tech)
    write_ind(EIG_DIR / "indiv.ind", map_indiv)

    # Save compact metadata + decoded medieval + source array for Stage 3 F_ST / Behar / individual audit
    np.savez_compressed(
        WORK / "study4_decoded_all.npz",
        geno=all_g,
        genetic_id=np.array(all_gids, dtype=object),
        study4_group=np.array(all_base_grp, dtype=object),
        chrom=ch_arr,
        bp37=bp_arr,
        is_tv=is_tv,
    )
    print(f"Built PACKEDANCESTRYMAP (all={len(kept):,}, tv={len(tv_idx):,}) across {len(all_gids)} samples in {time.time()-t0:.1f}s.", flush=True)


def precompute_fstats(job: tuple) -> tuple[str, str, int]:
    """Run ADMIXTOOLS 8.0.2 qpfstats ONCE per (snp_mode, ind_name, allsnps_flag) on ASCII EIGENSTRAT."""
    snp_mode, ind_name, pop_list, allsnps_flag = job
    pfx = "study4_all" if snp_mode == "all" else "study4_tv"
    tag = f"{ind_name}_{snp_mode}" if allsnps_flag else f"{ind_name}_{snp_mode}_strict"
    out_fs = FSTAT_DIR / f"{tag}.fstats"
    plist_f = FSTAT_DIR / f"{tag}.pops"
    par_f = FSTAT_DIR / f"{tag}.par"
    plist_f.write_text("\n".join(pop_list) + "\n")
    par_f.write_text(
        f"genotypename:  {EIG_DIR / (pfx + '.eigenstratgeno')}\n"
        f"snpname:       {EIG_DIR / (pfx + '.snp')}\n"
        f"indivname:     {EIG_DIR / (ind_name + '.ind')}\n"
        f"poplistname:   {plist_f}\n"
        f"fstatsoutname: {out_fs}\n"
        f"allsnps:       {'YES' if allsnps_flag else 'NO'}\n"
        f"inbreed:       NO\n"
    )
    res = subprocess.run([QPFSTATS, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX, check=False)
    if res.returncode != 0 or not out_fs.exists():
        raise RuntimeError(f"qpfstats failed for {tag}:\n{res.stdout[-800:]}\n{res.stderr[-800:]}")
    return snp_mode, tag, res.returncode


def run_qpwave_job(job: tuple) -> dict:
    job_id, snp_mode, ind_name, right_name, left_pops, right_pops, allsnps = job
    wdir = RUN_DIR / f"qpw_{job_id}"
    wdir.mkdir(parents=True, exist_ok=True)
    left_f = wdir / "left.txt"
    right_f = wdir / "right.txt"
    par_f = wdir / "par.txt"
    left_f.write_text("\n".join(left_pops) + "\n")
    right_f.write_text("\n".join(right_pops) + "\n")

    fs_tag = f"{ind_name}_{snp_mode}" if allsnps else f"{ind_name}_{snp_mode}_strict"
    fs_path = FSTAT_DIR / f"{fs_tag}.fstats"
    par_f.write_text(
        f"fstatsname: {fs_path}\n"
        f"popleft:    {left_f}\n"
        f"popright:   {right_f}\n"
    )
    res = subprocess.run([QPWAVE, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX, check=False)
    txt = res.stdout + "\n" + res.stderr

    m_snps = re.search(r"numsnps used:\s*(\d+)", txt)
    n_snps = int(m_snps.group(1)) if m_snps else -1
    ranks = []
    for m in re.finditer(r"f4rank:\s*(\d+)\s+dof:\s*(\d+)\s+chisq:\s*([0-9.eE+-]+)\s+tail:\s*([0-9.eE+-]+)", txt):
        ranks.append((int(m.group(1)), int(m.group(2)), float(m.group(3)), float(m.group(4))))

    out = {
        "job_id": job_id, "snp_mode": snp_mode, "right_set": right_name, "allsnps": allsnps,
        "left_pops": ",".join(left_pops), "n_left": len(left_pops), "n_right": len(right_pops),
        "n_snps": n_snps, "exit_code": res.returncode,
    }
    for r, dof, chi, p in ranks:
        out[f"r{r}_dof"] = dof
        out[f"r{r}_chisq"] = round(chi, 3)
        out[f"r{r}_p"] = p
    return out


def run_qpadm_job(job: tuple) -> dict:
    job_id, snp_mode, ind_name, model_name, target, sources, right_pops, allsnps = job
    wdir = RUN_DIR / f"qpa_{job_id}"
    wdir.mkdir(parents=True, exist_ok=True)
    left_f = wdir / "left.txt"
    right_f = wdir / "right.txt"
    par_f = wdir / "par.txt"
    left_f.write_text("\n".join([target] + list(sources)) + "\n")
    right_f.write_text("\n".join(right_pops) + "\n")

    fs_tag = f"{ind_name}_{snp_mode}" if allsnps else f"{ind_name}_{snp_mode}_strict"
    fs_path = FSTAT_DIR / f"{fs_tag}.fstats"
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
        "job_id": job_id, "snp_mode": snp_mode, "model_name": model_name, "allsnps": allsnps,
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


def main():
    t0 = time.time()
    if "--skip-build" not in sys.argv:
        build_datasets()
    else:
        ensure_eigenstrat_from_cache()
        print("Using verified existing ASCII EIGENSTRAT & .snp/.ind files (--skip-build).", flush=True)

    # Right outgroup sets & all needed populations per .ind file
    R16_DEEP = [
        "Mbuti", "Han", "Papuan", "Karitiana",
        "Russia_UstIshim", "Russia_Kostenki", "Ethiopia_Mota",
        "Morocco_Iberomaurusian", "Morocco_EN", "Israel_Natufian",
        "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Luxembourg_Loschbour", "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ]
    R15_NOHAN = [p for p in R16_DEEP if p != "Han"]
    R22_HIGHRES = R16_DEEP + [
        "Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity",
        "France_IA_GrandEst", "Canary_Guanche", "Poland_EarlySlav",
    ]
    ALL_SOURCES = [
        "Lebanon_Roman", "Israel_MLBA", "Italy_Medieval", "Italy_ImperialRoman",
        "Italy_North_EarlyMed", "Spain_LateAntiquity",
        "France_IA_GrandEst", "France_South_IA", "Germany_Medieval_Saxon",
        "Algeria_Numidia_Berber", "Canary_Guanche", "Poland_EarlySlav",
    ]
    BASE_POPS = list(dict.fromkeys(R16_DEEP + ALL_SOURCES))
    LEAN_INDIV_POPS = list(dict.fromkeys(R16_DEEP + ["Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity", "France_IA_GrandEst", "Canary_Guanche", "Poland_EarlySlav"]))

    IND_POPS = {
        "primary": BASE_POPS + ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"],
        "nokin":   BASE_POPS + ["Tarrega_Iberian", "Tarrega_West_noROQ7", "ROQ7_only", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"],
        "pooled":  BASE_POPS + ["Tarrega_Pooled", "Erfurt_ME_Pooled", "Erfurt_EU", "Norwich_1190"],
        "bridge":  BASE_POPS + ["Tarrega_Iberian", "Western_Bridge", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"],
        "tech":    LEAN_INDIV_POPS + ["Erfurt_EU_SG_3", "Erfurt_EU_AG_3"],
        "indiv":   LEAN_INDIV_POPS + ["Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Norwich_1190"] + [f"IND_{x}" for x in ("ROQ4", "ROQ5", "ROQ7", "ROQ2", "ROQ3", "ROQ13", "ROQ1", "ROQ10", "ROQ11", "ROQ12", "ROQ15")],
    }

    print("\n=== STAGE 2A.5: Precomputing Official ADMIXTOOLS 8.0.2 qpfstats (14 files in parallel) ===", flush=True)
    fs_jobs = [(sm, iname, plist, True) for iname, plist in IND_POPS.items() for sm in ("all", "tv")]
    STRICT_POPS = R16_DEEP + ["Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav",
                              "Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"]
    fs_jobs.append(("all", "primary", STRICT_POPS, False))
    fs_jobs.append(("tv", "primary", STRICT_POPS, False))
    t_fs = time.time()
    with ProcessPoolExecutor(max_workers=14) as ex:
        for sm, tag, rc in ex.map(precompute_fstats, fs_jobs):
            print(f"  qpfstats OK: {tag:22s} ({sm:3s})", flush=True)
    print(f"All {len(fs_jobs)} qpfstats matrices precomputed in {time.time()-t_fs:.1f}s!", flush=True)

    # Quick smoke test on Gate 2 (Erfurt_EU_SG_3 vs Erfurt_EU_AG_3) before dispatching parallel pool
    print("\n=== STAGE 2B: Validation Gate 2 (Capture-Technology Symmetry: Erfurt_EU .SG vs .AG) ===", flush=True)
    for sm in ("all", "tv"):
        for rname, rlist in [("R16_deep", R16_DEEP), ("R22_highres", R22_HIGHRES)]:
            g2 = run_qpwave_job((f"gate2_{sm}_{rname}", sm, "tech", rname, ["Erfurt_EU_SG_3", "Erfurt_EU_AG_3"], rlist, True))
            print(f"  [Gate 2 {sm:3s} {rname:11s}] r0_dof={g2.get('r0_dof')}, r0_chisq={g2.get('r0_chisq')}, r0_p={g2.get('r0_p')}", flush=True)
            assert g2["exit_code"] == 0 and g2.get("r0_p") is not None, f"qpWave smoke test failed: {g2}"

    # --- 1. Full qpWave Cladality Matrix + Multi-Group Rank Tests ---
    print("\n=== STAGE 2C: Official ADMIXTOOLS 8.0.2 qpWave Cladality & Multi-Group Rank Tests ===", flush=True)
    qpw_jobs = []
    jid = 0

    # Pairwise cladality among core groups (both R16_deep and R22_highres, both all and tv!)
    pair_specs = [
        ("primary", "Tarrega_Iberian", "Tarrega_West", "Tarrega_Iberian_vs_Tarrega_West"),
        ("primary", "Tarrega_Iberian", "Erfurt_I14852", "Tarrega_Iberian_vs_Erfurt_I14852"),
        ("primary", "Tarrega_Iberian", "Erfurt_ME_core", "Tarrega_Iberian_vs_Erfurt_ME_core"),
        ("primary", "Tarrega_Iberian", "Erfurt_EU", "Tarrega_Iberian_vs_Erfurt_EU"),
        ("primary", "Tarrega_Iberian", "Norwich_1190", "Tarrega_Iberian_vs_Norwich_1190"),
        ("primary", "Tarrega_West", "Erfurt_I14852", "Tarrega_West_vs_Erfurt_I14852"),
        ("nokin",   "Tarrega_West_noROQ7", "Erfurt_I14852", "ZERO_KIN_ROQ4_ROQ5_vs_I14852"),
        ("nokin",   "Tarrega_West_noROQ7", "Tarrega_Iberian", "ZERO_KIN_ROQ4_ROQ5_vs_Tarrega_Iberian"),
        ("nokin",   "Tarrega_West_noROQ7", "Erfurt_ME_core", "ZERO_KIN_ROQ4_ROQ5_vs_Erfurt_ME_core"),
        ("primary", "Tarrega_West", "Erfurt_ME_core", "Tarrega_West_vs_Erfurt_ME_core"),
        ("primary", "Tarrega_West", "Erfurt_EU", "Tarrega_West_vs_Erfurt_EU"),
        ("primary", "Tarrega_West", "Norwich_1190", "Tarrega_West_vs_Norwich_1190"),
        ("primary", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_I14852_vs_Erfurt_ME_core"),
        ("primary", "Erfurt_I14852", "Erfurt_EU", "Erfurt_I14852_vs_Erfurt_EU"),
        ("primary", "Erfurt_I14852", "Norwich_1190", "Erfurt_I14852_vs_Norwich_1190"),
        ("primary", "Erfurt_ME_core", "Erfurt_EU", "Erfurt_ME_core_vs_Erfurt_EU"),
        ("primary", "Erfurt_ME_core", "Norwich_1190", "Erfurt_ME_core_vs_Norwich_1190"),
        ("primary", "Erfurt_EU", "Norwich_1190", "Erfurt_EU_vs_Norwich_1190"),
        ("tech",    "Erfurt_EU_SG_3", "Erfurt_EU_AG_3", "CTRL_Tech_ErfurtEU_SG_vs_AG"),
    ]
    for ind_n, pA, pB, tag in pair_specs:
        for sm in ("all", "tv"):
            for rn, rl in [("R16_deep", R16_DEEP), ("R22_highres", R22_HIGHRES)]:
                jid += 1
                qpw_jobs.append((f"p{jid:03d}_{tag}_{sm}_{rn}", sm, ind_n, rn, [pA, pB], rl, True))

    # Strict allsnps: NO sensitivity for core 5-stratum pairs on R16_deep + R21
    R21_STRICT = R16_DEEP + ["Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav"]
    for pA, pB in itertools.combinations(["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"], 2):
        for sm in ("all", "tv"):
            jid += 1
            qpw_jobs.append((f"p{jid:03d}_STRICT_{pA}_vs_{pB}_{sm}", sm, "primary", "R21_strict", [pA, pB], R21_STRICT, False))

    # Multi-group rank tests (3-stratum vs 4-stratum vs 5-stratum!)
    multi_specs = [
        ("primary", ["Tarrega_Iberian", "Tarrega_West", "Erfurt_ME_core", "Erfurt_EU"], "RANK_4strata_primary"),
        ("nokin",   ["Tarrega_Iberian", "Tarrega_West_noROQ7", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"], "RANK_5strata_nokin"),
        ("bridge",  ["Tarrega_Iberian", "Western_Bridge", "Erfurt_ME_core", "Erfurt_EU"], "RANK_4strata_with_Bridge"),
        ("primary", ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"], "RANK_6strata_with_Norwich"),
        ("nokin",   ["Tarrega_West_noROQ7", "Erfurt_I14852", "Erfurt_ME_core"], "RANK_3western_ME_only"),
        ("nokin",   ["Tarrega_Iberian", "Tarrega_West_noROQ7", "Erfurt_I14852"], "RANK_3tarrega_plus_I14852"),
    ]
    for ind_n, pops, tag in multi_specs:
        for sm in ("all", "tv"):
            for rn, rl in [("R16_deep", R16_DEEP), ("R22_highres", R22_HIGHRES)]:
                jid += 1
                qpw_jobs.append((f"m{jid:03d}_{tag}_{sm}_{rn}", sm, ind_n, rn, pops, rl, True))

    # Individual Tàrrega burials vs Erfurt_ME_core, Erfurt_I14852, Erfurt_EU, Norwich_1190
    for rq in ("ROQ4", "ROQ5", "ROQ7", "ROQ2", "ROQ3", "ROQ13", "ROQ1", "ROQ10", "ROQ11", "ROQ12", "ROQ15"):
        for ref_p in ("Erfurt_ME_core", "Erfurt_I14852", "Erfurt_EU", "Norwich_1190"):
            for sm in ("all", "tv"):
                jid += 1
                qpw_jobs.append((f"i{jid:03d}_{rq}_vs_{ref_p}_{sm}", sm, "indiv", "R22_highres", [f"IND_{rq}", ref_p], R22_HIGHRES, True))

    print(f"Dispatching {len(qpw_jobs)} official qpWave runs across 12 workers...", flush=True)
    with ProcessPoolExecutor(max_workers=12) as ex:
        qpw_res = list(ex.map(run_qpwave_job, qpw_jobs))

    df_qpw = pd.DataFrame(qpw_res)
    df_qpw[df_qpw["job_id"].str.startswith("p")].to_csv(OUT / "qpwave_pairwise.tsv", sep="\t", index=False)
    df_qpw[df_qpw["job_id"].str.startswith("m")].to_csv(OUT / "qpwave_ranks.tsv", sep="\t", index=False)
    df_qpw[df_qpw["job_id"].str.startswith("i")].to_csv(OUT / "qpwave_tarrega_indiv.tsv", sep="\t", index=False)

    print("\n--- Key Pairwise qpWave Cladality Results (R22_highres, All SNPs vs Transversions) ---")
    sub_p = df_qpw[(df_qpw["job_id"].str.startswith("p")) & (df_qpw["right_set"] == "R22_highres")]
    for pops_k, grp in sub_p.groupby("left_pops", sort=False):
        ra = grp[grp["snp_mode"] == "all"].iloc[0]
        rt = grp[grp["snp_mode"] == "tv"].iloc[0]
        print(f"  {pops_k:42s} | ALL: chi2={ra['r0_chisq']:6.2f} p={ra['r0_p']:.4g} | TV: chi2={rt['r0_chisq']:6.2f} p={rt['r0_p']:.4g}")

    print("\n--- Multi-Group qpWave Rank Tests (R22_highres) ---")
    sub_m = df_qpw[(df_qpw["job_id"].str.startswith("m")) & (df_qpw["right_set"] == "R22_highres")]
    for _, r in sub_m.iterrows():
        r_str = " | ".join(f"r{k}:p={r[f'r{k}_p']:.3g}" for k in range(4) if f"r{k}_p" in r and pd.notna(r[f"r{k}_p"]))
        print(f"  {r['job_id']:48s} ({r['snp_mode']:3s}): {r_str}")

    # --- 2. Unified Rotating ADMIXTOOLS 8.0.2 qpAdm Across ALL Strata + Pool-vs-Split + Controls ---
    print("\n=== STAGE 2D: Official ADMIXTOOLS 8.0.2 Rotating qpAdm Modeling (All SNPs + TV Only) ===", flush=True)
    CORE_POOL = ["Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav"]
    targets_spec = [
        ("primary", "Tarrega_Iberian"),
        ("primary", "Tarrega_West"),
        ("nokin",   "Tarrega_West_noROQ7"),
        ("primary", "Erfurt_I14852"),
        ("bridge",  "Western_Bridge"),
        ("primary", "Erfurt_ME_core"),
        ("primary", "Erfurt_EU"),
        ("primary", "Norwich_1190"),
        ("pooled",  "Tarrega_Pooled"),
        ("pooled",  "Erfurt_ME_Pooled"),
        ("tech",    "Erfurt_EU_SG_3"),
        ("tech",    "Erfurt_EU_AG_3"),
    ]

    qpa_jobs = []
    aid = 0
    for ind_n, tgt in targets_spec:
        for sm in ("all", "tv"):
            # (A) Full rotating 2-way, 3-way, 4-way, and 5-way across CORE_POOL (unused sources rotated into R16_DEEP!)
            for k in (2, 3, 4, 5):
                for srcs in itertools.combinations(CORE_POOL, k):
                    unused = [s for s in CORE_POOL if s not in srcs]
                    aid += 1
                    qpa_jobs.append((f"c{aid:04d}", sm, ind_n, f"CORE_rot_{k}way", tgt, srcs, R16_DEEP + unused, True))

            # (B) East-Asian (+Han) models on R15_NOHAN (essential for Erfurt_EU ~3% East Asian signal!)
            for mname, srcs in [
                ("HAN_4way_LevItaSlaHan", ("Lebanon_Roman", "Italy_Medieval", "Poland_EarlySlav", "Han")),
                ("HAN_4way_LevIbeSlaHan", ("Lebanon_Roman", "Spain_LateAntiquity", "Poland_EarlySlav", "Han")),
                ("HAN_4way_LevIbeGuaHan", ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche", "Han")),
                ("HAN_4way_LevItaGuaHan", ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche", "Han")),
                ("HAN_5way_LevItaGuaSlaHan", ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche", "Poland_EarlySlav", "Han")),
                ("HAN_5way_LevIbeGuaSlaHan", ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav", "Han")),
            ]:
                aid += 1
                qpa_jobs.append((f"h{aid:04d}", sm, ind_n, mname, tgt, srcs, R15_NOHAN, True))

            # (C) Alternative Regional Proxy Sensitivity Suite (skipped for lean tech .ind)
            if ind_n != "tech":
                for mname, srcs, rset in [
                    ("ALT_3way_LevImpRomGua", ("Lebanon_Roman", "Italy_ImperialRoman", "Canary_Guanche"), R16_DEEP),
                    ("ALT_3way_LevNItaGua",   ("Lebanon_Roman", "Italy_North_EarlyMed", "Canary_Guanche"), R16_DEEP),
                    ("ALT_4way_LevNItaGuaSla",("Lebanon_Roman", "Italy_North_EarlyMed", "Canary_Guanche", "Poland_EarlySlav"), R16_DEEP),
                    ("ALT_4way_LevNItaSlaHan",("Lebanon_Roman", "Italy_North_EarlyMed", "Poland_EarlySlav", "Han"), R15_NOHAN),
                    ("ALT_4way_LevItaSaxGua", ("Lebanon_Roman", "Italy_Medieval", "Germany_Medieval_Saxon", "Canary_Guanche"), R16_DEEP),
                    ("ALT_3way_LevFrSGua",    ("Lebanon_Roman", "France_South_IA", "Canary_Guanche"), R16_DEEP),
                    ("ALT_3way_LevFrIGua",    ("Lebanon_Roman", "France_IA_GrandEst", "Canary_Guanche"), R16_DEEP),
                    ("ALT_3way_LevIbeBerb",   ("Lebanon_Roman", "Spain_LateAntiquity", "Algeria_Numidia_Berber"), R16_DEEP),
                    ("ALT_3way_LevItaBerb",   ("Lebanon_Roman", "Italy_Medieval", "Algeria_Numidia_Berber"), R16_DEEP),
                    ("ALT_3way_CanaanItaGua", ("Israel_MLBA", "Italy_Medieval", "Canary_Guanche"), R16_DEEP),
                    ("ALT_3way_CanaanIbeGua", ("Israel_MLBA", "Spain_LateAntiquity", "Canary_Guanche"), R16_DEEP),
                    ("ALT_4way_CanaanItaSlaHan", ("Israel_MLBA", "Italy_Medieval", "Poland_EarlySlav", "Han"), R15_NOHAN),
                ]:
                    aid += 1
                    qpa_jobs.append((f"s{aid:04d}", sm, ind_n, mname, tgt, srcs, rset, True))

            # (D) Fixed R16_DEEP canonical models across ALL targets for apples-to-apples weight comparison!
            for mname, srcs in [
                ("CANON_3way_LevIbeGua",    ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche")),
                ("CANON_3way_LevItaGua",    ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche")),
                ("CANON_4way_LevIbeGuaSla", ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav")),
                ("CANON_4way_LevItaGuaSla", ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche", "Poland_EarlySlav")),
                ("CANON_3way_LevItaSla",    ("Lebanon_Roman", "Italy_Medieval", "Poland_EarlySlav")),
            ]:
                aid += 1
                qpa_jobs.append((f"x{aid:04d}", sm, ind_n, mname, tgt, srcs, R16_DEEP, True))

            # (E) Strict allsnps: NO sensitivity on primary 5 strata
            if ind_n == "primary" and tgt != "Norwich_1190":
                for mname, srcs, rset in [
                    ("STRICT_3way_LevIbeGua",    ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche"), R16_DEEP),
                    ("STRICT_3way_LevItaGua",    ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche"), R16_DEEP),
                    ("STRICT_4way_LevItaSlaHan", ("Lebanon_Roman", "Italy_Medieval", "Poland_EarlySlav", "Han"), R15_NOHAN),
                    ("STRICT_5way_LevItaGuaSlaHan", ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche", "Poland_EarlySlav", "Han"), R15_NOHAN),
                ]:
                    aid += 1
                    qpa_jobs.append((f"n{aid:04d}", sm, ind_n, mname, tgt, srcs, rset, False))

    # Individual Tàrrega burials (7 high-coverage individuals)
    indiv_qpa_jobs = []
    for rq in ("ROQ4", "ROQ5", "ROQ7", "ROQ2", "ROQ3", "ROQ13", "ROQ1"):
        for sm in ("all", "tv"):
            for mname, srcs in [
                ("IND_2way_LevIta",      ("Lebanon_Roman", "Italy_Medieval")),
                ("IND_2way_LevIbe",      ("Lebanon_Roman", "Spain_LateAntiquity")),
                ("IND_3way_LevIbeGua",   ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche")),
                ("IND_3way_LevItaGua",   ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche")),
                ("IND_4way_LevIbeGuaSla",("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav")),
                ("IND_4way_LevItaGuaSla",("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche", "Poland_EarlySlav")),
            ]:
                aid += 1
                indiv_qpa_jobs.append((f"q{aid:04d}", sm, "indiv", mname, f"IND_{rq}", srcs, R16_DEEP, True))

    print(f"Dispatching {len(qpa_jobs)} stratum qpAdm + {len(indiv_qpa_jobs)} individual Tàrrega qpAdm runs across 12 workers...", flush=True)
    with ProcessPoolExecutor(max_workers=12) as ex:
        qpa_res = list(ex.map(run_qpadm_job, qpa_jobs))
        indiv_res = list(ex.map(run_qpadm_job, indiv_qpa_jobs))

    df_qpa = pd.DataFrame(qpa_res)
    df_qpa.to_csv(OUT / "qpadm_models.tsv", sep="\t", index=False)
    df_ind = pd.DataFrame(indiv_res)
    df_ind.to_csv(OUT / "qpadm_tarrega_indiv.tsv", sep="\t", index=False)

    print("\n--- Top Passing Feasible Rotating/Han Models Per Target (All SNPs) ---")
    for _, tgt in targets_spec:
        sub = df_qpa[(df_qpa["target"] == tgt) & (df_qpa["snp_mode"] == "all") & (df_qpa["feasible"]) & (df_qpa["p_value"] >= 0.01)].sort_values(["n_sources", "p_value"], ascending=[True, False])
        print(f"  Target: {tgt:20s} ({len(sub)} feasible p>=0.01; {(sub['p_value']>=0.05).sum()} with p>=0.05)")
        for _, r in sub.head(3).iterrows():
            wstr = " + ".join(f"{r[f'src{k+1}']}={r[f'w{k+1}']*100:.1f}±{r[f'se{k+1}']*100:.1f}%" for k in range(int(r["n_sources"])))
            print(f"    [{r['model_name']:24s}] p={r['p_value']:.4f} | {wstr}")

    print("\n--- Apples-to-Apples Canonical 3-Way (Lebanon_Roman + Spain_LateAntiquity + Canary_Guanche, R16_DEEP) ---")
    sub_c = df_qpa[(df_qpa["model_name"] == "CANON_3way_LevIbeGua") & (df_qpa["snp_mode"] == "all")]
    for _, r in sub_c.iterrows():
        print(f"  {r['target']:20s}: p={r['p_value']:.4f} | Lev={r['w1']*100:5.1f}±{r['se1']*100:4.1f}% | Ibe={r['w2']*100:5.1f}±{r['se2']*100:4.1f}% | Gua={r['w3']*100:5.1f}±{r['se3']*100:4.1f}%")

    print("\n--- Apples-to-Apples Canonical 5-Way (Lebanon_Roman + Italy_Medieval + Canary_Guanche + Poland_EarlySlav + Han, R15_NOHAN) ---")
    sub_c2 = df_qpa[(df_qpa["model_name"] == "HAN_5way_LevItaGuaSlaHan") & (df_qpa["snp_mode"] == "all")]
    for _, r in sub_c2.iterrows():
        print(f"  {r['target']:20s}: p={r['p_value']:.4f} | Lev={r['w1']*100:5.1f}±{r['se1']*100:4.1f}% | Ita={r['w2']*100:5.1f}±{r['se2']*100:4.1f}% | Gua={r['w3']*100:5.1f}±{r['se3']*100:4.1f}% | Slav={r['w4']*100:5.1f}±{r['se4']*100:4.1f}% | Han={r['w5']*100:4.1f}±{r['se5']*100:3.1f}%")

    print(f"\nStage 2 ADMIXTOOLS qpWave + rotating qpAdm completed in {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
