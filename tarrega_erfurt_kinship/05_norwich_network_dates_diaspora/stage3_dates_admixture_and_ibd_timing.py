#!/usr/bin/env python3
"""
Stage 3 of Study 5 (runs on geekom):
  Part 3A: Build unified ASCII EIGENSTRAT combining 467 public AADR v66.p1 genomes + 11 Tàrrega
           + CLEAN damage-masked 1190 CE Norwich (SB604, SB605, SB676 from Stage 1), and verify
           in official ADMIXTOOLS 8.0.2 qpWave/qpAdm that terminal damage masking eliminates
           AADR's -4.4% Norwich transition bias!
  Part 3B: Run official Moorjani Lab DATES v4010 (leave-one-chromosome-out jackknife, 28 yrs/gen)
           to date Slavic, East Asian, Levantine-European, and North African admixture pulses across
           Erfurt_EU, Erfurt_ME_core, Tarrega_West, Tarrega_Iberian, Tarrega_Pooled, Western_Bridge,
           and clean damage-masked Norwich_1190.
  Part 3C: Compute diploid ancIBD tract-length divergence demography & exponential-tail coalescence
           timing across the complete 6x6 medieval Jewish network (adjusting for 1190 CE Norwich).
"""
from __future__ import annotations

import collections
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
STUDY3_OUT = HERE.parent / "03_diploid_imputation_ancibd" / "outputs"

SHARED = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(HOME / "jewish-genetics/shared_public")))
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED / "aadr_cache")))
ROQ_NPZ = AADR_CACHE / "roquetes_11_called.npz"
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"
SNP_2M_FILE = SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"

ADMIX_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
DATES_BIN = HOME / "jewish-genetics" / "tools" / "DATES_v4010" / "bin"
ENV_TOOLS = os.environ.copy()
ENV_TOOLS["PATH"] = f"{DATES_BIN}:{ADMIX_BIN}:{ENV_TOOLS.get('PATH', '')}"

EIG_DIR = WORK / "eig_s5"
FS_DIR = WORK / "fstats_s5"
DATES_DIR = WORK / "dates_runs"
for d in (EIG_DIR, FS_DIR, DATES_DIR):
    d.mkdir(parents=True, exist_ok=True)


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


def build_clean_dataset():
    print("=== STAGE 3A: Building Clean Unified EIGENSTRAT (467 AADR + 11 Tàrrega + 6 Clean Norwich) ===", flush=True)
    t0 = time.time()
    unambig = {("A", "C"), ("C", "A"), ("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"), ("T", "G"), ("G", "T")}
    tv_pairs = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}
    cnt = collections.Counter()
    raw = []
    with SNP_2M_FILE.open() as f:
        for orig_i, line in enumerate(f):
            p = line.split()
            if len(p) < 6 or not p[1].isdigit():
                continue
            ch = int(p[1])
            if not (1 <= ch <= 22) or (p[4], p[5]) not in unambig:
                continue
            bp = int(p[3])
            cnt[(ch, bp)] += 1
            raw.append((orig_i, ch, float(p[2]), bp, p[4], p[5]))
    kept = [r for r in raw if cnt[(r[1], r[3])] == 1]
    keep_idx = np.array([r[0] for r in kept], dtype=np.int64)
    is_tv = np.array([(r[4], r[5]) in tv_pairs for r in kept], dtype=bool)

    sel = np.load(str(WORK / "aadr_selected_tgeno.npz"), allow_pickle=True)
    aadr_g = np.ascontiguousarray(unpack_tgeno_rows(sel["packed_mat"], int(sel["n_snp_2m"]))[:, keep_idx])
    aadr_gids = [str(x) for x in sel["genetic_id"]]
    aadr_sex = [str(x) for x in sel["sex"]]
    aadr_grp = [str(x) for x in sel["study4_group"]]

    roq = np.load(str(ROQ_NPZ), allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_g = roq["merged_geno"].astype(np.uint8)
    roq_sex = {"ROQ4": "M", "ROQ2": "M", "ROQ3": "F", "ROQ13": "F", "ROQ5": "F", "ROQ7": "M", "ROQ1": "M"}

    nor_path = WORK / "norwich6_clean_2m.npz"
    if not nor_path.exists():
        nor_path = HOME / "jewish-genetics" / "shared_public" / "derived_calls" / "norwich_prjeb55223" / "norwich6_clean_2m.npz"
    nor = np.load(str(nor_path), allow_pickle=True)
    nor_ids = [f"{str(x)}_CLEAN" for x in nor["genetic_id"]]
    nor_g = nor["geno"].astype(np.uint8)
    nor_sex = {"SB604.SG_CLEAN": "M", "SB605.SG_CLEAN": "F", "SB676.SG_CLEAN": "M",
               "SB696.SG_CLEAN": "F", "SB671.SG_CLEAN": "F", "SB606.SG_CLEAN": "F"}

    all_g = np.vstack([aadr_g, roq_g, nor_g])  # (484, 1,145,078)
    all_gids = aadr_gids + roq_ids + nor_ids
    all_sex = aadr_sex + [roq_sex.get(x, "U") for x in roq_ids] + [nor_sex.get(x, "U") for x in nor_ids]
    all_bg = aadr_grp + [f"Tar_{x}" for x in roq_ids] + [f"NorClean_{x}" for x in nor_ids]

    write_eigenstrat_ascii(all_g, EIG_DIR / "s5_all.eigenstratgeno")
    write_eigenstrat_ascii(all_g[:, is_tv], EIG_DIR / "s5_tv.eigenstratgeno")
    with (EIG_DIR / "s5_all.snp").open("w") as fa, (EIG_DIR / "s5_tv.snp").open("w") as ft:
        for i, (_, ch, gm, bp, a1, a2) in enumerate(kept):
            ln = f"S{i}\t{ch}\t{gm:.6f}\t{bp}\t{a1}\t{a2}\n"
            fa.write(ln)
            if is_tv[i]:
                ft.write(ln)

    def write_ind(path: Path, fn):
        with path.open("w") as f:
            for gid, sx, bg in zip(all_gids, all_sex, all_bg):
                f.write(f"{gid}\t{sx}\t{fn(gid, bg)}\n")

    def map_main(gid, bg):
        if gid in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if gid in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if gid in ("SB605.SG_CLEAN", "SB676.SG_CLEAN", "SB696.SG_CLEAN"): return "Norwich_clean"
        if gid == "SB696.SG_CLEAN": return "Norwich_SB696_clean"
        if bg == "Norwich_1190": return "Norwich_AADR_raw"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    def map_pooled(gid, bg):
        if gid in ("ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1"): return "Tarrega_Pooled"
        if gid in ("SB604.SG_CLEAN", "SB605.SG_CLEAN", "SB676.SG_CLEAN", "SB696.SG_CLEAN"): return "Norwich_clean4"
        if bg in ("Erfurt_ME_core", "Erfurt_I14852"): return "Erfurt_ME_Pooled"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    def map_bridge(gid, bg):
        if gid in ("ROQ4", "ROQ5", "ROQ7", "I14852.AG.TW"): return "Western_Bridge"
        if gid in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if gid in ("SB605.SG_CLEAN", "SB676.SG_CLEAN", "SB696.SG_CLEAN"): return "Norwich_clean"
        if bg == "Erfurt_EU_AG_rep": return "Ignore"
        if bg in ("Erfurt_EU_SG", "Erfurt_EU_AG"): return "Erfurt_EU"
        return bg

    write_ind(EIG_DIR / "main.ind", map_main)
    write_ind(EIG_DIR / "pooled.ind", map_pooled)
    write_ind(EIG_DIR / "bridge.ind", map_bridge)

    # Convert main/pooled/bridge to PACKEDANCESTRYMAP once for fast DATES v4010!
    for iname in ("main", "pooled", "bridge"):
        par = EIG_DIR / f"conv_{iname}.par"
        par.write_text(
            f"genotypename: {EIG_DIR / 's5_all.eigenstratgeno'}\n"
            f"snpname: {EIG_DIR / 's5_all.snp'}\n"
            f"indivname: {EIG_DIR / (iname + '.ind')}\n"
            f"outputformat: PACKEDANCESTRYMAP\n"
            f"genotypeoutname: {EIG_DIR / (iname + '.packed.geno')}\n"
            f"snpoutname: {EIG_DIR / (iname + '.packed.snp')}\n"
            f"indivoutname: {EIG_DIR / (iname + '.packed.ind')}\n"
        )
        subprocess.run([str(ADMIX_BIN / "convertf"), "-p", str(par)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, env=ENV_TOOLS)
    print(f"Built EIGENSTRAT + PACKEDANCESTRYMAP in {time.time()-t0:.1f}s.", flush=True)


def run_clean_norwich_admixtools():
    """Verify Gate 1: clean damage-masked Norwich_clean eliminates AADR's -4.4% transition bias in qpWave & qpAdm!"""
    print("\n=== STAGE 3B: Clean Damage-Masked Norwich_1190 Official ADMIXTOOLS 8.0.2 qpWave & qpAdm ===", flush=True)
    R16 = [
        "Mbuti", "Han", "Papuan", "Karitiana",
        "Russia_UstIshim", "Russia_Kostenki", "Ethiopia_Mota",
        "Morocco_Iberomaurusian", "Morocco_EN", "Israel_Natufian",
        "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Luxembourg_Loschbour", "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ]
    R22 = R16 + ["Lebanon_Roman", "Italy_Medieval", "Spain_LateAntiquity", "France_IA_GrandEst", "Canary_Guanche", "Poland_EarlySlav"]
    POPS = R22 + ["France_South_IA", "Italy_North_EarlyMed", "Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_clean", "Norwich_AADR_raw"]

    # Precompute 2 lean qpfstats (all & tv) in parallel!
    def _fs(sm):
        pfx = "s5_all" if sm == "all" else "s5_tv"
        pl = FS_DIR / f"nor_{sm}.pops"; pl.write_text("\n".join(POPS) + "\n")
        out_f = FS_DIR / f"nor_{sm}.fstats"
        par = FS_DIR / f"nor_{sm}.par"
        par.write_text(
            f"genotypename: {EIG_DIR / (pfx + '.eigenstratgeno')}\n"
            f"snpname: {EIG_DIR / (pfx + '.snp')}\n"
            f"indivname: {EIG_DIR / 'main.ind'}\n"
            f"poplistname: {pl}\n"
            f"fstatsoutname: {out_f}\n"
            f"allsnps: YES\n"
            f"inbreed: NO\n"
        )
        subprocess.run([str(ADMIX_BIN / "qpfstats"), "-p", str(par)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, env=ENV_TOOLS)
        return sm

    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(_fs, ["all", "tv"]))

    rows = []
    # Pairwise qpWave comparing Norwich_clean vs Norwich_AADR_raw and all 5 strata!
    for peer in ("Norwich_AADR_raw", "Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU"):
        for sm in ("all", "tv"):
            for rname, rlist in [("R16_deep", R16), ("R22_highres", R22)]:
                wd = FS_DIR / f"qpw_{peer}_{sm}_{rname}"; wd.mkdir(exist_ok=True)
                (wd / "l.txt").write_text(f"Norwich_clean\n{peer}\n")
                (wd / "r.txt").write_text("\n".join(rlist) + "\n")
                (wd / "p.txt").write_text(f"fstatsname: {FS_DIR / f'nor_{sm}.fstats'}\npopleft: {wd/'l.txt'}\npopright: {wd/'r.txt'}\n")
                res = subprocess.run([str(ADMIX_BIN / "qpWave"), "-p", str(wd / "p.txt")], capture_output=True, text=True, env=ENV_TOOLS)
                m = re.search(r"f4rank:\s*0\s+dof:\s*(\d+)\s+chisq:\s*([0-9.eE+-]+)\s+tail:\s*([0-9.eE+-]+)", res.stdout)
                rows.append({
                    "tool": "qpWave", "snp_mode": sm, "model": rname, "target": "Norwich_clean",
                    "other_or_sources": peer, "dof": int(m.group(1)) if m else -1,
                    "chisq": round(float(m.group(2)), 2) if m else np.nan,
                    "p_value": float(m.group(3)) if m else np.nan, "weights": "", "ses": "",
                })

    # Clean Norwich_clean vs Norwich_AADR_raw qpAdm!
    for tgt in ("Norwich_clean", "Norwich_AADR_raw"):
        for sm in ("all", "tv"):
            for mname, srcs in [
                ("3way_LevIbeGua", ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche")),
                ("3way_LevItaGua", ("Lebanon_Roman", "Italy_Medieval", "Canary_Guanche")),
                ("3way_LevFrIGua", ("Lebanon_Roman", "France_IA_GrandEst", "Canary_Guanche")),
                ("3way_LevFrSGua", ("Lebanon_Roman", "France_South_IA", "Canary_Guanche")),
                ("3way_LevNItaGua", ("Lebanon_Roman", "Italy_North_EarlyMed", "Canary_Guanche")),
                ("4way_LevIbeGuaSla", ("Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche", "Poland_EarlySlav")),
                ("2way_LevFrI", ("Lebanon_Roman", "France_IA_GrandEst")),
                ("2way_LevIta", ("Lebanon_Roman", "Italy_Medieval")),
            ]:
                wd = FS_DIR / f"qpa_{tgt}_{mname}_{sm}"; wd.mkdir(exist_ok=True)
                (wd / "l.txt").write_text("\n".join([tgt] + list(srcs)) + "\n")
                (wd / "r.txt").write_text("\n".join(R16) + "\n")
                (wd / "p.txt").write_text(f"fstatsname: {FS_DIR / f'nor_{sm}.fstats'}\npopleft: {wd/'l.txt'}\npopright: {wd/'r.txt'}\n")
                res = subprocess.run([str(ADMIX_BIN / "qpAdm"), "-p", str(wd / "p.txt")], capture_output=True, text=True, env=ENV_TOOLS)
                txt = res.stdout
                mc = re.search(r"best coefficients:\s+([^\n]+)", txt)
                ms = re.search(r"std\. errors:\s+([^\n]+)", txt)
                zp = "0" * len(srcs)
                mf = re.search(rf"^\s*{zp}\s+0\s+(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)", txt, flags=re.M)
                rows.append({
                    "tool": "qpAdm", "snp_mode": sm, "model": mname, "target": tgt,
                    "other_or_sources": ",".join(srcs),
                    "dof": int(mf.group(1)) if mf else -1,
                    "chisq": round(float(mf.group(2)), 2) if mf else np.nan,
                    "p_value": float(mf.group(3)) if mf else np.nan,
                    "weights": ",".join(mc.group(1).split()) if mc else "",
                    "ses": ",".join(ms.group(1).split()) if ms else "",
                })
    df_n = pd.DataFrame(rows)
    df_n.to_csv(OUT / "norwich_clean_qpwave_qpadm.tsv", sep="\t", index=False)
    print(df_n[df_n["tool"] == "qpWave"].to_string(index=False))
    print("\nClean Norwich_clean vs AADR_raw qpAdm:")
    print(df_n[(df_n["tool"] == "qpAdm") & (df_n["model"].isin(["3way_LevIbeGua", "3way_LevItaGua", "3way_LevFrIGua", "3way_LevFrSGua", "4way_LevIbeGuaSla"]))].to_string(index=False))


def _run_one_dates(job: tuple) -> dict:
    run_id, ind_name, src1, src2, target, site_ce, notes = job
    wdir = DATES_DIR / run_id
    wdir.mkdir(parents=True, exist_ok=True)
    out_dir = wdir / "out"
    out_dir.mkdir(exist_ok=True)
    admix_f = wdir / "admix.txt"
    admix_f.write_text(f"{src1}\t{src2}\t{target}\t{out_dir}\n")
    par_f = wdir / "par.dates"
    par_f.write_text(
        f"genotypename: {EIG_DIR / (ind_name + '.packed.geno')}\n"
        f"snpname: {EIG_DIR / (ind_name + '.packed.snp')}\n"
        f"indivname: {EIG_DIR / (ind_name + '.packed.ind')}\n"
        f"admixlist: {admix_f}\n"
        f"binsize: 0.001\n"
        f"maxdis: 1.0\n"
        f"seed: 77\n"
        f"jackknife: YES\n"
        f"qbin: 10\n"
        f"runfit: YES\n"
        f"afffit: YES\n"
        f"lovalfit: 0.45\n"
        f"chithresh: 0.0\n"
        f"mincount: 1\n"
        f"minparentcount: 1\n"
        f"numchrom: 22\n"
    )
    res = subprocess.run([str(DATES_BIN / "dates"), "-p", str(par_f)], cwd=str(wdir), capture_output=True, text=True, env=ENV_TOOLS)
    jout = out_dir / f"{target}.jout"
    fitf = out_dir / f"{target}.fit"
    mean_g = se_g = z_g = nrmsd = np.nan
    status = "OK"
    if jout.exists():
        # Parse jout: typically has a header or single row: <pop> <mean> <se> <Z> <nrmsd> OR <mean> <se> <Z> <nrmsd>
        lines = [ln.strip() for ln in jout.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
        for ln in reversed(lines):
            toks = ln.split()
            nums = []
            for tk in toks:
                try:
                    nums.append(float(tk))
                except ValueError:
                    pass
            if len(nums) >= 4:
                mean_g, se_g, z_g, nrmsd = nums[0], nums[1], nums[2], nums[3]
                break
            elif len(nums) == 3:
                mean_g, se_g, z_g = nums[0], nums[1], nums[2]
                break
    else:
        status = f"NO_JOUT_rc{res.returncode}"

    # Also save compact binned curve if .fit exists (for Figure 2!)
    if fitf.exists():
        shutil.copy2(fitf, DATES_DIR / f"{run_id}.fit")

    ce_mean = round(site_ce - 28.0 * mean_g, 0) if np.isfinite(mean_g) else np.nan
    ce_lo = round(site_ce - 28.0 * (mean_g + 1.96 * se_g), 0) if (np.isfinite(mean_g) and np.isfinite(se_g)) else np.nan
    ce_hi = round(site_ce - 28.0 * (mean_g - 1.96 * se_g), 0) if (np.isfinite(mean_g) and np.isfinite(se_g)) else np.nan
    return {
        "run_id": run_id, "target": target, "site_ce": site_ce,
        "source1": src1, "source2": src2,
        "mean_gen": round(mean_g, 2) if np.isfinite(mean_g) else np.nan,
        "se_gen": round(se_g, 2) if np.isfinite(se_g) else np.nan,
        "z_score": round(z_g, 2) if np.isfinite(z_g) else np.nan,
        "nrmsd": round(nrmsd, 4) if np.isfinite(nrmsd) else np.nan,
        "est_year_ce": ce_mean, "ci95_lo_ce": ce_lo, "ci95_hi_ce": ce_hi,
        "status": status, "notes": notes,
    }


def run_dates_v4010_suite():
    print("\n=== STAGE 3C: Official Moorjani Lab DATES v4010 Admixture Dating Across All Strata ===", flush=True)
    jobs = [
        # 1. Gate 3 & Slavic/Central-European admixture timing in Erfurt_EU + negative controls!
        ("ErfEU_Slav_vs_ErfME",   "main",   "Erfurt_ME_core", "Poland_EarlySlav", "Erfurt_EU", 1350, "Primary Slavic pulse in Erfurt_EU (vs Erfurt_ME)"),
        ("ErfEU_Slav_vs_LebRom",  "main",   "Lebanon_Roman",  "Poland_EarlySlav", "Erfurt_EU", 1350, "Slavic/Eur pulse in Erfurt_EU (vs Lebanon_Roman)"),
        ("ErfEU_Slav_vs_ItaMed",  "main",   "Italy_Medieval", "Poland_EarlySlav", "Erfurt_EU", 1350, "Slavic pulse in Erfurt_EU (vs Italy_Medieval)"),
        ("ErfEU_Sax_vs_ErfME",    "main",   "Erfurt_ME_core", "Germany_Medieval_Saxon", "Erfurt_EU", 1350, "Germanic/Northern proxy in Erfurt_EU"),
        ("ErfEU_Han_vs_ErfME",    "main",   "Erfurt_ME_core", "Han",              "Erfurt_EU", 1350, "3% East Asian pulse test in Erfurt_EU"),
        ("ErfEU_Han_vs_ItaMed",   "main",   "Italy_Medieval", "Han",              "Erfurt_EU", 1350, "3% East Asian pulse test (vs Italy_Medieval)"),
        # Negative-control Slavic tests on Erfurt_ME_core & Tarrega
        ("CTRL_ErfME_Slav",       "main",   "Lebanon_Roman",  "Poland_EarlySlav", "Erfurt_ME_core", 1350, "Levant-Northern Eur decay in Erfurt_ME_core"),
        ("CTRL_TarIbe_Slav",      "main",   "Lebanon_Roman",  "Poland_EarlySlav", "Tarrega_Iberian", 1348, "Control: Levant-Slav in Tarrega_Iberian"),
        # 2. Levantine-Mediterranean formation date across all strata!
        ("ErfME_Lev_SpainLA",     "main",   "Lebanon_Roman",  "Spain_LateAntiquity", "Erfurt_ME_core", 1350, "Levantine-WestEur formation in Erfurt_ME_core"),
        ("TarW_Lev_SpainLA",      "main",   "Lebanon_Roman",  "Spain_LateAntiquity", "Tarrega_West", 1348, "Levantine-WestEur formation in Tarrega_West"),
        ("TarIbe_Lev_SpainLA",    "main",   "Lebanon_Roman",  "Spain_LateAntiquity", "Tarrega_Iberian", 1348, "Levantine-Iberian formation in Tarrega_Iberian"),
        ("TarPool_Lev_SpainLA",   "pooled", "Lebanon_Roman",  "Spain_LateAntiquity", "Tarrega_Pooled", 1348, "Levantine-Iberian formation in Tarrega_Pooled"),
        ("Bridge_Lev_SpainLA",    "bridge", "Lebanon_Roman",  "Spain_LateAntiquity", "Western_Bridge", 1348, "Levantine-WestEur formation in Western_Bridge"),
        ("NorClean_Lev_SpainLA",  "main",   "Lebanon_Roman",  "Spain_LateAntiquity", "Norwich_clean", 1190, "Levantine-WestEur formation in Norwich 1190"),
        ("ErfME_Lev_FrIA",        "main",   "Lebanon_Roman",  "France_IA_GrandEst",  "Erfurt_ME_core", 1350, "Levantine-FrenchIA formation in Erfurt_ME_core"),
        ("TarIbe_Lev_FrIA",       "main",   "Lebanon_Roman",  "France_IA_GrandEst",  "Tarrega_Iberian", 1348, "Levantine-FrenchIA formation in Tarrega_Iberian"),
        ("NorClean_Lev_FrIA",     "main",   "Lebanon_Roman",  "France_IA_GrandEst",  "Norwich_clean", 1190, "Levantine-FrenchIA formation in Norwich 1190"),
        ("ErfME_Canaan_SicIA",    "main",   "Israel_MLBA",    "Italy_Sicily_IA",     "Erfurt_ME_core", 1350, "Canaanite-SicilyIA formation in Erfurt_ME_core"),
        ("TarIbe_Canaan_SicIA",   "main",   "Israel_MLBA",    "Italy_Sicily_IA",     "Tarrega_Iberian", 1348, "Canaanite-SicilyIA formation in Tarrega_Iberian"),
        # 3. North African admixture date across Tarrega_Iberian, Tarrega_West, Erfurt_ME_core, Norwich_clean!
        ("TarIbe_NAf_vs_SpainLA", "main",   "Spain_LateAntiquity", "Canary_Guanche", "Tarrega_Iberian", 1348, "North African pulse in Tarrega_Iberian (vs SpainLA)"),
        ("TarW_NAf_vs_SpainLA",   "main",   "Spain_LateAntiquity", "Canary_Guanche", "Tarrega_West", 1348, "North African pulse in Tarrega_West (vs SpainLA)"),
        ("TarPool_NAf_vs_SpainLA","pooled", "Spain_LateAntiquity", "Canary_Guanche", "Tarrega_Pooled", 1348, "North African pulse in Tarrega_Pooled (vs SpainLA)"),
        ("ErfME_NAf_vs_SpainLA",  "main",   "Spain_LateAntiquity", "Canary_Guanche", "Erfurt_ME_core", 1350, "North African pulse in Erfurt_ME_core (vs SpainLA)"),
        ("NorClean_NAf_vs_SpainLA","main",  "Spain_LateAntiquity", "Canary_Guanche", "Norwich_clean", 1190, "North African pulse in Norwich_clean (vs SpainLA)"),
        ("TarIbe_NAf_vs_LebRom",  "main",   "Lebanon_Roman",       "Canary_Guanche", "Tarrega_Iberian", 1348, "North African pulse in Tarrega_Iberian (vs LebRom)"),
        ("TarPool_NAf_vs_LebRom", "pooled", "Lebanon_Roman",       "Canary_Guanche", "Tarrega_Pooled", 1348, "North African pulse in Tarrega_Pooled (vs LebRom)"),
        ("ErfME_NAf_vs_LebRom",   "main",   "Lebanon_Roman",       "Canary_Guanche", "Erfurt_ME_core", 1350, "North African pulse in Erfurt_ME_core (vs LebRom)"),
    ]
    print(f"Dispatching {len(jobs)} official DATES v4010 runs across 12 workers...", flush=True)
    with ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(_run_one_dates, jobs))
    df_d = pd.DataFrame(res)
    df_d.to_csv(OUT / "dates_v4010_results.tsv", sep="\t", index=False)
    print(df_d[["run_id", "target", "source1", "source2", "mean_gen", "se_gen", "z_score", "nrmsd", "est_year_ce", "status"]].to_string(index=False))


def run_ibd_divergence_timing():
    """Part 3D: Exponential-tail coalescence time & length spectra across the 6x6 medieval Jewish network."""
    print("\n=== STAGE 3D: 6x6 Medieval Jewish IBD Tract-Length Divergence Demography ===", flush=True)
    s3_seg = pd.read_csv(STUDY3_OUT / "ancibd_segments.tsv", sep="\t")
    nor_seg = pd.read_csv(OUT / "ancibd_norwich_segments.tsv", sep="\t")
    if "length_cm" not in nor_seg.columns and "lengthM" in nor_seg.columns:
        nor_seg["length_cm"] = nor_seg["lengthM"].astype(float) * 100.0
    all_seg = pd.concat([s3_seg[["iid1", "iid2", "length_cm"]], nor_seg[["iid1", "iid2", "length_cm"]]], ignore_index=True)

    s3_p = pd.read_csv(STUDY3_OUT / "ancibd_pair_summary.tsv", sep="\t")
    c3 = {}
    for _, r in s3_p.iterrows():
        c3[r["iid1"]] = r["cohort1"]; c3[r["iid2"]] = r["cohort2"]

    def get_st(s):
        if s in ("ROQ4", "ROQ5", "ROQ7"): return "Tarrega_West"
        if s in ("ROQ2", "ROQ3", "ROQ13"): return "Tarrega_Iberian"
        if s == "ROQ1": return "Tarrega_ROQ1"
        if s == "I14852.AG.TW": return "Erfurt_I14852"
        if s in ("SB604.SG", "SB605.SG", "SB676.SG", "SB696.SG"): return "Norwich_1190"
        if s in ("SB606.SG", "SB671.SG", "I14852.AG"): return "Ignore"
        return "Erfurt_ME_core" if c3.get(s) == "Erfurt_ME" else "Erfurt_EU"

    close_kin = {
        tuple(sorted(("I14904.AG", "I13869.AG"))),
        tuple(sorted(("I14850.AG", "I14853.AG"))),
        tuple(sorted(("ROQ7", "I14852.AG.TW"))),
        tuple(sorted(("ROQ2", "ROQ13"))),
    }
    all_seg["st1"] = all_seg["iid1"].map(get_st)
    all_seg["st2"] = all_seg["iid2"].map(get_st)
    all_seg["pk"] = [tuple(sorted((a, b))) for a, b in zip(all_seg["iid1"], all_seg["iid2"])]
    all_seg = all_seg[(all_seg["st1"] != "Ignore") & (all_seg["st2"] != "Ignore") & (~all_seg["pk"].isin(close_kin)) & (all_seg["length_cm"] >= 8.0)].copy()

    # For exponential tract lengths L >= L0: E[L - L0] = 100 / (2 * T_tot) -> T_coal_avg = 50 / (mean_L - L0)
    # Note: for cross-site pairs involving Norwich (1190 CE vs 1348/1350 CE, delta = 158 yrs ~ 5.6 gen),
    # total meiosis path = 2*T_before_1190 + 5.6 -> T_before_1190 = (100 / (mean_L - L0) - 5.6) / 2!
    rng = np.random.default_rng(2026)
    strata = ["Tarrega_Iberian", "Tarrega_West", "Erfurt_I14852", "Erfurt_ME_core", "Erfurt_EU", "Norwich_1190"]
    rows = []
    for i, a in enumerate(strata):
        for j in range(i, len(strata)):
            b = strata[j]
            m = ((all_seg["st1"] == a) & (all_seg["st2"] == b)) | ((all_seg["st1"] == b) & (all_seg["st2"] == a))
            lens = all_seg.loc[m, "length_cm"].values.astype(np.float64)
            if len(lens) < 5:
                continue
            mean_l = float(np.mean(lens))
            med_l = float(np.median(lens))
            delta_g = 5.64 if (("Norwich" in a) ^ ("Norwich" in b)) else 0.0
            # Mean meiosis distance M = 100 / (mean_L - 8.0); T_before_older_site = (M - delta_g) / 2
            M_est = 100.0 / max(0.5, mean_l - 8.0)
            t_gen = max(1.0, (M_est - delta_g) / 2.0)
            # Bootstrap 95% CI on mean_L and T_gen
            bs_t = []
            for _ in range(2000):
                samp = rng.choice(lens, size=len(lens), replace=True)
                mb = 100.0 / max(0.5, float(np.mean(samp)) - 8.0)
                bs_t.append(max(1.0, (mb - delta_g) / 2.0))
            t_lo, t_hi = float(np.percentile(bs_t, 2.5)), float(np.percentile(bs_t, 97.5))
            ref_ce = 1190 if ("Norwich" in a or "Norwich" in b) else 1350
            rows.append({
                "stratum_A": a, "stratum_B": b, "n_segs_ge8": len(lens),
                "mean_len_cm": round(mean_l, 2), "median_len_cm": round(med_l, 2),
                "frac_ge12": round(float(np.mean(lens >= 12.0)), 3),
                "frac_ge16": round(float(np.mean(lens >= 16.0)), 3),
                "frac_ge20": round(float(np.mean(lens >= 20.0)), 3),
                "t_coal_gen_before_older": round(t_gen, 1),
                "t_ci_lo_gen": round(t_lo, 1), "t_ci_hi_gen": round(t_hi, 1),
                "ref_site_ce": ref_ce,
                "est_coal_year_ce": round(ref_ce - 28.0 * t_gen, 0),
            })
    df_t = pd.DataFrame(rows)
    df_t.to_csv(OUT / "ibd_divergence_timing.tsv", sep="\t", index=False)
    print(df_t.to_string(index=False))


def main():
    t0 = time.time()
    build_clean_dataset()
    run_clean_norwich_admixtools()
    run_dates_v4010_suite()
    run_ibd_divergence_timing()
    print(f"\nStage 3 completed cleanly in {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
