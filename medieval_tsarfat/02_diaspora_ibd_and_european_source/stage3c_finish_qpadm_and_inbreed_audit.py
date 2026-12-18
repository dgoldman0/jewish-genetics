#!/usr/bin/env python3
"""
Medieval Tsarfat Study 2 — Stage 3c (Module 2C qpAdm completion & inbreed:YES audit):
Reuses the 5 already-computed .fstats matrices on geekom (ind_i14852_{all,tv},
ind_roq4_tv, ind_tsar5_{all,tv}), precomputes split P<=31 full-rank qpfstats matrices
for ind_roq4_all (avoiding the P=45 M=990 > 710-block covariance rank deficiency) plus
R12_multi (n>=2 outgroups) inbreed:YES sensitivity matrices, and runs all official
ADMIXTOOLS 8.0.2 competitive rotating qpAdm models.

Scaling check: P <= 31 => M <= 465 << 710 jackknife blocks (~3-7 min wall-clock, ~2-3 GB RAM/proc).
"""
from __future__ import annotations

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
for d in (OUT, FS_DIR, RUN_DIR):
    d.mkdir(parents=True, exist_ok=True)

ADMIX_BIN = HOME / "jewish-genetics/tools/mamba_bio/bin"
QPFSTATS = str(ADMIX_BIN / "qpfstats")
QPADM = str(ADMIX_BIN / "qpAdm")
ENV_ADMIX = os.environ.copy()
ENV_ADMIX["PATH"] = f"{ADMIX_BIN}:{ENV_ADMIX.get('PATH', '')}"


def precompute_fstats(job: tuple) -> tuple[str, float]:
    tag, snp_mode, ind_name, pop_list, inbreed_flag = job
    out_fs = FS_DIR / f"{tag}.fstats"
    if out_fs.exists() and out_fs.stat().st_size > 1_000_000:
        return tag, 0.0
    t0 = time.time()
    pfx = "mod2c_all" if snp_mode == "all" else "mod2c_tv"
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
        f"inbreed:       {'YES' if inbreed_flag else 'NO'}\n"
    )
    res = subprocess.run([QPFSTATS, "-p", str(par_f)], capture_output=True, text=True, env=ENV_ADMIX, check=False)
    if res.returncode != 0 or not out_fs.exists():
        raise RuntimeError(f"qpfstats failed for {tag} (P={len(pop_list)}):\n{res.stdout[-800:]}\n{res.stderr[-800:]}")
    return tag, time.time() - t0


def run_qpadm_job(job: tuple) -> dict:
    job_id, grid_name, snp_mode, fs_tag, inbreed_lbl, model_name, target, sources, right_pops = job
    wdir = RUN_DIR / f"qpa_{job_id}"
    wdir.mkdir(parents=True, exist_ok=True)
    left_f = wdir / "left.txt"
    right_f = wdir / "right.txt"
    par_f = wdir / "par.txt"
    left_f.write_text("\n".join([target] + list(sources)) + "\n")
    right_f.write_text("\n".join(right_pops) + "\n")

    fs_path = FS_DIR / f"{fs_tag}.fstats"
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
        "job_id": job_id, "grid": grid_name, "snp_mode": snp_mode, "inbreed_mode": inbreed_lbl,
        "model_name": model_name, "target": target, "sources": ",".join(sources),
        "n_sources": len(sources), "n_right": len(right_pops),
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
    print("=== Study 2 Stage 3c: Split P<=31 qpfstats + Full Rotating qpAdm + inbreed:YES Audit ===", flush=True)

    R16_DEEP = [
        "Mbuti", "Han", "Papuan", "Karitiana",
        "Russia_UstIshim", "Russia_Kostenki", "Ethiopia_Mota",
        "Morocco_Iberomaurusian", "Morocco_EN", "Israel_Natufian",
        "Turkey_N", "Iran_GanjDareh_N", "Georgia_Kotias",
        "Luxembourg_Loschbour", "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ]
    R12_MULTI = [p for p in R16_DEEP if p not in ("Russia_UstIshim", "Russia_Kostenki", "Ethiopia_Mota", "Luxembourg_Loschbour")]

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
    EURO_SG_ROT = [
        "Belgium_HighMed_SG",
        "England_Saxon_SG",
        "France_GrandEst_LA_SG",
        "Germany_Bavaria_EarlyMed_SG",
        "Spain_LA_Christian_SG",
        "Italy_Lazio_LA_SG",
        "Italy_Lazio_Med_SG",
    ]

    # Verify the 5 cached .fstats exist from Stage 3b
    for cached in ("ind_i14852_all", "ind_i14852_tv", "ind_roq4_tv", "ind_tsar5_all", "ind_tsar5_tv"):
        p = FS_DIR / f"{cached}.fstats"
        assert p.exists() and p.stat().st_size > 1_000_000, f"Missing cached fstats {p}"
        print(f"  Reusing cached: {cached}.fstats ({p.stat().st_size / 1e6:.1f} MB)", flush=True)

    # Compute ONLY the split P<=31 matrices needed for Tsarfat_4_ROQ (all) + R12_MULTI inbreed:YES vs NO sensitivity
    new_fs_jobs = [
        ("ind_roq4_AG_all", "all", "ind_roq4",
         R16_DEEP + ["Lebanon_Roman", "Israel_MLBA_AG", "Canary_Guanche"] + EURO_AG_ROT + ["Tsarfat_4_ROQ"], False),  # P=30
        ("ind_roq4_SG_all", "all", "ind_roq4",
         R16_DEEP + ["Lebanon_Roman", "Canary_Guanche"] + EURO_SG_ROT + ["Tsarfat_4_ROQ"], False),  # P=26
        ("ind_roq4_AGext1_all", "all", "ind_roq4",
         R16_DEEP + ["Lebanon_Roman", "Canary_Guanche"] + EURO_AG_ROT + ["Italy_Lazio_EarlyMed_AG", "Italy_Piedmont_Lomb1_AG", "Tsarfat_4_ROQ"], False),  # P=31
        ("ind_roq4_AGext2_all", "all", "ind_roq4",
         R16_DEEP + ["Lebanon_Roman", "Canary_Guanche"] + EURO_AG_ROT + ["Spain_Medieval_AG", "Spain_Andalusia_LA_AG", "Tsarfat_4_ROQ"], False),  # P=31
        ("ind_r12_AG_inbYES_all", "all", "ind_roq4",
         R12_MULTI + ["Lebanon_Roman", "Canary_Guanche"] + EURO_AG_ROT + ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"], True),  # P=27
        ("ind_r12_AG_inbYES_tv", "tv", "ind_roq4",
         R12_MULTI + ["Lebanon_Roman", "Canary_Guanche"] + EURO_AG_ROT + ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Norwich_1190"], True),  # P=28
        ("ind_r12_AG_inbNO_all", "all", "ind_roq4",
         R12_MULTI + ["Lebanon_Roman", "Canary_Guanche"] + EURO_AG_ROT + ["Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"], False),  # P=27
    ]
    print(f"Precomputing {len(new_fs_jobs)} split P<=31 qpfstats matrices in parallel...", flush=True)
    t_fs = time.time()
    with ProcessPoolExecutor(max_workers=7) as ex:
        for tag, dt in ex.map(precompute_fstats, new_fs_jobs):
            print(f"  qpfstats OK: {tag:24s} ({dt:.1f}s)", flush=True)
    print(f"All split qpfstats ready in {time.time() - t_fs:.1f}s.", flush=True)

    # Assemble all official rotating qpAdm jobs
    qpa_jobs = []
    jid = 0

    def add_job(grid, sm, fs_tag, inb_lbl, mname, tgt, srcs, rlist):
        nonlocal jid
        jid += 1
        qpa_jobs.append((f"{jid:04d}", grid, sm, fs_tag, inb_lbl, mname, tgt, srcs, rlist))

    def get_fs_tag(tgt: str, sm: str, kind: str) -> str:
        # Ashkenaz_ErfME & Sepharad_TarIbe are in ind_i14852_{all,tv}; Tsarfat_5 in ind_tsar5_{all,tv};
        # Tsarfat_4_ROQ (tv) & Norwich_1190 (tv) in ind_roq4_tv; Tsarfat_4_ROQ (all) in split matrices!
        if tgt == "Tsarfat_4_ROQ" and sm == "all":
            if kind == "AG":
                return "ind_roq4_AG_all"
            if kind == "SG":
                return "ind_roq4_SG_all"
            if kind == "AGext1":
                return "ind_roq4_AGext1_all"
            if kind == "AGext2":
                return "ind_roq4_AGext2_all"
        if tgt in ("Tsarfat_4_ROQ", "Norwich_1190") and sm == "tv":
            return "ind_roq4_tv"
        if tgt == "Tsarfat_5":
            return f"ind_tsar5_{sm}"
        return f"ind_i14852_{sm}"

    target_specs = [
        ("Tsarfat_4_ROQ", ["all", "tv"]),
        ("Tsarfat_4_I14852", ["all", "tv"]),
        ("Tsarfat_5", ["all", "tv"]),
        ("Ashkenaz_ErfME", ["all", "tv"]),
        ("Sepharad_TarIbe", ["all", "tv"]),
        ("Norwich_1190", ["tv"]),
    ]

    for tgt, sms in target_specs:
        for sm in sms:
            fs_ag = get_fs_tag(tgt, sm, "AG")
            fs_sg = get_fs_tag(tgt, sm, "SG")
            for e in EURO_AG_ROT:
                r_rot = R16_DEEP + [x for x in EURO_AG_ROT if x != e]
                add_job("AG_rot_LebRom", sm, fs_ag, "R16_inbreed_NO", f"rotAG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot)
                add_job("AG_baseR16_LebRom", sm, fs_ag, "R16_inbreed_NO", f"baseR16_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], R16_DEEP)
                if tgt in ("Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"):
                    add_job("AG_rot_IsrMLBA", sm, fs_ag, "R16_inbreed_NO", f"rotAG_Isr_{e}", tgt, ["Israel_MLBA_AG", e, "Canary_Guanche"], r_rot)

            for e_ext, excl, kind in [
                ("Italy_Lazio_EarlyMed_AG", {"Italy_Tuscany_EarlyMed_AG"}, "AGext1"),
                ("Italy_Piedmont_Lomb1_AG", {"Italy_Piedmont_Lomb2_AG"}, "AGext1"),
                ("Spain_Medieval_AG", {"Spain_Catalonia_LA_AG"}, "AGext2"),
                ("Spain_Andalusia_LA_AG", {"Spain_Catalonia_LA_AG"}, "AGext2"),
            ]:
                fs_ex = get_fs_tag(tgt, sm, kind)
                r_rot = R16_DEEP + [x for x in EURO_AG_ROT if x not in excl]
                add_job("AG_rot_extra", sm, fs_ex, "R16_inbreed_NO", f"rotAG_{e_ext}", tgt, ["Lebanon_Roman", e_ext, "Canary_Guanche"], r_rot)

            for e in EURO_SG_ROT:
                r_rot = R16_DEEP + [x for x in EURO_SG_ROT if x != e]
                add_job("SG_rot_LebRom", sm, fs_sg, "R16_inbreed_NO", f"rotSG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot)

            # 4-way two-wave European mixture models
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
                        r_rot = R16_DEEP + [x for x in EURO_AG_ROT if x not in (e_south, e_north)]
                        fs_tw = fs_ag
                    else:
                        r_rot = R16_DEEP + [x for x in EURO_SG_ROT if x not in (e_south, e_north)]
                        fs_tw = fs_sg
                    add_job("TwoWave_4way_rot", sm, fs_tw, "R16_inbreed_NO", f"4way_{e_south}__{e_north}", tgt,
                            ["Lebanon_Roman", e_south, e_north, "Canary_Guanche"], r_rot)

    # Explicit inbreed:YES vs inbreed:NO sensitivity audit on R12_MULTI (all 10 AG rotating models x 3 capture spheres + Norwich TV)
    for tgt in ("Tsarfat_4_ROQ", "Ashkenaz_ErfME", "Sepharad_TarIbe"):
        for e in EURO_AG_ROT:
            r_rot12 = R12_MULTI + [x for x in EURO_AG_ROT if x != e]
            add_job("SENS_R12_inbreed_YES", "all", "ind_r12_AG_inbYES_all", "R12_inbreed_YES", f"rotAG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot12)
            add_job("SENS_R12_inbreed_NO", "all", "ind_r12_AG_inbNO_all", "R12_inbreed_NO", f"rotAG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot12)
            add_job("SENS_R12_inbreed_YES", "tv", "ind_r12_AG_inbYES_tv", "R12_inbreed_YES", f"rotAG_{e}", tgt, ["Lebanon_Roman", e, "Canary_Guanche"], r_rot12)
    for e in EURO_AG_ROT:
        r_rot12 = R12_MULTI + [x for x in EURO_AG_ROT if x != e]
        add_job("SENS_R12_inbreed_YES", "tv", "ind_r12_AG_inbYES_tv", "R12_inbreed_YES", f"rotAG_{e}", "Norwich_1190", ["Lebanon_Roman", e, "Canary_Guanche"], r_rot12)

    print(f"Dispatching {len(qpa_jobs)} official ADMIXTOOLS 8.0.2 qpAdm models across 14 workers...", flush=True)
    t_q = time.time()
    qpa_rows = []
    with ProcessPoolExecutor(max_workers=14) as ex:
        for r in ex.map(run_qpadm_job, qpa_jobs):
            qpa_rows.append(r)
    df_all = pd.DataFrame(qpa_rows)

    df_primary = df_all[~df_all["grid"].str.startswith("SENS_")].copy()
    df_sens = df_all[df_all["grid"].str.startswith("SENS_")].copy()
    df_primary.to_csv(OUT / "europe_source_rotating_qpadm.tsv", sep="\t", index=False)

    # Build direct side-by-side inbreed:YES vs inbreed:NO diff table on R12_MULTI (all SNPs)
    sy = df_sens[(df_sens["grid"] == "SENS_R12_inbreed_YES") & (df_sens["snp_mode"] == "all")].set_index(["target", "src2"])
    sn = df_sens[(df_sens["grid"] == "SENS_R12_inbreed_NO") & (df_sens["snp_mode"] == "all")].set_index(["target", "src2"])
    sens_rows = []
    for k in sy.index:
        ry, rn = sy.loc[k], sn.loc[k]
        sens_rows.append({
            "target": k[0], "euro_source": k[1],
            "p_inbreed_YES": ry["p_value"], "p_inbreed_NO": rn["p_value"],
            "chisq_YES": ry["chisq"], "chisq_NO": rn["chisq"],
            "w_euro_YES": ry["w2"], "w_euro_NO": rn["w2"],
            "abs_dw_euro": round(abs(float(ry["w2"]) - float(rn["w2"])), 4),
            "se_euro_YES": ry["se2"], "se_euro_NO": rn["se2"],
            "feasible_YES": ry["feasible"], "feasible_NO": rn["feasible"],
            "agree_p05": bool((ry["p_value"] >= 0.05) == (rn["p_value"] >= 0.05)),
        })
    df_inb_cmp = pd.DataFrame(sens_rows)
    df_inb_cmp.to_csv(OUT / "europe_source_inbreed_sensitivity.tsv", sep="\t", index=False)
    print(f"Completed {len(df_all)} qpAdm models in {time.time() - t_q:.1f}s.", flush=True)

    print(f"\n=== inbreed:YES vs inbreed:NO SENSITIVITY AUDIT (R12_MULTI, all SNPs, n={len(df_inb_cmp)} models) ===", flush=True)
    print(f"  Max |delta w_euro| = {df_inb_cmp['abs_dw_euro'].max():.4f}, median = {df_inb_cmp['abs_dw_euro'].median():.4f}, "
          f"p>=0.05 agreement = {int(df_inb_cmp['agree_p05'].sum())}/{len(df_inb_cmp)}", flush=True)

    for grid_lbl in ("AG_rot_LebRom", "SG_rot_LebRom", "AG_rot_IsrMLBA", "AG_rot_extra"):
        print(f"\n=== ROTATING qpAdm SUMMARY: {grid_lbl} (all SNPs; Norwich TV) ===", flush=True)
        sub = df_primary[(df_primary["grid"] == grid_lbl) &
                         (((df_primary["snp_mode"] == "all") & (df_primary["target"] != "Norwich_1190")) |
                          ((df_primary["snp_mode"] == "tv") & (df_primary["target"] == "Norwich_1190")))]
        piv = sub.pivot(index="src2", columns="target", values="p_value")
        cols_ord = [c for c in ["Tsarfat_4_ROQ", "Tsarfat_4_I14852", "Tsarfat_5", "Ashkenaz_ErfME", "Sepharad_TarIbe", "Norwich_1190"] if c in piv.columns]
        print(piv[cols_ord].round(4).to_string(), flush=True)

    print("\n=== PASSING 3-WAY ROTATING MODELS (p >= 0.05, feasible=True, all SNPs; Norwich TV) ===", flush=True)
    p3 = df_primary[(df_primary["grid"].isin(["AG_rot_LebRom", "SG_rot_LebRom", "AG_rot_extra"])) &
                    (((df_primary["snp_mode"] == "all") & (df_primary["target"] != "Norwich_1190")) |
                     ((df_primary["snp_mode"] == "tv") & (df_primary["target"] == "Norwich_1190"))) &
                    (df_primary["p_value"] >= 0.05) & (df_primary["feasible"])]
    print(p3[["grid", "target", "src2", "p_value", "w1", "se1", "w2", "se2", "w3", "se3"]].sort_values(["target", "grid", "p_value"], ascending=[True, True, False]).to_string(index=False), flush=True)

    print("\n=== PASSING 4-WAY TWO-WAVE EUROPEAN MODELS (p >= 0.05, feasible=True, all SNPs) ===", flush=True)
    tw = df_primary[(df_primary["grid"] == "TwoWave_4way_rot") & (df_primary["snp_mode"] == "all") & (df_primary["p_value"] >= 0.05) & (df_primary["feasible"])]
    print(tw[["target", "src2", "src3", "p_value", "w1", "w2", "se2", "w3", "se3", "w4"]].sort_values(["target", "p_value"], ascending=[True, False]).to_string(index=False), flush=True)

    print(f"\nStage 3c completed in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
