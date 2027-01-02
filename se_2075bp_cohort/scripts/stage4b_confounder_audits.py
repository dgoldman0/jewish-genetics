#!/usr/bin/env python3
"""
Stage 4b (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Persists reproducible confounder & subgroup-sensitivity audit tables from
Stages 3 and 4:
  1. stage3_individual_han_axis_f4.tsv — f4(Han, Axis; SE_core, Ind_i) across
     all 27 Wave-1 individuals to separate African/Nile-shifted outliers
     (I15853, I15855) from the Southern-to-Northern Levantine cline.
  2. stage3_subgrp_excl_african_outliers_f4.tsv — I158xx (excl. I15867, I15853,
     I15855; n=14) vs I224xx (n=8) f4 symmetry across 12 axes (all + TV).
  3. stage4_gp90_matched_ancibd.tsv — strictly GP99-matched (>=0.90 / >=0.85)
     ancIBD v0.8 benchmark comparing SE_2075_GP90 (mean GP99=0.920) against
     AncLev_GP85 (0.922) and RomMed_GP90 (0.934) across MJ & modern controls.
  4. stage4_strict_raw2m_se_mj_segments.tsv — all euchromatic SE_27 x MJ_35
     tracts >= 6 cM passing BOTH imputation QC and raw-2M mismatch drop
     (raw2m_ratio <= 0.78 & raw2m_tv_ratio <= 0.78).
"""
from __future__ import annotations

from collections import defaultdict
import csv
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parent
sys.path.insert(0, str(STUDY))
import stage3_popgen_placement_and_mj_f4_qpadm as s3

OUT = STUDY / "outputs"
WORK3 = STUDY / "work/stage3"
WORK4 = STUDY / "work/stage4"


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    d = np.load(str(WORK3 / "unified_2m_dataset.npz"), allow_pickle=True)
    geno = d["geno"]
    gids = [str(x) for x in d["genetic_id"]]
    groups = [str(x) for x in d["group"]]
    chrom, bp, is_tv = d["chrom"], d["bp"], d["is_tv"].astype(bool)

    grp_idx = defaultdict(list)
    for i, gr in enumerate(groups):
        grp_idx[gr].append(i)
    pf = {k: s3.pool_freq(geno, v) for k, v in grp_idx.items()}
    se_all = [i for i, gr in enumerate(groups) if gr in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP")]
    se_core = [i for i in se_all if gids[i] not in ("I15867", "I15853", "I15855", "I22378", "I22381")]

    # 1. Individual Han-outgroup axis f4
    axes = [
        "Yoruba", "Ethiopia_Mota", "Morocco_Iberomaurusian", "Egypt_Abusir",
        "Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N", "Russia_Samara_Yamnaya",
        "Lebanon_Roman", "Israel_MLBA", "Erfurt_ME_core",
    ]
    ind_rows = []
    for i in se_all:
        sid = gids[i]
        rest = [j for j in se_core if j != i]
        pi = s3.pool_freq(geno, [i])
        pr = s3.pool_freq(geno, rest)
        r = dict(individual_id=sid, group=groups[i])
        for ax in axes:
            if ax not in pf:
                continue
            _, _, za, _ = s3.f4_jk(pf["Han"], pf[ax], pr, pi, chrom, bp, None)
            _, _, zt, _ = s3.f4_jk(pf["Han"], pf[ax], pr, pi, chrom, bp, is_tv)
            r[f"z_{ax}"] = round(float(za), 2)
            r[f"tvz_{ax}"] = round(float(zt), 2)
        ind_rows.append(r)
    ind_rows.sort(key=lambda x: -x["z_Yoruba"])
    write_tsv(OUT / "stage3_individual_han_axis_f4.tsv", ind_rows)

    # 2. Subgroup f4 excluding I15853, I15855, I15867
    i158_clean = [i for i in grp_idx["I158xx_2075BP"] if gids[i] not in ("I15867", "I15853", "I15855")]
    i224_clean = grp_idx["I224xx_2075BP"]
    p158c = s3.pool_freq(geno, i158_clean)
    p224c = s3.pool_freq(geno, i224_clean)
    sub_rows = []
    for ax in [
        "Yoruba", "Ethiopia_Mota", "Morocco_Iberomaurusian", "Morocco_EN",
        "Egypt_Abusir", "Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N",
        "Russia_Samara_Yamnaya", "Lebanon_Roman", "Israel_MLBA", "Erfurt_ME_core",
    ]:
        if ax not in pf:
            continue
        ea, sa, za, na = s3.f4_jk(pf["Han"], pf[ax], p158c, p224c, chrom, bp, None)
        et, st, zt, nt = s3.f4_jk(pf["Han"], pf[ax], p158c, p224c, chrom, bp, is_tv)
        sub_rows.append(dict(
            axis=ax, n_i158_clean=len(i158_clean), n_i224=len(i224_clean),
            all_n=na, all_f4=round(ea, 6), all_se=round(sa, 6), all_z=round(za, 2),
            tv_n=nt, tv_f4=round(et, 6), tv_se=round(st, 6), tv_z=round(zt, 2),
        ))
    write_tsv(OUT / "stage3_subgrp_excl_african_outliers_f4.tsv", sub_rows)

    # 3. Strictly GP99-matched Stage 4 ancIBD benchmark
    meta = json.loads((WORK4 / "joint_samples_meta.json").read_text())
    gp99 = meta["gp99"]
    strata = meta["strata"]
    sg = pd.read_csv(OUT / "stage4_cross_ancibd_segments.tsv", sep="\t")
    sg_ok = sg[sg["passes_qc"] == 1]
    pair_s4 = sg_ok.groupby(["id1", "id2"])["length_cm"].sum().to_dict()
    pair_s6 = sg_ok[sg_ok["length_cm"] >= 6.0].groupby(["id1", "id2"])["length_cm"].sum().to_dict()
    pair_s8 = sg_ok[sg_ok["length_cm"] >= 8.0].groupby(["id1", "id2"])["length_cm"].sum().to_dict()

    se_gp90 = [s for s in meta["samples"] if strata[s] in ("I158xx_2075BP", "I224xx_2075BP") and gp99[s] >= 0.90]
    anc_gp85 = [
        s for s in meta["samples"]
        if strata[s] in ("AncLevant_LateAntLeb", "AncLevant_EarlyMedLeb", "AncLevant_ByzSyria",
                         "AncLevant_UmayyadSyria", "AncLevant_MedSyria", "AncLevant_Sidon_Med")
        and gp99[s] >= 0.85
    ]
    rom_gp90 = [s for s in meta["samples"] if strata[s].startswith("RomMed_") and gp99[s] >= 0.90]

    gp_rows = []
    for tgt_lbl, tgt_fn in [
        ("MJ_Erfurt_ME_core", lambda s: strata[s] == "MJ_Erfurt_ME_core" and gp99[s] >= 0.75),
        ("MJ_Erfurt_EU", lambda s: strata[s] == "MJ_Erfurt_EU" and gp99[s] >= 0.75),
        ("MJ_Tarrega_ALL", lambda s: strata[s] in ("MJ_Tarrega_West", "MJ_Tarrega_Iberian") and gp99[s] >= 0.70),
        ("MJ_Norwich_1190", lambda s: strata[s] == "MJ_Norwich_1190" and gp99[s] >= 0.75),
        ("Mod_Palestinian", lambda s: strata[s] == "Mod_Palestinian"),
        ("Mod_Druze", lambda s: strata[s] == "Mod_Druze"),
        ("Mod_Sardinian", lambda s: strata[s] == "Mod_Sardinian"),
        ("Mod_CEU", lambda s: strata[s] == "Mod_CEU"),
    ]:
        tgts = [s for s in meta["samples"] if tgt_fn(s)]
        for slbl, srcs in [("SE_2075_GP90", se_gp90), ("AncLev_GP85", anc_gp85), ("RomMed_GP90", rom_gp90)]:
            if tgt_lbl.startswith("Mod_") and slbl != "SE_2075_GP90":
                continue
            v4 = np.array([pair_s4.get((a, b), 0.0) for a in srcs for b in tgts])
            v6 = np.array([pair_s6.get((a, b), 0.0) for a in srcs for b in tgts])
            v8 = np.array([pair_s8.get((a, b), 0.0) for a in srcs for b in tgts])
            gp_rows.append(dict(
                target_group=tgt_lbl, source_group=slbl,
                n_src=len(srcs), mean_src_gp99=round(float(np.mean([gp99[s] for s in srcs])), 4),
                n_pairs=len(v4),
                mean_ge4_cm=round(float(v4.mean()), 4), frac_ge4=round(float((v4 > 0).mean()), 4),
                mean_ge6_cm=round(float(v6.mean()), 4), frac_ge6=round(float((v6 > 0).mean()), 4),
                mean_ge8_cm=round(float(v8.mean()), 4), frac_ge8=round(float((v8 > 0).mean()), 4),
            ))
    write_tsv(OUT / "stage4_gp90_matched_ancibd.tsv", gp_rows)

    # 4. Strict raw-2M validated SE_27 x MJ_35 segments >= 6 cM
    s_mj = sg[
        (sg["passes_qc"] == 1)
        & (sg["stratum1"].isin(["I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP"]))
        & (sg["stratum2"].str.startswith("MJ_"))
        & (sg["length_cm"] >= 6.0)
        & (sg["raw2m_ratio"] <= 0.78)
        & (sg["raw2m_tv_ratio"] <= 0.78)
    ].sort_values("length_cm", ascending=False)
    s_mj.to_csv(OUT / "stage4_strict_raw2m_se_mj_segments.tsv", sep="\t", index=False)
    print(f"Stage 4b complete: ind_han={len(ind_rows)}, subgrp={len(sub_rows)}, gp90={len(gp_rows)}, strict_raw2m_ge6={len(s_mj)}")


if __name__ == "__main__":
    main()
