#!/usr/bin/env python3
"""
Stage 5b (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Population-Genetic, ADMIXTOOLS 8.0.2 qpWave/qpAdm, Raw-2M Segment Audit,
and Fine mtDNA Variant Characterization for the 9 Follow-Up Genomes:
  - I34375.TW (SE, 396 BP, M, 10.99x, mt=K1a9)
  - I41119.TW (SE, 1400 BP / ~550 CE, M, 4.01x, mt=H1aj1a)
  - 7 Strict Tier-2A Wave-2 SE Ancestry Twins (2079-1700 BP, 3 F / 4 M)

Produces:
  - outputs/followup/stage5b_followup_ancibd_raw2m_audit.tsv
  - outputs/followup/stage5b_followup_f4_suite.tsv
  - outputs/followup/stage5b_followup_qpwave.tsv
  - outputs/followup/stage5b_followup_qpadm.tsv
  - outputs/followup/stage5b_followup_mt_variants.tsv
"""
from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
PUB = HOME / "jewish-genetics/shared_public"
DERIVED_W1 = PUB / "derived_calls/se_2075bp_prjeb106907"
DERIVED_F = PUB / "derived_calls/se_wave2_i34375_prjeb106907"
BUNDLE_W1 = DERIVED_W1 / "bundle_se_27"
BUNDLE_F = DERIVED_F / "bundle_se_27"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"

STUDY = Path(__file__).resolve().parent
sys.path.insert(0, str(STUDY))
import stage3_popgen_placement_and_mj_f4_qpadm as s3

WORK3 = STUDY / "work/stage3"
WORK5B = STUDY / "work/stage5b"
EIG5 = WORK5B / "eigenstrat"
FS5 = WORK5B / "fstats"
RUN5 = WORK5B / "admixtools"
OUT_F = STUDY / "outputs/followup"
for d in (WORK5B, EIG5, FS5, RUN5, OUT_F):
    d.mkdir(parents=True, exist_ok=True)


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    cols, seen = [], set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def audit_raw2m_followup_segments() -> None:
    """Imputation-free raw-2M inside-vs-outside mismatch check on all follow-up >= 6 cM segments vs MJ & Wave 1."""
    seg_p = OUT_F / "stage5_followup_ancibd_segments.tsv"
    if not seg_p.exists():
        log("Skipping raw-2M audit (stage5_followup_ancibd_segments.tsv not found)")
        return
    log("=== 5b.1: Raw-2M inside-vs-outside verification on all follow-up >= 6 cM segments ===")
    seg_df = pd.read_csv(seg_p, sep="\t")
    sub = seg_df[(seg_df["passes_qc"] == 1) & (seg_df["length_cm"] >= 6.0)].copy()
    if len(sub) == 0:
        log("No QC-pass >= 6 cM segments found.")
        return

    with np.load(str(MJ_PACKED_2M), allow_pickle=False) as zp:
        chrom = zp["chrom"].astype(np.int16)
        bp37 = zp["bp37"].astype(np.int32)
        is_tv = zp["is_tv"].astype(bool)
        gids_mj = [str(x) for x in zp["genetic_id"]]
        pmat_mj = zp["packed_mat"]
    gid_r = {g: i for i, g in enumerate(gids_mj)}
    n_m = len(bp37)
    idx_arr = np.arange(n_m, dtype=np.int32)

    with np.load(str(NORW_CLEAN_2M), allow_pickle=True) as zn:
        nor_map = {str(x): zn["geno"][i].astype(np.uint8) for i, x in enumerate(zn["genetic_id"])}

    def align_bundle(bdir: Path) -> dict[str, np.ndarray]:
        meta = list(csv.DictReader((bdir / "panel.tsv").open(), delimiter="\t"))
        snps = {}
        n_b = 0
        with (bdir / "markers.snp").open() as f:
            for bi, ln in enumerate(f):
                p = ln.split()
                if len(p) >= 6:
                    snps[(int(p[1]), int(p[3]))] = bi
                    n_b = bi + 1
        with np.load(str(bdir / "panel.npz"), allow_pickle=True) as z:
            gfull = s3.unpack_2bit(z["packed_mat"], n_b)
        midx = np.array([snps.get((int(c), int(b)), -1) for c, b in zip(chrom, bp37)], dtype=np.int64)
        ok = midx >= 0
        out_m = {}
        for k, m in enumerate(meta):
            arr = np.full(n_m, 3, dtype=np.uint8)
            arr[ok] = gfull[k, midx[ok]]
            out_m[m["master_id"]] = arr
        return out_m

    raw_map = {}
    raw_map.update(align_bundle(BUNDLE_W1))
    raw_map.update(align_bundle(BUNDLE_F))
    direct_map = {"I14738.AG": "I14738.SG", "I14740.AG": "I14740.SG", "I14847.AG": "I14847.SG"}
    need_ids = set(sub["id1"]).union(set(sub["id2"])) - set(raw_map.keys())
    for s in need_ids:
        if s in nor_map and nor_map[s].size == n_m:
            raw_map[s] = nor_map[s]
        else:
            key = direct_map.get(s, s)
            if key in gid_r:
                row = pmat_mj[gid_r[key]]
                raw_map[s] = ((row[idx_arr >> 2] >> (6 - 2 * (idx_arr & 3))) & 3).astype(np.uint8)

    chr_masks = {c: (chrom == c) for c in range(1, 23)}
    audit_rows = []
    for _, r in sub.iterrows():
        a, b = str(r["id1"]), str(r["id2"])
        ch = int(r["ch"])
        s_bp, e_bp = int(r["start_bp"]), int(r["end_bp"])
        raw_in_n = raw_tv_n = 0
        raw_rat = raw_tv_rat = np.nan
        if a in raw_map and b in raw_map:
            cm = chr_masks[ch]
            ga = raw_map[a][cm]; gb = raw_map[b][cm]
            bpc = bp37[cm]; tvc = is_tv[cm]
            ov = (ga < 3) & (gb < 3)
            mm = ((ga == 2) & (gb == 0)) | ((ga == 0) & (gb == 2))
            in_m = (bpc >= s_bp) & (bpc <= e_bp)
            ov_in = ov & in_m; ov_out = ov & (~in_m)
            raw_in_n = int(ov_in.sum())
            if raw_in_n >= 20 and int(ov_out.sum()) >= 100:
                raw_rat = round(float((mm[ov_in].sum() / raw_in_n) / max(1e-6, mm[ov_out].sum() / ov_out.sum())), 3)
            ov_in_tv = ov_in & tvc; ov_out_tv = ov_out & tvc
            raw_tv_n = int(ov_in_tv.sum())
            if raw_tv_n >= 10 and int(ov_out_tv.sum()) >= 50:
                raw_tv_rat = round(float((mm[ov_in_tv].sum() / raw_tv_n) / max(1e-6, mm[ov_out_tv].sum() / ov_out_tv.sum())), 3)
        rec = r.to_dict()
        rec["raw2m_in_n"] = raw_in_n
        rec["raw2m_ratio"] = raw_rat
        rec["raw2m_tv_n"] = raw_tv_n
        rec["raw2m_tv_ratio"] = raw_tv_rat
        audit_rows.append(rec)
    write_tsv(OUT_F / "stage5b_followup_ancibd_raw2m_audit.tsv", audit_rows)
    log(f"Audited {len(audit_rows)} follow-up >= 6 cM segments on raw-2M calls.")


def dump_mt_variants() -> None:
    """Summarize exact HaploGrep3 found/not-found/remaining polymorphisms for all 9 follow-up genomes."""
    mt_dir = DERIVED_F / "mt"
    rows = []
    for sub in sorted(mt_dir.iterdir()):
        if not sub.is_dir():
            continue
        mj = sub / f"{sub.name}.mt.json"
        if not mj.exists():
            continue
        rec = json.loads(mj.read_text())
        rows.append(dict(
            sample_id=sub.name,
            mt_mean_depth=rec.get("mt_mean_depth", ""),
            mt_cov_ge2_pct=rec.get("mt_cov_ge2_pct", ""),
            haplogroup=rec.get("hg3_haplogroup", ""),
            quality=rec.get("hg3_quality", ""),
            n_polys=rec.get("n_polys", ""),
            mt_polys=rec.get("mt_polys", ""),
            not_found_polys=rec.get("not_found_polys", ""),
            remaining_polys=rec.get("remaining_polys", ""),
        ))
    write_tsv(OUT_F / "stage5b_followup_mt_variants.tsv", rows)
    log(f"Wrote HaploGrep3 mtDNA variant profiles for {len(rows)} follow-up genomes.")


def run_followup_f4_and_admixtools() -> None:
    log("=== 5b.2: Merging 9 follow-up genomes onto unified 2M grid for f4 + ADMIXTOOLS qpWave/qpAdm ===")
    d = np.load(str(WORK3 / "unified_2m_dataset.npz"), allow_pickle=True)
    geno_u = d["geno"]
    gids_u = [str(x) for x in d["genetic_id"]]
    sex_u = [str(x) for x in d["sex"]]
    grp_u = [str(x) for x in d["group"]]
    chrom, cm, bp, a1, a2, is_tv = d["chrom"], d["cm"], d["bp"], d["a1"], d["a2"], d["is_tv"].astype(bool)

    # Align BUNDLE_F onto exact unified 1,145,078-SNP grid
    f_meta = list(csv.DictReader((BUNDLE_F / "panel.tsv").open(), delimiter="\t"))
    bf_map = {}
    n_bf = 0
    with (BUNDLE_F / "markers.snp").open() as f:
        for bi, ln in enumerate(f):
            p = ln.split()
            if len(p) >= 6:
                bf_map[(int(p[1]), int(p[3]))] = (bi, p[4].upper(), p[5].upper())
                n_bf = bi + 1
    with np.load(str(BUNDLE_F / "panel.npz"), allow_pickle=True) as zf:
        gf_raw = s3.unpack_2bit(zf["packed_mat"], n_bf)
    gf_aligned = np.full((len(f_meta), len(bp)), 3, dtype=np.uint8)
    for k_i in range(len(bp)):
        hit = bf_map.get((int(chrom[k_i]), int(bp[k_i])))
        if hit is None:
            continue
        bi, ba1, ba2 = hit
        ua1, ua2 = str(a1[k_i]), str(a2[k_i])
        if ba1 == ua1 and ba2 == ua2:
            gf_aligned[:, k_i] = gf_raw[:, bi]
        elif ba1 == ua2 and ba2 == ua1:
            col = gf_raw[:, bi]
            gf_aligned[:, k_i] = np.where(col == 2, 0, np.where(col == 0, 2, col))

    all_g = np.vstack([geno_u, gf_aligned])
    all_gids = gids_u + [m["master_id"] for m in f_meta]
    all_sex = sex_u + [m["sex"] for m in f_meta]
    all_grp = grp_u + [
        ("Focal_I34375" if m["master_id"] == "I34375" else ("Focal_I41119" if m["master_id"] == "I41119" else "Wave2_Tier2A_7"))
        for m in f_meta
    ]

    # Build frequency pools
    grp_idx = defaultdict(list)
    for i, gr in enumerate(all_grp):
        grp_idx[gr].append(i)
    gid_idx = {g: i for i, g in enumerate(all_gids)}
    se_2075_unrel = [i for i, gr in enumerate(all_grp) if gr in ("I158xx_2075BP", "I224xx_2075BP") and all_gids[i] != "I15867"]
    grp_idx["SE_2075BP_unrel"] = se_2075_unrel
    if "I14847.SG" in gid_idx:
        grp_idx["Erfurt_I14847"] = [gid_idx["I14847.SG"]]
    elif "I14847.AG" in gid_idx:
        grp_idx["Erfurt_I14847"] = [gid_idx["I14847.AG"]]
    for m in f_meta:
        grp_idx[f"IND_{m['master_id']}"] = [gid_idx[m["master_id"]]]

    pf = {k: s3.pool_freq(all_g, v) for k, v in grp_idx.items() if len(v) > 0}

    # Direct f4 suite for I34375, I41119, and Wave2_Tier2A_7
    f4_rows = []
    # (1) Symmetry between Wave2_Tier2A_7 and Wave1 SE_2075BP_unrel
    for ax in [
        "Yoruba", "Ethiopia_Mota", "Morocco_Iberomaurusian", "Egypt_Abusir", "Israel_Natufian",
        "Turkey_N", "Iran_GanjDareh_N", "Russia_Samara_Yamnaya", "Lebanon_Roman", "Israel_MLBA",
        "Erfurt_ME_core", "Tarrega_West", "Norwich_1190_clean",
    ]:
        if ax not in pf:
            continue
        ea, sa, za, na = s3.f4_jk(pf["Han"], pf[ax], pf["SE_2075BP_unrel"], pf["Wave2_Tier2A_7"], chrom, bp, None)
        et, st, zt, nt = s3.f4_jk(pf["Han"], pf[ax], pf["SE_2075BP_unrel"], pf["Wave2_Tier2A_7"], chrom, bp, is_tv)
        f4_rows.append(dict(suite="WAVE2_vs_WAVE1", focal="Wave2_Tier2A_7", popA="SE_2075BP_unrel", popB=ax,
                            all_n=na, all_f4=round(ea, 6), all_z=round(za, 2), tv_n=nt, tv_f4=round(et, 6), tv_z=round(zt, 2)))

    # (2) Placement of Focal_I34375 and Focal_I41119: f4(Han, Focal; RefA, RefB) [neg = closer to RefA, pos = closer to RefB]
    pair_tests = [
        ("Erfurt_ME_core", "SE_2075BP_unrel"), ("Erfurt_ME_core", "Lebanon_Roman"),
        ("Erfurt_ME_core", "Italy_ImperialRoman"), ("Erfurt_ME_core", "Italy_Medieval"),
        ("Erfurt_ME_core", "Erfurt_EU"), ("Erfurt_ME_core", "Tarrega_West"),
        ("Erfurt_ME_core", "Norwich_1190_clean"), ("Erfurt_EU", "Italy_Medieval"),
        ("Erfurt_EU", "Italy_ImperialRoman"), ("Erfurt_EU", "Spain_LateAntiquity"),
        ("Erfurt_EU", "Anatolia_West_Aegean"), ("Erfurt_EU", "Poland_EarlySlav"),
        ("Erfurt_EU", "Greece_LBA"), ("Erfurt_I14847", "Erfurt_EU"),
        ("Erfurt_I14847", "Italy_Medieval"), ("Erfurt_I14847", "Italy_ImperialRoman"),
        ("Italy_ImperialRoman", "SE_2075BP_unrel"), ("Italy_Medieval", "SE_2075BP_unrel"),
        ("Anatolia_West_Aegean", "SE_2075BP_unrel"), ("Greece_LBA", "Italy_Medieval"),
        ("Spain_LateAntiquity", "Italy_Medieval"), ("Palestinian_DG", "Druze_DG"),
    ]
    for focal in ("Focal_I34375", "Focal_I41119"):
        if focal not in pf:
            continue
        for rA, rB in pair_tests:
            if rA not in pf or rB not in pf:
                continue
            ea, sa, za, na = s3.f4_jk(pf["Han"], pf[focal], pf[rA], pf[rB], chrom, bp, None)
            et, st, zt, nt = s3.f4_jk(pf["Han"], pf[focal], pf[rA], pf[rB], chrom, bp, is_tv)
            f4_rows.append(dict(suite="FOCAL_PLACEMENT", focal=focal, popA=rA, popB=rB,
                                all_n=na, all_f4=round(ea, 6), all_z=round(za, 2), tv_n=nt, tv_f4=round(et, 6), tv_z=round(zt, 2)))
    write_tsv(OUT_F / "stage5b_followup_f4_suite.tsv", f4_rows)
    log(f"Wrote {len(f4_rows)} follow-up f4 tests.")

    # Official ADMIXTOOLS 8.0.2 qpfstats + qpWave + qpAdm (P <= 29!)
    all_geno = EIG5 / "f_all.eigenstratgeno"
    all_snp = EIG5 / "f_all.snp"
    tv_geno = EIG5 / "f_tv.eigenstratgeno"
    tv_snp = EIG5 / "f_tv.snp"
    ind_f = EIG5 / "f.ind"

    if not all_geno.exists():
        s3.write_eigenstrat_ascii(all_g, all_geno)
        with all_snp.open("w") as f:
            for i in range(len(bp)):
                f.write(f"S{i}\t{chrom[i]}\t{cm[i]:.6f}\t{bp[i]}\t{a1[i]}\t{a2[i]}\n")
    if not tv_geno.exists():
        tv_idx = np.where(is_tv)[0]
        s3.write_eigenstrat_ascii(all_g[:, tv_idx], tv_geno)
        with tv_snp.open("w") as f:
            for i in tv_idx:
                f.write(f"S{i}\t{chrom[i]}\t{cm[i]:.6f}\t{bp[i]}\t{a1[i]}\t{a2[i]}\n")

    with ind_f.open("w") as f:
        for g, s, gr in zip(all_gids, all_sex, all_grp):
            if gr in ("I158xx_2075BP", "I224xx_2075BP"):
                lbl = "Ignore" if g == "I15867" else "SE_2075BP_unrel"
            else:
                lbl = gr
            f.write(f"{g}\t{s}\t{lbl}\n")

    avail = {ln.split()[2] for ln in ind_f.read_text().splitlines() if ln.strip()}
    R13 = [p for p in [
        "Mbuti", "Han", "Papuan", "Karitiana", "Russia_Kostenki", "Ethiopia_Mota",
        "Morocco_Iberomaurusian", "Israel_Natufian", "Turkey_N", "Iran_GanjDareh_N",
        "Georgia_Kotias", "Russia_Karelia_HG", "Russia_Samara_Yamnaya",
    ] if p in avail]
    POPS_F = [p for p in R13 + [
        "Focal_I34375", "Focal_I41119", "Wave2_Tier2A_7", "SE_2075BP_unrel",
        "Lebanon_Roman", "Israel_MLBA", "Egypt_Abusir", "Anatolia_West_Aegean",
        "Italy_ImperialRoman", "Italy_Medieval", "Spain_LateAntiquity", "Canary_Guanche",
        "Poland_EarlySlav", "Erfurt_ME_core", "Erfurt_EU", "Tarrega_West", "Norwich_1190_clean",
    ] if p in avail]
    log(f"Running qpfstats for follow-up matrix (P={len(POPS_F)})...")

    def run_fs(tag, gp, sp):
        out_fs = FS5 / f"{tag}.fstats"
        if out_fs.exists():
            return tag
        pl = FS5 / f"{tag}.pops"; par = FS5 / f"{tag}.par"
        pl.write_text("\n".join(POPS_F) + "\n")
        par.write_text(
            f"genotypename:  {gp}\nsnpname:       {sp}\nindivname:     {ind_f}\n"
            f"poplistname:   {pl}\nfstatsoutname: {out_fs}\nallsnps:       YES\ninbreed:       NO\n"
        )
        res = subprocess.run([s3.QPFSTATS, "-p", str(par)], capture_output=True, text=True, env=s3.ENV_ADMIX)
        if res.returncode != 0 or not out_fs.exists():
            raise RuntimeError(f"qpfstats {tag} failed: {res.stderr[-500:]}")
        return tag

    t0 = time.time()
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda a: run_fs(*a), [("F_all", all_geno, all_snp), ("F_tv", tv_geno, tv_snp)]))
    log(f"Follow-up qpfstats finished in {time.time()-t0:.1f}s")

    # Monkey-patch s3.FSTAT_DIR / RUN_DIR for clean parallel qpWave/qpAdm execution
    s3.FSTAT_DIR = FS5
    s3.RUN_DIR = RUN5

    qpw_jobs = []
    jid = 0
    for sm, tag in [("all", "F_all"), ("tv", "F_tv")]:
        pairs_w = [
            ["Wave2_Tier2A_7", "SE_2075BP_unrel"],
            ["Wave2_Tier2A_7", "Lebanon_Roman"],
            ["Wave2_Tier2A_7", "Israel_MLBA"],
            ["Focal_I34375", "Erfurt_ME_core"],
            ["Focal_I34375", "Erfurt_EU"],
            ["Focal_I34375", "Tarrega_West"],
            ["Focal_I34375", "Norwich_1190_clean"],
            ["Focal_I34375", "SE_2075BP_unrel"],
            ["Focal_I34375", "Lebanon_Roman"],
            ["Focal_I34375", "Italy_ImperialRoman"],
            ["Focal_I34375", "Italy_Medieval"],
            ["Focal_I41119", "Italy_ImperialRoman"],
            ["Focal_I41119", "Italy_Medieval"],
            ["Focal_I41119", "Spain_LateAntiquity"],
            ["Focal_I41119", "Anatolia_West_Aegean"],
            ["Focal_I41119", "Erfurt_EU"],
            ["Focal_I41119", "Erfurt_ME_core"],
            ["Focal_I41119", "SE_2075BP_unrel"],
            ["Focal_I41119", "Poland_EarlySlav"],
        ]
        for lp in pairs_w:
            if all(p in POPS_F for p in lp):
                jid += 1
                qpw_jobs.append((jid, sm, tag, lp, R13))

    qpa_jobs = []
    ajid = 0
    for sm, tag in [("all", "F_all"), ("tv", "F_tv")]:
        # Model Wave2_Tier2A_7
        for s1, s2 in [("Lebanon_Roman", "Egypt_Abusir"), ("Israel_MLBA", "Egypt_Abusir"), ("SE_2075BP_unrel", "Lebanon_Roman")]:
            ajid += 1; qpa_jobs.append((ajid, sm, tag, f"W2_{s1}_{s2}", "Wave2_Tier2A_7", [s1, s2], R13))
        # Model Focal_I34375
        for mod, srcs in [
            ("I34375_2w_SE_ItaMed", ["SE_2075BP_unrel", "Italy_Medieval"]),
            ("I34375_2w_LebRom_ItaMed", ["Lebanon_Roman", "Italy_Medieval"]),
            ("I34375_2w_SE_SpaLA", ["SE_2075BP_unrel", "Spain_LateAntiquity"]),
            ("I34375_3w_SE_SpaLA_Gua", ["SE_2075BP_unrel", "Spain_LateAntiquity", "Canary_Guanche"]),
            ("I34375_3w_LebRom_SpaLA_Gua", ["Lebanon_Roman", "Spain_LateAntiquity", "Canary_Guanche"]),
            ("I34375_3w_SE_ItaMed_Gua", ["SE_2075BP_unrel", "Italy_Medieval", "Canary_Guanche"]),
            ("I34375_2w_ErfME_ItaMed", ["Erfurt_ME_core", "Italy_Medieval"]),
            ("I34375_2w_ErfME_AnaW", ["Erfurt_ME_core", "Anatolia_West_Aegean"]),
            ("I34375_2w_ErfME_LebRom", ["Erfurt_ME_core", "Lebanon_Roman"]),
            ("I34375_2w_ErfME_SpaLA", ["Erfurt_ME_core", "Spain_LateAntiquity"]),
            ("I34375_2w_ErfME_PolSlav", ["Erfurt_ME_core", "Poland_EarlySlav"]),
        ]:
            if all(p in POPS_F for p in srcs):
                ajid += 1; qpa_jobs.append((ajid, sm, tag, mod, "Focal_I34375", srcs, R13))
        # Model Focal_I41119
        for mod, srcs in [
            ("I41119_2w_ItaMed_SE", ["Italy_Medieval", "SE_2075BP_unrel"]),
            ("I41119_2w_ItaMed_AnaW", ["Italy_Medieval", "Anatolia_West_Aegean"]),
            ("I41119_2w_ItaMed_PolSlav", ["Italy_Medieval", "Poland_EarlySlav"]),
            ("I41119_2w_ItaIR_PolSlav", ["Italy_ImperialRoman", "Poland_EarlySlav"]),
            ("I41119_2w_SpaLA_AnaW", ["Spain_LateAntiquity", "Anatolia_West_Aegean"]),
            ("I41119_2w_SpaLA_SE", ["Spain_LateAntiquity", "SE_2075BP_unrel"]),
            ("I41119_2w_SpaLA_LebRom", ["Spain_LateAntiquity", "Lebanon_Roman"]),
            ("I41119_2w_AnaW_PolSlav", ["Anatolia_West_Aegean", "Poland_EarlySlav"]),
            ("I41119_2w_ErfEU_ItaMed", ["Erfurt_EU", "Italy_Medieval"]),
            ("I41119_2w_ErfME_SpaLA", ["Erfurt_ME_core", "Spain_LateAntiquity"]),
            ("I41119_3w_SE_SpaLA_Gua", ["SE_2075BP_unrel", "Spain_LateAntiquity", "Canary_Guanche"]),
        ]:
            if all(p in POPS_F for p in srcs):
                ajid += 1; qpa_jobs.append((ajid, sm, tag, mod, "Focal_I41119", srcs, R13))

    with ProcessPoolExecutor(max_workers=16) as ex:
        qpw_res = list(ex.map(s3._run_qpwave, qpw_jobs))
        qpa_res = list(ex.map(s3._run_qpadm, qpa_jobs))
    write_tsv(OUT_F / "stage5b_followup_qpwave.tsv", qpw_res)
    write_tsv(OUT_F / "stage5b_followup_qpadm.tsv", qpa_res)
    log(f"STAGE 5b COMPLETE ({len(qpw_res)} qpWave, {len(qpa_res)} qpAdm).")


def main() -> None:
    audit_raw2m_followup_segments()
    dump_mt_variants()
    run_followup_f4_and_admixtools()


if __name__ == "__main__":
    main()
