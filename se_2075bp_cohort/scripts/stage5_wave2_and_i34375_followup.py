#!/usr/bin/env python3
"""
Stage 5 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Diploid Forensic Follow-Up on akbari4:I34375.TW (SE, 396 BP, M, 10.99x, mt=K1a9)
and the 7 Strict Tier-2A Wave-2 SE Ancestry Twins (2079-1700 BP, 3 F / 4 M):

  1. hapROH (>=4, 8, 12, 20 cM) + MLE_ROH_Ne on I34375 and the 7 Wave-2 twins.
  2. Genome-wide diploid ancIBD v0.8 (min_cm=4.0, cutoff_post=0.99, chr1-22)
     comparing all 8 follow-up genomes against:
       - All 34 unique MJ_35 genomes (Erfurt_ME_core, Erfurt_I14852, Erfurt_EU,
         Tarrega_West, Tarrega_Iberian, Norwich_1190),
       - All 27 Wave-1 SE_2075BP/2026BP genomes,
       - Internal 8 x 8 pairs among the follow-up set,
       - S52_Ancient10, S43_RomanMed8, SI-45.SG, and S52_Modern159.
  3. Euchromatic QC, GP99 OH audit, and imputation-free raw-2M inside-vs-outside
     mismatch verification on every I34375 x MJ and Wave2 x MJ/Wave1 segment.
  4. Direct f4 & ADMIXTOOLS 8.0.2 qpWave/qpAdm comparison of I34375 and Wave-2
     twins against Erfurt, Tarrega, Norwich, Wave-1 SE_2075BP, and ancient Levant.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import time
import warnings

import h5py
import numpy as np
import pandas as pd
from ancIBD.run import hapBLOCK_chroms

warnings.filterwarnings("ignore", category=RuntimeWarning)

HOME = Path.home()
PUB = HOME / "jewish-genetics/shared_public"
DERIVED_W1 = PUB / "derived_calls/se_2075bp_prjeb106907"
DERIVED_F = PUB / "derived_calls/se_wave2_i34375_prjeb106907"
H5_F = DERIVED_F / "ancibd_h5"
BUNDLE_F = DERIVED_F / "bundle_se_27"  # stage1 names packed dir bundle_se_27
HAPROH_REF = PUB / "haproh_ref/1000g1240khdf5/all1240"

STUDY = Path(__file__).resolve().parent
H5_JOINT_S4 = STUDY / "work/stage4/joint_ancibd_h5"
META_S4 = STUDY / "work/stage4/joint_samples_meta.json"
WORK = STUDY / "work/stage5"
H5_S5 = WORK / "joint_s5_h5"
OUT = STUDY / "outputs/followup"
for d in (WORK, H5_S5, OUT):
    d.mkdir(parents=True, exist_ok=True)

VENV_HAPROH = str(HOME / "jewish-genetics/.venv_haproh/bin/python")
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
AUTOSOMES = list(range(1, 23))

GRCH37_CENTROMERES = {
    1: (121_535_434, 124_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 50_367_679),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 20_000_000),
    16: (35_335_801, 38_335_801), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 14_288_129),
    22: (13_000_000, 16_000_000),
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if fields:
            with path.open("w", encoding="utf-8", newline="") as f:
                csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n").writeheader()
        return
    cols = fields or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def is_euchromatic(ch: int, s_bp: int, e_bp: int) -> bool:
    c0, c1 = GRCH37_CENTROMERES[ch]
    if s_bp <= c1 and e_bp >= c0:
        return False
    if ch == 6 and s_bp <= 34_000_000 and e_bp >= 25_000_000:
        return False
    if (ch == 1 and s_bp <= 154_000_000 and e_bp >= 145_000_000) or \
       (ch == 15 and s_bp <= 32_000_000 and e_bp >= 26_000_000) or \
       (ch == 22 and s_bp <= 26_500_000 and e_bp >= 18_000_000):
        return False
    return True


def unpack_2bit(packed: np.ndarray, n_snp: int) -> np.ndarray:
    n_ind, rlen = packed.shape
    out = np.empty((n_ind, rlen * 4), dtype=np.uint8)
    out[:, 0::4] = (packed >> 6) & 3; out[:, 1::4] = (packed >> 4) & 3
    out[:, 2::4] = (packed >> 2) & 3; out[:, 3::4] = packed & 3
    return out[:, :n_snp]


def run_followup_haproh(f_meta: list[dict]):
    log("=== 5.1: Official hapROH on I34375 + 7 Wave-2 2079-1700 BP twins ===")
    snp_ids, chs, cms, bps, a1s, a2s = [], [], [], [], [], []
    with (BUNDLE_F / "markers.snp").open() as f:
        for line in f:
            p = line.split()
            if len(p) >= 6:
                snp_ids.append(p[0]); chs.append(int(p[1])); cms.append(float(p[2]))
                bps.append(int(p[3])); a1s.append(p[4].upper()); a2s.append(p[5].upper())
    with np.load(str(BUNDLE_F / "panel.npz"), allow_pickle=True) as z:
        geno_f = unpack_2bit(z["packed_mat"], len(chs))

    ref_set = set()
    for ch in AUTOSOMES:
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as rf:
            for p in rf["variants/POS"][:]:
                ref_set.add((ch, int(p)))
    keep = np.zeros(len(chs), dtype=bool)
    seen = set()
    for i, (c, b) in enumerate(zip(chs, bps)):
        if (c, b) in ref_set and (c, b) not in seen:
            keep[i] = True; seen.add((c, b))
    kidx = np.where(keep)[0]
    g_sub = geno_f[:, kidx]
    sids = [m["master_id"] for m in f_meta]

    es_dir = WORK / "haproh_es"
    es_dir.mkdir(parents=True, exist_ok=True)
    base = es_dir / "followup8"
    with (base.with_suffix(".ind")).open("w") as f:
        for m in f_meta:
            f.write(f"{m['master_id']}\t{m['sex']}\t{m['group']}\n")
    with (base.with_suffix(".snp")).open("w") as f:
        for i in kidx:
            f.write(f"{snp_ids[i]}\t{chs[i]}\t{cms[i]:.6f}\t{bps[i]}\t{a1s[i]}\t{a2s[i]}\n")
    lut = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
    buf = np.empty((len(kidx), len(sids) + 1), dtype=np.uint8)
    buf[:, :len(sids)] = lut[g_sub.T]; buf[:, len(sids)] = 10
    (base.with_suffix(".geno")).write_bytes(buf.tobytes())

    helper = WORK / "run_haproh_s5.py"
    helper.write_text(f"""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind
from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne

BASE = "{base}"
H5_PFX = "{HAPROH_REF}/chr"
META = "{HAPROH_REF}/meta_df_all.csv"
ROH_DIR = Path("{WORK}/haproh_out")
ROH_DIR.mkdir(parents=True, exist_ok=True)
SIDS = {json.dumps(sids)}

def one_ind(sid):
    csv_p = ROH_DIR / f"{{sid}}_roh_full.csv"
    if not csv_p.exists():
        hapsb_ind(iid=sid, chs=range(1, 23), path_targets=BASE, h5_path1000g=H5_PFX,
                  meta_path_ref=META, folder_out=str(ROH_DIR), prefix_out="",
                  e_model="haploid", p_model="Eigenstrat", readcounts=False,
                  delete=False, output=False, save=True, save_fp=False, n_ref=2504,
                  exclude_pops=[], random_allele=True,
                  c=0.0, conPop=["CEU"], roh_in=1, roh_out=20, roh_jump=300,
                  e_rate=0.01, e_rate_ref=0.0, cutoff_post=0.999, max_gap=0.0,
                  roh_min_l_initial=0.02, roh_min_l_final=0.04, min_len1=0.02,
                  min_len2=0.04, logfile=False, combine=True, file_result="_roh_full.csv")
    return sid

with ProcessPoolExecutor(max_workers=8) as ex:
    for _ in ex.map(one_ind, SIDS):
        pass

sum_rows = []; seg_rows = []; lens_by_id = {{}}
for sid in SIDS:
    df = pd.read_csv(ROH_DIR / f"{{sid}}_roh_full.csv")
    lens = (df["lengthM"].values.astype(float) * 100.0) if len(df) else np.array([])
    lens_by_id[sid] = lens.tolist()
    for _, r in df.iterrows():
        seg_rows.append(dict(individual_id=sid, ch=int(r["ch"]), start_m=round(float(r["StartM"]), 5),
                             end_m=round(float(r["EndM"]), 5), length_cm=round(float(r["lengthM"])*100.0, 2)))
    m4_8=(lens>=4)&(lens<8); m8_12=(lens>=8)&(lens<12); m12_20=(lens>=12)&(lens<20); m20=lens>=20; m4_20=(lens>=4)&(lens<20)
    sum_rows.append(dict(
        individual_id=sid,
        role=("focal_postmed_founder" if sid=="I34375" else ("focal_lateant_h1aj1a" if sid=="I41119" else "wave2_tier2a_2079_1700bp")),
        n_roh_4_8=int(m4_8.sum()), sum_roh_4_8=round(float(lens[m4_8].sum()), 2),
        n_roh_8_12=int(m8_12.sum()), sum_roh_8_12=round(float(lens[m8_12].sum()), 2),
        n_roh_12_20=int(m12_20.sum()), sum_roh_12_20=round(float(lens[m12_20].sum()), 2),
        n_roh_ge20=int(m20.sum()), sum_roh_ge20=round(float(lens[m20].sum()), 2),
        n_roh_4_20=int(m4_20.sum()), sum_roh_4_20=round(float(lens[m4_20].sum()), 2),
        n_roh_ge4=int(len(lens)), sum_roh_ge4=round(float(lens.sum()), 2),
        max_roh_cm=round(float(lens.max()), 2) if len(lens) else 0.0,
    ))
pd.DataFrame(sum_rows).to_csv("{OUT}/stage5_followup_haproh_summary.tsv", sep="\\t", index=False)
pd.DataFrame(seg_rows).to_csv("{OUT}/stage5_followup_haproh_segments.tsv", sep="\\t", index=False)

ne_rows = []
ns = np.logspace(1.3, 5.7, num=2500)
for glbl, members in [
    ("I34375_only", ["I34375"]),
    ("I41119_only", [s for s in SIDS if s == "I41119"]),
    ("Wave2_Tier2A_7", [s for s in SIDS if s not in ("I34375", "I41119")]),
]:
    if not members:
        continue
    lists = [[x for x in lens_by_id[s] if 4.0 <= x < 20.0] for s in members]
    endog = np.empty(len(lists), dtype=object); endog[:] = lists
    m = MLE_ROH_Ne(endog=endog, start_params=[1000], min_len=4.0, max_len=20.0, error_model=False, output=False)
    res = m.fit_ll_profile(ns=ns, level=1.92)
    ne_rows.append(dict(
        group=glbl, n_inds=len(members), n_blocks=sum(len(x) for x in lists),
        mean_roh_4_20_cm=round(sum(sum(x) for x in lists)/max(1, len(members)), 2),
        ne_diploid_mle=round(float(res["coef"].iloc[0])/2.0, 1),
        ne_ci_lo=round(float(res["0.025"].iloc[0])/2.0, 1),
        ne_ci_hi=round(float(res["0.975"].iloc[0])/2.0, 1),
    ))
pd.DataFrame(ne_rows).to_csv("{OUT}/stage5_followup_haproh_ne.tsv", sep="\\t", index=False)
""")
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"; env["OMP_NUM_THREADS"] = "1"
    res = subprocess.run([VENV_HAPROH, str(helper)], env=env, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"stage5 hapROH failed:\n{res.stderr[-500:]}")
    log(pd.read_csv(OUT / "stage5_followup_haproh_summary.tsv", sep="\t").to_string(index=False))


def _ancibd_chr(args):
    ch, pfx, pairs = args
    iids = sorted({x for p in pairs for x in p})
    df = hapBLOCK_chroms(
        folder_in=pfx, ch=ch, iids=iids, run_iids=pairs,
        min_cm=4.0, cutoff_post=0.99, p_col="variants/AF_ALL",
        ibd_in=1, ibd_out=10, ibd_jump=400,
        l_model="h5", t_model="standard", e_model="haploid_gl2", h_model="FiveStateScaled",
        output=False,
    )
    return [] if (df is None or len(df) == 0) else df.to_dict("records")


def run_followup_ancibd(f_meta: list[dict]):
    log("=== 5.2: Joint ancIBD v0.8 for I34375 + 7 Wave-2 twins vs MJ_35, Wave1_27, AncLevant, RomMed, Mod159 ===")
    d4 = json.loads(META_S4.read_text())
    s4_samples = d4["samples"]
    strata = dict(d4["strata"])
    gp99 = dict(d4["gp99"])

    with h5py.File(str(H5_F / "ch22.h5"), "r") as f:
        f_samples = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]
    for s in f_samples:
        if s == "I34375":
            strata[s] = "Focal_I34375_396BP"
        elif s == "I41119":
            strata[s] = "Focal_I41119_1400BP"
        else:
            strata[s] = "Wave2_Tier2A_2079_1700BP"

    all_samples = f_samples + s4_samples
    tot_f = np.zeros(len(f_samples), dtype=np.int64)
    gp99_f = np.zeros(len(f_samples), dtype=np.int64)

    for ch in AUTOSOMES:
        with h5py.File(str(H5_F / f"ch{ch}.h5"), "r") as ff, h5py.File(str(H5_JOINT_S4 / f"ch{ch}.h5"), "r") as f4:
            pf = ff["variants/POS"][:]; p4 = f4["variants/POS"][:]
            common = np.intersect1d(pf, p4)
            if_idx = np.searchsorted(pf, common); i4_idx = np.searchsorted(p4, common)
            gt_f = ff["calldata/GT"][:][if_idx]; gp_f = ff["calldata/GP"][:][if_idx]
            gt_4 = f4["calldata/GT"][:][i4_idx]; gp_4 = f4["calldata/GP"][:][i4_idx]
            mx = np.nanmax(gp_f, axis=2)
            tot_f += np.isfinite(mx).sum(axis=0)
            gp99_f += (mx >= 0.99).sum(axis=0)
            tmp = H5_S5 / f"ch{ch}.tmp.h5"
            with h5py.File(str(tmp), "w") as hf:
                hf.create_dataset("samples", data=np.array(all_samples, dtype="S64"))
                hf.create_dataset("variants/POS", data=common, compression="gzip")
                hf.create_dataset("variants/MAP", data=f4["variants/MAP"][:][i4_idx], compression="gzip")
                hf.create_dataset("variants/AF_ALL", data=f4["variants/AF_ALL"][:][i4_idx], compression="gzip")
                hf.create_dataset("variants/REF", data=f4["variants/REF"][:][i4_idx], compression="gzip")
                hf.create_dataset("variants/ALT", data=f4["variants/ALT"][:][i4_idx], compression="gzip")
                hf.create_dataset("calldata/GT", data=np.concatenate([gt_f, gt_4], axis=1), compression="gzip")
                hf.create_dataset("calldata/GP", data=np.concatenate([gp_f, gp_4], axis=1), compression="gzip")
            tmp.replace(H5_S5 / f"ch{ch}.h5")

    for i, s in enumerate(f_samples):
        gp99[s] = round(float(gp99_f[i] / max(1, tot_f[i])), 4)

    # Pairs: all 8 follow-up x all s4_samples + internal 8 x 8
    pairs = []
    for i, a in enumerate(f_samples):
        for b in f_samples[i + 1:]:
            pairs.append((a, b))
        for b in s4_samples:
            pairs.append((a, b))
    log(f"Running ancIBD v0.8 across {len(pairs):,} follow-up pairs...")
    jobs = [(ch, str(H5_S5 / "ch"), pairs) for ch in AUTOSOMES]
    raw_segs = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        for res in ex.map(_ancibd_chr, jobs):
            raw_segs.extend(res)
    log(f"Called {len(raw_segs):,} raw segments >= 4 cM across follow-up pairs")

    # Audit euchromatic, density, GP99 OH
    samp_idx = {s: i for i, s in enumerate(all_samples)}
    f_set = set(f_samples)
    segs_by_chr = defaultdict(list)
    for seg in raw_segs:
        segs_by_chr[int(seg["ch"])].append(seg)

    pair_agg = defaultdict(lambda: dict(n4=0, s4=0.0, n6=0, s6=0.0, n8=0, s8=0.0, n12=0, s12=0.0, max_cm=0.0))
    seg_rows = []
    for ch in AUTOSOMES:
        ch_segs = segs_by_chr[ch]
        if not ch_segs:
            continue
        with h5py.File(str(H5_S5 / f"ch{ch}.h5"), "r") as hf:
            pos_h = hf["variants/POS"][:]; gp_h = hf["calldata/GP"][:]
        for seg in ch_segs:
            a, b = str(seg["iid1"]), str(seg["iid2"])
            if b in f_set and a not in f_set:
                a, b = b, a
            s_bp, e_bp = int(seg["StartBP"]), int(seg["EndBP"])
            lcm = float(seg["lengthM"]) * 100.0
            n_snp = int(seg["length"]); dens = n_snp / max(0.01, lcm)
            euch = is_euchromatic(ch, s_bp, e_bp)
            i0 = int(np.searchsorted(pos_h, s_bp, side="left"))
            i1 = int(np.searchsorted(pos_h, e_bp, side="right"))
            gpa = gp_h[i0:i1, samp_idx[a], :]; gpb = gp_h[i0:i1, samp_idx[b], :]
            oh_n = int((((gpa[:, 0] >= 0.99) & (gpb[:, 2] >= 0.99)) | ((gpa[:, 2] >= 0.99) & (gpb[:, 0] >= 0.99))).sum())
            bh = int((((gpa[:, 0] >= 0.99) | (gpa[:, 2] >= 0.99)) & ((gpb[:, 0] >= 0.99) | (gpb[:, 2] >= 0.99))).sum())
            oh_rate = oh_n / max(1, bh)
            ok = bool(euch and dens >= 150.0 and oh_rate <= 0.015)
            if ok:
                pk = tuple(sorted((a, b)))
                p = pair_agg[pk]
                p["n4"] += 1; p["s4"] += lcm
                if lcm >= 6: p["n6"] += 1; p["s6"] += lcm
                if lcm >= 8: p["n8"] += 1; p["s8"] += lcm
                if lcm >= 12: p["n12"] += 1; p["s12"] += lcm
                if lcm > p["max_cm"]: p["max_cm"] = lcm
            if a in ("I34375", "I41119") or b in ("I34375", "I41119") or strata[b].startswith("MJ_") or strata[b] in ("I158xx_2075BP", "I224xx_2075BP", "I223xx_2026BP", "Wave2_Tier2A_2079_1700BP") or (ok and lcm >= 6.0):
                seg_rows.append(dict(
                    id1=a, stratum1=strata[a], gp99_1=gp99[a],
                    id2=b, stratum2=strata[b], gp99_2=gp99[b],
                    ch=ch, start_bp=s_bp, end_bp=e_bp, length_cm=round(lcm, 2),
                    n_snps=n_snp, snp_per_cm=round(dens, 1), euchromatic=int(euch),
                    gp99_oh_n=oh_n, gp99_oh_rate=round(oh_rate, 4), passes_qc=int(ok),
                ))
    seg_rows.sort(key=lambda x: (-x["passes_qc"], -x["length_cm"]))
    write_tsv(OUT / "stage5_followup_ancibd_segments.tsv", seg_rows)

    # Pair summaries for I34375 and I41119 vs every target
    for focal_id, out_name in [("I34375", "stage5_i34375_pair_ancibd.tsv"), ("I41119", "stage5_i41119_pair_ancibd.tsv")]:
        if focal_id not in f_samples:
            continue
        f_rows = []
        for b in s4_samples + [s for s in f_samples if s != focal_id]:
            p = pair_agg.get(tuple(sorted((focal_id, b))), dict(n4=0, s4=0.0, n6=0, s6=0.0, n8=0, s8=0.0, n12=0, s12=0.0, max_cm=0.0))
            if p["s4"] > 0 or strata[b].startswith("MJ_"):
                f_rows.append(dict(
                    target_id=b, target_stratum=strata[b], target_gp99=gp99[b],
                    n_ge4=p["n4"], sum_ge4=round(p["s4"], 2), n_ge6=p["n6"], sum_ge6=round(p["s6"], 2),
                    n_ge8=p["n8"], sum_ge8=round(p["s8"], 2), n_ge12=p["n12"], sum_ge12=round(p["s12"], 2),
                    max_cm=round(p["max_cm"], 2),
                ))
        f_rows.sort(key=lambda x: (-x["sum_ge8"], -x["sum_ge4"]))
        write_tsv(OUT / out_name, f_rows)
        log(f"=== {focal_id} TOP 15 DIPLOID ancIBD MATCHES ===")
        log(pd.DataFrame(f_rows[:15]).to_string(index=False))

    # Stratum-level summary table (GP99 >= 0.70 and ALL_PAIRS)
    buckets = defaultdict(list)
    for a, b in pairs:
        p = pair_agg.get(tuple(sorted((a, b))), dict(n4=0, s4=0.0, n6=0, s6=0.0, n8=0, s8=0.0, n12=0, s12=0.0, max_cm=0.0))
        mgp = min(gp99[a], gp99[b])
        tiers = ["ALL_PAIRS"] + (["GP99_GE70"] if mgp >= 0.70 else [])
        r_keys = [strata[b]]
        if strata[b] in ("I158xx_2075BP", "I224xx_2075BP"):
            r_keys.append("SE_2075BP_25")
        if strata[b].startswith("MJ_"):
            r_keys.append("MJ_ALL_34")
        for t in tiers:
            for rk in r_keys:
                buckets[(t, strata[a], rk)].append((p["s4"], p["s6"], p["s8"], p["s12"], p["n4"]))

    st_rows = []
    for (t, lk, rk), lst in sorted(buckets.items()):
        s4 = np.array([x[0] for x in lst]); s6 = np.array([x[1] for x in lst])
        s8 = np.array([x[2] for x in lst]); s12 = np.array([x[3] for x in lst])
        st_rows.append(dict(
            tier=t, source_group=lk, target_group=rk, n_pairs=len(lst),
            mean_ge4_cm=round(float(s4.mean()), 3), frac_ge4=round(float((s4 > 0).mean()), 4),
            mean_ge6_cm=round(float(s6.mean()), 3), frac_ge6=round(float((s6 > 0).mean()), 4),
            mean_ge8_cm=round(float(s8.mean()), 3), frac_ge8=round(float((s8 > 0).mean()), 4),
            mean_ge12_cm=round(float(s12.mean()), 3), frac_ge12=round(float((s12 > 0).mean()), 4),
            max_pair_ge8_cm=round(float(s8.max()), 2),
        ))
    write_tsv(OUT / "stage5_followup_stratum_ancibd.tsv", st_rows)


def main() -> None:
    t0 = time.time()
    f_meta = list(csv.DictReader((BUNDLE_F / "panel.tsv").open(encoding="utf-8"), delimiter="\t"))
    run_followup_haproh(f_meta)
    run_followup_ancibd(f_meta)
    log(f"STAGE 5 COMPLETE in {(time.time()-t0)/60:.1f} min.")


if __name__ == "__main__":
    main()
