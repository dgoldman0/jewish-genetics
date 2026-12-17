"""Run official hapROH (Ringbauer et al. 2021) across 1348 CE Tàrrega, 14th-century Erfurt,
1190 CE Norwich, and non-Jewish medieval European controls, plus ROQ7-depth downsampling
and MLE_ROH_Ne effective population size estimation.

Designed to run on the dedicated workstation (`geekom`) under `~/jewish-genetics/.venv_haproh`.
Strictly ingests public datasets only.
"""
from __future__ import annotations

import csv
import hashlib
import os
import shutil
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from hapsburg.PackagesSupport.fit_ne import MLE_ROH_Ne
from hapsburg.PackagesSupport.hapsburg_run import hapsb_ind

HOME = Path.home()
STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
WORK_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Read-only public dataset caches on geekom
PUB_CACHE_DIR = HOME / "dna-phase8" / "tarrega_1348_ibd_v1" / "work"
ROQ_NPZ = PUB_CACHE_DIR / "roquetes_11_called.npz"
EN_NPZ = PUB_CACHE_DIR / "erfurt_norwich_50_aut.npz"
TIER1_NPZ = PUB_CACHE_DIR / "tier1_full.npz"

SHARED_PUB = HOME / "jewish-genetics" / "shared_public"
AADR_SNP = SHARED_PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
HAPROH_REF_DIR = SHARED_PUB / "haproh_ref" / "1000g1240khdf5" / "all1240"
H5_PREFIX = str(HAPROH_REF_DIR / "chr")
META_PATH = str(HAPROH_REF_DIR / "meta_df_all.csv")
REF_TAR_SHA = SHARED_PUB / "haproh_ref" / "1000g1240khdf5.tar.gz.sha256"
REF_TAR_BYTES = SHARED_PUB / "haproh_ref" / "1000g1240khdf5.tar.gz.bytes"

TARREGA_ROSTER = [
    ("ROQ4", "ROQ4", True),
    ("ROQ2", "ROQ2", True),
    ("ROQ3", "ROQ3", True),
    ("ROQ13", "ROQ13", True),
    ("ROQ5", "ROQ5", True),
    ("ROQ7", "ROQ7", True),
    ("ROQ1", "ROQ1", True),
    ("ROQ11", "ROQ11", False),  # Below-threshold sensitivity check (~140k 1240k SNPs)
]

ERFURT_ME_PRIMARY = [
    "I13867.AG", "I14852.AG.TW", "I13864.AG", "I14736.AG", "I14741.AG.TW",
    "I14903.AG", "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG",
    "I13870.AG", "I13861.AG", "I14739.AG",
]
ERFURT_ME_REPLICATES = ["I14852.TW", "I14852.AG", "I14741.TW", "I13863.TW"]

ERFURT_EU_PRIMARY = [
    "I14738.SG", "I14847.SG", "I14740.SG", "I13862.AG", "I14904.AG",
    "I13866.AG", "I13868.AG", "I13869.AG", "I14850.AG", "I14897.AG.TW",
    "I14853.AG",
]
ERFURT_EU_REPLICATES = ["I14738.AG", "I14740.AG", "I14847.AG", "I14897.TW"]

NORWICH_PRIMARY = ["SB604.SG", "SB605.SG", "SB676.SG"]

MED_EUR_CONTROLS = [
    ("SWG001.AG", "SWG001", "Medieval_Germany"),
    ("SWG002.AG", "SWG002", "Medieval_Germany"),
    ("SWG006.AG", "SWG006", "Medieval_Germany"),
    ("R53.SG", "R53", "Medieval_Italy"),
    ("R55.SG", "R55", "Medieval_Italy"),
    ("R60.SG", "R60", "Medieval_Italy"),
    ("R63.SG", "R63", "Medieval_Italy"),
    ("I7499.AG", "I7499", "Medieval_Spain"),
    ("VK166.SG", "VK166", "Medieval_UK"),
    ("cambridgeshire1155.SG", "cambridgeshire1155", "Medieval_UK"),
]

DOWNSAMPLE_BENCHMARKS = [
    "ROQ4", "ROQ2", "ROQ3",
    "I14852.AG.TW", "I13867.AG", "I14903.AG", "I13863.AG.TW",
    "I14738.SG", "SB605.SG",
]
DOWNSAMPLE_SEEDS = [101, 102, 103]


def sha256_file(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            n += len(b)
            h.update(b)
    return n, h.hexdigest()


def infer_tech(gid: str, site: str) -> str:
    if site == "Tarrega":
        return "TW_WGS"
    if gid.endswith(".AG.TW"):
        return "AG.TW"
    if gid.endswith(".TW"):
        return "TW"
    if gid.endswith(".SG"):
        return "SG"
    if gid.endswith(".AG"):
        return "AG"
    return "UNK"


def write_inputs_manifest():
    entries = [
        ("PRJEB107193_Tarrega_11_called_2M", ROQ_NPZ, "11 medieval 1348 CE Tàrrega genomes called on 1,145,078 AADR 2M SNPs"),
        ("AADR_v66p1_Erfurt_Norwich_50_2M", EN_NPZ, "44 Erfurt + 6 Norwich medieval Jewish AADR v66.p1 rows on 1,145,078 SNPs"),
        ("AADR_v66p1_Ancient_Comparators_2M", TIER1_NPZ, "Public ancient/medieval comparator arrays (10 medieval European controls) and SNP grid metadata only"),
        ("AADR_v66p1_2M_SNP_map", AADR_SNP, "Public AADR v66.p1 2M SNP coordinates and alleles"),
    ]
    rows = []
    for label, path, note in entries:
        nbytes, digest = sha256_file(path)
        rows.append({"public_dataset": label, "bytes": nbytes, "sha256": digest, "note": note})

    ref_sha = REF_TAR_SHA.read_text().strip().split()[0]
    ref_bytes = int(REF_TAR_BYTES.read_text().strip())
    rows.append({
        "public_dataset": "Ringbauer2021_1000g1240khdf5_Zenodo4992532",
        "bytes": ref_bytes,
        "sha256": ref_sha,
        "note": "Official hapROH 1000 Genomes 1240k HDF5 reference panel (5,008 haplotypes, Zenodo 4992532, MD5 77f84e9ebf2caab5dbc5e6b6a6f28616)",
    })

    out_path = OUT_DIR / "inputs.tsv"
    with out_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["public_dataset", "bytes", "sha256", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out_path} ({len(rows)} public inputs).")


def write_packed_eigenstrat(
    base_path: Path,
    names: list[str],
    geno_mat: np.ndarray,
    snp_ids: np.ndarray,
    chroms: np.ndarray,
    cm_vals: np.ndarray,
    bps: np.ndarray,
    a1s: np.ndarray,
    a2s: np.ndarray,
):
    """Write standard packed EIGENSTRAT (.ind, .snp, .geno).
    geno_mat shape: (nind, nsnp) uint8 with 0=alt/alt, 1=het, 2=ref/ref, 3=missing.
    """
    nind, nsnp = geno_mat.shape
    with (base_path.with_suffix(".ind")).open("w") as f:
        for nm in names:
            f.write(f"{nm}\tU\tStudy02\n")

    with (base_path.with_suffix(".snp")).open("w") as f:
        for i in range(nsnp):
            f.write(f"{snp_ids[i]}\t{int(chroms[i])}\t{cm_vals[i] / 100.0:.6f}\t{int(bps[i])}\t{a1s[i]}\t{a2s[i]}\n")

    rlen = max(48, int(np.ceil(nind * 2 / 8)))
    header = f"GENO    {nind} {nsnp} 0 0".encode("ascii")
    header = header + b"\x00" * (rlen - len(header))

    mt = geno_mat.T  # (nsnp, nind)
    bits = np.zeros((nsnp, rlen * 8), dtype=np.uint8)
    bits[:, 0 : 2 * nind : 2] = (mt >> 1) & 1
    bits[:, 1 : 2 * nind : 2] = mt & 1
    packed = np.packbits(bits, axis=1)
    assert packed.shape == (nsnp, rlen)

    with (base_path.with_suffix(".geno")).open("wb") as f:
        f.write(header)
        f.write(packed.tobytes())


def summarize_roh_df(df: pd.DataFrame) -> dict:
    if len(df) == 0:
        return {
            "n_roh_4_8": 0, "sum_roh_4_8": 0.0,
            "n_roh_8_12": 0, "sum_roh_8_12": 0.0,
            "n_roh_12_20": 0, "sum_roh_12_20": 0.0,
            "n_roh_ge20": 0, "sum_roh_ge20": 0.0,
            "n_roh_4_20": 0, "sum_roh_4_20": 0.0,
            "n_roh_ge4": 0, "sum_roh_ge4": 0.0,
            "max_roh_cm": 0.0,
        }
    lens = df["lengthM"].values.astype(float) * 100.0
    m4_8 = (lens >= 4.0) & (lens < 8.0)
    m8_12 = (lens >= 8.0) & (lens < 12.0)
    m12_20 = (lens >= 12.0) & (lens < 20.0)
    m20 = lens >= 20.0
    m4_20 = (lens >= 4.0) & (lens < 20.0)
    m4 = lens >= 4.0
    return {
        "n_roh_4_8": int(m4_8.sum()), "sum_roh_4_8": float(lens[m4_8].sum()),
        "n_roh_8_12": int(m8_12.sum()), "sum_roh_8_12": float(lens[m8_12].sum()),
        "n_roh_12_20": int(m12_20.sum()), "sum_roh_12_20": float(lens[m12_20].sum()),
        "n_roh_ge20": int(m20.sum()), "sum_roh_ge20": float(lens[m20].sum()),
        "n_roh_4_20": int(m4_20.sum()), "sum_roh_4_20": float(lens[m4_20].sum()),
        "n_roh_ge4": int(m4.sum()), "sum_roh_ge4": float(lens[m4].sum()),
        "max_roh_cm": float(lens[m4].max()) if m4.any() else 0.0,
    }


def roh_bin_label(cm_len: float) -> str:
    if cm_len >= 20.0:
        return "ge20"
    if cm_len >= 12.0:
        return "12_20"
    if cm_len >= 8.0:
        return "8_12"
    return "4_8"


def fit_ne_group(roh_lists: list[list[float]], min_len: float, max_len: float) -> dict:
    """Fit MLE_ROH_Ne via exact 1D profile likelihood over haploid 2*Ne in [20, 500000]."""
    ns = np.logspace(1.3, 5.7, num=2500)
    endog = np.empty(len(roh_lists), dtype=object)
    endog[:] = roh_lists
    model = MLE_ROH_Ne(
        endog=endog,
        start_params=[1000],
        min_len=min_len,
        max_len=max_len,
        error_model=False,
        output=False,
    )
    res = model.fit_ll_profile(ns=ns, level=1.92)
    n_blocks = int(model.print_block_nr())
    h2ne = float(res["coef"].iloc[0])
    h2ne_lo = float(res["0.025"].iloc[0])
    h2ne_hi = float(res["0.975"].iloc[0])
    at_upper_bound = h2ne_hi >= ns[-2]
    at_mle_upper = h2ne >= ns[-2]
    return {
        "n_inds": len(roh_lists),
        "n_blocks": n_blocks,
        "two_ne_mle": round(h2ne, 1),
        "two_ne_ci_lo": round(h2ne_lo, 1),
        "two_ne_ci_hi": round(h2ne_hi, 1),
        "ne_diploid_mle": round(h2ne / 2.0, 1),
        "ne_diploid_ci_lo": round(h2ne_lo / 2.0, 1),
        "ne_diploid_ci_hi": round(h2ne_hi / 2.0, 1),
        "upper_censored": bool(at_upper_bound),
        "mle_at_upper": bool(at_mle_upper),
    }


def main():
    t_start = time.time()
    write_inputs_manifest()

    # 1. Load public SNP grid & 1000G 1240k intersection mask
    print("Loading strictly public genotype caches and 1000G 1240k positions...")
    with np.load(TIER1_NPZ, allow_pickle=True) as t1:
        chrom = t1["chrom"].astype(int)
        bp37 = t1["bp37"].astype(int)
        cm = t1["cm"].astype(float)
        anc_ids = [str(x) for x in t1["anc_ids"]]
        anc_geno = t1["anc_geno"]  # strictly public ancient comparator rows only

    mask_h5 = np.zeros(len(chrom), dtype=bool)
    for c in range(1, 23):
        with h5py.File(f"{H5_PREFIX}{c}.hdf5", "r") as f:
            pos_h5 = f["variants/POS"][:]
        idx_c = np.where(chrom == c)[0]
        mask_h5[idx_c[np.isin(bp37[idx_c], pos_h5)]] = True
    idx_keep = np.where(mask_h5)[0]
    print(f"1000G 1240k intersection with AADR 2M grid: {len(idx_keep):,} autosomal SNPs.")

    snp_df = pd.read_csv(
        AADR_SNP, sep=r"\s+", header=None, names=["id", "chr", "cm", "bp", "a1", "a2"]
    )
    snp_key = snp_df.drop_duplicates(["chr", "bp"]).set_index(["chr", "bp"])
    c_k = chrom[idx_keep]
    b_k = bp37[idx_keep]
    cm_k = cm[idx_keep]
    sub_snp = snp_key.loc[list(zip(c_k, b_k))]
    id_k = sub_snp["id"].values
    a1_k = sub_snp["a1"].values
    a2_k = sub_snp["a2"].values

    roq = np.load(ROQ_NPZ, allow_pickle=True)
    roq_ids = [str(x) for x in roq["individuals"]]
    roq_geno = roq["merged_geno"]

    en = np.load(EN_NPZ, allow_pickle=True)
    en_ids = [str(x) for x in en["genetic_id"]]
    en_geno = en["aut_geno"]

    # 2. Assemble 53 primary + replicate rows
    meta_rows = []
    geno_rows = []

    for gid, iid, is_prim in TARREGA_ROSTER:
        i = roq_ids.index(gid)
        g_full = roq_geno[i]
        g_1240 = g_full[idx_keep]
        meta_rows.append({
            "run_id": gid,
            "genetic_id": gid,
            "indiv_id": iid,
            "site": "Tarrega",
            "cohort": "Tarrega_1348",
            "is_primary": is_prim,
            "tech": "TW_WGS",
            "n_snps_2m": int((g_full != 3).sum()),
            "n_snps_1240k": int((g_1240 != 3).sum()),
            "aadr_roh20": "NA",
            "sex": "NA",
            "age": "NA",
            "mt": "NA",
            "family_rel": "NA",
            "is_downsampled": False,
            "ds_source": "",
            "ds_seed": 0,
        })
        geno_rows.append(g_1240)

    def add_en_list(gids: list[str], cohort: str, is_prim: bool):
        for gid in gids:
            i = en_ids.index(gid)
            g_full = en_geno[i]
            g_1240 = g_full[idx_keep]
            site = str(en["site"][i])
            meta_rows.append({
                "run_id": gid,
                "genetic_id": gid,
                "indiv_id": str(en["indiv_id"][i]),
                "site": site,
                "cohort": cohort,
                "is_primary": is_prim,
                "tech": infer_tech(gid, site),
                "n_snps_2m": int((g_full != 3).sum()),
                "n_snps_1240k": int((g_1240 != 3).sum()),
                "aadr_roh20": str(en["roh20"][i]),
                "sex": str(en["sex"][i]),
                "age": str(en["age"][i]),
                "mt": str(en["mt"][i]),
                "family_rel": str(en["family_rel"][i]),
                "is_downsampled": False,
                "ds_source": "",
                "ds_seed": 0,
            })
            geno_rows.append(g_1240)

    add_en_list(ERFURT_ME_PRIMARY, "Erfurt_ME", True)
    add_en_list(ERFURT_ME_REPLICATES, "Erfurt_ME", False)
    add_en_list(ERFURT_EU_PRIMARY, "Erfurt_EU", True)
    add_en_list(ERFURT_EU_REPLICATES, "Erfurt_EU", False)
    add_en_list(NORWICH_PRIMARY, "Norwich_1190", True)

    for gid, iid, region in MED_EUR_CONTROLS:
        i = anc_ids.index(gid)
        g_full = anc_geno[i]
        g_1240 = g_full[idx_keep]
        meta_rows.append({
            "run_id": gid,
            "genetic_id": gid,
            "indiv_id": iid,
            "site": region,
            "cohort": "Medieval_Europe_Control",
            "is_primary": True,
            "tech": infer_tech(gid, region),
            "n_snps_2m": int((g_full != 3).sum()),
            "n_snps_1240k": int((g_1240 != 3).sum()),
            "aadr_roh20": "NA",
            "sex": "NA",
            "age": "NA",
            "mt": "NA",
            "family_rel": "NA",
            "is_downsampled": False,
            "ds_source": "",
            "ds_seed": 0,
        })
        geno_rows.append(g_1240)

    # 3. Add 27 ROQ7-depth downsampled sensitivity copies
    roq7_meta = [m for m in meta_rows if m["run_id"] == "ROQ7"][0]
    roq7_n1240 = roq7_meta["n_snps_1240k"]
    print(f"ROQ7 exact 1240k-overlap called SNP target for downsampling: {roq7_n1240:,}")

    run_id_to_geno = {m["run_id"]: g for m, g in zip(meta_rows, geno_rows)}
    run_id_to_meta = {m["run_id"]: m for m in meta_rows}
    for src in DOWNSAMPLE_BENCHMARKS:
        g_src = run_id_to_geno[src]
        m_src = run_id_to_meta[src]
        called_idx = np.where(g_src != 3)[0]
        assert len(called_idx) > roq7_n1240, f"{src} has fewer SNPs than ROQ7!"
        for seed in DOWNSAMPLE_SEEDS:
            rng = np.random.default_rng(seed)
            g_ds = g_src.copy()
            drop = rng.choice(called_idx, size=len(called_idx) - roq7_n1240, replace=False)
            g_ds[drop] = 3
            ds_id = f"{src}__dsROQ7_s{seed}"
            meta_rows.append({
                "run_id": ds_id,
                "genetic_id": src,
                "indiv_id": m_src["indiv_id"],
                "site": m_src["site"],
                "cohort": m_src["cohort"],
                "is_primary": False,
                "tech": m_src["tech"],
                "n_snps_2m": m_src["n_snps_2m"],
                "n_snps_1240k": int((g_ds != 3).sum()),
                "aadr_roh20": m_src["aadr_roh20"],
                "sex": m_src["sex"],
                "age": m_src["age"],
                "mt": m_src["mt"],
                "family_rel": m_src["family_rel"],
                "is_downsampled": True,
                "ds_source": src,
                "ds_seed": seed,
            })
            geno_rows.append(g_ds)

    # 4. Write packed EIGENSTRAT for all 80 runs
    es_base = WORK_DIR / "haproh_cohort_80"
    geno_mat = np.vstack(geno_rows).astype(np.uint8)
    names = [m["run_id"] for m in meta_rows]
    t_es = time.time()
    write_packed_eigenstrat(es_base, names, geno_mat, id_k, c_k, cm_k, b_k, a1_k, a2_k)
    print(f"Wrote packed EIGENSTRAT ({len(names)} runs x {geno_mat.shape[1]:,} SNPs) in {time.time() - t_es:.1f}s.")

    # 5. Execute official hapROH across all 80 runs
    roh_work = WORK_DIR / "haproh_out"
    roh_work.mkdir(parents=True, exist_ok=True)
    results_by_run: dict[str, dict] = {}
    segments_all: list[dict] = []
    roh_lens_by_run: dict[str, list[float]] = {}

    for idx_r, m in enumerate(meta_rows, 1):
        rid = m["run_id"]
        t1_r = time.time()
        csv_path = roh_work / f"{rid}_roh_full.csv"
        if not csv_path.exists():
            hapsb_ind(
                iid=rid,
                chs=range(1, 23),
                path_targets=str(es_base),
                h5_path1000g=H5_PREFIX,
                meta_path_ref=META_PATH,
                folder_out=str(roh_work),
                prefix_out="",
                e_model="haploid",
                p_model="Eigenstrat",
                readcounts=False,
                delete=False,
                output=False,
                save=True,
                logfile=False,
                combine=True,
                processes=12,
            )
        df = pd.read_csv(csv_path) if csv_path.exists() else pd.DataFrame(columns=["Start", "End", "StartM", "EndM", "length", "lengthM", "iid", "ch", "StartPos", "EndPos"])
        summ = summarize_roh_df(df)
        results_by_run[rid] = summ
        roh_lens_by_run[rid] = [float(x) * 100.0 for x in df["lengthM"].values] if len(df) else []

        if not m["is_downsampled"] and len(df) > 0:
            for _, row in df.sort_values(["ch", "StartM"]).iterrows():
                lcm = float(row["lengthM"]) * 100.0
                if lcm < 4.0:
                    continue
                segments_all.append({
                    "genetic_id": m["genetic_id"],
                    "indiv_id": m["indiv_id"],
                    "cohort": m["cohort"],
                    "is_primary": m["is_primary"],
                    "ch": int(row["ch"]),
                    "start_bp": int(row["StartPosGRCh37"]) if "StartPosGRCh37" in df.columns else -1,
                    "end_bp": int(row["EndPosGRCh37"]) if "EndPosGRCh37" in df.columns else -1,
                    "start_cm": round(float(row["StartM"]) * 100.0, 4),
                    "end_cm": round(float(row["EndM"]) * 100.0, 4),
                    "length_cm": round(lcm, 4),
                    "n_snps": int(row["length"]),
                    "bin": roh_bin_label(lcm),
                })

        # Remove bulky per-chromosome posterior directories immediately
        ind_dir = roh_work / rid
        if ind_dir.exists():
            shutil.rmtree(ind_dir)

        dt = time.time() - t1_r
        print(
            f"[{idx_r:2d}/{len(meta_rows)}] {rid:28s} ({m['n_snps_1240k']:7,d} SNPs): "
            f"4-8={summ['sum_roh_4_8']:5.1f}  8-12={summ['sum_roh_8_12']:5.1f}  "
            f"12-20={summ['sum_roh_12_20']:5.1f}  4-20={summ['sum_roh_4_20']:5.1f}  "
            f">=20={summ['sum_roh_ge20']:5.1f}  tot={summ['sum_roh_ge4']:5.1f} cM ({dt:.1f}s)",
            flush=True,
        )

    # 6. Write outputs/haproh_summary.tsv (53 primary + replicate rows)
    summary_fields = [
        "genetic_id", "indiv_id", "site", "cohort", "is_primary", "tech",
        "n_snps_2m", "n_snps_1240k",
        "n_roh_4_8", "sum_roh_4_8", "n_roh_8_12", "sum_roh_8_12",
        "n_roh_12_20", "sum_roh_12_20", "n_roh_ge20", "sum_roh_ge20",
        "n_roh_4_20", "sum_roh_4_20", "n_roh_ge4", "sum_roh_ge4",
        "max_roh_cm", "aadr_roh20", "sex", "age", "mt", "family_rel",
    ]
    summary_rows = []
    for m in meta_rows:
        if m["is_downsampled"]:
            continue
        s = results_by_run[m["run_id"]]
        r = {k: m[k] for k in ["genetic_id", "indiv_id", "site", "cohort", "is_primary", "tech", "n_snps_2m", "n_snps_1240k", "aadr_roh20", "sex", "age", "mt", "family_rel"]}
        for k, v in s.items():
            r[k] = round(v, 3) if isinstance(v, float) else v
        summary_rows.append(r)

    with (OUT_DIR / "haproh_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=summary_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    # 7. Write outputs/haproh_segments.tsv
    seg_fields = ["genetic_id", "indiv_id", "cohort", "is_primary", "ch", "start_bp", "end_bp", "start_cm", "end_cm", "length_cm", "n_snps", "bin"]
    with (OUT_DIR / "haproh_segments.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=seg_fields, delimiter="\t")
        w.writeheader()
        w.writerows(segments_all)

    # 8. Write outputs/haproh_downsampled_sensitivity.tsv
    ds_rows = []
    for src in DOWNSAMPLE_BENCHMARKS:
        full_s = results_by_run[src]
        full_m = run_id_to_meta[src]
        seed_ss = [results_by_run[f"{src}__dsROQ7_s{sd}"] for sd in DOWNSAMPLE_SEEDS]
        row = {
            "genetic_id": src,
            "cohort": full_m["cohort"],
            "full_n_snps_1240k": full_m["n_snps_1240k"],
            "ds_n_snps_1240k": roq7_n1240,
            "full_sum_4_8": round(full_s["sum_roh_4_8"], 3),
            "ds_sum_4_8_mean": round(float(np.mean([x["sum_roh_4_8"] for x in seed_ss])), 3),
            "ds_sum_4_8_sd": round(float(np.std([x["sum_roh_4_8"] for x in seed_ss], ddof=1)), 3),
            "full_sum_8_12": round(full_s["sum_roh_8_12"], 3),
            "ds_sum_8_12_mean": round(float(np.mean([x["sum_roh_8_12"] for x in seed_ss])), 3),
            "ds_sum_8_12_sd": round(float(np.std([x["sum_roh_8_12"] for x in seed_ss], ddof=1)), 3),
            "full_sum_12_20": round(full_s["sum_roh_12_20"], 3),
            "ds_sum_12_20_mean": round(float(np.mean([x["sum_roh_12_20"] for x in seed_ss])), 3),
            "ds_sum_12_20_sd": round(float(np.std([x["sum_roh_12_20"] for x in seed_ss], ddof=1)), 3),
            "full_sum_4_20": round(full_s["sum_roh_4_20"], 3),
            "ds_sum_4_20_mean": round(float(np.mean([x["sum_roh_4_20"] for x in seed_ss])), 3),
            "ds_sum_4_20_sd": round(float(np.std([x["sum_roh_4_20"] for x in seed_ss], ddof=1)), 3),
            "full_sum_ge20": round(full_s["sum_roh_ge20"], 3),
            "ds_sum_ge20_mean": round(float(np.mean([x["sum_roh_ge20"] for x in seed_ss])), 3),
            "ds_sum_ge20_sd": round(float(np.std([x["sum_roh_ge20"] for x in seed_ss], ddof=1)), 3),
            "full_sum_ge4": round(full_s["sum_roh_ge4"], 3),
            "ds_sum_ge4_mean": round(float(np.mean([x["sum_roh_ge4"] for x in seed_ss])), 3),
            "ds_sum_ge4_sd": round(float(np.std([x["sum_roh_ge4"] for x in seed_ss], ddof=1)), 3),
            "retention_4_20": round(float(np.mean([x["sum_roh_4_20"] for x in seed_ss])) / full_s["sum_roh_4_20"], 3) if full_s["sum_roh_4_20"] > 0 else "NA",
            "retention_ge4": round(float(np.mean([x["sum_roh_ge4"] for x in seed_ss])) / full_s["sum_roh_ge4"], 3) if full_s["sum_roh_ge4"] > 0 else "NA",
        }
        ds_rows.append(row)

    with (OUT_DIR / "haproh_downsampled_sensitivity.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ds_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ds_rows)

    # 9. Fit MLE_ROH_Ne across cohorts (both 4-20 cM primary and 4-12 cM sensitivity)
    ne_groups = [
        ("Tarrega_all_7", ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ7", "ROQ1"]),
        ("Tarrega_excl_ROQ7", ["ROQ4", "ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1"]),
        ("Tarrega_local_core_5", ["ROQ2", "ROQ3", "ROQ13", "ROQ5", "ROQ1"]),
        ("Tarrega_ROQ7_ROQ4", ["ROQ7", "ROQ4"]),
        ("Erfurt_ME_all_13", ERFURT_ME_PRIMARY),
        ("Erfurt_ME_excl_I14852_12", [x for x in ERFURT_ME_PRIMARY if x != "I14852.AG.TW"]),
        ("Erfurt_ME_ge300k_excl_I14852_7", [x for x in ERFURT_ME_PRIMARY if x != "I14852.AG.TW" and run_id_to_meta[x]["n_snps_1240k"] >= 300_000]),
        ("Erfurt_EU_all_11", ERFURT_EU_PRIMARY),
        ("Norwich_1190_3", NORWICH_PRIMARY),
        ("Medieval_Europe_Control_10", [x[0] for x in MED_EUR_CONTROLS]),
        ("Single_ROQ7", ["ROQ7"]),
        ("Single_I14852_AG_TW", ["I14852.AG.TW"]),
    ]
    ne_rows = []
    for bin_label, lo_cm, hi_cm in [("4_20cM", 4.0, 20.0), ("4_12cM", 4.0, 12.0)]:
        for gname, members in ne_groups:
            lists = [roh_lens_by_run[m] for m in members]
            fit = fit_ne_group(lists, min_len=lo_cm, max_len=hi_cm)
            ne_rows.append({"group": gname, "roh_window": bin_label, **fit})

    with (OUT_DIR / "haproh_ne_estimates.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ne_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ne_rows)

    # 10. Print Hard Validation Gate Audit
    print("\n================ VALIDATION GATE AUDIT ================")
    pub_x, got_y, ids_cal = [], [], []
    for r in summary_rows:
        try:
            v_pub = float(r["aadr_roh20"])
        except ValueError:
            continue
        pub_x.append(v_pub)
        got_y.append(float(r["sum_roh_ge20"]))
        ids_cal.append(r["genetic_id"])
    r_all = float(np.corrcoef(pub_x, got_y)[0, 1])
    erf_pairs = [(x, y, g) for x, y, g in zip(pub_x, got_y, ids_cal) if not g.startswith("SB")]
    r_erf = float(np.corrcoef([p[0] for p in erf_pairs], [p[1] for p in erf_pairs])[0, 1])
    print(f"Gate 1 (AADR ROH>20 calibration): n={len(pub_x)} Erfurt+Norwich r={r_all:.4f}; n={len(erf_pairs)} Erfurt-only r={r_erf:.4f}")
    for x, y, g in zip(pub_x, got_y, ids_cal):
        if x > 0 or y > 0:
            print(f"   {g:15s}: AADR={x:6.2f} cM, hapROH={y:6.2f} cM (diff={y - x:+6.2f})")

    print("\nGate 2 (Technical replicates 4-20 cM / total >=4 cM):")
    by_gid = {r["genetic_id"]: r for r in summary_rows}
    for a, b in [
        ("I14738.AG", "I14738.SG"), ("I14740.AG", "I14740.SG"), ("I14847.AG", "I14847.SG"),
        ("I14852.TW", "I14852.AG.TW"), ("I14852.AG", "I14852.AG.TW"),
        ("I13863.TW", "I13863.AG.TW"), ("I14741.TW", "I14741.AG.TW"), ("I14897.TW", "I14897.AG.TW"),
    ]:
        ra, rb = by_gid[a], by_gid[b]
        print(f"   {a:13s} ({ra['sum_roh_4_20']:5.1f} / {ra['sum_roh_ge4']:5.1f}) vs {b:13s} ({rb['sum_roh_4_20']:5.1f} / {rb['sum_roh_ge4']:5.1f})")

    ctrl_4_20 = [r["sum_roh_4_20"] for r in summary_rows if r["cohort"] == "Medieval_Europe_Control"]
    me_4_20 = [r["sum_roh_4_20"] for r in summary_rows if r["cohort"] == "Erfurt_ME" and r["is_primary"]]
    eu_4_20 = [r["sum_roh_4_20"] for r in summary_rows if r["cohort"] == "Erfurt_EU" and r["is_primary"]]
    tar_4_20 = [r["sum_roh_4_20"] for r in summary_rows if r["cohort"] == "Tarrega_1348" and r["is_primary"]]
    nor_4_20 = [r["sum_roh_4_20"] for r in summary_rows if r["cohort"] == "Norwich_1190" and r["is_primary"]]
    print(f"\nGate 3 (Cohort 4-20 cM mean / median):")
    for lbl, arr in [
        ("Medieval_Europe_Control (n=10)", ctrl_4_20),
        ("Tarrega_1348 (n=7)", tar_4_20),
        ("Erfurt_EU (n=11)", eu_4_20),
        ("Erfurt_ME (n=13)", me_4_20),
        ("Norwich_1190 (n=3)", nor_4_20),
    ]:
        print(f"   {lbl:32s}: mean={np.mean(arr):6.2f} cM, median={np.median(arr):6.2f} cM, range=[{np.min(arr):.1f}, {np.max(arr):.1f}]")

    print(f"\nTotal runtime: {(time.time() - t_start) / 60.0:.2f} min.")


if __name__ == "__main__":
    main()
