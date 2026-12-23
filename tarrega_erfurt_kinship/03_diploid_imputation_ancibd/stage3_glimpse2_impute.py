"""Stage 3 of 03_diploid_imputation_ancibd (runs on geekom):
1. Terminal damage-mask BAM base qualities (BQ=2 on damaged ends per empirical bam_qc_damage.tsv).
2. Run GLIMPSE2 v2.1.0 imputation + ligation across all 32 Tàrrega + Erfurt BAMs (chr1-22 + chrX),
   storing durable ligated BCFs under ~/jewish-genetics/shared_public/derived_calls/te32_glimpse2/
   (symlinked into work/glimpse2/ligated/).
3. Optionally stream the 3 high-coverage 1190 CE Norwich shotgun BAMs (SB604, SB605, SB676)
   one-by-one into GLIMPSE2, storing durable ligated BCFs in shared_public/derived_calls/norwich_prjeb55223/.
   Raw and masked BAMs stay on disk by default; pass --release-bams to remove them only after
   durable ligated BCFs are verified and recorded.
4. Run imputation quality & technical-replicate concordance gate -> outputs/imputation_qc.tsv.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pysam

HOME = Path.home()
STUDY_DIR = Path(__file__).resolve().parent
REPO_ROOT = STUDY_DIR.parents[1]
for _p in (str(REPO_ROOT), str(HOME / "jewish-genetics")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from derived_cache import (
    bind_durable_dir,
    default_derived_root,
    release_inputs_if_verified,
    verify_and_record_derived,
)

WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"
MANIFEST_PATH = STUDY_DIR / "ena_manifest.tsv"

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
BCFTOOLS = str(BIO_BIN / "bcftools")

GLIMPSE_DIR = HOME / "jewish-genetics" / "tools" / "glimpse2"
G_PHASE = str(GLIMPSE_DIR / "GLIMPSE2_phase_static")
G_LIGATE = str(GLIMPSE_DIR / "GLIMPSE2_ligate_static")

PANEL_DIR = HOME / "jewish-genetics" / "shared_public" / "refs" / "1000g_phase3_b37"
REF_BIN_DIR = PANEL_DIR / "glimpse2_ref"
CHUNKS_DIR = PANEL_DIR / "glimpse2_chunks"
HS37_FA = HOME / "jewish-genetics" / "shared_public" / "refs" / "hs37d5" / "hs37d5.fa"
HAPROH_REF = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"

DERIVED_ROOT = default_derived_root()
DERIVED_TE32 = DERIVED_ROOT / "te32_glimpse2"
DERIVED_NOR = DERIVED_ROOT / "norwich_prjeb55223"

BAM_ERF_DIR = WORK_DIR / "bams_erfurt"
BAM_TAR_DIR = WORK_DIR / "bams_tarrega"
BAM_MASK_DIR = WORK_DIR / "bams_masked"
BAM_NOR_TMP = WORK_DIR / "bams_norwich_tmp"
G_WORK = WORK_DIR / "glimpse2"
LIG_DIR = DERIVED_TE32 / "ligated"
NOR_LIG_DIR = DERIVED_NOR / "ligated"


def run_cmd(cmd: list[str] | str, shell: bool = False):
    subprocess.run(cmd, shell=shell, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)


def choose_trim_bp(qc_row: dict) -> int:
    c1 = float(qc_row["ct_5p_pos1_pct"])
    c2 = float(qc_row["ct_5p_pos2_pct"])
    g1 = float(qc_row["ga_3p_pos1_pct"])
    g2 = float(qc_row["ga_3p_pos2_pct"])
    if max(c1, g1) <= 1.5:
        return 0
    if max(c2, g2) < 2.0:
        return 2
    return 5


def mask_bam_ends(src_bam: Path, dst_bam: Path, trim_bp: int) -> Path:
    dst_bai = dst_bam.with_name(dst_bam.name + ".bai")
    if dst_bam.exists() and dst_bai.exists():
        return dst_bam
    if trim_bp == 0:
        if dst_bam.is_symlink() or dst_bam.exists():
            dst_bam.unlink()
        dst_bam.symlink_to(src_bam)
        src_bai = src_bam.with_name(src_bam.name + ".bai")
        if dst_bai.is_symlink() or dst_bai.exists():
            dst_bai.unlink()
        dst_bai.symlink_to(src_bai)
        return dst_bam

    tmp_bam = dst_bam.with_name(dst_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(src_bam), "rb") as fin, pysam.AlignmentFile(str(tmp_bam), "wb", header=fin.header) as fout:
        for aln in fin.fetch(until_eof=True):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            quals = aln.query_qualities
            if quals is not None and len(quals) > 2 * trim_bp:
                qarr = bytearray(quals)
                for k in range(trim_bp):
                    qarr[k] = 2
                    qarr[-1 - k] = 2
                aln.query_qualities = qarr
            fout.write(aln)
    tmp_bam.replace(dst_bam)
    run_cmd([SAMTOOLS, "index", str(dst_bam)])
    return dst_bam


def impute_batch(batch_tag: str, bamlist_path: Path, samples_ploidy_x: Path, chrs: list[str], out_prefix: Path):
    """Run GLIMPSE2_phase + GLIMPSE2_ligate across specified chromosomes for a BAM list."""
    chunk_out_root = G_WORK / f"chunks_{batch_tag}"
    chunk_out_root.mkdir(parents=True, exist_ok=True)

    # Collect all (ch, idx, bin_ref, out_bcf) jobs
    jobs = []
    chr_chunk_bcfs: dict[str, list[Path]] = {}
    for ch in chrs:
        lig_bcf = out_prefix.with_name(f"{out_prefix.name}.chr{ch}.bcf")
        lig_csi = lig_bcf.with_name(lig_bcf.name + ".csi")
        if lig_bcf.exists() and lig_csi.exists():
            continue
        chunks_txt = CHUNKS_DIR / f"chunks_chr{ch}.txt"
        lines = [ln.strip().split("\t") for ln in chunks_txt.read_text().splitlines() if ln.strip()]
        cdir = chunk_out_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs_c = []
        for idx, parts in enumerate(lines):
            irg = parts[2]
            irg_clean = irg.replace(":", "_").replace("-", "_")
            bin_ref = REF_BIN_DIR / f"chr{ch}" / f"1000G_chr{ch}_{irg_clean}.bin"
            assert bin_ref.exists(), f"Missing binary ref: {bin_ref}"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs_c.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bin_ref, obcf))
        chr_chunk_bcfs[ch] = bcfs_c

    if jobs:
        print(f"[GLIMPSE2 {batch_tag}] Running {len(jobs)} chunk imputation jobs across {len(chr_chunk_bcfs)} chrs...", flush=True)
        t0 = time.time()
        done_n = 0

        def run_one_chunk(job):
            ch, bin_ref, obcf = job
            tmp_bcf = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                G_PHASE, "--bam-list", str(bamlist_path),
                "--reference", str(bin_ref),
                "--output", str(tmp_bcf),
                "--threads", "2",
            ]
            if ch == "X":
                cmd.extend(["--samples-file", str(samples_ploidy_x)])
            run_cmd(cmd)
            tmp_bcf.replace(obcf)
            run_cmd([BCFTOOLS, "index", "-f", str(obcf)])
            return ch

        with ThreadPoolExecutor(max_workers=8) as ex:
            for fut in as_completed([ex.submit(run_one_chunk, j) for j in jobs]):
                fut.result()
                done_n += 1
                if done_n % 100 == 0 or done_n == len(jobs):
                    print(f"  [{batch_tag}] {done_n}/{len(jobs)} chunks done ({(time.time()-t0)/60:.1f} min)", flush=True)

    # Ligate per chromosome
    for ch, bcfs_c in chr_chunk_bcfs.items():
        lig_bcf = out_prefix.with_name(f"{out_prefix.name}.chr{ch}.bcf")
        list_txt = chunk_out_root / f"ligate_chr{ch}.txt"
        list_txt.write_text("\n".join(str(p) for p in bcfs_c) + "\n")
        tmp_lig = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([G_LIGATE, "--input", str(list_txt), "--output", str(tmp_lig), "--threads", "4"])
        tmp_lig.replace(lig_bcf)
        run_cmd([BCFTOOLS, "index", "-f", str(lig_bcf)])
        # Delete chunk BCFs immediately after ligation
        shutil.rmtree(chunk_out_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_out_root, ignore_errors=True)
    print(f"[GLIMPSE2 {batch_tag}] Ligation complete across {len(chrs)} chromosomes.", flush=True)


def stream_norwich_one(row: dict, chrs: list[str], release_bams: bool = False) -> tuple[dict, dict]:
    """Download one Norwich shotgun BAM, check QC/damage, impute chr1-22+X into durable derived_calls."""
    sid = row["sample_id"]
    out_prefix = NOR_LIG_DIR / f"norwich_{sid}"
    lig_bcfs = [NOR_LIG_DIR / f"norwich_{sid}.chr{c}.bcf" for c in chrs]
    all_done = all(p.exists() and p.with_name(p.name + ".csi").exists() for p in lig_bcfs)

    if str(STUDY_DIR) not in sys.path:
        sys.path.insert(0, str(STUDY_DIR))
    import stage1_prepare_data as s1

    prov_cache = NOR_LIG_DIR / f"norwich_{sid}.provenance"
    qc_cache = NOR_LIG_DIR / f"norwich_{sid}.qc.tsv"
    if all_done and prov_cache.exists() and qc_cache.exists():
        n, md5, sha = prov_cache.read_text().strip().split("\t")
        with qc_cache.open() as f:
            qc_row = list(csv.DictReader(f, delimiter="\t"))[0]
        verify_and_record_derived(
            DERIVED_ROOT, DERIVED_NOR, [prov_cache, qc_cache] + lig_bcfs, origin="03_diploid_imputation_ancibd"
        )
        print(f"[Norwich {sid}] Already imputed in durable archive, reusing ligated BCFs.", flush=True)
        return {
            "public_dataset": f"{row['study_accession']}_{row['run_accession']}_{sid}",
            "bytes": int(n),
            "sha256": sha,
            "note": f"Public 1190 CE Norwich shotgun BAM (MD5 {md5}; imputed and archived in derived_calls)",
        }, qc_row

    bam_path = BAM_NOR_TMP / f"{sid}.bam"
    t0 = time.time()
    print(f"[Norwich {sid}] Downloading {int(row['bytes'])/1e9:.1f} GB shotgun BAM from ENA...", flush=True)
    n, md5, sha = s1.download_file(row["url"], bam_path, expected_md5=row["md5"])
    prov_cache.write_text(f"{n}\t{md5}\t{sha}\n")
    run_cmd([SAMTOOLS, "index", "-@4", str(bam_path)])

    qc_row = s1.qc_and_damage_one(sid, "Norwich_1190", bam_path, HS37_FA)
    with qc_cache.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(qc_row.keys()), delimiter="\t")
        w.writeheader()
        w.writerow(qc_row)
    trim = choose_trim_bp(qc_row)
    print(f"[Norwich {sid}] QC: reads={qc_row['aut_mapped_reads']:,}, sex={qc_row['sex_call']}, C->T1={qc_row['ct_5p_pos1_pct']}%, trim={trim}bp", flush=True)

    masked = mask_bam_ends(bam_path, BAM_NOR_TMP / f"{sid}.masked.bam", trim)
    bl = G_WORK / f"bamlist_{sid}.txt"
    bl.write_text(f"{masked} {sid}\n")
    px = G_WORK / f"ploidy_x_{sid}.txt"
    px.write_text(f"{sid} {1 if qc_row['sex_call'] == 'M' else 2}\n")

    impute_batch(sid, bl, px, chrs, out_prefix)

    release_inputs_if_verified(
        release_enabled=release_bams,
        raw_paths=[
            bam_path,
            bam_path.with_name(bam_path.name + ".bai"),
            BAM_NOR_TMP / f"{sid}.masked.bam",
            BAM_NOR_TMP / f"{sid}.masked.bam.bai",
        ],
        durable_root=DERIVED_ROOT,
        cohort_dir=DERIVED_NOR,
        required_derived=[prov_cache, qc_cache] + lig_bcfs,
        origin="03_diploid_imputation_ancibd",
        label=sid,
    )
    print(f"[Norwich {sid}] Imputed in {(time.time()-t0)/60:.1f} min.", flush=True)
    return {
        "public_dataset": f"{row['study_accession']}_{row['run_accession']}_{sid}",
        "bytes": n,
        "sha256": sha,
        "note": f"Public 1190 CE Norwich shotgun BAM (MD5 {md5}; imputed and archived in derived_calls)",
    }, qc_row


def run_imputation_qc(chrs_aut: list[str], bcf_prefix: str = "te32"):
    """Compute per-sample GP>=0.99 / GP>=0.95 / het rate on 1240k SNPs + I14852.AG vs AG.TW concordance."""
    print(f"\n=== Computing Imputation QC on 1,101,064 1240k SNPs across {bcf_prefix} genomes ===", flush=True)
    from cyvcf2 import VCF

    # Determine sample list from chr22
    v22 = VCF(str(LIG_DIR / f"{bcf_prefix}.chr22.bcf"))
    samples = list(v22.samples)
    v22.close()
    ns = len(samples)

    tot_1240 = 0
    gp99 = np.zeros(ns, dtype=np.int64)
    gp95 = np.zeros(ns, dtype=np.int64)
    het99 = np.zeros(ns, dtype=np.int64)
    info_sum = 0.0

    idx_52_ag = samples.index("I14852.AG")
    idx_52_tw = samples.index("I14852.AG.TW")
    rep_both99 = 0
    rep_exact_match = 0
    rep_both_all = 0
    rep_match_all = 0

    for ch in chrs_aut:
        with h5py.File(str(HAPROH_REF / f"chr{ch}.hdf5"), "r") as f:
            pos_1240 = set(int(x) for x in f["variants/POS"][:])
        vcf = VCF(str(LIG_DIR / f"{bcf_prefix}.chr{ch}.bcf"))
        for var in vcf:
            if var.POS not in pos_1240:
                continue
            tot_1240 += 1
            info_v = var.INFO.get("INFO")
            if info_v is not None:
                info_sum += float(info_v)
            gp = var.format("GP")  # (ns, 3)
            max_gp = np.max(gp, axis=1)
            gt_call = np.argmax(gp, axis=1)  # 0, 1, 2
            m99 = max_gp >= 0.99
            m95 = max_gp >= 0.95
            gp99 += m99
            gp95 += m95
            het99 += (m99 & (gt_call == 1))

            rep_both_all += 1
            if gt_call[idx_52_ag] == gt_call[idx_52_tw]:
                rep_match_all += 1
            if m99[idx_52_ag] and m99[idx_52_tw]:
                rep_both99 += 1
                if gt_call[idx_52_ag] == gt_call[idx_52_tw]:
                    rep_exact_match += 1
        vcf.close()

    rows = []
    for i, sid in enumerate(samples):
        rows.append({
            "sample_id": sid,
            "n_1240k_sites": tot_1240,
            "n_gp99": int(gp99[i]),
            "frac_gp99": round(float(gp99[i]) / tot_1240, 4),
            "frac_gp95": round(float(gp95[i]) / tot_1240, 4),
            "het_rate_gp99": round(float(het99[i]) / max(1, int(gp99[i])), 4),
        })
    with (OUT_DIR / "imputation_qc.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    conc99 = rep_exact_match / max(1, rep_both99)
    conc_all = rep_match_all / max(1, rep_both_all)
    print(f"Imputed 1240k sites: {tot_1240:,}, mean INFO={info_sum/max(1,tot_1240):.4f}")
    print(f"Gate 1 (I14852.AG vs I14852.AG.TW concordance): GP>=0.99 = {conc99:.5f} ({rep_exact_match:,}/{rep_both99:,}); all sites = {conc_all:.5f}")
    for r in rows:
        if r["sample_id"] in ("ROQ7", "ROQ4", "ROQ2", "ROQ1", "I14852.AG.TW", "I14852.AG", "I13867.AG", "SB604.SG", "SB605.SG"):
            print(f"  {r['sample_id']:14s}: GP>=0.99={r['frac_gp99']:.4f} ({r['n_gp99']:,}), GP>=0.95={r['frac_gp95']:.4f}, het99={r['het_rate_gp99']:.4f}")


def configure_storage(derived_root_override: str | None = None):
    global DERIVED_ROOT, DERIVED_TE32, DERIVED_NOR, LIG_DIR, NOR_LIG_DIR
    DERIVED_ROOT = default_derived_root(derived_root_override)
    DERIVED_TE32 = DERIVED_ROOT / "te32_glimpse2"
    DERIVED_NOR = DERIVED_ROOT / "norwich_prjeb55223"
    for d in (BAM_MASK_DIR, BAM_NOR_TMP, G_WORK):
        d.mkdir(parents=True, exist_ok=True)
    LIG_DIR = bind_durable_dir(DERIVED_TE32 / "ligated", G_WORK / "ligated")
    NOR_LIG_DIR = bind_durable_dir(DERIVED_NOR / "ligated")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Study 3 GLIMPSE2 imputation with durable derived_calls archival.")
    ap.add_argument(
        "--derived-dir",
        default=None,
        help="Override durable derived_calls root (default: $DERIVED_CALLS_DIR or ~/jewish-genetics/shared_public/derived_calls).",
    )
    ap.add_argument(
        "--release-bams",
        action="store_true",
        help="Delete masked/temporary BAMs ONLY after ligated BCFs are verified and recorded in derived_calls.",
    )
    ap.add_argument(
        "--include-norwich",
        action="store_true",
        help="Also stream high-coverage Norwich shotgun BAMs (alternative to INCLUDE_NORWICH=1).",
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None):
    args = parse_args(argv)
    configure_storage(args.derived_dir)
    t0 = time.time()
    with (OUT_DIR / "bam_qc_damage.tsv").open() as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))
    qc_by_id = {r["sample_id"]: r for r in qc_rows}

    # 1. Terminal damage-mask all 32 Tàrrega + Erfurt BAMs
    print("=== STAGE 3A: Terminal base-quality damage masking (32 BAMs) ===", flush=True)
    bam_specs = []
    for r in qc_rows:
        sid = r["sample_id"]
        src = (BAM_TAR_DIR if r["cohort"] == "Tarrega_1348" else BAM_ERF_DIR) / f"{sid}.bam"
        trim = choose_trim_bp(r)
        bam_specs.append((sid, src, BAM_MASK_DIR / f"{sid}.masked.bam", trim, r["sex_call"]))

    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(mask_bam_ends, src, dst, trim): (sid, trim) for sid, src, dst, trim, _ in bam_specs}
        for fut in as_completed(futs):
            sid, trim = futs[fut]
            fut.result()
    print(f"Masked 32 BAMs (trim bp counts: { {k: sum(1 for x in bam_specs if x[3]==k) for k in sorted(set(x[3] for x in bam_specs))} }).", flush=True)

    bamlist_32 = G_WORK / "bamlist_32.txt"
    bamlist_32.write_text("\n".join(f"{dst} {sid}" for sid, _, dst, _, _ in bam_specs) + "\n")
    ploidy_x_32 = G_WORK / "ploidy_x_32.txt"
    ploidy_x_32.write_text("\n".join(f"{sid} {1 if sex == 'M' else 2}" for sid, _, _, _, sex in bam_specs) + "\n")

    chrs = [str(c) for c in range(1, 23)] + ["X"]
    chrs_aut = [str(c) for c in range(1, 23)]

    # 2. Impute all 32 Tàrrega + Erfurt genomes directly into durable LIG_DIR
    impute_batch("te32", bamlist_32, ploidy_x_32, chrs, LIG_DIR / "te32")

    te32_bcfs = [LIG_DIR / f"te32.chr{c}.bcf" for c in chrs]
    release_inputs_if_verified(
        release_enabled=args.release_bams,
        raw_paths=[BAM_MASK_DIR],
        durable_root=DERIVED_ROOT,
        cohort_dir=DERIVED_TE32,
        required_derived=te32_bcfs,
        origin="03_diploid_imputation_ancibd",
        label="te32",
    )

    # 3. Optional Norwich streaming (skipped by default; enable via --include-norwich or INCLUDE_NORWICH=1)
    include_norwich = args.include_norwich or os.environ.get("INCLUDE_NORWICH", "0") == "1"
    if include_norwich:
        with MANIFEST_PATH.open() as f:
            nor_rows = [r for r in csv.DictReader(f, delimiter="\t") if r["cohort"] == "Norwich_1190"]
        nor_inputs, nor_qcs = [], []
        for nr in sorted(nor_rows, key=lambda x: int(x["bytes"])):
            inp_rec, q_rec = stream_norwich_one(nr, chrs, release_bams=args.release_bams)
            nor_inputs.append(inp_rec)
            nor_qcs.append(q_rec)
        with (OUT_DIR / "inputs.tsv").open() as f:
            existing_inp = list(csv.DictReader(f, delimiter="\t"))
        ex_keys = {r["public_dataset"] for r in existing_inp}
        for r in nor_inputs:
            if r["public_dataset"] not in ex_keys:
                existing_inp.append(r)
        existing_inp.sort(key=lambda r: r["public_dataset"])
        with (OUT_DIR / "inputs.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["public_dataset", "bytes", "sha256", "note"], delimiter="\t")
            w.writeheader()
            w.writerows(existing_inp)
        ex_qc_ids = {r["sample_id"] for r in qc_rows}
        for q in nor_qcs:
            if q["sample_id"] not in ex_qc_ids:
                qc_rows.append(q)
        with (OUT_DIR / "bam_qc_damage.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(qc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(qc_rows)
        print("\n=== STAGE 3C: Merging 35 imputed genomes (Tàrrega 7 + Erfurt 25 + Norwich 3) ===", flush=True)
        def merge_one(ch: str):
            out_bcf = LIG_DIR / f"all35.chr{ch}.bcf"
            if out_bcf.exists() and out_bcf.with_name(out_bcf.name + ".csi").exists():
                return
            inputs = [
                str(LIG_DIR / f"te32.chr{ch}.bcf"),
                str(NOR_LIG_DIR / f"norwich_SB604.SG.chr{ch}.bcf"),
                str(NOR_LIG_DIR / f"norwich_SB605.SG.chr{ch}.bcf"),
                str(NOR_LIG_DIR / f"norwich_SB676.SG.chr{ch}.bcf"),
            ]
            tmp_bcf = out_bcf.with_name(out_bcf.name + ".tmp.bcf")
            run_cmd([BCFTOOLS, "merge", "-m", "none", "-Ob", "-o", str(tmp_bcf), "--threads", "2"] + inputs)
            tmp_bcf.replace(out_bcf)
            run_cmd([BCFTOOLS, "index", "-f", str(out_bcf)])
        with ThreadPoolExecutor(max_workers=6) as ex:
            for fut in as_completed([ex.submit(merge_one, c) for c in chrs]):
                fut.result()
        verify_and_record_derived(
            DERIVED_ROOT,
            DERIVED_TE32,
            [LIG_DIR / f"all35.chr{c}.bcf" for c in chrs],
            origin="03_diploid_imputation_ancibd",
        )
        run_imputation_qc(chrs_aut, bcf_prefix="all35")
    else:
        run_imputation_qc(chrs_aut, bcf_prefix="te32")

    print(f"\nStage 3 GLIMPSE2 imputation completed cleanly in {(time.time()-t0)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
