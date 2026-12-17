"""Stage 2 of 03_diploid_imputation_ancibd (runs on geekom):
1. Official READv2 directly from 32 BAM-derived damage-masked pseudohaploid calls (All SNPs + TV only).
2. Official KIN (KINgaroo + KIN, with -r 1 ROH adjustment) directly on raw damage-masked BAMs (All SNPs + TV only).
3. Direct BAM-level uniparental pileups:
   - Full rCRS (MT:1-16569) consensus and fixed pairwise differences for ROQ7, I14852 (.AG & .AG.TW), and Tàrrega peers.
   - Full ISOGG/yhaplo phylogenetic chrY SNP pileup for ROQ7 and all male Tàrrega burials.
"""
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pysam

HOME = Path.home()
STUDY_DIR = Path(__file__).resolve().parent
WORK_DIR = STUDY_DIR / "work"
OUT_DIR = STUDY_DIR / "outputs"

VENV_BIN = HOME / "jewish-genetics" / ".venv_study3" / "bin"
PY_STUDY3 = str(VENV_BIN / "python")
KINGAROO = str(VENV_BIN / "KINgaroo")
KIN_BIN = str(VENV_BIN / "KIN")
READ2_PY = str(HOME / "jewish-genetics" / "tools" / "READv2" / "READ2.py")

BIO_BIN = HOME / "jewish-genetics" / "tools" / "mamba_bio" / "bin"
SAMTOOLS = str(BIO_BIN / "samtools")
PLINK = str(BIO_BIN / "plink")

HS37_FA = HOME / "jewish-genetics" / "shared_public" / "refs" / "hs37d5" / "hs37d5.fa"
AADR_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
HAPROH_REF = HOME / "jewish-genetics" / "shared_public" / "haproh_ref" / "1000g1240khdf5" / "all1240"

BAM_ERF_DIR = WORK_DIR / "bams_erfurt"
BAM_TAR_DIR = WORK_DIR / "bams_tarrega"
BAM_MASK_DIR = WORK_DIR / "bams_masked_s2"
READ_WORK = WORK_DIR / "readv2"
KIN_WORK = WORK_DIR / "kin"

for d in (BAM_MASK_DIR, READ_WORK, KIN_WORK):
    d.mkdir(parents=True, exist_ok=True)


def run_cmd(cmd: list[str] | str, shell: bool = False, cwd: Path | None = None, env: dict | None = None):
    e = os.environ.copy()
    e["PATH"] = f"{BIO_BIN}:{VENV_BIN}:{e.get('PATH', '')}"
    if env:
        e.update(env)
    res = subprocess.run(cmd, shell=shell, cwd=str(cwd) if cwd else None, env=e, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return res.stdout


def load_695k_sites() -> pd.DataFrame:
    """Load exact 1240k-intersecting autosomal AADR 2M SNP panel (chrom 1..22, 1-based bp, ref, alt, is_tv)."""
    snp = pd.read_csv(AADR_SNP, sep=r"\s+", header=None, names=["id", "chr", "cm", "bp", "a1", "a2"])
    snp = snp[snp["chr"] <= 22].drop_duplicates(["chr", "bp"]).copy()
    keep_parts = []
    for c in range(1, 23):
        with h5py.File(str(HAPROH_REF / f"chr{c}.hdf5"), "r") as f:
            pos_h5 = set(int(x) for x in f["variants/POS"][:])
        sub = snp[(snp["chr"] == c) & (snp["bp"].isin(pos_h5))]
        keep_parts.append(sub)
    df = pd.concat(keep_parts, ignore_index=True)
    ti = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    df["is_tv"] = [((a, b) not in ti) for a, b in zip(df["a1"].values, df["a2"].values)]
    return df


def mask_bam_for_kin(src_bam: Path, dst_bam: Path, trim_bp: int = 5) -> Path:
    """Create damage-masked dedup MQ>=30 BAM (setting terminal trim_bp BQ=2) for KIN and READv2."""
    dst_bai = dst_bam.with_name(dst_bam.name + ".bai")
    if dst_bam.exists() and dst_bai.exists():
        return dst_bam
    tmp = dst_bam.with_name(dst_bam.name + ".tmp.bam")
    with pysam.AlignmentFile(str(src_bam), "rb") as fin, pysam.AlignmentFile(str(tmp), "wb", header=fin.header) as fout:
        for aln in fin.fetch(until_eof=True):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            if trim_bp > 0:
                quals = aln.query_qualities
                if quals is not None and len(quals) > 2 * trim_bp:
                    qa = bytearray(quals)
                    for k in range(trim_bp):
                        qa[k] = 2
                        qa[-1 - k] = 2
                    aln.query_qualities = qa
            fout.write(aln)
    tmp.replace(dst_bam)
    run_cmd([SAMTOOLS, "index", str(dst_bam)])
    return dst_bam


def call_pseudohaploid_one(sid: str, bam_path: Path, sites_by_chr: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]], seed: int = 42) -> np.ndarray:
    """Fast random-read pseudohaploid caller (MQ>=30, BQ>=30 on damage-masked BAM) returning uint8 (0=a2, 2=a1, 3=miss)."""
    rng = np.random.default_rng(seed)
    n_tot = sum(len(v[0]) for v in sites_by_chr.values())
    out = np.full(n_tot, 3, dtype=np.uint8)
    offset = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for c in range(1, 23):
            pos_arr, a1_arr, a2_arr = sites_by_chr[c]
            n_c = len(pos_arr)
            # Map 0-based position -> local index
            pos_map = {int(p) - 1: idx for idx, p in enumerate(pos_arr)}
            # Reservoir sample 1 valid allele per covered site
            chosen = np.full(n_c, 3, dtype=np.uint8)
            counts = np.zeros(n_c, dtype=np.int32)
            for aln in bam.fetch(str(c)):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                seq = aln.query_sequence
                quals = aln.query_qualities
                if seq is None or quals is None:
                    continue
                for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                    idx = pos_map.get(rpos)
                    if idx is None or quals[qpos] < 30:
                        continue
                    b = seq[qpos].upper()
                    if b == a1_arr[idx]:
                        val = 2
                    elif b == a2_arr[idx]:
                        val = 0
                    else:
                        continue
                    counts[idx] += 1
                    if counts[idx] == 1 or rng.integers(0, counts[idx]) == 0:
                        chosen[idx] = val
            out[offset : offset + n_c] = chosen
            offset += n_c
    return out


def write_plink_and_run_readv2(sids: list[str], cohorts: dict[str, str], geno_mat: np.ndarray, sites_df: pd.DataFrame, tag: str) -> list[dict]:
    """Write PLINK binary files directly (fast NumPy pack) and run official READ2.py."""
    rdir = READ_WORK / tag
    rdir.mkdir(parents=True, exist_ok=True)
    prefix = rdir / f"cohort_{tag}"

    # Write .fam
    with (prefix.with_suffix(".fam")).open("w") as f:
        for sid in sids:
            f.write(f"{cohorts[sid]} {sid} 0 0 0 -9\n")

    # Write .bim
    with (prefix.with_suffix(".bim")).open("w") as f:
        for row in sites_df.itertuples(index=False):
            f.write(f"{int(row.chr)}\t{row.id}\t{float(row.cm):.6f}\t{int(row.bp)}\t{row.a1}\t{row.a2}\n")

    # Write SNP-major PLINK .bed directly: magic 0x6c 0x1b 0x01; 2 bits per ind LSB-first!
    # Encoding in PLINK BED: 00 = hom A1 (geno==2), 11 = hom A2 (geno==0), 01 = missing (geno==3)
    nind, nsnp = geno_mat.shape
    bytes_per_snp = (nind + 3) // 4
    gt = geno_mat.T  # (nsnp, nind)
    # Map 2->0 (00), 0->3 (11), 3->1 (01)
    code = np.ones_like(gt, dtype=np.uint8)  # default missing (01)
    code[gt == 2] = 0
    code[gt == 0] = 3
    pad = bytes_per_snp * 4 - nind
    if pad > 0:
        code = np.pad(code, ((0, 0), (0, pad)), constant_values=0)
    code = code.reshape(nsnp, bytes_per_snp, 4)
    packed = (code[:, :, 0] | (code[:, :, 1] << 2) | (code[:, :, 2] << 4) | (code[:, :, 3] << 6)).astype(np.uint8)
    with (prefix.with_suffix(".bed")).open("wb") as f:
        f.write(b"\x6c\x1b\x01")
        f.write(packed.tobytes())

    # Run official READ2.py
    t0 = time.time()
    run_cmd([PY_STUDY3, READ2_PY, "-i", str(prefix)], cwd=rdir)
    res_tsv = rdir / "Read_Results.tsv"
    assert res_tsv.exists(), f"READv2 failed to produce {res_tsv}"
    with res_tsv.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    print(f"[READv2 {tag}] Finished {len(rows)} pairs across {nsnp:,} SNPs in {time.time()-t0:.1f}s.", flush=True)
    for r in rows:
        r["mode"] = tag
    return rows


def run_official_kin(sids: list[str], sites_df: pd.DataFrame, tag: str) -> list[dict]:
    """Run official KINgaroo + KIN directly on our damage-masked deduplicated BAMs."""
    kdir = KIN_WORK / tag
    kdir.mkdir(parents=True, exist_ok=True)
    bed_path = kdir / f"sites_{tag}.bed"
    targets_path = kdir / "targets.txt"
    targets_path.write_text("\n".join(sids) + "\n")

    with bed_path.open("w") as f:
        for row in sites_df.itertuples(index=False):
            p = int(row.bp)
            f.write(f"{int(row.chr)}\t{p - 1}\t{p}\t{row.a1}\t{row.a2}\n")

    kingaroo_out = kdir / "kingaroo_out"
    kin_out = kdir / "kin_out"
    kingaroo_out.mkdir(exist_ok=True)
    kin_out.mkdir(exist_ok=True)

    t0 = time.time()
    # Run official KINgaroo only if not already completed
    if not (kingaroo_out / "hmm_parameters" / "p_0.txt").exists():
        print(f"[KIN {tag}] Running KINgaroo on {len(sids)} BAMs x {len(sites_df):,} sites (ROH=-r 1, 12 cores)...", flush=True)
        run_cmd([
            KINGAROO,
            "-bam", str(BAM_MASK_DIR),
            "-bed", str(bed_path),
            "-T", str(targets_path),
            "-cnt", "0",
            "-c", "12",
            "-i", "10000000",
            "-r", "1",
        ], cwd=kingaroo_out)
        print(f"[KIN {tag}] KINgaroo finished in {(time.time()-t0)/60:.1f} min; running KIN HMM...", flush=True)
    else:
        print(f"[KIN {tag}] Reusing existing KINgaroo output; running KIN HMM...", flush=True)

    t1 = time.time()
    res_csv = kin_out / "KIN_results.csv"
    if not res_csv.exists():
        run_cmd([
            KIN_BIN,
            "-I", str(kingaroo_out),
            "-O", str(kin_out),
            "-r", str(kingaroo_out),
            "-c", "12",
        ], cwd=kdir)

    assert res_csv.exists(), f"KIN failed to produce {res_csv}"
    with res_csv.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) > 0 and len(rows[0]) == 1:
            f.seek(0)
            rows = list(csv.DictReader(f, delimiter=","))
    print(f"[KIN {tag}] Finished {len(rows)} pairs in {(time.time()-t1)/60:.1f} min.", flush=True)
    for r in rows:
        r["mode"] = tag

    # Also run KIN with empirical cross-site Tarrega x Erfurt unrelated p_0!
    p_all_csv = kingaroo_out / "hmm_parameters" / "p_all.csv"
    if p_all_csv.exists():
        p_df = pd.read_csv(p_all_csv)
        cross_vals = []
        if "pair" in p_df.columns and "prop" in p_df.columns:
            for _, pr in p_df.iterrows():
                ps = str(pr["pair"])
                if "_" not in ps:
                    continue
                a, b = ps.split("_", 1)
                if (a.startswith("ROQ") != b.startswith("ROQ")) and not (
                    (a == "ROQ7" and b.startswith("I14852")) or (b == "ROQ7" and a.startswith("I14852"))
                ):
                    val = float(pr["prop"])
                    if np.isfinite(val) and 0.1 < val < 0.4:
                        cross_vals.append(val)
        if cross_vals:
            p0_cross = float(np.median(cross_vals))
            p0_def = float((kingaroo_out / "hmm_parameters" / "p_0.txt").read_text().strip())
            print(f"[KIN {tag}_cross_p0] Pooled p_0={p0_def:.5f} vs cross-site Tarrega x Erfurt p_0={p0_cross:.5f}", flush=True)
            kin_out_c = kdir / "kin_out_cross_p0"
            kin_out_c.mkdir(exist_ok=True)
            res_csv_c = kin_out_c / "KIN_results.csv"
            if not res_csv_c.exists():
                run_cmd([
                    KIN_BIN,
                    "-I", str(kingaroo_out),
                    "-O", str(kin_out_c),
                    "-r", str(kingaroo_out),
                    "-p", f"{p0_cross:.6f}",
                    "-c", "12",
                ], cwd=kdir)
            with res_csv_c.open() as f:
                crows = list(csv.DictReader(f, delimiter="\t"))
                if len(crows) > 0 and len(crows[0]) == 1:
                    f.seek(0)
                    crows = list(csv.DictReader(f, delimiter=","))
            for r in crows:
                r["mode"] = f"{tag}_cross_p0"
            rows.extend(crows)
    return rows


def run_uniparental_pileups(qc_rows: list[dict]):
    """Direct BAM-level damage-masked MT (rCRS) and chrY (ISOGG) pileups."""
    print("\n=== STAGE 2C: Direct BAM-level uniparental pileups (rCRS MT & chrY) ===", flush=True)
    fa = pysam.FastaFile(str(HS37_FA))
    rcrs = fa.fetch("MT").upper()
    assert len(rcrs) == 16569, f"Unexpected MT length: {len(rcrs)}"
    fa.close()

    # 1. Mitochondrial DNA rCRS consensus for all 7 Tàrrega + I14852.AG.TW + I14852.AG
    mt_targets = [
        ("ROQ7", BAM_TAR_DIR / "ROQ7.bam"),
        ("ROQ4", BAM_TAR_DIR / "ROQ4.bam"),
        ("ROQ2", BAM_TAR_DIR / "ROQ2.bam"),
        ("ROQ3", BAM_TAR_DIR / "ROQ3.bam"),
        ("ROQ13", BAM_TAR_DIR / "ROQ13.bam"),
        ("ROQ5", BAM_TAR_DIR / "ROQ5.bam"),
        ("ROQ1", BAM_TAR_DIR / "ROQ1.bam"),
        ("I14852.AG.TW", BAM_ERF_DIR / "I14852.AG.TW.bam"),
        ("I14852.AG", BAM_ERF_DIR / "I14852.AG.bam"),
    ]
    base_to_i = {"A": 0, "C": 1, "G": 2, "T": 3}
    i_to_base = "ACGT"
    mt_cons: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    mt_summary_rows = []

    for sid, bpath in mt_targets:
        counts = np.zeros((16569, 4), dtype=np.int32)
        with pysam.AlignmentFile(str(bpath), "rb") as bam:
            for aln in bam.fetch("MT"):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                seq = aln.query_sequence
                quals = aln.query_qualities
                qlen = aln.query_length
                if seq is None or quals is None or qlen < 25:
                    continue
                for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                    if qpos < 3 or qpos >= qlen - 3 or quals[qpos] < 30:
                        continue
                    bi = base_to_i.get(seq[qpos].upper())
                    if bi is not None and 0 <= rpos < 16569:
                        counts[rpos, bi] += 1
        dp = counts.sum(axis=1)
        maj = np.argmax(counts, axis=1)
        maj_af = counts[np.arange(16569), maj] / np.maximum(1, dp)
        mt_cons[sid] = (dp, maj)

        variants = []
        for pos0 in range(16569):
            if dp[pos0] >= 3 and maj_af[pos0] >= 0.80:
                b = i_to_base[maj[pos0]]
                if b != rcrs[pos0]:
                    variants.append(f"{rcrs[pos0]}{pos0+1}{b}({int(counts[pos0,maj[pos0]])}/{int(dp[pos0])})")
        mt_summary_rows.append({
            "sample_id": sid,
            "locus": "MT_rCRS",
            "mean_depth": round(float(dp.mean()), 2),
            "sites_dp3": int((dp >= 3).sum()),
            "n_derived_vs_rcrs": len(variants),
            "derived_variants": ";".join(variants),
        })
        print(f"  [MT] {sid:13s}: mean_dp={dp.mean():5.1f}x, sites>=3x={(dp>=3).sum():5d}/16569, n_vars={len(variants):2d}", flush=True)

    # Pairwise fixed differences between ROQ7 and I14852.AG.TW / I14852.AG
    for i52_id in ("I14852.AG.TW", "I14852.AG"):
        dp1, m1 = mt_cons["ROQ7"]
        dp2, m2 = mt_cons[i52_id]
        both = (dp1 >= 3) & (dp2 >= 3)
        diffs = np.where(both & (m1 != m2))[0]
        diff_list = [f"{pos0+1}:{i_to_base[m1[pos0]]}/{i_to_base[m2[pos0]]}" for pos0 in diffs]
        print(f"  [MT pair] ROQ7 vs {i52_id}: {len(diffs)} fixed diffs across {int(both.sum()):,} >=3x sites: {', '.join(diff_list[:20])}", flush=True)
        mt_summary_rows.append({
            "sample_id": f"ROQ7_vs_{i52_id}",
            "locus": "MT_pairwise_diff",
            "mean_depth": 0.0,
            "sites_dp3": int(both.sum()),
            "n_derived_vs_rcrs": len(diffs),
            "derived_variants": ";".join(diff_list),
        })

    # 2. Y-chromosome ISOGG backbone pileup across all male Tàrrega burials (plus Erfurt males if desired)
    # Install yhaplo once for authoritative ISOGG GRCh37 Y-SNP coordinates
    try:
        import yhaplo
    except ImportError:
        subprocess.run([str(HOME / ".local/bin/uv"), "pip", "install", "--python", PY_STUDY3, "yhaplo"], check=True, stdout=subprocess.DEVNULL)
        import yhaplo

    yh_dir = Path(yhaplo.__file__).resolve().parent / "data" / "variants"
    isogg_files = sorted(yh_dir.glob("isogg.20*.txt"))
    assert isogg_files, f"No ISOGG table found in {yh_dir}"
    isogg_path = isogg_files[-1]
    # Parse ISOGG table (columns vary slightly, inspect header)
    y_snps = []
    with isogg_path.open() as f:
        header = [h.strip().lower() for h in f.readline().strip().split("\t")]
        hmap = {h: i for i, h in enumerate(header)}
        pos_i = next((i for h, i in hmap.items() if "position" in h), 4)
        mut_i = next((i for h, i in hmap.items() if "mutation" in h), 5)
        for line in f:
            parts = [p.strip() for p in line.rstrip("\n").split("\t")]
            if len(parts) <= max(pos_i, mut_i):
                continue
            try:
                pos = int(parts[pos_i].split(";")[0].strip())
            except ValueError:
                continue
            name = parts[0]
            hg = parts[1].split()[0]
            mut = parts[mut_i]
            if "->" not in mut:
                continue
            anc, der = [x.strip().upper() for x in mut.split("->", 1)]
            if anc in base_to_i and der in base_to_i:
                y_snps.append((pos, name, hg, anc, der))
    print(f"  [chrY] Loaded {len(y_snps):,} ISOGG GRCh37 Y-SNPs from {isogg_path.name}", flush=True)

    # Deduplicate by (pos, anc, der)
    pos_to_ysnps: dict[int, list[tuple[str, str, str, str]]] = {}
    for pos, name, hg, anc, der in y_snps:
        pos_to_ysnps.setdefault(pos - 1, []).append((name, hg, anc, der))

    male_tar = [r["sample_id"] for r in qc_rows if r["cohort"] == "Tarrega_1348" and r["sex_call"] == "M"]
    y_detail_rows = []
    for sid in male_tar:
        bpath = BAM_TAR_DIR / f"{sid}.bam"
        y_cnt: dict[int, list[int]] = {}
        with pysam.AlignmentFile(str(bpath), "rb") as bam:
            for aln in bam.fetch("Y"):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                    continue
                seq = aln.query_sequence
                quals = aln.query_qualities
                qlen = aln.query_length
                if seq is None or quals is None or qlen < 25:
                    continue
                for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
                    if rpos not in pos_to_ysnps or qpos < 5 or qpos >= qlen - 5 or quals[qpos] < 30:
                        continue
                    bi = base_to_i.get(seq[qpos].upper())
                    if bi is None:
                        continue
                    arr = y_cnt.get(rpos)
                    if arr is None:
                        arr = [0, 0, 0, 0]
                        y_cnt[rpos] = arr
                    arr[bi] += 1

        der_hits = []
        n_cov = 0
        for rpos, arr in sorted(y_cnt.items()):
            tot = sum(arr)
            if tot == 0:
                continue
            n_cov += 1
            for name, hg, anc, der in pos_to_ysnps[rpos]:
                da = arr[base_to_i[anc]]
                dd = arr[base_to_i[der]]
                if dd > 0 and dd >= da:
                    is_tv = (anc, der) not in {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
                    der_hits.append((hg, name, rpos + 1, anc, der, dd, da, is_tv))
                    y_detail_rows.append({
                        "sample_id": sid, "haplogroup": hg, "snp_name": name,
                        "pos_grch37": rpos + 1, "anc": anc, "der": der,
                        "der_reads": dd, "anc_reads": da, "is_tv": is_tv,
                    })
        # Summarize deepest derived haplogroups (longest clade string with >=1 derived)
        by_top = {}
        for hg, name, pos1, anc, der, dd, da, is_tv in der_hits:
            if "~" in hg or "?" in hg:
                continue
            by_top.setdefault(hg, []).append(f"{name}({dd}/{dd+da}{',TV' if is_tv else ''})")
        top_sorted = sorted(by_top.items(), key=lambda kv: (-len(kv[0]), -len(kv[1]), kv[0]))[:12]
        top_str = "; ".join(f"{hg}:{'/'.join(v[:3])}" for hg, v in top_sorted)
        print(f"  [chrY] {sid:8s}: {n_cov:4d} ISOGG sites covered, {len(der_hits):3d} derived -> {top_str[:110]}", flush=True)
        mt_summary_rows.append({
            "sample_id": sid,
            "locus": "chrY_ISOGG",
            "mean_depth": 0.0,
            "sites_dp3": n_cov,
            "n_derived_vs_rcrs": len(der_hits),
            "derived_variants": top_str,
        })

    with (OUT_DIR / "uniparental_pileup.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample_id", "locus", "mean_depth", "sites_dp3", "n_derived_vs_rcrs", "derived_variants"], delimiter="\t")
        w.writeheader()
        w.writerows(mt_summary_rows)
    if y_detail_rows:
        with (OUT_DIR / "chry_derived_snps.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(y_detail_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(y_detail_rows)


def main():
    t_all = time.time()
    with (OUT_DIR / "bam_qc_damage.tsv").open() as f:
        qc_rows = list(csv.DictReader(f, delimiter="\t"))

    # 1. Create uniform 5-bp damage-masked MQ>=30 BAMs for READv2 and KIN across all 32 Tàrrega + Erfurt BAMs
    print("=== STAGE 2A: Preparing uniform 5bp damage-masked MQ>=30 BAMs (32 samples) ===", flush=True)
    sids = [r["sample_id"] for r in qc_rows]
    cohorts = {r["sample_id"]: r["cohort"] for r in qc_rows}
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = []
        for r in qc_rows:
            sid = r["sample_id"]
            src = (BAM_TAR_DIR if r["cohort"] == "Tarrega_1348" else BAM_ERF_DIR) / f"{sid}.bam"
            futs.append(ex.submit(mask_bam_for_kin, src, BAM_MASK_DIR / f"{sid}.bam", 5))
        for fut in as_completed(futs):
            fut.result()

    # 2. Load 695k 1240k-overlap autosomal SNP grid
    sites_all = load_695k_sites()
    sites_tv = sites_all[sites_all["is_tv"]].reset_index(drop=True)
    print(f"Loaded {len(sites_all):,} autosomal SNPs ({len(sites_tv):,} transversions).", flush=True)

    sites_by_chr = {}
    for c in range(1, 23):
        sub = sites_all[sites_all["chr"] == c]
        sites_by_chr[c] = (sub["bp"].values.astype(np.int64), sub["a1"].values, sub["a2"].values)

    # 3. Call random-read pseudohaploid genotypes directly from masked BAMs for official READv2 (reuse if done)
    if (OUT_DIR / "readv2_results.tsv").exists():
        print("\n=== STAGE 2B: Reusing existing READv2 results (+ adding cross-site P0 normalization) ===", flush=True)
        with (OUT_DIR / "readv2_results.tsv").open() as f:
            read_comb = [r for r in csv.DictReader(f, delimiter="\t") if r["mode"] in ("all_snps", "tv_only")]
        for tag in ("all_snps", "tv_only"):
            sub_r = [r for r in read_comb if r["mode"] == tag]
            cross_p0s = []
            for r in sub_r:
                a, b = r["PairIndividuals"].split(",", 1)
                if (a.startswith("ROQ") != b.startswith("ROQ")) and not (
                    (a == "ROQ7" and b.startswith("I14852")) or (b == "ROQ7" and a.startswith("I14852"))
                ):
                    cross_p0s.append(float(r["Nonnormalized_P0"]))
            med_cross = float(np.median(cross_p0s))
            rdir_c = READ_WORK / f"{tag}_cross_p0"
            rdir_c.mkdir(parents=True, exist_ok=True)
            prefix = READ_WORK / tag / f"cohort_{tag}"
            run_cmd([PY_STUDY3, READ2_PY, "-i", str(prefix), "-n", "value", "--norm_value", f"{med_cross:.6f}"], cwd=rdir_c)
            with (rdir_c / "Read_Results.tsv").open() as f:
                crows = list(csv.DictReader(f, delimiter="\t"))
            for cr in crows:
                cr["mode"] = f"{tag}_cross_p0"
            read_comb.extend(crows)
            print(f"  [READv2 {tag}_cross_p0] Cross-site median P0={med_cross:.5f}", flush=True)
    else:
        print("\n=== STAGE 2B: BAM-level pseudohaploid calling & official READv2 (All SNPs + TV only) ===", flush=True)
        t_ph = time.time()
        geno_rows: dict[str, np.ndarray] = {}
        with ThreadPoolExecutor(max_workers=12) as ex:
            futs = {ex.submit(call_pseudohaploid_one, sid, BAM_MASK_DIR / f"{sid}.bam", sites_by_chr, 42 + i): sid for i, sid in enumerate(sids)}
            for fut in as_completed(futs):
                sid = futs[fut]
                geno_rows[sid] = fut.result()
        geno_mat = np.vstack([geno_rows[s] for s in sids])
        print(f"Called {len(sids)} x {geno_mat.shape[1]:,} pseudohaploid matrix in {(time.time()-t_ph)/60:.1f} min.", flush=True)
        read_all = write_plink_and_run_readv2(sids, cohorts, geno_mat, sites_all, "all_snps")
        tv_mask = sites_all["is_tv"].values
        read_tv = write_plink_and_run_readv2(sids, cohorts, geno_mat[:, tv_mask], sites_tv, "tv_only")
        read_comb = read_all + read_tv
    with (OUT_DIR / "readv2_results.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(read_comb[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(read_comb)

    # Print key READv2 pairs immediately
    print("\n--- Key READv2 pairs (ROQ7 x I14852, ROQ2 x ROQ13, I13869 x I14904, I14850 x I14853, I14852 rep) ---")
    key_pairs = {
        frozenset(("ROQ7", "I14852.AG.TW")), frozenset(("ROQ7", "I14852.AG")),
        frozenset(("ROQ2", "ROQ13")), frozenset(("I13869.AG", "I14904.AG")),
        frozenset(("I14850.AG", "I14853.AG")), frozenset(("I14852.AG", "I14852.AG.TW")),
    }
    for r in read_comb:
        pair_str = r.get("PairIndividuals", "")
        # READv2 formats PairIndividuals as FAM1_IND1FAM2_IND2 or similar; match substrings
        matched = [kp for kp in key_pairs if all(x in pair_str for x in kp)]
        if matched:
            print(f"  [{r['mode']:8s}] {pair_str:42s} Rel={r.get('Rel','')} NonNormP0={r.get('NonNormalized_P0','')} Norm2Alleles={r.get('Normalized2Alleles','')} Z_up={r.get('Z_upper','')} Z_lo={r.get('Z_lower','')}")

    # 4. Run official KIN (KINgaroo + KIN) on all 32 damage-masked BAMs (all SNPs + transversions)
    print("\n=== STAGE 2C: Official KIN (KINgaroo + KIN) directly on 32 damage-masked BAMs ===", flush=True)
    kin_all = run_official_kin(sids, sites_all, "all_snps")
    kin_tv = run_official_kin(sids, sites_tv, "tv_only")
    kin_comb = kin_all + kin_tv
    with (OUT_DIR / "kin_official_results.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(kin_comb[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(kin_comb)

    print("\n--- Key Official KIN pairs ---")
    for r in kin_comb:
        pair_str = r.get("Pair", "")
        matched = [kp for kp in key_pairs if all(x in pair_str for x in kp)]
        if matched or r.get("Relatedness", "") not in ("Unrelated", ""):
            if matched:
                print(f"  [{r['mode']:8s}] {pair_str:32s} Rel={r.get('Relatedness',''):14s} LLR={r.get('LogLikRatio',''):8s} k0={r.get('k0','')} k1={r.get('k1','')} k2={r.get('k2','')}")

    # 5. Direct BAM-level uniparental pileups (rCRS MT & chrY ISOGG)
    run_uniparental_pileups(qc_rows)

    # Clean up temporary 5bp masked BAM directory (Stage 3 builds per-sample empirically trimmed BAMs)
    shutil.rmtree(BAM_MASK_DIR, ignore_errors=True)
    print(f"\nStage 2 completed cleanly in {(time.time() - t_all)/60:.1f} min.", flush=True)


if __name__ == "__main__":
    main()
