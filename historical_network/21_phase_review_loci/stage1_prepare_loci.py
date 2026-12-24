#!/usr/bin/env python3
"""Stage 1: Prepare strictly aligned, polarity-verified locus bundles for Study 21.

Runs on the workstation with public staged caches only (zero downloads):
  1. Lifts GSE23636 Bray Ashkenazi array genotypes on chromosomes 4, 5, 6, 12 to
     GRCh37 2M / 1000G coordinates and alleles, cross-checking every overlapping
     site against BB.npz (asserting 0 discordant calls).
  2. Runs partner-blinded Beagle 5.5 phasing with 1000G Phase 3 GRCh37 reference
     on 25-35 cM windows for each modern Bray focal carrier (excluding partner(s)
     from the target VCF and masking any originally missing sites in P0/P1).
  3. Extracts strictly typed observation arrays for all pre-registered controls
     (C1-C6) and four open locus families (L1-L9):
       - Ancient partner columns (S) ALWAYS use raw un-imputed single-allele calls
         (AADR 2M REF-count 2->0, 0->1, 3->-1; damage-masked clean2m for Norwich;
         merged/wgs/cap calls for Tarrega).
       - External reference allele counts (ones/zeros) come from 1000G Phase 3
         EUR (503) and ALL (2,504), strictly excluding any participating 1000G
         individual.
       - Genetic positions (cm) are interpolated monotonically from 1000G GRCh37
         gmaps.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np

COMP = str.maketrans("ACGT", "TGCA")
TV_PAIRS = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}
AMBIG_PAIRS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}


def sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_transversion(ref: str, alt: str) -> bool:
    return (ref.upper(), alt.upper()) in TV_PAIRS


def load_gmap(gmap_gz: Path) -> tuple[np.ndarray, np.ndarray]:
    bps, cms = [], []
    with gzip.open(gmap_gz, "rt") as f:
        header = next(f)
        assert "pos" in header.lower()
        for line in f:
            p = line.split()
            bps.append(int(p[0]))
            cms.append(float(p[2]))
    return np.asarray(bps, dtype=np.int64), np.asarray(cms, dtype=np.float64)


def interp_cm(bp: np.ndarray, gmap_bp: np.ndarray, gmap_cm: np.ndarray) -> np.ndarray:
    cm = np.interp(bp.astype(np.float64), gmap_bp.astype(np.float64), gmap_cm)
    # Enforce monotonic nondecreasing
    return np.maximum.accumulate(cm)


def load_1000g_panel(panel_path: Path) -> tuple[list[str], list[str]]:
    eur, all_s = [], []
    with panel_path.open() as f:
        hdr = next(f).split()
        i_s = hdr.index("sample")
        i_sup = hdr.index("super_pop")
        for line in f:
            p = line.split()
            if len(p) <= max(i_s, i_sup):
                continue
            all_s.append(p[i_s])
            if p[i_sup] == "EUR":
                eur.append(p[i_s])
    return eur, all_s


def extract_1000g_region(
    bcftools: Path,
    bcf: Path,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    eur_samples: list[str],
    all_samples: list[str],
    exclude_samples: set[str],
    target_samples: list[str],
    work_dir: Path,
    tag: str,
) -> dict[str, object]:
    """Query 1000G BCF on [bp_lo, bp_hi]: external EUR & ALL AC/AN + optional phased targets."""
    eur_keep = [s for s in eur_samples if s not in exclude_samples]
    all_keep = [s for s in all_samples if s not in exclude_samples]

    eur_file = work_dir / f"{tag}_eur_keep.txt"
    all_file = work_dir / f"{tag}_all_keep.txt"
    eur_file.write_text("\n".join(eur_keep) + "\n")
    all_file.write_text("\n".join(all_keep) + "\n")

    region = f"{chrom}:{bp_lo}-{bp_hi}"

    def query_ac_an(samp_file: Path, expected_n: int) -> dict[int, tuple[str, str, int, int]]:
        p1 = subprocess.Popen(
            [str(bcftools), "view", "-S", str(samp_file), "-r", region, "-m2", "-M2", "-v", "snps", "-Ou", str(bcf)],
            stdout=subprocess.PIPE,
        )
        p2 = subprocess.Popen(
            [str(bcftools), "query", "-f", "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n"],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
        )
        assert p1.stdout is not None and p2.stdout is not None
        p1.stdout.close()
        out = {}
        dup = set()
        for line in p2.stdout:
            pos_s, ref, alt, ac_s, an_s = line.rstrip("\n").split("\t")
            pos = int(pos_s)
            if pos in out or pos in dup:
                dup.add(pos)
                out.pop(pos, None)
                continue
            if len(ref) != 1 or len(alt) != 1:
                continue
            ac = int(ac_s)
            an = int(an_s)
            if an != 2 * expected_n:
                # Allow rare missingness if AN >= 95% of 2*expected_n
                if an < int(1.90 * expected_n):
                    continue
            out[pos] = (ref.upper(), alt.upper(), ac, an - ac)
        p2.wait()
        p1.wait()
        if p1.returncode != 0 or p2.returncode != 0:
            raise RuntimeError(f"bcftools query_ac_an failed for {tag}: {p1.returncode}, {p2.returncode}")
        return out

    eur_map = query_ac_an(eur_file, len(eur_keep))
    all_map = query_ac_an(all_file, len(all_keep))
    common_pos = sorted(set(eur_map) & set(all_map))

    t_haps: dict[str, dict[int, tuple[int, int]]] = {s: {} for s in target_samples}
    if target_samples:
        cmd = [
            str(bcftools), "query",
            "-s", ",".join(target_samples),
            "-r", region,
            "-f", "%POS\t%REF\t%ALT[\t%GT]\n",
            str(bcf),
        ]
        txt = subprocess.check_output(cmd, text=True)
        for line in txt.splitlines():
            parts = line.split("\t")
            pos = int(parts[0])
            if pos not in eur_map:
                continue
            ref, alt = parts[1].upper(), parts[2].upper()
            if (ref, alt) != eur_map[pos][:2]:
                continue
            for s, gt in zip(target_samples, parts[3:]):
                if "|" in gt:
                    a, b = gt.split("|")
                    if a in ("0", "1") and b in ("0", "1"):
                        t_haps[s][pos] = (int(a), int(b))

    return dict(
        pos=common_pos,
        eur=eur_map,
        all=all_map,
        target_haps=t_haps,
        n_eur=len(eur_keep),
        n_all=len(all_keep),
    )


def query_ancient_bcf_phased(
    bcftools: Path,
    bcf: Path,
    sample: str,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    min_gp: float = 0.0,
) -> dict[int, tuple[str, str, int, int, float]]:
    """Return pos -> (ref, alt, h0, h1, max_gp) from GLIMPSE2 ligated BCF."""
    cmd = [
        str(bcftools), "query",
        "-s", sample,
        "-r", f"{chrom}:{bp_lo}-{bp_hi}",
        "-f", "%POS\t%REF\t%ALT[\t%GT:%GP]\n",
        str(bcf),
    ]
    out = subprocess.check_output(cmd, text=True)
    res: dict[int, tuple[str, str, int, int, float]] = {}
    dup = set()
    for line in out.splitlines():
        pos_s, ref, alt, fld = line.split("\t")
        pos = int(pos_s)
        if pos in res or pos in dup:
            dup.add(pos)
            res.pop(pos, None)
            continue
        gt, gp_s = fld.split(":")
        gps = [float(x) for x in gp_s.split(",")]
        mgp = max(gps)
        if mgp < min_gp:
            continue
        sep = "|" if "|" in gt else "/"
        a, b = gt.split(sep)
        if a in ("0", "1") and b in ("0", "1"):
            res[pos] = (ref.upper(), alt.upper(), int(a), int(b), mgp)
    return res


def read_plink_bed_subset(
    bed_path: Path,
    n_samples: int,
    n_snps: int,
    snp_indices: np.ndarray,
    sample_indices: np.ndarray,
) -> np.ndarray:
    """Read SNP-major PLINK .bed for selected SNPs & samples -> (n_sel_samples, n_sel_snps) int8.

    PLINK .bed 2-bit code (A1 count):
      00 -> 2 (hom A1), 01 -> -1 (missing), 10 -> 1 (het), 11 -> 0 (hom A2).
    """
    bytes_per_snp = (n_samples + 3) // 4
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    out = np.empty((len(sample_indices), len(snp_indices)), dtype=np.int8)
    with bed_path.open("rb") as f:
        magic = f.read(3)
        if magic != b"\x6c\x1b\x01":
            raise ValueError(f"Unexpected PLINK .bed magic in {bed_path}: {magic!r}")
        for k, s_idx in enumerate(snp_indices):
            f.seek(3 + int(s_idx) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            codes = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            codes[0::4] = raw & 3
            codes[1::4] = (raw >> 2) & 3
            codes[2::4] = (raw >> 4) & 3
            codes[3::4] = (raw >> 6) & 3
            out[:, k] = lut[codes[sample_indices]]
    return out


def prepare_bray_window_and_phase(
    *,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    check_cm: tuple[float, float],
    targets_and_exclusions: list[tuple[str, list[str], int]],
    gse_prefix: Path,
    snp_2m_path: Path,
    roster_path: Path,
    bb_npz_path: Path,
    mjk_chrom: np.ndarray,
    mjk_bp37: np.ndarray,
    bcf_1kg: Path,
    gmap_gz: Path,
    beagle_jar: Path,
    bcftools: Path,
    bgzip: Path,
    tabix: Path,
    work_dir: Path,
) -> tuple[dict[str, object], dict[str, dict[int, tuple[int, int]]], dict[str, object]]:
    """Map GSE23636 on chr[bp_lo..bp_hi] to GRCh37 1000G alleles, verify against BB.npz, and run partner-blinded Beagle."""
    # 1. Roster mapping B0001..B0467 -> gse23636.fam row index
    fam_ids = [line.split()[1] for line in gse_prefix.with_suffix(".fam").read_text().splitlines()]
    fam_idx = {sid: i for i, sid in enumerate(fam_ids)}
    roster_ids = []
    with roster_path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["cohort"] == "GSE23636_unrel" and row["is_ancestry_outlier"] == "False":
                roster_ids.append(row["ind_id"])
    assert len(roster_ids) == 467, f"Expected 467 Bray samples, got {len(roster_ids)}"
    sample_rows = np.array([fam_idx[sid] for sid in roster_ids], dtype=np.int64)
    b_labels = [f"B{i:04d}" for i in range(467)]
    b_to_pos = {lbl: i for i, lbl in enumerate(b_labels)}

    # 2. Load AADR 2M rsID -> (bp37, ref_aadr, alt_aadr) on chrom
    rs_to_2m: dict[str, tuple[int, str, str]] = {}
    with snp_2m_path.open() as f:
        for line in f:
            p = line.split()
            if p[1] != str(chrom):
                continue
            bp = int(p[3])
            if bp_lo <= bp <= bp_hi:
                rs_to_2m[p[0]] = (bp, p[4].upper(), p[5].upper())

    # 3. Query 1000G BCF alleles in [bp_lo, bp_hi]
    out_1kg = subprocess.check_output(
        [str(bcftools), "query", "-r", f"{chrom}:{bp_lo}-{bp_hi}", "-f", "%POS\t%REF\t%ALT\n", str(bcf_1kg)],
        text=True,
    )
    refalt_1kg: dict[int, tuple[str, str]] = {}
    dup_1kg = set()
    for line in out_1kg.splitlines():
        pos_s, ref, alt = line.split("\t")
        pos = int(pos_s)
        if pos in refalt_1kg or pos in dup_1kg:
            dup_1kg.add(pos)
            refalt_1kg.pop(pos, None)
            continue
        if len(ref) == 1 and len(alt) == 1:
            refalt_1kg[pos] = (ref.upper(), alt.upper())

    # 4. Scan gse23636.bim for chrom, map via rsID to GRCh37 1000G REF/ALT, drop ambiguous A/T, C/G
    bim_lines = gse_prefix.with_suffix(".bim").read_text().splitlines()
    n_snps_total = len(bim_lines)
    seen_bp = set()
    dup_bp = set()
    candidates = []
    for snp_i, line in enumerate(bim_lines):
        c_s, rs, _, _, a1, a2 = line.split()
        if c_s != str(chrom):
            continue
        info = rs_to_2m.get(rs)
        if info is None:
            continue
        bp37, _, _ = info
        ra = refalt_1kg.get(bp37)
        if ra is None:
            continue
        ref, alt = ra
        if (ref, alt) in AMBIG_PAIRS:
            continue
        a1, a2 = a1.upper(), a2.upper()
        # Handle monomorphic PLINK allele '0'
        if a1 == "0":
            # All non-missing are hom A2
            if a2 == ref:
                mode = "mono_ref"
            elif a2 == alt:
                mode = "mono_alt"
            elif a2.translate(COMP) == ref:
                mode = "mono_ref"
            elif a2.translate(COMP) == alt:
                mode = "mono_alt"
            else:
                continue
        else:
            if (a1, a2) == (alt, ref):
                mode = "a1_is_alt"
            elif (a1, a2) == (ref, alt):
                mode = "a1_is_ref"
            elif (a1.translate(COMP), a2.translate(COMP)) == (alt, ref):
                mode = "a1_is_alt"
            elif (a1.translate(COMP), a2.translate(COMP)) == (ref, alt):
                mode = "a1_is_ref"
            else:
                continue
        if bp37 in seen_bp:
            dup_bp.add(bp37)
            continue
        seen_bp.add(bp37)
        candidates.append((bp37, snp_i, rs, ref, alt, mode))

    candidates = [c for c in candidates if c[0] not in dup_bp]
    candidates.sort(key=lambda x: x[0])

    snp_indices = np.array([c[1] for c in candidates], dtype=np.int64)
    bps = np.array([c[0] for c in candidates], dtype=np.int64)
    refs = [c[3] for c in candidates]
    alts = [c[4] for c in candidates]
    modes = [c[5] for c in candidates]

    raw_a1 = read_plink_bed_subset(gse_prefix.with_suffix(".bed"), len(fam_ids), n_snps_total, snp_indices, sample_rows)
    # Convert to VCF ALT dosage in {-1, 0, 1, 2}
    dose = np.full_like(raw_a1, -1, dtype=np.int8)
    for k, mode in enumerate(modes):
        col = raw_a1[:, k]
        obs = col >= 0
        if mode == "a1_is_alt":
            dose[obs, k] = col[obs]
        elif mode == "a1_is_ref":
            dose[obs, k] = 2 - col[obs]
        elif mode == "mono_ref":
            dose[obs, k] = 0
        elif mode == "mono_alt":
            dose[obs, k] = 2

    # 5. Cross-check against BB.npz! (Remember BB.npz is AADR REF dosage or ALT dosage; check exact match or exact 2-x flip)
    bb = np.load(bb_npz_path, allow_pickle=True)
    bb_loc = bb["loc"]
    bb_g = bb["g"]  # (467, 95988), 3 = missing
    bb_ch_mask = mjk_chrom[bb_loc] == chrom
    bb_bp_map = {int(mjk_bp37[loc_i]): j for j, loc_i in enumerate(bb_loc) if mjk_chrom[loc_i] == chrom}
    n_ov = 0
    same_cnt = 0
    flip_cnt = 0
    bad_cnt = 0
    for k, bp in enumerate(bps):
        j = bb_bp_map.get(int(bp))
        if j is None:
            continue
        n_ov += 1
        d_new = dose[:, k]
        d_old = bb_g[:, j].astype(np.int8)
        ok = (d_new >= 0) & (d_old < 3)
        if np.array_equal(d_new[ok], d_old[ok]):
            same_cnt += 1
        elif np.array_equal(d_new[ok], 2 - d_old[ok]):
            flip_cnt += 1
        else:
            bad_cnt += 1
    assert n_ov >= 50, f"Too few BB.npz overlaps on chr{chrom}: {n_ov}"
    assert bad_cnt == 0, f"BB.npz genotype mismatch on chr{chrom}: bad={bad_cnt}, same={same_cnt}, flip={flip_cnt}"
    # BB.npz stores AADR REF dosage (2-ALT) or ALT dosage — check that polarity is uniform!
    assert min(same_cnt, flip_cnt) == 0, f"Mixed polarity vs BB.npz on chr{chrom}: same={same_cnt}, flip={flip_cnt}"

    # Verify target pair compatibility inside exact locus cM span (prevents any off-by-one Bray index shift!)
    gmap_bp_chk, gmap_cm_chk = load_gmap(gmap_gz)
    bps_cm_chk = interp_cm(bps, gmap_bp_chk, gmap_cm_chk)
    if len(targets_and_exclusions) >= 2:
        t_a = targets_and_exclusions[0][0]
        t_b = targets_and_exclusions[1][0]
        da = dose[b_to_pos[t_a]]
        db = dose[b_to_pos[t_b]]
        ok_m = (da >= 0) & (db >= 0) & (bps_cm_chk >= check_cm[0]) & (bps_cm_chk <= check_cm[1])
        oh_pair = int(((da[ok_m] == 0) & (db[ok_m] == 2)).sum() + ((da[ok_m] == 2) & (db[ok_m] == 0)).sum())
        assert oh_pair <= 3, f"Target pair OH sanity failed on chr{chrom} ({t_a} x {t_b} in {check_cm}): OH={oh_pair}/{int(ok_m.sum())}"

    # 6. Prepare Beagle map (PLINK format: chr id cm bp) and reference VCF for region
    beagle_dir = work_dir / f"beagle_chr{chrom}"
    beagle_dir.mkdir(parents=True, exist_ok=True)
    ref_vcf = beagle_dir / f"ref_chr{chrom}.vcf.gz"
    if not ref_vcf.exists():
        p1 = subprocess.Popen(
            [str(bcftools), "view", "-r", f"{chrom}:{bp_lo}-{bp_hi}", "-m2", "-M2", "-v", "snps", "-Oz", "-o", str(ref_vcf), str(bcf_1kg)]
        )
        p1.wait()
        assert p1.returncode == 0
        subprocess.check_call([str(tabix), "-p", "vcf", str(ref_vcf)])

    gmap_bp, gmap_cm = load_gmap(gmap_gz)
    plink_map = beagle_dir / f"chr{chrom}.plink.map"
    if not plink_map.exists():
        with plink_map.open("w") as f:
            for b, c in zip(gmap_bp, gmap_cm):
                if bp_lo - 1_000_000 <= b <= bp_hi + 1_000_000:
                    f.write(f"{chrom}\t.\t{c:.6f}\t{int(b)}\n")

    # 7. Partner-blinded Beagle phasing for each requested target
    phased_targets: dict[str, dict[int, tuple[int, int]]] = {}
    qc_beagle = {}
    gt_str = {-1: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    for target_lbl, excl_lbls, seed in targets_and_exclusions:
        keep_idx = [i for i, lbl in enumerate(b_labels) if lbl not in excl_lbls]
        keep_lbls = [b_labels[i] for i in keep_idx]
        assert target_lbl in keep_lbls
        t_pos_in_keep = keep_lbls.index(target_lbl)
        t_pos_all = b_to_pos[target_lbl]

        in_vcf = beagle_dir / f"in_{target_lbl}_s{seed}.vcf.gz"
        out_prefix = beagle_dir / f"out_{target_lbl}_s{seed}"
        out_vcf = Path(str(out_prefix) + ".vcf.gz")

        if not out_vcf.exists():
            raw_vcf = beagle_dir / f"in_{target_lbl}_s{seed}.vcf"
            with raw_vcf.open("w") as f:
                f.write("##fileformat=VCFv4.2\n")
                f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(keep_lbls) + "\n")
                for k in range(len(bps)):
                    gts = "\t".join(gt_str[int(dose[i, k])] for i in keep_idx)
                    f.write(f"{chrom}\t{int(bps[k])}\t{candidates[k][2]}\t{refs[k]}\t{alts[k]}\t.\tPASS\t.\tGT\t{gts}\n")
            subprocess.check_call([str(bgzip), "-f", str(raw_vcf)])
            subprocess.check_call([str(tabix), "-p", "vcf", str(in_vcf)])
            cmd = [
                "java", "-Xmx6g", "-jar", str(beagle_jar),
                f"gt={in_vcf}",
                f"ref={ref_vcf}",
                f"map={plink_map}",
                f"out={out_prefix}",
                f"seed={seed}",
                "nthreads=8",
                "impute=false",
            ]
            subprocess.check_call(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # Parse phased haplotypes for target_lbl, verifying 0 dosage flips at observed sites and masking originally missing sites!
        bp_to_k = {int(b): k for k, b in enumerate(bps)}
        haps: dict[int, tuple[int, int]] = {}
        n_obs_chk = 0
        n_flip = 0
        n_miss_masked = 0
        with gzip.open(out_vcf, "rt") as f:
            t_col = None
            for line in f:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    t_col = cols.index(target_lbl)
                    continue
                parts = line.rstrip("\n").split("\t")
                pos = int(parts[1])
                k = bp_to_k.get(pos)
                if k is None:
                    continue
                orig_d = int(dose[t_pos_all, k])
                if orig_d < 0:
                    n_miss_masked += 1
                    continue
                gt = parts[t_col].split(":")[0]
                a, b = gt.split("|")
                ha, hb = int(a), int(b)
                n_obs_chk += 1
                if ha + hb != orig_d:
                    n_flip += 1
                haps[pos] = (ha, hb)
        assert n_flip == 0, f"Beagle dosage flip for {target_lbl} chr{chrom}: {n_flip}"
        phased_targets[target_lbl] = haps
        qc_beagle[target_lbl] = dict(
            n_sites=len(bps), n_obs_chk=n_obs_chk, n_miss_masked=n_miss_masked, n_flip=n_flip, seed=seed,
            excluded=",".join(excl_lbls),
        )

    unphased = dict(
        bps=bps,
        refs=refs,
        alts=alts,
        dose=dose,
        b_to_pos=b_to_pos,
        bb_overlap_n=n_ov,
        bb_same=same_cnt,
        bb_flip=flip_cnt,
    )
    return unphased, phased_targets, qc_beagle


def read_khazar3_sample_region(
    khazar_prefix: Path,
    sample_id: str,
    chrom: int,
    bp_lo: int,
    bp_hi: int,
    refalt_1kg: dict[int, tuple[str, str]],
) -> dict[int, int]:
    """Read unphased ALT dosage in {0,1,2} for one khazar3 sample harmonized to 1000G REF/ALT."""
    fam_lines = Path(f"{khazar_prefix}.fam").read_text().splitlines()
    s_idx = None
    for i, line in enumerate(fam_lines):
        if line.split()[1] == sample_id:
            s_idx = i
            break
    assert s_idx is not None, f"Sample {sample_id} not found in {khazar_prefix}.fam"

    bim_lines = Path(f"{khazar_prefix}.bim").read_text().splitlines()
    cands = []
    seen = set()
    dup = set()
    for snp_i, line in enumerate(bim_lines):
        c_s, _, _, bp_s, a1, a2 = line.split()
        if c_s != str(chrom):
            continue
        bp = int(bp_s)
        if not (bp_lo <= bp <= bp_hi):
            continue
        ra = refalt_1kg.get(bp)
        if ra is None or ra in AMBIG_PAIRS:
            continue
        ref, alt = ra
        a1, a2 = a1.upper(), a2.upper()
        if (a1, a2) == (alt, ref) or (a1.translate(COMP), a2.translate(COMP)) == (alt, ref):
            mode = "a1_is_alt"
        elif (a1, a2) == (ref, alt) or (a1.translate(COMP), a2.translate(COMP)) == (ref, alt):
            mode = "a1_is_ref"
        else:
            continue
        if bp in seen:
            dup.add(bp)
            continue
        seen.add(bp)
        cands.append((bp, snp_i, mode))
    cands = [c for c in cands if c[0] not in dup]
    cands.sort(key=lambda x: x[0])
    if not cands:
        return {}
    snp_arr = np.array([c[1] for c in cands], dtype=np.int64)
    raw = read_plink_bed_subset(Path(f"{khazar_prefix}.bed"), len(fam_lines), len(bim_lines), snp_arr, np.array([s_idx]))[0]
    out = {}
    for k, (bp, _, mode) in enumerate(cands):
        v = int(raw[k])
        if v < 0:
            continue
        out[bp] = v if mode == "a1_is_alt" else (2 - v)
    return out


def aadr_raw_to_alt(raw_val: int) -> int:
    """Convert AADR EIGENSTRAT REF-count (2=REF, 0=ALT, 3=missing) to VCF ALT allele (0=REF, 1=ALT, -1=missing)."""
    if raw_val == 2:
        return 0
    if raw_val == 0:
        return 1
    return -1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=Path.home() / "jewish-genetics")
    ap.add_argument("--dna-phase8", type=Path, default=Path.home() / "dna-phase8")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir = args.out_dir
    work_dir = args.work_dir
    loci_dir = work_dir / "loci"
    out_dir.mkdir(parents=True, exist_ok=True)
    loci_dir.mkdir(parents=True, exist_ok=True)

    base = args.base
    shared = base / "shared_public"
    tools_bio = base / "tools/mamba_bio/bin"
    bcftools = tools_bio / "bcftools"
    bgzip = tools_bio / "bgzip"
    tabix = tools_bio / "tabix"
    beagle_jar = base / "jewish_founder_populations/06_shared_copies/work/beagle.27Feb25.75f.jar"

    refs_1kg = shared / "refs/1000g_phase3_b37"
    gmaps_dir = refs_1kg / "gmaps"
    panel_1kg = base / "jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
    snp_2m_path = shared / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    mjk_npz = base / "medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
    erfurt_npz = args.dna_phase8 / "tarrega_1348_ibd_v1/work/erfurt_norwich_50_aut.npz"
    roq_npz = args.dna_phase8 / "tarrega_1348_ibd_v1/work/roquetes_11_called.npz"
    nor_npz = shared / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
    te32_dir = shared / "derived_calls/te32_glimpse2/ligated"
    nor_lig_dir = shared / "derived_calls/norwich_prjeb55223/ligated"
    gse_prefix = base / "medieval_tsarfat/02_diaspora_ibd_and_european_source/work/gse23636/gse23636"
    bb_npz = base / "historical_network/18_sb604_19panel_modern_snowball/work/prepared/BB.npz"
    roster_tsv = base / "medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/ashkenazi_cline_per_individual.tsv"
    khazar_prefix = shared / "khazar3_1-22_maf0.01mind0.035geno0.005"
    s06_work = base / "jewish_founder_populations/06_shared_copies/work"

    # Record input provenance (public dataset labels + SHA-256 + byte size; no private local paths)
    input_records = []
    def register_input(key: str, source_desc: str, path: Path) -> None:
        input_records.append(dict(
            key=key,
            source=source_desc,
            filename=path.name,
            size_bytes=path.stat().st_size,
            sha256=sha256_file(path),
        ))

    register_input("aadr_2m_snp", "AADR v66.p1 2M compatibility SNP map (doi:10.7910/DVN/FFIDCW)", snp_2m_path)
    register_input("erfurt_raw_2m", "AADR v66.p1 Erfurt/Norwich public autosomal extract", erfurt_npz)
    register_input("tarrega_raw_2m", "PRJEB107193 Tarrega 11-burial called autosomal extract", roq_npz)
    register_input("norwich_clean_2m", "PRJEB55223 Norwich 3-burial damage-masked clean2m extract", nor_npz)
    register_input("gse23636_bed", "GSE23636 Bray Ashkenazi array (.bed)", gse_prefix.with_suffix(".bed"))
    register_input("gse23636_bim", "GSE23636 Bray Ashkenazi array (.bim)", gse_prefix.with_suffix(".bim"))
    register_input("gse23636_fam", "GSE23636 Bray Ashkenazi array (.fam)", gse_prefix.with_suffix(".fam"))
    register_input("bb_96k_check", "Bray 467 96k GRCh37 verification array", bb_npz)
    register_input("bray_roster", "medieval_tsarfat Study 02 GSE23636_unrel roster", roster_tsv)
    register_input("khazar3_bed", "Behar et al. 2013 public modern diaspora array (.bed)", Path(f"{khazar_prefix}.bed"))
    register_input("1000g_panel", "1000 Genomes Phase 3 sample population panel", panel_1kg)
    register_input("s06_chr5_npz", "jewish_founder_populations Study 06 chr5 workspace", s06_work / "chr5.npz")
    register_input("s06_chr15_npz", "jewish_founder_populations Study 06 chr15 workspace", s06_work / "chr15.npz")

    print("[Stage 1] Loading 2M map & raw single-allele ancient caches...", flush=True)
    mjk = np.load(mjk_npz, allow_pickle=True)
    mjk_chrom = mjk["chrom"].astype(np.int32)
    mjk_bp37 = mjk["bp37"].astype(np.int64)
    mjk_cm = mjk["cm"].astype(np.float64)

    erfurt_z = np.load(erfurt_npz, allow_pickle=True)
    erf_gids = {str(g): i for i, g in enumerate(erfurt_z["genetic_id"])}
    erf_geno = erfurt_z["aut_geno"]

    roq_z = np.load(roq_npz, allow_pickle=True)
    roq_gids = {str(g): i for i, g in enumerate(roq_z["individuals"])}
    roq_merged = roq_z["merged_geno"]
    roq_wgs = roq_z["wgs_geno"]
    roq_cap = roq_z["cap_geno"]

    nor_z = np.load(nor_npz, allow_pickle=True)
    nor_gids = {str(g): i for i, g in enumerate(nor_z["genetic_id"])}
    nor_geno = nor_z["geno"]

    eur_samples, all_samples = load_1000g_panel(panel_1kg)
    print(f"  1000G samples: EUR={len(eur_samples)}, ALL={len(all_samples)}", flush=True)

    # Build fast per-chrom bp -> 2M index map
    chr_bp_to_2m: dict[int, dict[int, int]] = {}
    for ch in (2, 3, 4, 5, 6, 10, 12, 14, 15):
        mask = mjk_chrom == ch
        chr_bp_to_2m[ch] = {int(b): int(i) for b, i in zip(mjk_bp37[mask], np.flatnonzero(mask))}

    def raw_ancient_lookup(sample: str, chrom: int, bps: np.ndarray, roq_lib: str = "merged") -> np.ndarray:
        bmap = chr_bp_to_2m[chrom]
        arr = np.full(len(bps), -1, dtype=np.int8)
        if sample in nor_gids:
            vec = nor_geno[nor_gids[sample]]
        elif sample in roq_gids:
            mat = {"merged": roq_merged, "wgs": roq_wgs, "cap": roq_cap}[roq_lib]
            vec = mat[roq_gids[sample]]
        elif sample in erf_gids:
            vec = erf_geno[erf_gids[sample]]
        else:
            raise KeyError(f"Unknown raw ancient sample {sample!r}")
        for k, bp in enumerate(bps):
            idx = bmap.get(int(bp))
            if idx is not None:
                arr[k] = aadr_raw_to_alt(int(vec[idx]))
        return arr

    # Verify AADR polarity against 1000G / te32 REF/ALT on every ancient chromosome we use
    prep_qc_rows = []

    # Helper to find bp bounds from cM bounds using 1000G gmap
    gmap_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    def get_gmap(ch: int) -> tuple[np.ndarray, np.ndarray]:
        if ch not in gmap_cache:
            gmap_cache[ch] = load_gmap(gmaps_dir / f"chr{ch}.b37.gmap.gz")
        return gmap_cache[ch]

    def cm_to_bp_bounds(ch: int, cm_lo: float, cm_hi: float, pad_cm: float = 2.0) -> tuple[int, int]:
        gbp, gcm = get_gmap(ch)
        lo = int(np.interp(max(0.0, cm_lo - pad_cm), gcm, gbp))
        hi = int(np.interp(cm_hi + pad_cm, gcm, gbp))
        return max(1, lo), hi

    # =========================================================================
    # STEP 1A: Partner-blinded Beagle 5.5 phasing for modern Bray focal carriers
    # =========================================================================
    print("[Stage 1A] Preparing GRCh37 GSE23636 & partner-blinded Beagle phasing (chr4, 5, 6, 12)...", flush=True)
    bray_specs = [
        (4, 15.0, 42.0, (25.0, 34.88), [("B0411", ["B0265"], 13091), ("B0265", ["B0411"], 29269)]),
        (5, 55.0, 82.0, (65.0, 73.73), [("B0127", ["B0159"], 13091), ("B0159", ["B0127"], 29269)]),
        (6, 22.0, 52.0, (33.0, 41.00), [("B0210", ["B0019", "B0014", "B0136"], 13091), ("B0019", ["B0210", "B0014", "B0136"], 29269)]),
        (12, 84.0, 112.0, (93.0, 102.87), [("B0379", ["B0425"], 13091), ("B0425", ["B0379"], 29269)]),
    ]
    bray_unphased: dict[int, dict[str, object]] = {}
    bray_phased: dict[tuple[int, str], dict[int, tuple[int, int]]] = {}
    for ch, c_lo, c_hi, chk_cm, targ_specs in bray_specs:
        bp_lo, bp_hi = cm_to_bp_bounds(ch, c_lo, c_hi, pad_cm=2.0)
        bcf_1kg = refs_1kg / f"ALL.chr{ch}.biallelic_snps.bcf"
        unph, ph, qcb = prepare_bray_window_and_phase(
            chrom=ch, bp_lo=bp_lo, bp_hi=bp_hi, check_cm=chk_cm,
            targets_and_exclusions=targ_specs,
            gse_prefix=gse_prefix, snp_2m_path=snp_2m_path, roster_path=roster_tsv,
            bb_npz_path=bb_npz, mjk_chrom=mjk_chrom, mjk_bp37=mjk_bp37,
            bcf_1kg=bcf_1kg, gmap_gz=gmaps_dir / f"chr{ch}.b37.gmap.gz",
            beagle_jar=beagle_jar, bcftools=bcftools, bgzip=bgzip, tabix=tabix, work_dir=work_dir,
        )
        bray_unphased[ch] = unph
        for lbl, hmap in ph.items():
            bray_phased[(ch, lbl)] = hmap
            q = qcb[lbl]
            prep_qc_rows.append(dict(
                stage="beagle_bray", locus=f"chr{ch}_{lbl}", chrom=ch,
                n_sites=q["n_sites"], n_tv=-1, bb_ov=unph["bb_overlap_n"],
                polarity_ok=1.0, beagle_flips=q["n_flip"],
                note=f"obs={q['n_obs_chk']} miss_masked={q['n_miss_masked']} seed={q['seed']} excl={q['excluded']}",
            ))
        print(f"  chr{ch}: {len(unph['bps'])} GRCh37 Bray SNPs (BB.npz ov={unph['bb_overlap_n']}, 0 bad); phased {list(ph.keys())}", flush=True)

    # Helper to save an ancient-focal PSS bundle (with optional extra libraries / holdout truth)
    def build_ancient_pss_bundle(
        locus_id: str,
        chrom: int,
        cm_lo: float,
        cm_hi: float,
        p0_sample: str,
        p0_bcf: Path,
        s1_sample: str,
        s2_sample: str,
        roq_samples: tuple[str, ...] = (),
        extra_truth_fn=None,
    ) -> None:
        bp_lo, bp_hi = cm_to_bp_bounds(chrom, cm_lo, cm_hi, pad_cm=1.5)
        bcf_1kg = refs_1kg / f"ALL.chr{chrom}.biallelic_snps.bcf"
        r1kg = extract_1000g_region(
            bcftools, bcf_1kg, chrom, bp_lo, bp_hi,
            eur_samples, all_samples, set(), [], work_dir, locus_id,
        )
        p0_map = query_ancient_bcf_phased(bcftools, p0_bcf, p0_sample, chrom, bp_lo, bp_hi, min_gp=0.0)

        # Intersect 1000G sites, P0 BCF sites, and AADR 2M grid (so raw S alleles are defined on exact AADR 2M markers!)
        bmap_2m = chr_bp_to_2m[chrom]
        sel_bp = []
        for pos in r1kg["pos"]:
            if pos not in p0_map or pos not in bmap_2m:
                continue
            if p0_map[pos][:2] != r1kg["eur"][pos][:2]:
                continue
            sel_bp.append(pos)
        bps = np.asarray(sel_bp, dtype=np.int64)
        gbp, gcm = get_gmap(chrom)
        cms = interp_cm(bps, gbp, gcm)
        tv = np.array([is_transversion(*r1kg["eur"][int(b)][:2]) for b in bps], dtype=bool)
        ones_eur = np.array([r1kg["eur"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_eur = np.array([r1kg["eur"][int(b)][3] for b in bps], dtype=np.int64)
        ones_all = np.array([r1kg["all"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_all = np.array([r1kg["all"][int(b)][3] for b in bps], dtype=np.int64)

        p0_haps = np.array([[p0_map[int(b)][2], p0_map[int(b)][3]] for b in bps], dtype=np.int8)
        p0_gp = np.array([p0_map[int(b)][4] for b in bps], dtype=np.float32)
        s1_raw = raw_ancient_lookup(s1_sample, chrom, bps, "merged")
        s2_raw = raw_ancient_lookup(s2_sample, chrom, bps, "merged")

        # Polarity sanity check: raw P0 vs GLIMPSE2 homozygous GP>=0.99
        p0_raw = raw_ancient_lookup(p0_sample, chrom, bps, "merged")
        hom0 = (p0_gp >= 0.99) & (p0_haps[:, 0] == 0) & (p0_haps[:, 1] == 0) & (p0_raw >= 0)
        hom1 = (p0_gp >= 0.99) & (p0_haps[:, 0] == 1) & (p0_haps[:, 1] == 1) & (p0_raw >= 0)
        n_pol = int(hom0.sum() + hom1.sum())
        pol_ok = (int((p0_raw[hom0] == 0).sum() + (p0_raw[hom1] == 1).sum()) / n_pol) if n_pol > 0 else 1.0
        assert pol_ok >= 0.985, f"Polarity check failed for {locus_id} ({p0_sample}): {pol_ok:.4f} (n={n_pol})"

        payload = dict(
            locus_id=locus_id,
            layout="PSS",
            people=np.array([p0_sample, s1_sample, s2_sample]),
            chrom=np.full(len(bps), chrom, dtype=np.int32),
            bp=bps,
            cm=cms,
            tv=tv,
            ones_eur=ones_eur,
            zeros_eur=zeros_eur,
            ones_all=ones_all,
            zeros_all=zeros_all,
            col0_p=p0_haps,
            col0_gp=p0_gp,
            col1_s=s1_raw,
            col2_s=s2_raw,
        )
        # Save separate WGS & CAP library calls for any Tarrega sample in S1/S2
        for col_i, sname in ((1, s1_sample), (2, s2_sample)):
            if sname in roq_samples:
                payload[f"col{col_i}_s_wgs"] = raw_ancient_lookup(sname, chrom, bps, "wgs")
                payload[f"col{col_i}_s_cap"] = raw_ancient_lookup(sname, chrom, bps, "cap")

        if extra_truth_fn is not None:
            payload.update(extra_truth_fn(bps, p0_haps, p0_gp))

        np.savez_compressed(loci_dir / f"{locus_id}.npz", **payload)
        win = (cms >= cm_lo) & (cms < cm_hi)
        joint = win & (s1_raw >= 0) & (s2_raw >= 0)
        prep_qc_rows.append(dict(
            stage="ancient_pss", locus=locus_id, chrom=chrom,
            n_sites=int(joint.sum()), n_tv=int((joint & tv).sum()), bb_ov=-1,
            polarity_ok=round(pol_ok, 5), beagle_flips=0,
            note=f"{p0_sample}|{s1_sample}|{s2_sample} win=[{cm_lo:.2f},{cm_hi:.2f}) total_win={int(win.sum())}",
        ))
        print(f"  {locus_id}: joint_in_win={int(joint.sum())} (tv={int((joint & tv).sum())}), pol={pol_ok:.4f}", flush=True)

    # =========================================================================
    # STEP 1B: Build Group 0 Controls (C1-C6) & Group 1 Ancient-Focal Loci
    # =========================================================================
    print("[Stage 1B] Extracting Group 0 empirical controls & Group 1 ancient-focal loci...", flush=True)

    # Extra truth + unphased GP>=0.99 I14853 diploid column for C1 (exact Vasterhus PDS analog)
    def c1_truth(bps: np.ndarray, p0_haps: np.ndarray, p0_gp: np.ndarray) -> dict[str, np.ndarray]:
        boy_map = query_ancient_bcf_phased(bcftools, te32_dir / "te32.chr2.bcf", "I14853.AG", 2, int(bps[0]), int(bps[-1]), min_gp=0.99)
        truth = np.full(len(bps), -1, dtype=np.int8)
        boy_d = np.full(len(bps), -1, dtype=np.int8)
        for k, b in enumerate(bps):
            info = boy_map.get(int(b))
            if info is None:
                continue
            h0, h1 = info[2], info[3]
            boy_d[k] = h0 + h1
            if p0_gp[k] >= 0.99 and p0_haps[k, 0] != p0_haps[k, 1] and h0 == h1:
                truth[k] = h0  # Son homozygous -> mother MUST have transmitted h0!
        return dict(holdout_truth_allele=truth, col1_d_gp99=boy_d)

    # C1 (chr2:70-80 cM, also covers C1b 75-80 cM), C2 (chr2:86-106 cM), C3 (chr2:105-115 cM)
    build_ancient_pss_bundle(
        "C1_erf_mat_same", 2, 70.0, 80.0,
        "I14850.AG", te32_dir / "te32.chr2.bcf", "I14853.AG", "I14898.AG",
        extra_truth_fn=c1_truth,
    )
    build_ancient_pss_bundle(
        "C2_erf_mat_xover", 2, 86.0, 106.0,
        "I14850.AG", te32_dir / "te32.chr2.bcf", "I14853.AG", "I14898.AG",
    )
    build_ancient_pss_bundle(
        "C3_erf_mat_opp", 2, 105.0, 115.0,
        "I14850.AG", te32_dir / "te32.chr2.bcf", "I14853.AG", "I14898.AG",
    )
    build_ancient_pss_bundle(
        "C4_erf_g45_opp", 5, 88.8264, 98.1795,
        "I13867.AG", te32_dir / "te32.chr5.bcf", "I14853.AG", "I13865.AG",
    )
    build_ancient_pss_bundle(
        "C5_norwich_chr2_same", 2, 101.9893, 113.1577,
        "SB604.SG", nor_lig_dir / "norwich_SB604.SG.chr2.bcf", "SB605.SG", "SB676.SG",
    )
    build_ancient_pss_bundle(
        "C6_norwich_chr10_opp", 10, 112.0687, 126.7750,
        "SB604.SG", nor_lig_dir / "norwich_SB604.SG.chr10.bcf", "SB605.SG", "SB676.SG",
    )

    # Group 1 ancient-focal loci
    build_ancient_pss_bundle(
        "L1a_chr4_3site_anc", 4, 23.3891, 34.8832,
        "SB676.SG", nor_lig_dir / "norwich_SB676.SG.chr4.bcf", "ROQ2", "I14903.AG",
        roq_samples=("ROQ2",),
    )
    build_ancient_pss_bundle(
        "L1c_chr4_opp_I14741", 4, 27.0422, 33.0000,
        "I14903.AG", te32_dir / "te32.chr4.bcf", "I14741.AG.TW", "SB676.SG",
    )
    build_ancient_pss_bundle(
        "L2a_chr14_3site_full", 14, 38.8205, 53.9131,
        "SB604.SG", nor_lig_dir / "norwich_SB604.SG.chr14.bcf", "ROQ7", "I13863.AG.TW",
        roq_samples=("ROQ7",),
    )
    build_ancient_pss_bundle(
        "L2b_chr14_3site_drop", 14, 37.7930, 52.0000,
        "SB604.SG", nor_lig_dir / "norwich_SB604.SG.chr14.bcf", "ROQ7", "I14851.AG",
        roq_samples=("ROQ7",),
    )
    build_ancient_pss_bundle(
        "L3a_chr5_norwich_g45", 5, 65.1274, 75.1653,
        "SB604.SG", nor_lig_dir / "norwich_SB604.SG.chr5.bcf", "SB676.SG", "I13867.AG",
    )
    build_ancient_pss_bundle(
        "L3b_chr5_I14903_anc", 5, 62.9211, 73.7257,
        "SB676.SG", nor_lig_dir / "norwich_SB676.SG.chr5.bcf", "SB604.SG", "I14903.AG",
    )
    build_ancient_pss_bundle(
        "L5_chr10_roq4", 10, 102.0300, 118.4300,
        "I13862.AG", te32_dir / "te32.chr10.bcf", "I14738.SG", "ROQ4",
        roq_samples=("ROQ4",),
    )

    # =========================================================================
    # STEP 1C: Modern-focal Bray loci (Group 1 L1b, L3c, L4 + Group 2 L6 chr6)
    # =========================================================================
    print("[Stage 1C] Extracting modern-focal Bray loci (chr4, chr5, chr12 S27920, chr6 B0210)...", flush=True)

    def build_bray_modern_bundle(
        locus_id: str,
        chrom: int,
        cm_lo: float,
        cm_hi: float,
        layout: str,
        col_specs: list[tuple[str, str]],  # (sample_id, kind in {'P_bray', 'D_bray', 'P_anc', 'S_anc'})
        anc_bcf: Path | None = None,
        roq_samples: tuple[str, ...] = (),
        extra_truth_fn=None,
    ) -> None:
        unph = bray_unphased[chrom]
        bps_bray = unph["bps"]
        gbp, gcm = get_gmap(chrom)
        cms_bray = interp_cm(bps_bray, gbp, gcm)
        mask_reg = (cms_bray >= max(0.0, cm_lo - 1.5)) & (cms_bray <= cm_hi + 1.5)
        bps_sub = bps_bray[mask_reg]
        bp_lo, bp_hi = int(bps_sub[0]), int(bps_sub[-1])

        bcf_1kg = refs_1kg / f"ALL.chr{chrom}.biallelic_snps.bcf"
        r1kg = extract_1000g_region(
            bcftools, bcf_1kg, chrom, bp_lo, bp_hi,
            eur_samples, all_samples, set(), [], work_dir, locus_id,
        )
        p_anc_map = None
        if anc_bcf is not None:
            anc_p_name = [s for s, k in col_specs if k == "P_anc"][0]
            p_anc_map = query_ancient_bcf_phased(bcftools, anc_bcf, anc_p_name, chrom, bp_lo, bp_hi, min_gp=0.0)

        # Restrict to sites present in 1000G (and P_anc if applicable)
        bp_to_bray_k = {int(b): k for k, b in enumerate(bps_bray)}
        sel_bp = []
        for b in bps_sub:
            bi = int(b)
            if bi not in r1kg["eur"]:
                continue
            if p_anc_map is not None:
                if bi not in p_anc_map or p_anc_map[bi][:2] != r1kg["eur"][bi][:2]:
                    continue
            sel_bp.append(bi)
        bps = np.asarray(sel_bp, dtype=np.int64)
        cms = interp_cm(bps, gbp, gcm)
        tv = np.array([is_transversion(*r1kg["eur"][int(b)][:2]) for b in bps], dtype=bool)
        ones_eur = np.array([r1kg["eur"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_eur = np.array([r1kg["eur"][int(b)][3] for b in bps], dtype=np.int64)
        ones_all = np.array([r1kg["all"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_all = np.array([r1kg["all"][int(b)][3] for b in bps], dtype=np.int64)

        payload: dict[str, object] = dict(
            locus_id=locus_id,
            layout=layout,
            people=np.array([s for s, _ in col_specs]),
            chrom=np.full(len(bps), chrom, dtype=np.int32),
            bp=bps,
            cm=cms,
            tv=tv,
            ones_eur=ones_eur,
            zeros_eur=zeros_eur,
            ones_all=ones_all,
            zeros_all=zeros_all,
        )
        joint_obs = (cms >= cm_lo) & (cms < cm_hi)
        for ci, (sname, kind) in enumerate(col_specs):
            if kind == "P_bray":
                hmap = bray_phased[(chrom, sname)]
                arr = np.full((len(bps), 2), -1, dtype=np.int8)
                for k, b in enumerate(bps):
                    if int(b) in hmap:
                        arr[k, 0], arr[k, 1] = hmap[int(b)]
                payload[f"col{ci}_p"] = arr
                joint_obs &= (arr[:, 0] >= 0)
            elif kind == "D_bray":
                row_i = unph["b_to_pos"][sname]
                arr = np.array([unph["dose"][row_i, bp_to_bray_k[int(b)]] for b in bps], dtype=np.int8)
                payload[f"col{ci}_d"] = arr
                joint_obs &= (arr >= 0)
            elif kind == "P_anc":
                assert p_anc_map is not None
                arr = np.array([[p_anc_map[int(b)][2], p_anc_map[int(b)][3]] for b in bps], dtype=np.int8)
                payload[f"col{ci}_p"] = arr
                joint_obs &= (arr[:, 0] >= 0)
            elif kind == "S_anc":
                arr = raw_ancient_lookup(sname, chrom, bps, "merged")
                payload[f"col{ci}_s"] = arr
                joint_obs &= (arr >= 0)
                if sname in roq_samples:
                    payload[f"col{ci}_s_wgs"] = raw_ancient_lookup(sname, chrom, bps, "wgs")
                    payload[f"col{ci}_s_cap"] = raw_ancient_lookup(sname, chrom, bps, "cap")
            else:
                raise ValueError(kind)

        if extra_truth_fn is not None:
            payload.update(extra_truth_fn(bps))

        np.savez_compressed(loci_dir / f"{locus_id}.npz", **payload)
        prep_qc_rows.append(dict(
            stage="modern_bray", locus=locus_id, chrom=chrom,
            n_sites=int(joint_obs.sum()), n_tv=int((joint_obs & tv).sum()),
            bb_ov=int(unph["bb_overlap_n"]), polarity_ok=1.0, beagle_flips=0,
            note=f"{layout} {'|'.join(s for s,_ in col_specs)} win=[{cm_lo:.2f},{cm_hi:.2f})",
        ))
        print(f"  {locus_id} ({layout}): joint_in_win={int(joint_obs.sum())} (tv={int((joint_obs & tv).sum())})", flush=True)

    # Group 1 modern-focal chr4:20 (B0411 + B0265 + raw ROQ2 / SB676 / I14903)
    build_bray_modern_bundle(
        "L1b_chr4_mod_roq2_pps", 4, 25.0, 34.8832, "PPS",
        [("B0411", "P_bray"), ("B0265", "P_bray"), ("ROQ2", "S_anc")],
        roq_samples=("ROQ2",),
    )
    build_bray_modern_bundle(
        "L1b_chr4_mod_sb676_pps", 4, 25.0, 34.8832, "PPS",
        [("B0411", "P_bray"), ("B0265", "P_bray"), ("SB676.SG", "S_anc")],
    )
    build_bray_modern_bundle(
        "L1b_chr4_mod_i14903_pps", 4, 25.0, 34.8832, "PPS",
        [("B0411", "P_bray"), ("B0265", "P_bray"), ("I14903.AG", "S_anc")],
    )

    # Group 1 modern-focal chr5:60 (B0127 + B0159 + raw I14903 / SB676)
    build_bray_modern_bundle(
        "L3c_chr5_mod_i14903_pps", 5, 65.0, 73.7257, "PPS",
        [("B0127", "P_bray"), ("B0159", "P_bray"), ("I14903.AG", "S_anc")],
    )
    build_bray_modern_bundle(
        "L3c_chr5_mod_sb676_pps", 5, 65.0, 73.7257, "PPS",
        [("B0127", "P_bray"), ("B0159", "P_bray"), ("SB676.SG", "S_anc")],
    )

    # Group 1 Study 20 lone main-panel diploid rejection: S27920 (chr12:93-102.87 cM)
    build_bray_modern_bundle(
        "L4a_chr12_S27920_sb604_pps", 12, 93.0, 102.8692, "PPS",
        [("B0379", "P_bray"), ("B0425", "P_bray"), ("SB604.SG", "S_anc")],
    )
    build_bray_modern_bundle(
        "L4b_chr12_S27920_sb676_pps", 12, 93.0, 102.8692, "PPS",
        [("B0379", "P_bray"), ("B0425", "P_bray"), ("SB676.SG", "S_anc")],
    )
    build_bray_modern_bundle(
        "L4c_chr12_S27920_4way_pdds", 12, 93.0, 102.8692, "PDDS",
        [("SB604.SG", "P_anc"), ("B0379", "D_bray"), ("B0425", "D_bray"), ("SB676.SG", "S_anc")],
        anc_bcf=nor_lig_dir / "norwich_SB604.SG.chr12.bcf",
    )

    # Group 2 Erfurt chr6 paternal quartet (B0210 / B0019 / B0014 + raw I14853 / I14741)
    # Build Mendelian paternal allele truth for I14853 (boy) via I14850 (mother) subtraction at GP>=0.99!
    def chr6_paternal_truth(bps: np.ndarray) -> dict[str, np.ndarray]:
        mom_m = query_ancient_bcf_phased(bcftools, te32_dir / "te32.chr6.bcf", "I14850.AG", 6, int(bps[0]), int(bps[-1]), min_gp=0.99)
        boy_m = query_ancient_bcf_phased(bcftools, te32_dir / "te32.chr6.bcf", "I14853.AG", 6, int(bps[0]), int(bps[-1]), min_gp=0.99)
        pat = np.full(len(bps), -1, dtype=np.int8)
        for k, b in enumerate(bps):
            bi = int(b)
            if bi not in mom_m or bi not in boy_m:
                continue
            dm = mom_m[bi][2] + mom_m[bi][3]
            db = boy_m[bi][2] + boy_m[bi][3]
            if abs(db - dm) == 2 or (db == 1 and dm == 1):
                continue
            m_al = (dm // 2) if db == 1 else (db // 2)
            pat[k] = db - m_al
        return dict(holdout_truth_allele=pat)

    build_bray_modern_bundle(
        "L6a_chr6_B0210_I14853_pps", 6, 33.0, 41.0, "PPS",
        [("B0210", "P_bray"), ("B0019", "P_bray"), ("I14853.AG", "S_anc")],
        extra_truth_fn=chr6_paternal_truth,
    )
    build_bray_modern_bundle(
        "L6b_chr6_B0210_I14741_pps", 6, 33.0, 41.0, "PPS",
        [("B0210", "P_bray"), ("B0019", "P_bray"), ("I14741.AG.TW", "S_anc")],
        extra_truth_fn=chr6_paternal_truth,
    )
    build_bray_modern_bundle(
        "L6c_chr6_B0210_I14741_pdds", 6, 33.0, 41.0, "PDDS",
        [("B0210", "P_bray"), ("B0019", "D_bray"), ("B0014", "D_bray"), ("I14741.AG.TW", "S_anc")],
        extra_truth_fn=chr6_paternal_truth,
    )
    build_bray_modern_bundle(
        "L6d_chr6_B0019_I14741_pps", 6, 33.0, 41.0, "PPS",
        [("B0019", "P_bray"), ("B0210", "P_bray"), ("I14741.AG.TW", "S_anc")],
        extra_truth_fn=chr6_paternal_truth,
    )

    # =========================================================================
    # STEP 1D: Group 3 Study 06 Italian-Ashkenazi-Erfurt trios (chr5, chr15)
    # =========================================================================
    print("[Stage 1D] Extracting Group 3 Study 06 Italian-Ashkenazi-Erfurt trios (chr5, chr15)...", flush=True)
    s06_specs = [
        ("L7_jfp_chr5", 5, "chr5.npz", "ItalyJew3", "ashkenazy7e", "I13864.AG", (13091, 14533, 30919), (29269, 40973, 52811)),
        ("L8_jfp_chr15", 15, "chr15.npz", "ItalyJew10", "ashkenazy9w", "I13865.AG", (13091, 14533, 30919), (29269, 40973, 52811)),
    ]
    for lid, ch, npz_fn, p_it, p_aj, s_erf, seeds0, seeds1 in s06_specs:
        z = np.load(s06_work / npz_fn, allow_pickle=True)
        bps_s06 = z["bp"].astype(np.int64)
        ab_s06 = z["ab"]  # ALT+REF (verified!)
        mod_d = z["modern"].astype(np.int8)  # (2, M) in {-1,0,1,2}
        obs_s = z["observed"].astype(np.int8)  # (M,) raw AADR in {-1,0,1}

        bcf_1kg = refs_1kg / f"ALL.chr{ch}.biallelic_snps.bcf"
        r1kg = extract_1000g_region(
            bcftools, bcf_1kg, ch, int(bps_s06[0]), int(bps_s06[-1]),
            eur_samples, all_samples, set(), [], work_dir, lid,
        )
        # Verify exact orientation against 1000G REF/ALT (ab_s06 == ALT+REF => 1=ALT, or REF+ALT => flip)
        keep_k = []
        flips = []
        for k, (b, ab) in enumerate(zip(bps_s06, ab_s06)):
            bi = int(b)
            if bi not in r1kg["eur"]:
                continue
            ref, alt = r1kg["eur"][bi][:2]
            ab_s = str(ab).upper()
            if ab_s == alt + ref:
                keep_k.append(k); flips.append(False)
            elif ab_s == ref + alt:
                keep_k.append(k); flips.append(True)
        keep_k = np.asarray(keep_k, dtype=np.int64)
        flips = np.asarray(flips, dtype=bool)
        assert len(keep_k) >= 600, f"Too few 1000G overlaps for {lid}: {len(keep_k)}"

        bps = bps_s06[keep_k]
        gbp, gcm = get_gmap(ch)
        cms = interp_cm(bps, gbp, gcm)
        tv = np.array([is_transversion(*r1kg["eur"][int(b)][:2]) for b in bps], dtype=bool)
        ones_eur = np.array([r1kg["eur"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_eur = np.array([r1kg["eur"][int(b)][3] for b in bps], dtype=np.int64)
        ones_all = np.array([r1kg["all"][int(b)][2] for b in bps], dtype=np.int64)
        zeros_all = np.array([r1kg["all"][int(b)][3] for b in bps], dtype=np.int64)

        def orient_d(v: np.ndarray) -> np.ndarray:
            out = v[keep_k].copy()
            out[(out < 0) | (out > 2)] = -1
            m = out >= 0
            out[m & flips] = 2 - out[m & flips]
            return out

        def orient_s(v: np.ndarray) -> np.ndarray:
            out = v[keep_k].copy()
            out[(out < 0) | (out > 1)] = -1
            m = out >= 0
            out[m & flips] = 1 - out[m & flips]
            return out

        d0 = orient_d(mod_d[0])
        d1 = orient_d(mod_d[1])
        s_raw = orient_s(obs_s)

        # Cross-verify raw s_raw polarity against erfurt_norwich_50_aut.npz!
        s_chk = raw_ancient_lookup(s_erf, ch, bps, "merged")
        both_s = (s_raw >= 0) & (s_chk >= 0)
        pol_ok = float((s_raw[both_s] == s_chk[both_s]).mean()) if both_s.sum() > 0 else 1.0
        assert pol_ok >= 0.99, f"Study 06 raw polarity mismatch on {lid}: {pol_ok:.4f} (n={both_s.sum()})"

        payload: dict[str, object] = dict(
            locus_id=lid,
            layout="PPS",
            people=np.array([p_it, p_aj, s_erf]),
            chrom=np.full(len(bps), ch, dtype=np.int32),
            bp=bps,
            cm=cms,
            tv=tv,
            ones_eur=ones_eur,
            zeros_eur=zeros_eur,
            ones_all=ones_all,
            zeros_all=zeros_all,
            d0=d0,
            d1=d1,
            s_raw=s_raw,
        )
        # Load all 3 partner-blinded Beagle seeds for side 0 & side 1, masking originally missing sites!
        for r_i, (sd0, sd1) in enumerate(zip(seeds0, seeds1)):
            h0 = np.load(s06_work / f"run_{ch}_0_{sd0}.npy")[0].T[keep_k].copy().astype(np.int8)  # (M, 2)
            h1 = np.load(s06_work / f"run_{ch}_1_{sd1}.npy")[0].T[keep_k].copy().astype(np.int8)  # (M, 2)
            h0[flips] = 1 - h0[flips]
            h1[flips] = 1 - h1[flips]
            # Verify 0 dosage flips at observed sites, then mask originally missing sites
            obs0 = d0 >= 0
            obs1 = d1 >= 0
            assert np.array_equal(h0[obs0].sum(1), d0[obs0]), f"{lid} seed {sd0} dosage mismatch!"
            assert np.array_equal(h1[obs1].sum(1), d1[obs1]), f"{lid} seed {sd1} dosage mismatch!"
            h0[~obs0, :] = -1
            h1[~obs1, :] = -1
            payload[f"p0_seed{r_i}"] = h0
            payload[f"p1_seed{r_i}"] = h1

        np.savez_compressed(loci_dir / f"{lid}.npz", **payload)
        joint = (d0 >= 0) & (d1 >= 0) & (s_raw >= 0)
        prep_qc_rows.append(dict(
            stage="study06_jfp", locus=lid, chrom=ch,
            n_sites=int(joint.sum()), n_tv=int((joint & tv).sum()), bb_ov=-1,
            polarity_ok=round(pol_ok, 5), beagle_flips=0,
            note=f"{p_it}|{p_aj}|{s_erf} span=[{cms[0]:.2f},{cms[-1]:.2f}) seeds=3x3 flips={int(flips.sum())}",
        ))
        print(f"  {lid}: joint={int(joint.sum())} (tv={int((joint & tv).sum())}), span=[{cms[0]:.2f},{cms[-1]:.2f}), pol={pol_ok:.4f}", flush=True)

    # =========================================================================
    # STEP 1E: Group 4 Afro-Mediterranean P08 (chr3:94-106 Mb)
    # =========================================================================
    print("[Stage 1E] Extracting Group 4 Afro-Mediterranean P08 (chr3:94-106 Mb)...", flush=True)
    bp_lo_p8, bp_hi_p8 = 94_000_000, 106_000_000
    t_1kg = ["HG02236", "HG01271", "HG01979"]
    bcf_chr3 = refs_1kg / "ALL.chr3.biallelic_snps.bcf"
    r1kg_p8 = extract_1000g_region(
        bcftools, bcf_chr3, 3, bp_lo_p8, bp_hi_p8,
        eur_samples, all_samples, set(t_1kg), t_1kg, work_dir, "L9_afro_P08",
    )
    bmap_chr3 = chr_bp_to_2m[3]
    sel_bp_p8 = [pos for pos in r1kg_p8["pos"] if pos in bmap_chr3 and all(pos in r1kg_p8["target_haps"][s] for s in t_1kg)]
    bps_p8 = np.asarray(sel_bp_p8, dtype=np.int64)
    gbp3, gcm3 = get_gmap(3)
    cms_p8 = interp_cm(bps_p8, gbp3, gcm3)
    tv_p8 = np.array([is_transversion(*r1kg_p8["eur"][int(b)][:2]) for b in bps_p8], dtype=bool)
    ones_eur_p8 = np.array([r1kg_p8["eur"][int(b)][2] for b in bps_p8], dtype=np.int64)
    zeros_eur_p8 = np.array([r1kg_p8["eur"][int(b)][3] for b in bps_p8], dtype=np.int64)
    ones_all_p8 = np.array([r1kg_p8["all"][int(b)][2] for b in bps_p8], dtype=np.int64)
    zeros_all_p8 = np.array([r1kg_p8["all"][int(b)][3] for b in bps_p8], dtype=np.int64)

    refalt_chr3 = {int(b): r1kg_p8["eur"][int(b)][:2] for b in bps_p8}
    seph_d_map = read_khazar3_sample_region(khazar_prefix, "sephardic6tur", 3, bp_lo_p8, bp_hi_p8, refalt_chr3)
    seph_d = np.array([seph_d_map.get(int(b), -1) for b in bps_p8], dtype=np.int8)

    p8_payload: dict[str, object] = dict(
        locus_id="L9_afro_P08",
        chrom=np.full(len(bps_p8), 3, dtype=np.int32),
        bp=bps_p8,
        cm=cms_p8,
        tv=tv_p8,
        ones_eur=ones_eur_p8,
        zeros_eur=zeros_eur_p8,
        ones_all=ones_all_p8,
        zeros_all=zeros_all_p8,
        sephardic6tur_d=seph_d,
        ROQ2_s=raw_ancient_lookup("ROQ2", 3, bps_p8, "merged"),
        ROQ2_s_wgs=raw_ancient_lookup("ROQ2", 3, bps_p8, "wgs"),
        ROQ2_s_cap=raw_ancient_lookup("ROQ2", 3, bps_p8, "cap"),
        ROQ7_s=raw_ancient_lookup("ROQ7", 3, bps_p8, "merged"),
        ROQ7_s_wgs=raw_ancient_lookup("ROQ7", 3, bps_p8, "wgs"),
        ROQ7_s_cap=raw_ancient_lookup("ROQ7", 3, bps_p8, "cap"),
        I14737_s=raw_ancient_lookup("I14737.AG", 3, bps_p8, "merged"),
    )
    for s in t_1kg:
        p8_payload[f"{s}_p"] = np.array([r1kg_p8["target_haps"][s][int(b)] for b in bps_p8], dtype=np.int8)

    # Out-of-fit holdout truth for L9 (HG02236 x HG01271 x ROQ2/I14737): HG01979 (Peru PEL) homozygous alleles!
    pel_h = p8_payload["HG01979_p"]
    p8_payload["holdout_truth_pel_hom"] = np.where((pel_h[:, 0] >= 0) & (pel_h[:, 0] == pel_h[:, 1]), pel_h[:, 0], -1).astype(np.int8)

    # Check sephardic6tur polarity on chr3:96-98 Mb (Study 10 found 0 opposite homozygotes vs ROQ2!)
    core = (bps_p8 >= 96_000_000) & (bps_p8 <= 98_000_000)
    hg_core_d = p8_payload["HG02236_p"][core].sum(1)
    se_core = seph_d[core]
    both_c = (se_core >= 0)
    opp_hom = int(((hg_core_d[both_c] == 0) & (se_core[both_c] == 2)).sum() + ((hg_core_d[both_c] == 2) & (se_core[both_c] == 0)).sum())
    assert opp_hom <= 2, f"P08 sephardic6tur polarity check failed on 96-98 Mb: opp_hom={opp_hom}/{int(both_c.sum())}"

    np.savez_compressed(loci_dir / "L9_afro_P08.npz", **p8_payload)
    prep_qc_rows.append(dict(
        stage="afro_p08", locus="L9_afro_P08", chrom=3,
        n_sites=int((p8_payload["ROQ2_s"] >= 0).sum()),
        n_tv=int(((p8_payload["ROQ2_s"] >= 0) & tv_p8).sum()),
        bb_ov=int((seph_d >= 0).sum()), polarity_ok=1.0, beagle_flips=0,
        note=f"94-106Mb cm=[{cms_p8[0]:.3f},{cms_p8[-1]:.3f}) ROQ2={int((p8_payload['ROQ2_s']>=0).sum())} I14737={int((p8_payload['I14737_s']>=0).sum())} seph_core_opp={opp_hom}/{int(both_c.sum())}",
    ))
    print(f"  L9_afro_P08: sites={len(bps_p8)} (ROQ2={int((p8_payload['ROQ2_s']>=0).sum())}, I14737={int((p8_payload['I14737_s']>=0).sum())}, seph={int((seph_d>=0).sum())}, core_opp={opp_hom})", flush=True)

    # Save inputs.tsv and prep_qc.tsv
    with (out_dir / "inputs.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["key", "source", "filename", "size_bytes", "sha256"], delimiter="\t")
        w.writeheader()
        w.writerows(input_records)

    with (out_dir / "prep_qc.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["stage", "locus", "chrom", "n_sites", "n_tv", "bb_ov", "polarity_ok", "beagle_flips", "note"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(prep_qc_rows)

    print(f"[Stage 1] Complete. Wrote {len(prep_qc_rows)} QC rows and {len(input_records)} input hashes.", flush=True)


if __name__ == "__main__":
    main()
