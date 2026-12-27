#!/usr/bin/env python3
"""Track 1B (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Independent off-panel raw-BAM read verification for the two I14741 Levantine x cross-site
medieval Jewish trio candidates:
  - T1_chr10_R3361: R3361.SG x I14741.AG.TW x ROQ5 (chr10:44.583-48.412 Mb)
  - T2_chr1_I11095: I11095.AG x I14741.AG.TW x SB605.SG (chr1:244.267-245.491 Mb)

Downloads <= 1.1 GB total via AWS S3 SRA Normalized (R3361, I11095, I14741), ENA BAMs (ROQ5),
and a targeted HTTP .bai range slice for distal chr1 of SB605.SG (avoiding its 16.55 GB BAM).
Evaluates strictly off-panel 1000G Phase 3 biallelic sites (absent from AADR 2M & ancIBD H5)
with read-level IBD1-vs-IBD0 LLRs (af_EUR & af_ALL, all-site & transversions, library-matched
and strict 7-bp end-trimming), 4,096 depth-matched Monte Carlo background/1-copy trials,
same-chromosome control windows from the exact same BAMs, and 3-way raw-read compatibility.
"""
from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np
import pysam

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work/track1b"
OUT = STUDY / "outputs"

PUB = HOME / "jewish-genetics/shared_public"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
NORW_CLEAN_2M = PUB / "derived_calls/norwich_prjeb55223/norwich_3_clean_2m.npz"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
RAW_ANC10_NPZ = HOME / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/work_stage2/raw_ancient_10.npz"

KG_REF_DIR = PUB / "refs/1000g_phase3_b37"
KG_PANEL_FILE = HOME / "jewish-genetics/jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
ARIA2C = str(HOME / "jewish-genetics/tools/mamba_bio/bin/aria2c")
SAMTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/samtools")
BCFTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools")
SAM_DUMP = str(HOME / "jewish-genetics/tools/mamba_sra/bin/sam-dump")

# Target intervals (exact 3-way overlaps from Stage 1A)
LOCI = {
    "T1_chr10_R3361": dict(
        chrom=10,
        target_bp=(44583027, 48412337),
        scan_bp=(43000000, 134000000),
        ctrl_step=4_000_000,
        members=["R3361.SG", "I14741.AG.TW", "ROQ5"],
    ),
    "T2_chr1_I11095": dict(
        chrom=1,
        target_bp=(244266817, 245490691),
        scan_bp=(210000000, 249000000),
        ctrl_step=1_500_000,
        members=["I11095.AG", "I14741.AG.TW", "SB605.SG"],
    ),
}

# Standard end-trimming per library protocol (strict 7-bp sensitivity run on all 5)
STD_TRIM = {
    "R3361.SG": 2,
    "I11095.AG": 2,
    "I14741.AG.TW": 2,
    "ROQ5": 2,
    "SB605.SG": 7,  # non-UDG ATLAS-recalibrated
}

DOWNLOAD_SPECS = {
    "R3361_sra": dict(
        url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR9856986/ERR9856986",
        size=454082915, md5="031af48d4459e5ff7d2b2acb3ac05b33", fname="ERR9856986.sra",
    ),
    "I11095_sra": dict(
        url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR9806460/ERR9806460",
        size=92419390, md5="8b8269336eafb9e9f37b415e056ba858", fname="ERR9806460.sra",
    ),
    "I14741_bam": dict(
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR161/ERR16136697/I14741.AG.TW.bam",
        size=316160137, md5="59218d8efa62c9b293f835d47614886a", fname="I14741.AG.TW.bam",
    ),
    "I14741_bai": dict(
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR161/ERR16136697/I14741.AG.TW.bam.bai",
        size=5972440, md5="024897c5b94fd5c7aa2ff8eaf6f2053e", fname="I14741.AG.TW.bam.bai",
    ),
    "ROQ5_bam1": dict(
        url="http://ftp.sra.ebi.ac.uk/vol1/err/ERR169/081/ERR16914981/ERR16914981.bam",
        size=106077997, md5="f90b6778b897fadc3f193c76e5bbebc9", fname="ERR16914981.bam",
    ),
    "ROQ5_bam2": dict(
        url="http://ftp.sra.ebi.ac.uk/vol1/err/ERR169/082/ERR16914982/ERR16914982.bam",
        size=99230352, md5="f0ccda82008bff6bdf1225bdc0f7c66c", fname="ERR16914982.bam",
    ),
    "SB605_bai": dict(
        url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077612/SB605.merged.rg.markdup.indrealn_recalibrated.bam.bai",
        size=8561480, md5="06c9dd4b127c8f3c577973c48eb09c05", fname="SB605.bam.bai",
    ),
}
SB605_BAM_URL = "http://ftp.sra.ebi.ac.uk/vol1/run/ERR100/ERR10077612/SB605.merged.rg.markdup.indrealn_recalibrated.bam"


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def download_verified(spec: dict, dl_dir: Path) -> Path:
    dl_dir.mkdir(parents=True, exist_ok=True)
    final = dl_dir / spec["fname"]
    part = dl_dir / (spec["fname"] + ".part")
    if final.exists() and final.stat().st_size == spec["size"]:
        return final
    ok = False
    for att in range(1, 20):
        cmd = [
            ARIA2C, "-x", "4", "-s", "4", "-k", "5M", "--file-allocation=none",
            "--max-tries=20", "--retry-wait=8", "--timeout=120", "--connect-timeout=30",
            "--lowest-speed-limit=1K", "--continue=true", "--console-log-level=warn",
            "-d", str(part.parent), "-o", part.name, spec["url"],
        ]
        res = subprocess.run(cmd)
        ctrl = part.with_name(part.name + ".aria2")
        if res.returncode == 0 and part.exists() and not ctrl.exists():
            ok = True
            break
        time.sleep(8)
    if not ok:
        raise RuntimeError(f"Download failed for {spec['fname']}")
    if part.stat().st_size != spec["size"]:
        raise RuntimeError(f"Size mismatch {spec['fname']}: {part.stat().st_size} != {spec['size']}")
    h = hashlib.md5()
    with part.open("rb") as f:
        for ch in iter(lambda: f.read(2 << 20), b""):
            h.update(ch)
    if h.hexdigest() != spec["md5"]:
        raise RuntimeError(f"MD5 mismatch {spec['fname']}: {h.hexdigest()} != {spec['md5']}")
    part.rename(final)
    return final


def sra_contig_name(sra_path: Path, chrom: int) -> tuple[str, int]:
    """Safely inspect @SQ lines from SRA Normalized using a 1-bp MT slice (never unbounded)."""
    for probe in ("MT:1-1", "chrM:1-1", f"{chrom}:1-1", f"chr{chrom}:1-1"):
        p = subprocess.run([SAM_DUMP, "--header", "--aligned-region", probe, str(sra_path)],
                           capture_output=True, text=True)
        for ln in p.stdout.splitlines():
            if ln.startswith("@SQ"):
                sn, ln_v = "", 0
                for tok in ln.split("\t"):
                    if tok.startswith("SN:"): sn = tok[3:]
                    elif tok.startswith("LN:"): ln_v = int(tok[3:])
                if sn in (str(chrom), f"chr{chrom}"):
                    return sn, ln_v
    raise RuntimeError(f"Could not find contig {chrom} in {sra_path}")


def extract_sra_region_bam(sra_path: Path, chrom: int, bp0: int, bp1: int, out_bam: Path) -> None:
    if out_bam.exists() and Path(str(out_bam) + ".bai").exists():
        return
    sn, clen = sra_contig_name(sra_path, chrom)
    expected = 249250621 if chrom == 1 else 135534747
    assert clen == expected, f"{sra_path} contig {sn} len {clen} != GRCh37 {expected}"
    region = f"{sn}:{bp0}-{bp1}"
    p1 = subprocess.Popen([SAM_DUMP, "--header", "--aligned-region", region, str(sra_path)], stdout=subprocess.PIPE)
    p2 = subprocess.Popen([SAMTOOLS, "view", "-u", "-F", "3844", "-q", "30", "-"], stdin=p1.stdout, stdout=subprocess.PIPE)
    p3 = subprocess.Popen([SAMTOOLS, "sort", "-@", "4", "-O", "bam", "-o", str(out_bam), "-"], stdin=p2.stdout)
    p1.stdout.close(); p2.stdout.close()
    rc3 = p3.wait(); rc2 = p2.wait(); rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0 or rc3 != 0:
        raise RuntimeError(f"extract_sra_region_bam failed: {rc1}, {rc2}, {rc3}")
    subprocess.run([SAMTOOLS, "index", str(out_bam)], check=True)


def prepare_region_bams() -> dict[tuple[str, int], Path]:
    dl_dir = WORK / "raw_dl"
    bam_dir = WORK / "bams"
    bam_dir.mkdir(parents=True, exist_ok=True)
    bams: dict[tuple[str, int], Path] = {}

    # 1. R3361 chr10
    r3361_bam = bam_dir / "R3361_chr10.bam"
    if not (r3361_bam.exists() and Path(str(r3361_bam) + ".bai").exists()):
        print("[1B] Fetching R3361.SG AWS S3 SRA (454 MB)...", flush=True)
        sra = download_verified(DOWNLOAD_SPECS["R3361_sra"], dl_dir)
        extract_sra_region_bam(sra, 10, 43000000, 134000000, r3361_bam)
        sra.unlink(missing_ok=True)
    bams[("R3361.SG", 10)] = r3361_bam

    # 2. I11095 chr1
    i11095_bam = bam_dir / "I11095_chr1.bam"
    if not (i11095_bam.exists() and Path(str(i11095_bam) + ".bai").exists()):
        print("[1B] Fetching I11095.AG AWS S3 SRA (92 MB)...", flush=True)
        sra = download_verified(DOWNLOAD_SPECS["I11095_sra"], dl_dir)
        extract_sra_region_bam(sra, 1, 210000000, 249000000, i11095_bam)
        sra.unlink(missing_ok=True)
    bams[("I11095.AG", 1)] = i11095_bam

    # 3. I14741 chr10 & chr1 (from original GRCh37 ENA BAM + BAI, 316 MB)
    i14741_c10 = bam_dir / "I14741_chr10.bam"
    i14741_c1 = bam_dir / "I14741_chr1.bam"
    if not (i14741_c10.exists() and i14741_c1.exists()):
        print("[1B] Fetching I14741.AG.TW ENA BAM (316 MB + 6 MB BAI)...", flush=True)
        bam = download_verified(DOWNLOAD_SPECS["I14741_bam"], dl_dir)
        bai = download_verified(DOWNLOAD_SPECS["I14741_bai"], dl_dir)
        hdr = subprocess.check_output([SAMTOOLS, "view", "-H", str(bam)], text=True)
        sn10 = "chr10" if "SN:chr10\t" in hdr else "10"
        sn1 = "chr1" if "SN:chr1\t" in hdr else "1"
        for sn, reg, dst in [(sn10, "43000000-134000000", i14741_c10), (sn1, "210000000-249000000", i14741_c1)]:
            subprocess.run([SAMTOOLS, "view", "-b", "-F", "3844", "-q", "30", str(bam), f"{sn}:{reg}", "-o", str(dst)], check=True)
            subprocess.run([SAMTOOLS, "index", str(dst)], check=True)
        bam.unlink(missing_ok=True); bai.unlink(missing_ok=True)
        (dl_dir / "ERR16136697.sra").unlink(missing_ok=True)
    bams[("I14741.AG.TW", 10)] = i14741_c10
    bams[("I14741.AG.TW", 1)] = i14741_c1

    # 4. ROQ5 chr10 (ENA unaligned single-end BAMs ERR16914981 + ERR16914982 -> bwa mem -> dedup -> chr10)
    roq5_c10 = bam_dir / "ROQ5_chr10.bam"
    if not (roq5_c10.exists() and Path(str(roq5_c10) + ".bai").exists()):
        print("[1B] Aligning ROQ5 ENA reads (ERR16914981 + ERR16914982, ~4.6M SE reads) to hs37d5...", flush=True)
        b1 = download_verified(DOWNLOAD_SPECS["ROQ5_bam1"], dl_dir)
        b2 = download_verified(DOWNLOAD_SPECS["ROQ5_bam2"], dl_dir)
        ref = str(PUB / "refs/hs37d5/hs37d5.fa")
        bwa = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bwa")
        aln_tmp = bam_dir / "roq5_aln_c10.tmp.bam"
        cmd_str = (
            f"set -o pipefail; "
            f"({SAMTOOLS} fastq {b1}; {SAMTOOLS} fastq {b2}) "
            f"| {bwa} mem -t 2 {ref} - 2>/dev/null "
            f"| {SAMTOOLS} view -u -F 2308 -q 30 - "
            f"| {SAMTOOLS} sort -m 512M -O bam -o {aln_tmp} -"
        )
        subprocess.run(["bash", "-c", cmd_str], check=True)
        ded_tmp = bam_dir / "roq5_ded_all.tmp.bam"
        subprocess.run([SAMTOOLS, "markdup", "-r", str(aln_tmp), str(ded_tmp)], check=True)
        subprocess.run([SAMTOOLS, "index", str(ded_tmp)], check=True)
        subprocess.run([SAMTOOLS, "view", "-b", str(ded_tmp), "10:43000000-134000000", "-o", str(roq5_c10)], check=True)
        subprocess.run([SAMTOOLS, "index", str(roq5_c10)], check=True)
        for tmp in (b1, b2, aln_tmp, ded_tmp, Path(str(ded_tmp) + ".bai"),
                    bam_dir / "roq5_1_sorted.bam", bam_dir / "roq5_2_sorted.bam",
                    bam_dir / "roq5_1_sorted.bam.bai", bam_dir / "roq5_2_sorted.bam.bai"):
            tmp.unlink(missing_ok=True)
    bams[("ROQ5", 10)] = roq5_c10

    # 5. SB605 distal chr1 via HTTP .bai range slice (avoids downloading 16.55 GB full BAM!)
    sb605_c1 = bam_dir / "SB605_chr1.bam"
    if not (sb605_c1.exists() and Path(str(sb605_c1) + ".bai").exists()):
        print("[1B] Fetching SB605.SG .bai (8.6 MB) and HTTP range-slicing chr1:210-249 Mb...", flush=True)
        bai = download_verified(DOWNLOAD_SPECS["SB605_bai"], dl_dir)
        hdr = subprocess.check_output([SAMTOOLS, "view", "-H", SB605_BAM_URL], text=True)
        sn1 = "chr1" if "SN:chr1\t" in hdr else "1"
        raw_slice = bam_dir / "SB605_chr1_raw.bam"
        for att in range(1, 8):
            res = subprocess.run([
                SAMTOOLS, "view", "-b", "-F", "3844", "-q", "30",
                "-X", SB605_BAM_URL, str(bai), f"{sn1}:210000000-249000000",
                "-o", str(raw_slice),
            ])
            if res.returncode == 0 and raw_slice.exists() and raw_slice.stat().st_size > 1_000_000:
                qc = subprocess.run([SAMTOOLS, "quickcheck", str(raw_slice)])
                if qc.returncode == 0:
                    break
            time.sleep(8)
        else:
            raise RuntimeError("SB605 HTTP range slice failed")
        subprocess.run([SAMTOOLS, "sort", "-@", "4", "-o", str(sb605_c1), str(raw_slice)], check=True)
        subprocess.run([SAMTOOLS, "index", str(sb605_c1)], check=True)
        raw_slice.unlink(missing_ok=True)
        bai.unlink(missing_ok=True)
    bams[("SB605.SG", 1)] = sb605_c1

    return bams


def load_1000g_sites(chrom: int, bp0: int, bp1: int, panel_pos: set[int]) -> dict:
    """Load all 1000G Phase 3 biallelic SNPs on [bp0, bp1] with MAF>=0.01 in EUR or ALL."""
    eur_s, all_s = [], []
    with KG_PANEL_FILE.open() as f:
        h = f.readline().strip().split()
        is_, isup = h.index("sample"), h.index("super_pop")
        for ln in f:
            p = ln.strip().split()
            if len(p) > max(is_, isup):
                all_s.append(p[is_])
                if p[isup] == "EUR":
                    eur_s.append(p[is_])
    eur_f = WORK / "eur_list.txt"
    eur_f.write_text("\n".join(eur_s) + "\n")
    bcf = KG_REF_DIR / f"ALL.chr{chrom}.biallelic_snps.bcf"
    region = f"{chrom}:{bp0}-{bp1}"

    # Query ALL AF directly from BCF INFO/AC,AN and EUR AC,AN via bcftools view -S
    p1 = subprocess.Popen([BCFTOOLS, "query", "-r", region, "-f", "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n", str(bcf)],
                          stdout=subprocess.PIPE, text=True)
    all_map = {}
    dup = set()
    for ln in p1.stdout:
        ps, ref, alt, acs, ans = ln.rstrip("\n").split("\t")
        pos = int(ps)
        if pos in all_map or pos in dup:
            dup.add(pos); all_map.pop(pos, None); continue
        if len(ref) != 1 or len(alt) != 1:
            continue
        af_all = int(acs) / max(int(ans), 1)
        all_map[pos] = (ref.upper(), alt.upper(), af_all)
    p1.wait()

    v1 = subprocess.Popen([BCFTOOLS, "view", "-S", str(eur_f), "-r", region, "-m2", "-M2", "-v", "snps", "-Ou", str(bcf)],
                          stdout=subprocess.PIPE)
    v2 = subprocess.Popen([BCFTOOLS, "query", "-f", "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n"],
                          stdin=v1.stdout, stdout=subprocess.PIPE, text=True)
    v1.stdout.close()
    pos_l, ref_l, alt_l, tv_l, afe_l, afa_l, inpan_l = [], [], [], [], [], [], []
    seen = set()
    for ln in v2.stdout:
        ps, ref, alt, acs, ans = ln.rstrip("\n").split("\t")
        pos = int(ps)
        if pos not in all_map or pos in seen:
            continue
        ref, alt = ref.upper(), alt.upper()
        if (ref, alt) != all_map[pos][:2]:
            continue
        seen.add(pos)
        af_eur = int(acs) / max(int(ans), 1)
        af_all = all_map[pos][2]
        if min(af_eur, 1 - af_eur) < 0.01 and min(af_all, 1 - af_all) < 0.01:
            continue
        is_tv = not ((ref, alt) in (("A","G"),("G","A"),("C","T"),("T","C")))
        pos_l.append(pos)
        ref_l.append(ord(ref))
        alt_l.append(ord(alt))
        tv_l.append(is_tv)
        afe_l.append(np.clip(af_eur, 0.001, 0.999))
        afa_l.append(np.clip(af_all, 0.001, 0.999))
        inpan_l.append(pos in panel_pos)
    v2.wait(); v1.wait()

    print(f"[1B] chr{chrom}:{bp0/1e6:.1f}-{bp1/1e6:.1f}Mb: {len(pos_l)} 1000G MAF>=1% SNPs ({sum(not x for x in inpan_l)} off-panel, {sum(inpan_l)} in-panel)", flush=True)
    return dict(
        pos=np.array(pos_l, dtype=np.int32),
        ref=np.array(ref_l, dtype=np.uint8),
        alt=np.array(alt_l, dtype=np.uint8),
        is_tv=np.array(tv_l, dtype=bool),
        af_eur=np.array(afe_l, dtype=np.float64),
        af_all=np.array(afa_l, dtype=np.float64),
        in_panel=np.array(inpan_l, dtype=bool),
    )


def count_bam_reads_at_sites(bam_path: Path, chrom: int, sites: dict, trim_bp: int, bq_min: int = 20) -> tuple[np.ndarray, np.ndarray, dict]:
    """Single-pass read-level base counts (n_ref, n_alt) at all 1-based sites['pos'], enforcing end-trim and BQ."""
    pos_arr = sites["pos"]
    ref_arr = sites["ref"]
    alt_arr = sites["alt"]
    n_sites = len(pos_arr)
    n_ref = np.zeros(n_sites, dtype=np.uint16)
    n_alt = np.zeros(n_sites, dtype=np.uint16)

    # 0-based position lookup via searchsorted (pos_arr is sorted)
    pos0_arr = pos_arr - 1
    n_reads = 0
    seen_qname_pos = set()  # prevent overlapping mate double-counting within paired reads

    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        sn = f"chr{chrom}" if f"chr{chrom}" in af.references else str(chrom)
        bp0, bp1 = int(pos0_arr[0]), int(pos0_arr[-1]) + 1
        for read in af.fetch(sn, bp0, bp1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
                continue
            if read.mapping_quality < 30:
                continue
            seq = read.query_sequence
            quals = read.query_qualities
            if seq is None or quals is None:
                continue
            rlen = len(seq)
            if rlen < 2 * trim_bp + 5:
                continue
            rs = read.reference_start
            re = read.reference_end
            if re is None:
                continue
            lo = int(np.searchsorted(pos0_arr, rs, side="left"))
            hi = int(np.searchsorted(pos0_arr, re, side="left"))
            if lo >= hi:
                continue
            n_reads += 1
            # Map aligned reference positions to query positions only for reads overlapping >=1 SNP
            pairs = read.get_aligned_pairs(matches_only=True)
            # Build fast dict for this read (short aDNA read ~40-100 bp)
            r2q = {rpos: qpos for qpos, rpos in pairs}
            is_paired = read.is_paired
            qn = read.query_name if is_paired else None
            for idx in range(lo, hi):
                rp = int(pos0_arr[idx])
                qp = r2q.get(rp)
                if qp is None:
                    continue
                if qp < trim_bp or (rlen - 1 - qp) < trim_bp:
                    continue
                if quals[qp] < bq_min:
                    continue
                if is_paired:
                    key = (qn, idx)
                    if key in seen_qname_pos:
                        continue
                    seen_qname_pos.add(key)
                b = ord(seq[qp].upper())
                if b == ref_arr[idx]:
                    if n_ref[idx] < 65000:
                        n_ref[idx] += 1
                elif b == alt_arr[idx]:
                    if n_alt[idx] < 65000:
                        n_alt[idx] += 1

    cov_sites = int(((n_ref + n_alt) > 0).sum())
    mean_dp = float((n_ref + n_alt).mean())
    return n_ref, n_alt, dict(n_reads_used=n_reads, cov_sites=cov_sites, mean_dp=mean_dp)


def read_level_llr_and_mc(
    r0_a: np.ndarray, r1_a: np.ndarray,
    r0_b: np.ndarray, r1_b: np.ndarray,
    af: np.ndarray, eps: float = 0.002, n_mc: int = 4096, seed: int = 2301
) -> dict:
    """Exact read-level IBD1 vs IBD0 LLR + 4,096 depth-matched Monte Carlo background & 1-copy sims."""
    dp_a = (r0_a + r1_a).astype(np.int32)
    dp_b = (r0_b + r1_b).astype(np.int32)
    m = (dp_a > 0) & (dp_b > 0)
    n = int(m.sum())
    if n == 0:
        return dict(n_sites=0, llr=float("nan"), p_bg=float("nan"), sens=float("nan"),
                    p_ibd1_le=float("nan"), rand_mm=float("nan"))

    ra0, ra1 = r0_a[m].astype(np.float64), r1_a[m].astype(np.float64)
    rb0, rb1 = r0_b[m].astype(np.float64), r1_b[m].astype(np.float64)
    p = af[m]
    q = 1.0 - p

    def calc_llr(a0, a1, b0, b1):
        # Genotype likelihoods P(r0, r1 | g) up to binomial constant (cancels in ratio!)
        la0 = ((1 - eps) ** a0) * (eps ** a1)
        la1 = 0.5 ** (a0 + a1)
        la2 = (eps ** a0) * ((1 - eps) ** a1)
        lb0 = ((1 - eps) ** b0) * (eps ** b1)
        lb1 = 0.5 ** (b0 + b1)
        lb2 = (eps ** b0) * ((1 - eps) ** b1)

        # IBD0 joint genotype likelihood = (q^2 la0 + 2pq la1 + p^2 la2) * (same for b)
        p0_a = (q * q) * la0 + (2 * p * q) * la1 + (p * p) * la2
        p0_b = (q * q) * lb0 + (2 * p * q) * lb1 + (p * p) * lb2
        lik0 = p0_a * p0_b

        # IBD1 Cotterman joint: (0,0)=q^3, (0,1)=(1,0)=q^2 p, (1,1)=pq, (1,2)=(2,1)=p^2 q, (2,2)=p^3
        lik1 = (
            (q ** 3) * la0 * lb0
            + (q * q * p) * (la0 * lb1 + la1 * lb0)
            + (p * q) * la1 * lb1
            + (p * p * q) * (la1 * lb2 + la2 * lb1)
            + (p ** 3) * la2 * lb2
        )
        return np.log(np.maximum(lik1, 1e-300) / np.maximum(lik0, 1e-300))

    obs_site_llr = calc_llr(ra0, ra1, rb0, rb1)
    obs_llr = float(obs_site_llr.sum())

    # Random-read mismatch expectation at covered sites
    fa = ra1 / (ra0 + ra1)
    fb = rb1 / (rb0 + rb1)
    rand_mm = float((fa * (1 - fb) + (1 - fa) * fb).mean())

    # Vectorized 4,096 Monte Carlo simulation at exact observed depths (da, db) and af p
    rng = np.random.default_rng(seed)
    da = dp_a[m]
    db = dp_b[m]

    # Sample genotypes for IBD0 and IBD1 across (n_mc, n) in chunks of 512 to stay tiny in RAM
    def sim_scores(mode: str) -> np.ndarray:
        scores = np.empty(n_mc, dtype=np.float64)
        bs = 512
        for s0 in range(0, n_mc, bs):
            k = min(bs, n_mc - s0)
            if mode == "ibd0":
                ga = rng.binomial(2, p, size=(k, n))
                gb = rng.binomial(2, p, size=(k, n))
            else:
                # 1 shared allele + 1 independent allele each
                sh = rng.binomial(1, p, size=(k, n))
                ga = sh + rng.binomial(1, p, size=(k, n))
                gb = sh + rng.binomial(1, p, size=(k, n))
            pa_alt = np.where(ga == 0, eps, np.where(ga == 1, 0.5, 1.0 - eps))
            pb_alt = np.where(gb == 0, eps, np.where(gb == 1, 0.5, 1.0 - eps))
            sa1 = rng.binomial(da[None, :], pa_alt)
            sa0 = da[None, :] - sa1
            sb1 = rng.binomial(db[None, :], pb_alt)
            sb0 = db[None, :] - sb1
            scores[s0:s0 + k] = calc_llr(sa0, sa1, sb0, sb1).sum(axis=1)
        return scores

    bg_sc = sim_scores("ibd0")
    s1_sc = sim_scores("ibd1")
    p_bg = float((bg_sc >= obs_llr).mean())
    q95 = float(np.quantile(bg_sc, 0.95))
    sens = float((s1_sc > q95).mean())
    p_ibd1_le = float((s1_sc <= obs_llr).mean())

    return dict(n_sites=n, llr=obs_llr, p_bg=p_bg, sens=sens, p_ibd1_le=p_ibd1_le, rand_mm=rand_mm)


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    bams = prepare_region_bams()

    # Load AADR 2M positions + raw genotypes for identity self-check & panel exclusion
    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        ch_2m = zp["chrom"].astype(np.int16)
        bp_2m = zp["bp37"].astype(np.int32)
        gids_2m = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    gid_to_r = {g: i for i, g in enumerate(gids_2m)}
    n2m = len(bp_2m)

    def unpack_row(g):
        idx = np.arange(n2m, dtype=np.int32)
        return ((pmat[gid_to_r[g]][idx >> 2] >> (6 - 2 * (idx & 3))) & 3).astype(np.uint8)

    with np.load(NORW_CLEAN_2M, allow_pickle=True) as zn:
        nor_map = {str(nid): zn["geno"][i].astype(np.uint8) for i, nid in enumerate(zn["genetic_id"])}

    # Load A1/A2 for identity check
    key2m = ch_2m.astype(np.int64) * 10**9 + bp_2m.astype(np.int64)
    k2i = {int(k): i for i, k in enumerate(key2m.tolist())}
    a1_2m = np.zeros(n2m, dtype=np.uint8)
    a2_2m = np.zeros(n2m, dtype=np.uint8)
    with AADR_SNP.open() as f:
        for ln in f:
            p = ln.split()
            if p[1].isdigit() and 1 <= int(p[1]) <= 22:
                idx = k2i.get(int(p[1]) * 10**9 + int(float(p[3])))
                if idx is not None:
                    a1_2m[idx] = ord(p[4][0]); a2_2m[idx] = ord(p[5][0])

    with np.load(RAW_ANC10_NPZ, allow_pickle=True) as zr:
        r_ch, r_bp = zr["chrom"].astype(np.int16), zr["bp"].astype(np.int32)
        r_a1 = np.fromiter((ord(str(x)[0]) for x in zr["a1"]), dtype=np.uint8)
        r_a2 = np.fromiter((ord(str(x)[0]) for x in zr["a2"]), dtype=np.uint8)
        anc10_raw = {k: zr[k] for k in ("g_R3361", "g_I11095")}

    qc_rows = []
    pair_rows = []
    ctrl_rows = []
    trio3_rows = []

    for tid, spec in LOCI.items():
        ch = spec["chrom"]
        tb0, tb1 = spec["target_bp"]
        sb0, sb1 = spec["scan_bp"]
        members = spec["members"]

        # Exact panel set = union of AADR 2M and ancIBD H5 positions on this chromosome
        with h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as fh:
            h5_pos = set(int(x) for x in fh["variants/POS"][:].tolist())
        m2c = ch_2m == ch
        panel_pos = h5_pos | set(int(x) for x in bp_2m[m2c].tolist())

        sites = load_1000g_sites(ch, sb0, sb1, panel_pos)
        pos = sites["pos"]
        in_tgt = (pos >= tb0) & (pos <= tb1)
        off_p = ~sites["in_panel"]
        in_p = sites["in_panel"]
        tv = sites["is_tv"]

        # Count reads for each member under standard trim and strict 7-bp trim
        counts = {}  # (trim_mode, member) -> (n_ref, n_alt)
        for tmode in ("std_trim", "strict_7bp"):
            for mem in members:
                tr = STD_TRIM[mem] if tmode == "std_trim" else 7
                nr, na, st = count_bam_reads_at_sites(bams[(mem, ch)], ch, sites, trim_bp=tr)
                counts[(tmode, mem)] = (nr, na)

                # Identity self-check on in-panel TV outside target against AADR / raw_anc10
                if tmode == "std_trim":
                    chk_map = {}
                    if mem in ("R3361.SG", "I11095.AG"):
                        gk = "g_R3361" if mem == "R3361.SG" else "g_I11095"
                        mc = r_ch == ch
                        for b, a1, a2, gv in zip(r_bp[mc], r_a1[mc], r_a2[mc], anc10_raw[gk][mc]):
                            if gv in (0, 2):
                                chk_map[int(b)] = (int(a1), int(a2), int(gv))
                    else:
                        gv_arr = nor_map[mem] if mem in nor_map else unpack_row(mem)
                        for b, a1, a2, gv in zip(bp_2m[m2c], a1_2m[m2c], a2_2m[m2c], gv_arr[m2c]):
                            if gv in (0, 2):
                                chk_map[int(b)] = (int(a1), int(a2), int(gv))
                    n_chk, n_ok, n_pure, n_pure_ok = 0, 0, 0, 0
                    for idx in np.where((~in_tgt) & in_p & tv & ((nr + na) > 0))[0]:
                        rec = chk_map.get(int(pos[idx]))
                        if rec is None:
                            continue
                        a1, a2, gv = rec
                        exp_base = a1 if gv == 2 else a2
                        if nr[idx] > na[idx]:
                            obs_base = int(sites["ref"][idx])
                        elif na[idx] > nr[idx]:
                            obs_base = int(sites["alt"][idx])
                        else:
                            continue
                        n_chk += 1
                        if obs_base == exp_base:
                            n_ok += 1
                        if (nr[idx] + na[idx]) >= 3 and (nr[idx] == 0 or na[idx] == 0):
                            n_pure += 1
                            if obs_base == exp_base:
                                n_pure_ok += 1
                    conc = n_ok / max(n_chk, 1)
                    conc_pure = n_pure_ok / max(n_pure, 1) if n_pure > 0 else float("nan")
                    off_tgt_cov = int((in_tgt & off_p & ((nr + na) > 0)).sum())
                    off_tgt_dp = float((nr + na)[in_tgt & off_p].mean())
                    qc_rows.append(dict(
                        trio_id=tid, chrom=ch, member=mem, trim_bp=tr,
                        n_reads_used=st["n_reads_used"],
                        scan_cov_sites=st["cov_sites"], scan_mean_dp=f"{st['mean_dp']:.4f}",
                        target_offpanel_cov_sites=off_tgt_cov, target_offpanel_mean_dp=f"{off_tgt_dp:.4f}",
                        id_check_tv_n=n_chk, id_check_tv_conc=f"{conc:.5f}",
                        id_check_pure_dp3_n=n_pure, id_check_pure_dp3_conc=f"{conc_pure:.5f}" if np.isfinite(conc_pure) else "NA",
                    ))
                    print(f"  [QC] {tid} {mem:12s} trim={tr}bp | reads={st['n_reads_used']:7d} | tgt_offpanel_cov={off_tgt_cov:5d} (dp={off_tgt_dp:.3f}x) | ID_TV_conc={n_ok}/{n_chk} ({conc:.4f}) pure_dp3={n_pure_ok}/{n_pure}", flush=True)
                    assert conc >= 0.93, f"BAM identity check failed for {mem}: {conc:.4f}"
                    if n_pure >= 100:
                        assert conc_pure >= 0.985, f"BAM pure dp>=3 identity check failed for {mem}: {conc_pure:.4f}"

        # Define non-overlapping same-chromosome control windows of exact same physical length
        tlen = tb1 - tb0
        ctrl_wins = []
        w = sb0
        while w + tlen <= sb1:
            if not (w <= tb1 + 500_000 and w + tlen >= tb0 - 500_000):
                ctrl_wins.append((w, w + tlen))
            w += spec["ctrl_step"]

        # Pairwise tests on target + controls
        pairs = [(members[0], members[1]), (members[0], members[2]), (members[1], members[2])]
        for tmode in ("std_trim", "strict_7bp"):
            for mA, mB in pairs:
                ra0, ra1 = counts[(tmode, mA)]
                rb0, rb1 = counts[(tmode, mB)]
                for subset_name, smask in [
                    ("off_panel_all", off_p),
                    ("off_panel_tv", off_p & tv),
                    ("in_panel_all", in_p),
                    ("in_panel_tv", in_p & tv),
                ]:
                    # Background mismatch rate outside target on same chromosome
                    bg_m = (~in_tgt) & smask & ((ra0 + ra1) > 0) & ((rb0 + rb1) > 0)
                    if bg_m.sum() > 0:
                        fa_bg = ra1[bg_m] / (ra0[bg_m] + ra1[bg_m])
                        fb_bg = rb1[bg_m] / (rb0[bg_m] + rb1[bg_m])
                        bg_mm = float((fa_bg * (1 - fb_bg) + (1 - fa_bg) * fb_bg).mean())
                    else:
                        bg_mm = float("nan")

                    tm = in_tgt & smask
                    for af_tag, af_arr in [("EUR", sites["af_eur"]), ("ALL", sites["af_all"])]:
                        if tmode == "strict_7bp" and af_tag == "ALL":
                            continue
                        if subset_name.startswith("in_panel") and (tmode == "strict_7bp" or af_tag == "ALL"):
                            continue
                        res = read_level_llr_and_mc(
                            ra0[tm], ra1[tm], rb0[tm], rb1[tm], af_arr[tm],
                            eps=0.002, n_mc=4096, seed=2301,
                        )
                        mm_ratio = res["rand_mm"] / bg_mm if (np.isfinite(bg_mm) and bg_mm > 0 and np.isfinite(res["rand_mm"])) else float("nan")

                        # Compute same-chromosome control window LLRs on std_trim EUR off_panel_all & off_panel_tv
                        c_rank, c_n, c_med_llr, c_med_mmr = "NA", 0, "NA", "NA"
                        if tmode == "std_trim" and af_tag == "EUR" and subset_name in ("off_panel_all", "off_panel_tv"):
                            c_llrs = []
                            c_mmrs = []
                            for ci, (cb0, cb1) in enumerate(ctrl_wins):
                                cmask = (pos >= cb0) & (pos <= cb1) & smask
                                cres = read_level_llr_and_mc(
                                    ra0[cmask], ra1[cmask], rb0[cmask], rb1[cmask], af_arr[cmask],
                                    eps=0.002, n_mc=1, seed=2301,
                                )
                                if cres["n_sites"] >= 10 and np.isfinite(cres["llr"]):
                                    cmr = cres["rand_mm"] / bg_mm if bg_mm > 0 else float("nan")
                                    c_llrs.append(cres["llr"])
                                    c_mmrs.append(cmr)
                                    ctrl_rows.append(dict(
                                        trio_id=tid, pair=f"{mA}x{mB}", subset=subset_name,
                                        ctrl_idx=ci, bp_start=cb0, bp_end=cb1,
                                        n_sites=cres["n_sites"], llr_eur=f"{cres['llr']:.3f}",
                                        mm_ratio=f"{cmr:.3f}",
                                    ))
                            if c_llrs and np.isfinite(res["llr"]):
                                c_n = len(c_llrs)
                                c_rank = str(1 + sum(x > res["llr"] for x in c_llrs))
                                c_med_llr = f"{float(np.median(c_llrs)):.3f}"
                                c_med_mmr = f"{float(np.median(c_mmrs)):.3f}"

                        pair_rows.append(dict(
                            trio_id=tid, chrom=ch, pair=f"{mA}x{mB}",
                            trim_mode=tmode, subset=subset_name, af_panel=af_tag,
                            n_sites=res["n_sites"],
                            llr=f"{res['llr']:.3f}" if np.isfinite(res["llr"]) else "NA",
                            mc_p_bg=f"{res['p_bg']:.5f}" if np.isfinite(res["p_bg"]) else "NA",
                            mc_sens_95=f"{res['sens']:.4f}" if np.isfinite(res["sens"]) else "NA",
                            mc_p_ibd1_le=f"{res['p_ibd1_le']:.5f}" if np.isfinite(res["p_ibd1_le"]) else "NA",
                            target_mm=f"{res['rand_mm']:.4f}" if np.isfinite(res["rand_mm"]) else "NA",
                            bg_mm=f"{bg_mm:.4f}" if np.isfinite(bg_mm) else "NA",
                            mm_ratio=f"{mm_ratio:.3f}" if np.isfinite(mm_ratio) else "NA",
                            ctrl_rank=c_rank, ctrl_n=c_n, ctrl_med_llr=c_med_llr, ctrl_med_mm_ratio=c_med_mmr,
                        ))
                        if tmode == "std_trim" and af_tag == "EUR" and subset_name.startswith("off_panel"):
                            print(
                                f"  [1B] {tid} {mA}x{mB:12s} {subset_name:14s}: n={res['n_sites']:4d} "
                                f"LLR={res['llr']:+7.2f} p_bg={res['p_bg']:.4f} sens={res['sens']:.2f} "
                                f"mm_ratio={mm_ratio:.3f} (ctrl_rank={c_rank}/{c_n}, ctrl_med_LLR={c_med_llr})",
                                flush=True,
                            )

        # 3-way simultaneous raw-read compatibility on strictly off-panel sites (std_trim)
        ra0, ra1 = counts[("std_trim", members[0])]
        rb0, rb1 = counts[("std_trim", members[1])]
        rc0, rc1 = counts[("std_trim", members[2])]
        for sname, smask in [("off_panel_all", off_p), ("off_panel_tv", off_p & tv), ("in_panel_all", in_p)]:
            m3_tgt = in_tgt & smask & ((ra0 + ra1) > 0) & ((rb0 + rb1) > 0) & ((rc0 + rc1) > 0)
            m3_bg = (~in_tgt) & smask & ((ra0 + ra1) > 0) & ((rb0 + rb1) > 0) & ((rc0 + rc1) > 0)
            def three_way_stats(mk):
                idx = np.where(mk)[0]
                if len(idx) == 0:
                    return 0, 0, float("nan"), 0
                fa = ra1[idx] / (ra0[idx] + ra1[idx])
                fb = rb1[idx] / (rb0[idx] + rb1[idx])
                fc = rc1[idx] / (rc0[idx] + rc1[idx])
                # Prob all 3 random draws agree = fa*fb*fc + (1-fa)*(1-fb)*(1-fc)
                p_agree = float((fa * fb * fc + (1 - fa) * (1 - fb) * (1 - fc)).mean())
                # Strict diploid-read 3-way conflict: at >=2x depth in >=2 members, one sees only REF and another only ALT
                hom0_a = (ra0[idx] >= 2) & (ra1[idx] == 0); hom1_a = (ra1[idx] >= 2) & (ra0[idx] == 0)
                hom0_b = (rb0[idx] >= 2) & (rb1[idx] == 0); hom1_b = (rb1[idx] >= 2) & (rb0[idx] == 0)
                hom0_c = (rc0[idx] >= 2) & (rc1[idx] == 0); hom1_c = (rc1[idx] >= 2) & (rc0[idx] == 0)
                n_dp2_conf = int(((hom0_a | hom0_b | hom0_c) & (hom1_a | hom1_b | hom1_c)).sum())
                n_dp2_any = int(((hom0_a | hom1_a).astype(int) + (hom0_b | hom1_b).astype(int) + (hom0_c | hom1_c).astype(int) >= 2).sum())
                return len(idx), n_dp2_any, p_agree, n_dp2_conf

            nt, n2t, pt, ct = three_way_stats(m3_tgt)
            nb, n2b, pb, cb = three_way_stats(m3_bg)
            trio3_rows.append(dict(
                trio_id=tid, chrom=ch, subset=sname,
                n_cov3_target=nt, p_3way_agree_target=f"{pt:.4f}" if np.isfinite(pt) else "NA",
                n_cov3_bg=nb, p_3way_agree_bg=f"{pb:.4f}" if np.isfinite(pb) else "NA",
                dp2_sites_target=n2t, dp2_conflicts_target=ct,
                dp2_sites_bg=n2b, dp2_conflicts_bg=cb,
            ))

    write_tsv(OUT / "stage1b_bam_qc.tsv", qc_rows)
    write_tsv(OUT / "stage1b_offpanel_pair_tests.tsv", pair_rows)
    write_tsv(OUT / "stage1b_offpanel_ctrl_windows.tsv", ctrl_rows)
    write_tsv(OUT / "stage1b_offpanel_3way_compat.tsv", trio3_rows)
    print("\n[Stage 1B COMPLETE]", flush=True)


if __name__ == "__main__":
    main()
