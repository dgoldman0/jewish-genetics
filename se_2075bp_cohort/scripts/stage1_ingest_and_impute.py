#!/usr/bin/env python3
"""
Stage 1: Verified ENA BAM ingestion, QC, dual-grid 2M/1240K calling,
mtDNA (HaploGrep3) + chrY (YFull v10) calling, and GLIMPSE2_phase_avx512
diploid imputation + ancIBD HDF5 construction for the 27 PRJEB106907
SE (2075/2026 BP) individuals.

Overlaps sequential ENA downloads (aria2c -x 4 -s 4, 1 BAM at a time)
with per-sample calling and GLIMPSE2_phase_avx512 phasing (workers x --threads 1).
Preserves verified original BAMs + compact derived artifacts in --derived-dir
while deleting temporary per-chr masked BAMs and ligated BCFs after each sample.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time
import urllib.request

import h5py
import numpy as np
import pysam
from cyvcf2 import VCF

AUTOSOMES = list(range(1, 23))
VALID_BASES = {"A", "C", "G", "T"}


def log(msg: str) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def run_cmd(cmd: list[str], quiet: bool = True) -> subprocess.CompletedProcess:
    res = subprocess.run(
        cmd,
        stdout=subprocess.DEVNULL if quiet else None,
        stderr=subprocess.PIPE,
        text=True,
    )
    if res.returncode != 0:
        tail = (res.stderr or "")[-600:]
        raise RuntimeError(f"Command failed (rc={res.returncode}): {' '.join(cmd)}\n{tail}")
    return res


def file_hashes(path: Path) -> tuple[str, str, int]:
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    n = 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h_md5.update(chunk)
            h_sha.update(chunk)
            n += len(chunk)
    return h_md5.hexdigest(), h_sha.hexdigest(), n


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def decode_allele_arr(arr: np.ndarray) -> np.ndarray:
    if arr.ndim == 2:
        arr = arr[:, 0]
    out = []
    for x in arr:
        if isinstance(x, (bytes, np.bytes_)):
            out.append(x.decode("utf-8").upper())
        else:
            out.append(str(x).upper())
    return np.array(out, dtype="U4")


def head_content_length(url: str, timeout: int = 20) -> int | None:
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "adna-ingest/1.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return int(cl) if cl and cl.isdigit() else None
    except Exception:
        return None


def aria2c_verified_ena(
    https_url: str, dst: Path, exp_bytes: int, exp_md5: str, aria2c: str, tag: str
) -> tuple[str, str, int, float, str]:
    """Download BAM via aria2c -x 4 -s 4; prefer http:// only if HEAD Content-Length matches."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size == exp_bytes:
        md5, sha, n = file_hashes(dst)
        if md5 == exp_md5 and n == exp_bytes:
            log(f"[DL {tag}] Reusing verified {dst.name} ({n/1e6:.1f} MB)")
            return md5, sha, n, 0.0, "cached"

    http_url = https_url.replace("https://", "http://", 1)
    ftp_url = https_url.replace("https://", "ftp://", 1)
    cl_http = head_content_length(http_url)
    candidate_urls = [ftp_url, http_url, https_url] if cl_http == exp_bytes else [ftp_url, https_url, http_url]

    part = dst.with_name(dst.name + ".part")
    aria2_ctl = dst.with_name(dst.name + ".part.aria2")
    t0 = time.time()
    for attempt in range(1, 41):
        url = candidate_urls[min((attempt - 1) // 12, len(candidate_urls) - 1)]
        cmd = [
            aria2c, "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
            "--max-tries=30", "--retry-wait=10", "--timeout=120", "--connect-timeout=30",
            "--lowest-speed-limit=1K", "--continue=true",
            "--summary-interval=120", "--console-log-level=warn",
            "-d", str(part.parent), "-o", part.name, url,
        ]
        res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if res.returncode == 0 and part.exists() and not aria2_ctl.exists():
            md5, sha, n = file_hashes(part)
            if n == exp_bytes and md5 == exp_md5:
                part.replace(dst)
                dt = max(0.1, time.time() - t0)
                proto = "ena_http" if url.startswith("http://") else ("ena_ftp" if url.startswith("ftp://") else "ena_https")
                log(f"[DL {tag}] Verified {dst.name} ({n/1e6:.1f} MB in {dt:.1f}s = {n/1e6/dt:.2f} MB/s via {proto})")
                return md5, sha, n, dt, proto
            log(f"[DL {tag}] Hash/size mismatch (got {n}/{exp_bytes}, md5={md5}/{exp_md5}); rotating protocol and retrying...")
            part.replace(part.with_name(part.name + f".bad{attempt}"))
            candidate_urls = candidate_urls[1:] + candidate_urls[:1]
            time.sleep(5)
            continue
        log(f"[DL {tag}] Attempt {attempt} incomplete (rc={res.returncode}); preserving .part/.aria2 and retrying...")
        time.sleep(10)
    raise RuntimeError(f"ENA download failed after 40 attempts for {tag} ({https_url})")


def measure_damage_from_bam(bam_path: Path, has_chr: bool, hs37_fa: Path) -> dict:
    c1 = "chr1" if has_chr else "1"
    fa = pysam.FastaFile(str(hs37_fa))
    seq1 = fa.fetch("1")
    ct_tot, ct_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    ga_tot, ga_sub = np.zeros(7, np.int64), np.zeros(7, np.int64)
    rlens = []
    n_sc = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as af:
        for aln in af.fetch(c1):
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 30:
                continue
            qs = aln.query_sequence
            if not qs or len(qs) < 25:
                continue
            rlens.append(len(qs))
            pairs = aln.get_aligned_pairs(matches_only=True)
            if len(pairs) >= 20:
                ql = len(qs)
                if not aln.is_reverse:
                    for qpos, rpos in pairs[:7]:
                        if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                            ct_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ct_sub[qpos] += 1
                    for qpos, rpos in pairs[-7:]:
                        d3 = ql - 1 - qpos
                        if 0 <= d3 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                            ga_tot[d3] += 1
                            if qs[qpos].upper() == "A":
                                ga_sub[d3] += 1
                else:
                    for qpos, rpos in pairs[-7:]:
                        d5 = ql - 1 - qpos
                        if 0 <= d5 < 7 and rpos < len(seq1) and seq1[rpos].upper() == "G":
                            ct_tot[d5] += 1
                            if qs[qpos].upper() == "A":
                                ct_sub[d5] += 1
                    for qpos, rpos in pairs[:7]:
                        if qpos < 7 and rpos < len(seq1) and seq1[rpos].upper() == "C":
                            ga_tot[qpos] += 1
                            if qs[qpos].upper() == "T":
                                ga_sub[qpos] += 1
            n_sc += 1
            if n_sc >= 120_000:
                break
    fa.close()
    ct1 = float(100.0 * ct_sub[0] / max(1, ct_tot[0]))
    ct2 = float(100.0 * ct_sub[1] / max(1, ct_tot[1]))
    ga1 = float(100.0 * ga_sub[0] / max(1, ga_tot[0]))
    ga2 = float(100.0 * ga_sub[1] / max(1, ga_tot[1]))
    trim_bp = 7 if max(ct2, ga2) >= 5.0 else (0 if max(ct1, ga1) <= 1.5 else 2)
    return dict(
        mean_read_len=round(float(np.mean(rlens)), 1) if rlens else 0.0,
        ct_5p_pos1_pct=round(ct1, 2), ct_5p_pos2_pct=round(ct2, 2),
        ga_3p_pos1_pct=round(ga1, 2), ga_3p_pos2_pct=round(ga2, 2),
        trim_bp=trim_bp, n_damage_reads=n_sc,
    )


def _split_mask_one_contig(args: tuple) -> tuple[str, int, int]:
    raw_bam_str, samtools, cname, bare, out_bam_str, trim_bp, is_mt = args
    out_bam = Path(out_bam_str)
    bai = out_bam.with_name(out_bam.name + ".bai")
    if out_bam.exists() and bai.exists() and out_bam.stat().st_size > 100:
        return bare, -1, 0
    tmp = out_bam.with_name(out_bam.name + ".tmp.bam")
    min_mq = 20 if is_mt else 30
    n_kept = bp_kept = 0
    with pysam.AlignmentFile(raw_bam_str, "rb") as fin:
        hdr = fin.header.to_dict()
        for sq in hdr.get("SQ", []):
            sn = sq["SN"]
            if is_mt and sn == cname:
                sq["SN"] = "MT"
            elif sn.startswith("chr"):
                sq["SN"] = sn[3:]
        with pysam.AlignmentFile(str(tmp), "wb", header=hdr) as fout:
            for aln in fin.fetch(cname):
                if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < min_mq:
                    continue
                if (not is_mt) and trim_bp > 0:
                    quals = aln.query_qualities
                    if quals is not None and len(quals) > 2 * trim_bp:
                        qa = bytearray(quals)
                        for k in range(trim_bp):
                            qa[k] = 2
                            qa[-1 - k] = 2
                        aln.query_qualities = qa
                fout.write(aln)
                n_kept += 1
                bp_kept += aln.query_alignment_length
    tmp.replace(out_bam)
    run_cmd([samtools, "index", str(out_bam)])
    return bare, n_kept, bp_kept


def load_2m_markers_by_chr(markers_snp: Path) -> tuple[dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]], int, str]:
    """Load markers.snp (1,243,531 GRCh37 2M markers) grouped by chromosome."""
    _, snp_sha, _ = file_hashes(markers_snp)
    by_chr_idx: dict[int, list[int]] = defaultdict(list)
    by_chr_bp: dict[int, list[int]] = defaultdict(list)
    by_chr_a1: dict[int, list[str]] = defaultdict(list)
    by_chr_a2: dict[int, list[str]] = defaultdict(list)
    total = 0
    with markers_snp.open(encoding="utf-8") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) < 6:
                continue
            c = int(p[1])
            by_chr_idx[c].append(idx)
            by_chr_bp[c].append(int(p[3]))
            by_chr_a1[c].append(p[4].upper())
            by_chr_a2[c].append(p[5].upper())
            total += 1
    out = {}
    for c in AUTOSOMES:
        out[c] = (
            np.array(by_chr_idx[c], dtype=np.int32),
            np.array(by_chr_bp[c], dtype=np.int32),
            np.array(by_chr_a1[c], dtype="U1"),
            np.array(by_chr_a2[c], dtype="U1"),
        )
    return out, total, snp_sha


def _pileup_dual_one_chr(args: tuple) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Single-pass pileup on masked chr{ch}.bam for BOTH 2M markers.snp and 1240K haproh_ref."""
    ch, bam_path, haproh_h5, bp_2m, a1_2m, a2_2m = args
    with h5py.File(haproh_h5, "r") as rf:
        pos_r = rf["variants/POS"][:]
        ref_r = decode_allele_arr(rf["variants/REF"][:])
        alt_r = decode_allele_arr(rf["variants/ALT"][:])

    n_1240 = pos_r.size
    n_2m = bp_2m.size
    rc_1240 = np.zeros(n_1240, dtype=np.uint16)
    ac_1240 = np.zeros(n_1240, dtype=np.uint16)
    c1_2m = np.zeros(n_2m, dtype=np.uint16)
    c2_2m = np.zeros(n_2m, dtype=np.uint16)

    # Map 0-based position -> (idx_1240 or -1, ref_1240, alt_1240, idx_2m or -1, a1_2m, a2_2m)
    pos_map: dict[int, list] = {}
    for i in range(n_1240):
        pos_map[int(pos_r[i]) - 1] = [i, ref_r[i], alt_r[i], -1, "", ""]
    for j in range(n_2m):
        p0 = int(bp_2m[j]) - 1
        ent = pos_map.get(p0)
        if ent is None:
            pos_map[p0] = [-1, "", "", j, str(a1_2m[j]), str(a2_2m[j])]
        else:
            ent[3] = j
            ent[4] = str(a1_2m[j])
            ent[5] = str(a2_2m[j])

    with pysam.AlignmentFile(bam_path, "rb") as af:
        for col in af.pileup(str(ch), truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
            ent = pos_map.get(col.reference_pos)
            if ent is None:
                continue
            i12, r12, a12, i2m, b1_2m, b2_2m = ent
            b_cnt = {"A": 0, "C": 0, "G": 0, "T": 0}
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b in b_cnt:
                    b_cnt[b] += 1
            if i12 >= 0:
                rc_1240[i12] = min(65535, b_cnt.get(r12, 0))
                ac_1240[i12] = min(65535, b_cnt.get(a12, 0))
            if i2m >= 0:
                c1_2m[i2m] = min(65535, b_cnt.get(b1_2m, 0))
                c2_2m[i2m] = min(65535, b_cnt.get(b2_2m, 0))
    return ch, rc_1240, ac_1240, c1_2m, c2_2m


def get_chrx_grid(panel_dir: Path) -> list[tuple[int, str, str, float]]:
    ref_x = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    keep_x, last_p = [], -10_000
    for v in ref_x:
        if v.POS < 2_700_000 or v.POS > 154_930_000 or len(v.ALT) != 1 or v.POS - last_p < 2500:
            continue
        ac_v, an_v = v.INFO.get("AC"), v.INFO.get("AN")
        if ac_v is None or an_v is None or an_v == 0:
            continue
        afv = float(ac_v[0] if isinstance(ac_v, (tuple, list)) else ac_v) / float(an_v)
        if 0.05 <= afv <= 0.95:
            keep_x.append((int(v.POS), v.REF, v.ALT[0], afv))
            last_p = int(v.POS)
    ref_x.close()
    return keep_x


def load_chrx_contam_snps(panel_dir: Path) -> dict[int, tuple[str, str, float]]:
    ref_x = VCF(str(panel_dir / "ALL.chrX.biallelic_snps.bcf"))
    x_snps = {}
    for v in ref_x("X:5000000-150000000"):
        if len(v.ALT) != 1 or (v.REF + v.ALT[0]) in ("AG", "GA", "CT", "TC"):
            continue
        ac, an = v.INFO.get("AC"), v.INFO.get("AN")
        if ac is None or an is None or an == 0:
            continue
        afv = float(ac[0] if isinstance(ac, (tuple, list)) else ac) / float(an)
        if 0.10 <= afv <= 0.90:
            x_snps[v.POS - 1] = (v.REF, v.ALT[0], afv)
    ref_x.close()
    return x_snps


def call_mt_haplogrep3(
    sid: str, mt_bam: Path, out_dir: Path, bcftools: str, haplogrep3: str, hs37_fa: Path
) -> dict:
    sdir = out_dir / sid
    sdir.mkdir(parents=True, exist_ok=True)
    done_json = sdir / f"{sid}.mt.json"
    cons_npz = sdir / f"{sid}.mt_cons.npz"
    if done_json.exists() and cons_npz.exists():
        return json.loads(done_json.read_text())

    if not mt_bam.exists():
        res = dict(sample_id=sid, mt_reads=0, mt_mean_depth=0.0, mt_cov_ge2_pct=0.0,
                   hg3_raw_haplogroup="NO_MT_BAM", hg3_raw_quality=0.0,
                   hg3_haplogroup="NO_MT_BAM", hg3_quality=0.0, mt_het_sites=0,
                   n_polys=0, mt_polys="", not_found_polys="", remaining_polys="")
        np.savez_compressed(str(cons_npz), base=np.full(16569, ord("N"), dtype=np.uint8), depth=np.zeros(16569, dtype=np.uint16))
        done_json.write_text(json.dumps(res, indent=2))
        return res

    base_arr = np.full(16569, ord("N"), dtype=np.uint8)
    depth_arr = np.zeros(16569, dtype=np.uint16)
    mt_het = 0
    n_reads = 0
    with pysam.AlignmentFile(str(mt_bam), "rb") as af:
        n_reads = sum(1 for _ in af.fetch("MT"))
        for col in af.pileup("MT", 0, 16569, truncate=True, min_mapping_quality=20, min_base_quality=20, stepper="samtools"):
            pos = col.reference_pos
            if not (0 <= pos < 16569):
                continue
            cnts = {"A": 0, "C": 0, "G": 0, "T": 0}
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                if b in cnts:
                    cnts[b] += 1
            tot = sum(cnts.values())
            depth_arr[pos] = min(65535, tot)
            if tot >= 2:
                sc = sorted(cnts.items(), key=lambda x: -x[1])
                best_b, best_c = sc[0]
                sec_c = sc[1][1]
                if best_c / tot >= 0.80:
                    base_arr[pos] = ord(best_b)
                if tot >= 10 and sec_c >= 2 and (sec_c / tot) >= 0.15:
                    mt_het += 1
    np.savez_compressed(str(cons_npz), base=base_arr, depth=depth_arr)

    if n_reads < 20:
        res = dict(sample_id=sid, mt_reads=n_reads, mt_mean_depth=round(float(depth_arr.mean()), 1),
                   mt_cov_ge2_pct=round(float(100.0 * (depth_arr >= 2).mean()), 2),
                   hg3_raw_haplogroup="LOW_READS", hg3_raw_quality=0.0,
                   hg3_haplogroup="LOW_READS", hg3_quality=0.0, mt_het_sites=mt_het,
                   n_polys=0, mt_polys="", not_found_polys="", remaining_polys="")
        done_json.write_text(json.dumps(res, indent=2))
        return res

    cov2 = depth_arr >= 2
    mean_dp = float(depth_arr.mean())
    cov2_pct = float(100.0 * cov2.mean())
    ranges, in_r, rs = [], False, 0
    for i in range(16569):
        if cov2[i] and not in_r:
            in_r, rs = True, i + 1
        elif (not cov2[i]) and in_r:
            in_r = False
            ranges.append(f"{rs}-{i}")
    if in_r:
        ranges.append(f"{rs}-16569")
    hsd_range = ";".join(ranges) if ranges else "1-16569"

    vcf_filt = sdir / f"{sid}.MT.vcf.gz"
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-f", str(hs37_fa), "-r", "MT", "-q", "20", "-Q", "20", "-d", "2000", "-a", "DP,AD", "-Ou", str(mt_bam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen([bcftools, "call", "--ploidy", "1", "-mv", "-Ou"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p3 = subprocess.Popen([bcftools, "view", "-i", "FMT/DP>=2 && QUAL>=20", "-Oz", "-o", str(vcf_filt)], stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert p1.stdout and p2.stdout
    p1.stdout.close(); p2.stdout.close()
    _, err3 = p3.communicate()
    p1.wait(); p2.wait()
    if p3.returncode != 0:
        raise RuntimeError(f"bcftools MT call failed for {sid}: {err3.decode('utf-8','ignore')[-300:]}")
    run_cmd([bcftools, "index", "-f", str(vcf_filt)])

    hg3_raw = sdir / f"{sid}.raw.hg3.txt"
    run_cmd([haplogrep3, "classify", "--in", str(vcf_filt), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_raw)])

    def parse_hg3(p: Path) -> dict:
        with p.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        return rows[0] if rows else {}

    raw_r = parse_hg3(hg3_raw)
    polys = [t for t in raw_r.get("Input_Sample", "").strip().split() if t]
    hsd_path = sdir / f"{sid}.numt.hsd"
    with hsd_path.open("w", encoding="utf-8") as f:
        f.write("SampleId\tRange\tHaplogroup\tPolymorphisms\n")
        f.write(f"{sid}\t{hsd_range}\t?\t" + "\t".join(polys) + "\n")
    hg3_numt = sdir / f"{sid}.numt.hg3.txt"
    run_cmd([haplogrep3, "classify", "--in", str(hsd_path), "--tree", "phylotree-rcrs@17.3", "--extend-report", "--out", str(hg3_numt)])
    nr = parse_hg3(hg3_numt)
    res = dict(
        sample_id=sid, mt_reads=n_reads, mt_mean_depth=round(mean_dp, 1), mt_cov_ge2_pct=round(cov2_pct, 2),
        mt_het_sites=mt_het,
        hg3_raw_haplogroup=raw_r.get("Haplogroup", "").strip(),
        hg3_raw_quality=round(float(raw_r.get("Quality", "0") or 0.0), 4),
        hg3_haplogroup=nr.get("Haplogroup", "").strip(),
        hg3_quality=round(float(nr.get("Quality", "0") or 0.0), 4),
        n_polys=len(polys), mt_polys=" ".join(polys),
        not_found_polys=nr.get("Not_Found_Polys", "").strip(),
        remaining_polys=nr.get("Remaining_Polys", "").strip(),
    )
    done_json.write_text(json.dumps(res, indent=2))
    log(f"[MT {sid}] reads={n_reads:,} depth={mean_dp:.1f}x cov>=2x={cov2_pct:.1f}% het={mt_het} -> {res['hg3_haplogroup']} (Q={res['hg3_quality']:.4f})")
    return res


def load_yfull_index(tree_json: Path, pos_txt: Path) -> tuple[dict[str, str | None], set[str], dict[int, tuple[str, str, str, str]], list[int]]:
    tree = json.loads(tree_json.read_text(encoding="utf-8"))
    parent: dict[str, str | None] = {}
    for par, chs in tree.items():
        if par not in parent:
            parent[par] = None
        for ch in chs:
            parent[ch] = par
    all_nodes = set(parent.keys())
    by_bp_raw: dict[int, set[tuple[str, str, str, str]]] = defaultdict(set)
    snp_names: dict[tuple[int, str], list[str]] = defaultdict(list)
    with pos_txt.open(encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            _, sname, branch, bp_s, change, anc, der = p[:7]
            if branch not in all_nodes:
                continue
            bp = int(bp_s)
            if not (2_649_521 <= bp <= 59_034_049):
                continue
            if {anc, der} <= VALID_BASES and anc != der and change == f"{anc}->{der}":
                by_bp_raw[bp].add((branch, anc, der, change))
                snp_names[(bp, branch)].append(sname)
    points: dict[int, tuple[str, str, str, str]] = {}
    for bp, s in by_bp_raw.items():
        if len(s) == 1:
            (branch, anc, der, _change), = s
            points[bp] = (branch, anc, der, "/".join(sorted(set(snp_names[(bp, branch)]))))
    offsets = sorted(bp - 1 for bp in points)
    return parent, all_nodes, points, offsets


def call_yfull_and_chry(
    sid: str, ybam: Path, y_dir: Path, bcftools: str, hs37_fa: Path,
    y_parent: dict, y_nodes: set, y_points: dict, y_offsets: list[int]
) -> dict:
    sdir = y_dir / sid
    sdir.mkdir(parents=True, exist_ok=True)
    sum_json = sdir / f"{sid}.yfull_summary.json"
    chr_npz = sdir / f"{sid}.chrY.npz"
    if sum_json.exists() and chr_npz.exists():
        return json.loads(sum_json.read_text())

    if not ybam.exists():
        res = dict(sample_id=sid, terminal_branch="NO_Y_BAM", clean_path=False,
                   path_der_snps=0, path_anc_snps=0, path_der_tv=0, yfull_snps_covered=0,
                   chry_derived_vcf_snps=0, path="")
        sum_json.write_text(json.dumps(res, indent=2))
        return res

    # Full-tree YFull template-deduplicated scan (MQ>=30, BQ>=30, 3bp trim)
    calls: dict[int, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    n_reads_pass = 0
    with pysam.AlignmentFile(str(ybam), "rb") as bam:
        y_contig = "Y" if "Y" in bam.references else "chrY"
        for rec in bam.fetch(y_contig, y_offsets[0], y_offsets[-1] + 1):
            if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.mapping_quality == 255:
                continue
            n_reads_pass += 1
            i = bisect_left(y_offsets, rec.reference_start)
            if i == len(y_offsets) or rec.reference_end is None or y_offsets[i] >= rec.reference_end:
                continue
            seq, qs = rec.query_sequence, rec.query_qualities
            if not seq or qs is None:
                continue
            rg = rec.get_tag("RG") if rec.has_tag("RG") else ""
            tkey = (rg, rec.query_name)
            nseq = len(seq)
            for q, pos in rec.get_aligned_pairs(matches_only=True):
                if (pos + 1) in y_points and 3 <= q < nseq - 3 and qs[q] >= 30 and seq[q] in "ACGT":
                    calls[pos + 1][tkey].add(seq[q])

    branch_stats: dict[str, dict] = defaultdict(lambda: {
        "n_snps_cov": 0, "n_der_snps": 0, "n_anc_snps": 0,
        "n_der_tv": 0, "der_reads": 0, "anc_reads": 0, "der_list": [], "anc_list": [],
    })
    snp_rows = []
    for bp, (branch, anc, der, sname) in sorted(y_points.items()):
        tmap = calls.get(bp)
        if not tmap:
            continue
        bases = Counter(next(iter(s)) for s in tmap.values() if len(s) == 1)
        d_c = bases[der]
        a_c = bases[anc]
        o_c = sum(bases.values()) - d_c - a_c
        if d_c + a_c + o_c == 0:
            continue
        is_tv = int("".join(sorted((anc, der))) not in ("AG", "CT"))
        st = branch_stats[branch]
        st["n_snps_cov"] += 1
        st["der_reads"] += d_c
        st["anc_reads"] += a_c
        state = "derived" if (d_c > 0 and a_c == 0) else ("ancestral" if (a_c > 0 and d_c == 0) else "mixed")
        if state == "derived":
            st["n_der_snps"] += 1
            st["n_der_tv"] += is_tv
            st["der_list"].append(f"{sname}({d_c})")
        elif state == "ancestral":
            st["n_anc_snps"] += 1
            st["anc_list"].append(f"{sname}({a_c})")
        if state in ("derived", "mixed"):
            snp_rows.append(dict(branch=branch, snp=sname, bp37=bp, anc=anc, der=der,
                                 is_tv=is_tv, der_t=d_c, anc_t=a_c, state=state))

    def path_from_root(node: str) -> list[str]:
        out, c, seen = [], node, set()
        while c is not None and c not in seen:
            seen.add(c); out.append(c); c = y_parent.get(c)
        return list(reversed(out))

    cand_nodes = []
    for node in y_nodes:
        st_n = branch_stats[node]
        if st_n["n_der_snps"] > 0:
            path = path_from_root(node)
            p_der = sum(branch_stats[x]["n_der_snps"] for x in path)
            p_anc = sum(branch_stats[x]["n_anc_snps"] for x in path)
            p_der_reads = sum(branch_stats[x]["der_reads"] for x in path)
            p_der_tv = sum(branch_stats[x]["n_der_tv"] for x in path)
            anc_nodes = sum(1 for x in path if branch_stats[x]["n_anc_snps"] > 0 and branch_stats[x]["n_der_snps"] == 0)
            der_nodes = sum(1 for x in path if branch_stats[x]["n_der_snps"] > 0)
            cand_nodes.append((
                anc_nodes == 0 and st_n["n_anc_snps"] == 0,
                p_der - 4 * p_anc,
                der_nodes,
                len(path),
                p_der_reads,
                node, path, p_der, p_anc, p_der_tv, p_der_reads,
            ))
    cand_nodes.sort(reverse=True)
    if cand_nodes:
        best = cand_nodes[0]
        clean_p, _, _, _, _, best_node, best_path, p_der, p_anc, p_der_tv, p_der_reads = best
        # Also record deepest branch with >= 2 derived SNPs or >= 1 transversion derived SNP
        conservative_node = best_node
        for nd in reversed(best_path):
            st_x = branch_stats[nd]
            if st_x["n_der_snps"] >= 2 or st_x["n_der_tv"] >= 1 or st_x["der_reads"] >= 2:
                conservative_node = nd
                break
        node_der_snps = ";".join(branch_stats[best_node]["der_list"][:8])
    else:
        clean_p, best_node, conservative_node, best_path = False, "UNDETERMINED", "UNDETERMINED", []
        p_der = p_anc = p_der_tv = p_der_reads = 0
        node_der_snps = ""

    if snp_rows:
        write_tsv(sdir / f"{sid}.yfull_derived_snps.tsv", snp_rows)

    # Haploid chrY VCF for pairwise male-male Y divergence
    vcf_p = sdir / f"{sid}.chrY.vcf.gz"
    p1 = subprocess.Popen(
        [bcftools, "mpileup", "-f", str(hs37_fa), "-r", "Y:2650000-28800000", "-q", "30", "-Q", "30", "-d", "200", "-a", "DP,AD", "-Ou", str(ybam)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p2 = subprocess.Popen([bcftools, "call", "--ploidy", "1", "-mv", "-Ou"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p3 = subprocess.Popen([bcftools, "view", "-v", "snps", "-i", "FMT/DP>=2 && QUAL>=20", "-Oz", "-o", str(vcf_p)], stdin=p2.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert p1.stdout and p2.stdout
    p1.stdout.close(); p2.stdout.close()
    p3.communicate(); p1.wait(); p2.wait()
    pos_l, ref_l, alt_l, dp_l = [], [], [], []
    if p3.returncode == 0 and vcf_p.exists():
        run_cmd([bcftools, "index", "-f", str(vcf_p)])
        v = VCF(str(vcf_p))
        for var in v:
            if len(var.REF) == 1 and len(var.ALT) == 1 and len(var.ALT[0]) == 1:
                pos_l.append(int(var.POS)); ref_l.append(var.REF.upper())
                alt_l.append(var.ALT[0].upper()); dp_l.append(int(var.format("DP")[0][0]))
        v.close()
    np.savez_compressed(str(chr_npz), pos=np.array(pos_l, dtype=np.int32),
                        ref=np.array(ref_l, dtype="U1"), alt=np.array(alt_l, dtype="U1"),
                        dp=np.array(dp_l, dtype=np.uint16))

    res = dict(
        sample_id=sid, terminal_branch=best_node, supported_branch=conservative_node,
        clean_path=bool(clean_p), path_der_snps=p_der, path_anc_snps=p_anc,
        path_der_tv=p_der_tv, path_der_reads=p_der_reads,
        yfull_snps_covered=len(calls), y_mq30_reads=n_reads_pass,
        chry_derived_vcf_snps=len(pos_l), terminal_snps=node_der_snps,
        path="->".join(best_path),
    )
    sum_json.write_text(json.dumps(res, indent=2))
    log(f"[Y {sid}] YFull={best_node} (supp={conservative_node}, der={p_der} tv={p_der_tv} anc={p_anc}, cov={len(calls):,}, vcf={len(pos_l):,})")
    return res


def impute_one_genome(
    sid: str, sex: str, chr_dir: Path, derived_dir: Path, work_dir: Path,
    glimpse_bin: Path, panel_dir: Path, haproh_ref: Path, keep_x: list, bcftools: str, workers: int,
    pil_1240_path: Path,
) -> dict:
    ckpt = derived_dir / "checkpoints" / f"{sid}.npz"
    qc_json = derived_dir / "checkpoints" / f"{sid}.imp_qc.json"
    if ckpt.exists() and qc_json.exists():
        log(f"[GLIMPSE2 {sid}] Reusing verified checkpoint {ckpt.name}")
        return json.loads(qc_json.read_text())

    ckpt.parent.mkdir(parents=True, exist_ok=True)
    avx = glimpse_bin / "GLIMPSE2_phase_avx512"
    g_phase = str(avx if avx.exists() else (glimpse_bin / "GLIMPSE2_phase_static"))
    g_ligate = str(glimpse_bin / "GLIMPSE2_ligate_static")
    chunks_dir = panel_dir / "glimpse2_chunks"
    ref_bin_dir = panel_dir / "glimpse2_ref"

    chrs = [str(c) for c in AUTOSOMES] + ["X"]
    ploidy_file = work_dir / f"{sid}_ploidy_chrX.txt"
    ploidy_file.write_text(f"{sid}\t{1 if sex == 'M' else 2}\n")

    chunk_root = work_dir / "glimpse2_tmp" / sid
    lig_dir = work_dir / "ligated_tmp" / sid
    chunk_root.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    jobs = []
    chr_bcfs: dict[str, list[Path]] = {}
    for ch in chrs:
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        if lig_bcf.exists() and lig_bcf.with_name(lig_bcf.name + ".csi").exists():
            continue
        bam_c = chr_dir / f"chr{ch}.bam"
        lines = [ln.strip().split("\t") for ln in (chunks_dir / f"chunks_chr{ch}.txt").read_text().splitlines() if ln.strip()]
        cdir = chunk_root / f"chr{ch}"
        cdir.mkdir(parents=True, exist_ok=True)
        bcfs = []
        for idx, parts in enumerate(lines):
            irg = parts[2].replace(":", "_").replace("-", "_")
            bin_ref = ref_bin_dir / f"chr{ch}" / f"1000G_chr{ch}_{irg}.bin"
            obcf = cdir / f"chunk_{idx:03d}.bcf"
            bcfs.append(obcf)
            if not (obcf.exists() and obcf.with_name(obcf.name + ".csi").exists()):
                jobs.append((ch, bam_c, bin_ref, obcf))
        chr_bcfs[ch] = bcfs

    t0 = time.time()
    if jobs:
        log(f"[GLIMPSE2 {sid}] Phasing {len(jobs)} chunks via {Path(g_phase).name} ({workers} workers x --threads 1)...")

        def run_one(job):
            ch, bam_c, bin_ref, obcf = job
            tmp = obcf.with_name(obcf.name + ".tmp.bcf")
            cmd = [
                g_phase, "--bam-file", str(bam_c), "--ind-name", sid,
                "--reference", str(bin_ref), "--output", str(tmp), "--threads", "1",
            ]
            if ch == "X":
                cmd.extend(["--samples-file", str(ploidy_file)])
            run_cmd(cmd)
            tmp.replace(obcf)
            run_cmd([bcftools, "index", "-f", str(obcf)])
            return ch

        done = 0
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for fut in as_completed([ex.submit(run_one, j) for j in jobs]):
                fut.result()
                done += 1
                if done % 300 == 0 or done == len(jobs):
                    log(f"  [GLIMPSE2 {sid}] {done}/{len(jobs)} chunks ({(time.time()-t0)/60:.1f} min)")

    for ch, bcfs in chr_bcfs.items():
        lig_bcf = lig_dir / f"chr{ch}.bcf"
        ltxt = chunk_root / f"ligate_chr{ch}.txt"
        ltxt.write_text("\n".join(str(p) for p in bcfs) + "\n")
        tmp = lig_bcf.with_name(lig_bcf.name + ".tmp.bcf")
        run_cmd([g_ligate, "--input", str(ltxt), "--output", str(tmp), "--threads", "4"])
        tmp.replace(lig_bcf)
        run_cmd([bcftools, "index", "-f", str(lig_bcf)])
        shutil.rmtree(chunk_root / f"chr{ch}", ignore_errors=True)
    shutil.rmtree(chunk_root, ignore_errors=True)

    pil = np.load(str(pil_1240_path))
    out_arrays = {}
    tot_snps = gp99_cnt = gp90_cnt = 0
    chr3_gp99 = 0.0
    raw_all_n = raw_all_ok = raw_tv_n = raw_tv_ok = 0

    for ch in AUTOSOMES:
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            ref_r = decode_allele_arr(rf["variants/REF"][:])
            alt_r = decode_allele_arr(rf["variants/ALT"][:])
        n = pos_r.size
        pos_idx = {int(pos_r[i]): (i, ref_r[i], alt_r[i]) for i in range(n)}
        gt_arr = np.full((n, 2), -1, dtype=np.int8)
        gp_arr = np.full((n, 3), np.nan, dtype=np.float32)
        vcf = VCF(str(lig_dir / f"chr{ch}.bcf"))
        for var in vcf:
            info = pos_idx.get(var.POS)
            if info is None or len(var.ALT) != 1:
                continue
            i, re, ae = info
            r_v, a_v = var.REF.upper(), var.ALT[0].upper()
            g = var.genotypes[0]
            gp = var.format("GP")[0].astype(np.float32)
            if r_v == re and a_v == ae:
                gt_arr[i] = [g[0], g[1]]
                gp_arr[i] = gp[:3]
            elif r_v == ae and a_v == re:
                gt_arr[i] = [1 - g[0] if g[0] >= 0 else -1, 1 - g[1] if g[1] >= 0 else -1]
                gp_arr[i] = gp[:3][::-1]
        vcf.close()
        valid = np.isfinite(gp_arr[:, 0])
        mx = np.where(valid, np.nanmax(np.where(valid[:, None], gp_arr, 0.0), axis=1), 0.0)
        tot_snps += int(valid.sum())
        gp99_cnt += int((mx >= 0.99).sum())
        gp90_cnt += int((mx >= 0.90).sum())
        if ch == 3:
            chr3_gp99 = float((mx >= 0.99).sum() / max(1, int(valid.sum())))

        # Raw-BAM vs GP99 homozygote concordance check (>=2x single-allele sites)
        rc = pil[f"rc_{ch}"].astype(np.int32)
        ac = pil[f"ac_{ch}"].astype(np.int32)
        is_tv = np.array([(r + a) not in ("AG", "GA", "CT", "TC") for r, a in zip(ref_r, alt_r)], dtype=bool)
        hom_raw = ((rc >= 2) & (ac == 0)) | ((ac >= 2) & (rc == 0))
        hom_gp = valid & ((gp_arr[:, 0] >= 0.99) | (gp_arr[:, 2] >= 0.99))
        both = hom_raw & hom_gp
        if np.any(both):
            raw_alt = ac[both] > 0
            imp_alt = gp_arr[both, 2] >= 0.99
            agree = raw_alt == imp_alt
            raw_all_n += int(both.sum())
            raw_all_ok += int(agree.sum())
            tv_b = is_tv[both]
            raw_tv_n += int(tv_b.sum())
            raw_tv_ok += int((agree & tv_b).sum())

        out_arrays[f"gt_{ch}"] = gt_arr
        out_arrays[f"gp_{ch}"] = gp_arr

    nx = len(keep_x)
    x_idx = {p: (i, r, a) for i, (p, r, a, _) in enumerate(keep_x)}
    gt_x = np.full((nx, 2), -1, dtype=np.int8)
    gp_x = np.full((nx, 3), np.nan, dtype=np.float32)
    vcf = VCF(str(lig_dir / "chrX.bcf"))
    for var in vcf:
        info = x_idx.get(var.POS)
        if info is None or len(var.ALT) != 1:
            continue
        i, re, ae = info
        if var.REF != re or var.ALT[0] != ae:
            continue
        g = var.genotypes[0]
        a0 = max(0, g[0])
        a1 = a0 if (len(g) < 3 or g[1] < 0) else max(0, g[1])
        gt_x[i] = [a0, a1]
        gp_raw = var.format("GP")[0].astype(np.float32)
        if gp_raw.size < 3 or np.isnan(gp_raw[2]) or gp_raw[2] < 0:
            p0, p1 = float(np.clip(gp_raw[0], 0, 1)), float(np.clip(gp_raw[1], 0, 1))
            s = p0 + p1
            gp_x[i] = [p0 / s, 0.0, p1 / s] if s > 0 else [0.5, 0.0, 0.5]
        else:
            gp_x[i] = np.clip(gp_raw[:3], 0, 1)
    vcf.close()
    out_arrays["gt_X"] = gt_x
    out_arrays["gp_X"] = gp_x

    tmp_npz = ckpt.with_name(ckpt.name + ".tmp.npz")
    np.savez_compressed(str(tmp_npz), **out_arrays)
    tmp_npz.replace(ckpt)
    shutil.rmtree(lig_dir, ignore_errors=True)
    ploidy_file.unlink(missing_ok=True)

    conc_all = round(raw_all_ok / max(1, raw_all_n), 5)
    conc_tv = round(raw_tv_ok / max(1, raw_tv_n), 5)
    imp_qc = dict(
        sample_id=sid, sex=sex, glimpse_binary=Path(g_phase).name,
        n_1240k_snps=tot_snps, chr3_gp99_frac=round(chr3_gp99, 4),
        aut_gp99_frac=round(gp99_cnt / max(1, tot_snps), 4),
        aut_gp90_frac=round(gp90_cnt / max(1, tot_snps), 4),
        passes_ancibd_70pct=bool(chr3_gp99 >= 0.70 and (gp99_cnt / max(1, tot_snps)) >= 0.70),
        raw_2x_gp99_all_n=raw_all_n, raw_2x_gp99_all_conc=conc_all,
        raw_2x_gp99_tv_n=raw_tv_n, raw_2x_gp99_tv_conc=conc_tv,
        glimpse2_min=round((time.time() - t0) / 60.0, 2),
    )
    qc_json.write_text(json.dumps(imp_qc, indent=2))
    log(f"[GLIMPSE2 {sid}] Done in {imp_qc['glimpse2_min']:.1f} min | aut_GP99={imp_qc['aut_gp99_frac']:.4f} chr3_GP99={imp_qc['chr3_gp99_frac']:.4f} raw_TV_conc={conc_tv:.5f} ({raw_tv_n:,})")
    return imp_qc


def build_joint_h5(sample_ids: list[str], derived_dir: Path, haproh_ref: Path, panel_dir: Path, keep_x: list) -> Path:
    h5_dir = derived_dir / "ancibd_h5"
    h5_dir.mkdir(parents=True, exist_ok=True)
    ckpts = {s: np.load(str(derived_dir / "checkpoints" / f"{s}.npz")) for s in sample_ids}

    for ch in AUTOSOMES:
        out_h5 = h5_dir / f"ch{ch}.h5"
        with h5py.File(str(haproh_ref / f"chr{ch}.hdf5"), "r") as rf:
            pos_r = rf["variants/POS"][:]
            map_r = rf["variants/MAP"][:]
            ref_r = decode_allele_arr(rf["variants/REF"][:])
            alt_r = decode_allele_arr(rf["variants/ALT"][:])
            af_r = rf["calldata/GT"][:].mean(axis=(1, 2)).astype(np.float32)
        gt_stack = np.stack([ckpts[s][f"gt_{ch}"] for s in sample_ids], axis=1)
        gp_stack = np.stack([ckpts[s][f"gp_{ch}"] for s in sample_ids], axis=1)
        keep = np.all(np.isfinite(gp_stack[:, :, 0]), axis=1) & (af_r > 0.0) & (af_r < 1.0)
        tmp = out_h5.with_name(out_h5.name + ".tmp.h5")
        with h5py.File(str(tmp), "w") as hf:
            hf.create_dataset("samples", data=np.array(sample_ids, dtype="S64"))
            hf.create_dataset("variants/POS", data=pos_r[keep], compression="gzip")
            hf.create_dataset("variants/MAP", data=map_r[keep].astype(np.float64), compression="gzip")
            hf.create_dataset("variants/AF_ALL", data=af_r[keep], compression="gzip")
            hf.create_dataset("variants/REF", data=ref_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("variants/ALT", data=alt_r[keep].astype("S4"), compression="gzip")
            hf.create_dataset("calldata/GT", data=gt_stack[keep], compression="gzip")
            hf.create_dataset("calldata/GP", data=gp_stack[keep], compression="gzip")
        tmp.replace(out_h5)

    gm_pos, gm_cm = [], []
    with gzip.open(str(panel_dir / "gmaps" / "chrX.b37.gmap.gz"), "rt") as f:
        f.readline()
        for ln in f:
            p = ln.strip().split()
            if len(p) >= 3:
                gm_pos.append(int(p[0])); gm_cm.append(float(p[2]))
    pos_x = np.array([x[0] for x in keep_x], dtype=np.int32)
    ref_x = np.array([x[1] for x in keep_x], dtype="S4")
    alt_x = np.array([x[2] for x in keep_x], dtype="S4")
    af_x = np.array([x[3] for x in keep_x], dtype=np.float32)
    map_x = np.interp(pos_x.astype(np.float64), np.array(gm_pos, dtype=np.float64), np.array(gm_cm, dtype=np.float64) / 100.0)
    gt_x = np.stack([ckpts[s]["gt_X"] for s in sample_ids], axis=1)
    gp_x = np.stack([ckpts[s]["gp_X"] for s in sample_ids], axis=1)
    keep = np.all(np.isfinite(gp_x[:, :, 0]), axis=1)
    tmp = h5_dir / "chX.tmp.h5"
    with h5py.File(str(tmp), "w") as hf:
        hf.create_dataset("samples", data=np.array(sample_ids, dtype="S64"))
        hf.create_dataset("variants/POS", data=pos_x[keep], compression="gzip")
        hf.create_dataset("variants/MAP", data=map_x[keep], compression="gzip")
        hf.create_dataset("variants/AF_ALL", data=af_x[keep], compression="gzip")
        hf.create_dataset("variants/REF", data=ref_x[keep].astype("S4"), compression="gzip")
        hf.create_dataset("variants/ALT", data=alt_x[keep].astype("S4"), compression="gzip")
        hf.create_dataset("calldata/GT", data=gt_x[keep], compression="gzip")
        hf.create_dataset("calldata/GP", data=gp_x[keep], compression="gzip")
    tmp.replace(h5_dir / "chX.h5")
    log(f"[HDF5] Built joint ancIBD HDF5s ({len(sample_ids)} samples, chr1-22 + chrX) at {h5_dir}")
    return h5_dir


def pack_2m_bundle(
    rows: list[dict], qc_map: dict, mt_map: dict, y_map: dict,
    derived_dir: Path, markers_snp: Path, total_2m: int, snp_sha: str, by_chr_2m: dict
) -> Path:
    bdir = derived_dir / "bundle_se_27"
    bdir.mkdir(parents=True, exist_ok=True)
    n_ind = len(rows)
    out_bytes = (total_2m + 3) // 4
    packed_mat = np.full((n_ind, out_bytes), 0xFF, dtype=np.uint8)
    gids = []
    panel_rows = []
    all_a1 = np.zeros((n_ind, total_2m), dtype=np.uint16)
    all_a2 = np.zeros((n_ind, total_2m), dtype=np.uint16)

    for s_idx, rec in enumerate(rows):
        sid = rec["individual_id"]
        gid = rec["genetic_id"]
        gids.append(gid)
        p2m = np.load(str(derived_dir / "pileups_2m" / f"{sid}.2m.npz"))
        rng = np.random.default_rng(20270101 + s_idx)
        dos = np.full(total_2m, 3, dtype=np.uint8)
        for ch in AUTOSOMES:
            idxs = by_chr_2m[ch][0]
            c1 = p2m[f"a1_{ch}"]
            c2 = p2m[f"a2_{ch}"]
            all_a1[s_idx, idxs] = c1
            all_a2[s_idx, idxs] = c2
            tot = c1.astype(np.int32) + c2.astype(np.int32)
            cov = tot > 0
            if np.any(cov):
                u = rng.random(int(cov.sum()))
                p_a1 = c1[cov] / tot[cov]
                # AADR / pack_panel dosage: 2 = hom A1, 0 = hom A2, 3 = missing
                dos[idxs[cov]] = np.where(u < p_a1, 2, 0).astype(np.uint8)

        n_called = int((dos != 3).sum())
        # MSB-first 2-bit packing identical to pack_panel.write_chunk_into_packed
        for rem in range(4):
            pos = np.arange(rem, total_2m, 4, dtype=np.int64)
            sh = np.uint8((3 - rem) * 2)
            clear_mask = np.uint8(~(3 << sh) & 0xFF)
            b = pos >> 2
            packed_mat[s_idx, b] &= clear_mask
            packed_mat[s_idx, b] |= (dos[pos] << sh)

        q = qc_map[sid]
        mt = mt_map[sid]
        yr = y_map.get(sid, {})
        dt_bp = int(rec["mean_date_BP"])
        mean_ce = 1950 - dt_bp
        subgrp = rec["followup_role"] if rec.get("followup_role") else ("I223xx_2026BP" if dt_bp == 2026 else ("I158xx_2075BP" if sid.startswith("I15") else "I224xx_2075BP"))
        assay = "TW" if gid.endswith(".TW") else "AG"
        panel_rows.append(dict(
            genetic_id=gid, master_id=sid, role="PRIMARY", owning_panel="se_2075bp",
            country="Embargoed_SE", site=f"SE_{dt_bp}BP_{subgrp}", tv_only_guard=0,
            source_bundle="se_2075bp_27", source_dataset="ENA_PRJEB106907",
            sex=q["verified_sex"], group=subgrp, mean_ce=mean_ce, mean_date_BP=dt_bp,
            assay=assay, udg_trim_bp=q["trim_bp"], snps_2m_called=n_called,
            y=yr.get("terminal_branch", ""), y_supported=yr.get("supported_branch", ""),
            mt=mt.get("hg3_haplogroup", ""), chrX_contam_pct=q["male_chrX_contam_est_pct"],
            accessions=f"ENA:{rec['project']}:{rec['run_accession']}", publication="Akbari_PRJEB106907_embargoed",
        ))

    np.savez_compressed(
        str(bdir / "panel.npz"),
        genetic_id=np.array(gids, dtype=f"<U{max(len(g) for g in gids)}"),
        packed_mat=packed_mat,
        snp_sha256=np.array(snp_sha),
    )
    np.savez_compressed(
        str(bdir / "raw_2m_counts.npz"),
        genetic_id=np.array(gids, dtype=f"<U{max(len(g) for g in gids)}"),
        individual_id=np.array([r["individual_id"] for r in rows]),
        a1_counts=all_a1,
        a2_counts=all_a2,
    )
    if not (bdir / "markers.snp").exists():
        shutil.copy2(markers_snp, bdir / "markers.snp")
    write_tsv(bdir / "panel.tsv", panel_rows)
    log(f"[BUNDLE] Packed 27-sample 2M bundle ({total_2m:,} SNPs, snp_sha256={snp_sha[:12]}...) at {bdir}")
    return bdir


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--derived-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--markers-snp", type=Path, required=True)
    ap.add_argument("--hs37-fa", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--haproh-ref", type=Path, required=True)
    ap.add_argument("--glimpse-bin", type=Path, required=True)
    ap.add_argument("--yfull-tree", type=Path, required=True)
    ap.add_argument("--yfull-pos", type=Path, required=True)
    ap.add_argument("--aria2c", type=str, required=True)
    ap.add_argument("--samtools", type=str, required=True)
    ap.add_argument("--bcftools", type=str, required=True)
    ap.add_argument("--haplogrep3", type=str, required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--skip-impute", action="store_true")
    ap.add_argument("--only-samples", type=str, default="")
    args = ap.parse_args()

    with args.manifest.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if args.only_samples:
        keep_set = set(args.only_samples.split(","))
        rows = [r for r in rows if r["individual_id"] in keep_set]
    log(f"Loaded {len(rows)} target individuals from {args.manifest.name}")

    for d in (args.derived_dir / "bams", args.derived_dir / "prov", args.derived_dir / "qc",
              args.derived_dir / "pileups_2m", args.derived_dir / "pileups_1240k",
              args.derived_dir / "mt", args.derived_dir / "chrY", args.derived_dir / "checkpoints",
              args.work_dir, args.out_dir):
        d.mkdir(parents=True, exist_ok=True)

    log("Loading 2M markers.snp, chrX grids, and YFull v10 index...")
    by_chr_2m, total_2m, snp_sha = load_2m_markers_by_chr(args.markers_snp)
    keep_x = get_chrx_grid(args.panel_dir)
    x_contam_snps = load_chrx_contam_snps(args.panel_dir)
    y_parent, y_nodes, y_points, y_offsets = load_yfull_index(args.yfull_tree, args.yfull_pos)
    log(f"Loaded {total_2m:,} 2M SNPs, {len(keep_x):,} chrX grid SNPs, {len(y_points):,} YFull v10 SNPs.")

    # Background sequential downloader (1 BAM at a time via aria2c -x 4 -s 4)
    ready_events = {r["individual_id"]: threading.Event() for r in rows}
    dl_errors: list[Exception] = []
    prov_records: dict[str, dict] = {}

    def download_worker() -> None:
        try:
            for rec in rows:
                sid = rec["individual_id"]
                gid = rec["genetic_id"]
                bam_path = args.derived_dir / "bams" / f"{gid}.bam"
                bai_path = bam_path.with_name(bam_path.name + ".bai")
                prov_json = args.derived_dir / "prov" / f"{sid}.prov.json"
                if prov_json.exists() and bam_path.exists() and bam_path.stat().st_size == int(rec["bam_bytes"]):
                    if not bai_path.exists():
                        run_cmd([args.samtools, "index", "-@", "4", str(bam_path)])
                    prov_records[sid] = json.loads(prov_json.read_text())
                    ready_events[sid].set()
                    continue
                md5, sha, nbytes, dt_dl, proto = aria2c_verified_ena(
                    rec["bam_url"], bam_path, int(rec["bam_bytes"]), rec["bam_md5"], args.aria2c, sid
                )
                run_cmd([args.samtools, "index", "-@", "4", str(bam_path)])
                prov = dict(
                    individual_id=sid, genetic_id=gid, project=rec["project"],
                    run_accession=rec["run_accession"], sample_accession=rec["sample_accession"],
                    bam_url=rec["bam_url"], source=proto, bam_bytes=nbytes,
                    bam_md5=md5, bam_sha256=sha, download_sec=round(dt_dl, 1),
                )
                prov_json.write_text(json.dumps(prov, indent=2))
                prov_records[sid] = prov
                ready_events[sid].set()
        except Exception as exc:
            dl_errors.append(exc)
            for ev in ready_events.values():
                ev.set()

    dl_thread = threading.Thread(target=download_worker, daemon=True)
    dl_thread.start()

    qc_map: dict[str, dict] = {}
    mt_map: dict[str, dict] = {}
    y_map: dict[str, dict] = {}
    imp_map: dict[str, dict] = {}

    for idx_s, rec in enumerate(rows, 1):
        sid = rec["individual_id"]
        gid = rec["genetic_id"]
        log(f"=== [{idx_s}/{len(rows)}] Waiting for verified BAM {gid} ===")
        ready_events[sid].wait()
        if dl_errors:
            raise dl_errors[0]

        bam_path = args.derived_dir / "bams" / f"{gid}.bam"
        qc_json = args.derived_dir / "qc" / f"{sid}.bam_qc.json"
        pil_2m_path = args.derived_dir / "pileups_2m" / f"{sid}.2m.npz"
        pil_1240_path = args.derived_dir / "pileups_1240k" / f"{sid}.pileup.npz"
        mt_json = args.derived_dir / "mt" / sid / f"{sid}.mt.json"
        y_json = args.derived_dir / "chrY" / sid / f"{sid}.yfull_summary.json"
        ckpt_path = args.derived_dir / "checkpoints" / f"{sid}.npz"
        imp_qc_json = args.derived_dir / "checkpoints" / f"{sid}.imp_qc.json"

        need_per_chr = (
            not qc_json.exists() or not pil_2m_path.exists() or not pil_1240_path.exists()
            or not mt_json.exists()
            or (rec["genetic_sex"] == "M" and not y_json.exists())
            or ((not args.skip_impute) and (not ckpt_path.exists() or not imp_qc_json.exists()))
        )

        chr_dir = args.work_dir / "per_chr_tmp" / sid
        if need_per_chr:
            chr_dir.mkdir(parents=True, exist_ok=True)
            with pysam.AlignmentFile(str(bam_path), "rb") as af:
                refs = dict(zip(af.references, af.lengths))
            has_chr = ("chr1" in refs) and ("1" not in refs)
            c1 = "chr1" if has_chr else "1"
            if refs.get(c1) != 249_250_621:
                raise RuntimeError(f"Unexpected GRCh37 build in {bam_path.name}: {c1}={refs.get(c1)}")
            mt_name = next((c for c in ("MT", "chrM", "chrMT", "rCRS", "NC_012920.1") if c in refs), None)

            if qc_json.exists():
                qc_prev = json.loads(qc_json.read_text())
                trim_bp = int(qc_prev["trim_bp"])
                dmg = {k: qc_prev[k] for k in ("mean_read_len", "ct_5p_pos1_pct", "ct_5p_pos2_pct", "ga_3p_pos1_pct", "ga_3p_pos2_pct", "trim_bp", "n_damage_reads")}
            else:
                dmg = measure_damage_from_bam(bam_path, has_chr, args.hs37_fa)
                trim_bp = int(dmg["trim_bp"])
                log(f"[DMG {sid}] C>T1={dmg['ct_5p_pos1_pct']:.1f}% C>T2={dmg['ct_5p_pos2_pct']:.1f}% G>A1={dmg['ga_3p_pos1_pct']:.1f}% rlen={dmg['mean_read_len']:.1f} -> trim={trim_bp}bp")

            jobs = []
            for c in [str(x) for x in AUTOSOMES] + ["X", "Y"]:
                cname = f"chr{c}" if has_chr else c
                if cname in refs:
                    jobs.append((str(bam_path), args.samtools, cname, c, str(chr_dir / f"chr{c}.bam"), trim_bp, False))
            if mt_name is not None:
                jobs.append((str(bam_path), args.samtools, mt_name, "MT", str(chr_dir / "MT.bam"), 0, True))
            with ProcessPoolExecutor(max_workers=min(args.workers, 12)) as ex:
                for _ in ex.map(_split_mask_one_contig, jobs):
                    pass

        # Step A: QC + sex + male chrX contamination
        if qc_json.exists():
            bam_qc = json.loads(qc_json.read_text())
        else:
            def region_cov(bam_p: Path, contig: str, s: int, e: int) -> float:
                if not bam_p.exists():
                    return 0.0
                bp_tot = 0
                with pysam.AlignmentFile(str(bam_p), "rb") as af:
                    for a in af.fetch(contig, s, e):
                        bp_tot += a.query_alignment_length
                return bp_tot / float(e - s)

            cov22 = region_cov(chr_dir / "chr22.bam", "22", 16_000_000, 51_000_000)
            covx = region_cov(chr_dir / "chrX.bam", "X", 5_000_000, 150_000_000)
            covy = region_cov(chr_dir / "chrY.bam", "Y", 2_650_000, 28_800_000)
            x_rat = covx / max(1e-6, cov22)
            y_rat = covy / max(1e-6, cov22)
            y_to_x = covy / max(1e-6, covx)
            # Capture-invariant sex ratio (1240k/Twist has lower chrX SNP density than chr22)
            vsex = "F" if y_to_x < 0.08 else ("M" if y_to_x > 0.20 else "U")

            x_2x, x_contam_pct = 0, "NA"
            if vsex == "M" and (chr_dir / "chrX.bam").exists():
                het_obs = het_exp = 0.0
                with pysam.AlignmentFile(str(chr_dir / "chrX.bam"), "rb") as af:
                    for col in af.pileup("X", 5_000_000, 150_000_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                        info = x_contam_snps.get(col.reference_pos)
                        if info is None:
                            continue
                        rb, ab, afv = info
                        rc = ac_c = 0
                        for pr in col.pileups:
                            if pr.is_del or pr.is_refskip:
                                continue
                            b = pr.alignment.query_sequence[pr.query_position].upper()
                            if b == rb:
                                rc += 1
                            elif b == ab:
                                ac_c += 1
                        tot = rc + ac_c
                        if tot >= 2:
                            x_2x += 1
                            het_obs += (2.0 * rc * ac_c) / (tot * (tot - 1))
                            het_exp += 2.0 * afv * (1.0 - afv)
                if het_exp > 5.0:
                    x_contam_pct = round(100.0 * 0.5 * (het_obs / het_exp), 2)

            bam_qc = dict(
                individual_id=sid, genetic_id=gid, mean_date_BP=int(rec["mean_date_BP"]),
                reported_sex=rec["genetic_sex"], verified_sex=vsex,
                reported_cov_115m=float(rec["mean_coverage_1.15M_autosomal_targets"]),
                assay="TW" if gid.endswith(".TW") else "AG",
                cov_chr22=round(cov22, 4), cov_chrX=round(covx, 4), cov_chrY=round(covy, 4),
                x_to_aut=round(x_rat, 3), y_to_aut=round(y_rat, 3),
                mean_read_len=dmg["mean_read_len"],
                ct_5p_pos1_pct=dmg["ct_5p_pos1_pct"], ct_5p_pos2_pct=dmg["ct_5p_pos2_pct"],
                ga_3p_pos1_pct=dmg["ga_3p_pos1_pct"], ga_3p_pos2_pct=dmg["ga_3p_pos2_pct"],
                trim_bp=dmg["trim_bp"], n_damage_reads=dmg["n_damage_reads"],
                male_chrX_tv_sites_2x=x_2x, male_chrX_contam_est_pct=x_contam_pct,
            )
            qc_json.write_text(json.dumps(bam_qc, indent=2))
            log(f"[QC {sid}] sex={vsex} (rep={rec['genetic_sex']}) x/aut={x_rat:.3f} y/aut={y_rat:.3f} chrX_contam={x_contam_pct}% ({x_2x:,} tv>=2x)")
        qc_map[sid] = bam_qc

        # Step B: Dual-grid pileups (2M + 1240K + chrX)
        if not (pil_2m_path.exists() and pil_1240_path.exists()):
            pjobs = [
                (ch, str(chr_dir / f"chr{ch}.bam"), str(args.haproh_ref / f"chr{ch}.hdf5"),
                 by_chr_2m[ch][1], by_chr_2m[ch][2], by_chr_2m[ch][3])
                for ch in AUTOSOMES
            ]
            kw_1240, kw_2m = {}, {}
            with ProcessPoolExecutor(max_workers=min(args.workers, 12)) as ex:
                for ch, rc12, ac12, c1_2, c2_2 in ex.map(_pileup_dual_one_chr, pjobs):
                    kw_1240[f"rc_{ch}"] = rc12
                    kw_1240[f"ac_{ch}"] = ac12
                    kw_2m[f"a1_{ch}"] = c1_2
                    kw_2m[f"a2_{ch}"] = c2_2

            # chrX raw pileup
            nx = len(keep_x)
            x_map = {p - 1: (i, r, a) for i, (p, r, a, _) in enumerate(keep_x)}
            rc_x = np.zeros(nx, dtype=np.uint16)
            ac_x = np.zeros(nx, dtype=np.uint16)
            xbam = chr_dir / "chrX.bam"
            if xbam.exists():
                with pysam.AlignmentFile(str(xbam), "rb") as af:
                    for col in af.pileup("X", 2_700_000, 154_930_000, truncate=True, min_mapping_quality=30, min_base_quality=30, stepper="samtools"):
                        info = x_map.get(col.reference_pos)
                        if info is None:
                            continue
                        ix, rb, ab = info
                        r_c = a_c = 0
                        for pr in col.pileups:
                            if pr.is_del or pr.is_refskip:
                                continue
                            b = pr.alignment.query_sequence[pr.query_position].upper()
                            if b == rb:
                                r_c += 1
                            elif b == ab:
                                a_c += 1
                        rc_x[ix] = min(65535, r_c)
                        ac_x[ix] = min(65535, a_c)
            kw_1240["rc_X"] = rc_x
            kw_1240["ac_X"] = ac_x

            t1 = pil_1240_path.with_name(pil_1240_path.name + ".tmp.npz")
            np.savez_compressed(str(t1), **kw_1240)
            t1.replace(pil_1240_path)

            t2 = pil_2m_path.with_name(pil_2m_path.name + ".tmp.npz")
            np.savez_compressed(str(t2), **kw_2m)
            t2.replace(pil_2m_path)
            n_2m_cov = sum(int(((kw_2m[f"a1_{c}"] + kw_2m[f"a2_{c}"]) > 0).sum()) for c in AUTOSOMES)
            n_12_cov = sum(int(((kw_1240[f"rc_{c}"] + kw_1240[f"ac_{c}"]) > 0).sum()) for c in AUTOSOMES)
            log(f"[PILEUP {sid}] Covered {n_2m_cov:,} 2M SNPs and {n_12_cov:,} 1240K SNPs")

        # Step C: Uniparentals (mtDNA + chrY)
        mt_map[sid] = call_mt_haplogrep3(sid, chr_dir / "MT.bam", args.derived_dir / "mt", args.bcftools, args.haplogrep3, args.hs37_fa)
        if bam_qc["verified_sex"] == "M":
            y_map[sid] = call_yfull_and_chry(
                sid, chr_dir / "chrY.bam", args.derived_dir / "chrY", args.bcftools, args.hs37_fa,
                y_parent, y_nodes, y_points, y_offsets,
            )

        # Step D: GLIMPSE2_phase_avx512 diploid imputation
        if not args.skip_impute:
            imp_map[sid] = impute_one_genome(
                sid, bam_qc["verified_sex"], chr_dir, args.derived_dir, args.work_dir,
                args.glimpse_bin, args.panel_dir, args.haproh_ref, keep_x, args.bcftools, args.workers,
                pil_1240_path,
            )

        # Clean temporary per-chr masked BAMs immediately
        if chr_dir.exists():
            shutil.rmtree(chr_dir, ignore_errors=True)

    dl_thread.join()
    if dl_errors:
        raise dl_errors[0]

    # Step E: Pack 2M bundle, joint ancIBD HDF5s, and write Stage 1 summary TSVs
    pack_2m_bundle(rows, qc_map, mt_map, y_map, args.derived_dir, args.markers_snp, total_2m, snp_sha, by_chr_2m)
    if not args.skip_impute:
        build_joint_h5([r["individual_id"] for r in rows], args.derived_dir, args.haproh_ref, args.panel_dir, keep_x)

    write_tsv(args.out_dir / "stage1_download_provenance.tsv", [prov_records[r["individual_id"]] for r in rows])
    write_tsv(args.out_dir / "stage1_bam_qc.tsv", [qc_map[r["individual_id"]] for r in rows])
    write_tsv(args.out_dir / "stage1_mt_haplogrep3.tsv", [mt_map[r["individual_id"]] for r in rows])
    if y_map:
        write_tsv(args.out_dir / "stage1_yfull_calls.tsv", [y_map[r["individual_id"]] for r in rows if r["individual_id"] in y_map])
    if imp_map:
        write_tsv(args.out_dir / "stage1_imputation_qc.tsv", [imp_map[r["individual_id"]] for r in rows if r["individual_id"] in imp_map])
    log("STAGE 1 COMPLETE.")


if __name__ == "__main__":
    main()
