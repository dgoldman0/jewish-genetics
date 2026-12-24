#!/usr/bin/env python3
"""Stage 2 (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python with mslibs):
Strictly public dual-panel GEVA (pkalbers/geva edeafb75, shared C++17 seed propagation),
msprime 1.3.4 known-age calibration controls, Sanger HGDP 30x WGS core-mutation divergence,
and closed-form Gamma-Method (Gandolfo et al. 2014) recombination-tail dating across the
top 8 raw-BAM-supported, non-pericentromeric post-0 CE Levantine x medieval Jewish
multi-carrier haplotype clusters discovered in Stage 1.

Carrier identification uses strict switch-proof diploid opposing-homozygote matching
(dip_oh <= 1 across all fixed ancient Levantine + medieval Jewish consensus core sites)
combined with global AFR/EAS out-of-Africa allele filtering (AC_AFR = AC_EAS = 0) and
250 kb-tiled zero-WGS-OH mutation divergence auditing on Sanger HGDP 30x WGS.
"""
from __future__ import annotations

import bisect
from collections import Counter, defaultdict
import concurrent.futures
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import time
import zlib

import h5py
import msprime
import numpy as np
import pysam
from scipy.optimize import minimize_scalar
from scipy.stats import gamma as scipy_gamma

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
WORK = STUDY / "work"
OUT = STUDY / "outputs"

PUB = HOME / "jewish-genetics/shared_public"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
S52_H5_DIR = HOME / "adna-cross-site-kinship/52_levant_palestinian_mesoscale/work_stage2/ancibd_h5"

KG_REF_DIR = PUB / "refs/1000g_phase3_b37"
KG_GMAP_DIR = KG_REF_DIR / "gmaps"
KG_PANEL_FILE = HOME / "jewish-genetics/jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
KG_S3_URL = "https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"

HGDP_URL = "https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/statphase/hgdp_wgs.20190516.statphase.autosomes.vcf.gz"
HGDP_META = PUB / "refs/hgdp_metadata.txt"
CHAIN_FILE = PUB / "refs/hg19ToHg38.over.chain.gz"
BCFTOOLS = HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools"

GEVA_BASE = HOME / "jewish-genetics/jewish_founder_populations/07_dating_shared_copies/work/geva_seeded"
GEVA_BIN = GEVA_BASE / "geva_v1beta"
GEVA_PROBS = [str(GEVA_BASE / "hmm/hmm_initial_probs.txt"), str(GEVA_BASE / "hmm/hmm_emission_probs.txt")]

MU = 1.25e-8
YR_PER_GEN = 28.0
GEVA_SEED = 1907

HGDP_TARGET_POPS = {
    "Palestinian", "Druze", "Bedouin", "Mozabite",
    "Sardinian", "BergamoItalian", "Tuscan", "French",
}

TARGET_CLUSTER_IDS = [
    "CL09_R3473_129Mb",
    "CL17_R3473_60Mb",
    "CL02_R12229_192Mb",
    "CL05_I20703_164Mb",
    "CL04_R3359_31Mb",
    "CL13_R3473_112Mb",
    "CL02_I11095_236Mb",
    "CL06_R3359_100Mb",
]

ANCIENT_MEAN_CE = {
    "R3473.SG": 671,
    "R12229.SG": 485,
    "I20703.AG": 687,
    "R3359.SG": 741,
    "I11095.AG": 1550,
}

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def read_tsv(p: Path) -> list[dict[str, str]]:
    if not p.exists():
        return []
    with p.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        assert fields is not None
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
        return
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


class ExactLiftover:
    """Self-contained bidirectional UCSC .chain.gz liftover (GRCh37 <-> GRCh38) with exact score/strand resolution."""

    def __init__(self, chain_path: Path):
        self.fwd: dict[str, list[tuple[int, int, str, int, bool, int]]] = defaultdict(list)
        self.rev: dict[str, list[tuple[int, int, str, int, bool, int]]] = defaultdict(list)
        with gzip.open(chain_path, "rt") as f:
            in_chain = False
            score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = "+"
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if s.startswith("chain "):
                    p = s.split()
                    score = int(p[1])
                    t_name = p[2].replace("chr", "")
                    t_pos = int(p[5])
                    q_name = p[7].replace("chr", "")
                    q_size = int(p[8])
                    q_strand = p[9]
                    q_pos = int(p[10])
                    in_chain = (t_name.isdigit() and q_name.isdigit())
                    continue
                if not in_chain:
                    continue
                p = s.split()
                size = int(p[0])
                if size > 0:
                    same = (q_strand == "+")
                    q0 = q_pos if same else (q_size - (q_pos + size))
                    self.fwd[t_name].append((t_pos, t_pos + size, q_name, q0, same, score))
                    self.rev[q_name].append((q0, q0 + size, t_name, t_pos, same, score))
                if len(p) == 3:
                    t_pos += size + int(p[1])
                    q_pos += size + int(p[2])
                else:
                    in_chain = False
        self.fwd_starts: dict[str, list[int]] = {}
        self.rev_starts: dict[str, list[int]] = {}
        for d, sdict in ((self.fwd, self.fwd_starts), (self.rev, self.rev_starts)):
            for ch in list(d.keys()):
                d[ch].sort(key=lambda x: (x[0], -x[5]))
                sdict[ch] = [b[0] for b in d[ch]]
        self.fwd_me = self._build_me(self.fwd)
        self.rev_me = self._build_me(self.rev)

    @staticmethod
    def _build_me(d):
        out = {}
        for ch, blks in d.items():
            arr, mx = [], -1
            for b in blks:
                if b[1] > mx:
                    mx = b[1]
                arr.append(mx)
            out[ch] = arr
        return out

    @staticmethod
    def _lift(d, sdict, medict, ch: str, pos1: int):
        blks = d.get(ch)
        if not blks:
            return None
        p0 = pos1 - 1
        idx = bisect.bisect_right(sdict[ch], p0) - 1
        me = medict[ch]
        best = None
        i = idx
        while i >= 0 and me[i] > p0:
            s0, s1, dch, d0, same, sc = blks[i]
            if s0 <= p0 < s1:
                if best is None or sc > best[0]:
                    off = p0 - s0
                    dp0 = (d0 + off) if same else (d0 + (s1 - s0 - 1 - off))
                    best = (sc, dch, dp0 + 1, same)
            i -= 1
        return None if best is None else (best[1], best[2], best[3])

    def lift_37_to_38(self, chrom: str, pos1: int):
        r = self._lift(self.fwd, self.fwd_starts, self.fwd_me, chrom, pos1)
        if not r or r[0] != chrom:
            return None
        back = self._lift(self.rev, self.rev_starts, self.rev_me, r[0], r[1])
        if back != (chrom, pos1, r[2]):
            return None
        return r[1], (not r[2])


def write_vcf_header(f, chrom_label: str, sample_names: list[str]) -> None:
    f.write("##fileformat=VCFv4.2\n")
    f.write(f"##contig=<ID={chrom_label}>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_names) + "\n")


def run_geva_binary(run_dir: Path, prefix: str, vcf_name: str, map_args: list[str], positions: list[int], ne_list: list[int]) -> tuple[list[dict], list[dict]]:
    bin_path = run_dir / f"{prefix}.bin"
    if not bin_path.exists():
        with (run_dir / f"{prefix}_prep.log").open("w") as lf:
            subprocess.run(
                [str(GEVA_BIN), "--vcf", vcf_name, *map_args, "-o", prefix],
                cwd=run_dir, stdout=lf, stderr=lf, check=True, timeout=180,
            )
        err_txt = (run_dir / f"{prefix}.err").read_text().strip()
        assert not err_txt, f"GEVA prep stderr for {prefix}: {err_txt}"

    marker_lines = (run_dir / f"{prefix}.marker.txt").read_text().splitlines()[1:]
    m_pos = np.array([int(ln.split()[2]) for ln in marker_lines], dtype=np.int64)
    m_ac = np.array([int(ln.split()[6]) for ln in marker_lines], dtype=np.int32)
    m_cm = np.array([float(ln.split()[-1]) for ln in marker_lines], dtype=np.float64)

    age_rows = []
    rep_rows = []
    for pos_bp in positions:
        ix = int(np.searchsorted(m_pos, pos_bp))
        assert ix < len(m_pos) and m_pos[ix] == pos_bp, f"Position {pos_bp} not in {prefix}.marker.txt"
        for ne in ne_list:
            tag = f"{prefix}_p{pos_bp}_ne{ne}"
            cmd = [
                str(GEVA_BIN), "-i", f"{prefix}.bin", "-o", tag,
                "--position", str(pos_bp),
                "--Ne", str(ne), "--mut", str(MU),
                "--hmm", *GEVA_PROBS,
                "--seed", str(GEVA_SEED), "-t", "0",
                "--maxConcordant", "10000", "--maxDiscordant", "10000",
            ]
            with (run_dir / f"{tag}.logfile").open("w") as lf:
                subprocess.run(cmd, cwd=run_dir, stdout=lf, stderr=lf, check=True, timeout=180)
            err_txt = (run_dir / f"{tag}.err").read_text().strip()
            assert not err_txt, f"GEVA stderr {tag}: {err_txt}"

            if ne == 10000:
                tag_rep = f"{tag}_rep"
                cmd_rep = cmd.copy()
                cmd_rep[cmd_rep.index("-o") + 1] = tag_rep
                with (run_dir / f"{tag_rep}.logfile").open("w") as lf:
                    subprocess.run(cmd_rep, cwd=run_dir, stdout=lf, stderr=lf, check=True, timeout=180)
                h_s1 = sha256_file(run_dir / f"{tag}.sites.txt")
                h_s2 = sha256_file(run_dir / f"{tag_rep}.sites.txt")
                h_p1 = sha256_file(run_dir / f"{tag}.pairs.txt")
                h_p2 = sha256_file(run_dir / f"{tag_rep}.pairs.txt")
                assert h_s1 == h_s2 and h_p1 == h_p2, f"GEVA repeatability mismatch on {tag}"
                rep_rows.append(dict(
                    run_tag=tag, pos_bp=pos_bp, ne=ne, seed=GEVA_SEED,
                    sites_sha256=h_s1, pairs_sha256=h_p1, exact_match=1,
                ))

            for ln in (run_dir / f"{tag}.sites.txt").read_text().splitlines()[1:]:
                mid, clk, filt, ncon, ndis, mean_g, mode_g, med_g = ln.split()
                assert int(mid) == ix
                age_rows.append(dict(
                    prefix=prefix, pos_bp=pos_bp, marker_idx=ix, cm=round(float(m_cm[ix]), 4),
                    ac_geva=int(m_ac[ix]), ne=ne, clock=clk, filtered=int(filt),
                    n_concordant=int(ncon), n_discordant=int(ndis),
                    mean_gen=round(float(mean_g), 2), mode_gen=round(float(mode_g), 2),
                    median_gen=round(float(med_g), 2),
                    mean_yr=round(float(mean_g) * YR_PER_GEN, 0),
                    mode_yr=round(float(mode_g) * YR_PER_GEN, 0),
                    median_yr=round(float(med_g) * YR_PER_GEN, 0),
                ))
    return age_rows, rep_rows


def run_msprime_controls(ctrl_dir: Path) -> tuple[list[dict], list[dict]]:
    ctrl_dir.mkdir(parents=True, exist_ok=True)
    N = 120
    L = 6_000_000
    anc = msprime.sim_ancestry(N, sequence_length=L, population_size=10_000, recombination_rate=1e-8, random_seed=98403)
    ts = msprime.sim_mutations(anc, rate=MU, model="binary", random_seed=9017)

    gt_lut = np.array(["0|0", "0|1", "1|0", "1|1"])
    cands = []
    vcf_p = ctrl_dir / "ctrl.vcf"
    with vcf_p.open("w") as f:
        write_vcf_header(f, "1", [f"p{j}" for j in range(N)])
        last_p = 0
        for v in ts.variants():
            if len(v.site.mutations) != 1:
                continue
            p = int(v.site.position)
            if p <= last_p or p < 1:
                continue
            g = v.genotypes
            ac = int(g.sum())
            if ac <= 0 or ac >= 2 * N:
                continue
            last_p = p
            f.write(f"1\t{p}\ts{p}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gt_lut[g[::2] * 2 + g[1::2]]) + "\n")
            if 1_500_000 <= p <= 4_500_000 and 4 <= ac <= 28:
                cands.append((p, ac, float(v.site.mutations[0].time)))

    chosen = []
    used_p = set()
    for target_t in (50.0, 150.0, 500.0):
        best = min((x for x in cands if x[0] not in used_p), key=lambda x: abs(x[2] - target_t))
        used_p.add(best[0])
        chosen.append((target_t, *best))

    age_rows, rep_rows = run_geva_binary(
        ctrl_dir, "ctrl", "ctrl.vcf", ["--rec", "1e-8"], [x[1] for x in chosen], [10000]
    )
    true_map = {x[1]: (x[0], x[2], x[3]) for x in chosen}
    out = []
    for r in age_rows:
        tgt, ac, true_g = true_map[r["pos_bp"]]
        out.append(dict(
            target_bin_gen=int(tgt), true_gen=round(true_g, 2), true_yr=round(true_g * YR_PER_GEN, 0),
            ratio_mode_to_true=round(r["mode_gen"] / max(1e-6, true_g), 3),
            ratio_median_to_true=round(r["median_gen"] / max(1e-6, true_g), 3), **r,
        ))
    rep_tagged = [dict(cluster_id="msprime_ctrl", panel="msprime_sim", **r) for r in rep_rows]
    return out, rep_tagged


def fetch_1000g_aa(chrom: int, lo: int, hi: int, cache_dir: Path) -> dict[int, tuple[str, str, str, str]]:
    cache_dir.mkdir(parents=True, exist_ok=True)
    url = KG_S3_URL.format(chrom)
    tbi = cache_dir / f"chr{chrom}.tbi"
    if not tbi.exists():
        subprocess.run(["curl", "-fsSL", "--max-time", "30", url + ".tbi", "-o", str(tbi)], check=True)
    with gzip.open(tbi, "rb") as f:
        def i32():
            return struct.unpack("<i", f.read(4))[0]
        assert f.read(4) == b"TBI\x01"
        assert i32() == 1
        f.read(24)
        assert f.read(i32()).rstrip(b"\0") == str(chrom).encode()
        for _ in range(i32()):
            i32()
            f.read(16 * i32())
        offsets = [struct.unpack("<Q", f.read(8))[0] >> 16 for _ in range(i32())]

    i_lo = max(0, (lo - 1) // 16384 - 1)
    i_hi = min(len(offsets) - 1, (hi - 1) // 16384 + 3)
    start = offsets[i_lo]
    end = offsets[i_hi] + 65535
    assert 0 < end - start < 100_000_000
    raw = cache_dir / f"chr{chrom}_{lo}_{hi}.bgzf"
    subprocess.run(
        ["curl", "-fsSL", "--retry", "2", "--max-filesize", "100000000", "--max-time", "90",
         "-r", f"{start}-{end}", url, "-o", str(raw)],
        check=True,
    )
    aa_map = {}
    with raw.open("rb") as f:
        buf = None
        while True:
            hdr = f.read(18)
            if len(hdr) != 18:
                break
            sz = struct.unpack("<H", hdr[-2:])[0] + 1
            blk = hdr + f.read(sz - 18)
            if len(blk) != sz:
                break
            data = zlib.decompress(blk, 31)
            if buf is None:
                if b"\n" not in data:
                    continue
                buf, data = b"", data.split(b"\n", 1)[1]
            *lines, buf = (buf + data).split(b"\n")
            for ln in lines:
                row = ln.split(b"\t", 8)
                if len(row) < 8:
                    continue
                pos = int(row[1])
                if pos > hi:
                    raw.unlink(missing_ok=True)
                    return aa_map
                if lo <= pos <= hi and len(row[3]) == 1 and len(row[4]) == 1:
                    aa = b"."
                    for item in row[7].split(b";"):
                        if item.startswith(b"AA="):
                            aa = item[3:].split(b"|")[0].upper()
                            break
                    aa_map[pos] = (row[2].decode(), row[3].decode(), row[4].decode(), aa.decode())
    raw.unlink(missing_ok=True)
    return aa_map


def extract_ancient_consensus(chrom: int, anc_id: str, mj_ids: list[str], core_s: int, core_e: int):
    with h5py.File(S52_H5_DIR / f"ch{chrom}.h5", "r") as f52, h5py.File(H5_35_DIR / f"ch{chrom}.h5", "r") as f35:
        pos = f52["variants/POS"][:].astype(np.int32)
        in_c = (pos >= core_s) & (pos <= core_e)
        pos_c = pos[in_c]
        ref_c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f52["variants/REF"][in_c]])
        alt_c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f52["variants/ALT"][in_c]])

        s52 = [x.decode() if isinstance(x, bytes) else str(x) for x in f52["samples"][:]]
        ai = s52.index(anc_id)
        gp_a = f52["calldata/GP"][in_c, ai, :]

        s35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f35["samples"][:]]
        m_ix = sorted(s35.index(m) for m in mj_ids if m in s35)
        gp_m = f35["calldata/GP"][in_c, :, :][:, m_ix, :]

    all_gp = np.concatenate([gp_a[:, None, :], gp_m], axis=1)
    h0 = (all_gp[:, :, 0] >= 0.99)
    h2 = (all_gp[:, :, 2] >= 0.99)
    any0 = h0.any(axis=1)
    any2 = h2.any(axis=1)
    n_hom = (h0 | h2).sum(axis=1)
    clean_fixed = (any0 ^ any2) & (h0[:, 0] | h2[:, 0] | (n_hom >= 2))
    cons_al = np.where(any2, 1, 0).astype(np.int8)
    anc_alt = (gp_a[:, 1] + gp_a[:, 2]) >= 0.90
    return pos_c[clean_fixed], ref_c[clean_fixed], alt_c[clean_fixed], cons_al[clean_fixed], anc_alt[clean_fixed]


def gamma_method_bounds(arm_lengths_m: list[float], t1_ce: float, t2_ce: float) -> dict:
    """Closed-form Gandolfo, Bahlo & Speed (2014) Gamma-Method estimator + ascertainment-conditioned
    truncated Gamma(2, G) MLE for L >= 4 cM, explicitly reporting pairwise total-path meioses G and
    corresponding calendar MRCA CE = mean(t1, t2) - (G / 2) * 28.
    """
    n_arms = len(arm_lengths_m)
    if n_arms < 2:
        return dict(
            n_arms=n_arms, mean_arm_cm="NA",
            g_star="NA", g_star_ci="NA", mrca_star_ce="NA",
            g_corr="NA", g_corr_ci="NA", mrca_corr_ce="NA",
            g_trunc4="NA", mrca_trunc4_ce="NA",
        )
    arr = np.asarray(arm_lengths_m, dtype=np.float64)
    S = float(arr.sum())
    mean_l = float(arr.mean())
    mid_ce = 0.5 * (t1_ce + t2_ce)

    shape_s = float(n_arms)
    g_star = (shape_s - 1.0) / S
    ci_s_lo = float(scipy_gamma.ppf(0.025, a=shape_s, scale=1.0 / S))
    ci_s_hi = float(scipy_gamma.ppf(0.975, a=shape_s, scale=1.0 / S))

    var_l = float(arr.var(ddof=1)) if n_arms > 1 else mean_l ** 2
    rho_hat = max(0.0, min(0.85, (var_l / max(1e-12, mean_l ** 2) - 1.0) / max(1.0, n_arms - 1.0)))
    n_eff = max(2.0, n_arms / (1.0 + (n_arms - 1.0) * max(0.15, rho_hat)))
    rate_c = S * (n_eff / n_arms)
    g_corr = (n_eff - 1.0) / rate_c
    ci_c_lo = float(scipy_gamma.ppf(0.025, a=n_eff, scale=1.0 / rate_c))
    ci_c_hi = float(scipy_gamma.ppf(0.975, a=n_eff, scale=1.0 / rate_c))

    seg_lens = arr[0::2] + arr[1::2]
    seg_ge4 = seg_lens[seg_lens >= 0.04]
    if len(seg_ge4) >= 1:
        def neg_ll(g_tot):
            if g_tot <= 1.0:
                return 1e18
            c = 0.04
            ll = np.sum(2.0 * np.log(g_tot) + np.log(seg_ge4) - g_tot * seg_ge4 - np.log(1.0 + g_tot * c) + g_tot * c)
            return -float(ll)
        res = minimize_scalar(neg_ll, bounds=(2.0, 2000.0), method="bounded")
        g_tr = round(float(res.x), 1)
        mrca_tr = int(round(mid_ce - 0.5 * g_tr * YR_PER_GEN))
    else:
        g_tr = "NA"
        mrca_tr = "NA"

    return dict(
        n_arms=n_arms, mean_arm_cm=round(mean_l * 100.0, 2),
        g_star=round(g_star, 1), g_star_ci=f"[{ci_s_lo:.1f},{ci_s_hi:.1f}]",
        mrca_star_ce=int(round(mid_ce - 0.5 * g_star * YR_PER_GEN)),
        g_corr=round(g_corr, 1), g_corr_ci=f"[{ci_c_lo:.1f},{ci_c_hi:.1f}]",
        mrca_corr_ce=int(round(mid_ce - 0.5 * g_corr * YR_PER_GEN)),
        g_trunc4=g_tr, mrca_trunc4_ce=mrca_tr,
    )


def process_one_locus(task):
    (
        cl, mj_carriers_cl, kg_all_eur_ids, kg_base_200_ids, kg_afr_set, kg_eas_set,
        hgdp_med_ids, hgdp_afr_idx, hgdp_eas_idx, hgdp_pop_by_id, work_root_str
    ) = task
    t0 = time.monotonic()
    cid = cl["cluster_id"]
    chrom = int(cl["chrom"])
    anc_id = cl["levant_id"]
    core_s = int(cl["core_start_bp"])
    core_e = int(cl["core_end_bp"])
    work_dir = Path(work_root_str) / cid
    work_dir.mkdir(parents=True, exist_ok=True)

    cons_pos, cons_ref, cons_alt, cons_al, anc_alt = extract_ancient_consensus(chrom, anc_id, mj_carriers_cl, core_s, core_e)
    cons_map_37 = {int(p): (r, a, int(al), bool(aa)) for p, r, a, al, aa in zip(cons_pos, cons_ref, cons_alt, cons_al, anc_alt)}

    gmap_p = KG_GMAP_DIR / f"chr{chrom}.b37.gmap.gz"
    gm_bp, gm_cm = np.loadtxt(gmap_p, skiprows=1, usecols=[0, 2], unpack=True)

    cand_snps_rows = []
    geva_age_rows = []
    geva_rep_rows = []
    hgdp_mut_rows = []

    pad_bp = 2_000_000
    lo37 = max(1, core_s - pad_bp)
    hi37 = core_e + pad_bp

    # =========================================================================
    # PANEL A: 1000G Phase 3 EUR (screen all 503 EUR for strict oh <= 1 carriers;
    #          build balanced n=200 panel containing all oh<=1 carriers + EUR bg;
    #          check global AFR & EAS allele counts on full 2,504-sample BCF)
    # =========================================================================
    aa_map_37 = fetch_1000g_aa(chrom, core_s, core_e, work_dir / "aa_cache")
    sl_m = slice(max(0, int(np.searchsorted(gm_bp, lo37)) - 1), min(len(gm_bp), int(np.searchsorted(gm_bp, hi37)) + 2))
    m_bp_s, m_cm_s = gm_bp[sl_m], gm_cm[sl_m]
    rates = 1e6 * np.diff(m_cm_s) / np.maximum(1.0, np.diff(m_bp_s))
    kg_map_p = work_dir / "kg.map"
    np.savetxt(kg_map_p, np.column_stack([np.full(len(m_bp_s), chrom), m_bp_s, np.r_[rates, rates[-1]], m_cm_s]),
               fmt=["chr%i", "%i", "%.9f", "%.9f"], header="Chromosome Position(bp) Rate(cM/Mb) Map(cM)", comments="")

    bcf_p = KG_REF_DIR / f"ALL.chr{chrom}.biallelic_snps.bcf"
    # Pass 1: screen all 503 EUR strictly on core consensus sites for exact OH count
    with pysam.VariantFile(str(bcf_p)) as vf:
        vf.subset_samples(kg_all_eur_ids)
        eur_names = list(vf.header.samples)
        eur_oh = np.zeros(len(eur_names), dtype=np.int32)
        eur_tested = 0
        for rec in vf.fetch(str(chrom), core_s - 1, core_e):
            p = rec.pos
            if p not in cons_map_37:
                continue
            cr, ca, cal, _ = cons_map_37[p]
            if cr != rec.ref or not rec.alts or ca != rec.alts[0]:
                continue
            eur_tested += 1
            for ii, s in enumerate(eur_names):
                g = rec.samples[s]["GT"]
                if g is not None and g[0] is not None and g[1] is not None:
                    if g[0] != cal and g[1] != cal:
                        eur_oh[ii] += 1

    n_kg_oh0 = int((eur_oh == 0).sum())
    n_kg_oh1 = int((eur_oh <= 1).sum())
    n_kg_oh2 = int((eur_oh <= 2).sum())
    kg_strict_ids = [eur_names[i] for i in range(len(eur_names)) if eur_oh[i] <= 1]
    kg_strict_set = set(kg_strict_ids)
    # Build balanced n=200 panel containing ALL strict oh<=1 carriers + base EUR/MED non-carriers
    kg_panel_ids = list(kg_strict_ids)
    for sid in kg_base_200_ids:
        if sid not in kg_strict_set and len(kg_panel_ids) < 200:
            kg_panel_ids.append(sid)
    kg_panel_ids = sorted(kg_panel_ids)
    n_kg = len(kg_panel_ids)
    n_kg_haps = 2 * n_kg
    kg_strict_mask = np.array([s in kg_strict_set for s in kg_panel_ids], dtype=bool)

    kg_vcf_p = work_dir / "kg.vcf"
    kg_dip_oh = np.zeros(n_kg, dtype=np.int32)
    kg_tested = 0
    core_snps_kg = []
    sel_kg_pos = []

    if n_kg_oh1 >= 2:
        with pysam.VariantFile(str(bcf_p)) as vf, kg_vcf_p.open("w") as fo:
            all_2504 = list(vf.header.samples)
            s2504_idx = {s: i for i, s in enumerate(all_2504)}
            p_idx_list = [s2504_idx[s] for s in kg_panel_ids]
            afr_idx_list = [s2504_idx[s] for s in kg_afr_set if s in s2504_idx]
            eas_idx_list = [s2504_idx[s] for s in kg_eas_set if s in s2504_idx]
            write_vcf_header(fo, str(chrom), kg_panel_ids)
            last_p = 0
            for rec in vf.fetch(str(chrom), lo37 - 1, hi37):
                p = rec.pos
                if p <= last_p or len(rec.ref) != 1 or not rec.alts or len(rec.alts[0]) != 1:
                    continue
                samps_rec = rec.samples
                gts = [samps_rec[s]["GT"] for s in kg_panel_ids]
                if any(g is None or g[0] is None or g[1] is None for g in gts):
                    continue
                h_vec = np.fromiter((a for g in gts for a in g), dtype=np.uint8, count=n_kg_haps)
                ac = int(h_vec.sum())
                if ac == 0 or ac == n_kg_haps:
                    continue
                last_p = p
                fo.write(f"{chrom}\t{p}\t{rec.id or '.'}\t{rec.ref}\t{rec.alts[0]}\t.\tPASS\t.\tGT\t" +
                         "\t".join(f"{g[0]}|{g[1]}" for g in gts) + "\n")

                if p in cons_map_37:
                    cr, ca, cal, _ = cons_map_37[p]
                    if cr == rec.ref and ca == rec.alts[0]:
                        kg_dip_oh += ((h_vec[0::2] != cal) & (h_vec[1::2] != cal))
                        kg_tested += 1
                if core_s <= p <= core_e and 2 <= ac <= 40:
                    aa_info = aa_map_37.get(p)
                    if aa_info and aa_info[1] == rec.ref and aa_info[2] == rec.alts[0] and aa_info[3] == rec.ref:
                        alt_ind = (h_vec[0::2] == 1) | (h_vec[1::2] == 1)
                        n_alt_car = int((alt_ind & kg_strict_mask).sum())
                        if n_alt_car >= 2:
                            n_alt_ind = int(alt_ind.sum())
                            spec = n_alt_car / max(1, n_alt_ind)
                            if spec >= 0.30:
                                ac_afr = sum((samps_rec[all_2504[ii]]["GT"][0] or 0) + (samps_rec[all_2504[ii]]["GT"][1] or 0) for ii in afr_idx_list)
                                ac_eas = sum((samps_rec[all_2504[ii]]["GT"][0] or 0) + (samps_rec[all_2504[ii]]["GT"][1] or 0) for ii in eas_idx_list)
                                core_snps_kg.append((p, aa_info[0], rec.ref, rec.alts[0], ac, ac_afr, ac_eas, alt_ind.copy(), n_alt_ind, n_alt_car, spec))

        kg_dip_frac = 1.0 - (kg_dip_oh / max(1, kg_tested))
        kg_ranked = []
        for p, rsid, ref, alt, ac, ac_afr, ac_eas, alt_ind, n_ai, n_ac, spec in core_snps_kg:
            in_anc_1240k = int(p in cons_map_37 and cons_map_37[p][2] == 1)
            is_ooa_clean = int(ac_afr == 0 and ac_eas == 0)
            m_alt = float(kg_dip_frac[alt_ind].mean())
            m_ref = float(kg_dip_frac[~alt_ind].mean()) if int((~alt_ind).sum()) else 0.0
            kg_ranked.append((is_ooa_clean, spec, n_ac / max(1, n_kg_oh1), m_alt - m_ref, -ac, p, rsid, ref, alt, ac, ac_afr, ac_eas, n_ai, n_ac, m_alt, m_ref, in_anc_1240k))
        kg_ranked.sort(reverse=True)

        for row_t in kg_ranked:
            is_clean, spec, cov_f, lift, _, p, rsid, ref, alt, ac, ac_afr, ac_eas, n_ai, n_ac, m_alt, m_ref, in1240 = row_t
            eligible = (is_clean == 1 and spec >= 0.50 and n_ac >= 2 and ac >= 2)
            if eligible and len(sel_kg_pos) < 3 and all(abs(p - prev) >= 50_000 for prev in sel_kg_pos):
                sel_kg_pos.append(p)
                sel_flag = 1
            else:
                sel_flag = 0
            if sel_flag == 1 or len([x for x in cand_snps_rows if x["panel"] == "1000G_EUR_MED"]) < 5:
                cand_snps_rows.append(dict(
                    cluster_id=cid, panel="1000G_EUR_MED", chrom=chrom, pos_bp=p, rsid=rsid, ref=ref, alt=alt,
                    ac_panel=ac, n_panel_haps=n_kg_haps, n_strict_oh_le1_carriers=n_kg_oh1,
                    n_alt_indivs=n_ai, n_alt_in_strict_carriers=n_ac, strict_specificity=round(spec, 4),
                    strict_carrier_coverage=round(cov_f, 4),
                    mean_dip_match_alt=round(m_alt, 4), mean_dip_match_ref=round(m_ref, 4),
                    in_ancient_1240k_fixed=in1240, ac_afr_global=ac_afr, ac_eas_global=ac_eas,
                    selected_for_geva=sel_flag,
                ))
            if len(sel_kg_pos) >= 3 and len([x for x in cand_snps_rows if x["panel"] == "1000G_EUR_MED"]) >= 5:
                break

        if sel_kg_pos:
            a1, r1 = run_geva_binary(work_dir, "kg", "kg.vcf", ["--map", "kg.map"], sel_kg_pos, [10000])
            a2, _ = run_geva_binary(work_dir, "kg", "kg.vcf", ["--map", "kg.map"], [sel_kg_pos[0]], [5000, 20000])
            for rr in a1 + a2:
                geva_age_rows.append(dict(cluster_id=cid, panel="1000G_EUR_MED", chrom=chrom, **rr))
            for rr in r1:
                geva_rep_rows.append(dict(cluster_id=cid, panel="1000G_EUR_MED", **rr))

    # =========================================================================
    # PANEL B: Sanger HGDP 30x WGS Middle East + Mediterranean + Europe (n=237)
    # =========================================================================
    lo_lift = ExactLiftover(CHAIN_FILE)
    cons_map_38 = {}
    lifted_core_bp = []
    for p37, (r37, a37, al37, _) in cons_map_37.items():
        res = lo_lift.lift_37_to_38(str(chrom), p37)
        if res is None:
            continue
        p38, rev = res
        r38 = COMP[r37] if rev else r37
        a38 = COMP[a37] if rev else a37
        cons_map_38[p38] = (r38, a38, al37)
        lifted_core_bp.append(p38)

    n_hg_oh0 = n_hg_oh1 = n_hg_oh2 = 0
    sel_hg_pos = []
    if len(lifted_core_bp) >= 50:
        c38_lo, c38_hi = min(lifted_core_bp), max(lifted_core_bp)
        w38_lo, w38_hi = max(1, c38_lo - pad_bp), c38_hi + pad_bp

        g_pairs = []
        step_g = max(1, len(m_bp_s) // 2500)
        for b37_i, c_i in zip(m_bp_s[::step_g], m_cm_s[::step_g]):
            res = lo_lift.lift_37_to_38(str(chrom), int(b37_i))
            if res is not None:
                g_pairs.append((res[0], float(c_i)))
        g_pairs.sort(key=lambda x: x[0])
        g38_bp, g38_cm = [], []
        last_b, last_c = -1, -1.0
        for b_i, c_i in g_pairs:
            if b_i > last_b:
                c_use = max(last_c, c_i)
                g38_bp.append(b_i); g38_cm.append(c_use)
                last_b, last_c = b_i, c_use
        g38_bp_a = np.array(g38_bp, dtype=np.int64)
        g38_cm_a = np.array(g38_cm, dtype=np.float64)
        rates38 = 1e6 * np.diff(g38_cm_a) / np.maximum(1.0, np.diff(g38_bp_a))
        hgdp_map_p = work_dir / "hgdp.map"
        np.savetxt(hgdp_map_p, np.column_stack([np.full(len(g38_bp_a), chrom), g38_bp_a, np.r_[rates38, rates38[-1]], g38_cm_a]),
                   fmt=["chr%i", "%i", "%.9f", "%.9f"], header="Chromosome Position(bp) Rate(cM/Mb) Map(cM)", comments="")

        hgdp_vcf_p = work_dir / "hgdp.vcf"
        cmd_bcf = [
            str(BCFTOOLS), "view", "-r", f"chr{chrom}:{w38_lo}-{w38_hi}",
            "-m2", "-M2", "-v", "snps", HGDP_URL,
        ]
        proc = subprocess.Popen(cmd_bcf, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)
        med_idx = None
        med_names = None
        n_med = 0
        n_med_haps = 0
        hg_dip_oh = None
        hg_tested = 0
        core_snps_hgdp = []
        last_p38 = 0

        with hgdp_vcf_p.open("w") as fo:
            for ln in proc.stdout:
                if ln.startswith("##"):
                    continue
                if ln.startswith("#CHROM"):
                    cols = ln.rstrip("\n").split("\t")
                    all_s929 = cols[9:]
                    s_to_i = {s: i for i, s in enumerate(all_s929)}
                    med_idx = [s_to_i[s] for s in hgdp_med_ids if s in s_to_i]
                    med_names = [all_s929[i] for i in med_idx]
                    n_med = len(med_idx)
                    n_med_haps = 2 * n_med
                    hg_dip_oh = np.zeros(n_med, dtype=np.int32)
                    write_vcf_header(fo, str(chrom), med_names)
                    continue
                cols = ln.rstrip("\n").split("\t")
                p38 = int(cols[1])
                if p38 <= last_p38:
                    continue
                ref, alt = cols[3], cols[4]
                if len(ref) != 1 or len(alt) != 1:
                    continue
                gts_med = [cols[9 + i].split(":", 1)[0] for i in med_idx]
                if any(len(g) != 3 or g[1] != "|" or g[0] not in "01" or g[2] not in "01" for g in gts_med):
                    continue
                hv = np.fromiter((int(c_ch) for g in gts_med for c_ch in (g[0], g[2])), dtype=np.uint8, count=n_med_haps)
                ac = int(hv.sum())
                if ac == 0 or ac == n_med_haps:
                    continue
                last_p38 = p38
                fo.write(f"{chrom}\t{p38}\t{cols[2]}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts_med) + "\n")

                if p38 in cons_map_38:
                    cr, ca, cal = cons_map_38[p38]
                    if cr == ref and ca == alt:
                        hg_dip_oh += ((hv[0::2] != cal) & (hv[1::2] != cal))
                        hg_tested += 1
                    elif cr == alt and ca == ref:
                        cal2 = 1 - cal
                        hg_dip_oh += ((hv[0::2] != cal2) & (hv[1::2] != cal2))
                        hg_tested += 1

                if c38_lo <= p38 <= c38_hi and 2 <= ac <= 60:
                    aa_ch = aa_en = ""
                    for item in cols[7].split(";"):
                        if item.startswith("AA_chimp="):
                            aa_ch = item[9:].upper()
                        elif item.startswith("AA_ensembl="):
                            aa_en = item[11:].upper()
                    if aa_ch == ref and aa_en == ref:
                        ac_afr = sum(cols[9 + i][:3].count("1") for i in hgdp_afr_idx)
                        ac_eas = sum(cols[9 + i][:3].count("1") for i in hgdp_eas_idx)
                        core_snps_hgdp.append((p38, cols[2], ref, alt, ac, ac_afr, ac_eas, hv.copy()))

        _, bcf_err = proc.communicate()
        assert proc.returncode == 0, f"bcftools HGDP failed on {cid}: {bcf_err[:200]}"

        hg_dip_frac = 1.0 - (hg_dip_oh / max(1, hg_tested))
        n_hg_oh0 = int((hg_dip_oh == 0).sum())
        n_hg_oh1 = int((hg_dip_oh <= 1).sum())
        n_hg_oh2 = int((hg_dip_oh <= 2).sum())
        hg_strict_mask = hg_dip_oh <= 1

        # Rank HGDP 30x derived tag SNPs strictly on oh <= 1 copy-A core carriers
        hg_ranked = []
        if n_hg_oh1 >= 2:
            for p38, rsid, ref, alt, ac, ac_afr, ac_eas, hv in core_snps_hgdp:
                alt_ind = (hv[0::2] == 1) | (hv[1::2] == 1)
                n_alt_ind = int(alt_ind.sum())
                n_alt_car = int((alt_ind & hg_strict_mask).sum())
                if n_alt_car < 2:
                    continue
                spec = n_alt_car / max(1, n_alt_ind)
                cov_f = n_alt_car / max(1, n_hg_oh1)
                m_alt = float(hg_dip_frac[alt_ind].mean())
                m_ref = float(hg_dip_frac[~alt_ind].mean()) if int((~alt_ind).sum()) else 0.0
                is_ooa_clean = int(ac_afr == 0 and ac_eas == 0)
                in_1240k = int(p38 in cons_map_38 and cons_map_38[p38][2] == 1)
                if spec >= 0.30:
                    hg_ranked.append((is_ooa_clean, spec, cov_f, m_alt - m_ref, -ac, p38, rsid, ref, alt, ac, ac_afr, ac_eas, n_alt_ind, n_alt_car, m_alt, m_ref, in_1240k))
            hg_ranked.sort(reverse=True)

            for row_t in hg_ranked:
                is_clean, spec, cov_f, lift, _, p38, rsid, ref, alt, ac, ac_afr, ac_eas, n_ai, n_ac, m_alt, m_ref, in1240 = row_t
                eligible = (is_clean == 1 and spec >= 0.50 and n_ac >= 2 and ac >= 2)
                if eligible and len(sel_hg_pos) < 3 and all(abs(p38 - prev) >= 50_000 for prev in sel_hg_pos):
                    sel_hg_pos.append(p38)
                    sel_flag = 1
                else:
                    sel_flag = 0
                if sel_flag == 1 or len([x for x in cand_snps_rows if x["panel"] == "HGDP_30x_ME_MED_EUR"]) < 6:
                    cand_snps_rows.append(dict(
                        cluster_id=cid, panel="HGDP_30x_ME_MED_EUR", chrom=chrom, pos_bp=p38, rsid=rsid, ref=ref, alt=alt,
                        ac_panel=ac, n_panel_haps=n_med_haps, n_strict_oh_le1_carriers=n_hg_oh1,
                        n_alt_indivs=n_ai, n_alt_in_strict_carriers=n_ac, strict_specificity=round(spec, 4),
                        strict_carrier_coverage=round(cov_f, 4),
                        mean_dip_match_alt=round(m_alt, 4), mean_dip_match_ref=round(m_ref, 4),
                        in_ancient_1240k_fixed=in1240, ac_afr_global=ac_afr, ac_eas_global=ac_eas,
                        selected_for_geva=sel_flag,
                    ))
                if len(sel_hg_pos) >= 3 and len([x for x in cand_snps_rows if x["panel"] == "HGDP_30x_ME_MED_EUR"]) >= 6:
                    break

            if sel_hg_pos:
                a1, r1 = run_geva_binary(work_dir, "hgdp", "hgdp.vcf", ["--map", "hgdp.map"], sel_hg_pos, [10000])
                a2, _ = run_geva_binary(work_dir, "hgdp", "hgdp.vcf", ["--map", "hgdp.map"], [sel_hg_pos[0]], [5000, 20000])
                for rr in a1 + a2:
                    geva_age_rows.append(dict(cluster_id=cid, panel="HGDP_30x_ME_MED_EUR", chrom=chrom, **rr))
                for rr in r1:
                    geva_rep_rows.append(dict(cluster_id=cid, panel="HGDP_30x_ME_MED_EUR", **rr))

        # Switch-proof 250 kb-tiled 30x WGS opposing-homozygote & zero-OH divergence audit
        # restricted strictly to oh <= 1 copy-A core carriers vs. 20 non-carrier background genomes
        strict_idx = np.flatnonzero(hg_strict_mask).tolist()
        strict_idx.sort(key=lambda ii: (int(hg_dip_oh[ii]), med_names[ii]))
        bg_idx = [i for i in range(n_med) if hg_dip_oh[i] >= 10][:20]
        pop_counts = Counter(hgdp_pop_by_id[med_names[ii]] for ii in strict_idx)
        L_core_bp = max(1, c38_hi - c38_lo)

        if len(strict_idx) >= 2:
            sub_idx = strict_idx + bg_idx
            k_s = len(strict_idx)
            k_b = len(bg_idx)
            pos_w = []
            h0_w = []
            h1_w = []
            with hgdp_vcf_p.open("r") as fi:
                for ln in fi:
                    if ln.startswith("#"):
                        continue
                    cols = ln.split("\t", 9)
                    p38 = int(cols[1])
                    if p38 < c38_lo:
                        continue
                    if p38 > c38_hi:
                        break
                    gts = cols[9].rstrip("\n").split("\t")
                    a0 = [int(gts[ii][0]) for ii in sub_idx]
                    a1 = [int(gts[ii][2]) for ii in sub_idx]
                    pos_w.append(p38)
                    h0_w.append(a0)
                    h1_w.append(a1)
            POS_W = np.array(pos_w, dtype=np.int64)
            H0_W = np.array(h0_w, dtype=np.int8)
            H1_W = np.array(h1_w, dtype=np.int8)
            D_W = H0_W + H1_W
            n_wgs_sites = len(POS_W)

            tiles = list(range(c38_lo, c38_hi, 250_000))
            tile_masks = [(POS_W >= t0) & (POS_W < min(c38_hi + 1, t0 + 250_000)) for t0 in tiles]
            tile_lens = [min(c38_hi, t0 + 250_000) - t0 for t0 in tiles]

            # Background pair OH
            bg_ohs = []
            for bi in range(k_s, k_s + k_b):
                for bj in range(bi + 1, k_s + k_b):
                    oh = int((((D_W[:, bi] == 0) & (D_W[:, bj] == 2)) | ((D_W[:, bi] == 2) & (D_W[:, bj] == 0))).sum())
                    bg_ohs.append(oh)

            car_ohs = []
            zmb_all, zrate_all, zmb_cross, zrate_cross = [], [], [], []
            best_cross = None
            for i_a in range(k_s):
                pa = hgdp_pop_by_id[med_names[strict_idx[i_a]]]
                for i_b in range(i_a + 1, k_s):
                    pb = hgdp_pop_by_id[med_names[strict_idx[i_b]]]
                    tot_oh = 0
                    z_bp = 0
                    z_diffs = 0
                    for m_t, tlen in zip(tile_masks, tile_lens):
                        if not m_t.any():
                            continue
                        oh_t = int((((D_W[m_t, i_a] == 0) & (D_W[m_t, i_b] == 2)) | ((D_W[m_t, i_a] == 2) & (D_W[m_t, i_b] == 0))).sum())
                        tot_oh += oh_t
                        if oh_t == 0:
                            md_t = min(
                                int((H0_W[m_t, i_a] != H0_W[m_t, i_b]).sum()),
                                int((H0_W[m_t, i_a] != H1_W[m_t, i_b]).sum()),
                                int((H1_W[m_t, i_a] != H0_W[m_t, i_b]).sum()),
                                int((H1_W[m_t, i_a] != H1_W[m_t, i_b]).sum()),
                            )
                            z_bp += tlen
                            z_diffs += md_t
                    car_ohs.append(tot_oh)
                    z_mb = z_bp / 1e6
                    zmb_all.append(z_mb)
                    if z_bp >= 500_000:
                        rate_mb = z_diffs / z_mb
                        zrate_all.append(rate_mb)
                        if pa != pb:
                            zmb_cross.append(z_mb)
                            zrate_cross.append(rate_mb)
                            cand_bc = (tot_oh, rate_mb, f"{med_names[strict_idx[i_a]]}({pa})x{med_names[strict_idx[i_b]]}({pb}):oh={tot_oh},zMb={z_mb:.2f},d={z_diffs}")
                            if best_cross is None or cand_bc[:2] < best_cross[:2]:
                                best_cross = cand_bc
                    elif pa != pb:
                        zmb_cross.append(z_mb)

            med_rate_all = float(np.median(zrate_all)) if zrate_all else float("nan")
            med_rate_cross = float(np.median(zrate_cross)) if zrate_cross else float("nan")
            t_all = med_rate_all / (2.0 * MU * 0.85 * 1e6) if zrate_all else float("nan")
            t_cross = med_rate_cross / (2.0 * MU * 0.85 * 1e6) if zrate_cross else float("nan")

            hgdp_mut_rows.append(dict(
                cluster_id=cid, chrom=chrom, core_len_mb=round(L_core_bp / 1e6, 3),
                n_core_wgs_snps=n_wgs_sites,
                kg_eur503_oh0=n_kg_oh0, kg_eur503_oh_le1=n_kg_oh1, kg_eur503_oh_le2=n_kg_oh2,
                hgdp237_oh0=n_hg_oh0, hgdp237_oh_le1=n_hg_oh1, hgdp237_oh_le2=n_hg_oh2,
                strict_carrier_pops=";".join(f"{k}:{v}" for k, v in pop_counts.most_common()) or "none",
                n_strict_pairs=len(car_ohs),
                wgs_oh_median_strict=round(float(np.median(car_ohs)), 1),
                wgs_oh_min_strict=int(min(car_ohs)),
                wgs_oh_median_bg=round(float(np.median(bg_ohs)), 1) if bg_ohs else "NA",
                median_zero_oh_mb_all=round(float(np.median(zmb_all)), 2),
                median_zero_oh_diffs_per_mb_all=round(med_rate_all, 1) if zrate_all else "NA",
                implied_gen_zero_oh_all=round(t_all, 0) if zrate_all else "NA",
                implied_yr_zero_oh_all=round(t_all * YR_PER_GEN, 0) if zrate_all else "NA",
                n_cross_pop_pairs_ge05mb=len(zrate_cross),
                median_zero_oh_mb_cross=round(float(np.median(zmb_cross)), 2) if zmb_cross else "NA",
                median_zero_oh_diffs_per_mb_cross=round(med_rate_cross, 1) if zrate_cross else "NA",
                implied_gen_zero_oh_cross=round(t_cross, 0) if zrate_cross else "NA",
                implied_yr_zero_oh_cross=round(t_cross * YR_PER_GEN, 0) if zrate_cross else "NA",
                best_cross_pop_pair=best_cross[2] if best_cross else "NA",
            ))
        else:
            hgdp_mut_rows.append(dict(
                cluster_id=cid, chrom=chrom, core_len_mb=round(L_core_bp / 1e6, 3),
                n_core_wgs_snps=0,
                kg_eur503_oh0=n_kg_oh0, kg_eur503_oh_le1=n_kg_oh1, kg_eur503_oh_le2=n_kg_oh2,
                hgdp237_oh0=n_hg_oh0, hgdp237_oh_le1=n_hg_oh1, hgdp237_oh_le2=n_hg_oh2,
                strict_carrier_pops=";".join(f"{k}:{v}" for k, v in pop_counts.most_common()) or "none",
                n_strict_pairs=0, wgs_oh_median_strict="NA", wgs_oh_min_strict="NA", wgs_oh_median_bg="NA",
                median_zero_oh_mb_all="NA", median_zero_oh_diffs_per_mb_all="NA",
                implied_gen_zero_oh_all="NA", implied_yr_zero_oh_all="NA",
                n_cross_pop_pairs_ge05mb=0, median_zero_oh_mb_cross="NA",
                median_zero_oh_diffs_per_mb_cross="NA", implied_gen_zero_oh_cross="NA",
                implied_yr_zero_oh_cross="NA", best_cross_pop_pair="NA",
            ))

    shutil.rmtree(work_dir, ignore_errors=True)
    dt = time.monotonic() - t0
    return cid, dt, len(cons_pos), n_kg_oh1, len(sel_kg_pos), n_hg_oh1, len(sel_hg_pos), cand_snps_rows, geva_age_rows, geva_rep_rows, hgdp_mut_rows


def main():
    t_start = time.monotonic()
    OUT.mkdir(parents=True, exist_ok=True)
    work_s2 = WORK / "s2_geva_tmp"
    shutil.rmtree(work_s2, ignore_errors=True)
    work_s2.mkdir(parents=True, exist_ok=True)

    print("Stage 2A: running msprime known-age GEVA calibration controls (~50, ~150, ~500 gen)...", flush=True)
    ctrl_ages, ctrl_reps = run_msprime_controls(work_s2 / "msprime_ctrl")
    write_tsv(OUT / "stage2_geva_controls.tsv", ctrl_ages)
    for r in ctrl_ages:
        if r["clock"] == "J" and r["filtered"] == 1:
            print(f"  CTRL target={r['target_bin_gen']:3d}g true={r['true_gen']:6.1f}g -> GEVA J(filt) mode={r['mode_gen']:6.1f}g median={r['median_gen']:6.1f}g (ratio={r['ratio_median_to_true']})", flush=True)

    kg_rows = read_tsv(KG_PANEL_FILE)
    kg_all_eur_ids = sorted(r["sample"] for r in kg_rows if r["super_pop"] == "EUR")
    kg_base_200_ids = [
        r["sample"] for pop in ("TSI", "IBS", "CEU", "GBR")
        for r in sorted((x for x in kg_rows if x["pop"] == pop), key=lambda z: z["sample"])[:50]
    ]
    kg_afr_set = {r["sample"] for r in kg_rows if r["super_pop"] == "AFR"}
    kg_eas_set = {r["sample"] for r in kg_rows if r["super_pop"] == "EAS"}
    assert len(kg_all_eur_ids) == 503 and len(kg_base_200_ids) == 200

    hgdp_rows = read_tsv(HGDP_META)
    hgdp_med_ids = [r["sample"] for r in hgdp_rows if r["population"] in HGDP_TARGET_POPS]
    hgdp_pop_by_id = {r["sample"]: r["population"] for r in hgdp_rows}
    with pysam.VariantFile(HGDP_URL) as vf:
        s929 = list(vf.header.samples)
    reg_by_id = {r["sample"]: r["region"] for r in hgdp_rows}
    hgdp_afr_idx = [i for i, s in enumerate(s929) if reg_by_id.get(s) == "AFRICA"]
    hgdp_eas_idx = [i for i, s in enumerate(s929) if reg_by_id.get(s) == "EAST_ASIA"]
    print(f"Panels ready: 1000G EUR screen n={len(kg_all_eur_ids)} (GEVA panel n=200) | HGDP ME+MED+EUR n={len(hgdp_med_ids)}", flush=True)

    cls_by_id = {r["cluster_id"]: r for r in read_tsv(OUT / "stage1_multicarrier_clusters.tsv")}
    cars_by_cl = defaultdict(list)
    for r in read_tsv(OUT / "stage1_cluster_carriers.tsv"):
        cars_by_cl[r["cluster_id"]].append(r)
    ext_by_cl = defaultdict(list)
    for r in read_tsv(OUT / "stage1_cluster_mj_extensions.tsv"):
        ext_by_cl[r["cluster_id"]].append(r)

    gamma_rows = []
    tasks = []
    for cid in TARGET_CLUSTER_IDS:
        cl = cls_by_id[cid]
        chrom = int(cl["chrom"])
        anc_ce = float(ANCIENT_MEAN_CE[cl["levant_id"]])
        gmap_p = KG_GMAP_DIR / f"chr{chrom}.b37.gmap.gz"
        gm_bp, gm_cm = np.loadtxt(gmap_p, skiprows=1, usecols=[0, 2], unpack=True)
        mid_bp = 0.5 * (int(cl["core_start_bp"]) + int(cl["core_end_bp"]))
        mid_cm = float(np.interp(mid_bp, gm_bp, gm_cm))

        all_c = cars_by_cl[cid]
        arms_mj, arms_mod_lev = [], []
        mj_hc_ids = []
        for x in all_c:
            lcm = float(x["ancibd_len_cm"])
            if x["carrier_group"] in ("Erfurt_1300", "Tarrega_1348", "Norwich_1190") and x["carrier_id"] != "I14852.AG":
                if float(x["carrier_gp99"]) >= 0.70 and lcm >= 3.5:
                    mj_hc_ids.append(x["carrier_id"])
                if lcm >= 3.0:
                    s_cm, e_cm = float(x["ancibd_start_cm"]), float(x["ancibd_end_cm"])
                    if s_cm <= mid_cm <= e_cm:
                        arms_mj.extend([(mid_cm - s_cm) / 100.0, (e_cm - mid_cm) / 100.0])
            elif x["carrier_group"] in ("Mod_Palestinian", "Mod_Druze", "Mod_BedouinA", "Mod_BedouinB", "Mod_Jordanian", "Mod_Samaritan") and lcm >= 3.0:
                s_cm, e_cm = float(x["ancibd_start_cm"]), float(x["ancibd_end_cm"])
                if s_cm <= mid_cm <= e_cm:
                    arms_mod_lev.extend([(mid_cm - s_cm) / 100.0, (e_cm - mid_cm) / 100.0])

        arms_mj_cross = []
        for x in ext_by_cl[cid]:
            if x["cross_site"] == "1":
                s_cm, e_cm = float(x["start_cm"]), float(x["end_cm"])
                if s_cm <= mid_cm <= e_cm:
                    arms_mj_cross.extend([(mid_cm - s_cm) / 100.0, (e_cm - mid_cm) / 100.0])

        for label, arms, t1, t2 in [
            ("Levant_to_MJ", arms_mj, anc_ce, 1300.0),
            ("Levant_to_ModLevant", arms_mod_lev, anc_ce, 1970.0),
            ("CrossSite_MJ_to_MJ", arms_mj_cross, 1300.0, 1300.0),
        ]:
            gb = gamma_method_bounds(arms, t1, t2)
            gamma_rows.append(dict(
                cluster_id=cid, chrom=chrom, levant_id=cl["levant_id"], levant_era=cl["levant_era"],
                arm_set=label, **gb,
            ))

        tasks.append((
            cl, sorted(set(mj_hc_ids)), kg_all_eur_ids, kg_base_200_ids, kg_afr_set, kg_eas_set,
            hgdp_med_ids, hgdp_afr_idx, hgdp_eas_idx, hgdp_pop_by_id, str(work_s2)
        ))

    write_tsv(OUT / "stage2_gamma_recombination_bounds.tsv", gamma_rows)

    print(f"Stage 2B: running dual-panel GEVA (1000G Phase 3 + Sanger HGDP 30x) across {len(tasks)} loci...", flush=True)
    all_snps, all_ages, all_reps, all_muts = [], [], list(ctrl_reps), []
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:
        for cid, dt, n_cons, n_kg_c, n_kg_sel, n_hg_c, n_hg_sel, snps, ages, reps, muts in ex.map(process_one_locus, tasks):
            all_snps.extend(snps)
            all_ages.extend(ages)
            all_reps.extend(reps)
            all_muts.extend(muts)
            print(f"  {cid:22s} done in {dt:5.1f}s | cons={n_cons:4d} 1000G_oh1={n_kg_c:2d}(sel={n_kg_sel}) HGDP_oh1={n_hg_c:2d}(sel={n_hg_sel}) geva_rows={len(ages):3d}", flush=True)

    write_tsv(OUT / "stage2_candidate_tag_snps.tsv", all_snps,
              list(all_snps[0].keys()) if all_snps else ["cluster_id", "panel", "chrom", "pos_bp"])
    write_tsv(OUT / "stage2_geva_ages.tsv", all_ages,
              list(all_ages[0].keys()) if all_ages else ["cluster_id", "panel", "chrom", "pos_bp", "clock"])
    write_tsv(OUT / "stage2_geva_repeatability.tsv", all_reps,
              ["cluster_id", "panel", "run_tag", "pos_bp", "ne", "seed", "sites_sha256", "pairs_sha256", "exact_match"])
    write_tsv(OUT / "stage2_hgdp_core_mutations.tsv", all_muts,
              list(all_muts[0].keys()) if all_muts else ["cluster_id", "chrom", "n_hgdp_dip_carriers"])

    shutil.rmtree(work_s2, ignore_errors=True)
    print(f"\n=== STAGE 2 COMPLETE in {time.monotonic() - t_start:.1f}s ===", flush=True)
    print(f"Tag SNPs logged: {len(all_snps)} | GEVA age rows: {len(all_ages)} | Repeatability checks: {len(all_reps)} | HGDP core-mut loci: {len(all_muts)}", flush=True)


if __name__ == "__main__":
    main()
