#!/usr/bin/env python3
"""Step 4: Screen all PASS ancient/historical Mediterranean, Iberian, French,
North African, Levantine, Aegean/Anatolian, and Medieval Jewish AADR v66.p1 2M
genomes against the verified phased Tarrega diaspora haplotypes on chr1, chr2,
chr3, and chr7.

Runs on geekom using strictly public AADR v66.p1 2M.geno.zst.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

HOME = Path.home()
AADR_DIR = HOME / "adna-cross-site-kinship/02_pacific/work"
GENO_ZST = AADR_DIR / "2M.geno.zst"
SNP_PUB = AADR_DIR / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
IND_PUB = AADR_DIR / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
ANNO_PUB = AADR_DIR / "v66.p1_1240K.aadr.PUB.anno"

TARGET_COUNTRIES = {
    "Spain": "Iberia", "Portugal": "Iberia", "Gibraltar": "Iberia",
    "France": "France",
    "Italy": "Italy", "Malta": "Italy",
    "Morocco": "North_Africa", "Algeria": "North_Africa", "Tunisia": "North_Africa",
    "Libya": "North_Africa", "Canary Islands": "Canary_Islands",
    "Israel": "Levant_Egypt", "Lebanon": "Levant_Egypt", "Syria": "Levant_Egypt",
    "Jordan": "Levant_Egypt", "Egypt": "Levant_Egypt", "Palestine": "Levant_Egypt",
    "Greece": "Aegean_Anatolia", "Turkey": "Aegean_Anatolia", "Cyprus": "Aegean_Anatolia",
}

LOCI_SPECS = [
    ("L1_chr2q37_HG01191", "L1_chr2q37_HG01191", 2, 237_577_306, 240_217_116),
    ("L2a_chr1q31_HG01174", "L2a_chr1q31_HG01174", 1, 187_750_000, 194_220_000),
    ("L2c_chr1q31_HG01311", "L2c_chr1q31_HG01311", 1, 183_802_970, 201_078_813),
    ("L3_chr3q11_HG01979_core", "L3_chr3q11_HG01979", 3, 93_973_213, 103_300_000),
    ("L4_chr7q31_HG01136_core", "L4_chr7q31_HG01136", 7, 123_000_000, 130_500_000),
]


def dec(x) -> str:
    return x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)


def select_ancient_roster() -> tuple[int, list[dict]]:
    ind_to_idx = {}
    n_ind = 0
    with IND_PUB.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if p:
                ind_to_idx[p[0]] = idx
                n_ind += 1

    best_by_mid: dict[str, dict] = {}
    with ANNO_PUB.open(encoding="utf-8-sig", errors="replace") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        cols = rdr.fieldnames
        c_gid = cols[0]
        c_mid = next(c for c in cols if c.strip() in ("Individual ID", "Master ID"))
        c_date = next(c for c in cols if "Date mean in BP" in c)
        c_grp = next(c for c in cols if c.strip() == "Group ID")
        c_loc = next(c for c in cols if c.strip() == "Locality")
        c_cnt = next(c for c in cols if c.strip() == "Political Entity")
        c_snps = next(c for c in cols if "1240k snpset" in c)
        c_assess = next(c for c in cols if c.strip() == "ASSESSMENT")

        for row in rdr:
            gid = row[c_gid].strip()
            if gid not in ind_to_idx or "pass" not in row[c_assess].lower():
                continue
            try:
                bp_age = float(row[c_date])
                snps = int(float(row[c_snps]))
            except Exception:
                continue
            if bp_age <= 0 or snps < 100_000:
                continue
            cnt = row[c_cnt].strip()
            grp = row[c_grp].strip()
            loc = row[c_loc].strip()
            is_med_jew = ("Erfurt" in grp) or ("Norwich" in grp) or ("Jewish" in grp)
            if not is_med_jew and cnt not in TARGET_COUNTRIES:
                continue
            region = "Medieval_Jewish_Ref" if is_med_jew else TARGET_COUNTRIES[cnt]
            mid = row[c_mid].strip()
            year_ce = int(round(1950 - bp_age))
            rec = {
                "ind_idx": ind_to_idx[gid], "gid": gid, "mid": mid,
                "region": region, "country": cnt, "group_id": grp,
                "locality": loc, "year_ce": year_ce, "snps_1240k": snps,
            }
            prev = best_by_mid.get(mid)
            if prev is None or snps > prev["snps_1240k"]:
                best_by_mid[mid] = rec

    roster = sorted(best_by_mid.values(), key=lambda x: x["ind_idx"])
    return n_ind, roster


def score_ancient_against_hap(g_core: np.ndarray, hap_core: np.ndarray, af_core: np.ndarray,
                              tv_core: np.ndarray, bg_mm_all: float, bg_mm_tv: float) -> dict:
    """Score AADR genotype vector g_core in {0=ALT/ALT, 1=HET, 2=REF/REF, 3=missing}
    against phased haplotype hap_core in {0=REF, 1=ALT}."""
    ok = g_core < 3
    n_all = int(ok.sum())
    if n_all < 100:
        return None
    g = g_core[ok]
    h = hap_core[ok]
    q = af_core[ok]
    tv = tv_core[ok]

    # Convert AADR g (2=REF/REF -> 0 ALT; 1=HET -> 1 ALT; 0=ALT/ALT -> 2 ALT)
    alt_dos = 2 - g
    # Expected mismatch against phased allele h in {0,1}:
    # alt_dos==1 -> 0.5; alt_dos==0 (REF/REF) -> 0 if h==0 else 1; alt_dos==2 (ALT/ALT) -> 0 if h==1 else 1
    mm_vec = np.where(alt_dos == 1, 0.5, np.where((alt_dos == 2) == (h == 1), 0.0, 1.0))
    mm_all = float(mm_vec.mean())
    n_hom = int((alt_dos != 1).sum())
    opp_hom = int((((alt_dos == 0) & (h == 1)) | ((alt_dos == 2) & (h == 0))).sum())
    is_diploid = (n_hom / n_all) < 0.95

    # Transversions
    n_tv = int(tv.sum())
    mm_tv = float(mm_vec[tv].mean()) if n_tv >= 20 else np.nan
    opp_tv = int((((alt_dos[tv] == 0) & (h[tv] == 1)) | ((alt_dos[tv] == 2) & (h[tv] == 0))).sum()) if n_tv >= 20 else -1

    # Pure IBD1 LLR (handles both pseudo-haploid {0,2} and diploid {0,1,2} automatically!)
    eps = 0.01
    if is_diploid:
        # Diploid genotype likelihood given carrying haplotype allele h vs independent
        p_ind = np.where(alt_dos == 0, (1 - q) ** 2, np.where(alt_dos == 1, 2 * q * (1 - q), q ** 2))
        p_ind = (1 - eps) * p_ind + eps / 3.0
        p_ibd = np.where(
            h == 0,
            np.where(alt_dos == 0, 1 - q, np.where(alt_dos == 1, q, 0.0)),
            np.where(alt_dos == 0, 0.0, np.where(alt_dos == 1, 1 - q, q)),
        )
        p_ibd = (1 - eps) * p_ibd + eps / 3.0
    else:
        # Pseudo-haploid single read r in {0,1} = (alt_dos == 2)
        r = (alt_dos == 2).astype(np.int8)
        p_ind = np.where(r == 1, q, 1 - q)
        p_s = np.where(r == h, 1 - eps, eps)
        p_ibd = 0.5 * p_s + 0.5 * p_ind

    llr_all = float(np.sum(np.log(p_ibd / p_ind)))
    llr_tv = float(np.sum(np.log(p_ibd[tv] / p_ind[tv]))) if n_tv >= 20 else np.nan

    ratio_all = mm_all / max(bg_mm_all, 1e-4)
    ratio_tv = mm_tv / max(bg_mm_tv, 1e-4) if (not np.isnan(mm_tv) and bg_mm_tv > 0) else np.nan
    se_all = np.sqrt(bg_mm_all * (1 - bg_mm_all) / n_all)
    z_all = (bg_mm_all - mm_all) / max(se_all, 1e-6)
    return {
        "n_all": n_all, "n_tv": n_tv, "is_diploid": int(is_diploid),
        "opp_hom": opp_hom, "n_hom": n_hom, "opp_tv": opp_tv,
        "mm_all": round(mm_all, 4), "ratio_all": round(ratio_all, 4), "z_all": round(z_all, 2),
        "ratio_tv": round(ratio_tv, 4) if not np.isnan(ratio_tv) else np.nan,
        "llr_all": round(llr_all, 2), "llr_tv": round(llr_tv, 2) if not np.isnan(llr_tv) else np.nan,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    n_ind_total, roster = select_ancient_roster()
    reg_cnts = Counter(r["region"] for r in roster)
    print(f"Selected {len(roster)} PASS ancient Mediterranean/French/Jewish genomes (>=100k SNPs) out of {n_ind_total}:")
    for k, v in sorted(reg_cnts.items()):
        print(f"  {k:20s}: {v}")

    haps_z = np.load(args.work_dir / "candidate_phased_haps.npz", allow_pickle=True)

    # Parse 2M .snp file to map (chrom, bp) -> 2M index + alleles (for TV check & polarity verification!)
    locus_targets = {}  # (chr, bp) -> list of (spec_idx, local_i)
    spec_data = []
    for s_idx, (out_name, hkey, ch, lo, hi) in enumerate(LOCI_SPECS):
        pos = haps_z[f"{hkey}_pos"]
        ref = np.array([dec(x) for x in haps_z[f"{hkey}_ref"]])
        alt = np.array([dec(x) for x in haps_z[f"{hkey}_alt"]])
        hap = haps_z[f"{hkey}_hap"]
        af = haps_z[f"{hkey}_af"]
        tv = haps_z[f"{hkey}_tv"]
        m = (pos >= lo) & (pos <= hi)
        spec_data.append({
            "name": out_name, "chrom": ch, "lo": lo, "hi": hi,
            "pos": pos[m], "ref": ref[m], "alt": alt[m],
            "hap": hap[m], "af": af[m], "tv": tv[m],
            "map_2m": [],  # (snp_2m_idx, local_i, flip_aadr)
        })
        for li, bp in enumerate(pos[m]):
            locus_targets.setdefault((ch, int(bp)), []).append((s_idx, li))

    # Also collect ~1,500 chromosome-baseline SNPs on chr1, 2, 3, 7 outside the loci to calibrate per-sample baseline mismatch!
    bg_2m_idx = {ch: [] for ch in (1, 2, 3, 7)}
    bg_tv_flag = {ch: [] for ch in (1, 2, 3, 7)}
    n_snp_2m = 0
    tv_pairs = {("A", "C"), ("C", "A"), ("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}
    with SNP_PUB.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            n_snp_2m += 1
            if len(p) < 6:
                continue
            if p[1] not in ("1", "2", "3", "7"):
                continue
            ch = int(p[1])
            bp = int(p[3])
            a1, a2 = p[4], p[5]
            hits = locus_targets.get((ch, bp))
            if hits is not None:
                for s_idx, li in hits:
                    sd = spec_data[s_idx]
                    r_b, a_b = sd["ref"][li], sd["alt"][li]
                    if a1 == r_b and a2 == a_b:
                        sd["map_2m"].append((idx, li, False))
                    elif a1 == a_b and a2 == r_b:
                        sd["map_2m"].append((idx, li, True))
            else:
                # Sample baseline SNPs (every 20th outside locus windows)
                if idx % 20 == 0:
                    in_l = any(sd["chrom"] == ch and (sd["lo"] - 5_000_000) <= bp <= (sd["hi"] + 5_000_000) for sd in spec_data)
                    if not in_l:
                        bg_2m_idx[ch].append(idx)
                        bg_tv_flag[ch].append((a1, a2) in tv_pairs)

    print(f"Parsed {n_snp_2m:,} 2M SNPs in {time.time()-t0:.1f}s:")
    all_needed_2m = set()
    for sd in spec_data:
        n_flp = sum(x[2] for x in sd["map_2m"])
        print(f"  {sd['name']:26s}: {len(sd['map_2m']):4d}/{len(sd['pos']):4d} SNPs matched in 2M (flipped={n_flp})")
        for idx, _, _ in sd["map_2m"]:
            all_needed_2m.add(idx)
    for ch in (1, 2, 3, 7):
        bg_2m_idx[ch] = np.array(bg_2m_idx[ch], dtype=np.int32)
        bg_tv_flag[ch] = np.array(bg_tv_flag[ch], dtype=bool)
        all_needed_2m.update(bg_2m_idx[ch].tolist())

    sorted_needed = np.array(sorted(all_needed_2m), dtype=np.int32)
    idx_to_compact = {int(v): k for k, v in enumerate(sorted_needed)}
    print(f"Total compact 2M SNP slice size: {len(sorted_needed):,} SNPs")

    # Stream 2M.geno.zst once!
    t1 = time.time()
    roster_map = {r["ind_idx"]: pos_i for pos_i, r in enumerate(roster)}
    geno_mat = np.full((len(roster), len(sorted_needed)), 3, dtype=np.uint8)

    proc = subprocess.Popen(
        ["zstd", "-dc", str(GENO_ZST)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22,
    )
    hdr = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    assert hdr[0] == "TGENO" and int(hdr[1]) == n_ind_total and int(hdr[2]) == n_snp_2m
    rlen = (n_snp_2m + 3) // 4
    unpack = np.empty(rlen * 4, dtype=np.uint8)

    for i in range(n_ind_total):
        buf = proc.stdout.read(rlen)
        assert len(buf) == rlen
        rp = roster_map.get(i)
        if rp is None:
            continue
        b = np.frombuffer(buf, dtype=np.uint8)
        unpack[0::4] = (b >> 6) & 3
        unpack[1::4] = (b >> 4) & 3
        unpack[2::4] = (b >> 2) & 3
        unpack[3::4] = b & 3
        geno_mat[rp] = unpack[sorted_needed]
    proc.stdout.close()
    assert proc.wait() == 0
    print(f"Streamed {len(roster)} ancient genomes from 2M.geno.zst in {time.time()-t1:.1f}s")

    # Polarity verification using ancient Iberia/Italy allele frequencies vs 1000G EUR AF on L1!
    sd0 = spec_data[0]
    c_ix0 = np.array([idx_to_compact[x[0]] for x in sd0["map_2m"]], dtype=np.int32)
    li0 = np.array([x[1] for x in sd0["map_2m"]], dtype=np.int32)
    g0 = geno_mat[:, c_ix0]
    ok0 = g0 < 3
    aadr_alt_af = np.where(ok0, 2 - g0, 0).sum(axis=0) / np.maximum(ok0.sum(axis=0) * 2, 1)
    r_pol = float(np.corrcoef(aadr_alt_af, sd0["af"][li0])[0, 1])
    print(f"Polarity check: AADR 2M (2-g) ALT-AF vs 1000G EUR AF on L1 = {r_pol:.5f}")
    assert r_pol > 0.95, f"AADR 2M polarity error: r={r_pol}"

    # Estimate per-sample chromosome baseline mismatch against a random EUR-like haplotype (approximated analytically via 2*p*(1-p) or empirically against median of cohort!)
    # Even better: compute each ancient sample's exact mean heterozygosity-adjusted expected mismatch vs a random EUR haplotype on the SAME locus sites (using 1000G EUR AF q_i):
    # Actually, even cleaner AND exact: compute each ancient sample's empirical mismatch on the locus sites vs the mean of all 1000G EUR haplotypes, OR directly vs the locus haplotype's allele freq!
    # Wait: for a random European chromosome drawn from AF q_i, expected mismatch against ancient genotype g_i (alt_dos in {0,1,2}) is:
    #   if alt_dos == 0 (REF/REF): P(h_rand == 1) = q_i
    #   if alt_dos == 2 (ALT/ALT): P(h_rand == 0) = 1 - q_i
    #   if alt_dos == 1 (HET): 0.5
    # That analytical baseline uses the EXACT SAME locus SNPs (controlling for locus allele frequencies & SNP ascertainment automatically!) AND is exact!
    # Let's compute BOTH: (1) exact analytical EUR-AF expected mismatch on the same called SNPs, AND (2) exact IBD1 LLR (all + TV)!

    top_rows = []
    reg_summary_rows = []
    for sd in spec_data:
        c_ix = np.array([idx_to_compact[x[0]] for x in sd["map_2m"]], dtype=np.int32)
        li = np.array([x[1] for x in sd["map_2m"]], dtype=np.int32)
        flp = np.array([x[2] for x in sd["map_2m"]], dtype=bool)
        hap_c = sd["hap"][li]
        af_c = sd["af"][li]
        tv_c = sd["tv"][li]

        scored = []
        for rp, rec in enumerate(roster):
            g_raw = geno_mat[rp, c_ix].copy()
            if np.any(flp):
                g_raw[flp] = np.where(g_raw[flp] < 3, 2 - g_raw[flp], 3)
            ok = g_raw < 3
            if ok.sum() < 150:
                continue
            alt_dos = 2 - g_raw[ok]
            q_ok = af_c[ok]
            tv_ok = tv_c[ok]
            # Exact expected mismatch against a random 1000G EUR haplotype at these exact called SNPs
            exp_mm = np.where(alt_dos == 1, 0.5, np.where(alt_dos == 0, q_ok, 1.0 - q_ok))
            bg_all = float(exp_mm.mean())
            bg_tv = float(exp_mm[tv_ok].mean()) if tv_ok.sum() >= 20 else 0.25
            sc = score_ancient_against_hap(g_raw, hap_c, af_c, tv_c, bg_all, bg_tv)
            if sc is None:
                continue
            sc.update({
                "locus_id": sd["name"], "gid": rec["gid"], "mid": rec["mid"],
                "region": rec["region"], "country": rec["country"],
                "group_id": rec["group_id"], "locality": rec["locality"],
                "year_ce": rec["year_ce"], "snps_1240k": rec["snps_1240k"],
            })
            scored.append(sc)

        scored.sort(key=lambda x: -x["llr_all"])
        print(f"\n=== AADR MEDITERRANEAN SCREEN: {sd['name']} (n_scored={len(scored)} ancient genomes) ===")
        for rk, x in enumerate(scored[:20], 1):
            x["rank"] = rk
            top_rows.append(x)
            if rk <= 12:
                print(f"  #{rk:2d}: {x['gid']:18s} ({x['region']:15s}, {x['year_ce']:5d} CE, {x['group_id'][:28]:28s}) | "
                      f"n={x['n_all']:4d} (tv={x['n_tv']:3d}) | rat={x['ratio_all']:.3f} (Z={x['z_all']:+5.2f}, tv_rat={x['ratio_tv']}) | "
                      f"LLR={x['llr_all']:+7.2f} (TV={x['llr_tv']:+6.2f}) | dip={x['is_diploid']} opp={x['opp_hom']}/{x['n_hom']}")

        # Regional summary: count genomes with LLR_all >= 20 and ratio_all <= 0.65 and LLR_tv > 0
        for reg in sorted(set(x["region"] for x in scored)):
            sub = [x for x in scored if x["region"] == reg]
            hits = [x for x in sub if x["llr_all"] >= 20.0 and x["ratio_all"] <= 0.65 and (not np.isnan(x["llr_tv"]) and x["llr_tv"] > 0)]
            best = sub[0]
            reg_summary_rows.append({
                "locus_id": sd["name"], "region": reg, "n_scored": len(sub),
                "n_strong_hits": len(hits),
                "max_llr_all": best["llr_all"], "best_gid": best["gid"],
                "best_year_ce": best["year_ce"], "best_group": best["group_id"],
                "best_ratio_all": best["ratio_all"], "best_llr_tv": best["llr_tv"],
            })

    pd.DataFrame(top_rows).to_csv(args.out_dir / "aadr_mediterranean_top20_per_locus.tsv", sep="\t", index=False)
    pd.DataFrame(reg_summary_rows).to_csv(args.out_dir / "aadr_mediterranean_region_summary.tsv", sep="\t", index=False)
    print("\nSaved AADR Mediterranean screen to", args.out_dir)


if __name__ == "__main__":
    main()
