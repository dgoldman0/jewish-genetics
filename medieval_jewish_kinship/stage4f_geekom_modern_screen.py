#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4f (geekom step):
Reconstructs homozygote-pinned diploid GP>=0.99 founder haplotypes for 9 verified
single-copy medieval hubs (Stage 4e multi-site/multi-carrier hubs + Stage 4d chr9
anchor), screens all 1,774 public Behar et al. (2013) modern Jewish & West Eurasian
genomes (khazar3 GRCh37 PLINK panel, strictly strand-checked non-ambiguous SNPs),
maps 1 Mb flanking IBS0 breakpoints of every Behar carrier hit against individual
medieval founders, and exports compact padded pinned tables for local GH272 + 1000G
screening.

Runs on `geekom` using read-only public caches only (~15 s, <= 2 GB RAM).
Outputs (under work/stage4f/ on geekom, then rsynced locally):
  - work/stage4f/behar_hub_carriers.tsv
  - work/stage4f/behar_hub_af_qc.tsv
  - work/stage4f/behar_flank_1mb.tsv
  - work/stage4f/pinned_9hubs_padded.tsv.gz
"""
from __future__ import annotations

import gzip
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4f"
WORK.mkdir(parents=True, exist_ok=True)

TE32_DIR = HOME / "jewish-genetics" / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd" / "work" / "ancibd_h5"
S4D_DIR = HERE / "work" / "stage4d" / "imputed_npz"
AADR_SNP = HOME / "jewish-genetics" / "shared_public" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
KH_PREF = HOME / "jewish-genetics" / "shared_public" / "khazar3_1-22_maf0.01mind0.035geno0.005"
KH_META = HOME / "jewish-genetics" / "shared_public" / "khazar3_public_samples.tsv"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIG = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

# (hub_id, chrom, start_bp, end_bp, span_cm, core_imputed_list, label)
HUBS = [
    ("H_chr4p_A", 4, 8_380_857, 14_904_620, 9.19,
     ["I14741.AG.TW", "I14903.AG", "ROQ7"], "chr4p Homolog A (I14741+I14903+ROQ7; +I13865)"),
    ("H_chr4p_B", 4, 11_285_331, 15_958_951, 5.88,
     ["I14903.AG", "ROQ2", "I13861.AG"], "chr4p Homolog B 3-site (I14903+ROQ2+I13861+SB676)"),
    ("H_chr4p_D", 4, 19_835_226, 29_423_741, 13.61,
     ["I14851.AG", "ROQ1", "ROQ4"], "chr4p Distal 5-carrier core (I14851+ROQ1+ROQ4; +I13861/65)"),
    ("H_chr9_anchor", 9, 82_120_667, 88_700_000, 8.92,
     ["I12991.AG", "I14904.AG", "I13869.AG"], "chr9 Stage 4d anchor (I12991 Slovakia+Erfurt-EU)"),
    ("H_chr10", 10, 79_258_451, 92_472_343, 16.40,
     ["I13862.AG", "I14738.AG", "ROQ4"], "chr10 Stage 3c benchmark (I13862+I14738+ROQ4)"),
    ("H_chr12", 12, 83_437_183, 94_194_922, 8.62,
     ["I14852.AG.TW", "ROQ4", "ROQ7"], "chr12 3-site hub (I14852+ROQ4+ROQ7+SB676)"),
    ("H_chr14", 14, 43_929_782, 58_046_193, 14.16,
     ["I13863.AG.TW", "ROQ7", "I14851.AG"], "chr14 Stage 4e hidden trio (I13863+ROQ7+I14851)"),
    ("H_chr18_MEEU", 18, 69_972_562, 72_202_263, 6.24,
     ["I13861.AG", "I13865.AG", "I14739.AG", "I14903.AG", "I14897.AG.TW"],
     "chr18q 5-carrier ME+EU core (quartet+I14897)"),
    ("H_chr22_Erf", 22, 27_429_111, 39_346_452, 18.81,
     ["I13862.AG", "I13866.AG", "I14847.AG"], "chr22 Erfurt-EU 18.8 cM trio (I13862+I13866+I14847)"),
]


def read_bed_snps(bed_path: Path, n_samples: int, snp_indices: np.ndarray) -> np.ndarray:
    """Read selected SNP rows from SNP-major PLINK .bed into (n_snps, n_samples) uint8:
    0=hom A1/A1, 1=het A1/A2, 2=hom A2/A2, 3=missing.
    PLINK 2-bit codes: 00->hom A1 (0), 01->missing (3), 10->het (1), 11->hom A2 (2).
    """
    bytes_per_snp = (n_samples + 3) // 4
    lut = np.array([0, 3, 1, 2], dtype=np.uint8)
    out = np.empty((len(snp_indices), n_samples), dtype=np.uint8)
    with open(bed_path, "rb") as f:
        magic = f.read(3)
        assert magic == b"\x6c\x1b\x01", f"Bad PLINK magic: {magic!r}"
        for k, s_idx in enumerate(snp_indices):
            f.seek(3 + int(s_idx) * bytes_per_snp)
            raw = np.frombuffer(f.read(bytes_per_snp), dtype=np.uint8)
            g = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            g[0::4] = lut[raw & 3]
            g[1::4] = lut[(raw >> 2) & 3]
            g[2::4] = lut[(raw >> 4) & 3]
            g[3::4] = lut[(raw >> 6) & 3]
            out[k] = g[:n_samples]
    return out


def longest_compat_span_cm(cms: np.ndarray, inc_mat: np.ndarray, cal_mat: np.ndarray,
                           max_err: int = 1, min_snps: int = 100) -> tuple[np.ndarray, np.ndarray]:
    """Two-pointer longest contiguous genetic span (cM) with <= max_err incompatibilities
    and >= min_snps called pinned SNPs, for each sample column in (M, N)."""
    M, N = inc_mat.shape
    best_cm = np.zeros(N, dtype=np.float32)
    best_n = np.zeros(N, dtype=np.int32)
    for j in range(N):
        cal_idx = np.flatnonzero(cal_mat[:, j])
        if cal_idx.size < min_snps:
            continue
        c_cm = cms[cal_idx]
        c_inc = inc_mat[cal_idx, j]
        l = 0
        errs = 0
        b_cm = 0.0
        b_n = 0
        for r in range(cal_idx.size):
            if c_inc[r]:
                errs += 1
            while errs > max_err:
                if c_inc[l]:
                    errs -= 1
                l += 1
            cnt = r - l + 1
            if cnt >= min_snps:
                span = float(c_cm[r] - c_cm[l])
                if span > b_cm:
                    b_cm = span
                    b_n = cnt
        best_cm[j] = b_cm
        best_n[j] = b_n
    return best_cm, best_n


def match_strand_code(ref: str, alt: str, a1: str, a2: str) -> int:
    """Return +1 if A1==REF, A2==ALT (direct or complement), -1 if A1==ALT, A2==REF, 0 if ambiguous/mismatch."""
    if (ref, alt) in AMBIG or (a1, a2) in AMBIG:
        return 0
    if (a1 == ref and a2 == alt) or (COMP.get(a1) == ref and COMP.get(a2) == alt):
        return 1
    if (a1 == alt and a2 == ref) or (COMP.get(a1) == alt and COMP.get(a2) == ref):
        return -1
    return 0


def load_aadr_alleles(needed_chroms: set[int], pad_ranges: dict[int, list[tuple[int, int]]]) -> dict[tuple[int, int], tuple[str, str]]:
    res: dict[tuple[int, int], tuple[str, str]] = {}
    with open(AADR_SNP) as f:
        for ln in f:
            p = ln.split()
            if len(p) < 6:
                continue
            ch_s = p[1]
            if not ch_s.isdigit():
                continue
            ch = int(ch_s)
            if ch not in needed_chroms:
                continue
            bp = int(p[3])
            for lo, hi in pad_ranges[ch]:
                if lo <= bp <= hi:
                    res[(ch, bp)] = (p[4].upper(), p[5].upper())
                    break
    return res


def main() -> None:
    meta = pd.read_csv(KH_META, sep="\t")
    n_kh = len(meta)
    bim = pd.read_csv(f"{KH_PREF}.bim", sep=r"\s+", header=None,
                      names=["chrom", "rsid", "cm_b", "bp", "a1", "a2"])
    bim["snp_idx"] = np.arange(len(bim), dtype=np.int64)

    # Compute chromosome offset for Stage 4d flat gp array (for I12991.AG on chr9)
    off9 = sum(h5py.File(str(TE32_DIR / f"ch{c}.h5"), "r")["variants/POS"].shape[0] for c in range(1, 9))

    needed_chroms = sorted({h[1] for h in HUBS})
    pad_ranges: dict[int, list[tuple[int, int]]] = {c: [] for c in needed_chroms}
    for _, ch, lo, hi, _, _, _ in HUBS:
        pad_ranges[ch].append((max(1, lo - 4_000_000), hi + 4_000_000))
    aadr_al = load_aadr_alleles(set(needed_chroms), pad_ranges)

    # Load h5 by chromosome once
    chr_data = {}
    for ch in needed_chroms:
        with h5py.File(str(TE32_DIR / f"ch{ch}.h5"), "r") as sf:
            s32 = [x.decode() if isinstance(x, bytes) else str(x) for x in sf["samples"][:]]
            pos = sf["variants/POS"][:].astype(np.int64)
            vmap = sf["variants/MAP"][:].astype(np.float64)
            af = sf["variants/AF_ALL"][:].astype(np.float64)
            ref = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/REF"][:]])
            alt = np.array([x.decode().upper() if isinstance(x, bytes) else str(x).upper() for x in sf["variants/ALT"][:]])
            gp32 = sf["calldata/GP"][:]
        cm = vmap * 100.0 if vmap.max() < 20.0 else vmap
        gp_map = {sid: gp32[:, j, :] for j, sid in enumerate(s32)}
        if ch == 9:
            with np.load(str(S4D_DIR / "I12991.AG.npz")) as z:
                gp_map["I12991.AG"] = z["gp"][off9 : off9 + pos.size]
        chr_data[ch] = (pos, cm, af, ref, alt, gp_map)

    carrier_rows = []
    af_qc_rows = []
    flank_rows = []
    padded_out_rows = []

    for hub_id, ch, lo_bp, hi_bp, span_cm, core_ppl, desc in HUBS:
        pos, cm, af, ref, alt, gp_map = chr_data[ch]
        gs = [gp_map[p if p in gp_map else p[:-3]] for p in core_ppl]
        m_core = (pos >= lo_bp) & (pos <= hi_bp)
        has0 = np.zeros(pos.size, dtype=bool)
        has2 = np.zeros(pos.size, dtype=bool)
        for g in gs:
            has0 |= (g[:, 0] >= 0.99)
            has2 |= (g[:, 2] >= 0.99)
        # Strict single-copy pinned allele on H5 coding: 0=REF/REF, 2=ALT/ALT
        pin0 = m_core & has0 & (~has2)
        pin2 = m_core & has2 & (~has0)
        n_h5_pin = int((pin0 | pin2).sum())

        # Export padded (+/- 4 Mb) AADR-aligned alleles for local GH272 + 1000G audit
        m_pad = (pos >= max(1, lo_bp - 4_000_000)) & (pos <= hi_bp + 4_000_000)
        # Pick up to 3 representative founders (first 3 in core_ppl) for flank breakpoint checks
        f_names = core_ppl[:3]
        f_gps = gs[:3]
        for i in np.flatnonzero(m_pad):
            bp_i = int(pos[i])
            if (ch, bp_i) not in aadr_al:
                continue
            a1_aa, a2_aa = aadr_al[(ch, bp_i)]
            r_b, al_b = ref[i], alt[i]
            # H5: 0=REF/REF, 1=HET, 2=ALT/ALT -> AADR: 2=A1/A1, 1=HET, 0=A2/A2
            if a1_aa == r_b and a2_aa == al_b:
                flip_aa = True
            elif a1_aa == al_b and a2_aa == r_b:
                flip_aa = False
            else:
                continue
            h_code = -1
            if pin0[i]:
                h_code = 2 if flip_aa else 0
            elif pin2[i]:
                h_code = 0 if flip_aa else 2
            f_calls = []
            for fg in f_gps:
                if fg[i].max() < 0.99:
                    f_calls.append(3)
                else:
                    g_c = int(fg[i].argmax())
                    f_calls.append((2 - g_c) if flip_aa else g_c)
            padded_out_rows.append((
                hub_id, ch, bp_i, round(float(cm[i]), 4),
                int(lo_bp <= bp_i <= hi_bp), h_code,
                f_names[0], f_calls[0], f_names[1], f_calls[1], f_names[2], f_calls[2]
            ))

        # Now screen Behar 2013 (khazar3) on core + +/- 4 Mb padded SNPs
        bim_pad = bim[(bim["chrom"] == ch) & (bim["bp"] >= max(1, lo_bp - 4_000_000)) & (bim["bp"] <= hi_bp + 4_000_000)]
        h5_bp_to_i = {int(pos[i]): int(i) for i in np.flatnonzero(m_pad)}
        matched_snps = []  # (bim_snp_idx, h5_i, bp, cm, in_core, pin_h5_code, sign)
        for r in bim_pad.itertuples(index=False):
            bp_v = int(r.bp)
            if bp_v not in h5_bp_to_i:
                continue
            hi_i = h5_bp_to_i[bp_v]
            sign = match_strand_code(ref[hi_i], alt[hi_i], str(r.a1).upper(), str(r.a2).upper())
            if sign == 0:
                continue
            p_code = 0 if pin0[hi_i] else (2 if pin2[hi_i] else -1)
            matched_snps.append((int(r.snp_idx), hi_i, bp_v, float(cm[hi_i]), int(lo_bp <= bp_v <= hi_bp), p_code, sign))

        snp_idx_arr = np.array([x[0] for x in matched_snps], dtype=np.int64)
        bed_g = read_bed_snps(Path(f"{KH_PREF}.bed"), n_kh, snp_idx_arr)  # (M_pad, n_kh): 0=A1/A1, 1=het, 2=A2/A2, 3=miss
        # Convert bed_g to H5 ALT dosage (0=REF/REF, 1=het, 2=ALT/ALT, 3=miss):
        # if sign == +1: A1=REF, A2=ALT -> bed_g ALREADY equals H5 ALT dosage!
        # if sign == -1: A1=ALT, A2=REF -> flip 0<->2!
        signs = np.array([x[6] for x in matched_snps], dtype=np.int8)
        kh_h5 = bed_g.copy()
        fl = signs == -1
        kh_h5[fl] = np.where(bed_g[fl] == 0, 2, np.where(bed_g[fl] == 2, 0, bed_g[fl]))

        # QC: verify allele frequency correlation between Behar Eur/Med/Jew and H5 AF_ALL
        eur_mask = meta["broad_group"].isin(["Mediterranean_West_Europe", "East_Central_North_Europe", "Ashkenazi_Jewish", "Sephardic_Italian_Jewish"]).values
        sub_eur = kh_h5[:, eur_mask]
        valid_e = sub_eur <= 2
        kh_af = np.where(valid_e, sub_eur, 0).sum(axis=1) / np.maximum(1, 2 * valid_e.sum(axis=1))
        h5_af = np.array([af[x[1]] for x in matched_snps])
        af_corr = float(np.corrcoef(kh_af, h5_af)[0, 1])

        # Core pinned screen across all 1,774 Behar samples
        core_pin_mask = np.array([(x[4] == 1 and x[5] in (0, 2)) for x in matched_snps], dtype=bool)
        n_kh_pin = int(core_pin_mask.sum())
        pin_vals = np.array([x[5] for x in matched_snps], dtype=np.int8)[core_pin_mask]  # 0 or 2
        pin_cms = np.array([x[3] for x in matched_snps], dtype=np.float64)[core_pin_mask]
        g_core = kh_h5[core_pin_mask, :]  # (n_kh_pin, n_kh)
        cal = g_core <= 2
        inc = ((pin_vals[:, None] == 0) & (g_core == 2)) | ((pin_vals[:, None] == 2) & (g_core == 0))
        n_cal = cal.sum(axis=0)
        n_inc = inc.sum(axis=0)
        rates = n_inc / np.maximum(1, n_cal)
        sub_cm, sub_n = longest_compat_span_cm(pin_cms, inc, cal, max_err=1, min_snps=100)

        af_qc_rows.append({
            "hub_id": hub_id, "chrom": ch, "start_bp": lo_bp, "end_bp": hi_bp, "span_cm": span_cm,
            "n_h5_pinned": n_h5_pin, "n_kh_pad_matched": len(matched_snps),
            "n_kh_core_pinned": n_kh_pin, "af_corr_h5_vs_behar": round(af_corr, 5),
            "n_behar_lt_001": int((rates < 0.01).sum()),
            "n_behar_sub5cm": int((sub_cm >= 5.0).sum()),
            "min_behar_rate": round(float(rates.min()), 5),
            "median_behar_rate": round(float(np.median(rates)), 5),
        })

        for j in range(n_kh):
            carrier_rows.append({
                "hub_id": hub_id,
                "sample_id": str(meta.loc[j, "orig_id"]),
                "fine_pop": str(meta.loc[j, "fine_pop"]),
                "broad_group": str(meta.loc[j, "broad_group"]),
                "n_called": int(n_cal[j]),
                "n_incomp": int(n_inc[j]),
                "incomp_rate": round(float(rates[j]), 5),
                "max_compat_cm": round(float(sub_cm[j]), 2),
                "max_compat_snps": int(sub_n[j]),
            })

        # For every Behar full-core hit (<1%) OR >=5.5 cM sub-tract hit in any Jewish group, compute 1 Mb flanks
        is_jew = meta["broad_group"].str.contains("Jew|Samaritan", case=False, na=False).values
        hit_js = np.flatnonzero((rates < 0.01) | (is_jew & (sub_cm >= 5.5)))
        if hit_js.size > 0:
            bps_m = np.array([x[2] for x in matched_snps], dtype=np.int64)
            h5_is = np.array([x[1] for x in matched_snps], dtype=np.int64)
            f_h5_calls = []
            for fg in f_gps:
                fc = np.where(fg[h5_is].max(1) >= 0.99, fg[h5_is].argmax(1), 3).astype(np.uint8)
                f_h5_calls.append(fc)
            mb_lo = int(max(0, (lo_bp - 4_000_000) // 1_000_000))
            mb_hi = int((hi_bp + 4_000_000) // 1_000_000)
            for j in hit_js:
                gj = kh_h5[:, j]
                for mb in range(mb_lo, mb_hi + 1):
                    mb_m = (bps_m >= mb * 1_000_000) & (bps_m < (mb + 1) * 1_000_000)
                    if not mb_m.any():
                        continue
                    rec = {
                        "hub_id": hub_id, "sample_id": str(meta.loc[j, "orig_id"]),
                        "fine_pop": str(meta.loc[j, "fine_pop"]), "broad_group": str(meta.loc[j, "broad_group"]),
                        "mb_start": mb, "in_core_mb": int((mb + 1) * 1_000_000 > lo_bp and mb * 1_000_000 < hi_bp),
                    }
                    for fi, fname in enumerate(f_names):
                        fc = f_h5_calls[fi]
                        both = mb_m & (gj <= 2) & (fc <= 2)
                        opp = both & (((gj == 0) & (fc == 2)) | ((gj == 2) & (fc == 0)))
                        rec[f"f{fi+1}_id"] = fname
                        rec[f"f{fi+1}_opp"] = int(opp.sum())
                        rec[f"f{fi+1}_n"] = int(both.sum())
                    flank_rows.append(rec)

        print(f"  {hub_id:14s}: H5_pin={n_h5_pin:4d}, Behar_pin={n_kh_pin:4d}, AF_r={af_corr:.4f}, hits(<1%)={int((rates<0.01).sum()):3d}, med={np.median(rates):.4f}")

    pd.DataFrame(carrier_rows).to_csv(WORK / "behar_hub_carriers.tsv", sep="\t", index=False)
    pd.DataFrame(af_qc_rows).to_csv(WORK / "behar_hub_af_qc.tsv", sep="\t", index=False)
    pd.DataFrame(flank_rows).to_csv(WORK / "behar_flank_1mb.tsv", sep="\t", index=False)
    with gzip.open(WORK / "pinned_9hubs_padded.tsv.gz", "wt", encoding="utf-8") as gz:
        gz.write("hub_id\tchrom\tbp37\tcm\tin_core\th_aadr\tf1_id\tf1_aadr\tf2_id\tf2_aadr\tf3_id\tf3_aadr\n")
        for row in padded_out_rows:
            gz.write("\t".join(map(str, row)) + "\n")
    print(f"Done: {len(carrier_rows)} Behar carrier rows, {len(flank_rows)} 1Mb flank rows, {len(padded_out_rows)} padded sites.")


if __name__ == "__main__":
    main()
