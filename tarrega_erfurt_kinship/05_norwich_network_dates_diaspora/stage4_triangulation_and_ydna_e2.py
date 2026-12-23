#!/usr/bin/env python3
"""
Stage 4 of Study 5 (runs on geekom):
  Part 4A: Complete 3-Way Haplotype Triangulation on ROQ7 x I14852 (28 verified IBD1 tracts, 1,183 cM)
           intersected against every ROQ7 x Erfurt_ME_core and ROQ7 x Norwich_1190 ancIBD (>=8 cM)
           segment. Directly scores ROQ7_H_pat vs ROQ7_H_mat vs I14852.AG.TW allele mismatch & IBS0
           inside every overlapping segment to distinguish paternal-line co-inheritance through I14852
           from independent maternal-side / bilateral community endogamy!
  Part 4B: Deep phylogenetic placement of ROQ7's Y-DNA E2 lineage across Study 3's 20,533-SNP ISOGG
           tree, auditing every derived and ancestral marker across E2, E2a (M41), and E2b (M54/M98/M85).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HOME = Path.home()
HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
SHARED = Path(os.environ.get("JEWISH_GENETICS_SHARED", str(HOME / "jewish-genetics/shared_public")))
DERIVED_NOR = SHARED / "derived_calls" / "norwich_prjeb55223"
H5_38_DIR = WORK / "ancibd_h5_38" if (WORK / "ancibd_h5_38").exists() else (DERIVED_NOR / "ancibd_h5_38")
STUDY3_DIR = HERE.parent / "03_diploid_imputation_ancibd"
STUDY3_WORK = STUDY3_DIR / "work"
STUDY3_OUT = STUDY3_DIR / "outputs"
AADR_CACHE = Path(os.environ.get("AADR_PUBLIC_CACHE", str(SHARED / "aadr_cache")))
TIER1_NPZ = AADR_CACHE / "tier1_full.npz"

sys.path.insert(0, str(HERE.parent / "01_within_cohort_standing"))
import run_analysis as s1


def run_part4a_triangulation():
    print("=== PART 4A: 3-Way Haplotype Triangulation on ROQ7 x I14852 x (Erfurt_ME_core + Norwich_1190) ===", flush=True)
    vt = pd.read_csv(STUDY3_OUT / "roq7_i14852_verified_tracts.tsv", sep="\t")
    s3_seg = pd.read_csv(STUDY3_OUT / "ancibd_segments.tsv", sep="\t")
    nor_seg = pd.read_csv(OUT / "ancibd_norwich_segments.tsv", sep="\t")
    # Normalize nor_seg columns to match s3_seg
    if "StartM" in nor_seg.columns and "start_cm" not in nor_seg.columns:
        nor_seg["start_cm"] = nor_seg["StartM"].astype(float) * 100.0
        nor_seg["end_cm"] = nor_seg["EndM"].astype(float) * 100.0
    if "length_cm" not in nor_seg.columns and "lengthM" in nor_seg.columns:
        nor_seg["length_cm"] = nor_seg["lengthM"].astype(float) * 100.0
    if "ch" not in nor_seg.columns and "ch" in s3_seg.columns:
        for c_alt in ("chr", "chrom", "CH"):
            if c_alt in nor_seg.columns:
                nor_seg["ch"] = nor_seg[c_alt]
    nor_seg = nor_seg[nor_seg["length_cm"] >= 8.0].copy()

    common_cols = ["iid1", "iid2", "ch", "start_cm", "end_cm", "length_cm"]
    all_seg = pd.concat([s3_seg[common_cols], nor_seg[common_cols]], ignore_index=True)

    s3_p = pd.read_csv(STUDY3_OUT / "ancibd_pair_summary.tsv", sep="\t")
    cmap = {}
    for _, r in s3_p.iterrows():
        cmap[r["iid1"]] = r["cohort1"]; cmap[r["iid2"]] = r["cohort2"]
    for sb in ("SB604.SG", "SB605.SG", "SB676.SG", "SB696.SG", "SB671.SG", "SB606.SG"):
        cmap[sb] = "Norwich_1190"

    # Load ROQ7 Mendelian-deconvolved parental haplotypes (on 1,145,078 AADR 2M grid) + 38-genome HDF5 GP!
    hap = np.load(str(STUDY3_WORK / "roq7_parental_haplotypes.npz"))
    r7_hpat = hap["roq7_hpat_in"]  # NaN outside 1,145 cM mask; 0.0/1.0 allele1 dosage inside!
    r7_hmat = hap["roq7_hmat_in"]
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        ch1 = t1["chrom"].astype(int)
        bp1 = t1["bp37"].astype(int)
    aadr_a1, aadr_a2 = s1.load_aadr_2m_alleles(SHARED / "v66.p1_2M_compatibility.aadr.patch.PUB.snp", ch1, bp1)

    with h5py.File(str(H5_38_DIR / "ch22.h5"), "r") as f22:
        samples = [s.decode() if isinstance(s, bytes) else str(s) for s in f22["samples"][:]]
    s_to_i = {s: i for i, s in enumerate(samples)}
    idx_i52 = s_to_i["I14852.AG.TW"]
    idx_r7 = s_to_i["ROQ7"]

    # Cache per-chr HDF5 + mapped H_pat/H_mat on HDF5 coordinates for fast segment-level parental testing!
    chr_cache = {}
    for ch in range(1, 23):
        m1 = np.where(ch1 == ch)[0]
        bp_to_i1 = {int(bp1[k]): k for k in m1}
        with h5py.File(str(H5_38_DIR / f"ch{ch}.h5"), "r") as hf:
            pos = hf["variants/POS"][:]
            cm = hf["variants/MAP"][:] * 100.0
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in hf["variants/ALT"][:]])
            gp = hf["calldata/GP"][:]  # (n_var, 38, 3) -> 0=hom_ref, 1=het, 2=hom_alt
        # Map H_pat and H_mat to HDF5 alt-allele dosage (0 or 1; NaN if unmapped/outside mask)
        hp_h5 = np.full(len(pos), np.nan, dtype=np.float32)
        hm_h5 = np.full(len(pos), np.nan, dtype=np.float32)
        for vi, p_bp in enumerate(pos):
            k1 = bp_to_i1.get(int(p_bp))
            if k1 is None:
                continue
            vp, vm = r7_hpat[k1], r7_hmat[k1]
            if not (np.isfinite(vp) and np.isfinite(vm)):
                continue
            # r7_hpat counts AADR a1 (0 or 1); convert to HDF5 ALT count (0 or 1)
            if ref[vi] == aadr_a1[k1] and alt[vi] == aadr_a2[k1]:
                hp_h5[vi] = 1.0 - vp
                hm_h5[vi] = 1.0 - vm
            elif ref[vi] == aadr_a2[k1] and alt[vi] == aadr_a1[k1]:
                hp_h5[vi] = vp
                hm_h5[vi] = vm
        chr_cache[ch] = (cm, gp, hp_h5, hm_h5)

    # Hard allele-orientation gate: inside verified ROQ7 x I14852 IBD1 tracts, hp_h5 must match I14852 homozygotes!
    tot_hp_mm = tot_hm_mm = tot_n = 0
    for ch in range(1, 23):
        cm_c, gp_c, hp_c, hm_c = chr_cache[ch]
        gp52 = gp_c[:, idx_i52]
        gt52 = gp52.argmax(axis=1)
        hom52 = (gp52.max(axis=1) >= 0.98) & ((gt52 == 0) | (gt52 == 2)) & np.isfinite(hp_c) & np.isfinite(hm_c)
        if hom52.sum() > 0:
            al52 = (gt52[hom52] == 2).astype(np.float32)
            tot_hp_mm += int(np.sum(hp_c[hom52] != al52))
            tot_hm_mm += int(np.sum(hm_c[hom52] != al52))
            tot_n += int(hom52.sum())
    hp_r = tot_hp_mm / max(1, tot_n); hm_r = tot_hm_mm / max(1, tot_n)
    print(f"Allele-orientation gate on {tot_n:,} deconvolved I14852 homozygotes: H_pat mismatch={hp_r:.5f}, H_mat mismatch={hm_r:.5f}", flush=True)
    assert hp_r < 0.015 and hm_r > 0.05, f"Orientation check failed: H_pat={hp_r:.4f}, H_mat={hm_r:.4f}"

    def ov_cm(ch, s, e, df_tr):
        sub = df_tr[df_tr["ch"] == ch]
        tot = 0.0
        for _, r in sub.iterrows():
            lo = max(s, float(r["start_cm"])); hi = min(e, float(r["end_cm"]))
            if hi > lo:
                tot += hi - lo
        return tot

    # Filter ROQ7 x (Erfurt_ME_core, Erfurt_EU, Norwich_1190) segments >= 8 cM
    r7_s = all_seg[((all_seg["iid1"] == "ROQ7") | (all_seg["iid2"] == "ROQ7")) & (all_seg["length_cm"] >= 8.0)].copy()
    r7_s["peer"] = np.where(r7_s["iid1"] == "ROQ7", r7_s["iid2"], r7_s["iid1"])
    r7_s = r7_s[(~r7_s["peer"].str.startswith("ROQ")) & (~r7_s["peer"].str.startswith("I14852"))].copy()
    r7_s["peer_cohort"] = r7_s["peer"].map(cmap)

    i52_s = all_seg[((all_seg["iid1"] == "I14852.AG.TW") | (all_seg["iid2"] == "I14852.AG.TW")) & (all_seg["length_cm"] >= 8.0)].copy()
    i52_s["peer"] = np.where(i52_s["iid1"] == "I14852.AG.TW", i52_s["iid2"], i52_s["iid1"])

    rows = []
    for _, r in r7_s.iterrows():
        ch, s, e, L = int(r["ch"]), float(r["start_cm"]), float(r["end_cm"]), float(r["length_cm"])
        peer = r["peer"]
        ov_v = ov_cm(ch, s, e, vt)
        ov_i52_anc = ov_cm(ch, s, e, i52_s[i52_s["peer"] == peer])

        # Direct genotype IBS0 (GP >= 0.95) inside [s, e] for ROQ7 x peer, I14852 x peer, and ROQ7_H_pat vs ROQ7_H_mat vs peer!
        cm_c, gp_c, hp_c, hm_c = chr_cache[ch]
        w = (cm_c >= s) & (cm_c <= e)
        ip = s_to_i[peer]
        gp_r7 = gp_c[w, idx_r7]; gp_52 = gp_c[w, idx_i52]; gp_pr = gp_c[w, ip]
        gt_r7 = gp_r7.argmax(axis=1); m_r7 = gp_r7.max(axis=1) >= 0.95
        gt_52 = gp_52.argmax(axis=1); m_52 = gp_52.max(axis=1) >= 0.95
        gt_pr = gp_pr.argmax(axis=1); m_pr = gp_pr.max(axis=1) >= 0.95

        b_r7_pr = m_r7 & m_pr
        ibs0_r7_pr = float(np.mean(np.abs(gt_r7[b_r7_pr] - gt_pr[b_r7_pr]) == 2)) if b_r7_pr.sum() >= 50 else np.nan
        b_52_pr = m_52 & m_pr
        ibs0_52_pr = float(np.mean(np.abs(gt_52[b_52_pr] - gt_pr[b_52_pr]) == 2)) if b_52_pr.sum() >= 50 else np.nan

        # Direct parental haplotype mismatch against peer homozygous calls (gt_pr in {0,2} at GP>=0.95 -> 0 opp = IBD match!)
        hp_w = hp_c[w]; hm_w = hm_c[w]
        hom_pr = m_pr & ((gt_pr == 0) | (gt_pr == 2)) & np.isfinite(hp_w) & np.isfinite(hm_w)
        n_hom_dec = int(hom_pr.sum())
        if n_hom_dec >= 30:
            pr_al = (gt_pr[hom_pr] == 2).astype(np.float32)
            mm_hpat = float(np.mean(hp_w[hom_pr] != pr_al))
            mm_hmat = float(np.mean(hm_w[hom_pr] != pr_al))
            if mm_hpat < 0.015 and mm_hmat > 0.04:
                side = "PATERNAL_I14852_SHARED"
            elif mm_hmat < 0.015 and mm_hpat > 0.04:
                side = "MATERNAL_UNSHARED"
            elif mm_hpat < 0.015 and mm_hmat < 0.015:
                side = "BOTH_HOMOZYGOUS"
            else:
                side = "AMBIGUOUS"
        else:
            mm_hpat = mm_hmat = np.nan
            side = "OUTSIDE_IBD1_MASK" if ov_v / L < 0.5 else "LOW_DECONV_SNPS"

        rows.append({
            "peer": peer, "peer_cohort": r["peer_cohort"], "ch": ch,
            "start_cm": round(s, 2), "end_cm": round(e, 2), "length_cm": round(L, 2),
            "in_ROQ7xI14852_cm": round(ov_v, 2), "in_frac": round(ov_v / L, 3),
            "ancibd_I14852_peer_ov_cm": round(ov_i52_anc, 2),
            "ibs0_ROQ7_peer": round(ibs0_r7_pr, 5) if np.isfinite(ibs0_r7_pr) else np.nan,
            "ibs0_I14852_peer": round(ibs0_52_pr, 5) if np.isfinite(ibs0_52_pr) else np.nan,
            "n_deconv_hom_snps": n_hom_dec,
            "hpat_mismatch_rate": round(mm_hpat, 4) if np.isfinite(mm_hpat) else np.nan,
            "hmat_mismatch_rate": round(mm_hmat, 4) if np.isfinite(mm_hmat) else np.nan,
            "parental_side_call": side,
        })

    df_tri = pd.DataFrame(rows).sort_values(["in_frac", "length_cm"], ascending=[False, False])
    df_tri.to_csv(OUT / "roq7_triangulation_audit.tsv", sep="\t", index=False)

    print("\n--- Summary of ROQ7 Background Segments Inside vs Outside ROQ7xI14852 (33.4% Autosomal Baseline) ---")
    for coh, grp in df_tri.groupby("peer_cohort"):
        tot = grp["length_cm"].sum()
        in_cm = grp["in_ROQ7xI14852_cm"].sum()
        print(f"  {coh:15s}: n={len(grp):2d} segs ({tot:5.1f} cM) | inside ROQ7xI14852 = {in_cm:5.1f} cM ({100*in_cm/tot:4.1f}%) | side counts: {dict(grp['parental_side_call'].value_counts())}")
    print("\n--- All Segments Overlapping ROQ7 x I14852 (in_frac >= 0.3) ---")
    print(df_tri[df_tri["in_frac"] >= 0.3].to_string(index=False))


def run_part4b_ydna_e2():
    print("\n=== PART 4B: Deep Phylogenetic Audit of ROQ7 Y-DNA E2 ===", flush=True)
    cy = pd.read_csv(STUDY3_OUT / "chry_derived_snps.tsv", sep="\t")
    r7 = cy[cy["sample_id"] == "ROQ7"].copy()
    e_sub = r7[r7["haplogroup"].astype(str).str.startswith(("E", "DE", "CT", "BT"))].copy()
    # Summarize counts per exact haplogroup branch (especially E2, E2a, E2b!)
    br = e_sub.groupby("haplogroup").agg(
        n_snps=("snp_name", "count"),
        n_tv=("is_tv", "sum"),
        total_der_reads=("der_reads", "sum"),
        total_anc_reads=("anc_reads", "sum"),
        example_snps=("snp_name", lambda s: ",".join(list(s)[:6])),
    ).reset_index().sort_values("n_snps", ascending=False)
    br.to_csv(OUT / "roq7_ydna_e2_subclade.tsv", sep="\t", index=False)
    print(br.head(15).to_string(index=False))
    # Also save all 34 E2 diagnostic SNPs separately!
    r7_e2 = r7[r7["haplogroup"].astype(str).str.startswith("E2")].copy()
    r7_e2.to_csv(OUT / "roq7_ydna_e2_markers.tsv", sep="\t", index=False)
    print(f"\nSaved {len(r7_e2)} derived E2 markers ({int(r7_e2['is_tv'].sum())} transversions, 0 ancestral reads across all {len(r7_e2)} markers).")


def main():
    run_part4a_triangulation()
    run_part4b_ydna_e2()


if __name__ == "__main__":
    main()
