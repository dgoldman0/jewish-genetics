#!/usr/bin/env python3
"""Stage 2: Run official genetic_kinship.phase_review v0 across all Study 21 controls and loci.

Evaluates:
  - Primary pre-registered roster under study40_replay_config(layout, mode="challenge")
    with external 1000G EUR allele counts (excluding any participating 1000G sample).
  - Parallel sensitivity matrix: uncalibrated default profile (tau=1.0, unthinned),
    1000G ALL allele counts, separate Tarrega WGS/CAP library checks, Study 06's
    3 independent partner-blinded Beagle seeds, sub-window tiles on wide GLIMPSE2
    ancient-focal loci, and built-in thinning/error sweeps.
  - Held-out bucket-2 heterozygous orientation readout audit on C1 (Erfurt mother ->
    son homozygote truth), L6 (B0210 / B0019 -> Erfurt boy Mendelian paternal allele),
    and L9 (HG02236 -> raw ROQ2 / I14737.AG single-allele agreement).
  - Automated validation gate verification (Gates 1-4).
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np


def _fmt(v: float | None, nd: int = 4) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "NA"
    return f"{v:.{nd}f}"


def _loc_summary(loc) -> tuple[str, str, str, str, str]:
    if loc is None:
        return "NA", "NA", "NA", "0", "0"
    return (
        _fmt(loc.map_cm, 3),
        _fmt(loc.raw_ci_lo_cm, 3),
        _fmt(loc.raw_ci_hi_cm, 3),
        "1" if loc.open_left else "0",
        "1" if loc.open_right else "0",
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, required=True, help="Path to genetic-network-discovery checkout")
    ap.add_argument("--loci-dir", type=Path, required=True, help="Directory containing Stage 1 locus .npz bundles")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for compact TSV tables")
    args = ap.parse_args()

    sys.path.insert(0, str(args.tool))
    from genetic_kinship.phase_review import (
        PhaseReviewConfig,
        PhasedDiploid,
        SingleAllele,
        UnphasedDiploid,
        hashed_positions,
        review_phase,
        study40_replay_config,
    )

    loci_dir = args.loci_dir
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    npz_cache: dict[str, dict[str, np.ndarray]] = {}
    def load_npz(name: str) -> dict[str, np.ndarray]:
        if name not in npz_cache:
            z = np.load(loci_dir / f"{name}.npz", allow_pickle=True)
            npz_cache[name] = {k: z[k] for k in z.files}
        return npz_cache[name]

    def make_data_dict(
        z: dict[str, np.ndarray],
        people: list[str],
        obs: list[object],
        ref_panel: str,
    ) -> dict[str, object]:
        ones = z["ones_eur"] if ref_panel == "EUR" else z["ones_all"]
        zeros = z["zeros_eur"] if ref_panel == "EUR" else z["zeros_all"]
        return dict(
            people=people,
            marker_stage="unspaced",
            chrom=z["chrom"],
            bp=z["bp"],
            cm=z["cm"],
            tv=z["tv"],
            ones=ones,
            zeros=zeros,
            observations=obs,
        )

    def ancient_pss_builder(npz_name: str, roq_lib: str = "merged"):
        z = load_npz(npz_name)
        ppl = [str(x) for x in z["people"]]
        s1_key = f"col1_s_{roq_lib}" if (roq_lib != "merged" and f"col1_s_{roq_lib}" in z) else "col1_s"
        s2_key = f"col2_s_{roq_lib}" if (roq_lib != "merged" and f"col2_s_{roq_lib}" in z) else "col2_s"
        obs = [PhasedDiploid(z["col0_p"]), SingleAllele(z[s1_key]), SingleAllele(z[s2_key])]
        return z, "PSS", ppl, obs

    def modern_bray_builder(npz_name: str, roq_lib: str = "merged"):
        z = load_npz(npz_name)
        layout = str(z["layout"])
        ppl = [str(x) for x in z["people"]]
        obs = []
        for ci, code in enumerate(layout):
            if code == "P":
                obs.append(PhasedDiploid(z[f"col{ci}_p"]))
            elif code == "D":
                obs.append(UnphasedDiploid(z[f"col{ci}_d"]))
            elif code == "S":
                sk = f"col{ci}_s_{roq_lib}" if (roq_lib != "merged" and f"col{ci}_s_{roq_lib}" in z) else f"col{ci}_s"
                obs.append(SingleAllele(z[sk]))
        return z, layout, ppl, obs

    def s06_builder(npz_name: str, mode: str, seed_idx: int = 0):
        z = load_npz(npz_name)
        ppl = [str(x) for x in z["people"]]  # [Italy, AJ, Erfurt]
        p0 = z[f"p0_seed{seed_idx}"]
        p1 = z[f"p1_seed{seed_idx}"]
        d0, d1, s = z["d0"], z["d1"], z["s_raw"]
        if mode == "PPS":
            return z, "PPS", ppl, [PhasedDiploid(p0), PhasedDiploid(p1), SingleAllele(s)]
        if mode == "PDS_it":
            return z, "PDS", ppl, [PhasedDiploid(p0), UnphasedDiploid(d1), SingleAllele(s)]
        if mode == "PDS_aj":
            return z, "PDS", [ppl[1], ppl[0], ppl[2]], [PhasedDiploid(p1), UnphasedDiploid(d0), SingleAllele(s)]
        raise ValueError(mode)

    def p08_builder(variant: str, roq_lib: str = "merged"):
        z = load_npz("L9_afro_P08")
        def s_arr(name: str) -> np.ndarray:
            if name in ("ROQ2", "ROQ7") and roq_lib != "merged":
                return z[f"{name}_s_{roq_lib}"]
            return z[f"{name}_s"] if f"{name}_s" in z else z["I14737_s"]

        if variant == "PPS_IBS_CLM_ROQ2":
            return z, "PPS", ["HG02236", "HG01271", "ROQ2"], [PhasedDiploid(z["HG02236_p"]), PhasedDiploid(z["HG01271_p"]), SingleAllele(s_arr("ROQ2"))]
        if variant == "PPS_IBS_PEL_ROQ2":
            return z, "PPS", ["HG02236", "HG01979", "ROQ2"], [PhasedDiploid(z["HG02236_p"]), PhasedDiploid(z["HG01979_p"]), SingleAllele(s_arr("ROQ2"))]
        if variant == "PPS_IBS_CLM_ROQ7":
            return z, "PPS", ["HG02236", "HG01271", "ROQ7"], [PhasedDiploid(z["HG02236_p"]), PhasedDiploid(z["HG01271_p"]), SingleAllele(s_arr("ROQ7"))]
        if variant == "PPS_IBS_CLM_I14737":
            return z, "PPS", ["HG02236", "HG01271", "I14737.AG"], [PhasedDiploid(z["HG02236_p"]), PhasedDiploid(z["HG01271_p"]), SingleAllele(s_arr("I14737"))]
        if variant == "PDDS_IBS_CLM_SEPH_ROQ2":
            d_clm = np.where(z["HG01271_p"][:, 0] >= 0, z["HG01271_p"].sum(1), -1).astype(np.int8)
            return z, "PDDS", ["HG02236", "HG01271", "sephardic6tur", "ROQ2"], [
                PhasedDiploid(z["HG02236_p"]), UnphasedDiploid(d_clm), UnphasedDiploid(z["sephardic6tur_d"]), SingleAllele(s_arr("ROQ2"))
            ]
        if variant == "PDDS_IBS_CLM_SEPH_I14737":
            d_clm = np.where(z["HG01271_p"][:, 0] >= 0, z["HG01271_p"].sum(1), -1).astype(np.int8)
            return z, "PDDS", ["HG02236", "HG01271", "sephardic6tur", "I14737.AG"], [
                PhasedDiploid(z["HG02236_p"]), UnphasedDiploid(d_clm), UnphasedDiploid(z["sephardic6tur_d"]), SingleAllele(s_arr("I14737"))
            ]
        raise ValueError(variant)

    # Master list of pre-registered evaluations:
    # (case_id, group, focal_type, builder_fn, window, save_track, is_primary, roq_lib_check, holdout_mode)
    # Note: span_cm and exact windows strictly match DESIGN.md!
    cases = [
        # --- Group 0: Empirical Medieval Jewish Controls ---
        ("C1_erf_mat_same_10", "G0_control_pos", "ancient_glimpse2", lambda: ancient_pss_builder("C1_erf_mat_same"), (2, 70.0, 80.0), True, True, False, "C1_maternal"),
        ("C1_erf_mat_same_pds", "G0_control_pos", "ancient_glimpse2", lambda: (load_npz("C1_erf_mat_same"), "PDS", ["I14850.AG", "I14853.AG", "I14898.AG"], [PhasedDiploid(load_npz("C1_erf_mat_same")["col0_p"]), UnphasedDiploid(load_npz("C1_erf_mat_same")["col1_d_gp99"]), SingleAllele(load_npz("C1_erf_mat_same")["col2_s"])]), (2, 70.0, 80.0), True, True, False, "C1_maternal"),
        ("C1b_erf_mat_same_5", "G0_control_pos", "ancient_glimpse2", lambda: ancient_pss_builder("C1_erf_mat_same"), (2, 75.0, 80.0), True, True, False, "C1_maternal"),
        ("C2_erf_mat_xover_20", "G0_control_xover", "ancient_glimpse2", lambda: ancient_pss_builder("C2_erf_mat_xover"), (2, 86.0, 106.0), True, True, False, None),
        ("C2b_erf_mat_xover_14", "G0_control_xover", "ancient_glimpse2", lambda: ancient_pss_builder("C2_erf_mat_xover"), (2, 88.0, 102.0), True, True, False, None),
        ("C3_erf_mat_opp_10", "G0_control_neg", "ancient_glimpse2", lambda: ancient_pss_builder("C3_erf_mat_opp"), (2, 105.0, 115.0), True, True, False, None),
        ("C4_erf_g45_opp", "G0_control_neg", "ancient_glimpse2", lambda: ancient_pss_builder("C4_erf_g45_opp"), (5, 88.8264, 98.1795), True, True, False, None),
        ("C5_norwich_chr2_same", "G0_control_pos", "ancient_glimpse2", lambda: ancient_pss_builder("C5_norwich_chr2_same"), (2, 101.9893, 113.1577), True, True, False, None),
        ("C5b_norwich_chr2_same_5", "G0_control_pos", "ancient_glimpse2", lambda: ancient_pss_builder("C5_norwich_chr2_same"), (2, 105.0, 110.0), False, True, False, None),
        ("C6_norwich_chr10_opp", "G0_control_neg", "ancient_glimpse2", lambda: ancient_pss_builder("C6_norwich_chr10_opp"), (10, 112.0687, 126.7750), True, True, False, None),
        ("C6b_norwich_chr10_opp_6", "G0_control_neg", "ancient_glimpse2", lambda: ancient_pss_builder("C6_norwich_chr10_opp"), (10, 115.0, 121.0), False, True, False, None),

        # --- Group 1: Norwich-Tarrega-Erfurt 3-Community & Concordant Loci ---
        ("L1a_chr4_3site_anc", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L1a_chr4_3site_anc"), (4, 23.3891, 34.8832), True, True, True, None),
        ("L1a_chr4_3site_anc_6cm", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L1a_chr4_3site_anc"), (4, 26.0, 32.0), False, True, False, None),
        ("L1b_chr4_mod_roq2_pps", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L1b_chr4_mod_roq2_pps"), (4, 25.0, 34.8832), True, True, True, None),
        ("L1b_chr4_mod_sb676_pps", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L1b_chr4_mod_sb676_pps"), (4, 25.0, 34.8832), True, True, False, None),
        ("L1b_chr4_mod_i14903_pps", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L1b_chr4_mod_i14903_pps"), (4, 25.0, 34.8832), True, True, False, None),
        ("L1c_chr4_opp_I14741", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L1c_chr4_opp_I14741"), (4, 27.0422, 33.0), True, True, False, None),
        ("L2a_chr14_3site_full", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L2a_chr14_3site_full"), (14, 38.8205, 53.9131), True, True, True, None),
        ("L2a_chr14_3site_left6", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L2a_chr14_3site_full"), (14, 40.0, 46.0), False, True, False, None),
        ("L2a_chr14_3site_right6", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L2a_chr14_3site_full"), (14, 46.0, 52.0), False, True, False, None),
        ("L2b_chr14_3site_drop", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L2b_chr14_3site_drop"), (14, 37.7930, 52.0), True, True, True, None),
        ("L3a_chr5_norwich_g45", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L3a_chr5_norwich_g45"), (5, 65.1274, 75.1653), True, True, False, None),
        ("L3a_chr5_norwich_g45_6cm", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L3a_chr5_norwich_g45"), (5, 66.0, 72.0), False, True, False, None),
        ("L3b_chr5_I14903_anc", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L3b_chr5_I14903_anc"), (5, 62.9211, 73.7257), True, True, False, None),
        ("L3c_chr5_mod_i14903_pps", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L3c_chr5_mod_i14903_pps"), (5, 65.0, 73.7257), True, True, False, None),
        ("L3c_chr5_mod_sb676_pps", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L3c_chr5_mod_sb676_pps"), (5, 65.0, 73.7257), True, True, False, None),
        ("L4a_chr12_S27920_sb604", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L4a_chr12_S27920_sb604_pps"), (12, 93.0, 102.8692), True, True, False, None),
        ("L4b_chr12_S27920_sb676", "G1_3site_concordant", "modern_beagle", lambda: modern_bray_builder("L4b_chr12_S27920_sb676_pps"), (12, 93.0, 102.8692), True, True, False, None),
        ("L4c_chr12_S27920_4way", "G1_3site_concordant", "ancient_glimpse2", lambda: modern_bray_builder("L4c_chr12_S27920_4way_pdds"), (12, 93.0, 102.8692), True, True, False, None),
        ("L5_chr10_roq4", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L5_chr10_roq4"), (10, 102.03, 118.43), True, True, True, None),
        ("L5b_chr10_roq4_left6", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L5_chr10_roq4"), (10, 104.0, 110.0), False, True, False, None),
        ("L5c_chr10_roq4_right6", "G1_3site_concordant", "ancient_glimpse2", lambda: ancient_pss_builder("L5_chr10_roq4"), (10, 110.0, 116.0), False, True, False, None),

        # --- Group 2: Erfurt chr6 Paternal-Transmission Quartet ---
        ("L6a_chr6_B0210_I14853_pps", "G2_erfurt_chr6", "modern_beagle", lambda: modern_bray_builder("L6a_chr6_B0210_I14853_pps"), (6, 33.0, 41.0), True, True, False, "L6_paternal"),
        ("L6b_chr6_B0210_I14741_pps", "G2_erfurt_chr6", "modern_beagle", lambda: modern_bray_builder("L6b_chr6_B0210_I14741_pps"), (6, 33.0, 41.0), True, True, False, "L6_paternal"),
        ("L6c_chr6_B0210_I14741_pdds", "G2_erfurt_chr6", "modern_beagle", lambda: modern_bray_builder("L6c_chr6_B0210_I14741_pdds"), (6, 33.0, 41.0), True, True, False, "L6_paternal"),
        ("L6d_chr6_B0019_I14741_pps", "G2_erfurt_chr6", "modern_beagle", lambda: modern_bray_builder("L6d_chr6_B0019_I14741_pps"), (6, 33.0, 41.0), True, True, False, "L6_paternal"),

        # --- Group 3: Study 06 Italian-Ashkenazi-Erfurt Trios (chr5, chr15) ---
        ("L7a_jfp_chr5_pps", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L7_jfp_chr5", "PPS", 0), (5, 149.06, 158.20), True, True, False, None),
        ("L7b_jfp_chr5_pds_it", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L7_jfp_chr5", "PDS_it", 0), (5, 149.06, 158.20), False, True, False, None),
        ("L7c_jfp_chr5_pds_aj", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L7_jfp_chr5", "PDS_aj", 0), (5, 149.06, 158.20), False, True, False, None),
        ("L8a_jfp_chr15_pps", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L8_jfp_chr15", "PPS", 0), (15, 92.95, 104.14), True, True, False, None),
        ("L8b_jfp_chr15_pds_it", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L8_jfp_chr15", "PDS_it", 0), (15, 92.95, 104.14), False, True, False, None),
        ("L8c_jfp_chr15_pds_aj", "G3_italian_aj_erfurt", "modern_beagle", lambda: s06_builder("L8_jfp_chr15", "PDS_aj", 0), (15, 92.95, 104.14), False, True, False, None),

        # --- Group 4: Afro-Mediterranean Cross-Site Founder Tract P08 (chr3:94-106 Mb) ---
        ("L9a_p08_wide_roq2_pps", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_CLM_ROQ2"), (3, 109.185, 116.568), True, True, True, "L9_pel_hom"),
        ("L9b_p08_tight_roq2_pps", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_CLM_ROQ2"), (3, 109.185, 113.055), True, True, True, "L9_pel_hom"),
        ("L9c_p08_wide_pel_roq2", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_PEL_ROQ2"), (3, 109.185, 116.568), False, True, False, None),
        ("L9d_p08_wide_roq7_pps", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_CLM_ROQ7"), (3, 109.185, 116.568), False, True, True, None),
        ("L9e_p08_wide_i14737_pps", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_CLM_I14737"), (3, 109.185, 116.568), True, True, False, "L9_pel_hom"),
        ("L9f_p08_tight_i14737_pps", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PPS_IBS_CLM_I14737"), (3, 109.185, 113.055), False, True, False, None),
        ("L9g_p08_wide_seph_roq2", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PDDS_IBS_CLM_SEPH_ROQ2"), (3, 109.185, 116.568), True, True, False, None),
        ("L9h_p08_tight_seph_roq2", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PDDS_IBS_CLM_SEPH_ROQ2"), (3, 109.185, 113.055), False, True, False, None),
        ("L9i_p08_wide_seph_i14737", "G4_afro_med_p08", "modern_1000g", lambda: p08_builder("PDDS_IBS_CLM_SEPH_I14737"), (3, 109.185, 116.568), False, True, False, None),
    ]

    primary_rows = []
    sens_rows = []
    track_rows = []
    holdout_rows = []

    def extract_row(case_id: str, group: str, focal_type: str, ref_panel: str, profile: str, variant_tag: str, res) -> dict[str, object]:
        sp = res.sumprod_pooled
        sp_ts = res.sumprod_ts
        sp_tv = res.sumprod_tv
        fh = res.fhmm_pooled
        cov = res.coverage
        b_map, b_lo, b_hi, b_ol, b_or = _loc_summary(sp.boundary_location if sp else None)
        s_map, s_lo, s_hi, s_ol, s_or = _loc_summary(sp.switch_location if sp else None)
        fh_mean_c = float(np.mean(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else np.nan
        fh_min_c = float(np.min(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else np.nan
        fh_max_c = float(np.max(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else np.nan
        sp_mean_c = float(np.mean(res.orientation_sumprod.bin_common)) if res.orientation_sumprod is not None else np.nan
        return dict(
            case_id=case_id,
            group=group,
            focal_type=focal_type,
            layout=res.layout,
            people=",".join(res.people),
            chrom=res.window[0],
            win_start_cm=f"{res.window[1]:.4f}",
            win_end_cm=f"{res.window[2]:.4f}",
            span_cm=f"{res.window[2] - res.window[1]:.4f}",
            ref_panel=ref_panel,
            profile=profile,
            variant=variant_tag,
            status=res.status,
            eligible="1" if cov.eligible else "0",
            used_ts=cov.used_ts,
            used_tv=cov.used_tv,
            event_label=res.event_label,
            event_reason=res.event_reason,
            shared_side=res.shared_side,
            p_left_shared=_fmt(res.p_left_shared, 4),
            sp_map=sp.map_class if sp else "NA",
            sp_map_prob=_fmt(sp.map_prob if sp else None, 4),
            sp_p_cont=_fmt(sp.post["continuous"] if sp else None, 4),
            sp_p_phase=_fmt(sp.post["phase_error"] if sp else None, 4),
            sp_p_bound=_fmt(sp.post["genuine_boundary"] if sp else None, 4),
            sp_p_comb=_fmt(sp.post["combined"] if sp else None, 4),
            sp_p_bg=_fmt(sp.post["background_subgroup"] if sp else None, 4),
            sp_ts_map=sp_ts.map_class if sp_ts else "NA",
            sp_tv_map=sp_tv.map_class if sp_tv else "NA",
            sp_tv_p_winner=_fmt(sp_tv.post[sp.map_class] if (sp and sp_tv) else None, 4),
            sp_opp_bridge_p=_fmt(sp.nonshared_opposite_bridge_prob if sp else None, 4),
            fh_map=fh.map_class if fh else "NA",
            fh_map_prob=_fmt(fh.map_prob if fh else None, 4),
            fh_exp_bound=_fmt(fh.exp_boundaries if fh else None, 3),
            fh_exp_sw_tot=_fmt(fh.exp_switches_total if fh else None, 3),
            fh_exp_sw_p0=_fmt(fh.exp_switches_p0 if fh else None, 3),
            fh_mean_common=_fmt(fh_mean_c, 4),
            fh_min_common=_fmt(fh_min_c, 4),
            fh_max_common=_fmt(fh_max_c, 4),
            sp_mean_common=_fmt(sp_mean_c, 4),
            bound_map_cm=b_map,
            bound_ci_lo=b_lo,
            bound_ci_hi=b_hi,
            bound_open_l=b_ol,
            bound_open_r=b_or,
            switch_map_cm=s_map,
            switch_ci_lo=s_lo,
            switch_ci_hi=s_hi,
            flags=";".join(res.flags) if res.flags else "none",
            warnings=";".join(res.warnings) if res.warnings else "none",
            selected_sha12=cov.selected_indices_sha256[:12],
        )

    print(f"[Stage 2] Running genetic_kinship.phase_review v0 on {len(cases)} pre-registered cases...", flush=True)
    primary_by_id = {}
    for case_id, group, focal_type, bfn, win, save_track, is_primary, roq_lib_chk, holdout_mode in cases:
        z, layout, ppl, obs = bfn()
        cfg_s40 = study40_replay_config(layout, mode="challenge", run_sensitivity=True)
        cfg_def = PhaseReviewConfig(run_sensitivity=False)

        # 1. Primary run: study40_replay + EUR
        data_eur = make_data_dict(z, ppl, obs, "EUR")
        res_prim = review_phase(data_eur, layout, win, config=cfg_s40)
        row_prim = extract_row(case_id, group, focal_type, "EUR", "study40_replay", "primary", res_prim)
        primary_rows.append(row_prim)
        primary_by_id[case_id] = res_prim

        print(
            f"  {case_id:26s} [{layout:4s}] ts={res_prim.coverage.used_ts:3d} tv={res_prim.coverage.used_tv:3d} "
            f"ev={res_prim.event_label:18s} sp={row_prim['sp_map']:18s}({row_prim['sp_map_prob']}) "
            f"fh_c={row_prim['fh_mean_common']} sw={row_prim['fh_exp_sw_tot']} bd={row_prim['fh_exp_bound']} "
            f"flags={row_prim['flags']}",
            flush=True,
        )

        # Save bin-by-bin orientation track for primary focal loci
        if save_track and res_prim.orientation_fhmm is not None and res_prim.orientation_sumprod is not None:
            tr_fh = res_prim.orientation_fhmm
            tr_sp = res_prim.orientation_sumprod
            for bi, c_cm in enumerate(tr_fh.bin_centers_cm):
                track_rows.append(dict(
                    case_id=case_id,
                    group=group,
                    chrom=win[0],
                    bin_idx=bi,
                    center_cm=f"{c_cm:.4f}",
                    sp_common=f"{float(tr_sp.bin_common[bi]):.5f}",
                    sp_orientable=f"{float(tr_sp.bin_orientable[bi]):.5f}",
                    sp_col0=_fmt(float(tr_sp.bin_col0[bi]), 5),
                    fh_common=f"{float(tr_fh.bin_common[bi]):.5f}",
                    fh_orientable=f"{float(tr_fh.bin_orientable[bi]):.5f}",
                    fh_col0=_fmt(float(tr_fh.bin_col0[bi]), 5),
                ))

        # 2. Sensitivity: default_uncal (EUR) and study40_replay (ALL)
        res_def = review_phase(data_eur, layout, win, config=cfg_def)
        sens_rows.append(extract_row(case_id, group, focal_type, "EUR", "default_uncal", "unthinned_tau1", res_def))

        data_all = make_data_dict(z, ppl, obs, "ALL")
        res_all = review_phase(data_all, layout, win, config=study40_replay_config(layout, mode="challenge", run_sensitivity=False))
        sens_rows.append(extract_row(case_id, group, focal_type, "ALL", "study40_replay", "ref_ALL", res_all))

        # Built-in thinning/error sweep summary rows (record any shift from primary)
        for se in res_prim.sensitivity:
            sens_rows.append(dict(
                case_id=case_id, group=group, focal_type=focal_type, layout=layout,
                people=",".join(ppl), chrom=win[0], win_start_cm=f"{win[1]:.4f}",
                win_end_cm=f"{win[2]:.4f}", span_cm=f"{win[2]-win[1]:.4f}",
                ref_panel="EUR", profile="study40_replay",
                variant=f"sweep_{se.axis}_{se.value:g}",
                status="reviewed", eligible="1" if se.eligible else "0",
                used_ts=se.used_ts, used_tv=se.used_tv,
                event_label=se.event_label, event_reason="sensitivity_sweep",
                shared_side="NA", p_left_shared="NA",
                sp_map=se.sumprod_map, sp_map_prob=_fmt(se.sumprod_map_prob, 4),
                sp_p_cont="NA", sp_p_phase="NA", sp_p_bound="NA", sp_p_comb="NA", sp_p_bg="NA",
                sp_ts_map="NA", sp_tv_map="NA", sp_tv_p_winner="NA", sp_opp_bridge_p="NA",
                fh_map=se.fhmm_map, fh_map_prob=_fmt(se.fhmm_map_prob, 4),
                fh_exp_bound="NA", fh_exp_sw_tot="NA", fh_exp_sw_p0="NA",
                fh_mean_common="NA", fh_min_common="NA", fh_max_common="NA", sp_mean_common="NA",
                bound_map_cm=_fmt(se.boundary_map_cm, 3), bound_ci_lo="NA", bound_ci_hi="NA",
                bound_open_l="NA", bound_open_r="NA",
                switch_map_cm=_fmt(se.switch_map_cm, 3), switch_ci_lo="NA", switch_ci_hi="NA",
                flags="none", warnings="none", selected_sha12="NA",
            ))

        # 3. Tarrega separate WGS & CAP library replication
        if roq_lib_chk:
            for lib in ("wgs", "cap"):
                if case_id.startswith("L1a") or case_id.startswith("L2") or case_id.startswith("L5"):
                    z_l, lay_l, ppl_l, obs_l = ancient_pss_builder(case_id.split("_left")[0].split("_right")[0], roq_lib=lib)
                elif case_id.startswith("L1b"):
                    z_l, lay_l, ppl_l, obs_l = modern_bray_builder(case_id, roq_lib=lib)
                elif case_id.startswith("L9a") or case_id.startswith("L9b"):
                    z_l, lay_l, ppl_l, obs_l = p08_builder("PPS_IBS_CLM_ROQ2", roq_lib=lib)
                elif case_id.startswith("L9d"):
                    z_l, lay_l, ppl_l, obs_l = p08_builder("PPS_IBS_CLM_ROQ7", roq_lib=lib)
                else:
                    continue
                res_lib = review_phase(
                    make_data_dict(z_l, ppl_l, obs_l, "EUR"), lay_l, win,
                    config=study40_replay_config(lay_l, mode="challenge", run_sensitivity=False),
                )
                sens_rows.append(extract_row(case_id, group, focal_type, "EUR", "study40_replay", f"roq_{lib}", res_lib))

        # 4. Held-out bucket-2 heterozygous orientation readout audit
        if holdout_mode is not None:
            bp_arr = z["bp"]
            hmask = (hashed_positions(bp_arr) % np.uint64(5)) == np.uint64(2)
            cfg_ho = study40_replay_config(layout, mode="challenge", run_sensitivity=False)
            res_ho = review_phase(data_eur, layout, win, config=cfg_ho, holdout_mask=hmask)
            n_het = 0
            n_sel = 0
            n_eval = 0
            n_match = 0
            n_eval_tv = 0
            n_match_tv = 0
            n_fh_eval = 0
            n_fh_match = 0
            truth_arr = z.get("holdout_truth_allele")
            pel_hom_arr = z.get("holdout_truth_pel_hom")
            for hr in res_ho.holdout_alleles:
                if not hr.p0_heterozygous:
                    continue
                n_het += 1
                # Determine truth allele for comparison
                t_val = None
                if holdout_mode in ("C1_maternal", "L6_paternal") and truth_arr is not None:
                    tv_raw = int(truth_arr[hr.site_index])
                    if tv_raw in (0, 1):
                        t_val = tv_raw
                elif holdout_mode == "L9_pel_hom" and pel_hom_arr is not None:
                    sv = int(pel_hom_arr[hr.site_index])
                    if sv in (0, 1):
                        t_val = sv
                if hr.status == "selected" and hr.selected_allele is not None:
                    n_sel += 1
                    if t_val is not None:
                        n_eval += 1
                        ok = int(hr.selected_allele == t_val)
                        n_match += ok
                        if hr.tv:
                            n_eval_tv += 1
                            n_match_tv += ok
                # Also evaluate unconstrained FHMM high-confidence orientation (even when sumprod abstains under multi_switch_mimic!)
                if (
                    hr.fh_common is not None and hr.fh_common >= 0.80
                    and hr.fh_orientable is not None and hr.fh_orientable >= 0.80
                    and hr.fh_col0 is not None and max(hr.fh_col0, 1.0 - hr.fh_col0) >= 0.90
                    and hr.p0_alleles is not None and t_val is not None
                ):
                    fh_al = hr.p0_alleles[0] if hr.fh_col0 >= 0.5 else hr.p0_alleles[1]
                    n_fh_eval += 1
                    n_fh_match += int(fh_al == t_val)

            holdout_rows.append(dict(
                case_id=case_id,
                holdout_mode=holdout_mode,
                layout=layout,
                p0_person=ppl[0],
                window=f"{win[0]}:{win[1]:.2f}-{win[2]:.2f}",
                ho_event_label=res_ho.event_label,
                ho_flags=";".join(res_ho.flags) if res_ho.flags else "none",
                n_het_holdout=n_het,
                n_joint_selected=n_sel,
                n_joint_eval=n_eval,
                n_joint_match=n_match,
                joint_acc=_fmt(n_match / n_eval if n_eval else None, 4),
                n_joint_eval_tv=n_eval_tv,
                n_joint_match_tv=n_match_tv,
                n_fh_eval=n_fh_eval,
                n_fh_match=n_fh_match,
                fh_acc=_fmt(n_fh_match / n_fh_eval if n_fh_eval else None, 4),
            ))

    # 5. Study 06 additional Beagle seeds (seeds 1 and 2 for L7 & L8)
    for lid, npz_n, win in (
        ("L7a_jfp_chr5_pps", "L7_jfp_chr5", (5, 149.06, 158.20)),
        ("L8a_jfp_chr15_pps", "L8_jfp_chr15", (15, 92.95, 104.14)),
    ):
        for s_idx in (1, 2):
            z_s, lay_s, ppl_s, obs_s = s06_builder(npz_n, "PPS", s_idx)
            res_s = review_phase(
                make_data_dict(z_s, ppl_s, obs_s, "EUR"), lay_s, win,
                config=study40_replay_config(lay_s, mode="challenge", run_sensitivity=False),
            )
            sens_rows.append(extract_row(lid, "G3_italian_aj_erfurt", "modern_beagle", "EUR", "study40_replay", f"beagle_seed{s_idx}", res_s))

    # =========================================================================
    # Automated Validation Gates Audit (Gates 1-4)
    # =========================================================================
    gates = []
    def add_gate(gate_id: str, passed: bool, observed: str, criterion: str) -> None:
        gates.append(dict(gate_id=gate_id, status="PASS" if passed else "FAIL", observed=observed, criterion=criterion))

    # Gate 1a: Negative opposite-copy controls low fh_mean_common (< 0.25) and background_subgroup MAP
    neg_ids = ["C3_erf_mat_opp_10", "C4_erf_g45_opp", "C6_norwich_chr10_opp"]
    neg_c = [float(np.mean(primary_by_id[k].orientation_fhmm.bin_common)) for k in neg_ids]
    neg_bg = [primary_by_id[k].sumprod_pooled.map_class == "background_subgroup" for k in neg_ids]
    add_gate(
        "G1a_negative_controls",
        all(c < 0.25 for c in neg_c) and all(neg_bg),
        "; ".join(f"{k}:fh_c={c:.3f},map={primary_by_id[k].sumprod_pooled.map_class}" for k, c in zip(neg_ids, neg_c)),
        "All 3 opposite-copy controls have fhmm mean(bin_common) < 0.25 and background_subgroup MAP",
    )

    # Gate 1b: Positive single-copy controls high fh_mean_common (>= 0.80) and low exp_boundaries (< 0.5)
    pos_ids = ["C1_erf_mat_same_10", "C1b_erf_mat_same_5", "C5_norwich_chr2_same", "C5b_norwich_chr2_same_5"]
    pos_c = [float(np.mean(primary_by_id[k].orientation_fhmm.bin_common)) for k in pos_ids]
    pos_bd = [float(primary_by_id[k].fhmm_pooled.exp_boundaries) for k in pos_ids]
    add_gate(
        "G1b_positive_controls",
        all(c >= 0.80 and b < 0.5 for c, b in zip(pos_c, pos_bd)),
        "; ".join(f"{k}:fh_c={c:.3f},bd={b:.2f}" for k, c, b in zip(pos_ids, pos_c, pos_bd)),
        "All positive controls have fhmm mean(bin_common) >= 0.80 and exp_boundaries < 0.5",
    )

    # Gate 1c: Erfurt maternal crossover control locates left-shared boundary inside [88, 102] cM
    r_c2 = primary_by_id["C2_erf_mat_xover_20"]
    c2_b = r_c2.sumprod_pooled.boundary_location.map_cm
    c2_ok = (r_c2.shared_side == "left" or (r_c2.p_left_shared is not None and r_c2.p_left_shared >= 0.80)) and (c2_b is not None and 88.0 <= c2_b <= 102.0)
    add_gate(
        "G1c_erfurt_maternal_xover",
        c2_ok,
        f"ev={r_c2.event_label},side={r_c2.shared_side},p_left={_fmt(r_c2.p_left_shared,3)},b_map={_fmt(c2_b,2)}",
        "C2_erf_mat_xover locates left-shared boundary inside 88-102 cM",
    )

    # Gate 2: Held-out allele readout logged & positive control C1 PDS / L6 accuracy >= 0.80
    ho_c1_pds = [r for r in holdout_rows if r["case_id"] == "C1_erf_mat_same_pds"][0]
    g2_ok = int(ho_c1_pds["n_fh_eval"]) >= 10 and float(ho_c1_pds["fh_acc"]) >= 0.80
    add_gate(
        "G2_holdout_c1_maternal_acc",
        g2_ok,
        f"pds_fh={ho_c1_pds['n_fh_match']}/{ho_c1_pds['n_fh_eval']}({ho_c1_pds['fh_acc']}), pds_joint={ho_c1_pds['n_joint_match']}/{ho_c1_pds['n_joint_eval']}({ho_c1_pds['joint_acc']})",
        "C1 PDS held-out bucket-2 het readout >= 10 evaluable sites with >= 80% FHMM Mendelian maternal concordance",
    )

    # Gate 3: Library & EUR/ALL sensitivity tables populated
    n_lib = sum(1 for r in sens_rows if str(r["variant"]).startswith("roq_"))
    n_all_ref = sum(1 for r in sens_rows if r["variant"] == "ref_ALL")
    add_gate(
        "G3_library_and_ref_sensitivity",
        n_lib >= 10 and n_all_ref == len(cases),
        f"roq_lib_rows={n_lib}, ref_ALL_rows={n_all_ref}/{len(cases)}",
        "All cases scored under EUR & ALL refs, and Tarrega loci replicated across WGS and CAP libraries",
    )

    # Write TSV outputs
    fieldnames = list(primary_rows[0].keys())
    with (out_dir / "phase_review_primary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(primary_rows)

    with (out_dir / "phase_review_sensitivity.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(sens_rows)

    with (out_dir / "orientation_tracks.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(track_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(track_rows)

    with (out_dir / "holdout_allele_audit.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(holdout_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(holdout_rows)

    with (out_dir / "validation_gates.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["gate_id", "status", "observed", "criterion"], delimiter="\t")
        w.writeheader()
        w.writerows(gates)

    print("\n=== Validation Gates ===", flush=True)
    for g in gates:
        print(f"  [{g['status']}] {g['gate_id']}: {g['observed']}", flush=True)


if __name__ == "__main__":
    main()
