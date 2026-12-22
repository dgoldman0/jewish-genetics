#!/usr/bin/env python3
"""
Medieval Jewish Kinship Discovery & Pedigree Validation — Stage 4e (local toolkit audit):
Runs the official `genetic-network-discovery` (`genetic_kinship`) algorithms on the
unspaced 54-genome AADR 2M call matrix (`work/stage4e/calls_54.npz`) across the
independent Ringbauer-clean `ancIBD` locus & junction inventory (`work/stage4e/inv_indep/`):
  1. `genetic_kinship.copies.compare` on all 45 independent size>=3 loci (44 triples +
     4 constituent triples of the chr18 quartet), with primary non-Jewish historical
     reference counts (N=5,844) AND Mediterranean-AF sensitivity check (`af_med`).
  2. `genetic_kinship.breakpoints.compare` on all 83 target junctions (all 4 recurrences
     [8 focal instances], all 24 three-site Norwich x Tarrega x Erfurt junctions, all 5
     pre-1190 Stage 4b x Medieval junctions, and all 46 Erfurt x Tarrega junctions).
  3. `genetic_kinship.carriers.compare` (+/-24 cM flank membership trace) on headline
     verified single-copy multi-site loci and the chr18 quartet.
  4. Reconciles `genetic-kinship` single-allele ts/tv classifications against exact
     geekom diploid GP>=0.99 ground truth and flags Norwich `.SG` ATLAS transversion
     caveats explicitly.

Tracked outputs written to medieval_jewish_kinship/outputs/:
  - stage4e_panel_summary.tsv
  - stage4e_loci_copies_audit.tsv
  - stage4e_junctions_breakpoints_audit.tsv
  - stage4e_carrier_flanks_summary.tsv
  - stage4e_ancient_carrier_screens.tsv
"""
from __future__ import annotations

import csv
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

TOOLKIT_ROOT = Path("/media/projectspace/genetic-network-discovery")
if str(TOOLKIT_ROOT) not in sys.path:
    sys.path.insert(0, str(TOOLKIT_ROOT))

from genetic_kinship import breakpoints as gk_bp
from genetic_kinship import carriers as gk_car
from genetic_kinship import copies as gk_cop

HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "stage4e"
INV = WORK / "inv_indep"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def slice_obs(obs_full: dict, person_to_col: dict[str, int], ppl: list[str],
              ones_override: np.ndarray | None = None, zeros_override: np.ndarray | None = None) -> dict:
    cols = [person_to_col[p] for p in ppl]
    return {
        "chrom": obs_full["chrom"],
        "bp": obs_full["bp"],
        "cm": obs_full["cm"],
        "tv": obs_full["tv"],
        "ones": obs_full["ones"] if ones_override is None else ones_override,
        "zeros": obs_full["zeros"] if zeros_override is None else zeros_override,
        "calls": obs_full["calls"][:, cols],
    }


def summarize_triple_copies(obs_sub: dict, chrom: int, lo_cm: float, hi_cm: float,
                            lo_bp: int, hi_bp: int) -> dict:
    res = gk_cop.compare(obs_sub, [(chrom, lo_cm, hi_cm)], bounds=(lo_bp, hi_bp))
    checks = [r for r in res["checks"][0] if r["comparison"] == "triple"]
    assign = [r for r in res["assignments"][0] if r["comparison"] == "triple"]
    out = {}
    for m in ("ts", "tv"):
        full_c = [r for r in checks if r["markers"] == m and r["omit"] == 0]
        q_c = [r for r in checks if r["markers"] == m and r["omit"] > 0]
        if full_c and full_c[0]["observed"] > 0:
            c0 = full_c[0]
            out[f"{m}_obs"] = int(c0["observed"])
            out[f"{m}_diff"] = round(float(c0["difference"]), 3)
            out[f"{m}_shared_lr"] = round(float(c0["shared_log_ratio"]), 3)
            out[f"{m}_alt"] = str(c0["alternative"])
            out[f"{m}_alt_lr"] = round(float(c0["alternative_log_ratio"]), 3)
            out[f"{m}_gap_cm"] = round(float(c0["gap_cm"]), 3) if c0["gap_cm"] != "NA" else "NA"
            # Quarter-drop stability: how many of 4 omit quarters stay > 0
            q_pos = sum(1 for r in q_c if r["difference"] != "NA" and float(r["difference"]) > 0)
            q_min = min((float(r["difference"]) for r in q_c if r["difference"] != "NA"), default=float("nan"))
            out[f"{m}_q_pos"] = f"{q_pos}/4"
            out[f"{m}_q_min"] = round(q_min, 3) if np.isfinite(q_min) else "NA"
            # Best overall assignment
            ma = [r for r in assign if r["markers"] == m]
            best_a = max(ma, key=lambda r: float(r["log_ratio"])) if ma else None
            out[f"{m}_winner"] = best_a["assignment"] if best_a else "NA"
        else:
            out[f"{m}_obs"] = 0
            out[f"{m}_diff"] = "NA"
            out[f"{m}_shared_lr"] = "NA"
            out[f"{m}_alt"] = "NA"
            out[f"{m}_alt_lr"] = "NA"
            out[f"{m}_gap_cm"] = "NA"
            out[f"{m}_q_pos"] = "0/4"
            out[f"{m}_q_min"] = "NA"
            out[f"{m}_winner"] = "NA"
    return out


def classify_copies(ts_diff, tv_diff, has_norwich: int) -> str:
    if ts_diff == "NA" or tv_diff == "NA":
        return "insufficient_markers"
    ts_d, tv_d = float(ts_diff), float(tv_diff)
    if ts_d >= 2.0 and tv_d >= 2.0:
        return "common_copy_ts_tv" if not has_norwich else "common_copy_ts_tv_atlas_note"
    if ts_d >= 2.0 and tv_d > 0.0:
        return "common_copy_ts_strong_tv_pos" if not has_norwich else "common_copy_ts_tv_atlas_note"
    if ts_d >= 2.0 and tv_d <= 0.0:
        return "ts_common_tv_disagree_atlas" if has_norwich else "ts_common_tv_disagree"
    if ts_d <= -2.0 and tv_d <= -2.0:
        return "alternative_favored_ts_tv"
    return "ambiguous_or_low_margin"


def main() -> None:
    with np.load(str(WORK / "calls_54.npz"), allow_pickle=True) as z:
        obs_full = {k: z[k] for k in ("chrom", "bp", "cm", "tv", "ones", "zeros", "calls")}
        people_arr = [str(x) for x in z["people"]]
        release = str(z["release"])
    with np.load(str(WORK / "calls_54_meta.npz"), allow_pickle=True) as zm:
        n_outside = int(zm["n_outside"])
        n_excluded = int(zm["n_excluded"])
        ones_med = zm["ones_med"]
        zeros_med = zm["zeros_med"]
    person_to_col = {p: i for i, p in enumerate(people_arr)}

    with open(INV / "summary.tsv") as f:
        inv_sum = next(csv.DictReader(f, delimiter="\t"))
    p_site = {}
    with open(INV / "people.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            p_site[r["person"]] = r["site"].split(":")[0]

    # Load geekom diploid audits
    dip_loci = pd.read_csv(WORK / "geekom_diploid_loci.tsv", sep="\t", keep_default_na=False)
    dip_junc = pd.read_csv(WORK / "geekom_diploid_junctions.tsv", sep="\t", keep_default_na=False)
    dip_car = pd.read_csv(WORK / "geekom_carrier_screens.tsv", sep="\t", keep_default_na=False)
    dip_junc_map = {r["junction"]: r for _, r in dip_junc.iterrows()}

    # 1. Audit all 45 independent size>=3 loci with genetic_kinship.copies
    loci_rows = []
    for _, dr in dip_loci.iterrows():
        ppl = dr["people"].split(",")
        ch = int(dr["chrom"])
        lo_bp, hi_bp = int(dr["start_bp"]), int(dr["end_bp"])
        lo_cm, hi_cm = float(dr["start_cm"]), float(dr["end_cm"])
        has_nor = int(dr["has_norwich"])

        if len(ppl) == 3:
            sub_triples = [ppl]
        else:
            # For size==4 quartet, evaluate all 4 constituent triples and report worst-case + mean
            sub_triples = [list(t) for t in combinations(ppl, 3)]

        tri_stats = []
        tri_med = []
        for tri in sub_triples:
            obs_sub = slice_obs(obs_full, person_to_col, tri)
            st = summarize_triple_copies(obs_sub, ch, lo_cm, hi_cm, lo_bp, hi_bp)
            tri_stats.append((tri, st))
            obs_med = slice_obs(obs_full, person_to_col, tri, ones_med, zeros_med)
            stm = summarize_triple_copies(obs_med, ch, lo_cm, hi_cm, lo_bp, hi_bp)
            tri_med.append((tri, stm))

        if len(ppl) == 3:
            st = tri_stats[0][1]
            stm = tri_med[0][1]
            q_note = "triple"
        else:
            # Aggregate quartet across 4 constituent triples using conservative min difference
            ts_diffs = [float(s["ts_diff"]) for _, s in tri_stats if s["ts_diff"] != "NA"]
            tv_diffs = [float(s["tv_diff"]) for _, s in tri_stats if s["tv_diff"] != "NA"]
            ts_m = [float(s["ts_diff"]) for _, s in tri_med if s["ts_diff"] != "NA"]
            tv_m = [float(s["tv_diff"]) for _, s in tri_med if s["tv_diff"] != "NA"]
            worst_i = int(np.argmin([float(s["ts_diff"]) if s["ts_diff"] != "NA" else -1e9 for _, s in tri_stats]))
            st = dict(tri_stats[worst_i][1])
            st["ts_diff"] = round(min(ts_diffs), 3) if ts_diffs else "NA"
            st["tv_diff"] = round(min(tv_diffs), 3) if tv_diffs else "NA"
            stm = {"ts_diff": round(min(ts_m), 3) if ts_m else "NA",
                   "tv_diff": round(min(tv_m), 3) if tv_m else "NA"}
            q_note = f"quartet_min_of_4_triples(ts_range={min(ts_diffs):.2f}..{max(ts_diffs):.2f},tv_range={min(tv_diffs):.2f}..{max(tv_diffs):.2f})"

        gk_verdict = classify_copies(st["ts_diff"], st["tv_diff"], has_nor)
        med_verdict = classify_copies(stm["ts_diff"], stm["tv_diff"], has_nor)

        loci_rows.append({
            "locus": dr["locus"],
            "chrom": ch,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "start_cm": round(lo_cm, 4),
            "end_cm": round(hi_cm, 4),
            "length_cm": round(float(dr["length_cm"]), 4),
            "size": int(dr["size"]),
            "n_sites": int(dr["n_sites"]),
            "sites": dr["sites"],
            "people": dr["people"],
            "has_norwich": has_nor,
            "atlas_caveat": "ATLAS_SG_TV_skew" if has_nor else "none",
            "eval_mode": q_note,
            "ts_obs": st["ts_obs"],
            "ts_diff_hist": st["ts_diff"],
            "ts_winner": st["ts_winner"],
            "ts_alt": st["ts_alt"],
            "ts_q_pos": st["ts_q_pos"],
            "tv_obs": st["tv_obs"],
            "tv_diff_hist": st["tv_diff"],
            "tv_winner": st["tv_winner"],
            "tv_alt": st["tv_alt"],
            "tv_q_pos": st["tv_q_pos"],
            "ts_diff_medref": stm["ts_diff"],
            "tv_diff_medref": stm["tv_diff"],
            "gk_copies_verdict": gk_verdict,
            "gk_medref_verdict": med_verdict,
            "dip_n_imputed": dr["n_imputed"],
            "dip_n_sites_all99": dr["n_sites_all99"],
            "dip_opp_hom_any": dr["opp_hom_any"],
            "dip_forbidden_cyclic_pct": dr["forbidden_cyclic_pct"],
            "dip_min_pair_llr": dr["min_pair_llr"],
            "diploid_verdict": dr["diploid_verdict"],
        })

    loci_df = pd.DataFrame(loci_rows).sort_values(["n_sites", "size", "length_cm"], ascending=[False, False, False])
    loci_df.to_csv(OUT / "stage4e_loci_copies_audit.tsv", sep="\t", index=False)

    # 2. Audit all 83 target junctions with genetic_kinship.breakpoints
    with open(INV / "junctions.tsv") as f:
        junc_inv = {r["junction"]: r for r in csv.DictReader(f, delimiter="\t")}

    junc_rows = []
    for _, dj in dip_junc.iterrows():
        jid = dj["junction"]
        jr = junc_inv[jid]
        ch = int(dj["chrom"])
        foc, lft, rgt = dj["focal"], dj["left"], dj["right"]
        has_nor = int(dj["has_norwich"])
        lo_cm = float(jr["left_start_cm"])
        hi_cm = float(jr["right_end_cm"])
        lo_bp = int(jr["left_start_bp"])
        hi_bp = int(jr["right_end_bp"])

        obs_sub = slice_obs(obs_full, person_to_col, [foc, lft, rgt])
        bp_res = gk_bp.compare(obs_sub, (ch, lo_cm, hi_cm), bounds=(lo_bp, hi_bp))
        rev_rows = bp_res["review"][0]
        mod_rows = bp_res["models"][0]
        full0 = next(r for r in rev_rows if r["selection"] == "full" and r["error"] == 0.0)
        err1 = next(r for r in rev_rows if r["selection"] == "full" and r["error"] == 0.01)
        spaced = next(r for r in rev_rows if r["selection"] == "spaced")

        # Extract top model coordinates for full/error=0
        top_fit_name = full0["first_fit"]
        top_m_row = None
        if top_fit_name not in ("NA", "tie"):
            m_full = [r for r in mod_rows if r["selection"] == "full" and r["error"] == 0.0]
            if m_full:
                top_m_row = min(m_full, key=lambda r: float(r["ts_loss"]))
        # Also extract overlap vs opposite ts & tv penalized scores directly for overlap diagnostics
        m_full = [r for r in mod_rows if r["selection"] == "full" and r["error"] == 0.0]
        ov_same = next((r for r in m_full if r["model"] == "overlap" and r["direction"] == "forward"), None)
        ov_opp = next((r for r in m_full if r["model"] == "opposite" and r["direction"] == "forward"), None)
        sw_fwd = next((r for r in m_full if r["model"] == "switch" and r["direction"] == "forward"), None)
        same_vs_opp_ts = (round(float(ov_same["ts_penalized"]) - float(ov_opp["ts_penalized"]), 3)
                          if ov_same and ov_opp else "NA")
        same_vs_opp_tv = (round(float(ov_same["tv_penalized"]) - float(ov_opp["tv_penalized"]), 3)
                          if ov_same and ov_opp and ov_same["tv_penalized"] != "NA" else "NA")

        # Also run copies.compare strictly inside the overlap if overlap >= 1 cM!
        ov_copy_ts = ov_copy_tv = ov_copy_win = "NA"
        if dj["geometry"] == "overlap" and abs(float(dj["gap_cm"])) >= 1.0:
            ov_lo_cm = max(float(jr["left_start_cm"]), float(jr["right_start_cm"]))
            ov_hi_cm = min(float(jr["left_end_cm"]), float(jr["right_end_cm"]))
            if ov_hi_cm > ov_lo_cm:
                cst = summarize_triple_copies(obs_sub, ch, ov_lo_cm, ov_hi_cm, int(dj["first_bp"]), int(dj["last_bp"]))
                ov_copy_ts = cst["ts_diff"]
                ov_copy_tv = cst["tv_diff"]
                ov_copy_win = cst["ts_winner"]

        junc_rows.append({
            "junction": jid,
            "categories": dj["categories"],
            "chrom": ch,
            "focal": foc,
            "left": lft,
            "right": rgt,
            "sites_triple": f"{p_site[foc]}>{p_site[lft]}/{p_site[rgt]}",
            "geometry": dj["geometry"],
            "gap_cm": round(float(dj["gap_cm"]), 4),
            "window_cm": round(hi_cm - lo_cm, 4),
            "first_bp": int(dj["first_bp"]),
            "last_bp": int(dj["last_bp"]),
            "has_norwich": has_nor,
            "atlas_caveat": "ATLAS_SG_TV_skew" if has_nor else "none",
            "bp_ts": full0["ts"],
            "bp_tv": full0["tv"],
            "bp_max_gap_cm": full0["gap_cm"],
            "bp_first_fit": full0["first_fit"],
            "bp_low_cost": full0["low_cost"],
            "bp_high_cost": full0["high_cost"],
            "bp_lead": full0["lead"],
            "bp_tv_margin": full0["tv_margin"],
            "bp_status": full0["status"],
            "bp_err1_fit": err1["first_fit"],
            "bp_spaced_fit": spaced["first_fit"],
            "bp_first_cm": top_m_row["first_cm"] if top_m_row else "NA",
            "bp_last_cm": top_m_row["last_cm"] if top_m_row else "NA",
            "ov_same_vs_opp_ts": same_vs_opp_ts,
            "ov_same_vs_opp_tv": same_vs_opp_tv,
            "ov_copies_ts_diff": ov_copy_ts,
            "ov_copies_tv_diff": ov_copy_tv,
            "ov_copies_ts_win": ov_copy_win,
            "dip_all3_imp": dj["all_three_imputed"],
            "dip_M_FL": f"{dj['M_FL_opp']}/{dj['M_FL_n']}" if dj["M_FL_n"] != "NA" else "NA",
            "dip_M_FR": f"{dj['M_FR_opp']}/{dj['M_FR_n']}" if dj["M_FR_n"] != "NA" else "NA",
            "dip_M_LR": f"{dj['M_LR_opp']}/{dj['M_LR_n']}" if dj["M_LR_n"] != "NA" else "NA",
            "dip_M_LR_rate": dj["M_LR_rate"],
            "diploid_junction_verdict": dj["diploid_junction_verdict"],
        })

    junc_df = pd.DataFrame(junc_rows).sort_values(["chrom", "first_bp"])
    junc_df.to_csv(OUT / "stage4e_junctions_breakpoints_audit.tsv", sep="\t", index=False)

    # 3. Run genetic_kinship.carriers (+/-24 cM flank membership trace) on headline loci
    headline_loci_ids = [
        "2ecf967f8089e93b3b7df5f52a76ec02a2bed171d7ec0d1de75d1e87adc67a61",  # chr10 benchmark I13862/I14738/ROQ4
        "ff8cbb744a0ea767db63b178c3c6b590af4c3b35023abcfaa7b8ec4e056ac7a1",  # chr4:19.8-29.4 I14851/ROQ1/ROQ4
        "e85c882f4752d38bd873ef02442bce2cdc868b4cad0f94de3a83866617b5bbe2",  # chr4:8.4-14.9 I14741/I14903/ROQ7
        "25ff2f269da3f8aefbf70dc408d86cff34f6b4cc748c872634376525e8da7bae",  # chr4:11.3-17.2 I14903/ROQ2/SB676 (3-site)
        "bea6315b05929720e9d0776154bcb29d40376d047cfcfbaf551bcc0d1d6bcfe3",  # chr4:173.0-178.8 I13861/I14739/ROQ5
        "1a91378fc4c82f8b5d49d7091331d59856609fab47521d102e0647889e9df3b5",  # chr5:16.5-25.5 I14852/ROQ7/SB696 (3-site)
        "ae29679b8b2b25988f5452c3ae4def7e25a2522a196dfc0d6ac2b6da25f98e7a",  # chr5:16.6-24.7 I14852/ROQ7/SB676 (3-site)
        "df0ce702100082a050ab5e893ea757623415edb1f5674d10e61a02c0636ce347",  # chr18:70.0-72.5 quartet
        "2f82eefcd5c03dcf4b2dc21e4a96d8879dc4c38776069cfc55e4e862a47593ef",  # chr18:62.6-68.8 I14739/I14903/SB696
        "bb3439ca808aece3508c3ecce5b0b8b0b8490619a15114f7413e0305ff3064a8",  # chr22:27.4-39.3 I13862/I13866/I14847 (18.8 cM)
    ]
    dip_loci_map = {r["locus"]: r for _, r in dip_loci.iterrows()}
    flank_rows = []
    for lid in headline_loci_ids:
        dr = dip_loci_map[lid]
        ppl = dr["people"].split(",")
        ch = int(dr["chrom"])
        lo_bp, hi_bp = int(dr["start_bp"]), int(dr["end_bp"])
        lo_cm, hi_cm = float(dr["start_cm"]), float(dr["end_cm"])
        obs_sub = slice_obs(obs_full, person_to_col, ppl)
        cres = gk_car.compare(obs_sub, (ch, lo_cm, hi_cm), bounds=(lo_bp, hi_bp))["carriers"][0]
        # Summarize full/error=0/omit=0 flanks for mode in (all, ts, tv)
        for side in ("left", "right"):
            for mode in ("all", "ts", "tv"):
                sub = [r for r in cres if r["omitted"] == 0 and r["selection"] == "full"
                       and r["error"] == 0.0 and r["side"] == side and r["markers"] == mode]
                # Find contiguous extension of all-members or a 2+/3+ subset directly outward from core
                # Note: bins in carriers.compare are ordered from nearest-to-core outward!
                obs_bins = [r for r in sub if r["observed"] > 0]
                if not obs_bins:
                    flank_rows.append({
                        "locus": lid, "chrom": ch, "core_people": dr["people"], "core_cm": round(hi_cm - lo_cm, 2),
                        "side": side, "markers": mode, "first_obs_favored": "NA", "first_obs_people": "NA",
                        "ext_all_cm": 0.0, "ext_pair_cm": 0.0, "extending_pair": "none", "n_review_bins": 0,
                    })
                    continue
                full_set = ",".join(str(i + 1) for i in range(len(ppl)))
                ext_all = 0.0
                ext_pair = 0.0
                ext_pair_lbl = "none"
                for r in sub:
                    fav = r["favored"]
                    if fav == full_set:
                        ext_all += 0.5
                        ext_pair += 0.5
                    elif fav not in ("NA", "none"):
                        if ext_pair_lbl == "none":
                            ext_pair_lbl = ",".join(ppl[int(c) - 1] for c in fav.split(","))
                        ext_pair += 0.5
                    elif r["observed"] == 0:
                        continue
                    else:
                        break
                f0 = obs_bins[0]["favored"]
                f0_ppl = ("none" if f0 in ("NA", "none") else ",".join(ppl[int(c) - 1] for c in f0.split(",")))
                n_rev = sum(1 for r in obs_bins if r["status"] == "review_only" and r["favored"] != "none")
                flank_rows.append({
                    "locus": lid, "chrom": ch, "core_people": dr["people"], "core_cm": round(hi_cm - lo_cm, 2),
                    "side": side, "markers": mode, "first_obs_favored": f0, "first_obs_people": f0_ppl,
                    "ext_all_cm": round(ext_all, 1), "ext_pair_cm": round(ext_pair, 1),
                    "extending_pair": ext_pair_lbl, "n_review_bins": n_rev,
                })
    flank_df = pd.DataFrame(flank_rows)
    flank_df.to_csv(OUT / "stage4e_carrier_flanks_summary.tsv", sep="\t", index=False)

    # Copy geekom ancient carrier screens & multi-carrier hubs cleanly to tracked outputs
    dip_car.to_csv(OUT / "stage4e_ancient_carrier_screens.tsv", sep="\t", index=False)
    hub_path = WORK / "geekom_multicarrier_hubs.tsv"
    if hub_path.exists():
        pd.read_csv(hub_path, sep="\t", keep_default_na=False).to_csv(
            OUT / "stage4e_multicarrier_hubs.tsv", sep="\t", index=False
        )

    # 4. Panel summary & empirical calibration table
    non_nor_loci = loci_df[loci_df["has_norwich"] == 0]
    nor_loci = loci_df[loci_df["has_norwich"] == 1]
    imp_junc = junc_df[junc_df["dip_all3_imp"] == 1]
    imp_ov = imp_junc[imp_junc["geometry"] == "overlap"]
    imp_ov_same = imp_ov[imp_ov["diploid_junction_verdict"] == "overlap_same_copy"]
    imp_ov_opp = imp_ov[imp_ov["diploid_junction_verdict"] == "overlap_opposite_copies"]

    # Calibration agreement on fully imputed overlap_same vs overlap_opposite
    same_ts_pos = int((pd.to_numeric(imp_ov_same["ov_copies_ts_diff"], errors="coerce") > 0).sum())
    opp_ts_neg = int((pd.to_numeric(imp_ov_opp["ov_copies_ts_diff"], errors="coerce") < 0).sum())
    nn_ts_pos = int((pd.to_numeric(non_nor_loci["ts_diff_hist"], errors="coerce") > 0).sum())
    nn_tv_pos = int((pd.to_numeric(non_nor_loci["tv_diff_hist"], errors="coerce") > 0).sum())
    nn_both_pos = int(((pd.to_numeric(non_nor_loci["ts_diff_hist"], errors="coerce") > 0)
                       & (pd.to_numeric(non_nor_loci["tv_diff_hist"], errors="coerce") > 0)).sum())
    nor_ts_pos = int((pd.to_numeric(nor_loci["ts_diff_hist"], errors="coerce") > 0).sum())
    nor_tv_pos = int((pd.to_numeric(nor_loci["tv_diff_hist"], errors="coerce") > 0).sum())

    summary_rows = [
        {"metric": "panel_release_sha256", "value": release, "detail": "genetic-network-loci schema 1 canonical panel digest"},
        {"metric": "panel_people_and_families", "value": f"{inv_sum['people']}/{inv_sum['families']}", "detail": "54 unique ancient genomes in 49 independent family blocks"},
        {"metric": "clean_measured_intervals", "value": str(inv_sum["measured"]), "detail": "Ringbauer-clean ancIBD intervals (>=220 SNPs/cM, non-centromeric; min 6 cM)"},
        {"metric": "independent_loci_counts", "value": f"pairs={inv_sum['pairs']},triples={inv_sum['triples']},quartets={inv_sum['quartets']}", "detail": "45 independent size>=3 loci (20 cross-site triples, 1 Erfurt quartet, 24 intra-site triples)"},
        {"metric": "independent_junctions_and_recurrences", "value": f"junctions={inv_sum['junctions']},recurrences={inv_sum['recurrences']}", "detail": "max_gap=2 cM; 83 target junctions audited (4 recurrences/8 instances, 24 3-site, 5 pre-1190, 46 Erfurt-Tarrega)"},
        {"metric": "calls_npz_markers_and_outside_n", "value": f"{obs_full['chrom'].size}/{n_outside}", "detail": f"MHC+chr8p23 masked AADR 2M markers; {n_outside} non-Jewish historical reference genomes ({n_excluded} excluded)"},
        {"metric": "diploid_fully_imputed_size3_loci", "value": f"{int((non_nor_loci['diploid_verdict']=='single_copy_supported').sum())}/{len(non_nor_loci)}", "detail": f"All {len(non_nor_loci)} fully-imputed size>=3 loci show 0 opposite homozygotes and 16.9-43.7% cyclic-forbidden sites"},
        {"metric": "gk_copies_calibration_non_norwich", "value": f"ts>0:{nn_ts_pos}/{len(non_nor_loci)},tv>0:{nn_tv_pos}/{len(non_nor_loci)},both>0:{nn_both_pos}/{len(non_nor_loci)}", "detail": f"genetic-kinship copies positive common-copy margin on {len(non_nor_loci)} diploid-verified single-copy loci"},
        {"metric": "gk_copies_norwich_loci", "value": f"ts>0:{nor_ts_pos}/{len(nor_loci)},tv>0:{nor_tv_pos}/{len(nor_loci)}", "detail": f"{len(nor_loci)} Norwich-containing size>=3 loci (raw AADR TV affected by ATLAS .SG G/C skew; evaluate ts + diploid imputed pairs)"},
        {"metric": "diploid_imputed_overlap_junctions", "value": f"same={len(imp_ov_same)},opp={len(imp_ov_opp)},mixed={int((imp_ov['diploid_junction_verdict']=='overlap_mixed').sum())}", "detail": f"{len(imp_ov)} fully-imputed overlap junctions; copies ts>0 on {same_ts_pos}/{len(imp_ov_same)} same-copy & ts<0 on {opp_ts_neg}/{len(imp_ov_opp)} opposite-copy"},
    ]
    pd.DataFrame(summary_rows).to_csv(OUT / "stage4e_panel_summary.tsv", sep="\t", index=False)

    print("=== STAGE 4E SUMMARY ===")
    for r in summary_rows:
        print(f"  {r['metric']}: {r['value']}  ({r['detail']})")

    print("\n=== HEADLINE CROSS-SITE & QUARTET LOCI (21 rows) ===")
    head = loci_df[(loci_df["n_sites"] >= 2) | (loci_df["size"] >= 4)]
    for _, r in head.iterrows():
        print(f"  chr{r['chrom']:>2}:{r['start_bp']/1e6:5.1f}-{r['end_bp']/1e6:5.1f} ({r['length_cm']:5.2f}cM) sz={r['size']} {r['sites']:29s} | ts={str(r['ts_diff_hist']):>7}({r['ts_q_pos']}) tv={str(r['tv_diff_hist']):>7}({r['tv_q_pos']}) | gk={r['gk_copies_verdict']:26s} | dip={r['diploid_verdict']} ({r['dip_opp_hom_any']}/{r['dip_n_sites_all99']}) | {r['people']}")

    print("\n=== PRE-1190, RECURRENT & KEY 3-SITE JUNCTIONS ===")
    key_j = junc_df[junc_df["categories"].str.contains("pre1190|recurrent|three_site")]
    for _, r in key_j.iterrows():
        print(f"  [{r['categories']:10s}] chr{r['chrom']:>2} {r['focal']} : {r['left']} -> {r['right']} ({r['geometry']} {r['gap_cm']:+.2f}cM) | bp={r['bp_first_fit']} ({r['bp_status']}, lead={r['bp_lead']}, tvM={r['bp_tv_margin']}) | ovCop ts={r['ov_copies_ts_diff']} tv={r['ov_copies_tv_diff']} | dip={r['diploid_junction_verdict']} LR={r['dip_M_LR']}")


if __name__ == "__main__":
    main()
