#!/usr/bin/env python3
"""Stage 3D (runs on geekom, ~/jewish-genetics/.venv_study3/bin/python):
Stratifies SI-45.SG x MJ35 sharing rates by high-coverage (mj_gp99 >= 0.70) vs low-coverage
(< 0.70) using Study 22's exact stage1_sample_qc.tsv, checks MJ1 x MJ2 ancIBD overlap on all
5 SI-45.SG cross-site overlaps, and runs genetic_kinship.phase_review (PSS, raw partner alleles)
on the zero-conflict chr9:131.19-133.07 Mb overlap (SI-45.SG x I14850.AG x ROQ7).
"""
from __future__ import annotations

from collections import defaultdict
import csv
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path.home() / "genetic-network-discovery"))
from genetic_kinship.phase_review import PhasedDiploid, SingleAllele, review_phase, study40_replay_config

HOME = Path.home()
STUDY = Path(__file__).resolve().parent
OUT = STUDY / "outputs"
PUB = HOME / "jewish-genetics/shared_public"
SI45_ARCH = PUB / "derived_calls/sidon_erp114192"
H5_35_DIR = PUB / "derived_calls/norwich_prjeb55223/ancibd_h5_35"
MJ_PACKED_2M = HOME / "jewish-genetics/medieval_jewish_kinship/work/medieval_jewish_and_hist_2m.npz"
AADR_SNP = PUB / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
S22_OUT = HOME / "jewish-genetics/historical_network/22_levant_medieval_jewish_geva/outputs"
KG_REF_DIR = PUB / "refs/1000g_phase3_b37"
KG_PANEL_FILE = HOME / "jewish-genetics/jewish_founder_populations/06_shared_copies/work/integrated_call_samples_v3.20130502.ALL.panel"
BCFTOOLS = str(HOME / "jewish-genetics/tools/mamba_bio/bin/bcftools")


def write_tsv(p: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    cols = fields or list(rows[0].keys())
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    # 1. High-coverage vs low-coverage stratified sharing rates for SI-45.SG x MJ35
    qc_map = {}
    with (S22_OUT / "stage1_sample_qc.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qc_map[r["sample_id"]] = float(r["aut_gp99_frac"])

    mj_segs = list(csv.DictReader((OUT / "stage3b_si45_mj35_segments.tsv").open(), delimiter="\t"))
    s52_rates = list(csv.DictReader((OUT / "stage3b_si45_stratum_rates.tsv").open(), delimiter="\t"))

    # Distinct MJ samples by site and coverage tier
    with h5py.File(H5_35_DIR / "ch22.h5", "r") as f:
        samps35 = [x.decode() if isinstance(x, bytes) else str(x) for x in f["samples"][:]]
    samps34 = [s for s in samps35 if s != "I14852.AG"]

    def site_of(s: str) -> str:
        if s.startswith("ROQ"): return "Tarrega_1348"
        if s.startswith("SB"): return "Norwich_1190"
        return "Erfurt_1300"

    tier_groups = defaultdict(list)
    for s in samps34:
        gp99 = qc_map[s]
        tier = "high_cov_ge70" if gp99 >= 0.70 else "low_cov_lt70"
        tier_groups[(site_of(s), tier)].append(s)
        tier_groups[("All_MJ_34", tier)].append(s)

    out_rates = []
    for (grp, tier), slist in sorted(tier_groups.items()):
        sset = set(slist)
        sub150 = [r for r in mj_segs if r["is_replicate"] == "0" and r["target_id"] in sset and r["pass_s22_150"] == "1"]
        sub220 = [r for r in mj_segs if r["is_replicate"] == "0" and r["target_id"] in sset and r["pass_s52_220"] == "1"]
        raw_ok = [r for r in sub220 if r["raw_ratio_all"] != "NA" and float(r["raw_ratio_all"]) < 0.80 and float(r["raw_ratio_tv"]) < 0.85]
        ge6 = [r for r in sub220 if float(r["length_cm"]) >= 6.0]
        n = len(slist)
        out_rates.append(dict(
            stratum=grp, cov_tier=tier, n_inds=n,
            segs_ge150=len(sub150), cm_per_pair_ge150=round(sum(float(r["length_cm"]) for r in sub150) / n, 3),
            segs_ge220=len(sub220), cm_per_pair_ge220=round(sum(float(r["length_cm"]) for r in sub220) / n, 3),
            segs_ge220_raw_audited=len(raw_ok),
            cm_per_pair_ge220_raw_audited=round(sum(float(r["length_cm"]) for r in raw_ok) / n, 3),
            segs_ge6cm_220=len(ge6),
            max_cm_220=round(max([float(r["length_cm"]) for r in sub220], default=0.0), 3),
        ))
    # Append S52 modern & high-cov ancient strata for direct side-by-side comparison
    for sr in s52_rates:
        if sr["stratum"] not in ("Erfurt_1300", "Tarrega_1348", "Norwich_1190"):
            out_rates.append(dict(
                stratum=sr["stratum"], cov_tier="s52_ref", n_inds=int(sr["n_inds"]),
                segs_ge150=int(sr["segs_ge150"]), cm_per_pair_ge150=float(sr["cm_per_pair_ge150"]),
                segs_ge220=int(sr["segs_ge220"]), cm_per_pair_ge220=float(sr["cm_per_pair_ge220"]),
                segs_ge220_raw_audited="NA", cm_per_pair_ge220_raw_audited="NA",
                segs_ge6cm_220=int(sr["segs_ge6cm_220"]), max_cm_220=float(sr["max_cm_220"]),
            ))
    write_tsv(OUT / "stage3d_si45_highcov_rates.tsv", out_rates)
    print("[Stage 3D] Coverage-stratified SI-45.SG rates (>=220 SNPs/cM):")
    for r in out_rates:
        print(f"  {r['stratum']:18s} {r['cov_tier']:14s} (n={r['n_inds']:2d}): >=220={r['segs_ge220']:2d} ({r['cm_per_pair_ge220']:5.2f} cM/pair) | raw_ok={r['segs_ge220_raw_audited']} ({r['cm_per_pair_ge220_raw_audited']}) | >=6cM={r['segs_ge6cm_220']} max={r['max_cm_220']}", flush=True)

    # 2. Check MJ1 x MJ2 ancIBD overlap + phase_review on SI-45.SG x I14850.AG x ROQ7 (chr9:131.19-133.07 Mb)
    s22_ext = list(csv.DictReader((S22_OUT / "stage1_cluster_mj_extensions.tsv").open(), delimiter="\t"))
    ov_rows = list(csv.DictReader((OUT / "stage3b_si45_cross_site_overlaps.tsv").open(), delimiter="\t"))
    print("\n[Stage 3D] Checking MJ1 x MJ2 Study 22 ancIBD extensions on SI-45 cross-site overlaps:")
    for r in ov_rows:
        ch, m1, m2 = r["chrom"], r["mj1"], r["mj2"]
        c0, c1 = float(r["cm_start"]), float(r["cm_end"])
        hits = [e for e in s22_ext if e["chrom"] == ch and {e["mj1"], e["mj2"]} == {m1, m2} and min(float(e["end_cm"]), c1) > max(float(e["start_cm"]), c0)]
        print(f"  chr{ch}:{c0:.2f}-{c1:.2f}cM {m1}x{m2} (3wayConf={r['n_3way_conflict']}/{r['n_gp99_all3']}): S22_MJ_ext={len(hits)} {[e['length_cm'] for e in hits]}", flush=True)

    # Run phase_review (PSS, raw partner alleles) on SI-45.SG x I14850.AG x ROQ7 (chr9:140.301-143.985 cM)
    ch = 9
    cm0, cm1 = 140.301, 143.985
    with h5py.File(SI45_ARCH / f"ancibd_h5/ch{ch}.h5", "r") as f0, h5py.File(H5_35_DIR / f"ch{ch}.h5", "r") as f1:
        pos = f0["variants/POS"][:].astype(np.int32)
        cm_h5 = f0["variants/MAP"][:].astype(np.float64) * 100.0
        ref = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in f0["variants/REF"][:]], dtype=np.uint8)
        alt = np.array([ord(x.decode()[0]) if isinstance(x, bytes) else ord(str(x)[0]) for x in f0["variants/ALT"][:]], dtype=np.uint8)
        tv = ~(((ref == ord("A")) & (alt == ord("G"))) | ((ref == ord("G")) & (alt == ord("A"))) |
               ((ref == ord("C")) & (alt == ord("T"))) | ((ref == ord("T")) & (alt == ord("C"))))
        s1 = [x.decode() if isinstance(x, bytes) else str(x) for x in f1["samples"][:]]
        gt_si45 = f0["calldata/GT"][:, 0, :].astype(np.int8)
        gt_i14850 = f1["calldata/GT"][:, s1.index("I14850.AG"), :].astype(np.int8)
        gt_roq7 = f1["calldata/GT"][:, s1.index("ROQ7"), :].astype(np.int8)

    # Raw un-imputed alleles for SI-45 (lane1 pileup), I14850.AG, ROQ7
    pz = np.load(SI45_ARCH / "SI-45_lane1_raw_pileup.npz")
    rc, ac = pz[f"rc_{ch}"], pz[f"ac_{ch}"]
    raw_si45 = np.full(len(pos), -1, dtype=np.int8)
    raw_si45[rc > ac] = 0; raw_si45[ac > rc] = 1

    with np.load(MJ_PACKED_2M, allow_pickle=False) as zp:
        ch2, bp2 = zp["chrom"].astype(np.int16), zp["bp37"].astype(np.int32)
        gids = [str(x) for x in zp["genetic_id"]]
        pmat = zp["packed_mat"]
    n2 = len(bp2); idx_a = np.arange(n2, dtype=np.int32)
    k2i = {int(k): i for i, k in enumerate((ch2.astype(np.int64) * 10**9 + bp2.astype(np.int64)).tolist())}
    a1_2 = np.zeros(n2, dtype=np.uint8); a2_2 = np.zeros(n2, dtype=np.uint8)
    with AADR_SNP.open() as f:
        for ln in f:
            p = ln.split()
            if p[1].isdigit() and int(p[1]) == ch:
                i = k2i.get(ch * 10**9 + int(float(p[3])))
                if i is not None: a1_2[i] = ord(p[4][0]); a2_2[i] = ord(p[5][0])
    m2c = ch2 == ch
    b2j = {int(b): j for j, b in enumerate(bp2[m2c].tolist())}
    a1c, a2c = a1_2[m2c], a2_2[m2c]
    def get_raw_mj(gid):
        gv = ((pmat[gids.index(gid)][idx_a >> 2] >> (6 - 2 * (idx_a & 3))) & 3).astype(np.uint8)[m2c]
        out = np.full(len(pos), -1, dtype=np.int8)
        for hi, b in enumerate(pos.tolist()):
            j = b2j.get(b)
            if j is None or gv[j] not in (0, 2): continue
            if a1c[j] == ref[hi] and a2c[j] == alt[hi]: out[hi] = 0 if gv[j] == 2 else 1
            elif a1c[j] == alt[hi] and a2c[j] == ref[hi]: out[hi] = 1 if gv[j] == 2 else 0
        return out
    raw_i14850 = get_raw_mj("I14850.AG")
    raw_roq7 = get_raw_mj("ROQ7")

    # Query 1000G chr9 EUR & ALL AC/AN on 129-135 Mb
    eur_s, all_s = [], []
    with KG_PANEL_FILE.open() as f:
        h = f.readline().strip().split()
        is_, isup = h.index("sample"), h.index("super_pop")
        for ln in f:
            p = ln.strip().split()
            if len(p) > max(is_, isup):
                all_s.append(p[is_])
                if p[isup] == "EUR": eur_s.append(p[is_])
    eur_f = STUDY / "work/kg_eur503.txt"; all_f = STUDY / "work/kg_all2504.txt"
    eur_f.write_text("\n".join(eur_s) + "\n"); all_f.write_text("\n".join(all_s) + "\n")
    bcf = KG_REF_DIR / "ALL.chr9.biallelic_snps.bcf"
    def q_ac(sf):
        p1 = subprocess.Popen([BCFTOOLS, "view", "-S", str(sf), "-r", "9:129000000-135000000", "-m2", "-M2", "-v", "snps", "-Ou", str(bcf)], stdout=subprocess.PIPE)
        p2 = subprocess.Popen([BCFTOOLS, "query", "-f", "%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n"], stdin=p1.stdout, stdout=subprocess.PIPE, text=True)
        p1.stdout.close()
        out = {}
        for ln in p2.stdout:
            ps, r_, a_, acs, ans = ln.rstrip("\n").split("\t")
            if len(r_) == 1 and len(a_) == 1:
                out[int(ps)] = (r_.upper(), a_.upper(), int(acs), int(ans) - int(acs))
        p2.wait(); p1.wait()
        return out
    eur_ac, all_ac = q_ac(eur_f), q_ac(all_f)

    khi, o1e, o0e, o1a, o0a = [], [], [], [], []
    for hi in np.where((cm_h5 >= cm0 - 1.5) & (cm_h5 <= cm1 + 1.5))[0]:
        bp = int(pos[hi])
        if bp in eur_ac and bp in all_ac:
            er, ea, e1, e0 = eur_ac[bp]; ar, aa, a1, a0 = all_ac[bp]
            if (er, ea) == (chr(int(ref[hi])), chr(int(alt[hi]))) and (ar, aa) == (er, ea):
                khi.append(hi); o1e.append(e1); o0e.append(e0); o1a.append(a1); o0a.append(a0)
    khi = np.array(khi, dtype=np.int32)
    ppl_d = {"SI-45.SG": (gt_si45[khi], raw_si45[khi]), "I14850.AG": (gt_i14850[khi], raw_i14850[khi]), "ROQ7": (gt_roq7[khi], raw_roq7[khi])}
    cfg = study40_replay_config("PSS", mode="challenge")
    pr_rows = []
    for ptag, ppl in [("focal_SI45", ["SI-45.SG","I14850.AG","ROQ7"]), ("focal_I14850", ["I14850.AG","SI-45.SG","ROQ7"]), ("focal_ROQ7", ["ROQ7","SI-45.SG","I14850.AG"])]:
        obs = [PhasedDiploid(ppl_d[ppl[0]][0]), SingleAllele(ppl_d[ppl[1]][1]), SingleAllele(ppl_d[ppl[2]][1])]
        for rp, ones, zeros in [("EUR", np.array(o1e, dtype=np.int32), np.array(o0e, dtype=np.int32)),
                                ("ALL", np.array(o1a, dtype=np.int32), np.array(o0a, dtype=np.int32))]:
            res = review_phase(dict(people=ppl, marker_stage="unspaced", chrom=np.full(len(khi), ch, dtype=np.int32),
                                    bp=pos[khi].astype(np.int64), cm=cm_h5[khi], tv=tv[khi],
                                    ones=ones, zeros=zeros, observations=obs), "PSS", (ch, cm0, cm1), config=cfg)
            sp, fh = res.sumprod_pooled, res.fhmm_pooled
            fhm = float(np.mean(res.orientation_fhmm.bin_common)) if res.orientation_fhmm is not None else float("nan")
            pr_rows.append(dict(
                trio="SI45_chr9_CL09", perm=ptag, ref_panel=rp, people=",".join(ppl),
                used_ts=res.coverage.used_ts, used_tv=res.coverage.used_tv,
                event_label=res.event_label, sp_map=sp.map_class if sp else "NA",
                sp_p_cont=f"{sp.post['continuous']:.4f}" if sp else "NA",
                sp_p_bg=f"{sp.post['background_subgroup']:.4f}" if sp else "NA",
                fh_mean_common=f"{fhm:.4f}" if np.isfinite(fhm) else "NA",
                flags=";".join(res.flags) if res.flags else "none",
            ))
    write_tsv(OUT / "stage3d_si45_chr9_phase_review.tsv", pr_rows)
    print("\n[Stage 3D] SI-45.SG x I14850.AG x ROQ7 chr9 phase_review:")
    for r in pr_rows:
        print(" ", r)


if __name__ == "__main__":
    main()
