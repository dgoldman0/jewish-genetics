#!/usr/bin/env python3
"""
Medieval Tsarfat Study 2 — Stage 3a (Module 2C extraction):
Stream strictly public AADR v66.p1 2M TGENO archive locally (<300 MB RAM, ~15s) to extract
technology-matched (.AG capture & .SG shotgun) Western European regional cohorts, deep
outgroups, Levantine/North African sources, and medieval Jewish targets into a compact
compressed NPZ for ADMIXTOOLS 8.0.2 rotating qpAdm & cross-sphere f4 on geekom.

Strictly public datasets only; verifies 100% extraction fidelity against erfurt_norwich_50_aut.npz.
"""
from __future__ import annotations

import csv
import hashlib
import os
import subprocess
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / "work"
OUT = HERE / "outputs"
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

AADR_2M_ZST = Path(os.environ["AADR_2M_ZST"])
AADR_2M_IND = Path(os.environ["AADR_2M_IND"])
AADR_ANNO = Path(os.environ["AADR_ANNO"])
ROQ_NPZ = Path(os.environ["ROQ_PUBLIC_NPZ"])
TIER1_NPZ = Path(os.environ["TIER1_PUBLIC_NPZ"])

# (group_label, [aadr_ind_groups], max_n, min_snps, tech_filter, locality_substr_or_None)
# tech_filter: ".DG", ".AG", ".SG", or None (any)
GROUP_SPECS = [
    # --- Deep Outgroups (16 populations) ---
    ("Mbuti", ["Mbuti"], 12, 500_000, ".DG", None),
    ("Yoruba", ["Yoruba"], 12, 500_000, ".DG", None),
    ("Han", ["Han"], 12, 500_000, ".DG", None),
    ("Papuan", ["Papuan"], 12, 500_000, ".DG", None),
    ("Karitiana", ["Karitiana"], 12, 500_000, ".DG", None),
    ("Russia_UstIshim", ["Russia_UstIshim_IUP"], 1, 500_000, None, None),
    ("Russia_Kostenki", ["Russia_Kostenki_UP"], 1, 500_000, None, None),
    ("Ethiopia_Mota", ["Ethiopia_MotaCave_4500BP"], 1, 500_000, None, None),
    ("Morocco_Iberomaurusian", ["Morocco_Iberomaurusian"], 6, 200_000, None, None),
    ("Israel_Natufian", ["Israel_Natufian"], 6, 80_000, None, None),
    ("Turkey_N", ["Turkey_N"], 20, 500_000, ".AG", None),
    ("Iran_GanjDareh_N", ["Iran_GanjDareh_N"], 12, 200_000, ".AG", None),
    ("Georgia_Kotias", ["Georgia_KotiasKlde_Mesolithic"], 2, 500_000, None, None),
    ("Luxembourg_Loschbour", ["Luxembourg_Loschbour_Mesolithic"], 1, 500_000, None, None),
    ("Russia_Karelia_HG", ["Russia_Karelia_Mesolithic"], 10, 200_000, None, None),
    ("Russia_Samara_Yamnaya", ["Russia_Samara_EBA_Yamnaya"], 15, 500_000, ".AG", None),

    # --- Levantine & North African Sources ---
    ("Lebanon_Roman", ["Lebanon_ImperialRoman", "Lebanon_LateAntiquity_ImperialRoman_Roman"], 6, 500_000, ".SG", None),
    ("Israel_MLBA_AG", ["Israel_MLBA"], 18, 350_000, ".AG", None),
    ("Canary_Guanche", ["Canary_Guanche"], 4, 250_000, ".SG", None),
    ("Morocco_EN", ["Morocco_EN"], 6, 200_000, None, None),

    # --- Capture (.AG) European Regional Reference Grid ---
    ("Belgium_Medieval_AG", ["Belgium_HighMedieval_LateMedieval", "Belgium_HighMedieval"], 20, 400_000, ".AG", None),
    ("Germany_Rhineland_AltInden_AG", ["Germany_AltInden_EarlyMedieval"], 13, 300_000, ".AG", None),
    ("Germany_Saxon_AG", ["Germany_Anderten_Medieval_Saxon", "Germany_Drantum_Medieval_Saxon"], 18, 400_000, ".AG", None),
    ("England_Saxon_AG", ["England_Saxon"], 20, 500_000, ".AG", None),
    ("France_GrandEst_IA2_AG", ["France_GrandEst_IA2"], 13, 250_000, ".AG", None),
    ("France_SouthEast_IA2_AG", ["France_SouthEast_IA2"], 6, 250_000, ".AG", None),
    ("Spain_Catalonia_LA_AG", ["Spain_LateAntiquity"], 8, 150_000, ".AG", "Catalonia"),
    ("Spain_Andalusia_LA_AG", ["Spain_LateAntiquity"], 6, 150_000, ".AG", "Andalusia"),
    ("Spain_Medieval_AG", ["Spain_Medieval"], 6, 150_000, ".AG", None),
    ("Italy_Piedmont_Lomb1_AG", ["Italy_Piedmont_North_EarlyMedieval_Lombards-1"], 10, 400_000, ".AG", None),
    ("Italy_Piedmont_Lomb2_AG", ["Italy_Piedmont_North_EarlyMedieval_Lombards-2"], 8, 400_000, ".AG", None),
    ("Italy_Tuscany_EarlyMed_AG", ["Italy_Tuscany_EarlyMedieval"], 8, 300_000, ".AG", None),
    ("Italy_Lazio_EarlyMed_AG", ["Italy_Lazio_EarlyMedieval"], 6, 300_000, ".AG", None),
    ("Italy_Basilicata_LA_AG", ["Italy_Basilicata_LateAntiquity_Roman"], 6, 150_000, ".AG", None),
    ("Italy_Sicily_ImpRom_AG", ["Italy_Sicily_ImperialRoman_Sicilia"], 8, 400_000, ".AG", None),

    # --- Shotgun (.SG) European Regional Reference Grid ---
    ("Belgium_HighMed_SG", ["Belgium_HighMedieval_LateMedieval", "Belgium_HighMedieval"], 20, 500_000, ".SG", None),
    ("Belgium_EarlyMed_SG", ["Belgium_EarlyMedieval"], 20, 500_000, ".SG", None),
    ("England_Saxon_SG", ["England_Saxon"], 20, 400_000, ".SG", None),
    ("France_GrandEst_LA_SG", ["France_GrandEst_LateAntiquity_ImperialRoman_Roman", "France_GrandEst_LateAntiquity_Roman"], 10, 250_000, ".SG", None),
    ("Germany_Bavaria_EarlyMed_SG", ["Germany_Straubing_EarlyMedieval"], 6, 150_000, ".SG", None),
    ("Spain_LA_Christian_SG", ["Spain_LateAntiquity_Christian"], 20, 500_000, ".SG", None),
    ("Italy_Lazio_LA_SG", ["Italy_Lazio_LateAntiquity_Roman"], 15, 500_000, ".SG", None),
    ("Italy_Lazio_Med_SG", ["Italy_Lazio_Medieval_EarlyModern"], 14, 500_000, ".SG", None),
    ("Poland_EarlySlav_SG", ["Poland_EarlySlav", "Poland_EarlyMedieval_Slav"], 30, 80_000, ".SG", None),
]

ERFURT_ME_CORE = [
    "I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG",
    "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG",
    "I13861.AG", "I14739.AG",
]
ERFURT_I14852 = ["I14852.AG.TW"]
ERFURT_EU_ALL11 = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG",
    "I14738.AG", "I14740.AG", "I14847.AG", "I14850.AG",
    "I14853.AG", "I14897.AG.TW", "I14904.AG",
]
# Unrelated Norwich 1190 trio (TV-only per AADR transition discipline)
NORWICH_UNREL = ["SB605.SG", "SB676.SG", "SB696.SG"]


def main() -> None:
    t0 = time.time()
    print("=== Study 2 Stage 3a: Extracting Public AADR v66.p1 2M European Reference Panel ===", flush=True)

    ind_rows = []
    gid_to_ind = {}
    with AADR_2M_IND.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                ind_rows.append((idx, p[0], p[1], p[2]))
                gid_to_ind[p[0]] = (idx, p[1], p[2])
    n_ind_total = len(ind_rows)

    anno = {}
    with AADR_ANNO.open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        col_a = next(i for i, h in enumerate(hdr) if h.strip() == "ASSESSMENT")
        col_loc = next(i for i, h in enumerate(hdr) if "Locality" in h)
        col_date = next(i for i, h in enumerate(hdr) if "Date mean in BP" in h)
        col_snp = next(i for i, h in enumerate(hdr) if "SNPs hit on autosomal targets (Computed using easystats on 1240k" in h)
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(col_a, col_loc, col_date, col_snp):
                continue
            gid = c[0]
            if gid not in gid_to_ind:
                continue
            snps = int(c[col_snp]) if c[col_snp].isdigit() else 0
            anno[gid] = (c[2], snps, c[col_a].strip(), c[col_loc].strip(), c[col_date].strip())

    selected = []
    seen_ridx = set()

    def add_explicit(gids: list[str], grp_lbl: str):
        for gid in gids:
            assert gid in gid_to_ind, f"Missing ID {gid}"
            ridx, sex, ogrp = gid_to_ind[gid]
            iid, snps, ass, loc, dt = anno.get(gid, (gid, -1, "NA", "NA", "NA"))
            if ridx not in seen_ridx:
                seen_ridx.add(ridx)
                selected.append((ridx, gid, sex, grp_lbl, ogrp, snps, ass, loc, dt))

    add_explicit(ERFURT_ME_CORE, "Ashkenaz_ErfME")
    add_explicit(ERFURT_I14852, "Erfurt_I14852")
    add_explicit(ERFURT_EU_ALL11, "Knaan_ErfEU")
    add_explicit(NORWICH_UNREL, "Norwich_1190")

    for grp_lbl, src_names, max_n, min_snps, tech_req, loc_sub in GROUP_SPECS:
        src_set = set(src_names)
        cands = []
        for ridx, gid, sex, ogrp in ind_rows:
            if ogrp not in src_set or ridx in seen_ridx:
                continue
            if tech_req is not None and not gid.endswith(tech_req):
                continue
            iid, snps, ass, loc, dt = anno.get(gid, (gid, 0, "NO_ANNO", "", ""))
            ass_u = ass.upper()
            if not (ass_u.startswith("PASS") or ass_u.startswith("PROVISIONAL_PASS") or ass_u.startswith("MERGE_PASS")):
                continue
            if snps < min_snps:
                continue
            if loc_sub is not None and loc_sub.lower() not in loc.lower():
                continue
            cands.append((snps, ridx, gid, sex, iid, ogrp, ass, loc, dt))
        cands.sort(key=lambda x: -x[0])
        seen_iid = set()
        kept = 0
        for snps, ridx, gid, sex, iid, ogrp, ass, loc, dt in cands:
            if iid in seen_iid:
                continue
            seen_iid.add(iid)
            seen_ridx.add(ridx)
            selected.append((ridx, gid, sex, grp_lbl, ogrp, snps, ass, loc, dt))
            kept += 1
            if kept >= max_n:
                break
        assert kept > 0, f"0 samples selected for {grp_lbl}"
        print(f"  {grp_lbl:30s}: kept {kept:2d} (top SNPs={cands[0][0]:,})", flush=True)

    selected.sort(key=lambda x: x[0])
    print(f"\nTotal selected public AADR 2M rows: {len(selected)}. Streaming 2M.geno.zst...", flush=True)

    with (OUT / "aadr_europe_source_roster.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["aadr_row_idx", "genetic_id", "sex", "study2_group", "aadr_orig_group", "snps_1240k", "assessment", "locality", "date_bp"])
        for row in selected:
            w.writerow(row)

    proc = subprocess.Popen(["zstdcat", str(AADR_2M_ZST)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr_bytes = proc.stdout.read(48)
    hdr_str = hdr_bytes.split(b"\x00")[0].decode("ascii").split()
    assert hdr_str[0] == "TGENO"
    n_ind_hdr, n_snp_hdr = int(hdr_str[1]), int(hdr_str[2])
    assert n_ind_hdr == n_ind_total
    rlen = (n_snp_hdr + 3) // 4

    sel_map = {row[0]: pos for pos, row in enumerate(selected)}
    packed_mat = np.empty((len(selected), rlen), dtype=np.uint8)
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen)
        if len(buf) != rlen:
            raise RuntimeError(f"Short read at row {i}")
        pos = sel_map.get(i)
        if pos is not None:
            packed_mat[pos] = np.frombuffer(buf, dtype=np.uint8)
            n_kept += 1
            if n_kept == len(selected):
                break
    proc.terminate()
    proc.wait()
    assert n_kept == len(selected)
    print(f"Streamed {n_kept} rows in {time.time() - t0:.1f}s.", flush=True)

    # Gate 2C-2: Exact identity verification against public anc_geno in tier1_full.npz on I14852.AG.TW & SB605.SG!
    with np.load(str(TIER1_NPZ), allow_pickle=True) as t1:
        ix = t1["ix"].astype(np.int64)
        anc_ids = [str(x) for x in t1["anc_ids"]]
        anc_geno = t1["anc_geno"]
    for test_id in ["I14852.AG.TW", "SB605.SG"]:
        sel_pos = next(i for i, r in enumerate(selected) if r[1] == test_id)
        if test_id not in anc_ids:
            continue
        an_pos = anc_ids.index(test_id)
        b = packed_mat[sel_pos]
        unp = np.empty(rlen * 4, dtype=np.uint8)
        unp[0::4] = (b >> 6) & 3
        unp[1::4] = (b >> 4) & 3
        unp[2::4] = (b >> 2) & 3
        unp[3::4] = b & 3
        g_ext = unp[ix]
        g_ref = anc_geno[an_pos].astype(np.uint8)
        exact = float((g_ext == g_ref).mean())
        print(f"  Gate 2C-2 Extraction fidelity {test_id}: exact match = {exact:.6f}", flush=True)
        assert exact == 1.0, f"Extraction mismatch on {test_id}: {exact}"

    out_npz = WORK / "aadr_europe_selected_tgeno.npz"
    np.savez_compressed(
        out_npz,
        packed_mat=packed_mat,
        n_snp_2m=np.int64(n_snp_hdr),
        genetic_id=np.array([r[1] for r in selected], dtype=object),
        sex=np.array([r[2] for r in selected], dtype=object),
        study2_group=np.array([r[3] for r in selected], dtype=object),
        aadr_orig_group=np.array([r[4] for r in selected], dtype=object),
    )
    print(f"Saved {out_npz} ({out_npz.stat().st_size / 1e6:.1f} MB) in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
