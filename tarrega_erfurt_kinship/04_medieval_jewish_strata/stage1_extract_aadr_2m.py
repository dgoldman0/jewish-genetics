#!/usr/bin/env python3
"""
Stage 1: Stream strictly public AADR v66.p1 2M TGENO archive to extract selected ancient/medieval
sources, deep qpWave/qpAdm Right outgroups, and medieval Jewish targets (Erfurt + Norwich) into a
compact compressed NPZ for ADMIXTOOLS 8.0.2 on the compute workstation.

Strictly public datasets only; records SHA-256 provenance manifest in outputs/inputs.tsv.
"""
from __future__ import annotations

import collections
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
EN_NPZ = Path(os.environ["EN_PUBLIC_NPZ"])

# Group selection specs: (label_in_study4, [source_ind_group_names], max_n, min_1240k_snps, require_dg)
GROUP_SPECS = [
    # --- Deep Right Outgroups (15 populations) ---
    ("Mbuti", ["Mbuti"], 12, 500_000, True),
    ("Yoruba", ["Yoruba"], 12, 500_000, True),
    ("Han", ["Han"], 12, 500_000, True),
    ("Papuan", ["Papuan"], 12, 500_000, True),
    ("Karitiana", ["Karitiana"], 12, 500_000, True),
    ("Russia_UstIshim", ["Russia_UstIshim_IUP"], 1, 500_000, False),
    ("Russia_Kostenki", ["Russia_Kostenki_UP"], 1, 500_000, False),
    ("Ethiopia_Mota", ["Ethiopia_MotaCave_4500BP"], 1, 500_000, False),
    ("Morocco_Iberomaurusian", ["Morocco_Iberomaurusian"], 6, 200_000, False),
    ("Israel_Natufian", ["Israel_Natufian"], 6, 80_000, False),
    ("Turkey_N", ["Turkey_N"], 20, 500_000, False),
    ("Iran_GanjDareh_N", ["Iran_GanjDareh_N"], 12, 200_000, False),
    ("Georgia_Kotias", ["Georgia_KotiasKlde_Mesolithic"], 2, 500_000, False),
    ("Luxembourg_Loschbour", ["Luxembourg_Loschbour_Mesolithic"], 1, 500_000, False),
    ("Russia_Karelia_HG", ["Russia_Karelia_Mesolithic"], 10, 200_000, False),
    ("Russia_Samara_Yamnaya", ["Russia_Samara_EBA_Yamnaya"], 15, 500_000, False),

    # --- Ancient & Medieval Candidate Sources ---
    # Levantine
    ("Israel_MLBA", ["Israel_MLBA"], 20, 350_000, False),
    ("Lebanon_IA3", ["Lebanon_IA3"], 8, 250_000, False),
    ("Lebanon_Roman", ["Lebanon_ImperialRoman", "Lebanon_LateAntiquity_ImperialRoman_Roman"], 6, 500_000, False),
    ("Lebanon_Medieval", ["Lebanon_Medieval"], 7, 250_000, False),
    # Italian / Roman / Sicilian
    ("Italy_ImperialRoman", ["Italy_Lazio_ImperialRoman_Roman"], 18, 400_000, False),
    ("Italy_LateAntiquity", ["Italy_Lazio_LateAntiquity_Roman"], 14, 400_000, False),
    ("Italy_Medieval", ["Italy_Lazio_Medieval_EarlyModern"], 14, 400_000, False),
    ("Italy_Sicily_IA", ["Italy_Sicily_IA_a_IA_b_Sicani"], 15, 400_000, False),
    ("Italy_North_EarlyMed", ["Italy_Piedmont_North_EarlyMedieval_Lombards-1"], 10, 400_000, False),
    # Western European (France / Spain / England)
    ("France_IA_GrandEst", ["France_GrandEst_IA2"], 16, 400_000, False),
    ("France_South_IA", ["France_SouthEast_IA2", "France_Occitanie_Gard_IA"], 10, 250_000, False),
    ("France_Medieval_SG", ["France_Medieval"], 3, 200_000, False),
    ("French_DG", ["French"], 12, 500_000, True),
    ("Spain_LateAntiquity", ["Spain_LateAntiquity_Christian"], 20, 400_000, False),
    ("Spain_Medieval", ["Spain_Medieval"], 6, 200_000, False),
    ("Spain_Medieval_Islamic", ["Spain_Medieval_Islamic"], 10, 200_000, False),
    ("Spanish_DG", ["Spanish"], 12, 500_000, True),
    ("England_Medieval", ["England_Cambridgeshire_Medieval"], 18, 400_000, False),
    # North African (Maghrebi / Berber / Punic)
    ("Algeria_Numidia_Berber", ["Algeria_Numidia_Roman_Berber"], 3, 400_000, False),
    ("Canary_Guanche", ["Canary_Guanche"], 4, 250_000, False),
    ("Morocco_EN", ["Morocco_EN"], 6, 200_000, False),
    ("Tunisia_Punic", ["Tunisia_Punic"], 16, 400_000, False),
    ("Tunisia_Punic_Africa", ["Tunisia_Punic-oAfrica", "Tunisia_Punic-oAfrica2"], 10, 400_000, False),
    ("Mozabite_DG", ["Mozabite"], 12, 500_000, True),
    # Central & Eastern European (Slavic / Germanic)
    ("Poland_EarlySlav", ["Poland_EarlySlav", "Poland_EarlyMedieval_Slav"], 30, 80_000, False),
    ("Czech_EarlySlav", ["Czechia_EarlyMedieval_EarlySlav", "Czechia_Medieval"], 6, 200_000, False),
    ("Germany_Medieval_Saxon", ["Germany_Drantum_Medieval_Saxon", "Germany_Anderten_Medieval_Saxon"], 18, 400_000, False),
    ("Hungary_Medieval", ["Hungary_Medieval"], 18, 400_000, False),
    ("Russian_DG", ["Russian"], 12, 500_000, True),
]

# Explicit medieval Jewish target IDs (primary best per individual + .AG/.SG capture-bias tech controls!)
ERFURT_ME_CORE = [
    "I13867.AG", "I14736.AG", "I13864.AG", "I14741.AG.TW", "I14903.AG",
    "I13863.AG.TW", "I13865.AG", "I14851.AG", "I14737.AG", "I13870.AG",
    "I13861.AG", "I14739.AG",
]
ERFURT_I14852 = ["I14852.AG.TW"]
ERFURT_EU_SG = ["I14738.SG", "I14740.SG", "I14847.SG"]
ERFURT_EU_AG_REPS = ["I14738.AG", "I14740.AG", "I14847.AG"]  # Capture-technology symmetry gate!
ERFURT_EU_AG_REST = [
    "I13862.AG", "I14904.AG", "I13866.AG", "I13868.AG",
    "I13869.AG", "I14897.AG.TW", "I14850.AG", "I14853.AG",
]
NORWICH_PRIM = ["SB604.SG", "SB605.SG", "SB676.SG"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    print("=== STAGE 1: Selecting Public AADR v66.p1 2M Roster ===", flush=True)

    # 1. Load 2M .ind
    ind_rows = []
    gid_to_ind = {}
    with AADR_2M_IND.open() as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                ind_rows.append((idx, p[0], p[1], p[2]))
                gid_to_ind[p[0]] = (idx, p[1], p[2])
    n_ind_total = len(ind_rows)
    print(f"Loaded {n_ind_total:,} rows from AADR 2M .ind", flush=True)

    # 2. Load .anno metadata (Individual ID, 1240k SNPs, ASSESSMENT)
    anno = {}
    with AADR_ANNO.open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        col_a = next(i for i, h in enumerate(hdr) if h.strip() == "ASSESSMENT")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(26, col_a):
                continue
            gid = c[0]
            if gid not in gid_to_ind:
                continue
            snps = int(c[26]) if c[26].isdigit() else (int(c[25]) if c[25].isdigit() else 0)
            anno[gid] = (c[2], snps, c[col_a].strip())

    selected = []  # list of (row_idx, gid, sex, study4_group, orig_group, snps, assess)
    seen_row_idx = set()

    def add_explicit(gids: list[str], grp_lbl: str):
        for gid in gids:
            assert gid in gid_to_ind, f"Missing expected medieval Jewish ID in 2M .ind: {gid}"
            ridx, sex, ogrp = gid_to_ind[gid]
            iid, snps, ass = anno.get(gid, (gid, -1, "NA"))
            if ridx not in seen_row_idx:
                seen_row_idx.add(ridx)
                selected.append((ridx, gid, sex, grp_lbl, ogrp, snps, ass))

    add_explicit(ERFURT_ME_CORE, "Erfurt_ME_core")
    add_explicit(ERFURT_I14852, "Erfurt_I14852")
    add_explicit(ERFURT_EU_SG, "Erfurt_EU_SG")
    add_explicit(ERFURT_EU_AG_REPS, "Erfurt_EU_AG_rep")
    add_explicit(ERFURT_EU_AG_REST, "Erfurt_EU_AG")
    add_explicit(NORWICH_PRIM, "Norwich_1190")

    # Select source & outgroup populations cleanly (deduplicated by Individual ID, PASS/PROVISIONAL_PASS/MERGE_PASS only)
    for grp_lbl, src_names, max_n, min_snps, req_dg in GROUP_SPECS:
        src_set = set(src_names)
        cands = []
        for ridx, gid, sex, ogrp in ind_rows:
            if ogrp not in src_set or ridx in seen_row_idx:
                continue
            if req_dg and not gid.endswith(".DG"):
                continue
            iid, snps, ass = anno.get(gid, (gid, 0, "NO_ANNO"))
            ass_u = ass.upper()
            if not (ass_u.startswith("PASS") or ass_u.startswith("PROVISIONAL_PASS") or ass_u.startswith("MERGE_PASS")):
                continue
            if snps < min_snps:
                continue
            cands.append((snps, ridx, gid, sex, iid, ogrp, ass))
        # Sort by SNP count descending, deduplicate by Individual ID
        cands.sort(key=lambda x: -x[0])
        seen_iid = set()
        kept = 0
        for snps, ridx, gid, sex, iid, ogrp, ass in cands:
            if iid in seen_iid:
                continue
            seen_iid.add(iid)
            seen_row_idx.add(ridx)
            selected.append((ridx, gid, sex, grp_lbl, ogrp, snps, ass))
            kept += 1
            if kept >= max_n:
                break
        if kept == 0:
            print(f"  WARNING: 0 samples selected for {grp_lbl}!", flush=True)
        else:
            print(f"  {grp_lbl:24s}: kept {kept:2d} (top SNP={cands[0][0]:,})", flush=True)

    selected.sort(key=lambda x: x[0])
    print(f"\nTotal selected public AADR 2M rows: {len(selected)} (streaming 2M.geno.zst...)", flush=True)

    # Save roster table
    with (OUT / "aadr_source_roster.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["aadr_row_idx", "genetic_id", "sex", "study4_group", "aadr_orig_group", "snps_1240k", "assessment"])
        for row in selected:
            w.writerow(row)

    # 3. Stream 2M.geno.zst sequentially (TGENO: 48-byte header, individual-major rlen bytes per sample!)
    proc = subprocess.Popen(["zstdcat", str(AADR_2M_ZST)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)
    hdr_bytes = proc.stdout.read(48)
    hdr_str = hdr_bytes.split(b"\x00")[0].decode("ascii").split()
    assert hdr_str[0] == "TGENO", f"Unexpected header: {hdr_str}"
    n_ind_hdr, n_snp_hdr = int(hdr_str[1]), int(hdr_str[2])
    assert n_ind_hdr == n_ind_total, f"Header n_ind {n_ind_hdr} != .ind {n_ind_total}"
    rlen = (n_snp_hdr + 3) // 4
    print(f"TGENO verified: n_ind={n_ind_hdr:,}, n_snp={n_snp_hdr:,}, rlen={rlen:,} bytes/row", flush=True)

    sel_idx_map = {row[0]: pos for pos, row in enumerate(selected)}
    packed_mat = np.empty((len(selected), rlen), dtype=np.uint8)

    n_read = 0
    n_kept = 0
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen)
        if len(buf) != rlen:
            raise RuntimeError(f"Short read at row {i}: {len(buf)} != {rlen}")
        n_read += 1
        pos = sel_idx_map.get(i)
        if pos is not None:
            packed_mat[pos] = np.frombuffer(buf, dtype=np.uint8)
            n_kept += 1
            if n_kept == len(selected):
                break
    proc.terminate()
    proc.wait()
    assert n_kept == len(selected)
    print(f"Extracted {n_kept} rows after scanning {n_read:,}/{n_ind_hdr:,} rows in {time.time()-t0:.1f}s.", flush=True)

    np.savez_compressed(
        WORK / "aadr_selected_tgeno.npz",
        packed_mat=packed_mat,
        n_snp_2m=np.int64(n_snp_hdr),
        genetic_id=np.array([r[1] for r in selected], dtype=object),
        sex=np.array([r[2] for r in selected], dtype=object),
        study4_group=np.array([r[3] for r in selected], dtype=object),
        aadr_orig_group=np.array([r[4] for r in selected], dtype=object),
    )

    # 4. Write public provenance manifest (public accessions & SHA-256 checksums only)
    manifest = [
        ("AADR_v66p1_2M_TGENO_ZST", AADR_2M_ZST, "Public AADR v66.p1 2M compatibility genotype archive (strictly public selected rows only)"),
        ("AADR_v66p1_2M_IND", AADR_2M_IND, "Public AADR v66.p1 2M compatibility individual metadata"),
        ("AADR_v66p1_1240K_ANNO", AADR_ANNO, "Public AADR v66.p1 sample QC, dates, and SNP depth annotations"),
        ("PRJEB107193_Tarrega_11_called_2M", ROQ_NPZ, "Public 11 medieval 1348 CE Tàrrega burials called on 1,145,078 AADR 2M SNPs"),
        ("AADR_v66p1_Erfurt_Norwich_50_2M", EN_NPZ, "Public 44 Erfurt + 6 Norwich rows on 1,145,078 AADR 2M SNPs (extraction verification control)"),
    ]
    with (OUT / "inputs.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["public_dataset", "bytes", "sha256", "note"])
        for lbl, p, note in manifest:
            w.writerow([lbl, p.stat().st_size, sha256_file(p), note])
    print(f"Wrote work/aadr_selected_tgeno.npz and outputs/inputs.tsv in {time.time()-t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
