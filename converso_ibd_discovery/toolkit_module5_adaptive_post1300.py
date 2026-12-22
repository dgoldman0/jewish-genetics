#!/usr/bin/env python3
"""Historical Adaptive Kinship screen and exploratory interval comparisons.

The run included 234 comparison records and 45 medieval records. The initial
copy-model parser expected a missing summary field. Module 7 reads checks
for the selected triples. See README.md for eligibility and duplicate assays.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HOME = Path.home()
BASE = HOME / "jewish-genetics" / "converso_ibd_discovery" / "work"
TOOLKIT_ROOT = BASE / "toolkit_ro"
sys.path.insert(0, str(TOOLKIT_ROOT))

from genetic_kinship import copies as gk_copies  # noqa: E402

WORK = BASE / "toolkit_post1300"
WORK.mkdir(parents=True, exist_ok=True)
AK_DIR = WORK / "ak_panel"
AK_DIR.mkdir(parents=True, exist_ok=True)

AADR_2M_ZST = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "2M.geno.zst"
AADR_2M_IND = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
AADR_2M_SNP = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
AADR_ANNO = HOME / "adna-cross-site-kinship" / "02_pacific" / "work" / "v66.p1_1240K.aadr.PUB.anno"
SNP_GRID_NPZ = Path(os.environ["AADR_PUBLIC_GRID_NPZ"])
ROQ_NPZ = Path(os.environ["TARREGA_PUBLIC_CALLS_NPZ"])
JEWISH_LOCI_TSV = BASE / "toolkit_inputs" / "loci.tsv"

TAR_7 = {"ROQ1", "ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"}
ERF_EU = {
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.AG",
    "I14847.AG", "I14897.AG.TW", "I14904.AG", "I13870.AG",
}


def to_float(s: str):
    try:
        return float(s)
    except Exception:
        return None


def classify_target(pol: str, grp: str, yr: float) -> str | None:
    gl = grp.lower()
    if "jew" in gl:
        return None
    if pol == "Portugal" and yr >= 1300:
        return "Portugal_EarlyModern" if "kingdom" in gl or "napoleon" in gl else "Portugal_LateIslamic"
    if pol == "Spain" and yr >= 1300:
        return "Spain_Nazari_LateMed"
    if pol == "Italy" and yr >= 1340:
        return "Italy_Lazio_Sardinia_EM"
    if pol in ("Turkey", "Serbia") and yr >= 1380 and "ottoman" in gl:
        return "Ottoman_Turkey_Serbia"
    if pol == "Belgium" and yr >= 1400 and "earlymodern" in gl:
        return "Belgium_EarlyModern"
    if pol == "United Kingdom" and grp == "England_Cambridgeshire_Medieval_EarlyModern" and yr >= 1500:
        return "England_EarlyModern_Ctrl"
    if pol in ("Mexico", "Peru", "Argentina", "Brazil", "Colombia", "Cuba", "Dominican Republic", "Sint Maarten", "Panama", "Chile"):
        if any(k in gl for k in ("colonial", "oeurope", "historic")):
            return "Colonial_Americas"
    if pol == "USA" and ("ohigheuropean" in gl or "african_european" in gl):
        return "Colonial_USA_Admixed"
    return None


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for blk in iter(lambda: f.read(4 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def pack_2bit(G: np.ndarray) -> np.ndarray:
    """Pack (n_ind, n_snp) uint8 array with values in {0,1,2,3} into 4-per-byte high-bits-first."""
    n_ind, n_snp = G.shape
    pad = (-n_snp) % 4
    if pad:
        Gp = np.pad(G, ((0, 0), (0, pad)), constant_values=3)
    else:
        Gp = G
    Gp = Gp.reshape(n_ind, -1, 4)
    return ((Gp[:, :, 0] << 6) | (Gp[:, :, 1] << 4) | (Gp[:, :, 2] << 2) | Gp[:, :, 3]).astype(np.uint8)


def main() -> None:
    t0 = time.time()
    print("=== Toolkit Module 5: Adaptive Kinship + Genetic Kinship on archaeological comparison and medieval reference records ===", flush=True)

    with np.load(str(SNP_GRID_NPZ), allow_pickle=True) as z:
        grid_ix = z["ix"].astype(np.int64)
        grid_chr = z["chrom"].astype(np.int16)
        grid_bp = z["bp37"].astype(np.int32)
        grid_cm = z["cm"].astype(np.float64)
        grid_tv = z["is_tv"].astype(bool)
    n_grid = len(grid_ix)

    # Extract exact .snp lines for grid_ix to build markers.snp for adaptive_kinship
    snp_path = AK_DIR / "markers.snp"
    if not snp_path.exists():
        grid_set = set(grid_ix.tolist())
        lines_out = []
        with AADR_2M_SNP.open("r", encoding="utf-8", errors="replace") as f:
            for idx, line in enumerate(f):
                if idx in grid_set:
                    lines_out.append(line)
        assert len(lines_out) == n_grid, f"Expected {n_grid} snp lines, got {len(lines_out)}"
        snp_path.write_text("".join(lines_out), encoding="utf-8")
    snp_sha = sha256_file(snp_path)
    print(f"Prepared markers.snp ({n_grid:,} sites, sha256={snp_sha[:12]}...)", flush=True)

    # Read AADR 2M .ind
    gid_to_ridx = {}
    with AADR_2M_IND.open("r", encoding="utf-8", errors="replace") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3:
                gid_to_ridx[p[0]] = idx

    # Parse AADR anno for comparison and Erfurt records (choose highest-SNP per master_id)
    targets_by_mid = {}
    erfurt_by_mid = {}
    with AADR_ANNO.open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        def find_c(sub):
            for i, c in enumerate(hdr):
                if sub.lower() in c.lower():
                    return i
            raise KeyError(sub)
        c_gid, c_mid = 0, 1
        c_date = find_c("Date mean in BP")
        c_grp = find_c("Group ID")
        c_loc = find_c("Locality")
        c_pol = find_c("Political Entity")
        c_snps = find_c("1240k snpset")
        c_ass = hdr.index("ASSESSMENT")

        for row in rdr:
            if len(row) <= max(c_gid, c_ass, c_snps):
                continue
            gid = row[c_gid].strip()
            ridx = gid_to_ridx.get(gid)
            if ridx is None:
                continue
            mid = row[c_mid].strip()
            grp = row[c_grp].strip()
            pol = row[c_pol].strip()
            loc = row[c_loc].strip()
            ass = row[c_ass].strip()
            snps = int(to_float(row[c_snps]) or 0)
            d_bp = to_float(row[c_date])
            yr = 1950.0 - d_bp if d_bp is not None else None
            rec = {
                "ridx": ridx, "genetic_id": gid, "master_id": mid, "group_id": grp,
                "country": pol, "locality": loc, "year_ce": round(yr, 1) if yr is not None else np.nan,
                "snps_1240k": snps, "assessment": ass,
            }
            if "Erfurt" in loc or "Germany_Medieval_Jewish" in grp:
                if snps >= 50_000:
                    erfurt_by_mid.setdefault(mid, []).append(rec)
                continue
            if d_bp is None or d_bp <= 0 or snps < 50_000:
                continue
            if not ass.upper().startswith(("PASS", "PROVISIONAL_PASS", "MERGE_PASS")):
                continue
            cat = classify_target(pol, grp, yr)
            if cat is not None:
                rec["study_role"] = cat
                targets_by_mid.setdefault(mid, []).append(rec)

    aadr_sel = []
    # Keep all Erfurt individuals >= 50k SNPs (deduplicated by master_id; highest coverage; skip _d)
    for mid, recs in sorted(erfurt_by_mid.items()):
        non_d = [r for r in recs if not r["genetic_id"].endswith("_d")]
        pool = non_d if non_d else recs
        pool.sort(key=lambda x: -x["snps_1240k"])
        r0 = pool[0]
        r0["study_role"] = "Medieval_Erfurt"
        aadr_sel.append(r0)
    for mid, recs in sorted(targets_by_mid.items()):
        recs.sort(key=lambda x: -x["snps_1240k"])
        aadr_sel.append(recs[0])
    # Deduplicate by ridx
    aadr_sel = sorted({r["ridx"]: r for r in aadr_sel}.values(), key=lambda x: x["ridx"])
    print(f"Selected {len(aadr_sel)} AADR rows (Erfurt={sum(r['study_role']=='Medieval_Erfurt' for r in aadr_sel)}, Post1300={sum(r['study_role']!='Medieval_Erfurt' for r in aadr_sel)})", flush=True)

    # Stream AADR 2M
    proc = subprocess.Popen(
        ["zstdcat", str(AADR_2M_ZST)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22,
    )
    hdr_b = proc.stdout.read(48).split(b"\x00")[0].decode("ascii").split()
    n_ind_hdr, n_snp_hdr = int(hdr_b[1]), int(hdr_b[2])
    rlen_2m = (n_snp_hdr + 3) // 4
    sel_map = {r["ridx"]: pos for pos, r in enumerate(aadr_sel)}
    G_aadr = np.full((len(aadr_sel), n_grid), 3, dtype=np.uint8)
    unpack_buf = np.empty(rlen_2m * 4, dtype=np.uint8)
    for i in range(n_ind_hdr):
        buf = proc.stdout.read(rlen_2m)
        if len(buf) != rlen_2m:
            raise RuntimeError(f"Short read at row {i}")
        pos = sel_map.get(i)
        if pos is not None:
            b = np.frombuffer(buf, dtype=np.uint8)
            unpack_buf[0::4] = (b >> 6) & 3
            unpack_buf[1::4] = (b >> 4) & 3
            unpack_buf[2::4] = (b >> 2) & 3
            unpack_buf[3::4] = b & 3
            G_aadr[pos] = unpack_buf[grid_ix]
    proc.stdout.close()
    proc.wait()
    print(f"Streamed AADR 2M in {time.time()-t0:.1f}s", flush=True)

    # Append 7 Tarrega high-coverage genomes (ROQ1,2,3,4,5,7,13) from roquetes_11_called.npz
    with np.load(str(ROQ_NPZ), allow_pickle=True) as rz:
        roq_ids = [str(x) for x in rz["individuals"]]
        roq_g = rz["merged_geno"].astype(np.uint8)
    tar_rows, tar_mats = [], []
    for i, rid in enumerate(roq_ids):
        if rid in TAR_7:
            tar_rows.append({
                "genetic_id": rid, "master_id": rid, "group_id": "Spain_Tarrega_Medieval_Jewish",
                "country": "Spain", "locality": "Tarrega_LesRoquetes", "year_ce": 1348.0,
                "snps_1240k": int((roq_g[i] < 3).sum()), "assessment": "PASS",
                "study_role": "Medieval_Tarrega",
            })
            tar_mats.append(roq_g[i])

    all_rows = aadr_sel + tar_rows
    G_all = np.vstack([G_aadr, np.asarray(tar_mats, dtype=np.uint8)])
    n_tot = len(all_rows)
    print(f"Combined Adaptive Kinship panel: {n_tot} primary individuals x {n_grid:,} markers", flush=True)

    # Write Adaptive Kinship panel.tsv & panel.npz
    roster_path = AK_DIR / "panel.tsv"
    roster_df = pd.DataFrame([
        {
            "genetic_id": r["genetic_id"],
            "master_id": r["master_id"],
            "role": "PRIMARY",
            "damage": 1 if r["genetic_id"].endswith("_d") else 0,
            "study_role": r["study_role"],
            "country": r["country"],
            "group_id": r["group_id"],
            "year_ce": r["year_ce"],
            "snps_1240k": r["snps_1240k"],
        }
        for r in all_rows
    ])
    roster_df.to_csv(roster_path, sep="\t", index=False)

    packed = pack_2bit(G_all)
    arch_path = AK_DIR / "panel.npz"
    np.savez(
        arch_path,
        genetic_id=np.asarray([r["genetic_id"] for r in all_rows], dtype="U64"),
        packed_mat=packed,
        snp_sha256=np.asarray(snp_sha),
    )
    print(f"Wrote {arch_path.name} ({arch_path.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s", flush=True)

    # Run official adaptive_kinship CLI: screen -> stability -> background
    env = os.environ.copy()
    env["PYTHONPATH"] = str(TOOLKIT_ROOT)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    py = sys.executable
    res_dir = AK_DIR / "results"
    cache_dir = AK_DIR / "cache"
    if res_dir.exists():
        subprocess.run(["rm", "-rf", str(res_dir), str(cache_dir)], check=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    for stage, extra in [
        ("screen", ["--out", str(res_dir / "screen"), "--moments", str(cache_dir / "moments.npz"), "--all-pairs"]),
        ("stability", ["--out", str(res_dir / "stability"), "--moments", str(cache_dir / "moments.npz"), "--workers", "12"]),
        ("background", ["--out", str(res_dir / "background"), "--cache", str(cache_dir / "background"), "--workers", "12"]),
    ]:
        ts = time.time()
        cmd = [
            py, "-B", "-m", "adaptive_kinship", stage,
            "--roster", str(roster_path),
            "--archive", str(arch_path),
            "--snp", str(snp_path),
            *extra,
        ]
        print(f"Running adaptive_kinship {stage}...", flush=True)
        r = subprocess.run(cmd, env=env, capture_output=True, text=True)
        print(f"  {stage} exited {r.returncode} in {time.time()-ts:.1f}s", flush=True)
        if r.stdout.strip():
            print("  STDOUT:", r.stdout.strip()[:600], flush=True)
        if r.returncode != 0:
            print("  STDERR:", r.stderr.strip()[:1200], flush=True)
            raise RuntimeError(f"adaptive_kinship {stage} failed")

    # Annotate flagged & stability pairs by study_role
    meta_map = roster_df.set_index("genetic_id").to_dict(orient="index")
    scr = pd.read_csv(res_dir / "screen" / "screen.tsv", sep="\t")
    bg_pairs_path = res_dir / "background" / "pairs.tsv"
    stab_pairs_path = res_dir / "stability" / "pairs.tsv"
    pairs_df = pd.read_csv(bg_pairs_path if bg_pairs_path.exists() else stab_pairs_path, sep="\t")

    def pair_category(r1, r2):
        m1 = r1.startswith("Medieval_")
        m2 = r2.startswith("Medieval_")
        if m1 and m2:
            return "Medieval_Jewish_Internal"
        if m1 != m2:
            return "CrossEra_Post1300_x_MedievalJewish"
        if r1 == r2:
            return f"Within_{r1}"
        return f"Cross_{min(r1,r2)}_x_{max(r1,r2)}"

    id_cols = [c for c in pairs_df.columns if c in ("id1", "id2", "a", "b", "genetic_id_1", "genetic_id_2")]
    c1, c2 = id_cols[0], id_cols[1]
    ann_rows = []
    for row in pairs_df.to_dict(orient="records"):
        g1, g2 = row[c1], row[c2]
        m1, m2 = meta_map[g1], meta_map[g2]
        row["role1"] = m1["study_role"]
        row["role2"] = m2["study_role"]
        row["group1"] = m1["group_id"]
        row["group2"] = m2["group_id"]
        row["year1"] = m1["year_ce"]
        row["year2"] = m2["year_ce"]
        row["pair_category"] = pair_category(m1["study_role"], m2["study_role"])
        ann_rows.append(row)
    ann_df = pd.DataFrame(ann_rows)
    ann_df.to_csv(WORK / "post1300_flagged_pairs_annotated.tsv", sep="\t", index=False)

    # Also check ALL CrossEra_Post1300_x_MedievalJewish pairs in screen/all_pairs.tsv (if present) for top Z scores!
    all_pairs_path = res_dir / "screen" / "all_pairs.tsv"
    top_cross_era = []
    if all_pairs_path.exists():
        ap = pd.read_csv(all_pairs_path, sep="\t")
        ac1, ac2 = ap.columns[0], ap.columns[1]
        ap["r1"] = ap[ac1].map(lambda x: meta_map[x]["study_role"])
        ap["r2"] = ap[ac2].map(lambda x: meta_map[x]["study_role"])
        ce = ap[(ap["r1"].str.startswith("Medieval_")) ^ (ap["r2"].str.startswith("Medieval_"))].copy()
        z_col = next((c for c in ce.columns if "z" in c.lower() and "all" in c.lower()), None)
        if z_col is None:
            z_col = next((c for c in ce.columns if c.startswith("z")), ce.columns[2])
        ce = ce.sort_values(z_col, ascending=False)
        ce.head(30).to_csv(WORK / "post1300_top30_cross_era_all_pairs.tsv", sep="\t", index=False)
        print(f"Cross-era Post1300 x Medieval Jewish pairs in all_pairs.tsv: {len(ce)}; top 5 by {z_col}:", flush=True)
        print(ce[[ac1, ac2, "r1", "r2", z_col] + [c for c in ce.columns if "tv" in c.lower() or "flag" in c.lower() or "status" in c.lower()][:4]].head(8).to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # Part B: Targeted jewish.jsonl 139-locus check + genetic_kinship.copies
    # across all 234 post-1300 CE burials!
    # ------------------------------------------------------------------
    print("\n=== Running targeted jewish.jsonl 139-locus check + genetic_kinship.copies on 234 Post-1300 burials ===", flush=True)
    loci_j = pd.read_csv(JEWISH_LOCI_TSV, sep="\t")
    gid_to_idx = {r["genetic_id"]: i for i, r in enumerate(all_rows)}
    # Also map base master_id (e.g. I14738.SG -> I14738.AG if suffix differs)
    mid_to_idx = {r["master_id"]: i for i, r in enumerate(all_rows)}

    def resolve_med(pid: str):
        if pid in gid_to_idx:
            return gid_to_idx[pid]
        base = pid.split(".")[0]
        return mid_to_idx.get(base)

    # Reference allele counts from England + Belgium EarlyModern controls (125 non-Iberian Europeans)
    ref_idxs = [i for i, r in enumerate(all_rows) if r["study_role"] in ("England_EarlyModern_Ctrl", "Belgium_EarlyModern")]
    G_ref = G_all[ref_idxs]
    ref_obs = (G_ref < 3)
    # In pseudo-haploid 0/2 encoding, allele dosage 2 -> 1, 0 -> 0
    ref_ones = ((G_ref == 2).sum(axis=0)).astype(np.int32)
    ref_zeros = ((G_ref == 0).sum(axis=0)).astype(np.int32)

    post_idxs = [i for i, r in enumerate(all_rows) if not r["study_role"].startswith("Medieval_")]
    # Precompute chromosome masks
    chr_slices = {}
    for c in range(1, 23):
        idx = np.where(grid_chr == c)[0]
        chr_slices[c] = (int(idx[0]), int(idx[-1]) + 1)

    triple_hits = []
    n_loci_tested = 0
    for lj in loci_j.itertuples(index=False):
        people = json.loads(lj.people)
        if len(people) != 2:
            continue
        ia, ib = resolve_med(people[0]), resolve_med(people[1])
        if ia is None or ib is None or ia == ib:
            continue
        n_loci_tested += 1
        ch = int(lj.chrom)
        c0, c1 = chr_slices[ch]
        bp_c = grid_bp[c0:c1]
        in_m = (bp_c >= int(lj.start_bp)) & (bp_c <= int(lj.end_bp))
        if in_m.sum() < 150:
            continue
        ga_c = G_all[ia, c0:c1]
        gb_c = G_all[ib, c0:c1]
        ga_in, gb_in = ga_c[in_m], gb_c[in_m]
        tv_in = grid_tv[c0:c1][in_m]
        # Vectorized inside mismatch against BOTH A and B across all 234 post-1300 burials
        Gp_in = G_all[post_idxs, c0:c1][:, in_m]
        valid_a = (Gp_in < 3) & (ga_in[None, :] < 3)
        valid_b = (Gp_in < 3) & (gb_in[None, :] < 3)
        na = valid_a.sum(axis=1)
        nb = valid_b.sum(axis=1)
        ok = (na >= 150) & (nb >= 150)
        if not ok.any():
            continue
        # Outside chromosome baseline (vectorized only for ok burials)
        ok_pos = np.where(ok)[0]
        Gp_out = G_all[[post_idxs[k] for k in ok_pos], c0:c1][:, ~in_m]
        ga_out, gb_out = ga_c[~in_m], gb_c[~in_m]
        ma_in = ((Gp_in[ok_pos] != ga_in[None, :]) & valid_a[ok_pos]).sum(axis=1) / na[ok_pos]
        mb_in = ((Gp_in[ok_pos] != gb_in[None, :]) & valid_b[ok_pos]).sum(axis=1) / nb[ok_pos]
        va_out = (Gp_out < 3) & (ga_out[None, :] < 3)
        vb_out = (Gp_out < 3) & (gb_out[None, :] < 3)
        ma_out = ((Gp_out != ga_out[None, :]) & va_out).sum(axis=1) / np.maximum(1, va_out.sum(axis=1))
        mb_out = ((Gp_out != gb_out[None, :]) & vb_out).sum(axis=1) / np.maximum(1, vb_out.sum(axis=1))
        ra = ma_in / np.maximum(1e-6, ma_out)
        rb = mb_in / np.maximum(1e-6, mb_out)

        # Flag candidates where BOTH mismatch ratios drop <= 0.85 (IBD1 expectation ~0.75)
        cands = np.where((ra <= 0.85) & (rb <= 0.85) & (va_out.sum(axis=1) >= 1000) & (vb_out.sum(axis=1) >= 1000))[0]
        for ci in cands:
            pidx = post_idxs[ok_pos[ci]]
            # Run official genetic_kinship.copies.compare on (post_burial, A, B)!
            # Extract chromosome calls in genetic_kinship format (0, 1, or 2 for missing)
            sl = slice(c0, c1)
            sub_g = G_all[[pidx, ia, ib], sl].T  # (n_chr_snps, 3)
            calls_gk = np.where(sub_g == 2, 1, np.where(sub_g == 0, 0, 2)).astype(np.int8)
            cm_c = grid_cm[sl]
            # Ensure finite nondecreasing cm
            cm_mono = np.maximum.accumulate(np.where(np.isfinite(cm_c), cm_c, 0.0))
            lo_cm = float(cm_mono[in_m][0])
            hi_cm = float(cm_mono[in_m][-1])
            if hi_cm <= lo_cm + 0.5:
                continue
            data_gk = {
                "chrom": np.full(c1 - c0, ch, dtype=np.int16),
                "cm": cm_mono,
                "bp": grid_bp[sl],
                "ones": ref_ones[sl],
                "zeros": ref_zeros[sl],
                "calls": calls_gk,
                "tv": grid_tv[sl],
                "people": [all_rows[pidx]["genetic_id"], all_rows[ia]["genetic_id"], all_rows[ib]["genetic_id"]],
                "marker_stage": "unspaced",
            }
            try:
                res_gk = gk_copies.compare(data_gk, [(ch, lo_cm, hi_cm)])
                # Pull triple view for all and tv
                summ = res_gk["summary"]
                tr_all = [x for x in summ if x["comparison"] == "triple" and x["markers"] == "all"]
                tr_tv = [x for x in summ if x["comparison"] == "triple" and x["markers"] == "tv"]
                all_diff = tr_all[0]["difference"] if tr_all else np.nan
                all_sh = tr_all[0]["shared_log_ratio"] if tr_all else np.nan
                all_alt = tr_all[0]["alternative"] if tr_all else ""
                tv_diff = tr_tv[0]["difference"] if tr_tv else np.nan
                tv_sh = tr_tv[0]["shared_log_ratio"] if tr_tv else np.nan
                n_all_gk = tr_all[0]["observed"] if tr_all else 0
                n_tv_gk = tr_tv[0]["observed"] if tr_tv else 0
            except Exception as exc:
                all_diff = all_sh = tv_diff = tv_sh = np.nan
                all_alt = f"err:{exc}"
                n_all_gk = n_tv_gk = 0

            triple_hits.append({
                "burial_id": all_rows[pidx]["genetic_id"],
                "study_role": all_rows[pidx]["study_role"],
                "group_id": all_rows[pidx]["group_id"],
                "year_ce": all_rows[pidx]["year_ce"],
                "med_a": all_rows[ia]["genetic_id"],
                "med_b": all_rows[ib]["genetic_id"],
                "chrom": ch,
                "start_bp": int(lj.start_bp),
                "end_bp": int(lj.end_bp),
                "jew_cm": round(float(lj.length_cm), 2),
                "n_snps_a": int(na[ok_pos[ci]]),
                "n_snps_b": int(nb[ok_pos[ci]]),
                "ratio_a": round(float(ra[ci]), 4),
                "ratio_b": round(float(rb[ci]), 4),
                "gk_all_obs": n_all_gk,
                "gk_all_shared_llr": all_sh,
                "gk_all_diff_1vAlt": all_diff,
                "gk_all_best_alt": all_alt,
                "gk_tv_obs": n_tv_gk,
                "gk_tv_shared_llr": tv_sh,
                "gk_tv_diff_1vAlt": tv_diff,
            })

    th_df = pd.DataFrame(triple_hits)
    if len(th_df):
        th_df = th_df.sort_values("gk_all_diff_1vAlt", ascending=False)
    th_df.to_csv(WORK / "post1300_jewish_loci_triple_audit.tsv", sep="\t", index=False)

    print(f"\n=== SUMMARY (elapsed {time.time()-t0:.1f}s) ===", flush=True)
    print(f"Adaptive Kinship flagged pairs total: {len(ann_df)}", flush=True)
    if len(ann_df):
        print(ann_df["pair_category"].value_counts().to_string(), flush=True)
        ce_fl = ann_df[ann_df["pair_category"] == "CrossEra_Post1300_x_MedievalJewish"]
        print(f"\nCrossEra Post-1300 x Medieval Jewish flagged pairs: {len(ce_fl)}", flush=True)
        if len(ce_fl):
            print(ce_fl.to_string(index=False), flush=True)
        non_med = ann_df[ann_df["pair_category"] != "Medieval_Jewish_Internal"]
        print(f"\nPost-1300 internal / cross-group flagged pairs ({len(non_med)}):", flush=True)
        show_cols = [c for c in [c1, c2, "role1", "role2", "pair_category", "disposition", "stable", "votes", "z_all", "z_tv", "bg_rank", "rank"] if c in non_med.columns]
        print(non_med[show_cols].head(30).to_string(index=False), flush=True)
    print(f"\nTested {n_loci_tested} jewish.jsonl 2-person segments x 234 Post-1300 burials; raw dual-drop candidates (<=0.85 both): {len(th_df)}", flush=True)
    if len(th_df):
        pos_both = th_df[(pd.to_numeric(th_df["gk_all_diff_1vAlt"], errors="coerce") > 0) & (pd.to_numeric(th_df["gk_tv_diff_1vAlt"], errors="coerce") > 0)]
        print(f"Candidates where genetic_kinship.copies favors 1-common-copy on BOTH all & tv: {len(pos_both)}", flush=True)
        print(th_df.head(15).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
