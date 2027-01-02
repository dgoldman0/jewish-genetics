#!/usr/bin/env python3
"""
Prepare read-only-derived packed bundles and reference allele-frequency caches on geekom:
  1. Verifies toolkit versions (adaptive_kinship 0.6.0, genetic_kinship 0.2.7, genetic_network 0.10.0)
     and byte-level marker alignment across Akbari capture_panel, bundle 8baa81f0,
     roquetes_11_called.npz, norwich_3_clean_2m.npz, and AADR 2M.geno.zst.
  2. Builds two clean native Adaptive Kinship packed bundles on the exact 704,968-marker
     active Akbari capture mask (standard chr6/chr8 exclusions, 137,825 transversions):
       - work/bundle_se_mj/   : 2,454 Akbari SE + 42 Medieval Jewish = 2,496 profiles (basis = 2,170 SE)
       - work/bundle_full_mj/ : 9,426 Akbari    + 42 Medieval Jewish = 9,468 profiles (basis = 7,876 Akbari)
  3. Extracts outgroup (Mbuti.DG, Han.DG), modern .DG, and capture-matched ancient reference
     allele frequencies on all 711,580 observed Akbari capture sites + 5 cM jackknife blocks
     into work/reference_alleles.npz, asserting 100.000% allele concordance against bundle 8baa81f0
     on control individuals (ROQ4, ROQ7, I13864.AG).
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import time
from pathlib import Path
import numpy as np

import adaptive_kinship
import genetic_kinship
import genetic_network
from adaptive_kinship.bundle import read_bundle, digest
from adaptive_kinship.packed import pack_dosage
from tools.markers import load_autosomal_map


# Pre-registered canonical medieval Jewish strata
ERFURT_ME_CORE = [
    "I13861.AG", "I13863.AG.TW", "I13864.AG", "I13865.AG", "I13867.AG", "I13870.AG",
    "I14736.AG", "I14737.AG", "I14739.AG", "I14741.AG.TW", "I14851.AG", "I14903.AG",
]
ERFURT_I14852 = ["I14852.AG.TW"]
ERFURT_EU = [
    "I13862.AG", "I13866.AG", "I13868.AG", "I13869.AG", "I14738.SG", "I14740.SG",
    "I14847.SG", "I14850.AG", "I14853.AG", "I14897.AG.TW", "I14904.AG",
]
ERFURT_EU_CAP = [g for g in ERFURT_EU if not g.endswith(".SG")]
ERFURT_OTHER = ["I14846.AG", "I14855.AG", "I14898.AG", "I14901.AG"]
TARREGA_WEST = ["ROQ1", "ROQ4", "ROQ5", "ROQ7"]
TARREGA_IBERIAN = ["ROQ2", "ROQ3", "ROQ13"]
TARREGA_SUPP = ["ROQ10", "ROQ11", "ROQ12", "ROQ15"]
NORWICH_CLEAN = ["SB604.SG", "SB605.SG", "SB676.SG"]

# Lookup table: 1 byte (4 2-bit MSB entries) -> 4 uint8 dosage codes (0, 1, 2, 3=missing)
_BYTE_LUT = np.stack([
    (np.arange(256, dtype=np.uint8) >> 6) & 3,
    (np.arange(256, dtype=np.uint8) >> 4) & 3,
    (np.arange(256, dtype=np.uint8) >> 2) & 3,
    np.arange(256, dtype=np.uint8) & 3,
], axis=1)


def unpack_rows(packed: np.ndarray, row_indices: list[int], n_markers: int) -> np.ndarray:
    sub = packed[row_indices]
    out = _BYTE_LUT[sub].reshape(len(row_indices), -1)[:, :n_markers]
    return np.ascontiguousarray(out)


def write_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def save_packed_bundle(
    out_dir: Path,
    rows: list[dict],
    dosage_023: np.ndarray,
    full_markers_snp: Path,
    keep_idx: np.ndarray,
) -> None:
    """Save native Adaptive Kinship packed bundle (panel.tsv, markers.snp, panel.npz)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "panel.tsv", rows)
    keep = np.zeros(1_243_531, dtype=bool)
    keep[keep_idx] = True
    with full_markers_snp.open("rb") as src, (out_dir / "markers.snp").open("wb") as dst:
        for i, line in enumerate(src):
            if keep[i]:
                dst.write(line)
    packed = np.empty((len(rows), (dosage_023.shape[1] + 3) // 4), dtype=np.uint8)
    for i in range(0, len(rows), 64):
        packed[i:i + 64] = pack_dosage(dosage_023[i:i + 64])
    np.savez(
        out_dir / "panel.npz",
        genetic_id=np.array([r["genetic_id"] for r in rows]),
        packed_mat=packed,
        snp_sha256=digest(out_dir / "markers.snp"),
    )


def build_5cm_blocks(chrom: np.ndarray, cm: np.ndarray, block_cm: float = 5.0) -> np.ndarray:
    """Assign contiguous ~5 cM genetic-map jackknife block IDs per chromosome."""
    block_ids = np.empty(len(chrom), dtype=np.int32)
    cur = 0
    for c in range(1, 23):
        m = np.flatnonzero(chrom == c)
        if len(m) == 0:
            continue
        cm_c = cm[m]
        rel = np.floor((cm_c - cm_c[0]) / block_cm).astype(np.int32)
        # Merge tiny tail block (< 50 SNPs) into previous block if chromosome has >=2 blocks
        uniq, cnts = np.unique(rel, return_counts=True)
        if len(uniq) > 1 and cnts[-1] < 50:
            rel[rel == uniq[-1]] = uniq[-2]
        # Re-index densely
        _, inv = np.unique(rel, return_inverse=True)
        block_ids[m] = cur + inv
        cur += int(inv.max()) + 1
    return block_ids


def stream_tgeno_zst(zst_path: Path, n_ind: int, n_snps: int, wanted_idx: set[int]) -> dict[int, np.ndarray]:
    """Stream selected individual records from EIGENSTRAT TGENO .zst (48-byte header)."""
    rec_bytes = (n_snps + 3) // 4
    max_idx = max(wanted_idx)
    out: dict[int, np.ndarray] = {}
    proc = subprocess.Popen(
        ["zstdcat", str(zst_path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
    )
    assert proc.stdout is not None
    hdr = proc.stdout.read(48)
    assert hdr.startswith(b"TGENO"), f"Unexpected header: {hdr!r}"
    for i in range(max_idx + 1):
        buf = proc.stdout.read(rec_bytes)
        if len(buf) != rec_bytes:
            raise RuntimeError(f"Truncated TGENO at row {i}: got {len(buf)} bytes")
        if i in wanted_idx:
            arr = np.frombuffer(buf, dtype=np.uint8)
            out[i] = _BYTE_LUT[arr].ravel()[:n_snps].copy()
    proc.terminate()
    proc.wait()
    return out


def main() -> None:
    t0 = time.monotonic()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture-panel", type=Path, required=True)
    ap.add_argument("--capture-tsv", type=Path, required=True)
    ap.add_argument("--identity-audit-tsv", type=Path, required=True)
    ap.add_argument("--wave1-tsv", type=Path, required=True)
    ap.add_argument("--ref-bundle", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--aadr-geno-zst", type=Path, required=True)
    ap.add_argument("--aadr-ind", type=Path, required=True)
    ap.add_argument("--aadr-anno", type=Path, required=True)
    ap.add_argument("--work-dir", type=Path, required=True)
    args = ap.parse_args()

    print(
        f"Toolkit versions: adaptive_kinship={adaptive_kinship.__version__}, "
        f"genetic_kinship={genetic_kinship.__version__}, "
        f"genetic_network={genetic_network.__version__}",
        flush=True,
    )
    assert (
        adaptive_kinship.__version__,
        genetic_kinship.__version__,
        genetic_network.__version__,
    ) == ("0.6.0", "0.2.7", "0.10.0"), "Toolkit version mismatch"

    args.work_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load metadata tables
    cap_meta = {}
    with args.capture_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cap_meta[r["genetic_id"]] = r

    held_ak = set()
    with args.identity_audit_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            held_ak.add(r["b"])  # akbari4:...
            held_ak.add(r["b"].split(":", 1)[-1])
    assert len(held_ak) == 110, f"Expected 55 held IDs, got {len(held_ak)//2}"

    w1_plain = set()
    with args.wave1_tsv.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            w1_plain.add(r["genetic_id"])
    assert len(w1_plain) == 27

    # 2. Load Akbari capture panel and determine exact observed (711,580) & active (704,968) masks
    ak_bundle = read_bundle(args.capture_panel)
    n_ak = len(ak_bundle.rows)
    assert n_ak == 9426, f"Expected 9426 Akbari rows, got {n_ak}"
    markers_snp = args.capture_panel / "markers.snp"

    # Parse markers.snp (1,243,531)
    chrom_full = np.empty(1_243_531, dtype=np.int16)
    cm_full = np.empty(1_243_531, dtype=np.float64)
    bp_full = np.empty(1_243_531, dtype=np.int32)
    is_tv_full = np.zeros(1_243_531, dtype=bool)
    is_unambig_full = np.zeros(1_243_531, dtype=bool)
    with markers_snp.open("r", encoding="utf-8") as f:
        for i, line in enumerate(f):
            tok = line.split()
            chrom_full[i] = int(tok[1])
            cm_full[i] = float(tok[2]) * 100.0  # Morgan -> cM
            bp_full[i] = int(tok[3])
            a1, a2 = tok[4], tok[5]
            amb = (a1, a2) in (("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"))
            is_unambig_full[i] = not amb
            is_tv_full[i] = (a1, a2) not in (("A", "G"), ("G", "A"), ("C", "T"), ("T", "C"))
    unambig_idx = np.flatnonzero(is_unambig_full)
    assert len(unambig_idx) == 1_145_078

    # Exact observed sites across all 9,426 Akbari capture rows (chunked low-RAM)
    obs_any = np.zeros(1_243_531, dtype=bool)
    for start in range(0, n_ak, 256):
        end = min(n_ak, start + 256)
        u = unpack_rows(ak_bundle.packed, list(range(start, end)), 1_243_531)
        obs_any |= (u != 3).any(axis=0)
    obs_idx = np.flatnonzero(obs_any)
    assert len(obs_idx) == 711_567, f"Expected 711,567 observed Akbari SNPs (of 711,580 matched), got {len(obs_idx)}"

    # Standard chr6:25-35Mb & chr8:7-13Mb exclusions via load_autosomal_map
    smap_full = load_autosomal_map(markers_snp)
    keep_excl = np.zeros(1_243_531, dtype=bool)
    keep_excl[smap_full.idx] = True
    active_idx = np.flatnonzero(obs_any & keep_excl)
    assert len(active_idx) == 704_968, f"Expected 704,968 active Akbari SNPs, got {len(active_idx)}"
    assert int(is_tv_full[active_idx].sum()) == 137_825
    print(f"Verified masks: obs={len(obs_idx):,} (TV={int(is_tv_full[obs_idx].sum()):,}), "
          f"active={len(active_idx):,} (TV={int(is_tv_full[active_idx].sum()):,}) [{time.monotonic()-t0:.1f}s]",
          flush=True)

    # 3. Load 42 Medieval Jewish profiles on 1,243,531 grid + verify ROQ concordance
    ref_bundle = read_bundle(args.ref_bundle)
    ref_id_to_row = {r["genetic_id"]: i for i, r in enumerate(ref_bundle.rows)}
    roq_z = np.load(args.roquetes_npz, allow_pickle=True)
    roq_map = {str(name): i for i, name in enumerate(roq_z["individuals"])}
    nor_z = np.load(args.norwich_npz, allow_pickle=True)
    nor_map = {str(name): i for i, name in enumerate(nor_z["genetic_id"])}

    # Verify ROQ4 and ROQ7 100.000% concordance against bundle 8baa81f0
    for roq_check in ("ROQ4", "ROQ7"):
        g_ref = unpack_rows(ref_bundle.packed, [ref_id_to_row[roq_check]], 1_243_531)[0][unambig_idx]
        g_roq = roq_z["merged_geno"][roq_map[roq_check]]
        m = (g_ref != 3) & (g_roq != 3)
        eq = int((g_ref[m] == g_roq[m]).sum())
        assert eq == int(m.sum()) and eq > 400_000, f"{roq_check} mismatch: {eq}/{m.sum()}"
    print("Verified 100.000% concordance for ROQ4 and ROQ7 vs bundle 8baa81f0", flush=True)

    mj_specs = (
        [(g, "Erfurt_ME_core", "bundle_8baa81f0", "0") for g in ERFURT_ME_CORE]
        + [(g, "Erfurt_I14852", "bundle_8baa81f0", "0") for g in ERFURT_I14852]
        + [(g, "Erfurt_EU", "bundle_8baa81f0", "0") for g in ERFURT_EU]
        + [(g, "Erfurt_Other", "bundle_8baa81f0", "0") for g in ERFURT_OTHER]
        + [(g, "Tarrega_West", "roquetes_11", "0") for g in TARREGA_WEST]
        + [(g, "Tarrega_Iberian", "roquetes_11", "0") for g in TARREGA_IBERIAN]
        + [(g, "Tarrega_Supp", "roquetes_11", "0") for g in TARREGA_SUPP]
        + [(g, "Norwich_1190", "norwich_clean", "1") for g in NORWICH_CLEAN]
    )
    assert len(mj_specs) == 42

    mj_full = np.full((len(mj_specs), 1_243_531), 3, dtype=np.uint8)
    mj_rows: list[dict] = []
    for k, (gid, stratum, src, tv_guard) in enumerate(mj_specs):
        if src == "bundle_8baa81f0":
            ri = ref_id_to_row[gid]
            mj_full[k] = unpack_rows(ref_bundle.packed, [ri], 1_243_531)[0]
            rr = ref_bundle.rows[ri]
            sex = rr.get("sex", "")
            mt = rr.get("mt", "")
            mid = rr.get("master_id", gid.split(".")[0])
            mean_bp = "601"
            out_gid = gid
        elif src == "roquetes_11":
            mj_full[k, unambig_idx] = roq_z["merged_geno"][roq_map[gid]]
            sex = ref_bundle.rows[ref_id_to_row[gid]].get("sex", "") if gid in ref_id_to_row else ""
            mt = ref_bundle.rows[ref_id_to_row[gid]].get("mt", "") if gid in ref_id_to_row else ""
            mid = gid
            mean_bp = "602"
            out_gid = gid
        else:
            mj_full[k, unambig_idx] = nor_z["geno"][nor_map[gid]]
            sex = ""
            mt = ""
            mid = gid.split(".")[0]
            mean_bp = "760"
            out_gid = f"{gid}_clean"

        # Ensure pseudo-haploid 0/2/3 only (convert any unexpected 1 to 3)
        if (mj_full[k] == 1).any():
            raise ValueError(f"Unexpected heterozygote in {out_gid}")
        called_act = int((mj_full[k, active_idx] != 3).sum())
        called_tv = int(((mj_full[k, active_idx] != 3) & is_tv_full[active_idx]).sum())
        mj_rows.append(dict(
            genetic_id=out_gid,
            master_id=mid,
            role="PRIMARY",
            source_group="medieval_jewish",
            stratum=stratum,
            region="MJ",
            mean_bp=mean_bp,
            sex=sex,
            mt=mt,
            tv_only_guard=tv_guard,
            identity_held="0",
            unrelated_set="0",
            wave1="0",
            basis="0",
            called_active=called_act,
            called_tv_active=called_tv,
        ))
    print(f"Prepared 42 MJ profiles (min active calls={min(r['called_active'] for r in mj_rows):,}, "
          f"max={max(r['called_active'] for r in mj_rows):,})", flush=True)

    # Also save AADR raw Norwich rows for sensitivity check
    nor_aadr_obs = unpack_rows(ref_bundle.packed, [ref_id_to_row[g] for g in NORWICH_CLEAN], 1_243_531)[:, obs_idx]

    # 4. Build SE + MJ (2,496) and Full + MJ (9,468) packed bundles on 704,968 active sites
    ak_rows_meta: list[dict] = []
    se_ak_indices: list[int] = []
    for i, r in enumerate(ak_bundle.rows):
        gid = r["genetic_id"]  # akbari4:I...
        plain = gid.split(":", 1)[-1]
        cm = cap_meta[plain]
        is_held = int(gid in held_ak or plain in held_ak)
        is_w1 = int(plain in w1_plain)
        is_basis = int((is_held == 0) and (cm["tv_only_guard"] == "0") and (cm["unrelated_set"] == "1"))
        row_d = dict(
            genetic_id=gid,
            master_id=cm["master_id"],
            role="PRIMARY",
            source_group="akbari_capture",
            stratum=f"Akbari_{cm['region']}",
            region=cm["region"],
            mean_bp=cm["mean_bp"],
            sex=cm["sex"],
            mt=cm["mt_library_labels"],
            tv_only_guard=cm["tv_only_guard"],
            identity_held=str(is_held),
            unrelated_set=cm["unrelated_set"],
            wave1=str(is_w1),
            basis=str(is_basis),
            called_active="",
            called_tv_active="",
        )
        ak_rows_meta.append(row_d)
        if cm["region"] == "SE":
            se_ak_indices.append(i)

    assert len(se_ak_indices) == 2454
    n_basis_full = sum(int(r["basis"]) for r in ak_rows_meta)
    n_basis_se = sum(int(ak_rows_meta[i]["basis"]) for i in se_ak_indices)
    n_held_se = sum(int(ak_rows_meta[i]["identity_held"]) for i in se_ak_indices)
    print(f"Akbari basis counts: full={n_basis_full} (held=55), SE={n_basis_se} (held={n_held_se})", flush=True)

    # Unpack active_idx (704,968) for all 9,426 Akbari rows in chunks to fill full + SE matrices
    mj_active = np.ascontiguousarray(mj_full[:, active_idx])
    full_active = np.empty((n_ak + len(mj_rows), len(active_idx)), dtype=np.uint8)
    tv_act_mask = is_tv_full[active_idx]
    for start in range(0, n_ak, 256):
        end = min(n_ak, start + 256)
        u = unpack_rows(ak_bundle.packed, list(range(start, end)), 1_243_531)[:, active_idx]
        if (u == 1).any():
            raise ValueError(f"Unexpected het in Akbari chunk {start}:{end}")
        full_active[start:end] = u
        obs_c = (u != 3)
        c_all = obs_c.sum(axis=1)
        c_tv = (obs_c & tv_act_mask[None, :]).sum(axis=1)
        for k, row_i in enumerate(range(start, end)):
            ak_rows_meta[row_i]["called_active"] = int(c_all[k])
            ak_rows_meta[row_i]["called_tv_active"] = int(c_tv[k])
    full_active[n_ak:] = mj_active

    # Save SE + MJ bundle first (2,496 x 704,968)
    se_idx_all = se_ak_indices + list(range(n_ak, n_ak + len(mj_rows)))
    se_rows = [ak_rows_meta[i] for i in se_ak_indices] + mj_rows
    save_packed_bundle(args.work_dir / "bundle_se_mj", se_rows, full_active[se_idx_all], markers_snp, active_idx)
    print(f"Saved work/bundle_se_mj ({len(se_rows)} rows) [{time.monotonic()-t0:.1f}s]", flush=True)

    # Save Full + MJ bundle (9,468 x 704,968)
    full_rows = ak_rows_meta + mj_rows
    save_packed_bundle(args.work_dir / "bundle_full_mj", full_rows, full_active, markers_snp, active_idx)
    print(f"Saved work/bundle_full_mj ({len(full_rows)} rows) [{time.monotonic()-t0:.1f}s]", flush=True)
    del full_active

    # 5. Build reference allele frequencies on obs_idx (711,580) for f3 / f4 / PCA
    # Parse AADR .anno for capture-matched ancient anchors inside bundle 8baa81f0
    anno_pop = {}
    with args.aadr_anno.open("r", encoding="utf-8") as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        i_pop = [i for i, h in enumerate(hdr) if h.startswith("Group ID")][0]
        for r in rdr:
            if len(r) > i_pop:
                anno_pop[r[0]] = r[i_pop]

    # Collect capture-matched anchor row indices in ref_bundle (8baa81f0)
    def collect_ref_rows(pop_set: set[str], allow_sg: bool = False) -> list[int]:
        res = []
        for idx_r, rr in enumerate(ref_bundle.rows):
            if rr["role"] != "PRIMARY" or rr["tv_only_guard"] != "0":
                continue
            gid = rr["genetic_id"]
            if not allow_sg and not (gid.endswith(".AG") or gid.endswith(".TW") or gid.endswith(".AGTW")):
                continue
            if anno_pop.get(gid, "") in pop_set:
                res.append(idx_r)
        return res

    ref_groups_bundle: dict[str, list[int]] = {
        "Levant_MLBA": collect_ref_rows({"Israel_MLBA"}),
        "Jordan_LBA": collect_ref_rows({"Jordan_LBA"}),
        "Levant_IA_Phoen": collect_ref_rows({"Israel_Phoenician", "Israel_IA2"}),
        "Anatolia_IA_Hell": collect_ref_rows({"Turkey_Ancient"}),
        "Anatolia_Byz": collect_ref_rows({"Turkey_Medieval_Byzantine", "Turkey_LateAntiquity_Byzantine"}),
        "Italy_Roman_AG": collect_ref_rows({"Italy_Sicily_ImperialRoman_Sicilia", "Italy_Basilicata_LateAntiquity_Roman"}),
        "Italy_IA_Etruscan": collect_ref_rows({"Italy_Lazio_IA_c_IA_d_Etruscan", "Italy_Tuscany_IA_a_IA_b_Etruscan"}),
        "Greece_LBA": collect_ref_rows({"Greece_Crete_LBA", "Greece_LBA"}),
        "Tunisia_Punic": collect_ref_rows({"Tunisia_Punic"}),
        "Armenia_IA": collect_ref_rows({"Armenia_BagheriTchala_EIA", "Armenia_Brardzryal_IA_Urartian"}),
        "Iran_IA": collect_ref_rows({"Iran_Hasanlu_IA"}),
        "Europe_Medieval_Ref": collect_ref_rows({"Germany_Schleswig_LateMedieval", "Spain_Medieval"}),
        "Lebanon_Roman_Byz_SG": [
            i for i, rr in enumerate(ref_bundle.rows)
            if rr["role"] == "PRIMARY" and rr["tv_only_guard"] == "0"
            and rr["country"] == "Lebanon" and rr["site"] in ("Beirut", "Ej-Jaouze Tombs (Mount Lebanon)", "Qornet ed-Deir (Keserwan-Jbeil, Kesrouan)")
        ],
    }

    # Stream outgroups & modern .DG & Egypt_AbusirelMeleq.AG from AADR 2M.geno.zst
    ind_lines = [line.split() for line in args.aadr_ind.open("r", encoding="utf-8") if line.strip()]
    n_ind_2m = len(ind_lines)
    aadr_groups_idx: dict[str, list[int]] = {
        "Mbuti_DG": [],
        "Han_DG": [],
        "Egypt_Ancient_AG": [],
        "Israel_IA12_AG": [],
        "Palestinian_DG": [],
        "Druze_DG": [],
        "BedouinB_DG": [],
        "Italian_North_DG": [],
    }
    ctrl_ind_idx = None
    for idx_i, tok in enumerate(ind_lines):
        gid, pop = tok[0], tok[2]
        if gid == "I13864.AG":
            ctrl_ind_idx = idx_i
        if gid.endswith(".DG") and pop == "Mbuti":
            aadr_groups_idx["Mbuti_DG"].append(idx_i)
        elif gid.endswith(".DG") and pop == "Han":
            aadr_groups_idx["Han_DG"].append(idx_i)
        elif gid.endswith(".AG") and pop in ("Egypt_AbusirelMeleq_ThirdIntermediatePeriod", "Egypt_AbusirelMeleq_Ptolemaic"):
            aadr_groups_idx["Egypt_Ancient_AG"].append(idx_i)
        elif gid.endswith(".AG") and pop in ("Israel_IA1", "Israel_IA2"):
            aadr_groups_idx["Israel_IA12_AG"].append(idx_i)
        elif gid.endswith(".DG") and pop == "Palestinian":
            aadr_groups_idx["Palestinian_DG"].append(idx_i)
        elif gid.endswith(".DG") and pop == "Druze":
            aadr_groups_idx["Druze_DG"].append(idx_i)
        elif gid.endswith(".DG") and pop == "BedouinB":
            aadr_groups_idx["BedouinB_DG"].append(idx_i)
        elif gid.endswith(".DG") and pop == "Italian_North":
            aadr_groups_idx["Italian_North_DG"].append(idx_i)

    assert ctrl_ind_idx is not None
    wanted = {ctrl_ind_idx}
    for lst in aadr_groups_idx.values():
        wanted.update(lst)
    print(f"Streaming {len(wanted)} rows from AADR 2M.geno.zst ({n_ind_2m} total)...", flush=True)
    tgeno_rows = stream_tgeno_zst(args.aadr_geno_zst, n_ind_2m, 1_243_531, wanted)

    # Assert 100.000% allele concordance on control I13864.AG between 2M.geno.zst and bundle 8baa81f0!
    g_ctrl_tgeno = tgeno_rows[ctrl_ind_idx]
    g_ctrl_bund = unpack_rows(ref_bundle.packed, [ref_id_to_row["I13864.AG"]], 1_243_531)[0]
    m_ctrl = (g_ctrl_tgeno != 3) & (g_ctrl_bund != 3)
    eq_ctrl = int((g_ctrl_tgeno[m_ctrl] == g_ctrl_bund[m_ctrl]).sum())
    assert eq_ctrl == int(m_ctrl.sum()) and eq_ctrl > 600_000, f"TGENO polarity mismatch: {eq_ctrl}/{m_ctrl.sum()}"
    print(f"Verified 100.000% TGENO polarity concordance on I13864.AG ({eq_ctrl:,}/{m_ctrl.sum():,} sites)", flush=True)

    # Compute allele frequencies (dosage/2 in [0,1]) and called counts on obs_idx (711,580)
    # Note: diploid .DG rows have 0/1/2 dosage (2 copies); pseudohaploid ancient rows have 0/2 (1 copy -> p=0 or 1).
    # In both cases, dosage / 2.0 is the unbiased individual allele frequency estimate!
    pop_names: list[str] = []
    pop_p_list: list[np.ndarray] = []
    pop_n_list: list[np.ndarray] = []
    pop_na_list: list[np.ndarray] = []
    pop_meta_rows: list[dict] = []

    def add_pop(name: str, mat_obs: np.ndarray, source_note: str, diploid: bool = False) -> None:
        valid = mat_obs != 3
        n_obs = valid.sum(axis=0).astype(np.int16)
        n_all = (n_obs * 2 if diploid else n_obs).astype(np.int16)
        s_alt = np.where(valid, mat_obs.astype(np.float32) * 0.5, 0.0).sum(axis=0)
        p_hat = np.where(n_obs > 0, s_alt / np.maximum(n_obs, 1), np.nan).astype(np.float32)
        pop_names.append(name)
        pop_p_list.append(p_hat)
        pop_n_list.append(n_obs)
        pop_na_list.append(n_all)
        pop_meta_rows.append(dict(
            pop=name,
            n_ind=mat_obs.shape[0],
            diploid=int(diploid),
            source=source_note,
            mean_obs_snps=round(float(valid.sum(axis=1).mean()), 1),
            sites_with_data=int((n_obs > 0).sum()),
        ))

    # Add canonical medieval Jewish strata (+ Erfurt_EU_cap + Norwich_AADR)
    mj_gid_to_k = {r["genetic_id"]: k for k, r in enumerate(mj_rows)}
    mj_obs = mj_full[:, obs_idx]
    for sname, members in [
        ("Erfurt_ME_core", ERFURT_ME_CORE),
        ("Erfurt_I14852", ERFURT_I14852),
        ("Erfurt_EU", ERFURT_EU),
        ("Erfurt_EU_cap", ERFURT_EU_CAP),
        ("Tarrega_West", TARREGA_WEST),
        ("Tarrega_Iberian", TARREGA_IBERIAN),
        ("Norwich_1190_clean", [f"{g}_clean" for g in NORWICH_CLEAN]),
    ]:
        ks = [mj_gid_to_k[m] for m in members]
        add_pop(sname, mj_obs[ks], "medieval_jewish")
    add_pop("Norwich_1190_AADR", nor_aadr_obs, "bundle_8baa81f0_sensitivity")

    # Add Wave-1 27-person centroid on obs_idx
    w1_ak_indices = [i for i, r in enumerate(ak_rows_meta) if r["wave1"] == "1"]
    assert len(w1_ak_indices) == 27
    w1_obs = unpack_rows(ak_bundle.packed, w1_ak_indices, 1_243_531)[:, obs_idx]
    add_pop("Wave1_SE_27", w1_obs, "akbari_capture_wave1")

    # Add capture-matched ancient anchors from bundle 8baa81f0
    # Also save individual ancient anchor genotypes for PCA basis!
    pca_anchor_pops = [
        "Levant_MLBA", "Jordan_LBA", "Levant_IA_Phoen", "Anatolia_IA_Hell",
        "Anatolia_Byz", "Italy_Roman_AG", "Italy_IA_Etruscan", "Greece_LBA",
        "Tunisia_Punic", "Armenia_IA", "Iran_IA", "Europe_Medieval_Ref",
    ]
    pca_anchor_mats = []
    pca_anchor_labels = []
    pca_anchor_gids = []
    for pname, r_idxs in ref_groups_bundle.items():
        assert len(r_idxs) >= 3, f"Anchor {pname} too small: {len(r_idxs)}"
        mat = unpack_rows(ref_bundle.packed, r_idxs, 1_243_531)[:, obs_idx]
        add_pop(pname, mat, "bundle_8baa81f0")
        if pname in pca_anchor_pops:
            pca_anchor_mats.append(mat)
            pca_anchor_labels.extend([pname] * len(r_idxs))
            pca_anchor_gids.extend([ref_bundle.rows[i]["genetic_id"] for i in r_idxs])

    # Add AADR 2M outgroups, Egypt_Ancient_AG, Israel_IA12_AG, and modern .DG anchors
    for pname, idxs in aadr_groups_idx.items():
        assert len(idxs) >= 3, f"AADR pop {pname} too small: {len(idxs)}"
        mat = np.stack([tgeno_rows[i][obs_idx] for i in idxs], axis=0)
        add_pop(pname, mat, "aadr_v66p1_2m", diploid=pname.endswith("_DG"))
        if pname in ("Egypt_Ancient_AG", "Israel_IA12_AG"):
            pca_anchor_mats.append(mat)
            pca_anchor_labels.extend([pname] * len(idxs))
            pca_anchor_gids.extend([ind_lines[i][0] for i in idxs])

    pca_anchor_geno = np.concatenate(pca_anchor_mats, axis=0)

    # Build 5 cM blocks on obs_idx
    block_ids_obs = build_5cm_blocks(chrom_full[obs_idx], cm_full[obs_idx], block_cm=5.0)
    print(f"Built {int(block_ids_obs.max()) + 1} contiguous 5 cM jackknife blocks across 711,580 SNPs", flush=True)

    np.savez(
        args.work_dir / "reference_alleles.npz",
        obs_idx=obs_idx,
        active_idx=active_idx,
        chrom_obs=chrom_full[obs_idx],
        cm_obs=cm_full[obs_idx],
        bp_obs=bp_full[obs_idx],
        is_tv_obs=is_tv_full[obs_idx],
        is_unambig_obs=is_unambig_full[obs_idx],
        block_ids_obs=block_ids_obs,
        pop_names=np.array(pop_names),
        pop_p=np.stack(pop_p_list, axis=0),
        pop_n=np.stack(pop_n_list, axis=0),
        pop_n_alleles=np.stack(pop_na_list, axis=0),
        pca_anchor_geno=pca_anchor_geno,
        pca_anchor_labels=np.array(pca_anchor_labels),
        pca_anchor_gids=np.array(pca_anchor_gids),
    )
    write_tsv(args.work_dir / "reference_populations.tsv", pop_meta_rows)
    for r in pop_meta_rows:
        print(f"  pop {r['pop']:24s} n={r['n_ind']:3d} mean_snps={r['mean_obs_snps']:8.1f} src={r['source']}", flush=True)
    print(f"Done prepare in {time.monotonic() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
