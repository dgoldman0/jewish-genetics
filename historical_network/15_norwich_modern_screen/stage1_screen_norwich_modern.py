#!/usr/bin/env python3
"""Stage 1 (geekom, .venv_study3):
Direct Behar (1,449) + Bray (467) modern screen against 1190 CE Norwich (SB605.SG, SB676.SG)
on the exact 41,315 locked population-blind intervals from modern_placement/08_single_seed,
followed by GP>=0.99 3-way (mod_a x mod_b x Norwich) and 4-way (mod_a x mod_b x Norwich x linked_medieval)
diploid verification on ancibd_h5_38/ch1..22.h5.

Leaves modern_placement/ strictly read-only.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys
import time

import h5py
import numpy as np

EPS = 0.005
EMIT = np.array([
    [1.0 - EPS, EPS * 0.9, EPS * 0.1],
    [EPS * 0.5, 1.0 - EPS, EPS * 0.5],
    [EPS * 0.1, EPS * 0.9, 1.0 - EPS],
], dtype=float)
H5_ALIAS = {
    "I14738.SG": "I14738.AG",
    "I14740.SG": "I14740.AG",
    "I14847.SG": "I14847.AG",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        assert fieldnames is not None
        with path.open("w", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
        return
    cols = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pack_rows(mat: np.ndarray) -> np.ndarray:
    r, n = mat.shape
    pad = (-n) % 4
    if pad:
        mat = np.pad(mat, ((0, 0), (0, pad)), constant_values=3)
    m = mat.reshape(r, -1, 4)
    return np.ascontiguousarray(
        ((m[:, :, 0] << 6) | (m[:, :, 1] << 4) | (m[:, :, 2] << 2) | m[:, :, 3]).astype(np.uint8)
    )


def pair_lik_one_copy(g1: np.ndarray, g2: np.ndarray, p: np.ndarray) -> np.ndarray:
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        p1 = q * EMIT[h, g1] + p * EMIT[h + 1, g1]
        p2 = q * EMIT[h, g2] + p * EMIT[h + 1, g2]
        out[h] = p1 * p2
    return out


def anc_lik_given_h(gp_a: np.ndarray, p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    eff = gp_a @ EMIT.T
    q = 1.0 - p
    out = np.empty((2, len(p)), dtype=float)
    for h in (0, 1):
        out[h] = q * eff[:, h] + p * eff[:, h + 1]
    return out, eff


def eval_trio_ll(g1: np.ndarray, g2: np.ndarray, gp_a: np.ndarray, p: np.ndarray) -> tuple[float, float]:
    """3-way diploid likelihood: 1 shared copy across (mod_a, mod_b, A) vs separate (mod_a=mod_b indep of A)."""
    q = 1.0 - p
    ph = np.vstack([q, p])
    m12 = pair_lik_one_copy(g1, g2, p)
    a_h, _ = anc_lik_given_h(gp_a, p)
    l_1copy = np.sum(ph * m12 * a_h, axis=0)
    l_sep = np.sum(ph * m12, axis=0) * np.sum(ph * a_h, axis=0)
    return (
        float(np.log(np.maximum(l_1copy, 1e-300)).sum()),
        float(np.log(np.maximum(l_sep, 1e-300)).sum()),
    )


def eval_quartet_ll(
    g1: np.ndarray, g2: np.ndarray, gp_a: np.ndarray, gp_b: np.ndarray, p: np.ndarray
) -> tuple[float, float, float, float]:
    """Exact 4-way diploid likelihood verbatim from modern_placement/14_dual_carrier_placement/diploid_check.py."""
    q = 1.0 - p
    ph = np.vstack([q, p])
    m12 = pair_lik_one_copy(g1, g2, p)
    a_h, eff_a = anc_lik_given_h(gp_a, p)
    b_h, eff_b = anc_lik_given_h(gp_b, p)
    l_1copy = np.sum(ph * m12 * a_h * b_h, axis=0)
    l_sep = np.sum(ph * m12, axis=0) * np.sum(ph * a_h * b_h, axis=0)
    l_2a = np.zeros(len(p), dtype=float)
    l_2b = np.zeros(len(p), dtype=float)
    for h1 in (0, 1):
        for h2 in (0, 1):
            w = ph[h1] * ph[h2]
            l_2a += w * eff_a[:, h1 + h2] * m12[h1] * b_h[h2]
            l_2b += w * eff_b[:, h1 + h2] * m12[h1] * a_h[h2]
    return (
        float(np.log(np.maximum(l_1copy, 1e-300)).sum()),
        float(np.log(np.maximum(l_2a, 1e-300)).sum()),
        float(np.log(np.maximum(l_2b, 1e-300)).sum()),
        float(np.log(np.maximum(l_sep, 1e-300)).sum()),
    )


def prepare_locked_grids(repo_snap: Path, cache: Path, work_prep: Path):
    """Rebuild locked 41,315 modern starts and map.npz inside work_prep using read-only Study 4/8 kernels."""
    prior_dir = repo_snap / "modern_placement/04_backward"
    s08_out = repo_snap / "modern_placement/08_single_seed/outputs"
    mod_lock = read_tsv(s08_out / "modern_lock.tsv")
    hist_lock = read_tsv(s08_out / "historical_lock.tsv")

    sys.path.insert(0, str(repo_snap / "modern_placement/02_snowball"))
    sys.path.insert(0, str(repo_snap / "modern_placement/03_blind"))
    sys.path.insert(0, str(prior_dir))
    import common
    common.ROOT = repo_snap
    common.HERE = prior_dir
    common.WORK = work_prep
    common.OUT = work_prep

    work_prep.mkdir(parents=True, exist_ok=True)
    for name in ("inputs", "frozen"):
        shutil.copyfile(prior_dir / "outputs" / f"{name}.tsv", work_prep / f"{name}.tsv")

    import prepare
    import modern
    import history
    import historical_screen as hscreen

    # Check if already built and matching every SHA-256 lock
    def locks_ok(rows: list[dict[str, str]]) -> bool:
        return all((work_prep / r["file"]).is_file() and sha256_file(work_prep / r["file"]) == r["sha256"] for r in rows)

    if not locks_ok(mod_lock):
        print("Rebuilding locked 41,315 modern starting intervals inside work/prepared...", flush=True)
        history.lock()
        prepare.prepare(cache)
        tables, _ = common.sources()
        rng = np.random.default_rng(1349)
        lib = modern.kernel()
        rows_w, found, controls, totals = [], [], [], []
        for tag in common.SERIES:
            batch = modern.setup(lib, tables, tag, rng)
            wins, hits, tests = modern.collect(lib, tag, batch, False, rng)
            totals.append(batch[-1])
            controls.append(tests)
            rows_w.extend(wins)
            found.extend(hits)
            del batch
        windows = {r["window"]: r for r in common.table("windows")}
        seen = defaultdict(list)
        keep = []
        for i, j, key, l_lr, r_lr, tag in sorted(found, key=lambda x: (-min(x[3:5]), x[2], x[0], x[1])):
            win = windows[key]
            start_cm = int(win["start_cm"])
            earlier = seen[i, j, win["chrom"]]
            if any(abs(start_cm - k) < 12 for k in earlier):
                continue
            earlier.append(start_cm)
            keep.append(dict(
                window=key, grid=tag, a=common.code(i), b=common.code(j),
                left_lr=l_lr, right_lr=r_lr,
                **{k: win[k] for k in ("chrom", "start_cm", "end_cm", "start_bp", "end_bp")},
            ))
        keep.sort(key=lambda r: (r["window"], r["a"], r["b"]))
        final = [dict(seed=f"S{i:05}", **r) for i, r in enumerate(keep, 1)]
        assert len(final) == 41315, len(final)
        write_tsv(work_prep / "all.tsv", final)
        counts, starts = modern.select(tables, found, rng)
        keys = {(r["window"], r["a"], r["b"]): r["seed"] for r in final}
        old = [{"previous": r["seed"], "seed": keys[r["window"], r["a"], r["b"]]} for r in starts]
        write_tsv(work_prep / "previous.tsv", old)
        assert locks_ok(mod_lock), "modern_lock SHA-256 verification failed"

    if not locks_ok(hist_lock):
        print("Rebuilding locked map.npz / quality.tsv inside work/prepared...", flush=True)
        history.lock()
        history.prepare_history(cache)
        assert locks_ok(hist_lock), "historical_lock SHA-256 verification failed"

    return common, hscreen, mod_lock, hist_lock


def main() -> None:
    t0 = time.monotonic()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo-snap", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--clean-2m", type=Path, required=True)
    ap.add_argument("--norwich-links", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    args = ap.parse_args()

    work_prep = args.work / "prepared"
    common, hscreen, mod_lock, hist_lock = prepare_locked_grids(args.repo_snap, args.cache, work_prep)

    # Record Gate 1 lock verifications
    gate1_rows = []
    for grp, lrows in (("modern_lock", mod_lock), ("historical_lock", hist_lock)):
        for r in lrows:
            got = sha256_file(work_prep / r["file"])
            assert got == r["sha256"], (r["file"], got, r["sha256"])
            gate1_rows.append(dict(check=f"{grp}:{r['file']}", expected=r["sha256"], observed=got, status="PASS"))

    # Load historical matrix, map.npz, and damage-masked Norwich clean2m
    t_repo, files = common.sources(args.cache)
    with np.load(files["matrix"], allow_pickle=False) as z:
        chrom_grid = z["chrom"].astype(np.int32)
        bp_grid = z["bp37"].astype(np.int32)
        anc_ids = [str(x) for x in z["genetic_id"]]
        packed_full = z["packed_mat"]
    with np.load(work_prep / "map.npz", allow_pickle=False) as z:
        q = z["q"].astype(np.float64)
        tv = z["tv"].astype(bool)
        cm = z["cm"].astype(np.float64)

    with np.load(args.clean_2m, allow_pickle=True) as zn:
        clean_ids = [str(x) for x in zn["genetic_id"]]
        clean_geno = zn["geno"].astype(np.uint8)
        assert clean_geno.shape == (2, len(bp_grid)), clean_geno.shape
        clean_packed = pack_rows(clean_geno)
        clean_map = {gid: clean_packed[i] for i, gid in enumerate(clean_ids)}
        clean_unpacked = {gid: clean_geno[i] for i, gid in enumerate(clean_ids)}

    # Build 6-target packed matrix: 2 Gate-1 controls + 2 clean Norwich + 2 AADR Norwich
    targets = [
        ("I13863.AG.TW", "ctrl_aadr", packed_full[anc_ids.index("I13863.AG.TW")]),
        ("ROQ4", "ctrl_tarrega", packed_full[anc_ids.index("ROQ4")]),
        ("SB605.SG", "clean2m", clean_map["SB605.SG"]),
        ("SB676.SG", "clean2m", clean_map["SB676.SG"]),
        ("SB605.SG_aadr", "aadr2m", packed_full[anc_ids.index("SB605.SG")]),
        ("SB676.SG_aadr", "aadr2m", packed_full[anc_ids.index("SB676.SG")]),
    ]
    packed_6 = np.ascontiguousarray(np.vstack([x[2] for x in targets]))
    idx_6 = np.arange(len(targets), dtype=np.int32)

    # Load participant cohort labels (A0000..A1448 Behar, B0000..B0466 Bray Ashkenazi)
    behar_labels = read_tsv(args.repo_snap / "modern_placement/03_blind/outputs/labels.tsv")
    assert len(behar_labels) == 1449

    def part_label(code: str) -> tuple[str, str]:
        if code.startswith("B"):
            return ("Bray_Ashkenazi", "Bray_Ashkenazi")
        row = behar_labels[int(code[1:])]
        return (row["broad"], row["population"])

    # Run exact locked direct.cpp + historical_screen scoring across all 41,315 modern starts!
    grids = hscreen.modern_data()
    w = hscreen.groups()
    fn = hscreen.kernel()
    seeds = read_tsv(work_prep / "all.tsv")
    prev_map = {r["seed"]: r["previous"] for r in read_tsv(work_prep / "previous.tsv")}
    assert len(seeds) == 41315

    v = np.empty((len(targets), 2, 7), dtype=np.float64)
    hits_by_target: dict[str, list[dict]] = defaultdict(list)
    testable_counts = Counter()

    t_scr0 = time.monotonic()
    for row in seeds:
        pos, mid, a_vec, p_vec = hscreen.template(row, grids, w, q)
        f_vec, t_vec = q[pos], tv[pos]
        fn(len(targets), packed_6.shape[1], len(pos), mid, packed_6, idx_6, pos, f_vec, p_vec, a_vec, t_vec.view("u1"), v)
        possible, passed = hscreen.assess(v)
        joint = possible.all(1)
        both_ok = passed.all(1)
        for ti, (tname, _, _) in enumerate(targets):
            if joint[ti]:
                testable_counts[(tname, row["grid"])] += 1
        ix = np.flatnonzero(both_ok)
        if len(ix):
            ys = hscreen.fraction(hscreen.raw(packed_6, idx_6[ix], pos))
            for ti, y_vec in zip(ix, ys):
                tname, tsrc, _ = targets[int(ti)]
                d = hscreen.detail(row, tname, v[ti], a_vec, y_vec, f_vec, t_vec, cm[pos], mid)
                if d["priority"] == 1 and d["balanced"] == 1:
                    ba, pa = part_label(row["a"])
                    bb, pb = part_label(row["b"])
                    hits_by_target[tname].append(dict(
                        seed=row["seed"], window=row["window"], grid=row["grid"],
                        a=row["a"], b=row["b"], left_lr=row["left_lr"], right_lr=row["right_lr"],
                        chrom=row["chrom"], start_cm=row["start_cm"], end_cm=row["end_cm"],
                        start_bp=row["start_bp"], end_bp=row["end_bp"],
                        previous=prev_map.get(row["seed"], "none"),
                        source_callset=tsrc,
                        broad_a=ba, pop_a=pa, broad_b=bb, pop_b=pb,
                        **{k: d[k] for k in d if k != "seed"},
                    ))
    print(f"Scored all 41,315 locked modern intervals across 6 targets in {time.monotonic()-t_scr0:.2f}s", flush=True)

    # Gate 1b: Exact 100% reproduction of modern_placement/08_single_seed/outputs/entries.tsv for I13863.AG.TW and ROQ4!
    orig_entries = read_tsv(args.repo_snap / "modern_placement/08_single_seed/outputs/entries.tsv")
    for ctrl_id in ("I13863.AG.TW", "ROQ4"):
        exp_map = {r["seed"]: r for r in orig_entries if r["id"] == ctrl_id}
        got_map = {r["seed"]: r for r in hits_by_target[ctrl_id]}
        assert set(exp_map) == set(got_map), f"Control mismatch {ctrl_id}: exp={len(exp_map)} got={len(got_map)}"
        max_diff = 0.0
        for sd, er in exp_map.items():
            gr = got_map[sd]
            for col in ("left_z", "right_z", "gain", "tv_gain", "post_left", "post_right"):
                max_diff = max(max_diff, abs(float(er[col]) - float(gr[col])))
        assert max_diff < 1e-6, f"Numeric drift on {ctrl_id}: {max_diff}"
        gate1_rows.append(dict(
            check=f"control_entries:{ctrl_id}",
            expected=f"{len(exp_map)} exact seeds",
            observed=f"{len(got_map)} exact seeds (max_diff={max_diff:.2e})",
            status="PASS",
        ))
        print(f"  Gate 1b control {ctrl_id}: {len(got_map)}/{len(exp_map)} exact seeds (max_diff={max_diff:.2e})", flush=True)

    # Clean vs AADR Norwich entry tables & audit
    clean_entries = sorted(
        hits_by_target["SB605.SG"] + hits_by_target["SB676.SG"],
        key=lambda r: (r["seed"], r["id"]),
    )
    aadr_entries = []
    for r in hits_by_target["SB605.SG_aadr"] + hits_by_target["SB676.SG_aadr"]:
        r2 = dict(r)
        r2["id"] = r["id"].replace("_aadr", "")
        aadr_entries.append(r2)
    aadr_entries.sort(key=lambda r: (r["seed"], r["id"]))

    audit_rows = []
    for nid in ("SB605.SG", "SB676.SG", "ALL"):
        cs = {(r["seed"], r["id"]) for r in clean_entries if nid == "ALL" or r["id"] == nid}
        as_ = {(r["seed"], r["id"]) for r in aadr_entries if nid == "ALL" or r["id"] == nid}
        both_ca = cs & as_
        clean_parts = {p for r in clean_entries if nid == "ALL" or r["id"] == nid for p in (r["a"], r["b"])}
        aadr_parts = {p for r in aadr_entries if nid == "ALL" or r["id"] == nid for p in (r["a"], r["b"])}
        test_aa = testable_counts[(nid, "AA")] if nid != "ALL" else sum(testable_counts[(x, "AA")] for x in ("SB605.SG", "SB676.SG"))
        test_ab = testable_counts[(nid, "AB")] if nid != "ALL" else sum(testable_counts[(x, "AB")] for x in ("SB605.SG", "SB676.SG"))
        test_bb = testable_counts[(nid, "BB")] if nid != "ALL" else sum(testable_counts[(x, "BB")] for x in ("SB605.SG", "SB676.SG"))
        audit_rows.append(dict(
            target=nid,
            testable_AA=test_aa, testable_AB=test_ab, testable_BB=test_bb,
            clean_entries=len(cs), clean_participants=len(clean_parts),
            aadr_entries=len(as_), aadr_participants=len(aadr_parts),
            shared_entries=len(both_ca),
            clean_only_entries=len(cs - as_),
            aadr_only_entries=len(as_ - cs),
            jaccard=round(len(both_ca) / max(1, len(cs | as_)), 4),
        ))

    # Cohort / population enrichment breakdown across all 1,916 participants
    all_pop_totals = Counter()
    all_pop_totals[("Bray_Ashkenazi", "Bray_Ashkenazi")] = 467
    for r in behar_labels:
        all_pop_totals[(r["broad"], r["population"])] += 1

    # Count unique participants matched per broad group for clean Norwich, AADR Norwich, and existing Erfurt/Tarrega!
    broad_totals = Counter()
    broad_totals["Bray_Ashkenazi"] = 467
    for r in behar_labels:
        broad_totals[r["broad"]] += 1

    def cohort_parts(rows: list[dict], filter_id: str | None = None) -> tuple[Counter, Counter]:
        p_set_by_broad = defaultdict(set)
        e_cnt_by_broad = Counter()
        for r in rows:
            if filter_id and r["id"] != filter_id:
                continue
            for code_col in ("a", "b"):
                code = r[code_col]
                br, _ = part_label(code)
                p_set_by_broad[br].add(code)
                e_cnt_by_broad[br] += 1
        return Counter({k: len(v) for k, v in p_set_by_broad.items()}), e_cnt_by_broad

    p_sb605, e_sb605 = cohort_parts(clean_entries, "SB605.SG")
    p_sb676, e_sb676 = cohort_parts(clean_entries, "SB676.SG")
    p_nor, e_nor = cohort_parts(clean_entries)
    p_orig, e_orig = cohort_parts(orig_entries)

    enrich_rows = []
    for br, n_tot in sorted(broad_totals.items(), key=lambda x: (-p_nor[x[0]], -x[1], x[0])):
        enrich_rows.append(dict(
            broad_group=br,
            registered_participants=n_tot,
            sb605_participants=p_sb605[br],
            sb605_pct=round(100.0 * p_sb605[br] / n_tot, 2),
            sb676_participants=p_sb676[br],
            sb676_pct=round(100.0 * p_sb676[br] / n_tot, 2),
            norwich_any_participants=p_nor[br],
            norwich_any_pct=round(100.0 * p_nor[br] / n_tot, 2),
            norwich_endpoint_hits=e_nor[br],
            erfurt_tarrega_participants=p_orig[br],
            erfurt_tarrega_pct=round(100.0 * p_orig[br] / n_tot, 2),
        ))

    # =========================================================================
    # GP>=0.99 3-way (mod_a x mod_b x Norwich) & 4-way diploid verification
    # across AA, AB, BB on ancibd_h5_38/ch1..22.h5!
    # =========================================================================
    print("Running GP>=0.99 3-way and 4-way diploid verification on ancibd_h5_38...", flush=True)
    # Load AADR 2M alleles on all union modern array positions
    union_loc = np.load(work_prep / "both_arrays.npy")
    union_keys = set(zip(chrom_grid[union_loc].tolist(), bp_grid[union_loc].tolist()))
    snp_alleles = {}
    with files["snp"].open("r", encoding="utf8") as f:
        for line in f:
            parts = line.split()
            if not parts[1].isdigit():
                continue
            k = (int(parts[1]), int(parts[3]))
            if k in union_keys:
                snp_alleles[k] = (parts[4], parts[5])

    # Load full grid arrays (loc, g, p, tv, cm) for AA, AB, BB
    grid_full = {}
    for tag in ("AA", "AB", "BB"):
        with np.load(work_prep / f"{tag}.npz", allow_pickle=False) as zg:
            loc = zg["loc"]
            grid_full[tag] = dict(
                loc=loc,
                chrom=chrom_grid[loc],
                bp=bp_grid[loc],
                g=zg["g"],
                p=zg["p"],
                tv=zg["tv"].astype(bool),
                cm=zg["cm"],
            )

    def idx_in_grid(tag: str, code: str) -> int:
        if tag == "BB":
            return int(code[1:])
        if tag == "AA":
            return int(code[1:])
        # AB: 0..1448 are A, 1449..1915 are B
        return int(code[1:]) if code[0] == "A" else 1449 + int(code[1:])

    # Load Study 14 added_norwich_segments.tsv (all 64 Norwich links) and orig_entries index by seed
    s14_links = read_tsv(args.norwich_links)
    links_by_nor_chr = defaultdict(list)
    for lk in s14_links:
        c_v = int(lk["chrom"])
        for x, y in ((lk["a"], lk["b"]), (lk["b"], lk["a"])):
            if x in ("SB605.SG", "SB676.SG"):
                links_by_nor_chr[(x, c_v)].append(dict(
                    ref=lk["ref"], tier=lk["tier"], other=y,
                    start_bp=int(lk["start_bp"]), end_bp=int(lk["end_bp"]),
                    start_cm=float(lk["start_cm"]), end_cm=float(lk["end_cm"]),
                    length_cm=float(lk["length_cm"]),
                ))

    orig_by_seed = defaultdict(set)
    for r in orig_entries:
        orig_by_seed[r["seed"]].add(r["id"])
    clean_by_seed = defaultdict(set)
    for r in clean_entries:
        clean_by_seed[r["seed"]].add(r["id"])

    # Determine needed chromosomes (all 22 for complete polarity audit!)
    i14903_row = anc_ids.index("I14903.AG")
    polarity_rows = []
    dip3_rows = []
    dip4_rows = []

    entries_by_chr = defaultdict(list)
    for r in clean_entries:
        entries_by_chr[int(r["chrom"])].append(r)

    for ch in range(1, 23):
        h5_path = args.h5_dir / f"ch{ch}.h5"
        with h5py.File(h5_path, "r") as f:
            samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
            pos = f["variants/POS"][:].astype(np.int32)
            ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]])
            alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/ALT"][:]])
            af = f["variants/AF_ALL"][:].astype(np.float64)
            gp = f["calldata/GP"][:]

        pos_to_h5 = {int(p): i for i, p in enumerate(pos)}
        # Align each grid (AA, AB, BB) onto this chromosome's H5
        aligned = {}
        for tag in ("AA", "AB", "BB"):
            gd = grid_full[tag]
            m_g = np.flatnonzero(gd["chrom"] == ch)
            mb, mh, sf = [], [], []
            for gi in m_g:
                bp_v = int(gd["bp"][gi])
                hi = pos_to_h5.get(bp_v)
                if hi is None or (ch, bp_v) not in snp_alleles:
                    continue
                a1, a2 = snp_alleles[(ch, bp_v)]
                rv, av = ref[hi], alt[hi]
                if (a1, a2) == (rv, av):
                    mb.append(gi); mh.append(hi); sf.append(True)
                elif (a1, a2) == (av, rv):
                    mb.append(gi); mh.append(hi); sf.append(False)
            mb = np.array(mb, dtype=np.int32)
            mh = np.array(mh, dtype=np.int32)
            sf = np.array(sf, dtype=bool)
            aligned[tag] = (mb, mh, sf)

            if tag == "BB":
                # Gate 1c: Strict polarity verification on BB against I14903.AG + clean2m SB605.SG + clean2m SB676.SG!
                loci = gd["loc"][mb]
                raw_14903 = ((packed_full[i14903_row, loci // 4] >> (6 - 2 * (loci % 4)).astype("u1")) & 3)
                h5_14903 = gp[mh, samps.index("I14903.AG"), :]
                c_14903 = np.where(sf, 2 - h5_14903.argmax(axis=1), h5_14903.argmax(axis=1))
                v14 = (raw_14903 < 3) & (h5_14903.max(axis=1) >= 0.99) & (c_14903 != 1)
                ag14 = float((raw_14903[v14] == c_14903[v14]).mean())

                ag_nor = {}
                for nid in ("SB605.SG", "SB676.SG"):
                    raw_n = clean_unpacked[nid][loci]
                    h5_n = gp[mh, samps.index(nid), :]
                    c_n = np.where(sf, 2 - h5_n.argmax(axis=1), h5_n.argmax(axis=1))
                    vn = (raw_n < 3) & (h5_n.max(axis=1) >= 0.99) & (c_n != 1)
                    ag_nor[nid] = float((raw_n[vn] == c_n[vn]).mean())

                af_al = np.where(sf, 1.0 - af[mh], af[mh])
                r_af = float(np.corrcoef(gd["p"][mb], af_al)[0, 1])
                assert ag14 >= 0.99 and ag_nor["SB605.SG"] >= 0.99 and ag_nor["SB676.SG"] >= 0.99 and r_af >= 0.85, (
                    ch, ag14, ag_nor, r_af
                )
                polarity_rows.append(dict(
                    chrom=ch, bb_matched=len(mb), bb_flipped=int(sf.sum()),
                    i14903_hom_agree=round(ag14, 6),
                    sb605_clean_hom_agree=round(ag_nor["SB605.SG"], 6),
                    sb676_clean_hom_agree=round(ag_nor["SB676.SG"], 6),
                    af_corr=round(r_af, 6),
                ))

        # Evaluate every clean direct Norwich entry on this chromosome
        for r in entries_by_chr[ch]:
            tag = r["grid"]
            gd = grid_full[tag]
            mb, mh, sf = aligned[tag]
            im1 = idx_in_grid(tag, r["a"])
            im2 = idx_in_grid(tag, r["b"])
            nor_id = r["id"]
            s_bp, e_bp = int(r["start_bp"]), int(r["end_bp"])
            s_cm, e_cm = float(r["start_cm"]), float(r["end_cm"])

            bp_m = gd["bp"][mb]
            in_w = (bp_m >= s_bp) & (bp_m <= e_bp)
            bi = mb[in_w]
            hi = mh[in_w]
            fl = sf[in_w]

            g1 = gd["g"][im1, bi]
            g2 = gd["g"][im2, bi]
            pv = gd["p"][bi]
            tv_m = gd["tv"][bi]
            gp_n_raw = gp[hi, samps.index(nor_id), :].astype(np.float64)
            gp_n = np.where(fl[:, None], gp_n_raw[:, ::-1], gp_n_raw)

            ok = (g1 < 3) & (g2 < 3) & (gp_n.max(axis=1) >= 0.99)
            g1o, g2o, gpo, po, tvo = g1[ok], g2[ok], gp_n[ok], pv[ok], tv_m[ok]
            n99 = int(ok.sum())
            ibs0_ab = int((np.abs(g1o.astype(int) - g2o.astype(int)) == 2).sum()) if n99 else 0
            an_call = gpo.argmax(axis=1)
            all_hom = (g1o != 1) & (g2o != 1) & (an_call != 1)
            c3_mask = all_hom & ((np.minimum(np.minimum(g1o, g2o), an_call) != np.maximum(np.maximum(g1o, g2o), an_call)))
            c3_all = int(c3_mask.sum())
            tv_n99 = int(tvo.sum())
            c3_tv = int((c3_mask & tvo).sum())
            if n99 > 0:
                ll1, lls = eval_trio_ll(g1o, g2o, gpo, po)
                llr_1vs = ll1 - lls
            else:
                llr_1vs = 0.0
            if tv_n99 > 0:
                ll1t, llst = eval_trio_ll(g1o[tvo], g2o[tvo], gpo[tvo], po[tvo])
                tv_llr_1vs = ll1t - llst
            else:
                tv_llr_1vs = 0.0

            dip3_rows.append(dict(
                seed=r["seed"], grid=tag, chrom=ch, start_bp=s_bp, end_bp=e_bp,
                start_cm=r["start_cm"], end_cm=r["end_cm"],
                norwich=nor_id, mod_a=r["a"], mod_b=r["b"],
                broad_a=r["broad_a"], broad_b=r["broad_b"],
                n99=n99, ibs0_ab=ibs0_ab, c3_all=c3_all, tv_n99=tv_n99, c3_tv=c3_tv,
                llr_1vs=round(llr_1vs, 2), tv_llr_1vs=round(tv_llr_1vs, 2),
                strong_3way=int(c3_all <= 2 and c3_tv == 0 and llr_1vs > 0 and tv_llr_1vs > 0),
            ))

            # 4-way diploid check on EVERY >=4 cM overlap with a Study 14 Norwich link!
            for lk in links_by_nor_chr[(nor_id, ch)]:
                ov_s_bp = max(s_bp, lk["start_bp"])
                ov_e_bp = min(e_bp, lk["end_bp"])
                ov_s_cm = max(s_cm, lk["start_cm"])
                ov_e_cm = min(e_cm, lk["end_cm"])
                if ov_e_bp <= ov_s_bp or (ov_e_cm - ov_s_cm) < 4.0:
                    continue
                other_id = lk["other"]
                other_h5 = H5_ALIAS.get(other_id, other_id)
                if other_h5 not in samps:
                    continue
                in_ov = (bp_m >= ov_s_bp) & (bp_m <= ov_e_bp)
                bi4, hi4, fl4 = mb[in_ov], mh[in_ov], sf[in_ov]
                g1_4, g2_4, p_4, tv_4 = gd["g"][im1, bi4], gd["g"][im2, bi4], gd["p"][bi4], gd["tv"][bi4]
                gpa_r = gp[hi4, samps.index(nor_id), :].astype(np.float64)
                gpb_r = gp[hi4, samps.index(other_h5), :].astype(np.float64)
                gpa = np.where(fl4[:, None], gpa_r[:, ::-1], gpa_r)
                gpb = np.where(fl4[:, None], gpb_r[:, ::-1], gpb_r)
                ok4 = (g1_4 < 3) & (g2_4 < 3) & (gpa.max(axis=1) >= 0.99) & (gpb.max(axis=1) >= 0.99)
                n99_4 = int(ok4.sum())
                if n99_4 == 0:
                    continue
                g1o4, g2o4, gpao4, gpbo4, po4, tvo4 = g1_4[ok4], g2_4[ok4], gpa[ok4], gpb[ok4], p_4[ok4], tv_4[ok4]
                ibs0_4 = int((np.abs(g1o4.astype(int) - g2o4.astype(int)) == 2).sum())
                ca = gpao4.argmax(axis=1)
                cb = gpbo4.argmax(axis=1)
                hom4 = (g1o4 != 1) & (g2o4 != 1) & (ca != 1) & (cb != 1)
                mx4 = np.maximum(np.maximum(g1o4, g2o4), np.maximum(ca, cb))
                mn4 = np.minimum(np.minimum(g1o4, g2o4), np.minimum(ca, cb))
                c4_m = hom4 & (mx4 != mn4)
                c4_all = int(c4_m.sum())
                tv_n99_4 = int(tvo4.sum())
                c4_tv = int((c4_m & tvo4).sum())
                ll1, l2a, l2b, lsep = eval_quartet_ll(g1o4, g2o4, gpao4, gpbo4, po4)
                llr_1v2 = ll1 - max(l2a, l2b)
                llr_1vs = ll1 - lsep
                if tv_n99_4 > 0:
                    ll1t, l2at, l2bt, lsept = eval_quartet_ll(g1o4[tvo4], g2o4[tvo4], gpao4[tvo4], gpbo4[tvo4], po4[tvo4])
                    tv_llr_1v2 = ll1t - max(l2at, l2bt)
                    tv_llr_1vs = ll1t - lsept
                else:
                    tv_llr_1v2 = tv_llr_1vs = 0.0

                is_dual = int(other_id in orig_by_seed[r["seed"]] or other_id in clean_by_seed[r["seed"]])
                monotone_ok = int(other_id in ("SB605.SG", "SB676.SG"))
                dip4_rows.append(dict(
                    tier=lk["tier"], link_ref=lk["ref"], chrom=ch,
                    ov_cm=round(ov_e_cm - ov_s_cm, 2),
                    start_cm=round(ov_s_cm, 2), end_cm=round(ov_e_cm, 2),
                    norwich=nor_id, linked_medieval=other_id, link_cm=round(lk["length_cm"], 2),
                    seed=r["seed"], grid=tag, mod_a=r["a"], mod_b=r["b"],
                    is_direct_dual_carrier=is_dual, monotone_from_norwich=monotone_ok,
                    n99=n99_4, ibs0_ab=ibs0_4, c4_all=c4_all, tv_n99=tv_n99_4, c4_tv=c4_tv,
                    llr_1v2=round(llr_1v2, 2), llr_1vs=round(llr_1vs, 2),
                    tv_llr_1v2=round(tv_llr_1v2, 2), tv_llr_1vs=round(tv_llr_1vs, 2),
                    strong_4way=int(c4_all <= 3 and c4_tv <= 1 and llr_1v2 > 0 and llr_1vs > 0 and tv_llr_1v2 > 0 and tv_llr_1vs > 0),
                ))

    dip3_rows.sort(key=lambda r: (r["chrom"], float(r["start_cm"]), r["norwich"], r["seed"]))
    dip4_rows.sort(key=lambda r: (r["tier"], r["chrom"], r["start_cm"], r["norwich"], r["linked_medieval"], r["seed"]))

    write_tsv(args.out / "gate1_parity.tsv", gate1_rows)
    write_tsv(args.out / "norwich_direct_entries_clean.tsv", clean_entries,
              list(clean_entries[0].keys()) if clean_entries else ["seed", "id"])
    write_tsv(args.out / "norwich_direct_entries_aadr.tsv", aadr_entries,
              list(aadr_entries[0].keys()) if aadr_entries else ["seed", "id"])
    write_tsv(args.out / "clean_vs_aadr_audit.tsv", audit_rows)
    write_tsv(args.out / "norwich_cohort_enrichment.tsv", enrich_rows)
    write_tsv(args.out / "diploid_polarity_qc.tsv", polarity_rows)
    write_tsv(args.out / "norwich_direct_diploid_3way.tsv", dip3_rows,
              list(dip3_rows[0].keys()) if dip3_rows else ["seed", "norwich", "c3_all"])
    write_tsv(args.out / "norwich_direct_diploid_4way.tsv", dip4_rows,
              list(dip4_rows[0].keys()) if dip4_rows else ["tier", "link_ref", "norwich", "linked_medieval", "seed"])

    n_strong3 = sum(r["strong_3way"] for r in dip3_rows)
    n_c3_0 = sum(1 for r in dip3_rows if r["c3_all"] == 0)
    n_dual4 = sum(r["is_direct_dual_carrier"] for r in dip4_rows)
    n_strong4 = sum(r["strong_4way"] for r in dip4_rows)
    print(
        f"Stage 1 complete in {time.monotonic()-t0:.1f}s: "
        f"clean_entries={len(clean_entries)} (SB605={len(hits_by_target['SB605.SG'])}, SB676={len(hits_by_target['SB676.SG'])}), "
        f"aadr_entries={len(aadr_entries)}, "
        f"3way_c3_0={n_c3_0}/{len(dip3_rows)} (strong={n_strong3}), "
        f"4way_overlaps={len(dip4_rows)} (dual_carrier={n_dual4}, strong={n_strong4})",
        flush=True,
    )


if __name__ == "__main__":
    main()
