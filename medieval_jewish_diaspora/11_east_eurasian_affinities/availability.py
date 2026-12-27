"""Count available sites, without comparing alleles between people or populations."""
import argparse
import hashlib
from collections import defaultdict
from pathlib import Path

import numpy as np

from common import (BUNDLE, CARRIERS, ROSTER, SOURCES, WINDOWS, digest, earlier,
                    read, record, require, reserve_mask, write)
from frames import comparisons, date_checks, metadata_ok


def check_grid(path, ix, chrom, bp, tv):
    """Compare every mapped archive position and mutation class, including unused rows."""
    n = 0
    with path.open() as markers:
        for i, line in enumerate(markers):
            if n == len(ix):
                break
            if ix[n] != i:
                continue
            _, c, _, pos, first, second = line.split()
            transversion = (first in "AG") != (second in "AG")
            require(int(c) == chrom[n] and int(pos) == bp[n] and transversion == bool(tv[n]),
                    f"Marker mismatch on archive row {i + 1}")
            n += 1
    require(n == len(ix) == 1145078, "Incomplete archive grid")


def load_availability(cache, bundle, selection, inputs):
    refs = earlier()
    for name, expected in BUNDLE.items():
        item = record(bundle / name, name, "adna-cross-site-kinship/66, Track B, 43 panels")
        require(item["sha256"] == expected, f"Changed Track B {name}")
        inputs.append(item)
    for name, ref in refs.items():
        if name in {"erfurt_norwich_50_aut.npz", "roquetes_11_called.npz"}:
            continue
        inputs.append(dict(file=name, source=ref["accession"], bytes=ref["size_bytes"], sha256=ref["sha256"]))
    for name in ("tier1_full.npz", "tier2_matched.npz"):
        require(digest(cache / name) == refs[name]["sha256"], name)
    require(BUNDLE["markers.snp"] == refs["v66.p1_2M_compatibility.aadr.patch.PUB.snp"]["sha256"],
            "Ordered archive marker file")
    with np.load(cache / "tier1_full.npz", allow_pickle=False) as z:
        ix = z["ix"]
        chrom, bp, cm, tv = (z[k] for k in ("chrom", "bp37", "cm", "is_tv"))
    check_grid(bundle / "markers.snp", ix, chrom, bp, tv)
    with np.load(cache / "tier2_matched.npz", allow_pickle=False) as z:
        reserve = z["t1_idx"][~z["ld_mask"].astype(bool)]
        typed = z["gh_geno"][:, ~z["ld_mask"].astype(bool)] < 3
    with np.load(selection, allow_pickle=False) as z:
        require(np.array_equal(ix[reserve], z["reserve"]), "Reserve mapping")
        carriers = z["carriers"]
        rank = z["study08_windows"]
    require(carriers.dtype == np.bool_ and hashlib.sha256(carriers.tobytes()).hexdigest() == CARRIERS,
            "Changed Study 08 participant assignments")
    require(carriers.shape == (272, 588) and len(reserve) == 98897 and typed.shape == (272, 98897),
            "Modern data shape")
    panel = read(bundle / "panel.tsv")
    ids = {r["genetic_id"]: i for i, r in enumerate(panel)}
    require(len(ids) == len(panel) == 13948, "Panel size or duplicate ID")
    with np.load(bundle / "panel.npz", allow_pickle=False) as z:
        require(z["genetic_id"].tolist() == list(ids) and str(z["snp_sha256"]) == BUNDLE["markers.snp"],
                "Historical row order or marker mismatch")
        packed = z["packed_mat"]
    require(packed.shape == (13948, (1243531 + 3) // 4) and packed.dtype == np.uint8, "Packed matrix shape")
    return (ix, chrom, bp, cm.astype(float), tv.astype(bool), reserve, typed, carriers, rank,
            panel, ids, packed)


MIN_CALLS = 50_000


def count_autosomal_calls(packed, pos, ix):
    """Count non-missing calls across the 1,145,078 autosomal grid without reading alleles."""
    cols = ix >> 2
    shift = (6 - 2 * (ix & 3)).astype("u1")
    counts = np.empty(len(pos), dtype=np.int32)
    for start in range(0, len(pos), 256):
        block = packed[pos[start:start + 256]]
        counts[start:start + len(block)] = (((block[:, cols] >> shift) & 3) != 3).sum(axis=1)
    return counts


def common_mask(available, rows, indices):
    # No single site may supply an entire regional estimate.
    sites = defaultdict(list)
    for i in indices:
        sites[rows[i]["site"], rows[i]["country"]].append(i)
    n = available[indices].sum(axis=0)
    distinct = np.zeros(n.size, dtype=int)
    for same_site in sites.values():
        distinct += available[same_site].any(axis=0)
    return (n >= 3) & (distinct >= 2)


def audit(args):
    require(digest(args.tables / "windows.tsv") == WINDOWS, "Study 08 replay changed")
    require(digest(args.tables / "roster.tsv") == ROSTER, "Unexpected study roster")
    require(digest(args.tables / "sources.tsv") == SOURCES, "Changed metadata sources")
    inputs = []
    ix, ch, bp, cm, tv, reserve, typed, carriers, rank, panel, ids, packed = load_availability(
        args.cache, args.bundle, args.selection, inputs)
    windows = read(args.tables / "windows.tsv")
    rows = read(args.tables / "roster.tsv")
    require(len(rows) == len({r["master_id"] for r in rows}), "Duplicate target")
    pos = [ids[r["genetic_id"]] for r in rows]
    called = count_autosomal_calls(packed, pos, ix)
    for i, k in enumerate(pos):
        r, p = rows[i], panel[k]
        require(r["master_id"] == p["master_id"] and p["role"] == "PRIMARY", "Panel identity mismatch")
        require(p["tv_only_guard"] in {"0", "1"}, "Missing marker guard")
        r["guard"] = p["tv_only_guard"]
        r["called_autosomal"] = int(called[i])
        r["low_cov"] = str(int(called[i] < MIN_CALLS))
    frames = list(comparisons(rows))
    n_tests = len(frames)
    frames += list(date_checks(rows, frames))
    pairs = [dict(**d, windows=0, chromosomes=set(), ranks=[]) for d, _, _ in frames]
    guarded = np.array([r["guard"] == "1" for r in rows])
    output = []
    for w in windows:
        key = int(w["window"])
        target = carriers[:, key]
        require(rank[int(w["rank"]) - 1] == key and target.sum() == int(w["gh_n_ge10"]), "Carrier count")
        c, lo, hi = (int(w[k]) for k in ("chrom", "bp_start", "bp_end"))
        use = reserve_mask(ch, bp, cm, reserve, c, lo, hi, int(w["bin_6cm"]))
        mask = typed[:, use]
        tv_here = tv[reserve[use]]
        require(use.sum() == int(w["reserve"]) and tv_here.sum() == int(w["reserve_tv"]), "Reserve counts")
        modern = (mask[target].sum(0) >= 2) & (mask[~target].mean(0) >= 0.90)
        raw = ix[reserve[use]]
        # Only a call/no-call flag enters the summary. Missing code is 3 in the public bundle.
        available = ((packed[np.ix_(pos, raw >> 2)] >> (6 - 2 * (raw & 3)).astype("u1")) & 3) != 3
        available[guarded] &= tv_here
        output.append(dict(rank=w["rank"], window=key, chrom=c, carriers=int(target.sum()),
                           common_modern=int(modern.sum()), common_modern_tv=int((modern & tv_here).sum())))
        if target.sum() < 2:
            continue
        for item, (design, x, y) in zip(pairs, frames):
            if not metadata_ok(design):
                continue
            common = modern & common_mask(available, rows, x) & common_mask(available, rows, y)
            if (common & tv_here).sum() < 10 or (item["markers"] == "all" and common.sum() < 50):
                continue
            item["windows"] += 1
            item["chromosomes"].add(c)
            item["ranks"].append(w["rank"])
    for r in pairs:
        r["chromosomes"] = len(r["chromosomes"])
        r["ranks"] = ",".join(r["ranks"]) or "none"
        r["status"] = ("sufficient_coverage" if r["windows"] >= 10 and r["chromosomes"] >= 8
                       else "insufficient_coverage")
    write(args.out / "availability.tsv", output)
    write(args.out / "contrasts.tsv", pairs[:n_tests])
    write(args.out / "date_checks.tsv", pairs[n_tests:])
    write(args.out / "guarded.tsv", [dict(genetic_id=r["genetic_id"]) for r in rows if r["guard"] == "1"])
    write(args.out / "low_coverage.tsv",
          [dict(genetic_id=r["genetic_id"], called_autosomal=r["called_autosomal"])
           for r in rows if r["low_cov"] == "1"])
    write(args.out / "inputs.tsv", read(args.tables / "sources.tsv") + inputs)
    print(f"Aligned {len(rows)} historical rows ({sum(r['low_cov'] == '1' for r in rows)} < {MIN_CALLS:,} calls). "
          f"Checked {n_tests} contrasts and {len(pairs) - n_tests} date strata for coverage.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cache", "bundle", "selection", "tables", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    audit(parser.parse_args())
