#!/usr/bin/env python3
"""Stage 1 (geekom): Formal validation of Norwich SB604.SG (ENA:PRJEB55223 / ERR10077611).

Executes:
  1A. Deep YFull v10/v14 paternal subclade calling directly on norwich_SB604.SG.Y.bam
      (MQ >= 30, BQ >= 30, 3 bp terminal trim, template-deduplicated) across the full
      J-P58 subtree (4,967 subclades, 8,509 GRCh37 SNPs) plus J1 trunk checks.
  1B. Exact Study 10/11/14 rng(1348) check/audit reserved-marker validation on all 88
      SB604.SG ancIBD >= 8 cM segments (both clean2m and raw AADR sensitivity), gated by
      bit-exact reproduction of Study 14 SB605.SG/SB676.SG check/audit counts.
  1C. Local candidate 3-Norwich-root panel builds (jewish_norwich3_main_12cm.jsonl and
      jewish_norwich3_exploratory_8cm.jsonl), genetic_network.loci --junctions 2 indexing,
      and GP >= 0.99 3-way diploid single-copy auditing across all new SB604.SG 3-person
      historical loci (gated on Study 14 chr4 SB676/I14903/ROQ2 parity).
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import h5py
import numpy as np
import pysam

MATRIX_SHA256 = "a3393fc8ef4401357229a8bc6534551c49044d03a14821f63b10a257acaa0a8b"
FIELDS = ("in_n", "in_tv", "in_diff", "in_diff_tv", "out_n", "out_tv", "out_diff", "out_diff_tv")

CENTROMERES_GRCH37 = {
    1: (121_535_434, 142_535_434), 2: (92_326_171, 95_326_171), 3: (90_504_854, 93_504_854),
    4: (49_660_117, 52_660_117), 5: (46_405_641, 49_405_641), 6: (58_830_166, 61_830_166),
    7: (58_054_331, 61_054_331), 8: (43_838_887, 46_838_887), 9: (47_367_679, 65_500_000),
    10: (39_254_935, 42_254_935), 11: (51_644_205, 54_644_205), 12: (34_856_694, 37_856_694),
    13: (16_000_000, 19_000_000), 14: (16_000_000, 19_000_000), 15: (17_000_000, 26_000_000),
    16: (35_335_801, 46_500_000), 17: (22_263_006, 25_263_006), 18: (15_460_898, 18_460_898),
    19: (24_681_782, 27_681_782), 20: (26_369_569, 29_369_569), 21: (11_288_129, 17_000_000),
    22: (13_000_000, 18_000_000),
}

# Eligible medieval roots (Study 10/11/14 gp99 >= 0.65 rule: excludes low_gp I13861/I13870/I14737/I14739/ROQ1
# and non-canonical duplicate I14852.AG)
EXCLUDED_LOW_GP = {"I13861.AG", "I13870.AG", "I14737.AG", "I14739.AG", "ROQ1", "I14852.AG"}
NORWICH_ROOTS = {"SB605.SG", "SB676.SG", "SB604.SG"}
# Study 11 people.tsv person -> direct-call ID mapping (higher-coverage shotgun direct rows)
H5_TO_DIRECT = {
    "I14738.AG": "I14738.SG",
    "I14740.AG": "I14740.SG",
    "I14847.AG": "I14847.SG",
}
DIRECT_TO_H5 = {v: k for k, v in H5_TO_DIRECT.items()}

PROTOCOL_MAIN = "reserved-autosomal-ibd1-v1"
PROTOCOL_EXP8_NORWICH3 = (
    "reserved-autosomal-ibd1-v1"
    "+retrospective-stage4-ibd1-6-to-12-v1"
    "+calibrated-medieval-ibd1-8-to-12-v1"
    "+norwich-clean2m-ibd1-min8cm-v1"
    "+norwich-sb604-clean2m-ibd1-min8cm-v1"
)

SB604_PERSON = {
    "assay": "Shotgun",
    "date": "1150-1250 CE",
    "id": "SB604.SG",
    "kind": "person",
    "mean_ce": "1200.0",
    "reserved": False,
    "review": "mt_unknown,damage_unknown",
    "root": True,
    "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
}


def log(*a):
    print(f"[{monotonic():.1f}s]", *a, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def is_hard(c: int, s: int, e: int) -> bool:
    return (c == 6 and s <= 35_000_000 and e >= 25_000_000) or (c == 8 and s <= 13_000_000 and e >= 7_000_000)


def is_centro_or_hard(c: int, s: int, e: int) -> bool:
    if is_hard(c, s, e):
        return True
    cs, ce = CENTROMERES_GRCH37[c]
    return not (e < cs - 2_000_000 or s > ce + 2_000_000)


def vote(row: dict) -> str:
    n, t, d, v, m, u, e, w = [Decimal(str(row[k])) for k in FIELDS]
    require(
        all(x == int(x) for x in (n, t, m, u))
        and 0 <= v <= t <= n
        and 0 <= d - v <= n - t
        and 0 <= w <= u <= m
        and 0 <= e - w <= m - u,
        f"Invalid marker counts: {row}",
    )
    if n < 30 or t < 6 or m < 300 or u < 60 or not e or not w:
        return "sparse"
    return "pass" if 10 * d * m < 9 * e * n and v * u < w * t else "fail"


# ---------------------------------------------------------------------------
# Part 1A: Deep YFull resolution directly on norwich_SB604.SG.Y.bam
# ---------------------------------------------------------------------------

def run_yfull_deep_call(bam_path: Path, tree_json: Path, pos_txt: Path, out_dir: Path) -> dict:
    log("Part 1A: Deep YFull subclade resolution on", bam_path.name)
    tree = json.loads(tree_json.read_text(encoding="utf-8"))
    parent: dict[str, str | None] = {}
    for par, chs in tree.items():
        if par not in parent:
            parent[par] = None
        for ch in chs:
            parent[ch] = par

    # Collect trunk J1..J-P58 + entire J-P58 subtree
    trunk = []
    cur = "J-P58"
    while cur is not None:
        trunk.append(cur)
        if cur == "J":
            break
        cur = parent.get(cur)
    trunk.reverse()

    subtree_nodes = set(trunk)
    st = ["J-P58"]
    while st:
        u = st.pop()
        subtree_nodes.add(u)
        st.extend(tree.get(u, []))

    # Collect unique single-allele-change GRCh37 Y positions in subtree_nodes
    by_bp_raw: dict[int, set[tuple[str, str, str, str]]] = defaultdict(set)
    snp_names: dict[tuple[int, str], list[str]] = defaultdict(list)
    with pos_txt.open(encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            _, sname, branch, bp_s, change, anc, der = p[:7]
            if branch not in subtree_nodes:
                continue
            bp = int(bp_s)
            if not (2_649_521 <= bp <= 59_034_049):
                continue
            if {anc, der} <= set("ACGT") and anc != der and change == f"{anc}->{der}":
                by_bp_raw[bp].add((branch, anc, der, change))
                snp_names[(bp, branch)].append(sname)

    points: dict[int, tuple[str, str, str, str]] = {}
    for bp, s in by_bp_raw.items():
        if len(s) == 1:
            (branch, anc, der, change), = s
            points[bp] = (branch, anc, der, "/".join(sorted(set(snp_names[(bp, branch)]))))
    log(f"  Loaded {len(points):,} unique GRCh37 SNPs across {len(subtree_nodes):,} J->J-P58 nodes")

    # Pileup directly on Y BAM (MQ >= 30, BQ >= 30, 3 bp terminal trim, template-deduped)
    offsets = sorted(bp - 1 for bp in points)
    calls: dict[int, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        y_contig = "Y" if "Y" in bam.references else "chrY"
        for rec in bam.fetch(y_contig, offsets[0], offsets[-1] + 1):
            if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.mapping_quality == 255:
                continue
            i = bisect_left(offsets, rec.reference_start)
            if i == len(offsets) or rec.reference_end is None or offsets[i] >= rec.reference_end:
                continue
            seq, qs = rec.query_sequence, rec.query_qualities
            if not seq or qs is None:
                continue
            rg = rec.get_tag("RG") if rec.has_tag("RG") else ""
            tkey = (rg, rec.query_name)
            nseq = len(seq)
            for q, pos in rec.get_aligned_pairs(matches_only=True):
                if pos + 1 in points and 3 <= q < nseq - 3 and qs[q] >= 30 and seq[q] in "ACGT":
                    calls[pos + 1][tkey].add(seq[q])

    # Summarize per-SNP and per-branch counts
    branch_stats: dict[str, dict] = defaultdict(lambda: {
        "n_snps_total": 0, "n_snps_cov": 0, "n_der_snps": 0, "n_anc_snps": 0,
        "n_der_tv": 0, "n_anc_tv": 0, "der_reads": 0, "anc_reads": 0, "other_reads": 0,
        "der_list": [], "anc_list": [],
    })
    snp_rows = []
    for bp, (branch, anc, der, sname) in sorted(points.items()):
        st_b = branch_stats[branch]
        st_b["n_snps_total"] += 1
        tmap = calls.get(bp)
        if not tmap:
            continue
        bases = Counter(next(iter(s)) for s in tmap.values() if len(s) == 1)
        d_c = bases[der]
        a_c = bases[anc]
        o_c = sum(bases.values()) - d_c - a_c
        tot = d_c + a_c + o_c
        if tot == 0:
            continue
        is_tv = int("".join(sorted((anc, der))) not in ("AG", "CT"))
        st_b["n_snps_cov"] += 1
        st_b["der_reads"] += d_c
        st_b["anc_reads"] += a_c
        st_b["other_reads"] += o_c
        state = "derived" if (d_c > 0 and a_c == 0) else ("ancestral" if (a_c > 0 and d_c == 0) else "mixed")
        if state == "derived":
            st_b["n_der_snps"] += 1
            st_b["n_der_tv"] += is_tv
            st_b["der_list"].append(f"{sname}({d_c})")
        elif state == "ancestral":
            st_b["n_anc_snps"] += 1
            st_b["n_anc_tv"] += is_tv
            st_b["anc_list"].append(f"{sname}({a_c})")
        if state in ("derived", "mixed") or branch in trunk:
            snp_rows.append({
                "branch": branch, "snp": sname, "bp37": bp, "anc": anc, "der": der,
                "is_tv": is_tv, "der_templates": d_c, "anc_templates": a_c, "other_templates": o_c,
                "state": state,
            })

    # Score every node in J-P58 subtree by cumulative path support (derived SNPs - 3*ancestral SNPs)
    def path_from_root(node: str) -> list[str]:
        out = []
        c = node
        while c is not None:
            out.append(c)
            if c == "J":
                break
            c = parent.get(c)
        return list(reversed(out))

    # Candidate derived tips: nodes under J-P58 with >=1 derived SNP and 0 ancestral SNPs on the node itself
    cand_nodes = []
    for node in subtree_nodes:
        st_n = branch_stats[node]
        if st_n["n_der_snps"] > 0:
            path = path_from_root(node)
            p_der = sum(branch_stats[x]["n_der_snps"] for x in path if x != "J")
            p_anc = sum(branch_stats[x]["n_anc_snps"] for x in path if x != "J")
            p_der_reads = sum(branch_stats[x]["der_reads"] for x in path if x != "J")
            p_anc_reads = sum(branch_stats[x]["anc_reads"] for x in path if x != "J")
            p_der_tv = sum(branch_stats[x]["n_der_tv"] for x in path if x != "J")
            # Count derived nodes along path below J-P58
            p58_idx = path.index("J-P58") if "J-P58" in path else len(path)
            below = path[p58_idx + 1:]
            below_der_nodes = sum(1 for x in below if branch_stats[x]["n_der_snps"] > 0)
            below_anc_nodes = sum(1 for x in below if branch_stats[x]["n_anc_snps"] > 0 and branch_stats[x]["n_der_snps"] == 0)
            cand_nodes.append((
                below_anc_nodes == 0 and st_n["n_anc_snps"] == 0,
                p_der - 4 * p_anc,
                below_der_nodes,
                len(path),
                p_der_reads,
                node,
                path,
                p_der, p_anc, p_der_tv, p_der_reads, p_anc_reads,
            ))

    cand_nodes.sort(reverse=True)
    log("  Top 10 candidate YFull nodes under J-P58:")
    for item in cand_nodes[:10]:
        clean_p, score, bdn, depth, pdr, node, path, pd_, pa_, pdtv, dr, ar = item
        st_n = branch_stats[node]
        log(f"    {node:18s} clean={clean_p} depth={depth:2d} path_der={pd_:3d}(tv={pdtv:2d},r={dr:4d}) path_anc={pa_:2d}(r={ar:3d}) node_der={st_n['n_der_snps']} node_anc={st_n['n_anc_snps']} snps={','.join(st_n['der_list'][:5])}")

    best = cand_nodes[0]
    best_node = best[5]
    best_path = best[6]

    # Build path + sibling negative-control report
    path_rows = []
    for idx, node in enumerate(best_path):
        st_n = branch_stats[node]
        path_rows.append({
            "role": "path", "depth": idx, "parent": best_path[idx - 1] if idx > 0 else "",
            "branch": node,
            "n_snps_total": st_n["n_snps_total"], "n_snps_cov": st_n["n_snps_cov"],
            "n_der_snps": st_n["n_der_snps"], "n_anc_snps": st_n["n_anc_snps"],
            "n_der_tv": st_n["n_der_tv"], "n_anc_tv": st_n["n_anc_tv"],
            "der_reads": st_n["der_reads"], "anc_reads": st_n["anc_reads"],
            "sample_der_snps": ";".join(st_n["der_list"][:10]),
            "sample_anc_snps": ";".join(st_n["anc_list"][:10]),
        })
        # Also record covered children (siblings of next step, or children of terminal node)
        nxt = best_path[idx + 1] if idx + 1 < len(best_path) else None
        for ch in tree.get(node, []):
            if ch == nxt:
                continue
            st_c = branch_stats[ch]
            if st_c["n_snps_cov"] > 0:
                path_rows.append({
                    "role": "child_of_tip" if nxt is None else "sibling_neg_ctrl",
                    "depth": idx + 1, "parent": node, "branch": ch,
                    "n_snps_total": st_c["n_snps_total"], "n_snps_cov": st_c["n_snps_cov"],
                    "n_der_snps": st_c["n_der_snps"], "n_anc_snps": st_c["n_anc_snps"],
                    "n_der_tv": st_c["n_der_tv"], "n_anc_tv": st_c["n_anc_tv"],
                    "der_reads": st_c["der_reads"], "anc_reads": st_c["anc_reads"],
                    "sample_der_snps": ";".join(st_c["der_list"][:10]),
                    "sample_anc_snps": ";".join(st_c["anc_list"][:10]),
                })

    write_tsv(out_dir / "sb604_yfull_path.tsv", path_rows)
    write_tsv(out_dir / "sb604_yfull_derived_snps.tsv", snp_rows)
    log(f"  Resolved SB604.SG terminal YFull branch: {best_node} (path: {' -> '.join(best_path)})")
    return {"terminal_branch": best_node, "path": best_path, "n_snps_tested": len(points)}


# ---------------------------------------------------------------------------
# Part 1B: Exact Study 10/11/14 rng(1348) check/audit reserved-marker validation
# ---------------------------------------------------------------------------

def build_reserved_grid(matrix_path: Path, s11_work_orig: Path, norwich_clean_npz: Path, erfurt_norwich_aadr_npz: Path):
    require(sha256_file(matrix_path) == MATRIX_SHA256, "Matrix SHA-256 mismatch")
    roster = read_tsv(s11_work_orig / "roster.tsv")
    with np.load(matrix_path, allow_pickle=False) as z:
        require(list(z["genetic_id"]) == [r["genetic_id"] for r in roster], "Roster order mismatch")
        chrom, bp, tv, cm = [z[k] for k in ("chrom", "bp37", "is_tv", "cm")]
        packed = z["packed_mat"]
    for a, r in zip((chrom, bp, tv, cm), read_tsv(s11_work_orig / "map.tsv"), strict=True):
        require(hashlib.sha256(a.tobytes()).hexdigest() == r["sha256"], f"Map hash mismatch: {r['source']}")
    bg = np.array([i for i, r in enumerate(roster) if r["role"] == "BG_HISTORICAL"])
    require(len(bg) == 5876, f"Expected 5876 BG_HISTORICAL, got {len(bg)}")

    calls = np.zeros((packed.shape[1], 4), dtype="i4")
    alt = np.zeros_like(calls)
    for i in range(0, len(bg), 64):
        chunk = packed[bg[i:i + 64]]
        for j in range(4):
            v = (chunk >> (6 - 2 * j)) & 3
            calls[:, j] += (v != 3).sum(0, dtype="i4")
            v[v == 3] = 0
            alt[:, j] += v.sum(0, dtype="i4")
    n = calls.ravel()[:len(bp)]
    freq = alt.ravel()[:len(bp)] / (2 * np.maximum(1, n))
    keep = (n >= 50) & (2 * freq * (1 - freq) >= 0.02)
    for c, x, y in ((6, 25_000_000, 35_000_000), (8, 7_000_000, 13_000_000)):
        keep &= ~((chrom == c) & (bp >= x) & (bp <= y))
    u = np.random.default_rng(1348).random(int(keep.sum()))
    part = np.select([u < 0.6, u < 0.8], [0, 1], default=2)
    for i, r in enumerate(read_tsv(s11_work_orig / "partition.tsv")):
        require(int(r["sites"]) == int((part == i).sum()) and int(r["tv"]) == int(tv[keep][part == i].sum()), f"Partition mismatch {i}")

    idx = np.flatnonzero(keep)[part > 0]
    p_sub = part[part > 0]
    c_sub, bp_sub, tv_sub = chrom[idx], bp[idx], tv[idx]
    b_idx = idx // 4
    b_shf = (6 - 2 * (idx % 4)).astype(np.uint8)

    # Extract all medieval Erfurt/Tarrega rows from matrix
    gid_to_row = {r["genetic_id"]: i for i, r in enumerate(roster)}
    g_clean: dict[str, np.ndarray] = {}
    g_aadr: dict[str, np.ndarray] = {}
    for gid, i in gid_to_row.items():
        if gid.startswith(("I138", "I147", "I148", "I149", "ROQ", "SB6")):
            arr = (packed[i, b_idx] >> b_shf) & 3
            g_clean[gid] = arr
            g_aadr[gid] = arr

    # Overlay clean2m Norwich calls (SB605.SG, SB676.SG, SB604.SG)
    with np.load(norwich_clean_npz, allow_pickle=True) as z:
        nids = [str(x) for x in z["genetic_id"].tolist()]
        ngeno = z["geno"]
        require(ngeno.shape[1] == len(bp), f"Norwich clean2m SNP len mismatch: {ngeno.shape}")
        for pos, nid in enumerate(nids):
            g_clean[nid] = ngeno[pos, idx].astype(np.uint8)

    # Overlay raw AADR Norwich calls for sensitivity control
    with np.load(erfurt_norwich_aadr_npz, allow_pickle=True) as z:
        eids = [str(x) for x in z["genetic_id"].tolist()]
        egeno = z["aut_geno"]
        require(egeno.shape[1] == len(bp), f"Erfurt/Norwich AADR SNP len mismatch: {egeno.shape}")
        for pos, eid in enumerate(eids):
            if eid in NORWICH_ROOTS:
                g_aadr[eid] = egeno[pos, idx].astype(np.uint8)

    # Gate 1 polarity check on SB604.SG polymorphic check+audit transversions vs raw AADR
    x_c, x_a = g_clean["SB604.SG"], g_aadr["SB604.SG"]
    mask_tv = tv_sub & (x_c != 3) & (x_a != 3)
    conc_tv = float((x_c[mask_tv] == x_a[mask_tv]).mean())
    log(f"  SB604.SG check+audit TV concordance vs raw AADR: {conc_tv:.4f} (n={int(mask_tv.sum()):,})")
    require(conc_tv >= 0.85, f"SB604.SG polarity check failed: {conc_tv}")

    return (c_sub, bp_sub, tv_sub, p_sub), g_clean, g_aadr, conc_tv


def score_segments(grid_tuple, g_map: dict[str, np.ndarray], seg_rows: list[dict], source_label: str) -> list[dict]:
    c_sub, bp_sub, tv_sub, p_sub = grid_tuple
    coords = c_sub.astype("i8") * 1_000_000_000 + bp_sub

    # Group by (pair, regime) — exact Study 10/11/14 union exclusion rule!
    # For each regime ("ge12" vs "8_to_12"), outside excludes ALL same-pair segments with length_cm >= threshold
    # (12 for ge12; 8 for 8_to_12) and hard == 0.
    by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for r in seg_rows:
        pair_k = tuple(sorted((r["iid1"], r["iid2"])))
        by_pair[pair_k].append(r)

    out_rows = []
    for (a, b), rows in sorted(by_pair.items()):
        da, db = H5_TO_DIRECT.get(a, a), H5_TO_DIRECT.get(b, b)
        x, y = g_map[da], g_map[db]
        use = (x < 3) & (y < 3)
        twice = 1 - (x.astype("i2") - 1) * (y.astype("i2") - 1)

        def count_idx(idx_sel):
            u = use[idx_sel]
            tw = twice[idx_sel]
            ps = p_sub[idx_sel]
            tvs = tv_sub[idx_sel]
            res = {}
            for k, role in ((1, "check"), (2, "audit")):
                m = u & (ps == k)
                mt = m & tvs
                res[role] = (int(m.sum()), int(mt.sum()), int(tw[m].sum()) / 2.0, int(tw[mt].sum()) / 2.0)
            return res

        tot = count_idx(slice(None))

        def seg_idx(r):
            base = int(r["ch"]) * 1_000_000_000
            s_i, e_i = np.searchsorted(coords, [base + int(r["StartBP"]), base + int(r["EndBP"]) + 1])
            return np.arange(s_i, e_i)

        for regime, min_thr in (("ge12", 12.0), ("8_to_12", 8.0)):
            # Outside mask for this regime = union of all segments >= min_thr with hard == 0
            outside_segs = [r for r in rows if float(r["length_cm"]) >= min_thr and not is_hard(int(r["ch"]), int(r["StartBP"]), int(r["EndBP"]))]
            if outside_segs:
                union_idx = np.unique(np.concatenate([seg_idx(r) for r in outside_segs]))
                u_cnt = count_idx(union_idx)
                out_cnt = {role: tuple(tot[role][j] - u_cnt[role][j] for j in range(4)) for role in ("check", "audit")}
            else:
                out_cnt = tot

            target_segs = [
                r for r in rows
                if (float(r["length_cm"]) >= 12.0 if regime == "ge12" else (8.0 <= float(r["length_cm"]) < 12.0))
            ]
            for r in target_segs:
                ch = int(r["ch"])
                sbp, ebp = int(r["StartBP"]), int(r["EndBP"])
                lcm = float(r["length_cm"])
                markers = int(r["length"])
                hard_f = int(is_hard(ch, sbp, ebp))
                ch_f = int(is_centro_or_hard(ch, sbp, ebp))
                cs_f = int((ch_f == 0) and (markers / lcm >= 220.0))
                elig_f = int((r["iid1"] not in EXCLUDED_LOW_GP) and (r["iid2"] not in EXCLUDED_LOW_GP))

                in_cnt = count_idx(seg_idx(r))
                rec = {
                    "source_calls": source_label,
                    "ref": r["ref"],
                    "iid1": r["iid1"],
                    "iid2": r["iid2"],
                    "direct1": H5_TO_DIRECT.get(r["iid1"], r["iid1"]),
                    "direct2": H5_TO_DIRECT.get(r["iid2"], r["iid2"]),
                    "eligible_pair": elig_f,
                    "chrom": ch,
                    "start_bp": sbp,
                    "end_bp": ebp,
                    "start_cm": f"{float(r['StartM']) * 100:.4f}",
                    "end_cm": f"{float(r['EndM']) * 100:.4f}",
                    "length_cm": f"{lcm:.4f}",
                    "markers": markers,
                    "hard": hard_f,
                    "centro_or_hard": ch_f,
                    "clean_strict": cs_f,
                    "regime": regime,
                }
                for role in ("check", "audit"):
                    in_n, in_tv, in_d, in_dtv = in_cnt[role]
                    ou_n, ou_tv, ou_d, ou_dtv = out_cnt[role]
                    vdict = {
                        "in_n": in_n, "in_tv": in_tv, "in_diff": in_d, "in_diff_tv": in_dtv,
                        "out_n": ou_n, "out_tv": ou_tv, "out_diff": ou_d, "out_diff_tv": ou_dtv,
                    }
                    rec[role] = vote(vdict)
                    for k, val in vdict.items():
                        rec[f"{role}_{k}"] = val
                out_rows.append(rec)

    out_rows.sort(key=lambda x: (x["regime"] != "ge12", x["iid2"], x["chrom"], x["start_bp"]))
    return out_rows


# ---------------------------------------------------------------------------
# Part 1C: 3-Way Diploid Single-Copy Audit (ancibd_h5_35) & Candidate Panels
# ---------------------------------------------------------------------------

def precompute_3way_tables(eps: float = 0.005):
    """Exact 3-way diploid genotype emission probabilities for H1 (1 shared allele) vs H2 (opposite copies in bridge)."""
    # Per-allele flip matrix E[g_true, g_obs]
    e = eps
    E = np.array([
        [(1 - e) ** 2, 2 * e * (1 - e), e ** 2],
        [e * (1 - e), (1 - e) ** 2 + e ** 2, e * (1 - e)],
        [e ** 2, 2 * e * (1 - e), (1 - e) ** 2],
    ], dtype=np.float64)
    return E


def score_3way_diploid(h5_dir: Path, chrom: int, start_cm: float, end_cm: float, a: str, bridge: str, c: str, eps: float = 0.005) -> dict:
    ha, hb, hc = DIRECT_TO_H5.get(a, a), DIRECT_TO_H5.get(bridge, bridge), DIRECT_TO_H5.get(c, c)
    with h5py.File(h5_dir / f"ch{chrom}.h5", "r") as h:
        samples = [s.decode() if isinstance(s, bytes) else s for s in h["samples"][:]]
        ia, ib, ic = samples.index(ha), samples.index(hb), samples.index(hc)
        cm = h["variants/MAP"][:] * 100.0
        mask_cm = (cm >= start_cm) & (cm <= end_cm)
        idx = np.flatnonzero(mask_cm)
        gp = h["calldata/GP"][idx][:, [ia, ib, ic], :]  # (M, 3, 3)
        af = np.clip(h["variants/AF_ALL"][idx].astype(np.float64), 1e-4, 1.0 - 1e-4)
        ref = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["variants/REF"][idx]])
        alt = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in h["variants/ALT"][idx]])
        cm_sub = cm[idx]

    max_gp = gp.max(axis=2)  # (M, 3)
    gt = gp.argmax(axis=2)   # (M, 3) in {0, 1, 2}
    keep = (max_gp >= 0.99).all(axis=1)
    if keep.sum() == 0:
        return dict(n99=0, c3_all=0, ibs0_ab=0, ibs0_bc=0, ibs0_ac=0, tv_n99=0, c3_tv=0, tv_ibs0_ac=0,
                    llr_1v2_bridge=0.0, tv_llr_1v2_bridge=0.0, longest_zero_conflict_cm=0.0)

    gt = gt[keep]
    p = af[keep]
    q = 1.0 - p
    cm_k = cm_sub[keep]
    is_tv = np.array(["".join(sorted((r, al))) not in ("AG", "CT") for r, al in zip(ref[keep], alt[keep])], dtype=bool)

    ga, gb, gc = gt[:, 0], gt[:, 1], gt[:, 2]
    ibs0_ab = (np.abs(ga - gb) == 2)
    ibs0_bc = (np.abs(gb - gc) == 2)
    ibs0_ac = (np.abs(ga - gc) == 2)
    c3 = ibs0_ab | ibs0_bc | ibs0_ac

    # Exact 3-way likelihoods P(ga, gb, gc | H1_1copy) and P(ga, gb, gc | H2_opposite_copy_bridge)
    E = precompute_3way_tables(eps)
    # Enumerate true diploid genotypes given alleles:
    # Under H1: shared allele s in {0,1} with prob (q, p); independent alleles xa, xb, xc in {0,1}
    # For fixed s, P(g_obs | s) = q * E[s, g_obs] + p * E[s+1, g_obs]
    p_h1 = np.zeros(len(p), dtype=np.float64)
    for s, ps in ((0, q), (1, p)):
        pa = q * E[s, ga] + p * E[s + 1, ga]
        pb = q * E[s, gb] + p * E[s + 1, gb]
        pc = q * E[s, gc] + p * E[s + 1, gc]
        p_h1 += ps * pa * pb * pc

    # Under H2 (opposite copies in bridge b): bridge has alleles (h1, h2) iid from (q, p),
    # a shares h1 (+ independent allele), c shares h2 (+ independent allele)
    p_h2 = np.zeros(len(p), dtype=np.float64)
    for h1, ph1 in ((0, q), (1, p)):
        pa = q * E[h1, ga] + p * E[h1 + 1, ga]
        for h2, ph2 in ((0, q), (1, p)):
            pb = E[h1 + h2, gb]
            pc = q * E[h2, gc] + p * E[h2 + 1, gc]
            p_h2 += ph1 * ph2 * pa * pb * pc

    llr = np.log(np.maximum(p_h1, 1e-300) / np.maximum(p_h2, 1e-300))

    # Longest zero-conflict span in cM
    conf_pos = cm_k[c3]
    if len(conf_pos) == 0:
        longest_zero = float(end_cm - start_cm)
    else:
        pts = np.concatenate([[start_cm], conf_pos, [end_cm]])
        longest_zero = float(np.diff(pts).max())

    return {
        "n99": int(len(p)),
        "c3_all": int(c3.sum()),
        "ibs0_ab": int(ibs0_ab.sum()),
        "ibs0_bc": int(ibs0_bc.sum()),
        "ibs0_ac": int(ibs0_ac.sum()),
        "tv_n99": int(is_tv.sum()),
        "c3_tv": int((c3 & is_tv).sum()),
        "tv_ibs0_ac": int((ibs0_ac & is_tv).sum()),
        "llr_1v2_bridge": round(float(llr.sum()), 2),
        "tv_llr_1v2_bridge": round(float(llr[is_tv].sum()), 2),
        "longest_zero_conflict_cm": round(longest_zero, 2),
    }


def build_candidate_panels_and_audit(
    clean_rows: list[dict],
    aadr_rows: list[dict],
    base_main_jsonl: Path,
    base_exp8_jsonl: Path,
    h5_dir: Path,
    toolkit_dir: Path,
    out_dir: Path,
) -> dict:
    sys.path.insert(0, str(toolkit_dir))
    from genetic_network import review
    from genetic_network.loci import report as loci_report
    from genetic_network.model import Panel, Span, decode, encode

    main_recs = [decode(l) for l in base_main_jsonl.read_text(encoding="utf-8").splitlines() if l.strip()]
    exp8_recs = [decode(l) for l in base_exp8_jsonl.read_text(encoding="utf-8").splitlines() if l.strip()]
    main_panel = Panel(main_recs)
    exp8_panel = Panel(exp8_recs)
    require("SB604.SG" not in main_panel.people and "SB604.SG" not in exp8_panel.people, "SB604.SG already in base panel")

    aadr_by_ref = {r["ref"]: r for r in aadr_rows}
    admitted_main = []
    admitted_exp8_only = []

    for r in clean_rows:
        if r["eligible_pair"] != 1 or r["hard"] != 0:
            continue
        if not (r["check"] == "pass" and r["audit"] == "pass"):
            continue
        regime = r["regime"]
        if regime == "ge12":
            min_cm = Decimal(12)
            tier = "main_12cm"
        elif regime == "8_to_12":
            if r["clean_strict"] != 1:
                continue
            min_cm = Decimal(8)
            tier = "exploratory_8cm_only"
        else:
            continue

        row_tr = {
            "segment": r["ref"],
            "span": [int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), r["start_cm"], r["end_cm"]],
            "check": {k: Decimal(str(r[f"check_{k}"])) for k in review.FIELDS},
            "audit": {k: Decimal(str(r[f"audit_{k}"])) for k in review.FIELDS},
        }
        sp, chk_dec, aud_dec = review.tract(row_tr, "GRCh37", min_cm=min_cm)
        require(chk_dec == "pass" and aud_dec == "pass", f"review.tract rejected passing SB604 segment: {r['ref']} -> {chk_dec}/{aud_dec}")

        a_id, b_id = sorted((r["direct1"], r["direct2"]))
        link_rec = {
            "a": a_id, "b": b_id, "kind": "link",
            "ref": f"17/{r['ref']}",
            "span": sp.values(),
        }
        ar = aadr_by_ref[r["ref"]]
        meta = {
            "tier": tier, "ref": link_rec["ref"],
            "a": a_id, "b": b_id,
            "chrom": r["chrom"], "start_bp": r["start_bp"], "end_bp": r["end_bp"],
            "start_cm": r["start_cm"], "end_cm": r["end_cm"], "length_cm": r["length_cm"],
            "markers": r["markers"], "clean_strict": r["clean_strict"],
            "clean_check": r["check"], "clean_audit": r["audit"],
            "aadr_check": ar["check"], "aadr_audit": ar["audit"],
        }
        if tier == "main_12cm":
            admitted_main.append((link_rec, meta))
        else:
            admitted_exp8_only.append((link_rec, meta))

    def write_panel(base_recs: list[dict], add_links: list[dict], protocol: str, dst: Path) -> Panel:
        hdr = dict(base_recs[0])
        hdr["protocol"] = protocol
        out_recs = [hdr]
        inserted_p = False
        for rec in base_recs[1:]:
            if not inserted_p and rec["kind"] != "person":
                out_recs.append(SB604_PERSON)
                inserted_p = True
            out_recs.append(rec)
        if not inserted_p:
            out_recs.append(SB604_PERSON)
        # Insert links before proposals
        final_recs = []
        inserted_l = False
        for rec in out_recs:
            if not inserted_l and rec["kind"] == "proposal":
                final_recs.extend(add_links)
                inserted_l = True
            final_recs.append(rec)
        if not inserted_l:
            final_recs.extend(add_links)
        panel = Panel(final_recs)
        dst.write_text("\n".join(encode(x) for x in final_recs) + "\n", encoding="utf-8")
        return panel

    main_p = write_panel(main_recs, [x[0] for x in admitted_main], PROTOCOL_MAIN, out_dir / "jewish_norwich3_main_12cm.jsonl")
    exp8_p = write_panel(
        exp8_recs,
        [x[0] for x in admitted_main] + [x[0] for x in admitted_exp8_only],
        PROTOCOL_EXP8_NORWICH3,
        out_dir / "jewish_norwich3_exploratory_8cm.jsonl",
    )
    write_tsv(out_dir / "sb604_added_segments.tsv", [x[1] for x in admitted_main] + [x[1] for x in admitted_exp8_only])

    # Gate 2 parity: reproduce Study 14 chr4 SB676/I14903/ROQ2 3-way diploid audit
    gate2 = score_3way_diploid(h5_dir, 4, 27.0422, 34.8819, "SB676.SG", "I14903.AG", "ROQ2")
    log(f"  Gate 2 parity (chr4 SB676/I14903/ROQ2): n99={gate2['n99']} c3={gate2['c3_all']} llr={gate2['llr_1v2_bridge']} (Study 14: 2602, 0, 1007.81)")
    require(gate2["c3_all"] == 0 and abs(gate2["llr_1v2_bridge"] - 1007.81) < 15.0, f"Gate 2 3-way diploid parity drift: {gate2}")

    # Index all loci via genetic_network.loci.report
    loci_main = loci_report(main_p, junctions=2)["loci"][0]
    loci_exp8 = loci_report(exp8_p, junctions=2)["loci"][0]

    # Build direct link index on exp8_p for finding all overlapping 3-person combinations involving SB604.SG
    links_by_chr: dict[int, list] = defaultdict(list)
    main_refs = {lk.ref for lk in main_p.links}
    for lk in exp8_p.links:
        links_by_chr[lk.span.chrom].append(lk)

    triple_rows = []
    seen_triples = set()
    for ch, lks in sorted(links_by_chr.items()):
        sb_lks = [lk for lk in lks if "SB604.SG" in (lk.a, lk.b)]
        for l1 in sb_lks:
            p1 = l1.b if l1.a == "SB604.SG" else l1.a
            s1, e1 = float(l1.span.start_cm), float(l1.span.end_cm)
            # Case A: SB604.SG is bridge between p1 and p2
            for l2 in sb_lks:
                p2 = l2.b if l2.a == "SB604.SG" else l2.a
                if p2 <= p1:
                    continue
                ov_s = max(s1, float(l2.span.start_cm))
                ov_e = min(e1, float(l2.span.end_cm))
                if ov_e - ov_s < 4.0:
                    continue
                tkey = (ch, "SB604.SG", p1, p2, round(ov_s, 2), round(ov_e, 2))
                if tkey in seen_triples:
                    continue
                seen_triples.add(tkey)
                # Check if direct link p1-p2 also exists on this overlap
                direct_ac = any(
                    {lk.a, lk.b} == {p1, p2} and min(ov_e, float(lk.span.end_cm)) - max(ov_s, float(lk.span.start_cm)) >= 4.0
                    for lk in lks
                )
                in_main = int(l1.ref in main_refs and l2.ref in main_refs)
                dip = score_3way_diploid(h5_dir, ch, ov_s, ov_e, p1, "SB604.SG", p2)
                triple_rows.append({
                    "tier": "main_12cm" if in_main else "exploratory_8cm",
                    "topology": "triangle" if direct_ac else "sb604_bridge",
                    "chrom": ch, "start_cm": round(ov_s, 4), "end_cm": round(ov_e, 4),
                    "length_cm": round(ov_e - ov_s, 2),
                    "person_a": p1, "bridge_b": "SB604.SG", "person_c": p2,
                    "ref_ab": l1.ref, "ref_bc": l2.ref,
                    **dip,
                })
            # Case B: p1 is bridge between SB604.SG and p2 (non-SB604 link touching p1)
            for l2 in lks:
                if "SB604.SG" in (l2.a, l2.b) or p1 not in (l2.a, l2.b):
                    continue
                p2 = l2.b if l2.a == p1 else l2.a
                ov_s = max(s1, float(l2.span.start_cm))
                ov_e = min(e1, float(l2.span.end_cm))
                if ov_e - ov_s < 4.0:
                    continue
                # Avoid duplicating triangles already recorded under Case A
                has_sb_p2 = any(
                    {lk.a, lk.b} == {"SB604.SG", p2} and min(ov_e, float(lk.span.end_cm)) - max(ov_s, float(lk.span.start_cm)) >= 4.0
                    for lk in sb_lks
                )
                if has_sb_p2:
                    continue
                tkey = (ch, p1, "SB604.SG", p2, round(ov_s, 2), round(ov_e, 2))
                if tkey in seen_triples:
                    continue
                seen_triples.add(tkey)
                in_main = int(l1.ref in main_refs and l2.ref in main_refs)
                dip = score_3way_diploid(h5_dir, ch, ov_s, ov_e, "SB604.SG", p1, p2)
                triple_rows.append({
                    "tier": "main_12cm" if in_main else "exploratory_8cm",
                    "topology": "external_bridge",
                    "chrom": ch, "start_cm": round(ov_s, 4), "end_cm": round(ov_e, 4),
                    "length_cm": round(ov_e - ov_s, 2),
                    "person_a": "SB604.SG", "bridge_b": p1, "person_c": p2,
                    "ref_ab": l1.ref, "ref_bc": l2.ref,
                    **dip,
                })

    triple_rows.sort(key=lambda x: (x["tier"] != "main_12cm", x["c3_all"], -x["llr_1v2_bridge"], x["chrom"], x["start_cm"]))
    write_tsv(out_dir / "sb604_3way_diploid_loci.tsv", triple_rows)
    log(
        f"  Built 3-Norwich candidate panels: main={len(main_p.links)} links (+{len(admitted_main)} SB604), "
        f"exp8={len(exp8_p.links)} links (+{len(admitted_main) + len(admitted_exp8_only)} SB604) | "
        f"loci(main)={len(loci_main)}, loci(exp8)={len(loci_exp8)} | 3-way SB604 diploid checks={len(triple_rows)}"
    )
    return {
        "admitted_main": len(admitted_main),
        "admitted_exp8_only": len(admitted_exp8_only),
        "main_total_links": len(main_p.links),
        "exp8_total_links": len(exp8_p.links),
        "n_3way_checks": len(triple_rows),
        "n_3way_zero_conflict": sum(1 for r in triple_rows if r["c3_all"] == 0),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--y-bam", type=Path, required=True)
    ap.add_argument("--yfull-tree", type=Path, required=True)
    ap.add_argument("--yfull-pos", type=Path, required=True)
    ap.add_argument("--matrix-npz", type=Path, required=True)
    ap.add_argument("--s11-orig-work", type=Path, required=True)
    ap.add_argument("--norwich-clean-npz", type=Path, required=True)
    ap.add_argument("--erfurt-norwich-aadr-npz", type=Path, required=True)
    ap.add_argument("--s14-segs", type=Path, required=True)
    ap.add_argument("--s14-checks-clean", type=Path, required=True)
    ap.add_argument("--sb604-segs", type=Path, required=True)
    ap.add_argument("--base-main-jsonl", type=Path, required=True)
    ap.add_argument("--base-exp8-jsonl", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--toolkit-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)

    # Part 1A: Deep YFull
    y_info = run_yfull_deep_call(args.y_bam, args.yfull_tree, args.yfull_pos, out)

    # Part 1B: Exact reserved-marker grid + Gate 1 Study 14 parity
    log("Part 1B: Building exact rng(1348) reserved-marker grid and checking Study 14 parity...")
    grid_tuple, g_clean, g_aadr, conc_tv = build_reserved_grid(
        args.matrix_npz, args.s11_orig_work, args.norwich_clean_npz, args.erfurt_norwich_aadr_npz
    )

    # Gate 1: Verify exact reproduction of Study 14 norwich_reserved_checks_clean.tsv
    s14_segs_raw = read_tsv(args.s14_segs)
    s14_expected = {r["ref"]: r for r in read_tsv(args.s14_checks_clean)}
    # Assign Study 14 refs by matching (iid1, iid2, ch, StartBP, EndBP)
    exp_key_to_ref = {}
    for ref, er in s14_expected.items():
        k = (tuple(sorted((er["iid1"], er["iid2"]))), int(er["chrom"]), int(er["start_bp"]), int(er["end_bp"]))
        exp_key_to_ref[k] = ref
    s14_ge8 = []
    for r in s14_segs_raw:
        if float(r["length_cm"]) < 8.0:
            continue
        k = (tuple(sorted((r["iid1"], r["iid2"]))), int(r["ch"]), int(r["StartBP"]), int(r["EndBP"]))
        if k in exp_key_to_ref:
            rc = dict(r)
            rc["ref"] = exp_key_to_ref[k]
            s14_ge8.append(rc)
    require(len(s14_ge8) == len(s14_expected), f"Study 14 segment match count mismatch: {len(s14_ge8)} vs {len(s14_expected)}")
    s14_repro = score_segments(grid_tuple, g_clean, s14_ge8, "clean2m")
    for rr in s14_repro:
        er = s14_expected[rr["ref"]]
        require(rr["check"] == er["check"] and rr["audit"] == er["audit"], f"Gate 1 vote mismatch on {rr['ref']}: {rr} vs {er}")
        for role in ("check", "audit"):
            for f in FIELDS:
                require(float(rr[f"{role}_{f}"]) == float(er[f"{role}_{f}"]), f"Gate 1 count mismatch on {rr['ref']} {role}_{f}")
    log(f"  Gate 1 PASSED: 100% bit-exact reproduction of all {len(s14_repro)} Study 14 SB605/SB676 reserved checks!")

    # Score all SB604.SG ancIBD >= 8 cM segments
    sb_raw = read_tsv(args.sb604_segs)
    sb_ge8 = []
    for idx, r in enumerate(sorted((x for x in sb_raw if float(x["length_cm"]) >= 8.0),
                                   key=lambda x: (int(x["ch"]), int(x["StartBP"]), x["iid2"])), start=1):
        rc = dict(r)
        rc["ref"] = f"sb604/{idx}"
        sb_ge8.append(rc)
    log(f"  Scoring {len(sb_ge8)} SB604.SG ancIBD >= 8 cM segments on clean2m and aadr_raw...")
    clean_rows = score_segments(grid_tuple, g_clean, sb_ge8, "clean2m")
    aadr_rows = score_segments(grid_tuple, g_aadr, sb_ge8, "aadr_raw")
    write_tsv(out / "sb604_reserved_checks_clean.tsv", clean_rows)
    write_tsv(out / "sb604_reserved_checks_aadr.tsv", aadr_rows)

    # Summary counts table
    sum_rows = []
    for src, rows in (("clean2m", clean_rows), ("aadr_raw", aadr_rows)):
        for reg in ("ge12", "8_to_12"):
            sub = [r for r in rows if r["regime"] == reg]
            elig = [r for r in sub if r["eligible_pair"] == 1]
            h0 = [r for r in elig if r["hard"] == 0]
            ph0 = [r for r in h0 if r["check"] == "pass" and r["audit"] == "pass"]
            cs = [r for r in elig if r["clean_strict"] == 1]
            pcs = [r for r in cs if r["check"] == "pass" and r["audit"] == "pass"]
            sum_rows.append({
                "source_calls": src, "regime": reg,
                "total_ancibd": len(sub), "eligible_segs": len(elig),
                "eligible_hard0": len(h0), "pass_both_hard0": len(ph0),
                "pass_pairs_hard0": len({tuple(sorted((r["iid1"], r["iid2"]))) for r in ph0}),
                "eligible_clean_strict": len(cs), "pass_both_clean_strict": len(pcs),
                "pass_pairs_clean_strict": len({tuple(sorted((r["iid1"], r["iid2"]))) for r in pcs}),
            })
    write_tsv(out / "sb604_validation_summary.tsv", sum_rows)
    for sr in sum_rows:
        log(" ", sr)

    # Part 1C: Candidate 3-Norwich-root panels + 3-way diploid audit
    p_info = build_candidate_panels_and_audit(
        clean_rows, aadr_rows, args.base_main_jsonl, args.base_exp8_jsonl,
        args.h5_dir, args.toolkit_dir, out
    )

    summary_json = {
        "yfull_terminal": y_info["terminal_branch"],
        "yfull_path": y_info["path"],
        "yfull_snps_tested": y_info["n_snps_tested"],
        "sb604_check_audit_tv_conc_vs_aadr": round(conc_tv, 6),
        "gate1_s14_reproduced_segments": len(s14_repro),
        **p_info,
    }
    (out / "sb604_stage1_summary.json").write_text(json.dumps(summary_json, indent=2) + "\n", encoding="utf-8")
    log("Stage 1 COMPLETE!", summary_json)


if __name__ == "__main__":
    main()
