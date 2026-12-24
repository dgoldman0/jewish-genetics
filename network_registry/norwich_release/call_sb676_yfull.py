#!/usr/bin/env python3
"""
Direct full-tree YFull pileup on SB676.SG chrY BAM (ENA:PRJEB55223 / ERR10077615).

Applies the exact Study 17 template-deduplicated read filtering protocol
(MQ >= 30, BQ >= 30, 3 bp terminal trim, RG+QNAME deduplication) across all
unique GRCh37 YFull positions without restricting to a prior haplogroup trunk.
Writes sb676_yfull_path.tsv, sb676_yfull_derived_snps.tsv, and
sb676_yfull_summary.json.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

import pysam


def write_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_yfull_full_tree(bam_path: Path, tree_json: Path, pos_txt: Path, out_dir: Path, sample_id: str) -> dict:
    tree = json.loads(tree_json.read_text(encoding="utf-8"))
    parent: dict[str, str | None] = {}
    for par, chs in tree.items():
        if par not in parent:
            parent[par] = None
        for ch in chs:
            parent[ch] = par
    all_nodes = set(parent.keys())

    by_bp_raw: dict[int, set[tuple[str, str, str, str]]] = defaultdict(set)
    snp_names: dict[tuple[int, str], list[str]] = defaultdict(list)
    with pos_txt.open(encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            _, sname, branch, bp_s, change, anc, der = p[:7]
            if branch not in all_nodes:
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
            (branch, anc, der, _change), = s
            points[bp] = (branch, anc, der, "/".join(sorted(set(snp_names[(bp, branch)]))))

    offsets = sorted(bp - 1 for bp in points)
    calls: dict[int, dict[tuple[str, str], set[str]]] = defaultdict(lambda: defaultdict(set))
    n_reads_pass = 0
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        y_contig = "Y" if "Y" in bam.references else "chrY"
        for rec in bam.fetch(y_contig, offsets[0], offsets[-1] + 1):
            if rec.flag & 0xF04 or rec.mapping_quality < 30 or rec.mapping_quality == 255:
                continue
            n_reads_pass += 1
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
        if d_c + a_c + o_c == 0:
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
        if state in ("derived", "mixed"):
            snp_rows.append({
                "branch": branch, "snp": sname, "bp37": bp, "anc": anc, "der": der,
                "is_tv": is_tv, "der_templates": d_c, "anc_templates": a_c, "other_templates": o_c,
                "state": state,
            })

    def path_from_root(node: str) -> list[str]:
        out = []
        c: str | None = node
        seen = set()
        while c is not None and c not in seen:
            seen.add(c)
            out.append(c)
            c = parent.get(c)
        return list(reversed(out))

    cand_nodes = []
    for node in all_nodes:
        st_n = branch_stats[node]
        if st_n["n_der_snps"] > 0:
            path = path_from_root(node)
            p_der = sum(branch_stats[x]["n_der_snps"] for x in path)
            p_anc = sum(branch_stats[x]["n_anc_snps"] for x in path)
            p_der_reads = sum(branch_stats[x]["der_reads"] for x in path)
            p_anc_reads = sum(branch_stats[x]["anc_reads"] for x in path)
            p_der_tv = sum(branch_stats[x]["n_der_tv"] for x in path)
            anc_nodes = sum(1 for x in path if branch_stats[x]["n_anc_snps"] > 0 and branch_stats[x]["n_der_snps"] == 0)
            der_nodes = sum(1 for x in path if branch_stats[x]["n_der_snps"] > 0)
            cand_nodes.append((
                anc_nodes == 0 and st_n["n_anc_snps"] == 0,
                p_der - 4 * p_anc,
                der_nodes,
                len(path),
                p_der_reads,
                node,
                path,
                p_der, p_anc, p_der_tv, p_der_reads, p_anc_reads,
            ))

    cand_nodes.sort(reverse=True)
    print(f"Loaded {len(points):,} unique GRCh37 YFull SNPs across {len(all_nodes):,} nodes")
    print(f"MQ>=30 reads scanned: {n_reads_pass:,}; covered YFull positions: {len(calls):,}")
    print(f"\nTop 15 full-tree candidate YFull nodes for {sample_id}:")
    for item in cand_nodes[:15]:
        clean_p, _score, dn, depth, _pdr, node, _path, pd_, pa_, pdtv, dr, ar = item
        st_n = branch_stats[node]
        snps_s = ",".join(st_n["der_list"][:5])
        nd = st_n["n_der_snps"]
        na = st_n["n_anc_snps"]
        print(
            f"  {node:18s} clean={str(clean_p):5s} depth={depth:2d} der_nodes={dn:2d} "
            f"path_der={pd_:4d}(tv={pdtv:3d},r={dr:4d}) path_anc={pa_:2d}(r={ar:3d}) "
            f"node_der={nd:2d} node_anc={na:2d} snps={snps_s}"
        )

    best = cand_nodes[0]
    best_node = best[5]
    best_path = best[6]
    print("\nBEST PATH:", " -> ".join(best_path))
    for idx, node in enumerate(best_path):
        st_n = branch_stats[node]
        print(
            f"  [{idx:2d}] {node:18s} cov={st_n['n_snps_cov']:3d}/{st_n['n_snps_total']:3d} "
            f"der={st_n['n_der_snps']:3d}(tv={st_n['n_der_tv']:2d},r={st_n['der_reads']:4d}) "
            f"anc={st_n['n_anc_snps']:2d}(r={st_n['anc_reads']:2d}) {st_n['der_list'][:5]}"
        )

    print("\nChildren of best_node:")
    for ch in tree.get(best_node, []):
        st_c = branch_stats[ch]
        print(
            f"  child {ch:18s} cov={st_c['n_snps_cov']:3d}/{st_c['n_snps_total']:3d} "
            f"der={st_c['n_der_snps']:2d} anc={st_c['n_anc_snps']:2d}(r={st_c['anc_reads']:3d}) "
            f"anc={st_c['anc_list'][:5]} der={st_c['der_list'][:5]}"
        )

    base_check = best_path[-4] if len(best_path) >= 4 else best_path[0]
    print(f"\nAll nodes under {base_check} with >=1 derived SNP:")
    stack = [base_check]
    sub = []
    while stack:
        u = stack.pop()
        if branch_stats[u]["n_der_snps"] > 0:
            sub.append(u)
        stack.extend(tree.get(u, []))
    for u in sorted(sub):
        su = branch_stats[u]
        print(
            f"  {u:18s} der={su['n_der_snps']:2d}(tv={su['n_der_tv']:2d},r={su['der_reads']:3d}) "
            f"anc={su['n_anc_snps']:2d}(r={su['anc_reads']:3d}) der={su['der_list'][:5]} anc={su['anc_list'][:3]}"
        )

    # Record trunk-to-tip path from the major haplogroup root (depth index where branch is 1-letter haplogroup or root)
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

    prefix = sample_id.split(".")[0].lower()
    write_tsv(out_dir / f"{prefix}_yfull_path.tsv", path_rows)
    write_tsv(out_dir / f"{prefix}_yfull_derived_snps.tsv", snp_rows)
    summary = {
        "sample_id": sample_id,
        "bam_name": bam_path.name,
        "bam_sha256": sha256_file(bam_path),
        "mq30_reads_scanned": n_reads_pass,
        "yfull_snps_tested": len(points),
        "yfull_snps_covered": len(calls),
        "terminal_branch": best_node,
        "path": best_path,
        "path_der_snps": best[7],
        "path_anc_snps": best[8],
        "path_der_tv": best[9],
        "path_der_reads": best[10],
        "path_anc_reads": best[11],
    }
    (out_dir / f"{prefix}_yfull_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--y-bam", type=Path, required=True)
    ap.add_argument("--yfull-tree", type=Path, required=True)
    ap.add_argument("--yfull-pos", type=Path, required=True)
    ap.add_argument("--sample-id", default="SB676.SG")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    run_yfull_full_tree(args.y_bam, args.yfull_tree, args.yfull_pos, args.out, args.sample_id)


if __name__ == "__main__":
    main()
