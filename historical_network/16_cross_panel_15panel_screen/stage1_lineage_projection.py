#!/usr/bin/env python3
"""Stage 1: Official fifteen-panel Y and mtDNA lineage projection from the 30 medieval Jewish roots.

Uses genetic_network.lineages.report directly against the live fifteen-panel portable release
(/media/projectspace/genetic-networks/current/) with all 15 source panels, the fifteen-source
mapping (context/merged/lineages.jsonl), pedigree evidence (context/merged/pedigrees.jsonl), and
the reviewed reference tree projection (context/merged/projection.jsonl).

Outputs:
  - outputs/stage1_root_lineage_inventory.tsv
  - outputs/stage1_cross_panel_lineage_matches.tsv
  - outputs/stage1_lineage_summary_by_panel.tsv
  - outputs/stage1_tier_c_priority_pairs.tsv
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
DEFAULT_NET = Path("/media/projectspace/genetic-networks/current")
DEFAULT_TOOLKIT = Path("/media/projectspace/genetic-network-discovery")

PANELS_15 = (
    "jewish",
    "pacific",
    "mediterranean",
    "lake_sevan",
    "middle_east",
    "dulan",
    "xinjiang",
    "xiongnu_mongolia",
    "iron_age_kazakhstan",
    "roman_iberia",
    "roman_italy",
    "roman_balkans",
    "roman_anatolia",
    "punic_greek_med",
    "carpathian_migration",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compute_tree_depths(parents: dict[str, str | None]) -> dict[str, int]:
    depths: dict[str, int] = {}

    def depth(node: str) -> int:
        if node in depths:
            return depths[node]
        p = parents.get(node)
        if p is None or p == node:
            depths[node] = 0
        else:
            depths[node] = 1 + depth(p)
        return depths[node]

    for n in parents:
        depth(n)
    return depths


def load_projection_trees(proj_path: Path) -> tuple[dict[str, dict[str, int]], dict[str, dict[str, str]]]:
    """Return per-system node depths and observation-key -> projected node maps."""
    depths: dict[str, dict[str, int]] = {}
    obs_map: dict[str, dict[str, str]] = {}
    with proj_path.open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "tree":
                depths[rec["system"]] = compute_tree_depths(rec["parents"])
            elif rec.get("kind") == "project":
                obs_map[rec["system"]] = dict(rec["observations"])
    return depths, obs_map


def safe_float(val: str | None) -> float | None:
    if val is None or val in ("", "NA", ".."):
        return None
    try:
        return float(val)
    except ValueError:
        return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--catalog", type=Path, default=DEFAULT_NET)
    ap.add_argument("--toolkit", type=Path, default=DEFAULT_TOOLKIT)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    sys.path.insert(0, str(args.toolkit.resolve()))
    from genetic_network.lineages import read as read_jsonl, report
    from genetic_network.model import Panel

    net = args.catalog.resolve()
    merged_panel = Panel.read(net / "merged.jsonl")
    merged_calls = read_jsonl(net / "context/merged/lineages.jsonl")
    pedigrees = read_jsonl(net / "context/merged/pedigrees.jsonl")
    projection = read_jsonl(net / "context/merged/projection.jsonl")

    sources = {}
    for name in PANELS_15:
        sources[name] = (
            Panel.read(net / f"{name}.jsonl"),
            read_jsonl(net / f"context/{name}/lineages.jsonl"),
        )

    # Read raw person metadata from merged.jsonl for clean annotations
    person_meta: dict[str, dict] = {}
    with (net / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person":
                person_meta[r["id"]] = r

    jewish_roots = sorted(
        pid for pid, r in person_meta.items() if "jewish" in r.get("root_in", [])
    )
    assert len(jewish_roots) == 30, f"Expected 30 medieval Jewish roots, got {len(jewish_roots)}"

    tree_depths, proj_obs_map = load_projection_trees(net / "context/merged/projection.jsonl")

    # Determine non-root target panel ownership (each of the 3,693 non-roots belongs to exactly 1 non-jewish panel, or jewish_only)
    target_panel: dict[str, str] = {}
    for pid, r in person_meta.items():
        if pid in jewish_roots:
            continue
        non_jew = [n for n in r["networks"] if n != "jewish"]
        assert len(non_jew) <= 1, f"Unexpected multi-panel non-jewish overlap for {pid}: {non_jew}"
        target_panel[pid] = non_jew[0] if non_jew else "jewish_only_comparators"

    # Compute global non-root projected node frequency per system so we know branch rarity
    # Run one probe to collect all reconciled observations via report()
    probe = report(
        merged_panel, merged_calls, start=jewish_roots[0],
        records=pedigrees, sources=sources, projection=projection,
    )
    all_obs_rows, _ = probe["observations"]
    # Wait: observations.tsv only includes observations appearing in the query; scan all 15 source lineages for full carrier counts
    # Instead, let's use genetic_network.lineages.evidence.Evidence directly to inspect all reconciled observations cleanly!
    from genetic_network.lineages.evidence import Evidence
    ev = Evidence(merged_panel, merged_calls, sources)

    nonroot_node_carriers: dict[tuple[str, str], set[str]] = defaultdict(set)
    root_obs_summary: dict[str, dict[str, list[dict]]] = defaultdict(lambda: {"Y": [], "mt": []})
    for key, obs in ev.observations.items():
        sys_name = obs["system"]
        pid = obs["person"]
        proj_node = proj_obs_map.get(sys_name, {}).get(key, "")
        rec = {
            "key": key,
            "branch": obs.get("branch") or "",
            "support": obs.get("support") or "",
            "flags": ",".join(obs.get("flags") or ()) if obs.get("flags") else "",
            "proj_node": proj_node,
            "proj_depth": tree_depths.get(sys_name, {}).get(proj_node, -1) if proj_node else -1,
        }
        if pid in jewish_roots:
            root_obs_summary[pid][sys_name].append(rec)
        elif pid in target_panel and not obs.get("flags") and obs.get("branch"):
            if proj_node:
                nonroot_node_carriers[(sys_name, proj_node)].add(pid)
            nonroot_node_carriers[(sys_name, f"RAW:{obs['branch']}")].add(pid)

    # Run official report() for all 30 roots (both projected and labels_only)
    match_rows: list[dict] = []
    root_inv_rows: list[dict] = []
    seen_best: dict[tuple[str, str, str], dict] = {}

    for rid in jewish_roots:
        res_proj = report(
            merged_panel, merged_calls, start=rid,
            records=pedigrees, sources=sources, projection=projection,
        )
        res_lit = report(
            merged_panel, merged_calls, start=rid,
            records=pedigrees, sources=sources, projection=projection, labels_only=True,
        )
        obs_by_key = {r["key"]: r for r in res_proj["observations"][0]}
        people_by_id = {r["person"]: r for r in res_proj["people"][0]}
        lit_compat = {
            (r["b"], r["system"])
            for r in res_lit["comparisons"][0]
            if r["finding"] in ("compatible", "label_only") and r["state"] == "same_label"
        }

        rm = person_meta[rid]
        r_ce = safe_float(rm.get("mean_ce"))
        r_site = rm.get("site", "")
        r_sex = people_by_id.get(rid, {}).get("sex", "?")

        y_matches_other = set()
        mt_matches_other = set()
        y_exact_other = set()
        mt_exact_other = set()

        for c in res_proj["comparisons"][0]:
            if c["finding"] not in ("compatible", "label_only"):
                continue
            bid = c["b"]
            if bid == rid or bid in jewish_roots:
                continue
            if bid not in target_panel:
                continue
            sys_name = c["system"]
            state = c["state"]  # same_branch, descendant, ancestor, same_label
            shared = c.get("shared") or ""
            # Determine exact depth of shared node in projection tree
            s_depth = tree_depths.get(sys_name, {}).get(shared, -1) if shared else -1
            l_obs = obs_by_key.get(c["left"], {})
            r_obs = obs_by_key.get(c["right"], {})
            l_branch = c.get("branch_a") or l_obs.get("branch") or ""
            r_branch = c.get("branch_b") or r_obs.get("branch") or ""
            l_proj = proj_obs_map.get(sys_name, {}).get(c["left"], "")
            r_proj = proj_obs_map.get(sys_name, {}).get(c["right"], "")
            l_depth = tree_depths.get(sys_name, {}).get(l_proj, -1) if l_proj else -1
            r_depth = tree_depths.get(sys_name, {}).get(r_proj, -1) if r_proj else -1

            # Carrier count of the shared node across non-root targets (exact carriers of that node, or if shared is root/anc, count of compatible targets)
            bm = person_meta[bid]
            b_ce = safe_float(bm.get("mean_ce"))
            panel_b = target_panel[bid]
            is_backward = int(r_ce is not None and b_ce is not None and b_ce <= r_ce)
            same_literal = int((bid, sys_name) in lit_compat or state == "same_label")

            # Rank state specificity: same_branch/same_label (3) > descendant (2) > ancestor (1)
            rank_map = {"same_branch": 3, "same_label": 3, "descendant": 2, "ancestor": 1}
            st_rank = rank_map.get(state, 0)

            rec = {
                "root_id": rid,
                "root_site": r_site,
                "root_mean_ce": rm.get("mean_ce", ""),
                "target_id": bid,
                "target_panel": panel_b,
                "target_in_jewish_comp": int("jewish" in bm["networks"]),
                "target_site": bm.get("site", ""),
                "target_date": bm.get("date", ""),
                "target_mean_ce": bm.get("mean_ce", ""),
                "backward": is_backward,
                "system": sys_name,
                "finding": c["finding"],
                "state": state,
                "same_literal": same_literal,
                "root_branch": l_branch,
                "target_branch": r_branch,
                "root_proj": l_proj,
                "target_proj": r_proj,
                "shared_node": shared,
                "shared_depth": s_depth,
                "root_depth": l_depth,
                "target_depth": r_depth,
                "_rank": (st_rank, s_depth, same_literal),
            }
            key3 = (rid, bid, sys_name)
            prev = seen_best.get(key3)
            if prev is None or rec["_rank"] > prev["_rank"]:
                seen_best[key3] = rec

            if sys_name == "Y":
                y_matches_other.add(bid)
                if state in ("same_branch", "same_label"):
                    y_exact_other.add(bid)
            else:
                mt_matches_other.add(bid)
                if state in ("same_branch", "same_label"):
                    mt_exact_other.add(bid)

        y_obs = root_obs_summary[rid]["Y"]
        mt_obs = root_obs_summary[rid]["mt"]
        root_inv_rows.append({
            "root_id": rid,
            "site": r_site,
            "mean_ce": rm.get("mean_ce", ""),
            "sex": r_sex,
            "y_branches": ";".join(sorted({o["branch"] for o in y_obs if o["branch"]})) or "-",
            "y_proj": ";".join(sorted({o["proj_node"] for o in y_obs if o["proj_node"]})) or "-",
            "y_flags": ";".join(sorted({o["flags"] for o in y_obs if o["flags"]})) or "-",
            "mt_branches": ";".join(sorted({o["branch"] for o in mt_obs if o["branch"]})) or "-",
            "mt_proj": ";".join(sorted({o["proj_node"] for o in mt_obs if o["proj_node"]})) or "-",
            "mt_flags": ";".join(sorted({o["flags"] for o in mt_obs if o["flags"]})) or "-",
            "y_nonroot_compat": len(y_matches_other),
            "y_nonroot_exact": len(y_exact_other),
            "mt_nonroot_compat": len(mt_matches_other),
            "mt_nonroot_exact": len(mt_exact_other),
        })

    # Compute how many distinct non-root targets match each (system, shared_node) across the full query
    shared_node_targets: dict[tuple[str, str], set[str]] = defaultdict(set)
    for rec in seen_best.values():
        if rec["shared_node"]:
            shared_node_targets[(rec["system"], rec["shared_node"])].add(rec["target_id"])

    # Assign Tier C priority rule (pre-registered):
    # Specific uniparental match = (state in {same_branch, same_label, descendant}) AND
    # (shared_node appears in <= 25 non-root targets OR exact same_branch/same_label at depth >= 4 for mt / >= 6 for Y)
    tier_c_rows: list[dict] = []
    tier_c_pair_reasons: dict[tuple[str, str], list[str]] = defaultdict(list)

    for rec in sorted(
        seen_best.values(),
        key=lambda r: (
            r["system"],
            r["state"] not in ("same_branch", "same_label"),
            len(shared_node_targets[(r["system"], r["shared_node"])]) if r["shared_node"] else 9999,
            -r["shared_depth"],
            r["target_panel"],
            r["root_id"],
            r["target_id"],
        ),
    ):
        n_shared_carriers = len(shared_node_targets[(rec["system"], rec["shared_node"])]) if rec["shared_node"] else 0
        # Specific match flag:
        # 1) Exact same_branch/same_label with non-basal specificity (shared_depth >= 3 or literal label match with <= 30 carriers)
        # 2) Or descendant/same_branch/same_label whose shared_node has <= 15 non-root carriers globally
        is_exact = rec["state"] in ("same_branch", "same_label")
        is_rare_shared = bool(rec["shared_node"]) and n_shared_carriers <= 15
        min_depth = 14 if rec["system"] == "Y" else 10
        exact_min_depth = 6 if rec["system"] == "Y" else 4
        is_deep_exact = is_exact and (rec["shared_depth"] >= exact_min_depth or (rec["same_literal"] == 1 and n_shared_carriers <= 30))
        is_deep_desc = (rec["state"] == "descendant") and is_rare_shared and (rec["shared_depth"] >= min_depth)
        is_deep_anc = (rec["state"] == "ancestor") and bool(rec["shared_node"]) and n_shared_carriers <= 10 and (rec["shared_depth"] >= min_depth)
        is_tier_c = int(is_deep_exact or is_deep_desc or is_deep_anc)

        out_rec = {k: v for k, v in rec.items() if k != "_rank"}
        out_rec["shared_nonroot_carriers"] = n_shared_carriers
        out_rec["tier_c_priority"] = is_tier_c
        match_rows.append(out_rec)

        if is_tier_c:
            tier_c_pair_reasons[(rec["root_id"], rec["target_id"])].append(
                f"{rec['system']}:{rec['state']}:{rec['shared_node']}(d={rec['shared_depth']},n={n_shared_carriers})"
            )

    # Build deduplicated Tier C pair table
    for (rid, bid), reasons in sorted(tier_c_pair_reasons.items()):
        rm, bm = person_meta[rid], person_meta[bid]
        tier_c_rows.append({
            "root_id": rid,
            "target_id": bid,
            "target_panel": target_panel[bid],
            "root_site": rm.get("site", ""),
            "target_site": bm.get("site", ""),
            "root_mean_ce": rm.get("mean_ce", ""),
            "target_mean_ce": bm.get("mean_ce", ""),
            "n_systems": len(reasons),
            "lineage_reasons": "; ".join(sorted(reasons)),
        })

    # Summary by panel
    panel_stats: dict[tuple[str, str], dict] = {}
    all_panels_targets = sorted(set(target_panel.values()))
    for pnl in all_panels_targets:
        for sys_name in ("Y", "mt"):
            panel_stats[(pnl, sys_name)] = {
                "target_panel": pnl,
                "system": sys_name,
                "total_pairs": 0,
                "exact_same_branch_or_label": 0,
                "descendant": 0,
                "ancestor": 0,
                "tier_c_pairs": 0,
                "distinct_roots": set(),
                "distinct_targets": set(),
                "distinct_tier_c_targets": set(),
            }
    for r in match_rows:
        st = panel_stats[(r["target_panel"], r["system"])]
        st["total_pairs"] += 1
        if r["state"] in ("same_branch", "same_label"):
            st["exact_same_branch_or_label"] += 1
        elif r["state"] == "descendant":
            st["descendant"] += 1
        elif r["state"] == "ancestor":
            st["ancestor"] += 1
        st["distinct_roots"].add(r["root_id"])
        st["distinct_targets"].add(r["target_id"])
        if r["tier_c_priority"]:
            st["tier_c_pairs"] += 1
            st["distinct_tier_c_targets"].add(r["target_id"])

    summary_rows = []
    for (pnl, sys_name), st in sorted(panel_stats.items()):
        summary_rows.append({
            "target_panel": pnl,
            "system": sys_name,
            "total_pairs": st["total_pairs"],
            "exact_same_branch_or_label": st["exact_same_branch_or_label"],
            "descendant": st["descendant"],
            "ancestor": st["ancestor"],
            "tier_c_pairs": st["tier_c_pairs"],
            "distinct_roots": len(st["distinct_roots"]),
            "distinct_targets": len(st["distinct_targets"]),
            "distinct_tier_c_targets": len(st["distinct_tier_c_targets"]),
        })

    out_dir = args.out.resolve()
    write_tsv(out_dir / "stage1_root_lineage_inventory.tsv", root_inv_rows, list(root_inv_rows[0].keys()))
    write_tsv(
        out_dir / "stage1_cross_panel_lineage_matches.tsv",
        match_rows,
        [
            "root_id", "root_site", "root_mean_ce", "target_id", "target_panel",
            "target_in_jewish_comp", "target_site", "target_date", "target_mean_ce",
            "backward", "system", "finding", "state", "same_literal",
            "root_branch", "target_branch", "root_proj", "target_proj",
            "shared_node", "shared_depth", "root_depth", "target_depth",
            "shared_nonroot_carriers", "tier_c_priority",
        ],
    )
    write_tsv(out_dir / "stage1_lineage_summary_by_panel.tsv", summary_rows, list(summary_rows[0].keys()))
    write_tsv(
        out_dir / "stage1_tier_c_priority_pairs.tsv",
        tier_c_rows,
        ["root_id", "target_id", "target_panel", "root_site", "target_site", "root_mean_ce", "target_mean_ce", "n_systems", "lineage_reasons"],
    )

    print(f"Stage 1 complete: {len(root_inv_rows)} roots, {len(match_rows)} cross-panel lineage pair-system rows, {len(tier_c_rows)} unique Tier-C priority pairs.")
    # Print concise top findings
    both_sys = [r for r in tier_c_rows if r["n_systems"] >= 2]
    print(f"Dual-system (both Y and mt Tier-C) cross-panel pairs: {len(both_sys)}")
    for r in both_sys[:15]:
        print("  DUAL:", r)
    exact_rare = [r for r in match_rows if r["state"] in ("same_branch", "same_label") and r["shared_nonroot_carriers"] <= 10]
    print(f"Rare exact matches (<=10 non-root carriers): {len(exact_rare)}")
    for r in exact_rare[:30]:
        print(f"  {r['system']:2s} {r['root_id']:14s} x {r['target_id']:16s} [{r['target_panel']:20s}] {r['shared_node']:18s} (d={r['shared_depth']}, n={r['shared_nonroot_carriers']}) {r['target_mean_ce']} CE | {r['target_site']}")


if __name__ == "__main__":
    main()
