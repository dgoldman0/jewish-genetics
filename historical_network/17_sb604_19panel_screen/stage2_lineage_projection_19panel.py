#!/usr/bin/env python3
"""Stage 2: Official nineteen-panel Y and mtDNA lineage projection from all 31 medieval Jewish roots.

Runs genetic_network.lineages.report directly on the live nineteen-panel portable release
(/media/projectspace/genetic-networks/current/, including context/supplemental/prjeb53564_mt.tsv)
for all 30 released medieval Jewish roots AND adds recovered Norwich root SB604.SG
(mtDNA J1c5c1 from HaploGrep 3 phylotree-rcrs@17.3; Y = J-ZS4306 under J-ZS4336 > J-Y15152 >
J-Z2331 > J-P58 from Stage 1 YFull v10/v14 BAM pileup), attaching SB604.SG cleanly onto the
live projection.jsonl reference trees without modifying genetic-networks/current/.

Outputs:
  - outputs/stage2_root_lineage_inventory.tsv
  - outputs/stage2_cross_panel_lineage_matches.tsv
  - outputs/stage2_lineage_summary_by_panel.tsv
  - outputs/stage2_tier_c_priority_pairs.tsv
  - outputs/stage2_sb604_within_jewish_lineage_matches.tsv
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
DEFAULT_NET = Path("/media/projectspace/genetic-networks/current")
DEFAULT_TOOLKIT = Path("/media/projectspace/genetic-network-discovery")

PANELS_19 = (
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
    "aegean_anatolia_ba",
    "iron_age_nw_europe",
    "medieval_mediterranean",
    "medieval_nw_europe",
)

NEW_PANELS_SINCE_S16 = {
    "aegean_anatolia_ba",
    "iron_age_nw_europe",
    "medieval_mediterranean",
    "medieval_nw_europe",
}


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


def load_projection_trees(proj_records: list[dict]) -> tuple[dict[str, dict[str, int]], dict[str, dict[str, str]]]:
    depths: dict[str, dict[str, int]] = {}
    obs_map: dict[str, dict[str, str]] = {}
    for rec in proj_records:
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
    ap.add_argument("--sb604-y-branch", default="J-ZS4306")
    ap.add_argument("--sb604-mt-branch", default="J1c5c1")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    sys.path.insert(0, str(args.toolkit.resolve()))
    from genetic_network.lineages import read as read_jsonl, report
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.model import Panel

    net = args.catalog.resolve()
    merged_panel = Panel.read(net / "merged.jsonl")
    merged_calls = read_jsonl(net / "context/merged/lineages.jsonl")
    pedigrees = read_jsonl(net / "context/merged/pedigrees.jsonl")
    projection = read_jsonl(net / "context/merged/projection.jsonl")

    sources = {}
    for name in PANELS_19:
        sources[name] = (
            Panel.read(net / f"{name}.jsonl"),
            read_jsonl(net / f"context/{name}/lineages.jsonl"),
        )

    # Read raw person metadata from merged.jsonl
    person_meta: dict[str, dict] = {}
    with (net / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person":
                person_meta[r["id"]] = r

    jewish_roots_30 = sorted(
        pid for pid, r in person_meta.items() if "jewish" in r.get("root_in", [])
    )
    assert len(jewish_roots_30) == 30, f"Expected 30 released roots, got {len(jewish_roots_30)}"

    # Augment in-memory copy of merged panel + lineages + projection with SB604.SG so SB604.SG
    # executes through the exact same official genetic_network.lineages.report engine!
    ev_base = Evidence(merged_panel, merged_calls, sources)
    tree_depths_base, proj_obs_base = load_projection_trees(projection)

    # Also build SB604.SG metadata & virtual panel/evidence/projection
    person_meta["SB604.SG"] = {
        "id": "SB604.SG",
        "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
        "date": "1150-1250 CE",
        "mean_ce": "1200.0",
        "assay": "Shotgun",
        "networks": ["jewish"],
        "root_in": ["jewish"],
    }
    jewish_roots_31 = sorted(jewish_roots_30 + ["SB604.SG"])

    target_panel: dict[str, str] = {}
    for pid, r in person_meta.items():
        if pid in jewish_roots_31:
            continue
        non_jew = [n for n in r["networks"] if n != "jewish"]
        assert len(non_jew) <= 1, f"Unexpected multi-panel non-jewish overlap for {pid}: {non_jew}"
        target_panel[pid] = non_jew[0] if non_jew else "jewish_only_comparators"

    # Build augmented combined panel/observations/projection ONLY for querying SB604.SG cleanly
    # while running all 30 released roots directly on the unmodified 19-panel files!
    from genetic_network.lineages.projection import projection_header

    jew_hdr = json.loads((net / "jewish.jsonl").read_text(encoding="utf-8").splitlines()[0])
    base_merged_recs = [json.loads(l) for l in (net / "merged.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    flat_people = []
    for r in base_merged_recs[1:]:
        if r["kind"] == "person":
            flat_people.append({
                "kind": "person", "id": r["id"], "master_id": r.get("master_id", r["id"]),
                "assay": r.get("assay", "Capture"), "date": r.get("date", ""),
                "mean_ce": r.get("mean_ce", "0.0"), "reserved": False,
                "review": r.get("review", "none"), "root": ("jewish" in r.get("root_in", [])),
                "site": r.get("site", ""),
            })
    flat_people.append({
        "kind": "person", "id": "SB604.SG", "master_id": "SB604", "assay": "Shotgun",
        "date": "1150-1250 CE", "mean_ce": "1200.0", "reserved": False,
        "review": "damage_masked_clean2m", "root": True,
        "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
    })
    aug_panel = Panel([jew_hdr] + flat_people)

    # Flatten reconciled observations from ev_base into direct observation records + SB604.SG calls
    OBS_FIELDS = (
        "person", "system", "assay", "source", "source_sha256", "method",
        "tree", "version", "branch", "resolution", "support", "flags",
    )
    aug_lin_recs = [{"kind": "lineages", "schema": 1, "release": aug_panel.digest}]
    old_to_new_id = {}
    for idx_o, (k, obs) in enumerate(ev_base.observations.items()):
        oid = f"o{idx_o}"
        old_to_new_id[k] = oid
        rec = {"kind": "observation", "id": oid}
        for fn in OBS_FIELDS:
            val = obs.get(fn)
            if fn == "flags":
                val = list(val) if val else []
            elif fn == "source_sha256" and not val:
                val = "0" * 64
            elif fn == "source" and not val:
                val = "19-panel-merged"
            elif fn == "assay" and not val:
                val = person_meta[obs["person"]].get("assay", "Capture")
            rec[fn] = val
        if obs.get("markers") is not None:
            rec["markers"] = obs["markers"]
        aug_lin_recs.append(rec)

    sb_y_obs_id = "SB604.SG/Y_yfull"
    sb_mt_obs_id = "SB604.SG/mt_haplogrep3"
    aug_lin_recs.append({
        "kind": "observation", "person": "SB604.SG", "system": "Y", "assay": "Shotgun",
        "id": sb_y_obs_id, "source": "PRJEB55223:ERR10077611 (Stage 1 YFull BAM pileup)",
        "source_sha256": "5cfd225eded47f547b08890ffabbb15e6c4697a2c3361114394c0ae6499bbb2a",
        "method": "archive", "tree": "YFull", "version": "12.03",
        "branch": args.sb604_y_branch, "resolution": "BAM YFull pileup MQ>=30 BQ>=30 3bp-trim",
        "support": "reported", "flags": [],
    })
    aug_lin_recs.append({
        "kind": "observation", "person": "SB604.SG", "system": "mt", "assay": "Shotgun",
        "id": sb_mt_obs_id, "source": "PRJEB55223:ERR10077611 (HaploGrep 3 PhyloTree 17.3)",
        "source_sha256": "5cfd225eded47f547b08890ffabbb15e6c4697a2c3361114394c0ae6499bbb2a",
        "method": "markers", "tree": "PhyloTree", "version": "17.3",
        "branch": args.sb604_mt_branch, "resolution": "HaploGrep 3 q=0.9072 (69,223 reads)",
        "support": "supported", "flags": [],
    })

    ev_aug = Evidence(aug_panel, aug_lin_recs)
    # Build id -> key lookup in ev_aug
    id_to_aug_key = {obs["id"]: k for k, obs in ev_aug.observations.items()}
    # Build augmented projection attaching SB604.SG's Y and mt branches onto the existing trees
    aug_proj_recs = [projection_header(aug_panel, ev_aug)]
    aug_trees = {}
    aug_obs_maps = {}
    for rec in projection:
        if rec.get("kind") == "tree":
            tr = dict(rec)
            tr["parents"] = dict(rec["parents"])
            if rec["system"] == "Y":
                # Attach J-ZS4306 -> J-Y6384 -> J-ZS4312 -> J-ZS4336 (J-ZS4336 is already in Y tree!)
                for ch, par in (("J-ZS4312", "J-ZS4336"), ("J-Y6384", "J-ZS4312"), ("J-ZS4306", "J-Y6384")):
                    if ch not in tr["parents"]:
                        assert par in tr["parents"], f"Missing Y parent {par}"
                        tr["parents"][ch] = par
            elif rec["system"] == "mt":
                # Attach J1c5c1 -> J1c5c -> J1c5 (J1c5 is already in mt tree!)
                for ch, par in (("J1c5c", "J1c5"), ("J1c5c1", "J1c5c")):
                    if ch not in tr["parents"]:
                        assert par in tr["parents"], f"Missing mt parent {par}"
                        tr["parents"][ch] = par
            aug_trees[rec["system"]] = tr
            aug_proj_recs.append(tr)
        elif rec.get("kind") == "project":
            pr = dict(rec)
            obs_m = dict(rec["observations"])
            mapped = {}
            for k_old, node in obs_m.items():
                oid = old_to_new_id.get(k_old)
                if oid and oid in id_to_aug_key:
                    mapped[id_to_aug_key[oid]] = node
            if rec["system"] == "Y":
                mapped[id_to_aug_key[sb_y_obs_id]] = args.sb604_y_branch
            elif rec["system"] == "mt":
                mapped[id_to_aug_key[sb_mt_obs_id]] = args.sb604_mt_branch
            pr["observations"] = mapped
            aug_obs_maps[rec["system"]] = mapped
            aug_proj_recs.append(pr)

    tree_depths_aug, _ = load_projection_trees(aug_proj_recs)

    # Track supplemental PRJEB53564 mtDNA sample IDs so we can flag newly gained supplemental matches
    supp_mt_ids = set()
    with (net / "context/supplemental/prjeb53564_mt.tsv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            supp_mt_ids.add(r["genetic_id"])

    # Build root observation summary
    root_obs_summary: dict[str, dict[str, list[dict]]] = defaultdict(lambda: {"Y": [], "mt": []})
    for key, obs in ev_base.observations.items():
        pid = obs["person"]
        if pid in jewish_roots_30:
            sys_name = obs["system"]
            pnode = proj_obs_base.get(sys_name, {}).get(key, "")
            root_obs_summary[pid][sys_name].append({
                "branch": obs.get("branch") or "",
                "flags": ",".join(obs.get("flags") or ()) if obs.get("flags") else "",
                "proj_node": pnode,
            })
    root_obs_summary["SB604.SG"]["Y"].append({"branch": args.sb604_y_branch, "flags": "", "proj_node": args.sb604_y_branch})
    root_obs_summary["SB604.SG"]["mt"].append({"branch": args.sb604_mt_branch, "flags": "", "proj_node": args.sb604_mt_branch})

    seen_best: dict[tuple[str, str, str], dict] = {}
    root_inv_rows: list[dict] = []
    sb604_within_jewish: list[dict] = []

    for rid in jewish_roots_31:
        if rid == "SB604.SG":
            res_proj = report(aug_panel, aug_lin_recs, start=rid, projection=aug_proj_recs)
            res_lit = report(aug_panel, aug_lin_recs, start=rid, projection=aug_proj_recs, labels_only=True)
            cur_depths = tree_depths_aug
            cur_obs_map = aug_obs_maps
        else:
            res_proj = report(
                merged_panel, merged_calls, start=rid,
                records=pedigrees, sources=sources, projection=projection,
            )
            res_lit = report(
                merged_panel, merged_calls, start=rid,
                records=pedigrees, sources=sources, projection=projection, labels_only=True,
            )
            cur_depths = tree_depths_base
            cur_obs_map = proj_obs_base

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
        r_sex = "M" if rid == "SB604.SG" else people_by_id.get(rid, {}).get("sex", "?")

        y_other, mt_other, y_exact, mt_exact = set(), set(), set(), set()

        for c in res_proj["comparisons"][0]:
            if c["finding"] not in ("compatible", "label_only"):
                continue
            bid = c["b"]
            if bid == rid:
                continue
            sys_name = c["system"]
            state = c["state"]
            shared = c.get("shared") or ""
            s_depth = cur_depths.get(sys_name, {}).get(shared, -1) if shared else -1
            l_obs = obs_by_key.get(c["left"], {})
            r_obs = obs_by_key.get(c["right"], {})
            l_branch = c.get("branch_a") or l_obs.get("branch") or ""
            r_branch = c.get("branch_b") or r_obs.get("branch") or ""
            l_proj = cur_obs_map.get(sys_name, {}).get(c["left"], "")
            r_proj = cur_obs_map.get(sys_name, {}).get(c["right"], "")
            l_depth = cur_depths.get(sys_name, {}).get(l_proj, -1) if l_proj else -1
            r_depth = cur_depths.get(sys_name, {}).get(r_proj, -1) if r_proj else -1

            if rid == "SB604.SG" and bid in jewish_roots_30:
                sb604_within_jewish.append({
                    "root_id": rid, "other_jewish_root": bid,
                    "other_site": person_meta[bid].get("site", ""),
                    "system": sys_name, "finding": c["finding"], "state": state,
                    "sb604_branch": l_branch, "other_branch": r_branch,
                    "shared_node": shared, "shared_depth": s_depth,
                })
                continue

            if bid in jewish_roots_31 or bid not in target_panel:
                continue

            bm = person_meta[bid]
            b_ce = safe_float(bm.get("mean_ce"))
            panel_b = target_panel[bid]
            is_backward = int(r_ce is not None and b_ce is not None and b_ce <= r_ce)
            same_literal = int((bid, sys_name) in lit_compat or state == "same_label")
            rank_map = {"same_branch": 3, "same_label": 3, "descendant": 2, "ancestor": 1}
            st_rank = rank_map.get(state, 0)

            rec = {
                "root_id": rid,
                "root_site": r_site,
                "root_mean_ce": rm.get("mean_ce", ""),
                "target_id": bid,
                "target_panel": panel_b,
                "is_new_panel_19": int(panel_b in NEW_PANELS_SINCE_S16),
                "is_supp_prjeb53564_mt": int(sys_name == "mt" and bid in supp_mt_ids),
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
                y_other.add(bid)
                if state in ("same_branch", "same_label"):
                    y_exact.add(bid)
            else:
                mt_other.add(bid)
                if state in ("same_branch", "same_label"):
                    mt_exact.add(bid)

        y_obs = root_obs_summary[rid]["Y"]
        mt_obs = root_obs_summary[rid]["mt"]
        root_inv_rows.append({
            "root_id": rid, "site": r_site, "mean_ce": rm.get("mean_ce", ""), "sex": r_sex,
            "y_branches": ";".join(sorted({o["branch"] for o in y_obs if o["branch"]})) or "-",
            "y_proj": ";".join(sorted({o["proj_node"] for o in y_obs if o["proj_node"]})) or "-",
            "y_flags": ";".join(sorted({o["flags"] for o in y_obs if o["flags"]})) or "-",
            "mt_branches": ";".join(sorted({o["branch"] for o in mt_obs if o["branch"]})) or "-",
            "mt_proj": ";".join(sorted({o["proj_node"] for o in mt_obs if o["proj_node"]})) or "-",
            "mt_flags": ";".join(sorted({o["flags"] for o in mt_obs if o["flags"]})) or "-",
            "y_nonroot_compat": len(y_other), "y_nonroot_exact": len(y_exact),
            "mt_nonroot_compat": len(mt_other), "mt_nonroot_exact": len(mt_exact),
        })

    # Compute distinct non-root carrier count per (system, shared_node)
    shared_node_targets: dict[tuple[str, str], set[str]] = defaultdict(set)
    for rec in seen_best.values():
        if rec["shared_node"]:
            shared_node_targets[(rec["system"], rec["shared_node"])].add(rec["target_id"])

    match_rows = []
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
        n_shared = len(shared_node_targets[(rec["system"], rec["shared_node"])]) if rec["shared_node"] else 0
        is_exact = rec["state"] in ("same_branch", "same_label")
        is_rare = bool(rec["shared_node"]) and n_shared <= 15
        min_depth = 14 if rec["system"] == "Y" else 10
        exact_min_depth = 6 if rec["system"] == "Y" else 4
        is_deep_exact = is_exact and (rec["shared_depth"] >= exact_min_depth or (rec["same_literal"] == 1 and n_shared <= 30))
        is_deep_desc = (rec["state"] == "descendant") and is_rare and (rec["shared_depth"] >= min_depth)
        is_deep_anc = (rec["state"] == "ancestor") and bool(rec["shared_node"]) and n_shared <= 10 and (rec["shared_depth"] >= min_depth)
        # Also guarantee every SB604.SG deep match (depth >= 12 Y or >= 8 mt, n <= 20) enters Tier C
        is_sb604_deep = (
            rec["root_id"] == "SB604.SG" and bool(rec["shared_node"]) and n_shared <= 20
            and rec["shared_depth"] >= (12 if rec["system"] == "Y" else 8)
        )
        is_tier_c = int(is_deep_exact or is_deep_desc or is_deep_anc or is_sb604_deep)

        out_rec = {k: v for k, v in rec.items() if k != "_rank"}
        out_rec["shared_nonroot_carriers"] = n_shared
        out_rec["tier_c_priority"] = is_tier_c
        match_rows.append(out_rec)

        if is_tier_c:
            tier_c_pair_reasons[(rec["root_id"], rec["target_id"])].append(
                f"{rec['system']}:{rec['state']}:{rec['shared_node']}(d={rec['shared_depth']},n={n_shared})"
            )

    tier_c_rows = []
    for (rid, bid), reasons in sorted(tier_c_pair_reasons.items()):
        rm, bm = person_meta[rid], person_meta[bid]
        tier_c_rows.append({
            "root_id": rid, "target_id": bid, "target_panel": target_panel[bid],
            "is_new_panel_19": int(target_panel[bid] in NEW_PANELS_SINCE_S16),
            "root_site": rm.get("site", ""), "target_site": bm.get("site", ""),
            "root_mean_ce": rm.get("mean_ce", ""), "target_mean_ce": bm.get("mean_ce", ""),
            "n_systems": len(reasons), "lineage_reasons": "; ".join(sorted(reasons)),
        })

    # Summary by panel
    panel_stats = {}
    for pnl in sorted(set(target_panel.values())):
        for sys_name in ("Y", "mt"):
            panel_stats[(pnl, sys_name)] = {
                "target_panel": pnl, "is_new_panel_19": int(pnl in NEW_PANELS_SINCE_S16),
                "system": sys_name, "total_pairs": 0, "exact_same_branch_or_label": 0,
                "descendant": 0, "ancestor": 0, "tier_c_pairs": 0,
                "sb604_pairs": 0, "supp_prjeb53564_pairs": 0,
                "distinct_roots": set(), "distinct_targets": set(), "distinct_tier_c_targets": set(),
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
        if r["root_id"] == "SB604.SG":
            st["sb604_pairs"] += 1
        if r["is_supp_prjeb53564_mt"]:
            st["supp_prjeb53564_pairs"] += 1
        st["distinct_roots"].add(r["root_id"])
        st["distinct_targets"].add(r["target_id"])
        if r["tier_c_priority"]:
            st["tier_c_pairs"] += 1
            st["distinct_tier_c_targets"].add(r["target_id"])

    summary_rows = []
    for (pnl, sys_name), st in sorted(panel_stats.items()):
        summary_rows.append({
            "target_panel": pnl, "is_new_panel_19": st["is_new_panel_19"], "system": sys_name,
            "total_pairs": st["total_pairs"], "exact_same_branch_or_label": st["exact_same_branch_or_label"],
            "descendant": st["descendant"], "ancestor": st["ancestor"],
            "tier_c_pairs": st["tier_c_pairs"], "sb604_pairs": st["sb604_pairs"],
            "supp_prjeb53564_pairs": st["supp_prjeb53564_pairs"],
            "distinct_roots": len(st["distinct_roots"]), "distinct_targets": len(st["distinct_targets"]),
            "distinct_tier_c_targets": len(st["distinct_tier_c_targets"]),
        })

    out_dir = args.out.resolve()
    write_tsv(out_dir / "stage2_root_lineage_inventory.tsv", root_inv_rows, list(root_inv_rows[0].keys()))
    write_tsv(
        out_dir / "stage2_cross_panel_lineage_matches.tsv",
        match_rows,
        [
            "root_id", "root_site", "root_mean_ce", "target_id", "target_panel",
            "is_new_panel_19", "is_supp_prjeb53564_mt", "target_in_jewish_comp",
            "target_site", "target_date", "target_mean_ce", "backward", "system",
            "finding", "state", "same_literal", "root_branch", "target_branch",
            "root_proj", "target_proj", "shared_node", "shared_depth", "root_depth",
            "target_depth", "shared_nonroot_carriers", "tier_c_priority",
        ],
    )
    write_tsv(out_dir / "stage2_lineage_summary_by_panel.tsv", summary_rows, list(summary_rows[0].keys()))
    write_tsv(
        out_dir / "stage2_tier_c_priority_pairs.tsv",
        tier_c_rows,
        [
            "root_id", "target_id", "target_panel", "is_new_panel_19", "root_site",
            "target_site", "root_mean_ce", "target_mean_ce", "n_systems", "lineage_reasons",
        ],
    )
    if sb604_within_jewish:
        write_tsv(out_dir / "stage2_sb604_within_jewish_lineage_matches.tsv", sb604_within_jewish, list(sb604_within_jewish[0].keys()))
    else:
        write_tsv(
            out_dir / "stage2_sb604_within_jewish_lineage_matches.tsv", [],
            ["root_id", "other_jewish_root", "other_site", "system", "finding", "state", "sb604_branch", "other_branch", "shared_node", "shared_depth"],
        )

    print(f"Stage 2 complete: {len(root_inv_rows)} roots, {len(match_rows)} cross-panel pair-system matches, {len(tier_c_rows)} unique Tier-C pairs.")
    print(f"  SB604.SG within-Jewish root lineage matches: {len(sb604_within_jewish)}")
    for r in sb604_within_jewish:
        print("   ", r)
    sb_cross = [r for r in match_rows if r["root_id"] == "SB604.SG" and r["tier_c_priority"]]
    print(f"  SB604.SG Tier-C cross-panel matches: {len(sb_cross)}")
    for r in sb_cross[:25]:
        print(f"    SB604 {r['system']:2s} x {r['target_id']:16s} [{r['target_panel']:22s}] {r['state']:11s} {r['shared_node']:14s} (d={r['shared_depth']},n={r['shared_nonroot_carriers']}) {r['target_mean_ce']} | {r['target_site']}")
    supp_hits = [r for r in match_rows if r["is_supp_prjeb53564_mt"]]
    print(f"  Supplemental PRJEB53564 mtDNA matches: {len(supp_hits)} (Tier-C: {sum(r['tier_c_priority'] for r in supp_hits)})")
    for r in [x for x in supp_hits if x["tier_c_priority"]][:15]:
        print(f"    SUPP mt {r['root_id']:14s} x {r['target_id']:16s} [{r['target_panel']:20s}] {r['state']:11s} {r['shared_node']:12s} (n={r['shared_nonroot_carriers']}) {r['target_mean_ce']} | {r['target_site']}")
    new_exact = [r for r in match_rows if r["is_new_panel_19"] and r["state"] in ("same_branch", "same_label") and r["shared_nonroot_carriers"] <= 15]
    print(f"  New-panel rare exact matches (<=15 non-root carriers): {len(new_exact)}")
    for r in new_exact[:25]:
        print(f"    NEW {r['system']:2s} {r['root_id']:14s} x {r['target_id']:16s} [{r['target_panel']:22s}] {r['shared_node']:14s} (d={r['shared_depth']},n={r['shared_nonroot_carriers']}) {r['target_mean_ce']} | {r['target_site']}")


if __name__ == "__main__":
    main()
