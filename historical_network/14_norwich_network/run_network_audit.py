#!/usr/bin/env python3
"""
Run genetic-network-discovery audits (placements, loci --junctions 2, calibrate)
and paired 9,999-draw matched-reassignment calibrations across:
  - main (jewish.jsonl: 139 links, 70 pairs)
  - norwich_main_12cm (164 links, 84 pairs; adds SB605.SG + SB676.SG + 25 >=12 cM links)
  - exploratory_8cm (254 links, 122 pairs; Study 13)
  - norwich_exploratory_8cm (318 links, 149 pairs; adds SB605.SG + SB676.SG + 64 links)

Verifies Gate 1 reproduction of Study 11 and Study 13 baselines, evaluates paired
incremental reach gains from Norwich integration, inventories new 3-person
historical loci and monotone modern extensions into Norwich, and summarizes the
GP>=0.99 4-way diploid modern overlap audit.
"""
from __future__ import annotations

import argparse
from collections import defaultdict, deque
import csv
from decimal import Decimal
import json
import os
from pathlib import Path
from random import Random
import shutil
from statistics import mean
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
CAL_OUT = HERE.parent / "11_calibration" / "outputs"
S13_OUT = HERE.parent / "13_exploratory_8cm_panel" / "outputs"
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

DRAWS = 9999
SEED = 1348
MONOTONE_LEVELS = [Decimal(x) for x in ("4", "5", "6", "7", "8", "10", "12")]
NORWICH_IDS = {"SB605.SG", "SB676.SG"}


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_panel(path: Path):
    people = {}
    modern = set()
    reserved = set()
    entries = []
    links = []
    min_cm = Decimal("4")
    with path.open("r", encoding="utf8") as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            k = r["kind"]
            if k == "panel":
                min_cm = Decimal(str(r["min_cm"]))
            elif k == "person":
                people[r["id"]] = r
                if r.get("reserved"):
                    reserved.add(r["id"])
            elif k == "participant":
                modern.add(r["id"])
            elif k == "entry":
                sp = r["span"]
                entries.append((
                    r["seed"], r["a"], r["b"], r["origin"],
                    (int(sp[0]), int(sp[1]), int(sp[2]), Decimal(str(sp[3])), Decimal(str(sp[4]))),
                ))
            elif k == "link":
                sp = r["span"]
                links.append((
                    r["a"], r["b"], r["ref"],
                    (int(sp[0]), int(sp[1]), int(sp[2]), Decimal(str(sp[3])), Decimal(str(sp[4]))),
                ))
    return people, modern, reserved, entries, links, min_cm


def load_blocks(path: Path) -> list[list[str]]:
    return [sorted(r["people"].split(",")) for r in read_tsv(path)]


def write_toolkit_blocks(blocks: list[list[str]], dst: Path) -> Path:
    rows = [dict(block=f"{i:02d}", person=p) for i, g in enumerate(blocks) for p in g]
    write_tsv(dst, ["block", "person"], rows)
    return dst


def span_intersect(s1, s2, min_cm: Decimal):
    if s1[0] != s2[0]:
        return None
    bp1, bp2 = max(s1[1], s2[1]), min(s1[2], s2[2])
    cm1, cm2 = max(s1[3], s2[3]), min(s1[4], s2[4])
    if bp2 <= bp1 or (cm2 - cm1) < min_cm:
        return None
    return (s1[0], bp1, bp2, cm1, cm2)


def run_toolkit_suite(tool_dir: Path, panels: dict[str, Path], blocks_long: Path, work_dir: Path) -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(tool_dir) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    results = {}
    for name, panel_path in panels.items():
        base = work_dir / f"toolkit_{name}"
        if base.exists():
            shutil.rmtree(base)
        p_out = base / "placements"
        c_out = base / "calibrate"
        l_out = base / "loci"

        subprocess.run(
            [sys.executable, "-B", "-m", "genetic_network", "placements", str(panel_path), "--out", str(p_out)],
            env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        subprocess.run(
            [
                sys.executable, "-B", "-m", "genetic_network", "calibrate", str(panel_path),
                "--blocks", str(blocks_long), "--draws", str(DRAWS), "--seed", str(SEED),
                "--minima", *[str(m) for m in MONOTONE_LEVELS], "--out", str(c_out),
            ],
            env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        subprocess.run(
            [
                sys.executable, "-B", "-m", "genetic_network.loci", str(panel_path),
                "--junctions", "2", "--out", str(l_out),
            ],
            env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        results[name] = dict(
            placements_summary=read_tsv(p_out / "summary.tsv")[0],
            placements_intervals=read_tsv(p_out / "intervals.tsv"),
            placements_participants=read_tsv(p_out / "participants.tsv"),
            calibrate=read_tsv(c_out / "sensitivity.tsv"),
            loci=read_tsv(l_out / "loci.tsv"),
            junctions=read_tsv(l_out / "junctions.tsv") if (l_out / "junctions.tsv").exists() else [],
            loci_summary=read_tsv(l_out / "summary.tsv")[0],
        )
    return results


def eval_monotone_paired(panels_data: dict, blocks: list[list[str]], toolkit_cal: dict) -> list[dict]:
    modern = sorted(panels_data["main"][1])
    bit = {p: 1 << i for i, p in enumerate(modern)}
    assigned = [(o, a) for g in blocks for o in g for a in g]
    idx_map = {k: i for i, k in enumerate(assigned)}
    panel_order = ("main", "norwich_main_12cm", "exploratory_8cm", "norwich_exploratory_8cm")

    masks_by_panel = {}
    masks_1hop_by_panel = {}
    for pname in panel_order:
        people, _, reserved, entries, links, min_cm = panels_data[pname]
        years = {pid: Decimal(str(rec["mean_ce"])) for pid, rec in people.items()}
        adj = defaultdict(list)
        for a, b, ref, sp in links:
            if a in reserved or b in reserved:
                continue
            if years[b] <= years[a]:
                adj[a].append((b, sp, ref))
            if years[a] <= years[b]:
                adj[b].append((a, sp, ref))
        ebo = defaultdict(list)
        for e in entries:
            if e[3] not in reserved and (e[4][4] - e[4][3]) >= min_cm:
                ebo[e[3]].append(e)

        pmasks = {m: [] for m in MONOTONE_LEVELS}
        pmasks1 = {m: [] for m in MONOTONE_LEVELS}
        for o, a in assigned:
            hits = {m: 0 for m in MONOTONE_LEVELS}
            hits1 = {m: 0 for m in MONOTONE_LEVELS}
            for _, ma, mb, _, esp in ebo[o]:
                todo = deque([(a, esp, (a,))])
                seen = set()
                while todo:
                    cur, sp, path = todo.popleft()
                    key = (cur, sp)
                    if key in seen:
                        continue
                    seen.add(key)
                    if len(path) > 1:
                        ln = sp[4] - sp[3]
                        for m in MONOTONE_LEVELS:
                            if ln < m:
                                break
                            hits[m] |= bit[ma] | bit[mb]
                            if len(path) == 2:
                                hits1[m] |= bit[ma] | bit[mb]
                    for nxt, lsp, _ in adj[cur]:
                        if nxt in path:
                            continue
                        common = span_intersect(sp, lsp, min_cm)
                        if common is not None:
                            todo.append((nxt, common, (*path, nxt)))
            for m in MONOTONE_LEVELS:
                pmasks[m].append(hits[m])
                pmasks1[m].append(hits1[m])
        masks_by_panel[pname] = pmasks
        masks_1hop_by_panel[pname] = pmasks1

    rng = Random(SEED)
    draws = defaultdict(list)
    for d in range(DRAWS + 1):
        order = []
        for g in blocks:
            sh = list(g)
            if d:
                rng.shuffle(sh)
            order.extend(idx_map[k] for k in zip(g, sh))
        for pname in panel_order:
            for m in MONOTONE_LEVELS:
                val = 0
                ml = masks_by_panel[pname][m]
                for i in order:
                    val |= ml[i]
                draws[(pname, m)].append(val.bit_count())
                if pname in ("exploratory_8cm", "norwich_exploratory_8cm"):
                    v1 = 0
                    ml1 = masks_1hop_by_panel[pname][m]
                    for i in order:
                        v1 |= ml1[i]
                    draws[(pname + "_1hop", m)].append(v1.bit_count())
        for m in MONOTONE_LEVELS:
            draws[("gain_norwich_main_vs_main", m)].append(
                draws[("norwich_main_12cm", m)][-1] - draws[("main", m)][-1]
            )
            draws[("gain_norwich_exp8_vs_exp8", m)].append(
                draws[("norwich_exploratory_8cm", m)][-1] - draws[("exploratory_8cm", m)][-1]
            )
            draws[("gain_norwich_exp8_1hop_vs_exp8_1hop", m)].append(
                draws[("norwich_exploratory_8cm_1hop", m)][-1] - draws[("exploratory_8cm_1hop", m)][-1]
            )
            draws[("gain_norwich_exp8_vs_main", m)].append(
                draws[("norwich_exploratory_8cm", m)][-1] - draws[("main", m)][-1]
            )

    # Gate 1: Exact agreement with genetic_network calibrate on all 4 panels
    for pname in panel_order:
        tk_by_m = {Decimal(r["minimum_cm"]): r for r in toolkit_cal[pname]}
        for m in MONOTONE_LEVELS:
            obs, *null = draws[(pname, m)]
            null_s = sorted(null)
            ge = sum(x >= obs for x in null_s)
            tk = tk_by_m[m]
            assert int(tk["participants"]) == obs, f"Obs mismatch {pname} {m}: {tk['participants']} vs {obs}"
            assert tk["expected"] == f"{mean(null_s):.4f}", f"Exp mismatch {pname} {m}: {tk['expected']} vs {mean(null_s):.4f}"
            assert int(tk["as_large"]) == ge, f"Tail mismatch {pname} {m}: {tk['as_large']} vs {ge}"

    # Verify Study 11 & Study 13 baselines
    m4_obs, *m4_null = draws[("main", Decimal("4"))]
    assert m4_obs == 122 and sum(x >= 122 for x in m4_null) == 2253, "Gate 1 Study 11 main baseline failed"
    e8_obs, *e8_null = draws[("exploratory_8cm", Decimal("4"))]
    assert e8_obs == 188 and sum(x >= 188 for x in e8_null) == 934, "Gate 1 Study 13 exp8 baseline failed"

    scenarios = (
        "main",
        "norwich_main_12cm",
        "exploratory_8cm",
        "norwich_exploratory_8cm",
        "exploratory_8cm_1hop",
        "norwich_exploratory_8cm_1hop",
        "gain_norwich_main_vs_main",
        "gain_norwich_exp8_vs_exp8",
        "gain_norwich_exp8_1hop_vs_exp8_1hop",
        "gain_norwich_exp8_vs_main",
    )
    out_rows = []
    for sc in scenarios:
        for m in MONOTONE_LEVELS:
            obs, *null = draws[(sc, m)]
            null_s = sorted(null)
            n = len(null_s)
            ge = sum(x >= obs for x in null_s)
            p_val = (ge + 1) / (n + 1)
            lo = null_s[int(0.025 * (n - 1))]
            hi = null_s[int(0.975 * (n - 1))]
            out_rows.append(dict(
                scenario=sc,
                minimum_cm=str(m),
                participants=obs,
                expected=f"{mean(null_s):.4f}",
                q025=lo,
                q975=hi,
                as_large=ge,
                draws=n,
                upper_tail=f"{p_val:.4f}",
            ))
    return out_rows


def summarize_diploid_overlaps(dip_rows: list[dict]) -> list[dict]:
    groups = defaultdict(list)
    for r in dip_rows:
        key = (r["regime"], r["strict"], int(r["chrom"]), r["norwich"], r["medieval"], r["link_cm"])
        groups[key].append(r)

    summary = []
    for key in sorted(groups, key=lambda k: (0 if k[0] == "ge12" else 1, -int(k[1]), k[2], k[3], k[4])):
        regime, strict, chrom, nor, med, link_cm = key
        rows = groups[key]
        admitted_main = int(regime == "ge12")
        admitted_exp8 = int(regime == "ge12" or strict == "1")
        n_ov = len(rows)
        participants = sorted({p for r in rows for p in (r["mod_a"], r["mod_b"])})
        n_c4_zero = sum(int(r["c4"]) == 0 for r in rows)
        n_tv_zero = sum(int(r["c4_tv"]) == 0 for r in rows)
        n_strong_1copy = sum(
            float(r["llr_1v2"]) > 10.0
            and float(r["llr_1vs"]) > 10.0
            and float(r["tv_llr_1v2"]) > 0.0
            and float(r["tv_llr_1vs"]) > 0.0
            and int(r["c4"]) <= 3
            for r in rows
        )
        n_reject_1copy = sum(float(r["llr_1v2"]) < 0.0 or float(r["llr_1vs"]) < 0.0 for r in rows)
        strong_parts = sorted({
            p for r in rows
            if float(r["llr_1v2"]) > 10.0 and float(r["llr_1vs"]) > 10.0
            and float(r["tv_llr_1v2"]) > 0.0 and float(r["tv_llr_1vs"]) > 0.0
            and int(r["c4"]) <= 3
            for p in (r["mod_a"], r["mod_b"])
        })
        llr_vals = [float(r["llr_1v2"]) for r in rows]
        tv_llr_vals = [float(r["tv_llr_1v2"]) for r in rows]
        ov_cms = [float(r["ov_cm"]) for r in rows]
        min_start = min(float(r["start_cm"]) for r in rows)
        max_end = max(float(r["end_cm"]) for r in rows)
        summary.append(dict(
            regime=regime,
            clean_strict=int(strict),
            admitted_main_12cm=admitted_main,
            admitted_exp8=admitted_exp8,
            chrom=chrom,
            overlap_span_cm=f"{min_start:.2f}-{max_end:.2f}",
            norwich=nor,
            medieval=med,
            link_cm=link_cm,
            n_overlaps=n_ov,
            n_participants=len(participants),
            n_c4_zero=n_c4_zero,
            n_c4_tv_zero=n_tv_zero,
            n_strong_single_copy=n_strong_1copy,
            n_strong_participants=len(strong_parts),
            n_reject_single_copy=n_reject_1copy,
            min_llr_1v2=f"{min(llr_vals):.2f}",
            max_llr_1v2=f"{max(llr_vals):.2f}",
            min_tv_llr_1v2=f"{min(tv_llr_vals):.2f}",
            max_tv_llr_1v2=f"{max(tv_llr_vals):.2f}",
            max_ov_cm=f"{max(ov_cms):.2f}",
            strong_participants=",".join(strong_parts),
        ))
    return summary


def run(tool_dir: Path, networks_dir: Path, src_out: Path, out_dir: Path, work_dir: Path) -> None:
    panels = {
        "main": networks_dir / "jewish.jsonl",
        "norwich_main_12cm": out_dir / "jewish_norwich_main_12cm.jsonl",
        "exploratory_8cm": S13_OUT / "exploratory_8cm.jsonl",
        "norwich_exploratory_8cm": out_dir / "jewish_norwich_exploratory_8cm.jsonl",
    }
    for name, p in panels.items():
        if not p.is_file():
            raise FileNotFoundError(f"Panel {name} missing: {p}")

    blocks = load_blocks(CAL_OUT / "blocks.tsv")
    work_dir.mkdir(parents=True, exist_ok=True)
    blocks_long = write_toolkit_blocks(blocks, work_dir / "blocks_long.tsv")

    tk = run_toolkit_suite(tool_dir, panels, blocks_long, work_dir)
    panels_data = {name: load_panel(p) for name, p in panels.items()}

    # 1. Loci & placements summary
    loci_summary_rows = []
    for name in ("main", "norwich_main_12cm", "exploratory_8cm", "norwich_exploratory_8cm"):
        people, _, _, _, links, _ = panels_data[name]
        ls = tk[name]["loci_summary"]
        ps = tk[name]["placements_summary"]
        ivs = tk[name]["placements_intervals"]
        nor_ivs = [r for r in ivs if any(nid in r["path"].split(">") for nid in NORWICH_IDS)]
        nor_1hop = [r for r in nor_ivs if int(r["links"]) == 1]
        nor_2hop = [r for r in nor_ivs if int(r["links"]) >= 2]
        nor_parts = {p for r in nor_ivs for p in (r["a"], r["b"])}
        loci_summary_rows.append(dict(
            panel=name,
            people=len(people),
            measured_links=int(ls["measured"]),
            linked_pairs=len({tuple(sorted((a, b))) for a, b, _, _ in links}),
            loci_pairs=int(ls["pairs"]),
            loci_triples=int(ls["triples"]),
            loci_quartets=int(ls["quartets"]),
            junctions_2cm=int(ls.get("junctions", 0)),
            n_extended_intervals=int(ps["intervals"]),
            n_extended_participants=int(ps["with_extension"]),
            n_extended_pairs=int(ps["modern_pairs"]),
            norwich_intervals=len(nor_ivs),
            norwich_1hop_intervals=len(nor_1hop),
            norwich_2hop_intervals=len(nor_2hop),
            norwich_participants=len(nor_parts),
        ))
    write_tsv(out_dir / "loci_summary.tsv", list(loci_summary_rows[0].keys()), loci_summary_rows)

    # 2. Toolkit 3-person loci (joined with 3-way diploid check)
    tri_dip = read_tsv(src_out / "norwich_ancient_triples_diploid.tsv")
    dip_by_people = {}
    for r in tri_dip:
        if r["category"].startswith("toolkit_triple"):
            key = (int(r["chrom"]), tuple(sorted((r["person_a"], r["bridge_b"], r["person_c"]))))
            dip_by_people[key] = r

    triples_rows = []
    for r in tk["norwich_exploratory_8cm"]["loci"]:
        if int(r["size"]) < 3:
            continue
        ppl = tuple(sorted(json.loads(r["people"])))
        ch = int(r["chrom"])
        d = dip_by_people[(ch, ppl)]
        involves_norwich = int(bool(NORWICH_IDS & set(ppl)))
        triples_rows.append(dict(
            locus=r["locus"],
            involves_norwich=involves_norwich,
            chrom=ch,
            start_bp=int(r["start_bp"]),
            end_bp=int(r["end_bp"]),
            start_cm=r["start_cm"],
            end_cm=r["end_cm"],
            length_cm=f"{float(r['length_cm']):.2f}",
            people=",".join(ppl),
            sites=r["sites"],
            references=r["references"],
            n99=int(d["n99"]),
            c3_all=int(d["c3_all"]),
            tv_n99=int(d["tv_n99"]),
            c3_tv=int(d["c3_tv"]),
            llr_1v2_bridge=d["llr_1v2_bridge"],
            tv_llr_1v2_bridge=d["tv_llr_1v2_bridge"],
            longest_zero_conflict_cm=d["longest_zero_conflict_cm"],
        ))
    write_tsv(out_dir / "norwich_loci_triples.tsv", list(triples_rows[0].keys()), triples_rows)

    # 3. Monotone extensions into Norwich (joined with 4-way diploid check where 1-hop)
    dip_rows = read_tsv(src_out / "norwich_modern_diploid_overlaps.tsv")
    dip_by_key = {}
    for r in dip_rows:
        dip_by_key[(r["seed"], r["medieval"], r["norwich"])] = r

    ext_rows = []
    for pname in ("norwich_main_12cm", "norwich_exploratory_8cm"):
        for r in tk[pname]["placements_intervals"]:
            path_nodes = r["path"].split(">")
            if not (NORWICH_IDS & set(path_nodes)):
                continue
            hops = int(r["links"])
            # For 1-hop extensions, look up direct 4-way diploid score; for 2-hop, look up last step if scored
            prev_node = path_nodes[-2]
            dest_node = path_nodes[-1]
            d = dip_by_key.get((r["seed"], prev_node, dest_node))
            ext_rows.append(dict(
                panel=pname,
                seed=r["seed"],
                a=r["a"],
                b=r["b"],
                origin=r["origin"],
                destination=dest_node,
                hops=hops,
                path=r["path"],
                references=r["references"],
                chrom=int(r["chrom"]),
                start_cm=r["start_cm"],
                end_cm=r["end_cm"],
                length_cm=f"{Decimal(r['end_cm']) - Decimal(r['start_cm']):.2f}",
                diploid_n99=d["n99"] if d else "",
                diploid_c4=d["c4"] if d else "",
                diploid_c4_tv=d["c4_tv"] if d else "",
                diploid_llr_1v2=d["llr_1v2"] if d else "",
                diploid_llr_1vs=d["llr_1vs"] if d else "",
                diploid_tv_llr_1v2=d["tv_llr_1v2"] if d else "",
            ))
    ext_rows.sort(key=lambda x: (x["panel"], x["chrom"], float(x["start_cm"]), x["hops"], x["seed"], x["path"]))
    write_tsv(out_dir / "norwich_extensions.tsv", list(ext_rows[0].keys()), ext_rows)

    # 4. Paired 9,999-draw monotone matched-reassignment calibration
    cal_rows = eval_monotone_paired(panels_data, blocks, {k: tk[k]["calibrate"] for k in tk})
    write_tsv(out_dir / "monotone_calibration.tsv", list(cal_rows[0].keys()), cal_rows)

    # 5. Grouped diploid 4-way modern overlap summary
    dip_summary = summarize_diploid_overlaps(dip_rows)
    write_tsv(out_dir / "diploid_locus_summary.tsv", list(dip_summary[0].keys()), dip_summary)

    print("Audit complete. Loci summary:")
    for r in loci_summary_rows:
        print(" ", r)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    ap.add_argument("--src-out", type=Path, default=HERE / "outputs")
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    ap.add_argument("--work", type=Path, default=HERE / "work")
    args = ap.parse_args()
    run(args.tool, args.networks, args.src_out, args.out, args.work)


if __name__ == "__main__":
    main()
