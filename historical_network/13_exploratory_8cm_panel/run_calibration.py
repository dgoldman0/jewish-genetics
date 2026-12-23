#!/usr/bin/env python3
"""
Run toolkit placement/calibration/loci audits (genetic-network-discovery) plus
paired matched-reassignment calibrations for monotone single-hop, undirected
single-hop, and dual-carrier same-locus concordance across:
  - main (139 links, 70 pairs)
  - exploratory_base (144 links, 74 pairs)
  - exploratory_8cm (254 links, 122 pairs: adds 110 calibrated medieval 8-12 cM segments)

Reproduces Study 11 and Study 14 baselines as Gate 1 before evaluating paired
incremental gains across 9,999 matched reassignments (Study 11 blocks, seed 1348).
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
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

DRAWS = 9999
SEED = 1348
MONOTONE_LEVELS = [Decimal(x) for x in ("4", "5", "6", "7", "8", "10", "12")]
UNDIRECTED_LEVELS = [Decimal(x) for x in ("4", "6", "7", "8", "10", "12")]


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
    """Invoke genetic-network-discovery placements, calibrate, and loci --junctions 2 directly."""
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
            placements_intervals=read_tsv(p_out / "intervals.tsv"),
            placements_participants=read_tsv(p_out / "participants.tsv"),
            calibrate=read_tsv(c_out / "sensitivity.tsv"),
            loci=read_tsv(l_out / "loci.tsv"),
            junctions=read_tsv(l_out / "junctions.tsv") if (l_out / "junctions.tsv").exists() else [],
            loci_summary=read_tsv(l_out / "summary.tsv")[0],
        )
    return results


def eval_monotone_paired(panels_data: dict, blocks: list[list[str]], toolkit_cal: dict) -> list[dict]:
    """Paired monotone reassignment across main, exploratory_base, and exploratory_8cm (exact match to toolkit)."""
    # Verify shared participants & entries
    modern = sorted(panels_data["main"][1])
    bit = {p: 1 << i for i, p in enumerate(modern)}
    assigned = [(o, a) for g in blocks for o in g for a in g]
    idx_map = {k: i for i, k in enumerate(assigned)}

    masks_by_panel = {}
    for pname in ("main", "exploratory_base", "exploratory_8cm"):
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
        for o, a in assigned:
            hits = {m: 0 for m in MONOTONE_LEVELS}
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
                    for nxt, lsp, _ in adj[cur]:
                        if nxt in path:
                            continue
                        common = span_intersect(sp, lsp, min_cm)
                        if common is not None:
                            todo.append((nxt, common, (*path, nxt)))
            for m in MONOTONE_LEVELS:
                pmasks[m].append(hits[m])
        masks_by_panel[pname] = pmasks

    rng = Random(SEED)
    draws = defaultdict(list)
    for d in range(DRAWS + 1):
        order = []
        for g in blocks:
            sh = list(g)
            if d:
                rng.shuffle(sh)
            order.extend(idx_map[k] for k in zip(g, sh))
        for pname in ("main", "exploratory_base", "exploratory_8cm"):
            for m in MONOTONE_LEVELS:
                val = 0
                ml = masks_by_panel[pname][m]
                for i in order:
                    val |= ml[i]
                draws[(pname, m)].append(val.bit_count())
        for m in MONOTONE_LEVELS:
            draws[("gain_8cm_vs_main", m)].append(
                draws[("exploratory_8cm", m)][-1] - draws[("main", m)][-1]
            )
            draws[("gain_8cm_vs_exp_base", m)].append(
                draws[("exploratory_8cm", m)][-1] - draws[("exploratory_base", m)][-1]
            )

    # Gate 1: Verify exact agreement with genetic_network calibrate on all 3 panels!
    for pname in ("main", "exploratory_base", "exploratory_8cm"):
        tk_by_m = {Decimal(r["minimum_cm"]): r for r in toolkit_cal[pname]}
        for m in MONOTONE_LEVELS:
            obs, *null = draws[(pname, m)]
            null_s = sorted(null)
            ge = sum(x >= obs for x in null_s)
            tk = tk_by_m[m]
            assert int(tk["participants"]) == obs, f"Monotone obs mismatch {pname} {m}: {tk['participants']} vs {obs}"
            assert tk["expected"] == f"{mean(null_s):.4f}", f"Monotone expected mismatch {pname} {m}: {tk['expected']} vs {mean(null_s):.4f}"
            assert int(tk["as_large"]) == ge, f"Monotone tail mismatch {pname} {m}: {tk['as_large']} vs {ge}"

    # Verify Study 11 pinned baseline values
    m4_obs, *m4_null = draws[("main", Decimal("4"))]
    assert m4_obs == 122 and sum(x >= 122 for x in m4_null) == 2253, "Gate 1 Study 11 main baseline failed"
    eb4_obs, *_ = draws[("exploratory_base", Decimal("4"))]
    assert eb4_obs == 125, "Gate 1 Study 11 exploratory_base baseline failed"

    out_rows = []
    for scenario in ("main", "exploratory_base", "exploratory_8cm", "gain_8cm_vs_main", "gain_8cm_vs_exp_base"):
        for m in MONOTONE_LEVELS:
            obs, *null = draws[(scenario, m)]
            null_s = sorted(null)
            ge = sum(x >= obs for x in null_s)
            out_rows.append(dict(
                scenario=scenario,
                minimum_cm=str(m),
                participants=obs,
                draws=DRAWS,
                expected=f"{mean(null_s):.4f}",
                p025=null_s[(DRAWS - 1) // 40],
                p975=null_s[(39 * DRAWS - 1) // 40],
                as_large=ge,
                upper_tail=f"{(1 + ge) / (1 + DRAWS):.4f}",
            ))
    return out_rows


def eval_undirected_paired(panels_data: dict, blocks: list[list[str]]) -> list[dict]:
    """Paired undirected single-hop reassignment (full + holdout I14903.AG), verifying Study 14 Gate 1."""
    modern = sorted(panels_data["main"][1])
    bit = {p: 1 << i for i, p in enumerate(modern)}
    rows = []

    for label, exclude in (("full", set()), ("holdout_I14903", {"I14903.AG"})):
        sub_blocks = [[p for p in g if p not in exclude] for g in blocks]
        sub_blocks = [g for g in sub_blocks if g]

        masks_by_panel = {}
        obs_by_panel = {}
        for pname in ("main", "exploratory_8cm"):
            _, _, reserved, entries, links, min_cm = panels_data[pname]
            adj = defaultdict(list)
            for a, b, _, sp in links:
                if a in reserved or b in reserved or a in exclude or b in exclude:
                    continue
                adj[a].append((b, sp))
                adj[b].append((a, sp))
            ebo = defaultdict(list)
            for e in entries:
                if e[3] not in reserved and e[3] not in exclude and (e[4][4] - e[4][3]) >= min_cm:
                    ebo[e[3]].append(e)

            masks = {m: {} for m in UNDIRECTED_LEVELS}
            obs_best = defaultdict(lambda: Decimal(0))
            for g in sub_blocks:
                for o in g:
                    for a in g:
                        hits = {m: 0 for m in UNDIRECTED_LEVELS}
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
                                    if o == a:
                                        if ln > obs_best[ma]:
                                            obs_best[ma] = ln
                                        if ln > obs_best[mb]:
                                            obs_best[mb] = ln
                                    for m in UNDIRECTED_LEVELS:
                                        if ln < m:
                                            break
                                        hits[m] |= bit[ma] | bit[mb]
                                for nxt, lsp in adj[cur]:
                                    if nxt in path:
                                        continue
                                    common = span_intersect(sp, lsp, min_cm)
                                    if common is not None:
                                        todo.append((nxt, common, (*path, nxt)))
                        for m in UNDIRECTED_LEVELS:
                            masks[m][o, a] = hits[m]
            masks_by_panel[pname] = masks
            obs_by_panel[pname] = {m: sum(v >= m for v in obs_best.values()) for m in UNDIRECTED_LEVELS}

        rng = Random(SEED)
        nulls = defaultdict(list)
        for _ in range(DRAWS):
            pairs = []
            for g in sub_blocks:
                sh = list(g)
                rng.shuffle(sh)
                pairs.extend(zip(g, sh))
            for m in UNDIRECTED_LEVELS:
                vm = 0
                ve = 0
                mm = masks_by_panel["main"][m]
                me = masks_by_panel["exploratory_8cm"][m]
                for k in pairs:
                    vm |= mm[k]
                    ve |= me[k]
                cm = vm.bit_count()
                ce = ve.bit_count()
                nulls[("main", m)].append(cm)
                nulls[("exploratory_8cm", m)].append(ce)
                nulls[("gain_8cm_vs_main", m)].append(ce - cm)

        # Gate 1: Verify Study 14 exact reproduction on main!
        if label == "full":
            assert obs_by_panel["main"][Decimal("4")] == 192, "Gate 1 Study 14 undirected obs mismatch"
            ge4 = sum(x >= 192 for x in nulls[("main", Decimal("4"))])
            assert f"{(1 + ge4) / (1 + DRAWS):.4f}" == "0.0445", f"Gate 1 Study 14 undirected p mismatch: {ge4}"

        for arm in ("main", "exploratory_8cm", "gain_8cm_vs_main"):
            for m in UNDIRECTED_LEVELS:
                obs = (
                    obs_by_panel["exploratory_8cm"][m] - obs_by_panel["main"][m]
                    if arm == "gain_8cm_vs_main"
                    else obs_by_panel[arm][m]
                )
                arr = sorted(nulls[(arm, m)])
                ge = sum(x >= obs for x in arr)
                rows.append(dict(
                    arm=arm,
                    holdout=label,
                    excluded=",".join(sorted(exclude)) if exclude else "none",
                    minimum_cm=str(m),
                    participants=obs,
                    draws=DRAWS,
                    expected=f"{mean(arr):.4f}",
                    p025=arr[(DRAWS - 1) // 40],
                    p975=arr[(39 * DRAWS - 1) // 40],
                    as_large=ge,
                    upper_tail=f"{(1 + ge) / (1 + DRAWS):.4f}",
                ))
    return rows


def eval_dual_carrier_paired(panels_data: dict, blocks: list[list[str]]) -> tuple[list[dict], list[dict]]:
    """Enumerate all exploratory_8cm dual-carrier quartets and run paired 9,999-draw calibration."""
    block_of = {p: (i, len(g)) for i, g in enumerate(blocks) for p in g}

    def build_pair_spans(pname: str):
        _, _, reserved, _, links, _ = panels_data[pname]
        ps = defaultdict(list)
        for a, b, ref, sp in links:
            if a in reserved or b in reserved:
                continue
            ps[tuple(sorted((a, b)))].append((sp, ref))
        return ps

    ps_main = build_pair_spans("main")
    ps_exp_base = build_pair_spans("exploratory_base")
    ps_exp8 = build_pair_spans("exploratory_8cm")
    main_refs = {ref for v in ps_main.values() for _, ref in v}
    exp_base_refs = {ref for v in ps_exp_base.values() for _, ref in v}

    _, _, reserved, entries, _, min_cm = panels_data["exploratory_8cm"]
    active_entries = [e for e in entries if e[3] not in reserved and (e[4][4] - e[4][3]) >= min_cm]
    by_seed = defaultdict(list)
    for e in active_entries:
        by_seed[e[0]].append(e)

    # Enumerate all concordant quartets in exploratory_8cm (and tag source_tier!)
    trios_rows = []
    for seed, elist in sorted(by_seed.items()):
        by_orig = {e[3]: e for e in elist}
        olist = sorted(by_orig.values(), key=lambda x: x[3])
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                pk = tuple(sorted((e1[3], e2[3])))
                if pk not in ps_exp8:
                    continue
                s12 = span_intersect(e1[4], e2[4], min_cm)
                if s12 is None:
                    continue
                for lsp, ref in ps_exp8[pk]:
                    ov = span_intersect(s12, lsp, min_cm)
                    if ov is not None:
                        b1, sz1 = block_of[e1[3]]
                        b2, sz2 = block_of[e2[3]]
                        tier = (
                            "main_12cm" if ref in main_refs
                            else ("exploratory_base_6to12cm" if ref in exp_base_refs else "added_8cm")
                        )
                        trios_rows.append(dict(
                            seed=seed,
                            modern_a=e1[1],
                            modern_b=e1[2],
                            medieval_a=e1[3],
                            medieval_b=e2[3],
                            block_a=b1,
                            block_a_size=sz1,
                            block_b=b2,
                            block_b_size=sz2,
                            both_movable=int(sz1 >= 2 and sz2 >= 2),
                            chrom=ov[0],
                            bp_start=ov[1],
                            bp_end=ov[2],
                            cm_start=f"{ov[3]:.4f}",
                            cm_end=f"{ov[4]:.4f}",
                            overlap_cm=f"{ov[4] - ov[3]:.4f}",
                            link_cm=f"{lsp[4] - lsp[3]:.4f}",
                            locus_bin=f"chr{ov[0]}:{int(ov[3] // 10) * 10}",
                            ref=ref,
                            source_tier=tier,
                        ))

    # Gate 1: Verify exact 16 main_12cm quartets across 9 loci and 23 participants
    main_trios = [r for r in trios_rows if r["source_tier"] == "main_12cm"]
    assert len(main_trios) == 16, f"Gate 1 expected 16 main trios, got {len(main_trios)}"
    assert len({r["locus_bin"] for r in main_trios}) == 9, "Gate 1 expected 9 main loci"
    assert len({x for r in main_trios for x in (r["modern_a"], r["modern_b"])}) == 23, "Gate 1 expected 23 main participants"

    scenarios = [
        ("any_chrom_control", set(), False, Decimal("4"), False),
        ("full_4cm", set(), False, Decimal("4"), True),
        ("full_8cm", set(), False, Decimal("8"), True),
        ("movable_4cm", set(), True, Decimal("4"), True),
        ("movable_8cm", set(), True, Decimal("8"), True),
        ("holdout_I14903_all", {"I14903.AG"}, False, Decimal("4"), True),
        ("holdout_I14903_movable", {"I14903.AG"}, True, Decimal("4"), True),
        ("holdout_I14741_movable", {"I14741.AG.TW"}, True, Decimal("4"), True),
        ("holdout_I13863_movable", {"I13863.AG.TW"}, True, Decimal("4"), True),
        ("holdout_I14850_movable", {"I14850.AG"}, True, Decimal("4"), True),
        ("holdout_I14903_I14741_all", {"I14903.AG", "I14741.AG.TW"}, False, Decimal("4"), True),
    ]

    sens_rows = []
    for name, exclude, movable_only, threshold_cm, require_overlap in scenarios:
        sub_blocks = [[p for p in g if p not in exclude] for g in blocks]
        sub_blocks = [g for g in sub_blocks if g]
        multi = []
        for seed, elist in by_seed.items():
            origins = {
                e[3]: e for e in elist
                if e[3] not in exclude and (not movable_only or block_of[e[3]][1] >= 2)
            }
            if len(origins) >= 2:
                multi.append((seed, list(origins.values())))

        def score(mapping, pair_spans):
            pair_hits = 0
            loci = set()
            parts = set()
            for _, elist in multi:
                for i in range(len(elist)):
                    for j in range(i + 1, len(elist)):
                        e1, e2 = elist[i], elist[j]
                        a1, a2 = mapping[e1[3]], mapping[e2[3]]
                        if a1 == a2:
                            continue
                        pk = tuple(sorted((a1, a2)))
                        lks = pair_spans.get(pk)
                        if not lks:
                            continue
                        if not require_overlap:
                            pair_hits += 1
                            loci.add((e1[4][0], int(e1[4][3] // 10)))
                            parts.add(e1[1]); parts.add(e1[2])
                            continue
                        s12 = span_intersect(e1[4], e2[4], threshold_cm)
                        if s12 is None:
                            continue
                        for lsp, _ in lks:
                            ov = span_intersect(s12, lsp, threshold_cm)
                            if ov is not None:
                                pair_hits += 1
                                loci.add((ov[0], int(ov[3] // 10)))
                                parts.add(e1[1]); parts.add(e1[2])
                                break
            return pair_hits, len(loci), len(parts)

        ident = {p: p for g in sub_blocks for p in g}
        obs_m = score(ident, ps_main)
        obs_e = score(ident, ps_exp8)
        obs_d = (obs_e[0] - obs_m[0], obs_e[1] - obs_m[1], obs_e[2] - obs_m[2])

        rng = Random(SEED)
        nulls = {arm: ([], [], []) for arm in ("main", "exploratory_8cm", "gain_8cm_vs_main")}
        for _ in range(DRAWS):
            m = {}
            for g in sub_blocks:
                sh = list(g)
                rng.shuffle(sh)
                for o, a in zip(g, sh):
                    m[o] = a
            sm = score(m, ps_main)
            se = score(m, ps_exp8)
            sd = (se[0] - sm[0], se[1] - sm[1], se[2] - sm[2])
            for arm, tup in (("main", sm), ("exploratory_8cm", se), ("gain_8cm_vs_main", sd)):
                nulls[arm][0].append(tup[0])
                nulls[arm][1].append(tup[1])
                nulls[arm][2].append(tup[2])

        # Gate 1: Verify Study 14 exact main full_4cm p = 0.0002!
        if name == "full_4cm":
            assert obs_m == (16, 9, 23), f"Gate 1 Study 14 dual-carrier obs mismatch: {obs_m}"
            ge_t = sum(x >= 16 for x in nulls["main"][0])
            assert f"{(1 + ge_t) / (1 + DRAWS):.4f}" == "0.0002", f"Gate 1 Study 14 dual-carrier p mismatch: {ge_t}"

        def tail(arr, val):
            ge = sum(x >= val for x in arr)
            return ge, (1 + ge) / (1 + DRAWS)

        for arm, obs in (("main", obs_m), ("exploratory_8cm", obs_e), ("gain_8cm_vs_main", obs_d)):
            nt, nl, np_ = nulls[arm]
            ge_t, p_t = tail(nt, obs[0])
            ge_l, p_l = tail(nl, obs[1])
            ge_p, p_p = tail(np_, obs[2])
            sens_rows.append(dict(
                arm=arm,
                scenario=name,
                excluded=",".join(sorted(exclude)) if exclude else "none",
                movable_only=int(movable_only),
                min_cm=str(threshold_cm) if require_overlap else "any_chrom",
                obs_trios=obs[0],
                null_trios_mean=f"{mean(nt):.4f}",
                null_trios_max=max(nt),
                trios_ge=ge_t,
                trios_p=f"{p_t:.4f}",
                obs_loci=obs[1],
                null_loci_mean=f"{mean(nl):.4f}",
                null_loci_max=max(nl),
                loci_ge=ge_l,
                loci_p=f"{p_l:.4f}",
                obs_participants=obs[2],
                null_participants_mean=f"{mean(np_):.4f}",
                null_participants_max=max(np_),
                participants_ge=ge_p,
                participants_p=f"{p_p:.4f}",
                draws=DRAWS,
                seed=SEED,
            ))
    return trios_rows, sens_rows


def summarize_loci_and_extensions(toolkit_res: dict, out_dir: Path) -> None:
    loci_rows = []
    for pname in ("main", "exploratory_base", "exploratory_8cm"):
        res = toolkit_res[pname]
        ls = res["loci_summary"]
        loci_rows.append(dict(
            panel=pname,
            measured_links=int(ls["measured"]),
            loci_pairs=int(ls["pairs"]),
            loci_triples=int(ls["triples"]),
            loci_quartets=int(ls["quartets"]),
            junctions_2cm=int(ls["junctions"]),
            recurrences=int(ls["recurrences"]),
            n_extended_intervals=len(res["placements_intervals"]),
            n_extended_participants=len({x for r in res["placements_intervals"] for x in (r["a"], r["b"])}),
            n_extended_pairs=len({tuple(sorted((r["a"], r["b"]))) for r in res["placements_intervals"]}),
        ))
    write_tsv(out_dir / "loci_summary.tsv", list(loci_rows[0].keys()), loci_rows)

    # Identify every new monotone interval & newly reached participant vs exploratory_base and main
    main_ivs = {
        (r["a"], r["b"], r["seed"], r["origin"], r["destination"], r["path"], r["references"])
        for r in toolkit_res["main"]["placements_intervals"]
    }
    base_ivs = {
        (r["a"], r["b"], r["seed"], r["origin"], r["destination"], r["path"], r["references"])
        for r in toolkit_res["exploratory_base"]["placements_intervals"]
    }
    main_parts = {x for r in toolkit_res["main"]["placements_intervals"] for x in (r["a"], r["b"])}
    base_parts = {x for r in toolkit_res["exploratory_base"]["placements_intervals"] for x in (r["a"], r["b"])}

    new_iv_rows = []
    for r in toolkit_res["exploratory_8cm"]["placements_intervals"]:
        key = (r["a"], r["b"], r["seed"], r["origin"], r["destination"], r["path"], r["references"])
        if key not in base_ivs:
            new_iv_rows.append(dict(
                **r,
                new_vs_main=int(key not in main_ivs),
                new_participant_a_vs_base=int(r["a"] not in base_parts),
                new_participant_b_vs_base=int(r["b"] not in base_parts),
                new_participant_a_vs_main=int(r["a"] not in main_parts),
                new_participant_b_vs_main=int(r["b"] not in main_parts),
            ))
    if new_iv_rows:
        write_tsv(out_dir / "new_monotone_extensions.tsv", list(new_iv_rows[0].keys()), new_iv_rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    ap.add_argument("--blocks", type=Path, default=CAL_OUT / "blocks.tsv")
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    ap.add_argument("--work", type=Path, default=HERE / "work")
    args = ap.parse_args()

    panels = {
        "main": args.networks / "jewish.jsonl",
        "exploratory_base": args.networks / "alternatives" / "jewish-exploratory.jsonl",
        "exploratory_8cm": args.out / "exploratory_8cm.jsonl",
    }
    for name, p in panels.items():
        if not p.is_file():
            raise FileNotFoundError(f"Missing panel {name}: {p}")

    blocks = load_blocks(args.blocks)
    args.work.mkdir(parents=True, exist_ok=True)
    blocks_long = write_toolkit_blocks(blocks, args.work / "toolkit_blocks.tsv")

    print("1/4 Running genetic-network-discovery placements, calibrate, and loci across 3 panels...", flush=True)
    toolkit_res = run_toolkit_suite(args.tool, panels, blocks_long, args.work)
    summarize_loci_and_extensions(toolkit_res, args.out)

    panels_data = {name: load_panel(p) for name, p in panels.items()}

    print("2/4 Running paired monotone single-hop calibration & Gate 1 verification...", flush=True)
    mono_rows = eval_monotone_paired(panels_data, blocks, {k: v["calibrate"] for k, v in toolkit_res.items()})
    write_tsv(args.out / "monotone_calibration.tsv", list(mono_rows[0].keys()), mono_rows)

    print("3/4 Running paired undirected single-hop calibration (full + holdout I14903)...", flush=True)
    undir_rows = eval_undirected_paired(panels_data, blocks)
    write_tsv(args.out / "undirected_calibration.tsv", list(undir_rows[0].keys()), undir_rows)

    print("4/4 Running paired dual-carrier same-locus concordance & 11-scenario sensitivity...", flush=True)
    trios_rows, sens_rows = eval_dual_carrier_paired(panels_data, blocks)
    write_tsv(args.out / "dual_carrier_trios.tsv", list(trios_rows[0].keys()), trios_rows)
    write_tsv(args.out / "dual_carrier_sensitivity.tsv", list(sens_rows[0].keys()), sens_rows)

    # Concise console report
    print("\n=== TOOLKIT LOCI & MONOTONE PLACEMENT SUMMARY ===")
    for r in read_tsv(args.out / "loci_summary.tsv"):
        print(f"  {r['panel']:18s}: intervals={r['n_extended_intervals']:>3s}, participants={r['n_extended_participants']:>3s}, "
              f"pairs={r['n_extended_pairs']:>3s} | measured={r['measured_links']:>3s}, triples={r['loci_triples']}, quartets={r['loci_quartets']}, junctions={r['junctions_2cm']}")

    print("\n=== MONOTONE CALIBRATION (4 cM and 8 cM) ===")
    for r in mono_rows:
        if r["minimum_cm"] in ("4", "6", "8", "12"):
            print(f"  {r['scenario']:22s} min={r['minimum_cm']:>2s} cM: obs={r['participants']:>3d}, null={r['expected']} ({r['p025']}-{r['p975']}), p={r['upper_tail']}")

    print("\n=== UNDIRECTED CALIBRATION (4 cM and 8 cM) ===")
    for r in undir_rows:
        if r["minimum_cm"] in ("4", "7", "8"):
            print(f"  {r['arm']:18s} {r['holdout']:14s} min={r['minimum_cm']:>2s} cM: obs={r['participants']:>3d}, null={r['expected']} ({r['p025']}-{r['p975']}), p={r['upper_tail']}")

    print("\n=== DUAL-CARRIER CONCORDANCE SUMMARY ===")
    added_trios = [r for r in trios_rows if r["source_tier"] != "main_12cm"]
    print(f"  Total dual-carrier quartets in exploratory_8cm: {len(trios_rows)} (main_12cm: 16, newly added: {len(added_trios)})")
    for r in sens_rows:
        if r["scenario"] in ("any_chrom_control", "full_4cm", "full_8cm", "movable_4cm", "holdout_I14903_all", "holdout_I14903_movable"):
            print(f"  {r['arm']:17s} {r['scenario']:23s}: trios={r['obs_trios']:>2d} ({r['null_trios_mean']}, p={r['trios_p']}) | "
                  f"loci={r['obs_loci']:>2d} ({r['null_loci_mean']}, p={r['loci_p']}) | "
                  f"parts={r['obs_participants']:>2d} ({r['null_participants_mean']}, p={r['participants_p']})")


if __name__ == "__main__":
    main()
