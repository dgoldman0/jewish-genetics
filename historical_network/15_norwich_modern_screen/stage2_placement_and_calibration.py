#!/usr/bin/env python3
"""Stage 2 (local/reproducible):
Build candidate Norwich-direct-augmented panels strictly inside outputs/ (leaving released panels
unchanged), run official genetic-network-discovery (placements, calibrate with 9,999 draws on
both 10-block Study 11 blocks and 11-block [+Norwich] blocks, loci --junctions 2), verify Gate 2
baseline parity, and evaluate paired 9,999-draw matched-reassignment calibration for both monotone
reach and direct Norwich dual-carrier same-locus concordance.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict, deque
import csv
from decimal import Decimal
import hashlib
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
RELEASE_PANELS = REPO_ROOT / "network_registry/norwich_release/outputs/panels"
CAL_BLOCKS = REPO_ROOT / "historical_network/11_calibration/outputs/blocks.tsv"
BEHAR_LABELS = REPO_ROOT / "modern_placement/03_blind/outputs/labels.tsv"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"

DRAWS = 9999
SEED = 1348
LEVELS = [Decimal(x) for x in ("4", "5", "6", "7", "8", "10", "12")]
NORWICH_IDS = {"SB605.SG", "SB676.SG"}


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


def span_intersect(s1, s2, min_cm: Decimal):
    if s1[0] != s2[0]:
        return None
    bp1, bp2 = max(s1[1], s2[1]), min(s1[2], s2[2])
    cm1, cm2 = max(s1[3], s2[3]), min(s1[4], s2[4])
    if bp2 <= bp1 or (cm2 - cm1) < min_cm:
        return None
    return (s1[0], bp1, bp2, cm1, cm2)


def build_augmented_panel(base_path: Path, clean_entries: list[dict[str, str]], out_path: Path, name_suffix: str) -> None:
    """Append qualifying direct Norwich entries to a copy of the released panel without modifying prior records."""
    orig = [json.loads(ln) for ln in base_path.read_text(encoding="utf8").splitlines() if ln.strip()]
    header = dict(orig[0])
    assert header["kind"] == "panel"
    header["name"] = f"{header['name']} + {name_suffix}"
    # Keep deterministic section ordering: panel, person, link, participant, entry, proposal
    by_kind = defaultdict(list)
    for o in orig[1:]:
        by_kind[o["kind"]].append(o)

    existing_keys = {(e["seed"], e["origin"]) for e in by_kind["entry"]}
    added = []
    for r in clean_entries:
        k = (r["seed"], r["id"])
        assert k not in existing_keys, f"Duplicate entry {k}"
        added.append(dict(
            kind="entry",
            seed=r["seed"],
            a=r["a"],
            b=r["b"],
            origin=r["id"],
            span=[int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), str(r["start_cm"]), str(r["end_cm"])],
        ))
    all_entries = sorted(by_kind["entry"] + added, key=lambda e: (e["seed"], e["origin"], e["a"], e["b"]))
    out_records = [header] + by_kind["person"] + by_kind["link"] + by_kind["participant"] + all_entries + by_kind["proposal"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf8") as f:
        for rec in out_records:
            f.write(json.dumps(rec, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n")


def write_blocks_tsv(blocks: list[list[str]], dst: Path) -> Path:
    rows = [dict(block=f"{i:02d}", person=p) for i, g in enumerate(blocks) for p in g]
    write_tsv(dst, rows, ["block", "person"])
    return dst


def run_toolkit_suite(tool_dir: Path, panels: dict[str, Path], blocks_10: Path, blocks_11: Path, work_dir: Path) -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(tool_dir) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    results = {}
    for pname, ppath in panels.items():
        base = work_dir / f"tk_{pname}"
        if base.exists():
            shutil.rmtree(base)
        p_out = base / "placements"
        c10_out = base / "cal10"
        c11_out = base / "cal11"
        l_out = base / "loci"

        subprocess.run(
            [sys.executable, "-B", "-m", "genetic_network", "placements", str(ppath), "--out", str(p_out)],
            env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        for c_out, blk in ((c10_out, blocks_10), (c11_out, blocks_11)):
            subprocess.run(
                [
                    sys.executable, "-B", "-m", "genetic_network", "calibrate", str(ppath),
                    "--blocks", str(blk), "--draws", str(DRAWS), "--seed", str(SEED),
                    "--minima", *[str(m) for m in LEVELS], "--out", str(c_out),
                ],
                env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            )
        subprocess.run(
            [sys.executable, "-B", "-m", "genetic_network.loci", str(ppath), "--junctions", "2", "--out", str(l_out)],
            env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        results[pname] = dict(
            pl_summary=read_tsv(p_out / "summary.tsv")[0],
            pl_intervals=read_tsv(p_out / "intervals.tsv"),
            pl_participants=read_tsv(p_out / "participants.tsv"),
            cal10=read_tsv(c10_out / "sensitivity.tsv"),
            cal11=read_tsv(c11_out / "sensitivity.tsv"),
            loci_summary=read_tsv(l_out / "summary.tsv")[0],
        )
    return results


def eval_dual_carrier_calibration(panel_path: Path, blocks: list[list[str]], panel_tag: str, block_tag: str):
    """Exact 9,999-draw matched-reassignment dual-carrier same-locus quartet calibration (all + Norwich-involving)."""
    people, modern, reserved, entries, links, min_cm = load_panel(panel_path)
    bit = {p: 1 << i for i, p in enumerate(sorted(modern))}

    active_entries = [e for e in entries if e[3] not in reserved and (e[4][4] - e[4][3]) >= min_cm]
    active_links = [lk for lk in links if lk[0] not in reserved and lk[1] not in reserved]

    pair_spans = defaultdict(list)
    for a, b, ref, sp in active_links:
        pair_spans[tuple(sorted((a, b)))].append((sp, ref))

    by_seed = defaultdict(list)
    for e in active_entries:
        by_seed[e[0]].append(e)

    # Enumerate observed dual-carrier quartets (and separately those involving SB605.SG or SB676.SG)
    quartets = []
    for seed, elist in sorted(by_seed.items()):
        by_orig = {e[3]: e for e in elist}
        olist = sorted(by_orig.values(), key=lambda x: x[3])
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                pk = tuple(sorted((e1[3], e2[3])))
                if pk not in pair_spans:
                    continue
                s12 = span_intersect(e1[4], e2[4], min_cm)
                if s12 is None:
                    continue
                for lsp, ref in pair_spans[pk]:
                    ov = span_intersect(s12, lsp, min_cm)
                    if ov is not None:
                        quartets.append(dict(
                            panel=panel_tag, seed=seed, modern_a=e1[1], modern_b=e1[2],
                            medieval_a=pk[0], medieval_b=pk[1],
                            involves_norwich=int(bool(set(pk) & NORWICH_IDS)),
                            within_norwich=int(set(pk) == NORWICH_IDS),
                            link_ref=ref, chrom=ov[0],
                            start_bp=ov[1], end_bp=ov[2],
                            cm_start=str(ov[3]), cm_end=str(ov[4]),
                            overlap_cm=round(float(ov[4] - ov[3]), 4),
                        ))

    # Precompute pair overlap lookup under matched block permutations!
    # Under a permutation perm[orig] = assigned_historical_id, a seed with origins (o1, o2) hits a link
    # between (perm[o1], perm[o2]) if their span intersects that link by >= min_cm.
    # For speed, group all co-occurring origin pairs (o1, o2) across seeds and precompute their masks for every
    # possible assigned pair (a1, a2) in block_of(o1) x block_of(o2)!
    block_of = {p: bi for bi, g in enumerate(blocks) for p in g}
    seed_pairs = defaultdict(list)  # (o1, o2) -> list of (seed, a_bit|b_bit, span)
    for seed, elist in by_seed.items():
        by_orig = {e[3]: e for e in elist}
        olist = sorted(by_orig.values(), key=lambda x: x[3])
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                s12 = span_intersect(e1[4], e2[4], min_cm)
                if s12 is not None:
                    seed_pairs[(e1[3], e2[3])].append((seed, bit[e1[1]] | bit[e1[2]], s12))

    # Precompute for each active (o1, o2) and each possible assigned pair (a1, a2) (with a1 != a2):
    # (n_quartets, part_mask, n_norwich_quartets, norwich_part_mask)
    pair_cache = {}
    active_orig_pairs = list(seed_pairs.keys())
    for o1, o2 in active_orig_pairs:
        g1 = blocks[block_of[o1]] if o1 in block_of else [o1]
        g2 = blocks[block_of[o2]] if o2 in block_of else [o2]
        entries_12 = seed_pairs[(o1, o2)]
        for a1 in g1:
            for a2 in g2:
                if a1 == a2:
                    continue
                pk = tuple(sorted((a1, a2)))
                if pk not in pair_spans:
                    continue
                nq = 0
                pmask = 0
                for _, mb, s12 in entries_12:
                    for lsp, _ in pair_spans[pk]:
                        if span_intersect(s12, lsp, min_cm) is not None:
                            nq += 1
                            pmask |= mb
                if nq:
                    is_n = bool(set(pk) & NORWICH_IDS)
                    pair_cache[(o1, o2, a1, a2)] = (nq, pmask, nq if is_n else 0, pmask if is_n else 0)

    def eval_perm(mapping: dict[str, str]) -> tuple[int, int, int, int]:
        tot_q = 0
        tot_m = 0
        nor_q = 0
        nor_m = 0
        for o1, o2 in active_orig_pairs:
            a1 = mapping.get(o1, o1)
            a2 = mapping.get(o2, o2)
            val = pair_cache.get((o1, o2, a1, a2))
            if val:
                tot_q += val[0]
                tot_m |= val[1]
                nor_q += val[2]
                nor_m |= val[3]
        return tot_q, tot_m.bit_count(), nor_q, nor_m.bit_count()

    obs_tq, obs_tp, obs_nq, obs_np = eval_perm({})
    rng = Random(SEED)
    draws_tq, draws_tp, draws_nq, draws_np = [], [], [], []
    for _ in range(DRAWS):
        mp = {}
        for g in blocks:
            if len(g) > 1:
                sh = list(g)
                rng.shuffle(sh)
                for src, dst in zip(g, sh):
                    mp[src] = dst
        tq, tp, nq, np_ = eval_perm(mp)
        draws_tq.append(tq); draws_tp.append(tp); draws_nq.append(nq); draws_np.append(np_)

    def stat_row(scope: str, metric: str, obs: int, arr: list[int]) -> dict:
        exp = mean(arr)
        p_ge = (1 + sum(x >= obs for x in arr)) / (DRAWS + 1)
        return dict(
            panel=panel_tag, blocks=block_tag, scope=scope, metric=metric,
            observed=obs, expected=round(exp, 4), excess=round(obs - exp, 4),
            p_value=round(p_ge, 6), draws=DRAWS,
        )

    cal_rows = [
        stat_row("all_quartets", "quartets", obs_tq, draws_tq),
        stat_row("all_quartets", "participants", obs_tp, draws_tp),
        stat_row("norwich_quartets", "quartets", obs_nq, draws_nq),
        stat_row("norwich_quartets", "participants", obs_np, draws_np),
    ]
    return quartets, cal_rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    ap.add_argument("--work", type=Path, default=HERE / "work")
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    args = ap.parse_args()

    out = args.out
    work = args.work
    work.mkdir(parents=True, exist_ok=True)

    clean_entries = read_tsv(out / "norwich_direct_entries_clean.tsv")
    base_main = RELEASE_PANELS / "panel.jsonl"
    base_exp8 = RELEASE_PANELS / "exploratory.jsonl"

    aug_main = out / "norwich_main_12cm_direct.jsonl"
    aug_exp8 = out / "norwich_exploratory_8cm_direct.jsonl"
    build_augmented_panel(base_main, clean_entries, aug_main, "direct Norwich modern entries")
    build_augmented_panel(base_exp8, clean_entries, aug_exp8, "direct Norwich modern entries")

    blocks_10_list = [sorted(r["people"].split(",")) for r in read_tsv(CAL_BLOCKS)]
    # Study 11 blocks with Norwich fixed as singletons (satisfies calibrate completeness invariant without permuting Norwich)
    blocks_10_fixed_nor = blocks_10_list + [["SB605.SG"], ["SB676.SG"]]
    # Study 11 blocks plus one matched 1190 CE Norwich .SG permutation block [SB605.SG, SB676.SG]
    blocks_11_list = blocks_10_list + [["SB605.SG", "SB676.SG"]]
    b10_path = write_blocks_tsv(blocks_10_fixed_nor, work / "blocks_10_fixed_norwich.tsv")
    b11_path = write_blocks_tsv(blocks_11_list, work / "blocks_11_perm_norwich.tsv")

    panels = dict(
        norwich_main_12cm=base_main,
        norwich_main_12cm_direct=aug_main,
        norwich_exploratory_8cm=base_exp8,
        norwich_exploratory_8cm_direct=aug_exp8,
    )
    tk = run_toolkit_suite(args.tool, panels, b10_path, b11_path, work)

    # Gate 2: Exact baseline reproduction of Study 14 norwich_release placements!
    m_4 = int(tk["norwich_main_12cm"]["pl_summary"]["with_extension"])
    e_4 = int(tk["norwich_exploratory_8cm"]["pl_summary"]["with_extension"])
    assert m_4 == 135, f"Gate 2 mismatch on norwich_main_12cm: {m_4} != 135"
    assert e_4 == 222, f"Gate 2 mismatch on norwich_exploratory_8cm: {e_4} != 222"
    print(f"Gate 2 PASS: baseline placements reproduce Study 14 exactly (main={m_4}, exp8={e_4})", flush=True)

    # 1. Placement & calibration summary across all 4 panels
    pl_comp_rows = []
    cal_full_rows = []
    nor_ext_rows = []
    for pname in ("norwich_main_12cm", "norwich_main_12cm_direct", "norwich_exploratory_8cm", "norwich_exploratory_8cm_direct"):
        s = tk[pname]["pl_summary"]
        ivs = tk[pname]["pl_intervals"]
        c10_4 = next(r for r in tk[pname]["cal10"] if r["minimum_cm"] == "4")
        c11_4 = next(r for r in tk[pname]["cal11"] if r["minimum_cm"] == "4")
        from_nor = [r for r in ivs if r["origin"] in NORWICH_IDS]
        to_nor = [r for r in ivs if r["destination"] in NORWICH_IDS]
        from_nor_parts = {p for r in from_nor for p in (r["a"], r["b"])}
        to_nor_parts = {p for r in to_nor for p in (r["a"], r["b"])}
        pl_comp_rows.append(dict(
            panel=pname,
            registered=s["registered"],
            with_entry=s["with_entry"],
            with_extension=s["with_extension"],
            extension_intervals=s["intervals"],
            intervals_from_norwich=len(from_nor),
            participants_from_norwich=len(from_nor_parts),
            intervals_to_norwich=len(to_nor),
            participants_to_norwich=len(to_nor_parts),
            cal10_obs_4cm=c10_4["participants"], cal10_exp_4cm=c10_4["expected"], cal10_p_4cm=c10_4["upper_tail"],
            cal11_obs_4cm=c11_4["participants"], cal11_exp_4cm=c11_4["expected"], cal11_p_4cm=c11_4["upper_tail"],
            loci_pairs=tk[pname]["loci_summary"]["pairs"],
            loci_triples=tk[pname]["loci_summary"]["triples"],
        ))
        for blk_tag, cal_tbl in (("blocks_10", tk[pname]["cal10"]), ("blocks_11", tk[pname]["cal11"])):
            for r in cal_tbl:
                cal_full_rows.append(dict(panel=pname, blocks=blk_tag, **r))
        for r in from_nor:
            nor_ext_rows.append(dict(panel=pname, **r))

    # 2. Dual-carrier same-locus quartet calibration (10-block and 11-block) on both direct-augmented panels + baselines!
    all_dc_quartets = []
    all_dc_cal = []
    for pname in ("norwich_main_12cm", "norwich_main_12cm_direct", "norwich_exploratory_8cm", "norwich_exploratory_8cm_direct"):
        for blk_tag, blist in (("blocks_10", blocks_10_list), ("blocks_11", blocks_11_list)):
            q_rows, c_rows = eval_dual_carrier_calibration(panels[pname], blist, pname, blk_tag)
            if blk_tag == "blocks_11" and pname.endswith("_direct"):
                all_dc_quartets.extend(r for r in q_rows if r["involves_norwich"] == 1)
            all_dc_cal.extend(c_rows)

    # 3. Participant reach Venn breakdown (direct Norwich vs indirect Erfurt/Tarrega->Norwich vs both)
    behar_labels = read_tsv(BEHAR_LABELS)

    def cohort_of(code: str) -> str:
        return "Bray_Ashkenazi" if code.startswith("B") else behar_labels[int(code[1:])]["broad"]

    direct_by_target = {
        "SB605.SG": {p for r in clean_entries if r["id"] == "SB605.SG" for p in (r["a"], r["b"])},
        "SB676.SG": {p for r in clean_entries if r["id"] == "SB676.SG" for p in (r["a"], r["b"])},
    }
    direct_by_target["ALL"] = direct_by_target["SB605.SG"] | direct_by_target["SB676.SG"]

    reach_rows = []
    for pname in ("norwich_main_12cm", "norwich_exploratory_8cm"):
        ivs = tk[pname]["pl_intervals"]
        ind_by_target = {
            "SB605.SG": {p for r in ivs if r["destination"] == "SB605.SG" for p in (r["a"], r["b"])},
            "SB676.SG": {p for r in ivs if r["destination"] == "SB676.SG" for p in (r["a"], r["b"])},
        }
        ind_by_target["ALL"] = ind_by_target["SB605.SG"] | ind_by_target["SB676.SG"]
        for tgt in ("SB605.SG", "SB676.SG", "ALL"):
            d_set = direct_by_target[tgt]
            i_set = ind_by_target[tgt]
            u_set = d_set | i_set
            b_set = d_set & i_set
            reach_rows.append(dict(
                panel=pname, target=tgt,
                direct_participants=len(d_set),
                direct_bray=sum(1 for p in d_set if p.startswith("B")),
                direct_behar=sum(1 for p in d_set if p.startswith("A")),
                indirect_via_erfurt_tarrega=len(i_set),
                both_direct_and_indirect=len(b_set),
                direct_only_new=len(d_set - i_set),
                indirect_only=len(i_set - d_set),
                union_participants_connected_to_norwich=len(u_set),
                union_bray=sum(1 for p in u_set if p.startswith("B")),
                union_behar=sum(1 for p in u_set if p.startswith("A")),
            ))

    write_tsv(out / "placement_comparison.tsv", pl_comp_rows)
    write_tsv(out / "monotone_calibration_direct.tsv", cal_full_rows)
    write_tsv(out / "norwich_direct_extensions.tsv", nor_ext_rows,
              list(nor_ext_rows[0].keys()) if nor_ext_rows else ["panel", "a", "b", "seed", "origin", "destination", "path"])
    write_tsv(out / "dual_carrier_norwich_quartets.tsv", all_dc_quartets,
              list(all_dc_quartets[0].keys()) if all_dc_quartets else ["panel", "seed", "medieval_a", "medieval_b"])
    write_tsv(out / "dual_carrier_calibration.tsv", all_dc_cal)
    write_tsv(out / "norwich_participant_reach.tsv", reach_rows)

    # Record inputs.tsv provenance manifest
    inp_rows = []
    for label, p in [
        ("study/DESIGN.md", HERE / "DESIGN.md"),
        ("norwich_release/panel.jsonl", base_main),
        ("norwich_release/exploratory.jsonl", base_exp8),
        ("11_calibration/blocks.tsv", CAL_BLOCKS),
        ("03_blind/labels.tsv", BEHAR_LABELS),
        ("08_single_seed/entries.tsv", REPO_ROOT / "modern_placement/08_single_seed/outputs/entries.tsv"),
        ("08_single_seed/modern_lock.tsv", REPO_ROOT / "modern_placement/08_single_seed/outputs/modern_lock.tsv"),
        ("08_single_seed/historical_lock.tsv", REPO_ROOT / "modern_placement/08_single_seed/outputs/historical_lock.tsv"),
        ("14_norwich_network/added_norwich_segments.tsv", REPO_ROOT / "historical_network/14_norwich_network/outputs/added_norwich_segments.tsv"),
    ]:
        inp_rows.append(dict(source=label, bytes=p.stat().st_size, sha256=sha256_file(p)))
    write_tsv(out / "inputs.tsv", inp_rows)

    print("Stage 2 complete:", flush=True)
    for r in pl_comp_rows:
        print(f"  {r['panel']:30s}: with_entry={r['with_entry']} with_ext={r['with_extension']} "
              f"(from_nor={r['participants_from_norwich']}, to_nor={r['participants_to_norwich']}) | "
              f"cal10_p={r['cal10_p_4cm']} cal11_p={r['cal11_p_4cm']}", flush=True)
    for r in all_dc_cal:
        if r["panel"].endswith("_direct") and r["scope"] == "norwich_quartets":
            print(f"  DC [{r['panel']}/{r['blocks']}] {r['metric']:12s}: obs={r['observed']} exp={r['expected']} p={r['p_value']}", flush=True)


if __name__ == "__main__":
    main()
