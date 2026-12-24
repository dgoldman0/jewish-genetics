#!/usr/bin/env python3
"""Stage 2 (local/reproducible):
1. Verify Gate 3 parity on Study 15's 2-Norwich direct-augmented candidate panels
   (141 main_12cm / 231 exploratory_8cm monotone participants; 46 Norwich dual-carrier quartets).
2. Build local 3-Norwich-root direct-augmented candidate panels strictly inside outputs/
   (leaving released panels and Study 17 candidate panels unchanged).
3. Run official genetic-network-discovery (placements, calibrate with 9,999 draws and seed 1348
   on both 10-block fixed-Norwich and 11-block [SB604.SG, SB605.SG, SB676.SG], loci --junctions 2).
4. Evaluate exact 9,999-draw matched-reassignment dual-carrier same-locus quartet calibration
   (all_quartets, norwich_quartets, sb604_quartets) and 3-Norwich direct vs indirect participant reach.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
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
S15_OUT = REPO_ROOT / "historical_network/15_norwich_modern_screen/outputs"
S17_OUT = REPO_ROOT / "historical_network/17_sb604_19panel_screen/outputs"
CAL_BLOCKS = REPO_ROOT / "historical_network/11_calibration/outputs/blocks.tsv"
BEHAR_LABELS = REPO_ROOT / "modern_placement/03_blind/outputs/labels.tsv"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"

DRAWS = 9999
SEED = 1348
LEVELS = [Decimal(x) for x in ("4", "5", "6", "7", "8", "10", "12")]
NORWICH_2 = {"SB605.SG", "SB676.SG"}
NORWICH_3 = {"SB604.SG", "SB605.SG", "SB676.SG"}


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
    """Append qualifying direct 3-Norwich entries to a copy of the Study 17 candidate panel."""
    orig = [json.loads(ln) for ln in base_path.read_text(encoding="utf8").splitlines() if ln.strip()]
    header = dict(orig[0])
    assert header["kind"] == "panel"
    header["name"] = f"{header['name']} + {name_suffix}"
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


def run_placements_only(tool_dir: Path, ppath: Path, out_dir: Path) -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(tool_dir) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    if out_dir.exists():
        shutil.rmtree(out_dir)
    subprocess.run(
        [sys.executable, "-B", "-m", "genetic_network", "placements", str(ppath), "--out", str(out_dir)],
        env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    return read_tsv(out_dir / "summary.tsv")[0]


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


def eval_dual_carrier_calibration(
    panel_path: Path,
    blocks: list[list[str]],
    panel_tag: str,
    block_tag: str,
    norwich_set: set[str],
    track_sb604: bool = True,
):
    """Exact 9,999-draw matched-reassignment dual-carrier same-locus quartet calibration."""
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
                            involves_norwich=int(bool(set(pk) & norwich_set)),
                            involves_sb604=int("SB604.SG" in pk),
                            within_norwich=int(set(pk).issubset(norwich_set)),
                            link_ref=ref, chrom=ov[0],
                            start_bp=ov[1], end_bp=ov[2],
                            cm_start=str(ov[3]), cm_end=str(ov[4]),
                            overlap_cm=round(float(ov[4] - ov[3]), 4),
                        ))

    block_of = {p: bi for bi, g in enumerate(blocks) for p in g}
    seed_pairs = defaultdict(list)
    for seed, elist in by_seed.items():
        by_orig = {e[3]: e for e in elist}
        olist = sorted(by_orig.values(), key=lambda x: x[3])
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                s12 = span_intersect(e1[4], e2[4], min_cm)
                if s12 is not None:
                    seed_pairs[(e1[3], e2[3])].append((seed, bit[e1[1]] | bit[e1[2]], s12))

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
                    is_n = bool(set(pk) & norwich_set)
                    is_s = "SB604.SG" in pk
                    pair_cache[(o1, o2, a1, a2)] = (
                        nq, pmask,
                        nq if is_n else 0, pmask if is_n else 0,
                        nq if is_s else 0, pmask if is_s else 0,
                    )

    def eval_perm(mapping: dict[str, str]) -> tuple[int, int, int, int, int, int]:
        tot_q = tot_m = nor_q = nor_m = s604_q = s604_m = 0
        for o1, o2 in active_orig_pairs:
            a1 = mapping.get(o1, o1)
            a2 = mapping.get(o2, o2)
            val = pair_cache.get((o1, o2, a1, a2))
            if val:
                tot_q += val[0]; tot_m |= val[1]
                nor_q += val[2]; nor_m |= val[3]
                s604_q += val[4]; s604_m |= val[5]
        return tot_q, tot_m.bit_count(), nor_q, nor_m.bit_count(), s604_q, s604_m.bit_count()

    obs_tq, obs_tp, obs_nq, obs_np, obs_sq, obs_sp = eval_perm({})
    rng = Random(SEED)
    draws_tq, draws_tp, draws_nq, draws_np, draws_sq, draws_sp = [], [], [], [], [], []
    for _ in range(DRAWS):
        mp = {}
        for g in blocks:
            if len(g) > 1:
                sh = list(g)
                rng.shuffle(sh)
                for src, dst in zip(g, sh):
                    mp[src] = dst
        tq, tp, nq, np_, sq, sp_ = eval_perm(mp)
        draws_tq.append(tq); draws_tp.append(tp)
        draws_nq.append(nq); draws_np.append(np_)
        draws_sq.append(sq); draws_sp.append(sp_)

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
    if track_sb604:
        cal_rows.extend([
            stat_row("sb604_quartets", "quartets", obs_sq, draws_sq),
            stat_row("sb604_quartets", "participants", obs_sp, draws_sp),
        ])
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

    blocks_10_list = [sorted(r["people"].split(",")) for r in read_tsv(CAL_BLOCKS)]

    # =========================================================================
    # Gate 3: Exact Study 15 2-Norwich direct-augmented parity verification
    # =========================================================================
    s15_main_dir = S15_OUT / "norwich_main_12cm_direct.jsonl"
    s15_exp8_dir = S15_OUT / "norwich_exploratory_8cm_direct.jsonl"
    s15_m_sum = run_placements_only(args.tool, s15_main_dir, work / "gate3_s15_main")
    s15_e_sum = run_placements_only(args.tool, s15_exp8_dir, work / "gate3_s15_exp8")
    blocks_11_s15 = blocks_10_list + [["SB605.SG", "SB676.SG"]]
    q_s15_e, _ = eval_dual_carrier_calibration(
        s15_exp8_dir, blocks_11_s15, "s15_exploratory_8cm_direct", "blocks_11", NORWICH_2, track_sb604=False
    )
    n_s15_nor_q = sum(1 for r in q_s15_e if r["involves_norwich"] == 1)

    m_s15_ext = int(s15_m_sum["with_extension"])
    e_s15_ext = int(s15_e_sum["with_extension"])
    assert m_s15_ext == 141, f"Gate 3 mismatch on Study 15 main_12cm_direct: {m_s15_ext} != 141"
    assert e_s15_ext == 231, f"Gate 3 mismatch on Study 15 exploratory_8cm_direct: {e_s15_ext} != 231"
    assert n_s15_nor_q == 46, f"Gate 3 mismatch on Study 15 Norwich dual-carrier quartets: {n_s15_nor_q} != 46"

    gate3_rows = [
        dict(check="study15_main_12cm_direct_monotone", expected="141", observed=str(m_s15_ext), status="PASS"),
        dict(check="study15_exploratory_8cm_direct_monotone", expected="231", observed=str(e_s15_ext), status="PASS"),
        dict(check="study15_exploratory_8cm_direct_norwich_quartets", expected="46", observed=str(n_s15_nor_q), status="PASS"),
    ]
    write_tsv(out / "stage2_gate3_parity.tsv", gate3_rows)
    print(f"Gate 3 PASS: Study 15 parity reproduced identically (main={m_s15_ext}, exp8={e_s15_ext}, nor_dc={n_s15_nor_q})", flush=True)

    # =========================================================================
    # Build 3-Norwich direct-augmented candidate panels (197 & 367 links, 1,918 entries)
    # =========================================================================
    clean_entries = read_tsv(out / "norwich3_direct_entries_clean.tsv")
    assert len(clean_entries) == 352, f"Expected 352 clean 3-Norwich entries, got {len(clean_entries)}"

    base_main = S17_OUT / "jewish_norwich3_main_12cm.jsonl"
    base_exp8 = S17_OUT / "jewish_norwich3_exploratory_8cm.jsonl"
    aug_main = out / "jewish_norwich3_main_12cm_direct.jsonl"
    aug_exp8 = out / "jewish_norwich3_exploratory_8cm_direct.jsonl"

    build_augmented_panel(base_main, clean_entries, aug_main, "direct 3-Norwich modern entries")
    build_augmented_panel(base_exp8, clean_entries, aug_exp8, "direct 3-Norwich modern entries")

    blocks_10_fixed_nor3 = blocks_10_list + [["SB604.SG"], ["SB605.SG"], ["SB676.SG"]]
    blocks_11_perm_nor3 = blocks_10_list + [["SB604.SG", "SB605.SG", "SB676.SG"]]
    b10_path = write_blocks_tsv(blocks_10_fixed_nor3, work / "blocks_10_fixed_norwich3.tsv")
    b11_path = write_blocks_tsv(blocks_11_perm_nor3, work / "blocks_11_perm_norwich3.tsv")

    panels = dict(
        norwich3_main_12cm=base_main,
        norwich3_main_12cm_direct=aug_main,
        norwich3_exploratory_8cm=base_exp8,
        norwich3_exploratory_8cm_direct=aug_exp8,
    )
    tk = run_toolkit_suite(args.tool, panels, b10_path, b11_path, work)

    # 1. Placement & calibration summary across all 4 panels
    pl_comp_rows = []
    cal_full_rows = []
    nor_ext_rows = []
    for pname in (
        "norwich3_main_12cm",
        "norwich3_main_12cm_direct",
        "norwich3_exploratory_8cm",
        "norwich3_exploratory_8cm_direct",
    ):
        s = tk[pname]["pl_summary"]
        ivs = tk[pname]["pl_intervals"]
        c10_4 = next(r for r in tk[pname]["cal10"] if r["minimum_cm"] == "4")
        c11_4 = next(r for r in tk[pname]["cal11"] if r["minimum_cm"] == "4")
        from_nor = [r for r in ivs if r["origin"] in NORWICH_3]
        to_nor = [r for r in ivs if r["destination"] in NORWICH_3]
        from_sb604 = [r for r in ivs if r["origin"] == "SB604.SG"]
        to_sb604 = [r for r in ivs if r["destination"] == "SB604.SG"]
        pl_comp_rows.append(dict(
            panel=pname,
            registered=s["registered"],
            with_entry=s["with_entry"],
            with_extension=s["with_extension"],
            extension_intervals=s["intervals"],
            intervals_from_norwich=len(from_nor),
            participants_from_norwich=len({p for r in from_nor for p in (r["a"], r["b"])}),
            intervals_to_norwich=len(to_nor),
            participants_to_norwich=len({p for r in to_nor for p in (r["a"], r["b"])}),
            intervals_from_sb604=len(from_sb604),
            participants_from_sb604=len({p for r in from_sb604 for p in (r["a"], r["b"])}),
            intervals_to_sb604=len(to_sb604),
            participants_to_sb604=len({p for r in to_sb604 for p in (r["a"], r["b"])}),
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

    # 2. Exact 9,999-draw dual-carrier same-locus quartet calibration
    all_dc_quartets = []
    all_dc_cal = []
    for pname in (
        "norwich3_main_12cm",
        "norwich3_main_12cm_direct",
        "norwich3_exploratory_8cm",
        "norwich3_exploratory_8cm_direct",
    ):
        for blk_tag, blist in (("blocks_10", blocks_10_list), ("blocks_11", blocks_11_perm_nor3)):
            q_rows, c_rows = eval_dual_carrier_calibration(panels[pname], blist, pname, blk_tag, NORWICH_3, track_sb604=True)
            if blk_tag == "blocks_11" and pname.endswith("_direct"):
                all_dc_quartets.extend(r for r in q_rows if r["involves_norwich"] == 1)
            all_dc_cal.extend(c_rows)

    # 3. Participant reach Venn breakdown (direct vs indirect via Erfurt/Tarrega vs both vs union)
    direct_by_target = {
        nid: {p for r in clean_entries if r["id"] == nid for p in (r["a"], r["b"])}
        for nid in ("SB604.SG", "SB605.SG", "SB676.SG")
    }
    direct_by_target["NORWICH_2_PREV"] = direct_by_target["SB605.SG"] | direct_by_target["SB676.SG"]
    direct_by_target["NORWICH_3_ALL"] = direct_by_target["SB604.SG"] | direct_by_target["NORWICH_2_PREV"]

    reach_rows = []
    for pname in ("norwich3_main_12cm", "norwich3_exploratory_8cm"):
        ivs = tk[pname]["pl_intervals"]
        ind_by_target = {
            nid: {p for r in ivs if r["destination"] == nid for p in (r["a"], r["b"])}
            for nid in ("SB604.SG", "SB605.SG", "SB676.SG")
        }
        ind_by_target["NORWICH_2_PREV"] = ind_by_target["SB605.SG"] | ind_by_target["SB676.SG"]
        ind_by_target["NORWICH_3_ALL"] = ind_by_target["SB604.SG"] | ind_by_target["NORWICH_2_PREV"]
        for tgt in ("SB604.SG", "SB605.SG", "SB676.SG", "NORWICH_2_PREV", "NORWICH_3_ALL"):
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

    write_tsv(out / "stage2_placement_comparison.tsv", pl_comp_rows)
    write_tsv(out / "stage2_monotone_calibration.tsv", cal_full_rows)
    write_tsv(
        out / "stage2_norwich3_direct_extensions.tsv",
        nor_ext_rows,
        list(nor_ext_rows[0].keys()) if nor_ext_rows else ["panel", "a", "b", "seed", "origin", "destination", "path"],
    )
    write_tsv(
        out / "stage2_dual_carrier_norwich3_quartets.tsv",
        all_dc_quartets,
        list(all_dc_quartets[0].keys()) if all_dc_quartets else ["panel", "seed", "medieval_a", "medieval_b"],
    )
    write_tsv(out / "stage2_dual_carrier_calibration.tsv", all_dc_cal)
    write_tsv(out / "stage2_norwich3_participant_reach.tsv", reach_rows)

    print("Stage 2 complete:", flush=True)
    for r in pl_comp_rows:
        print(
            f"  {r['panel']:32s}: with_entry={r['with_entry']} with_ext={r['with_extension']} "
            f"(from_nor={r['participants_from_norwich']}, to_nor={r['participants_to_norwich']}, "
            f"from_604={r['participants_from_sb604']}, to_604={r['participants_to_sb604']}) | "
            f"cal10_p={r['cal10_p_4cm']} cal11_p={r['cal11_p_4cm']} | loci={r['loci_pairs']}/{r['loci_triples']}",
            flush=True,
        )
    for r in all_dc_cal:
        if r["panel"].endswith("_direct") and r["scope"] in ("norwich_quartets", "sb604_quartets"):
            print(
                f"  DC [{r['panel']}/{r['blocks']}/{r['scope']}] {r['metric']:12s}: "
                f"obs={r['observed']} exp={r['expected']} p={r['p_value']}",
                flush=True,
            )


if __name__ == "__main__":
    main()
