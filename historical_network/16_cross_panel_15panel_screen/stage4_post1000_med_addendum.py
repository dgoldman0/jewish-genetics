#!/usr/bin/env python3
"""Study 16 Addendum: Non-imputed toolkit screen of unpaneled 450-1150 CE Italy, Spain,
Byzantine Anatolian, and Lebanese AADR v66.p1 burials against all 30 medieval Jewish roots.

Screens the 34 unpaneled PASS (>=200k 1240k SNPs) rows in AADR v66.p1 (deduplicated to 31
distinct individuals: 26 absent from the 17-panel genetic-networks release, predominantly
1006-1150 CE, plus 5 alternate-assay libraries of already-paneled individuals) alongside 136
non-overlapping 450-1150 CE Mediterranean peers (197 genomes total).

Passes:
  1. Official genetic_network.lineages --projection (Y + mtDNA) against all 30 Jewish roots.
  2. Gate 1 allele-polarity checks (Norwich clean2m vs raw AADR; ROQ7 x I14852 TV mismatch).
  3. Official Adaptive Kinship 0.2.0 + 20-seed stability + direct >=8 / >=12 cM segment HMM
     across the 23 UDG-treated targets (690 cross-panel pairs), 6 medieval Jewish controls,
     and internal pairs among the 31 targets.
  4. Transversion-only Adaptive Kinship 0.2.0 + direct HMM across the 8 untreated (ds.minus)
     Apulia (1150 CE) and Sidon (1099-1150 CE) targets (240 cross-panel pairs).
  5. Unthinned all-site and transversion raw-marker audit on any cross-panel coincident
     >=8 cM HMM window.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np


PANELS_17 = (
    "jewish", "pacific", "mediterranean", "lake_sevan", "middle_east",
    "dulan", "xinjiang", "xiongnu_mongolia", "iron_age_kazakhstan",
    "roman_iberia", "roman_italy", "roman_balkans", "roman_anatolia",
    "punic_greek_med", "carpathian_migration", "aegean_anatolia_ba",
    "iron_age_nw_europe",
)

CORE_CONTROLS = (
    ("within_jewish_1st", "I14850.AG", "I14853.AG"),
    ("within_jewish_2nd_xsite", "I14852.AG.TW", "ROQ7"),
    ("within_jewish_tarrega", "ROQ13", "ROQ2"),
    ("within_jewish_erfurt", "I13863.AG.TW", "I14851.AG"),
    ("within_jewish_erfurt2", "I14741.AG.TW", "I14903.AG"),
    ("within_jewish_norwich_74cM", "SB605.SG", "SB676.SG"),
)


def log(*args) -> None:
    print(f"[{monotonic():.1f}s]", *args, flush=True)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pack_rows_to_bytes(arr_2d: np.ndarray) -> np.ndarray:
    n_s, n_m = arr_2d.shape
    rlen = (n_m + 3) // 4
    pad = rlen * 4 - n_m
    if pad:
        arr_2d = np.concatenate([arr_2d, np.full((n_s, pad), 3, dtype=np.uint8)], axis=1)
    return (
        (arr_2d[:, 0::4] << 6)
        | (arr_2d[:, 1::4] << 4)
        | (arr_2d[:, 2::4] << 2)
        | arr_2d[:, 3::4]
    ).astype(np.uint8)


def unpack_single(packed_row: np.ndarray, n_snps: int, lut: np.ndarray) -> np.ndarray:
    return lut[packed_row].reshape(-1)[:n_snps]


def stream_tgeno_rows(geno_zst: Path, n_ind: int, n_snp: int, row_to_id: dict[int, str]) -> dict[str, np.ndarray]:
    t0 = monotonic()
    size = (n_snp + 3) // 4
    max_row = max(row_to_id)
    out: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstdcat", str(geno_zst)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
        assert proc.stdout is not None
        hdr = proc.stdout.read(48).split(b"\0")[0].split()
        require(hdr[0] == b"TGENO" and int(hdr[1]) == n_ind and int(hdr[2]) == n_snp, f"Unexpected TGENO header: {hdr}")
        for i in range(max_row + 1):
            buf = proc.stdout.read(size)
            require(len(buf) == size, f"Short TGENO row {i}")
            gid = row_to_id.get(i)
            if gid is not None:
                out[gid] = np.frombuffer(buf, dtype=np.uint8).copy()
        proc.terminate()
        proc.wait()
    require(len(out) == len(row_to_id), f"Streamed {len(out)}/{len(row_to_id)} TGENO rows")
    log(f"Streamed {len(out)} AADR 2M profiles in {monotonic()-t0:.1f}s")
    return out


def run_lineage_projection(
    net_dir: Path,
    anno_path: Path,
    targets: list[dict],
) -> list[dict]:
    """Run official genetic_network.lineages.report(--projection) from 30 Jewish roots onto the targets."""
    from genetic_network.lineages import read as read_jsonl, report
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.lineages.projection import projection_header
    from genetic_network.model import Panel

    anno_sha = sha256_file(anno_path)
    jewish_panel_path = net_dir / "jewish.jsonl"
    jewish_lin_path = net_dir / "context/jewish/lineages.jsonl"
    proj_path = net_dir / "context/merged/projection.jsonl"
    merged_panel = Panel.read(net_dir / "merged.jsonl")
    merged_calls = read_jsonl(net_dir / "context/merged/lineages.jsonl")

    proj_recs = read_jsonl(proj_path)
    base_trees: dict[str, dict] = {}
    base_proj_obs: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
    for r in proj_recs:
        if r.get("kind") == "tree":
            base_trees[r["system"]] = dict(r, parents=dict(r["parents"]))
        elif r.get("kind") == "project":
            base_proj_obs[r["system"]] = dict(r["observations"])

    sources_17 = {
        nm: (Panel.read(net_dir / f"{nm}.jsonl"), read_jsonl(net_dir / f"context/{nm}/lineages.jsonl"))
        for nm in PANELS_17
    }
    ev_17 = Evidence(merged_panel, merged_calls, sources_17)

    jewish_roots_set: set[str] = set()
    root_meta: dict[str, dict] = {}
    with jewish_panel_path.open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "person" and r.get("root"):
                jewish_roots_set.add(r["id"])
                root_meta[r["id"]] = r
    require(len(jewish_roots_set) == 30, f"Expected 30 Jewish roots, got {len(jewish_roots_set)}")

    global_carriers: dict[tuple[str, str], set[str]] = defaultdict(set)
    for key, obs in ev_17.observations.items():
        pid = obs["person"]
        if pid in jewish_roots_set or obs.get("flags") or not obs.get("branch"):
            continue
        sys_nm = obs["system"]
        pnode = base_proj_obs.get(sys_nm, {}).get(key, "")
        if pnode:
            global_carriers[(sys_nm, pnode)].add(pid)
        global_carriers[(sys_nm, obs["branch"])].add(pid)

    targ_by_gid = {r["genetic_id"]: r for r in targets}

    with TemporaryDirectory(prefix="s16_add_lin_") as td:
        tmp = Path(td)
        jew_lines = jewish_panel_path.read_text(encoding="utf-8").splitlines()
        jew_hdr = json.loads(jew_lines[0])
        jew_root_lines = [l for l in jew_lines[1:] if json.loads(l).get("kind") == "person" and json.loads(l).get("root")]

        p_out_lines = [json.dumps(jew_hdr, sort_keys=True)] + jew_root_lines
        for r in targets:
            p_out_lines.append(json.dumps({
                "kind": "person",
                "id": r["genetic_id"],
                "master_id": r["master_id"],
                "site": r["locality"],
                "date": r["date"],
                "mean_ce": r["mean_ce"],
                "assay": "Shotgun" if r["genetic_id"].endswith((".SG", ".DG")) else "Capture",
                "root": False,
                "reserved": False,
                "review": "none",
            }, sort_keys=True))
        comb_panel_path = tmp / "comb_panel.jsonl"
        comb_panel_path.write_text("\n".join(p_out_lines) + "\n", encoding="utf-8")
        comb_panel = Panel.read(comb_panel_path)

        jew_lin_recs = read_jsonl(jewish_lin_path)
        comb_lin_recs = [{"kind": "lineages", "schema": 1, "release": comb_panel.digest}]
        for r in jew_lin_recs[1:]:
            if r.get("kind") == "observation" and r.get("person") in jewish_roots_set:
                comb_lin_recs.append(dict(r))

        mt_parents = base_trees["mt"]["parents"]
        y_parents = base_trees["Y"]["parents"]

        def map_to_tree(sys_nm: str, raw_label: str) -> str:
            par_map = mt_parents if sys_nm == "mt" else y_parents
            cand = raw_label.strip().replace("*", "")
            if cand in par_map:
                return cand
            base = re.split(r"[+@\s]", cand)[0]
            if base in par_map:
                return base
            if sys_nm == "mt":
                for L in range(len(base) - 1, 0, -1):
                    if base[:L] in par_map:
                        par_map[base] = base[:L]
                        return base
            return ""

        raw_hg_for_gid: dict[tuple[str, str], str] = {}
        for r in targets:
            gid = r["genetic_id"]
            assay = "Shotgun" if gid.endswith((".SG", ".DG")) else "Capture"
            yt = r["y_terminal"].strip()
            if yt and yt not in ("..", "n/a", "n/a (female)", "n/a (sex unknown)", "n/a (<2x)"):
                yn = map_to_tree("Y", yt)
                comb_lin_recs.append({
                    "kind": "observation",
                    "person": gid,
                    "system": "Y",
                    "assay": assay,
                    "id": f"{gid}/Y",
                    "source": "AADR v66.p1 doi:10.7910/DVN/FFIDCW v66.p1_1240K.aadr.PUB.anno",
                    "source_sha256": anno_sha,
                    "method": "archive",
                    "tree": "YFull",
                    "version": "12.03",
                    "branch": yn if yn else yt,
                    "resolution": "automatic terminal notation",
                    "support": "reported",
                    "flags": [],
                })
                raw_hg_for_gid[(gid, "Y")] = yt

            mt = r["mt_haplogroup"].strip()
            if mt and not mt.startswith("n/a") and mt != "..":
                mn = map_to_tree("mt", mt)
                comb_lin_recs.append({
                    "kind": "observation",
                    "person": gid,
                    "system": "mt",
                    "assay": assay,
                    "id": f"{gid}/mt",
                    "source": "AADR v66.p1 doi:10.7910/DVN/FFIDCW v66.p1_1240K.aadr.PUB.anno",
                    "source_sha256": anno_sha,
                    "method": "archive",
                    "tree": None,
                    "version": None,
                    "branch": mn if mn else mt,
                    "resolution": "AADR published/>2x",
                    "support": "reported",
                    "flags": [],
                })
                raw_hg_for_gid[(gid, "mt")] = mt

        ev_comb = Evidence(comb_panel, comb_lin_recs)
        proj_obs_by_sys: dict[str, dict[str, str]] = {"Y": {}, "mt": {}}
        for k, call in ev_comb.observations.items():
            if call["method"] != "archive" or call["support"] != "reported" or call["flags"]:
                continue
            sys_nm = call["system"]
            par_map = y_parents if sys_nm == "Y" else mt_parents
            if call["branch"] in par_map:
                if (sys_nm == "mt" and call["tree"] is None and call["version"] is None) or (
                    sys_nm == "Y" and call["tree"] == "YFull" and call["version"] == "12.03"
                ):
                    proj_obs_by_sys[sys_nm][k] = call["branch"]

        proj_records = [projection_header(comb_panel, ev_comb)]
        for sys_nm in ("Y", "mt"):
            if proj_obs_by_sys[sys_nm]:
                t_row = base_trees[sys_nm]
                proj_records.append(t_row)
                proj_records.append({
                    "kind": "project",
                    "system": sys_nm,
                    "tree": t_row["tree"],
                    "version": t_row["version"],
                    "observations": proj_obs_by_sys[sys_nm],
                })

        seen_best: dict[tuple[str, str, str], dict] = {}
        rank_map = {"same_branch": 3, "same_label": 3, "descendant": 2, "ancestor": 1}
        for rid in sorted(jewish_roots_set):
            res = report(comb_panel, comb_lin_recs, start=rid, projection=proj_records)
            obs_by_key = {o["key"]: o for o in res["observations"][0]}
            for cmp in res["comparisons"][0]:
                if cmp.get("a", rid) != rid:
                    continue
                tid = cmp["b"]
                if tid == rid or tid in jewish_roots_set or tid not in targ_by_gid:
                    continue
                if cmp["finding"] not in ("compatible", "label_only"):
                    continue
                sys_nm = cmp["system"]
                oa = obs_by_key.get(cmp.get("left", ""), {})
                ob = obs_by_key.get(cmp.get("right", ""), {})
                tr = targ_by_gid[tid]
                rm = root_meta[rid]
                l_branch = cmp.get("branch_a") or oa.get("branch", "")
                r_branch = raw_hg_for_gid.get((tid, sys_nm), cmp.get("branch_b") or ob.get("branch", ""))
                l_proj = proj_obs_by_sys[sys_nm].get(cmp.get("left", ""), "")
                r_proj = proj_obs_by_sys[sys_nm].get(cmp.get("right", ""), "")
                node_shared = cmp.get("shared") or r_proj or r_branch
                n_global = len(global_carriers.get((sys_nm, node_shared), set()))
                rec_m = dict(
                    root_id=rid,
                    root_site=rm.get("site", ""),
                    root_mean_ce=rm.get("mean_ce", ""),
                    target_id=tid,
                    target_country=tr["country"],
                    target_locality=tr["locality"],
                    target_mean_ce=tr["mean_ce"],
                    system=sys_nm,
                    finding=cmp["finding"],
                    state=cmp["state"],
                    root_branch=l_branch,
                    target_branch=r_branch,
                    shared_node=node_shared,
                    n17_nonroot_carriers=n_global,
                    _rk=(rank_map.get(cmp["state"], 0), -n_global),
                )
                k3 = (rid, tid, sys_nm)
                if k3 not in seen_best or rec_m["_rk"] > seen_best[k3]["_rk"]:
                    seen_best[k3] = rec_m

        matches = [{k: v for k, v in r.items() if k != "_rk"} for r in seen_best.values()]
        matches.sort(key=lambda r: (
            r["state"] not in ("same_label", "same_branch"),
            r["n17_nonroot_carriers"],
            r["system"],
            r["target_id"],
            r["root_id"],
        ))
        return matches


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory with AADR v66.p1 2M.geno.zst/.snp/.ind/.anno")
    ap.add_argument("--net-dir", type=Path, required=True, help="Path to 17-panel genetic-networks/current release")
    ap.add_argument("--roquetes-npz", type=Path, required=True, help="Path to public Tarrega roquetes_11_called.npz")
    ap.add_argument("--norwich-npz", type=Path, required=True, help="Path to public damage-masked norwich_2_clean_2m.npz")
    ap.add_argument("--coord-npz", type=Path, required=True, help="Path to public 1,145,078-site coordinate NPZ (chrom, bp37)")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for addendum TSVs")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    from adaptive_kinship import __version__ as AK_VERSION
    from adaptive_kinship.adaptive import REASONS, apply_quality, cross_fit, passes
    from adaptive_kinship.location import coincident
    from adaptive_kinship.panels import digest, load_panel, moments, write
    from adaptive_kinship.regional import compiler, regional_fit
    from adaptive_kinship.segment import compile_hmm, run_pair_hmm
    from adaptive_kinship.stability import execute
    from adaptive_kinship.stability_rules import WIDTH, encode

    t0 = monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    anno = args.archive / "v66.p1_1240K.aadr.PUB.anno"
    aadr_snp = args.archive / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    aadr_ind = args.archive / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    aadr_geno = args.archive / "2M.geno.zst"

    in_panels_gid = set()
    in_panels_mid = set()
    with (args.net_dir / "membership.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            in_panels_gid.add(row["id"])
    with (args.net_dir / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                in_panels_gid.add(rec["id"])
                if rec.get("master_id"):
                    in_panels_mid.add(rec["master_id"])

    jewish_roots: list[dict] = []
    root_gids: set[str] = set()
    with (args.net_dir / "jewish.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person" and rec.get("root"):
                gid = rec["id"]
                mid = rec.get("master_id") or gid.split(".")[0]
                jewish_roots.append(dict(genetic_id=gid, master_id=mid, damage="0"))
                root_gids.add(gid)
    require(len(jewish_roots) == 30, f"Expected 30 Jewish roots, got {len(jewish_roots)}")

    raw_targets: list[dict] = []
    raw_peers: list[dict] = []
    aadr_dmg: dict[str, str] = {}
    focus_countries = {"Italy", "Spain", "Turkey", "Lebanon"}
    with anno.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 48:
                continue
            gid, mid_col1, mid_col2, pub, mean_bp, date_s, grp, loc, country, snps_s, sex, y_term, y_isogg, mt_hg, lib_t, ass = (
                c[0].strip(), c[1].strip(), c[2].strip(), c[6].strip(), c[10].strip(), c[12].strip(),
                c[14].strip(), c[15].strip().strip('"'), c[16].strip(), c[26].strip(), c[30].strip(),
                c[34].strip(), c[35].strip(), c[38].strip(), c[44].strip(), c[47].strip()
            )
            aadr_dmg[gid] = "1" if "minus" in lib_t.lower() else "0"
            if ass.upper() != "PASS" or country not in focus_countries:
                continue
            try:
                ce = 1950.0 - float(mean_bp)
                snps_i = int(float(snps_s))
            except ValueError:
                continue
            if not (450.0 <= ce <= 1150.0) or snps_i < 200000 or gid in root_gids:
                continue
            mid_val = mid_col2 if mid_col2 and mid_col2 != ".." else mid_col1
            rec = dict(
                genetic_id=gid,
                master_id=mid_val,
                master_in_17p=int(mid_val in in_panels_mid or mid_col1 in in_panels_mid),
                country=country,
                locality=loc,
                aadr_group=grp,
                pub=pub,
                date=date_s,
                mean_ce=str(round(ce, 1)),
                sex=sex,
                snps_1240k=snps_i,
                y_terminal=y_term,
                y_isogg=y_isogg,
                mt_haplogroup=mt_hg,
                damage="1" if "minus" in lib_t.lower() else "0",
            )
            if gid not in in_panels_gid:
                raw_targets.append(rec)
            else:
                raw_peers.append(rec)

    for r in jewish_roots:
        if r["genetic_id"] in aadr_dmg:
            r["damage"] = aadr_dmg[r["genetic_id"]]

    by_mid_t: dict[str, dict] = {}
    for r in sorted(raw_targets, key=lambda x: (-x["snps_1240k"], x["genetic_id"])):
        by_mid_t.setdefault(r["master_id"], r)
    targets = sorted(by_mid_t.values(), key=lambda x: (x["country"], float(x["mean_ce"]), x["genetic_id"]))
    targ_mids = {r["master_id"] for r in targets}

    by_mid_p: dict[str, dict] = {}
    for r in sorted(raw_peers, key=lambda x: (-x["snps_1240k"], x["genetic_id"])):
        if r["master_id"] not in targ_mids:
            by_mid_p.setdefault(r["master_id"], r)
    peers = sorted(by_mid_p.values(), key=lambda x: x["genetic_id"])

    require(len(raw_targets) == 34 and len(targets) == 31, f"Unexpected target counts: {len(raw_targets)} / {len(targets)}")
    n_new_mids = sum(1 for r in targets if r["master_in_17p"] == 0)
    n_dmg = sum(1 for r in targets if r["damage"] == "1")
    log(f"Loaded 30 roots, {len(raw_targets)} unpaneled rows -> {len(targets)} distinct targets ({n_new_mids} absent from 17-panel release; {n_dmg} ds.minus), and {len(peers)} Mediterranean peers.")

    write_tsv(
        args.out_dir / "addendum_post1000_med_roster.tsv",
        targets,
        ["genetic_id", "master_id", "master_in_17p", "country", "mean_ce", "date", "snps_1240k",
         "sex", "mt_haplogroup", "y_terminal", "y_isogg", "aadr_group", "locality", "pub", "damage"],
    )

    # 1. Official lineage projection
    lin_matches = run_lineage_projection(args.net_dir, anno, targets)
    write_tsv(
        args.out_dir / "addendum_post1000_med_lineages.tsv",
        lin_matches,
        ["root_id", "root_site", "root_mean_ce", "target_id", "target_country", "target_locality",
         "target_mean_ce", "system", "finding", "state", "root_branch", "target_branch",
         "shared_node", "n17_nonroot_carriers"],
    )
    lin_by_pair: dict[tuple[str, str], list[str]] = defaultdict(list)
    for m in lin_matches:
        k2 = tuple(sorted((m["root_id"], m["target_id"])))
        lin_by_pair[k2].append(f"{m['system']}:{m['state']}({m['shared_node']},n17={m['n17_nonroot_carriers']})")
    log(f"Lineage projection complete: {len(lin_matches)} compatible ancestral matches.")

    # 2. Stream genotypes & Gate 1 polarity audit
    pos_2m: dict[tuple[int, int], int] = {}
    snp_is_tv, snp_chrom, snp_cm = [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            p = line.split()
            c, cm_v, bp, a1, a2 = int(p[1]), float(p[2]), int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            snp_chrom.append(c)
            snp_cm.append(cm_v * 100.0)
            snp_is_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
    n_2m = len(snp_is_tv)
    snp_is_tv_arr = np.array(snp_is_tv, dtype=bool)
    snp_chrom_arr = np.array(snp_chrom, dtype=np.int32)
    snp_cm_arr = np.array(snp_cm, dtype=np.float64)
    snp_sha = digest(aadr_snp)

    aadr_ind_list = [l.split()[0] for l in aadr_ind.open(encoding="utf-8") if l.strip()]
    aadr_map = {x: i for i, x in enumerate(aadr_ind_list)}

    roq = np.load(args.roquetes_npz, allow_pickle=True)
    roq_map = {str(x): i for i, x in enumerate(roq["individuals"])}
    nor = np.load(args.norwich_npz, allow_pickle=True)
    nor_map = {str(x): i for i, x in enumerate(nor["genetic_id"])}
    coord = np.load(args.coord_npz, allow_pickle=True)
    mjh_to_2m = np.array([pos_2m[(int(c), int(b))] for c, b in zip(coord["chrom"], coord["bp37"])], dtype=np.int64)
    require(len(mjh_to_2m) == 1145078, f"Expected 1,145,078 1240k sites, got {len(mjh_to_2m)}")

    roster_all = (
        sorted(jewish_roots, key=lambda r: r["genetic_id"])
        + sorted(targets, key=lambda r: r["genetic_id"])
        + sorted(peers, key=lambda r: r["genetic_id"])
    )
    aadr_rows_to_stream: dict[int, str] = {}
    roq_wanted, nor_wanted = [], []
    for r in roster_all:
        gid = r["genetic_id"]
        if gid in nor_map:
            nor_wanted.append(gid)
        elif gid in roq_map:
            roq_wanted.append(gid)
        else:
            require(gid in aadr_map, f"Missing from AADR 2M .ind: {gid}")
            aadr_rows_to_stream[aadr_map[gid]] = gid
    for gid in ("SB605.SG", "SB676.SG"):
        aadr_rows_to_stream[aadr_map[gid]] = f"RAW_AADR::{gid}"

    packed_all = stream_tgeno_rows(aadr_geno, len(aadr_ind_list), n_2m, aadr_rows_to_stream)
    raw_nor = {gid: packed_all.pop(f"RAW_AADR::{gid}") for gid in ("SB605.SG", "SB676.SG")}

    roq_full = np.full((len(roq_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(roq_wanted):
        roq_full[pos, mjh_to_2m] = roq["merged_geno"][roq_map[gid]]
    roq_pk = pack_rows_to_bytes(roq_full)
    for pos, gid in enumerate(roq_wanted):
        packed_all[gid] = roq_pk[pos].copy()

    nor_full = np.full((len(nor_wanted), n_2m), 3, dtype=np.uint8)
    for pos, gid in enumerate(nor_wanted):
        nor_full[pos, mjh_to_2m] = nor["geno"][nor_map[gid]]
    nor_pk = pack_rows_to_bytes(nor_full)
    for pos, gid in enumerate(nor_wanted):
        packed_all[gid] = nor_pk[pos].copy()

    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    gate1_checks = {}
    for gid in ("SB605.SG", "SB676.SG"):
        gc = unpack_single(packed_all[gid], n_2m, lut)
        gr = unpack_single(raw_nor[gid], n_2m, lut)
        ok = (gc <= 2) & (gr <= 2) & snp_is_tv_arr
        conc_tv = float((gc[ok] == gr[ok]).mean())
        require(conc_tv >= 0.88, f"Gate 1 failed for {gid}: {conc_tv:.4f}")
        gate1_checks[f"tv_conc_{gid}"] = round(conc_tv, 6)
    g_erf = unpack_single(packed_all["I14852.AG.TW"], n_2m, lut)
    g_roq = unpack_single(packed_all["ROQ7"], n_2m, lut)
    ok_er = (g_erf <= 2) & (g_roq <= 2) & snp_is_tv_arr
    xa, xb = g_erf[ok_er] * 0.5, g_roq[ok_er] * 0.5
    mm_same = float((xa + xb - 2.0 * xa * xb).mean())
    mm_flip = float((xa + (1.0 - xb) - 2.0 * xa * (1.0 - xb)).mean())
    require(mm_same < 0.25 and mm_flip > 0.60, f"Gate 1 ROQ7 failed: {mm_same:.4f}")
    gate1_checks["roq7_i14852_tv_mm"] = round(mm_same, 6)
    log(f"Gate 1 passed: {gate1_checks}")

    root_set = {r["genetic_id"] for r in jewish_roots}
    targ_by_gid = {r["genetic_id"]: r for r in targets}
    dmg_gids = {r["genetic_id"] for r in targets if r["damage"] == "1"}

    # 3. Pass A: Standard Adaptive Kinship 0.2.0 (respecting damage flags on 23 UDG-treated targets)
    ctrl_out: list[dict] = []
    stab_rows: list[dict] = []
    raw_audits: list[dict] = []
    best_per_target: dict[str, dict] = {}
    nor_best_per_target: dict[str, dict] = {}
    max_hmm8_by_target: dict[str, float] = defaultdict(float)

    with TemporaryDirectory(prefix="s16_add_ak_") as td:
        tmp = Path(td)
        roster_tsv = tmp / "roster.tsv"
        write(
            roster_tsv,
            [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage=r["damage"]) for r in roster_all],
            ["genetic_id", "master_id", "role", "damage"],
        )
        npz_path = tmp / "panel.npz"
        np.savez(
            npz_path,
            genetic_id=np.array([r["genetic_id"] for r in roster_all], dtype="U"),
            packed_mat=np.stack([packed_all[r["genetic_id"]] for r in roster_all], axis=0),
            snp_sha256=snp_sha,
        )
        p = load_panel(roster_tsv, npz_path, aadr_snp)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)

        g2i = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        root_idxs = [g2i[r["genetic_id"]] for r in jewish_roots]
        targ_idxs = [g2i[r["genetic_id"]] for r in targets]

        cross_pairs = []
        reason_cross = Counter()
        for ri in root_idxs:
            for ti in targ_idxs:
                a, b = sorted((ri, ti))
                rc = int(fit.reason[a, b])
                reason_cross[REASONS[rc]] += 1
                if rc == 0:
                    cross_pairs.append((a, b))

        internal_pairs = []
        for idx_a in range(len(targ_idxs)):
            for idx_b in range(idx_a + 1, len(targ_idxs)):
                a, b = sorted((targ_idxs[idx_a], targ_idxs[idx_b]))
                if int(fit.reason[a, b]) == 0:
                    internal_pairs.append((a, b))

        ctrl_pairs, ctrl_labels = [], {}
        for lbl, g1, g2 in CORE_CONTROLS:
            a, b = sorted((g2i[g1], g2i[g2]))
            require(int(fit.reason[a, b]) == 0, f"Control skipped: {lbl}")
            ctrl_pairs.append((a, b))
            ctrl_labels[(a, b)] = lbl

        pair_set = sorted(set(cross_pairs) | set(internal_pairs) | set(ctrl_pairs))
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=pair_set)
        p2k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}
        gw_pass = passes(fit.score, fit.ratio)

        for a, b in ctrl_pairs:
            k = p2k[(a, b)]
            ctrl_out.append(dict(
                control_label=ctrl_labels[(a, b)],
                id1=p.rows[a]["genetic_id"],
                id2=p.rows[b]["genetic_id"],
                overlap=int(fit.overlap[0, a, b]),
                tv=int(fit.overlap[1, a, b]),
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                triggered=int(data["trigger"][k] == 1 or gw_pass[a, b]),
                _k=k,
            ))

        cross_rows = []
        for a, b in cross_pairs:
            k = p2k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
            trig = int(data["trigger"][k] == 1 or gw_pass[a, b])
            rec_c = dict(
                root_id=rid, target_id=tid,
                overlap=int(fit.overlap[0, a, b]), tv=int(fit.overlap[1, a, b]),
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_ratio_tv=round(float(data["ratio"][1, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                triggered=trig,
                lineage_match=";".join(lin_by_pair.get(tuple(sorted((rid, tid))), [])) or "-",
                _k=k,
            )
            cross_rows.append(rec_c)
            prev = best_per_target.get(tid)
            if prev is None or (rec_c["triggered"], rec_c["reg_z"]) > (prev["triggered"], prev["reg_z"]):
                best_per_target[tid] = rec_c
            if rid.startswith("SB"):
                prev_n = nor_best_per_target.get(tid)
                if prev_n is None or rec_c["reg_z"] > prev_n["reg_z"]:
                    nor_best_per_target[tid] = rec_c
        cross_rows.sort(key=lambda r: (-r["triggered"], -r["reg_z"]))

        internal_trigs = []
        for a, b in internal_pairs:
            k = p2k[(a, b)]
            if data["trigger"][k] == 1 or gw_pass[a, b]:
                internal_trigs.append((a, b, k))
                ctrl_out.append(dict(
                    control_label="internal_aadr_1st_deg",
                    id1=p.rows[a]["genetic_id"],
                    id2=p.rows[b]["genetic_id"],
                    overlap=int(fit.overlap[0, a, b]),
                    tv=int(fit.overlap[1, a, b]),
                    reg_ratio=round(float(data["ratio"][0, k]), 6),
                    reg_z=round(float(data["z"][0, k]), 4),
                    reg_z_tv=round(float(data["z"][1, k]), 4),
                    triggered=1,
                    _k=k,
                ))

        sel_map: dict[int, str] = {}
        for cr in ctrl_out:
            sel_map[cr["_k"]] = f"control:{cr['control_label']}"
        top_n = nor_n = 0
        for r in cross_rows:
            k = r["_k"]
            if r["triggered"] == 1:
                sel_map[k] = "cross:trigger"
            elif r["lineage_match"] != "-":
                sel_map.setdefault(k, "cross:lineage_match")
            elif top_n < 35:
                sel_map.setdefault(k, "cross:top35_z")
                top_n += 1
            if r["root_id"].startswith("SB") and nor_n < 15:
                sel_map.setdefault(k, "cross:norwich_top15")
                nor_n += 1

        sel_ks = sorted(sel_map)
        batch = execute("s16_add", p, fit, data, sel_ks, workers=args.workers, reverse=False)
        lib_hmm = compile_hmm(tmp)
        hs_f32 = p.hs.astype(np.float32, copy=False)

        for k, (row, _runs, _tracks, _base) in zip(sel_ks, batch, strict=True):
            ia, ib = int(data["i"][k]), int(data["j"][k])
            id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
            scales = fit.adjustment[:, ia, ib]
            tv_ov = int(fit.overlap[1, ia, ib])
            def _markers(mode, _c, start, end, indices, _k=k):
                fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)
            h_dir, tr_dir = run_pair_hmm(
                lib_hmm, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
                float(scales[0]), float(scales[1]), tv_ov,
            )
            coinc12 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
            coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
            cm12 = round(sum((y - x) / 100.0 for _, x, y in coinc12), 2)
            cm8 = round(sum((y - x) / 100.0 for _, x, y in coinc8), 2)
            role = sel_map[k]
            if role.startswith("cross:"):
                tid = id2 if id1 in root_set else id1
                max_hmm8_by_target[tid] = max(max_hmm8_by_target[tid], cm8)
            stab_rows.append(dict(
                pair_role=role,
                scoring_mode="all_and_tv",
                id1=id1, id2=id2,
                reg_ratio=round(float(data["ratio"][0, k]), 6),
                reg_ratio_tv=round(float(data["ratio"][1, k]), 6),
                reg_z=round(float(data["z"][0, k]), 4),
                reg_z_tv=round(float(data["z"][1, k]), 4),
                priority_votes=row.get("priority_votes", "NA"),
                evidence=row.get("evidence", "NA"),
                hmm_llr_all=round(float(h_dir["llr_all"]), 3),
                hmm_llr_tv=round(float(h_dir["llr_tv"]), 3),
                coinc_ge12_cm=cm12,
                coinc_ge8_cm=cm8,
                coinc_ge8_tracts=encode(coinc8) if coinc8 else "none",
            ))
            if role.startswith("cross:") and coinc8:
                ga = unpack_single(packed_all[id1], n_2m, lut)
                gb = unpack_single(packed_all[id2], n_2m, lut)
                both = (ga <= 2) & (gb <= 2)
                mm = ga * 0.5 + gb * 0.5 - 2.0 * (ga * 0.5) * (gb * 0.5)
                for ch, x_c, y_c in coinc8:
                    c_lo, c_hi = x_c / 100.0, y_c / 100.0
                    in_c = (snp_chrom_arr == ch) & both
                    in_w = in_c & (snp_cm_arr >= c_lo) & (snp_cm_arr <= c_hi)
                    out_w = in_c & ~in_w
                    in_tv = in_w & snp_is_tv_arr
                    out_tv = out_w & snp_is_tv_arr
                    r_all = float(mm[in_w].mean() / mm[out_w].mean())
                    r_tv = float(mm[in_tv].mean() / mm[out_tv].mean())
                    raw_audits.append(dict(
                        id1=id1, id2=id2, chrom=ch, start_cm=round(c_lo, 2), end_cm=round(c_hi, 2),
                        len_cm=round(c_hi - c_lo, 2),
                        n_all_in=int(in_w.sum()), ratio_all_vs_chr_bg=round(r_all, 4),
                        n_tv_in=int(in_tv.sum()), ratio_tv_vs_chr_bg=round(r_tv, 4),
                        verdict="REJECTED_ARTIFACT" if r_tv >= 0.92 else "REVIEW",
                    ))

        # 4. Pass B: Transversion-only evaluation of the 8 untreated (ds.minus) Apulia/Sidon targets
        roster_tv_tsv = tmp / "roster_tv.tsv"
        write(
            roster_tv_tsv,
            [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage="0") for r in roster_all],
            ["genetic_id", "master_id", "role", "damage"],
        )
        p_tv = load_panel(roster_tv_tsv, npz_path, aadr_snp)
        sums_tv = moments(p_tv)
        fit_tv = cross_fit(sums_tv)
        apply_quality(fit_tv, p_tv.rows)
        g2i_tv = {r["genetic_id"]: i for i, r in enumerate(p_tv.rows)}
        r_idx_tv = [g2i_tv[r["genetic_id"]] for r in jewish_roots]
        d_idx_tv = [g2i_tv[g] for g in sorted(dmg_gids)]
        dmg_pairs = []
        for ri in r_idx_tv:
            for di in d_idx_tv:
                a, b = sorted((ri, di))
                if int(fit_tv.reason[a, b]) == 0:
                    dmg_pairs.append((a, b))
        data_tv, _ = regional_fit(p_tv, sums_tv, fit_tv, compiler(tmp), pairs=dmg_pairs)
        p2k_tv = {(int(data_tv["i"][k]), int(data_tv["j"][k])): k for k in range(len(data_tv["i"]))}
        dmg_rows = []
        for a, b in dmg_pairs:
            k = p2k_tv[(a, b)]
            id1, id2 = p_tv.rows[a]["genetic_id"], p_tv.rows[b]["genetic_id"]
            rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
            rec_d = dict(
                root_id=rid, target_id=tid,
                overlap=int(fit_tv.overlap[0, a, b]), tv=int(fit_tv.overlap[1, a, b]),
                reg_ratio=round(float(data_tv["ratio"][0, k]), 6),
                reg_ratio_tv=round(float(data_tv["ratio"][1, k]), 6),
                reg_z=round(float(data_tv["z"][0, k]), 4),
                reg_z_tv=round(float(data_tv["z"][1, k]), 4),
                triggered=int(float(data_tv["z"][1, k]) >= 4.43 and float(data_tv["ratio"][1, k]) <= 0.95),
                lineage_match=";".join(lin_by_pair.get(tuple(sorted((rid, tid))), [])) or "-",
                _k=k,
            )
            dmg_rows.append(rec_d)
            prev = best_per_target.get(tid)
            if prev is None or rec_d["reg_z_tv"] > prev["reg_z_tv"]:
                best_per_target[tid] = rec_d
            if rid.startswith("SB"):
                prev_n = nor_best_per_target.get(tid)
                if prev_n is None or rec_d["reg_z_tv"] > prev_n["reg_z_tv"]:
                    nor_best_per_target[tid] = rec_d
        dmg_rows.sort(key=lambda r: -r["reg_z_tv"])

        nor_dmg = [r for r in dmg_rows if r["root_id"].startswith("SB")]
        check_d_ks = sorted({r["_k"] for r in dmg_rows[:10]} | {r["_k"] for r in nor_dmg[:6]})
        hs_tv_f32 = p_tv.hs.astype(np.float32, copy=False)
        for k in check_d_ks:
            ia, ib = int(data_tv["i"][k]), int(data_tv["j"][k])
            id1, id2 = p_tv.rows[ia]["genetic_id"], p_tv.rows[ib]["genetic_id"]
            tid = id2 if id1 in root_set else id1
            scales = fit_tv.adjustment[:, ia, ib]
            tv_ov = int(fit_tv.overlap[1, ia, ib])
            def _markers_tv(mode, _c, start, end, indices, _k=k):
                fac = data_tv["factor"][int(mode == "tv"), _k, data_tv["index"][start:end][indices]]
                return np.ascontiguousarray(hs_tv_f32[start:end][indices] * fac, np.float32)
            h_dir, tr_dir = run_pair_hmm(
                lib_hmm, p_tv.g[ia], p_tv.g[ib], p_tv.slices, p_tv.cm, p_tv.freq, _markers_tv, p_tv.tv,
                float(scales[0]), float(scales[1]), tv_ov,
            )
            coinc12 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= WIDTH]
            coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
            cm12 = round(sum((y - x) / 100.0 for _, x, y in coinc12), 2)
            cm8 = round(sum((y - x) / 100.0 for _, x, y in coinc8), 2)
            max_hmm8_by_target[tid] = max(max_hmm8_by_target[tid], cm8)
            stab_rows.append(dict(
                pair_role="cross:dsminus_tv_top",
                scoring_mode="tv_only_dsminus",
                id1=id1, id2=id2,
                reg_ratio=round(float(data_tv["ratio"][0, k]), 6),
                reg_ratio_tv=round(float(data_tv["ratio"][1, k]), 6),
                reg_z=round(float(data_tv["z"][0, k]), 4),
                reg_z_tv=round(float(data_tv["z"][1, k]), 4),
                priority_votes="NA",
                evidence="tv_only_check",
                hmm_llr_all=round(float(h_dir["llr_all"]), 3),
                hmm_llr_tv=round(float(h_dir["llr_tv"]), 3),
                coinc_ge12_cm=cm12,
                coinc_ge8_cm=cm8,
                coinc_ge8_tracts=encode(coinc8) if coinc8 else "none",
            ))

    # Summarize all 31 targets into a compact single-row-per-individual table
    summary_31 = []
    for t in targets:
        gid = t["genetic_id"]
        b = best_per_target[gid]
        nb = nor_best_per_target[gid]
        is_dmg = t["damage"] == "1"
        summary_31.append(dict(
            target_id=gid,
            master_id=t["master_id"],
            master_in_17p=t["master_in_17p"],
            country=t["country"],
            mean_ce=t["mean_ce"],
            locality=t["locality"],
            scoring_mode="tv_only_dsminus" if is_dmg else "all_and_tv",
            best_root=b["root_id"],
            best_overlap_tv=b["tv"],
            best_reg_ratio=b["reg_ratio"],
            best_reg_ratio_tv=b["reg_ratio_tv"],
            best_reg_z=b["reg_z"],
            best_reg_z_tv=b["reg_z_tv"],
            triggered=b["triggered"],
            norwich_best_root=nb["root_id"],
            norwich_reg_z=nb["reg_z"],
            norwich_reg_z_tv=nb["reg_z_tv"],
            max_hmm_coinc_ge8_cm=max_hmm8_by_target.get(gid, 0.0),
        ))

    write_tsv(
        args.out_dir / "addendum_post1000_med_controls.tsv",
        [{k: v for k, v in r.items() if k != "_k"} for r in ctrl_out],
        ["control_label", "id1", "id2", "overlap", "tv", "reg_ratio", "reg_z", "reg_z_tv", "triggered"],
    )
    write_tsv(
        args.out_dir / "addendum_post1000_med_best_per_target.tsv",
        summary_31,
        ["target_id", "master_id", "master_in_17p", "country", "mean_ce", "locality", "scoring_mode",
         "best_root", "best_overlap_tv", "best_reg_ratio", "best_reg_ratio_tv", "best_reg_z", "best_reg_z_tv",
         "triggered", "norwich_best_root", "norwich_reg_z", "norwich_reg_z_tv", "max_hmm_coinc_ge8_cm"],
    )
    write_tsv(
        args.out_dir / "addendum_post1000_med_stability_hmm.tsv",
        stab_rows,
        ["pair_role", "scoring_mode", "id1", "id2", "reg_ratio", "reg_ratio_tv", "reg_z", "reg_z_tv",
         "priority_votes", "evidence", "hmm_llr_all", "hmm_llr_tv", "coinc_ge12_cm", "coinc_ge8_cm", "coinc_ge8_tracts"],
    )
    write_tsv(
        args.out_dir / "addendum_post1000_med_raw_audit.tsv",
        raw_audits,
        ["id1", "id2", "chrom", "start_cm", "end_cm", "len_cm", "n_all_in", "ratio_all_vs_chr_bg",
         "n_tv_in", "ratio_tv_vs_chr_bg", "verdict"],
    )
    prov_rows = [
        dict(key="adaptive_kinship_version", value=AK_VERSION),
        dict(key="aadr_anno_sha256", value=sha256_file(anno)),
        dict(key="net_merged_sha256", value=sha256_file(args.net_dir / "merged.jsonl")),
        dict(key="net_projection_sha256", value=sha256_file(args.net_dir / "context/merged/projection.jsonl")),
        dict(key="unpaneled_rows", value=str(len(raw_targets))),
        dict(key="distinct_targets", value=str(len(targets))),
        dict(key="truly_new_targets_not_in_17p", value=str(n_new_mids)),
        dict(key="udg_pairs_scored", value=str(len(cross_pairs))),
        dict(key="dsminus_tv_pairs_scored", value=str(len(dmg_pairs))),
        dict(key="gate1_sb605_tv_conc", value=str(gate1_checks["tv_conc_SB605.SG"])),
        dict(key="gate1_sb676_tv_conc", value=str(gate1_checks["tv_conc_SB676.SG"])),
        dict(key="gate1_roq7_i14852_tv_mm", value=str(gate1_checks["roq7_i14852_tv_mm"])),
    ]
    write_tsv(args.out_dir / "addendum_post1000_med_provenance.tsv", prov_rows, ["key", "value"])
    log(
        f"Addendum complete in {monotonic()-t0:.1f}s: {len(targets)} distinct targets "
        f"({len(cross_pairs)} UDG pairs + {len(dmg_pairs)} ds.minus TV pairs), "
        f"triggers={sum(r['triggered'] for r in summary_31)}, raw_audits={len(raw_audits)}."
    )


if __name__ == "__main__":
    main()
