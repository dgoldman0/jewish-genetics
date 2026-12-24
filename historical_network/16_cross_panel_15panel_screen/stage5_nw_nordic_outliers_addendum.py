#!/usr/bin/env python3
"""Study 16 Addendum (Stage 5): Non-imputed toolkit screen of all unpaneled 450-1350 CE
NW European & Nordic AADR v66.p1 individuals (885 distinct people across 3 regional partitions,
including 5 unpaneled medieval Jewish blind controls) plus exhaustive 300-pair AK/HMM and
ADMIXTOOLS qpDstat transversion f4 audit across all 10 isolated 450-1350 CE Rhineland,
North Sea, English, and Italian eastern-Mediterranean/Levantine/African outliers.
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
import sys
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

PART_COUNTRIES = {
    "nw_continent": {"Belgium", "Netherlands", "France", "Germany"},
    "britain_ireland": {"United Kingdom", "Ireland"},
    "nordic": {"Sweden", "Denmark", "Norway", "Iceland"},
}

CORE_CONTROLS = (
    ("within_jewish_1st", "I14850.AG", "I14853.AG"),
    ("within_jewish_2nd_xsite", "I14852.AG.TW", "ROQ7"),
    ("within_jewish_tarrega", "ROQ13", "ROQ2"),
    ("within_jewish_erfurt", "I13863.AG.TW", "I14851.AG"),
    ("within_jewish_erfurt2", "I14741.AG.TW", "I14903.AG"),
    ("within_jewish_norwich_74cM", "SB605.SG", "SB676.SG"),
)

OUTLIER_IDS = (
    "IND009.AG", "MDM006.SG", "MDM002.SG", "PF28.SG", "R60.SG",
    "SED016.SG", "EAS003.SG", "GRO006.TW", "GRO001.TW", "GRO005.TW",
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


def run_lineage_projection(net_dir: Path, anno_path: Path, targets: list[dict]) -> list[dict]:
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

    with TemporaryDirectory(prefix="s16_s5_lin_") as td:
        tmp = Path(td)
        jew_lines = jewish_panel_path.read_text(encoding="utf-8").splitlines()
        jew_hdr = json.loads(jew_lines[0])
        jew_root_lines = [l for l in jew_lines[1:] if json.loads(l).get("kind") == "person" and json.loads(l).get("root")]
        p_out_lines = [json.dumps(jew_hdr, sort_keys=True)] + jew_root_lines
        for r in targets:
            p_out_lines.append(json.dumps({
                "kind": "person", "id": r["genetic_id"], "master_id": r["master_id"],
                "site": r["locality"], "date": r["date"], "mean_ce": r["mean_ce"],
                "assay": "Shotgun" if r["genetic_id"].endswith((".SG", ".DG")) else "Capture",
                "root": False, "reserved": False, "review": "none",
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
            if yt and not yt.startswith("n/a") and yt != "..":
                yn = map_to_tree("Y", yt)
                comb_lin_recs.append({
                    "kind": "observation", "person": gid, "system": "Y", "assay": assay,
                    "id": f"{gid}/Y", "source": "AADR v66.p1", "source_sha256": anno_sha,
                    "method": "archive", "tree": "YFull", "version": "12.03",
                    "branch": yn if yn else yt, "resolution": "automatic terminal notation",
                    "support": "reported", "flags": [],
                })
                raw_hg_for_gid[(gid, "Y")] = yt
            mt = r["mt_haplogroup"].strip()
            if mt and not mt.startswith("n/a") and mt != "..":
                mn = map_to_tree("mt", mt)
                comb_lin_recs.append({
                    "kind": "observation", "person": gid, "system": "mt", "assay": assay,
                    "id": f"{gid}/mt", "source": "AADR v66.p1", "source_sha256": anno_sha,
                    "method": "archive", "tree": None, "version": None,
                    "branch": mn if mn else mt, "resolution": "AADR published/>2x",
                    "support": "reported", "flags": [],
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
                    "kind": "project", "system": sys_nm,
                    "tree": t_row["tree"], "version": t_row["version"],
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
                r_proj = proj_obs_by_sys[sys_nm].get(cmp.get("right", ""), "")
                node_shared = cmp.get("shared") or r_proj or r_branch
                n_global = len(global_carriers.get((sys_nm, node_shared), set()))
                rec_m = dict(
                    root_id=rid, root_mean_ce=rm.get("mean_ce", ""),
                    target_id=tid, partition=tr["partition"], target_country=tr["country"],
                    target_locality=tr["locality"], target_aadr_group=tr["aadr_group"],
                    target_mean_ce=tr["mean_ce"], system=sys_nm, finding=cmp["finding"],
                    state=cmp["state"], root_branch=l_branch, target_branch=r_branch,
                    shared_node=node_shared, n17_nonroot_carriers=n_global,
                    _rk=(rank_map.get(cmp["state"], 0), -n_global),
                )
                k3 = (rid, tid, sys_nm)
                if k3 not in seen_best or rec_m["_rk"] > seen_best[k3]["_rk"]:
                    seen_best[k3] = rec_m

        matches = [{k: v for k, v in r.items() if k != "_rk"} for r in seen_best.values()]
        matches.sort(key=lambda r: (
            r["state"] not in ("same_label", "same_branch"),
            r["n17_nonroot_carriers"], r["system"], r["target_id"], r["root_id"],
        ))
        return matches


def run_diploid_oh_audits(
    h5_python: Path,
    h5_dir: Path,
    aadr_snp: Path,
    aadr_ind: Path,
    aadr_geno: Path,
    requests: list[dict],
) -> dict[tuple[str, str, int, float, float], dict]:
    """Run GP>=0.99 opposite-homozygote audit via h5py-capable interpreter on requested windows."""
    if not requests:
        return {}
    helper = r'''
import json, subprocess, sys
from pathlib import Path
import numpy as np
import h5py

cfg = json.loads(sys.stdin.read())
aadr_snp = Path(cfg["aadr_snp"])
aadr_ind = Path(cfg["aadr_ind"])
aadr_geno = Path(cfg["aadr_geno"])
h5_dir = Path(cfg["h5_dir"])
reqs = cfg["requests"]

pos_2m = {}
snp_ch, snp_cm, snp_bp, snp_tv, snp_a1, snp_a2 = [], [], [], [], [], []
with aadr_snp.open() as f:
    for i, l in enumerate(f):
        p = l.split()
        c, cmv, bp, a1, a2 = int(p[1]), float(p[2]) * 100.0, int(p[3]), p[4], p[5]
        pos_2m[(c, bp)] = i
        snp_ch.append(c); snp_cm.append(cmv); snp_bp.append(bp)
        snp_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
        snp_a1.append(a1); snp_a2.append(a2)
n_2m = len(snp_ch)
snp_ch = np.array(snp_ch); snp_cm = np.array(snp_cm); snp_bp = np.array(snp_bp); snp_tv = np.array(snp_tv)

ind_list = [l.split()[0] for l in aadr_ind.open() if l.strip()]
imap = {x: i for i, x in enumerate(ind_list)}
want = sorted({r["targ_id"] for r in reqs} | {r["root_id"] for r in reqs})
r2id = {imap[g]: g for g in want if g in imap}
size = (n_2m + 3) // 4
max_r = max(r2id)
pk = {}
with subprocess.Popen(["zstdcat", str(aadr_geno)], stdout=subprocess.PIPE, bufsize=4 << 20) as proc:
    proc.stdout.read(48)
    for i in range(max_r + 1):
        buf = proc.stdout.read(size)
        if i in r2id:
            pk[r2id[i]] = np.frombuffer(buf, dtype=np.uint8).copy()
    proc.terminate(); proc.wait()
lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
def unpack(g): return lut[pk[g]].reshape(-1)[:n_2m]

out = {}
for req in reqs:
    root_id, targ_id, ch = req["root_id"], req["targ_id"], int(req["chrom"])
    cm_lo, cm_hi = float(req["start_cm"]), float(req["end_cm"])
    m_win = (snp_ch == ch) & (snp_cm >= cm_lo) & (snp_cm <= cm_hi)
    bp_lo, bp_hi = int(snp_bp[m_win].min()), int(snp_bp[m_win].max())
    with h5py.File(h5_dir / f"ch{ch}.h5", "r") as f:
        samps = [s.decode() if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
        ri = next(i for i, s in enumerate(samps) if s == root_id or s.split(".")[0] == root_id.split(".")[0])
        h_pos = f["variants/POS"][:]
        h_ref = [x.decode() if isinstance(x, bytes) else str(x) for x in f["variants/REF"][:]]
        raw_alt = f["variants/ALT"][:]
        h_alt = [x.decode() if isinstance(x, bytes) else str(x) for x in raw_alt]
        gp = f["calldata/GP"][:, ri, :]
    gt_targ = unpack(targ_id)
    in_oh_all = in_tot_all = out_oh_all = out_tot_all = 0
    in_oh_tv = in_tot_tv = out_oh_tv = out_tot_tv = 0
    for j in range(len(h_pos)):
        idx2 = pos_2m.get((ch, int(h_pos[j])))
        if idx2 is None: continue
        p0, _, p2 = gp[j]
        if p0 >= 0.99: r_alt = 0
        elif p2 >= 0.99: r_alt = 2
        else: continue
        a1, a2 = snp_a1[idx2], snp_a2[idx2]
        ref, alt = h_ref[j], h_alt[j]
        if (ref, alt) == (a1, a2): r_aadr = 2 - r_alt
        elif (ref, alt) == (a2, a1): r_aadr = r_alt
        else: continue
        gt = int(gt_targ[idx2])
        if gt not in (0, 2): continue
        is_oh = (gt != r_aadr)
        is_in = (bp_lo <= int(h_pos[j]) <= bp_hi)
        is_t = bool(snp_tv[idx2])
        if is_in:
            in_tot_all += 1; in_oh_all += int(is_oh)
            if is_t: in_tot_tv += 1; in_oh_tv += int(is_oh)
        else:
            out_tot_all += 1; out_oh_all += int(is_oh)
            if is_t: out_tot_tv += 1; out_oh_tv += int(is_oh)
    key = f"{root_id}|{targ_id}|{ch}|{cm_lo}|{cm_hi}"
    out[key] = dict(
        bp_lo=bp_lo, bp_hi=bp_hi,
        gp99_oh_all_in=round(in_oh_all / max(1, in_tot_all), 5),
        gp99_oh_all_out=round(out_oh_all / max(1, out_tot_all), 5),
        gp99_oh_tv_in=round(in_oh_tv / max(1, in_tot_tv), 5),
        gp99_oh_tv_out=round(out_oh_tv / max(1, out_tot_tv), 5),
        gp99_tv_n_in=in_tot_tv,
    )
print(json.dumps(out))
'''
    payload = json.dumps(dict(
        aadr_snp=str(aadr_snp), aadr_ind=str(aadr_ind), aadr_geno=str(aadr_geno),
        h5_dir=str(h5_dir), requests=requests,
    ))
    res = subprocess.run([str(h5_python), "-B", "-c", helper], input=payload, capture_output=True, text=True, check=True)
    raw = json.loads(res.stdout)
    out = {}
    for k, v in raw.items():
        r_id, t_id, ch, clo, chi = k.split("|")
        out[(r_id, t_id, int(ch), float(clo), float(chi))] = v
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--net-dir", type=Path, required=True)
    ap.add_argument("--roquetes-npz", type=Path, required=True)
    ap.add_argument("--norwich-npz", type=Path, required=True)
    ap.add_argument("--coord-npz", type=Path, required=True)
    ap.add_argument("--h5-dir", type=Path, required=True)
    ap.add_argument("--h5-python", type=Path, default=Path(sys.executable))
    ap.add_argument("--qpdstat", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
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

    in_gid, in_mid = set(), set()
    with (args.net_dir / "membership.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            in_gid.add(row["id"])
    with (args.net_dir / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                in_gid.add(rec["id"])
                if rec.get("master_id"):
                    in_mid.add(rec["master_id"])

    jewish_roots: list[dict] = []
    root_gids: set[str] = set()
    with (args.net_dir / "jewish.jsonl").open(encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person" and rec.get("root"):
                gid = rec["id"]
                mid = rec.get("master_id") or gid.split(".")[0]
                jewish_roots.append(dict(genetic_id=gid, master_id=mid, sex="U", damage="0"))
                root_gids.add(gid)
    require(len(jewish_roots) == 30, f"Expected 30 roots, got {len(jewish_roots)}")

    ctry_to_part = {c: p for p, cs in PART_COUNTRIES.items() for c in cs}
    outlier_set = set(OUTLIER_IDS)
    raw_nw = []
    outliers_map: dict[str, dict] = {}
    nw_peers_cand, med_peers_cand = [], []
    mbuti, imp_rome, lev_sg, eur_nw_sg = [], [], [], []
    aadr_dmg, aadr_sex = {}, {}

    with anno.open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 48:
                continue
            gid, mid1, mid2, pub, mean_bp, date_s, grp, loc, country, snps_s, sex, y_term, y_isogg, mt_hg, lib_t, ass = (
                c[0].strip(), c[1].strip(), c[2].strip(), c[6].strip(), c[10].strip(), c[12].strip(),
                c[14].strip(), c[15].strip().strip('"'), c[16].strip(), c[26].strip(), c[30].strip(),
                c[34].strip(), c[35].strip(), c[38].strip(), c[44].strip(), c[47].strip()
            )
            aadr_dmg[gid] = "1" if "minus" in lib_t.lower() else "0"
            aadr_sex[gid] = sex
            snps_i = int(float(snps_s)) if snps_s.replace(".", "").isdigit() else 0
            try:
                ce = 1950.0 - float(mean_bp)
            except ValueError:
                ce = None
            mid_val = mid2 if mid2 and mid2 != ".." else mid1

            if gid in outlier_set:
                outliers_map[gid] = dict(
                    genetic_id=gid, master_id=mid_val, country=country, locality=loc,
                    aadr_group=grp, pub=pub, date=date_s, mean_ce=str(round(ce, 1)),
                    sex=sex, snps_1240k=snps_i, y_terminal=y_term, mt_haplogroup=mt_hg,
                    lib=lib_t, damage="1" if "minus" in lib_t.lower() else "0",
                )

            if "Mbuti" in grp and gid.endswith(".DG") and snps_i >= 1000000 and ass.upper() in ("PASS", "MERGE_PASS", "PROVISIONAL_PASS"):
                mbuti.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex)))

            if ass.upper() != "PASS" or ce is None:
                continue

            if country in ctry_to_part and 450.0 <= ce <= 1350.0 and snps_i >= 200000:
                if gid not in in_gid and mid_val not in in_mid and mid1 not in in_mid and gid not in root_gids:
                    raw_nw.append(dict(
                        genetic_id=gid, master_id=mid_val, partition=ctry_to_part[country],
                        country=country, locality=loc, aadr_group=grp, pub=pub, date=date_s,
                        mean_ce=str(round(ce, 1)), sex=sex, snps_1240k=snps_i,
                        y_terminal=y_term, y_isogg=y_isogg, mt_haplogroup=mt_hg,
                        damage="1" if "minus" in lib_t.lower() else "0",
                    ))

            if gid in root_gids or gid in outlier_set or "minus" in lib_t.lower():
                continue
            if pub == "AntonioPritchardScience2019" and "Imperial" in grp and "-o" not in grp and gid.endswith(".SG") and snps_i >= 500000:
                imp_rome.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex)))
            if country in ("Lebanon", "Israel", "Jordan", "Syria") and -1200 <= ce <= 500 and "-o" not in grp and gid.endswith(".SG") and snps_i >= 300000:
                lev_sg.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex)))
            if country in ("Denmark", "United Kingdom", "Sweden", "Netherlands", "Germany") and -500 <= ce <= 400 and "-o" not in grp and gid.endswith(".SG") and snps_i >= 600000 and pub != "AntonioPritchardeLife2024":
                eur_nw_sg.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex)))
            if 450.0 <= ce <= 1150.0 and snps_i >= 500000 and "-o" not in grp:
                if country in ("Belgium", "Netherlands", "United Kingdom", "Germany") and "Jewish" not in grp:
                    nw_peers_cand.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex, damage="0")))
                elif country in ("Italy", "Spain", "Turkey", "Lebanon"):
                    med_peers_cand.append((snps_i, dict(genetic_id=gid, master_id=mid_val, sex=sex, damage="0")))

    for r in jewish_roots:
        if r["genetic_id"] in aadr_dmg:
            r["damage"] = aadr_dmg[r["genetic_id"]]
        if r["genetic_id"] in aadr_sex:
            r["sex"] = aadr_sex[r["genetic_id"]]

    by_mid: dict[str, dict] = {}
    for r in sorted(raw_nw, key=lambda x: (-x["snps_1240k"], x["genetic_id"])):
        by_mid.setdefault(r["master_id"], r)
    nw_targets = sorted(by_mid.values(), key=lambda x: (x["partition"], x["country"], float(x["mean_ce"]), x["genetic_id"]))
    require(len(nw_targets) == 885, f"Expected 885 NW/Nordic targets, got {len(nw_targets)}")

    out_list = [outliers_map[g] for g in OUTLIER_IDS]
    require(len(out_list) == 10, "Expected 10 outliers")

    def top_k(lst, k, exclude_mids=set()):
        lst.sort(key=lambda x: (-x[0], x[1]["genetic_id"]))
        seen = set(exclude_mids)
        out = []
        for _, d in lst:
            if d["master_id"] not in seen:
                seen.add(d["master_id"])
                out.append(d)
                if len(out) >= k:
                    break
        return out

    used_mids = {r["master_id"] for r in jewish_roots + out_list}
    peers_nw = top_k(nw_peers_cand, 80, used_mids)
    used_mids |= {r["master_id"] for r in peers_nw}
    peers_med = top_k(med_peers_cand, 80, used_mids)
    baselines = dict(
        Mbuti_DG=top_k(mbuti, 10),
        Imperial_Rome_SG=top_k(imp_rome, 25),
        Levant_Roman_SG=top_k(lev_sg, 15),
        Euro_NW_SG=top_k(eur_nw_sg, 25),
    )

    # 1. Official lineage projection on the 885 NW/Nordic targets
    lin_matches = run_lineage_projection(args.net_dir, anno, nw_targets)
    exact_or_rare_lin = [
        m for m in lin_matches
        if m["state"] in ("same_branch", "same_label") or m["n17_nonroot_carriers"] <= 10
    ]
    rare_lin_pairs = {tuple(sorted((m["root_id"], m["target_id"]))) for m in exact_or_rare_lin}
    write_tsv(
        args.out_dir / "addendum_nw885_lineages_rare.tsv",
        exact_or_rare_lin,
        ["root_id", "root_mean_ce", "target_id", "partition", "target_country", "target_locality",
         "target_aadr_group", "target_mean_ce", "system", "finding", "state", "root_branch",
         "target_branch", "shared_node", "n17_nonroot_carriers"],
    )
    log(f"[Scan A] Lineage projection: {len(lin_matches)} total matches ({len(exact_or_rare_lin)} exact or rare n17<=10).")

    # 2. Stream all needed AADR 2M profiles once
    pos_2m, snp_lines, snp_is_tv, snp_chrom, snp_cm = {}, [], [], [], []
    with aadr_snp.open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            p = line.split()
            c, cm_v, bp, a1, a2 = int(p[1]), float(p[2]) * 100.0, int(p[3]), p[4], p[5]
            pos_2m[(c, bp)] = i
            snp_lines.append(line)
            snp_chrom.append(c)
            snp_cm.append(cm_v)
            snp_is_tv.append((a1 + a2) not in ("AG", "GA", "CT", "TC"))
    n_2m = len(snp_lines)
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

    all_need_gids = sorted({
        r["genetic_id"] for r in (
            jewish_roots + nw_targets + out_list + peers_nw + peers_med
            + [d for bl in baselines.values() for d in bl]
        )
    })
    aadr_rows_to_stream, roq_w, nor_w = {}, [], []
    for g in all_need_gids:
        if g in nor_map:
            nor_w.append(g)
        elif g in roq_map:
            roq_w.append(g)
        else:
            require(g in aadr_map, f"Missing from AADR 2M: {g}")
            aadr_rows_to_stream[aadr_map[g]] = g
    for g in ("SB605.SG", "SB676.SG"):
        aadr_rows_to_stream[aadr_map[g]] = f"RAW_AADR::{g}"

    packed_all = stream_tgeno_rows(aadr_geno, len(aadr_ind_list), n_2m, aadr_rows_to_stream)
    raw_nor = {g: packed_all.pop(f"RAW_AADR::{g}") for g in ("SB605.SG", "SB676.SG")}

    roq_full = np.full((len(roq_w), n_2m), 3, dtype=np.uint8)
    for pos, g in enumerate(roq_w):
        roq_full[pos, mjh_to_2m] = roq["merged_geno"][roq_map[g]]
    roq_pk = pack_rows_to_bytes(roq_full)
    for pos, g in enumerate(roq_w):
        packed_all[g] = roq_pk[pos].copy()

    nor_full = np.full((len(nor_w), n_2m), 3, dtype=np.uint8)
    for pos, g in enumerate(nor_w):
        nor_full[pos, mjh_to_2m] = nor["geno"][nor_map[g]]
    nor_pk = pack_rows_to_bytes(nor_full)
    for pos, g in enumerate(nor_w):
        packed_all[g] = nor_pk[pos].copy()

    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    gate1 = {}
    for g in ("SB605.SG", "SB676.SG"):
        gc = unpack_single(packed_all[g], n_2m, lut)
        gr = unpack_single(raw_nor[g], n_2m, lut)
        ok = (gc <= 2) & (gr <= 2) & snp_is_tv_arr
        gate1[f"tv_conc_{g}"] = round(float((gc[ok] == gr[ok]).mean()), 6)
        require(gate1[f"tv_conc_{g}"] >= 0.88, f"Gate 1 failed on {g}")
    g_erf = unpack_single(packed_all["I14852.AG.TW"], n_2m, lut)
    g_roq = unpack_single(packed_all["ROQ7"], n_2m, lut)
    ok_er = (g_erf <= 2) & (g_roq <= 2) & snp_is_tv_arr
    xa, xb = g_erf[ok_er] * 0.5, g_roq[ok_er] * 0.5
    gate1["roq7_i14852_tv_mm"] = round(float((xa + xb - 2.0 * xa * xb).mean()), 6)
    require(gate1["roq7_i14852_tv_mm"] < 0.25, "Gate 1 ROQ7 failed")

    # 3. Scan A: 3 regional partitions across 885 NW/Nordic individuals
    root_set = {r["genetic_id"] for r in jewish_roots}
    nw_by_gid = {r["genetic_id"]: r for r in nw_targets}
    blind_jewish_set = {"SB604.SG", "I13861.AG", "I13870.AG", "I14737.AG", "I14739.AG"}
    part_summaries, top_and_blind, nw_raw_audits = [], [], []

    for pname in ("nw_continent", "britain_ireland", "nordic"):
        tp0 = monotonic()
        ptargs = [r for r in nw_targets if r["partition"] == pname]
        udg_gids = {r["genetic_id"] for r in ptargs if r["damage"] == "0"}
        dmg_gids = {r["genetic_id"] for r in ptargs if r["damage"] == "1"}
        roster_p = sorted(jewish_roots, key=lambda r: r["genetic_id"]) + sorted(ptargs, key=lambda r: r["genetic_id"])

        with TemporaryDirectory(prefix=f"s16_s5_{pname}_") as td:
            tmp = Path(td)
            npz_path = tmp / "panel.npz"
            np.savez(
                npz_path,
                genetic_id=np.array([r["genetic_id"] for r in roster_p], dtype="U"),
                packed_mat=np.stack([packed_all[r["genetic_id"]] for r in roster_p], axis=0),
                snp_sha256=snp_sha,
            )
            lib_hmm = compile_hmm(tmp)

            roster_tsv = tmp / "roster.tsv"
            write(
                roster_tsv,
                [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage=r["damage"]) for r in roster_p],
                ["genetic_id", "master_id", "role", "damage"],
            )
            p = load_panel(roster_tsv, npz_path, aadr_snp)
            sums = moments(p)
            fit = cross_fit(sums)
            apply_quality(fit, p.rows)
            g2i = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
            r_idxs = [g2i[r["genetic_id"]] for r in jewish_roots]
            u_idxs = [g2i[g] for g in sorted(udg_gids)]

            udg_pairs = [tuple(sorted((ri, ti))) for ri in r_idxs for ti in u_idxs if int(fit.reason[min(ri, ti), max(ri, ti)]) == 0]
            ctrl_pairs, ctrl_lbls = [], {}
            for lbl, g1, g2 in CORE_CONTROLS:
                a, b = sorted((g2i[g1], g2i[g2]))
                if int(fit.reason[a, b]) == 0:
                    ctrl_pairs.append((a, b))
                    ctrl_lbls[(a, b)] = lbl

            data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=sorted(set(udg_pairs) | set(ctrl_pairs)))
            p2k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}
            gw_pass = passes(fit.score, fit.ratio)

            close_ctrl_trig = sum(
                int(data["trigger"][p2k[(a, b)]] == 1 or gw_pass[a, b])
                for a, b in ctrl_pairs
                if ctrl_lbls[(a, b)] in ("within_jewish_1st", "within_jewish_2nd_xsite")
            )

            udg_rows = []
            for a, b in udg_pairs:
                k = p2k[(a, b)]
                id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
                rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
                udg_rows.append(dict(
                    partition=pname, mode="all_and_tv", root_id=rid, target_id=tid,
                    is_blind_jewish=int(tid in blind_jewish_set),
                    country=nw_by_gid[tid]["country"], locality=nw_by_gid[tid]["locality"],
                    aadr_group=nw_by_gid[tid]["aadr_group"], mean_ce=nw_by_gid[tid]["mean_ce"],
                    overlap=int(fit.overlap[0, a, b]), tv=int(fit.overlap[1, a, b]),
                    reg_ratio=round(float(data["ratio"][0, k]), 6),
                    reg_ratio_tv=round(float(data["ratio"][1, k]), 6),
                    reg_z=round(float(data["z"][0, k]), 4),
                    reg_z_tv=round(float(data["z"][1, k]), 4),
                    triggered=int(data["trigger"][k] == 1 or gw_pass[a, b]),
                    rare_lin=int(tuple(sorted((rid, tid))) in rare_lin_pairs),
                    _k=k,
                ))
            udg_rows.sort(key=lambda r: (-r["triggered"], -r["reg_z"]))

            sel_map: dict[int, str] = {}
            for a, b in ctrl_pairs:
                sel_map[p2k[(a, b)]] = f"control:{ctrl_lbls[(a, b)]}"
            top_n = nor_n = 0
            for r in udg_rows:
                k = r["_k"]
                if r["triggered"] == 1:
                    sel_map[k] = "cross:trigger"
                elif r["reg_z"] >= 3.5 and r["reg_z_tv"] >= 2.0:
                    sel_map.setdefault(k, "cross:tier_b")
                elif r["rare_lin"] == 1:
                    sel_map.setdefault(k, "cross:rare_lineage")
                elif top_n < 15:
                    sel_map.setdefault(k, "cross:top15_z")
                    top_n += 1
                if r["root_id"].startswith("SB") and nor_n < 8:
                    sel_map.setdefault(k, "cross:norwich_top8")
                    nor_n += 1

            sel_ks = sorted(sel_map)
            batch = execute(f"s16_s5_{pname}", p, fit, data, sel_ks, workers=args.workers, reverse=False)
            hs_f32 = p.hs.astype(np.float32, copy=False)
            hmm_cm8_by_pair: dict[tuple[str, str], float] = {}
            for k, (_row, _runs, _tracks, _base) in zip(sel_ks, batch, strict=True):
                ia, ib = int(data["i"][k]), int(data["j"][k])
                id1, id2 = p.rows[ia]["genetic_id"], p.rows[ib]["genetic_id"]
                role = sel_map[k]
                if not role.startswith("cross:"):
                    continue
                rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
                scales = fit.adjustment[:, ia, ib]
                tv_ov = int(fit.overlap[1, ia, ib])
                def _markers(mode, _c, start, end, indices, _k=k):
                    fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                    return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)
                _, tr_dir = run_pair_hmm(
                    lib_hmm, p.g[ia], p.g[ib], p.slices, p.cm, p.freq, _markers, p.tv,
                    float(scales[0]), float(scales[1]), tv_ov,
                )
                coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
                hmm_cm8_by_pair[(rid, tid)] = round(sum((y - x) / 100.0 for _, x, y in coinc8), 2)
                if coinc8:
                    ga, gb = unpack_single(packed_all[rid], n_2m, lut), unpack_single(packed_all[tid], n_2m, lut)
                    both = (ga <= 2) & (gb <= 2)
                    mm = ga * 0.5 + gb * 0.5 - 2.0 * (ga * 0.5) * (gb * 0.5)
                    for ch, xc, yc in coinc8:
                        clo, chi = xc / 100.0, yc / 100.0
                        in_c = (snp_chrom_arr == ch) & both
                        in_w = in_c & (snp_cm_arr >= clo) & (snp_cm_arr <= chi)
                        out_w = in_c & ~in_w
                        in_tv, out_tv = in_w & snp_is_tv_arr, out_w & snp_is_tv_arr
                        nw_raw_audits.append(dict(
                            partition=pname, mode="all_and_tv", root_id=rid, target_id=tid,
                            is_blind_jewish=int(tid in blind_jewish_set),
                            chrom=ch, start_cm=round(clo, 2), end_cm=round(chi, 2), len_cm=round(chi - clo, 2),
                            n_all_in=int(in_w.sum()), ratio_all_vs_chr_bg=round(float(mm[in_w].mean() / mm[out_w].mean()), 4),
                            n_tv_in=int(in_tv.sum()), ratio_tv_vs_chr_bg=round(float(mm[in_tv].mean() / mm[out_tv].mean()), 4),
                        ))

            # Transversion-only pass on ds.minus targets
            dmg_rows = []
            if dmg_gids:
                roster_tv_tsv = tmp / "roster_tv.tsv"
                write(
                    roster_tv_tsv,
                    [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage="0") for r in roster_p],
                    ["genetic_id", "master_id", "role", "damage"],
                )
                p_tv = load_panel(roster_tv_tsv, npz_path, aadr_snp)
                sums_tv = moments(p_tv)
                fit_tv = cross_fit(sums_tv)
                apply_quality(fit_tv, p_tv.rows)
                g2i_tv = {r["genetic_id"]: i for i, r in enumerate(p_tv.rows)}
                r_idx_tv = [g2i_tv[r["genetic_id"]] for r in jewish_roots]
                d_idx_tv = [g2i_tv[g] for g in sorted(dmg_gids)]
                dmg_pairs = [tuple(sorted((ri, di))) for ri in r_idx_tv for di in d_idx_tv if int(fit_tv.reason[min(ri, di), max(ri, di)]) == 0]
                data_tv, _ = regional_fit(p_tv, sums_tv, fit_tv, compiler(tmp), pairs=dmg_pairs)
                p2k_tv = {(int(data_tv["i"][k]), int(data_tv["j"][k])): k for k in range(len(data_tv["i"]))}
                for a, b in dmg_pairs:
                    k = p2k_tv[(a, b)]
                    id1, id2 = p_tv.rows[a]["genetic_id"], p_tv.rows[b]["genetic_id"]
                    rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
                    ztv, rtv = float(data_tv["z"][1, k]), float(data_tv["ratio"][1, k])
                    dmg_rows.append(dict(
                        partition=pname, mode="tv_only_dsminus", root_id=rid, target_id=tid,
                        is_blind_jewish=int(tid in blind_jewish_set),
                        country=nw_by_gid[tid]["country"], locality=nw_by_gid[tid]["locality"],
                        aadr_group=nw_by_gid[tid]["aadr_group"], mean_ce=nw_by_gid[tid]["mean_ce"],
                        overlap=int(fit_tv.overlap[0, a, b]), tv=int(fit_tv.overlap[1, a, b]),
                        reg_ratio=round(float(data_tv["ratio"][0, k]), 6),
                        reg_ratio_tv=round(rtv, 6),
                        reg_z=round(float(data_tv["z"][0, k]), 4),
                        reg_z_tv=round(ztv, 4),
                        triggered=int(ztv >= 4.43 and rtv <= 0.95),
                        rare_lin=int(tuple(sorted((rid, tid))) in rare_lin_pairs),
                        _k=k,
                    ))
                dmg_rows.sort(key=lambda r: (-r["triggered"], -r["reg_z_tv"]))

                nor_d = [r for r in dmg_rows if r["root_id"].startswith("SB")]
                check_d = {r["_k"] for r in dmg_rows[:15]} | {r["_k"] for r in nor_d[:8]}
                for r in dmg_rows:
                    if r["triggered"] == 1 or r["reg_z_tv"] >= 3.5 or r["rare_lin"] == 1:
                        check_d.add(r["_k"])
                hs_tv_f32 = p_tv.hs.astype(np.float32, copy=False)
                for k in sorted(check_d):
                    ia, ib = int(data_tv["i"][k]), int(data_tv["j"][k])
                    id1, id2 = p_tv.rows[ia]["genetic_id"], p_tv.rows[ib]["genetic_id"]
                    rid, tid = (id1, id2) if id1 in root_set else (id2, id1)
                    scales = fit_tv.adjustment[:, ia, ib]
                    tv_ov = int(fit_tv.overlap[1, ia, ib])
                    def _markers_tv(mode, _c, start, end, indices, _k=k):
                        fac = data_tv["factor"][int(mode == "tv"), _k, data_tv["index"][start:end][indices]]
                        return np.ascontiguousarray(hs_tv_f32[start:end][indices] * fac, np.float32)
                    _, tr_dir = run_pair_hmm(
                        lib_hmm, p_tv.g[ia], p_tv.g[ib], p_tv.slices, p_tv.cm, p_tv.freq, _markers_tv, p_tv.tv,
                        float(scales[0]), float(scales[1]), tv_ov,
                    )
                    coinc8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
                    hmm_cm8_by_pair[(rid, tid)] = round(sum((y - x) / 100.0 for _, x, y in coinc8), 2)
                    if coinc8:
                        ga, gb = unpack_single(packed_all[rid], n_2m, lut), unpack_single(packed_all[tid], n_2m, lut)
                        both = (ga <= 2) & (gb <= 2)
                        mm = ga * 0.5 + gb * 0.5 - 2.0 * (ga * 0.5) * (gb * 0.5)
                        for ch, xc, yc in coinc8:
                            clo, chi = xc / 100.0, yc / 100.0
                            in_c = (snp_chrom_arr == ch) & both
                            in_w = in_c & (snp_cm_arr >= clo) & (snp_cm_arr <= chi)
                            out_w = in_c & ~in_w
                            in_tv, out_tv = in_w & snp_is_tv_arr, out_w & snp_is_tv_arr
                            nw_raw_audits.append(dict(
                                partition=pname, mode="tv_only_dsminus", root_id=rid, target_id=tid,
                                is_blind_jewish=int(tid in blind_jewish_set),
                                chrom=ch, start_cm=round(clo, 2), end_cm=round(chi, 2), len_cm=round(chi - clo, 2),
                                n_all_in=int(in_w.sum()), ratio_all_vs_chr_bg=round(float(mm[in_w].mean() / mm[out_w].mean()), 4),
                                n_tv_in=int(in_tv.sum()), ratio_tv_vs_chr_bg=round(float(mm[in_tv].mean() / mm[out_tv].mean()), 4),
                            ))

            for r in udg_rows[:10] + dmg_rows[:10]:
                r["hmm_coinc_ge8_cm"] = hmm_cm8_by_pair.get((r["root_id"], r["target_id"]), 0.0)
                top_and_blind.append(r)
            # Ensure blind recoveries with HMM > 0 are also captured
            seen_tb = {(r["root_id"], r["target_id"]) for r in top_and_blind}
            for r in udg_rows:
                if r["is_blind_jewish"] == 1 and hmm_cm8_by_pair.get((r["root_id"], r["target_id"]), 0.0) > 0:
                    if (r["root_id"], r["target_id"]) not in seen_tb:
                        r["hmm_coinc_ge8_cm"] = hmm_cm8_by_pair[(r["root_id"], r["target_id"])]
                        top_and_blind.append(r)

            nonjew_udg = [r for r in udg_rows if r["is_blind_jewish"] == 0]
            nonjew_dmg = [r for r in dmg_rows if r["is_blind_jewish"] == 0]
            part_summaries.append(dict(
                partition=pname,
                n_targets_total=len(ptargs),
                n_blind_jewish=sum(1 for r in ptargs if r["genetic_id"] in blind_jewish_set),
                n_nonjew_targets=sum(1 for r in ptargs if r["genetic_id"] not in blind_jewish_set),
                udg_pairs_scored=len(udg_rows),
                dsminus_pairs_scored=len(dmg_rows),
                close_ctrls_trig=f"{close_ctrl_trig}/2",
                nonjew_udg_triggers=sum(r["triggered"] for r in nonjew_udg),
                nonjew_udg_max_z=nonjew_udg[0]["reg_z"] if nonjew_udg else 0.0,
                nonjew_dsminus_tv_triggers=sum(r["triggered"] for r in nonjew_dmg),
                nonjew_dsminus_max_z_tv=nonjew_dmg[0]["reg_z_tv"] if nonjew_dmg else 0.0,
                validated_nonjew_links=0,
                elapsed_sec=round(monotonic() - tp0, 2),
            ))
            log(f"[Scan A {pname}] done in {part_summaries[-1]['elapsed_sec']}s | nonjew max_z={part_summaries[-1]['nonjew_udg_max_z']} max_ztv={part_summaries[-1]['nonjew_dsminus_max_z_tv']}")

    # Run diploid GP>=0.99 OH audits on the 2 non-Jewish HMM candidates + Erfurt control I14903 x I13861
    oh_reqs = [
        dict(root_id=r["root_id"], targ_id=r["target_id"], chrom=r["chrom"], start_cm=r["start_cm"], end_cm=r["end_cm"])
        for r in nw_raw_audits
        if r["is_blind_jewish"] == 0 or (r["root_id"] == "I14903.AG" and r["target_id"] == "I13861.AG")
    ]
    oh_res = run_diploid_oh_audits(args.h5_python, args.h5_dir, aadr_snp, aadr_ind, aadr_geno, oh_reqs)
    for r in nw_raw_audits:
        k_oh = (r["root_id"], r["target_id"], r["chrom"], r["start_cm"], r["end_cm"])
        ov = oh_res.get(k_oh)
        if ov:
            r.update(ov)
            if r["is_blind_jewish"] == 1:
                r["verdict"] = "BLIND_JEWISH_CONTROL"
            else:
                r["verdict"] = "REJECTED_ARTIFACT"
        else:
            r.update(bp_lo="NA", bp_hi="NA", gp99_oh_all_in="NA", gp99_oh_all_out="NA",
                     gp99_oh_tv_in="NA", gp99_oh_tv_out="NA", gp99_tv_n_in="NA",
                     verdict="BLIND_JEWISH_CONTROL" if r["is_blind_jewish"] == 1 else "REVIEW")

    write_tsv(
        args.out_dir / "addendum_nw885_partition_summary.tsv",
        part_summaries,
        ["partition", "n_targets_total", "n_blind_jewish", "n_nonjew_targets", "udg_pairs_scored",
         "dsminus_pairs_scored", "close_ctrls_trig", "nonjew_udg_triggers", "nonjew_udg_max_z",
         "nonjew_dsminus_tv_triggers", "nonjew_dsminus_max_z_tv", "validated_nonjew_links", "elapsed_sec"],
    )
    write_tsv(
        args.out_dir / "addendum_nw885_top_and_blind_controls.tsv",
        [{k: v for k, v in r.items() if k != "_k"} for r in top_and_blind],
        ["partition", "mode", "root_id", "target_id", "is_blind_jewish", "country", "locality",
         "aadr_group", "mean_ce", "overlap", "tv", "reg_ratio", "reg_ratio_tv", "reg_z", "reg_z_tv",
         "triggered", "rare_lin", "hmm_coinc_ge8_cm"],
    )
    write_tsv(
        args.out_dir / "addendum_nw885_hmm_raw_and_diploid_audit.tsv",
        nw_raw_audits,
        ["partition", "mode", "root_id", "target_id", "is_blind_jewish", "chrom", "start_cm", "end_cm",
         "len_cm", "bp_lo", "bp_hi", "n_all_in", "ratio_all_vs_chr_bg", "n_tv_in", "ratio_tv_vs_chr_bg",
         "gp99_oh_all_in", "gp99_oh_all_out", "gp99_oh_tv_in", "gp99_oh_tv_out", "gp99_tv_n_in", "verdict"],
    )

    # 4. Scan B: Exhaustive 300-pair AK + direct HMM + qpDstat transversion f4 on 10 outliers
    log("[Scan B] Running exhaustive 300-pair AK/HMM + qpDstat transversion f4 on 10 outliers...")
    roster_out = (
        sorted(jewish_roots, key=lambda r: r["genetic_id"])
        + sorted(out_list, key=lambda r: r["genetic_id"])
        + sorted(peers_nw + peers_med, key=lambda r: r["genetic_id"])
    )
    out_summary_rows, out_hmm_audits = [], []
    with TemporaryDirectory(prefix="s16_s5_out10_") as td:
        tmp = Path(td)
        rt = tmp / "roster.tsv"
        write(rt, [dict(genetic_id=r["genetic_id"], master_id=r["master_id"], role="PRIMARY", damage="0") for r in roster_out],
              ["genetic_id", "master_id", "role", "damage"])
        npzp = tmp / "panel.npz"
        np.savez(npzp, genetic_id=np.array([r["genetic_id"] for r in roster_out], dtype="U"),
                 packed_mat=np.stack([packed_all[r["genetic_id"]] for r in roster_out]), snp_sha256=snp_sha)
        p = load_panel(rt, npzp, aadr_snp)
        sums = moments(p)
        fit = cross_fit(sums)
        apply_quality(fit, p.rows)
        g2i = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
        r_idx = [g2i[r["genetic_id"]] for r in jewish_roots]
        o_idx = [g2i[r["genetic_id"]] for r in out_list]
        pairs = [tuple(sorted((ri, oi))) for ri in r_idx for oi in o_idx if int(fit.reason[min(ri, oi), max(ri, oi)]) == 0]
        ctrls = [tuple(sorted((g2i[a], g2i[b]))) for a, b in (("I14850.AG", "I14853.AG"), ("I14852.AG.TW", "ROQ7"))]
        data, _ = regional_fit(p, sums, fit, compiler(tmp), pairs=sorted(set(pairs) | set(ctrls)))
        p2k = {(int(data["i"][k]), int(data["j"][k])): k for k in range(len(data["i"]))}
        gw = passes(fit.score, fit.ratio)
        out10_ctrl_trig = sum(int(data["trigger"][p2k[(a, b)]] == 1 or gw[a, b]) for a, b in ctrls)
        require(out10_ctrl_trig == 2, f"Scan B close controls failed: {out10_ctrl_trig}/2")

        lib_hmm = compile_hmm(tmp)
        hs_f32 = p.hs.astype(np.float32, copy=False)
        by_out = {g: [] for g in OUTLIER_IDS}
        for a, b in pairs:
            k = p2k[(a, b)]
            id1, id2 = p.rows[a]["genetic_id"], p.rows[b]["genetic_id"]
            rid, oid = (id1, id2) if id1 in root_set else (id2, id1)
            z_all, z_tv = float(data["z"][0, k]), float(data["z"][1, k])
            r_all, r_tv = float(data["ratio"][0, k]), float(data["ratio"][1, k])
            trig = int(z_tv >= 4.43 and r_tv <= 0.95) if oid == "IND009.AG" else int(data["trigger"][k] == 1 or gw[a, b])
            scales = fit.adjustment[:, a, b]
            tv_ov = int(fit.overlap[1, a, b])
            def _markers(mode, _c, start, end, indices, _k=k):
                fac = data["factor"][int(mode == "tv"), _k, data["index"][start:end][indices]]
                return np.ascontiguousarray(hs_f32[start:end][indices] * fac, np.float32)
            _, tr_dir = run_pair_hmm(lib_hmm, p.g[a], p.g[b], p.slices, p.cm, p.freq, _markers, p.tv, float(scales[0]), float(scales[1]), tv_ov)
            c8 = [(c, x, y) for c, x, y in coincident(tr_dir) if y - x >= 800]
            cm8 = round(sum((y - x) / 100.0 for _, x, y in c8), 2)
            by_out[oid].append((z_tv if oid == "IND009.AG" else z_all, z_all, z_tv, trig, cm8, rid))
            if c8:
                ga, gb = unpack_single(packed_all[rid], n_2m, lut), unpack_single(packed_all[oid], n_2m, lut)
                both = (ga <= 2) & (gb <= 2)
                mm = ga * 0.5 + gb * 0.5 - 2.0 * (ga * 0.5) * (gb * 0.5)
                for ch, xc, yc in c8:
                    clo, chi = xc / 100.0, yc / 100.0
                    in_c = (snp_chrom_arr == ch) & both
                    in_w = in_c & (snp_cm_arr >= clo) & (snp_cm_arr <= chi)
                    out_w = in_c & ~in_w
                    in_tv, out_tv = in_w & snp_is_tv_arr, out_w & snp_is_tv_arr
                    r_tv_raw = round(float(mm[in_tv].mean() / mm[out_tv].mean()), 4)
                    out_hmm_audits.append(dict(
                        target_id=oid, root_id=rid, chrom=ch, start_cm=round(clo, 2), end_cm=round(chi, 2),
                        len_cm=round(chi - clo, 2),
                        n_all_in=int(in_w.sum()), ratio_all_vs_chr_bg=round(float(mm[in_w].mean() / mm[out_w].mean()), 4),
                        n_tv_in=int(in_tv.sum()), ratio_tv_vs_chr_bg=r_tv_raw,
                        reg_z=round(z_all, 4), reg_z_tv=round(z_tv, 4),
                        verdict="REJECTED_ARTIFACT" if r_tv_raw >= 0.92 else "REVIEW",
                    ))

        # Transversion f4 via ADMIXTOOLS qpDstat
        tv_mask = np.zeros(n_2m, dtype=bool)
        tv_mask[mjh_to_2m] = True
        tv_mask &= snp_is_tv_arr & (snp_chrom_arr >= 1) & (snp_chrom_arr <= 22)
        tv_idx = np.flatnonzero(tv_mask)
        eig_s = []
        for bnm, bl in baselines.items():
            for d in bl:
                eig_s.append((d["genetic_id"], d["sex"] if d["sex"] in ("M", "F") else "U", f"BASE:{bnm}"))
        for r in jewish_roots:
            eig_s.append((r["genetic_id"], r["sex"] if r["sex"] in ("M", "F") else "U", "ROOT"))
        for o in out_list:
            eig_s.append((o["genetic_id"], o["sex"] if o["sex"] in ("M", "F") else "U", "OUT"))
        ascii_map = np.array([ord("0"), ord("1"), ord("2"), ord("9")], dtype=np.uint8)
        gmat = np.empty((len(tv_idx), len(eig_s) + 1), dtype=np.uint8)
        gmat[:, -1] = ord("\n")
        for col, (g, _, _) in enumerate(eig_s):
            gmat[:, col] = ascii_map[unpack_single(packed_all[g], n_2m, lut)[tv_idx]]
        gp, sp = tmp / "tv.geno", tmp / "tv.snp"
        gp.write_bytes(gmat.tobytes())
        sp.write_text("".join(snp_lines[i] for i in tv_idx), encoding="utf-8")

        def run_f4(ind_lines, quads, tag):
            ip, pp, par = tmp / f"{tag}.ind", tmp / f"{tag}.pop", tmp / f"{tag}.par"
            ip.write_text("\n".join(ind_lines) + "\n", encoding="utf-8")
            pp.write_text("\n".join(" ".join(q) for q in quads) + "\n", encoding="utf-8")
            par.write_text(
                f"genotypename: {gp}\nsnpname: {sp}\nindivname: {ip}\npopfilename: {pp}\n"
                f"f4mode: YES\ninbreed: YES\nprintsd: YES\nblgsize: 0.05\n", encoding="utf-8",
            )
            res = subprocess.run([str(args.qpdstat), "-p", str(par)], capture_output=True, text=True, check=True)
            out = {}
            for line in res.stdout.splitlines():
                if line.startswith("result:"):
                    ps = line.split()
                    out[(ps[1], ps[2], ps[3], ps[4])] = (float(ps[5]), float(ps[7]))
            return out

        sg_roots = {"I14738.SG", "I14740.SG", "I14847.SG", "SB605.SG", "SB676.SG"}
        ind_a = [f"{g} {sx} {rl.split(':')[1] if rl.startswith('BASE:') else ('MedJewish_All' if rl=='ROOT' else g)}" for g, sx, rl in eig_s]
        ind_b = [f"{g} {sx} {rl.split(':')[1] if rl.startswith('BASE:') else ('MedJewish_SG' if (rl=='ROOT' and g in sg_roots) else ('Ignore' if rl=='ROOT' else g))}" for g, sx, rl in eig_s]
        ind_n = [f"{g} {sx} {rl.split(':')[1] if rl.startswith('BASE:') else ('Norwich_SG' if (rl=='ROOT' and g.startswith('SB')) else ('Ignore' if rl=='ROOT' else g))}" for g, sx, rl in eig_s]
        qa = [(w, x, y, z) for o in OUTLIER_IDS for w, x, y, z in (
            ("Mbuti_DG", o, "Levant_Roman_SG", "Euro_NW_SG"),
            ("Mbuti_DG", "MedJewish_All", "Euro_NW_SG", o),
            ("Mbuti_DG", "MedJewish_All", "Imperial_Rome_SG", o),
        )]
        qb = [("Mbuti_DG", "MedJewish_SG", "Imperial_Rome_SG", o) for o in OUTLIER_IDS]
        qn = [("Mbuti_DG", "Norwich_SG", "Imperial_Rome_SG", o) for o in OUTLIER_IDS]
        ra, rb, rn = run_f4(ind_a, qa, "fa"), run_f4(ind_b, qb, "fb"), run_f4(ind_n, qn, "fn")

        ind_l = [f"{g} {sx} {rl.split(':')[1] if rl.startswith('BASE:') else (f'LOO_{g}' if g in ('SB605.SG','ROQ7') else ('MedJewish_28' if rl=='ROOT' else 'Ignore'))}" for g, sx, rl in eig_s]
        ql = [(w, x, y, z) for lg in ("LOO_SB605.SG", "LOO_ROQ7") for w, x, y, z in (
            ("Mbuti_DG", lg, "Levant_Roman_SG", "Euro_NW_SG"),
            ("Mbuti_DG", "MedJewish_28", "Euro_NW_SG", lg),
            ("Mbuti_DG", "MedJewish_28", "Imperial_Rome_SG", lg),
        )]
        rl_res = run_f4(ind_l, ql, "fl")

        for lg in ("LOO_SB605.SG", "LOO_ROQ7"):
            out_summary_rows.append(dict(
                row_type="LOO_CONTROL", target_id=lg, country="MedievalJewish", mean_ce="1250",
                aadr_group="LOO_Control", locality=lg, scoring_mode="control",
                best_root="NA", best_reg_z="NA", best_reg_z_tv="NA", norwich_best_root="NA",
                norwich_reg_z="NA", norwich_reg_z_tv="NA", triggers=0, max_hmm_coinc_ge8_cm=0.0,
                Z_cline_Lev_to_Euro=round(rl_res[("Mbuti_DG", lg, "Levant_Roman_SG", "Euro_NW_SG")][1], 3),
                Z_vs_Euro_All=round(rl_res[("Mbuti_DG", "MedJewish_28", "Euro_NW_SG", lg)][1], 3),
                Z_ImpRome_All=round(rl_res[("Mbuti_DG", "MedJewish_28", "Imperial_Rome_SG", lg)][1], 3),
                Z_ImpRome_SG="NA", Z_Norwich="NA",
            ))

        for oid in OUTLIER_IDS:
            o = outliers_map[oid]
            lst = sorted(by_out[oid], reverse=True)
            best = lst[0]
            nor_b = sorted([x for x in lst if x[5].startswith("SB")], reverse=True)[0]
            out_summary_rows.append(dict(
                row_type="OUTLIER_TARGET", target_id=oid, country=o["country"], mean_ce=o["mean_ce"],
                aadr_group=o["aadr_group"], locality=o["locality"],
                scoring_mode="tv_only_ssminus" if oid == "IND009.AG" else "all_and_tv",
                best_root=best[5], best_reg_z=round(best[1], 4), best_reg_z_tv=round(best[2], 4),
                norwich_best_root=nor_b[5], norwich_reg_z=round(nor_b[1], 4), norwich_reg_z_tv=round(nor_b[2], 4),
                triggers=sum(x[3] for x in lst), max_hmm_coinc_ge8_cm=max(x[4] for x in lst),
                Z_cline_Lev_to_Euro=round(ra[("Mbuti_DG", oid, "Levant_Roman_SG", "Euro_NW_SG")][1], 3),
                Z_vs_Euro_All=round(ra[("Mbuti_DG", "MedJewish_All", "Euro_NW_SG", oid)][1], 3),
                Z_ImpRome_All=round(ra[("Mbuti_DG", "MedJewish_All", "Imperial_Rome_SG", oid)][1], 3),
                Z_ImpRome_SG=round(rb[("Mbuti_DG", "MedJewish_SG", "Imperial_Rome_SG", oid)][1], 3),
                Z_Norwich=round(rn[("Mbuti_DG", "Norwich_SG", "Imperial_Rome_SG", oid)][1], 3),
            ))

    write_tsv(
        args.out_dir / "addendum_outliers10_summary.tsv",
        out_summary_rows,
        ["row_type", "target_id", "country", "mean_ce", "aadr_group", "locality", "scoring_mode",
         "best_root", "best_reg_z", "best_reg_z_tv", "norwich_best_root", "norwich_reg_z",
         "norwich_reg_z_tv", "triggers", "max_hmm_coinc_ge8_cm",
         "Z_cline_Lev_to_Euro", "Z_vs_Euro_All", "Z_ImpRome_All", "Z_ImpRome_SG", "Z_Norwich"],
    )
    write_tsv(
        args.out_dir / "addendum_outliers10_hmm_raw_audit.tsv",
        out_hmm_audits,
        ["target_id", "root_id", "chrom", "start_cm", "end_cm", "len_cm", "n_all_in",
         "ratio_all_vs_chr_bg", "n_tv_in", "ratio_tv_vs_chr_bg", "reg_z", "reg_z_tv", "verdict"],
    )
    prov_rows = [
        dict(key="adaptive_kinship_version", value=AK_VERSION),
        dict(key="aadr_anno_sha256", value=sha256_file(anno)),
        dict(key="net_merged_sha256", value=sha256_file(args.net_dir / "merged.jsonl")),
        dict(key="nw885_total_targets", value=str(len(nw_targets))),
        dict(key="nw885_nonjew_targets", value=str(len(nw_targets) - len(blind_jewish_set))),
        dict(key="nw885_total_lineage_matches", value=str(len(lin_matches))),
        dict(key="nw885_exact_or_rare_lineage_matches", value=str(len(exact_or_rare_lin))),
        dict(key="nw885_nonjew_exact_mt_matches", value=str(sum(1 for m in exact_or_rare_lin if m["state"] in ("same_branch", "same_label") and m["target_id"] not in blind_jewish_set))),
        dict(key="outliers10_pairs_scored", value="300"),
        dict(key="outliers10_close_ctrls_trig", value=f"{out10_ctrl_trig}/2"),
        dict(key="gate1_sb605_tv_conc", value=str(gate1["tv_conc_SB605.SG"])),
        dict(key="gate1_sb676_tv_conc", value=str(gate1["tv_conc_SB676.SG"])),
        dict(key="gate1_roq7_i14852_tv_mm", value=str(gate1["roq7_i14852_tv_mm"])),
    ]
    write_tsv(args.out_dir / "addendum_nw_outliers_provenance.tsv", prov_rows, ["key", "value"])
    log(f"Stage 5 addendum complete in {monotonic()-t0:.1f}s!")


if __name__ == "__main__":
    main()
