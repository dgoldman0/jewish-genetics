#!/usr/bin/env python3
"""Build the frozen 6,089-person 19-panel + SB604.SG cohort manifest across 25 disjoint target partitions."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
NET = Path("/media/projectspace/genetic-networks/current")


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def assign_partition(person: dict) -> str:
    nets = [n for n in person["networks"] if n != "jewish"]
    if not nets:
        return "jewish_only_comparators"
    assert len(nets) == 1, f"Unexpected multi-panel non-jewish person: {person['id']} -> {nets}"
    p = nets[0]
    m = float(person["mean_ce"])
    if p in ("dulan", "xinjiang"):
        return "silk_road"
    if p == "carpathian_migration":
        if m < 600.0:
            return "carpathian_000_599"
        if m < 725.0:
            return "carpathian_600_724"
        if m < 750.0:
            return "carpathian_725_749"
        if m < 850.0:
            return "carpathian_750_849"
        return "carpathian_850_1399"
    if p == "iron_age_nw_europe":
        if m < -300.0:
            return "ia_nw_eur_pre300bce"
        if m < 0.0:
            return "ia_nw_eur_300bce_0"
        return "ia_nw_eur_0_450ce"
    if p == "medieval_nw_europe":
        if m < 1150.0:
            return "med_nw_eur_400_1149"
        return "med_nw_eur_1150_1850"
    return p


def load_anno_libtype(anno_path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    with anno_path.open(encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        lib_i = [i for i, h in enumerate(hdr) if "Library" in h][0]
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > lib_i:
                out[p[0]] = p[lib_i]
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--anno", type=Path, required=True, help="Path to public AADR v66.p1 .anno file")
    args = ap.parse_args()
    anno_lib = load_anno_libtype(args.anno)

    persons = {}
    link_pairs: dict[tuple[str, str], dict] = {}
    with (NET / "merged.jsonl").open(encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r["kind"] == "person":
                persons[r["id"]] = r
            elif r["kind"] == "link":
                a, b = sorted((r["a"], r["b"]))
                span = r["span"]
                cm_len = float(span[4]) - float(span[3])
                rec = link_pairs.get((a, b))
                if rec is None:
                    link_pairs[(a, b)] = {
                        "id1": a, "id2": b, "network": r["network"],
                        "n_segments": 1, "total_cm": cm_len, "max_cm": cm_len,
                    }
                else:
                    rec["n_segments"] += 1
                    rec["total_cm"] += cm_len
                    rec["max_cm"] = max(rec["max_cm"], cm_len)

    assert "SB604.SG" not in persons, "SB604.SG unexpectedly already present in merged.jsonl"

    manifest_rows = []
    part_counts = Counter()
    for pid, r in sorted(persons.items()):
        is_root = int("jewish" in r.get("root_in", []))
        part = "jewish_roots" if is_root else assign_partition(r)
        part_counts[part] += 1
        lib = anno_lib.get(pid, "")
        anno_minus = int("minus" in lib.lower())
        dmg_name = int("_d." in pid or pid.endswith("_d") or r.get("master_id", "").endswith("_pmd"))
        manifest_rows.append({
            "genetic_id": pid,
            "master_id": r.get("master_id", pid),
            "partition": part,
            "is_jewish_root": is_root,
            "networks": ",".join(r["networks"]),
            "primary_nonjewish_panel": "" if is_root else (
                [n for n in r["networks"] if n != "jewish"][0]
                if any(n != "jewish" for n in r["networks"]) else "jewish_only_comparators"
            ),
            "site": r.get("site", ""),
            "date": r.get("date", ""),
            "mean_ce": r.get("mean_ce", ""),
            "assay": r.get("assay", ""),
            "review": r.get("review", ""),
            "library_type": lib,
            "anno_minus": anno_minus,
            "damage_name": dmg_name,
        })

    # Append newly recovered SB604.SG as the 31st medieval Jewish root
    sb604_lib = anno_lib.get("SB604.SG", "ds.half")
    manifest_rows.append({
        "genetic_id": "SB604.SG",
        "master_id": "SB604",
        "partition": "jewish_roots",
        "is_jewish_root": 1,
        "networks": "jewish_norwich3_candidate",
        "primary_nonjewish_panel": "",
        "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
        "date": "1150-1250 CE",
        "mean_ce": "1200.0",
        "assay": "Shotgun",
        "review": "damage_masked_clean2m",
        "library_type": sb604_lib,
        "anno_minus": 0,
        "damage_name": 0,
    })
    part_counts["jewish_roots"] += 1
    manifest_rows.sort(key=lambda r: r["genetic_id"])

    assert len(manifest_rows) == 6089, f"Expected 6089 rows, got {len(manifest_rows)}"
    assert part_counts["jewish_roots"] == 31, f"Expected 31 roots, got {part_counts['jewish_roots']}"
    n_target_parts = len(part_counts) - 1
    assert n_target_parts == 25, f"Expected 25 target partitions, got {n_target_parts}"
    assert sum(v for k, v in part_counts.items() if k != "jewish_roots") == 6058

    write_tsv(OUT / "cohort_manifest.tsv", manifest_rows, list(manifest_rows[0].keys()))

    link_rows = []
    for rec in sorted(link_pairs.values(), key=lambda x: (x["network"], -x["total_cm"], x["id1"], x["id2"])):
        link_rows.append({
            "id1": rec["id1"], "id2": rec["id2"], "network": rec["network"],
            "n_segments": rec["n_segments"],
            "total_cm": round(rec["total_cm"], 2),
            "max_cm": round(rec["max_cm"], 2),
        })
    write_tsv(OUT / "known_merged_links.tsv", link_rows, list(link_rows[0].keys()))

    cat_inputs = []
    for rel in [
        "merged.jsonl", "jewish.jsonl", "alternatives/jewish-exploratory.jsonl",
        "membership.tsv", "identities.tsv", "counts.tsv",
        "context/merged/lineages.jsonl", "context/merged/projection.jsonl",
        "context/merged/pedigrees.jsonl", "context/supplemental/prjeb53564_mt.tsv",
    ]:
        p = NET / rel
        cat_inputs.append({
            "input_id": f"genetic-networks/current/{rel}",
            "role": "portable_network_catalog_19panel",
            "size_bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    write_tsv(OUT / "catalog_inputs.tsv", cat_inputs, list(cat_inputs[0].keys()))

    print(f"Manifest built: {len(manifest_rows)} people (31 roots + 6,058 targets across {n_target_parts} partitions):")
    for k, v in sorted(part_counts.items()):
        am = sum(1 for r in manifest_rows if r["partition"] == k and r["anno_minus"] == 1)
        print(f"  {k:26s}: {v:4d} (anno_minus={am})")
    print("Known merged linked pairs:", len(link_rows))


if __name__ == "__main__":
    main()
