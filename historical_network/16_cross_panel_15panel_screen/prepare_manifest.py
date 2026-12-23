#!/usr/bin/env python3
"""Build the frozen 3,723-person cohort manifest across 18 disjoint partitions and known merged links."""
from __future__ import annotations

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
    if p in ("dulan", "xinjiang"):
        return "silk_road"
    if p == "carpathian_migration":
        m = float(person["mean_ce"])
        if m < 600.0:
            return "carpathian_000_599"
        if m < 725.0:
            return "carpathian_600_724"
        if m < 750.0:
            return "carpathian_725_749"
        if m < 850.0:
            return "carpathian_750_849"
        return "carpathian_850_1399"
    return p


def main() -> None:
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
                        "id1": a,
                        "id2": b,
                        "network": r["network"],
                        "n_segments": 1,
                        "total_cm": cm_len,
                        "max_cm": cm_len,
                    }
                else:
                    rec["n_segments"] += 1
                    rec["total_cm"] += cm_len
                    rec["max_cm"] = max(rec["max_cm"], cm_len)

    manifest_rows = []
    part_counts = Counter()
    for pid, r in sorted(persons.items()):
        is_root = int("jewish" in r.get("root_in", []))
        part = "jewish_roots" if is_root else assign_partition(r)
        part_counts[part] += 1
        dmg = int("_d." in pid or pid.endswith("_d") or r.get("master_id", "").endswith("_pmd"))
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
            "damage": dmg,
        })

    assert len(manifest_rows) == 3723
    assert part_counts["jewish_roots"] == 30
    assert len(part_counts) == 19  # jewish_roots + 18 disjoint target partitions
    assert sum(v for k, v in part_counts.items() if k != "jewish_roots") == 3693

    write_tsv(OUT / "cohort_manifest.tsv", manifest_rows, list(manifest_rows[0].keys()))

    link_rows = []
    for rec in sorted(link_pairs.values(), key=lambda x: (x["network"], -x["total_cm"], x["id1"], x["id2"])):
        link_rows.append({
            "id1": rec["id1"],
            "id2": rec["id2"],
            "network": rec["network"],
            "n_segments": rec["n_segments"],
            "total_cm": round(rec["total_cm"], 2),
            "max_cm": round(rec["max_cm"], 2),
        })
    write_tsv(OUT / "known_merged_links.tsv", link_rows, list(link_rows[0].keys()))

    # Record local portable catalog digests
    cat_inputs = []
    for rel in [
        "merged.jsonl", "jewish.jsonl", "alternatives/jewish-exploratory.jsonl",
        "membership.tsv", "identities.tsv",
        "context/merged/lineages.jsonl", "context/merged/projection.jsonl", "context/merged/pedigrees.jsonl",
    ]:
        p = NET / rel
        cat_inputs.append({
            "input_id": f"genetic-networks/current/{rel}",
            "role": "portable_network_catalog",
            "size_bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    write_tsv(OUT / "catalog_inputs.tsv", cat_inputs, list(cat_inputs[0].keys()))

    print("Manifest built:", len(manifest_rows), "people across 18 disjoint target partitions:")
    for k, v in sorted(part_counts.items()):
        print(f"  {k:26s}: {v:4d}")
    print("Known merged linked pairs:", len(link_rows))


if __name__ == "__main__":
    main()
