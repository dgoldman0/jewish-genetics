#!/usr/bin/env python3
"""
Build the expanded exploratory 8-12 cM Jewish panel (outputs/exploratory_8cm.jsonl)
from the pinned jewish-exploratory.jsonl and Study 11's 110 already-calibrated
medieval 8-12 cM segments, using genetic-network-discovery's schema-1 model.

Main 12 cM network (jewish.jsonl) is never modified.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
CAL_OUT = HERE.parent / "11_calibration" / "outputs"
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

PROTOCOL_8CM = (
    "reserved-autosomal-ibd1-v1"
    "+retrospective-stage4-ibd1-6-to-12-v1"
    "+calibrated-medieval-ibd1-8-to-12-v1"
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def site_pair_label(loc_a: str, loc_b: str) -> str:
    a, b = sorted((loc_a, loc_b))
    if a == b:
        return f"within_{a}"
    return f"{a}_x_{b}"


def build(tool_dir: Path, networks_dir: Path, out_dir: Path) -> dict:
    if str(tool_dir) not in sys.path:
        sys.path.insert(0, str(tool_dir))
    from genetic_network.model import Panel, Span, decode, encode, require

    main_path = networks_dir / "jewish.jsonl"
    exp_base_path = networks_dir / "alternatives" / "jewish-exploratory.jsonl"
    people_path = CAL_OUT / "people.tsv"
    catalog_path = CAL_OUT / "catalog.tsv"
    obs_path = CAL_OUT / "observations.tsv"
    blocks_path = CAL_OUT / "blocks.tsv"

    for p in (main_path, exp_base_path, people_path, catalog_path, obs_path, blocks_path):
        if not p.is_file():
            raise FileNotFoundError(f"Required input missing: {p}")

    main_records = [decode(line) for line in main_path.read_text(encoding="utf8").splitlines() if line.strip()]
    main_panel = Panel(main_records)
    exp_records = [decode(line) for line in exp_base_path.read_text(encoding="utf8").splitlines() if line.strip()]
    exp_panel = Panel(exp_records)

    main_pairs = {tuple(sorted((lk.a, lk.b))) for lk in main_panel.links}
    exp_base_pairs = {tuple(sorted((lk.a, lk.b))) for lk in exp_panel.links}
    existing_refs = {lk.ref for lk in exp_panel.links}

    people = {r["person"]: r for r in read_tsv(people_path)}
    catalog = {r["ref"]: r for r in read_tsv(catalog_path)}
    orig_obs = [r for r in read_tsv(obs_path) if r["replaced"] == "original"]

    selected = []
    for obs in orig_obs:
        ref = obs["ref"]
        cat = catalog[ref]
        if (
            cat["series"] == "medieval"
            and cat["minimum"] == "8"
            and cat["coverage"] == "1"
            and cat["hard"] == "0"
            and cat["clean"] == "1"
            and cat["include"] == "1"
            and obs["check"] == "pass"
            and obs["audit"] == "pass"
        ):
            p_left = people[cat["left"]]
            p_right = people[cat["right"]]
            a_direct, b_direct = sorted((p_left["direct"], p_right["direct"]))
            require(a_direct in exp_panel.people and b_direct in exp_panel.people, f"Unknown person {a_direct}/{b_direct}")
            sp = Span.parse([
                int(cat["chrom"]),
                int(cat["start_bp"]),
                int(cat["end_bp"]),
                cat["start_cm"],
                cat["end_cm"],
            ])
            new_ref = "11/" + ref
            require(new_ref not in existing_refs, f"Duplicate ref {new_ref}")
            pk = (a_direct, b_direct)
            selected.append((
                dict(
                    ref=new_ref,
                    source_ref=ref,
                    a=a_direct,
                    b=b_direct,
                    locality_a=people[cat["left"]]["locality"] if p_left["direct"] == a_direct else p_right["locality"],
                    locality_b=people[cat["right"]]["locality"] if p_right["direct"] == b_direct else p_left["locality"],
                    site_pair=site_pair_label(p_left["locality"], p_right["locality"]),
                    pair_status_vs_main="new_pair" if pk not in main_pairs else "existing_pair",
                    chrom=int(cat["chrom"]),
                    start_bp=int(cat["start_bp"]),
                    end_bp=int(cat["end_bp"]),
                    start_cm=cat["start_cm"],
                    end_cm=cat["end_cm"],
                    length_cm=cat["length_cm"],
                    markers=int(cat["markers"]),
                    control=cat["control"],
                    check_in_n=int(obs["check_in_n"]),
                    check_in_tv=int(obs["check_in_tv"]),
                    audit_in_n=int(obs["audit_in_n"]),
                    audit_in_tv=int(obs["audit_in_tv"]),
                ),
                dict(kind="link", a=a_direct, b=b_direct, span=sp.values(), ref=new_ref),
            ))

    selected.sort(key=lambda x: (x[0]["chrom"], x[0]["start_bp"], x[0]["a"], x[0]["b"], x[0]["ref"]))
    require(len(selected) == 110, f"Expected exactly 110 calibrated 8-12 cM segments, got {len(selected)}")

    added_pairs = {tuple(sorted((m["a"], m["b"]))) for m, _ in selected}
    new_pairs = added_pairs - main_pairs
    new_te_pairs = {pk for pk in new_pairs if (pk[0].startswith("ROQ") ^ pk[1].startswith("ROQ"))}
    require(len(added_pairs) == 80, f"Expected 80 pairs in 8-12 cM set, got {len(added_pairs)}")
    require(len(new_pairs) == 48, f"Expected 48 newly linked pairs vs main, got {len(new_pairs)}")
    require(len(new_te_pairs) == 8, f"Expected 8 newly linked Tarrega-Erfurt pairs, got {len(new_te_pairs)}")

    header = dict(
        exp_records[0],
        name="Erfurt and Tàrrega / 4b+4d+8cm / exploratory",
        previous=exp_panel.digest,
        protocol=PROTOCOL_8CM,
    )
    out_records = [header, *exp_records[1:], *[link for _, link in selected]]
    expanded_panel = Panel(out_records)
    require(
        expanded_panel.people == exp_panel.people
        and expanded_panel.roots == exp_panel.roots
        and expanded_panel.modern == exp_panel.modern
        and expanded_panel.entries == exp_panel.entries
        and len(expanded_panel.links) == len(exp_panel.links) + 110 == 254,
        "Unexpected structural drift in expanded exploratory panel",
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    panel_out = out_dir / "exploratory_8cm.jsonl"
    panel_out.write_text("".join(encode(r) + "\n" for r in out_records), encoding="utf8")
    require(Panel.read(panel_out).digest == expanded_panel.digest, "Round-trip panel digest mismatch")

    added_rows = [m for m, _ in selected]
    write_tsv(out_dir / "added_8cm_segments.tsv", list(added_rows[0].keys()), added_rows)

    inputs_rows = [
        dict(name="main_panel", path=f"genetic-networks/releases/{BASELINE_RELEASE}/jewish.jsonl", bytes=main_path.stat().st_size, sha256=sha256_file(main_path)),
        dict(name="exploratory_base_panel", path=f"genetic-networks/releases/{BASELINE_RELEASE}/alternatives/jewish-exploratory.jsonl", bytes=exp_base_path.stat().st_size, sha256=sha256_file(exp_base_path)),
        dict(name="study11_people", path="historical_network/11_calibration/outputs/people.tsv", bytes=people_path.stat().st_size, sha256=sha256_file(people_path)),
        dict(name="study11_catalog", path="historical_network/11_calibration/outputs/catalog.tsv", bytes=catalog_path.stat().st_size, sha256=sha256_file(catalog_path)),
        dict(name="study11_observations", path="historical_network/11_calibration/outputs/observations.tsv", bytes=obs_path.stat().st_size, sha256=sha256_file(obs_path)),
        dict(name="study11_blocks", path="historical_network/11_calibration/outputs/blocks.tsv", bytes=blocks_path.stat().st_size, sha256=sha256_file(blocks_path)),
        dict(name="exploratory_8cm_panel", path="historical_network/13_exploratory_8cm_panel/outputs/exploratory_8cm.jsonl", bytes=panel_out.stat().st_size, sha256=sha256_file(panel_out)),
    ]
    write_tsv(out_dir / "inputs.tsv", ["name", "path", "bytes", "sha256"], inputs_rows)

    summary = dict(
        main_links=len(main_panel.links),
        main_pairs=len(main_pairs),
        exploratory_base_links=len(exp_panel.links),
        exploratory_base_pairs=len(exp_base_pairs),
        added_links=len(selected),
        added_pairs=len(added_pairs),
        new_pairs_vs_main=len(new_pairs),
        new_tarrega_erfurt_pairs=len(new_te_pairs),
        expanded_links=len(expanded_panel.links),
        expanded_pairs=len({tuple(sorted((lk.a, lk.b))) for lk in expanded_panel.links}),
        expanded_digest=expanded_panel.digest,
    )
    print(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    args = ap.parse_args()
    build(args.tool, args.networks, args.out)


if __name__ == "__main__":
    main()
