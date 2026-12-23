#!/usr/bin/env python3
"""
Build the Norwich-integrated Jewish historical network panels:
  - outputs/jewish_norwich_main_12cm.jsonl
      Appends SB605.SG + SB676.SG and all 25 passing >= 12 cM Norwich links
      (exact reserved-autosomal-ibd1-v1 parity with jewish.jsonl) to main.
  - outputs/jewish_norwich_exploratory_8cm.jsonl
      Appends SB605.SG + SB676.SG, the 25 >= 12 cM links, and all 39 passing
      clean_strict 8-12 cM Norwich links (exact Study 13 parity, verified via
      genetic_network.review.tract(..., min_cm=8)) to exploratory_8cm.jsonl.

Pinned panels (jewish.jsonl and exploratory_8cm.jsonl) are read-only and never
modified.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
CAL_OUT = HERE.parent / "11_calibration" / "outputs"
S13_OUT = HERE.parent / "13_exploratory_8cm_panel" / "outputs"
BASELINE_RELEASE = "da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f"
DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
DEFAULT_NETWORKS = REPO_ROOT.parent / "genetic-networks" / "releases" / BASELINE_RELEASE

PROTOCOL_MAIN = "reserved-autosomal-ibd1-v1"
PROTOCOL_EXP8_NORWICH = (
    "reserved-autosomal-ibd1-v1"
    "+retrospective-stage4-ibd1-6-to-12-v1"
    "+calibrated-medieval-ibd1-8-to-12-v1"
    "+norwich-clean2m-ibd1-min8cm-v1"
)

# Verified AADR v66.p1 .anno metadata for the two distinct Pass-release Norwich burials
# (Brace et al. 2022, Current Biology, doi:10.1016/j.cub.2022.08.036, ENA:PRJEB55223).
NORWICH_PEOPLE = [
    {
        "assay": "Shotgun",
        "date": "1150-1250 CE",
        "id": "SB605.SG",
        "kind": "person",
        "mean_ce": "1200.0",
        "reserved": False,
        "review": "mt_unknown,damage_unknown",
        "root": True,
        "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
    },
    {
        "assay": "Shotgun",
        "date": "1150-1250 CE",
        "id": "SB676.SG",
        "kind": "person",
        "mean_ce": "1200.0",
        "reserved": False,
        "review": "mt_unknown,damage_unknown",
        "root": True,
        "site": "Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
    },
]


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


def locality_of(direct_id: str, people_by_direct: dict[str, dict]) -> str:
    if direct_id in ("SB605.SG", "SB676.SG"):
        return "Norwich"
    return people_by_direct[direct_id]["locality"]


def site_pair_label(loc_a: str, loc_b: str) -> str:
    a, b = sorted((loc_a, loc_b))
    return f"within_{a}" if a == b else f"{a}_x_{b}"


def summarize_checks(clean_rows: list[dict], aadr_rows: list[dict]) -> list[dict]:
    out = []
    for source_calls, rows in (("clean2m", clean_rows), ("aadr_raw", aadr_rows)):
        for regime in ("ge12", "8_to_12"):
            sub = [r for r in rows if r["regime"] == regime]
            elig = [r for r in sub if r["eligible_pair"] == "1"]
            hard0 = [r for r in elig if r["hard"] == "0"]
            pass_hard0 = [r for r in hard0 if r["check"] == "pass" and r["audit"] == "pass"]
            pairs_hard0 = {tuple(sorted((r["direct1"], r["direct2"]))) for r in pass_hard0}
            strict = [r for r in elig if r["clean_strict"] == "1"]
            pass_strict = [r for r in strict if r["check"] == "pass" and r["audit"] == "pass"]
            pairs_strict = {tuple(sorted((r["direct1"], r["direct2"]))) for r in pass_strict}
            out.append(dict(
                source_calls=source_calls,
                regime=regime,
                total_ancibd=len(sub),
                eligible_pairs_segs=len(elig),
                eligible_hard0=len(hard0),
                pass_both_hard0=len(pass_hard0),
                pass_pairs_hard0=len(pairs_hard0),
                eligible_clean_strict=len(strict),
                pass_both_clean_strict=len(pass_strict),
                pass_pairs_clean_strict=len(pairs_strict),
            ))
    return out


def build(tool_dir: Path, networks_dir: Path, src_out: Path, out_dir: Path) -> dict:
    if str(tool_dir) not in sys.path:
        sys.path.insert(0, str(tool_dir))
    from genetic_network import review
    from genetic_network.model import Panel, Span, decode, encode, require

    main_path = networks_dir / "jewish.jsonl"
    exp8_path = S13_OUT / "exploratory_8cm.jsonl"
    people_path = CAL_OUT / "people.tsv"
    clean_path = src_out / "norwich_reserved_checks_clean.tsv"
    aadr_path = src_out / "norwich_reserved_checks_aadr.tsv"
    qc_path = src_out / "norwich_imputation_qc.tsv"
    seg_path = src_out / "norwich_ancibd_segments.tsv"
    dip_path = src_out / "norwich_modern_diploid_overlaps.tsv"
    tri_path = src_out / "norwich_ancient_triples_diploid.tsv"
    cohort_path = src_out / "norwich_cohort_status.tsv"
    mf_path = src_out / "norwich_derived_manifest.tsv"

    for p in (main_path, exp8_path, people_path, clean_path, aadr_path, qc_path, seg_path, dip_path, tri_path, cohort_path, mf_path):
        if not p.is_file():
            raise FileNotFoundError(f"Required input missing: {p}")

    main_records = [decode(line) for line in main_path.read_text(encoding="utf8").splitlines() if line.strip()]
    main_panel = Panel(main_records)
    exp8_records = [decode(line) for line in exp8_path.read_text(encoding="utf8").splitlines() if line.strip()]
    exp8_panel = Panel(exp8_records)

    people_rows = read_tsv(people_path)
    people_by_direct = {r["direct"]: r for r in people_rows}
    clean_rows = read_tsv(clean_path)
    aadr_rows = read_tsv(aadr_path)
    aadr_by_ref = {r["ref"]: r for r in aadr_rows}

    existing_refs = {lk.ref for lk in exp8_panel.links}
    norwich_ids = {p["id"] for p in NORWICH_PEOPLE}
    for pid in norwich_ids:
        require(pid not in main_panel.people and pid not in exp8_panel.people, f"{pid} already in base panel")

    admitted_main: list[tuple[dict, dict]] = []
    admitted_exp8_only: list[tuple[dict, dict]] = []

    for r in clean_rows:
        if r["eligible_pair"] != "1" or r["hard"] != "0":
            continue
        if not (r["check"] == "pass" and r["audit"] == "pass"):
            continue

        regime = r["regime"]
        if regime == "ge12":
            min_cm = Decimal(12)
            tier = "main_12cm"
        elif regime == "8_to_12":
            if r["clean_strict"] != "1":
                continue
            min_cm = Decimal(8)
            tier = "exploratory_8cm"
        else:
            continue

        # Validate directly via genetic_network.review.tract with the corresponding minimum length
        trow = {
            "segment": r["ref"],
            "span": [int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), r["start_cm"], r["end_cm"]],
            "check": {k: Decimal(r["check_" + k]) for k in review.FIELDS},
            "audit": {k: Decimal(r["audit_" + k]) for k in review.FIELDS},
        }
        sp, chk_dec, aud_dec = review.tract(trow, "GRCh37", min_cm=min_cm)
        require(chk_dec == "pass" and aud_dec == "pass", f"review.tract rejected {r['ref']}: {chk_dec}/{aud_dec}")
        proto = review.protocol_for(min_cm)

        a_direct, b_direct = sorted((r["direct1"], r["direct2"]))
        require(
            a_direct in (main_panel.people.keys() | norwich_ids)
            and b_direct in (main_panel.people.keys() | norwich_ids),
            f"Unknown person in {r['ref']}: {a_direct}, {b_direct}",
        )
        new_ref = "14/" + r["ref"]
        require(new_ref not in existing_refs, f"Duplicate ref {new_ref}")

        loc_a = locality_of(a_direct, people_by_direct)
        loc_b = locality_of(b_direct, people_by_direct)
        aadr_r = aadr_by_ref[r["ref"]]
        aadr_pass = int(aadr_r["check"] == "pass" and aadr_r["audit"] == "pass")

        meta = dict(
            ref=new_ref,
            source_ref=r["ref"],
            tier=tier,
            review_protocol=proto,
            a=a_direct,
            b=b_direct,
            locality_a=loc_a,
            locality_b=loc_b,
            site_pair=site_pair_label(loc_a, loc_b),
            chrom=int(r["chrom"]),
            start_bp=int(r["start_bp"]),
            end_bp=int(r["end_bp"]),
            start_cm=r["start_cm"],
            end_cm=r["end_cm"],
            length_cm=r["length_cm"],
            markers=int(r["markers"]),
            density_per_cm=f"{int(r['markers']) / float(r['length_cm']):.1f}",
            centro_or_hard=int(r["centro_or_hard"]),
            clean_strict=int(r["clean_strict"]),
            check_in_n=int(r["check_in_n"]),
            check_in_tv=int(r["check_in_tv"]),
            check_in_diff=r["check_in_diff"],
            check_in_diff_tv=r["check_in_diff_tv"],
            audit_in_n=int(r["audit_in_n"]),
            audit_in_tv=int(r["audit_in_tv"]),
            audit_in_diff=r["audit_in_diff"],
            audit_in_diff_tv=r["audit_in_diff_tv"],
            aadr_raw_pass_both=aadr_pass,
        )
        link = dict(kind="link", a=a_direct, b=b_direct, span=sp.values(), ref=new_ref)
        if tier == "main_12cm":
            admitted_main.append((meta, link))
        else:
            admitted_exp8_only.append((meta, link))

    sort_key = lambda x: (x[0]["chrom"], x[0]["start_bp"], x[0]["a"], x[0]["b"], x[0]["ref"])
    admitted_main.sort(key=sort_key)
    admitted_exp8_only.sort(key=sort_key)
    admitted_all = sorted(admitted_main + admitted_exp8_only, key=sort_key)

    require(len(admitted_main) == 25, f"Expected 25 >=12 cM links, got {len(admitted_main)}")
    require(len(admitted_exp8_only) == 39, f"Expected 39 clean_strict 8-12 cM links, got {len(admitted_exp8_only)}")
    require(len(admitted_all) == 64, f"Expected 64 total Norwich links, got {len(admitted_all)}")

    main_pairs_added = {tuple(sorted((m["a"], m["b"]))) for m, _ in admitted_main}
    exp8_pairs_added = {tuple(sorted((m["a"], m["b"]))) for m, _ in admitted_all}
    require(len(main_pairs_added) == 14, f"Expected 14 >=12 cM pairs, got {len(main_pairs_added)}")
    require(len(exp8_pairs_added) == 27, f"Expected 27 combined pairs, got {len(exp8_pairs_added)}")

    # 1. Build jewish_norwich_main_12cm.jsonl
    main_header = dict(
        main_records[0],
        name="Erfurt, Tàrrega, and Norwich / 4b+4d+norwich / main",
        previous=main_panel.digest,
        protocol=PROTOCOL_MAIN,
    )
    main_out_records = [main_header, *main_records[1:], *NORWICH_PEOPLE, *[lk for _, lk in admitted_main]]
    norwich_main_panel = Panel(main_out_records)
    require(
        len(norwich_main_panel.people) == len(main_panel.people) + 2 == 381
        and len(norwich_main_panel.roots) == len(main_panel.roots) + 2 == 30
        and norwich_main_panel.modern == main_panel.modern
        and norwich_main_panel.entries == main_panel.entries
        and len(norwich_main_panel.links) == len(main_panel.links) + 25 == 164,
        "Unexpected structural drift in norwich_main_12cm panel",
    )

    # 2. Build jewish_norwich_exploratory_8cm.jsonl
    exp8_header = dict(
        exp8_records[0],
        name="Erfurt, Tàrrega, and Norwich / 4b+4d+8cm+norwich / exploratory",
        previous=exp8_panel.digest,
        protocol=PROTOCOL_EXP8_NORWICH,
    )
    exp8_out_records = [exp8_header, *exp8_records[1:], *NORWICH_PEOPLE, *[lk for _, lk in admitted_all]]
    norwich_exp8_panel = Panel(exp8_out_records)
    require(
        len(norwich_exp8_panel.people) == len(exp8_panel.people) + 2 == 381
        and len(norwich_exp8_panel.roots) == len(exp8_panel.roots) + 2 == 30
        and norwich_exp8_panel.modern == exp8_panel.modern
        and norwich_exp8_panel.entries == exp8_panel.entries
        and len(norwich_exp8_panel.links) == len(exp8_panel.links) + 64 == 318,
        "Unexpected structural drift in norwich_exploratory_8cm panel",
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    main_out_path = out_dir / "jewish_norwich_main_12cm.jsonl"
    exp8_out_path = out_dir / "jewish_norwich_exploratory_8cm.jsonl"
    main_out_path.write_text("".join(encode(r) + "\n" for r in main_out_records), encoding="utf8")
    exp8_out_path.write_text("".join(encode(r) + "\n" for r in exp8_out_records), encoding="utf8")
    require(Panel.read(main_out_path).digest == norwich_main_panel.digest, "Round-trip digest mismatch (main)")
    require(Panel.read(exp8_out_path).digest == norwich_exp8_panel.digest, "Round-trip digest mismatch (exp8)")

    added_rows = [m for m, _ in admitted_all]
    write_tsv(out_dir / "added_norwich_segments.tsv", list(added_rows[0].keys()), added_rows)
    summary_rows = summarize_checks(clean_rows, aadr_rows)
    write_tsv(out_dir / "norwich_summary_counts.tsv", list(summary_rows[0].keys()), summary_rows)

    inputs_rows = [
        dict(name="main_panel_baseline", path=f"genetic-networks/releases/{BASELINE_RELEASE}/jewish.jsonl", bytes=main_path.stat().st_size, sha256=sha256_file(main_path)),
        dict(name="study13_exploratory_8cm_panel", path="historical_network/13_exploratory_8cm_panel/outputs/exploratory_8cm.jsonl", bytes=exp8_path.stat().st_size, sha256=sha256_file(exp8_path)),
        dict(name="study11_people", path="historical_network/11_calibration/outputs/people.tsv", bytes=people_path.stat().st_size, sha256=sha256_file(people_path)),
        dict(name="norwich_cohort_status", path="historical_network/14_norwich_network/outputs/norwich_cohort_status.tsv", bytes=cohort_path.stat().st_size, sha256=sha256_file(cohort_path)),
        dict(name="norwich_derived_manifest", path="historical_network/14_norwich_network/outputs/norwich_derived_manifest.tsv", bytes=mf_path.stat().st_size, sha256=sha256_file(mf_path)),
        dict(name="norwich_imputation_qc", path="historical_network/14_norwich_network/outputs/norwich_imputation_qc.tsv", bytes=qc_path.stat().st_size, sha256=sha256_file(qc_path)),
        dict(name="norwich_ancibd_segments", path="historical_network/14_norwich_network/outputs/norwich_ancibd_segments.tsv", bytes=seg_path.stat().st_size, sha256=sha256_file(seg_path)),
        dict(name="norwich_reserved_checks_clean", path="historical_network/14_norwich_network/outputs/norwich_reserved_checks_clean.tsv", bytes=clean_path.stat().st_size, sha256=sha256_file(clean_path)),
        dict(name="norwich_reserved_checks_aadr", path="historical_network/14_norwich_network/outputs/norwich_reserved_checks_aadr.tsv", bytes=aadr_path.stat().st_size, sha256=sha256_file(aadr_path)),
        dict(name="norwich_modern_diploid_overlaps", path="historical_network/14_norwich_network/outputs/norwich_modern_diploid_overlaps.tsv", bytes=dip_path.stat().st_size, sha256=sha256_file(dip_path)),
        dict(name="norwich_ancient_triples_diploid", path="historical_network/14_norwich_network/outputs/norwich_ancient_triples_diploid.tsv", bytes=tri_path.stat().st_size, sha256=sha256_file(tri_path)),
        dict(name="jewish_norwich_main_12cm_panel", path="historical_network/14_norwich_network/outputs/jewish_norwich_main_12cm.jsonl", bytes=main_out_path.stat().st_size, sha256=sha256_file(main_out_path)),
        dict(name="jewish_norwich_exploratory_8cm_panel", path="historical_network/14_norwich_network/outputs/jewish_norwich_exploratory_8cm.jsonl", bytes=exp8_out_path.stat().st_size, sha256=sha256_file(exp8_out_path)),
    ]
    write_tsv(out_dir / "inputs.tsv", ["name", "path", "bytes", "sha256"], inputs_rows)

    summary = dict(
        norwich_main_people=len(norwich_main_panel.people),
        norwich_main_links=len(norwich_main_panel.links),
        norwich_main_pairs=len({tuple(sorted((lk.a, lk.b))) for lk in norwich_main_panel.links}),
        norwich_main_added_links=len(admitted_main),
        norwich_main_added_pairs=len(main_pairs_added),
        norwich_main_digest=norwich_main_panel.digest,
        norwich_exp8_people=len(norwich_exp8_panel.people),
        norwich_exp8_links=len(norwich_exp8_panel.links),
        norwich_exp8_pairs=len({tuple(sorted((lk.a, lk.b))) for lk in norwich_exp8_panel.links}),
        norwich_exp8_added_links=len(admitted_all),
        norwich_exp8_added_pairs=len(exp8_pairs_added),
        norwich_exp8_digest=norwich_exp8_panel.digest,
    )
    print(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool", type=Path, default=DEFAULT_TOOL)
    ap.add_argument("--networks", type=Path, default=DEFAULT_NETWORKS)
    ap.add_argument("--src-out", type=Path, default=HERE / "outputs")
    ap.add_argument("--out", type=Path, default=HERE / "outputs")
    args = ap.parse_args()
    build(args.tool, args.networks, args.src_out, args.out)


if __name__ == "__main__":
    main()
