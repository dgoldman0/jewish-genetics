#!/usr/bin/env python3
"""
Standalone verification suite for network_registry/norwich_release.

Checks exact deterministic rebuild of all 23 release files (panels, family
evidence, archive lineage evidence, BAM-derived supplemental_lineages.tsv,
Norwich leads table, and updated trees.tsv), public-data hygiene, and
(with --tool) live Discovery Layer & Evidence replay.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

from build import (
    DEFAULT_BASE_TREES,
    HERE,
    OUT,
    REPO_ROOT,
    build,
    load_jsonl,
    read_tsv_bytes,
    require,
    sha,
)

DEFAULT_TOOL = REPO_ROOT.parent / "genetic-network-discovery"
FORBIDDEN_PRIV = (
    "child_wgs", "child_arr", "mom_arr", "fam_child", "fam_mother",
    "dna-analysis/phase", "personal_wgs", "/media/projectspace/", "/home/kir/",
)
FORBIDDEN_STYLE = (
    "plain-english", "plain english", "decisively", "unambiguously",
    "unequivocally", "definitively", "conclusively", "proves", "confirms",
    "verifies", "demonstrates", "establishes", "falsifies", "rules out",
    "eliminates", "cleanly", "easily", "sharply", "strictly", "flawless",
    "spotless", "100% precision", "100% recall",
)


def audit(files: dict[str, bytes]) -> None:
    require(len(files) == 23, f"Expected 23 release files, got {len(files)}")
    for rel, expected in files.items():
        p = OUT / rel
        require(p.is_file() and p.read_bytes() == expected, f"Mismatch or missing output: {rel}")

    # Check family & lineage invariants
    people = read_tsv_bytes(files["family/people.tsv"])
    require(len(people) == 382, f"Expected 382 people, got {len(people)}")
    require(sum(r["root"] == "1" for r in people) == 31, "Expected 31 roots")

    rels = read_tsv_bytes(files["family/relationships.tsv"])
    conns = read_tsv_bytes(files["lineages/connections.tsv"])
    require(len(rels) == len(conns), "relationships/connections length mismatch")
    require(sum(int(r["main_segments"]) for r in rels) == 197, "Main segment sum mismatch")
    require(sum(int(r["exploratory_segments"]) for r in rels) == 367, "Exploratory segment sum mismatch")

    obs = read_tsv_bytes(files["lineages/observations.tsv"])
    require(len(obs) == 583, f"Expected 583 archive lineage observations, got {len(obs)}")
    by_ps = {(r["person"], r["system"]): r for r in obs}
    require(by_ps[("SB604.SG", "mt")]["branch"] == "J1c5c1" and by_ps[("SB604.SG", "mt")]["flags"] == "[]", "SB604.SG mt")
    require(by_ps[("SB604.SG", "Y")]["branch"] == ".." and "SB604A2_S2_L002" in by_ps[("SB604.SG", "Y")]["flags"], "SB604.SG archive Y flag")
    require(by_ps[("SB605.SG", "mt")]["branch"] == "H5c2" and by_ps[("SB605.SG", "mt")]["flags"] == "[]", "SB605.SG mt")
    require(by_ps[("SB676.SG", "mt")]["branch"] == "H3w" and by_ps[("SB676.SG", "mt")]["flags"] == "[]", "SB676.SG mt")
    require(by_ps[("SB676.SG", "Y")]["branch"] == ".." and "SB676_S1_L004" in by_ps[("SB676.SG", "Y")]["flags"], "SB676.SG Y flag")
    require(("SB605.SG", "Y") not in by_ps, "Female SB605.SG must not have Y observation")

    supp = read_tsv_bytes(files["lineages/supplemental_lineages.tsv"])
    require(len(supp) == 1, f"Expected 1 supplemental lineage row, got {len(supp)}")
    s0 = supp[0]
    require(
        s0["genetic_id"] == "SB604.SG" and s0["system"] == "Y" and s0["method"] == "markers"
        and s0["branch"] == "J-ZS4306" and s0["tree"] == "YFull" and s0["version"] == "12.03"
        and s0["support"] == "supported" and s0["flags"] == "[]" and s0["qc_tier"] == "HIGH",
        f"Unexpected supplemental Y row: {s0}",
    )

    counts = {r["panel"]: r for r in read_tsv_bytes(files["lineages/counts.tsv"])}
    require(list(counts.keys()) == ["jewish", "erfurt", "tarrega", "norwich", "comparison"], "Counts groups")
    require(int(counts["jewish"]["people"]) == 382 and int(counts["norwich"]["people"]) == 3, "Norwich counts")
    require(int(counts["norwich"]["mt_unflagged"]) == 3 and int(counts["norwich"]["y_unflagged"]) == 0, "Norwich archive unflagged")

    leads = {r["genetic_id"]: r for r in read_tsv_bytes(files["norwich_leads.tsv"])}
    require(len(leads) == 6, "Expected 6 Norwich cohort records")
    require(leads["SB604.SG"]["disposition"] == "admitted" and leads["SB604.SG"]["study05_gp99"] == "0.9981", "SB604.SG admitted status")
    require(leads["SB605.SG"]["disposition"] == "admitted" and leads["SB676.SG"]["disposition"] == "admitted", "SB605/SB676 status")
    require(leads["SB696.SG"]["disposition"] == "retained_research_lead", "SB696.SG lead status")
    require(leads["SB606.SG"]["disposition"] == "excluded_archived_duplicate", "SB606.SG duplicate status")
    require(leads["SB671.SG"]["disposition"] == "excluded_archived_duplicate", "SB671.SG duplicate status")

    trees = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in read_tsv_bytes(files["trees.tsv"])}
    require(trees[("mt", "H5c2")] == ("H5c", "15") and trees[("mt", "H3w")] == ("H3", "13"), "SB605/SB676 mt tree paths")
    require(trees[("mt", "J1c5c")] == ("J1c5", "15") and trees[("mt", "J1c5c1")] == ("J1c5c", "16"), "SB604 mt tree paths")
    require(
        trees[("Y", "J-ZS4312")] == ("J-ZS4336", "27")
        and trees[("Y", "J-Y6384")] == ("J-ZS4312", "28")
        and trees[("Y", "J-ZS4306")] == ("J-Y6384", "29"),
        "SB604 YFull tree paths",
    )

    # Hygiene and style checks
    for p in list(HERE.glob("*.md")) + list(HERE.glob("*.py")) + list(OUT.rglob("*.tsv")) + list(OUT.rglob("*.jsonl")):
        if p.name == "verify.py":
            continue
        low = p.read_text(encoding="utf8", errors="ignore").lower()
        for tok in FORBIDDEN_PRIV:
            require(tok not in low, f"Private or local-path token {tok!r} in {p.relative_to(HERE)}")
    for md in (HERE / "README.md", HERE / "DESIGN.md"):
        if md.is_file():
            low = md.read_text(encoding="utf8").lower()
            for phrase in FORBIDDEN_STYLE:
                pat = r"\b" + re.escape(phrase.strip()) + r"\b"
                require(re.search(pat, low) is None, f"Disallowed phrasing {phrase!r} in {md.name}")

    print(f"[PASS] Rebuilt and audited all {len(files)} Norwich release files (382 profiles, 31 roots, 197 main / 367 exploratory links, 583 archive + 1 supplemental Y calls).")


def replay_discovery(tool: Path, files: dict[str, bytes]) -> None:
    if str(tool.resolve()) not in sys.path:
        sys.path.insert(0, str(tool.resolve()))
    from genetic_network.lineages.evidence import Evidence, validate_observation
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer

    p_main = Panel(load_jsonl(files["panels/panel.jsonl"]))
    p_exp = Panel(load_jsonl(files["panels/exploratory.jsonl"]))
    ped_main = load_jsonl(files["family/pedigrees.jsonl"])
    ped_exp = load_jsonl(files["family/exploratory.jsonl"])
    lin_main = load_jsonl(files["lineages/lineages.jsonl"])
    lin_exp = load_jsonl(files["lineages/exploratory_lineages.jsonl"])

    l_main = Layer(p_main, ped_main)
    l_exp = Layer(p_exp, ped_exp)
    require(len(l_main.births) == 31 and len(l_main.evidence) == 57, "Main Layer counts")
    require(len(l_exp.births) == 31 and len(l_exp.evidence) == 57, "Exploratory Layer counts")

    e_main = Evidence(p_main, lin_main)
    e_exp = Evidence(p_exp, lin_exp)
    require(len(e_main.observations) == len(e_exp.observations) == 583, "Evidence observation count")

    # Validate supplemental_lineages.tsv constructs a valid Discovery marker observation
    supp_row = read_tsv_bytes(files["lineages/supplemental_lineages.tsv"])[0]
    supp_obs = dict(
        kind="observation",
        person=supp_row["genetic_id"],
        system=supp_row["system"],
        assay=supp_row["assay"],
        source=f"{supp_row['source_accession']} ({supp_row['source_run']})",
        source_sha256=sha(files["lineages/supplemental_lineages.tsv"]),
        id=f"{supp_row['genetic_id']}/{supp_row['system']}/{supp_row['source_run']}",
        method=supp_row["method"],
        branch=supp_row["branch"],
        resolution=supp_row["resolution"],
        tree=supp_row["tree"],
        version=supp_row["version"],
        support=supp_row["support"],
        flags=json.loads(supp_row["flags"]),
        markers=dict(
            source=supp_row["source_accession"],
            source_sha256=supp_row["source_sha256"],
            build=supp_row["build"],
            orientation=supp_row["orientation"],
            supporting=supp_row["supporting_ref"],
            conflicting=supp_row["conflicting_ref"],
            missing=supp_row["missing_ref"],
            callable=supp_row["callable_ref"],
        ),
    )
    validate_observation(supp_obs)

    # Cross-release binding must fail
    for label, fn in [
        ("pedigree mismatch", lambda: Layer(p_main, ped_exp)),
        ("lineage mismatch", lambda: Evidence(p_main, lin_exp)),
    ]:
        try:
            fn()
        except ValueError:
            pass
        else:
            raise AssertionError(f"Accepted {label}")

    print("[PASS] Replayed main and exploratory panels, family layers (31 births, 57 arms), archive lineage companions (583 calls), and supplemental SB604.SG Y marker record in Discovery.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-trees", type=Path, default=DEFAULT_BASE_TREES)
    ap.add_argument("--annotation", type=Path)
    ap.add_argument("--mt-xml", type=Path)
    ap.add_argument("--y-json", type=Path)
    ap.add_argument("--tool", type=Path)
    args = ap.parse_args()

    files = build(args.base_trees, args.annotation, args.mt_xml, args.y_json)
    audit(files)
    if args.tool:
        replay_discovery(args.tool, files)


if __name__ == "__main__":
    main()
