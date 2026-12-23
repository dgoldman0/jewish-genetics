#!/usr/bin/env python3
"""
Standalone verification suite for network_registry/norwich_release.

Checks exact deterministic rebuild of all 22 release files (panels, family
evidence, lineage evidence, Norwich leads table, and updated trees.tsv),
public-data hygiene, and (with --tool) live Discovery Layer & Evidence replay.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import re
import sys

from build import (
    DEFAULT_CARPATHIAN_TREES,
    HERE,
    NORWICH_IDS,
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
    for rel, expected in files.items():
        p = OUT / rel
        require(p.is_file() and p.read_bytes() == expected, f"Mismatch or missing output: {rel}")

    # Check family & lineage invariants
    people = read_tsv_bytes(files["family/people.tsv"])
    require(len(people) == 381, f"Expected 381 people, got {len(people)}")
    require(sum(r["root"] == "1" for r in people) == 30, "Expected 30 roots")

    rels = read_tsv_bytes(files["family/relationships.tsv"])
    conns = read_tsv_bytes(files["lineages/connections.tsv"])
    require(len(rels) == len(conns), "relationships/connections length mismatch")
    require(sum(int(r["main_segments"]) for r in rels) == 164, "Main segment sum mismatch")
    require(sum(int(r["exploratory_segments"]) for r in rels) == 318, "Exploratory segment sum mismatch")
    require(sum(int(r["main_contact"]) for r in conns) == 132, f"Unexpected main contacts: {sum(int(r['main_contact']) for r in conns)}")

    obs = read_tsv_bytes(files["lineages/observations.tsv"])
    require(len(obs) == 581, f"Expected 581 lineage observations, got {len(obs)}")
    by_ps = {(r["person"], r["system"]): r for r in obs}
    require(by_ps[("SB605.SG", "mt")]["branch"] == "H5c2" and by_ps[("SB605.SG", "mt")]["flags"] == "[]", "SB605.SG mt")
    require(by_ps[("SB676.SG", "mt")]["branch"] == "H3w" and by_ps[("SB676.SG", "mt")]["flags"] == "[]", "SB676.SG mt")
    require(by_ps[("SB676.SG", "Y")]["branch"] == ".." and "SB676_S1_L004" in by_ps[("SB676.SG", "Y")]["flags"], "SB676.SG Y flag")
    require(("SB605.SG", "Y") not in by_ps, "Female SB605.SG must not have Y observation")

    counts = {r["panel"]: r for r in read_tsv_bytes(files["lineages/counts.tsv"])}
    require(list(counts.keys()) == ["jewish", "erfurt", "tarrega", "norwich", "comparison"], "Counts groups")
    require(int(counts["jewish"]["people"]) == 381 and int(counts["norwich"]["people"]) == 2, "Norwich counts")
    require(int(counts["norwich"]["mt_unflagged"]) == 2 and int(counts["norwich"]["y_unflagged"]) == 0, "Norwich unflagged")

    leads = {r["genetic_id"]: r for r in read_tsv_bytes(files["norwich_leads.tsv"])}
    require(len(leads) == 6, "Expected 6 Norwich cohort records")
    require(leads["SB696.SG"]["disposition"] == "retained_research_lead", "SB696.SG lead status")
    require(leads["SB604.SG"]["disposition"] == "outstanding_recovery", "SB604.SG recovery status")
    require(leads["SB606.SG"]["disposition"] == "excluded_archived_duplicate", "SB606.SG duplicate status")
    require(leads["SB671.SG"]["disposition"] == "excluded_archived_duplicate", "SB671.SG duplicate status")

    trees = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in read_tsv_bytes(files["trees.tsv"])}
    require(trees[("mt", "H5c2")] == ("H5c", "15") and trees[("mt", "H3w")] == ("H3", "13"), "Norwich mt tree paths")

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

    print(f"[PASS] Rebuilt and audited all {len(files)} Norwich release files (381 profiles, 164 main / 318 exploratory links, 581 lineage calls).")


def replay_discovery(tool: Path, files: dict[str, bytes]) -> None:
    if str(tool.resolve()) not in sys.path:
        sys.path.insert(0, str(tool.resolve()))
    from genetic_network.lineages.evidence import Evidence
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
    require(len(l_main.births) == 30 and len(l_main.evidence) == 57, "Main Layer counts")
    require(len(l_exp.births) == 30 and len(l_exp.evidence) == 57, "Exploratory Layer counts")

    e_main = Evidence(p_main, lin_main)
    e_exp = Evidence(p_exp, lin_exp)
    require(len(e_main.observations) == len(e_exp.observations) == 581, "Evidence observation count")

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

    print("[PASS] Replayed main and exploratory panels, family layers (30 births, 57 arms), and lineage companions (581 calls) in Discovery.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-trees", type=Path, default=DEFAULT_CARPATHIAN_TREES)
    ap.add_argument("--annotation", type=Path)
    ap.add_argument("--mt-xml", type=Path)
    ap.add_argument("--tool", type=Path)
    args = ap.parse_args()

    files = build(args.base_trees, args.annotation, args.mt_xml)
    audit(files)
    if args.tool:
        replay_discovery(args.tool, files)


if __name__ == "__main__":
    main()
