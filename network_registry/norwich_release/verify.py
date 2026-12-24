#!/usr/bin/env python3
"""
Standalone verification suite for network_registry/norwich_release.

Checks exact deterministic rebuild of all 23 release files (panels, family
evidence, archive lineage evidence, BAM-derived supplemental_lineages.tsv,
Norwich leads table, and updated trees.tsv), public-data hygiene, and
(with --tool) live Discovery Layer, Evidence, and Y auto-grouping replay.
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
    require(len(people) == 383, f"Expected 383 people, got {len(people)}")
    require(sum(r["root"] == "1" for r in people) == 32, "Expected 32 roots")

    rels = read_tsv_bytes(files["family/relationships.tsv"])
    conns = read_tsv_bytes(files["lineages/connections.tsv"])
    require(len(rels) == len(conns), "relationships/connections length mismatch")
    require(sum(int(r["main_segments"]) for r in rels) == 197, "Main segment sum mismatch")
    require(sum(int(r["exploratory_segments"]) for r in rels) == 367, "Exploratory segment sum mismatch")
    roq12_rel = next((r for r in rels if (r["a"], r["b"]) == ("ROQ12", "ROQ2")), None)
    require(
        roq12_rel is not None and roq12_rel["evidence"] == "screen_segment"
        and roq12_rel["main_segments"] == "0" and roq12_rel["exploratory_segments"] == "0"
        and roq12_rel["read_ratio"] == "0.8093" and roq12_rel["read_ratio_tv"] == "0.7496",
        f"Unexpected ROQ12 x ROQ2 relationship row: {roq12_rel}",
    )

    ann = {r["genetic_id"]: r for r in read_tsv_bytes(files["lineages/annotations.tsv"])}
    require(len(ann) == 383, "Expected 383 archive annotations")
    require(ann["SB604.SG"]["y_manual"] == "SB604A2_S2_L002", "Preserve raw AADR y_manual on SB604.SG")
    require(ann["SB676.SG"]["y_manual"] == "SB676_S1_L004", "Preserve raw AADR y_manual on SB676.SG")
    require(ann["ROQ12"]["mt"] == "K1a1b1a" and ann["ROQ12"]["sex"] == "F", "ROQ12 archive annotation")

    obs = read_tsv_bytes(files["lineages/observations.tsv"])
    require(len(obs) == 584, f"Expected 584 archive lineage observations, got {len(obs)}")
    by_ps = {(r["person"], r["system"]): r for r in obs}
    require(by_ps[("ROQ12", "mt")]["branch"] == "K1a1b1a" and by_ps[("ROQ12", "mt")]["flags"] == "[]", "ROQ12 mt")
    require(("ROQ12", "Y") not in by_ps, "Female ROQ12 must not have Y observation")
    require(by_ps[("SB604.SG", "mt")]["branch"] == "J1c5c1" and by_ps[("SB604.SG", "mt")]["flags"] == "[]", "SB604.SG mt")
    require(by_ps[("SB604.SG", "Y")]["branch"] == ".." and by_ps[("SB604.SG", "Y")]["flags"] == "[]",
            "SB604.SG archive Y blank placeholder (audited Libraries-token exemption)")
    require(by_ps[("SB605.SG", "mt")]["branch"] == "H5c2" and by_ps[("SB605.SG", "mt")]["flags"] == "[]", "SB605.SG mt")
    require(by_ps[("SB676.SG", "mt")]["branch"] == "H3w" and by_ps[("SB676.SG", "mt")]["flags"] == "[]", "SB676.SG mt")
    require(by_ps[("SB676.SG", "Y")]["branch"] == ".." and by_ps[("SB676.SG", "Y")]["flags"] == "[]",
            "SB676.SG archive Y blank placeholder (audited Libraries-token exemption)")
    require(("SB605.SG", "Y") not in by_ps, "Female SB605.SG must not have Y observation")

    supp = read_tsv_bytes(files["lineages/supplemental_lineages.tsv"])
    require(len(supp) == 2, f"Expected 2 supplemental lineage rows, got {len(supp)}")
    supp_by_id = {r["genetic_id"]: r for r in supp}
    for gid, branch, run in (("SB604.SG", "J-ZS4306", "ERR10077611"), ("SB676.SG", "E-FGC56002", "ERR10077615")):
        sr = supp_by_id[gid]
        require(
            sr["system"] == "Y" and sr["method"] == "markers" and sr["branch"] == branch
            and sr["tree"] == "YFull" and sr["version"] == "12.03" and sr["source_run"] == run
            and sr["support"] == "supported" and sr["flags"] == "[]" and sr["qc_tier"] == "HIGH",
            f"Unexpected supplemental Y row for {gid}: {sr}",
        )

    counts = {r["panel"]: r for r in read_tsv_bytes(files["lineages/counts.tsv"])}
    require(list(counts.keys()) == ["jewish", "erfurt", "tarrega", "norwich", "comparison"], "Counts groups")
    require(int(counts["jewish"]["people"]) == 383 and int(counts["tarrega"]["people"]) == 7
            and int(counts["norwich"]["people"]) == 3, "Panel people counts")
    require(int(counts["tarrega"]["mt_unflagged"]) == 7 and int(counts["norwich"]["mt_unflagged"]) == 3
            and int(counts["norwich"]["y_unflagged"]) == 0, "Archive unflagged counts")

    leads = {r["genetic_id"]: r for r in read_tsv_bytes(files["norwich_leads.tsv"])}
    require(len(leads) == 6, "Expected 6 Norwich cohort records")
    require(leads["SB604.SG"]["disposition"] == "admitted" and leads["SB604.SG"]["study05_gp99"] == "0.9981", "SB604.SG status")
    require(leads["SB605.SG"]["disposition"] == "admitted" and leads["SB676.SG"]["disposition"] == "admitted", "SB605/SB676 status")
    require(leads["SB696.SG"]["disposition"] == "retained_research_lead", "SB696.SG lead status")
    require(leads["SB606.SG"]["disposition"] == "excluded_archived_duplicate", "SB606.SG duplicate status")
    require(leads["SB671.SG"]["disposition"] == "excluded_archived_duplicate", "SB671.SG duplicate status")

    trees = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in read_tsv_bytes(files["trees.tsv"])}
    require(len(trees) == 5142, f"Expected 5,142 tree rows, got {len(trees)}")
    require(trees[("mt", "H5c2")] == ("H5c", "15") and trees[("mt", "H3w")] == ("H3", "13"), "SB605/SB676 mt tree paths")
    require(trees[("mt", "J1c5c")] == ("J1c5", "15") and trees[("mt", "J1c5c1")] == ("J1c5c", "16"), "SB604 mt tree paths")
    require(trees[("mt", "K1a1b1a")] == ("K1a1b1", "20"), "ROQ12 mt tree path")
    require(
        trees[("Y", "J-ZS4312")] == ("J-ZS4336", "27")
        and trees[("Y", "J-Y6384")] == ("J-ZS4312", "28")
        and trees[("Y", "J-ZS4306")] == ("J-Y6384", "29"),
        "SB604 YFull tree paths",
    )
    require(
        trees[("Y", "E-PF2025")] == ("E-PF1962", "17")
        and trees[("Y", "E-PF1974")] == ("E-PF2025", "18")
        and trees[("Y", "E-PF1987")] == ("E-PF1974", "19")
        and trees[("Y", "E-PF1952")] == ("E-PF1987", "20")
        and trees[("Y", "E-FGC56002")] == ("E-PF1952", "21"),
        "SB676 YFull tree paths",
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

    print(
        f"[PASS] Rebuilt and audited all {len(files)} Norwich release files "
        "(383 profiles, 32 roots incl. ROQ12, 1,918 modern entries, 197 main / 367 exploratory links, "
        "584 archive + 2 supplemental Norwich Y calls, 5,142 tree rows)."
    )


def replay_discovery(tool: Path, files: dict[str, bytes]) -> None:
    if str(tool.resolve()) not in sys.path:
        sys.path.insert(0, str(tool.resolve()))
    from genetic_network.lineages.evidence import Evidence, blank_archive, validate_observation
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer

    p_main = Panel(load_jsonl(files["panels/panel.jsonl"]))
    p_exp = Panel(load_jsonl(files["panels/exploratory.jsonl"]))
    require(len(p_main.entries) == len(p_exp.entries) == 1918, "Modern entry count")
    ped_main = load_jsonl(files["family/pedigrees.jsonl"])
    ped_exp = load_jsonl(files["family/exploratory.jsonl"])
    lin_main = load_jsonl(files["lineages/lineages.jsonl"])
    lin_exp = load_jsonl(files["lineages/exploratory_lineages.jsonl"])

    l_main = Layer(p_main, ped_main)
    l_exp = Layer(p_exp, ped_exp)
    require(len(l_main.births) == 32 and len(l_main.evidence) == 58, "Main Layer counts")
    require(len(l_exp.births) == 32 and len(l_exp.evidence) == 58, "Exploratory Layer counts")
    require(("ROQ12", "ROQ2") in l_main.evidence and l_main.evidence[("ROQ12", "ROQ2")]["evidence"] == "screen_segment",
            "ROQ12 x ROQ2 family arm in Discovery Layer")

    e_main = Evidence(p_main, lin_main)
    e_exp = Evidence(p_exp, lin_exp)
    require(len(e_main.observations) == len(e_exp.observations) == 584, "Evidence observation count")
    for gid in ("SB604.SG", "SB676.SG"):
        keys = e_main.calls[(gid, "Y")]
        require(len(keys) == 1 and blank_archive(e_main.observations[keys[0]]),
                f"{gid}/Y archive row must satisfy blank_archive() for supplemental coexistence")

    # Validate supplemental_lineages.tsv constructs valid Discovery marker observations
    for supp_row in read_tsv_bytes(files["lineages/supplemental_lineages.tsv"]):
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

    print(
        "[PASS] Replayed main and exploratory panels (1,918 entries), family layers "
        "(32 births, 58 arms incl. ROQ12 x ROQ2), archive lineage companions (584 calls, "
        "SB604.SG & SB676.SG blank_archive ready), and both supplemental Norwich Y marker records in Discovery."
    )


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
