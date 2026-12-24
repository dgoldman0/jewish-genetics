#!/usr/bin/env python3
"""
Build the three-Norwich-root Jewish network release bundle under
network_registry/norwich_release/outputs/, preserving the earlier 379-person
network_registry/family/ and network_registry/lineages/ baselines intact.

Produces:
  - outputs/panels/{panel.jsonl, exploratory.jsonl}
  - outputs/family/{people.tsv, relationships.tsv, reviews.tsv, intersection.tsv,
                    inputs.tsv, pedigrees.jsonl, exploratory.jsonl}
  - outputs/lineages/{annotations.tsv, inputs.tsv, observations.tsv, bindings.tsv,
                      counts.tsv, connections.tsv, erfurt_reviews.tsv,
                      erfurt_labels.tsv, erfurt_overlap.tsv,
                      supplemental_lineages.tsv,
                      lineages.jsonl, exploratory_lineages.jsonl}
  - outputs/norwich_leads.tsv
  - outputs/trees.tsv
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
REG_ROOT = HERE.parent
REPO_ROOT = REG_ROOT.parent
OUT = HERE / "outputs"

PRIOR_FAMILY = REG_ROOT / "family" / "outputs"
PRIOR_LINEAGES = REG_ROOT / "lineages" / "outputs"
STUDY14_OUT = REPO_ROOT / "historical_network" / "14_norwich_network" / "outputs"
STUDY17_OUT = REPO_ROOT / "historical_network" / "17_sb604_19panel_screen" / "outputs"
DEFAULT_BASE_TREES = REPO_ROOT.parent / "adna-cross-site-kinship" / "45_medieval_nw_europe" / "outputs" / "trees.tsv"

AADR_ID = "v66.p1_1240K.aadr.PUB.anno"
AADR_ACCESSION = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
AADR_BYTES = 13443726
AADR_SHA256 = "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a"

SUPP_ID = "pallares_2026_s1_zip"
SUPP_ACCESSION = "PRJEB107193 doi:10.3390/genes17030358 supplement"
SUPP_BYTES = 1151314
SUPP_SHA256 = "49cfcf5abde6aedeea2e628beef3883190995ae172f4ccea3438b3b11a8b3ff9"

MT_XML_SHA256 = "6f517e79d3148abee3cb670017caa919f507d531d0493b6bd7f3f83140294de8"
Y_JSON_SHA256 = "b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86"
BASE_TREES_SHA256 = "dc350ee31547a1d970b93a0eed1030c2b56d6a32ffb36ac05bb800aa54ab1b0f"

NORWICH_2_IDS = {"SB605.SG", "SB676.SG"}
NORWICH_IDS = {"SB604.SG", "SB605.SG", "SB676.SG"}
TARREGA_IDS = {"ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"}

# Verified AADR v66.p1 .anno rows for SB604.SG, SB605.SG, and SB676.SG (BraceBarnesCurrBiol2022)
NORWICH_FAMILY_ROWS = [
    dict(
        id="SB604.SG",
        master_id="SB604",
        skeletal_code="Sk 74",
        root="1",
        sex="M",
        site="Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
        mean_ce="1200.0",
        date="1150-1250 CE",
        assay="Shotgun",
        review="mt_unknown,damage_unknown",
        build="GRCh37",
        source="https://doi.org/10.1016/j.cub.2022.08.036",
        publication="BraceBarnesCurrBiol2022",
        damage="..",
        mt="..",
        x="..",
        hapcon="[0.007,0.009]",
        warning="..",
    ),
    dict(
        id="SB605.SG",
        master_id="SB605",
        skeletal_code="Sk 69",
        root="1",
        sex="F",
        site="Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
        mean_ce="1200.0",
        date="1150-1250 CE",
        assay="Shotgun",
        review="mt_unknown,damage_unknown",
        build="GRCh37",
        source="https://doi.org/10.1016/j.cub.2022.08.036",
        publication="BraceBarnesCurrBiol2022",
        damage="..",
        mt="..",
        x="n/a (female)",
        hapcon="n/a (female)",
        warning="..",
    ),
    dict(
        id="SB676.SG",
        master_id="SB676",
        skeletal_code="SK73",
        root="1",
        sex="M",
        site="Norwich (England, Norwich, Chapelfield Shopping Center, well shaft)",
        mean_ce="1200.0",
        date="1150-1250 CE",
        assay="Shotgun",
        review="mt_unknown,damage_unknown",
        build="GRCh37",
        source="https://doi.org/10.1016/j.cub.2022.08.036",
        publication="BraceBarnesCurrBiol2022",
        damage="..",
        mt="..",
        x="..",
        hapcon="[0.003,0.005]",
        warning="..",
    ),
]

NORWICH_ANNOTATION_ROWS = [
    dict(
        genetic_id="SB604.SG",
        master_id="SB604",
        assay="Shotgun",
        sex="M",
        y="..",
        y_isogg="..",
        y_manual="SB604A2_S2_L002",
        mt="J1c5c1",
        assessment="Pass",
        warnings="..",
        input_id=AADR_ID,
        mt_quality="NA",
        y_quality="NA",
    ),
    dict(
        genetic_id="SB605.SG",
        master_id="SB605",
        assay="Shotgun",
        sex="F",
        y="n/a (female)",
        y_isogg="n/a (female)",
        y_manual="n/a (female)",
        mt="H5c2",
        assessment="Pass",
        warnings="..",
        input_id=AADR_ID,
        mt_quality="NA",
        y_quality="NA",
    ),
    dict(
        genetic_id="SB676.SG",
        master_id="SB676",
        assay="Shotgun",
        sex="M",
        y="..",
        y_isogg="..",
        y_manual="SB676_S1_L004",
        mt="H3w",
        assessment="Pass",
        warnings="..",
        input_id=AADR_ID,
        mt_quality="NA",
        y_quality="NA",
    ),
]

NORWICH_BIRTHS = [
    dict(
        kind="birth",
        person="SB604.SG",
        early=1050,
        late=1250,
        sex="M",
        source="AADR v66.p1 burial range 1150-1250 CE, possible age 0 to 100",
    ),
    dict(
        kind="birth",
        person="SB605.SG",
        early=1050,
        late=1250,
        sex="F",
        source="AADR v66.p1 burial range 1150-1250 CE, possible age 0 to 100",
    ),
    dict(
        kind="birth",
        person="SB676.SG",
        early=1050,
        late=1250,
        sex="M",
        source="AADR v66.p1 burial range 1150-1250 CE, possible age 0 to 100",
    ),
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_tsv_bytes(data: bytes) -> list[dict]:
    return list(csv.DictReader(io.StringIO(data.decode("utf8"), newline=""), delimiter="\t", strict=True))


def read_tsv(path: Path) -> list[dict]:
    return read_tsv_bytes(path.read_bytes())


def encode_tsv(rows: list[dict]) -> bytes:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode("utf8")


def encode_jsonl(rows: list[dict]) -> bytes:
    return "".join(
        json.dumps(r, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
        for r in rows
    ).encode("utf8")


def load_jsonl(data: bytes) -> list[dict]:
    return [json.loads(line) for line in data.decode("utf8").splitlines() if line.strip()]


def build_observations(annotation_rows: list[dict]) -> list[dict]:
    calls = []
    for r in sorted(annotation_rows, key=lambda x: x["genetic_id"]):
        who = r["genetic_id"]
        archive = r["input_id"] == AADR_ID
        accession = AADR_ACCESSION if archive else SUPP_ACCESSION
        source_sha = AADR_SHA256 if archive else SUPP_SHA256
        for system in ("mt", "Y"):
            y = system == "Y"
            if y and r["sex"] != "M":
                continue
            val = r[system.lower()]
            label = None if val in ("..", "n/a (<2x)") else val
            require(label is None or (label.isprintable() and label[:1].isupper()), f"Invalid code {who}: {val}")
            flags = []
            if archive and r["warnings"] != "..":
                flags.append(r["warnings"])
            if y and r["y_manual"] != "..":
                flags.append("Review manual Y annotation " + r["y_manual"])
            title = (accession + " " + AADR_ID) if archive else (accession + (" Table S10" if y else " Table S6"))
            resolution = (
                ("automatic terminal notation" if y else "archive mtDNA label")
                if archive
                else ("published Yleaf label" if y else "published mtDNA label")
            )
            calls.append(dict(
                kind="observation",
                person=who,
                system=system,
                assay=r["assay"],
                source=title,
                source_sha256=source_sha,
                id=f"{who}/{system}",
                method="archive",
                branch=label,
                resolution=resolution,
                tree="YFull" if (y and archive) else None,
                version="12.03" if (y and archive) else None,
                support="reported" if label else "uncertain",
                flags=flags,
            ))
    return calls


def build_supplemental_y() -> bytes:
    """Build supplemental_lineages.tsv in exact genetic-networks supplemental_lineages.py schema for SB604.SG."""
    ypath_file = STUDY17_OUT / "sb604_yfull_path.tsv"
    ypath_bytes = ypath_file.read_bytes()
    rows = read_tsv_bytes(ypath_bytes)
    path_rows = [r for r in rows if r["role"] == "path"]
    child_rows = [r for r in rows if r["role"] == "child_of_tip"]
    tip = next(r for r in path_rows if r["branch"] == "J-ZS4306")

    n_total = sum(int(r["n_snps_total"]) for r in path_rows)
    n_cov = sum(int(r["n_snps_cov"]) for r in path_rows)
    n_der = sum(int(r["n_der_snps"]) for r in path_rows)
    n_anc = sum(int(r["n_anc_snps"]) for r in path_rows)
    n_der_tv = sum(int(r["n_der_tv"]) for r in path_rows)
    n_der_reads = sum(int(r["der_reads"]) for r in path_rows)
    n_child_anc = sum(int(r["n_anc_snps"]) for r in child_rows)
    n_child_reads = sum(int(r["anc_reads"]) for r in child_rows)
    require(n_der == 346 and n_anc == 0 and int(tip["n_der_snps"]) == 10 and n_child_anc == 8,
            f"Unexpected SB604 YFull path counts: der={n_der}, anc={n_anc}, child_anc={n_child_anc}")

    s1 = json.loads((STUDY17_OUT / "sb604_stage1_summary.json").read_text(encoding="utf8"))
    supp_rows = [dict(
        genetic_id="SB604.SG",
        master_id="SB604",
        system="Y",
        assay="Shotgun",
        method="markers",
        branch="J-ZS4306",
        tree="YFull",
        version="12.03",
        resolution="Direct BAM YFull pileup (GRCh37; basal J-ZS4306* with all 3 covered daughter clades ancestral)",
        support="supported",
        flags="[]",
        source_accession="ENA:PRJEB55223 doi:10.1016/j.cub.2022.08.036 (Study 17 sb604_yfull_path.tsv)",
        source_run="ERR10077611",
        source_sha256=sha(ypath_bytes),
        build="GRCh37",
        orientation="forward",
        supporting_ref=f"sb604_yfull_path.tsv:SB604.SG:der_snps={n_der};der_tv={n_der_tv};der_reads={n_der_reads};tip_der={tip['n_der_snps']}",
        conflicting_ref=f"sb604_yfull_path.tsv:SB604.SG:path_anc_snps={n_anc};child_anc_snps={n_child_anc};child_anc_reads={n_child_reads}",
        missing_ref=f"sb604_yfull_path.tsv:SB604.SG:path_uncovered={n_total - n_cov}",
        callable_ref=f"sb604_yfull_path.tsv:SB604.SG:path_cov={n_cov}/{n_total};yfull_tested={s1['yfull_snps_tested']};bam_cov=14.17x",
        qc_tier="HIGH",
    )]
    return encode_tsv(supp_rows)


def build_norwich_leads() -> bytes:
    """Update Study 14's six-genome PRJEB55223 audit to reflect SB604.SG admission in Study 17."""
    rows = read_tsv(STUDY14_OUT / "norwich_cohort_status.tsv")
    require(len(rows) == 6, "Expected 6 Norwich cohort status rows")
    updated = []
    for r in rows:
        row = dict(r)
        if row["genetic_id"] == "SB604.SG":
            row["study05_gp99"] = "0.9981"
            row["disposition"] = "admitted"
            row["rationale"] = (
                "Distinct Pass-release high-coverage male genome (14.17x BAM depth, 7.31x chrX) recovered via "
                "AWS S3 SRA Normalized (ERR10077611), damage-masked clean2m calls, and GLIMPSE2 diploid imputation "
                "(99.81% GP>=0.99); Study 17 admitted 33 main (>=12 cM) and 16 clean_strict exploratory (8-12 cM) "
                "links; AADR stray manual Y string conservatively flagged in archive observations alongside "
                "direct BAM YFull J-ZS4306* call in supplemental_lineages.tsv."
            )
        updated.append(row)
    return encode_tsv(updated)


def lineage_coverage(name: str, people_ids: set[str], calls: list[dict]) -> dict:
    reported = [r for r in calls if r["branch"]]
    clear = [r for r in reported if not r["flags"]]
    return dict(
        panel=name,
        people=len(people_ids),
        any_reported=len({r["person"] for r in reported}),
        y_reported=sum(r["system"] == "Y" for r in reported),
        mt_reported=sum(r["system"] == "mt" for r in reported),
        any_unflagged=len({r["person"] for r in clear}),
        y_unflagged=sum(r["system"] == "Y" for r in clear),
        mt_unflagged=sum(r["system"] == "mt" for r in clear),
        missing_calls=len(calls) - len(reported),
        held_pairs=0,
    )


def compare_label(lookup: dict, a: str, b: str, system: str) -> str:
    x, y = lookup.get((a, system)), lookup.get((b, system))
    if not x or not y:
        return "missing"
    if x["flags"] or y["flags"] or not (x["branch"] and y["branch"]):
        return "unresolved"
    return "label_only" if x["branch"] == y["branch"] else "different_label"


def verify_norwich_against_aadr(annotation_path: Path) -> None:
    raw = annotation_path.read_bytes()
    require(len(raw) == AADR_BYTES and sha(raw) == AADR_SHA256, "AADR v66.p1 .anno digest mismatch")
    found = {}
    cols = dict(genetic_id=0, master_id=2, skeletal_code=3, pub=5, bp=10, date=12, site=15,
                assay=21, sex=30, y=34, y_isogg=35, y_manual=36, mt=38, mt_q=39, damage=40,
                x=42, hapcon=43, assessment=47, warnings=48)
    for row in csv.reader(io.StringIO(raw.decode("utf8"), newline=""), delimiter="\t", strict=True):
        if row and row[0].strip() in NORWICH_IDS:
            found[row[0].strip()] = {k: row[i].strip() for k, i in cols.items()}
    require(set(found) == NORWICH_IDS, "Missing Norwich rows in AADR .anno")
    for fam, ann in zip(NORWICH_FAMILY_ROWS, NORWICH_ANNOTATION_ROWS, strict=True):
        r = found[fam["id"]]
        require(r["master_id"] == fam["master_id"] == ann["master_id"], fam["id"])
        require(r["skeletal_code"] == fam["skeletal_code"] and r["site"] == fam["site"], fam["id"])
        require(r["date"] == fam["date"] and 1950 - float(r["bp"]) == float(fam["mean_ce"]), fam["id"])
        require(r["assay"] == fam["assay"] == ann["assay"] and r["sex"] == fam["sex"] == ann["sex"], fam["id"])
        require(r["pub"] == fam["publication"] and r["damage"] == fam["damage"] and r["mt_q"] == fam["mt"], fam["id"])
        require(r["x"] == fam["x"] and r["hapcon"] == fam["hapcon"] and r["warnings"] == fam["warning"], fam["id"])
        require(r["y"] == ann["y"] and r["y_isogg"] == ann["y_isogg"] and r["y_manual"] == ann["y_manual"], fam["id"])
        require(r["mt"] == ann["mt"] and r["assessment"] == ann["assessment"] and r["warnings"] == ann["warnings"], fam["id"])


def build_trees(base_trees_path: Path, mt_xml_path: Path | None, y_json_path: Path | None) -> bytes:
    base_bytes = base_trees_path.read_bytes()
    require(sha(base_bytes) == BASE_TREES_SHA256, "Unexpected base trees.tsv digest")
    rows = read_tsv_bytes(base_bytes)

    if mt_xml_path is not None:
        xml_bytes = mt_xml_path.read_bytes()
        require(sha(xml_bytes) == MT_XML_SHA256, "Unexpected mt.xml digest")
        root = ET.fromstring(xml_bytes)
        found_mt = {}
        def walk(elem, parent=None, depth=0):
            name = elem.attrib.get("name")
            if name in ("H5c2", "H3w", "J1c5", "J1c5c", "J1c5c1"):
                found_mt[name] = (parent, depth)
            for child in elem:
                if child.tag == "haplogroup":
                    walk(child, name if name else parent, depth + (1 if name else 0))
        walk(root)
        require(found_mt == {
            "H5c2": ("H5c", 15),
            "H3w": ("H3", 13),
            "J1c5": ("J1c", 14),
            "J1c5c": ("J1c5", 15),
            "J1c5c1": ("J1c5c", 16),
        }, f"Unexpected mt.xml paths: {found_mt}")

    if y_json_path is not None:
        y_bytes = y_json_path.read_bytes()
        require(sha(y_bytes) == Y_JSON_SHA256, "Unexpected y.json digest")
        ydata = json.loads(y_bytes.decode("utf8"))
        for par, chld in (("J-Y15152", "J-ZS4336"), ("J-ZS4336", "J-ZS4312"), ("J-ZS4312", "J-Y6384"), ("J-Y6384", "J-ZS4306")):
            require(chld in ydata.get(par, []), f"Missing Y edge {par} -> {chld} in y.json")

    existing = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in rows}
    require(existing.get(("mt", "H5c2")) == ("H5c", "15") and existing.get(("mt", "H3w")) == ("H3", "13"),
            "Missing H5c2 or H3w in base trees.tsv")
    require(existing.get(("mt", "J1c5")) == ("J1c", "14"), "Missing J1c5 parent in base trees.tsv")
    require(existing.get(("Y", "J-ZS4336")) == ("J-Y15152", "26"), "Missing J-ZS4336 parent in base trees.tsv")

    additions = [
        dict(system="mt", branch="J1c5c", parent="J1c5", depth="15"),
        dict(system="mt", branch="J1c5c1", parent="J1c5c", depth="16"),
        dict(system="Y", branch="J-ZS4312", parent="J-ZS4336", depth="27"),
        dict(system="Y", branch="J-Y6384", parent="J-ZS4312", depth="28"),
        dict(system="Y", branch="J-ZS4306", parent="J-Y6384", depth="29"),
    ]
    for add in additions:
        k = (add["system"], add["branch"])
        if k not in existing:
            rows.append(add)
    rows.sort(key=lambda r: (r["system"], r["branch"]))
    return encode_tsv(rows)


def build(
    base_trees_path: Path,
    annotation_path: Path | None = None,
    mt_xml_path: Path | None = None,
    y_json_path: Path | None = None,
) -> dict[str, bytes]:
    if annotation_path is not None:
        verify_norwich_against_aadr(annotation_path)

    # 1. Panels (382 profiles, 31 medieval roots, 1,566 frozen modern entries, 197 main / 367 exploratory links)
    main_raw = (STUDY17_OUT / "jewish_norwich3_main_12cm.jsonl").read_bytes()
    exp_raw = (STUDY17_OUT / "jewish_norwich3_exploratory_8cm.jsonl").read_bytes()
    main_recs = load_jsonl(main_raw)
    exp_recs = load_jsonl(exp_raw)
    main_bytes = encode_jsonl(main_recs)
    exp_bytes = encode_jsonl(exp_recs)
    require(main_bytes == main_raw and exp_bytes == exp_raw, "Non-canonical Study 17 panel JSONL")
    main_digest = sha(main_bytes)
    exp_digest = sha(exp_bytes)

    main_people = {r["id"]: r for r in main_recs if r["kind"] == "person"}
    exp_people = {r["id"]: r for r in exp_recs if r["kind"] == "person"}
    require(main_people == exp_people and len(main_people) == 382, "Expected 382 identical people across panels")
    roots = {pid for pid, rec in main_people.items() if rec["root"]}
    require(len(roots) == 31 and NORWICH_IDS <= roots, "Expected 31 roots including SB604.SG, SB605.SG, SB676.SG")
    require(sum(r["kind"] == "entry" for r in main_recs) == 1566 and sum(r["kind"] == "entry" for r in exp_recs) == 1566,
            "Expected 1,566 frozen modern entries")

    main_counts = Counter(tuple(sorted((r["a"], r["b"]))) for r in main_recs if r["kind"] == "link")
    exp_counts = Counter(tuple(sorted((r["a"], r["b"]))) for r in exp_recs if r["kind"] == "link")
    require(sum(main_counts.values()) == 197 and len(main_counts) == 94, "Unexpected main link counts")
    require(sum(exp_counts.values()) == 367 and len(exp_counts) == 161, "Unexpected exploratory link counts")

    # 2. Family roster (382 people)
    prior_people = read_tsv(PRIOR_FAMILY / "people.tsv")
    require(len(prior_people) == 379, "Expected 379 prior people")
    people_rows = sorted(prior_people + NORWICH_FAMILY_ROWS, key=lambda r: r["id"])
    people_by_id = {r["id"]: r for r in people_rows}
    require(people_by_id.keys() == main_people.keys(), "Family people roster mismatch with panels")
    for pid, r in people_by_id.items():
        p = main_people[pid]
        require(r["root"] == str(int(p["root"])) and all(r[k] == p[k] for k in ("site", "assay", "mean_ce", "date", "review")),
                f"Profile mismatch for {pid}")

    # 3. Family pedigrees (31 births + 57 arms = 88 records, bound to each panel)
    prior_peds = load_jsonl((PRIOR_FAMILY / "pedigrees.jsonl").read_bytes())
    prior_births = [{k: v for k, v in r.items() if k != "release"} for r in prior_peds if r["kind"] == "birth"]
    prior_arms = [{k: v for k, v in r.items() if k != "release"} for r in prior_peds if r["kind"] == "arm"]
    require(len(prior_births) == 28 and len(prior_arms) == 57, "Expected 28 prior births and 57 prior arms")
    all_births = sorted(prior_births + NORWICH_BIRTHS, key=lambda r: r["person"])
    require({r["person"] for r in all_births} == roots, "Birth records must cover all 31 roots")
    ped_main_bytes = encode_jsonl([dict(r, release=main_digest) for r in all_births + prior_arms])
    ped_exp_bytes = encode_jsonl([dict(r, release=exp_digest) for r in all_births + prior_arms])

    # 4. Family relationships (123 prior pairs + Study 13 + Study 14 + Study 17 newly linked pairs)
    prior_rels = {(r["a"], r["b"]): dict(r) for r in read_tsv(PRIOR_FAMILY / "relationships.tsv")}
    all_pairs = sorted(prior_rels.keys() | main_counts.keys() | exp_counts.keys())
    rel_rows = []
    for a, b in all_pairs:
        require(a < b, f"Unsorted pair {(a, b)}")
        mc, ec = main_counts[(a, b)], exp_counts[(a, b)]
        if (a, b) in prior_rels:
            row = dict(prior_rels[(a, b)])
            row["main_segments"] = str(mc)
            row["exploratory_segments"] = str(ec)
            if mc > 0 or ec > 0:
                row["replicated"] = "1"
            rel_rows.append(row)
        else:
            gap = abs(Decimal(people_by_id[a]["mean_ce"]) - Decimal(people_by_id[b]["mean_ce"]))
            if "SB604.SG" in (a, b):
                src_label = "17_sb604_19panel_screen"
            elif ({a, b} & NORWICH_2_IDS):
                src_label = "14_norwich_network"
            else:
                src_label = "13_exploratory_8cm_panel"
            rel_rows.append(dict(
                a=a,
                b=b,
                medieval_starts=str(len({a, b} & roots)),
                mean_gap_years=str(gap),
                family="none",
                parent="unknown",
                genome="0",
                dated="NA",
                omitted_chromosomes="NA",
                eastern="NA",
                survey="NA",
                regional_direct_trigger="NA",
                marker_source="NA",
                markers="NA",
                transversions="NA",
                recurring_screen="0",
                read_ratio="NA",
                read_ratio_tv="NA",
                replay="NA",
                main_segments=str(mc),
                exploratory_segments=str(ec),
                replicated="1",
                evidence="measured_only",
                source=src_label,
            ))

    reviews_bytes = (PRIOR_FAMILY / "reviews.tsv").read_bytes()
    intersection_bytes = (PRIOR_FAMILY / "intersection.tsv").read_bytes()
    norwich_leads_bytes = build_norwich_leads()

    family_people_bytes = encode_tsv(people_rows)
    family_rel_bytes = encode_tsv(rel_rows)

    family_inputs_rows = [
        dict(repository="jewish-genetics", file="historical_network/17_sb604_19panel_screen/outputs/jewish_norwich3_main_12cm.jsonl",
             accession="GRCh37 public panel (AADR v66.p1, PRJEB107193, PRJEB55223 [SB604/SB605/SB676], Behar 2013, Bray GSE23636)",
             bytes=len(main_bytes), sha256=main_digest),
        dict(repository="jewish-genetics", file="historical_network/17_sb604_19panel_screen/outputs/jewish_norwich3_exploratory_8cm.jsonl",
             accession="GRCh37 public exploratory panel (+Study 13 8-12 cM +Study 14 & Study 17 Norwich 8-12 cM)",
             bytes=len(exp_bytes), sha256=exp_digest),
        dict(repository="jewish-genetics", file="network_registry/norwich_release/outputs/norwich_leads.tsv",
             accession="ENA:PRJEB55223 / AADR v66.p1 6-genome Norwich cohort audit (updated Study 17)",
             bytes=len(norwich_leads_bytes), sha256=sha(norwich_leads_bytes)),
        dict(repository="jewish-genetics", file="network_registry/family/outputs/people.tsv",
             accession="Pinned 379-person pre-Norwich family roster",
             bytes=(PRIOR_FAMILY / "people.tsv").stat().st_size, sha256=sha((PRIOR_FAMILY / "people.tsv").read_bytes())),
        dict(repository="jewish-genetics", file="network_registry/family/outputs/relationships.tsv",
             accession="Pinned pre-Norwich pair relationship ledger",
             bytes=(PRIOR_FAMILY / "relationships.tsv").stat().st_size, sha256=sha((PRIOR_FAMILY / "relationships.tsv").read_bytes())),
        dict(repository="jewish-genetics", file="network_registry/family/outputs/pedigrees.jsonl",
             accession="Pinned pre-Norwich pedigree evidence",
             bytes=(PRIOR_FAMILY / "pedigrees.jsonl").stat().st_size, sha256=sha((PRIOR_FAMILY / "pedigrees.jsonl").read_bytes())),
        dict(repository="jewish-genetics", file="network_registry/family/outputs/reviews.tsv",
             accession="Eastern review ledger",
             bytes=len(reviews_bytes), sha256=sha(reviews_bytes)),
        dict(repository="jewish-genetics", file="network_registry/family/outputs/intersection.tsv",
             accession="Shared chr3 QED-7 review test",
             bytes=len(intersection_bytes), sha256=sha(intersection_bytes)),
        dict(repository="AADR", file=AADR_ID, accession=AADR_ACCESSION, bytes=AADR_BYTES, sha256=AADR_SHA256),
    ]
    family_inputs_bytes = encode_tsv(family_inputs_rows)

    # 5. Lineage context (382 archive annotations, 583 archive observations, + BAM-derived supplemental_lineages.tsv)
    prior_ann = read_tsv(PRIOR_LINEAGES / "annotations.tsv")
    require(len(prior_ann) == 379, "Expected 379 prior lineage annotations")
    ann_rows = sorted(prior_ann + NORWICH_ANNOTATION_ROWS, key=lambda r: r["genetic_id"])
    ann_bytes = encode_tsv(ann_rows)

    calls = build_observations(ann_rows)
    require(len(calls) == 583, f"Expected 583 archive lineage observations, got {len(calls)}")
    obs_tsv_rows = [
        {k: json.dumps(v, ensure_ascii=False) if k == "flags" else (".." if v is None else v) for k, v in c.items()}
        for c in calls
    ]
    obs_bytes = encode_tsv(obs_tsv_rows)
    supp_y_bytes = build_supplemental_y()

    lin_main_bytes = encode_jsonl([dict(kind="lineages", schema=1, release=main_digest), *calls])
    lin_exp_bytes = encode_jsonl([dict(kind="lineages", schema=1, release=exp_digest), *calls])

    bindings_rows = [
        dict(
            panel="jewish.jsonl",
            release=main_digest,
            family="pedigrees.jsonl",
            family_sha256=sha(ped_main_bytes),
            lineages="lineages.jsonl",
            lineage_sha256=sha(lin_main_bytes),
        ),
        dict(
            panel="alternatives/jewish-exploratory.jsonl",
            release=exp_digest,
            family="exploratory.jsonl",
            family_sha256=sha(ped_exp_bytes),
            lineages="exploratory_lineages.jsonl",
            lineage_sha256=sha(lin_exp_bytes),
        ),
    ]
    bindings_bytes = encode_tsv(bindings_rows)

    # 5-row archive coverage counts: jewish, erfurt, tarrega, norwich, comparison
    count_groups = [
        ("jewish", set(people_by_id)),
        ("erfurt", {w for w, p in people_by_id.items() if p["root"] == "1" and w not in TARREGA_IDS and w not in NORWICH_IDS}),
        ("tarrega", set(TARREGA_IDS)),
        ("norwich", set(NORWICH_IDS)),
        ("comparison", {w for w, p in people_by_id.items() if p["root"] == "0"}),
    ]
    counts_rows = [
        lineage_coverage(label, ids, [c for c in calls if c["person"] in ids])
        for label, ids in count_groups
    ]
    counts_bytes = encode_tsv(counts_rows)

    # Connections table matching rel_rows 1-to-1
    lookup = {(c["person"], c["system"]): c for c in calls}
    arms_pairs = {tuple(sorted((r["a"], r["b"]))) for r in prior_arms}
    conn_rows = []
    for r in rel_rows:
        a, b = r["a"], r["b"]
        in_arm = (a, b) in arms_pairs
        mc, ec = int(r["main_segments"]), int(r["exploratory_segments"])
        conn_rows.append(dict(
            a=a,
            b=b,
            family=r["family"],
            parent=r["parent"],
            evidence=r["evidence"],
            main_segments=mc,
            exploratory_segments=ec,
            genome=r["genome"],
            replicated=r["replicated"],
            main_contact=int(in_arm or mc > 0),
            exploratory_contact=int(in_arm or ec > 0),
            Y=compare_label(lookup, a, b, "Y"),
            mt=compare_label(lookup, a, b, "mt"),
        ))
    conn_bytes = encode_tsv(conn_rows)

    erfurt_reviews_bytes = (PRIOR_LINEAGES / "erfurt_reviews.tsv").read_bytes()
    erfurt_labels_bytes = (PRIOR_LINEAGES / "erfurt_labels.tsv").read_bytes()
    erfurt_overlap_bytes = (PRIOR_LINEAGES / "erfurt_overlap.tsv").read_bytes()

    ypath_file = STUDY17_OUT / "sb604_yfull_path.tsv"
    lineage_inputs_rows = [
        dict(input_id=AADR_ID, public_source_accession=AADR_ACCESSION, size_bytes=AADR_BYTES, sha256=AADR_SHA256),
        dict(input_id=SUPP_ID, public_source_accession=SUPP_ACCESSION, size_bytes=SUPP_BYTES, sha256=SUPP_SHA256),
        dict(input_id="network_registry/norwich_release/outputs/family/people.tsv",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(family_people_bytes), sha256=sha(family_people_bytes)),
        dict(input_id="network_registry/norwich_release/outputs/family/relationships.tsv",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(family_rel_bytes), sha256=sha(family_rel_bytes)),
        dict(input_id="network_registry/norwich_release/outputs/family/pedigrees.jsonl",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(ped_main_bytes), sha256=sha(ped_main_bytes)),
        dict(input_id="network_registry/norwich_release/outputs/family/exploratory.jsonl",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(ped_exp_bytes), sha256=sha(ped_exp_bytes)),
        dict(input_id="network_registry/norwich_release/outputs/family/inputs.tsv",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(family_inputs_bytes), sha256=sha(family_inputs_bytes)),
        dict(input_id="network_registry/norwich_release/outputs/panels/panel.jsonl",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(main_bytes), sha256=main_digest),
        dict(input_id="network_registry/norwich_release/outputs/panels/exploratory.jsonl",
             public_source_accession="jewish-genetics norwich_release", size_bytes=len(exp_bytes), sha256=exp_digest),
        dict(input_id="network_registry/lineages/outputs/annotations.tsv",
             public_source_accession="Pinned 379-person pre-Norwich lineage extract",
             size_bytes=(PRIOR_LINEAGES / "annotations.tsv").stat().st_size,
             sha256=sha((PRIOR_LINEAGES / "annotations.tsv").read_bytes())),
        dict(input_id="historical_network/17_sb604_19panel_screen/outputs/sb604_yfull_path.tsv",
             public_source_accession="ENA:PRJEB55223 ERR10077611 Study 17 direct BAM YFull pileup",
             size_bytes=ypath_file.stat().st_size,
             sha256=sha(ypath_file.read_bytes())),
    ]
    lineage_inputs_bytes = encode_tsv(lineage_inputs_rows)

    # 6. Updated PhyloTree RSRS 17.2 + YFull tree table (+ mt J1c5c/J1c5c1, + Y J-ZS4312/J-Y6384/J-ZS4306)
    trees_bytes = build_trees(base_trees_path, mt_xml_path, y_json_path)

    return {
        "panels/panel.jsonl": main_bytes,
        "panels/exploratory.jsonl": exp_bytes,
        "family/people.tsv": family_people_bytes,
        "family/relationships.tsv": family_rel_bytes,
        "family/reviews.tsv": reviews_bytes,
        "family/intersection.tsv": intersection_bytes,
        "family/inputs.tsv": family_inputs_bytes,
        "family/pedigrees.jsonl": ped_main_bytes,
        "family/exploratory.jsonl": ped_exp_bytes,
        "lineages/annotations.tsv": ann_bytes,
        "lineages/inputs.tsv": lineage_inputs_bytes,
        "lineages/observations.tsv": obs_bytes,
        "lineages/supplemental_lineages.tsv": supp_y_bytes,
        "lineages/bindings.tsv": bindings_bytes,
        "lineages/counts.tsv": counts_bytes,
        "lineages/connections.tsv": conn_bytes,
        "lineages/erfurt_reviews.tsv": erfurt_reviews_bytes,
        "lineages/erfurt_labels.tsv": erfurt_labels_bytes,
        "lineages/erfurt_overlap.tsv": erfurt_overlap_bytes,
        "lineages/lineages.jsonl": lin_main_bytes,
        "lineages/exploratory_lineages.jsonl": lin_exp_bytes,
        "norwich_leads.tsv": norwich_leads_bytes,
        "trees.tsv": trees_bytes,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-trees", type=Path, default=DEFAULT_BASE_TREES)
    ap.add_argument("--annotation", type=Path, help="Optional AADR v66.p1 .anno to cross-check Norwich rows")
    ap.add_argument("--mt-xml", type=Path, help="Optional PhyloTree RSRS 17.2 mt.xml to verify mtDNA paths")
    ap.add_argument("--y-json", type=Path, help="Optional YFull y.json to verify J-ZS4306 path")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()

    files = build(args.base_trees, args.annotation, args.mt_xml, args.y_json)
    for rel, content in files.items():
        dest = args.out / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(content)

    print(json.dumps({
        "panel_main_sha256": sha(files["panels/panel.jsonl"]),
        "panel_exploratory_sha256": sha(files["panels/exploratory.jsonl"]),
        "annotations_sha256": sha(files["lineages/annotations.tsv"]),
        "supplemental_y_sha256": sha(files["lineages/supplemental_lineages.tsv"]),
        "trees_sha256": sha(files["trees.tsv"]),
        "relationships_rows": len(read_tsv_bytes(files["family/relationships.tsv"])),
        "observations_rows": len(read_tsv_bytes(files["lineages/observations.tsv"])),
        "trees_rows": len(read_tsv_bytes(files["trees.tsv"])),
    }, indent=2))


if __name__ == "__main__":
    main()
