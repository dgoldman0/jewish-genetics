#!/usr/bin/env python3
"""
Build the three-Norwich-root + ROQ12 Jewish network release bundle under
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
STUDY18_OUT = REPO_ROOT / "historical_network" / "18_sb604_19panel_modern_snowball" / "outputs"
MJK_OUT = REPO_ROOT / "medieval_jewish_kinship" / "outputs"
SB676_YPATH = OUT / "lineages" / "sb676_yfull_path.tsv"
SB676_YSUMMARY = OUT / "lineages" / "sb676_yfull_summary.json"
DEFAULT_BASE_TREES = REPO_ROOT.parent / "adna-cross-site-kinship" / "48_steppe_altai" / "outputs" / "trees.tsv"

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
BASE_TREES_SHA256 = "b1a94439fa048a2915456839caec728fc2e36146dd78e6ef28fd0c1b770e5028"

# Audited AADR v66.p1 clerical typos where col 36 (y_manual) repeats a verbatim token from col 45 (Libraries).
# Pinned exclusively to AADR_SHA256; checked verbatim against col 45 whenever --annotation is supplied.
AADR_V66P1_LIBRARY_Y_MANUAL = frozenset({
    ("SB604.SG", "SB604A2_S2_L002"),
    ("SB676.SG", "SB676_S1_L004"),
})

NORWICH_2_IDS = {"SB605.SG", "SB676.SG"}
NORWICH_IDS = {"SB604.SG", "SB605.SG", "SB676.SG"}
TARREGA_IDS = {"ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ12", "ROQ13"}

ROQ12_PANEL_PERSON = dict(
    kind="person",
    id="ROQ12",
    site="Tarrega_LesRoquetes_FS164",
    mean_ce="1348.0",
    date="1348 CE (July pogrom mass grave)",
    assay="TW_WGS",
    review="none",
    root=True,
    reserved=False,
)

# Verified AADR v66.p1 .anno rows for SB604.SG, SB605.SG, SB676.SG + PRJEB107193 Table S1/S6 + Stage 3b for ROQ12
ADDED_FAMILY_ROWS = [
    dict(
        id="ROQ12",
        master_id="ROQ12",
        skeletal_code="ROQ'07 FS164 UE 1213",
        root="1",
        sex="F",
        site="Tarrega_LesRoquetes_FS164",
        mean_ce="1348.0",
        date="1348 CE (July pogrom mass grave)",
        assay="TW_WGS",
        review="none",
        build="GRCh37",
        source="PRJEB107193",
        publication="PallaresVina2026_PRJEB107193",
        damage="0.1302",
        mt="[0.9444243,0.997688]",
        x="NA",
        hapcon="NA",
        warning="NA",
    ),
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

ADDED_ANNOTATION_ROWS = [
    dict(
        genetic_id="ROQ12",
        master_id="ROQ12",
        assay="TW_WGS",
        sex="F",
        y="n/a (female)",
        y_isogg="-",
        y_manual="..",
        mt="K1a1b1a",
        assessment="PASS",
        warnings="NA",
        input_id=SUPP_ID,
        mt_quality="0.96",
        y_quality="NA",
    ),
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

ADDED_BIRTHS = [
    dict(
        kind="birth",
        person="ROQ12",
        early=1248,
        late=1348,
        sex="F",
        source="PRJEB107193 burial in 1348, possible age 0 to 100",
    ),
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

# Unshared jewish-owned comparison profiles lacking birth records in the earlier 32-root family baseline.
# Bounds are calendar_bounds(date) - 100..late from family/people.tsv (sex verified against people.tsv).
UNSHARED_COMPARISON_BIRTH_BOUNDS: list[tuple[str, int, int]] = [
    ("ASZK-1.SG", 306, 534),
    ("BOL002_antiquity.AG", 30, 235),
    ("BOL007.AG", 161, 420),
    ("BOL008.AG", 135, 335),
    ("CSK025.AG", 500, 800),
    ("DA134.SG", -900, 100),
    ("DA136.SG", -900, 100),
    ("DA143.SG", -900, 100),
    ("DA27_d.SG", 165, 539),
    ("HUN001.SG", 161, 428),
    ("I1639.AG", -133, 201),
    ("I19327.AG", -470, -197),
    ("I19500.AG", -400, -200),
    ("I33809.TW", 200, 500),
    ("I33893.TW", 200, 500),
    ("I5696.SG", -501, -208),
    ("KFJ033.AG", 450, 850),
    ("KFJ036.AG", 550, 850),
    ("KFJ043.AG", 550, 750),
    ("KUP026.AG", 450, 700),
    ("LEO020.AG", 550, 800),
    ("LEO039.AG", 550, 800),
    ("LEO067.AG", 550, 800),
    ("LEO087.AG", 550, 800),
    ("LEO098.AG", 550, 800),
    ("LEO104.AG", 550, 800),
    ("LEO139.AG", 550, 800),
    ("LEO153.AG", 550, 800),
    ("MGS039.AG", 550, 800),
    ("MGS110.AG", 550, 800),
    ("MGS115.AG", 550, 800),
    ("MGS248.AG", 550, 800),
    ("MGS292.AG", 550, 800),
    ("MGS307.AG", 550, 800),
    ("MGS315.AG", 550, 800),
    ("MGS316.AG", 550, 800),
    ("OBT-3.SG", 600, 800),
    ("OBT-56.SG", 600, 800),
    ("PTL013.AG", 350, 500),
    ("R10838.SG", 300, 550),
    ("R11540.SG", -505, -380),
    ("R11653.SG", -550, 550),
    ("TGB023.AG", 300, 600),
    ("TGH015.AG", 300, 600),
    ("TGH016.AG", 300, 600),
    ("TGH058.AG", 300, 600),
    ("VK291.SG", 700, 900),
    ("VK482.SG", 600, 800),
    ("VK486.SG", 600, 800),
    ("VK492.SG", 600, 800),
    ("VK523.SG", -99, 1000),
    ("VK529.SG", 600, 900),
    ("WBK105.SG", -267, 8),
    ("WBK40.SG", -300, 50),
    ("lau001.SG", 400, 1050),
    ("snb018.SG", 350, 500),
]

ROQ12_ROQ2_ARM = dict(
    kind="arm",
    a="ROQ12",
    b="ROQ2",
    evidence="screen_segment",
    copy="unknown",
    markers=None,
    parent="unknown",
    detection=None,
    source="medieval_jewish_kinship stage3b autosomal read check",
)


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


def insert_roq12_into_panel(raw: bytes, new_name: str) -> bytes:
    recs = load_jsonl(raw)
    header = dict(recs[0], name=new_name)
    people = [r for r in recs[1:] if r["kind"] == "person"]
    rest = [r for r in recs[1:] if r["kind"] != "person"]
    require(not any(p["id"] == "ROQ12" for p in people), "ROQ12 already present in base panel")
    people.append(dict(ROQ12_PANEL_PERSON))
    people.sort(key=lambda r: r["id"])
    return encode_jsonl([header, *people, *rest])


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
                is_audited_lib_typo = (
                    archive
                    and source_sha == AADR_SHA256
                    and (who, r["y_manual"]) in AADR_V66P1_LIBRARY_Y_MANUAL
                )
                if not is_audited_lib_typo:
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
    """Build supplemental_lineages.tsv in exact genetic-networks supplemental_lineages.py schema for SB604.SG & SB676.SG."""
    # 1. SB604.SG (Study 17)
    ypath_604 = STUDY17_OUT / "sb604_yfull_path.tsv"
    ypath_604_bytes = ypath_604.read_bytes()
    rows_604 = read_tsv_bytes(ypath_604_bytes)
    path_604 = [r for r in rows_604 if r["role"] == "path"]
    child_604 = [r for r in rows_604 if r["role"] == "child_of_tip"]
    tip_604 = next(r for r in path_604 if r["branch"] == "J-ZS4306")

    n604_tot = sum(int(r["n_snps_total"]) for r in path_604)
    n604_cov = sum(int(r["n_snps_cov"]) for r in path_604)
    n604_der = sum(int(r["n_der_snps"]) for r in path_604)
    n604_anc = sum(int(r["n_anc_snps"]) for r in path_604)
    n604_dtv = sum(int(r["n_der_tv"]) for r in path_604)
    n604_dr = sum(int(r["der_reads"]) for r in path_604)
    n604_ca = sum(int(r["n_anc_snps"]) for r in child_604)
    n604_cr = sum(int(r["anc_reads"]) for r in child_604)
    require(n604_der == 346 and n604_anc == 0 and int(tip_604["n_der_snps"]) == 10 and n604_ca == 8,
            f"Unexpected SB604 YFull path counts: der={n604_der}, anc={n604_anc}, child_anc={n604_ca}")
    s1_604 = json.loads((STUDY17_OUT / "sb604_stage1_summary.json").read_text(encoding="utf8"))

    # 2. SB676.SG (direct chrY BAM pileup, E -> E-FGC56002 across 14 trunk-to-tip steps)
    ypath_676_bytes = SB676_YPATH.read_bytes()
    rows_676 = read_tsv_bytes(ypath_676_bytes)
    path_676 = [r for r in rows_676 if r["role"] == "path" and int(r["depth"]) >= 7]
    child_676 = [r for r in rows_676 if r["role"] == "child_of_tip"]
    tip_676 = next(r for r in path_676 if r["branch"] == "E-FGC56002")

    n676_tot = sum(int(r["n_snps_total"]) for r in path_676)
    n676_cov = sum(int(r["n_snps_cov"]) for r in path_676)
    n676_der = sum(int(r["n_der_snps"]) for r in path_676)
    n676_anc = sum(int(r["n_anc_snps"]) for r in path_676)
    n676_dtv = sum(int(r["n_der_tv"]) for r in path_676)
    n676_dr = sum(int(r["der_reads"]) for r in path_676)
    n676_ca = sum(int(r["n_anc_snps"]) for r in child_676)
    n676_cr = sum(int(r["anc_reads"]) for r in child_676)
    require(
        len(path_676) == 14 and n676_der == 317 and n676_anc == 0
        and int(tip_676["n_der_snps"]) == 1 and int(tip_676["der_reads"]) == 6
        and n676_ca == 5 and n676_cr == 17,
        f"Unexpected SB676 YFull path counts: steps={len(path_676)}, der={n676_der}, anc={n676_anc}, child={n676_ca}/{n676_cr}",
    )
    s_676 = json.loads(SB676_YSUMMARY.read_text(encoding="utf8"))

    supp_rows = [
        dict(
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
            source_sha256=sha(ypath_604_bytes),
            build="GRCh37",
            orientation="forward",
            supporting_ref=f"sb604_yfull_path.tsv:SB604.SG:der_snps={n604_der};der_tv={n604_dtv};der_reads={n604_dr};tip_der={tip_604['n_der_snps']}",
            conflicting_ref=f"sb604_yfull_path.tsv:SB604.SG:path_anc_snps={n604_anc};child_anc_snps={n604_ca};child_anc_reads={n604_cr}",
            missing_ref=f"sb604_yfull_path.tsv:SB604.SG:path_uncovered={n604_tot - n604_cov}",
            callable_ref=f"sb604_yfull_path.tsv:SB604.SG:path_cov={n604_cov}/{n604_tot};yfull_tested={s1_604['yfull_snps_tested']};bam_cov=14.17x",
            qc_tier="HIGH",
        ),
        dict(
            genetic_id="SB676.SG",
            master_id="SB676",
            system="Y",
            assay="Shotgun",
            method="markers",
            branch="E-FGC56002",
            tree="YFull",
            version="12.03",
            resolution="Direct BAM YFull pileup (GRCh37; basal E-FGC56002* with covered daughter clades E-Y142748/E-Y71067 and sibling clades E-M123/E-Y35934/E-Y65865/E-PF2075 ancestral)",
            support="supported",
            flags="[]",
            source_accession="ENA:PRJEB55223 doi:10.1016/j.cub.2022.08.036 (norwich_release sb676_yfull_path.tsv)",
            source_run="ERR10077615",
            source_sha256=sha(ypath_676_bytes),
            build="GRCh37",
            orientation="forward",
            supporting_ref=f"sb676_yfull_path.tsv:SB676.SG:der_snps={n676_der};der_tv={n676_dtv};der_reads={n676_dr};tip_der={tip_676['n_der_snps']};tip_reads={tip_676['der_reads']}",
            conflicting_ref=f"sb676_yfull_path.tsv:SB676.SG:path_anc_snps={n676_anc};child_anc_snps={n676_ca};child_anc_reads={n676_cr}",
            missing_ref=f"sb676_yfull_path.tsv:SB676.SG:path_uncovered={n676_tot - n676_cov}",
            callable_ref=f"sb676_yfull_path.tsv:SB676.SG:path_cov={n676_cov}/{n676_tot};yfull_tested={s_676['yfull_snps_tested']};bam_cov=6.20x;chry_cov=3.49x",
            qc_tier="HIGH",
        ),
    ]
    return encode_tsv(supp_rows)


def build_norwich_leads() -> bytes:
    """Update Study 14's six-genome PRJEB55223 audit to reflect SB604.SG admission and SB676.SG YFull recovery."""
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
                "links; direct BAM YFull J-ZS4306* call attached in supplemental_lineages.tsv alongside audited "
                "AADR v66.p1 Libraries-token exemption for stray manual Y string SB604A2_S2_L002."
            )
        elif row["genetic_id"] == "SB676.SG":
            row["rationale"] = (
                "Distinct Pass-release high-coverage male genome (6.20x BAM depth, 6.51x chrX, 3.49x callable chrY); "
                "rebuilt with damage-masked clean2m calls and GLIMPSE2 diploid imputation (99.35% GP>=0.99); "
                "direct BAM YFull E-FGC56002* call (ERR10077615) attached in supplemental_lineages.tsv alongside "
                "audited AADR v66.p1 Libraries-token exemption for stray manual Y string SB676_S1_L004."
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
                x=42, hapcon=43, libraries=45, assessment=47, warnings=48)
    for row in csv.reader(io.StringIO(raw.decode("utf8"), newline=""), delimiter="\t", strict=True):
        if row and row[0].strip() in NORWICH_IDS:
            found[row[0].strip()] = {k: row[i].strip() for k, i in cols.items()}
    require(set(found) == NORWICH_IDS, "Missing Norwich rows in AADR .anno")
    nor_fam = [r for r in ADDED_FAMILY_ROWS if r["id"] in NORWICH_IDS]
    nor_ann = [r for r in ADDED_ANNOTATION_ROWS if r["genetic_id"] in NORWICH_IDS]
    for fam, ann in zip(nor_fam, nor_ann, strict=True):
        r = found[fam["id"]]
        require(r["master_id"] == fam["master_id"] == ann["master_id"], fam["id"])
        require(r["skeletal_code"] == fam["skeletal_code"] and r["site"] == fam["site"], fam["id"])
        require(r["date"] == fam["date"] and 1950 - float(r["bp"]) == float(fam["mean_ce"]), fam["id"])
        require(r["assay"] == fam["assay"] == ann["assay"] and r["sex"] == fam["sex"] == ann["sex"], fam["id"])
        require(r["pub"] == fam["publication"] and r["damage"] == fam["damage"] and r["mt_q"] == fam["mt"], fam["id"])
        require(r["x"] == fam["x"] and r["hapcon"] == fam["hapcon"] and r["warnings"] == fam["warning"], fam["id"])
        require(r["y"] == ann["y"] and r["y_isogg"] == ann["y_isogg"] and r["y_manual"] == ann["y_manual"], fam["id"])
        require(r["mt"] == ann["mt"] and r["assessment"] == ann["assessment"] and r["warnings"] == ann["warnings"], fam["id"])
        if (fam["id"], r["y_manual"]) in AADR_V66P1_LIBRARY_Y_MANUAL:
            lib_tokens = {tok.strip() for tok in r["libraries"].strip('"').split(",") if tok.strip()}
            require(
                r["y"] == ".." and r["y_manual"] in lib_tokens,
                f"Exempted y_manual {r['y_manual']!r} not verbatim in Libraries {lib_tokens!r} for {fam['id']}",
            )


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
            if name in ("H5c2", "H3w", "J1c5", "J1c5c", "J1c5c1", "K1a1b1a"):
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
            "K1a1b1a": ("K1a1b1", 20),
        }, f"Unexpected mt.xml paths: {found_mt}")

    if y_json_path is not None:
        y_bytes = y_json_path.read_bytes()
        require(sha(y_bytes) == Y_JSON_SHA256, "Unexpected y.json digest")
        ydata = json.loads(y_bytes.decode("utf8"))
        for par, chld in (
            ("J-Y15152", "J-ZS4336"), ("J-ZS4336", "J-ZS4312"), ("J-ZS4312", "J-Y6384"), ("J-Y6384", "J-ZS4306"),
            ("E-Z830", "E-PF1962"), ("E-PF1962", "E-PF2025"), ("E-PF2025", "E-PF1974"),
            ("E-PF1974", "E-PF1987"), ("E-PF1987", "E-PF1952"), ("E-PF1952", "E-FGC56002"),
        ):
            require(chld in ydata.get(par, []), f"Missing Y edge {par} -> {chld} in y.json")

    existing = {(r["system"], r["branch"]): (r["parent"], r["depth"]) for r in rows}
    require(existing.get(("mt", "H5c2")) == ("H5c", "15") and existing.get(("mt", "H3w")) == ("H3", "13"),
            "Missing H5c2 or H3w in base trees.tsv")
    require(existing.get(("mt", "J1c5c1")) == ("J1c5c", "16") and existing.get(("mt", "K1a1b1a")) == ("K1a1b1", "20"),
            "Missing J1c5c1 or K1a1b1a in base trees.tsv")
    require(existing.get(("Y", "J-ZS4306")) == ("J-Y6384", "29") and existing.get(("Y", "E-PF1962")) == ("E-Z830", "16"),
            "Missing J-ZS4306 or E-PF1962 in base trees.tsv")

    additions = [
        dict(system="Y", branch="E-PF2025", parent="E-PF1962", depth="17"),
        dict(system="Y", branch="E-PF1974", parent="E-PF2025", depth="18"),
        dict(system="Y", branch="E-PF1987", parent="E-PF1974", depth="19"),
        dict(system="Y", branch="E-PF1952", parent="E-PF1987", depth="20"),
        dict(system="Y", branch="E-FGC56002", parent="E-PF1952", depth="21"),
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

    # 1. Panels (383 profiles, 32 medieval roots including ROQ12, 1,918 protocol-matched modern entries,
    #    197 main / 367 exploratory links)
    main_base = (STUDY18_OUT / "jewish_norwich3_main_12cm_direct.jsonl").read_bytes()
    exp_base = (STUDY18_OUT / "jewish_norwich3_exploratory_8cm_direct.jsonl").read_bytes()
    main_bytes = insert_roq12_into_panel(
        main_base,
        "Erfurt, Tàrrega, and Norwich / 4b+4d+norwich+roq12 / main + direct 3-Norwich modern entries",
    )
    exp_bytes = insert_roq12_into_panel(
        exp_base,
        "Erfurt, Tàrrega, and Norwich / 4b+4d+8cm+norwich+roq12 / exploratory + direct 3-Norwich modern entries",
    )
    main_recs = load_jsonl(main_bytes)
    exp_recs = load_jsonl(exp_bytes)
    main_digest = sha(main_bytes)
    exp_digest = sha(exp_bytes)

    main_people = {r["id"]: r for r in main_recs if r["kind"] == "person"}
    exp_people = {r["id"]: r for r in exp_recs if r["kind"] == "person"}
    require(main_people == exp_people and len(main_people) == 383, "Expected 383 identical people across panels")
    roots = {pid for pid, rec in main_people.items() if rec["root"]}
    require(len(roots) == 32 and NORWICH_IDS <= roots and "ROQ12" in roots,
            "Expected 32 roots including SB604.SG, SB605.SG, SB676.SG, and ROQ12")
    require(sum(r["kind"] == "entry" for r in main_recs) == 1918 and sum(r["kind"] == "entry" for r in exp_recs) == 1918,
            "Expected 1,918 protocol-matched modern entries (1,566 Erfurt/Tarrega + 352 direct Norwich)")
    require(not any(r["origin"] == "ROQ12" for r in main_recs if r["kind"] == "entry"),
            "ROQ12 must carry 0 modern placement entries")
    require(not any("ROQ12" in (r["a"], r["b"]) for r in exp_recs if r["kind"] == "link"),
            "ROQ12 must carry 0 imputed segment links")

    main_counts = Counter(tuple(sorted((r["a"], r["b"]))) for r in main_recs if r["kind"] == "link")
    exp_counts = Counter(tuple(sorted((r["a"], r["b"]))) for r in exp_recs if r["kind"] == "link")
    require(sum(main_counts.values()) == 197 and len(main_counts) == 94, "Unexpected main link counts")
    require(sum(exp_counts.values()) == 367 and len(exp_counts) == 161, "Unexpected exploratory link counts")

    # 2. Family roster (383 people)
    prior_people = read_tsv(PRIOR_FAMILY / "people.tsv")
    require(len(prior_people) == 379, "Expected 379 prior people")
    people_rows = sorted(prior_people + ADDED_FAMILY_ROWS, key=lambda r: r["id"])
    people_by_id = {r["id"]: r for r in people_rows}
    require(people_by_id.keys() == main_people.keys(), "Family people roster mismatch with panels")
    for pid, r in people_by_id.items():
        p = main_people[pid]
        require(r["root"] == str(int(p["root"])) and all(r[k] == p[k] for k in ("site", "assay", "mean_ce", "date", "review")),
                f"Profile mismatch for {pid}")

    # 3. Family pedigrees (32 root + 56 unshared comparison = 88 births + 58 arms = 146 records, bound to each panel)
    prior_peds = load_jsonl((PRIOR_FAMILY / "pedigrees.jsonl").read_bytes())
    prior_births = [{k: v for k, v in r.items() if k != "release"} for r in prior_peds if r["kind"] == "birth"]
    prior_arms = [{k: v for k, v in r.items() if k != "release"} for r in prior_peds if r["kind"] == "arm"]
    require(len(prior_births) == 28 and len(prior_arms) == 57, "Expected 28 prior births and 57 prior arms")
    unshared_births = [
        dict(
            kind="birth",
            person=pid,
            early=early,
            late=late,
            sex=people_by_id[pid]["sex"],
            source=f"AADR v66.p1 burial range ({people_by_id[pid]['date']}), possible age 0 to 100",
        )
        for pid, early, late in UNSHARED_COMPARISON_BIRTH_BOUNDS
    ]
    all_births = sorted(prior_births + ADDED_BIRTHS + unshared_births, key=lambda r: r["person"])
    all_arms = sorted(prior_arms + [ROQ12_ROQ2_ARM], key=lambda r: (r["a"], r["b"]))
    require(roots <= {r["person"] for r in all_births} and len(all_births) == 88,
            "Birth records must cover all 32 roots plus 56 unshared comparison profiles")
    ped_main_bytes = encode_jsonl([dict(r, release=main_digest) for r in all_births + all_arms])
    ped_exp_bytes = encode_jsonl([dict(r, release=exp_digest) for r in all_births + all_arms])

    # 4. Family relationships (123 prior pairs + Study 13/14/17 newly linked pairs + ROQ12 x ROQ2 Stage 3b read-checked arm)
    prior_rels = {(r["a"], r["b"]): dict(r) for r in read_tsv(PRIOR_FAMILY / "relationships.tsv")}
    roq12_pair = ("ROQ12", "ROQ2")
    all_pairs = sorted(prior_rels.keys() | main_counts.keys() | exp_counts.keys() | {roq12_pair})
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
        elif (a, b) == roq12_pair:
            rel_rows.append(dict(
                a="ROQ12",
                b="ROQ2",
                medieval_starts="2",
                mean_gap_years="0.0",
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
                read_ratio="0.8093",
                read_ratio_tv="0.7496",
                replay="NA",
                main_segments="0",
                exploratory_segments="0",
                replicated="1",
                evidence="screen_segment",
                source="medieval_jewish_kinship stage3b autosomal read check",
            ))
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

    stage3b_audit = MJK_OUT / "stage3b_bam_damage_ibs0_audit.tsv"
    family_inputs_rows = [
        dict(repository="jewish-genetics", file="historical_network/18_sb604_19panel_modern_snowball/outputs/jewish_norwich3_main_12cm_direct.jsonl",
             accession="GRCh37 public panel (AADR v66.p1, PRJEB107193, PRJEB55223 [SB604/SB605/SB676], Behar 2013, Bray GSE23636; protocol-matched +352 direct Norwich entries)",
             bytes=len(main_base), sha256=sha(main_base)),
        dict(repository="jewish-genetics", file="historical_network/18_sb604_19panel_modern_snowball/outputs/jewish_norwich3_exploratory_8cm_direct.jsonl",
             accession="GRCh37 public exploratory panel (+Study 13 8-12 cM +Study 14/17 Norwich +Study 15/18 direct Norwich entries)",
             bytes=len(exp_base), sha256=sha(exp_base)),
        dict(repository="jewish-genetics", file="medieval_jewish_kinship/outputs/stage3b_bam_damage_ibs0_audit.tsv",
             accession="PRJEB107193 ROQ12 x ROQ2 Stage 3b raw BAM autosomal read check (FS 164 x FS 166)",
             bytes=stage3b_audit.stat().st_size, sha256=sha(stage3b_audit.read_bytes())),
        dict(repository="jewish-genetics", file="network_registry/norwich_release/outputs/norwich_leads.tsv",
             accession="ENA:PRJEB55223 / AADR v66.p1 6-genome Norwich cohort audit (updated with SB604.SG & SB676.SG YFull)",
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

    # 5. Lineage context (383 archive annotations, 584 archive observations, + 2 BAM-derived supplemental Y calls)
    prior_ann = read_tsv(PRIOR_LINEAGES / "annotations.tsv")
    require(len(prior_ann) == 379, "Expected 379 prior lineage annotations")
    ann_rows = sorted(prior_ann + ADDED_ANNOTATION_ROWS, key=lambda r: r["genetic_id"])
    ann_bytes = encode_tsv(ann_rows)

    calls = build_observations(ann_rows)
    require(len(calls) == 584, f"Expected 584 archive lineage observations, got {len(calls)}")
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
    arms_pairs = {tuple(sorted((r["a"], r["b"]))) for r in all_arms}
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

    ypath_604 = STUDY17_OUT / "sb604_yfull_path.tsv"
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
             size_bytes=ypath_604.stat().st_size,
             sha256=sha(ypath_604.read_bytes())),
        dict(input_id="network_registry/norwich_release/outputs/lineages/sb676_yfull_path.tsv",
             public_source_accession="ENA:PRJEB55223 ERR10077615 direct BAM YFull pileup",
             size_bytes=SB676_YPATH.stat().st_size,
             sha256=sha(SB676_YPATH.read_bytes())),
    ]
    lineage_inputs_bytes = encode_tsv(lineage_inputs_rows)

    # 6. Updated PhyloTree RSRS 17.2 + YFull tree table (48_steppe_altai 5,137 + 5 SB676.SG E-PF2025..E-FGC56002 = 5,142 rows)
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
    ap.add_argument("--annotation", type=Path, help="Optional AADR v66.p1 .anno to cross-check Norwich rows & Libraries tokens")
    ap.add_argument("--mt-xml", type=Path, help="Optional PhyloTree RSRS 17.2 mt.xml to verify mtDNA paths")
    ap.add_argument("--y-json", type=Path, help="Optional YFull y.json to verify J-ZS4306 & E-FGC56002 paths")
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
