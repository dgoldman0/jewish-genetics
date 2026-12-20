"""Public evidence and record conventions shared with the compact audit."""
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REV = "59214df6135943536d7a298e448c9312850ebd44"
SURVEY = "diaspora_survey/outputs"
TE = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs"
EARLIER = "medieval_jewish_kinship/outputs/stage3c_chr10_haplotype_carriers.tsv"
SNP = "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
H5_SHA = "63d32b339291d4fd8513627b3938eef88bdaf71cc41d7fd1c6fea6378eacd041"
TRIO = ("ROQ4", "I13862.AG", "I14738.AG")
META = [f"{SURVEY}/{x}.tsv" for x in (
    "people", "members", "families", "burials", "panels", "inputs", "dates",
    "recurring", "alignment", "fit", "evidence", "raw_identity", "status"
)] + [EARLIER] + [f"{TE}/{x}.tsv" for x in ("inputs", "bam_qc_damage", "imputation_qc")]


def master(name):
    return name.split(".")[0]


KNOWN = {master(s) for s in TRIO}


def check(condition, description):
    if not condition:
        raise ValueError(description)


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(out, name, data):
    with (out / (name + ".tsv")).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def assay(value):
    if value == "Shotgun":
        return "shotgun"
    if "Twist" in value or value == "TW_WGS":
        return "Twist_mixed"
    check("1240k" in value.lower(), value)
    return "capture"


def roster(repo):
    def table(name):
        return read(repo / SURVEY / (name + ".tsv"))

    old = {master(r["genetic_id"]) for r in read(repo / EARLIER)}
    aliases = {r["olv"]: r["st"] for r in table("burials") if r["both"] == "1"}
    aliases["SB606"] = "SB671"
    family = {r["master_id"]: r["inferred"] for r in table("families") if r["panel"] == "all"}
    people = table("people")
    ids = {p["master_id"] for p in people}
    check(len(people) == len(ids) == 2042 and set(family) == ids, "archive identity")
    check(len(aliases) == 8 and set(aliases) | set(aliases.values()) <= (ids - old), "aliases")
    check(len(old) == 48 and old - ids == {"IND009"}, "prior people")
    check(sum(r["date_check"] != "ok" for r in people) == len(table("dates")), "dates")
    for p in people:
        key = p["master_id"]
        check(p["build"] == "GRCh37" and p["release"].lower() == "pass", key)
        p["representative"] = aliases.get(key, key)
        p["family"] = family[p["representative"]]
        p["technology"] = assay(p["assay"])
        p["group"] = "carrier" if key in KNOWN else "earlier" if key in old else "additional"
        p["issues"] = ",".join(label for label, flag in (
            ("alias", key in aliases), ("damage", p["damage"] == "1"),
            ("file", "possible wrong bam" in p["warning"].lower())) if flag) or "ok"
    return people


def manifest(repo, panel, snp, h5):
    facts = []

    def add(path, identifier, source, revision, expected=None):
        digest = sha(path)
        size = path.stat().st_size
        if expected is not None:
            check(digest == expected["sha256"] and size == int(expected["size_bytes"]), identifier)
        facts.append(dict(input_id=identifier, accession=source, revision=revision,
                          size_bytes=size, sha256=digest))

    for name in META:
        add(repo / name, name, "jewish-genetics", REV)
    expected = {r["input_id"]: r for r in read(repo / SURVEY / "panels.tsv")}
    align, = read(repo / SURVEY / "alignment.tsv")
    check(align["matrix_sha256"] == expected["all.npz"]["sha256"], "survey alignment")
    archive = "AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW"
    add(panel, "all.npz", archive + ", PRJEB107193", REV, expected["all.npz"])
    add(snp, SNP, archive, "v66.p1", expected[SNP])
    add(h5, "ch10.h5", "PRJEB107193, PRJEB53475, 1000 Genomes GRCh37", "te32",
        dict(sha256=H5_SHA, size_bytes=5839678))
    return facts


if __name__ == "__main__":
    print(*META, sep="\n")
