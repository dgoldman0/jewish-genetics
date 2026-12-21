"""Recover published lineage labels on the historical assays selected for placement."""
import sys
import csv
import io
import json
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current, original

HERE = Path(__file__).resolve().parent
ROOT, OUT = HERE.parents[1], HERE / "outputs"
BASE = "0beb49d0e3e454ca8876b563d7c7a480226aaf08"
TOOL = "b078a96a3d67dc598d79c556248e9bbf055d7e9a"
COLLECTION = "2180d0e33cede8cf3dee406103fde85eaf25516f"
SNAPSHOT = "d374a4414fffaf5727cf1d20e6e4c4803a7b03154c4d4bbd06e7ce6e61c167a5"
AADR = "v66.p1_1240K.aadr.PUB.anno"
SUPP = "pallares_2026_s1_zip"
ARCHIVE = {
    AADR: ("AADR v66.p1 doi:10.7910/DVN/FFIDCW", 13443726,
           "4a8e15d0b8d5a8bd6c929ccab7ff83a17091dc91b5e0d8015d9896dd9a5f7f7a"),
    SUPP: ("PRJEB107193 doi:10.3390/genes17030358 supplement", 1151314,
           "49cfcf5abde6aedeea2e628beef3883190995ae172f4ccea3438b3b11a8b3ff9"),
}
FAMILY = HERE.parent / "family/outputs"
ERFURT = ROOT / "erfurt_family/22_erfurt_grave44/outputs"
SEARCH = ROOT / "erfurt_family/16_erfurt_search/outputs"
PUBLICATION = ROOT / "tarrega_erfurt_kinship/06_historical_archival_cross_check/outputs"
HISTORY = ROOT / "medieval_jewish_kinship/outputs/historical_roster.tsv"
SEGMENTS = ROOT / "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv"
TARREGA = {"ROQ2", "ROQ3", "ROQ4", "ROQ5", "ROQ7", "ROQ13"}
COLUMNS = dict(genetic_id=0, master_id=2, assay=21, sex=30, y=34, y_isogg=35,
               y_manual=36, mt=38, assessment=47, warnings=48)


def require(ok, what):
    if not ok:
        raise ValueError(what)


def digest(data):
    return sha256(data).hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def keyed(rows, *cols):
    result = {}
    for r in rows:
        key = r[cols[0]] if len(cols) == 1 else tuple(r[k] for k in cols)
        require(key not in result, f"Duplicate {key}")
        result[key] = r
    return result


def tsv(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def lines(rows):
    return "".join(json.dumps(r, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n"
                   for r in rows).encode()


def objects(data):
    return [json.loads(s) for s in data.splitlines()]


def checked(path, name):
    data = path.read_bytes()
    _, size, expected = ARCHIVE[name]
    require(len(data) == size and digest(data) == expected, f"Different source {name}")
    return data


def tables(data):
    """Read only the identity and lineage sheets of the digest-checked supplement."""
    with ZipFile(io.BytesIO(data)) as archive:
        book, = [f for f in archive.namelist() if f.endswith("TablesS1-S15.xlsx")]
        raw = archive.read(book)
    result = {}
    with ZipFile(io.BytesIO(raw)) as x:
        def xml(name):
            return ET.fromstring(x.read("xl/" + name))
        strings = ["".join(n.itertext()) for n in xml("sharedStrings.xml")]
        targets = {r.get("Id"): r.get("Target") for r in xml("_rels/workbook.xml.rels")}
        for sheet in xml("workbook.xml").findall(".//{*}sheet"):
            title = sheet.get("name").split(" - ")[0]
            if title not in ("Table S1", "Table S6", "Table S10"):
                continue
            rel = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            rows = []
            for row in xml(targets[rel]).findall(".//{*}sheetData/{*}row"):
                fields = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v")
                    if v:
                        key = cell.get("r").rstrip("0123456789")
                        fields[key] = (strings[int(v)] if cell.get("t") == "s" else v).strip()
                who = fields.get("A", "").replace(" ", "")
                if who in TARREGA:
                    rows.append(dict(fields, person=who))
            result[title] = keyed(rows, "person")
    return result


def extract(annotation, supplement):
    people = keyed(read(FAMILY / "people.tsv"), "id")
    selected = []
    raw = checked(annotation, AADR)
    for row in csv.reader(io.StringIO(raw.decode(), newline=""), delimiter="\t", strict=True):
        if not row or row[0].strip() not in people:
            continue
        r = {k: row[i].strip() for k, i in COLUMNS.items()}
        p = people[r["genetic_id"]]
        require(all(row[i].strip() == p[k] for k, i in dict(skeletal_code=3, date=12, site=15,
                damage=40, mt=39, x=42, hapcon=43).items()) and
                1950 - float(row[10]) == float(p["mean_ce"]), p["id"] + " date or quality")
        selected.append(dict(r, input_id=AADR, mt_quality="NA", y_quality="NA"))
    archive = keyed(selected, "genetic_id")
    require(archive.keys() == people.keys() - TARREGA, "Review nonarchive profiles")
    sheets = tables(checked(supplement, SUPP))
    samples, mt, y = (sheets[f"Table S{i}"] for i in (1, 6, 10))
    require(samples.keys() == mt.keys() == TARREGA and
            y.keys() == {w for w in TARREGA if people[w]["sex"] == "M"}, "Tàrrega membership")
    for w in TARREGA:
        s, p = samples[w], people[w]
        require(s["Q"] == "YES" and s["B"] == p["skeletal_code"] and
                s["R"] == {"M":"Male", "F":"Female"}[p["sex"]] and mt[w]["E"] == s["S"],
                "Tàrrega specimen " + w)
        archive[w] = dict(genetic_id=w, master_id=w, assay=p["assay"], sex=p["sex"],
                          y=y[w]["B"] if w in y else "n/a (female)", y_isogg=s["T"], y_manual="..",
                          mt=mt[w]["E"], assessment="PASS", warnings="NA", input_id=SUPP,
                          mt_quality=mt[w]["F"], y_quality=y[w]["F"] if w in y else "NA")
    return tsv([archive[w] for w in sorted(archive)])
