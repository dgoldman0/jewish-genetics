"""Audit the public register, burial dates and library identifiers."""
import argparse
import csv
import hashlib
import re
from io import BytesIO, TextIOWrapper
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from prepare import HISTORY, PREVIOUS, OUT, WORK, check, rows, save, sha
from cohort import western


def sheet(data, page=1):
    with ZipFile(BytesIO(data)) as book:
        strings = ["".join(v.text or "" for v in t.findall(".//{*}t"))
                   for t in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        tab = ElementTree.fromstring(book.read(f"xl/worksheets/sheet{page}.xml"))
    for row in tab.findall(".//{*}row"):
        cells = {}
        for cell in row.findall("{*}c"):
            val = cell.findtext("{*}v", "")
            cells[re.sub("[0-9]", "", cell.get("r"))] = strings[int(val)] if val and cell.get("t") == "s" else val
        yield row.get("r"), cells


def documents(anno, arc, balkans, extra):
    pins = {r["file"]:r["sha256"] for r in rows(OUT/"inputs.tsv")}
    xml = extra/"PMC11600397.1.xml"
    hvar = extra/"NIHMS2034174-supplement-Supplementary_Tables.xlsx"
    antonio = extra/"elife-79714-supp2.zip"
    for f, name in ((anno, "v66.p1_1240K.aadr.PUB.anno"), (arc, "ChalcolithicBronzeAge_Supplement%20.zip"),
                    (balkans, balkans.name), (hvar, hvar.name), (xml, xml.name), (antonio, antonio.name)):
        check(sha(f) == pins[name], name)
    people = set(western(PREVIOUS)) | {"I4529.AG"}
    meta = {r["id"]:r for r in rows(HISTORY/"people.tsv") if r["id"] in people}
    with anno.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        release = {r[0]:r for r in csv.reader(f, delimiter="\t") if r[0] in people}
    check(len(meta) == len(release) == 50, "Sample register")
    check(release["I4529.SG"][45] == release["I4529.AG"][45] == "S4529.E1.L1", "Cedit library")
    arc1, arc3 = {}, {}
    with ZipFile(arc) as outer, ZipFile(BytesIO(outer.read("ChalcolithicBronzeAge_SupplementaryDataTables.zip"))) as z:
        for n, col, table in ((1, "A", arc1), (3, "C", arc3)):
            name, = [x for x in z.namelist() if x.startswith(f"DataS{n}(")]
            data = z.read(name)
            check(hashlib.sha256(data).hexdigest() == pins[name], name)
            table.update({r[col]:(i,r) for i,r in sheet(data) if col in r})
    for k in ("I10495", "I20571", "I2525", "I4529", "I14839"):
        _, r = arc3[k]
        date = r["T"]+"-"+r["U"]+" calCE ("+r["M"]+"±"+r["N"]+" BP, "+r["A"]+")"
        check(date == arc1[k][1]["K"] == meta[k+(".SG" if k == "I4529" else ".AG")]["full_date"], k)
    olalde = {r["A"]:(i,r) for i,r in sheet(balkans.read_bytes()) if "A" in r}
    with ZipFile(antonio) as z, z.open("supp_file_2_sample_metadata.tsv") as f:
        data = csv.DictReader(TextIOWrapper(f, encoding="utf8"), delimiter="\t")
        rome = {r["sample_id"]:(i, r) for i,r in enumerate(data, 2)}
    article = [["".join(c.itertext()) for c in row] for row in ElementTree.parse(xml).findall(".//tr")]
    check(any(r[:2] == ["I34981", "G19"] and "2nd with I33886" in r[4] for r in article), "Hvar G19")
    lib = {r["A"]:(i,r) for i,r in sheet(hvar.read_bytes(), 2) if "A" in r}
    i, r = lib["S34981.Y1.E1.L1"]
    check(i == "47" and r["B"].startswith("I34981=I33810") and "S34981.Y1.E1.L1" in release["I33810.TW"][45],
          "Hvar duplicate")
    for name in sorted(people):
        a, item = release[name], meta[name]
        for k,j in dict(master_id=2, full_date=12, assay=21, snps1240k=26, sex=30, family=31, mt=39, damage=40,
                        x=42, hapcon=43, library=44, release=47, warning=48).items():
            check(item[k] == a[j], (name, k))
        k = a[2]
        note = "none"
        if k == "I19561":
            note = "Klakar date conflict"
        if k == "I4529":
            note = "same library in capture and shotgun"
        if k in arc1:
            row, s = arc1[k]
            label, date = "Lazaridis S1", s["K"].strip()
        elif k in olalde:
            row, s = olalde[k]
            label, date = "Olalde S2 T1", s["E"].strip()
        elif k in rome:
            row, s = rome[k]
            label = "Antonio supplement 2"
            date = s["date lower (95% CI)"]+" to "+s["date upper (95% CI)"]
        else:
            entries = [lib[v] for v in a[45].split(",")]
            other = [(i,s["B"]) for i,s in entries if s["B"] != k and "="+k not in s["B"]]
            check(other == ([("31","I34298")] if k == "I34299" else []), name)
            if other:
                note = "S35092.Y1.E1.L1 assigned to I34298 in Zagorc S2"
            if k == "I33810":
                note = "G19 duplicate I34981 in Zagorc S2 row 47"
            label, row = "Zagorc S2", ",".join(i for i,_ in entries)
            date, = {s["I"] for _,s in entries if s.get("I")}
        yield dict(id=name, region=item["region"], site=item["site"], archive_date=a[12], date_basis=a[9],
                   source=label, row=row, publication_date_range=date, libraries=a[45], note=note,
                   **{k:item[k] for k in ("build","assay","snps1240k","release","mt","x","hapcon",
                                           "damage","review","warning")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("anno", type=Path)
    ap.add_argument("arc", type=Path)
    ap.add_argument("balkans", type=Path)
    ap.add_argument("extra", type=Path, nargs="?", default=WORK)
    args = ap.parse_args()
    save(OUT/"people.tsv", documents(args.anno, args.arc, args.balkans, args.extra))
