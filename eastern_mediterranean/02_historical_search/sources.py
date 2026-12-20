"""Check the prior published tests for the two unannotated local pairs."""
import argparse
import re
import urllib.request
from xml.etree import ElementTree
from zipfile import ZipFile

from collect import HERE, check, read, save, sha
from tabulate import by_pair

OUT = HERE/"outputs"
FOLDER = HERE/"work/sources"
FILES = [
    ("PMC10752003.1", "NIHMS1944038-supplement-Data_S1.docx", "10.1016/j.cell.2023.10.018",
     "5d4fb443837b5933915e97af0505399c1d9900c4c5120fe48adfca865d38d959"),
    ("PMC10752003.1", "NIHMS1944038-supplement-Data_S2.xlsx", "10.1016/j.cell.2023.10.018",
     "0e9b6176057a4dfdb9f86282a9b82fed0bb57fdabb2425d1c1eb486d6fbd432c"),
    ("PMC9174286.1", "PMC9174286.1.txt", "10.1038/s42003-022-03508-4",
     "5ba77169d322f12ff7b1b8535be87c3102dec5a7d0eaa6c6c2fc6018ae16fbc0")
]


def sheet(book, number):
    strings = ["".join(t.text or "" for t in x.findall(".//{*}t"))
               for x in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
    doc = ElementTree.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    for row in doc.findall(".//{*}row"):
        cells = {}
        for c in row.findall("{*}c"):
            v = c.findtext("{*}v", "")
            cells[re.sub("[0-9]", "", c.get("r"))] = strings[int(v)] if v and c.get("t") == "s" else v
        yield row.get("r"), cells


def review(fetch=False):
    manifest = []
    for rev, name, doi, digest in FILES:
        path = FOLDER/name
        if fetch and not path.exists():
            FOLDER.mkdir(exist_ok=True, parents=True)
            url = "https://pmc-oa-opendata.s3.amazonaws.com/"+rev+"/"+name
            with urllib.request.urlopen(url, timeout=45) as response:
                data = response.read()
            path.write_bytes(data)
        check(sha(path) == digest, name)
        manifest.append(dict(repository="PubMed Central", revision=rev, file=name,
                             accession="doi:"+doi, size_bytes=path.stat().st_size, sha256=digest))
    with ZipFile(FOLDER/FILES[0][1]) as doc:
        paragraphs = ElementTree.fromstring(doc.read("word/document.xml")).findall(".//{*}p")
        text = ["".join(t.text or "" for t in p.findall(".//{*}t")) for p in paragraphs]
        check(any("I35012" in s and "I34980" in s and "Saint Ana" in s for s in text),
              "Gornji Kosinj comparison")
    syria = (FOLDER/FILES[2][1]).read_text()
    check(all(s in syria for s in ("syr005", "syr013", "pseudo-twins", "close relatives",
                                   "Analysis of genetic kinship", "runs of homozygosity",
                                   "Tell Qarassa in South Syria")), "Syrian report")
    ids = {r["master_id"]: r["id"] for r in read(OUT/"people.tsv")
           if r["site"].startswith("Sveta-Ana") and r["exclude"] == "none"}
    results = by_pair(read(OUT/"late/pairs.tsv")+read(OUT/"late/nested/extra/pairs.tsv")+
                      read(OUT/"late/direct/pairs.tsv"))
    rows = []
    with ZipFile(FOLDER/FILES[1][1]) as book:
        people = {r["A"]: r for _, r in sheet(book, 1) if r.get("A") in ids}
        check(len(people) == len(ids) == 6, "Croatian roster")
        for i, r in sheet(book, 4):
            if r.get("A") not in ids or r.get("B") not in ids:
                continue
            a, b = r["A"], r["B"]
            test = results[frozenset((ids[a], ids[b]))]
            rows.append(dict(table4_row=i, a=ids[a], b=ids[b], grave_a=people[a]["B"], grave_b=people[b]["B"],
                             table1_date_a=people[a]["E"], table1_date_b=people[b]["E"],
                             read_difference=r["C"], standard_error=r["D"], read_class=r["G"],
                             regional_selected=test["trigger"], late_interval=test["evidence"]))
    check(len(rows) == 15, "Sveta Ana census")
    return manifest, sorted(rows, key=lambda r: float(r["read_difference"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    manifest, rows = review(parser.parse_args().fetch)
    original = [r for r in read(OUT/"inputs.tsv") if r["repository"] != "PubMed Central"]
    save(OUT/"inputs.tsv", original+manifest)
    save(OUT/"sveta_ana.tsv", rows)
