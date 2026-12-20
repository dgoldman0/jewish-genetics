"""Cross-reference both Sint-Truiden studies. These labels enter only after the genotype fit."""
import re
from subprocess import check_output
from xml.etree import ElementTree
from zipfile import ZipFile

from survey import WORK, OUT, check, sha, table, write

PUBLICATIONS = [
    ("olv.pdf", "10.1073/pnas.2406734121", "PRJEB70768",
     "https://pmc-oa-opendata.s3.amazonaws.com/PMC11228521.1/pnas.2406734121.sapp.pdf",
     1683186, "752e759b914a8ac328765e5cd78ec4dac31cbfab1a6979b9da1b74529f2e343d"),
    ("sint.xlsx", "10.1186/s13059-025-03580-z", "PRJEB79468",
     "https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-025-03580-z/"
     "MediaObjects/13059_2025_3580_MOESM1_ESM.xlsx",
     621034, "5667526c1dcb2f6949c5c41ef91879a4033767747a2d35bc9c96c40ffaded343"),
]


def inputs():
    for name, doi, project, link, size, digest in PUBLICATIONS:
        yield dict(repository="public", revision=doi, file=name, accession=project+" "+link,
                   size_bytes=size, sha256=digest)


def sheet(n, path=WORK/"sint.xlsx"):
    with ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        data = ElementTree.fromstring(z.read(f"xl/worksheets/sheet{n}.xml"))
        for row in data.findall(".//{*}row"):
            values = {}
            for cell in row.findall("{*}c"):
                item = cell.find("{*}v")
                if item is not None:
                    key = cell.get("r").rstrip("0123456789")
                    values[key] = strings[int(item.text)] if cell.get("t") == "s" else item.text
            yield row.get("r"), values


def audit(out=OUT):
    for pin in inputs():
        path = WORK/pin["file"]
        check(sha(path) == pin["sha256"] and path.stat().st_size == pin["size_bytes"], pin["file"])
    p = {r["master_id"]: r for r in table("people", out)}
    text = check_output(["pdftotext", "-f", "17", "-l", "17", "-layout", WORK/"olv.pdf", "-"],
                        encoding="utf8")
    burial = re.findall(r"^(OLV\d+)\s+Sint-Truiden\s+(\d+)\s+Tooth root\s+(X[XY])\*?\s+([\d.]+)",
                        text, flags=re.M)
    st = {r["D"]: (i, r) for i, r in sheet(1) if r.get("A") == "Sint-Truiden"}
    check(len(burial) == 12, "PNAS Table S1")
    aliases, rows = {}, []
    for a, num, sex, coverage in burial:
        if a not in p:
            continue
        key = "SK"+num.zfill(4)
        i, r = st[key]
        b = r["B"]
        check(sex == r["F"] and p[a]["skeletal_code"] == num and
              p[a]["source"].endswith(PUBLICATIONS[0][1]), a)
        if b in p:
            check(p[b]["skeletal_code"] == key and p[b]["source"].endswith(PUBLICATIONS[1][1]), b)
        aliases[b] = b if b in p else a
        rows.append(dict(olv=a, burial=num, st=b, arch=key, district=r["G"], st_row=i, sex=sex,
                         olv_depth=coverage, st_depth=r["R"], both=int(b in p),
                         representative=aliases[b]))
    check(len(rows) == 11 and sum(x["both"] for x in rows) == 7, "Sint-Truiden overlaps")
    write(out/"burials.tsv", rows)
    comparisons = []
    for n, right in ((8, "E"), (9, "H")):
        for i, r in sheet(n):
            if not r.get("A", "").startswith("ST"):
                continue
            x, y = r["A"], r[right]
            a, b = sorted(aliases.get(m, m) for m in (x,y))
            comparisons.append(dict(sheet=n, row=i, first=x, second=y, a=a, b=b,
                                    included=int(a in p and b in p),
                                    kin=r["I"] if n == 8 else "NA", read2=r["K"] if n == 8 else "NA",
                                    ibis=int(float(r["R"])) if n == 9 else "NA"))
    check(sum(r["sheet"] == 8 for r in comparisons) == 17 and len(comparisons) == 90, "S8 and S9")
    write(out/"sint.tsv", comparisons)


if __name__ == "__main__":
    audit()
