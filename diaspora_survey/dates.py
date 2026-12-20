"""Audit discrepancies against source tables, without changing membership or dating rules."""
from collections import defaultdict
from io import BytesIO
from zipfile import ZipFile

from survey import OUT, WORK, check, sha, table, write
from sint import sheet

SOURCES = {
    "arc.xlsx": ("10.1126/science.abm4247", "Southern Arc DataS1",
                 208839, "74e59fd0ae3290d480d19c67f53476f470de1e71a136d89c75f99aff8e5ef58d"),
    "balkans.xlsx": ("10.1016/j.cell.2023.10.018", "PMC10752003.1 NIHMS1944038-supplement-Data_S2.xlsx",
                     343436, "0e9b6176057a4dfdb9f86282a9b82fed0bb57fdabb2425d1c1eb486d6fbd432c"),
    "poland.xlsx": ("10.1186/s13059-023-03013-9", "13059_2023_3013_MOESM2_ESM.xlsx",
                    630556, "f281d680c8ac54afe7cacaba3a1969150e474ba226b65a129949ce2d41a11e9d"),
    "viking.xlsx": ("10.1038/s41586-020-2688-8", "41586_2020_2688_MOESM3_ESM.xlsx",
                    4551945, "d9357f0ca611e1ce7efd0e16a48f1d9ce34eb2e3a5cdae13b9e74ff250045df3"),
    "gobas.zip": ("10.1126/sciadv.adp8625", "PMC11352919.1 sciadv.adp8625_tables_s1_to_s12.zip",
                  247847, "1e078358f557c81dab0ea7f2ff18dcfe13370e426841962cc96b7116ac76a0a4"),
    "hungary.zip": ("10.1126/sciadv.adq5864", "PMC11654671.1 sciadv.adq5864_tables_s1_to_s10.zip",
                    462876, "5b626fa2a8b619830f0b631f84ab173114d3e48bac91a24e2d791e5592b6a879"),
}


def inputs():
    for name, (doi, ref, size, digest) in SOURCES.items():
        yield dict(repository="public", revision=doi, file=name, accession=ref,
                   size_bytes=size, sha256=digest)


def audit(out=OUT):
    people = {r["master_id"]:r for r in table("people",out)}
    review = {k:v for k,v in people.items() if v["date_check"] != "ok"}
    files = []
    for name, (_, _, size, digest) in SOURCES.items():
        f = WORK/name
        check(f.stat().st_size == size and sha(f) == digest, name)
        files.append(f)
    arc, balkans, poland, viking, gobas, hungary = files
    with ZipFile(gobas) as z:
        book = z.read("sciadv.adp8625_tables_s1_to_s12.xlsx")
    results, relatives = [], defaultdict(list)

    def add(m, path, row, cols, value, kind):
        p = review[m]
        check(p["source"].endswith(SOURCES[path.name][0]), m)
        results.append(dict(master_id=m, archive_year=p["year"], archive_date=p["full_date"],
                            file=path.name, sheet=1, row=row, columns=cols,
                            source_date=value, basis=kind, timing="unresolved"))

    for i,r in sheet(1, arc):
        if r.get("B") in review:
            add(r["B"], arc, i, "K", r["K"], "context")
    for i,r in sheet(1, balkans):
        if r.get("A") in review:
            add(r["A"], balkans, i, "E", r["E"], "one of two assays")
    for i,r in sheet(1, viking):
        if r.get("B") in review:
            add(r["B"], viking, i, "L", r["L"], "one sigma")
    for i,r in sheet(1, poland):
        a, _, b = r.get("A","").partition("_relative_of_")
        if a in review:
            add(a, poland, i, "N,O", r["N"]+" / "+r["O"], "archaeology and radiocarbon")
        if a in people and b in people:
            relatives[tuple(sorted((a,b)))].append("Poland S1 row "+i)
    for i,r in sheet(1, BytesIO(book)):
        if r.get("C") in review:
            add(r["C"], gobas, i, "L", r["L"].strip(), "two sigma")
    individuals = {r["C"]:r["E"] for i,r in sheet(2, BytesIO(book)) if r.get("E") in people}
    for i,r in sheet(2, BytesIO(book)):
        if r.get("E") in people and r.get("F","").startswith("to "):
            for number in r["F"][3:].split(","):
                if number.strip() in individuals:
                    a,b = sorted((r["E"], individuals[number.strip()]))
                    relatives[a,b].append("Las Gobas S2 row "+i)
    check(len(results) == len(review) == 11 and set(review) == {r["master_id"] for r in results},
          "source date review")
    write(out/"dates.tsv", sorted(results, key=lambda r:r["master_id"]))
    write(out/"supplement.tsv", (dict(a=a,b=b, sources="|".join(sources), included=1)
                                  for (a,b),sources in sorted(relatives.items())))
    with ZipFile(hungary) as z:
        book = z.read("adq5864_tables_s1_to_s10.xlsx")
    pairs = dict(sheet(9, BytesIO(book)))
    subjects = dict(sheet(1, BytesIO(book)))
    kin = dict(sheet(12, BytesIO(book)))
    check((subjects["21"]["A"], subjects["21"]["B"], subjects["21"]["F"]) ==
          ("KBS18","KOZ18","83_grave"), "Himód")
    check((pairs["10"]["A"], pairs["10"]["B"], pairs["10"]["L"]) ==
          ("KBS18","TCS-18","father (TCS-18) - son (KBS18)"), "Hungary Table S6")
    check(kin["21"]["A"] == "TCS-18-KBS18" and kin["21"]["B"] == "Parent-Child" and
          kin["13"]["A"] == "AHPS152-AHPS153" and kin["26"]["A"] == "AHPS152-AHPS153",
          "Hungary Table S7")
    write(out/"hungary.tsv", [dict(a="KBS18", b="TCS-18", table="S6", row=10,
                                  source_call=pairs["10"]["L"]),
                             *(dict(a="KBS18" if i == "21" else "AHPS152",
                                    b="TCS-18" if i == "21" else "AHPS153",
                                    table="S7", row=i, source_call=kin[i]["B"])
                               for i in ("13","21","26"))])


if __name__ == "__main__":
    audit()
