"""Read the specific sample and layer date in Posth et al., Table S1A."""
from io import BytesIO
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from register import check, rows, save


def table(path):
    with ZipFile(path) as outer, ZipFile(BytesIO(outer.read("sciadv.abi7673_Table_S1.xlsx"))) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            data = {}
            for c in row.findall("{*}c"):
                v = c.find("{*}v")
                if v is not None:
                    data[c.get("r").rstrip("0123456789")] = strings[int(v.text)] if c.get("t")=="s" else v.text
            if data.get("A","").startswith("VEN"):
                yield row.get("r"),data


def context(src,root,dest):
    v, = [r for r in rows(src/"eleven/work/source/survey.tsv") if r["master_id"]=="VEN015"]
    qc, = [r for r in rows(src/"venosa_qc.tsv") if r["genetic_id"]=="VEN015.AG"]
    num,row = next(x for x in table(root/"work/venosa.zip") if x[1]["A"]=="VEN015")
    check(num=="71" and [row[k] for k in "ABCFGINORT"]==["VEN015","JK785","3.8","Tooth","Indirect-layer",
          "670-775 CE","UDG-half/1240K","female","0.01 (0-0.02)","H1"],"Table S1A")
    check(v["sex"]=="F" and v["skeletal_code"]==row["C"] and v["build"]=="GRCh37" and v["assay"]=="1240k"
          and v["full_date"]=="600-800 CE" and "MAMS-28366" in v["method"] and "MAMS-28368" in row["H"],
          "Layer date records")
    save(dest/"context.tsv",[dict(person=row["A"],library=row["B"],burial=row["C"],site=row["D"],
        sample=row["F"],sex=row["O"],table_row=num,method=row["G"],radiocarbon=row["H"],calibrated=row["I"],
        archive_date=v["full_date"],archive_basis=v["method"],build=v["build"],assay=row["N"],
        mt_contamination=row["R"],mt_coverage=round(float(row["S"]),1),measured_ct_pct=qc["ct_5p_pos1_pct"],
        measured_ga_pct=qc["ga_3p_pos1_pct"],original_review=v["review"])])


if __name__=="__main__":
    from register import ROOT, SRC, OUT
    for i,r in table(ROOT/"work/venosa.zip"):
        print(i,*(r[k] for k in "ACGHI"))
