"""Check the published supplement and AADR assay records against the historical roster."""
import argparse
import csv
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile
from stage import HERE, W, text_rows


def review(path,book):
    manifest=text_rows((HERE/"outputs/inputs.tsv").read_bytes())
    for key,file in [("supplement",book),("annotation",path)]:
        r,=[r for r in manifest if r["key"]==key]
        if hashlib.sha256(file.read_bytes()).hexdigest()!=r["sha256"]:
            raise ValueError(key)
    with ZipFile(book) as z:
        strings=[''.join(e.itertext()) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        cells=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        table={}
        for row in cells.findall(".//{*}row"):
            items={}
            for entry in row.findall("{*}c"):
                s=entry.findtext("{*}v","")
                if s:
                    items[entry.get("r").rstrip("0123456789")]=strings[int(s)] if entry.get("t")=="s" else s
            if "A" in items:
                table[items["A"]]=items
    members=text_rows((W/"refs/archaeology").read_bytes())
    with path.open(encoding="utf8",errors="replace",newline="") as f:
        anno={r[0]:r for r in csv.reader(f,delimiter="\t") if r and r[0].startswith("I13863.")}
    rows=[]
    for sample in ("I13863.AG","I13863.TW","I13863.AG.TW"):
        r=anno[sample]
        if not (r[2]=="I13863" and r[3]=="grave 21; tooth 28" and r[30]=="F" and
                r[12]=="1250-1400 CE" and r[47] in ("Pass","MERGE_PASS") and
                r[20]==sample.split(".",1)[1] and r[39] and r[40] and "Native" in r[19]):
            raise ValueError(sample)
        rows.append(dict(sample=sample,master=r[2],skeletal=r[3],date=r[12],age=r[13],sex=r[30],
                         capture=r[20],assay=r[21],libraries=r[45],mt=r[39],damage=r[40],
                         x=r[42],hapcon=r[43],release=r[47],warning=r[48]))
    dates={r["master_id"]:r["date"] for r in text_rows((W/"refs/identity").read_bytes())}
    for a in members:
        r=table[a["sample_id"]]
        for k,field in (("B","grave"),("E","sex"),("F","estimated_age"),("H","subgroup"),
                        ("I","within_erfurt_family"),("P","c14_calibrated")):
            expected=a[field].strip()
            actual=r.get(k,"").strip()
            if k=="P":
                # Table 1 gives the combined date. Table 3 lists individual determinations.
                if actual not in ("-","") and a["sample_id"] in dates:
                    if not dates[a["sample_id"]].startswith(actual):
                        raise ValueError((a["sample_id"],actual,dates[a["sample_id"]]))
                continue
            if " ".join(actual.split())!=" ".join(expected.split()):
                raise ValueError((a["sample_id"],field,actual,expected))
    with (HERE/"outputs/assays.tsv").open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Checked",len(members),"published burials and",len(rows),"assay records.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("annotation",type=Path)
    p.add_argument("supplement",type=Path)
    args=p.parse_args()
    review(args.annotation,args.supplement)
