"""Confirm the two new alignments against original sample tables and public metadata."""
import argparse
from pathlib import Path

from prepare import NEW, OUT, PRIOR, check, rows, save, setup


def build(er,arc,annotation,dest):
    setup()
    import context
    context.CODES = tuple(k+".AG" for k in NEW)
    libs = list(context.libraries(annotation))
    check(len(libs)==2,"Expected one library per person")
    save(dest/"libraries.tsv",libs)
    hist = {r["id"]:r for r in rows(PRIOR/"history.tsv")}
    survey = {r["genetic_id"]:r for r in rows(PRIOR/"survey_people.tsv")}
    people = []
    for key,book,name,n in ((NEW[0],arc,"DataS1(",777),(NEW[1],er,"waldman2022_mmc2.xlsx",11)):
        code = key+".AG"
        a,b = hist[code],survey[code]
        r = dict(context.sheet(book,name))[n]
        fields = "master_id full_date assay snps1240k build release mt x hapcon review sex".split()
        check(all(a[k]==b[k] for k in fields) and a["damage"]==b["damage_estimate"] and r["A"]==key,code)
        check(a["review"]=="none" and a["release"]=="Pass" and a["build"]=="GRCh37" and
              a["assay"]=="1240k" and a["library"]=="ds.half",code)
        if key==NEW[0]:
            check(r["C"]==b["skeletal_code"] and r["K"]==b["full_date"] and r["U"]==b["sex"] and
                  b["basis"]=="direct" and r["H"]==b["method"],key)
            table,age,date = "Lazaridis S1", r["D"],r["K"]
        else:
            check(b["skeletal_code"]=="grave "+r["B"]+"; tooth "+r["C"] and b["sex"]==r["E"] and
                  b["basis"]=="context" and r["P"]=="-",key)
            table,age,date = "Waldman Data S2",r["F"],r["P"]
        people.append(dict(id=code,site=a["site"],table=table,row=n,code=b["skeletal_code"],age=age,
                           basis=b["basis"],radiocarbon=date,**{k:a[k] for k in fields},damage=a["damage"],
                           library=a["library"],source=a["source"]))
    save(dest/"people.tsv",people)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("er",type=Path)
    ap.add_argument("arc",type=Path)
    ap.add_argument("annotation",type=Path)
    args = ap.parse_args()
    build(args.er,args.arc,args.annotation,OUT)
