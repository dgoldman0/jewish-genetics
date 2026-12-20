"""Check the Roman-period sample rows and transcribe the published quality fields."""
import re
from zipfile import ZipFile
from subprocess import check_output
from xml.etree import ElementTree
from cohort import HERE, OUT, require, saved, digest, save, registry
from affinity import FAMILY

FILES = {"PMC6506814.1.xml":"article.xml","mmc1.pdf":"supplement.pdf","balkans.xlsx":"balkans.xlsx"}


def check_publication(work,dest):
    for r in saved("inputs"):
        if r["location"]=="publication":
            require(digest(work/FILES[r["key"]])==r["sha256"],r["key"])
    article = ElementTree.parse(work/"article.xml")
    source = {x[1]:x for tr in article.iter("tr")
              if len(x:=["".join(td.itertext()) for td in tr])==12 and x[1].startswith("QED-")}
    text = check_output(["pdftotext","-layout",str(work/"supplement.pdf"),"-"]).decode()
    data = []
    r = registry()
    for a in FAMILY:
        name = a.split(".")[0]
        cells = source[name]
        date = cells[4].replace("–","-")
        lo,hi = date.split("-")
        require(re.search(name+r"\s+\d+\s+\+/-[^\f]+?95\.4 \(2 sigma\)\s+cal AD\s+"+
                          lo+r"-\s*"+hi,text),name)
        match = re.search(name+r"\s+(0-2)\s+(0\.2-0\.4|-)\s",text)
        require(match is not None,"contamination table")
        data.append(dict(id=a,sample=cells[0],site=cells[2],sex=cells[9],
                         paper_cal_ce=date,archive_cal_ce=r.people[a]["full_date"],
                         nuclear_depth=cells[7],mt_depth=cells[8],mt_contamination_pct=match[1],
                         x_contamination_pct=match[2],source="10.1016/j.ajhg.2019.03.015 Tables 1, S1, S2"))
    save(dest,"lebanon",data)
    with ZipFile(work/"balkans.xlsx") as z:
        text = ["".join(e.itertext()) for e in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(z.read("xl/worksheets/sheet1.xml"))
        cells = {x.get("r"):text[int(v)] if x.get("t")=="s" else v for x in sheet.findall(".//{*}c")
                 if (v:=x.findtext("{*}v"))}
        require([cells[k+"97"] for k in "ABEHJQ"]==["I26753","G 15","200-300 CE","Adult",
                 "Ban Jelačić Square, Osijek","M"], "Osijek Table 1, row 97")
        require(cells["E97"]==r.people["I26753.AG"]["full_date"],"Osijek date")


if __name__=="__main__":
    check_publication(HERE/"work",OUT)
