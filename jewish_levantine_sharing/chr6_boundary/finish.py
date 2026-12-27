"""Add published metadata and bind all compact tables. Run on the local checkout."""
from collections import Counter
import csv
import hashlib
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
OUT=HERE/"outputs"
PARENT=HERE.parent


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def get(k):
    return read(OUT/(k+".tsv"))


def save(name,rows):
    with (OUT/(name+".tsv")).open("w") as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def metadata(path):
    source, = [r for r in read(PARENT/"outputs/inputs.tsv") if r["input"]==path.name]
    assert sha(path)==source["sha256"]
    people = {r["sample"]:r for r in get("historical_review")}
    available = {}
    with path.open(encoding="utf-8-sig",errors="replace") as f:
        for r in csv.reader(f,delimiter="\t"):
            if len(r)>=49 and r[0] in people:
                assert r[0] not in available
                available[r[0]]=r
    rows=[]
    for sample,r in people.items():
        x=available.get(sample)
        if x:
            assert r["date"].split()[0]==x[12].split()[0],sample
        row=dict(sample=sample,source="AADR" if x else "collection",date=r["date"],
                 assay=r["assay"],review=r["review"],tv_only=r["tv_guard"],cohort=r["group"])
        for key,i in (("published_date",12),("dating",9),("published_assay",21),("family",31),
                      ("mt_match",39),("damage",40),("x_contamination",42),("hapcon",43),
                      ("archive",47),("warnings",48),("publication",6),("doi",7)):
            row[key]=(x[i].strip() or ".") if x else "."
        rows.append(row)
    save("quality",rows)
    return source


def brackets():
    summary=[]
    for p in ("Bray","1000G","HGDP"):
        for unit in ("person","copy"):
            if p=="Bray" and unit=="copy":
                continue
            rows=[r for r in get("brackets") if r["panel"]==p and r["unit"]==unit]
            bounds=[r for r in rows if r["last_left_opposition"]=="100403514" and
                    r["first_compatible"]=="100427881"]
            c=Counter()
            for r in bounds:
                c[r["first_right_opposition"]]+=int(r["observations"])
            summary.append(dict(panel=p,unit=unit,short_fits=sum(int(r["observations"]) for r in rows),
                                same_bracket=sum(c.values()),
                                H=sum(int(r["observations"]) for r in bounds if r["version"]=="H"),
                                still_half_mb=sum(n for k,n in c.items() if k=="." or int(k)>100903514),
                                first_right=min(map(int,c)) if c and "." not in c else ".",
                                last_right=max(map(int,c)) if c and "." not in c else "."))
    save("repeated",summary)


def finish(anno):
    source=metadata(anno)
    brackets()
    rows=get("base_inputs")+get("phase_sources")+get("read_inputs")+[source]
    rows.extend({k:r[k] for k in ("input","source","bytes","sha256")} for r in get("runs"))
    map_hash, = {r["map_sha256"] for r in get("refit_runs")}
    earlier = read(PARENT/"chr6_reconstruction/outputs/phasing.tsv")
    assert {map_hash} == {r["map_sha256"] for r in earlier if r["chrom"]=="6"}
    rows.append(dict(input="chr6.map",source="Original Beagle map over 1,565 GRCh37 markers",
                     bytes=56000,sha256=map_hash))
    for name in ("PHASE_CHECK.md","LIBRARY_CHECK.md","observed.py","region.py","contrasts.py","refit.py","modern.py",
                 "historical.py","finish.py"):
        p=HERE/name
        rows.append(dict(input=name,source="Chromosome 6 boundary comparison",
                         bytes=p.stat().st_size,sha256=sha(p)))
    assert len({r["input"] for r in rows})==len(rows)
    save("inputs",rows)
    save("../checksums",[dict(file=p.name,sha256=sha(p)) for p in sorted(OUT.glob("*.tsv"))])


if __name__=="__main__":
    finish(Path(sys.argv[1]))
