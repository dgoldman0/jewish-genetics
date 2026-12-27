"""Join the compact results to the published AADR annotation and prior sample reviews."""
import csv
import hashlib
import sys
from pathlib import Path
from inventory import HERE, OUT, save


def table(key, folder=OUT):
    with (folder/(key+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def finish(path):
    parent = HERE.parent/"outputs"
    record, = [r for r in table("inputs",parent) if r["input"]==path.name]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==record["sha256"]
    with path.open(encoding="utf-8-sig",errors="replace") as f:
        records = {r[0]:r for r in csv.reader(f,delimiter="\t") if len(r)>=49}
    cohort = {r["genetic_id"]:r for r in table("people")}
    samples = {r["sample"]:r for r in table("samples",parent)}
    people = {r[k] for k in ("first","second") for r in table("spans") if not r[k].startswith("B")}
    people.update(["SB676.SG","ROQ2","I14741.AG.TW","SI-45.SG"])
    assert all(samples[k]["build"]=="GRCh37" for k in people)
    save("anchors",[samples[k] for k in sorted(people)])
    reviews = []
    for name,r in sorted(cohort.items()):
        x = records.get(name)
        if x:
            assert r["master_id"]==x[2] and r["reported"].split()[0]==x[12].split()[0],name
        result = dict(sample=name,source="AADR" if x else "collection_only",date=r["reported"],
                      assay=r["assay"],review=r["review"],tv_only=r["tv_only_guard"],role=r["cohort_role"])
        for field,i in [("published_date",12),("method",9),("published_assay",21),("family",31),
                        ("mt_match",39),("damage",40),("x_contamination",42),("hapcon",43),
                        ("archive",47),("warnings",48),("publication",6),("doi",7)]:
            result[field] = (x[i].strip() or ".") if x else "."
        reviews.append(result)
    save("quality",reviews)
    inputs = [r for r in table("inputs") if r["input"]!=path.name]+[record]
    assert len(inputs)==len({r["input"] for r in inputs})
    save("inputs",inputs)
    paired = {}
    for r in table("comparison"):
        paired.setdefault(r["sample"],[]).append(r)
    earlier = []
    for name,rows in sorted(paired.items()):
        assert {r["reference"] for r in rows}=={"east","west"}
        if rows[0]["role"]=="control":
            continue
        m = cohort[name]
        def both(key):
            return int(all(r[key]=="1" for r in rows))
        core = both("primary")
        trimmed = core and both("trim250")
        rank = int(all(r["rank"]!="." and int(r["rank"])<=3 for r in rows))
        continuity = both("continuous")
        assert not continuity
        earlier.append(dict(sample=name,country=m["country"],site=m["site"],date=m["reported"],
                  earlier_mean=int(float(m["mean_ce"])<741),both_references=core,
                  also_trimmed=trimmed,also_full=trimmed and both("full"),top_three=rank,
                  both_continuous=continuity,decision="no_continuity" if core else "reference_sensitive"))
    save("candidates",earlier)


if __name__=="__main__":
    finish(Path(sys.argv[1]))
