"""Cross-check all three burials in the published workbooks and two public surveys."""
import argparse
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from prepare import CODES, PAIR, IDS, OUT, PRIOR, check, rows, save, sha, setup


def sheet(path, name):
    file, = [v for v in rows(OUT/"inputs.tsv") if v["file"].startswith(name)]
    check(sha(path)==file["sha256"] and path.stat().st_size==int(file["size_bytes"]),name)
    with ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        data = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in data.findall(".//{*}row"):
            values = {}
            for c in row.findall("{*}c"):
                val = c.findtext("{*}v","")
                col = c.get("r").rstrip("0123456789")
                values[col] = (strings[int(val)] if val and c.get("t")=="s" else val).strip()
            yield int(row.get("r")), values


def burials(waldman,arc):
    setup()
    er = dict(sheet(waldman,"waldman2022_mmc2.xlsx"))
    ze = dict(sheet(arc,"DataS1("))
    hist = {r["id"]:r for r in rows(PRIOR/"history.tsv")}
    survey = {r["genetic_id"]:r for r in rows(PRIOR/"survey_people.tsv")}
    gp = {r["sample_id"]:r for r in rows(PRIOR/"erfurt_imputation_qc.tsv")}
    quality = {r["person"]:r for r in rows(PRIOR/"quality.tsv")}
    for code,n in zip(CODES,(13,776,19),strict=True):
        a,b = hist[code],survey[code]
        fields = "master_id full_date assay snps1240k build release mt x hapcon review sex".split()
        check(all(a[k]==b[k] for k in fields) and a["damage"]==b["damage_estimate"],code)
        result = dict(id=code,site=a["site"],**{k:a[k] for k in fields},damage=a["damage"],
                      library=a["library"],basis=b["basis"],skeletal_code=b["skeletal_code"],row=n)
        if code==PAIR[1]:
            r = ze[n]
            check(r["A"]==a["master_id"] and r["C"]==b["skeletal_code"] and r["K"]==a["full_date"]
                  and r["U"]==a["sex"] and r["H"]==b["method"] and r["Q"].lower()==a["assay"],code)
            result.update(table="Lazaridis S1",age=r["D"].split(";")[-1].strip(),context=r["L"],
                          radiocarbon=r["K"],gp99="NA",network_gp_pass="NA")
        else:
            r = er[n]
            check(r["A"]==a["master_id"] and r["E"]==a["sex"] and
                  b["skeletal_code"]=="grave "+r["B"].split()[0]+"; tooth "+r["C"],code)
            check((r["P"]=="-" and b["basis"]=="context") or
                  (b["basis"]=="direct" and a["full_date"].startswith(r["P"])),code)
            pct = float(gp[code]["frac_gp99"])
            check(float(quality[code]["gp99"])==pct and int(pct>=.65)==int(quality[code]["eligible"]),code)
            result.update(table="Waldman Data S2",age=r["F"],context=" ".join(r["B"].split()),
                          radiocarbon=r["P"],gp99=pct,network_gp_pass=int(pct>=.65))
        yield result


def earlier():
    hit, = [r for r in rows(PRIOR/"east_intervals.tsv") if (r["west"],r["east"])==PAIR]
    survey, = [r for r in rows(PRIOR/"survey_evidence.tsv") if (r["a"],r["b"])==IDS and r["panel"]=="all"]
    check(survey["reason"]=="scored" and survey["joint"]=="0" and hit["cm"]=="30.0","Prior surveys")
    return [{**hit, **{"survey_"+k:survey[k] for k in
                      ("km","gap_years","central_gap","overlap","tv","original","joint","intervals")}}]


def libraries(path):
    pin, = [r for r in rows(OUT/"inputs.tsv") if r["file"].endswith(".anno")]
    check(sha(path)==pin["sha256"],"AADR v66.p1 annotation")
    with path.open(encoding="latin1") as stream:
        cols = next(stream).split("\t")
        check(cols[45]=="Libraries" and cols[22]=="No. Libraries","AADR columns")
        records = {v[0]:v for line in stream if (v:=line.split("\t"))[0] in CODES}
    for code in CODES:
        r = records[code]
        libs = r[45].strip('"').split(",")
        check(len(set(libs))==int(r[22]) and r[2]==code.split(".")[0],code)
        for lib,kind in zip(libs,r[44].strip('"').split(","),strict=True):
            yield dict(id=code,library=lib,treatment=kind)


def first_peer(arc):
    """Identify the leading regional comparison in the completed ranking."""
    data = [r for r in rows(OUT/"copy_scores.tsv") if r["template"]=="joint" and
            r["source"]=="archive" and r["covered"]=="1" and r["id"] not in CODES]
    best = max(data,key=lambda r:float(r["all_scaled"]))
    meta, = [r for r in rows(PRIOR/"survey_people.tsv") if r["genetic_id"]==best["id"]]
    n,r = next((n,r) for n,r in sheet(arc,"DataS1(") if r.get("A")==meta["master_id"])
    check(meta["full_date"]==r["K"] and meta["skeletal_code"]==r["C"] and meta["sex"]==r["U"],meta)
    return [dict(id=best["id"],site=r["M"],row=n,burial=r["C"],age=r["D"],date=r["K"],
                 **{k:meta[k] for k in ("sex","assay","release","review","mt","x","hapcon","damage_estimate","build")},
                 **{k:best[k] for k in ("all_sites","all_scaled","all_ll","all_tv_ll","left_ll","right_ll")})]


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("waldman",type=Path)
    ap.add_argument("arc",type=Path)
    ap.add_argument("annotation",type=Path)
    ap.add_argument("--out",type=Path,default=OUT)
    ap.add_argument("--identify-peer",action="store_true")
    args = ap.parse_args()
    save(args.out/"burials.tsv",burials(args.waldman,args.arc))
    save(args.out/"prior.tsv",earlier())
    save(args.out/"libraries.tsv",libraries(args.annotation))
    if args.identify_peer:
        save(args.out/"first_peer.tsv",first_peer(args.arc))
