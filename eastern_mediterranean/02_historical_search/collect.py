"""Prepare the public annotation census and the pinned historical drivers."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import sys

HERE = Path(__file__).resolve().parent
BASE = "5c3dbdd03dca273c143545a55245d87edd4cd2f1"
PLAN = "973f86e6032810bf83a5a72496b8b54e68722b41"
PILOT = "eastern_mediterranean/01_ottoman_palestine/"
STUDY = "eastern_mediterranean/02_historical_search/"
sys.path.insert(0, str(HERE.parent/"01_ottoman_palestine"))
import prepare as prior
from prepare import read, save, sha, check

GROUPS = {
    "Anatolia": ["Turkey"],
    "Balkans": ["Greece", "Albania", "Bosnia-Herzegovina", "Bulgaria", "Croatia", "Kosovo",
                "Montenegro", "North Macedonia", "Romania", "Serbia", "Slovenia"],
    "Levant": ["Israel", "Palestine", "Jordan", "Lebanon", "Syria"],
    "Egypt": ["Egypt"], "Cyprus": ["Cyprus"], "Iraq": ["Iraq"], "Nubia": ["Sudan"]
}
REGION = {c: k for k, group in GROUPS.items() for c in group}
ALIASES = {"Bosnia": "Bosnia-Herzegovina", "Bosnia and Herzegovina": "Bosnia-Herzegovina",
           "Macedonia": "North Macedonia", "Türkiye": "Turkey", "West Bank": "Palestine",
           "Gaza": "Palestine", "Palestinian Territories": "Palestine"}


def census(anno, roster, quality, baseline):
    archive = {}
    with anno.open(encoding="utf-8-sig", errors="replace") as f:
        src = csv.reader(f, delimiter="\t")
        next(src)
        for line in src:
            a = [x.strip() for x in line]
            check(a[0] not in archive, a[0])
            archive[a[0]] = a
    meta = {r["genetic_id"]: r for r in roster}
    earlier = {r["id"]: r for r in quality}
    primaries = {meta[k]["master_id"]: k for k in earlier}
    check(len(primaries) == len(earlier), "Duplicate primary")
    by_id, pending = {}, {}
    for name, a in archive.items():
        country = ALIASES.get(a[16], a[16])
        if country not in REGION or (country == "Sudan" and "Kulubnarti" not in a[15]):
            continue
        try:
            year = round(1950-float(a[10]), 1)
        except ValueError:
            check(country != "Egypt", name)
            continue
        eligible = 1 <= year <= 1850
        if not eligible and country != "Egypt":
            continue
        sites = int(a[26])
        r = dict(id=name, master_id=a[2], country=country, region=REGION[country], site=a[15],
                 mean_ce=year, full_date=a[12], assay=a[21], snps1240k=sites, release=a[47],
                 damage=a[40], mt=a[39], x=a[42], hapcon=a[43], warning=a[48], sex=a[30],
                 library=a[44], lat=a[17], lon=a[18], family=a[31], source=a[7],
                 accession=a[8], publication=a[6] or a[5], selection="alternate")
        by_id[name] = r
        if not eligible:
            r["selection"] = "date"
        elif name in earlier:
            q = earlier[name]
            for key in ("country", "site", "full_date", "assay", "snps1240k", "release",
                        "damage", "mt", "x", "hapcon", "warning", "source"):
                check(str(r[key]) == q[key], (name, key, r[key], q[key]))
            check(q["build"] == "GRCh37" and float(q["mean_ce"]) == year and
                  meta[name]["master_id"] == a[2] and q["idx"] == meta[name]["idx"], name)
            r["selection"] = "register"
        elif a[2] in primaries:
            continue
        elif sites < 10000:
            r["selection"] = "coverage"
        elif a[47] != "Pass":
            r["selection"] = "release"
        elif sites > pending.get(a[2], {}).get("snps1240k", -1):
            pending[a[2]] = r
    for r in pending.values():
        r["selection"] = "added"
    check({r["id"] for r in by_id.values() if r["selection"] == "register"} ==
          {k for k, q in earlier.items() if q["country"] in REGION and 1 <= float(q["mean_ce"]) <= 1850},
          "Archive coverage")
    rows = []
    for q in baseline:
        if q["area"] != "west":
            continue
        m = meta[q["id"]]
        rows.append(dict(id=q["id"], master_id=m["master_id"], region="West",
                         sex=m["sex"], library=m["udg"], lat=m["lat"], lon=m["lon"],
                         family=m["aadr_family_rel"], selection="register",
                         **{k: q[k] for k in next(iter(by_id.values())) if k in q and k not in ("id", "master_id")}))
    by_id.update({r["id"]: r for r in rows})
    first = [q["id"] for q in baseline]
    order = first + sorted(by_id.keys() - set(first))
    for name in order:
        row = by_id[name]
        kind = row["selection"]
        row["role"] = earlier[name]["role"] if kind == "register" else "BG_HISTORICAL"
        row["idx"] = earlier[name]["idx"] if kind == "register" else ""
        row["build"] = "GRCh37"
        if kind in ("register", "added"):
            assay = row["assay"]
            check(row["full_date"] not in ("", "..") and (assay == "TW_WGS" or
                  name.endswith(".SG" if "Shotgun" in assay else ".TW" if "Twist" in assay else ".AG")),
                  (name, assay))
    return [by_id[k] for k in order]


def stage(anno, method, folder):
    folder.mkdir(parents=True, exist_ok=False)
    manifest = []
    base = folder/"base"

    def take(path, rev=BASE, accession="software"):
        other = rev == prior.METHOD
        data = prior.blob(method if other else HERE, rev, path)
        out = base/path
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(data)
        manifest.append(dict(repository="adna-cross-site-kinship" if other else "jewish-genetics",
                             revision=rev, file=path, accession=accession, size_bytes=len(data),
                             sha256=hashlib.sha256(data).hexdigest()))
        return out

    check(take(STUDY+"DESIGN.md", PLAN, "design").read_bytes() == (HERE/"DESIGN.md").read_bytes(),
          "Design revision")
    for name in ("prepare.py", "run.py"):
        path = take(PILOT+name)
        check(path.read_bytes() == (HERE.parent/"01_ottoman_palestine"/name).read_bytes(), name)
        shutil.copyfile(path, base/name)
    for name in ("people", "screen", "stability/pairs"):
        take(PILOT+"outputs/"+name+".tsv", BASE, "historical pilot")
    for name in [prior.PILOT] + [prior.SISTER+k for k in prior.MODULES]:
        take(name, prior.METHOD)
    db = "AADR v66.p1 GRCh37 doi:10.7910/DVN/FFIDCW"
    source = take("medieval_jewish_kinship/outputs/inputs.tsv", BASE, db)
    for r in read(source)[:2]:
        manifest.append(dict(repository="public", revision="v66.p1", file=r["dataset_id"],
                             accession=db, size_bytes=r["bytes"], sha256=r["sha256"]))
    pins = {r["key"]: r for r in read(take(prior.OLD+"outputs/inputs.tsv", prior.REV, db))}
    for key in ("anno", "snp", "matrix"):
        pin = pins[key]
        manifest.append(dict(repository="public", revision="archived", file=Path(pin["source"]).name,
                             accession=pin["accession"], size_bytes=pin["size_bytes"], sha256=pin["sha256"]))
    check(sha(anno) == pins["anno"]["sha256"], "AADR annotation")
    tables = {}
    for key in ("roster", "map", "burials"):
        pin = pins[key]
        f = take(pin["source"], prior.REV, pin["accession"])
        check(sha(f) == pin["sha256"], key)
        tables[key] = read(f)
    take(prior.OLD+"history.py", prior.REV)
    quality = read(take(prior.OLD+"outputs/quality.tsv", prior.REV, db+", PRJEB107193"))
    baseline = prior.audit(anno, tables["roster"], quality, tables["burials"])
    check(baseline == read(base/PILOT/"outputs/people.tsv"), "Pilot roster")
    save(folder/"census.tsv", census(anno, tables["roster"], quality, baseline))
    check(take(STUDY+"BACKGROUND.md", "637fcb3c02a4af261ce9542e20886026cde0142a",
               "design").read_bytes() == (HERE/"BACKGROUND.md").read_bytes(), "Background design")
    for name in ("background_measures.py", "background_peers.py", "background_peers.cpp"):
        take(prior.SISTER+name, prior.METHOD)
    save(folder/"inputs.tsv", manifest)
    for name in ("compute.py", "tabulate.py", "nesting.py", "NESTING.md", "direct.py", "DIRECT.md",
                 "repeat.py", "REPEAT.md", "contextual.py"):
        shutil.copyfile(HERE/name, folder/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path, required=True)
    parser.add_argument("--anno", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=HERE/"work/stage")
    args = parser.parse_args()
    stage(args.anno, args.method, args.out)
