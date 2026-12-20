"""Collect immutable public inputs and verify the historical records before computation."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
WORK = HERE/"work"
OUT = HERE/"outputs"
REV = "0a81f46c11fea34d886ab4e2ff35d764672027a0"
METHOD = "ffcf18be8c12d1c45b7f9bc1d6c809df018c9262"
PLAN = "1dd6ef0da1d6cb825a312c2d1bc3785b5662a513"
LOCAL = "eastern_mediterranean/01_ottoman_palestine/"
EAST = set("Israel Palestine Jordan Lebanon Syria Egypt Cyprus Turkey Greece Iraq".split())
OLD = "modern_placement/04_backward/"
PILOT = "01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py"
SISTER = "03_adaptive_kinship/"
MODULES = ("adaptive.py benchmark.py consensus.py hierarchy.py location.py marker_priority.c "
           "panels.py periods.py regional.py regional_peers.c regional_segments.py stability.py "
           "stability_rules.py").split()
SOURCES = ("modern_placement/02_snowball/study.py modern_placement/02_snowball/data.py "
           "modern_placement/03_blind/records.py modern_placement/03_blind/arrays.py").split()
PRIOR = ("people burials roster map labels").split()
CACHES = ("bed bim fam tsv snp matrix").split()
HESI = ("I11094.AG", "I11095.AG")
PUBLIC = "AADR v66.p1 doi:10.7910/DVN/FFIDCW, PRJEB53219, PRJEB107193, PRJEB53475, PRJEB106907, PRJEB55223"
ARRAY = "Behar et al. 2013, Estonian Biocentre khazar3"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(file):
    with Path(file).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(file, rows, fields=None):
    rows = list(rows)
    file.parent.mkdir(exist_ok=True, parents=True)
    with file.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(file):
    h = hashlib.sha256()
    with Path(file).open("rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def blob(repo, rev, path):
    return subprocess.check_output(["git", "-C", str(repo), "show", rev+":"+path])


def audit(anno, roster, quality, graves):
    historical = {r["genetic_id"]: r for r in roster}
    burials = {r["person"]: r for r in graves}
    with anno.open(encoding="utf-8-sig", errors="replace") as f:
        ann = {r[0].strip(): [x.strip() for x in r] for r in csv.reader(f, delimiter="\t")
               if r[0].strip() in historical}
    selected = []
    for q in quality:
        name = q["id"]
        east = (q["country"] in EAST and 1000 <= float(q["mean_ce"]) <= 1850)
        if not east and not q["role"].startswith("FOCAL_"):
            continue
        r = historical[name]
        check(q["idx"] == r["idx"] and q["site"] == r["locality"] and
              q["country"] == r["country"] and q["build"] == "GRCh37" and
              q["assay"] == r["data_type"] and q["full_date"] == r["full_date"], name)
        if name in burials:
            b = burials[name]
            check(b["date"] == "July 1348 CE" and b["build"] == q["build"] and
                  b["source_pass"] == "YES" and int(b["sites"]) == int(q["snps1240k"]) and
                  float(q["mean_ce"]) == 1348 and q["assay"] == "TW_WGS" and
                  float(b["read_ct_pct"])/100 == float(q["damage"]) and
                  q["mt"] == f'[{b["mt_low"]},{b["mt_high"]}]', name)
        else:
            a = ann[name]
            for key, i in dict(assay=21, full_date=12, release=47, mt=39, damage=40, x=42,
                               hapcon=43, warning=48).items():
                check(q[key] == a[i], (name, key))
            check(round(1950-float(a[10]), 1) == float(q["mean_ce"]) and
                  a[2] == r["master_id"] and int(q["snps1240k"]) == int(a[26]), name)
        selected.append(dict(area="east" if east else "west", master_id=r["master_id"],
                             accession=r["ena_link"], publication=r["pub"], **q))
    valid = [r for r in selected if r["exclude"] == "none"]
    check(len(valid) == len({r["master_id"] for r in valid}) == 95 and
          sum(r["area"] == "east" for r in valid) == 54, "Panel size or duplicate")
    check({r["id"] for r in valid if r["country"] in {"Israel", "Palestine"}} == set(HESI), "Tell el-Hesi")
    return selected


def stage(method, anno, folder):
    folder.mkdir(parents=True, exist_ok=False)
    manifest = []

    def take(file, rev=REV, accession="software"):
        other = rev == METHOD
        data = blob(method if other else HERE, rev, file)
        dest = folder/file
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        manifest.append(dict(repository="adna-cross-site-kinship" if other else "jewish-genetics",
                             revision=rev, file=file, accession=accession, size_bytes=len(data),
                             sha256=hashlib.sha256(data).hexdigest()))
        return dest

    check(take(LOCAL+"DESIGN.md", PLAN, "design").read_bytes() == (HERE/"DESIGN.md").read_bytes(),
          "Design changed")
    for f in [PILOT] + [SISTER+n for n in MODULES]:
        take(f, METHOD)
    for f in SOURCES + [OLD+s+".py" for s in ("common", "history", "historical_screen")]:
        take(f)
    parent = take(OLD+"outputs/inputs.tsv", REV, PUBLIC+", "+ARRAY)
    pins = {r["key"]: r for r in read(parent)}
    tables = {}
    for key in PRIOR:
        pin = pins[key]
        dest = take(pin["source"], REV, pin["accession"])
        check(sha(dest) == pin["sha256"], key)
        tables[key] = read(dest)
    for key in ("quality", "seeds", "hits", "windows"):
        tables[key] = read(take(OLD+"outputs/"+key+".tsv", REV, PUBLIC+", "+ARRAY))
    take("medieval_jewish_kinship/outputs/stage2_jewish_vs_historical_hits.tsv", REV, PUBLIC)
    for key in (*CACHES, "anno"):
        pin = pins[key]
        manifest.append(dict(repository="public", revision="archived", file=Path(pin["source"]).name,
                             accession=pin["accession"], size_bytes=pin["size_bytes"], sha256=pin["sha256"]))
    check(sha(anno) == pins["anno"]["sha256"], "Annotation release")
    save(folder/"people.tsv", audit(anno, tables["roster"], tables["quality"], tables["burials"]))
    save(folder/"inputs.tsv", manifest)
    # Keep the two studies' manifests distinct.
    start = len(manifest)
    take(LOCAL+"DIASPORA.md", "43306fe05a2549022bad676fccc73998c55cb4fb", "design")
    for f in ("modern.py", "pairs.cpp"):
        take(OLD+f)
    save(folder/"extra.tsv", manifest[start:])
    for name in ("prepare.py", "run.py", "backward.py", "diaspora.py"):
        shutil.copyfile(HERE/name, folder/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", type=Path, required=True)
    parser.add_argument("--anno", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=WORK/"pilot")
    args = parser.parse_args()
    stage(args.method, args.anno, args.out)
