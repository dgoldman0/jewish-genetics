"""Public roster, measurement identity and score arithmetic for the replay."""
import sys
import csv
import hashlib
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from study_paths import current

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
ROOT = HERE.parents[1]
MANIFEST = "a379f555369128483a93cf704d18e245a56cb38e603d4f4d1412b163a2fab9a8"
DEPTH = (100, 25, 10)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(out, name, rows, columns=None):
    rows = list(rows)
    with (out / (name + ".tsv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, columns or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sources(role, cache=None):
    manifest = OUT/"inputs.tsv"
    require(digest(manifest) == MANIFEST, "registered source list")
    data, files = {}, {}
    for r in read(manifest):
        if r["role"] != role or (r["location"] == "cache" and cache is None):
            continue
        k = r["key"]
        p = ROOT/current(r["source"]) if r["location"] == "repo" else cache/r["source"]
        require(p.stat().st_size == int(r["size_bytes"]) and digest(p) == r["sha256"], p)
        files[k] = p
        if p.suffix == ".tsv":
            data[k] = read(p)
    return data, files


def registry(t):
    # No family, ancestry or haplogroup annotations are exposed to the scoring function.
    rows = [{k: r[k] for k in ("genetic_id", "master_id", "snps_1240k", "country", "locality",
                                "lat", "lon", "role", "full_date", "date_ce", "data_type")}
            for r in t["roster"]]
    ids = [r["genetic_id"] for r in rows]
    idx = {name: i for i, name in enumerate(ids)}
    eligible = {rows[int(r["idx"])]["master_id"]: r for r in t["quality"] if r["exclude"] == "none"}
    gp = {r["sample_id"]: float(r["frac_gp99"]) for r in t["quality_gp"]}
    med = {r["recipient"]: r for r in t["medieval"]}
    old = {r["id"]: r for r in t["older"]}
    require(len(med) == 31 and len(old) == 17 and set(gp)-med.keys() == {"I14852.AG"}, "panel")
    people = []
    for k in sorted(set(med) | set(old)):
        if k in med:
            master = k.split(".")[0]
            require(med[k]["build"] == "GRCh37", k)
        else:
            master = rows[idx[k]]["master_id"]
        q = eligible[master]
        raw = rows[int(q["idx"])]
        require(q["id"] == raw["genetic_id"] and q["release"].lower() == "pass" and
                q["build"] == "GRCh37" and q["assay"] == raw["data_type"] and
                q["full_date"] == raw["full_date"] and q["mean_ce"] == raw["date_ce"] and
                .45 <= float(q["gc"]) < .55, k)
        if k in old:
            require(k == q["id"] and (old[k]["assay"] == "SG") == k.endswith(".SG"), k)
        else:
            require(q["full_date"].startswith(med[k]["date"]) or (k.startswith("ROQ") and med[k]["date"] == "July 1348 CE" and q["mean_ce"] == "1348.0"), k)
        group = "older" if k in old else ("medieval" if gp[k] >= .65 else "low_gp")
        people.append(dict(person=k, direct=q["id"], idx=q["idx"], panel=group, gp99=gp.get(k, "pending"),
                           site=q["site"], mean_ce=q["mean_ce"], date=q["full_date"], build=q["build"],
                           direct_assay=q["assay"], other_assay=med[k]["assay"] if k in med else old[k]["assay"],
                           damage=q["damage"], mt=q["mt"], x=q["x"], hapcon=q["hapcon"],
                           gc=q["gc"], review=q["review"], source=q["source"]))
    require(len({p["idx"] for p in people}) == len(people) == 48, "person identity")
    return SimpleNamespace(rows=rows, ids=ids, people=people)


def groups(people):
    med, old = [[r["person"] for r in people if r["panel"] == role] for role in ("medieval", "older")]
    require(len(med) == 26 and len(old) == 17, "eligible panel")
    return med, old


def key(a, b):
    return tuple(sorted((a, b)))


def rank_score(local, z, t, bonus):
    return round(float(local) + .25*max(-4, min(8, (float(z)+float(t))/2)) + float(bonus), 8)


def overlap(c, x, y, d, u, v):
    return int(c) == int(d) and min(float(y), float(v))-max(float(x), float(u)) >= 4


def freeze(names, out, title):
    save(out, title, [dict(table=n, sha256=digest(out/(n+".tsv"))) for n in names])


def locked(out, title):
    for r in read(out/(title+".tsv")):
        require(digest(out/(r["table"]+".tsv")) == r["sha256"], r["table"])
