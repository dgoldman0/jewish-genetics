"""Verified public inputs and a time-directed set of opportunities."""
from collections import defaultdict
import csv
import hashlib
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
MANIFEST = "0e6eebc4d5fceb28e1d47f5a45b4fea8effae66f422ccac2ac779bc04c67576d"


def require(condition, what):
    if not condition:
        raise ValueError(what)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(out, name, rows, fields=None):
    with (out / (name + ".tsv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def inputs(cache=None, *, dated=False):
    manifest = OUT / "inputs.tsv"
    require(digest(manifest) == MANIFEST, "manifest")
    tables, files = {}, {}
    for r in read(manifest):
        loc, k = r["location"], r["key"]
        if loc == "method" or (loc == "cache" and cache is None) or (dated and k == "focal_paths"):
            continue
        p = (ROOT if loc == "repo" else cache) / r["source"]
        require(p.stat().st_size == int(r["size_bytes"]) and digest(p) == r["sha256"], p)
        files[k] = p
        if p.suffix == ".tsv":
            tables[k] = read(p)
    return tables, files


def number(x):
    try:
        return float(x)
    except ValueError:
        return math.nan


def restricted(name):
    return "_d." in name or name.endswith("_d")


def pair(a, b):
    return tuple(sorted((a, b)))


def annotated(records):
    """Use whole annotation tokens in either direction, including aliases."""
    lookup = defaultdict(set)
    for name, r in records.items():
        for tok in {name, r["master_id"], name.split(".")[0]} - {"", "..", "n/a"}:
            lookup[tok].add(name)
    hits = set()
    for name, r in records.items():
        for tok in re.findall(r"[A-Za-z0-9_-]+", r["aadr_family_rel"]):
            for other in lookup.get(tok, ()):
                if other != name:
                    hits.add(pair(name, other))
    return hits


def opportunities(starts, people):
    """Iterate from any dated starts in the panel, breaking equal-year ties only."""
    for a in sorted(starts):
        year = float(people[a]["mean_ce"])
        for b, r in people.items():
            other = float(r["mean_ce"])
            if other < year or (year == other and (b not in starts or a < b)):
                yield a, b


class Registry:
    def __init__(self, tables, starts=None):
        """Pass {public ID: chromosomes to withhold} for an independent dated search."""
        self.rows = tables["roster"]
        self.ids = [r["genetic_id"] for r in self.rows]
        self.index = {name: i for i, name in enumerate(self.ids)}
        self.people = {r["id"]: r for r in tables["quality"] if r["exclude"] == "none"}
        self.record = {k: self.rows[self.index[k]] for k in self.people}
        require(len(self.people) == len({r["master_id"] for r in self.record.values()}) == 5137,
                "one record per person")
        for k, q in self.people.items():
            r = self.record[k]
            require(q["build"] == "GRCh37" and q["release"].lower() == "pass" and
                    int(q["idx"]) == self.index[k] and q["assay"] == r["data_type"] and
                    q["full_date"] == r["full_date"] and q["mean_ce"] == r["date_ce"] and
                    q["site"] == r["locality"] and .45 <= float(q["gc"]) < .55, k)
        self.paths = tables["focal_paths"] if starts is None else []
        self.chroms = defaultdict(set)
        if starts is not None:
            require(starts and set(starts) <= set(self.people), "ineligible or unknown starting record")
            for name, mask in starts.items():
                require(set(mask) < set(range(1, 23)), "expected a proper subset of the autosomes")
                self.chroms[name] = set(mask)
        self.original = set()
        self.bounds = defaultdict(set)
        for r in self.paths:
            self.original.add(pair(r["recent"], r["earlier"]))
            c = int(r["chrom"])
            self.bounds[c].add((int(r["start_bp"]), int(r["end_bp"])))
            for k in ("recent", "earlier"):
                self.chroms[r[k]].add(c)
        self.starts = set(self.chroms)
        self.known = annotated(self.record)
        self.older = {r["genetic_id"] for r in tables["prior"] if r["role"] == "BG_HISTORICAL"}
        self.audited = {pair(r["jewish_id"], r["hist_id"]) for r in tables["audited"]}
        self.audited.update(pair(r["iid1"], r["iid2"]) for r in tables["focal"])
        self.tech = [r for r in tables["controls"] if r["label"] == "ERFURT_TECH_DUP"]
        self.pairs = list(opportunities(self.starts, self.people))
        if starts is None:
            require(len(self.starts) == 28 and len(self.original) == 17, "starts")
            require(len(self.older) == 2196 and len(self.pairs) == 87334, "historical search space")
            require(sum(self.scope(a, b) == "additional" for a, b in self.pairs) == 28277, "additional")

    def scope(self, a, b):
        if any(self.people[x]["role"].startswith("FOCAL") for x in (a, b)):
            return "medieval"
        if a in self.older and b in self.older:
            return "ancient"
        return "additional"

    def omitted(self, a, b):
        return self.chroms.get(a, set()) | self.chroms.get(b, set())

    def gap(self, a, b):
        return float(self.people[a]["mean_ce"]) - float(self.people[b]["mean_ce"])

    def geography(self, a, b):
        x, y = self.record[a], self.record[b]
        lat1, lon1, lat2, lon2 = [math.radians(number(r[k])) for r in (x, y) for k in ("lat", "lon")]
        h = (math.sin((lat2-lat1)/2)**2 +
             math.cos(lat1)*math.cos(lat2)*math.sin((lon2-lon1)/2)**2)
        km = 12742 * math.asin(math.sqrt(h)) if math.isfinite(h) else math.nan
        same = x["locality"] == y["locality"] and x["country"] == y["country"]
        kind = "local" if same or km < 10 else "cross" if math.isfinite(km) else "unknown"
        return kind, km
