"""Verify the two public panels, harmonize chromosome 4 and screen identities."""

import json
import os
from collections import Counter
from pathlib import Path

import numpy as np
from common import BUNDLE, REL, SW, digest, read, record, versions, write
from diploid import load
from roster import reference

WORK = Path("work")
SOURCE = WORK / "support"
OUT = WORK / "results"
N = (7682895, 13153756)
B = (11285331, 15958951)
BOUNDS = (6000000, 18000000)
REGIONS = dict(
    norwich=N,
    left=(N[0], B[0] - 1),
    intersect=(B[0], N[1]),
    right=(N[1] + 1, B[1]),
    medieval=B,
    union=(N[0], B[1]),
    opposite=(11285331, 14904620),
    trio=(11285331, 17224345),
)
MIDDLE = sum(N) // 2
SURVEY = dict(
    full=N,
    first=(N[0], MIDDLE),
    second=(MIDDLE + 1, N[1]),
    left=REGIONS["left"],
    overlap=REGIONS["intersect"],
)


def inside(d, pair):
    return (d["bp"] >= pair[0]) & (d["bp"] <= pair[1])


def panel(path, d, ids):
    cols = []
    amap = {}
    with (path / "markers.snp").open() as f:
        for i, line in enumerate(f):
            _, ch, cm, bp, a, b = line.split()[:6]
            if ch != "4" or not BOUNDS[0] <= int(bp) <= BOUNDS[1]:
                continue
            assert int(bp) not in amap
            amap[int(bp)] = (i, a, b)
    for k, (bp, r, a) in enumerate(zip(d["bp"], d["ref"], d["alt"])):
        if bp not in amap:
            continue
        i, x, y = amap[bp]
        if (x, y) in [(r, a), (a, r)]:
            cols.append((k, i, x == r))
    ix, j, flip = map(np.asarray, zip(*cols))
    with np.load(path / "panel.npz") as z:
        assert list(z["genetic_id"].astype("U")) == [r["genetic_id"] for r in ids]
        g = z["packed_mat"][:, j // 4]
    g = (g >> ((6 - 2 * (j % 4)).astype("uint8"))) & 3
    assert not (g == 1).any()
    x = np.full((len(ids), len(d["bp"])), 3, np.uint8)
    x[:, ix] = np.where((g != 3) & flip, 2 - g, g)
    print("Shared positions and ordered allele pairs", len(amap), len(ix), flush=True)
    return x


class Families:
    def __init__(self, ids):
        self.parent = {x: x for x in ids}

    def root(self, x):
        while x != self.parent[x]:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def join(self, x, y):
        if x in self.parent and y in self.parent:
            a, b = sorted((self.root(x), self.root(y)))
            self.parent[b] = a


def main():
    versions()
    dest = Path(os.environ["PANEL"])
    assert dest.name == BUNDLE
    versions_old = {r["input"]: r["sha256"] for r in read(SOURCE / "inputs.tsv")}
    old = {r["file"]: r["sha256"] for r in read(SOURCE / "checksums.tsv")}
    for path in SOURCE.glob("*.tsv"):
        if path.name in old and path.name not in ["tracts.tsv", "joint_leads.tsv"]:
            assert digest(path) == old[path.name], path
    records = [record(p, "study/" + p.name) for p in sorted(SOURCE.glob("*.tsv"))]
    refs = REL / "context/merged"
    for f in [
        "checksums.tsv",
        "merged.jsonl",
        "membership.tsv",
        "context/merged/pedigrees.jsonl",
        "context/merged/relationships.tsv",
        "context/merged/date_overrides.tsv",
        "context/merged/historical_profiles.tsv",
        "context/merged/validation.jsonl",
        "context/merged/regional_intervals.jsonl",
    ]:
        item = record(REL / f, "registry/" + f)
        if f != "context/merged/regional_intervals.jsonl":
            assert versions_old[item["input"]] == item["sha256"]
        records.append(item)
    for f in ["merge_manifest.tsv", "markers.snp", "panel.tsv", "panel.npz"]:
        records.append(record(dest / f, "bundle/" + f))
    reg, sel = reference(REL, dest)
    orig = read(dest / "panel.tsv")
    people = read(SOURCE / "people.tsv")
    anchors = {r["person"] for r in people}
    from common import FOCAL, MJ

    for k, path in [("followup", FOCAL / "ancibd_h5"), ("medieval", MJ)]:
        item = record(path / "ch4.h5", k + "/ch4.h5")
        assert item["sha256"] == versions_old[item["input"]]
        records.append(item)
    all4 = load(4, people)
    ok = inside(all4, BOUNDS)
    d = {k: v[ok] for k, v in all4.items()}
    assert len(set(d["bp"])) == len(d["bp"])
    path = SW / "bundle_full_mj"
    for f in ["panel.tsv", "panel.npz", "markers.snp"]:
        item = record(path / f, "sweep/" + f)
        assert item["sha256"] == versions_old[item["input"]]
        records.append(item)
    src = Path(os.environ["AKBARI"]) / "outputs"
    for f in ["identity_review.tsv", "identity_audit.tsv", "capture.tsv"]:
        records.append(record(src / f, "capture/" + f))
    held = {a["capture"] for a in read(src / "identity_review.tsv")}
    assert len(held) == 55 and held == {p["b"] for p in read(src / "identity_audit.tsv")}
    sweep = read(path / "panel.tsv")
    a = panel(path, d, sweep)
    index = {r["genetic_id"]: i for i, r in enumerate(sweep)}
    d["raw"] = a[[index[r["observed"]] for r in people]].T
    np.savez(WORK / "interval.npz", **d)
    b = panel(dest, d, orig)
    profile = {r["genetic_id"]: r for r in read(refs / "historical_profiles.tsv")}
    overrides = {r["person"]: r for r in read(refs / "date_overrides.tsv") if r["kind"] == "burial"}
    out = []
    for j in sel.indices:
        row = orig[j]
        t = row["genetic_id"]
        p = profile[t]
        assert row["role"] == "PRIMARY" and t not in reg.held and row["master_id"] == p["master_id"]
        mean = p["mean_ce"] or "NA"
        if t in overrides:
            v = overrides[t]
            mean = (float(v["early"]) + float(v["late"])) / 2
        out.append(
            dict(
                id=t,
                master=row["master_id"],
                source="registry",
                pool=row["owning_panel"],
                guard=row["tv_only_guard"],
                site=p["site"] or "NA",
                place=p["country"] or "NA",
                mean_ce=mean,
                date_source="override" if t in overrides else "registry",
                reported=p["date_raw"] or "NA",
            )
        )
    include = []
    for i, row in enumerate(sweep):
        t = row["genetic_id"]
        if t.startswith("akbari4:") and t not in held:
            assert row["identity_held"] == "0" and row["role"] == "PRIMARY"
            include.append(i)
            out.append(
                dict(
                    id=t,
                    master=row["master_id"],
                    source="capture",
                    pool="Akbari_" + row["region"],
                    guard=row["tv_only_guard"],
                    site="NA",
                    place=row["region"],
                    mean_ce=1950 - float(row["mean_bp"]),
                    date_source="mean_only",
                    reported=row["mean_bp"] + " BP",
                )
            )
    assert len(include) == 9371 and len(out) == 23770
    counts = Counter(r["master"] for r in out)
    print("Repeated masters:", [(k, v) for k, v in counts.items() if v > 1][:10])
    assert len(counts) == len(out)
    assert len({r["id"] for r in out}) == len(out)
    g = np.vstack((b[list(sel.indices)], a[include]))
    # Union known relationships and, conservatively, the earlier positive screen pairs.
    fam = Families([r["id"] for r in out])
    for r in read(refs / "relationships.tsv"):
        if r["decision"] in ["existing", "accept"]:
            fam.join(r["a"], r["b"])
    for s in (refs / "pedigrees.jsonl").open():
        r = json.loads(s)
        if "a" in r and "b" in r:
            fam.join(r["a"], r["b"])
    for r in read(SOURCE / "joint_leads.tsv"):
        if r["primary"] == "1" or r["tv_pass"] == "1":
            fam.join(r["a"], r["b"])
    core = {r["master"]: r["id"] for r in out if r["master"] in anchors}
    for x, y in [("SB605", "SB676"), ("ROQ2", "ROQ13"), ("I14741", "I14903")]:
        fam.join(core[x], core[y])
    target = {fam.root(t) for t in core.values()}
    for row in out:
        row["family"] = fam.root(row["id"])
        row["status"] = (
            "original"
            if row["master"] in anchors
            else ("connected" if row["family"] in target else "search")
        )
    print("Survey", Counter(r["status"] for r in out), g.shape, flush=True)
    write(WORK / "people.tsv", out)
    np.save(WORK / "calls.npy", g)
    write(WORK / "base.tsv", records)


if __name__ == "__main__":
    main()
