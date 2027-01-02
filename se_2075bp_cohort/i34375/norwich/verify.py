"""Recheck the evidence without genome files. The tracked hashes are always authoritative."""

import csv
import hashlib
import os
import statistics
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def tab(p):
    with p.open(encoding="utf8") as h:
        items = list(csv.DictReader(h, delimiter="\t"))
    assert all(None not in r and None not in r.values() for r in items), p
    return items


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(out):
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    pins = tab(HERE / "outputs/checksums.tsv")
    assert sorted(r["file"] for r in pins) == sorted(
        p.name for p in out.glob("*.tsv") if p.name != "checksums.tsv"
    )
    for r in pins:
        assert sha(out / r["file"]) == r["sha256"], r["file"]
    data = {Path(r["file"]).stem: tab(out / r["file"]) for r in pins}

    def take(name, **query):
        return [r for r in data[name] if all(r[k] == str(v) for k, v in query.items())]

    def one(table, **query):
        hit = take(table, **query)
        assert len(hit) == 1, (table, query, len(hit))
        return hit[0]

    sources = {r["input"]: r["sha256"] for r in data["inputs"]}
    assert len(sources) == len(data["inputs"]) and all(
        len(bytes.fromhex(h)) == 32 for h in sources.values()
    )
    for f in ["inputs", "people", "windows", "modern_candidates", "prior", "checksums"]:
        assert sha(HERE.parent / "outputs" / (f + ".tsv")) == sources["study/" + f + ".tsv"]
    old = tab(HERE.parent / "outputs/inputs.tsv")
    for r in old:
        if r["input"] in sources:
            assert sources[r["input"]] == r["sha256"]
    assert (
        sources["pattern_atlas/store/manifest.json"]
        == "fd031e7bc1c416fba612071a060f975095002a2dfe4db0067aabb4101e44d60f"
    )
    assert (
        sources["bundle/merge_manifest.tsv"]
        == "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
    )
    if "AKBARI" in os.environ:
        intake = Path(os.environ["AKBARI"])
        for f in ["tracts.tsv", "joint_leads.tsv"]:
            assert (
                sha(Path(os.getenv("SCREEN_TABLES", intake / "screen/outputs")) / f)
                == sources["study/" + f]
            )
        for f in ["capture.tsv", "identity_review.tsv", "identity_audit.tsv"]:
            assert sha(intake / "outputs" / f) == sources["capture/" + f]
    base = data["reconstruction"]
    assert len(base) == len({r["bp"] for r in base}) == 2321
    assert [int(r["bp"]) for r in base] == sorted(int(r["bp"]) for r in base)
    assert Counter(r["source"] for r in base) == {"ancient": 2078, "modern": 37, "unresolved": 206}
    assert all((r["source"] == "unresolved") == (r["allele"] == "NA") for r in base)
    assert max(int(b["bp"]) - int(a["bp"]) for a, b in zip(base, base[1:])) == 641478
    for row in take("read_checks", person="I34375", trim=5):
        mask = [
            r
            for r in base
            if r["source"] != "unresolved"
            and (row["markers"] == "all" or int(r["tv"]))
            and (
                row["source"] in ["all", r["source"]]
                or row["source"] == "intersection"
                and int(r["bp"]) >= 11285331
            )
        ]
        valid = [r for r in mask if int(r["trim5_depth"]) >= int(row["min_depth"])]
        assert len(mask) == int(row["informative"]) and len(valid) == int(row["covered"])
        assert sum(v["trim5_support"] == "0" for v in valid) == int(row["absent"])
    assert len(data["leave_one_out"]) == 24 and all(
        r["opposite"] == "0" for r in data["leave_one_out"]
    )
    for name, n, bad in [("four", 799, 0), ("five", 436, 0), ("trio", 437, 0)]:
        hit = one("joint", group=name, region="intersect", markers="all")
        assert int(hit["sites"]) == n and int(hit["conflicts"]) == bad
    for t, n, bad in [("ROQ2", 874, 0), ("ROQ7", 670, 52), ("I14903", 806, 0)]:
        hit = one("pairwise", a="I34375", b=t, region="intersect")
        assert int(hit["sites"]) == n and int(hit["opposite"]) == bad
    for name, window, positive in [
        ("I14903,ROQ7,ROQ2", "opposite", False),
        ("SB676,I14903,ROQ2", "trio", True),
    ]:
        for marker in ["all", "tv"]:
            row = one(
                "copy_tests", people=name, region=window, method="diploid", omit=0, markers=marker
            )
            assert int(row["sites"]) >= 20 and (float(row["margin"]) > 0) == positive
    tv = take(
        "copy_tests", people="I34375,SB676,ROQ2", region="intersect", method="diploid", markers="tv"
    )
    assert len(tv) == 5 and min(float(r["margin"]) for r in tv) < 0 < float(tv[0]["margin"])
    assert len(data["copy_tests"]) == 3360
    for m in ["all", "tv"]:
        core = [r for r in data["distinguishing_sites"] if m == "all" or int(r["tv"])]
        v = one("distinguishing", region="intersect", person="pair_only", markers=m)
        assert len(core) == int(v["distinguish"]) == (53 if m == "all" else 11)
        pinned = [
            r
            for r in core
            if "3" not in [r["i34375"], r["sb676"]] and (r["i34375"] != "1" or r["sb676"] != "1")
        ]
        assert len(pinned) == int(v["match_roq2"]) == (51 if m == "all" else 11)
        assert all(str(int(r["roq2_alt"]) * 2) in [r["i34375"], r["sb676"]] for r in pinned)
        assert v["match_roq7"] == "0"
    print("Verified the 2,321 sites, read counts, copy comparisons and distinguishing alleles.")
    assert (
        len(data["survey"]) == 20
        and len(data["candidates"]) == 250
        and len(data["competing_copies"]) == 530
    )
    for r in data["survey"]:
        assert int(r["search"]) + int(r["prior"]) == int(r["total"])
        assert int(r["measured"]) + int(r["sparse"]) == int(r["search"])
        assert int(r["discovery"]) + int(r["hidden"]) == int(r["sites"])
    for mode in ["combined", "ancient"]:
        for window in ["full", "first", "second", "left", "overlap", "any"]:
            pool = take("competing_copies", template=mode)
            if window != "any":
                pool = [r for r in pool if r["window"] == window]
                cover = take("survey", template=mode, window=window)
                assert sum(int(r["search"]) for r in cover) == 23734
                rank = take("candidates", template=mode, window=window)
                assert len({r["id"] for r in rank}) == 25
                assert [int(r["rank"]) for r in rank] == list(range(1, 26))
                assert [float(r["discovery"]) for r in rank] == sorted(
                    (float(r["discovery"]) for r in rank), reverse=True
                )
                for r in rank:
                    assert int(r["n0"]) >= 50 and int(r["n1"]) >= 50 and int(r["n2"]) >= 12
                    assert min(float(r[k]) for k in ("discovery", "hidden")) == float(r["minimum"])
                    assert (min(float(r["minimum"]), float(r["tv"])) > 0) == bool(
                        int(r["positive"])
                    )
                    assert len(
                        take("rare_matches", id=r["id"], window=window, template=mode)
                    ) == int(r["rare_matches"])
                assert max(
                    [float(r["minimum"]) for r in rank if int(r["positive"])] + [0]
                ) == float(one("limits", template=mode, window=window)["focal"])
            values = {}
            for r in pool:
                values[r["copy"]] = max(values.get(r["copy"], 0), float(r["max_min"]))
            focal = values.pop("focal")
            limit = one("limits", template=mode, window=window)
            assert len(values) == 52 and focal == float(limit["focal"])
            assert sum(v >= focal for v in values.values()) == int(limit["equal_or_better"])
            assert (
                abs(
                    statistics.quantiles(values.values(), n=20, method="inclusive")[-1]
                    - float(limit["p95"])
                )
                < 0.000051
            )
    assert all(r["advance"] == "0" and r["over_limit"] == "0" for r in data["candidates"])
    for r in take("candidates", positive=1):
        blocks = take("blocks", template=r["template"], id=r["id"])
        assert len(blocks) == 10
        if r["window"] == "full":
            for side, key in [("search", "discovery"), ("hidden", "hidden")]:
                assert (
                    abs(sum(float(t["score"]) for t in blocks if t["role"] == side) - float(r[key]))
                    < 0.0002
                )
    assert len(data["simulation"]) == 30 and len(data["detection"]) == 6
    assert one("detection", added="full", template="ancient")["both"] == "166"
    assert len(data["atlas"]) == 57 and len(data["registry_intervals"]) == 106
    assert all(r["candidate"] == "none" for r in data["atlas"])
    print(
        "Verified survey denominators, 250 nominations, 52 control copies, simulations and prior interval checks."
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs")
