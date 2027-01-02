"""Offline checks on the published tables using the standard library only."""

import csv
import hashlib
import itertools
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(root):
    if not __debug__:
        raise RuntimeError("Run this verifier with assertions enabled.")

    def table(stem):
        with (root / (stem + ".tsv")).open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert all(None not in r and None not in r.values() for r in rows), stem
        return rows

    def pick(stem, **kw):
        return [r for r in table(stem) if all(r[k] == str(v) for k, v in kw.items())]

    def single(stem, **kw):
        rows = pick(stem, **kw)
        assert len(rows) == 1, (stem, kw, len(rows))
        return rows[0]

    hashes = table("checksums")
    assert sorted(r["file"] for r in hashes) == sorted(
        p.name for p in root.glob("*.tsv") if p.name != "checksums.tsv"
    )
    for r in hashes:
        assert hashlib.sha256((root / r["file"]).read_bytes()).hexdigest() == r["sha256"], r["file"]
    inputs = table("inputs")
    refs = {r["input"]: r["sha256"] for r in inputs}
    assert len(inputs) == len(refs)
    assert all(len(bytes.fromhex(h)) == 32 for h in refs.values())
    for ch in range(1, 23):
        for label in ("followup", "medieval"):
            assert f"{label}/ch{ch}.h5" in refs
    intake = os.environ.get("AKBARI")
    pins = {
        "capture.tsv": "b5cc422d1463fa883f0605aae841f02657ec8b55d1465d08ee5b9b7f0c6e0106",
        "identity_audit.tsv": "5bd6a2c8d6ae9aaeba14fd97dcd686fd2d0b043fca6f9198ba7e62b9ce23947a",
        "inputs.tsv": "5697ee27ac75559f84031056d27d125d32386b319e0092d2bbcf689f28ced22e",
    }
    for name, expected in pins.items():
        assert refs["capture/" + name] == expected
        if intake:
            assert (
                hashlib.sha256((Path(intake) / "outputs" / name).read_bytes()).hexdigest()
                == expected
            )
    if intake:
        print("Checked all three intake tables against the external Akbari checkout.")
    else:
        print("Verified intake digests offline. Set AKBARI to compare the source files.")
    assert (
        refs["registry/checksums.tsv"]
        == "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
    )
    assert (
        refs["registry/merge_manifest.tsv"]
        == "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
    )
    stage = {r["key"]: r["value"] for r in table("stage2")}
    for name in ["panel.tsv", "panel.npz", "markers.snp", "embedding.npz"]:
        assert (
            refs["sweep/" + name]
            == stage[
                name.removesuffix(".npz") + "_sha256"
                if name == "embedding.npz"
                else name + "_sha256"
            ]
        )
    assert (
        stage["embedding_sha256"]
        == "bf319b2b7c84b0e353696c2a1dbb978b65b2724f3e7b28088cab6c3202b27d2e"
    )
    ids = table("people")
    assert len(ids) == len({p["person"] for p in ids}) == len({p["observed"] for p in ids}) == 35
    assert sum(float(r["gp99"]) >= 0.7 for r in ids) == 28
    assert {p["imputed"] for p in ids if p["person"] == "I14852"} == {"I14852.AG.TW"}
    queries = table("validation_summary")
    assert len(queries) == int(stage["pairs_validated"]) == 36
    subject = ids[0]["observed"]
    assert subject == "akbari4:I34375.TW"
    focal = [r for r in queries if r["b"] == subject]
    assert {r["a"] for r in focal} == {r["observed"] for r in ids[1:]}
    assert Counter((r["gk_best_all"], r["gk_best_tv"]) for r in focal) == {
        ("unrelated", "unrelated"): 28,
        ("onlyAB_4", "unrelated"): 5,
        ("unrelated", "onlyAB_4"): 1,
    }
    assert all(int(r["gk_tv_sites"]) > 0 and int(r["n_tracts_4way"]) == 0 for r in focal)
    controls = [r for r in queries if r["b"] != subject]
    assert {(r["a"], r["b"]) for r in controls} == {
        ("I13869.AG", "I14904.AG"),
        ("I14850.AG", "I14853.AG"),
    }
    assert all(
        r["gk_best_all"] == r["gk_best_tv"] == "onlyAB_1"
        and r["loco_all"] == r["loco_tv"] == "22/22"
        for r in controls
    )
    assert len(table("peers")) == 36 * 30
    classes = defaultdict(list)
    for r in pick("substitutions", region="genome"):
        classes[r["a"], r["b"]].append(r["sub_class"])
    assert set(classes) == {(r["a"], r["b"]) for r in queries}
    for (a, b), observed in classes.items():
        expected = ["C/T", "A/G", "G/T", "A/C"]
        if not a.startswith(("SB", "ROQ")):
            expected += ["A/T", "C/G"]
        assert sorted(observed) == sorted(expected), (a, b, observed)
    prior = table("prior")
    assert (len(prior), len({r["person"] for r in prior})) == (33, 17)
    eligible = []
    for r in prior:
        rule = float(r["gp99"]) >= 0.7 and max(float(r["all_ratio"]), float(r["tv_ratio"])) <= 0.78
        assert rule == bool(int(r["strict"]))
        if rule:
            eligible.append(r)
    assert len(eligible) == 10 and len({r["person"] for r in eligible}) == 8
    assert {r["ch"] for r in eligible} == {"1", "2", "4", "5", "12", "16"}
    assert sum(int(r["quality"]) for r in prior) == 19
    markers = table("markers")
    assert len(markers) == 22 and sum(int(r["aligned"]) for r in markers) == 1101011
    assert sum(int(r["thinned"]) for r in markers) == 47981
    assert sum(int(r["allele_mismatches_excluded"]) for r in markers) == 26
    assert max(float(r["max_error"]) for r in markers) < 1e-10
    tracts = defaultdict(list)
    for t in table("diploid_segments"):
        assert float(t["cm"]) >= 8 and int(t["start"]) < int(t["end"])
        tracts[t["a"], t["b"]].append(t)
    pairs = table("diploid_pairs")
    assert len(pairs) == 595 and {(r["a"], r["b"]) for r in pairs} == set(
        itertools.combinations([x["person"] for x in ids], 2)
    )
    for r in pairs:
        ts = tracts[r["a"], r["b"]]
        assert len(ts) == int(r["n"])
        assert len(set(t["ch"] for t in ts)) == int(r["chromosomes"])
        for col in ("total", "outside22"):
            v = sum(float(t["cm"]) for t in ts if t["ch"] != "22" or col == "total")
            assert abs(v - float(r[col])) < 0.00051 + 0.000051 * len(ts)
        if int(r["pc"]):
            assert float(r["total"]) > 3400
    assert (
        len(table("recovery")) == 12 and min(float(r["fraction"]) for r in table("recovery")) > 0.97
    )
    for rule, n in [("quality_family", 25), ("all", 34)]:
        for col in ["total", "outside22", "omit_longest"]:
            bg = pick("background", selection=rule, reference="all", measure=col)
            assert len(bg) == n and all(float(r["value"]) < float(r["p95"]) for r in bg)
    assert single("family_sensitivity", selection="conservative", mode="base")["people"] == "6"
    quality = {r["person"]: float(r["gp99"]) for r in ids[1:]}
    family = [("I13869", "I14904"), ("I14850", "I14853")]
    mask = family + [("I14741", "I14903"), ("SB605", "SB676"), ("ROQ2", "ROQ13")]
    pool = {p for p, q in quality.items() if q >= 0.70} - {
        min(pair, key=quality.get) for pair in family
    }
    assert len(pool) == 25
    lengths = {frozenset((r["a"], r["b"])): float(r["total"]) for r in pairs}
    for r in pick("background", selection="quality_family", reference="all", measure="total"):
        p = r["person"]
        assert p in pool
        others = pool - {p}
        for group in mask:
            if p in group:
                others.difference_update(group)
        values = [lengths[frozenset((q, p))] for q in others]
        focal_length = lengths[frozenset(("I34375", p))]
        assert focal_length == float(r["value"]) and len(values) == int(r["n"])
        assert sum(x >= focal_length for x in values) == int(r["at_least"])
        assert abs(statistics.median(values) - float(r["median"])) < 0.00051
        assert (
            abs(statistics.quantiles(values, n=20, method="inclusive")[-1] - float(r["p95"]))
            < 0.00051
        )
    print("Verified 34 focal kinship comparisons, two positive controls and all 595 diploid pairs.")
    core = single("phase", locus="core22", part="whole")
    assert core["opposite"] == "0" and core["gp99"] == "4043"
    assert len(table("substitutes")) == 33 and [
        r["person"] for r in pick("substitutes", winner="shared")
    ] == ["I34375"]
    for tech in ["gp99", "trim2", "trim5"]:
        for marker in ["all", "tv"]:
            comparisons = pick(
                "models", locus="core22", source=tech, markers=marker, people="I34375,I13867,I13870"
            )
            assert len(comparisons) == 11
            for r in comparisons:
                if r["part"] == "whole":
                    assert int(r["sites"]) >= 100 and r["winner"] == "shared"
                if r["part"].startswith("omit"):
                    sensitive = tech != "gp99" and marker == "tv" and r["part"] == "omit4"
                    assert (float(r["margin"]) > 0) != sensitive
    for locus in ["I13868_2", "I13868_5", "I14903_2", "I14903_5"]:
        for source in ["trim2", "trim5"]:
            hits = pick("models", source=source, locus=locus, part="whole")
            assert len(hits) == 2 and all(
                r["winner"] == "shared" and int(r["sites"]) >= 50 for r in hits
            )
    for reference in ("capture", "medieval"):
        for marker in ("ts", "tv"):
            r = single(
                "observed_copies", locus="core22", reference=reference, markers=marker, omit=0
            )
            assert (float(r["difference"]) > 0) == (marker == "ts")
            assert (
                float(
                    single(
                        "observed_copies",
                        locus="control10",
                        reference=reference,
                        markers=marker,
                        omit=0,
                    )["difference"]
                )
                > 0
            )
    assert len(pick("read_conflicts", locus="core22", source="trim5")) == 2
    for hypothesis, expected in [("shared", "3.436"), ("none", "76.443")]:
        row = single("depth_model", trim=5, source="reference", model=hypothesis)
        assert (row["observed"], row["covered"], row["expected"]) == ("2", "1557", expected)
    assert all(r["tv_conflicts"] == "0" for r in table("depth"))
    assert (
        single("spacing", source="reference", trim=5, part="whole", markers="tv")["positive"]
        == "75"
    )
    print(
        "Verified the chromosome 22 comparison, read checks, controls and sensitivity to omissions."
    )
    counts = table("modern")
    candidates = table("modern_candidates")
    assert len(counts) == 143
    assert all(float(r["af_correlation"]) > 0.9 for r in table("modern_qc"))
    for r in counts:
        test = [x for x in candidates if all(x[k] == r[k] for k in ("group", "panel", "locus"))]
        assert int(r["compatible"]) == sum(int(x["compatible"]) for x in test)
        assert int(r["near_1_or_2"]) + int(r["zero"]) == len(test)
        if not r["locus"].startswith("control"):
            assert r["screened"] == r["assessable"]
    winners = [
        r for r in candidates if r["compatible"] == "1" and not r["locus"].startswith("control")
    ]
    assert len(winners) == 22 and {r["group"] for r in winners} == {"Ashkenazi"}
    assert len({(r["panel"], r["row"]) for r in winners}) == len(winners)
    assert len(table("candidate_overlap")) == 231
    assert all(
        r["repeat"] == "0" and int(r["joint"]) >= 5000 and float(r["king"]) < 0.05
        for r in table("candidate_overlap")
    )
    assert any(r["prior_control"] == "1" and r["compatible"] == "1" for r in candidates)
    assert not pick("modern_candidates", locus="core22")
    for locus in {"core22"} | {r["person"] + "_" + r["ch"] for r in eligible}:
        assert sum(int(r["assessable"]) for r in pick("modern", locus=locus)) == 1488
        assert single("modern", locus=locus, group="Sephardic_Jews")["assessable"] == "19"
    for key, pattern, conflicts in [("SB676_4", [1, 3, 4], 0), ("I14903_5", [2, 5, 1], 8)]:
        for panel, n, hit in zip(["Behar", "Bray", "GH"], [27, 467, 272], pattern):
            row = single("modern", locus=key, panel=panel, group="Ashkenazi")
            assert int(row["compatible"]) == hit and int(row["assessable"]) == n
        rows = pick("array_sensitivity", locus=key, mode="tv99")
        assert len(rows) == 8 and all(float(r["margin"]) > 0 for r in rows)
        joint = single("modern_joint", locus=key, markers="any_site", minimum=2)
        assert int(joint["opposite"]) == conflicts
        norwich = key == "SB676_4"
        assert int(joint["sites"]) == (513 if norwich else 951)
        whole = single("modern_joint", locus=key, markers="any_site", minimum=8)
        assert int(whole["sites"]) == (56 if norwich else 80)
        assert len(pick("modern_pairs", locus=key)) == 28
        additional = pick("array_sensitivity", locus=key, mode="gp90")
        assert len(additional) == 8 and sum(r["conflicts"] == "0" for r in additional) == (
            8 if norwich else 4
        )
        reads = single("modern_reads", locus=key, trim=5, markers="all")
        assert (reads["depth8"], reads["absent"]) == (("268", "0") if norwich else ("365", "1"))
    print(
        "Verified the three modern panels, all focal windows and 231 candidate identity comparisons."
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "outputs")
