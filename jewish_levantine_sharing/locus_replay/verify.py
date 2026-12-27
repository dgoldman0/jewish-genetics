"""Verify the compact public replay without the genotype archives or toolkit."""
from collections import defaultdict
import csv
from fractions import Fraction
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows and all(None not in r and None not in r.values() for r in rows), path
    return rows


def get(name):
    return read(OUT / (name + ".tsv"))


def total(rows, key):
    return sum(int(r[key]) for r in rows)


def integrity():
    sums = read(HERE / "checksums.tsv")
    assert {r["file"] for r in sums} == {p.name for p in OUT.glob("*.tsv")}
    for r in sums:
        p = OUT / r["file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"], p
        read(p)
    for r in get("inputs"):
        name = r["input"]
        assert len(r["sha256"]) == 64 and int(r["sha256"], 16) and int(r["bytes"]) > 0
        if name.startswith(("jewish_levantine_sharing/", "modern_placement/", "historical_network/")):
            p = ROOT / name
        elif name.endswith(".md"):
            p = HERE / name
        elif "/" not in name and (OUT / name).is_file():
            p = OUT / name
        else:
            continue
        assert hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"], name
    print(len(sums), "table hashes and available source files checked")


def ranks():
    block = {r["sample"]: r["block"] for r in get("samples")}
    seeds = {r["locus_id"]: r for r in get("seeds")}
    queries = {r["locus_id"]: r for r in get("templates")}
    assert len(block) == 29 and len(set(block.values())) == 27
    assert len(seeds) == 156 and len(queries) == 838
    assert all(int(r["chrom"]) not in (4, 6) for r in seeds.values())
    for q in get("queries"):
        s = seeds[q["seed"]]
        assert q["members"] == s["members"] and q["chrom"] == s["chrom"]
        assert all(queries[q["locus_id"]][k] == v for k, v in q.items())
        assert int(s["start_bp"]) <= int(q["start_bp"]) < int(q["end_bp"]) <= int(s["end_bp"])
    grouped = defaultdict(list)
    for r in get("ranks"):
        grouped[r["seed"], r["scale"]].append(r)
    assert len(grouped) == 2*len(seeds)
    for (tag, scale), rows in grouped.items():
        avoid = {block[g] for g in seeds[tag]["members"].split(",")}
        names = {g for g in block if block[g] not in avoid}
        assert names == {r["sample"] for r in rows} and len(rows) == len(names)
        for ref in ("east", "west", "simple"):
            field = ref+"_rank"
            included = [r for r in rows if r[field] != "."]
            if ref == "simple":
                included.sort(key=lambda r: (-Fraction(int(r["same"]), int(r["called"])), r["sample"]))
            else:
                included.sort(key=lambda r: (-float(r[ref+"_z_full"]), -float(r[ref+"_ztv_full"]), r["sample"]))
            for i, r in enumerate(included, 1):
                q = queries[r[ref+"_locus_id"]]
                assert int(r[field]) == i and q["seed"] == tag and q["scale"] in (scale, "both")
                if ref != "simple":
                    assert q[ref+"_template_ok"] == "1"
                    assert int(r[ref+"_n_all"]) >= 50 and int(r[ref+"_n_tv"]) >= 10
        for r in rows:
            assert int(r["top_both"]) == all(r[k+"_rank"] in ("1","2","3") for k in ("east", "west"))
            assert int(r["top_simple"]) == (r["simple_rank"] in ("1","2","3"))
    for s in get("summary"):
        scale = s["scale"]
        cases = [r for r in get("comparisons") if r["scale"] == scale]
        assert len(cases) == total(cases, "testable") == 7 and total(cases, "arm_for_target") == 0
        assert len({r["chrom"] for r in cases}) == len({r["sample"] for r in cases}) == 5
        assert len({r["seed"] for r in cases}) == 6
        for r in cases:
            pool = grouped[r["seed"], scale]
            a, = [x for x in pool if x["sample"] == r["sample"]]
            assert all(r[k] == v for k, v in a.items())
            assert len(pool) == int(r["eligible"]) == sum(x["simple_rank"] != "." for x in pool) == 27
        assert int(s["top_both"]) == total(cases, "top_both") == (6 if scale=="full" else 7)
        assert int(s["simple"]) == total(cases, "top_simple") == 6
        assert sum(r["east_passed_two_half"] == r["west_passed_two_half"] == "1"
                   for r in cases) == (5 if scale == "full" else 6)
        short = [r for (tag, mode), rows in grouped.items() if mode == scale
                 for r in rows if r["top_both"] == "1"]
        joined = {(r["seed"], r["sample"]) for r in get("modern_links") if r["scale"] == scale}
        assert len(short) == int(s["shortlist"]) and len(joined) == int(s["joined_shortlist"])
        assert joined <= {(r["seed"], r["sample"]) for r in short}
        assert abs(sum(float(r["same_site"]) for r in cases)-2.78333) < 1e-5
        assert abs(sum(float(r["uniform"]) for r in cases)-7/9) < 1e-6
    for row in get("relabel"):
        n = [int(row["n"+str(i)]) for i in range(8)]
        assert sum(n) == int(row["assignments"]) == 22176
        assert sum(n[int(row["observed"]):]) == int(row["at_least"])
    print("Pair selection, family exclusions, eligible ranks and recorded comparisons checked")


def followup():
    reviewed = get("review")
    assert len(reviewed) == 17 and total(reviewed, "both_continuous") == 11
    assert total(reviewed, "recorded") == 7
    hit, = [r for r in reviewed if r["recorded"] == r["both_continuous"] == "1"]
    assert hit["locus_id"] == "P0050w2" and hit["modern_ids"] == "M20850,M23269"
    assert sum(int(r["modern_all"]) for r in reviewed) == 2
    all_calls = get("compatibility")
    assert len(all_calls) == 4*len(reviewed)
    for r in all_calls:
        assert int(r["total"]) == int(r["pair_conflicts"]) + int(r["added"])
        if r["joint_inside"] != ".":
            assert 0 < int(r["fixed_inside"]) <= int(r["joint_inside"]) <= int(r["jointly_called"])
            assert int(r["bad_inside"]) == 0 and int(r["pair_conflicts"]) == 0
    for gp, n, inside, outside, tv_in, tv_out in (("0.99", 38, 9392, 500, 1869, 95),
                                                 ("0.999", 30, 8327, 429, 1660, 82)):
        rows = [r for r in get("boundaries") if r["gp"] == gp]
        assert len(rows) == 7 and total(rows, "conflicts") == n
        assert sorted(r["side"] for r in rows) == ["left","none"] + ["right"]*5
        for r in rows:
            if r["side"] == "left":
                assert int(r["last"]) < int(r["joint_left"])
            elif r["side"] == "right":
                assert int(r["first"]) > int(r["joint_right"])
        a = [r for r in all_calls if r["gp"] == gp and r["group"] == "all" and r["bad_inside"] != "."]
        assert total(a, "total") == n
        assert total(a, "fixed_inside") == inside and total(a, "forced") == inside+outside
        tv = [r for r in all_calls if r["gp"] == gp and r["group"] == "transversion" and r["bad_inside"] != "."]
        assert total(tv, "fixed_inside") == tv_in and total(tv, "forced") == tv_in+tv_out
        assert total(tv, "total") == 2
        print(gp, "inside", total(a, "bad_inside"), "/", total(a, "fixed_inside"),
              "outside", n, "/", total(a, "forced")-total(a, "fixed_inside"))
    m = get("modern_check")
    assert len(m) == total(m, "matches") == 158 and total(m, "tv") == 34
    assert all(r["predicted"] == r["b0047"] for r in m)
    assert sum(r["grid"] == "other" and r["status"] == "incomplete" for r in m) == 100
    links = get("original_links")
    assert len(links) == 9 and len({r[k] for r in links for k in ("a", "b")}) == 17
    prior = {r["seed"]: r["earlier"] for r in links}
    assert prior["M13692"] == "S15621" and prior["M29392"] == "S15501"
    print("Continuity flags, genotype conflicts and modern comparison checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    integrity()
    ranks()
    followup()
