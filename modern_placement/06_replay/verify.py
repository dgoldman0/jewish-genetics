"""Replay every decision in isolation, optionally starting from the public genotypes."""
import argparse
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import audit
import checks
import direct
import exchange
import paths
import replay
import results
import score_forecast as future
import shared
import trios
import update
from study import (DEPTH, OUT, digest, groups, key, overlap, rank_score, read,
                   registry, require, save, sources)


def table(name):
    return read(OUT/(name+".tsv"))


def check_rows(tmp):
    audit.authenticate(OUT)
    files, _ = sources("screen")
    reg = registry(files)
    med, old = groups(reg.people)
    save(tmp, "people", reg.people)
    require(digest(tmp/"people.tsv") == digest(OUT/"people.tsv"), "roster crosswalk")
    require(sum(r["direct"] != r["person"] for r in reg.people if r["panel"] == "medieval") == 3,
            "cross-library records")
    require([sum(int(r[k]) for r in table("partition")) for k in ("sites", "tv")] == [737333, 123100],
            "marker counts")
    wins = table("windows")
    for i, w in enumerate(wins):
        require(int(w["window"]) == i and 1 <= int(w["chrom"]) <= 22 and
                int(w["end_cm"])-int(w["start_cm"]) == 8 and int(w["left"]) < int(w["right"]), i)
    rows = table("direct")
    expected = {(a, b, 100) for a, b in combinations(med, 2)}
    expected.update((a, b, d) for a, b, d in product(med, med, DEPTH[1:]) if a != b)
    expected.update((a, b, 100) for a, b in product(med, old))
    for r in rows:
        expected.remove((r["origin"], r["target"], int(r["retained"])))
        if r["score"] == "NA":
            require(int(r["windows"]) == 0 and r["window"] == "NA", "unscored pair")
            continue
        require(int(r["all_n"]) >= 3000 and int(r["tv_n"]) >= 600 and
                0 <= int(r["window"]) < len(wins) and float(r["bonus"]) in (0, .5, 1) and
                rank_score(r["local"], r["all_z"], r["tv_z"], r["bonus"]) == float(r["score"]),
                "priority")
    require(not expected, "missing comparison")
    ix = update.scoring(rows)
    for a, b in product(med, repeat=2):
        if a != b:
            for col in ("all_n", "tv_n", "windows"):
                counts = [int(rows[ix[a, b, d]][col]) for d in DEPTH]
                require(counts == sorted(counts, reverse=True), "nested thinning")
    save(tmp, "forecast_fixed", direct.forecast(rows, old, wins))
    require(digest(tmp/"forecast_fixed.tsv") == digest(OUT/"forecast_fixed.tsv"), "direct forecast")
    archive, _ = sources("reveal")
    tracts = checks.intervals(med, archive)
    original = [seg for pair in sorted(tracts) for seg in tracts[pair]]
    for name in ("check", "audit"):
        for x, r in zip(original, table(name), strict=True):
            require(all(str(v) == r[k] for k, v in x.items()) and checks.decide(r) == r["result"],
                    (name, x["source_row"]))
    for r in table("exchange"):
        require(0 <= int(r["repeated"]) <= int(r["measured"]) <= int(r["intervals"]) and
                int(r["intervals"]) == len(tracts[r["a"], r["b"]]), "control counts")


def histories():
    engine = replay.Engine(OUT)
    check = replay.oracle(table("check"))
    logs = defaultdict(list)
    for r in table("requests"):
        logs[r["root"], r["retained"], r["model"]].append(r)
    for (root, depth, policy), log in logs.items():
        opened, reached, tried, edges = {root: 0}, {root}, set(), set()
        for cycle in replay.CYCLES:
            chunk = [r for r in log if int(r["cycle"]) == cycle]
            require(len({r["target"] for r in chunk}) == len(chunk) <= 2, "round choices")
            for i, r in enumerate(chunk, 1):
                a, b, p = r["origin"], r["target"], r["partner"]
                require(a in opened and b not in reached and int(r["depth"]) == opened[a]+1 and
                        engine.year[a] >= engine.year[b] and key(a, b) not in tried and
                        check(a, b) == r["check"] and i == int(r["slot"]), "eligible decision")
                require(p == "none" or (policy in ("combined", "interval") and key(a, p) in edges),
                        "use of unavailable partner")
                tried.add(key(a, b))
            for r in chunk:
                a, b = r["origin"], r["target"]
                if r["check"] == "pass":
                    edges.add(key(a, b))
                if policy == "unchecked" or r["check"] == "pass":
                    reached.add(b)
                    if policy in ("combined", "expand", "unchecked"):
                        opened[b] = int(r["depth"])
    require(len(logs) == 25*len(DEPTH)*len(replay.MODELS), "starting searches")


def boundaries():
    obs = dict(in_n=30, in_tv=6, out_n=300, out_tv=60, in_diff=9, out_diff=100,
               in_diff_tv=1, out_diff_tv=20)
    require(checks.decide(obs) == "fail" and checks.decide(dict(obs, in_diff=8.5)) == "pass" and
            checks.decide(dict(obs, in_diff=8.5, in_diff_tv=2)) == "fail" and
            checks.decide(dict(obs, in_tv=5)) == "sparse", "thresholds")
    require(overlap(2, 0, 8, 2, 4, 10) and not overlap(2, 0, 8, 2, 4.01, 10) and
            not overlap(2, 0, 8, 1, 0, 8), "window overlap")
    years = dict(a=12, b=12, c=4, d=15)
    require(shared.step({"a"}, [("a", "b"), ("b", "c"), ("a", "d")], years) == {"a", "b"},
            "peers and round boundaries")
    log = [dict(root="a", origin=x, target=y, window=0) for x, y in ("ab", "bc")]
    toy = type("Toy", (), dict(year=years, windows=[dict(chrom=2, start_cm=0, end_cm=8)]))
    evidence = {("a", "b"): [], ("b", "c"): toy.windows}
    audited, links, _ = results.assess(log, toy, evidence)
    require(not links and audited[-1]["blocked"] == 1, "broken path")


def future_test():
    # Synthetic identifiers only. No primary comparison table enters the replay.
    old = ["early", "excluded"]
    panel = [f"m{i}" for i in range(26)]
    quality = [dict(genetic_id=k, gp99_frac=f, pass_cov_gate=str(f >= .65))
               for k, f in zip(old, [.7, .6], strict=True)]
    pairs = [dict(iid1=q["genetic_id"], iid2=m, gp99_1=q["gp99_frac"], is_dup_i14852="False",
                  n_tr6=0, n_tr8=0, n_ver6=0, n_ver8=0) for q in quality for m in panel]
    pairs[0].update(n_tr6=1, n_tr8=1, n_ver6=1, n_ver8=1)
    pairs[3].update(n_tr6=1, n_ver6=1)
    hits = [dict(iid1=old[0], iid2=panel[i], ch=2, StartM=.04, EndM=end, length_cm=n,
                 raw_verified="True", raw_n_in_tv=6, raw_rat_tv=ratio)
            for i, n, end, ratio in ((0, 8, .12, .9), (3, 6, .10, "nan"))]
    for pair_table, segments in ((pairs[:-1], hits), (pairs+pairs[:1], hits), (pairs, [])):
        try:
            future.prepare(old, panel, quality, pair_table, segments)
        except ValueError:
            continue
        raise ValueError("incomplete comparison accepted")
    keep, data = future.prepare(old, panel, quality, pairs, hits)
    require(keep == {old[0]}, "quality filter")
    order = panel.copy()
    order[0], order[3] = order[3], order[0]
    ranks = {m: [dict(older=old[0], medieval=p, rank=i, chrom=2, start_cm=0, end_cm=8)
                 for i, p in enumerate(names, 1)] for m, names in zip(future.MODELS, [panel, order], strict=True)}
    _, _, rates = future.evaluate(ranks, keep, data, {panel[0]})
    require([r["hits"] for r in rates] == [1, 1, 0, 1, 1, 2, 1, 2] and
            rates[0]["both_rate"] == .33333333 and rates[6]["tv_measured_rate"] == 0,
            "prospective thresholds, rank changes and transversions")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="recompute measurements from public project cache")
    cache = parser.parse_args().cache
    boundaries()
    future_test()
    histories()
    with TemporaryDirectory() as folder:
        work = Path(folder)
        check_rows(work)
        out = work/"outputs"
        out.mkdir()
        if cache:
            direct.run(cache.resolve(), out)
            require(digest(out/"screen_lock.tsv") == audit.DIRECT, "direct scores differ")
            checks.measure(out, "check")
            update.updates(out)
        else:
            for name in direct.SCREEN + ["screen_lock", "check", "updates"]:
                copyfile(OUT/(name+".tsv"), out/(name+".tsv"))
        replay.run(out)
        audit.authenticate(out)
        if cache:
            audit.run(out)
            exchange.run(out)
        else:
            for name in ("audit", "exchange"):
                copyfile(OUT/(name+".tsv"), out/(name+".tsv"))
        results.run(out)
        shared.run(out)
        paths.run(out)
        trios.run(out)
        expected = {p.name for p in OUT.glob("*.tsv")} - {"inputs.tsv"}
        require(expected == {p.name for p in out.glob("*.tsv")}, "output inventory")
        for name in sorted(expected):
            require(digest(out/name) == digest(OUT/name), name)
        print("PASS", "from genotypes" if cache else "from recorded measurements",
              len(expected), "tables including both frozen forecasts and 1,200 shared schedules")


if __name__ == "__main__":
    main()
