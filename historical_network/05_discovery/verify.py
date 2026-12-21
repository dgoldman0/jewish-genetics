"""Audit compact records. With --cache, also recompute the full study."""
from collections import Counter
import argparse
from pathlib import Path
import tempfile
import numpy as np

from discovery import classify, metadata
from prediction import contrast, summarize, targets, stratum
from records import OUT, Registry, inputs, opportunities, pair, read, require, save


def same(name, rows):
    with tempfile.TemporaryDirectory() as d:
        save(Path(d), name, rows)
        fn = name+".tsv"
        require((OUT/fn).read_bytes() == (Path(d)/fn).read_bytes(), name)


def small_tests():
    from backward import parse
    data, _ = inputs(dated=True)
    require("focal_paths" not in data, "standalone roster")
    independent = Registry(data, parse(["I33886.TW:12"]))
    require(len(independent.pairs) == 1341 and independent.chroms["I33886.TW"] == {12}
            and not independent.paths, "standalone date search")
    require(len(Registry(data, parse(["I26752.AG"])).pairs) == 1148, "unmasked search")
    panel = {k: {"mean_ce": year} for k, year in zip("ABCD", [500, 500, 800, -100])}
    require(set(opportunities({"A", "B"}, panel)) ==
            {("A", "B"), ("A", "D"), ("B", "D")}, "date ties, earlier targets")
    require(set(opportunities({"C"}, panel)) ==
            {("C", "A"), ("C", "B"), ("C", "D")}, "dated start")
    x, y = np.array([0, 2, 3, 1, 2]), np.array([0, 2, 2, 2, 0])
    peers = np.array([[2, 0, 0, 0, 0]]*4 + [[2, 0, 2, 0, 3]])
    tv = np.array([True, True, False, False, True])
    r = contrast(x, y, peers, tv)
    require(r["n"] == 3 and r["ntv"] == 2 and r["gain_tv"] == 1
            and abs(r["gain"]-2/3) < 1e-9, "missing data and heterozygotes")
    def rev(z):
        return np.where(z == 3, 3, 2-z)
    require(r == contrast(rev(x), rev(y), rev(peers), tv), "allele reversal")
    # Test each of the pilot's three alternative tract rules on exact boundaries.
    s = dict(start="A", other="B", all_z=4.43, tv_z=2)
    h = dict(k1_alt_gw_all=1, k1_ref_gw_all=1, k1_alt_gw_tv=1, k1_ref_gw_tv=1,
             tract_k1_alt_all=.15, tract_k1_ref_all=.15, max_tract_all=20, max_tract_tv=15)
    for x, y, a, b in [(80, 25, 10, 3.5), (50, 0, 8, 3.5), (25, 50, 5.5, 8)]:
        h.update(ibd_cm_all=x, ibd_cm_tv=y, llr_all=a, llr_tv=b)
        require(classify(s, h) == "segment" and classify(s, dict(h, tract_k1_alt_all=.14)) == "score"
                and classify(s, dict(h, k1_ref_gw_tv=0)) == "none"
                and classify(dict(s, all_z=4.42), h) == "none", "segment thresholds")


def check():
    small_tests()
    tables, _ = inputs()
    reg = Registry(tables)
    def tab(name):
        return read(OUT / (name+".tsv"))
    require(len(set(pair(*p) for p in reg.pairs)) == len(reg.pairs), "pair duplication")
    meta = metadata(reg)
    expected = {(r["start"], r["other"]): r for r in meta}
    reps = tab("duplicates")
    require(len(reps) == len(reg.tech) == 7, "replicates")
    for r, old in zip(reps, reg.tech, strict=True):
        require(r["first"] == old["iid1"] and r["second"] == old["iid2"], "replicate identity")
        for m in ("all", "tv"):
            require(r["overlap_"+m] == old["ov_"+m] and
                    abs(float(r["ratio_"+m])-float(old["Rdc_"+m])) < .00011, "replicate ratios")
    checks = tab("arithmetic")
    require(len(checks) == 96, "arithmetic checks")
    for row in checks:
        require(np.isclose(float(row["fast_expected"]), float(row["expected"]),
                           rtol=1e-5, atol=.00011), "direct count")
    audit, calls = tab("audits"), {}
    for row in audit:
        a, b, mode = row["start"], row["other"], row["panel"]
        src = expected[a, b]
        require(all(str(v) == row[k] for k, v in src.items() if k != "flags"), (a, b, mode))
        flags = [] if src["flags"] == "none" else src["flags"].split(",")
        if float(row["tv_r"]) < .62:
            flags.append("duplicate")
        require(row["flags"] == (",".join(flags) or "none"), "review status")
        require((a, b, mode) not in calls and mode in ("full", "held"), "unique fits")
        calls[a, b, mode] = row
        require(int(row["all_n"]) >= 3000 and int(row["tv_n"]) >= 600, "overlap")
        vals = {k: float(row[k]) for k in row if k.startswith(("k1_", "tract_k1_", "llr_",
                                                               "ibd_cm_", "max_tract_"))}
        scoring = dict(start=a, other=b, all_z=float(row["all_z"]), tv_z=float(row["tv_z"]))
        require(classify(scoring, vals) == row["support"], "decision")
        omitted = ",".join(map(str, sorted(reg.omitted(a, b)))) if mode == "held" else "none"
        require(omitted == row["omitted"], "chromosome exclusion")
    originals = [r for r in audit if int(r["original"])]
    require(originals == tab("original") and len(originals) == 34, "all original links")
    require(all(sum(int(r["control"] == k) for r in audit if r["panel"] == "full") == 200
                for k in ("distant_high", "distant_low", "nearby")), "comparison fits")
    cand = tab("candidates")
    keys = list(cand[0])
    require(cand == [{k: r[k] for k in keys} for r in audit if r["support"] != "none"],
            "candidate extraction")
    names = sorted({k for a, b, m in calls for k in (a, b)} | reg.starts)
    same("people", [reg.people[k] for k in names])
    totals, counts = Counter(), Counter()
    for tr in tab("tracts"):
        k = tr["start"], tr["other"], tr["panel"]
        r = calls[k]
        require(tr["chrom"] not in r["omitted"].split(",") and float(tr["len_cm"]) >= 12 and
                int(tr["start_bp"]) <= int(tr["end_bp"]) and float(tr["mean_post1"]) >= .65,
                "tract boundaries")
        idx = k, tr["mode"]
        totals[idx] += float(tr["len_cm"])
        counts[idx] += 1
    for k, r in calls.items():
        if r["support"] != "none" or int(r["original"]):
            for m in ("all", "tv"):
                require(counts[k, m] == int(r["n_tracts_"+m]) and
                        abs(totals[k, m] - float(r["ibd_cm_"+m])) < .011, "tract totals")

    exposure = tab("exposure")
    require([r["start"] for r in exposure] == sorted(reg.starts), "start ledger")
    for row in exposure:
        a = row["start"]
        opp = [r for r in meta if r["start"] == a]
        require(len(opp) == int(row["pairs"]) and sum(r["years"] == 0 for r in opp) == int(row["tied"])
                and sum(r["scope"] == "additional" for r in opp) == int(row["additional"]), a)
        for mode in ("full", "held"):
            hits = [r for r in audit if r["panel"] == mode and r["start"] == a]
            require(len(hits) == int(row[mode+"_fit"]) <= int(row[mode+"_tested"]) <= len(opp), a)
            for tag in ("score", "segment"):
                require(sum(r["support"] == tag for r in hits) == int(row[mode+"_"+tag]), a)
    require(sum(int(r["full_annotated"]) for r in exposure) ==
            sum(int(r["annotated"]) for r in audit if r["panel"] == "full"), "known pairs")
    pred = tab("prediction")
    expected = [(r["seed"], a, b, k, t) for r, a, b, k in targets(reg, audit)
                for t in ("start", "opposite")]
    require(expected == [tuple(r[k] for k in ("seed", "start", "opposite", "partner", "target"))
                         for r in pred], "withheld partner selection")
    for r in pred:
        a, b, k = r["start"], r["opposite"], r["partner"]
        same_site = {x for x, q in reg.people.items() if stratum(q) == stratum(reg.people[k])}
        require(len(same_site-{a, b, k}) == int(r["peers"]) and reg.gap(a, k) >= 0, "peers")
        n, tv = int(r["n"]), int(r["ntv"])
        require(tv <= n <= int(r["eligible"]) and (not n or int(r["peers"]) >= 5), "positions")
        use = n >= 100 and tv >= 20 if r["target"] == "start" else n >= 20 and tv >= 5
        require(use == bool(int(r["usable"])), "prediction eligibility")
        for suffix in ("", "_tv"):
            if r["gain"+suffix] != "NA":
                vals = [float(r[tag+suffix]) for tag in ("peer", "observed", "gain")]
                require(abs(vals[0] - vals[1] - vals[2]) < 2e-9, "reduction in mismatch")
    same("transfer", summarize(pred))
    print(len(reg.pairs), "opportunities,", len(audit), "fits,", len(pred), "prediction rows checked")


def replay(cache):
    from discovery import main, search
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)/"outputs"
        out.mkdir()
        panel, sources, calibration = main(cache, out)
        files = {p.name for p in out.glob("*.tsv")}
        require(files == {p.name for p in OUT.glob("*.tsv")} - {"inputs.tsv"}, "output list")
        for name in sorted(files):
            require((out/name).read_bytes() == (OUT/name).read_bytes(), name)
        print("All", len(files), "recomputed tables match byte for byte")
        # Repeat a subset with no modern paths, using the same public background.
        name = "I33886.TW"
        independent = Registry(inputs(dated=True)[0], {name: {12}})
        subset = Path(d)/"hvar"
        subset.mkdir()
        search(independent, panel, sources, calibration, subset)
        expected = {(r["other"], r["panel"]) for r in read(OUT/"candidates.tsv")
                    if r["start"] == name and r["support"] == "segment"}
        recovered = {(r["other"], r["panel"]) for r in read(subset/"audits.tsv")
                     if r["support"] == "segment"}
        require(recovered == expected and len(expected) == 4, "standalone discovery")
        require(len(read(subset/"links.tsv")) == 2, "independent link count")
        print("Standalone Hvar search recovered both partners with and without chromosome 12")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    check()
    if args.cache:
        replay(args.cache)
