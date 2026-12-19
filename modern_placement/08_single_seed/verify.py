"""Check the compact study, including decisions, held-back controls and the worked participant."""
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fileset import OUT, PRIOR, TOTAL, digest, read, require, save
from provenance import inputs
import routes
import seed
import survey
import synthesis
import test_seed


def table(name):
    return read(OUT/(name+".tsv"))


def identical(name, expected):
    with TemporaryDirectory() as tmp:
        p = Path(tmp)/"check.tsv"
        save(p, expected)
        require(read(p) == table(name), name)


def selection():
    identical("inputs", list(inputs()))
    controls = table("blocks")
    require(len(controls) == 41 and len({r["version"] for r in controls}) == 1, "block count")
    count = 0
    for i, r in enumerate(controls):
        require(r["block"] == f"block{i:02}" and r["first"] == f"S{count+1:05}", "order")
        count += int(r["starts"])
        require(r["last"] == f"S{count:05}", "range")
    require(count == 41315, "all interval identifiers")
    comp = {r["sample"]: r for r in table("comparison")}
    original = comp["previous"]
    require([int(original[k]) for k in ("starts","hits","paths","anchor_hits","entries","anchor_paths")]
            == [5120, 14168, 15127, 92, 91, 15], "archived subset")
    require(sum(int(r["starts"]) for r in comp.values()) == count, "exhaustive comparison")
    null = table("exchange")
    require(len(null)==4 and all(int(r["people"]) >= 5 and 0 <= float(r["expected"]) for r in null),
            "right-half exchange")
    reference = read(PRIOR/"outputs/recurrence.tsv")[0]
    old, = [r for r in null if r["match"] == "country" and r["sample"] == "previous"]
    require(all(old[k] == reference[k] for k in ("starts", "people", "testable")) and
            old["observed"] == reference["matches"], "original recurrence")
    return comp


def panel(comp):
    raw = table("participants")
    require(len(raw) == TOTAL and {r["person"] for r in raw} == seed.CODES, "all public people")
    people = [{k:(v if k in ("person","policy") else int(v)) for k,v in r.items()} for r in raw]
    identical("reach", list(survey.groups(people)))
    identical("breadth", list(survey.breadth(people)))
    for col, key in (("intervals","starts"), ("hits","hits"), ("qualified","qualified"),
                     ("earlier_paths","paths"), ("via_anchor","anchor_paths")):
        require(sum(p[col] for p in people) == 2*sum(int(r[key]) for r in comp.values()), col)
    by = {r["person"]:r for r in raw}
    tested = table("individual_tests")
    require(tuple(r["person"] for r in tested) == survey.EXAMPLES, "separate rescans")
    for r in tested:
        m = by[r["person"]]
        require(int(r["comparisons"]) == 1915 and r["intervals"] == m["intervals"] and
                r["observed"] == m["hits"] and r["earlier"] == m["earlier_paths"], r)
    require(tested[-1]["intervals"] == "0" and
            set(",".join(r["grid"] for r in tested).split(",")) >= {"AA", "AB", "BB"}, "individual tests")


def network(comp):
    seed.check_sources()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        routes.plan(root)
        for name in ("decisions.tsv", "decision_lock.tsv"):
            require(digest(root/name) == digest(OUT/name), name)
    net = routes.Network()
    counts = defaultdict(Counter)
    entries = table("entries")
    mapping = {}
    accepted = defaultdict(set)
    rows = {}
    for e in entries:
        label = "additional" if e["previous"] == "none" else "previous"
        key = e["seed"], e["id"]
        require(seed.valid(e) and key not in mapping and e["id"] in net.names and
                e["a"] < e["b"] and {e["a"],e["b"]} <= seed.CODES, key)
        mapping[key] = label
        accepted[e["seed"]].add(e["id"])
        rows[key] = e
    for sample, s in comp.items():
        require(sum(v==sample for v in mapping.values()) == int(s["entries"]), sample)
    known = {r["id"]: r for r in read(PRIOR/"outputs/quality.tsv") if r["exclude"]=="none"}
    old = table("anchor_paths")
    for p in old:
        x = p["seed"], p["recent"]
        require(x in mapping and p["pending"]=="yes" and int(p["n"])>=100 and int(p["tv"])>=20
                and float(p["z"]) >= 3 and float(p["ztv"]) >= 2
                and min(float(p[k]) for k in ("left_z", "right_z", "gain", "tv_gain")) > 0
                and float(known[p["recent"]]["mean_ce"]) > float(known[p["earlier"]]["mean_ce"]),
                "earlier candidate")
    require(len(old) == sum(int(r["anchor_paths"]) for r in comp.values()), "path count")
    overlap = table("overlap")
    rebuilt = {}
    for r in overlap:
        require(r["replicated_path"] == "1" and float(r["common_cm"]) >= 4 and
                r["destination_match"] == r["same_interval_candidate"], "joint interval")
    for e in entries:
        sample = mapping[e["seed"],e["id"]]
        for policy in routes.POLICIES:
            b = counts[sample,policy]
            for r in net.follow(e, e["id"], accepted[e["seed"]], policy):
                b["requests"] += 1
                b["via_neighbor"] += int(r["depth"]) > 1
                b["passes"] += r["check"] == "pass"
                b["replicated"] += r["replicated_path"]
                b["overlap"] += r["common_cm"] >= 4
                b["same_interval"] += r["same_interval_candidate"]
                if policy == "expand" and r["common_cm"] >= 4:
                    rebuilt[r["seed"], r["entry"], r["target"]] = r
    for r in table("policies"):
        c = counts[r["sample"],r["policy"]]
        require(all(int(r[k])==v for k,v in c.items()), ("route totals",r))
        if r["policy"]=="closed":
            require(c["via_neighbor"]==c["passes"]==0, "closed control")
        if r["policy"]=="expand":
            where = [v for v in overlap if mapping[v["seed"], v["entry"]] == r["sample"]]
            require(len(where)==c["overlap"] and sum(int(v["same_interval_candidate"]) for v in where)
                    == int(r["same_interval"]), "same interval")
    identical("overlap", [rebuilt[r["seed"], r["entry"], r["target"]] for r in overlap])
    require(len(rebuilt) == len(overlap), "unique intervals")
    windows = {r["window"]:int(r["starts"]) for r in table("window_counts")}
    require(sum(windows.values()) == 41315, "starts by window")
    identical("continuity", synthesis.continuity(rows, overlap, windows))
    identical("depth", synthesis.depth(rows))
    identical("review", synthesis.regions(synthesis.pending(rows, old)))
    gains(rows, old)
    for t, name in zip(table("trace"), synthesis.TRACE, strict=True):
        own = rows[t["seed"],"ROQ7"]
        candidate, = [p for p in overlap if p["seed"]==t["seed"]]
        require(t["person"]==name and {name,t["partner"]} == {own["a"],own["b"]}
                and t["path"]==candidate["path"]=="ROQ7>I14852.AG.TW"
                and t["shared_cm"]==candidate["common_cm"]=="8.6496"
                and candidate["same_interval_candidate"]=="1" and t["files_equal"]=="7", name)


def gains(entries, paths):
    destinations = defaultdict(set)
    forced = defaultdict(set)
    for p in paths:
        for k in ("a","b"):
            who = entries[p["seed"], p["recent"]][k]
            destinations[who].add(p["earlier"])
            if int(p["already"]):
                forced[who].add(p["earlier"])
    gain = table("gain")
    require([r["person"] for r in gain]==sorted(destinations), "complete medieval routes")
    for r in gain:
        who = r["person"]
        d = destinations[who]
        direct, other = (set(r[k].split(","))-{"none"} for k in ("direct", "via_other"))
        require(d == set(r["destinations"].split(",")) and forced[who] <= direct <= d and other <= d
                and len(d)==int(r["through"]) and len(d-direct)==int(r["missed_direct"])
                and len(d-direct-other)==int(r["only_via_medieval"]), who)
    if seed.INDEX.exists():
        identical("gain", synthesis.gain())


def example():
    who = "B0010"
    members = table("example_partners")
    hits, older = table("example_hits"), table("example_earlier")
    meta = {r["id"]:r for r in read(PRIOR/"outputs/quality.tsv") if r["exclude"]=="none"}
    for r in table("example_people"):
        require(meta[r["id"]] == r, r["id"])
    for r in members:
        require({who,r["partner"]} == {r["a"],r["b"]} and
                min(float(r["left_lr"]),float(r["right_lr"]))>=6, "partner")
    example, = [m for m in members if m["previous"]=="M00185"]
    require(example["partner"]=="B0400" and
            any(p["seed"]==example["seed"] and p["recent"]=="I14736.AG" and
                p["earlier"]=="I26752.AG" and p["already"]=="0" for p in older), "known example")
    require(any(h["id"]=="I26752.AG" and h["seed"]==s["seed"]
                for s in members if s["chrom"]=="13" for h in hits), "same burial elsewhere")
    net = routes.Network()
    grouped = defaultdict(list)
    for r in hits:
        grouped[r["seed"]].append(r)
    rows = [v for s in members for v in seed.follow(net, s, grouped[s["seed"]], "expand")]
    identical("example_network", rows)
    identical("example_queue", seed.requests(members,older,meta))
    summary, = table("example_summary")
    cohort, = [r for r in table("participants") if r["person"]==who]
    require(all(v==cohort[k] for k,v in summary.items()), "example summary")


if __name__ == "__main__":
    comp = selection()
    panel(comp)
    network(comp)
    example()
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_seed)
    require(unittest.TextTestRunner().run(suite).wasSuccessful(), "unit checks")
    print("Verified 1,916 queries, 41,315 starts, controls, network decisions and worked example")
