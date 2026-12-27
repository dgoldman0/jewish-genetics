"""Join the saved rankings to the exploratory comparisons and modern records."""
from collections import defaultdict
import json

from inventory import HERE, OUT, MAIN, ALT, report, read, save, networks, record

ENTRY = HERE.parent / "outputs/entries.tsv"


def overlap(a, b):
    return (int(a["chrom"]) == int(b["chrom"]) and int(a["start_bp"]) <= int(b["end_bp"])
            and int(b["start_bp"]) <= int(a["end_bp"]))


def key(r):
    return (*sorted(json.loads(r["people"])), r["chrom"], r["start_bp"], r["end_bp"])


def targets(seeds):
    primary, other = report(MAIN), report(ALT)
    pairs = {tuple(json.loads(r["references"])[0]): r for r in other if r["size"] == 2}
    assert len(pairs) == sum(r["size"] == 2 for r in other)
    triples = {key(r) for r in primary if r["size"] == 3}
    lookup = {(*sorted(s["graph_ids"].split(",")), int(s["chrom"]), int(s["start_bp"]),
               int(s["end_bp"])): s["locus_id"] for s in seeds}
    assert len(lookup) == len(seeds)
    for t in other:
        if t["size"] != 3 or t["chrom"] in (4, 6) or key(t) in triples:
            continue
        assert t["basis"] == "measured" and float(t["length_cm"]) >= 4
        for a, b, ref in json.loads(t["references"]):
            s = lookup.get(key(pairs[a, b, ref]))
            if s:
                g, = set(json.loads(t["people"])) - {a, b}
                yield s, g, t


def chance(n):
    return min(1, 3/n) if n else 0


def site(r):
    # Treat separate graves at the Tàrrega cemetery as one site.
    return r["site"].split("_FS")[0]


def assessment():
    seeds = read(OUT / "seeds.tsv")
    samples = {r["sample"]: r for r in read(OUT / "samples.tsv")}
    graph = {r["graph_id"]: r for r in samples.values()}
    ranks = defaultdict(dict)
    for r in read(OUT / "ranks.tsv"):
        ranks[r["seed"], r["scale"]][r["sample"]] = r
    windows = {r["locus_id"]: r for r in read(OUT / "queries.tsv")}
    labels = list(targets(seeds))
    by_seed = {r["locus_id"]: r for r in seeds}
    records = [r for r in read(ENTRY) if r["grid"] == "BB" and r["kept"] == "1"]
    links, checks = [], []
    for s in seeds:
        tag = s["locus_id"]
        members = set(s["graph_ids"].split(","))
        known = defaultdict(set)
        for x in seeds:
            ids = set(x["graph_ids"].split(","))
            if len(ids & members) == 1 and overlap(s, x):
                known[(ids - members).pop()].add(x["locus_id"])
        for scale in ("full", "tile"):
            pool = ranks[tag, scale]
            eligible = {g for g, r in pool.items() if r["simple_rank"] != "."}
            names = {samples[g]["graph_id"] for g in eligible}
            for g, r in pool.items():
                if r["top_both"] != "1":
                    continue
                matches = [p for p in records if p["person"] == samples[g]["graph_id"]
                           and all(overlap(windows[r[k+"_locus_id"]], p) for k in ("east", "west"))]
                for p in matches:
                    links.append(dict(seed=tag, scale=scale, sample=g, chrom=s["chrom"],
                                      east=r["east_locus_id"], west=r["west_locus_id"],
                                      modern_seed=p["seed"], a=p["subject"], b=p["partner"],
                                      start_bp=p["start_bp"], end_bp=p["end_bp"]))
            for k, who, triangle in labels:
                if k != tag:
                    continue
                target = graph[who]["sample"]
                r = pool[target]
                local = {g for g in eligible if site(samples[g]) == site(samples[target])}
                testable = target in eligible
                checks.append(dict(seed=k, scale=scale, chrom=s["chrom"], graph_id=who, sample=target,
                                   members=s["members"], start_bp=s["start_bp"], end_bp=s["end_bp"],
                                   joint_left=triangle["start_bp"], joint_right=triangle["end_bp"],
                                   joint_cm=triangle["length_cm"], triangle=triangle["locus"],
                                   eligible=len(eligible), site_eligible=len(local),
                                   testable=int(testable), uniform=f"{chance(len(eligible))*testable:.8f}",
                                   same_site=f"{chance(len(local))*testable:.8f}",
                                   other_arms=len(names.intersection(known)),
                                   arm_for_target=int(who in known),
                                   modern_records=sum(g["sample"] == target and g["scale"] == scale
                                                      and g["seed"] == tag for g in links),
                                   **{field: v for field, v in r.items() if field not in ("seed","sample","scale")}))
    assert all(tag in by_seed for tag, _, _ in labels)
    save("comparisons", checks)
    save("modern_links", links)
    summary = []
    for scale in ("full", "tile"):
        cases = [r for r in checks if r["scale"] == scale]
        recovered = [r for r in cases if r["top_both"] == "1"]
        chosen = [r for (tag, mode), pool in ranks.items() if mode == scale
                  for r in pool.values() if r["top_both"] == "1"]
        matches = [r for r in links if r["scale"] == scale]
        summary.append(dict(scale=scale, seeds=len(seeds), comparisons=len(cases),
                            testable=sum(r["testable"] for r in cases),
                            seeds_tested=len({r["seed"] for r in cases}),
                            people=len({r["sample"] for r in cases}),
                            chroms=len({r["chrom"] for r in cases}),
                            top_both=len(recovered),
                            top_people=len({r["sample"] for r in recovered}),
                            top_seeds=len({r["seed"] for r in recovered}),
                            top_chroms=len({r["chrom"] for r in recovered}),
                            simple=sum(int(r["top_simple"]) for r in cases),
                            uniform=f'{sum(float(r["uniform"]) for r in cases):.5f}',
                            same_site=f'{sum(float(r["same_site"]) for r in cases):.5f}',
                            any_arm=sum(r["arm_for_target"] for r in cases),
                            shortlist=len(chosen), modern_joins=len(matches),
                            modern_pairs=len({(r["a"], r["b"]) for r in matches}),
                            joined_shortlist=len({(r["seed"], r["sample"]) for r in matches}),
                            joined_targets=sum(r["modern_records"]>0 for r in recovered)))
    save("summary", summary)
    sources = read(OUT / "scan_inputs.tsv") + networks(ALT)
    sources.append(record(ENTRY, "jewish_levantine_sharing/outputs/entries.tsv", "Modern screens at 1640572"))
    for keyname in ("templates", "ranks"):
        sources.append(record(OUT / (keyname+".tsv"), keyname+".tsv", "Replay results before assessment"))
    save("inputs", sources)


if __name__ == "__main__":
    assessment()
