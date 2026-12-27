"""Descriptive follow-up on the frozen rankings, comparisons and modern joins."""
from collections import Counter, defaultdict
from itertools import product
import json

from assess import ENTRY, overlap, site
from inventory import OUT, MAIN, ALT, read, save, report


def review():
    cases = {(r["seed"], r["sample"]): r for r in read(OUT / "comparisons.tsv") if r["scale"] == "tile"}
    queries = {r["locus_id"]: r for r in read(OUT / "queries.tsv")}
    names = {r["sample"]: r["graph_id"] for r in read(OUT / "samples.tsv")}
    panels = {k: [r for r in report(files) if r["size"] == 2]
              for k, files in (("primary", MAIN), ("exploratory", ALT))}
    modern = [r for r in read(ENTRY) if r["grid"] == "BB" and r["kept"] == "1"]
    rows = []
    for r in read(OUT / "ranks.tsv"):
        if r["scale"] != "tile":
            continue
        continuous = (r["top_both"] == "1" and
                      r["east_continuity"] == r["west_continuity"] == "continuous_all_carrier")
        recorded = (r["seed"], r["sample"]) in cases
        if not (continuous or recorded):
            continue
        assert r["east_locus_id"] == r["west_locus_id"]
        q = queries[r["east_locus_id"]]
        g = names[r["sample"]]
        people = {names[x] for x in q["members"].split(",")}
        arms = {}
        for k, pairs in panels.items():
            others = {p for s in pairs if overlap(q, s) and g in json.loads(s["people"])
                      for p in json.loads(s["people"]) if p in people}
            arms[k] = len(others)
        links = defaultdict(set)
        for p in modern:
            if p["person"] in people | {g} and overlap(p, q):
                # All records of a modern pair must cover a common physical interval.
                group = (p["seed"], p["subject"], p["partner"], p["start_bp"], p["end_bp"])
                links[group].add(p["person"])
        both = [k[0] for k, v in links.items() if people | {g} == v]
        t = cases.get((r["seed"], r["sample"]), {})
        rows.append(dict(**q, sample=r["sample"], graph_id=g, recorded=int(recorded),
                         joint_left=t.get("joint_left", "."), joint_right=t.get("joint_right", "."),
                         both_continuous=int(continuous), main_arms=arms["primary"],
                         exploratory_arms=arms["exploratory"], modern_target=sum(g in v for v in links.values()),
                         modern_all=len(both), modern_ids=",".join(both) or "."))
    save("review", rows)


def relabel():
    samples = {r["sample"]: r for r in read(OUT / "samples.tsv")}
    ranks = {(r["scale"], r["seed"], r["sample"]): r for r in read(OUT / "ranks.tsv")}
    assignments = []
    for scale in ("full", "tile"):
        cases = [r for r in read(OUT / "comparisons.tsv") if r["scale"] == scale]
        targets = sorted({r["sample"] for r in cases})
        choices = {}
        for person in targets:
            tests = [r["seed"] for r in cases if r["sample"] == person]
            choices[person] = [g for g, meta in samples.items() if site(meta) == site(samples[person])
                               and all(ranks.get((scale, s, g), {}).get("simple_rank", ".") != "."
                                       for s in tests)]
            assert person in choices[person]
        for rule in ("top_both", "top_simple"):
            def count(mapping):
                return sum(int(ranks[scale, r["seed"], mapping[r["sample"]]][rule]) for r in cases)
            observed = count({p: p for p in targets})
            freq = Counter(count(dict(zip(targets, combo))) for combo in product(*choices.values())
                           if len(set(combo)) == len(combo))
            total = sum(freq.values())
            assignments.append(dict(scale=scale, rule=rule, observed=observed, assignments=total,
                                    mean=round(sum(n*v for n, v in freq.items())/total, 6),
                                    at_least=sum(v for n, v in freq.items() if n >= observed),
                                    **{f"n{i}": freq[i] for i in range(len(cases)+1)}))
    save("relabel", assignments)


if __name__ == "__main__":
    review()
    relabel()
