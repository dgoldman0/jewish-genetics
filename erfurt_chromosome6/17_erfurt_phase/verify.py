"""Audit the compact study without reading genotypes. Optionally rebuild the pinned source ledger."""
import argparse
from collections import Counter
import hashlib
import itertools

from stage import (design_sha, BOY, MOM, FIRST, SECOND, HUNGARY, QUARTET, SIX, SEEDS, PLAN, HERE, OUT,
                   archive, read, require, sha, label)

DIGEST = "b811ec11abf84aa94ae29bad07b8cfd080698305adaa04f83546aa43cd37f13d"
EXTRA = "84703a34cb674c5817ecd3437f2f9ae7a024b93456a62ec57f64a87413232e6a"


def rows(name):
    return read(OUT / (name + ".tsv"))


def index(name, keys):
    lines = rows(name)
    data = {tuple(r[k] for k in keys.split()): r for r in lines}
    require(len(lines) == len(data), name)
    return data


def nums(r, keys):
    return tuple(int(r[k]) for k in keys.split())


def sum_halves(data, keys):
    for key, r in data.items():
        if key[-1] == "full" and key[:-1] + ("left",) in data:
            halves = [data[key[:-1] + (s,)] for s in ("left", "right")]
            for k in keys.split():
                require(int(r[k]) == sum(int(h[k]) for h in halves), (key, k))


def sources(rebuild):
    require(design_sha() == PLAN and sha(HERE / "PLAN.md") == EXTRA, "plans")
    text = "".join(f"{sha(path)}  outputs/{path.name}\n" for path in sorted(OUT.glob("*.tsv")))
    require(hashlib.sha256(text.encode()).hexdigest() == DIGEST, "result hash")
    manifest = rows("inputs")
    require(len(manifest) == len({r["key"] for r in manifest}) == 30, "manifest")
    if rebuild:
        _, raw = archive()
        require([{k: str(v) for k, v in r.items()} for r in raw] == manifest, "archival inputs")
    identity = rows("identity")
    require({r["id"] for r in identity if r["role"] == "target"} ==
            {BOY, MOM, FIRST, SECOND, HUNGARY} and len(identity) == 51, "people")
    require(all(r["date"] and r["build"] == "GRCh37" and r["exclude"] == "none"
                and r["release"].lower() == "pass" for r in identity), "metadata")
    require(all(r["assay"] == "1240k" and "Hajdúnánás" not in r["site"]
                for r in identity if r["role"] == "peer"), "control eligibility")
    for r in rows("alignment"):
        require(r["original_array"] == r["aligned"] and nums(r, "n_people mismatches") == (467, 0),
                "original array")
    for c, expected in ((6, (934, 101, 12, 8)), (3, (2, 209, 34, 0))):
        r, = rows(f"replication{c}")
        require(nums(r, "bray_checks original transversions phase_checks") == expected, "reproduction")
    runs = index("phasing", "chrom panel seed")
    require(len(runs) == 18 and all(int(r["dosage_errors"]) == 0 for r in runs.values()), "phase audit")
    require(sum(int(r["called"]) for r in runs.values()) == 20992461, "dosages")
    for (c, panel, seed), r in runs.items():
        require(int(seed) in SEEDS and int(r["people"]) == (467 if panel == "all" else 462)
                and int(r["markers"]) == {6:2408, 3:3094}[int(c)], "phase jobs")


def network():
    regs = rows("register")
    require(len(regs) == len({(r["a"], r["b"]) for r in regs}) == 57, "register")
    compatible = {label(k) for k in SIX}
    selected = {r["seed"] for r in regs if {r["a"], r["b"]} <= compatible}
    require(selected == {"S14879", "S14880", "S14925"} and
            {r["a"] for r in regs if r["seed"] in selected} | {r["b"] for r in regs if r["seed"] in selected}
            == set(map(label, QUARTET)), "quartet")
    require({(r["seed"], r["person"]) for r in rows("entries")} ==
            {("S14879", FIRST), ("S14880", FIRST), ("S14880", BOY), ("S14925", HUNGARY)}, "prior paths")
    g = index("groups", "people grid span")
    sum_halves(g, "n tv_n conflicts tv_conflicts")
    for r in g.values():
        n, t, b, v = nums(r, "n tv_n conflicts tv_conflicts")
        expected = "sparse" if n < 50 or t < 10 else ("pass" if b*100 <= n and v <= 1 else "fail")
        require(expected == r["tolerance"] and v <= min(t, b), "tolerance")
    full = [r for r in g.values() if r["grid"] == "extra" and r["span"] == "full"]
    require(Counter(r["kind"] for r in full) ==
            dict(quartet=1, other_four=14, selected=3, nonhub=3, other_pair=54), "comparison groups")
    other = [r for r in full if r["kind"] == "other_pair"]
    require(sum(int(r["conflicts"]) == 0 for r in other) == 27
            and sum(r["tolerance"] == "pass" for r in other) == 51, "ascertained pairs")
    subsets = [r for r in full if r["kind"] in ("quartet", "other_four")]
    require({r["people"] for r in subsets} ==
            {",".join(k) for k in itertools.combinations(sorted(compatible), 4)}, "all four-person sets")
    winner, = [r for r in subsets if r["tolerance"] == "pass"]
    require(winner["kind"] == "quartet" and nums(winner, "n tv_n conflicts") == (795, 142, 0), "quartet")
    rest = [int(r["conflicts"]) for r in subsets if r != winner]
    require((min(rest), max(rest)) == (10, 22), "quartet controls")
    q = index("quartet", "panel seed span")
    fields = " ".join(label(i) + "_vs_first" for i in QUARTET)
    sum_halves(q, "n tv_n conflicts tv_conflicts " + fields)
    for row in q.values():
        require(nums(row, fields) == (0, 0, int(row["conflicts"]), 0), "fixed cross-run sequence")
    require([nums(r, "conflicts tv_conflicts") for r in q.values() if r["span"] == "full"] ==
            [(0, 0)]*3 + [(91, 14), (0, 0), (0, 0)], "joint and separate phase")
    require(all(int(r["conflicts"]) == 0 for r in q.values() if r["span"] == "right"), "right")


def phase():
    modern = index("modern_phase", "chrom person panel seed grid span")
    hist = index("historical_phase", "person grid span")
    ranks = index("ranks", "chrom person panel seed grid")
    fields = "n tv_n distinct tv_distinct het both_f both_m tv_both_f tv_both_m chosen_f other_f tv_chosen_f"
    require(len(modern) == 396 and len(hist) == 36 and len(ranks) == 42, "phase inventory")
    for table in (modern, hist):
        sum_halves(table, fields)
        for key, r in table.items():
            base = key[:-2] + ("original", "full")
            require(r["chosen"] == table[base]["chosen"] and table[base]["tied"] == "0", "fixed strand")
            het, bad, x, y = nums(r, "het both_f chosen_f other_f")
            require(het + 2*bad == x + y and 0 <= bad <= min(x, y), key)
            if key[-2] == "combined":
                for field in fields.split():
                    require(int(r[field]) == sum(int(table[key[:-2]+(k,key[-1])][field])
                            for k in ("original", "additional")), (key, field))
    for key, r in ranks.items():
        row = modern[key + ("full",)]
        require((r["n"], r["target"]) == (row["n"], row["chosen_f"]), "rank denominator")
        if key[0] == "3" and key[-1] == "combined":
            require(nums(r, "peers target fewer equal") == (190, 28, 0, 0)
                    and float(r["median"]) == 145, "chromosome 3")
    for seed in map(str, SEEDS):
        for i, expected in ((181, (224, 1, 3)), (374, (223, 1, 27))):
            require(nums(modern["6", label(i), "all", seed, "combined", "full"],
                         "n both_f chosen_f") == expected, "other compatible participants")
        for i in QUARTET:
            for panel in ("all", label(i)):
                r = modern["6", label(i), panel, seed, "combined", "full"]
                special = (panel, seed) == ("B0210", "17101")
                require(nums(r, "n tv_n both_f") == (224 if i == 19 else 225, 39, 0), "modern grid")
                require(nums(r, "chosen_f tv_chosen_f forced_switches") ==
                        ((19, 3, 1) if special else (0, 0, 0)), "phase exception")
        require(nums(modern["3", "B0272", "all", seed, "combined", "full"],
                     "n both_f tv_both_f chosen_f tv_chosen_f") == (451, 8, 1, 28, 6), "chromosome 3 calls")
        for span, counts in (("left", (188, 2, 1)), ("right", (263, 26, 5))):
            require(nums(modern["3", "B0272", "all", seed, "combined", span],
                         "n chosen_f tv_chosen_f") == counts, "chromosome 3 halves")
    for who, values in ((FIRST, (1334, 0, 126, 8)), (SECOND, (1073, 0, 74, 7))):
        require(nums(hist[who, "combined", "full"], "n both_f chosen_f forced_switches") == values, who)
    joint = index("intersection", "group grid markers")
    for group, values in (("ancient", (1006, 99, 0, 87)), ("modern", (224, 37, 0, 32)),
                          ("joint", (122, 18, 0, 17))):
        require(nums(joint[group, "combined", "all"], "n distinct against_f f_only") == values, group)
        for kind in ("all", "tv"):
            for field in "n distinct against_f against_m f_only m_only".split():
                require(int(joint[group, "combined", kind][field]) ==
                        sum(int(joint[group, grid, kind][field]) for grid in ("original", "additional")),
                        "intersection")


def further_checks():
    hu = index("hungary", "grid span")
    sum_halves(hu, "n tv_n distinct tv_distinct father mother tv_father tv_mother")
    require(nums(hu["matched", "full"], "n tv_n father mother tv_father tv_mother") ==
            (640, 105, 84, 76, 21, 14), "Hungary")
    sim = index("recovery", "model")
    for model, values in (("background", (5000, 27, 0)), ("paternal", (5000, 4692, 3119)),
                          ("maternal", (5000, 0, 0)), ("observed", (1, 0, 0))):
        require(nums(sim[model,], "draws pooled_pass both_halves") == values, model)
    direct = index("unresolved", "person transmission span")
    sum_halves(direct, "n tv_n available heterozygotes tv_heterozygotes conflicts tv_conflicts")
    for who, counts in ((FIRST, (60, 11, 0)), (SECOND, (36, 10, 0)), (BOY, (32, 5, 0)), (MOM, (44, 9, 5))):
        require(nums(direct[who, "unresolved", "full"], "n tv_n conflicts") == counts, who)
    ref = index("donors", "chrom query markers")
    require(len(ref) == 10 and all(r["aligned"] == r["requested"] and nums(r, "copies exact") == (5008, 0)
                                  for r in ref.values()), "1000 Genomes")
    require(nums(ref["6", "typed_resolved", "all"], "aligned minimum") == (224, 31), "donor minimum")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sources", action="store_true")
    sources(parser.parse_args().sources)
    network()
    phase()
    further_checks()
    print("Verified 18 public tables, 57 pairs, 15 quartets, 18 phase runs, controls and both fixed intervals.")
