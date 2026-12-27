"""Restrict the scanner's output to other family groups. No exploratory network input."""
import csv
from collections import defaultdict
from fractions import Fraction

from screen import OUT, WORK, REFS, SEEDS, SAMPLES, read, save


def reduce():
    queries = read(OUT / "queries.tsv")
    family = {r["sample"]: r["block"] for r in SAMPLES}
    baseline = {(r["locus_id"], r["target_id"]): (int(r["same"]), int(r["called"]))
                for r in read(WORK / "baseline.tsv")}
    candidates = defaultdict(dict)
    queries_for = defaultdict(list)
    for q in queries:
        for scale in ("full", "tile"):
            if q["scale"] in (scale, "both"):
                queries_for[q["seed"], scale].append(q["locus_id"])
    for ref in REFS:
        folder = WORK / ref
        summary = {r["locus_id"]: r for r in read(folder / "loci_summary.tsv")}
        assert len(summary) == len(queries)
        for q in queries:
            s = summary[q["locus_id"]]
            assert all(s[k] == q[k] for k in ("chrom", "start_bp", "end_bp"))
            for k in ("template_ok", "fail_reason", "d_forced", "h_forced"):
                q[ref+"_"+k] = s[k] or "."
        hits = {(r["locus_id"], r["target_id"]): r["continuity_flag"]
                for r in read(folder / "hits.tsv") if r["target_id"] in family}
        with (folder / "specificity.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                k = (r["locus_id"], r["target_id"])
                if k[1] in family:
                    assert k in baseline and summary[k[0]]["template_ok"] == "1"
                    assert int(r["n_all"]) >= 50 and int(r["n_tv"]) >= 10
                    assert (k in hits) == (r["passed_two_half"] == "1")
                    r["continuity"] = hits.get(k, ".")
                    candidates[k][ref] = r
    save(OUT / "templates.tsv", queries)
    results = []
    for seed in SEEDS:
        block = {family[x] for x in seed["members"].split(",")}
        people = [x for x in family if family[x] not in block]
        for scale in ("full", "tile"):
            ids = queries_for[seed["locus_id"], scale]
            assert ids
            items = []
            for person in people:
                item = dict(seed=seed["locus_id"], scale=scale, sample=person)
                for ref in REFS:
                    options = [candidates[q, person][ref] for q in ids if ref in candidates[q, person]]
                    # Choose the highest reported full score, resolving exact ties by transversion score.
                    best = max(options, key=lambda s: (float(s["z_full"]), float(s["ztv_full"])),
                               default={})
                    for key in ("locus_id", "n_all", "n_tv", "z_full", "ztv_full", "passed_two_half", "continuity"):
                        item[ref+"_"+key] = best.get(key, ".")
                common = [q for q in ids if len(candidates[q, person]) == len(REFS)]
                q = max(common, key=lambda x: Fraction(*baseline[x, person]), default=".")
                item["simple_locus_id"] = q
                item["same"], item["called"] = baseline.get((q, person), (".", "."))
                items.append(item)
            for ref in (*REFS, "simple"):
                key = ref+"_rank"
                eligible = [r for r in items if r[ref+"_locus_id"] != "."]
                if ref == "simple":
                    eligible.sort(key=lambda r: (-Fraction(r["same"], r["called"]), r["sample"]))
                else:
                    eligible.sort(key=lambda r: (-float(r[ref+"_z_full"]), -float(r[ref+"_ztv_full"]), r["sample"]))
                for r in items:
                    r[key] = "."
                for i, r in enumerate(eligible, 1):
                    r[key] = i
            for r in items:
                r["top_both"] = int(all(r[ref+"_rank"] in (1, 2, 3) for ref in REFS))
                r["top_simple"] = int(r["simple_rank"] in (1, 2, 3))
            results.extend(items)
    save(OUT / "ranks.tsv", results)
    print(len(results), "comparisons including untestable rows")


if __name__ == "__main__":
    reduce()
