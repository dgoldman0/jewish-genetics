"""Describe selected cases against comparison families. No recalibration of the search."""
from functools import partial
from tempfile import TemporaryDirectory

import numpy as np

from compute import HERE, BASE, WORK, OUT, old, check, read, save, sha
from tabulate import FITS, CONTROLS, panel, annotated, by_pair, measured, spans
import background_measures as measures
import background_peers as peers

LEADS = {frozenset(("I35010.TW", "I35095.TW")): "Sveta_Ana",
         frozenset(("syr005.SG", "syr013.SG")): "Tell_Qarassa"}


def partition(fit, target, p, result, data, k, anchor):
    i, j = data["i"][k], data["j"][k]
    chromosomes = {c for c, _, _ in spans(anchor)}
    for mode in range(2):
        total = np.zeros(2)
        for chrom, lo, hi in p.slices:
            valid = (p.g[i, lo:hi] != 3) & (p.g[j, lo:hi] != 3)
            if mode:
                valid &= p.tv[lo:hi]
            a, b = (p.g[t, lo:hi][valid]*.5 for t in (i, j))
            observed = float(np.sum(a+b-2*a*b))
            factors = data["factor"][mode, k, data["index"][lo:hi][valid]]
            expected = result.predictions[(chrom-1) % 3, mode, i, j]*np.sum(p.hs[lo:hi][valid]*factors)
            total += observed, expected
            yield dict(fit=fit, target=target, markers=("all", "tv")[mode], chrom=chrom,
                       carries_interval=int(chrom in chromosomes), sites=len(a),
                       differences=observed, expected=round(float(expected), 7))
        check(abs(total[0]/total[1] - data["ratio"][mode, k]) < 0.00001, "Chromosome sum")


def compare(fit, match):
    dest = OUT/fit
    folder = WORK/fit
    p = old.panels.load_panel(folder/"panel.tsv", folder/"panel.npz", WORK/"pilot.snp")
    check([{k: str(v) for k, v in r.items()} for r in p.sources] == read(dest/"inputs.tsv"), "Panel")
    roster = panel(read(OUT/"people.tsv"), fit)
    names = [r["genetic_id"] for r in p.rows]
    check(names == [r["id"] for r in roster], "Order")
    sums = old.panels.moments(p, folder/"moments.npz")
    result = old.adaptive.cross_fit(sums)
    old.adaptive.apply_quality(result, p.rows)
    with TemporaryDirectory(dir=folder) as tmp:
        data, _ = old.regional.regional_fit(p, sums, result, old.regional.compiler(tmp))
    tested = {k: r for sub in measured(fit) for k, r in by_pair(read(dest/sub/"pairs.tsv")).items()}
    cases = CONTROLS | LEADS
    all_keys = [frozenset((names[i], names[j])) for i, j in zip(data["i"], data["j"])]
    check({all_keys[k] for k in np.flatnonzero(data["trigger"])} ==
          {k for k, r in tested.items() if r["trigger"] == "1"}, "Regional refit")
    targets = np.array([k for k, pair in enumerate(all_keys) if pair in cases], dtype=np.int32)
    blocked = set(annotated(roster)) | set(cases) | {
        k for k, r in tested.items() if r["original"] == "check_identity"}
    sample, wider, _ = measures.plan(p, data)
    masks = np.array([pair in blocked for pair in all_keys])
    groups, families, _ = peers.select(match, targets, sample, masks, {}, result, data)
    keys = sorted(set(map(int, targets)) | {int(k) for g in groups[:2] for k in g.ravel() if k >= 0})
    print(fit, len(keys), "matched checks", flush=True)
    with old.stability.worker_pool("background", p, result, data, old.adaptive.PILOT_FILE, 4) as pool:
        inspect = partial(old.stability.inspect, background=True)
        records = pool.map(inspect, keys, chunksize=1)
        check(records == pool.map(inspect, keys[::-1], chunksize=1)[::-1], "Background replay")
    records = {r["index"]: r for r in records}
    donors, summary, chrom = [], [], []
    for t, k in enumerate(targets):
        case = cases[all_keys[k]]
        baseline = tested[all_keys[k]]
        check(records[k]["votes"] == int(baseline["priority_votes"]), "Priority vote replay")
        if all_keys[k] in LEADS:
            chrom.extend(partition(fit, case, p, result, data, k, baseline["baseline"]))
        for arm, group in zip(("matched", "coverage"), groups[:2]):
            targets_i = [data[x][k] for x in ("i", "j")]
            a, b = [roster[i] for i in targets_i]
            current = []
            for q in group[t]:
                if q < 0:
                    continue
                i, j = data["i"][q], data["j"][q]
                check(not masks[q] and sample[q], "Blocked comparison")
                current.append(dict(fit=fit, target=case, arm=arm, a=names[i], b=names[j],
                                    family_a=families[i], family_b=families[j],
                                    votes=records[q]["votes"], retained_ticks=records[q]["retained"],
                                    same_country=int(sorted([a["country"], b["country"]]) ==
                                                     sorted([roster[i]["country"], roster[j]["country"]])),
                                    same_site=int(sorted([a["site"], b["site"]]) ==
                                                  sorted([roster[i]["site"], roster[j]["site"]]))))
            donors.extend(current)
            n = len(current)
            ge = sum(r["retained_ticks"] >= records[k]["retained"] for r in current)
            summary.append(dict(fit=fit, target=case, arm=arm, a=a["id"], b=b["id"],
                                family_a=families[targets_i[0]], family_b=families[targets_i[1]],
                                wider_route=int(wider[k]), votes=records[k]["votes"],
                                retained_ticks=records[k]["retained"], retained_cm=records[k]["retained"]/2000,
                                peers=n, same_country=sum(r["same_country"] for r in current),
                                same_site=sum(r["same_site"] for r in current),
                                stable=sum(r["votes"] >= 11 for r in current), at_least_as_long=ge,
                                upper_tail=round((1+ge)/(1+n), 8) if n >= 6 else "NA"))
    return summary, donors, chrom


if __name__ == "__main__":
    for r in read(HERE/"inputs.tsv")[-4:]:
        check(sha(BASE/r["file"]) == r["sha256"], r["file"])
    match = peers.compile_peers()
    parts = [compare(fit, match) for fit in FITS]
    for index, name in enumerate(("background", "reference_pairs", "chromosomes")):
        save(OUT/(name+".tsv"), [r for part in parts for r in part[index]])
    # Preserve the separate comparison plans when applying this check to a completed search.
    pins = read(HERE/"inputs.tsv")
    files = {r["file"] for r in pins}
    save(OUT/"inputs.tsv", pins+[r for r in read(OUT/"inputs.tsv") if r["file"] not in files])
