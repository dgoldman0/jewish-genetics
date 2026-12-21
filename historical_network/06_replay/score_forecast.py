"""Score the frozen predictions once the primary comparison is complete."""
import argparse
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import mean

from audit import authenticate
from study import HERE, OUT, digest, groups, overlap, read, require, save

FILES = ("imputation_qc", "cross_era_pairs", "tracts_verified")
MODELS = ("fixed", "updated")


def flag(v):
    require(v in ("True", "False", "1", "0"), ("missing or invalid flag", v))
    return v in ("True", "1")


def unique(rows, fields, expected):
    index = {tuple(r[f] for f in fields): r for r in rows}
    require(len(index) == len(rows) and set(index) == expected, ("incomplete or duplicate records", fields))
    return index


def tv(r):
    val = float(r["raw_rat_tv"] or "nan")
    if int(r["raw_n_in_tv"]) < 6 or not isfinite(val):
        return None
    return val < 1


def prepare(older, targets, qc, pairs, tracts):
    quality = unique(qc, ("genetic_id",), {(o,) for o in older})
    keep = set()
    for (o,), r in quality.items():
        passed, gp = flag(r["pass_cov_gate"]), float(r["gp99_frac"])
        # The primary table stores the fraction rounded to four decimals.
        require(0 <= gp <= 1 and (gp == .65 or passed == (gp > .65)), ("quality", o))
        if passed:
            keep.add(o)
    index = unique(pairs, ("iid1", "iid2"), {(o, m) for o in older for m in targets})
    records = defaultdict(list)
    seen = set()
    for row in tracts:
        pair = row["iid1"], row["iid2"]
        if pair[0] in older and pair[1] in older:
            continue
        require(pair in index, ("unrecognized tract", pair))
        c, x, y, length = int(row["ch"]), float(row["StartM"]), float(row["EndM"]), float(row["length_cm"])
        require(1 <= c <= 22 and 0 <= x < y <= 5 and abs(100*(y-x)-length) < .01,
                ("map units", pair))
        tag = pair, c, x, y
        require(tag not in seen, ("duplicate tract", tag))
        seen.add(tag)
        records[pair].append((length, flag(row["raw_verified"]), (c, 100*x, 100*y), tv(row)))
    for k, r in index.items():
        require(float(r["gp99_1"]) == float(quality[k[0],]["gp99_frac"]) and
                flag(r["is_dup_i14852"]) == (k[1] == "I14852.AG"), ("pair identity", k))
        for threshold in (8, 6):
            all_hits = [v for v in records[k] if v[0] >= threshold]
            require(len(all_hits) == int(r[f"n_tr{threshold}"]) and
                    sum(v[1] for v in all_hits) == int(r[f"n_ver{threshold}"]), ("tract count", k, threshold))
    return keep, records


def evaluate(forecast, eligible, records, different):
    details, strata, summary = [], [], []
    require(bool(eligible), "no older genomes passed the coverage threshold")
    for cm in (8, 6):
        for model in MODELS:
            for o in sorted(eligible):
                data = []
                for row in forecast[model]:
                    if row["older"] != o:
                        continue
                    pair = o, row["medieval"]
                    hits = [v for v in records[pair] if v[0] >= cm and v[1]]
                    window = row["chrom"], row["start_cm"], row["end_cm"]
                    located = [v for v in hits if overlap(*window, *v[2])]
                    data.append(dict(cm=cm, forecast=model, older=o, medieval=pair[1], rank=int(row["rank"]),
                                     cross_library=int(pair[1] in different), hit=int(bool(hits)),
                                     overlap=int(bool(located)), tv_measured=int(any(v[3] is not None for v in hits)),
                                     tv_pass=int(any(v[3] is True for v in hits)),
                                     both=int(any(v[3] is True for v in located))))
                require(sorted(x["rank"] for x in data) == list(range(1, 27)), ("forecast ranks", o))
                details.extend(data)
                for n in (3, 26):
                    top = [x for x in data if x["rank"] <= n]
                    fields = ("hit", "overlap", "tv_measured", "tv_pass", "both")
                    strata.append(dict(cm=cm, forecast=model, older=o, n=n,
                                       **{k: sum(x[k] for x in top) for k in fields}))
            for n in (3, 26):
                subset = [x for x in strata if (x["cm"], x["forecast"], x["n"]) == (cm, model, n)]
                summary.append(dict(cm=cm, forecast=model, n=n, genomes=len(subset), pairs=n*len(subset),
                                    hits=sum(x["hit"] for x in subset),
                                    **{k+"_rate": round(mean(x[k]/n for x in subset), 8) for k in fields}))
    return details, strata, summary


def score(source, destination):
    authenticate(OUT)
    paths = [source/("stage4b_"+name+".tsv") for name in FILES]
    missing = [p.name for p in paths if not p.is_file() or not p.stat().st_size]
    require(not missing, "pending primary tables: " + ", ".join(missing))
    before = [digest(p) for p in paths]
    people = read(OUT/"people.tsv")
    medieval, old = groups(people)
    targets = {x["person"] for x in people if x["panel"] != "older"} | {"I14852.AG"}
    keep, records = prepare(old, targets, *(read(p) for p in paths))
    forecast = {m: read(OUT/f"forecast_{m}.tsv") for m in MODELS}
    different = {x["person"] for x in people if x["person"] in medieval and x["direct"] != x["person"]}
    details, strata, summary = evaluate(forecast, keep, records, different)
    require(before == [digest(p) for p in paths], "source changed during scoring")
    references = paths + [OUT/f"forecast_{m}.tsv" for m in MODELS]
    destination.mkdir(parents=True, exist_ok=False)
    save(destination, "inputs", [dict(source=p.name, size_bytes=p.stat().st_size, sha256=digest(p))
                                 for p in references])
    save(destination, "comparisons", details)
    save(destination, "by_genome", strata)
    save(destination, "rates", summary)
    print("Scored", len(keep), "of", len(old), "older genomes in", destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="directory of completed public comparison tables")
    parser.add_argument("--out", type=Path, default=HERE/"work"/"forecast_evaluation")
    args = parser.parse_args()
    try:
        score(args.source, args.out)
    except (ValueError, KeyError, FileExistsError) as err:
        parser.error(str(err))
