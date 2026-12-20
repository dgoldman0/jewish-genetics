"""Join the public results by assay and interval for the study tables."""
import csv
from collections import Counter, defaultdict
from io import StringIO

from prepare import HERE, HESI, OUT, REV, blob, read, save


def source(file):
    return list(csv.DictReader(StringIO(blob(HERE, REV, file).decode()), delimiter="\t"))


def tables():
    people = {x["id"]: x for x in read(OUT/"people.tsv")}
    roster = {x["genetic_id"]: x for x in source("medieval_jewish_kinship/outputs/historical_roster.tsv")}
    screen = {(r["a"], r["b"]): r for r in read(OUT/"screen.tsv")}
    flags = {(r["id1"], r["id2"]): r for r in read(OUT/"stability/pairs.tsv")}
    groups = defaultdict(Counter)
    for pair, r in screen.items():
        p, q = (people[x] for x in pair)
        labels = [r["scope"]]
        if r["scope"] == "east_west":
            west = p if p["area"] == "west" else q
            labels.append("east_"+west["role"])
            if set(HESI).intersection(pair):
                labels.append("hesi_"+west["role"])
        for label in labels:
            groups[label].update(dict(pairs=1, scored=int(r["status"] == "scored"),
                                      damage=int(r["status"] == "damage"),
                                      low_overlap=int(r["status"] == "low_overlap"),
                                      selected=int(r["selected"]),
                                      stable=int(flags.get(pair, {}).get("evidence") == "stable")))
    reviews = []
    for (a, b), r in flags.items():
        known = [roster[k]["aadr_family_rel"] for k in (a,b)]
        reviews.append(dict(a=a, b=b, site_a=people[a]["site"], site_b=people[b]["site"],
                            date_a=people[a]["full_date"], date_b=people[b]["full_date"],
                            scope=screen[a,b]["scope"], recorded_a=known[0], recorded_b=known[1],
                            evidence=r["evidence"], window=r["priority_window"], votes=r["priority_votes"]))
    old = []
    for r in source("medieval_jewish_kinship/outputs/stage2_jewish_vs_historical_hits.tsv"):
        if r["hist_id"] in HESI:
            a = people[r["jewish_id"]]
            old.append(dict(a=a["id"], b=r["hist_id"], prior=r["trigger"],
                            prior_z=r["Z_all"], prior_z_tv=r["Z_tv"], gc=a["gc"], excluded=a["exclude"]))
    d = OUT/"diaspora"
    labels = {r["id"]: r for r in read(d/"panel.tsv")}
    starts = {r["seed"]: r for r in read(d/"starts.tsv")}
    review = []
    for x in read(d/"hits.tsv"):
        if x["group"] != "eastern+eastern" and x["id"] not in HESI:
            continue
        start = starts[x["seed"]]
        a, b = [labels[start[k]] for k in ("a", "b")]
        r = people[x["id"]]
        review.append(dict(seed=x["seed"], group=x["group"], label_a=a["population"],
                           panel_a=a["panel"], label_b=b["population"], panel_b=b["panel"],
                           historical=x["id"], site=r["site"], date=r["full_date"], assay=r["assay"],
                           chrom=start["chrom"], start_cm=start["start_cm"], end_cm=start["end_cm"],
                           adequate=x["split_adequate"], first=x["half_a"], second=x["half_b"],
                           replicated=x["replicated"]))
    return {"comparisons": [dict(scope=k, **v) for k, v in sorted(groups.items())],
            "families": reviews, "prior_norwich": old, "modern_review": review}


def write(folder):
    for name, rows in tables().items():
        save(folder/(name+".tsv"), rows)


if __name__ == "__main__":
    write(OUT)
